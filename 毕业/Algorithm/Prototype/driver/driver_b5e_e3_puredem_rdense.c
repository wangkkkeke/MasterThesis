/*
 * B5-E E3 PureDEM-REF — full-block rdense indent (exploratory)
 *
 * Same packing / R / kn/ks/Ft / gap_tol / cutter / loading as E2 SYM.
 * Unique architecture: ALL DEM (no FEM, no Proxy, no InterfaceBond).
 *
 * Output: Result/B5E_E3_compare/puredem/
 * NOT formal PASS. Not a reuse of SC-based B5E_E1_puredem_indent.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef isfinite
#ifdef _MSC_VER
#define isfinite(x) _finite(x)
#endif
#endif

#include "proto_api.h"
#include "boundary.h"
#include "contact_plate.h"
#include "sphere_pack_rect_dense.h"
#include "vtk_detail.h"

#define RC          0.010
#define W_BLOCK     (8.0 * RC)
#define H_BLOCK     (8.0 * RC)
#define CX          0.0
#define CY          (-0.5 * H_BLOCK)

#define R_MIN       0.0016
#define R_MAX       0.0024
#define RHO         2000.0
#define THICKNESS   0.004
#define PHI_TARGET  0.84
#define SEED        20260827u

#define DELTA_MAX   0.003
#define T_RAMP      5.0e-4
#define N_HOLD      500
#define DT          1.0e-7
#define VTK_EVERY   500
#define SAMPLE_EVERY 50
#define PRINT_EVERY 500

/* Locked to E2 demo — NOT MultiFracS calibrated */
#define KN_DEMO     2.4e8
#define KS_DEMO     0.0
#define FT_DEMO     50.0
#define KN_CONTACT  1.0e8
#define GAP_TOL_C   1.0e-12
#define ALPHA_RAD   (0.55 * 3.14159265358979323846)

#define OUT_ROOT    "Result/B5E_E3_compare/puredem"

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\B5E_E3_compare mkdir Result\\B5E_E3_compare");
    system("if not exist Result\\B5E_E3_compare\\puredem mkdir Result\\B5E_E3_compare\\puredem");
    system("if not exist Result\\B5E_E3_compare\\puredem\\curve mkdir Result\\B5E_E3_compare\\puredem\\curve");
    system("if not exist Result\\B5E_E3_compare\\puredem\\log mkdir Result\\B5E_E3_compare\\puredem\\log");
    system("if not exist Result\\B5E_E3_compare\\puredem\\events mkdir Result\\B5E_E3_compare\\puredem\\events");
    system("if not exist Result\\B5E_E3_compare\\puredem\\vtk mkdir Result\\B5E_E3_compare\\puredem\\vtk");
#else
    system("mkdir -p " OUT_ROOT "/curve " OUT_ROOT "/log "
           OUT_ROOT "/events " OUT_ROOT "/vtk");
#endif
}

static void fill_pack_cfg(RectDensePackConfig *cfg)
{
    memset(cfg, 0, sizeof(*cfg));
    cfg->cx = CX;
    cfg->cy = CY;
    cfg->half_w = 0.5 * W_BLOCK;
    cfg->half_h = 0.5 * H_BLOCK;
    cfg->R_min = R_MIN;
    cfg->R_max = R_MAX;
    cfg->rho = RHO;
    cfg->thickness = THICKNESS;
    cfg->phi_target = PHI_TARGET;
    cfg->seed = SEED;
    cfg->sep_eps = 1.0e-9;
    cfg->s_start = 0.85;
    cfg->ds_init = 0.02;
    cfg->ds_tol = 1.0e-4;
    cfg->max_stage = 200;
    cfg->max_recov = 600;
    cfg->iter_per_stage = 2000;
    cfg->shake_frac = 0.08;
    cfg->shake_per_level = 4;
    cfg->max_insert = 400;
    cfg->void_step_div = 4;
    cfg->drift_frac = 0.25;
}

static double mean_radius(void)
{
    int i;
    double s = 0.0;
    if (sphere_num <= 0) return 0.5 * (R_MIN + R_MAX);
    for (i = 0; i < sphere_num; ++i) s += sphere_radius[i];
    return s / (double)sphere_num;
}

static double max_radius(void)
{
    int i;
    double m = 0.0;
    for (i = 0; i < sphere_num; ++i)
        if (sphere_radius[i] > m) m = sphere_radius[i];
    return m;
}

static void set_bond_demo(void)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        bond_kn[b] = KN_DEMO;
        bond_ks[b] = KS_DEMO;
        bond_ft[b] = FT_DEMO;
    }
}

static void damp_vel(double a)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        sphere_vx[i] *= a;
        sphere_vy[i] *= a;
        sphere_vz[i] *= a;
    }
}

static int count_broken(void)
{
    int b, n = 0;
    for (b = 0; b < bond_num; ++b)
        if (bond_active[b] == BOND_BROKEN) n++;
    return n;
}

static int any_nan(void)
{
    int i, b;
    for (i = 0; i < sphere_num; ++i) {
        if (!isfinite(sphere_x[i]) || !isfinite(sphere_y[i]) ||
            !isfinite(sphere_vx[i]))
            return 1;
    }
    for (b = 0; b < bond_num; ++b)
        if (!isfinite(bond_fn[b])) return 1;
    return 0;
}

/* Tip contact reference = (0,0). W = x-span of broken mids; D = -ymin. */
static void damage_bbox(double *W, double *D, int *n_br)
{
    int b, n = 0;
    double xmin = 0.0, xmax = 0.0, ymin = 0.0;
    int have = 0;
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        double xm, ym;
        if (bond_active[b] != BOND_BROKEN) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        xm = 0.5 * (sphere_x[a] + sphere_x[c]);
        ym = 0.5 * (sphere_y[a] + sphere_y[c]);
        if (!have) {
            xmin = xmax = xm;
            ymin = ym;
            have = 1;
        } else {
            if (xm < xmin) xmin = xm;
            if (xm > xmax) xmax = xm;
            if (ym < ymin) ymin = ym;
        }
        n++;
    }
    *n_br = n;
    *W = have ? (xmax - xmin) : 0.0;
    *D = have ? ((ymin < 0.0) ? -ymin : 0.0) : 0.0;
}

/* Detached: FREE, zero active bonds, |disp| > Rmean (from initial). */
static int count_detached(const double *x0, const double *y0, double Rmean)
{
    int i, b, n = 0;
    int *deg;
    if (sphere_num <= 0 || !x0 || !y0) return 0;
    deg = (int *)calloc((size_t)sphere_num, sizeof(int));
    if (!deg) return 0;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        deg[bond_sphereA[b]]++;
        deg[bond_sphereB[b]]++;
    }
    for (i = 0; i < sphere_num; ++i) {
        double dx, dy, d;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        if (deg[i] > 0) continue;
        dx = sphere_x[i] - x0[i];
        dy = sphere_y[i] - y0[i];
        d = sqrt(dx * dx + dy * dy);
        if (d > Rmean) n++;
    }
    free(deg);
    return n;
}

static int write_vtk(int step)
{
    char path[512];
    int rc = 0;
    snprintf(path, sizeof(path), "%s/vtk/spheres_%06d.vtk", OUT_ROOT, step);
    rc |= vtk_write_spheres(path);
    snprintf(path, sizeof(path), "%s/vtk/bonds_%06d.vtk", OUT_ROOT, step);
    rc |= vtk_write_bonds(path);
    snprintf(path, sizeof(path), "%s/vtk/broken_%06d.vtk", OUT_ROOT, step);
    rc |= vtk_write_broken_bonds(path);
    return rc;
}

int main(void)
{
    RectDensePackConfig pcfg;
    RectDensePackReport prep;
    BoundaryBC bc;
    PlateContact cutter;
    PlateContactPairs pairs;
    FILE *fc, *fb, *fe, *fl;
    char path[512];
    double *x0 = NULL, *y0 = NULL;
    double Rmean, Rmax_act, Fpeak = 0.0;
    double delta_first = -1.0, tip_first_x = 0.0, tip_first_y = 0.0;
    double W_damage = 0.0, D_damage = 0.0;
    double ymin_fix;
    int n_steps, step, i, n_broken = 0, n_br_bbox = 0, n_detached = 0;
    int first_id = -1, first_step = -1;
    int tip_first_id = -1, tip_first_step = -1;
    int fail = 0;
    int gate_pack = 0, gate_bond = 0, gate_engage = 0, gate_break = 0;
    int gate_nan = 1, gate_stop = 0;
    int n_fixed = 0;

    ensure_dirs();
    printf("[E3-REF] PureDEM rdense | same pack/mat/gap/load as E2 | OUT=%s\n",
           OUT_ROOT);
    printf("[E3-REF] identity: exploratory, not MultiFracS calibrated\n");

    if (prototype_initialize(8, 4, 2500, 16384) != 0)
        return 1;
    node_num = 0;
    tet_num = 0;
    bond_num = 0;
    sphere_num = 0;

    fill_pack_cfg(&pcfg);
    if (sphere_generate_rect_random_dense(&pcfg, &prep) != 0) {
        fprintf(stderr, "[E3-REF] rdense pack failed\n");
        prototype_finalize();
        return 2;
    }
    if (sphere_num > 0) gate_pack = 1;
    else fail = 1;

    Rmean = mean_radius();
    Rmax_act = max_radius();
    proto_sphere_radius = Rmean;
    proto_pack_spacing = 2.0 * Rmean;
    /* Locked: same as E2 — do not retune */
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 0.10 * Rmean;
    proto_bond_rcut = 2.0 * Rmax_act + proto_bond_gap_tol + 1.0e-4;
    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) {
        prototype_finalize();
        return 1;
    }
    set_bond_demo();
    if (bond_num > 0) gate_bond = 1;
    else fail = 1;

    x0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    y0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!x0 || !y0) {
        free(x0); free(y0);
        prototype_finalize();
        return 1;
    }
    for (i = 0; i < sphere_num; ++i) {
        x0[i] = sphere_x[i];
        y0[i] = sphere_y[i];
    }

    if (boundary_alloc(&bc, sphere_num) != 0) {
        free(x0); free(y0);
        prototype_finalize();
        return 1;
    }
    boundary_init_free_from_current(&bc);
    /* Bottom support: y near ymin (analog of E2 fixed FEM bottom). */
    ymin_fix = -H_BLOCK + 2.0 * Rmax_act;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_y[i] <= ymin_fix) {
            bc.kind[i] = BC_FIXED;
            n_fixed++;
        }
    }
    boundary_sync_motion_mode(&bc);
    boundary_apply(&bc, 0.0);

    memset(&cutter, 0, sizeof(cutter));
    cutter.name = "ConvexCutter";
    cutter.body_id = 6;
    cutter.normal_sign = -1;
    cutter.kn = KN_CONTACT;
    cutter.gap_tol = GAP_TOL_C;
    cutter.x_lo = -1.5 * RC;
    cutter.x_hi = 1.5 * RC;
    cutter.arc_cy0 = RC;
    plate_contact_set_convex_arc(&cutter, RC, ALPHA_RAD);
    plate_contact_set_ramp(&cutter, -DELTA_MAX, T_RAMP);
    plate_contact_reset(&cutter);

    proto_dt = DT;
    proto_time = 0.0;
    n_steps = (int)(T_RAMP / DT + 0.5) + N_HOLD;

    snprintf(path, sizeof(path), "%s/curve/force_penetration.csv", OUT_ROOT);
    fc = fopen(path, "w");
    snprintf(path, sizeof(path), "%s/curve/broken_ratio.csv", OUT_ROOT);
    fb = fopen(path, "w");
    snprintf(path, sizeof(path), "%s/events/bond_break.csv", OUT_ROOT);
    fe = fopen(path, "w");
    if (!fc || !fb || !fe) {
        boundary_free(&bc);
        free(x0); free(y0);
        prototype_finalize();
        return 1;
    }
    /* F_dem=F, F_fem=0 for force-path audit parity with E2 columns */
    fprintf(fc, "step,t,delta,tip_y,F,F_dem,F_fem,n_cd,n_cf,max_pen,n_broken\n");
    fprintf(fb, "step,t,delta,n_broken,broken_ratio\n");
    fprintf(fe, "step,bond_id,type,x_mid,y_mid,Fn\n");

    printf("[E3-REF] setup n=%d bonds=%d Rmean=%.4e gap_tol=%.4e fixed=%d\n",
           sphere_num, bond_num, Rmean, proto_bond_gap_tol, n_fixed);

    write_vtk(0);

    for (step = 0; step <= n_steps; ++step) {
        double t = (double)step * DT;
        double F, tip_y, bratio;
        int n_new, b;

        pairs.n = 0;
        plate_contact_advance(&cutter, t);
        tip_y = plate_contact_arc_cy(&cutter) - RC;

        sphere_clear_force();
        plate_contact_apply_to_dem(&cutter, &pairs);
        bond_compute_force();
        damp_vel(0.98);

        n_new = bond_check_break(step);
        if (n_new < 0) n_new = 0;
        if (any_nan()) {
            gate_nan = 0;
            fail = 1;
            fprintf(stderr, "[E3-REF] NaN at step %d\n", step);
            break;
        }

        for (b = 0; b < bond_num; ++b) {
            int a, c;
            double xm, ym;
            if (bond_break_step[b] != step) continue;
            a = bond_sphereA[b];
            c = bond_sphereB[b];
            xm = 0.5 * (sphere_x[a] + sphere_x[c]);
            ym = 0.5 * (sphere_y[a] + sphere_y[c]);
            fprintf(fe, "%d,%d,0,%.8e,%.8e,%.8e\n",
                    step, b, xm, ym, bond_fn[b]);
            if (first_id < 0) {
                first_id = b;
                first_step = step;
                delta_first = fabs(cutter.cur_offset);
            }
            if (tip_first_id < 0 && fabs(xm) <= 1.5 * RC && ym > -2.0 * RC) {
                tip_first_id = b;
                tip_first_step = step;
                tip_first_x = xm;
                tip_first_y = ym;
            }
        }

        dem_step();
        boundary_apply(&bc, DT);
        proto_time = t;

        F = plate_contact_reaction_total(&cutter);
        if (F > Fpeak) Fpeak = F;
        if (cutter.contacts_dem > 0 || F > 1.0e-3)
            gate_engage = 1;

        n_broken = count_broken();
        bratio = (bond_num > 0) ? (double)n_broken / (double)bond_num : 0.0;

        if (step % SAMPLE_EVERY == 0 || step == n_steps) {
            fprintf(fc, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,0.0,%d,0,%.8e,%d\n",
                    step, t, fabs(cutter.cur_offset), tip_y, F, F,
                    cutter.contacts_dem, cutter.max_pen_dem, n_broken);
            fprintf(fb, "%d,%.8e,%.8e,%d,%.8e\n",
                    step, t, fabs(cutter.cur_offset), n_broken, bratio);
        }
        if (step > 0 && (step % VTK_EVERY == 0 || step == n_steps))
            write_vtk(step);

        if (step % PRINT_EVERY == 0)
            printf("[E3-REF] step=%d delta=%.3e F=%.3e broken=%d\n",
                   step, fabs(cutter.cur_offset), F, n_broken);
    }

    if (n_broken > 0) gate_break = 1;
    else fail = 1;
    if (!gate_engage) fail = 1;
    if (!gate_nan) fail = 1;
    if (fabs(cutter.cur_offset + DELTA_MAX) <= 1.0e-9 ||
        fabs(fabs(cutter.cur_offset) - DELTA_MAX) <= 1.0e-9)
        gate_stop = 1;

    damage_bbox(&W_damage, &D_damage, &n_br_bbox);
    n_detached = count_detached(x0, y0, Rmean);

    fclose(fc);
    fclose(fb);
    fclose(fe);

    snprintf(path, sizeof(path), "%s/log/report.txt", OUT_ROOT);
    fl = fopen(path, "w");
    if (fl) {
        fprintf(fl, "identity,exploratory, not MultiFracS calibrated\n");
        fprintf(fl, "formal_acceptance,FORBIDDEN\n");
        fprintf(fl, "stage,E3_PureDEM_REF\n");
        fprintf(fl, "packing,rect_random_dense (same as E1-PACK/E2)\n");
        fprintf(fl, "seed,%u\n", SEED);
        fprintf(fl, "architecture,PureDEM_full_block\n");
        fprintf(fl, "n_spheres,%d\n", sphere_num);
        fprintf(fl, "n_fixed_bottom,%d\n", n_fixed);
        fprintf(fl, "bond_num,%d\n", bond_num);
        fprintf(fl, "gap_tol,%.6e\n", proto_bond_gap_tol);
        fprintf(fl, "kn_demo,%.6e\n", KN_DEMO);
        fprintf(fl, "Ft_demo,%.6e\n", FT_DEMO);
        fprintf(fl, "F_peak,%.6e\n", Fpeak);
        fprintf(fl, "n_broken,%d\n", n_broken);
        fprintf(fl, "first_break_id,%d\n", first_id);
        fprintf(fl, "first_break_step,%d\n", first_step);
        fprintf(fl, "delta_first,%.6e\n", delta_first);
        fprintf(fl, "tip_first_id,%d\n", tip_first_id);
        fprintf(fl, "tip_first_step,%d\n", tip_first_step);
        fprintf(fl, "tip_first_xy,%.6e,%.6e\n", tip_first_x, tip_first_y);
        fprintf(fl, "W_damage,%.6e\n", W_damage);
        fprintf(fl, "D_damage,%.6e\n", D_damage);
        fprintf(fl, "n_broken_bbox,%d\n", n_br_bbox);
        fprintf(fl, "n_detached,%d\n", n_detached);
        fprintf(fl, "gate_pack,%d\n", gate_pack);
        fprintf(fl, "gate_bond,%d\n", gate_bond);
        fprintf(fl, "gate_engage,%d\n", gate_engage);
        fprintf(fl, "gate_break,%d\n", gate_break);
        fprintf(fl, "gate_nan,%d\n", gate_nan);
        fprintf(fl, "gate_stop,%d\n", gate_stop);
        fprintf(fl, "verdict,%s\n",
                fail ? "exploratory_fail" : "exploratory_ok");
        fclose(fl);
    }

    snprintf(path, sizeof(path), "%s/log/verdict.txt", OUT_ROOT);
    fl = fopen(path, "w");
    if (fl) {
        fprintf(fl, "%s\n", fail ? "exploratory_fail" : "exploratory_ok");
        fclose(fl);
    }

    printf("[E3-REF] done verdict=%s Fpeak=%.3e broken=%d "
           "W=%.3e D=%.3e det=%d\n",
           fail ? "exploratory_fail" : "exploratory_ok",
           Fpeak, n_broken, W_damage, D_damage, n_detached);

    boundary_free(&bc);
    free(x0);
    free(y0);
    prototype_finalize();
    return fail ? 3 : 0;
}
