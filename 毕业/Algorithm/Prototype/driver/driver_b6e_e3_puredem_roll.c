/*
 * B6-E E3 — Matched 3D PureDEM disc roll (exploratory compare pair for SYM-R3D)
 *
 * MATCHED to driver_b6e_e2_r3d_sym_roll.c (same rock block AABB, cutter, materials,
 * timing, seed, gap_tol). Full block = PureDEM; no FEM/Proxy.
 *
 * NOT Formal PASS / NOT <=20% gate.
 * Output: Result/B6E_E3_puredem_roll/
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

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include "proto_api.h"
#include "boundary.h"
#include "contact_disc.h"
#include "interaction_pp_law.h"
#include "sphere_pack_box_dense.h"
#include "vtk_detail.h"

/* --- MATCHED E3 / R3D (frozen) --- */
#define R_D         0.010
#define W_C         0.004
#define R_PART      (R_D / 8.0)
#define PHI_TARGET  0.50
#define PACK_SEED   20260827u

#define L_POCKET    0.048
#define L_FEM       0.064
#define H_FEM       0.036
#define W_FEM       0.028

#define P_PEN       0.003
#define V_ROLL      5.0
#define T_PEN       2.0e-4
#define T_ROLL      2.0e-3
#define DT          1.0e-7
#define VTK_EVERY   500
#define SAMPLE_EVERY 100
#define PRINT_EVERY 2000

#define KN_DEMO     2.4e8
#define KS_DEMO     0.0
#define FT_DEMO     50.0
#define RHO         2000.0
#define KN_CONTACT  1.0e8
#define GAP_TOL_C   1.0e-12
#define DAMP_ALPHA  0.98

#define OUT_ROOT    "Result/B6E_E3_puredem_roll"

typedef struct {
    double x, y, z, theta, V, omega, R_roll;
} DiscState;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\B6E_E3_puredem_roll mkdir Result\\B6E_E3_puredem_roll");
    system("if not exist Result\\B6E_E3_puredem_roll\\curve mkdir Result\\B6E_E3_puredem_roll\\curve");
    system("if not exist Result\\B6E_E3_puredem_roll\\log mkdir Result\\B6E_E3_puredem_roll\\log");
    system("if not exist Result\\B6E_E3_puredem_roll\\events mkdir Result\\B6E_E3_puredem_roll\\events");
    system("if not exist Result\\B6E_E3_puredem_roll\\vtk mkdir Result\\B6E_E3_puredem_roll\\vtk");
#else
    system("mkdir -p " OUT_ROOT "/curve " OUT_ROOT "/log "
           OUT_ROOT "/events " OUT_ROOT "/vtk");
#endif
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

static void damp_free_vel(double a)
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
    int i;
    for (i = 0; i < sphere_num; ++i) {
        if (!isfinite(sphere_x[i]) || !isfinite(sphere_y[i]) ||
            !isfinite(sphere_z[i]))
            return 1;
    }
    return 0;
}

static void disc_sync_from_time(DiscState *d, double t)
{
    double pen;
    if (t <= T_PEN) {
        pen = P_PEN * (t / T_PEN);
        d->V = 0.0;
        d->omega = 0.0;
        d->y = R_D - pen;
    } else {
        pen = P_PEN;
        d->y = R_D - pen;
        d->V = V_ROLL;
        d->omega = V_ROLL / R_D;
        d->R_roll = R_D;
    }
}

static int write_disc_vtk(const char *path, const DiscState *d)
{
    FILE *fp;
    int i, n = 36;
    double z0 = -0.5 * W_C, z1 = 0.5 * W_C;
    double c = cos(d->theta), s = sin(d->theta);
    fp = fopen(path, "w");
    if (!fp) return -1;
    fprintf(fp, "# vtk DataFile Version 3.0\nB6-E3 PureDEM disc\nASCII\nDATASET POLYDATA\n");
    fprintf(fp, "POINTS %d double\n", 2 * n + 1);
    for (i = 0; i < n; ++i) {
        double a = 2.0 * M_PI * (double)i / (double)n;
        double xb = R_D * cos(a), yb = R_D * sin(a);
        double xr = c * xb - s * yb, yr = s * xb + c * yb;
        fprintf(fp, "%.8e %.8e %.8e\n", d->x + xr, d->y + yr, d->z + z0);
    }
    for (i = 0; i < n; ++i) {
        double a = 2.0 * M_PI * (double)i / (double)n;
        double xb = R_D * cos(a), yb = R_D * sin(a);
        double xr = c * xb - s * yb, yr = s * xb + c * yb;
        fprintf(fp, "%.8e %.8e %.8e\n", d->x + xr, d->y + yr, d->z + z1);
    }
    fprintf(fp, "%.8e %.8e %.8e\n", d->x, d->y, d->z);
    fprintf(fp, "POLYGONS %d %d\n", n, n * 5);
    for (i = 0; i < n; ++i) {
        int j = (i + 1) % n;
        fprintf(fp, "4 %d %d %d %d\n", i, j, n + j, n + i);
    }
    fclose(fp);
    return 0;
}

static double *g_sx0, *g_sy0, *g_sz0;

static void e3_vtk_dump(int step, const DiscState *d)
{
    char path[512];
    vtk_set_detach_u_frac(0.5);
    if (g_sx0 && g_sy0 && g_sz0)
        vtk_set_sphere_ref(g_sx0, g_sy0, g_sz0, NULL);
    snprintf(path, sizeof(path), "%s/vtk/Particle_step_%06d.vtk", OUT_ROOT, step);
    vtk_write_spheres(path);
    snprintf(path, sizeof(path), "%s/vtk/Bond_step_%06d.vtk", OUT_ROOT, step);
    vtk_write_bonds(path);
    snprintf(path, sizeof(path), "%s/vtk/Crack_step_%06d.vtk", OUT_ROOT, step);
    vtk_write_broken_bonds(path);
    snprintf(path, sizeof(path), "%s/vtk/Disc_step_%06d.vtk", OUT_ROOT, step);
    write_disc_vtk(path, d);
}

int main(void)
{
    BoundaryBC bc;
    DiscState disc;
    DiscContact cutter;
    BoxDensePackConfig pcfg;
    BoxDensePackReport prep;
    FILE *fc, *fe, *fl, *fb;
    char path[512];
    double xmin, xmax, ymin, ymax, zmin, zmax;
    double R_act, y_fix, V_sphere;
    double Fpeak = 0.0;
    int n_steps, step, i;
    int need_s, need_b;
    int first_step = -1, first_id = -1;
    int fail = 0;
    int gate_pack = 0, gate_bond = 0, gate_engage = 0, gate_break = 0;
    int gate_nan = 1, gate_slip = 1, gate_roll_cut = 0;
    int n_roll_contact = 0, broken0;

    ensure_dirs();
    printf("[B6-E3] Matched 3D PureDEM vs SYM-R3D | OUT=%s\n", OUT_ROOT);

    xmin = -0.5 * L_FEM;
    xmax = 0.5 * L_FEM;
    ymin = -H_FEM;
    ymax = 0.0;
    zmin = -0.5 * W_FEM;
    zmax = 0.5 * W_FEM;

    V_sphere = (4.0 / 3.0) * M_PI * R_PART * R_PART * R_PART;
    need_s = (int)floor(PHI_TARGET * L_FEM * H_FEM * W_FEM / V_sphere + 0.5) + 512;
    if (need_s < 8192) need_s = 8192;
    need_b = need_s * 16;
    if (prototype_initialize(8, 4, need_s, need_b) != 0)
        return 1;

    node_num = 0;
    tet_num = 0;
    bond_num = 0;
    sphere_num = 0;

    memset(&pcfg, 0, sizeof(pcfg));
    pcfg.xmin = xmin;
    pcfg.xmax = xmax;
    pcfg.ymin = ymin;
    pcfg.ymax = ymax;
    pcfg.zmin = zmin;
    pcfg.zmax = zmax;
    pcfg.R = R_PART;
    pcfg.rho = RHO;
    pcfg.phi_target = PHI_TARGET;
    pcfg.seed = PACK_SEED;
    pcfg.R_start_frac = 0.35;
    pcfg.dR_frac = 0.02;
    pcfg.max_stage = 80;
    pcfg.iter_per_stage = 80;
    pcfg.push_frac = 0.52;

    if (sphere_generate_box_random_dense(&pcfg, &prep) != 0) {
        fprintf(stderr, "[B6-E3] pack failed\n");
        prototype_finalize();
        return 1;
    }
    R_act = prep.R;
    for (i = 0; i < sphere_num; ++i) {
        sphere_mass[i] = RHO * (4.0 / 3.0) * M_PI *
                         sphere_radius[i] * sphere_radius[i] * sphere_radius[i];
    }
    if (prep.overlap_pairs == 0 && sphere_num > 0) gate_pack = 1;
    else fail = 1;

    proto_pack_spacing = 2.0 * R_act;
    proto_sphere_radius = R_act;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 0.10 * R_act;
    proto_bond_rcut = 2.0 * R_act + proto_bond_gap_tol + 1.0e-4;
    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) {
        prototype_finalize();
        return 1;
    }
    set_bond_demo();
    broken0 = count_broken();
    if (bond_num > 0) gate_bond = 1;
    else fail = 1;

    proto_pp_interaction_law = PP_LAW_CONTACT_PLUS_BOND;
    proto_pp_contact_kn = KN_DEMO;
    proto_pp_skip_active_bond = 1;

    if (boundary_alloc(&bc, sphere_num) != 0) {
        prototype_finalize();
        return 1;
    }
    boundary_init_free_from_current(&bc);
    y_fix = ymin + 3.0 * R_act;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_y[i] <= y_fix)
            bc.kind[i] = BC_FIXED;
    }
    boundary_sync_motion_mode(&bc);
    boundary_apply(&bc, 0.0);

    memset(&disc, 0, sizeof(disc));
    disc.x = -0.5 * L_POCKET + R_D;
    disc.y = R_D;
    disc.z = 0.0;
    disc.R_roll = R_D;
    memset(&cutter, 0, sizeof(cutter));
    cutter.R_d = R_D;
    cutter.W_c = W_C;
    cutter.kn = KN_CONTACT;
    cutter.gap_tol = GAP_TOL_C;

    g_sx0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_sy0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_sz0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!g_sx0 || !g_sy0 || !g_sz0) {
        boundary_free(&bc);
        prototype_finalize();
        return 1;
    }
    for (i = 0; i < sphere_num; ++i) {
        g_sx0[i] = sphere_x[i];
        g_sy0[i] = sphere_y[i];
        g_sz0[i] = sphere_z[i];
    }

    proto_dt = DT;
    n_steps = (int)((T_PEN + T_ROLL) / DT + 0.5);

    snprintf(path, sizeof(path), "%s/curve/force_path.csv", OUT_ROOT);
    fc = fopen(path, "w");
    snprintf(path, sizeof(path), "%s/curve/broken_ratio.csv", OUT_ROOT);
    fb = fopen(path, "w");
    snprintf(path, sizeof(path), "%s/events/bond_break.csv", OUT_ROOT);
    fe = fopen(path, "w");
    if (!fc || !fb || !fe) {
        boundary_free(&bc);
        prototype_finalize();
        return 1;
    }
    /* Same header as SYM-R3D for E3 compare */
    fprintf(fc, "step,t,x,theta,V,omega,slip,Fn,Fr,Fs,F,n_cd,n_broken\n");
    fprintf(fb, "step,t,x,n_broken,broken_ratio\n");
    fprintf(fe, "step,bond_id,x_mid,y_mid,z_mid,Fn\n");

    printf("[B6-E3] n=%d bonds=%d block=%gx%gx%g phi=%.3f\n",
           sphere_num, bond_num, L_FEM, H_FEM, W_FEM, prep.phi_solid);

    e3_vtk_dump(0, &disc);

    for (step = 0; step <= n_steps; ++step) {
        double t = (double)step * DT;
        double F, slip, bratio, vmax;
        int n_new, b;

        disc_sync_from_time(&disc, t);
        if (t > T_PEN && disc.V > 0.0) {
            disc.x += disc.V * DT;
            disc.theta += disc.omega * DT;
        }

        vmax = fabs(disc.V) > 1e-30 ? fabs(disc.V) : 1.0;
        slip = fabs(disc.V - disc.omega * disc.R_roll) / vmax;
        if (t > T_PEN && slip > 1e-12) gate_slip = 0;

        cutter.cx = disc.x;
        cutter.cy = disc.y;
        cutter.cz = disc.z;
        cutter.theta = disc.theta;

        sphere_clear_force();
        disc_contact_apply_to_dem(&cutter);
        bond_compute_force();
        pp_contact_compute_force();
        damp_free_vel(DAMP_ALPHA);

        n_new = bond_check_break(step);
        if (n_new < 0 || any_nan()) {
            gate_nan = 0;
            fail = 1;
            break;
        }

        for (b = 0; b < bond_num; ++b) {
            int a, c;
            if (bond_break_step[b] != step) continue;
            a = bond_sphereA[b];
            c = bond_sphereB[b];
            fprintf(fe, "%d,%d,%.8e,%.8e,%.8e,%.8e\n",
                    step, b,
                    0.5 * (sphere_x[a] + sphere_x[c]),
                    0.5 * (sphere_y[a] + sphere_y[c]),
                    0.5 * (sphere_z[a] + sphere_z[c]),
                    bond_fn[b]);
            if (first_id < 0) {
                first_id = b;
                first_step = step;
            }
        }

        dem_step();
        boundary_apply(&bc, DT);

        if (t > T_PEN && cutter.contacts > 0) n_roll_contact++;

        F = cutter.reaction;
        if (F > Fpeak) Fpeak = F;
        if (cutter.contacts > 0 || F > 1e-3) gate_engage = 1;

        if (step % SAMPLE_EVERY == 0 || step == n_steps) {
            bratio = (bond_num > 0)
                ? (double)count_broken() / (double)bond_num : 0.0;
            fprintf(fc, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                    "%.8e,%.8e,%.8e,%.8e,%d,%d\n",
                    step, t, disc.x, disc.theta,
                    disc.V, disc.omega, slip,
                    cutter.Fn, cutter.Fr, cutter.Fs, F,
                    cutter.contacts, count_broken());
            fprintf(fb, "%d,%.8e,%.8e,%d,%.8e\n",
                    step, t, disc.x, count_broken(), bratio);
        }

        if (step > 0 && step % VTK_EVERY == 0)
            e3_vtk_dump(step, &disc);
        if (step % PRINT_EVERY == 0)
            printf("[B6-E3] step=%d x=%.3e F=%.3e broken=%d cd=%d\n",
                   step, disc.x, F, count_broken(), cutter.contacts);
    }

    if (count_broken() > broken0) gate_break = 1;
    else fail = 1;
    if (!gate_engage) fail = 1;
    if (n_roll_contact > 0) gate_roll_cut = 1;
    else fail = 1;
    if (!gate_pack || !gate_bond || !gate_nan || !gate_slip) fail = 1;

    e3_vtk_dump(n_steps, &disc);
    fclose(fc);
    fclose(fb);
    fclose(fe);

    snprintf(path, sizeof(path), "%s/log/report.txt", OUT_ROOT);
    fl = fopen(path, "w");
    if (fl) {
        fprintf(fl, "identity,exploratory, not MultiFracS calibrated\n");
        fprintf(fl, "stage,B6E_E3_puredem_roll\n");
        fprintf(fl, "matched_to,B6E_E2_R3D_sym_roll\n");
        fprintf(fl, "domain,full_block_PureDEM\n");
        fprintf(fl, "block_L,%.6e\n", L_FEM);
        fprintf(fl, "block_H,%.6e\n", H_FEM);
        fprintf(fl, "block_W,%.6e\n", W_FEM);
        fprintf(fl, "packing,box_random_dense_mono\n");
        fprintf(fl, "pack_seed,%u\n", PACK_SEED);
        fprintf(fl, "R_d,%.6e\n", R_D);
        fprintf(fl, "R_p,%.6e\n", R_act);
        fprintf(fl, "phi_solid,%.6e\n", prep.phi_solid);
        fprintf(fl, "n_spheres,%d\n", sphere_num);
        fprintf(fl, "bond_num,%d\n", bond_num);
        fprintf(fl, "broken0,%d\n", broken0);
        fprintf(fl, "broken_end,%d\n", count_broken());
        fprintf(fl, "F_peak,%.6e\n", Fpeak);
        fprintf(fl, "first_break_step,%d\n", first_step);
        fprintf(fl, "n_roll_contact_steps,%d\n", n_roll_contact);
        fprintf(fl, "gate_pack,%d\n", gate_pack);
        fprintf(fl, "gate_bond,%d\n", gate_bond);
        fprintf(fl, "gate_engage,%d\n", gate_engage);
        fprintf(fl, "gate_break,%d\n", gate_break);
        fprintf(fl, "gate_roll_cut,%d\n", gate_roll_cut);
        fprintf(fl, "gate_slip,%d\n", gate_slip);
        fprintf(fl, "gate_nan,%d\n", gate_nan);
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

    printf("[B6-E3] done verdict=%s broken=%d Fpeak=%.3e OUT=%s\n",
           fail ? "exploratory_fail" : "exploratory_ok",
           count_broken(), Fpeak, OUT_ROOT);

    free(g_sx0); free(g_sy0); free(g_sz0);
    boundary_free(&bc);
    prototype_finalize();
    return fail ? 1 : 0;
}
