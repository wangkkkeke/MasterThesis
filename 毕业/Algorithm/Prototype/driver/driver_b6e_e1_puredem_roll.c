/*
 * B6-E E1 — 3D Pure DEM disc cutter rolling rock breakage (exploratory)
 *
 * E1-FIX (2026-08-27): packing SC → box_random_dense; R_p → R_d/8.
 *   (库内 3D pack API 为单分散随机致密；已消除 SC 晶格。)
 * Scheme A: V = omega * R_d, R_roll = R_d (fixed).
 * No FEM / Proxy / InterfaceBond. NOT formal PASS.
 * Output: Result/B6E_E1_puredem_roll/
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

#define R_D         0.010
#define W_C         0.004
/* E1-FIX: smaller particles for tip resolution (R_d / 8) */
#define R_PART      (R_D / 8.0)   /* 0.00125 */
#define PHI_TARGET  0.50
#define PACK_SEED   20260827u

#define L_BLOCK     0.048   /* x rolling length */
#define H_BLOCK     0.028   /* y depth below y=0 */
#define W_BLOCK     0.016   /* z width */

#define P_PEN       0.003
#define V_ROLL      5.0            /* m/s — frozen relation V=ω·R_d */
#define T_PEN       2.0e-4
#define T_ROLL      4.0e-3         /* travel ≈ 20 mm */
#define DT          1.0e-7
#define VTK_EVERY   500
#define SAMPLE_EVERY 100

#define KN_DEMO     2.4e8
#define KS_DEMO     0.0
#define FT_DEMO     50.0
#define RHO_DEMO    2000.0
#define KN_CONTACT  1.0e8
#define KN_PP       2.4e8
#define GAP_TOL_C   1.0e-12

#define OUT_ROOT    "Result/B6E_E1_puredem_roll"

typedef struct {
    double x, y, z;
    double theta;
    double V;
    double omega;
    double R_roll;
} DiscState;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\B6E_E1_puredem_roll mkdir Result\\B6E_E1_puredem_roll");
    system("if not exist Result\\B6E_E1_puredem_roll\\curve mkdir Result\\B6E_E1_puredem_roll\\curve");
    system("if not exist Result\\B6E_E1_puredem_roll\\log mkdir Result\\B6E_E1_puredem_roll\\log");
    system("if not exist Result\\B6E_E1_puredem_roll\\events mkdir Result\\B6E_E1_puredem_roll\\events");
    system("if not exist Result\\B6E_E1_puredem_roll\\vtk mkdir Result\\B6E_E1_puredem_roll\\vtk");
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

static void damp_free(double alpha)
{
    int s;
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        sphere_fx[s] -= alpha * sphere_mass[s] * sphere_vx[s];
        sphere_fy[s] -= alpha * sphere_mass[s] * sphere_vy[s];
        sphere_fz[s] -= alpha * sphere_mass[s] * sphere_vz[s];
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
    int s;
    for (s = 0; s < sphere_num; ++s) {
        if (!isfinite(sphere_x[s]) || !isfinite(sphere_y[s]) ||
            !isfinite(sphere_z[s]) || !isfinite(sphere_fx[s]))
            return 1;
    }
    return 0;
}

static void disc_init(DiscState *d, double x0)
{
    d->R_roll = R_D;
    d->V = 0.0;
    d->omega = 0.0;
    d->x = x0;
    d->y = R_D;
    d->z = 0.0;
    d->theta = 0.0;
}

static void disc_set_pose(DiscState *d, double t)
{
    double pen;
    if (t <= T_PEN) {
        pen = P_PEN * (t / T_PEN);
        d->V = 0.0;
        d->omega = 0.0;
        d->y = R_D - pen;
        return;
    }
    pen = P_PEN;
    d->y = R_D - pen;
    d->V = V_ROLL;
    d->omega = V_ROLL / R_D;
    d->R_roll = R_D;
}

static void disc_advance_roll(DiscState *d, double dt)
{
    if (d->V == 0.0) return;
    d->x += d->V * dt;
    d->theta += d->omega * dt;
}

static int write_disc_vtk(const char *path, const DiscState *d)
{
    FILE *fp;
    int i, n = 36;
    int npts = 2 * n + 1;
    double z0 = -0.5 * W_C, z1 = 0.5 * W_C;
    double c = cos(d->theta), s = sin(d->theta);

    fp = fopen(path, "w");
    if (!fp) return -1;
    fprintf(fp, "# vtk DataFile Version 3.0\n");
    fprintf(fp, "B6-E1 disc\nASCII\nDATASET POLYDATA\n");
    fprintf(fp, "POINTS %d double\n", npts);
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

static int write_vtk(int step, const DiscState *d)
{
    char path[512];
    int rc = 0;
    snprintf(path, sizeof(path), "%s/vtk/Particle_step_%06d.vtk", OUT_ROOT, step);
    rc |= vtk_write_spheres(path);
    snprintf(path, sizeof(path), "%s/vtk/Bond_step_%06d.vtk", OUT_ROOT, step);
    rc |= vtk_write_bonds(path);
    snprintf(path, sizeof(path), "%s/vtk/Crack_step_%06d.vtk", OUT_ROOT, step);
    rc |= vtk_write_broken_bonds(path);
    snprintf(path, sizeof(path), "%s/vtk/Disc_step_%06d.vtk", OUT_ROOT, step);
    rc |= write_disc_vtk(path, d);
    return rc;
}

int main(void)
{
    BoundaryBC bc;
    DiscState disc;
    DiscContact cutter;
    BoxDensePackConfig pcfg;
    BoxDensePackReport prep;
    FILE *fc, *fe, *fl, *fb;
    double xmin, xmax, ymin, ymax, zmin, zmax;
    double mass, damp, R_act, y_fix;
    double Fpeak = 0.0;
    double V_sphere;
    int n_steps_pen, n_steps_roll, n_steps, step;
    int need_s, need_b, i;
    int n_new, first_step = -1, first_id = -1;
    int fail = 0;
    int gate_pack = 0, gate_bond = 0, gate_engage = 0, gate_break = 0;
    int gate_nan = 1, gate_slip = 1, gate_roll_cut = 0;
    int n_roll_contact = 0;
    char path[512];

    ensure_dirs();

    xmin = -0.5 * L_BLOCK;
    xmax = 0.5 * L_BLOCK;
    ymin = -H_BLOCK;
    ymax = 0.0;
    zmin = -0.5 * W_BLOCK;
    zmax = 0.5 * W_BLOCK;

    V_sphere = (4.0 / 3.0) * M_PI * R_PART * R_PART * R_PART;
    need_s = (int)floor(PHI_TARGET * L_BLOCK * H_BLOCK * W_BLOCK / V_sphere + 0.5) + 256;
    if (need_s < 2048) need_s = 2048;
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
    pcfg.rho = RHO_DEMO;
    pcfg.phi_target = PHI_TARGET;
    pcfg.seed = PACK_SEED;
    pcfg.sep_eps = 0.0;
    pcfg.R_start_frac = 0.35;
    pcfg.dR_frac = 0.02;
    pcfg.max_stage = 80;
    pcfg.iter_per_stage = 80;
    pcfg.push_frac = 0.52;

    if (sphere_generate_box_random_dense(&pcfg, &prep) != 0) {
        fprintf(stderr, "[B6-E1] box_random_dense failed\n");
        prototype_finalize();
        return 1;
    }
    R_act = prep.R;
    mass = RHO_DEMO * (4.0 / 3.0) * M_PI * R_act * R_act * R_act;
    for (i = 0; i < sphere_num; ++i) {
        sphere_mass[i] = mass;
        sphere_radius[i] = R_act;
    }
    if (prep.overlap_pairs == 0 && sphere_num > 0) gate_pack = 1;
    else fail = 1;

    proto_pack_spacing = 2.0 * R_act;
    proto_sphere_radius = R_act;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 0.10 * R_act;
    proto_bond_rcut = 2.2 * R_act;
    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) {
        prototype_finalize();
        return 1;
    }
    set_bond_demo();
    if (bond_num > 0) gate_bond = 1;
    else fail = 1;

    proto_pp_contact_kn = KN_PP;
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

    disc_init(&disc, xmin + R_D);
    memset(&cutter, 0, sizeof(cutter));
    cutter.R_d = R_D;
    cutter.W_c = W_C;
    cutter.kn = KN_CONTACT;
    cutter.gap_tol = GAP_TOL_C;

    proto_dt = DT;
    damp = 0.5 * 2.0 * sqrt(KN_DEMO * mass);
    n_steps_pen = (int)(T_PEN / DT + 0.5);
    n_steps_roll = (int)(T_ROLL / DT + 0.5);
    n_steps = n_steps_pen + n_steps_roll;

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
    fprintf(fc, "step,t,x,y,theta,V,omega,R_roll,slip,Fn,Fr,Fs,F,n_cd,max_pen,n_broken\n");
    fprintf(fb, "step,t,x,n_broken,broken_ratio\n");
    fprintf(fe, "step,bond_id,x_mid,y_mid,z_mid,Fn\n");

    printf("[B6-E1-FIX] box_random_dense n=%d bonds=%d R=%.4e "
           "Rd/Rp=%.1f phi=%.3f ov=%d\n",
           sphere_num, bond_num, R_act, R_D / R_act, prep.phi_solid,
           prep.overlap_pairs);

    write_vtk(0, &disc);

    for (step = 1; step <= n_steps; ++step) {
        double t = (double)step * DT;
        double F, slip, bratio, vmax;
        int b;

        disc_set_pose(&disc, t);
        if (t > T_PEN)
            disc_advance_roll(&disc, DT);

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
        damp_free(damp);

        n_new = bond_check_break(step);
        if (n_new < 0 || any_nan()) {
            gate_nan = 0;
            fail = 1;
            break;
        }

        if (n_new > 0) {
            for (b = 0; b < bond_num; ++b) {
                double xm, ym, zm;
                int a, c;
                if (bond_break_step[b] != step) continue;
                a = bond_sphereA[b];
                c = bond_sphereB[b];
                xm = 0.5 * (sphere_x[a] + sphere_x[c]);
                ym = 0.5 * (sphere_y[a] + sphere_y[c]);
                zm = 0.5 * (sphere_z[a] + sphere_z[c]);
                fprintf(fe, "%d,%d,%.8e,%.8e,%.8e,%.8e\n",
                        step, b, xm, ym, zm, bond_fn[b]);
                if (first_id < 0) {
                    first_id = b;
                    first_step = step;
                }
            }
        }

        dem_step();
        boundary_apply(&bc, DT);

        if (t > T_PEN && cutter.contacts > 0)
            n_roll_contact++;

        F = cutter.reaction;
        if (F > Fpeak) Fpeak = F;
        if (cutter.contacts > 0 || F > 1e-3) gate_engage = 1;

        if (step % SAMPLE_EVERY == 0 || step == n_steps) {
            bratio = (bond_num > 0)
                ? (double)count_broken() / (double)bond_num : 0.0;
            fprintf(fc,
                    "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                    "%.8e,%.8e,%.8e,%.8e,%d,%.8e,%d\n",
                    step, t, disc.x, disc.y, disc.theta,
                    disc.V, disc.omega, disc.R_roll, slip,
                    cutter.Fn, cutter.Fr, cutter.Fs, F,
                    cutter.contacts, cutter.max_pen, count_broken());
            fprintf(fb, "%d,%.8e,%.8e,%d,%.8e\n",
                    step, t, disc.x, count_broken(), bratio);
        }

        if (step % VTK_EVERY == 0 || step == n_steps)
            write_vtk(step, &disc);

        if (step % 2000 == 0)
            printf("[B6-E1] step=%d x=%.3e F=%.3e broken=%d cd=%d\n",
                   step, disc.x, F, count_broken(), cutter.contacts);
    }

    if (count_broken() > 0) gate_break = 1;
    else fail = 1;
    if (!gate_engage) fail = 1;
    if (n_roll_contact > 0) gate_roll_cut = 1;
    else fail = 1;
    if (!gate_pack || !gate_bond || !gate_nan || !gate_slip) fail = 1;

    fclose(fc);
    fclose(fb);
    fclose(fe);

    snprintf(path, sizeof(path), "%s/log/report.txt", OUT_ROOT);
    fl = fopen(path, "w");
    if (fl) {
        fprintf(fl, "identity,exploratory, not MultiFracS calibrated\n");
        fprintf(fl, "stage,B6E_E1_puredem_roll\n");
        fprintf(fl, "e1_fix,packing_SC_to_box_random_dense + R_smaller\n");
        fprintf(fl, "packing,box_random_dense_mono\n");
        fprintf(fl, "packing_note,3D poly API not in tree; mono random removes SC lattice\n");
        fprintf(fl, "scheme,A_forced_pure_roll\n");
        fprintf(fl, "R_d,%.6e\n", R_D);
        fprintf(fl, "R_p,%.6e\n", R_act);
        fprintf(fl, "Rd_over_Rp,%.6e\n", R_D / R_act);
        fprintf(fl, "R_roll,%.6e\n", R_D);
        fprintf(fl, "phi_solid,%.6e\n", prep.phi_solid);
        fprintf(fl, "phi_target,%.6e\n", PHI_TARGET);
        fprintf(fl, "pack_seed,%u\n", PACK_SEED);
        fprintf(fl, "overlap_pairs,%d\n", prep.overlap_pairs);
        fprintf(fl, "n_spheres,%d\n", sphere_num);
        fprintf(fl, "bond_num,%d\n", bond_num);
        fprintf(fl, "broken_end,%d\n", count_broken());
        fprintf(fl, "F_peak,%.6e\n", Fpeak);
        fprintf(fl, "first_break_step,%d\n", first_step);
        fprintf(fl, "first_break_id,%d\n", first_id);
        fprintf(fl, "x_end,%.6e\n", disc.x);
        fprintf(fl, "theta_end,%.6e\n", disc.theta);
        fprintf(fl, "n_roll_contact_steps,%d\n", n_roll_contact);
        fprintf(fl, "gate_roll_cut,%d\n", gate_roll_cut);
        fprintf(fl, "gate_pack,%d\n", gate_pack);
        fprintf(fl, "gate_bond,%d\n", gate_bond);
        fprintf(fl, "gate_engage,%d\n", gate_engage);
        fprintf(fl, "gate_break,%d\n", gate_break);
        fprintf(fl, "gate_slip,%d\n", gate_slip);
        fprintf(fl, "gate_nan,%d\n", gate_nan);
        fprintf(fl, "verdict,%s\n",
                fail ? "exploratory_fail" : "exploratory_ok");
        fclose(fl);
    }

    snprintf(path, sizeof(path), "%s/log/vtk_paraview.txt", OUT_ROOT);
    fl = fopen(path, "w");
    if (fl) {
        fprintf(fl, "B6-E1-FIX ParaView\n");
        fprintf(fl, "primary: Disc + Particle + Crack\n");
        fprintf(fl, "check: continuous contact, groove, debris detach\n");
        fprintf(fl, "packing: 3D box_random_dense (mono), R_d/R_p~8\n");
        fprintf(fl, "FEM: none (PureDEM)\n");
        fclose(fl);
    }

    snprintf(path, sizeof(path), "%s/log/verdict.txt", OUT_ROOT);
    fl = fopen(path, "w");
    if (fl) {
        fprintf(fl, "%s\n", fail ? "exploratory_fail" : "exploratory_ok");
        fclose(fl);
    }

    printf("[B6-E1-FIX] done verdict=%s broken=%d Fpeak=%.3e "
           "roll_cd_steps=%d OUT=%s\n",
           fail ? "exploratory_fail" : "exploratory_ok",
           count_broken(), Fpeak, n_roll_contact, OUT_ROOT);

    boundary_free(&bc);
    prototype_finalize();
    return fail ? 1 : 0;
}
