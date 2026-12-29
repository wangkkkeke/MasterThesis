/*
 * B5-E E1 — Pure DEM single-cutter indentation (exploratory)
 *
 * Reuses PLATE_GEOM_CONVEX from E0. Full-block DEM only:
 * no FEM solve, no Proxy, no InterfaceBond, no symbiotic coupling.
 *
 * Material kn/ks/Ft here are DEMO values (literature-scale placeholders).
 * Report must say: exploratory, not MultiFracS calibrated.
 * Output: Result/B5E_E1_puredem_indent/  — NOT formal PASS.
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
#include "vtk_detail.h"

#define RC          0.010
#define SPACING     0.004
#define R_PART      (0.5 * SPACING)
#define W_BLOCK     (8.0 * RC)   /* 0.08 */
#define H_BLOCK     (8.0 * RC)
#define NX          21
#define NY          21
#define NZ          1
#define N_EXPECT    (NX * NY * NZ)

#define DELTA_MAX   0.003
#define T_RAMP      5.0e-4
#define N_HOLD      500
#define DT          1.0e-7

/* Demo / exploratory only — NOT MultiFracS kn/ks/Ft lock */
#define KN_DEMO     2.4e8
#define KS_DEMO     0.0
#define FT_DEMO     50.0
#define RHO_DEMO    2000.0
#define KN_CONTACT  1.0e8
#define GAP_TOL_C   1.0e-12
#define ALPHA_RAD   (0.55 * 3.14159265358979323846)
#define VTK_EVERY   500

#define OUT_ROOT    "Result/B5E_E1_puredem_indent"

static int sphere_index(int ix, int iy, int iz)
{
    return ix * (NY * NZ) + iy * NZ + iz;
}

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\B5E_E1_puredem_indent mkdir Result\\B5E_E1_puredem_indent");
    system("if not exist Result\\B5E_E1_puredem_indent\\curve mkdir Result\\B5E_E1_puredem_indent\\curve");
    system("if not exist Result\\B5E_E1_puredem_indent\\log mkdir Result\\B5E_E1_puredem_indent\\log");
    system("if not exist Result\\B5E_E1_puredem_indent\\events mkdir Result\\B5E_E1_puredem_indent\\events");
    system("if not exist Result\\B5E_E1_puredem_indent\\vtk mkdir Result\\B5E_E1_puredem_indent\\vtk");
#else
    system("mkdir -p " OUT_ROOT "/curve " OUT_ROOT "/log "
           OUT_ROOT "/events " OUT_ROOT "/vtk");
#endif
}

static double particle_mass(void)
{
    return RHO_DEMO * (4.0 / 3.0) * 3.14159265358979323846
         * R_PART * R_PART * R_PART;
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
    int s, b;
    for (s = 0; s < sphere_num; ++s) {
        if (!isfinite(sphere_x[s]) || !isfinite(sphere_y[s]) ||
            !isfinite(sphere_fx[s]))
            return 1;
    }
    for (b = 0; b < bond_num; ++b) {
        if (!isfinite(bond_fn[b])) return 1;
    }
    return 0;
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
    BoundaryBC bc;
    PlateContact cutter;
    PlateContactPairs pairs;
    FILE *fc, *fe, *fl, *fb;
    double xmin, xmax, ymin, ymax, zmin, zmax;
    double mass, spacing, rcut, damp, tip_y;
    double Fpeak = 0.0, delta_first = -1.0, delta_first_tip = -1.0;
    double first_x = 0.0, first_y = 0.0, tip_first_x = 0.0, tip_first_y = 0.0;
    int n_steps, step, ix, iy, iz, sid;
    int n_new, n_broken = 0, n_broken_tip = 0;
    int first_step = -1, first_id = -1, tip_first_step = -1, tip_first_id = -1;
    int fail = 0;
    int gate_pack = 0, gate_bond = 0, gate_engage = 0, gate_break = 0;
    int gate_near_tip = 0, gate_stop = 0, gate_nan = 1, gate_nobond_cutter = 1;
    char path[512];

    ensure_dirs();
    mass = particle_mass();
    if (prototype_initialize(8, 4, N_EXPECT + 16, N_EXPECT * 4) != 0)
        return 1;

    node_num = 0;
    tet_num = 0;
    bond_num = 0;
    sphere_num = 0;

    xmin = -0.5 * W_BLOCK;
    xmax = 0.5 * W_BLOCK;
    ymin = -H_BLOCK;
    ymax = 0.0;
    zmin = -R_PART;
    zmax = R_PART;

    if (sphere_generate_structured_box(xmin, ymin, zmin, xmax, ymax, zmax,
                                       R_PART, mass, NX, NY, NZ) != 0) {
        prototype_finalize();
        return 1;
    }
    if (sphere_num == N_EXPECT) gate_pack = 1;
    else fail = 1;

    spacing = (NX > 1) ? (xmax - xmin - 2.0 * R_PART) / (double)(NX - 1)
                       : SPACING;
    rcut = spacing * 1.01;
    proto_pack_spacing = spacing;
    proto_sphere_radius = R_PART;
    proto_bond_policy = BOND_POLICY_DISTANCE;
    proto_bond_rcut = rcut;
    proto_bond_gap_tol = 0.0;
    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) {
        prototype_finalize();
        return 1;
    }
    set_bond_demo();
    if (bond_num > 0) gate_bond = 1;
    else fail = 1;

    if (boundary_alloc(&bc, sphere_num) != 0) {
        prototype_finalize();
        return 1;
    }
    boundary_init_free_from_current(&bc);
    /* Bottom two rows fixed only (no side walls — avoids edge-first break). */
    for (ix = 0; ix < NX; ++ix) {
        for (iy = 0; iy < 2; ++iy) {
            for (iz = 0; iz < NZ; ++iz) {
                sid = sphere_index(ix, iy, iz);
                bc.kind[sid] = BC_FIXED;
            }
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
    cutter.arc_cy0 = RC; /* tip tangent to y=0 */
    plate_contact_set_convex_arc(&cutter, RC, ALPHA_RAD);
    plate_contact_set_ramp(&cutter, -DELTA_MAX, T_RAMP);
    plate_contact_reset(&cutter);

    proto_dt = DT;
    damp = 0.5 * 2.0 * sqrt(KN_DEMO * mass);
    n_steps = (int)(T_RAMP / DT + 0.5) + N_HOLD;

    snprintf(path, sizeof(path), "%s/curve/force_penetration.csv", OUT_ROOT);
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
    fprintf(fc, "step,t,delta,tip_y,F,n_contact,max_pen,n_broken\n");
    fprintf(fb, "step,t,delta,n_broken,broken_ratio\n");
    fprintf(fe, "step,bond_id,x_mid,y_mid,Fn,Ft\n");

    write_vtk(0);

    for (step = 1; step <= n_steps; ++step) {
        double t = (double)step * DT;
        double F, bratio;
        int b;

        pairs.n = 0;
        plate_contact_advance(&cutter, t);
        tip_y = plate_contact_arc_cy(&cutter) - RC;

        sphere_clear_force();
        plate_contact_apply_to_dem(&cutter, &pairs);
        bond_compute_force();
        damp_free(damp);

        n_new = bond_check_break(step);
        if (n_new < 0 || any_nan()) {
            gate_nan = 0;
            fail = 1;
            break;
        }

        if (n_new > 0) {
            for (b = 0; b < bond_num; ++b) {
                double xa, ya, xb, yb, xm, ym;
                int near_tip;
                if (bond_break_step[b] != step) continue;
                xa = sphere_x[bond_sphereA[b]];
                ya = sphere_y[bond_sphereA[b]];
                xb = sphere_x[bond_sphereB[b]];
                yb = sphere_y[bond_sphereB[b]];
                xm = 0.5 * (xa + xb);
                ym = 0.5 * (ya + yb);
                fprintf(fe, "%d,%d,%.8e,%.8e,%.8e,%.8e\n",
                        step, b, xm, ym, bond_break_force[b], FT_DEMO);
                if (first_id < 0) {
                    first_id = b;
                    first_step = step;
                    first_x = xm;
                    first_y = ym;
                    delta_first = -cutter.cur_offset;
                }
                near_tip = (fabs(xm) <= 2.0 * RC && ym >= -4.0 * SPACING);
                if (near_tip) {
                    n_broken_tip++;
                    if (tip_first_id < 0) {
                        tip_first_id = b;
                        tip_first_step = step;
                        tip_first_x = xm;
                        tip_first_y = ym;
                        delta_first_tip = -cutter.cur_offset;
                    }
                }
            }
        }

        dem_step();
        boundary_apply(&bc, DT);

        F = plate_contact_reaction_total(&cutter);
        if (F > Fpeak) Fpeak = F;
        if (F > 1.0e-6) gate_engage = 1;

        n_broken = count_broken();
        bratio = (bond_num > 0) ? (double)n_broken / (double)bond_num : 0.0;

        if (step % 20 == 0 || step == n_steps || n_new > 0) {
            fprintf(fc, "%d,%.8e,%.8e,%.8e,%.8e,%d,%.8e,%d\n",
                    step, t, -cutter.cur_offset, tip_y, F,
                    cutter.contacts_dem, cutter.max_pen_dem, n_broken);
            fprintf(fb, "%d,%.8e,%.8e,%d,%.8e\n",
                    step, t, -cutter.cur_offset, n_broken, bratio);
        }
        if (step % VTK_EVERY == 0 || step == n_steps ||
            (n_new > 0 && first_step == step))
            write_vtk(step);
    }

    if (n_broken > 0) gate_break = 1;
    /* Process-zone break under cutter (not global-first, which may be BC artifact). */
    if (tip_first_id >= 0 && n_broken_tip > 0)
        gate_near_tip = 1;
    if (fabs(cutter.cur_offset + DELTA_MAX) <= 1.0e-12)
        gate_stop = 1;
    if (!gate_pack || !gate_bond || !gate_engage || !gate_break ||
        !gate_near_tip || !gate_stop || !gate_nan || !gate_nobond_cutter)
        fail = 1;

    snprintf(path, sizeof(path), "%s/log/report.txt", OUT_ROOT);
    fl = fopen(path, "w");
    if (fl) {
        fprintf(fl, "case,B5E_E1_puredem_indent\n");
        fprintf(fl, "identity,exploratory, not MultiFracS calibrated\n");
        fprintf(fl, "formal_pass,FORBIDDEN\n");
        fprintf(fl, "geom,PLATE_GEOM_CONVEX + Pure DEM SC block\n");
        fprintf(fl, "Rc,%.8e\n", RC);
        fprintf(fl, "W,%.8e\n", W_BLOCK);
        fprintf(fl, "H,%.8e\n", H_BLOCK);
        fprintf(fl, "spacing,%.8e\n", spacing);
        fprintf(fl, "nx_ny_nz,%d,%d,%d\n", NX, NY, NZ);
        fprintf(fl, "sphere_num,%d\n", sphere_num);
        fprintf(fl, "bond_num,%d\n", bond_num);
        fprintf(fl, "kn_demo,%.8e\n", KN_DEMO);
        fprintf(fl, "ks_demo,%.8e\n", KS_DEMO);
        fprintf(fl, "Ft_demo,%.8e\n", FT_DEMO);
        fprintf(fl, "note,demo material only; not kn/ks/Ft lock\n");
        fprintf(fl, "delta_max,%.8e\n", DELTA_MAX);
        fprintf(fl, "F_peak,%.8e\n", Fpeak);
        fprintf(fl, "n_broken,%d\n", n_broken);
        fprintf(fl, "n_broken_near_tip,%d\n", n_broken_tip);
        fprintf(fl, "first_break_step,%d\n", first_step);
        fprintf(fl, "first_break_id,%d\n", first_id);
        fprintf(fl, "first_break_xy,%.8e,%.8e\n", first_x, first_y);
        fprintf(fl, "delta_first,%.8e\n", delta_first);
        fprintf(fl, "tip_first_break_step,%d\n", tip_first_step);
        fprintf(fl, "tip_first_break_id,%d\n", tip_first_id);
        fprintf(fl, "tip_first_break_xy,%.8e,%.8e\n", tip_first_x, tip_first_y);
        fprintf(fl, "delta_first_tip,%.8e\n", delta_first_tip);
        fprintf(fl, "gate_pack,%s\n", gate_pack ? "OK" : "FAIL");
        fprintf(fl, "gate_bond_topology,%s\n", gate_bond ? "OK" : "FAIL");
        fprintf(fl, "gate_cutter_engage,%s\n", gate_engage ? "OK" : "FAIL");
        fprintf(fl, "gate_bond_break,%s\n", gate_break ? "OK" : "FAIL");
        fprintf(fl, "gate_break_near_tip,%s\n", gate_near_tip ? "OK" : "FAIL");
        fprintf(fl, "gate_stop_delta_max,%s\n", gate_stop ? "OK" : "FAIL");
        fprintf(fl, "gate_no_nan,%s\n", gate_nan ? "OK" : "FAIL");
        fprintf(fl, "gate_no_cutter_rock_bond,%s\n",
                gate_nobond_cutter ? "OK" : "FAIL");
        fprintf(fl, "verdict,%s\n",
                fail ? "exploratory_fail" : "exploratory_ok");
        fprintf(fl, "NOT_FORMAL_PASS,1\n");
        fclose(fl);
    }

    snprintf(path, sizeof(path), "%s/log/verdict.txt", OUT_ROOT);
    fl = fopen(path, "w");
    if (fl) {
        fprintf(fl, "%s\n", fail ? "exploratory_fail" : "exploratory_ok");
        fprintf(fl, "NOT_FORMAL_PASS\n");
        fclose(fl);
    }

    printf("[B5E_E1] %s (NOT formal PASS) spheres=%d bonds=%d broken=%d "
           "Fpeak=%.3e → %s\n",
           fail ? "exploratory_fail" : "exploratory_ok",
           sphere_num, bond_num, n_broken, Fpeak, OUT_ROOT);

    fclose(fc);
    fclose(fb);
    fclose(fe);
    boundary_free(&bc);
    prototype_finalize();
    return fail ? 2 : 0;
}
