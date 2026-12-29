/*
 * B5-E E0 — Convex rigid cutter Contact probe (exploratory only)
 *
 * Scope: prove PLATE_GEOM_CONVEX (pen = Rc - d) as a rigid contact body.
 * No FEM solve, no DEM, no Bond, no symbiotic coupling.
 * Not MultiFracS kn/ks/Ft calibration. Not formal B5 PASS.
 *
 * Output: Result/B5E_E0_convex_contact/
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "contact_plate.h"

#define RC          0.010
#define DELTA_MAX   0.002
#define T_RAMP      1.0e-3
#define N_STEPS     200
#define N_SURF      41
#define X_SPAN      RC
/* Numeric penalty only — not material kn/ks/Ft */
#define KN_PENALTY  1.0e8
#define GAP_TOL     1.0e-12
#define ALPHA_RAD   (0.5 * 3.14159265358979323846)

#define OUT_ROOT    "Result/B5E_E0_convex_contact"

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\B5E_E0_convex_contact mkdir Result\\B5E_E0_convex_contact");
    system("if not exist Result\\B5E_E0_convex_contact\\curve mkdir Result\\B5E_E0_convex_contact\\curve");
    system("if not exist Result\\B5E_E0_convex_contact\\log mkdir Result\\B5E_E0_convex_contact\\log");
#else
    system("mkdir -p " OUT_ROOT "/curve " OUT_ROOT "/log");
#endif
}

static void clear_node_forces(void)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        node_fx[i] = 0.0;
        node_fy[i] = 0.0;
        node_fz[i] = 0.0;
    }
}

static void build_flat_surface(void)
{
    int i;
    node_num = N_SURF;
    for (i = 0; i < N_SURF; ++i) {
        double xi = -X_SPAN + (2.0 * X_SPAN) * (double)i / (double)(N_SURF - 1);
        node_x[i] = xi;
        node_y[i] = 0.0;
        node_z[i] = 0.0;
        node_mass[i] = 1.0;
    }
}

int main(void)
{
    PlateContact cutter;
    PlateContactPairs pairs;
    FILE *fc, *fl;
    int step, fail = 0;
    double dt, t, prev_pen = -1.0;
    double sum_fy, sum_fx, tip_y;
    int mono_ok = 1, force_dir_ok = 1, engage_ok = 1;
    int tangent_ok = 0, stop_ok = 0, nobond_ok = 0;
    char path[512];

    ensure_dirs();
    if (prototype_initialize(N_SURF + 8, 4, 4, 4) != 0)
        return 1;

    build_flat_surface();
    sphere_num = 0;
    tet_num = 0;
    bond_num = 0;

    memset(&cutter, 0, sizeof(cutter));
    cutter.name = "ConvexCutter";
    cutter.body_id = 6;
    cutter.normal_sign = -1;
    cutter.kn = KN_PENALTY;
    cutter.gap_tol = GAP_TOL;
    cutter.x_lo = -RC;
    cutter.x_hi = RC;
    /* Initial tangent: center at y = Rc, tip at y = 0 */
    cutter.arc_cy0 = RC;
    plate_contact_set_convex_arc(&cutter, RC, ALPHA_RAD);
    /* Downward ramp to -DELTA_MAX then hold */
    plate_contact_set_ramp(&cutter, -DELTA_MAX, T_RAMP);
    plate_contact_reset(&cutter);

    snprintf(path, sizeof(path), "%s/curve/contact_probe.csv", OUT_ROOT);
    fc = fopen(path, "w");
    if (!fc) {
        fprintf(stderr, "cannot open %s\n", path);
        prototype_finalize();
        return 1;
    }
    fprintf(fc, "step,t,u,Cy,tip_y,max_pen,n_contact,reaction,sum_fx,sum_fy\n");

    dt = T_RAMP / (double)N_STEPS;
    for (step = 0; step <= N_STEPS + 40; ++step) {
        t = (double)step * dt;
        pairs.n = 0;
        clear_node_forces();
        plate_contact_advance(&cutter, t);
        plate_contact_apply_to_fem(&cutter, &pairs);

        tip_y = plate_contact_arc_cy(&cutter) - RC;
        sum_fx = 0.0;
        sum_fy = 0.0;
        {
            int i;
            for (i = 0; i < node_num; ++i) {
                sum_fx += node_fx[i];
                sum_fy += node_fy[i];
            }
        }

        fprintf(fc, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%d,%.8e,%.8e,%.8e\n",
                step, t, cutter.cur_offset, plate_contact_arc_cy(&cutter), tip_y,
                cutter.max_pen_fem, cutter.contacts_fem,
                plate_contact_reaction_total(&cutter), sum_fx, sum_fy);

        if (step == 0) {
            /* Tangent: tip ~ 0, max_pen ~ 0 */
            if (fabs(tip_y) <= 1.0e-12 && cutter.max_pen_fem <= 10.0 * GAP_TOL)
                tangent_ok = 1;
            else
                fail = 1;
        }

        if (step > 0 && cutter.cur_offset < -10.0 * GAP_TOL) {
            if (cutter.max_pen_fem + 1.0e-14 < prev_pen)
                mono_ok = 0;
            if (cutter.contacts_fem < 1 || plate_contact_reaction_total(&cutter) <= 0.0)
                engage_ok = 0;
            if (sum_fy >= -1.0e-18)
                force_dir_ok = 0;
        }
        prev_pen = cutter.max_pen_fem;
    }
    fclose(fc);

    /* Hold check after ramp */
    if (fabs(cutter.cur_offset + DELTA_MAX) <= 1.0e-12 &&
        fabs(tip_y + DELTA_MAX) <= 1.0e-12)
        stop_ok = 1;
    else
        fail = 1;

    if (bond_num == 0)
        nobond_ok = 1;
    else
        fail = 1;

    if (!mono_ok || !force_dir_ok || !engage_ok || !tangent_ok || !stop_ok ||
        !nobond_ok)
        fail = 1;

    snprintf(path, sizeof(path), "%s/log/report.txt", OUT_ROOT);
    fl = fopen(path, "w");
    if (!fl) {
        prototype_finalize();
        return 1;
    }
    fprintf(fl, "case,B5E_E0_convex_contact\n");
    fprintf(fl, "identity,exploratory, not MultiFracS calibrated\n");
    fprintf(fl, "formal_pass,FORBIDDEN\n");
    fprintf(fl, "geom,PLATE_GEOM_CONVEX\n");
    fprintf(fl, "pen_def,Rc - d\n");
    fprintf(fl, "Rc,%.8e\n", RC);
    fprintf(fl, "delta_max,%.8e\n", DELTA_MAX);
    fprintf(fl, "kn_penalty,%.8e\n", KN_PENALTY);
    fprintf(fl, "note,kn_penalty is numeric contact only; not kn/ks/Ft\n");
    fprintf(fl, "n_surface_nodes,%d\n", N_SURF);
    fprintf(fl, "sphere_num,%d\n", sphere_num);
    fprintf(fl, "bond_num,%d\n", bond_num);
    fprintf(fl, "gate_tangent,%s\n", tangent_ok ? "OK" : "FAIL");
    fprintf(fl, "gate_pen_monotonic,%s\n", mono_ok ? "OK" : "FAIL");
    fprintf(fl, "gate_force_into_rock,%s\n", force_dir_ok ? "OK" : "FAIL");
    fprintf(fl, "gate_engage_when_penetrating,%s\n", engage_ok ? "OK" : "FAIL");
    fprintf(fl, "gate_stop_at_delta_max,%s\n", stop_ok ? "OK" : "FAIL");
    fprintf(fl, "gate_no_cutter_rock_bond,%s\n", nobond_ok ? "OK" : "FAIL");
    fprintf(fl, "verdict,%s\n",
            fail ? "exploratory_fail" : "exploratory_ok");
    fprintf(fl, "NOT_FORMAL_PASS,1\n");
    fclose(fl);

    snprintf(path, sizeof(path), "%s/log/verdict.txt", OUT_ROOT);
    fl = fopen(path, "w");
    if (fl) {
        fprintf(fl, "%s\n", fail ? "exploratory_fail" : "exploratory_ok");
        fprintf(fl, "NOT_FORMAL_PASS\n");
        fclose(fl);
    }

    printf("[B5E_E0] %s (NOT formal PASS) → %s\n",
           fail ? "exploratory_fail" : "exploratory_ok", OUT_ROOT);

    prototype_finalize();
    return fail ? 2 : 0;
}
