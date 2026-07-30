/*
 * Phase-0 F0 – Explicit Dynamic Kernel Verification
 *
 * Evidence: lumped mass + central difference + fem_step() work.
 * No analytic displacement gate (that is F1).
 * No DEM / Proxy / Bond.
 *
 * Result/F0/{log,curve}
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
#include "fem_setup.h"

static double tet_vol(
    double x1, double y1, double z1,
    double x2, double y2, double z2,
    double x3, double y3, double z3,
    double x4, double y4, double z4)
{
    double V6 =
        (x2 - x1) * ((y3 - y1) * (z4 - z1) - (z3 - z1) * (y4 - y1))
      - (y2 - y1) * ((x3 - x1) * (z4 - z1) - (z3 - z1) * (x4 - x1))
      + (z2 - z1) * ((x3 - x1) * (y4 - y1) - (y3 - y1) * (x4 - x1));
    return fabs(V6) / 6.0;
}

static void clear_force(void)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
    }
}

static int any_nan(void)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        if (!isfinite(node_x[i]) || !isfinite(node_y[i]) || !isfinite(node_z[i]) ||
            !isfinite(node_vx[i]) || !isfinite(node_vy[i]) || !isfinite(node_vz[i]) ||
            !isfinite(node_ax[i]) || !isfinite(node_ay[i]) || !isfinite(node_az[i]) ||
            !isfinite(node_mass[i])) {
            return 1;
        }
    }
    return 0;
}

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\F0 mkdir Result\\F0");
    system("if not exist Result\\F0\\log mkdir Result\\F0\\log");
    system("if not exist Result\\F0\\curve mkdir Result\\F0\\curve");
#else
    system("mkdir -p Result/F0/log Result/F0/curve");
#endif
}

/* Regular tet: (0,0,0)(1,0,0)(0,1,0)(0,0,1), scaled by h */
static int build_single_tet(double h)
{
    node_num = 4;
    tet_num = 1;

    node_x[0] = 0.0; node_y[0] = 0.0; node_z[0] = 0.0;
    node_x[1] = h;   node_y[1] = 0.0; node_z[1] = 0.0;
    node_x[2] = 0.0; node_y[2] = h;   node_z[2] = 0.0;
    node_x[3] = 0.0; node_y[3] = 0.0; node_z[3] = h;

    {
        int i;
        for (i = 0; i < 4; ++i) {
            node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
            node_ax[i] = node_ay[i] = node_az[i] = 0.0;
            node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
            node_mass[i] = 0.0;
        }
    }

    tet_node1[0] = 0;
    tet_node2[0] = 1;
    tet_node3[0] = 2;
    tet_node4[0] = 3;
    tet_region[0] = REGION_FEM;
    return 0;
}

int main(void)
{
    const double h = 0.01;
    const double E = 60.0e9;
    const double nu = 0.20;
    const double rho = 2000.0;
    const double Fx = 1.0; /* small constant load for kernel smoke */
    const int n_static = 20;
    const int n_load = 200;
    const double mass_tol = 1.0e-9;
    const double rest_tol = 1.0e-14;

    double V, M_expect, M_sum;
    double x0[4], y0[4], z0[4];
    double ux3, ke, se;
    int i, k;
    int fem_calls = 0;
    int ok = 1;
    int fail_mass = 0, fail_rest = 0, fail_load = 0;
    int fail_nan = 0, fail_eng = 0, fail_once = 0;
    FILE *rep, *lock, *csv;

    printf("[F0] Explicit Dynamic Kernel Verification\n");
    ensure_dirs();

    if (prototype_initialize(32, 8, 8, 8) != 0) {
        return 1;
    }
    if (build_single_tet(h) != 0) {
        prototype_finalize();
        return 1;
    }

    V = tet_vol(node_x[0], node_y[0], node_z[0],
                node_x[1], node_y[1], node_z[1],
                node_x[2], node_y[2], node_z[2],
                node_x[3], node_y[3], node_z[3]);
    M_expect = rho * V;

    fem_set_material(E, nu, rho);
    fem_set_damping(0.0);
    if (fem_setup_from_current_mesh() != 0) {
        prototype_finalize();
        return 1;
    }

    M_sum = 0.0;
    for (i = 0; i < node_num; ++i) {
        if (!(node_mass[i] > 0.0)) {
            fail_mass = 1;
            ok = 0;
        }
        M_sum += node_mass[i];
    }
    if (fabs(M_sum - M_expect) > mass_tol * (1.0 + fabs(M_expect))) {
        fail_mass = 1;
        ok = 0;
    }
    printf("[F0] V=%.6e M_expect=%.6e M_sum=%.6e\n", V, M_expect, M_sum);

    /* ---- Check 2: rest stays rest (no load, no BC needed at undeformed) ---- */
    for (i = 0; i < 4; ++i) {
        x0[i] = node_x[i];
        y0[i] = node_y[i];
        z0[i] = node_z[i];
    }
    proto_dt = 1.0e-7;
    proto_time = 0.0;
    for (k = 0; k < n_static; ++k) {
        clear_force();
        fem_step();
        fem_calls++;
        proto_time += proto_dt;
    }
    for (i = 0; i < 4; ++i) {
        if (fabs(node_x[i] - x0[i]) > rest_tol ||
            fabs(node_y[i] - y0[i]) > rest_tol ||
            fabs(node_z[i] - z0[i]) > rest_tol ||
            fabs(node_vx[i]) > rest_tol ||
            fabs(node_vy[i]) > rest_tol ||
            fabs(node_vz[i]) > rest_tol ||
            fabs(node_ax[i]) > rest_tol ||
            fabs(node_ay[i]) > rest_tol ||
            fabs(node_az[i]) > rest_tol) {
            fail_rest = 1;
            ok = 0;
        }
    }
    if (any_nan()) {
        fail_nan = 1;
        ok = 0;
    }

    /* ---- Check 3–5: constant load, finite motion, energy, no NaN ---- */
    fem_clear_bc();
    fem_fix_node(0);
    fem_fix_node(1);
    fem_fix_node(2);
    /* node 3 free */

    csv = fopen("Result/F0/curve/load_history.csv", "w");
    if (csv) {
        fprintf(csv, "step,time,ux3,ke,se\n");
    }

    fem_calls = 0;
    for (k = 0; k < n_load; ++k) {
        clear_force();
        node_fx[3] = Fx;
        fem_step();
        fem_calls++;
        if (any_nan()) {
            fail_nan = 1;
            ok = 0;
            break;
        }
        ux3 = node_x[3] - x0[3];
        fem_compute_energies(&ke, &se);
        if (!isfinite(ke) || !isfinite(se)) {
            fail_eng = 1;
            ok = 0;
            break;
        }
        if (csv) {
            fprintf(csv, "%d,%.8e,%.8e,%.8e,%.8e\n",
                    k, proto_time, ux3, ke, se);
        }
        proto_time += proto_dt;
    }
    if (csv) {
        fclose(csv);
    }

    ux3 = node_x[3] - x0[3];
    fem_compute_energies(&ke, &se);
    if (!(ux3 > 0.0) || !isfinite(ux3)) {
        fail_load = 1;
        ok = 0;
    }
    if (!isfinite(ke) || !isfinite(se)) {
        fail_eng = 1;
        ok = 0;
    }
    if (any_nan()) {
        fail_nan = 1;
        ok = 0;
    }

    /* fem_step once per load iteration */
    if (fem_calls != n_load) {
        fail_once = 1;
        ok = 0;
    }

    printf("[F0] load ux3=%.6e KE=%.3e SE=%.3e calls=%d\n",
           ux3, ke, se, fem_calls);

    rep = fopen("Result/F0/log/report.txt", "w");
    if (!rep) {
        prototype_finalize();
        return 1;
    }
    fprintf(rep, "Phase-0 F0 - Explicit Dynamic Kernel Verification\n\n");
    fprintf(rep, "Mesh          : Single Tet\n");
    fprintf(rep, "Solver        : fem_step()\n");
    fprintf(rep, "Mass          : Lumped\n");
    fprintf(rep, "Integrator    : Central Difference\n\n");
    fprintf(rep, "V=%.8e  M_expect=%.8e  M_sum=%.8e\n", V, M_expect, M_sum);
    fprintf(rep, "ux3(load)=%.8e  KE=%.8e  SE=%.8e\n\n", ux3, ke, se);
    fprintf(rep, "Checks:\n");
    fprintf(rep, "  Lumped mass positive                 %s\n",
            fail_mass ? "FAIL" : "PASS");
    fprintf(rep, "  Static equilibrium preserved         %s\n",
            fail_rest ? "FAIL" : "PASS");
    fprintf(rep, "  Constant load response finite        %s\n",
            fail_load ? "FAIL" : "PASS");
    fprintf(rep, "  No NaN / Inf                         %s\n",
            fail_nan ? "FAIL" : "PASS");
    fprintf(rep, "  Energy finite                        %s\n",
            fail_eng ? "FAIL" : "PASS");
    fprintf(rep, "  fem_step invoked exactly once        %s\n",
            fail_once ? "FAIL" : "PASS");
    fprintf(rep, "\nRESULT: %s\n", ok ? "PASS" : "FAIL");
    if (ok) {
        fprintf(rep, "Status: F0 FROZEN\n");
        fprintf(rep, "Next: F1 Single Tetrahedron Elastic Verification\n");
    }
    fclose(rep);

    if (ok) {
        lock = fopen("Result/F0/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock,
                    "Phase-0 F0 PASS / FROZEN\n"
                    "Explicit Dynamic Kernel Verification\n"
                    "Next: F1\n");
            fclose(lock);
        }
    }

    printf("[F0] -> %s\n", ok ? "PASS (F0 FROZEN)" : "FAIL");
    printf("[F0] Result/F0/\n");

    prototype_finalize();
    return ok ? 0 : 1;
}
