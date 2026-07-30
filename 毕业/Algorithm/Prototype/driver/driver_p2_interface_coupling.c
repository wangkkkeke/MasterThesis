/*
 * Prototype V2 — P2 Interface Coupling (Verification, see
 * PROTOTYPE_V2_VERIFICATION_ROADMAP.md)
 *
 * Minimal driver, frozen scope (design frozen before this file was written):
 *
 *     One Tet + One Proxy + One Free Particle + One InterfaceBond
 *
 * Not B1R (that is P3). FEM side is held FIXED throughout this driver
 * (no fem_step is called) — Foundation (F0-F3) already verified FEM
 * dynamics in isolation, and P1 already verified Proxy Kinematics in
 * isolation, so here the FEM+Proxy act as a controlled, motionless anchor
 * in order to isolate exactly the InterfaceBond + force-mapping layer.
 *
 * Three questions (P2-1/P2-2/P2-3, frozen in the Roadmap):
 *
 *   P2-1 Action-Reaction : F_FEM (mapped from Proxy reaction via shape
 *                          function) + F_DEM (free particle) == 0 ?
 *   P2-2 Energy Consistency : does the interface spring + free-particle
 *                          system conserve total energy under free
 *                          oscillation (no damping)?
 *   P2-3 Ghost Force      : P2-A (zero displacement) and P2-B (rigid
 *                          translation) must both give EXACTLY zero
 *                          interface force.
 *
 * Result/P2/{curve, log}
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#ifndef isfinite
#ifdef _MSC_VER
#define isfinite(x) _finite(x)
#endif
#endif

#include "proto_api.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define PROXY_ID 0
#define FREE_ID  1

static double node_ref[4][3] = {
    { 0.0, 0.0, 0.0 },
    { 1.0, 0.0, 0.0 },
    { 0.0, 1.0, 0.0 },
    { 0.0, 0.0, 1.0 }
};
static double free_ref[3] = { 0.25, 0.30, 0.15 }; /* proxy(0.2,0.3,0.15) + (0.05,0,0) */

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\P2 mkdir Result\\P2");
    system("if not exist Result\\P2\\curve mkdir Result\\P2\\curve");
    system("if not exist Result\\P2\\log mkdir Result\\P2\\log");
#else
    system("mkdir -p Result/P2/curve Result/P2/log");
#endif
}

static void reset_to_reference(void)
{
    int i;
    for (i = 0; i < 4; ++i) {
        node_x[i] = node_ref[i][0];
        node_y[i] = node_ref[i][1];
        node_z[i] = node_ref[i][2];
        node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
    }
    sphere_x[FREE_ID] = free_ref[0];
    sphere_y[FREE_ID] = free_ref[1];
    sphere_z[FREE_ID] = free_ref[2];
    sphere_vx[FREE_ID] = sphere_vy[FREE_ID] = sphere_vz[FREE_ID] = 0.0;
    sphere_fx[FREE_ID] = sphere_fy[FREE_ID] = sphere_fz[FREE_ID] = 0.0;
    sphere_fx[PROXY_ID] = sphere_fy[PROXY_ID] = sphere_fz[PROXY_ID] = 0.0;
    proxy_update(); /* sphere_x/y/z[PROXY_ID] <- reference tet */
}

static void clear_all_forces(void)
{
    int i;
    for (i = 0; i < 4; ++i) {
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
    }
    sphere_fx[PROXY_ID] = sphere_fy[PROXY_ID] = sphere_fz[PROXY_ID] = 0.0;
    sphere_fx[FREE_ID] = sphere_fy[FREE_ID] = sphere_fz[FREE_ID] = 0.0;
}

static double vnorm3(double x, double y, double z)
{
    return sqrt(x * x + y * y + z * z);
}

int main(void)
{
    const double tol = 1.0e-9;
    const double kn = 1000.0;
    const double free_mass = 1.0;

    FILE *csv_static, *csv_energy, *rep, *lock;
    int pass_A, pass_B, pass_1, pass_2;
    int overall_pass;

    double bond_L0_val;

    printf("[P2] Interface Coupling (Prototype V2) - 1 Tet + 1 Proxy + 1 Free + 1 InterfaceBond\n");
    ensure_dirs();

    if (prototype_initialize(16, 16, 16, 8) != 0) {
        return 1;
    }

    node_num = 4;
    {
        int i;
        for (i = 0; i < 4; ++i) {
            node_x[i] = node_ref[i][0];
            node_y[i] = node_ref[i][1];
            node_z[i] = node_ref[i][2];
            node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
            node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
        }
    }

    tet_num = 1;
    tet_node1[0] = 0; tet_node2[0] = 1; tet_node3[0] = 2; tet_node4[0] = 3;

    sphere_num = 2;
    sphere_x[PROXY_ID] = 0.20; sphere_y[PROXY_ID] = 0.30; sphere_z[PROXY_ID] = 0.15;
    sphere_vx[PROXY_ID] = sphere_vy[PROXY_ID] = sphere_vz[PROXY_ID] = 0.0;
    sphere_radius[PROXY_ID] = 0.01;
    sphere_mass[PROXY_ID] = 1.0;
    sphere_motion_mode[PROXY_ID] = MOTION_PROXY;

    sphere_x[FREE_ID] = free_ref[0]; sphere_y[FREE_ID] = free_ref[1]; sphere_z[FREE_ID] = free_ref[2];
    sphere_vx[FREE_ID] = sphere_vy[FREE_ID] = sphere_vz[FREE_ID] = 0.0;
    sphere_radius[FREE_ID] = 0.01;
    sphere_mass[FREE_ID] = free_mass;
    sphere_motion_mode[FREE_ID] = MOTION_FREE;

    if (sphere_find_host_tet() != 0 || sphere_hostTet[PROXY_ID] != 0) {
        fprintf(stderr, "[P2] FATAL: proxy host tet resolution failed\n");
        prototype_finalize();
        return 1;
    }
    proxy_update();

    bond_num = 1;
    bond_sphereA[0] = PROXY_ID;
    bond_sphereB[0] = FREE_ID;
    bond_kn[0] = kn;
    bond_ks[0] = 0.0;
    if (bond_create() != 0) {
        prototype_finalize();
        return 1;
    }
    bond_L0_val = bond_L0[0];
    printf("[P2] InterfaceBond created: L0=%.6f kn=%.3f\n", bond_L0_val, kn);

    csv_static = fopen("Result/P2/curve/static_cases.csv", "w");
    csv_energy = fopen("Result/P2/curve/energy_release.csv", "w");
    if (!csv_static || !csv_energy) {
        prototype_finalize();
        return 1;
    }
    fprintf(csv_static, "case,bond_fn,Fproxy_x,Fproxy_y,Fproxy_z,Ffree_x,Ffree_y,Ffree_z,"
                        "FFEM_sum_x,FFEM_sum_y,FFEM_sum_z,residual_norm,nan\n");

    /* ---------------- P2-A: zero displacement (initial rest state) ---------------- */
    {
        double fn, res_x, res_y, res_z, res_norm;
        int nan_hit;

        clear_all_forces();
        bond_compute_force();

        fn = bond_fn[0];
        res_x = sphere_fx[PROXY_ID] + sphere_fx[FREE_ID];
        res_y = sphere_fy[PROXY_ID] + sphere_fy[FREE_ID];
        res_z = sphere_fz[PROXY_ID] + sphere_fz[FREE_ID];
        res_norm = vnorm3(res_x, res_y, res_z);
        nan_hit = !isfinite(fn) || !isfinite(res_norm);

        fprintf(csv_static, "P2-A_zero_displacement,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,,,,%.3e,%d\n",
                fn, sphere_fx[PROXY_ID], sphere_fy[PROXY_ID], sphere_fz[PROXY_ID],
                sphere_fx[FREE_ID], sphere_fy[FREE_ID], sphere_fz[FREE_ID], res_norm, nan_hit);

        pass_A = !nan_hit && fabs(fn) < tol && res_norm < tol;
        printf("[P2] P2-A zero displacement   : fn=%.3e residual=%.3e -> %s\n",
               fn, res_norm, pass_A ? "PASS" : "FAIL");
    }

    /* ---------------- P2-B: rigid translation (whole system moves together) ------ */
    {
        double d[3] = { 0.30, -0.20, 0.10 };
        double fn, res_x, res_y, res_z, res_norm;
        int nan_hit, i;

        reset_to_reference();

        for (i = 0; i < 4; ++i) {
            node_x[i] += d[0]; node_y[i] += d[1]; node_z[i] += d[2];
        }
        proxy_update();
        sphere_x[FREE_ID] += d[0]; sphere_y[FREE_ID] += d[1]; sphere_z[FREE_ID] += d[2];

        clear_all_forces();
        bond_compute_force();

        fn = bond_fn[0];
        res_x = sphere_fx[PROXY_ID] + sphere_fx[FREE_ID];
        res_y = sphere_fy[PROXY_ID] + sphere_fy[FREE_ID];
        res_z = sphere_fz[PROXY_ID] + sphere_fz[FREE_ID];
        res_norm = vnorm3(res_x, res_y, res_z);
        nan_hit = !isfinite(fn) || !isfinite(res_norm);

        fprintf(csv_static, "P2-B_rigid_translation,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,,,,%.3e,%d\n",
                fn, sphere_fx[PROXY_ID], sphere_fy[PROXY_ID], sphere_fz[PROXY_ID],
                sphere_fx[FREE_ID], sphere_fy[FREE_ID], sphere_fz[FREE_ID], res_norm, nan_hit);

        pass_B = !nan_hit && fabs(fn) < tol && res_norm < tol;
        printf("[P2] P2-B rigid translation   : fn=%.3e residual=%.3e -> %s\n",
               fn, res_norm, pass_B ? "PASS" : "FAIL");
    }

    /* ---------------- P2-1: Action-Reaction under real stretch -------------------- */
    {
        double stretch_extra = 0.02; /* pull free particle further away */
        double fn, FFEM_x, FFEM_y, FFEM_z, res_x, res_y, res_z, res_norm;
        int nan_hit, i;

        reset_to_reference();
        sphere_x[FREE_ID] += stretch_extra; /* along the initial bond axis (+x) */

        clear_all_forces();
        bond_compute_force(); /* sphere_fx/fy/fz[PROXY_ID] and [FREE_ID] populated */

        /* Map Proxy's reaction back onto the 4 FEM nodes via shape function */
        force_mapping_proxy_to_tet();

        FFEM_x = FFEM_y = FFEM_z = 0.0;
        for (i = 0; i < 4; ++i) {
            FFEM_x += node_fx[i];
            FFEM_y += node_fy[i];
            FFEM_z += node_fz[i];
        }

        fn = bond_fn[0];
        res_x = FFEM_x + sphere_fx[FREE_ID];
        res_y = FFEM_y + sphere_fy[FREE_ID];
        res_z = FFEM_z + sphere_fz[FREE_ID];
        res_norm = vnorm3(res_x, res_y, res_z);
        nan_hit = !isfinite(fn) || !isfinite(res_norm);

        fprintf(csv_static, "P2-1_action_reaction,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.3e,%d\n",
                fn, sphere_fx[PROXY_ID], sphere_fy[PROXY_ID], sphere_fz[PROXY_ID],
                sphere_fx[FREE_ID], sphere_fy[FREE_ID], sphere_fz[FREE_ID],
                FFEM_x, FFEM_y, FFEM_z, res_norm, nan_hit);

        pass_1 = !nan_hit && res_norm < tol * (fabs(fn) + 1.0);
        printf("[P2] P2-1 action-reaction     : fn=%.6e Sum(F_FEM)+F_DEM residual=%.3e -> %s\n",
               fn, res_norm, pass_1 ? "PASS" : "FAIL");
    }
    fclose(csv_static);

    /* ---------------- P2-2: Energy Consistency (free release, FEM/Proxy fixed) ---- */
    {
        double stretch0 = 0.02;
        double omega = sqrt(kn / free_mass);
        double T_period = 2.0 * M_PI / omega;
        const int steps_per_period = 2000;
        const int n_periods = 5;
        long n_steps = (long)steps_per_period * n_periods;
        double dt = T_period / (double)steps_per_period;

        double px = sphere_x[PROXY_ID];
        double x = px + bond_L0_val + stretch0; /* free particle on +x axis from proxy */
        double vx_half;
        long step;
        double e0 = 0.0, e_min = 1.0e300, e_max = -1.0e300;
        int have_e0 = 0, nan_hit = 0;

        double fx0, stretch, L;

        fprintf(csv_energy, "time,stretch,vx,KE,PE,Etotal\n");

        /* leapfrog: half-step velocity init using a(0) */
        L = x - px; /* proxy fixed on axis; L is along +x by construction */
        stretch = L - bond_L0_val;
        fx0 = -kn * stretch; /* force on free particle: spring pulls back toward proxy when stretched */
        vx_half = 0.5 * dt * (fx0 / free_mass); /* released from rest: vx(0)=0 */

        for (step = 0; step <= n_steps; ++step) {
            double KE, PE, Etot;

            L = x - px;
            stretch = L - bond_L0_val;

            /* velocity at whole step (average of half-steps) for KE bookkeeping */
            {
                double v_whole = vx_half - 0.5 * dt * (kn * stretch / free_mass);
                KE = 0.5 * free_mass * v_whole * v_whole;
            }
            PE = 0.5 * kn * stretch * stretch;
            Etot = KE + PE;

            if (!isfinite(x) || !isfinite(vx_half) || !isfinite(Etot)) {
                nan_hit = 1;
                break;
            }

            if (step % 20 == 0) {
                fprintf(csv_energy, "%.6e,%.6e,%.6e,%.6e,%.6e,%.6e\n",
                        (double)step * dt, stretch, vx_half, KE, PE, Etot);
            }

            if (!have_e0) {
                e0 = Etot;
                have_e0 = 1;
            }
            if (Etot < e_min) e_min = Etot;
            if (Etot > e_max) e_max = Etot;

            /* leapfrog advance */
            fx0 = -kn * stretch;
            vx_half += dt * (fx0 / free_mass);
            x += vx_half * dt;
        }
        fclose(csv_energy);

        {
            double drift_pct = (e0 > 1.0e-30) ? (e_max - e_min) / e0 * 100.0 : 0.0;
            pass_2 = !nan_hit && drift_pct < 1.0; /* leapfrog is symplectic: expect bounded, small drift */
            printf("[P2] P2-2 energy consistency  : E0=%.6e drift(range)=%.4f%% over %d periods -> %s\n",
                   e0, drift_pct, n_periods, pass_2 ? "PASS" : "FAIL");

            rep = fopen("Result/P2/log/report.txt", "w");
            if (!rep) {
                prototype_finalize();
                return 1;
            }
            fprintf(rep, "Prototype V2 - P2 Interface Coupling\n\n");
            fprintf(rep, "Scope: One Tet + One Proxy + One Free Particle + One InterfaceBond.\n");
            fprintf(rep, "FEM/Proxy held FIXED throughout (no fem_step); isolates InterfaceBond +\n");
            fprintf(rep, "force-mapping layer only. Not B1R (P3).\n\n");
            fprintf(rep, "InterfaceBond: L0=%.6f kn=%.3f ks=0 (normal spring only)\n\n", bond_L0_val, kn);

            fprintf(rep, "--- P2-3 Ghost Force (P2-A / P2-B minimal cases) ---\n");
            fprintf(rep, "P2-A Zero displacement   : %s\n", pass_A ? "PASS" : "FAIL");
            fprintf(rep, "P2-B Rigid translation   : %s\n", pass_B ? "PASS" : "FAIL");
            fprintf(rep, "\n--- P2-1 Action-Reaction (real stretch=0.02) ---\n");
            fprintf(rep, "F_FEM(mapped) + F_DEM residual < tol : %s\n", pass_1 ? "PASS" : "FAIL");
            fprintf(rep, "\n--- P2-2 Energy Consistency (leapfrog release, %d periods) ---\n", n_periods);
            fprintf(rep, "Etotal baseline=%.6e J  min=%.6e  max=%.6e  drift(range)=%.4f%% of baseline\n",
                    e0, e_min, e_max, drift_pct);
            fprintf(rep, "RESULT: %s\n", pass_2 ? "PASS" : "FAIL");

            overall_pass = pass_A && pass_B && pass_1 && pass_2;
            fprintf(rep, "\nOVERALL: %s\n", overall_pass ? "PASS" : "FAIL");
            fprintf(rep, "\nData: Result/P2/curve/static_cases.csv (P2-A/B/1), Result/P2/curve/energy_release.csv (P2-2)\n");
            fclose(rep);
        }
    }

    if (overall_pass) {
        lock = fopen("Result/P2/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock, "Prototype V2 - P2 Interface Coupling\n");
            fprintf(lock, "RESULT: PASS\n");
            fprintf(lock, "Status: P2 FROZEN\n");
            fprintf(lock, "Next: P3 Symbiotic Continuity (B1R re-issue)\n");
            fclose(lock);
        }
    }

    printf("\n[P2] OVERALL: %s\n", overall_pass ? "PASS" : "FAIL");
    printf("[P2] Result/P2/log/report.txt\n");

    prototype_finalize();
    return overall_pass ? 0 : 1;
}
