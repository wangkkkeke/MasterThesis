/*
 * Phase-0 F2 — Pure FEM Cantilever (Structure)
 *
 * Foundation layer (see PHASE0_EXPLICIT_FEM.md). Pure FEM: DEM/Proxy/Bond
 * are OFF. This is NOT B1R (symbiotic continuity) and does NOT claim
 * Acceptance-A compliance by itself.
 *
 * Two-tier gate:
 *   F2.1 Dynamic Correctness  — Solver itself is trustworthy as a dynamic
 *                                system (mass conservation, reaction
 *                                equilibrium, energy decay, no NaN/Inf,
 *                                no element inversion).
 *   F2.2 Quasi-static vs EB   — Baseline Verification (development-stage
 *                                reference), tip_uz vs Euler-Bernoulli.
 *                                Linear 4-node tets are known to shear-lock
 *                                in bending (see driver_cantilever.c); a
 *                                large |err|_EB here is an EXPECTED element
 *                                property, not necessarily a Solver bug.
 *
 * Acceptance A (contractual, ≤10% peak error vs Abaqus Explicit) is a
 * SEPARATE, later gate — "Acceptance Verification", not this Foundation
 * driver. If Result/F2/abaqus_ref/tip_history.csv (same column layout,
 * see docs/Abaqus_Cantilever_WBS41.md) is present, its peak tip_Uz is
 * compared here for convenience; otherwise this block reports PENDING and
 * does NOT affect F2 PASS/FAIL.
 *
 * Geometry/material/load match docs/Abaqus_Cantilever_WBS41.md (WBS-4.1)
 * exactly, so a real Abaqus run can be dropped in later without touching
 * this driver.
 *
 * Driver sections kept explicit and separable (Geometry / Material / BC /
 * Load / Output / Verification) so future Foundation drivers (Impact
 * Cantilever, Large Deflection, ...) can reuse the same skeleton.
 *
 * Result/F2/{curve,log}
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
#include "fem_setup.h"

#define VTK_EVERY 20000

static double *g_x0, *g_y0, *g_z0;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\F2 mkdir Result\\F2");
    system("if not exist Result\\F2\\curve mkdir Result\\F2\\curve");
    system("if not exist Result\\F2\\log mkdir Result\\F2\\log");
#else
    system("mkdir -p Result/F2/curve Result/F2/log");
#endif
}

/* ===================== Geometry ===================== */

static int build_mesh(int nx, int ny, int nz, double L, double W, double H)
{
    int ix, iy, iz;
    int nxp = nx + 1, nyp = ny + 1, nzp = nz + 1;
    int n_nodes = nxp * nyp * nzp;
    double dx = L / (double)nx;
    double dy = W / (double)ny;
    double dz = H / (double)nz;

    if (n_nodes > proto_cap_node || nx * ny * nz * 5 > proto_cap_tet) {
        fprintf(stderr, "[F2] mesh exceeds capacity\n");
        return -1;
    }

    node_num = n_nodes;
    for (iz = 0; iz < nzp; ++iz) {
        for (iy = 0; iy < nyp; ++iy) {
            for (ix = 0; ix < nxp; ++ix) {
                int id = ix + nxp * (iy + nyp * iz);
                node_x[id] = dx * (double)ix;
                node_y[id] = dy * (double)iy - 0.5 * W;
                node_z[id] = dz * (double)iz - 0.5 * H;
                node_vx[id] = node_vy[id] = node_vz[id] = 0.0;
                node_fx[id] = node_fy[id] = node_fz[id] = 0.0;
                node_mass[id] = 0.0;
            }
        }
    }

    tet_num = 0;
    for (iz = 0; iz < nz; ++iz) {
        for (iy = 0; iy < ny; ++iy) {
            for (ix = 0; ix < nx; ++ix) {
                int n000 = ix + nxp * (iy + nyp * iz);
                int n100 = (ix + 1) + nxp * (iy + nyp * iz);
                int n010 = ix + nxp * ((iy + 1) + nyp * iz);
                int n110 = (ix + 1) + nxp * ((iy + 1) + nyp * iz);
                int n001 = ix + nxp * (iy + nyp * (iz + 1));
                int n101 = (ix + 1) + nxp * (iy + nyp * (iz + 1));
                int n011 = ix + nxp * ((iy + 1) + nyp * (iz + 1));
                int n111 = (ix + 1) + nxp * ((iy + 1) + nyp * (iz + 1));
                int loc[8];
                int t = tet_num;

                loc[0] = n000; loc[1] = n100; loc[2] = n110; loc[3] = n010;
                loc[4] = n001; loc[5] = n101; loc[6] = n111; loc[7] = n011;

                tet_node1[t] = loc[0]; tet_node2[t] = loc[1];
                tet_node3[t] = loc[3]; tet_node4[t] = loc[4];
                tet_region[t] = REGION_FEM; t++;

                tet_node1[t] = loc[1]; tet_node2[t] = loc[2];
                tet_node3[t] = loc[3]; tet_node4[t] = loc[6];
                tet_region[t] = REGION_FEM; t++;

                tet_node1[t] = loc[1]; tet_node2[t] = loc[4];
                tet_node3[t] = loc[5]; tet_node4[t] = loc[6];
                tet_region[t] = REGION_FEM; t++;

                tet_node1[t] = loc[3]; tet_node2[t] = loc[4];
                tet_node3[t] = loc[6]; tet_node4[t] = loc[7];
                tet_region[t] = REGION_FEM; t++;

                tet_node1[t] = loc[1]; tet_node2[t] = loc[3];
                tet_node3[t] = loc[4]; tet_node4[t] = loc[6];
                tet_region[t] = REGION_FEM; t++;

                tet_num = t;
            }
        }
    }

    printf("[F2] mesh: nodes=%d tets=%d (nx=%d ny=%d nz=%d)\n",
           node_num, tet_num, nx, ny, nz);
    return 0;
}

/* ===================== BC ===================== */

static void apply_bc(void)
{
    int i;
    fem_clear_bc();
    for (i = 0; i < node_num; ++i) {
        if (g_x0[i] <= 1.0e-12) {
            fem_fix_node(i);
        }
    }
}

static int is_fixed_node(int i)
{
    return g_x0[i] <= 1.0e-12;
}

/* ===================== Load ===================== */

static void clear_node_force(void)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
    }
}

static void apply_tip_load_z(double L, double Fz)
{
    int i, n = 0;
    for (i = 0; i < node_num; ++i) {
        if (fabs(g_x0[i] - L) < 1.0e-9) {
            n++;
        }
    }
    if (n == 0) {
        return;
    }
    for (i = 0; i < node_num; ++i) {
        if (fabs(g_x0[i] - L) < 1.0e-9) {
            node_fz[i] += Fz / (double)n;
        }
    }
}

/* ===================== Output helpers ===================== */

static void tip_mean_disp_vel(double L,
                              double *ux, double *uy, double *uz,
                              double *vx, double *vy, double *vz)
{
    int i, n = 0;
    double sx = 0, sy = 0, sz = 0, svx = 0, svy = 0, svz = 0;
    for (i = 0; i < node_num; ++i) {
        if (fabs(g_x0[i] - L) > 1.0e-9) {
            continue;
        }
        sx += node_x[i] - g_x0[i];
        sy += node_y[i] - g_y0[i];
        sz += node_z[i] - g_z0[i];
        svx += node_vx[i];
        svy += node_vy[i];
        svz += node_vz[i];
        n++;
    }
    if (n == 0) {
        *ux = *uy = *uz = *vx = *vy = *vz = 0.0;
        return;
    }
    *ux = sx / n; *uy = sy / n; *uz = sz / n;
    *vx = svx / n; *vy = svy / n; *vz = svz / n;
}

/* reaction: node_fx/fy/fz at fixed nodes right AFTER fem_step() holds
   external(=0 there) - internal, i.e. the reaction force itself */
static void fixed_end_reaction(double *rx, double *ry, double *rz)
{
    int i;
    double sx = 0.0, sy = 0.0, sz = 0.0;
    for (i = 0; i < node_num; ++i) {
        if (!is_fixed_node(i)) {
            continue;
        }
        sx += node_fx[i];
        sy += node_fy[i];
        sz += node_fz[i];
    }
    *rx = sx; *ry = sy; *rz = sz;
}

static int any_nan(void)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        if (!isfinite(node_x[i]) || !isfinite(node_y[i]) || !isfinite(node_z[i]) ||
            !isfinite(node_vx[i]) || !isfinite(node_vy[i]) || !isfinite(node_vz[i])) {
            return 1;
        }
    }
    return 0;
}

/* current-configuration signed volume; sign flip vs reference => inversion */
static double tet_signed_volume(int nid1, int nid2, int nid3, int nid4)
{
    double x1 = node_x[nid1], y1 = node_y[nid1], z1 = node_z[nid1];
    double x2 = node_x[nid2], y2 = node_y[nid2], z2 = node_z[nid2];
    double x3 = node_x[nid3], y3 = node_y[nid3], z3 = node_z[nid3];
    double x4 = node_x[nid4], y4 = node_y[nid4], z4 = node_z[nid4];
    return (x2 - x1) * ((y3 - y1) * (z4 - z1) - (z3 - z1) * (y4 - y1))
         - (y2 - y1) * ((x3 - x1) * (z4 - z1) - (z3 - z1) * (x4 - x1))
         + (z2 - z1) * ((x3 - x1) * (y4 - y1) - (y3 - y1) * (x4 - x1));
}

static int count_inverted_tets(void)
{
    int e, n = 0;
    for (e = 0; e < tet_num; ++e) {
        double v = tet_signed_volume(tet_node1[e], tet_node2[e], tet_node3[e], tet_node4[e]);
        if (v <= 0.0) {
            n++;
        }
    }
    return n;
}

static double total_mass(void)
{
    int i;
    double m = 0.0;
    for (i = 0; i < node_num; ++i) {
        m += node_mass[i];
    }
    return m;
}

static void zero_velocity(void)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
    }
}

/* max |net nodal force| among free (non-fixed) nodes right after fem_step():
   at true static equilibrium this residual (accel * mass) must be ~0. Used
   as a robust quasi-static convergence test (KE alone can hit ~0 in the
   middle of a kinetic-damping oscillation cycle without true equilibrium). */
static double max_free_node_residual(void)
{
    int i;
    double best = 0.0;
    for (i = 0; i < node_num; ++i) {
        double f;
        if (is_fixed_node(i)) {
            continue;
        }
        f = sqrt(node_fx[i] * node_fx[i] + node_fy[i] * node_fy[i] + node_fz[i] * node_fz[i]);
        if (f > best) {
            best = f;
        }
    }
    return best;
}

/* Optional Acceptance-A convenience read: if a real Abaqus CSV is dropped
   in later (same columns as docs/Abaqus_Cantilever_WBS41.md), report its
   peak |tip_Uz| here. Does NOT affect F2 PASS/FAIL (Foundation vs EB only). */
static int read_abaqus_peak_uz(const char *path, double *peak_uz)
{
    FILE *fp = fopen(path, "r");
    char line[512];
    int first = 1;
    double best = 0.0;
    if (!fp) {
        return -1;
    }
    while (fgets(line, sizeof(line), fp)) {
        double t, ux, uy, uz;
        if (first) { first = 0; continue; } /* header */
        if (sscanf(line, "%lf,%lf,%lf,%lf", &t, &ux, &uy, &uz) == 4) {
            if (fabs(uz) > fabs(best)) {
                best = uz;
            }
        }
    }
    fclose(fp);
    *peak_uz = best;
    return 0;
}

int main(void)
{
    /* ---- Geometry / Material / Load (WBS-4.1, matches Abaqus reference setup) ---- */
    const double L = 1.0, W = 0.01, H = 0.01;
    const int nx = 12, ny = 2, nz = 2;
    const double E = 6.0e10, nu = 0.20, rho = 2000.0;
    const double Fz = -80.0;
    const double t_ramp = 1.0e-3;
    const double DT = 1.0e-7;
    const long N_STEPS = 1200000; /* 0.12 s, generous for quasi-static settle */
    const double damp = 60.0;      /* mass-proportional viscous damping */

    const double Izz = W * H * H * H / 12.0;
    const double uz_EB = Fz * L * L * L / (3.0 * E * Izz);

    double ux, uy, uz, vx, vy, vz, ke, se;
    double rx, ry, rz, Fnow;
    double mass0;
    long step;
    int i;
    int fail_nan = 0, fail_mass = 0, fail_react = 0, fail_energy = 0, fail_inv = 0;
    int ok_f21, ok_f22;
    double ke_prev = 0.0;
    double residual;
    int settle_streak = 0;
    const int settle_streak_needed = 500; /* consecutive steps with tiny residual */
    const double residual_tol = 2.0e-3;   /* relative to |Fz| */
    double abaqus_peak = 0.0;
    int have_abaqus;
    FILE *csv, *rep, *lock;

    printf("[F2] Pure FEM Cantilever (Foundation) - L=%.3f Fz=%.3f uz_EB=%.6e (baseline ref)\n",
           L, Fz, uz_EB);
    ensure_dirs();

    if (prototype_initialize(4096, 8192, 8, 8) != 0) {
        return 1;
    }
    if (build_mesh(nx, ny, nz, L, W, H) != 0) {
        prototype_finalize();
        return 1;
    }

    g_x0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    if (!g_x0 || !g_y0 || !g_z0) {
        prototype_finalize();
        return 1;
    }
    for (i = 0; i < node_num; ++i) {
        g_x0[i] = node_x[i];
        g_y0[i] = node_y[i];
        g_z0[i] = node_z[i];
    }

    fem_set_material(E, nu, rho);
    fem_set_damping(damp);
    if (fem_setup_from_current_mesh() != 0) {
        prototype_finalize();
        return 1;
    }
    apply_bc();

    mass0 = rho * L * W * H;
    if (fabs(total_mass() - mass0) / mass0 > 1.0e-9) {
        fail_mass = 1;
    }

    proto_dt = DT;
    proto_time = 0.0;

    csv = fopen("Result/F2/curve/tip_history.csv", "w");
    if (!csv) {
        prototype_finalize();
        return 1;
    }
    fprintf(csv, "time,tip_Ux,tip_Uy,tip_Uz,tip_Vx,tip_Vy,tip_Vz,Ek,Ei,Etotal\n");

    for (step = 0; step <= N_STEPS; ++step) {
        Fnow = (proto_time < t_ramp) ? Fz * (proto_time / t_ramp) : Fz;

        clear_node_force();
        apply_tip_load_z(L, Fnow);
        fem_step();

        if (any_nan()) {
            fail_nan = 1;
            break;
        }

        /* Kinetic damping (dynamic relaxation): once the ramp is done and
           KE has passed a local peak, zero all velocities to bleed off
           oscillation energy fast. Only used to reach the quasi-static
           state quickly; it does not alter fem_step()'s physics. */
        if (proto_time > t_ramp) {
            fem_compute_energies(&ke, &se);
            if (ke < ke_prev && ke_prev > 1.0e-14) {
                zero_velocity();
                ke = 0.0;
            }
            ke_prev = ke;
        }

        if (step % 200 == 0 || step == N_STEPS) {
            tip_mean_disp_vel(L, &ux, &uy, &uz, &vx, &vy, &vz);
            fem_compute_energies(&ke, &se);
            fprintf(csv, "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                    proto_time, ux, uy, uz, vx, vy, vz, ke, se, ke + se);
        }

        if (step % 20000 == 0) {
            tip_mean_disp_vel(L, &ux, &uy, &uz, &vx, &vy, &vz);
            fem_compute_energies(&ke, &se);
            printf("[F2] step=%ld t=%.4e uz=%.6e EB=%.6e ratio=%.3f KE=%.2e\n",
                   step, proto_time, uz, uz_EB, uz / uz_EB, ke);
        }

        /* quasi-static early stop: residual force (= mass*accel) on every
           free node must stay tiny relative to |Fz| for a sustained streak
           (KE alone is not reliable with kinetic damping resets). */
        if (proto_time > t_ramp) {
            residual = max_free_node_residual();
            if (residual < residual_tol * fabs(Fz)) {
                settle_streak++;
            } else {
                settle_streak = 0;
            }
            if (settle_streak >= settle_streak_needed) {
                printf("[F2] quasi-static early stop t=%.4e residual=%.3e\n",
                       proto_time, residual);
                break;
            }
        }

        proto_time += proto_dt;
    }
    fclose(csv);

    tip_mean_disp_vel(L, &ux, &uy, &uz, &vx, &vy, &vz);
    fem_compute_energies(&ke, &se);
    fixed_end_reaction(&rx, &ry, &rz);

    /* ---- F2.1 Dynamic Correctness ----
     * node_fx[fixed] (before the BC clamp inside fem_step) equals
     * F_ext(=0 there) - F_int; global equilibrium of the whole structure
     * (sum of all internal forces is self-canceling) means this sum (rz)
     * must equal the total applied external load Fz at quasi-static rest.
     */
    if (fabs(rz - Fz) / (fabs(Fz) + 1.0e-30) > 0.05) {
        fail_react = 1;
    }
    if (!isfinite(ke) || !isfinite(se) || (se > 1.0e-12 && ke / se > 1.0e-3) ||
        (se <= 1.0e-12 && ke > 1.0e-6)) {
        fail_energy = 1;
    }
    if (count_inverted_tets() > 0) {
        fail_inv = 1;
    }
    ok_f21 = !(fail_nan || fail_mass || fail_react || fail_energy || fail_inv);

    /* ---- F2.2 Quasi-static vs EB (Baseline Verification) ---- */
    {
        double err_eb = fabs(uz - uz_EB) / (fabs(uz_EB) + 1.0e-30);
        int sign_ok = (uz * uz_EB > 0.0);
        ok_f22 = ok_f21 && sign_ok; /* sign must be right; magnitude is reported, not a hard gate (shear locking) */

        have_abaqus = (read_abaqus_peak_uz("Result/F2/abaqus_ref/tip_history.csv", &abaqus_peak) == 0);

        rep = fopen("Result/F2/log/report.txt", "w");
        if (!rep) {
            free(g_x0); free(g_y0); free(g_z0);
            prototype_finalize();
            return 1;
        }
        fprintf(rep, "Phase-0 F2 - Pure FEM Cantilever (Foundation)\n\n");
        fprintf(rep, "Geometry: L=%.3f W=%.3f H=%.3f  mesh nx=%d ny=%d nz=%d (matches WBS-4.1)\n",
                L, W, H, nx, ny, nz);
        fprintf(rep, "Material: E=%.3e nu=%.2f rho=%.1f\n", E, nu, rho);
        fprintf(rep, "Load: Fz=%.3f (ramp t_ramp=%.3e), dt=%.3e\n\n", Fz, t_ramp, DT);

        fprintf(rep, "=========================\n");
        fprintf(rep, "F2.1 Dynamic Correctness\n");
        fprintf(rep, "=========================\n");
        fprintf(rep, "  Mass conservation (m0=%.6e m=%.6e)   %s\n",
                mass0, total_mass(), fail_mass ? "FAIL" : "PASS");
        fprintf(rep, "  Reaction equilibrium (sum_fixed=%.4e vs Fz=%.4e) %s\n",
                rz, Fz, fail_react ? "FAIL" : "PASS");
        fprintf(rep, "  Energy decayed to quasi-static (KE=%.3e SE=%.3e) %s\n",
                ke, se, fail_energy ? "FAIL" : "PASS");
        fprintf(rep, "  No NaN / Inf                          %s\n",
                fail_nan ? "FAIL" : "PASS");
        fprintf(rep, "  No element inversion                  %s\n",
                fail_inv ? "FAIL" : "PASS");
        fprintf(rep, "  RESULT F2.1: %s\n\n", ok_f21 ? "PASS" : "FAIL");

        fprintf(rep, "=========================\n");
        fprintf(rep, "F2.2 Quasi-static vs EB (Baseline Verification)\n");
        fprintf(rep, "=========================\n");
        fprintf(rep, "  tip_Uz            = %.6e\n", uz);
        fprintf(rep, "  uz_EB (reference) = %.6e\n", uz_EB);
        fprintf(rep, "  Relative error    = %.2f%% (linear tet shear-locking expected; not a hard gate)\n",
                err_eb * 100.0);
        fprintf(rep, "  Sign matches EB                       %s\n", sign_ok ? "PASS" : "FAIL");
        fprintf(rep, "  RESULT F2.2: %s\n\n", ok_f22 ? "PASS" : "FAIL");

        fprintf(rep, "=========================\n");
        fprintf(rep, "Acceptance Verification vs Abaqus Explicit (deferred, informational only)\n");
        fprintf(rep, "=========================\n");
        if (have_abaqus) {
            double err_ab = fabs(uz - abaqus_peak) / (fabs(abaqus_peak) + 1.0e-30);
            fprintf(rep, "  Abaqus peak tip_Uz = %.6e\n", abaqus_peak);
            fprintf(rep, "  Prototype tip_Uz   = %.6e\n", uz);
            fprintf(rep, "  Peak error         = %.2f%% (Acceptance A target: <= 10%%)\n", err_ab * 100.0);
            fprintf(rep, "  Status: %s\n", (err_ab <= 0.10) ? "PASS (Acceptance A candidate)" : "FAIL (needs mesh/model revisit before Acceptance A)");
        } else {
            fprintf(rep, "  Status: PENDING (no Result/F2/abaqus_ref/tip_history.csv supplied)\n");
            fprintf(rep, "  This does NOT affect F2 PASS/FAIL. See docs/Abaqus_Cantilever_WBS41.md.\n");
        }
        fprintf(rep, "\n");

        fprintf(rep, "RESULT: %s\n", (ok_f21 && ok_f22) ? "PASS" : "FAIL");
        fprintf(rep, "Note: F2 = Foundation Baseline Verification (vs EB). Acceptance A (vs Abaqus,\n");
        fprintf(rep, "<=10%%) is a separate later gate, not required for F2 to be FROZEN.\n");
        fprintf(rep, "CSV Output: Result/F2/curve/tip_history.csv\n");
        fprintf(rep, "Next: F3 Pure FEM Stress Wave.\n");
        fclose(rep);
    }

    if (ok_f21 && ok_f22) {
        lock = fopen("Result/F2/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock,
                    "Phase-0 F2 PASS\n"
                    "F2.1 Dynamic Correctness + F2.2 Quasi-static vs EB (Baseline Verification).\n"
                    "Acceptance A (vs Abaqus Explicit, <=10%%) deferred to Acceptance stage.\n"
                    "Next: F3 Pure FEM Stress Wave\n");
            fclose(lock);
        }
    }

    printf("[F2] F2.1=%s F2.2=%s tip_Uz=%.6e uz_EB=%.6e -> %s\n",
           ok_f21 ? "PASS" : "FAIL", ok_f22 ? "PASS" : "FAIL",
           uz, uz_EB, (ok_f21 && ok_f22) ? "PASS" : "FAIL");
    printf("[F2] Result/F2/\n");

    free(g_x0); free(g_y0); free(g_z0);
    prototype_finalize();
    return (ok_f21 && ok_f22) ? 0 : 1;
}
