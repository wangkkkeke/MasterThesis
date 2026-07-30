/*
 * Phase-0 F2.6 — Quasi-static Convergence Audit (diagnostic, NOT a Benchmark)
 *
 * Scope is deliberately narrow and separate from F2.5:
 *   F2.5 = element capability boundary (shear locking / mesh sensitivity),
 *          FROZEN, not touched here.
 *   F2.6 = for a few F2.5 cells where tip displacement looks converged but
 *          reaction/residual still looked large, answer:
 *          "is this a convergence-quality issue, or something else?"
 *
 * Reuses the exact geometry/material/BC/load skeleton from F2 / F2.5.
 * Does not modify or overwrite any F2.5 file.
 *
 * For each selected (L/H, nx) cell:
 *   - Estimate the analytic EB cantilever 1st-mode period T1
 *       omega1 = 1.875^2 * sqrt(E*Izz / (rho*A*L^4)),  T1 = 2*pi/omega1
 *   - Run the same kinetic-damping quasi-static loop as F2/F2.5, logging a
 *     time series of: time, KE, SE, KE/SE, reaction_err%, residual_rel%
 *   - On reaching the residual-based settle criterion, keep running for an
 *     additional ~2.5*T1 of free decay (load held constant, damping still
 *     on), continuing to log, then compare reaction/residual at "settle"
 *     vs "after extension" to see whether they were still drifting.
 *
 * Answers written to the report, per case:
 *   (1) Truly quasi-static? (KE/SE and residual_rel at the end)
 *   (2) Was loading ramp slow enough? (tramp / T1)
 *   (3) Did reaction keep drifting during free-decay extension?
 *   (4) Attribution: convergence-tolerance too loose / locking-related
 *       stiffness ill-conditioning / something else (flagged, not decided
 *       automatically — final wording is manual).
 *
 * Result/F2.6/{curve/case_LH<>_nx<>.csv, log/report.txt}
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

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static double *g_x0, *g_y0, *g_z0;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\F2.6 mkdir Result\\F2.6");
    system("if not exist Result\\F2.6\\curve mkdir Result\\F2.6\\curve");
    system("if not exist Result\\F2.6\\log mkdir Result\\F2.6\\log");
#else
    system("mkdir -p \"Result/F2.6/curve\" \"Result/F2.6/log\"");
#endif
}

/* ===================== Geometry (same skeleton as F2 / F2.5) ===================== */

static int build_mesh(int nx, int ny, int nz, double L, double W, double H)
{
    int ix, iy, iz;
    int nxp = nx + 1, nyp = ny + 1, nzp = nz + 1;
    int n_nodes = nxp * nyp * nzp;
    double dx = L / (double)nx;
    double dy = W / (double)ny;
    double dz = H / (double)nz;

    if (n_nodes > proto_cap_node || nx * ny * nz * 5 > proto_cap_tet) {
        fprintf(stderr, "[F2.6] mesh exceeds capacity\n");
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
    return 0;
}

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

static void zero_velocity(void)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
    }
}

/* L2 norm of net nodal force over FREE nodes only (residual force vector). */
static double residual_l2_norm(void)
{
    int i;
    double s = 0.0;
    for (i = 0; i < node_num; ++i) {
        if (is_fixed_node(i)) {
            continue;
        }
        s += node_fx[i] * node_fx[i] + node_fy[i] * node_fy[i] + node_fz[i] * node_fz[i];
    }
    return sqrt(s);
}

static double reaction_rz(void)
{
    int i;
    double rz = 0.0;
    for (i = 0; i < node_num; ++i) {
        if (is_fixed_node(i)) {
            rz += node_fz[i];
        }
    }
    return rz;
}

static int any_nan(void)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        if (!isfinite(node_x[i]) || !isfinite(node_z[i]) || !isfinite(node_vz[i])) {
            return 1;
        }
    }
    return 0;
}

/* ===================== One case ===================== */

static int run_case(double L, double W, double H, int nx, int ny, int nz,
                    double E, double nu, double rho, FILE *rep)
{
    const double uz_target = -1.0e-3;
    const double t_ramp = 1.0e-3;
    const double damp = 60.0;
    const double residual_tol = 2.0e-3;
    const int settle_streak_needed = 500;
    const double CFL_SAFETY = 0.25;
    const long STEP_HARD_CAP = 3000000;

    double Izz = W * H * H * H / 12.0;
    double Fz = uz_target * 3.0 * E * Izz / (L * L * L);
    double A = W * H;
    double c_wave = sqrt(E / rho);

    /* Analytic EB cantilever 1st mode: omega1 = (1.875)^2 * sqrt(EI/(rho*A*L^4)) */
    double beta1L = 1.875104069;
    double omega1 = (beta1L * beta1L) * sqrt(E * Izz / (rho * A * L * L * L * L));
    double T1 = 2.0 * M_PI / omega1;

    double dx = L / (double)nx, dy = W / (double)ny, dz = H / (double)nz;
    double min_edge = dx;
    double DT;
    long max_steps, extend_steps;

    FILE *csv;
    char fname[256];

    double Fnow, ke, se, residual, rz;
    long step;
    int i, settle_streak = 0, converged = 0, nan_hit = 0;
    double ke_prev = 0.0;
    long settle_step = -1;
    double reaction_err_at_settle = 0.0, residual_rel_at_settle = 0.0;
    double reaction_err_at_end = 0.0, residual_rel_at_end = 0.0;
    double ke_se_at_settle = 0.0, ke_se_at_end = 0.0;
    long log_every;

    if (dy < min_edge) min_edge = dy;
    if (dz < min_edge) min_edge = dz;
    DT = CFL_SAFETY * min_edge / c_wave;
    max_steps = (long)(0.06 / DT) + 1;
    if (max_steps > STEP_HARD_CAP) max_steps = STEP_HARD_CAP;
    extend_steps = (long)(2.5 * T1 / DT) + 1;

    if (build_mesh(nx, ny, nz, L, W, H) != 0) {
        return -1;
    }

    g_x0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    if (!g_x0 || !g_y0 || !g_z0) {
        free(g_x0); free(g_y0); free(g_z0);
        return -1;
    }
    for (i = 0; i < node_num; ++i) {
        g_x0[i] = node_x[i];
        g_y0[i] = node_y[i];
        g_z0[i] = node_z[i];
    }

    fem_set_material(E, nu, rho);
    fem_set_damping(damp);
    if (fem_setup_from_current_mesh() != 0) {
        free(g_x0); free(g_y0); free(g_z0);
        return -1;
    }
    apply_bc();

    proto_dt = DT;
    proto_time = 0.0;

    sprintf(fname, "Result/F2.6/curve/case_LH%.0f_nx%d.csv", L / H, nx);
    csv = fopen(fname, "w");
    if (csv) {
        fprintf(csv, "time,KE,SE,KE_over_SE,reaction_err_pct,residual_rel_pct,phase\n");
    }

    log_every = max_steps / 4000;
    if (log_every < 1) log_every = 1;

    for (step = 0; step <= max_steps + extend_steps; ++step) {
        Fnow = (proto_time < t_ramp) ? Fz * (proto_time / t_ramp) : Fz;
        clear_node_force();
        apply_tip_load_z(L, Fnow);
        fem_step();

        if (any_nan()) {
            nan_hit = 1;
            break;
        }

        if (proto_time > t_ramp) {
            fem_compute_energies(&ke, &se);
            if (ke < ke_prev && ke_prev > 1.0e-14) {
                zero_velocity();
                ke = 0.0;
            }
            ke_prev = ke;

            residual = residual_l2_norm();
            if (residual < residual_tol * fabs(Fz)) {
                settle_streak++;
            } else {
                settle_streak = 0;
            }

            if (csv && (step % log_every == 0)) {
                double ke_se = (se > 1.0e-30) ? ke / se : 0.0;
                rz = reaction_rz();
                fprintf(csv, "%.8e,%.6e,%.6e,%.6e,%.4f,%.4f,%s\n",
                        proto_time, ke, se, ke_se,
                        fabs(rz - Fz) / (fabs(Fz) + 1.0e-30) * 100.0,
                        residual / (fabs(Fz) + 1.0e-30) * 100.0,
                        settle_step < 0 ? "settling" : "extension");
            }

            if (!converged && settle_streak >= settle_streak_needed) {
                converged = 1;
                settle_step = step;
                fem_compute_energies(&ke, &se);
                rz = reaction_rz();
                ke_se_at_settle = (se > 1.0e-30) ? ke / se : 0.0;
                reaction_err_at_settle = fabs(rz - Fz) / (fabs(Fz) + 1.0e-30) * 100.0;
                residual_rel_at_settle = residual_l2_norm() / (fabs(Fz) + 1.0e-30) * 100.0;
            }

            if (converged && step >= settle_step + extend_steps) {
                break;
            }
        }
        proto_time += proto_dt;
    }

    fem_compute_energies(&ke, &se);
    rz = reaction_rz();
    ke_se_at_end = (se > 1.0e-30) ? ke / se : 0.0;
    reaction_err_at_end = fabs(rz - Fz) / (fabs(Fz) + 1.0e-30) * 100.0;
    residual_rel_at_end = residual_l2_norm() / (fabs(Fz) + 1.0e-30) * 100.0;

    if (csv) fclose(csv);

    fprintf(rep, "\n--- L/H=%.0f nx=%d ---\n", L / H, nx);
    fprintf(rep, "T1 (EB 1st mode)   = %.4e s ;  tramp = %.4e s ;  tramp/T1 = %.4f\n",
            T1, t_ramp, t_ramp / T1);
    fprintf(rep, "dt = %.4e ; max_steps(settle window) = %ld ; extend_steps(~2.5*T1) = %ld\n",
            DT, max_steps, extend_steps);
    if (nan_hit) {
        fprintf(rep, "HARD_FAIL: NaN/Inf encountered.\n");
        free(g_x0); free(g_y0); free(g_z0);
        return -1;
    }
    if (!converged) {
        fprintf(rep, "NOT CONVERGED within settle window (settle_streak never reached %d).\n",
                settle_streak_needed);
    } else {
        fprintf(rep, "At settle   (step=%ld): KE/SE=%.4e  reaction_err=%.2f%%  residual_rel=%.2f%%\n",
                settle_step, ke_se_at_settle, reaction_err_at_settle, residual_rel_at_settle);
        fprintf(rep, "After +2.5*T1 free decay: KE/SE=%.4e  reaction_err=%.2f%%  residual_rel=%.2f%%\n",
                ke_se_at_end, reaction_err_at_end, residual_rel_at_end);
        fprintf(rep, "Drift during extension: d(reaction_err)=%.2f pct-pt ; d(residual_rel)=%.2f pct-pt\n",
                reaction_err_at_end - reaction_err_at_settle,
                residual_rel_at_end - residual_rel_at_settle);
    }
    fprintf(rep, "Time series: %s\n", fname);

    free(g_x0); free(g_y0); free(g_z0);
    g_x0 = g_y0 = g_z0 = 0;

    return 0;
}

int main(void)
{
    const double W = 0.01, H = 0.01;
    const double E = 6.0e10, nu = 0.20, rho = 2000.0;

    /* 5 selected cells from F2.5 (not the full 16), per audit scope. */
    const double LH_case[]  = { 10.0, 50.0, 50.0, 100.0, 100.0 };
    const int    nx_case[]  = { 96,   48,   96,   48,    96   };
    const int n_case = (int)(sizeof(LH_case) / sizeof(LH_case[0]));
    int ic;

    int max_nn = 0;
    FILE *rep;

    printf("[F2.6] Quasi-static Convergence Audit (diagnostic; not a Benchmark)\n");
    ensure_dirs();

    for (ic = 0; ic < n_case; ++ic) {
        int nx = nx_case[ic];
        int nn = (nx + 1) * 3 * 3;
        if (nn > max_nn) max_nn = nn;
    }

    rep = fopen("Result/F2.6/log/report.txt", "w");
    if (!rep) return 1;
    fprintf(rep, "Phase-0 F2.6 - Quasi-static Convergence Audit (diagnostic, not a Benchmark)\n");
    fprintf(rep, "Scope: does NOT re-derive shear locking (see F2.5, frozen). Answers only:\n");
    fprintf(rep, "why does reaction/residual error stay large at high L/H even though tip_uz looks converged?\n");
    fprintf(rep, "Fixed: W=H=%.4f E=%.3e nu=%.2f rho=%.1f uz_target=-1.0e-3 t_ramp=1.0e-3\n", W, E, nu, rho);

    for (ic = 0; ic < n_case; ++ic) {
        double LH = LH_case[ic];
        double L = LH * H;
        int nx = nx_case[ic];
        int rc;

        if (prototype_initialize(max_nn + 8, max_nn * 5 + 8, 8, 8) != 0) {
            fprintf(rep, "\n--- L/H=%.0f nx=%d --- INIT_FAIL\n", LH, nx);
            continue;
        }
        rc = run_case(L, W, H, nx, 2, 2, E, nu, rho, rep);
        fflush(rep);
        printf("[F2.6] L/H=%.0f nx=%d done rc=%d\n", LH, nx, rc);
        fflush(stdout);
        prototype_finalize();
    }

    fprintf(rep, "\n=================================================================\n");
    fprintf(rep, "Read this report's per-case blocks manually and fill in the 4 answers:\n");
    fprintf(rep, "(1) Truly quasi-static? look at 'After +2.5*T1 free decay' KE/SE and residual_rel.\n");
    fprintf(rep, "(2) Ramp slow enough? look at tramp/T1 (>>1 is safely slow, ~O(1) or less is suspect).\n");
    fprintf(rep, "(3) Still drifting? look at 'Drift during extension' - near 0 means settle was real.\n");
    fprintf(rep, "(4) Attribution left to manual review using the above three.\n");
    fclose(rep);

    printf("[F2.6] Result/F2.6/log/report.txt\n");
    return 0;
}
