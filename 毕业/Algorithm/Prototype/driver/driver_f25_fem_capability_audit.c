/*
 * Phase-0 F2.5 — FEM Capability Audit (diagnostic, NOT a Benchmark)
 *
 * Purpose: quantify how the linear-tet explicit FEM kernel behaves across
 * slenderness ratio (L/H) and mesh density, to separate "known element
 * limitation (shear locking)" from "possible implementation issue" BEFORE
 * F3 / Acceptance A. This is not a pass/fail gate; it produces a table +
 * a diagnosis, per Phase 2.5 audit doctrine used elsewhere in this repo
 * (Contact Bond Physical/Topology Audit).
 *
 * Matrix: L/H in {10, 20, 50, 100} x nx in {12, 24, 48, 96} (ny=nz=2 fixed,
 * the locking-prone cross-section resolution). For each cell, run a Pure
 * FEM cantilever (same skeleton as F2) to quasi-static and record the
 * relative error vs Euler-Bernoulli.
 *
 * Load is derived from a fixed target EB displacement (uz_target) so that
 * every cell is small-strain and directly comparable:
 *   Fz = uz_target * 3*E*Izz / L^3   =>   uz_EB == uz_target (by construction)
 *
 * Diagnosis heuristic (reported, not a strict gate):
 *   - If err(nx) barely changes with mesh refinement at fixed L/H  -> locking-dominated
 *   - If err(nx) drops significantly with refinement               -> discretization-dominated
 *   - If err grows/non-monotonic or unstable                       -> flag for implementation review
 *
 * Result/F2.5/{curve/sweep.csv, log/report.txt}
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

static double *g_x0, *g_y0, *g_z0;
static int g_cap = 0;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\F2.5 mkdir Result\\F2.5");
    system("if not exist Result\\F2.5\\curve mkdir Result\\F2.5\\curve");
    system("if not exist Result\\F2.5\\log mkdir Result\\F2.5\\log");
#else
    system("mkdir -p \"Result/F2.5/curve\" \"Result/F2.5/log\"");
#endif
}

/* ===================== Geometry (same skeleton as F2) ===================== */

static int build_mesh(int nx, int ny, int nz, double L, double W, double H)
{
    int ix, iy, iz;
    int nxp = nx + 1, nyp = ny + 1, nzp = nz + 1;
    int n_nodes = nxp * nyp * nzp;
    double dx = L / (double)nx;
    double dy = W / (double)ny;
    double dz = H / (double)nz;

    if (n_nodes > proto_cap_node || nx * ny * nz * 5 > proto_cap_tet) {
        fprintf(stderr, "[F2.5] mesh exceeds capacity (n_nodes=%d tets=%d)\n",
                n_nodes, nx * ny * nz * 5);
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

static double tip_mean_uz(double L)
{
    int i, n = 0;
    double s = 0.0;
    for (i = 0; i < node_num; ++i) {
        if (fabs(g_x0[i] - L) > 1.0e-9) {
            continue;
        }
        s += node_z[i] - g_z0[i];
        n++;
    }
    return n ? s / (double)n : 0.0;
}

static void zero_velocity(void)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
    }
}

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

/*
 * Run one (L/H, nx) cell to quasi-static and return diagnostics.
 * Returns 0 on numerically clean completion (converged or not), -1 on
 * hard failure (mesh/alloc/NaN).
 */
static int run_case(double L, double W, double H, int nx, int ny, int nz,
                    double E, double nu, double rho, double DT, long max_steps,
                    double *out_uz_num, double *out_uz_EB, int *out_converged,
                    long *out_steps_used, double *out_rz, double *out_Fz)
{
    const double uz_target = -1.0e-3; /* small-strain, comparable across all cells */
    const double t_ramp = 1.0e-3;
    const double damp = 60.0;
    const double residual_tol = 2.0e-3;
    const int settle_streak_needed = 500;

    double Izz = W * H * H * H / 12.0;
    double Fz = uz_target * 3.0 * E * Izz / (L * L * L);
    double uz_EB = uz_target;

    double Fnow, ke, se, residual, rz;
    long step;
    int i, settle_streak = 0, converged = 0, nan_hit = 0;
    double ke_prev = 0.0;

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

    for (step = 0; step <= max_steps; ++step) {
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

            residual = max_free_node_residual();
            if (residual < residual_tol * fabs(Fz)) {
                settle_streak++;
            } else {
                settle_streak = 0;
            }
            if (settle_streak >= settle_streak_needed) {
                converged = 1;
                break;
            }
        }
        proto_time += proto_dt;
    }

    rz = 0.0;
    for (i = 0; i < node_num; ++i) {
        if (is_fixed_node(i)) {
            rz += node_fz[i];
        }
    }

    *out_uz_num = tip_mean_uz(L);
    *out_uz_EB = uz_EB;
    *out_converged = converged && !nan_hit;
    *out_steps_used = step;
    *out_rz = rz;
    *out_Fz = Fz;

    free(g_x0); free(g_y0); free(g_z0);
    g_x0 = g_y0 = g_z0 = 0;

    return nan_hit ? -1 : 0;
}

int main(void)
{
    const double W = 0.01, H = 0.01;
    const double E = 6.0e10, nu = 0.20, rho = 2000.0;
    const double CFL_SAFETY = 0.25;
    const double SIM_TIME_CAP = 0.06;   /* target simulated settle time */
    const long STEP_HARD_CAP = 2000000; /* absolute step ceiling per cell */
    const double c_wave = sqrt(E / rho);

    const double LH_list[] = { 10.0, 20.0, 50.0, 100.0 };
    const int nx_list[] = { 12, 24, 48, 96 };
    const int n_LH = (int)(sizeof(LH_list) / sizeof(LH_list[0]));
    const int n_nx = (int)(sizeof(nx_list) / sizeof(nx_list[0]));
    const int ny = 2, nz = 2;

    FILE *csv, *rep;
    int iLH, iNx;
    int any_hard_fail = 0;

    printf("[F2.5] FEM Capability Audit (diagnostic; not a Benchmark)\n");
    ensure_dirs();

    g_cap = 0;
    for (iLH = 0; iLH < n_LH; ++iLH) {
        for (iNx = 0; iNx < n_nx; ++iNx) {
            int nxp = nx_list[iNx] + 1, nyp = ny + 1, nzp = nz + 1;
            int nn = nxp * nyp * nzp;
            int nt = nx_list[iNx] * ny * nz * 5;
            if (nn > g_cap) g_cap = nn;
            (void)nt;
        }
    }

    csv = fopen("Result/F2.5/curve/sweep.csv", "w");
    rep = fopen("Result/F2.5/log/report.txt", "w");
    if (!csv || !rep) {
        return 1;
    }
    fprintf(csv, "L_over_H,nx,ny,nz,L,dt,uz_num,uz_EB,rel_err_pct,converged,steps_used,rz,Fz,reaction_err_pct\n");

    fprintf(rep, "Phase-0 F2.5 - FEM Capability Audit (diagnostic, not a Benchmark)\n\n");
    fprintf(rep, "Fixed: W=H=%.4f E=%.3e nu=%.2f rho=%.1f uz_target=-1.0e-3\n", W, E, nu, rho);
    fprintf(rep, "dt is per-cell: dt = %.2f * min(dx,dy,dz)/c_wave, c_wave=sqrt(E/rho)=%.1f m/s\n", CFL_SAFETY, c_wave);
    fprintf(rep, "Matrix: L/H in {10,20,50,100} x nx in {12,24,48,96} (ny=nz=2)\n\n");
    fprintf(rep, "L/H\tnx\trel_err%%\tconverged\tsteps\treaction_err%%\n");

    for (iLH = 0; iLH < n_LH; ++iLH) {
        double LH = LH_list[iLH];
        double L = LH * H;
        for (iNx = 0; iNx < n_nx; ++iNx) {
            int nx = nx_list[iNx];
            double uz_num, uz_EB, rz, Fz;
            int converged;
            long steps_used;
            int rc;
            double dx = L / (double)nx, dy = W / (double)ny, dz = H / (double)nz;
            double min_edge = dx;
            long max_steps;
            double DT;
            if (dy < min_edge) min_edge = dy;
            if (dz < min_edge) min_edge = dz;
            DT = CFL_SAFETY * min_edge / c_wave;
            max_steps = (long)(SIM_TIME_CAP / DT) + 1;
            if (max_steps > STEP_HARD_CAP) max_steps = STEP_HARD_CAP;

            if (prototype_initialize(g_cap + 8, g_cap * 5 + 8, 8, 8) != 0) {
                any_hard_fail = 1;
                continue;
            }

            rc = run_case(L, W, H, nx, ny, nz, E, nu, rho, DT, max_steps,
                         &uz_num, &uz_EB, &converged, &steps_used, &rz, &Fz);

            if (rc != 0) {
                fprintf(rep, "%.0f\t%d\tHARD_FAIL (mesh/alloc/NaN)\n", LH, nx);
                fflush(rep);
                printf("[F2.5] L/H=%.0f nx=%d HARD_FAIL\n", LH, nx);
                fflush(stdout);
                any_hard_fail = 1;
                prototype_finalize();
                continue;
            }

            {
                double err_pct = fabs(uz_num - uz_EB) / (fabs(uz_EB) + 1.0e-30) * 100.0;
                double react_err_pct = fabs(rz - Fz) / (fabs(Fz) + 1.0e-30) * 100.0;
                fprintf(csv, "%.1f,%d,%d,%d,%.6f,%.4e,%.8e,%.8e,%.4f,%d,%ld,%.6e,%.6e,%.4f\n",
                        LH, nx, ny, nz, L, DT, uz_num, uz_EB, err_pct, converged, steps_used,
                        rz, Fz, react_err_pct);
                fprintf(rep, "%.0f\t%d\t%.2f\t%s\t%ld\t%.2f\n",
                        LH, nx, err_pct, converged ? "yes" : "NO", steps_used, react_err_pct);
                printf("[F2.5] L/H=%.0f nx=%d err=%.2f%% converged=%s steps=%ld\n",
                       LH, nx, err_pct, converged ? "yes" : "NO", steps_used);
                fflush(stdout);
                fflush(csv);
                fflush(rep);
            }

            prototype_finalize();
        }
        fprintf(rep, "\n");
        fflush(rep);
    }

    fprintf(rep, "\nDiagnosis (heuristic, read manually against the table above):\n");
    fprintf(rep, "  - err(nx) flat across mesh refinement at fixed L/H  => locking-dominated (element property)\n");
    fprintf(rep, "  - err(nx) drops clearly with mesh refinement        => discretization-dominated (mesh too coarse)\n");
    fprintf(rep, "  - err grows / non-monotonic / not converged / NaN   => flag for FEM implementation review\n");
    fprintf(rep, "\nThis driver does not assign PASS/FAIL; see Result/F2.5/curve/sweep.csv for the\n");
    fprintf(rep, "full Relative-Error-vs-Slenderness x Mesh-Density table used for the diagnosis.\n");
    fprintf(rep, "Any hard failures (mesh/alloc/NaN): %s\n", any_hard_fail ? "YES (see above)" : "none");
    fprintf(rep, "Next: F3 Pure FEM Stress Wave (after this audit's diagnosis is reviewed).\n");

    fclose(csv);
    fclose(rep);

    printf("[F2.5] Result/F2.5/curve/sweep.csv\n");
    printf("[F2.5] Result/F2.5/log/report.txt\n");
    return any_hard_fail ? 1 : 0;
}
