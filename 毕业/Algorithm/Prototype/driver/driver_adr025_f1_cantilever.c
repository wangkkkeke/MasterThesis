/*
 * ADR025 Stage-1 F1 — Cantilever acceptance packaging
 *
 * Reuses the same WBS-4.1 pure-FEM cantilever as Phase-0 F2 (do not modify
 * frozen F2 driver semantics). Writes Result/ADR025_F1/ with tiered gates:
 *
 *   F1.1 Foundation (hard for Stage-1 close / unblock S0):
 *        dynamic correctness (mass, reaction, energy, nan, inversion)
 *   F1.2 Large-deflection indicator (project Acceptance A):
 *        |tip_Uz|_peak > 2 * min(W,H)
 *   F1.3 Vs commercial/ref ≤10% (project Acceptance A):
 *        Result/ADR025_F1/ref/tip_history.csv if supplied
 *        (same columns as docs/Abaqus_Cantilever_WBS41.md)
 *
 * Linear 4-node tets shear-lock in slender bending; F1.2/F1.3 may remain
 * OPEN while F1.1 is PASS. That split is intentional (ADR025 + attachment 2/4).
 *
 * Build: make adr025_f1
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

#define OUT_DIR "Result/ADR025_F1"

static double *g_x0, *g_y0, *g_z0;
static double g_peak_abs_uz = 0.0;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\ADR025_F1 mkdir Result\\ADR025_F1");
    system("if not exist Result\\ADR025_F1\\curve mkdir Result\\ADR025_F1\\curve");
    system("if not exist Result\\ADR025_F1\\report mkdir Result\\ADR025_F1\\report");
    system("if not exist Result\\ADR025_F1\\ref mkdir Result\\ADR025_F1\\ref");
#else
    system("mkdir -p " OUT_DIR "/curve " OUT_DIR "/report " OUT_DIR "/ref");
#endif
}

static int build_mesh(int nx, int ny, int nz, double L, double W, double H)
{
    int ix, iy, iz;
    int nxp = nx + 1, nyp = ny + 1, nzp = nz + 1;
    int n_nodes = nxp * nyp * nzp;
    double dx = L / (double)nx;
    double dy = W / (double)ny;
    double dz = H / (double)nz;

    if (n_nodes > proto_cap_node || nx * ny * nz * 5 > proto_cap_tet) {
        fprintf(stderr, "[ADR025-F1] mesh exceeds capacity\n");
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
    printf("[ADR025-F1] mesh nodes=%d tets=%d nx=%d ny=%d nz=%d\n",
           node_num, tet_num, nx, ny, nz);
    return 0;
}

static void apply_bc(void)
{
    int i;
    fem_clear_bc();
    for (i = 0; i < node_num; ++i) {
        if (g_x0[i] <= 1.0e-12) fem_fix_node(i);
    }
}

static int is_fixed_node(int i) { return g_x0[i] <= 1.0e-12; }

static void clear_node_force(void)
{
    int i;
    for (i = 0; i < node_num; ++i)
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
}

static void apply_tip_load_z(double L, double Fz)
{
    int i, n = 0;
    for (i = 0; i < node_num; ++i)
        if (fabs(g_x0[i] - L) < 1.0e-9) n++;
    if (n == 0) return;
    for (i = 0; i < node_num; ++i)
        if (fabs(g_x0[i] - L) < 1.0e-9)
            node_fz[i] += Fz / (double)n;
}

static void tip_mean_disp_vel(double L,
                              double *ux, double *uy, double *uz,
                              double *vx, double *vy, double *vz)
{
    int i, n = 0;
    double sx = 0, sy = 0, sz = 0, svx = 0, svy = 0, svz = 0;
    for (i = 0; i < node_num; ++i) {
        if (fabs(g_x0[i] - L) > 1.0e-9) continue;
        sx += node_x[i] - g_x0[i];
        sy += node_y[i] - g_y0[i];
        sz += node_z[i] - g_z0[i];
        svx += node_vx[i]; svy += node_vy[i]; svz += node_vz[i];
        n++;
    }
    if (n == 0) {
        *ux = *uy = *uz = *vx = *vy = *vz = 0.0;
        return;
    }
    *ux = sx / n; *uy = sy / n; *uz = sz / n;
    *vx = svx / n; *vy = svy / n; *vz = svz / n;
}

static void fixed_end_reaction(double *rx, double *ry, double *rz)
{
    int i;
    double sx = 0, sy = 0, sz = 0;
    for (i = 0; i < node_num; ++i) {
        if (!is_fixed_node(i)) continue;
        sx += node_fx[i]; sy += node_fy[i]; sz += node_fz[i];
    }
    *rx = sx; *ry = sy; *rz = sz;
}

static int any_nan(void)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        if (!isfinite(node_x[i]) || !isfinite(node_y[i]) || !isfinite(node_z[i]) ||
            !isfinite(node_vx[i]) || !isfinite(node_vy[i]) || !isfinite(node_vz[i]))
            return 1;
    }
    return 0;
}

static double tet_signed_volume(int n1, int n2, int n3, int n4)
{
    double x1 = node_x[n1], y1 = node_y[n1], z1 = node_z[n1];
    double x2 = node_x[n2], y2 = node_y[n2], z2 = node_z[n2];
    double x3 = node_x[n3], y3 = node_y[n3], z3 = node_z[n3];
    double x4 = node_x[n4], y4 = node_y[n4], z4 = node_z[n4];
    return (x2 - x1) * ((y3 - y1) * (z4 - z1) - (z3 - z1) * (y4 - y1))
         - (y2 - y1) * ((x3 - x1) * (z4 - z1) - (z3 - z1) * (x4 - x1))
         + (z2 - z1) * ((x3 - x1) * (y4 - y1) - (y3 - y1) * (x4 - x1));
}

static int count_inverted_tets(void)
{
    int e, n = 0;
    for (e = 0; e < tet_num; ++e) {
        if (tet_signed_volume(tet_node1[e], tet_node2[e], tet_node3[e],
                              tet_node4[e]) <= 0.0)
            n++;
    }
    return n;
}

static double total_mass(void)
{
    int i;
    double m = 0.0;
    for (i = 0; i < node_num; ++i) m += node_mass[i];
    return m;
}

static void zero_velocity(void)
{
    int i;
    for (i = 0; i < node_num; ++i)
        node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
}

static double max_free_node_residual(void)
{
    int i;
    double best = 0.0;
    for (i = 0; i < node_num; ++i) {
        double f;
        if (is_fixed_node(i)) continue;
        f = sqrt(node_fx[i] * node_fx[i] + node_fy[i] * node_fy[i] +
                 node_fz[i] * node_fz[i]);
        if (f > best) best = f;
    }
    return best;
}

static int read_ref_peak_uz(const char *path, double *peak_uz)
{
    FILE *fp = fopen(path, "r");
    char line[512];
    int first = 1;
    double best = 0.0;
    if (!fp) return -1;
    while (fgets(line, sizeof(line), fp)) {
        double t, ux, uy, uz;
        if (first) { first = 0; continue; }
        if (sscanf(line, "%lf,%lf,%lf,%lf", &t, &ux, &uy, &uz) >= 4) {
            if (fabs(uz) > best) best = fabs(uz);
        }
    }
    fclose(fp);
    *peak_uz = best;
    return 0;
}

int main(void)
{
    /* WBS-4.1 / Abaqus_Cantilever_WBS41.md */
    const double L = 1.0, W = 0.01, H = 0.01;
    const int nx = 12, ny = 2, nz = 2;
    const double E = 6.0e10, nu = 0.20, rho = 2000.0;
    const double Fz = -80.0;
    const double t_ramp = 1.0e-3;
    const double DT = 1.0e-7;
    const long N_STEPS = 1200000;
    const double damp = 60.0;
    const double section_char = (W < H) ? W : H;
    const double large_def_need = 2.0 * section_char;

    const double Izz = W * H * H * H / 12.0;
    const double uz_EB = Fz * L * L * L / (3.0 * E * Izz);

    double ux, uy, uz, vx, vy, vz, ke, se;
    double rx, ry, rz, Fnow;
    double mass0;
    long step;
    int i;
    int fail_nan = 0, fail_mass = 0, fail_react = 0, fail_energy = 0, fail_inv = 0;
    int ok_f11, ok_f12, ok_f13, have_ref;
    int stage1_close; /* Foundation only */
    double ke_prev = 0.0, residual, ref_peak = 0.0, err_ref = -1.0;
    int settle_streak = 0;
    const int settle_streak_needed = 500;
    const double residual_tol = 2.0e-3;
    FILE *csv, *rep, *gates;

    printf("[ADR025-F1] Cantilever Stage-1 | WBS-4.1 L=%.3f Fz=%.1f\n", L, Fz);
    printf("[ADR025-F1] Gates: F1.1 Foundation | F1.2 |u|>2h | F1.3 ref<=10%%\n");
    ensure_dirs();

    if (prototype_initialize(4096, 8192, 8, 8) != 0) return 1;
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
    if (fabs(total_mass() - mass0) / mass0 > 1.0e-9) fail_mass = 1;

    proto_dt = DT;
    proto_time = 0.0;
    g_peak_abs_uz = 0.0;

    csv = fopen(OUT_DIR "/curve/tip_history.csv", "w");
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
            if (fabs(uz) > g_peak_abs_uz) g_peak_abs_uz = fabs(uz);
            fprintf(csv, "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                    proto_time, ux, uy, uz, vx, vy, vz, ke, se, ke + se);
        }

        if (step % 20000 == 0) {
            tip_mean_disp_vel(L, &ux, &uy, &uz, &vx, &vy, &vz);
            if (fabs(uz) > g_peak_abs_uz) g_peak_abs_uz = fabs(uz);
            fem_compute_energies(&ke, &se);
            printf("[ADR025-F1] step=%ld t=%.4e uz=%.6e peak|u|=%.6e KE=%.2e\n",
                   step, proto_time, uz, g_peak_abs_uz, ke);
        }

        if (proto_time > t_ramp) {
            residual = max_free_node_residual();
            if (residual < residual_tol * fabs(Fz)) settle_streak++;
            else settle_streak = 0;
            if (settle_streak >= settle_streak_needed) {
                printf("[ADR025-F1] quasi-static stop t=%.4e residual=%.3e\n",
                       proto_time, residual);
                break;
            }
        }
        proto_time += proto_dt;
    }
    fclose(csv);

    tip_mean_disp_vel(L, &ux, &uy, &uz, &vx, &vy, &vz);
    if (fabs(uz) > g_peak_abs_uz) g_peak_abs_uz = fabs(uz);
    fem_compute_energies(&ke, &se);
    fixed_end_reaction(&rx, &ry, &rz);

    if (fabs(rz - Fz) / (fabs(Fz) + 1.0e-30) > 0.05) fail_react = 1;
    if (!isfinite(ke) || !isfinite(se) || (se > 1.0e-12 && ke / se > 1.0e-3) ||
        (se <= 1.0e-12 && ke > 1.0e-6))
        fail_energy = 1;
    if (count_inverted_tets() > 0) fail_inv = 1;

    ok_f11 = !(fail_nan || fail_mass || fail_react || fail_energy || fail_inv);
    ok_f12 = (g_peak_abs_uz > large_def_need) ? 1 : 0;

    have_ref = (read_ref_peak_uz(OUT_DIR "/ref/tip_history.csv", &ref_peak) == 0) ||
               (read_ref_peak_uz("Result/F2/abaqus_ref/tip_history.csv", &ref_peak) == 0);
    if (have_ref) {
        err_ref = fabs(g_peak_abs_uz - ref_peak) / (ref_peak + 1.0e-30);
        ok_f13 = (err_ref <= 0.10) ? 1 : 0;
    } else {
        ok_f13 = 0; /* PENDING treated as not PASS */
    }

    stage1_close = ok_f11; /* Foundation closes Stage-1 for ADR025 S0 unblock */

    rep = fopen(OUT_DIR "/report/F1_Report.md", "w");
    if (rep) {
        fprintf(rep, "# ADR025 F1 — Cantilever (Stage 1)\n\n");
        fprintf(rep, "**Driver:** `driver/driver_adr025_f1_cantilever.c`  \n");
        fprintf(rep, "**Setup:** WBS-4.1 / `docs/Abaqus_Cantilever_WBS41.md`  \n");
        fprintf(rep, "**Related:** Phase-0 F2 foundation (same mesh/load)\n\n");

        fprintf(rep, "## Case\n\n");
        fprintf(rep, "| Item | Value |\n|------|------:|\n");
        fprintf(rep, "| L×W×H | %.3f × %.3f × %.3f m |\n", L, W, H);
        fprintf(rep, "| mesh nx,ny,nz | %d, %d, %d |\n", nx, ny, nz);
        fprintf(rep, "| E, nu, rho | %.3e, %.2f, %.0f |\n", E, nu, rho);
        fprintf(rep, "| Fz, t_ramp, dt | %.1f N, %.1e s, %.1e s |\n", Fz, t_ramp, DT);
        fprintf(rep, "| uz_EB (linear) | %.6e m |\n", uz_EB);
        fprintf(rep, "| tip_Uz final | %.6e m |\n", uz);
        fprintf(rep, "| peak \\|tip_Uz\\| | %.6e m |\n", g_peak_abs_uz);
        fprintf(rep, "| 2×section | %.6e m |\n\n", large_def_need);

        fprintf(rep, "## Gates\n\n");
        fprintf(rep, "| Gate | Criterion | Result |\n|------|-----------|--------|\n");
        fprintf(rep, "| **F1.1 Foundation** | mass / reaction / energy / NaN / invert | **%s** |\n",
                ok_f11 ? "PASS" : "FAIL");
        fprintf(rep, "| F1.2 Large-def (project) | peak\\|u\\| > 2×min(W,H) | **%s** |\n",
                ok_f12 ? "PASS" : "FAIL");
        if (have_ref)
            fprintf(rep, "| F1.3 vs ref ≤10%% | peak err=%.2f%% (ref=%.6e) | **%s** |\n",
                    err_ref * 100.0, ref_peak, ok_f13 ? "PASS" : "FAIL");
        else
            fprintf(rep, "| F1.3 vs ref ≤10%% | drop CSV at `%s/ref/tip_history.csv` | **PENDING** |\n",
                    OUT_DIR);

        fprintf(rep, "\n### F1.1 detail\n\n");
        fprintf(rep, "- mass: %s (m0=%.6e m=%.6e)\n", fail_mass ? "FAIL" : "PASS", mass0, total_mass());
        fprintf(rep, "- reaction: %s (rz=%.4e vs Fz=%.4e)\n", fail_react ? "FAIL" : "PASS", rz, Fz);
        fprintf(rep, "- energy QS: %s (KE=%.3e SE=%.3e)\n", fail_energy ? "FAIL" : "PASS", ke, se);
        fprintf(rep, "- NaN: %s | inverted tets: %s\n", fail_nan ? "FAIL" : "PASS",
                fail_inv ? "FAIL" : "PASS");

        fprintf(rep, "\n## Stage-1 policy (ADR025)\n\n");
        fprintf(rep, "- **Stage-1 close / S0 unblock** requires **F1.1 PASS** only.\n");
        fprintf(rep, "- **F1.2 + F1.3** = project Attachment acceptance A (parallel track).\n");
        fprintf(rep, "- Linear tet shear-locking explains small tip vs EB; F1.2 may fail until\n");
        fprintf(rep, "  element/mesh upgrade or comparable C3D4 commercial ref is supplied.\n\n");

        fprintf(rep, "## Verdict\n\n");
        fprintf(rep, "| Bundle | Status |\n|--------|--------|\n");
        fprintf(rep, "| Stage-1 Foundation (F1.1) | **%s** |\n",
                stage1_close ? "PASS — proceed Stage-2 S0 Geometry Mask" : "FAIL");
        fprintf(rep, "| Project Acceptance A (F1.2∧F1.3) | **%s** |\n",
                (ok_f12 && ok_f13) ? "PASS" : "OPEN");
        fclose(rep);
    }

    gates = fopen(OUT_DIR "/report/f1_gates.csv", "w");
    if (gates) {
        fprintf(gates, "gate,value,status\n");
        fprintf(gates, "F1.1_foundation,%d,%s\n", ok_f11, ok_f11 ? "PASS" : "FAIL");
        fprintf(gates, "F1.2_large_def_peak_gt_2h,%.16e,%s\n",
                g_peak_abs_uz, ok_f12 ? "PASS" : "FAIL");
        fprintf(gates, "large_def_threshold,%.16e,\n", large_def_need);
        fprintf(gates, "tip_Uz_final,%.16e,\n", uz);
        fprintf(gates, "uz_EB,%.16e,\n", uz_EB);
        if (have_ref)
            fprintf(gates, "F1.3_ref_err,%.16e,%s\n", err_ref, ok_f13 ? "PASS" : "FAIL");
        else
            fprintf(gates, "F1.3_ref_err,,PENDING\n");
        fprintf(gates, "stage1_foundation_close,%d,%s\n",
                stage1_close, stage1_close ? "PASS" : "FAIL");
        fclose(gates);
    }

    {
        FILE *t = fopen(OUT_DIR "/report/report.txt", "w");
        if (t) {
            fprintf(t, "ADR025-F1 Stage1_Foundation=%s ProjectAcceptA=%s\n",
                    stage1_close ? "PASS" : "FAIL",
                    (ok_f12 && ok_f13) ? "PASS" : "OPEN");
            fprintf(t, "tip_Uz=%.6e peak|u|=%.6e need_2h=%.6e\n",
                    uz, g_peak_abs_uz, large_def_need);
            fprintf(t, "F1.1=%s F1.2=%s F1.3=%s\n",
                    ok_f11 ? "PASS" : "FAIL",
                    ok_f12 ? "PASS" : "FAIL",
                    have_ref ? (ok_f13 ? "PASS" : "FAIL") : "PENDING");
            fclose(t);
        }
    }

    printf("[ADR025-F1] F1.1=%s F1.2=%s F1.3=%s | Stage1_Foundation=%s\n",
           ok_f11 ? "PASS" : "FAIL",
           ok_f12 ? "PASS" : "FAIL",
           have_ref ? (ok_f13 ? "PASS" : "FAIL") : "PENDING",
           stage1_close ? "PASS" : "FAIL");
    printf("[ADR025-F1] tip=%.6e peak|u|=%.6e need_2h=%.6e -> %s\n",
           uz, g_peak_abs_uz, large_def_need, OUT_DIR);

    free(g_x0); free(g_y0); free(g_z0);
    prototype_finalize();
    /* Exit 0 only if Foundation F1.1 passes (Stage-1 close) */
    return stage1_close ? 0 : 1;
}
