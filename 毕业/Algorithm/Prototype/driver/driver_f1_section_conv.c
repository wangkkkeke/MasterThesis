/*
 * F1 section convergence — Pure FEM only, P=-1 N vs Euler-Bernoulli.
 * ny=nz = 2,4,8; nx = 10*ny (axial sync). No V2.
 * Build: make f1_sec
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

#define OUT_DIR "Result/F1_SectionConv"
#define L_BEAM  1.0
#define W_BEAM  0.01
#define H_BEAM  0.01
#define E_MAT   6.0e10
#define NU_MAT  0.20
#define RHO_MAT 2000.0
#define FZ      (-1.0)
#define T_RAMP  2.0e-3
#define DAMP    120.0
#define CFL     0.25
#define E_ACCEPT 0.10
#define MAX_CLINE 512
#define STEPS_CAP 2000000
#define SAMPLE    2000
#define RESID_TOL 0.20
#define KE_SE_TOL 0.08

static double *g_x0, *g_y0, *g_z0;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\F1_SectionConv mkdir Result\\F1_SectionConv");
    system("if not exist Result\\F1_SectionConv\\report mkdir Result\\F1_SectionConv\\report");
    system("if not exist Result\\F1_SectionConv\\curve mkdir Result\\F1_SectionConv\\curve");
#else
    system("mkdir -p " OUT_DIR "/report " OUT_DIR "/curve");
#endif
}

static int build_mesh(int nx, int ny, int nz)
{
    int ix, iy, iz;
    int nxp = nx + 1, nyp = ny + 1, nzp = nz + 1;
    int n_nodes = nxp * nyp * nzp;
    double dx = L_BEAM / (double)nx;
    double dy = W_BEAM / (double)ny;
    double dz = H_BEAM / (double)nz;

    if (n_nodes > proto_cap_node || nx * ny * nz * 5 > proto_cap_tet)
        return -1;

    node_num = n_nodes;
    for (iz = 0; iz < nzp; ++iz) {
        for (iy = 0; iy < nyp; ++iy) {
            for (ix = 0; ix < nxp; ++ix) {
                int id = ix + nxp * (iy + nyp * iz);
                node_x[id] = dx * (double)ix;
                node_y[id] = dy * (double)iy - 0.5 * W_BEAM;
                node_z[id] = dz * (double)iz - 0.5 * H_BEAM;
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
    printf("[F1-SEC] mesh nodes=%d tets=%d nx=%d ny=%d nz=%d\n",
           node_num, tet_num, nx, ny, nz);
    return 0;
}

static void capture_x0(void)
{
    int i;
    free(g_x0); free(g_y0); free(g_z0);
    g_x0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    for (i = 0; i < node_num; ++i) {
        g_x0[i] = node_x[i];
        g_y0[i] = node_y[i];
        g_z0[i] = node_z[i];
    }
}

static void apply_bc(void)
{
    int i;
    fem_clear_bc();
    for (i = 0; i < node_num; ++i)
        if (g_x0[i] <= 1.0e-12) fem_fix_node(i);
}

static void clear_f(void)
{
    int i;
    for (i = 0; i < node_num; ++i)
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
}

static void tip_load(double Fnow)
{
    int i, n = 0;
    for (i = 0; i < node_num; ++i)
        if (fabs(g_x0[i] - L_BEAM) < 1.0e-9) n++;
    if (n <= 0) return;
    for (i = 0; i < node_num; ++i)
        if (fabs(g_x0[i] - L_BEAM) < 1.0e-9)
            node_fz[i] += Fnow / (double)n;
}

static double tip_uz(void)
{
    int i, n = 0;
    double s = 0;
    for (i = 0; i < node_num; ++i) {
        if (fabs(g_x0[i] - L_BEAM) > 1.0e-9) continue;
        s += node_z[i] - g_z0[i];
        n++;
    }
    return (n > 0) ? s / (double)n : 0.0;
}

static int any_nan(void)
{
    int i;
    for (i = 0; i < node_num; ++i)
        if (!isfinite(node_z[i])) return 1;
    return 0;
}

static void zero_vel(void)
{
    int i;
    for (i = 0; i < node_num; ++i)
        node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
}

static double max_free_resid(void)
{
    int i;
    double b = 0, f;
    for (i = 0; i < node_num; ++i) {
        if (g_x0[i] <= 1.0e-12) continue;
        f = sqrt(node_fx[i] * node_fx[i] + node_fy[i] * node_fy[i] +
                 node_fz[i] * node_fz[i]);
        if (f > b) b = f;
    }
    return b;
}

static double beam_I(void)
{
    return W_BEAM * H_BEAM * H_BEAM * H_BEAM / 12.0;
}

static double w_exact(double x)
{
    double EI = E_MAT * beam_I();
    return FZ * x * x * (3.0 * L_BEAM - x) / (6.0 * EI);
}

static int cmp_dbl(const void *a, const void *b)
{
    double da = *(const double *)a, db = *(const double *)b;
    if (da < db) return -1;
    if (da > db) return 1;
    return 0;
}

static void centerline_rmse(double *rmse, double *max_rel)
{
    int i, j, n = 0, nf = 0;
    double *tmp, xs[MAX_CLINE], ws[MAX_CLINE];
    int *cnt;
    double sse = 0, floor_w, wtip, we;
    *rmse = 0;
    *max_rel = 0;
    tmp = (double *)malloc(sizeof(double) * (size_t)node_num);
    if (!tmp) return;
    for (i = 0; i < node_num; ++i) tmp[i] = g_x0[i];
    qsort(tmp, (size_t)node_num, sizeof(double), cmp_dbl);
    for (i = 0; i < node_num; ++i) {
        if (n == 0 || fabs(tmp[i] - xs[n - 1]) > 1e-9) {
            if (n >= MAX_CLINE) break;
            xs[n++] = tmp[i];
        }
    }
    free(tmp);
    for (j = 0; j < n; ++j) ws[j] = 0.0;
    cnt = (int *)calloc((size_t)n, sizeof(int));
    if (!cnt) return;
    for (i = 0; i < node_num; ++i) {
        for (j = 0; j < n; ++j) {
            if (fabs(g_x0[i] - xs[j]) <= 1e-9) {
                ws[j] += node_z[i] - g_z0[i];
                cnt[j]++;
                break;
            }
        }
    }
    wtip = w_exact(L_BEAM);
    floor_w = 0.01 * fabs(wtip) + 1e-18;
    for (j = 0; j < n; ++j) {
        if (cnt[j] <= 0) continue;
        ws[j] /= (double)cnt[j];
        we = w_exact(xs[j]);
        sse += (ws[j] - we) * (ws[j] - we);
        nf++;
        if (fabs(we) > floor_w) {
            double r = fabs(ws[j] - we) / fabs(we);
            if (r > *max_rel) *max_rel = r;
        }
    }
    free(cnt);
    if (nf > 0) *rmse = sqrt(sse / (double)nf);
}

static int run_case(int nx, int ny, int nz, double dt,
                    double *tip, double *rmse, double *max_rel, int *steps)
{
    int step, settle = 0;
    double ke = 0, se = 0, kep = 0, resid, Fnow;

    if (build_mesh(nx, ny, nz) != 0) return -1;
    capture_x0();
    fem_set_material(E_MAT, NU_MAT, RHO_MAT);
    fem_set_damping(DAMP);
    if (fem_setup_from_current_mesh() != 0) return -2;
    apply_bc();
    proto_dt = dt;
    proto_time = 0;
    for (step = 0; step <= STEPS_CAP; ++step) {
        Fnow = (proto_time < T_RAMP) ? FZ * (proto_time / T_RAMP) : FZ;
        clear_f();
        tip_load(Fnow);
        fem_step();
        if (any_nan()) return -3;
        if (proto_time > T_RAMP) {
            fem_compute_energies(&ke, &se);
            if (ke < kep && kep > 1e-14) zero_vel();
            kep = ke;
        }
        if (step % SAMPLE == 0) {
            resid = max_free_resid() / (fabs(FZ) + 1e-30);
            fem_compute_energies(&ke, &se);
            if (proto_time > T_RAMP && resid < RESID_TOL && se > 0 &&
                ke < se * KE_SE_TOL + 1e-12) settle++;
            else settle = 0;
            if (settle >= 10) break;
            if (step % 20000 == 0)
                printf("[F1-SEC] ny=%d step=%d t=%.3e tip=%.4e resid=%.3e\n",
                       ny, step, proto_time, tip_uz(), resid);
        }
        proto_time += dt;
    }
    *tip = tip_uz();
    *steps = step;
    centerline_rmse(rmse, max_rel);
    return 0;
}

int main(void)
{
    const int nsec[3] = { 2, 4, 8 };
    const double c_wave = sqrt(E_MAT / RHO_MAT);
    const double I = W_BEAM * H_BEAM * H_BEAM * H_BEAM / 12.0;
    const double w_eb = FZ * L_BEAM * L_BEAM * L_BEAM / (3.0 * E_MAT * I);
    FILE *csv, *rep;
    int k, any_ok = 0, best_k = -1;
    double best_e = 1e99;
    double tip[3], rmse[3], maxr[3], dtv[3], err[3];
    int nxv[3], nyv[3], steps[3], ok[3];

    printf("[F1-SEC] Pure FEM section conv P=%.1f w_EB=%.6e\n", FZ, w_eb);
    printf("[F1-SEC] L=%.3f W=H=%.3f I=%.6e E=%.3e\n", L_BEAM, W_BEAM, I, E_MAT);
    ensure_dirs();

    if (prototype_initialize(16384, 65536, 8, 8) != 0) return 1;

    csv = fopen(OUT_DIR "/curve/section_sweep.csv", "w");
    if (csv)
        fprintf(csv, "nx,ny,nz,dt,steps,tip,w_eb,err_tip,rmse,max_rel,accept\n");

    for (k = 0; k < 3; ++k) {
        int ny = nsec[k], nz = nsec[k], nx = 10 * ny;
        double dx = L_BEAM / (double)nx;
        double dy = W_BEAM / (double)ny;
        double dz = H_BEAM / (double)nz;
        double h = dx;
        int rc;
        if (dy < h) h = dy;
        if (dz < h) h = dz;
        nxv[k] = nx;
        nyv[k] = ny;
        dtv[k] = CFL * h / c_wave;
        printf("[F1-SEC] ---- ny=nz=%d nx=%d dt=%.3e ----\n", ny, nx, dtv[k]);
        rc = run_case(nx, ny, nz, dtv[k], &tip[k], &rmse[k], &maxr[k], &steps[k]);
        err[k] = fabs(tip[k] - w_eb) / (fabs(w_eb) + 1e-30);
        ok[k] = (rc == 0 && isfinite(tip[k]) && err[k] <= E_ACCEPT) ? 1 : 0;
        if (rc == 0 && isfinite(tip[k]) && err[k] < best_e) {
            best_e = err[k];
            best_k = k;
        }
        if (ok[k]) any_ok = 1;
        printf("[F1-SEC] ny=%d tip=%.6e err=%.4f rmse=%.4e accept=%s rc=%d\n",
               ny, tip[k], err[k], rmse[k], ok[k] ? "YES" : "NO", rc);
        if (csv)
            fprintf(csv, "%d,%d,%d,%.16e,%d,%.16e,%.16e,%.16e,%.16e,%.16e,%s\n",
                    nx, ny, nz, dtv[k], steps[k], tip[k], w_eb, err[k],
                    rmse[k], maxr[k], ok[k] ? "YES" : "NO");
        fflush(stdout);
    }
    if (csv) fclose(csv);

    rep = fopen(OUT_DIR "/report/report.txt", "w");
    if (rep) {
        fprintf(rep, "phase=F1_section_conv PureFEM_only\n");
        fprintf(rep, "P=%.16e w_tip_EB=%.16e accept_tip=%.2f\n",
                FZ, w_eb, E_ACCEPT);
        fprintf(rep, "V2,NOT_THIS_PHASE\n");
        for (k = 0; k < 3; ++k)
            fprintf(rep, "ny=%d nx=%d tip=%.16e err_tip=%.16e rmse=%.16e max_rel=%.16e accept=%s\n",
                    nyv[k], nxv[k], tip[k], err[k], rmse[k], maxr[k],
                    ok[k] ? "YES" : "NO");
        fprintf(rep, "any_accept=%s\n", any_ok ? "YES" : "NO");
        if (best_k >= 0)
            fprintf(rep, "best_ny=%d best_err=%.16e\n", nyv[best_k], best_e);
        fprintf(rep, "connect_V2=%s\n", any_ok ? "YES" : "NO");
        fclose(rep);
    }

    printf("[F1-SEC] DONE any_accept=%s connect_V2=%s\n",
           any_ok ? "YES" : "NO", any_ok ? "YES" : "NO");
    free(g_x0); free(g_y0); free(g_z0);
    prototype_finalize();
    return 0;
}
