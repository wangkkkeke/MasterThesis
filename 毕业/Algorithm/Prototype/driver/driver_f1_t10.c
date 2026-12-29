/*
 * F1 T10 Pure FEM vs Euler-Bernoulli. Independent of T4/V2.
 * Geometry: L=1, W=H=0.01, E=6e10, P=-1 N.
 * First mesh nx=20, ny=nz=2 (same brick as T4 coarse; more nodes because T10).
 * Build: make f1_t10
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
#include "fem_t10.h"

#define OUT_DIR "Result/F1_T10"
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
#define MAX_CLINE 1024
#define STEPS_CAP 800000
#define SAMPLE    2000
#define RESID_TOL 0.20
#define KE_SE_TOL 0.08

static double *g_x0, *g_y0, *g_z0;
static int *g_tet10;
static int g_ntet10;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\F1_T10 mkdir Result\\F1_T10");
    system("if not exist Result\\F1_T10\\report mkdir Result\\F1_T10\\report");
    system("if not exist Result\\F1_T10\\curve mkdir Result\\F1_T10\\curve");
#else
    system("mkdir -p " OUT_DIR "/report " OUT_DIR "/curve");
#endif
}

static int vid(int ix, int iy, int iz, int nxp, int nyp)
{
    return ix + nxp * (iy + nyp * iz);
}

static void add_tet4(int *t4, int *nt, int a, int b, int c, int d)
{
    int k = (*nt) * 4;
    t4[k] = a; t4[k + 1] = b; t4[k + 2] = c; t4[k + 3] = d;
    (*nt)++;
}

typedef struct { int a, b, t, le; } Erec;

static int cmp_erec(const void *p, const void *q)
{
    const Erec *x = (const Erec *)p, *y = (const Erec *)q;
    if (x->a != y->a) return (x->a < y->a) ? -1 : 1;
    if (x->b != y->b) return (x->b < y->b) ? -1 : 1;
    return 0;
}

static int build_t10_mesh(int nx, int ny, int nz)
{
    int ix, iy, iz, nxp = nx + 1, nyp = ny + 1, nzp = nz + 1;
    int nvert = nxp * nyp * nzp;
    int max_t4 = nx * ny * nz * 5;
    int *t4, nt4 = 0, nedge, i, e;
    Erec *er;
    double dx = L_BEAM / (double)nx;
    double dy = W_BEAM / (double)ny;
    double dz = H_BEAM / (double)nz;
    static const int epair[6][2] = {
        { 0, 1 }, { 1, 2 }, { 2, 0 }, { 0, 3 }, { 1, 3 }, { 2, 3 }
    };

    if (nvert > proto_cap_node) return -1;
    node_num = nvert;
    tet_num = 0;
    for (iz = 0; iz < nzp; ++iz)
        for (iy = 0; iy < nyp; ++iy)
            for (ix = 0; ix < nxp; ++ix) {
                int id = vid(ix, iy, iz, nxp, nyp);
                node_x[id] = dx * (double)ix;
                node_y[id] = dy * (double)iy - 0.5 * W_BEAM;
                node_z[id] = dz * (double)iz - 0.5 * H_BEAM;
                node_vx[id] = node_vy[id] = node_vz[id] = 0.0;
                node_fx[id] = node_fy[id] = node_fz[id] = 0.0;
                node_mass[id] = 0.0;
            }

    t4 = (int *)malloc(sizeof(int) * (size_t)max_t4 * 4);
    if (!t4) return -1;
    for (iz = 0; iz < nz; ++iz)
        for (iy = 0; iy < ny; ++iy)
            for (ix = 0; ix < nx; ++ix) {
                int n000 = vid(ix, iy, iz, nxp, nyp);
                int n100 = vid(ix + 1, iy, iz, nxp, nyp);
                int n010 = vid(ix, iy + 1, iz, nxp, nyp);
                int n110 = vid(ix + 1, iy + 1, iz, nxp, nyp);
                int n001 = vid(ix, iy, iz + 1, nxp, nyp);
                int n101 = vid(ix + 1, iy, iz + 1, nxp, nyp);
                int n011 = vid(ix, iy + 1, iz + 1, nxp, nyp);
                int n111 = vid(ix + 1, iy + 1, iz + 1, nxp, nyp);
                add_tet4(t4, &nt4, n000, n100, n010, n001);
                add_tet4(t4, &nt4, n100, n110, n010, n111);
                add_tet4(t4, &nt4, n100, n001, n101, n111);
                add_tet4(t4, &nt4, n010, n001, n111, n011);
                add_tet4(t4, &nt4, n100, n010, n001, n111);
            }

    er = (Erec *)malloc(sizeof(Erec) * (size_t)nt4 * 6);
    if (!er) { free(t4); return -1; }
    nedge = 0;
    for (e = 0; e < nt4; ++e) {
        int v[4];
        v[0] = t4[e * 4]; v[1] = t4[e * 4 + 1];
        v[2] = t4[e * 4 + 2]; v[3] = t4[e * 4 + 3];
        for (i = 0; i < 6; ++i) {
            int a = v[epair[i][0]], b = v[epair[i][1]];
            er[nedge].a = (a < b) ? a : b;
            er[nedge].b = (a < b) ? b : a;
            er[nedge].t = e;
            er[nedge].le = i;
            nedge++;
        }
    }
    qsort(er, (size_t)nedge, sizeof(Erec), cmp_erec);

    g_ntet10 = nt4;
    free(g_tet10);
    g_tet10 = (int *)malloc(sizeof(int) * (size_t)nt4 * 10);
    if (!g_tet10) { free(t4); free(er); return -1; }
    for (e = 0; e < nt4; ++e) {
        g_tet10[e * 10 + 0] = t4[e * 4 + 0];
        g_tet10[e * 10 + 1] = t4[e * 4 + 1];
        g_tet10[e * 10 + 2] = t4[e * 4 + 2];
        g_tet10[e * 10 + 3] = t4[e * 4 + 3];
        g_tet10[e * 10 + 4] = g_tet10[e * 10 + 5] = -1;
        g_tet10[e * 10 + 6] = g_tet10[e * 10 + 7] = -1;
        g_tet10[e * 10 + 8] = g_tet10[e * 10 + 9] = -1;
    }

    i = 0;
    while (i < nedge) {
        int a = er[i].a, b = er[i].b, mid, j;
        if (node_num >= proto_cap_node) {
            free(t4); free(er); return -2;
        }
        mid = node_num++;
        node_x[mid] = 0.5 * (node_x[a] + node_x[b]);
        node_y[mid] = 0.5 * (node_y[a] + node_y[b]);
        node_z[mid] = 0.5 * (node_z[a] + node_z[b]);
        node_vx[mid] = node_vy[mid] = node_vz[mid] = 0.0;
        node_fx[mid] = node_fy[mid] = node_fz[mid] = 0.0;
        node_mass[mid] = 0.0;
        j = i;
        while (j < nedge && er[j].a == a && er[j].b == b) {
            g_tet10[er[j].t * 10 + 4 + er[j].le] = mid;
            j++;
        }
        i = j;
    }

    tet_num = nt4;
    for (e = 0; e < nt4; ++e) {
        tet_node1[e] = g_tet10[e * 10 + 0];
        tet_node2[e] = g_tet10[e * 10 + 1];
        tet_node3[e] = g_tet10[e * 10 + 2];
        tet_node4[e] = g_tet10[e * 10 + 3];
        tet_region[e] = REGION_FEM;
        for (i = 4; i < 10; ++i)
            if (g_tet10[e * 10 + i] < 0) {
                free(t4); free(er); return -3;
            }
    }
    free(t4);
    free(er);
    printf("[F1-T10] mesh nx=%d ny=%d nz=%d verts+mid nodes=%d tets=%d\n",
           nx, ny, nz, node_num, nt4);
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
    fem_t10_clear_bc();
    for (i = 0; i < node_num; ++i)
        if (g_x0[i] <= 1.0e-12) fem_t10_fix_node(i);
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
        if (fem_t10_node_is_fixed(i)) continue;
        f = sqrt(node_fx[i] * node_fx[i] + node_fy[i] * node_fy[i]
               + node_fz[i] * node_fz[i]);
        if (f > b) b = f;
    }
    return b;
}

static double w_exact(double x)
{
    double I = W_BEAM * H_BEAM * H_BEAM * H_BEAM / 12.0;
    double EI = E_MAT * I;
    return FZ * x * x * (3.0 * L_BEAM - x) / (6.0 * EI);
}

static int cmp_dbl(const void *a, const void *b)
{
    double da = *(const double *)a, db = *(const double *)b;
    if (da < db) return -1;
    if (da > db) return 1;
    return 0;
}

static void write_centerline(const char *path, double *rmse, double *max_rel)
{
    int i, j, n = 0, nf = 0;
    double *tmp, xs[MAX_CLINE], ws[MAX_CLINE], sse = 0, floor_w, we, wtip;
    int *cnt;
    FILE *fp;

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
    fp = fopen(path, "w");
    if (fp) fprintf(fp, "x,w_exact,w_t10,err\n");
    for (j = 0; j < n; ++j) {
        if (cnt[j] <= 0) continue;
        ws[j] /= (double)cnt[j];
        we = w_exact(xs[j]);
        if (fp)
            fprintf(fp, "%.16e,%.16e,%.16e,%.16e\n", xs[j], we, ws[j], ws[j] - we);
        sse += (ws[j] - we) * (ws[j] - we);
        nf++;
        if (fabs(we) > floor_w) {
            double r = fabs(ws[j] - we) / fabs(we);
            if (r > *max_rel) *max_rel = r;
        }
    }
    if (fp) fclose(fp);
    free(cnt);
    if (nf > 0) *rmse = sqrt(sse / (double)nf);
}

static int run_case(int nx, int ny, int nz, double *tip, double *rmse,
                    double *max_rel, int *steps, double *dt_out)
{
    double c = sqrt(E_MAT / RHO_MAT);
    double dx = L_BEAM / (double)nx;
    double dy = W_BEAM / (double)ny;
    double dz = H_BEAM / (double)nz;
    double h = dx, dt, ke = 0, se = 0, kep = 0, resid, Fnow;
    int step, settle = 0, rc;

    if (dy < h) h = dy;
    if (dz < h) h = dz;
    h *= 0.5;
    dt = CFL * h / c;
    *dt_out = dt;

    rc = build_t10_mesh(nx, ny, nz);
    if (rc != 0) return rc;
    capture_x0();
    fem_t10_set_material(E_MAT, NU_MAT, RHO_MAT);
    fem_t10_set_damping(DAMP);
    if (fem_t10_setup(g_tet10, g_ntet10) != 0) return -4;
    apply_bc();
    proto_dt = dt;
    proto_time = 0;
    {
        int nf = 0, nt = 0;
        double mtot = 0;
        for (step = 0; step < node_num; ++step) {
            if (fem_t10_node_is_fixed(step)) nf++;
            if (fabs(g_x0[step] - L_BEAM) < 1.0e-9) nt++;
            mtot += node_mass[step];
        }
        printf("[F1-T10] dt=%.3e n_fixed=%d n_tip=%d mtot=%.6e (expect 0.2)\n",
               dt, nf, nt, mtot);
    }
    for (step = 0; step <= STEPS_CAP; ++step) {
        Fnow = (proto_time < T_RAMP) ? FZ * (proto_time / T_RAMP) : FZ;
        clear_f();
        tip_load(Fnow);
        fem_t10_step();
        if (any_nan()) return -5;
        if (proto_time > T_RAMP) {
            fem_t10_energies(&ke, &se);
            if (ke < kep && kep > 1e-14) zero_vel();
            kep = ke;
        }
        if (step % SAMPLE == 0) {
            resid = max_free_resid() / (fabs(FZ) + 1e-30);
            fem_t10_energies(&ke, &se);
            if (step >= 80000 && proto_time > 5.0 * T_RAMP &&
                resid < RESID_TOL && se > 0 &&
                ke < se * KE_SE_TOL + 1e-12) settle++;
            else settle = 0;
            if (settle >= 10) break;
            if (step % 20000 == 0)
                printf("[F1-T10] ny=%d step=%d t=%.3e tip=%.4e resid=%.3e ke/se=%.3e\n",
                       ny, step, proto_time, tip_uz(), resid,
                       (se > 0) ? ke / se : 0.0);
        }
        proto_time += dt;
    }
    *tip = tip_uz();
    *steps = step;
    write_centerline(OUT_DIR "/curve/centerline.csv", rmse, max_rel);
    return 0;
}

int main(void)
{
    const double I = W_BEAM * H_BEAM * H_BEAM * H_BEAM / 12.0;
    const double w_eb = FZ * L_BEAM * L_BEAM * L_BEAM / (3.0 * E_MAT * I);
    FILE *csv, *rep;
    int grids[2][3] = { { 20, 2, 2 }, { 40, 4, 4 } };
    int k, nrun = 1, steps, rc;
    double tip, rmse, maxr, dt, err;
    int accept = 0;

    setvbuf(stdout, NULL, _IONBF, 0);
    printf("[F1-T10] Pure FEM T10 vs EB  P=%.1f w_EB=%.6e\n", FZ, w_eb);
    printf("[F1-T10] L=%.3f W=H=%.3f I=%.6e E=%.3e\n", L_BEAM, W_BEAM, I, E_MAT);
    printf("[F1-T10] T4 path untouched; nx,ny,nz is brick count, T10 has extra midside nodes\n");
    ensure_dirs();

    if (prototype_initialize(16384, 8192, 8, 8) != 0) return 1;

    csv = fopen(OUT_DIR "/curve/sweep.csv", "w");
    if (csv) {
        fprintf(csv, "nx,ny,nz,nnode,ntet,dt,steps,tip,w_eb,err_tip,rmse,max_rel,accept\n");
        fflush(csv);
    }

    for (k = 0; k < nrun; ++k) {
        int nx = grids[k][0], ny = grids[k][1], nz = grids[k][2];
        printf("[F1-T10] ---- brick nx=%d ny=%d nz=%d ----\n", nx, ny, nz);
        rc = run_case(nx, ny, nz, &tip, &rmse, &maxr, &steps, &dt);
        err = fabs(tip - w_eb) / (fabs(w_eb) + 1e-30);
        accept = (rc == 0 && isfinite(tip) && err <= E_ACCEPT) ? 1 : 0;
        printf("[F1-T10] rc=%d tip=%.6e err=%.4f rmse=%.4e accept=%s\n",
               rc, tip, err, rmse, accept ? "YES" : "NO");
        if (csv) {
            fprintf(csv, "%d,%d,%d,%d,%d,%.16e,%d,%.16e,%.16e,%.16e,%.16e,%.16e,%s\n",
                    nx, ny, nz, node_num, g_ntet10, dt, steps, tip, w_eb,
                    err, rmse, maxr, accept ? "YES" : "NO");
            fflush(csv);
        }
        if (!accept && k == 0 && fabs(tip) > 1e-8) {
            printf("[F1-T10] coarse miss 10%% gate; refine brick 40x4x4 once\n");
            nrun = 2;
            fem_t10_free();
            prototype_finalize();
            if (prototype_initialize(16384, 8192, 8, 8) != 0) return 1;
        }
        if (accept) break;
    }

    if (csv) fclose(csv);
    rep = fopen(OUT_DIR "/report/report.txt", "w");
    if (rep) {
        fprintf(rep, "phase=F1_T10 PureFEM_only\n");
        fprintf(rep, "P=%.16e w_tip_EB=%.16e accept_tip=%.2f\n", FZ, w_eb, E_ACCEPT);
        fprintf(rep, "V2,NOT_THIS_PHASE\n");
        fprintf(rep, "T4_path,UNTOUCHED\n");
        fprintf(rep, "nnode=%d ntet=%d\n", node_num, g_ntet10);
        fprintf(rep, "tip=%.16e err_tip=%.16e rmse=%.16e max_rel=%.16e\n",
                tip, err, rmse, maxr);
        fprintf(rep, "accept=%s connect_V2=%s\n",
                accept ? "YES" : "NO", accept ? "PENDING_SAME_MESH" : "NO");
        fclose(rep);
    }
    printf("[F1-T10] DONE accept=%s connect_V2=%s\n",
           accept ? "YES" : "NO", accept ? "PENDING_SAME_MESH" : "NO");
    fem_t10_free();
    free(g_x0); free(g_y0); free(g_z0); free(g_tet10);
    prototype_finalize();
    return 0;
}
