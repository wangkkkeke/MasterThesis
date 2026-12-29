/*
 * Acceptance A — Large deflection gate scan (T10 Pure FEM).
 * Mission: find mesh where |tip_Uz| > 2H (=0.02 m) under WBS-4.1 load Fz=-80 N.
 * Does NOT overwrite F2 C3D4 freeze or Result/F1_T10.
 *
 * Build: make f2_largedef_t10
 * Out:   Result/F2_LargeDef/scan/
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

#define OUT_DIR "Result/F2_LargeDef/scan"
#define L_BEAM  1.0
#define W_BEAM  0.01
#define H_BEAM  0.01
#define E_MAT   6.0e10
#define NU_MAT  0.20
#define RHO_MAT 2000.0
#define FZ      (-80.0)
#define T_RAMP  1.0e-3
#define DAMP    120.0
#define CFL     0.25
#define U2H     (2.0 * H_BEAM)
#define STEPS_CAP 2000000
#define SAMPLE    2000
#define RESID_TOL 0.05
#define KE_SE_TOL 1.0e-3

static double *g_x0, *g_y0, *g_z0;
static int *g_tet10;
static int g_ntet10;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\F2_LargeDef mkdir Result\\F2_LargeDef");
    system("if not exist Result\\F2_LargeDef\\scan mkdir Result\\F2_LargeDef\\scan");
#else
    system("mkdir -p " OUT_DIR);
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
    printf("[LD-T10] mesh nx=%d ny=%d nz=%d nodes=%d tets=%d\n",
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

static int run_case(int nx, int ny, int nz, double *tip, double *peak,
                    int *steps, double *dt_out, double *t_end)
{
    double c = sqrt(E_MAT / RHO_MAT);
    double dx = L_BEAM / (double)nx;
    double dy = W_BEAM / (double)ny;
    double dz = H_BEAM / (double)nz;
    double h = dx, dt, ke = 0, se = 0, kep = 0, resid, Fnow, u;
    int step, settle = 0, rc;

    if (dy < h) h = dy;
    if (dz < h) h = dz;
    h *= 0.5;
    dt = CFL * h / c;
    *dt_out = dt;
    *peak = 0.0;

    rc = build_t10_mesh(nx, ny, nz);
    if (rc != 0) return rc;
    capture_x0();
    fem_t10_set_material(E_MAT, NU_MAT, RHO_MAT);
    fem_t10_set_damping(DAMP);
    if (fem_t10_setup(g_tet10, g_ntet10) != 0) return -4;
    apply_bc();
    proto_dt = dt;
    proto_time = 0.0;

    for (step = 0; step <= STEPS_CAP; ++step) {
        Fnow = (proto_time < T_RAMP) ? FZ * (proto_time / T_RAMP) : FZ;
        clear_f();
        tip_load(Fnow);
        fem_t10_step();
        if (any_nan()) return -5;
        u = tip_uz();
        if (fabs(u) > fabs(*peak)) *peak = u;

        if (proto_time > T_RAMP) {
            fem_t10_energies(&ke, &se);
            if (ke < kep && kep > 1e-14) {
                zero_vel();
                ke = 0.0;
            }
            kep = ke;
        }
        if (step % SAMPLE == 0) {
            resid = max_free_resid() / (fabs(FZ) + 1e-30);
            fem_t10_energies(&ke, &se);
            if (step >= 40000 && proto_time > 5.0 * T_RAMP &&
                resid < RESID_TOL && se > 0 &&
                ke < se * KE_SE_TOL + 1e-12) settle++;
            else settle = 0;
            if (settle >= 10) break;
            if (step % 40000 == 0)
                printf("[LD-T10] %dx%dx%d step=%d t=%.3e tip=%.4e peak=%.4e resid=%.3e\n",
                       nx, ny, nz, step, proto_time, u, *peak, resid);
        }
        proto_time += dt;
    }
    *tip = tip_uz();
    *steps = step;
    *t_end = proto_time;
    return 0;
}

int main(void)
{
    const double I = W_BEAM * H_BEAM * H_BEAM * H_BEAM / 12.0;
    const double w_eb = FZ * L_BEAM * L_BEAM * L_BEAM / (3.0 * E_MAT * I);
    /* Priority: known F1 mesh first, then WBS brick, then one refine */
    int grids[][3] = {
        { 20, 2, 2 },
        { 12, 2, 2 },
        { 20, 4, 4 }
    };
    int ngrid = (int)(sizeof(grids) / sizeof(grids[0]));
    int k, steps, rc, pass_any = 0;
    double tip, peak, dt, t_end, err_eb;
    FILE *csv, *rep;

    setvbuf(stdout, NULL, _IONBF, 0);
    printf("[LD-T10] Large-deflection scan  Fz=%.1f  2H=%.3f  EB=%.4e\n",
           FZ, U2H, w_eb);
    ensure_dirs();

    if (prototype_initialize(32768, 16384, 8, 8) != 0) return 1;

    csv = fopen(OUT_DIR "/sweep.csv", "w");
    if (csv) {
        fprintf(csv,
                "nx,ny,nz,nnode,ntet,dt,steps,t_end,tip,peak,w_eb,err_vs_eb,"
                "abs_tip,gate_2H,pass_2H\n");
        fflush(csv);
    }

    for (k = 0; k < ngrid; ++k) {
        int nx = grids[k][0], ny = grids[k][1], nz = grids[k][2];
        int pass2h;
        printf("[LD-T10] ---- brick %d x %d x %d ----\n", nx, ny, nz);
        rc = run_case(nx, ny, nz, &tip, &peak, &steps, &dt, &t_end);
        err_eb = fabs(tip - w_eb) / (fabs(w_eb) + 1e-30);
        pass2h = (rc == 0 && isfinite(tip) && fabs(tip) > U2H) ? 1 : 0;
        if (pass2h) pass_any = 1;
        printf("[LD-T10] rc=%d tip=%.6e peak=%.6e |tip|/2H=%.2f pass_2H=%s err_EB=%.1f%%\n",
               rc, tip, peak, fabs(tip) / U2H, pass2h ? "YES" : "NO", err_eb * 100.0);
        if (csv) {
            fprintf(csv,
                    "%d,%d,%d,%d,%d,%.8e,%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%s\n",
                    nx, ny, nz, node_num, g_ntet10, dt, steps, t_end,
                    tip, peak, w_eb, err_eb, fabs(tip), U2H,
                    pass2h ? "YES" : "NO");
            fflush(csv);
        }
        fem_t10_free();
        prototype_finalize();
        if (prototype_initialize(32768, 16384, 8, 8) != 0) return 1;
        /* Stop early once first mesh clears 2H (scan goal met) */
        if (pass2h && k == 0) {
            printf("[LD-T10] first mesh cleared 2H; continue one coarser + one refine for table\n");
        }
    }

    rep = fopen(OUT_DIR "/report.txt", "w");
    if (rep) {
        fprintf(rep, "Acceptance A Large Deflection — T10 mesh scan\n");
        fprintf(rep, "Fz=%.1f N  L=%.3f  W=H=%.3f  2H=%.4f m\n", FZ, L_BEAM, W_BEAM, U2H);
        fprintf(rep, "EB tip (linear)=%.6e m (informational)\n", w_eb);
        fprintf(rep, "C3D4 F2 tip ~ -6.75e-3 m (locked, fails 2H)\n");
        fprintf(rep, "Gate: |tip_Uz| > 2H\n");
        fprintf(rep, "any_mesh_pass_2H=%s\n", pass_any ? "YES" : "NO");
        fprintf(rep, "CSV=%s/sweep.csv\n", OUT_DIR);
        fprintf(rep, "Next: if YES -> lock mesh + Abaqus Explicit T10/C3D10 compare\n");
        fclose(rep);
    }

    printf("[LD-T10] DONE any_pass_2H=%s  -> %s\n",
           pass_any ? "YES" : "NO", OUT_DIR);
    fem_t10_free();
    free(g_x0); free(g_y0); free(g_z0); free(g_tet10);
    prototype_finalize();
    return pass_any ? 0 : 2;
}
