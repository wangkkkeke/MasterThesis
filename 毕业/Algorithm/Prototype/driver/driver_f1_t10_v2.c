/*
 * T10 FEM + T10-V2 cantilever check. Independent of T4/V2 original drivers.
 * Freeze: sp=0.005, kn_scale=0.8, ks/kn=0.05, P=-1 N, T2.
 * Build: make f1_t10_v2
 * Run:  proto_f1_t10_v2.exe          -> Result/F1_T10_V2/
 * Diag: proto_f1_t10_v2.exe diag     -> Result/F1_T10_V2_Diag/ (skip FEM)
 * Diag: proto_f1_t10_v2.exe diag_fem -> Result/F1_T10_V2_Diag/ (Pure FEM L/R only)
 * Diag: proto_f1_t10_v2.exe diag_ff_off -> Result/F1_T10_V2_Diag_FFoff/ (FF bonds off)
 * VTK series: diag/diag_react write vtk/series/PREFIX_step_NNNNNN.vtk + pvd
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
#include "cantilever_mesh.h"
#include "geometry_extractor.h"
#include "geometry_mask.h"
#include "sphere_pack_clip.h"
#include "sphere_proxy_layer.h"
#include "interaction_pp_law.h"
#include "force_mapping_proxy_to_t10.h"

#define OUT_DIR_RUN  "Result/F1_T10_V2"
#define OUT_DIR_DIAG "Result/F1_T10_V2_Diag"
#define OUT_DIR_FFOFF "Result/F1_T10_V2_Diag_FFoff"
#define L_BEAM  1.0
#define W_BEAM  0.01
#define H_BEAM  0.01
#define E_MAT   6.0e10
#define NU_MAT  0.20
#define RHO_MAT 2000.0
#define FZ      (-1.0)
#define T_RAMP  2.0e-3
#define T_MIN   8.0e-2
#define T_END   1.8e-1
#define DAMP    100.0
#define DEM_DAMP 0.95
#define CFL     0.32
#define STEPS_CAP 1500000
#define SAMPLE    2000
#define RESID_TOL 0.05
#define KE_SE_TOL 1.0e-3
#define SPACING 0.005
#define KN_SCALE 0.8
#define KS_KN   0.05
#define NX      20
#define NY      2
#define NZ      2
#define MAX_CLINE 1024
#define MAX_VTK_FRAMES 800
#define VTK_FRAME_EVERY 5000

static double *g_x0, *g_y0, *g_z0;
static int *g_tet10;
static int g_ntet10;
static double g_Lx, g_Ly, g_Lz;
static char g_out[256] = OUT_DIR_RUN;
static int g_diag = 0;
static int g_diag_fem = 0;
static int g_diag_react = 0;
static int g_diag_ff_off = 0;
static int g_n_ff_off = 0;
static int g_n_proxy, g_n_free, g_n_orph;
static FILE *g_diag_hist;
static unsigned char *g_is_corner;
static int g_have_ramp, g_have_end;
static double g_tip_ramp;
static double *g_sx0, *g_sy0, *g_sz0;

typedef struct {
    int step, n_pp, n_pf, n_ff, n_ok, n_bad;
    double t, tip, uzL, uzR, duz;
    double mapL, mapR, Fmap, Foff, Rfix, pfz;
    double mapLc, mapLm, mapRc, mapRm;
    double fn_pf, fn_ff, fs_sum, max_fn, max_fs, kese, Fnow;
} DiagSnap;
static DiagSnap g_snap_ramp, g_snap_end;
static int g_vtk_steps[MAX_VTK_FRAMES];
static double g_vtk_times[MAX_VTK_FRAMES];
static int g_nvtk = 0;

typedef struct { int a, b, t, le; } Erec;
typedef struct {
    int n;
    double xs[MAX_CLINE];
    double ws[MAX_CLINE];
} Cline;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    if (g_diag_ff_off) {
        system("if not exist Result\\F1_T10_V2_Diag_FFoff mkdir Result\\F1_T10_V2_Diag_FFoff");
        system("if not exist Result\\F1_T10_V2_Diag_FFoff\\report mkdir Result\\F1_T10_V2_Diag_FFoff\\report");
        system("if not exist Result\\F1_T10_V2_Diag_FFoff\\curve mkdir Result\\F1_T10_V2_Diag_FFoff\\curve");
    } else if (g_diag || g_diag_fem || g_diag_react) {
        system("if not exist Result\\F1_T10_V2_Diag mkdir Result\\F1_T10_V2_Diag");
        system("if not exist Result\\F1_T10_V2_Diag\\report mkdir Result\\F1_T10_V2_Diag\\report");
        system("if not exist Result\\F1_T10_V2_Diag\\curve mkdir Result\\F1_T10_V2_Diag\\curve");
        system("if not exist Result\\F1_T10_V2_Diag\\vtk mkdir Result\\F1_T10_V2_Diag\\vtk");
        system("if not exist Result\\F1_T10_V2_Diag\\vtk\\series mkdir Result\\F1_T10_V2_Diag\\vtk\\series");
    } else {
        system("if not exist Result\\F1_T10_V2 mkdir Result\\F1_T10_V2");
        system("if not exist Result\\F1_T10_V2\\report mkdir Result\\F1_T10_V2\\report");
        system("if not exist Result\\F1_T10_V2\\curve mkdir Result\\F1_T10_V2\\curve");
    }
#else
    {
        char cmd[512];
        snprintf(cmd, sizeof(cmd), "mkdir -p %s/report %s/curve %s/vtk", g_out, g_out, g_out);
        system(cmd);
    }
#endif
}

static int proxy_side(int sid)
{
    double x;
    if (sid < 0 || sid >= sphere_num) return 0;
    x = g_sx0 ? g_sx0[sid] : sphere_x[sid];
    if (fabs(x - CANT_GAP_XMIN) <= 1e-6) return -1; /* L */
    if (fabs(x - CANT_GAP_XMAX) <= 1e-6) return 1;  /* R */
    return 0;
}

static void capture_sphere0(void)
{
    int i;
    free(g_sx0); free(g_sy0); free(g_sz0);
    g_sx0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_sy0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_sz0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!g_sx0 || !g_sy0 || !g_sz0) return;
    for (i = 0; i < sphere_num; ++i) {
        g_sx0[i] = sphere_x[i];
        g_sy0[i] = sphere_y[i];
        g_sz0[i] = sphere_z[i];
    }
}

static int vid(int ix, int iy, int iz, int nxp, int nyp, int off)
{
    return off + ix + nxp * (iy + nyp * iz);
}

static void add_tet4(int *t4, int *nt, int a, int b, int c, int d)
{
    int k = (*nt) * 4;
    t4[k] = a; t4[k + 1] = b; t4[k + 2] = c; t4[k + 3] = d;
    (*nt)++;
}

static int cmp_erec(const void *p, const void *q)
{
    const Erec *x = (const Erec *)p, *y = (const Erec *)q;
    if (x->a != y->a) return (x->a < y->a) ? -1 : 1;
    if (x->b != y->b) return (x->b < y->b) ? -1 : 1;
    return 0;
}

static void add_hex_tets(int *t4, int *nt4,
                         int n000, int n100, int n010, int n110,
                         int n001, int n101, int n011, int n111)
{
    add_tet4(t4, nt4, n000, n100, n110, n111);
    add_tet4(t4, nt4, n000, n110, n010, n111);
    add_tet4(t4, nt4, n000, n010, n011, n111);
    add_tet4(t4, nt4, n000, n011, n001, n111);
    add_tet4(t4, nt4, n000, n001, n101, n111);
    add_tet4(t4, nt4, n000, n101, n100, n111);
}

static int finish_t10(int *t4, int nt4)
{
    int nedge, i, e;
    Erec *er;
    static const int epair[6][2] = {
        { 0, 1 }, { 1, 2 }, { 2, 0 }, { 0, 3 }, { 1, 3 }, { 2, 3 }
    };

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
    return 0;
}

static void reset_nodes(void)
{
    node_num = 0;
    tet_num = 0;
}

static int add_block(int nx, int ny, int nz, double x0, double Lx,
                     double Ly, double Lz, int *t4, int *nt4, int cap_t4)
{
    int ix, iy, iz, nxp = nx + 1, nyp = ny + 1, nzp = nz + 1;
    int off = node_num, nvert = nxp * nyp * nzp;
    double dx = Lx / (double)nx;
    double dy = Ly / (double)ny;
    double dz = Lz / (double)nz;

    if (off + nvert > proto_cap_node) return -1;
    for (iz = 0; iz < nzp; ++iz)
        for (iy = 0; iy < nyp; ++iy)
            for (ix = 0; ix < nxp; ++ix) {
                int id = vid(ix, iy, iz, nxp, nyp, off);
                node_x[id] = x0 + dx * (double)ix;
                node_y[id] = dy * (double)iy - 0.5 * Ly;
                node_z[id] = dz * (double)iz - 0.5 * Lz;
                node_vx[id] = node_vy[id] = node_vz[id] = 0.0;
                node_fx[id] = node_fy[id] = node_fz[id] = 0.0;
                node_mass[id] = 0.0;
            }
    node_num = off + nvert;
    for (iz = 0; iz < nz; ++iz)
        for (iy = 0; iy < ny; ++iy)
            for (ix = 0; ix < nx; ++ix) {
                int n000 = vid(ix, iy, iz, nxp, nyp, off);
                int n100 = vid(ix + 1, iy, iz, nxp, nyp, off);
                int n010 = vid(ix, iy + 1, iz, nxp, nyp, off);
                int n110 = vid(ix + 1, iy + 1, iz, nxp, nyp, off);
                int n001 = vid(ix, iy, iz + 1, nxp, nyp, off);
                int n101 = vid(ix + 1, iy, iz + 1, nxp, nyp, off);
                int n011 = vid(ix, iy + 1, iz + 1, nxp, nyp, off);
                int n111 = vid(ix + 1, iy + 1, iz + 1, nxp, nyp, off);
                if (*nt4 + 6 > cap_t4) return -1;
                add_hex_tets(t4, nt4, n000, n100, n010, n110,
                             n001, n101, n011, n111);
            }
    return 0;
}

static int build_t10_solid(void)
{
    int cap = NX * NY * NZ * 6;
    int *t4, nt4 = 0;
    g_Lx = L_BEAM; g_Ly = W_BEAM; g_Lz = H_BEAM;
    reset_nodes();
    t4 = (int *)malloc(sizeof(int) * (size_t)cap * 4);
    if (!t4) return -1;
    if (add_block(NX, NY, NZ, 0.0, L_BEAM, W_BEAM, H_BEAM, t4, &nt4, cap) != 0) {
        free(t4); return -1;
    }
    if (finish_t10(t4, nt4) != 0) return -1;
    printf("[T10V2] solid nnode=%d ntet=%d\n", node_num, g_ntet10);
    return 0;
}

static int build_t10_gapped(void)
{
    const double xg0 = CANT_GAP_XMIN, xg1 = CANT_GAP_XMAX;
    const double Ll = xg0, Lr = L_BEAM - xg1;
    int nxl = NX / 2, nxr = NX - nxl;
    int cap = NX * NY * NZ * 6;
    int *t4, nt4 = 0;
    g_Lx = L_BEAM; g_Ly = W_BEAM; g_Lz = H_BEAM;
    reset_nodes();
    t4 = (int *)malloc(sizeof(int) * (size_t)cap * 4);
    if (!t4) return -1;
    if (add_block(nxl, NY, NZ, 0.0, Ll, W_BEAM, H_BEAM, t4, &nt4, cap) != 0) {
        free(t4); return -1;
    }
    if (add_block(nxr, NY, NZ, xg1, Lr, W_BEAM, H_BEAM, t4, &nt4, cap) != 0) {
        free(t4); return -1;
    }
    if (finish_t10(t4, nt4) != 0) return -1;
    printf("[T10V2] gapped nnode=%d ntet=%d gap=[%.6g,%.6g]\n",
           node_num, g_ntet10, xg0, xg1);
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

static void restore_mesh(void)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        node_x[i] = g_x0[i];
        node_y[i] = g_y0[i];
        node_z[i] = g_z0[i];
        node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
    }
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
    for (i = 0; i < sphere_num; ++i)
        if (!isfinite(sphere_z[i])) return 1;
    return 0;
}

static void zero_vel(void)
{
    int i;
    for (i = 0; i < node_num; ++i)
        node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
    for (i = 0; i < sphere_num; ++i)
        sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
}

static void dem_damp(double a)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        sphere_vx[i] *= a;
        sphere_vy[i] *= a;
        sphere_vz[i] *= a;
    }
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

static double face_uz(double xface)
{
    int i, n = 0;
    double s = 0;
    for (i = 0; i < node_num; ++i) {
        if (fabs(g_x0[i] - xface) > 1e-9) continue;
        s += node_z[i] - g_z0[i];
        n++;
    }
    return (n > 0) ? s / (double)n : 0.0;
}

static double sum_fz_face(double xface)
{
    int i;
    double s = 0;
    for (i = 0; i < node_num; ++i)
        if (fabs(g_x0[i] - xface) <= 1e-9) s += node_fz[i];
    return s;
}

static double sum_fz_fixed(void)
{
    int i;
    double s = 0;
    for (i = 0; i < node_num; ++i)
        if (fem_t10_node_is_fixed(i)) s += node_fz[i];
    return s;
}

static void bond_census(int *n_pp, int *n_pf, int *n_ff,
                        double *fn_pf, double *fn_ff, double *fs_sum,
                        double *max_fn, double *max_fs)
{
    int b;
    *n_pp = *n_pf = *n_ff = 0;
    *fn_pf = *fn_ff = *fs_sum = *max_fn = *max_fs = 0.0;
    for (b = 0; b < bond_num; ++b) {
        int a, c, ma, mb;
        double fn, fs;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
        ma = sphere_motion_mode[a];
        mb = sphere_motion_mode[c];
        fn = fabs(bond_fn[b]);
        fs = fabs(bond_fs[b]);
        if (fn > *max_fn) *max_fn = fn;
        if (fs > *max_fs) *max_fs = fs;
        if (ma == MOTION_PROXY && mb == MOTION_PROXY) {
            (*n_pp)++;
        } else if ((ma == MOTION_PROXY && mb == MOTION_FREE) ||
                   (ma == MOTION_FREE && mb == MOTION_PROXY)) {
            (*n_pf)++;
            *fn_pf += fn;
            *fs_sum += fs;
        } else if (ma == MOTION_FREE && mb == MOTION_FREE) {
            (*n_ff)++;
            *fn_ff += fn;
            *fs_sum += fs;
        }
    }
}

static void host_census(int *n_ok, int *n_bad, int *n_nsum)
{
    int i;
    *n_ok = *n_bad = *n_nsum = 0;
    for (i = 0; i < sphere_num; ++i) {
        double ns;
        if (sphere_motion_mode[i] != MOTION_PROXY) continue;
        if (sphere_hostTet[i] < 0 || sphere_hostTet[i] >= tet_num) {
            (*n_bad)++;
            continue;
        }
        (*n_ok)++;
        ns = sphere_N1[i] + sphere_N2[i] + sphere_N3[i] + sphere_N4[i];
        if (fabs(ns - 1.0) > 1e-6) (*n_nsum)++;
    }
}

static void mark_corners(void)
{
    int e;
    free(g_is_corner);
    g_is_corner = (unsigned char *)calloc((size_t)node_num, 1);
    if (!g_is_corner) return;
    for (e = 0; e < tet_num; ++e) {
        if (tet_node1[e] >= 0 && tet_node1[e] < node_num) g_is_corner[tet_node1[e]] = 1;
        if (tet_node2[e] >= 0 && tet_node2[e] < node_num) g_is_corner[tet_node2[e]] = 1;
        if (tet_node3[e] >= 0 && tet_node3[e] < node_num) g_is_corner[tet_node3[e]] = 1;
        if (tet_node4[e] >= 0 && tet_node4[e] < node_num) g_is_corner[tet_node4[e]] = 1;
    }
}

static double sum_fz_face_kind(double xface, int want_corner)
{
    int i;
    double s = 0;
    for (i = 0; i < node_num; ++i) {
        int cor;
        if (fabs(g_x0[i] - xface) > 1e-9) continue;
        cor = (g_is_corner && g_is_corner[i]) ? 1 : 0;
        if (want_corner ? cor : !cor) s += node_fz[i];
    }
    return s;
}

static void dump_iface_mapping(const char *tag)
{
    char path[512];
    FILE *fp;
    double *wsum, *fsum;
    int i, s, a;
    int nL = 0, nR = 0;

    wsum = (double *)calloc((size_t)node_num, sizeof(double));
    fsum = (double *)calloc((size_t)node_num, sizeof(double));
    if (!wsum || !fsum) {
        free(wsum); free(fsum);
        return;
    }

    sphere_clear_force();
    proxy_update_t10();
    pp_apply_interaction_law();
    clear_f();
    force_mapping_proxy_to_t10();

    for (s = 0; s < sphere_num; ++s) {
        int t, nid[10];
        double L[4], N[10], rz;
        if (sphere_motion_mode[s] != MOTION_PROXY) continue;
        t = sphere_hostTet[s];
        if (t < 0 || fem_t10_tet_nodes(t, nid) != 0) continue;
        L[0] = sphere_N1[s]; L[1] = sphere_N2[s];
        L[2] = sphere_N3[s]; L[3] = sphere_N4[s];
        fem_t10_shape_N(L, N);
        rz = sphere_fz[s];
        for (a = 0; a < 10; ++a) {
            int p = nid[a];
            if (p < 0 || p >= node_num) continue;
            wsum[p] += N[a];
            fsum[p] += N[a] * rz;
        }
    }

    snprintf(path, sizeof(path), "%s/report/iface_mapping_%s.csv", g_out, tag);
    fp = fopen(path, "w");
    if (fp) {
        double wLc = 0, wLm = 0, wRc = 0, wRm = 0;
        double fLc = 0, fLm = 0, fRc = 0, fRm = 0;
        fprintf(fp, "face,node,x,y,z,is_corner,w_sum,fz_contrib\n");
        for (i = 0; i < node_num; ++i) {
            int cor = (g_is_corner && g_is_corner[i]) ? 1 : 0;
            const char *face = NULL;
            if (fabs(g_x0[i] - CANT_GAP_XMIN) <= 1e-9) {
                face = "L";
                nL++;
                if (cor) { wLc += wsum[i]; fLc += fsum[i]; }
                else { wLm += wsum[i]; fLm += fsum[i]; }
            } else if (fabs(g_x0[i] - CANT_GAP_XMAX) <= 1e-9) {
                face = "R";
                nR++;
                if (cor) { wRc += wsum[i]; fRc += fsum[i]; }
                else { wRm += wsum[i]; fRm += fsum[i]; }
            }
            if (!face) continue;
            fprintf(fp, "%s,%d,%.16e,%.16e,%.16e,%d,%.16e,%.16e\n",
                    face, i, g_x0[i], g_y0[i], g_z0[i], cor, wsum[i], fsum[i]);
        }
        fclose(fp);
        printf("[DIAG] iface_map[%s] L: w_c=%.3e w_m=%.3e f_c=%.3e f_m=%.3e n=%d\n",
               tag, wLc, wLm, fLc, fLm, nL);
        printf("[DIAG] iface_map[%s] R: w_c=%.3e w_m=%.3e f_c=%.3e f_m=%.3e n=%d\n",
               tag, wRc, wRm, fRc, fRm, nR);
    }
    free(wsum);
    free(fsum);
}

static void dump_pf_force_audit(void)
{
    char path[512];
    FILE *fp, *fp2, *fp3;
    int b, i;
    int n_pf_L = 0, n_pf_R = 0, n_pf_other = 0;
    double sum_fn_L = 0, sum_fn_R = 0, sum_fs_L = 0, sum_fs_R = 0;
    double sum_fn_signed_L = 0, sum_fn_signed_R = 0;
    const char *verdict;

    /* refresh bond forces at current positions */
    sphere_clear_force();
    proxy_update_t10();
    pp_apply_interaction_law();

    snprintf(path, sizeof(path), "%s/report/pf_bonds_end.csv", g_out);
    fp = fopen(path, "w");
    if (fp)
        fprintf(fp,
                "bond,proxy,free,side,L0,L,dL,fn,fs,fn_abs,fs_abs,"
                "proxy_x0,free_x0,free_ux,free_uy,free_uz\n");

    for (b = 0; b < bond_num; ++b) {
        int a, c, ma, mb, ip, ifr, side;
        double dx, dy, dz, L, dL;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
        ma = sphere_motion_mode[a];
        mb = sphere_motion_mode[c];
        if (!((ma == MOTION_PROXY && mb == MOTION_FREE) ||
              (ma == MOTION_FREE && mb == MOTION_PROXY)))
            continue;
        ip = (ma == MOTION_PROXY) ? a : c;
        ifr = (ma == MOTION_FREE) ? a : c;
        side = proxy_side(ip);
        dx = sphere_x[c] - sphere_x[a];
        dy = sphere_y[c] - sphere_y[a];
        dz = sphere_z[c] - sphere_z[a];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        dL = L - bond_L0[b];
        if (side < 0) {
            n_pf_L++;
            sum_fn_L += fabs(bond_fn[b]);
            sum_fs_L += fabs(bond_fs[b]);
            sum_fn_signed_L += bond_fn[b];
        } else if (side > 0) {
            n_pf_R++;
            sum_fn_R += fabs(bond_fn[b]);
            sum_fs_R += fabs(bond_fs[b]);
            sum_fn_signed_R += bond_fn[b];
        } else {
            n_pf_other++;
        }
        if (fp) {
            double px0 = g_sx0 ? g_sx0[ip] : sphere_x[ip];
            double fx0 = g_sx0 ? g_sx0[ifr] : sphere_x[ifr];
            double fy0 = g_sy0 ? g_sy0[ifr] : sphere_y[ifr];
            double fz0 = g_sz0 ? g_sz0[ifr] : sphere_z[ifr];
            fprintf(fp,
                    "%d,%d,%d,%s,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,%.16e\n",
                    b, ip, ifr, (side < 0) ? "L" : ((side > 0) ? "R" : "?"),
                    bond_L0[b], L, dL, bond_fn[b], bond_fs[b],
                    fabs(bond_fn[b]), fabs(bond_fs[b]),
                    px0, fx0,
                    sphere_x[ifr] - fx0, sphere_y[ifr] - fy0, sphere_z[ifr] - fz0);
        }
    }
    if (fp) fclose(fp);

    snprintf(path, sizeof(path), "%s/report/free_pf_links.csv", g_out);
    fp2 = fopen(path, "w");
    if (fp2)
        fprintf(fp2,
                "free,x0,y0,z0,ux,uy,uz,"
                "n_pf_L,n_pf_R,sum_fn_L,sum_fn_R,sum_fs_L,sum_fs_R,"
                "proxies_L,proxies_R\n");
    for (i = 0; i < sphere_num; ++i) {
        int nL = 0, nR = 0;
        double fnL = 0, fnR = 0, fsL = 0, fsR = 0;
        char bufL[128], bufR[128];
        int posL = 0, posR = 0;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        bufL[0] = bufR[0] = '\0';
        for (b = 0; b < bond_num; ++b) {
            int a, c, ma, mb, ip, ifr, side;
            if (bond_active[b] != BOND_ACTIVE) continue;
            a = bond_sphereA[b];
            c = bond_sphereB[b];
            if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
            ma = sphere_motion_mode[a];
            mb = sphere_motion_mode[c];
            if (!((ma == MOTION_PROXY && mb == MOTION_FREE) ||
                  (ma == MOTION_FREE && mb == MOTION_PROXY)))
                continue;
            ip = (ma == MOTION_PROXY) ? a : c;
            ifr = (ma == MOTION_FREE) ? a : c;
            if (ifr != i) continue;
            side = proxy_side(ip);
            if (side < 0) {
                nL++;
                fnL += fabs(bond_fn[b]);
                fsL += fabs(bond_fs[b]);
                if (posL < 100) posL += snprintf(bufL + posL, sizeof(bufL) - (size_t)posL,
                                                 "%s%d", posL ? ";" : "", ip);
            } else if (side > 0) {
                nR++;
                fnR += fabs(bond_fn[b]);
                fsR += fabs(bond_fs[b]);
                if (posR < 100) posR += snprintf(bufR + posR, sizeof(bufR) - (size_t)posR,
                                                 "%s%d", posR ? ";" : "", ip);
            }
        }
        if (fp2) {
            double x0 = g_sx0 ? g_sx0[i] : sphere_x[i];
            double y0 = g_sy0 ? g_sy0[i] : sphere_y[i];
            double z0 = g_sz0 ? g_sz0[i] : sphere_z[i];
            fprintf(fp2,
                    "%d,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
                    "%d,%d,%.16e,%.16e,%.16e,%.16e,%s,%s\n",
                    i, x0, y0, z0,
                    sphere_x[i] - x0, sphere_y[i] - y0, sphere_z[i] - z0,
                    nL, nR, fnL, fnR, fsL, fsR, bufL, bufR);
        }
    }
    if (fp2) fclose(fp2);

    if (n_pf_L == n_pf_R && n_pf_L > 0 &&
        fabs(sum_fn_L) > 1e-12 &&
        (sum_fn_R / (sum_fn_L + 1e-30) > 5.0 ||
         sum_fn_L / (sum_fn_R + 1e-30) > 5.0))
        verdict = "topology_symmetric_force_asymmetric";
    else if (n_pf_L != n_pf_R)
        verdict = "topology_asymmetric";
    else
        verdict = "topology_symmetric_force_comparable_or_weak";

    snprintf(path, sizeof(path), "%s/report/pf_asymmetry.txt", g_out);
    fp3 = fopen(path, "w");
    printf("[DIAG] PF count L=%d R=%d other=%d\n", n_pf_L, n_pf_R, n_pf_other);
    printf("[DIAG] PF |fn| L=%.3e R=%.3e ratio_R/L=%.3f\n",
           sum_fn_L, sum_fn_R, sum_fn_R / (sum_fn_L + 1e-30));
    printf("[DIAG] PF |fs| L=%.3e R=%.3e\n", sum_fs_L, sum_fs_R);
    printf("[DIAG] PF verdict=%s\n", verdict);
    if (fp3) {
        fprintf(fp3, "n_pf_L=%d\n", n_pf_L);
        fprintf(fp3, "n_pf_R=%d\n", n_pf_R);
        fprintf(fp3, "n_pf_other=%d\n", n_pf_other);
        fprintf(fp3, "sum_abs_fn_L=%.16e\n", sum_fn_L);
        fprintf(fp3, "sum_abs_fn_R=%.16e\n", sum_fn_R);
        fprintf(fp3, "sum_abs_fs_L=%.16e\n", sum_fs_L);
        fprintf(fp3, "sum_abs_fs_R=%.16e\n", sum_fs_R);
        fprintf(fp3, "sum_fn_signed_L=%.16e\n", sum_fn_signed_L);
        fprintf(fp3, "sum_fn_signed_R=%.16e\n", sum_fn_signed_R);
        fprintf(fp3, "ratio_abs_fn_R_over_L=%.16e\n",
                sum_fn_R / (sum_fn_L + 1e-30));
        fprintf(fp3, "verdict=%s\n", verdict);
        fprintf(fp3, "note=1:15 mapL/mapR is force imbalance on equal PF count if topology_symmetric_force_asymmetric\n");
        fclose(fp3);
    }
}

/* R-side PF ~47N origin: fn vs kn*dL, L0 vs ref, L/R paired relative ux. */
static void dump_pf_r_fn_source(void)
{
    char path[512];
    FILE *fp, *fp2, *fp3;
    int b;
    const double kn_expect = KN_SCALE * (E_MAT * SPACING);
    double max_abs_resid = 0, max_abs_fn_R = 0, max_abs_dL_R = 0;
    double max_abs_fn_L = 0, max_abs_dL_L = 0;
    double max_L0_err = 0, max_du_vs_dL = 0;
    int n_pf = 0, n_R = 0, n_L = 0, n_pair = 0;
    const char *verdict;

    sphere_clear_force();
    proxy_update_t10();
    pp_apply_interaction_law();

    snprintf(path, sizeof(path), "%s/report/pf_r_fn_source.csv", g_out);
    fp = fopen(path, "w");
    if (fp)
        fprintf(fp,
                "bond,proxy,free,side,y0,z0,"
                "L0,L0_ref,L0_err,rx0,ry0,rz0,L_ref_vec,"
                "L,dL,du_axial,rel_ux,rel_uy,rel_uz,"
                "ux_p,ux_f,uz_p,uz_f,"
                "kn,ks,fn,fn_pred_kn_dL,fn_resid,"
                "fs,unit_note\n");

    for (b = 0; b < bond_num; ++b) {
        int a, c, ma, mb, ip, ifr, side;
        double dx, dy, dz, L, dL, L0_ref, L0_err;
        double px0, py0, pz0, fx0, fy0, fz0;
        double ux_p, uy_p, uz_p, ux_f, uy_f, uz_f;
        double dx0, dy0, dz0, L0v, nx, ny, nz, du_ax;
        double rel_ux, rel_uy, rel_uz, fn_pred, resid;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
        ma = sphere_motion_mode[a];
        mb = sphere_motion_mode[c];
        if (!((ma == MOTION_PROXY && mb == MOTION_FREE) ||
              (ma == MOTION_FREE && mb == MOTION_PROXY)))
            continue;
        ip = (ma == MOTION_PROXY) ? a : c;
        ifr = (ma == MOTION_FREE) ? a : c;
        side = proxy_side(ip);
        n_pf++;
        if (side < 0) n_L++;
        else if (side > 0) n_R++;

        px0 = g_sx0 ? g_sx0[ip] : sphere_x[ip];
        py0 = g_sy0 ? g_sy0[ip] : sphere_y[ip];
        pz0 = g_sz0 ? g_sz0[ip] : sphere_z[ip];
        fx0 = g_sx0 ? g_sx0[ifr] : sphere_x[ifr];
        fy0 = g_sy0 ? g_sy0[ifr] : sphere_y[ifr];
        fz0 = g_sz0 ? g_sz0[ifr] : sphere_z[ifr];
        ux_p = sphere_x[ip] - px0;
        uy_p = sphere_y[ip] - py0;
        uz_p = sphere_z[ip] - pz0;
        ux_f = sphere_x[ifr] - fx0;
        uy_f = sphere_y[ifr] - fy0;
        uz_f = sphere_z[ifr] - fz0;
        rel_ux = ux_f - ux_p;
        rel_uy = uy_f - uy_p;
        rel_uz = uz_f - uz_p;

        dx0 = (g_sx0 ? g_sx0[a] : sphere_x[a]) - (g_sx0 ? g_sx0[c] : sphere_x[c]);
        dy0 = (g_sy0 ? g_sy0[a] : sphere_y[a]) - (g_sy0 ? g_sy0[c] : sphere_y[c]);
        dz0 = (g_sz0 ? g_sz0[a] : sphere_z[a]) - (g_sz0 ? g_sz0[c] : sphere_z[c]);
        L0_ref = sqrt((px0 - fx0) * (px0 - fx0) + (py0 - fy0) * (py0 - fy0)
                    + (pz0 - fz0) * (pz0 - fz0));
        L0_err = bond_L0[b] - L0_ref;
        if (fabs(L0_err) > max_L0_err) max_L0_err = fabs(L0_err);

        L0v = sqrt(dx0 * dx0 + dy0 * dy0 + dz0 * dz0);
        if (L0v < 1e-30) L0v = bond_L0[b];
        nx = dx0 / L0v; ny = dy0 / L0v; nz = dz0 / L0v;
        {
            double uax = sphere_x[a] - (g_sx0 ? g_sx0[a] : sphere_x[a]);
            double uay = sphere_y[a] - (g_sy0 ? g_sy0[a] : sphere_y[a]);
            double uaz = sphere_z[a] - (g_sz0 ? g_sz0[a] : sphere_z[a]);
            double ubx = sphere_x[c] - (g_sx0 ? g_sx0[c] : sphere_x[c]);
            double uby = sphere_y[c] - (g_sy0 ? g_sy0[c] : sphere_y[c]);
            double ubz = sphere_z[c] - (g_sz0 ? g_sz0[c] : sphere_z[c]);
            du_ax = (uax - ubx) * nx + (uay - uby) * ny + (uaz - ubz) * nz;
        }

        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        dL = L - bond_L0[b];
        fn_pred = bond_kn[b] * dL;
        resid = bond_fn[b] - fn_pred;
        if (fabs(resid) > max_abs_resid) max_abs_resid = fabs(resid);
        if (fabs(du_ax - dL) > max_du_vs_dL) max_du_vs_dL = fabs(du_ax - dL);

        if (side > 0) {
            if (fabs(bond_fn[b]) > max_abs_fn_R) max_abs_fn_R = fabs(bond_fn[b]);
            if (fabs(dL) > max_abs_dL_R) max_abs_dL_R = fabs(dL);
        } else if (side < 0) {
            if (fabs(bond_fn[b]) > max_abs_fn_L) max_abs_fn_L = fabs(bond_fn[b]);
            if (fabs(dL) > max_abs_dL_L) max_abs_dL_L = fabs(dL);
        }

        if (fp)
            fprintf(fp,
                    "%d,%d,%d,%s,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,Fn=kn*(L-L0)_N_m_and_m\n",
                    b, ip, ifr, (side < 0) ? "L" : ((side > 0) ? "R" : "?"),
                    py0, pz0,
                    bond_L0[b], L0_ref, L0_err,
                    bond_rx0[b], bond_ry0[b], bond_rz0[b],
                    sqrt(bond_rx0[b] * bond_rx0[b] + bond_ry0[b] * bond_ry0[b]
                         + bond_rz0[b] * bond_rz0[b]),
                    L, dL, du_ax, rel_ux, rel_uy, rel_uz,
                    ux_p, ux_f, uz_p, uz_f,
                    bond_kn[b], bond_ks[b], bond_fn[b], fn_pred, resid,
                    bond_fs[b]);
    }
    if (fp) fclose(fp);

    snprintf(path, sizeof(path), "%s/report/pf_r_fn_LR_pairs.csv", g_out);
    fp2 = fopen(path, "w");
    if (fp2)
        fprintf(fp2,
                "y0,z0,bondL,bondR,L0L,L0R,dLL,dLR,fnL,fnR,"
                "fn_predL,fn_predR,rel_uxL,rel_uxR,du_axL,du_axR,"
                "ratio_abs_dL,ratio_abs_fn\n");
    for (b = 0; b < bond_num; ++b) {
        int a, c, ma, mb, ip, ifr, side, bR = -1, j;
        double py0, pz0, dLL = 0, dLR = 0, fnL = 0, fnR = 0, L0L = 0, L0R = 0;
        double relL = 0, relR = 0, duL = 0, duR = 0, predL = 0, predR = 0;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0) continue;
        ma = sphere_motion_mode[a];
        mb = sphere_motion_mode[c];
        if (!((ma == MOTION_PROXY && mb == MOTION_FREE) ||
              (ma == MOTION_FREE && mb == MOTION_PROXY)))
            continue;
        ip = (ma == MOTION_PROXY) ? a : c;
        ifr = (ma == MOTION_FREE) ? a : c;
        side = proxy_side(ip);
        if (side >= 0) continue;
        py0 = g_sy0 ? g_sy0[ip] : sphere_y[ip];
        pz0 = g_sz0 ? g_sz0[ip] : sphere_z[ip];
        {
            double dx = sphere_x[a] - sphere_x[c];
            double dy = sphere_y[a] - sphere_y[c];
            double dz = sphere_z[a] - sphere_z[c];
            double Lv = sqrt(dx * dx + dy * dy + dz * dz);
            dLL = Lv - bond_L0[b];
            L0L = bond_L0[b];
            fnL = bond_fn[b];
            predL = bond_kn[b] * dLL;
        }
        {
            double px0 = g_sx0 ? g_sx0[ip] : sphere_x[ip];
            double fx0 = g_sx0 ? g_sx0[ifr] : sphere_x[ifr];
            relL = (sphere_x[ifr] - fx0) - (sphere_x[ip] - px0);
        }
        {
            double dx0 = (g_sx0 ? g_sx0[a] : sphere_x[a]) - (g_sx0 ? g_sx0[c] : sphere_x[c]);
            double dy0 = (g_sy0 ? g_sy0[a] : sphere_y[a]) - (g_sy0 ? g_sy0[c] : sphere_y[c]);
            double dz0 = (g_sz0 ? g_sz0[a] : sphere_z[a]) - (g_sz0 ? g_sz0[c] : sphere_z[c]);
            double L0v = sqrt(dx0 * dx0 + dy0 * dy0 + dz0 * dz0);
            double nx, ny, nz, uax, uay, uaz, ubx, uby, ubz;
            if (L0v < 1e-30) L0v = bond_L0[b];
            nx = dx0 / L0v; ny = dy0 / L0v; nz = dz0 / L0v;
            uax = sphere_x[a] - (g_sx0 ? g_sx0[a] : sphere_x[a]);
            uay = sphere_y[a] - (g_sy0 ? g_sy0[a] : sphere_y[a]);
            uaz = sphere_z[a] - (g_sz0 ? g_sz0[a] : sphere_z[a]);
            ubx = sphere_x[c] - (g_sx0 ? g_sx0[c] : sphere_x[c]);
            uby = sphere_y[c] - (g_sy0 ? g_sy0[c] : sphere_y[c]);
            ubz = sphere_z[c] - (g_sz0 ? g_sz0[c] : sphere_z[c]);
            duL = (uax - ubx) * nx + (uay - uby) * ny + (uaz - ubz) * nz;
        }
        for (j = 0; j < bond_num; ++j) {
            int a2, c2, ma2, mb2, ip2, ifr2, side2;
            double py2, pz2;
            if (bond_active[j] != BOND_ACTIVE) continue;
            a2 = bond_sphereA[j];
            c2 = bond_sphereB[j];
            ma2 = sphere_motion_mode[a2];
            mb2 = sphere_motion_mode[c2];
            if (!((ma2 == MOTION_PROXY && mb2 == MOTION_FREE) ||
                  (ma2 == MOTION_FREE && mb2 == MOTION_PROXY)))
                continue;
            ip2 = (ma2 == MOTION_PROXY) ? a2 : c2;
            ifr2 = (ma2 == MOTION_FREE) ? a2 : c2;
            side2 = proxy_side(ip2);
            if (side2 <= 0) continue;
            py2 = g_sy0 ? g_sy0[ip2] : sphere_y[ip2];
            pz2 = g_sz0 ? g_sz0[ip2] : sphere_z[ip2];
            if (fabs(py2 - py0) > 1e-9 || fabs(pz2 - pz0) > 1e-9) continue;
            bR = j;
            {
                double dx = sphere_x[a2] - sphere_x[c2];
                double dy = sphere_y[a2] - sphere_y[c2];
                double dz = sphere_z[a2] - sphere_z[c2];
                double Lv = sqrt(dx * dx + dy * dy + dz * dz);
                dLR = Lv - bond_L0[j];
                L0R = bond_L0[j];
                fnR = bond_fn[j];
                predR = bond_kn[j] * dLR;
                {
                    double px2 = g_sx0 ? g_sx0[ip2] : sphere_x[ip2];
                    double fx2 = g_sx0 ? g_sx0[ifr2] : sphere_x[ifr2];
                    relR = (sphere_x[ifr2] - fx2) - (sphere_x[ip2] - px2);
                }
                {
                    double dx0 = (g_sx0 ? g_sx0[a2] : sphere_x[a2])
                               - (g_sx0 ? g_sx0[c2] : sphere_x[c2]);
                    double dy0 = (g_sy0 ? g_sy0[a2] : sphere_y[a2])
                               - (g_sy0 ? g_sy0[c2] : sphere_y[c2]);
                    double dz0 = (g_sz0 ? g_sz0[a2] : sphere_z[a2])
                               - (g_sz0 ? g_sz0[c2] : sphere_z[c2]);
                    double L0v = sqrt(dx0 * dx0 + dy0 * dy0 + dz0 * dz0);
                    double nx, ny, nz, uax, uay, uaz, ubx, uby, ubz;
                    if (L0v < 1e-30) L0v = bond_L0[j];
                    nx = dx0 / L0v; ny = dy0 / L0v; nz = dz0 / L0v;
                    uax = sphere_x[a2] - (g_sx0 ? g_sx0[a2] : sphere_x[a2]);
                    uay = sphere_y[a2] - (g_sy0 ? g_sy0[a2] : sphere_y[a2]);
                    uaz = sphere_z[a2] - (g_sz0 ? g_sz0[a2] : sphere_z[a2]);
                    ubx = sphere_x[c2] - (g_sx0 ? g_sx0[c2] : sphere_x[c2]);
                    uby = sphere_y[c2] - (g_sy0 ? g_sy0[c2] : sphere_y[c2]);
                    ubz = sphere_z[c2] - (g_sz0 ? g_sz0[c2] : sphere_z[c2]);
                    duR = (uax - ubx) * nx + (uay - uby) * ny + (uaz - ubz) * nz;
                }
            }
            break;
        }
        if (bR < 0) continue;
        n_pair++;
        if (fp2)
            fprintf(fp2,
                    "%.16e,%.16e,%d,%d,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e\n",
                    py0, pz0, b, bR, L0L, L0R, dLL, dLR, fnL, fnR,
                    predL, predR, relL, relR, duL, duR,
                    fabs(dLR) / (fabs(dLL) + 1e-30),
                    fabs(fnR) / (fabs(fnL) + 1e-30));
    }
    if (fp2) fclose(fp2);

    {
        double r_dL = max_abs_dL_R / (max_abs_dL_L + 1e-30);
        double r_fn = max_abs_fn_R / (max_abs_fn_L + 1e-30);
        double kn_dL_R = kn_expect * max_abs_dL_R;
        if (max_abs_resid > 1e-6)
            verdict = "fn_ne_kn_dL_check_force_update_or_accumulate";
        else if (max_L0_err > 1e-12)
            verdict = "L0_ne_proxy_free_ref_distance";
        else if (max_abs_resid <= 1e-9 && r_dL > 50.0 &&
                 fabs(max_abs_fn_R - kn_dL_R) / (max_abs_fn_R + 1e-30) < 1e-6)
            verdict = "fn_eq_kn_dL_R_dL_from_relative_ux_first_source";
        else if (max_abs_resid <= 1e-9)
            verdict = "fn_eq_kn_dL_see_dL_asymmetry";
        else
            verdict = "pf_r_fn_needs_manual_review";

        snprintf(path, sizeof(path), "%s/report/pf_r_fn_source.txt", g_out);
        fp3 = fopen(path, "w");
        printf("[DIAG_PF_R] formula: Fn=kn*(L-L0)  kn=%.4e (=kn_scale*E*sp)\n",
               kn_expect);
        printf("[DIAG_PF_R] max|fn| L=%.3e R=%.3e  max|dL| L=%.3e R=%.3e\n",
               max_abs_fn_L, max_abs_fn_R, max_abs_dL_L, max_abs_dL_R);
        printf("[DIAG_PF_R] max|fn-kn*dL|=%.3e  max|L0-L0_ref|=%.3e  pairs=%d\n",
               max_abs_resid, max_L0_err, n_pair);
        printf("[DIAG_PF_R] kn*|dL|_R=%.3e vs max|fn|_R=%.3e  verdict=%s\n",
               kn_dL_R, max_abs_fn_R, verdict);
        if (fp3) {
            fprintf(fp3, "formula=Fn=kn*(L-L0)_along_current_unit; shear=-ks*u_s\n");
            fprintf(fp3, "code=bond_force.c bond_compute_force; dispatch=pp_apply_interaction_law BOND_LED\n");
            fprintf(fp3, "units=L_m,dL_m,kn_N_per_m,fn_N,ks_N_per_m,fs_N\n");
            fprintf(fp3, "kn_expect=kn_scale*E*sp=%.16e\n", kn_expect);
            fprintf(fp3, "n_pf=%d n_L=%d n_R=%d n_pair=%d\n", n_pf, n_L, n_R, n_pair);
            fprintf(fp3, "max_abs_fn_L=%.16e max_abs_fn_R=%.16e\n",
                    max_abs_fn_L, max_abs_fn_R);
            fprintf(fp3, "max_abs_dL_L=%.16e max_abs_dL_R=%.16e\n",
                    max_abs_dL_L, max_abs_dL_R);
            fprintf(fp3, "ratio_max_abs_dL_R_over_L=%.16e\n", r_dL);
            fprintf(fp3, "ratio_max_abs_fn_R_over_L=%.16e\n", r_fn);
            fprintf(fp3, "kn_times_max_abs_dL_R=%.16e\n", kn_dL_R);
            fprintf(fp3, "max_abs_fn_minus_kn_dL=%.16e\n", max_abs_resid);
            fprintf(fp3, "max_abs_du_axial_minus_dL=%.16e\n", max_du_vs_dL);
            fprintf(fp3, "max_abs_L0_minus_ref_dist=%.16e\n", max_L0_err);
            fprintf(fp3, "verdict=%s\n", verdict);
            fprintf(fp3,
                    "note=if fn==kn*dL then 47N is elastic stretch of R PF (dL~2e-7), not accumulate bug; next chase why |ux_f-ux_p|_R >> L\n");
            fclose(fp3);
        }
    }
}

/* FREE ux source: PF/FF/FEM-proxy-path force split on L/R mirrored frees. */
static void dump_free_ux_force_source(void)
{
    char path[512];
    FILE *fp, *fp2, *fp3;
    int i, b;
    double *fx_pf, *fy_pf, *fz_pf, *fx_ff, *fy_ff, *fz_ff;
    double *fx_pp, *fz_pp;
    const char *verdict;

    fx_pf = (double *)calloc((size_t)sphere_num, sizeof(double));
    fy_pf = (double *)calloc((size_t)sphere_num, sizeof(double));
    fz_pf = (double *)calloc((size_t)sphere_num, sizeof(double));
    fx_ff = (double *)calloc((size_t)sphere_num, sizeof(double));
    fy_ff = (double *)calloc((size_t)sphere_num, sizeof(double));
    fz_ff = (double *)calloc((size_t)sphere_num, sizeof(double));
    fx_pp = (double *)calloc((size_t)sphere_num, sizeof(double));
    fz_pp = (double *)calloc((size_t)sphere_num, sizeof(double));
    if (!fx_pf || !fy_pf || !fz_pf || !fx_ff || !fy_ff || !fz_ff ||
        !fx_pp || !fz_pp) {
        free(fx_pf); free(fy_pf); free(fz_pf);
        free(fx_ff); free(fy_ff); free(fz_ff);
        free(fx_pp); free(fz_pp);
        return;
    }

    sphere_clear_force();
    proxy_update_t10();
    /* attribute bond forces without writing to sphere_f first */
    for (b = 0; b < bond_num; ++b) {
        int a, c, ma, mb;
        double dx, dy, dz, L, stretch, nx, ny, nz, fn;
        double fx, fy, fz, ks, ux, uy, uz, un, usx, usy, usz;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
        ma = sphere_motion_mode[a];
        mb = sphere_motion_mode[c];
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        if (L < 1e-30) continue;
        nx = dx / L; ny = dy / L; nz = dz / L;
        stretch = L - bond_L0[b];
        fn = bond_kn[b] * stretch;
        fx = -fn * nx;
        fy = -fn * ny;
        fz = -fn * nz;
        ks = bond_ks[b];
        if (ks > 0.0) {
            ux = dx - bond_rx0[b];
            uy = dy - bond_ry0[b];
            uz = dz - bond_rz0[b];
            un = ux * nx + uy * ny + uz * nz;
            usx = ux - un * nx;
            usy = uy - un * ny;
            usz = uz - un * nz;
            fx += -ks * usx;
            fy += -ks * usy;
            fz += -ks * usz;
        }
        if ((ma == MOTION_PROXY && mb == MOTION_FREE) ||
            (ma == MOTION_FREE && mb == MOTION_PROXY)) {
            fx_pf[a] += fx; fy_pf[a] += fy; fz_pf[a] += fz;
            fx_pf[c] -= fx; fy_pf[c] -= fy; fz_pf[c] -= fz;
        } else if (ma == MOTION_FREE && mb == MOTION_FREE) {
            fx_ff[a] += fx; fy_ff[a] += fy; fz_ff[a] += fz;
            fx_ff[c] -= fx; fy_ff[c] -= fy; fz_ff[c] -= fz;
        } else {
            fx_pp[a] += fx; fz_pp[a] += fz;
            fx_pp[c] -= fx; fz_pp[c] -= fz;
        }
    }
    /* total force for inertia check */
    pp_apply_interaction_law();

    snprintf(path, sizeof(path), "%s/report/free_ux_force_source.csv", g_out);
    fp = fopen(path, "w");
    if (fp)
        fprintf(fp,
                "id,side_near,x0,y0,z0,ux,uy,uz,"
                "fx_total,fy_total,fz_total,"
                "fx_PF,fy_PF,fz_PF,fx_FF,fy_FF,fz_FF,fx_PP,fz_PP,"
                "fx_PFplusFF,resid_fx,"
                "m,ax,ay,az,Fx_inertia_m_ax,"
                "note_damp\n");

    for (i = 0; i < sphere_num; ++i) {
        double x0, y0, z0, ux, uy, uz, m, side;
        const char *near;
        double resid;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        x0 = g_sx0 ? g_sx0[i] : sphere_x[i];
        y0 = g_sy0 ? g_sy0[i] : sphere_y[i];
        z0 = g_sz0 ? g_sz0[i] : sphere_z[i];
        ux = sphere_x[i] - x0;
        uy = sphere_y[i] - y0;
        uz = sphere_z[i] - z0;
        if (fabs(x0 - 0.4925) <= 1e-6) near = "L";
        else if (fabs(x0 - 0.5075) <= 1e-6) near = "R";
        else if (x0 < 0.5) near = "Lmid";
        else near = "Rmid";
        m = sphere_mass[i];
        resid = sphere_fx[i] - (fx_pf[i] + fx_ff[i] + fx_pp[i]);
        side = x0;
        if (fp)
            fprintf(fp,
                    "%d,%s,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,%.16e,"
                    "dem_damp_is_velocity_scale_not_force\n",
                    i, near, x0, y0, z0, ux, uy, uz,
                    sphere_fx[i], sphere_fy[i], sphere_fz[i],
                    fx_pf[i], fy_pf[i], fz_pf[i],
                    fx_ff[i], fy_ff[i], fz_ff[i],
                    fx_pp[i], fz_pp[i],
                    fx_pf[i] + fx_ff[i], resid,
                    m, sphere_ax[i], sphere_ay[i], sphere_az[i],
                    m * sphere_ax[i]);
        (void)side;
    }
    if (fp) fclose(fp);

    /* L/R PF-adjacent free pairs (x=0.4925 <-> 0.5075, same y,z) */
    snprintf(path, sizeof(path), "%s/report/free_ux_force_LR_pairs.csv", g_out);
    fp2 = fopen(path, "w");
    if (fp2)
        fprintf(fp2,
                "y0,z0,idL,idR,uxL,uxR,uzL,uzR,"
                "fxL,fxR,fx_PF_L,fx_PF_R,fx_FF_L,fx_FF_R,"
                "abs_fx_PF_L,abs_fx_PF_R,abs_fx_FF_L,abs_fx_FF_R,"
                "ux_p_L,ux_p_R,du_x_L,du_x_R,"
                "ratio_abs_du,ratio_abs_fx_PF\n");

    {
        double sum_abs_du_L = 0, sum_abs_du_R = 0;
        double sum_abs_fxPF_L = 0, sum_abs_fxPF_R = 0;
        double sum_abs_fxFF_L = 0, sum_abs_fxFF_R = 0;
        double sum_abs_ux_f_L = 0, sum_abs_ux_f_R = 0;
        double sum_abs_ux_p_L = 0, sum_abs_ux_p_R = 0;
        int n_pair = 0;

        for (i = 0; i < sphere_num; ++i) {
            int j, ipL = -1, ipR = -1, bL = -1, bR = -1;
            double x0, y0, z0, uxL, uxR, uzL, uzR, ux_pL = 0, ux_pR = 0;
            if (sphere_motion_mode[i] != MOTION_FREE) continue;
            x0 = g_sx0 ? g_sx0[i] : sphere_x[i];
            y0 = g_sy0 ? g_sy0[i] : sphere_y[i];
            z0 = g_sz0 ? g_sz0[i] : sphere_z[i];
            if (fabs(x0 - 0.4925) > 1e-6) continue;
            for (j = 0; j < sphere_num; ++j) {
                double xj, yj, zj;
                if (sphere_motion_mode[j] != MOTION_FREE) continue;
                xj = g_sx0 ? g_sx0[j] : sphere_x[j];
                yj = g_sy0 ? g_sy0[j] : sphere_y[j];
                zj = g_sz0 ? g_sz0[j] : sphere_z[j];
                if (fabs(xj - 0.5075) > 1e-6) continue;
                if (fabs(yj - y0) > 1e-9 || fabs(zj - z0) > 1e-9) continue;
                /* paired R-near free */
                uxL = sphere_x[i] - x0;
                uzL = sphere_z[i] - z0;
                uxR = sphere_x[j] - xj;
                uzR = sphere_z[j] - zj;
                /* linked proxy ux via PF bond */
                for (b = 0; b < bond_num; ++b) {
                    int a, c, ma, mb, ip, ifr;
                    if (bond_active[b] != BOND_ACTIVE) continue;
                    a = bond_sphereA[b];
                    c = bond_sphereB[b];
                    ma = sphere_motion_mode[a];
                    mb = sphere_motion_mode[c];
                    if (!((ma == MOTION_PROXY && mb == MOTION_FREE) ||
                          (ma == MOTION_FREE && mb == MOTION_PROXY)))
                        continue;
                    ip = (ma == MOTION_PROXY) ? a : c;
                    ifr = (ma == MOTION_FREE) ? a : c;
                    if (ifr == i) {
                        ipL = ip; bL = b;
                        ux_pL = sphere_x[ip] - (g_sx0 ? g_sx0[ip] : sphere_x[ip]);
                    }
                    if (ifr == j) {
                        ipR = ip; bR = b;
                        ux_pR = sphere_x[ip] - (g_sx0 ? g_sx0[ip] : sphere_x[ip]);
                    }
                }
                n_pair++;
                sum_abs_du_L += fabs(uxL - ux_pL);
                sum_abs_du_R += fabs(uxR - ux_pR);
                sum_abs_fxPF_L += fabs(fx_pf[i]);
                sum_abs_fxPF_R += fabs(fx_pf[j]);
                sum_abs_fxFF_L += fabs(fx_ff[i]);
                sum_abs_fxFF_R += fabs(fx_ff[j]);
                sum_abs_ux_f_L += fabs(uxL);
                sum_abs_ux_f_R += fabs(uxR);
                sum_abs_ux_p_L += fabs(ux_pL);
                sum_abs_ux_p_R += fabs(ux_pR);
                if (fp2)
                    fprintf(fp2,
                            "%.16e,%.16e,%d,%d,%.16e,%.16e,%.16e,%.16e,"
                            "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
                            "%.16e,%.16e,%.16e,%.16e,"
                            "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e\n",
                            y0, z0, i, j, uxL, uxR, uzL, uzR,
                            sphere_fx[i], sphere_fx[j],
                            fx_pf[i], fx_pf[j], fx_ff[i], fx_ff[j],
                            fabs(fx_pf[i]), fabs(fx_pf[j]),
                            fabs(fx_ff[i]), fabs(fx_ff[j]),
                            ux_pL, ux_pR, uxL - ux_pL, uxR - ux_pR,
                            fabs(uxR - ux_pR) / (fabs(uxL - ux_pL) + 1e-30),
                            fabs(fx_pf[j]) / (fabs(fx_pf[i]) + 1e-30));
                (void)bL; (void)bR; (void)ipL; (void)ipR;
                break;
            }
        }
        if (fp2) fclose(fp2);

        {
            double r_du = sum_abs_du_R / (sum_abs_du_L + 1e-30);
            double r_pf = sum_abs_fxPF_R / (sum_abs_fxPF_L + 1e-30);
            double r_ff = sum_abs_fxFF_R / (sum_abs_fxFF_L + 1e-30);
            double r_uf = sum_abs_ux_f_R / (sum_abs_ux_f_L + 1e-30);
            double r_up = sum_abs_ux_p_R / (sum_abs_ux_p_L + 1e-30);
            double cancel_R = 0, cancel_L = 0;
            /* typical cancel: |fx_total| << |fx_PF| */
            if (r_pf > 50.0 && r_du > 50.0 && r_uf < 5.0 && r_up > 1.5)
                verdict = "R_du_from_proxy_FEM_minus_free_held_by_FF";
            else if (r_pf > 50.0 && r_uf > 10.0)
                verdict = "R_free_ux_inflated_by_PF_force";
            else if (r_ff > 50.0 && r_pf < 5.0)
                verdict = "R_free_driven_by_FF_network";
            else if (r_du > 50.0 && r_up > r_uf)
                verdict = "R_du_dominated_by_proxy_ux_not_free_alone";
            else
                verdict = "free_ux_force_needs_manual_review";
            (void)cancel_R; (void)cancel_L;

            snprintf(path, sizeof(path), "%s/report/free_ux_force_source.txt", g_out);
            fp3 = fopen(path, "w");
            printf("[DIAG_FREE] pairs=%d |du|_R/L=%.1f |fx_PF|_R/L=%.1f |ux_f|_R/L=%.2f |ux_p|_R/L=%.2f\n",
                   n_pair, r_du, r_pf, r_uf, r_up);
            printf("[DIAG_FREE] verdict=%s\n", verdict);
            if (fp3) {
                fprintf(fp3, "path=proxy_update_t10; bond split PF/FF/PP; pp_apply for total; dem_damp=velocity_only\n");
                fprintf(fp3, "FEM_proxy_path_on_free=Fx_PF_only\n");
                fprintf(fp3, "n_pair=%d\n", n_pair);
                fprintf(fp3, "sum_abs_du_x_L=%.16e sum_abs_du_x_R=%.16e\n",
                        sum_abs_du_L, sum_abs_du_R);
                fprintf(fp3, "sum_abs_fx_PF_L=%.16e sum_abs_fx_PF_R=%.16e\n",
                        sum_abs_fxPF_L, sum_abs_fxPF_R);
                fprintf(fp3, "sum_abs_fx_FF_L=%.16e sum_abs_fx_FF_R=%.16e\n",
                        sum_abs_fxFF_L, sum_abs_fxFF_R);
                fprintf(fp3, "sum_abs_ux_free_L=%.16e sum_abs_ux_free_R=%.16e\n",
                        sum_abs_ux_f_L, sum_abs_ux_f_R);
                fprintf(fp3, "sum_abs_ux_proxy_L=%.16e sum_abs_ux_proxy_R=%.16e\n",
                        sum_abs_ux_p_L, sum_abs_ux_p_R);
                fprintf(fp3, "ratio_abs_du_R_over_L=%.16e\n", r_du);
                fprintf(fp3, "ratio_abs_fx_PF_R_over_L=%.16e\n", r_pf);
                fprintf(fp3, "ratio_abs_fx_FF_R_over_L=%.16e\n", r_ff);
                fprintf(fp3, "ratio_abs_ux_free_R_over_L=%.16e\n", r_uf);
                fprintf(fp3, "ratio_abs_ux_proxy_R_over_L=%.16e\n", r_up);
                fprintf(fp3, "verdict=%s\n", verdict);
                fprintf(fp3,
                        "note=if |fx_PF|_R~47N but |ux_f|_R/L~O(1) and |du|_R/L~150, free is FF-held while proxy FEM-driven; first source of dL is proxy-free relative via PF, not free runaway alone\n");
                fclose(fp3);
            }
        }
    }

    free(fx_pf); free(fy_pf); free(fz_pf);
    free(fx_ff); free(fy_ff); free(fz_ff);
    free(fx_pp); free(fz_pp);
}

/* Causal FF-off vs baseline V2 (frozen numbers from F1_T10_V2_Diag). */
static void dump_ff_off_causal(double tip_v2, double resid, double kese, int qs)
{
    char path[512];
    FILE *fp, *fp2;
    int b, i, n_pf_L = 0, n_pf_R = 0;
    double max_abs_dL_L = 0, max_abs_dL_R = 0;
    double max_abs_fn_L = 0, max_abs_fn_R = 0;
    double max_abs_fs_L = 0, max_abs_fs_R = 0;
    double sum_abs_ux_p_L = 0, sum_abs_ux_p_R = 0;
    double sum_abs_ux_f_L = 0, sum_abs_ux_f_R = 0;
    double sum_abs_du_L = 0, sum_abs_du_R = 0;
    int n_p_L = 0, n_p_R = 0, n_f_L = 0, n_f_R = 0;
    const char *verdict;
    const double tip_base = -9.615035194898e-04;
    const double dL_L_base = 1.289944143688e-09;
    const double dL_R_base = 1.962017977374e-07;
    const double fn_L_base = 3.095865944852e-01;
    const double fn_R_base = 4.708843145698e+01;
    const double ux_p_L_base = 3.817044596510e-07;
    const double ux_p_R_base = 8.317302516714e-07;

    sphere_clear_force();
    proxy_update_t10();
    pp_apply_interaction_law();

    snprintf(path, sizeof(path), "%s/report/ff_off_pf_bonds.csv", g_out);
    fp = fopen(path, "w");
    if (fp)
        fprintf(fp,
                "bond,proxy,free,side,L0,L,dL,fn,fs,ux_p,ux_f,du_x\n");

    for (b = 0; b < bond_num; ++b) {
        int a, c, ma, mb, ip, ifr, side;
        double dx, dy, dz, L, dL, px0, fx0, ux_p, ux_f;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0) continue;
        ma = sphere_motion_mode[a];
        mb = sphere_motion_mode[c];
        if (!((ma == MOTION_PROXY && mb == MOTION_FREE) ||
              (ma == MOTION_FREE && mb == MOTION_PROXY)))
            continue;
        ip = (ma == MOTION_PROXY) ? a : c;
        ifr = (ma == MOTION_FREE) ? a : c;
        side = proxy_side(ip);
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        dL = L - bond_L0[b];
        px0 = g_sx0 ? g_sx0[ip] : sphere_x[ip];
        fx0 = g_sx0 ? g_sx0[ifr] : sphere_x[ifr];
        ux_p = sphere_x[ip] - px0;
        ux_f = sphere_x[ifr] - fx0;
        if (side < 0) {
            n_pf_L++;
            if (fabs(dL) > max_abs_dL_L) max_abs_dL_L = fabs(dL);
            if (fabs(bond_fn[b]) > max_abs_fn_L) max_abs_fn_L = fabs(bond_fn[b]);
            if (fabs(bond_fs[b]) > max_abs_fs_L) max_abs_fs_L = fabs(bond_fs[b]);
            sum_abs_du_L += fabs(ux_f - ux_p);
        } else if (side > 0) {
            n_pf_R++;
            if (fabs(dL) > max_abs_dL_R) max_abs_dL_R = fabs(dL);
            if (fabs(bond_fn[b]) > max_abs_fn_R) max_abs_fn_R = fabs(bond_fn[b]);
            if (fabs(bond_fs[b]) > max_abs_fs_R) max_abs_fs_R = fabs(bond_fs[b]);
            sum_abs_du_R += fabs(ux_f - ux_p);
        }
        if (fp)
            fprintf(fp, "%d,%d,%d,%s,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e\n",
                    b, ip, ifr, (side < 0) ? "L" : ((side > 0) ? "R" : "?"),
                    bond_L0[b], L, dL, bond_fn[b], bond_fs[b],
                    ux_p, ux_f, ux_f - ux_p);
    }
    if (fp) fclose(fp);

    for (i = 0; i < sphere_num; ++i) {
        double x0, ux;
        int side;
        x0 = g_sx0 ? g_sx0[i] : sphere_x[i];
        ux = sphere_x[i] - x0;
        if (sphere_motion_mode[i] == MOTION_PROXY) {
            side = proxy_side(i);
            if (side < 0) { sum_abs_ux_p_L += fabs(ux); n_p_L++; }
            else if (side > 0) { sum_abs_ux_p_R += fabs(ux); n_p_R++; }
        } else if (sphere_motion_mode[i] == MOTION_FREE) {
            if (fabs(x0 - 0.4925) <= 1e-6) {
                sum_abs_ux_f_L += fabs(ux); n_f_L++;
            } else if (fabs(x0 - 0.5075) <= 1e-6) {
                sum_abs_ux_f_R += fabs(ux); n_f_R++;
            }
        }
    }
    if (n_p_L > 0) sum_abs_ux_p_L /= (double)n_p_L;
    if (n_p_R > 0) sum_abs_ux_p_R /= (double)n_p_R;
    if (n_f_L > 0) sum_abs_ux_f_L /= (double)n_f_L;
    if (n_f_R > 0) sum_abs_ux_f_R /= (double)n_f_R;

    {
        double r_dL = max_abs_dL_R / (max_abs_dL_L + 1e-30);
        double r_fn = max_abs_fn_R / (max_abs_fn_L + 1e-30);
        double drop_fn_R = max_abs_fn_R / (fn_R_base + 1e-30);
        double drop_dL_R = max_abs_dL_R / (dL_R_base + 1e-30);
        if (drop_fn_R < 0.2 && drop_dL_R < 0.2)
            verdict = "FF_necessary_for_R_47N_PF_and_stuck_free";
        else if (drop_fn_R < 0.5 && drop_dL_R < 0.5)
            verdict = "FF_major_contributor_R_PF_reduced";
        else if (drop_fn_R > 0.8 && r_fn > 50.0)
            verdict = "FF_not_necessary_R_47N_persists";
        else
            verdict = "FF_off_needs_manual_review";

        snprintf(path, sizeof(path), "%s/report/ff_off_causal.txt", g_out);
        fp2 = fopen(path, "w");
        printf("[DIAG_FFOFF] tip=%.6e (base=%.6e) n_ff_off=%d\n",
               tip_v2, tip_base, g_n_ff_off);
        printf("[DIAG_FFOFF] max|dL| L=%.3e R=%.3e (base L=%.3e R=%.3e)\n",
               max_abs_dL_L, max_abs_dL_R, dL_L_base, dL_R_base);
        printf("[DIAG_FFOFF] max|fn| L=%.3e R=%.3e (base L=%.3e R=%.3e)\n",
               max_abs_fn_L, max_abs_fn_R, fn_L_base, fn_R_base);
        printf("[DIAG_FFOFF] mean|ux_p| L=%.3e R=%.3e |ux_f|near L=%.3e R=%.3e\n",
               sum_abs_ux_p_L, sum_abs_ux_p_R, sum_abs_ux_f_L, sum_abs_ux_f_R);
        printf("[DIAG_FFOFF] R fn/base=%.3f dL/base=%.3f verdict=%s\n",
               drop_fn_R, drop_dL_R, verdict);
        if (fp2) {
            fprintf(fp2, "experiment=FF_off_keep_PF_Proxy_FEM\n");
            fprintf(fp2, "params=sp=%.16e kn_scale=%.16e ks_kn=%.16e P=%.16e\n",
                    SPACING, KN_SCALE, KS_KN, FZ);
            fprintf(fp2, "n_ff_deactivated=%d\n", g_n_ff_off);
            fprintf(fp2, "n_pf_L=%d n_pf_R=%d\n", n_pf_L, n_pf_R);
            fprintf(fp2, "tip_ff_off=%.16e tip_base_V2=%.16e\n", tip_v2, tip_base);
            fprintf(fp2, "resid=%.16e kese=%.16e qs=%d\n", resid, kese, qs);
            fprintf(fp2, "max_abs_dL_L=%.16e max_abs_dL_R=%.16e\n",
                    max_abs_dL_L, max_abs_dL_R);
            fprintf(fp2, "max_abs_dL_L_base=%.16e max_abs_dL_R_base=%.16e\n",
                    dL_L_base, dL_R_base);
            fprintf(fp2, "max_abs_fn_L=%.16e max_abs_fn_R=%.16e\n",
                    max_abs_fn_L, max_abs_fn_R);
            fprintf(fp2, "max_abs_fn_L_base=%.16e max_abs_fn_R_base=%.16e\n",
                    fn_L_base, fn_R_base);
            fprintf(fp2, "max_abs_fs_L=%.16e max_abs_fs_R=%.16e\n",
                    max_abs_fs_L, max_abs_fs_R);
            fprintf(fp2, "mean_abs_ux_proxy_L=%.16e mean_abs_ux_proxy_R=%.16e\n",
                    sum_abs_ux_p_L, sum_abs_ux_p_R);
            fprintf(fp2, "mean_abs_ux_proxy_L_base=%.16e mean_abs_ux_proxy_R_base=%.16e\n",
                    ux_p_L_base, ux_p_R_base);
            fprintf(fp2, "mean_abs_ux_free_nearL=%.16e mean_abs_ux_free_nearR=%.16e\n",
                    sum_abs_ux_f_L, sum_abs_ux_f_R);
            fprintf(fp2, "sum_abs_du_x_L=%.16e sum_abs_du_x_R=%.16e\n",
                    sum_abs_du_L, sum_abs_du_R);
            fprintf(fp2, "ratio_max_abs_dL_R_over_L=%.16e\n", r_dL);
            fprintf(fp2, "ratio_max_abs_fn_R_over_L=%.16e\n", r_fn);
            fprintf(fp2, "ratio_fn_R_over_base=%.16e\n", drop_fn_R);
            fprintf(fp2, "ratio_dL_R_over_base=%.16e\n", drop_dL_R);
            fprintf(fp2, "verdict=%s\n", verdict);
            fprintf(fp2,
                    "note=if R |fn| and |dL| collapse vs base when FF off, FF was necessary to pin FREE against FEM-driven PROXY\n");
            fprintf(fp2, "vtk_formal_diag=UNTOUCHED (backup series_113_backup)\n");
            fclose(fp2);
        }
    }
}

static void dump_ff_force_audit(void)
{
    char path[512];
    FILE *fp, *fp2, *fp3;
    int b, i;
    int n_ff = 0, n_ff_LL = 0, n_ff_RR = 0, n_ff_cross = 0;
    double sum_fn_LL = 0, sum_fn_RR = 0, sum_fn_cross = 0;
    double sum_fs_LL = 0, sum_fs_RR = 0, sum_fs_cross = 0;
    double sum_fn_ax_LL = 0, sum_fn_ax_RR = 0, sum_fn_ax_cross = 0;
    /* layer stations: 0.4925, 0.4975, 0.5025, 0.5075 */
    double layer_x[4] = { 0.4925, 0.4975, 0.5025, 0.5075 };
    double iface_fn_abs[3] = { 0, 0, 0 }; /* between layers 0-1, 1-2, 2-3 */
    double iface_fn_ax[3] = { 0, 0, 0 };
    int iface_n[3] = { 0, 0, 0 };
    double ux_layer[4], uz_layer[4], fx_layer[4], fz_layer[4];
    int n_layer[4];
    const char *verdict;
    double mean_uz_L, mean_uz_R, mean_ux_L, mean_ux_R;
    double ratio_iface, ratio_fn_RR_LL;

    /* ensure forces current */
    sphere_clear_force();
    proxy_update_t10();
    pp_apply_interaction_law();

    for (i = 0; i < 4; ++i) {
        ux_layer[i] = uz_layer[i] = fx_layer[i] = fz_layer[i] = 0.0;
        n_layer[i] = 0;
    }

    snprintf(path, sizeof(path), "%s/report/free_spheres_end.csv", g_out);
    fp = fopen(path, "w");
    if (fp)
        fprintf(fp, "id,x0,y0,z0,ux,uy,uz,fx,fy,fz,layer\n");
    for (i = 0; i < sphere_num; ++i) {
        double x0, y0, z0, ux, uy, uz;
        int lay = -1, k;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        x0 = g_sx0 ? g_sx0[i] : sphere_x[i];
        y0 = g_sy0 ? g_sy0[i] : sphere_y[i];
        z0 = g_sz0 ? g_sz0[i] : sphere_z[i];
        ux = sphere_x[i] - x0;
        uy = sphere_y[i] - y0;
        uz = sphere_z[i] - z0;
        for (k = 0; k < 4; ++k)
            if (fabs(x0 - layer_x[k]) <= 1e-6) { lay = k; break; }
        if (lay >= 0) {
            ux_layer[lay] += ux;
            uz_layer[lay] += uz;
            fx_layer[lay] += sphere_fx[i];
            fz_layer[lay] += sphere_fz[i];
            n_layer[lay]++;
        }
        if (fp)
            fprintf(fp, "%d,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%d\n",
                    i, x0, y0, z0, ux, uy, uz,
                    sphere_fx[i], sphere_fy[i], sphere_fz[i], lay);
    }
    if (fp) fclose(fp);
    for (i = 0; i < 4; ++i) {
        if (n_layer[i] <= 0) continue;
        ux_layer[i] /= (double)n_layer[i];
        uz_layer[i] /= (double)n_layer[i];
        /* keep sum force as total for layer */
    }

    snprintf(path, sizeof(path), "%s/report/ff_bonds_end.csv", g_out);
    fp2 = fopen(path, "w");
    if (fp2)
        fprintf(fp2,
                "bond,a,b,xa0,xb0,zone,L0,L,dL,fn,fs,fn_abs,fs_abs,"
                "nx,ax_fn,layer_a,layer_b\n");

    for (b = 0; b < bond_num; ++b) {
        int a, c, ma, mb, la = -1, lb = -1, k;
        double xa, xb, dx, dy, dz, L, dL, nx, ax_fn;
        const char *zone;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
        ma = sphere_motion_mode[a];
        mb = sphere_motion_mode[c];
        if (!(ma == MOTION_FREE && mb == MOTION_FREE)) continue;
        n_ff++;
        xa = g_sx0 ? g_sx0[a] : sphere_x[a];
        xb = g_sx0 ? g_sx0[c] : sphere_x[c];
        dx = sphere_x[c] - sphere_x[a];
        dy = sphere_y[c] - sphere_y[a];
        dz = sphere_z[c] - sphere_z[a];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        dL = L - bond_L0[b];
        nx = (L > 1e-30) ? (dx / L) : 0.0; /* a->b, +x component */
        ax_fn = bond_fn[b] * nx; /* axial along +x if bond pulls/pushes */
        for (k = 0; k < 4; ++k) {
            if (fabs(xa - layer_x[k]) <= 1e-6) la = k;
            if (fabs(xb - layer_x[k]) <= 1e-6) lb = k;
        }
        if (xa < 0.5 && xb < 0.5) {
            zone = "LL";
            n_ff_LL++;
            sum_fn_LL += fabs(bond_fn[b]);
            sum_fs_LL += fabs(bond_fs[b]);
            sum_fn_ax_LL += fabs(ax_fn);
        } else if (xa > 0.5 && xb > 0.5) {
            zone = "RR";
            n_ff_RR++;
            sum_fn_RR += fabs(bond_fn[b]);
            sum_fs_RR += fabs(bond_fs[b]);
            sum_fn_ax_RR += fabs(ax_fn);
        } else {
            zone = "CROSS";
            n_ff_cross++;
            sum_fn_cross += fabs(bond_fn[b]);
            sum_fs_cross += fabs(bond_fs[b]);
            sum_fn_ax_cross += fabs(ax_fn);
        }
        /* inter-layer interfaces */
        if (la >= 0 && lb >= 0 && la != lb) {
            int lo = (la < lb) ? la : lb;
            int hi = (la < lb) ? lb : la;
            if (hi == lo + 1 && lo >= 0 && lo < 3) {
                iface_n[lo]++;
                iface_fn_abs[lo] += fabs(bond_fn[b]);
                iface_fn_ax[lo] += fabs(ax_fn);
            }
        }
        if (fp2)
            fprintf(fp2,
                    "%d,%d,%d,%.16e,%.16e,%s,%.16e,%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,%d,%d\n",
                    b, a, c, xa, xb, zone, bond_L0[b], L, dL,
                    bond_fn[b], bond_fs[b], fabs(bond_fn[b]), fabs(bond_fs[b]),
                    nx, ax_fn, la, lb);
    }
    if (fp2) fclose(fp2);

    mean_ux_L = (n_layer[0] > 0) ? ux_layer[0] : 0.0;
    mean_uz_L = (n_layer[0] > 0) ? uz_layer[0] : 0.0;
    mean_ux_R = (n_layer[3] > 0) ? ux_layer[3] : 0.0;
    mean_uz_R = (n_layer[3] > 0) ? uz_layer[3] : 0.0;
    ratio_fn_RR_LL = sum_fn_RR / (sum_fn_LL + 1e-30);
    ratio_iface = iface_fn_abs[2] / (iface_fn_abs[0] + 1e-30); /* R-near / L-near */

    if (n_ff_LL > 0 && n_ff_RR > 0 && n_ff_cross > 0 &&
        ratio_fn_RR_LL > 5.0 && ratio_iface > 5.0 &&
        fabs(mean_uz_L - mean_uz_R) < 1e-6)
        verdict = "FREE_break_right_loaded_left_idle";
    else if (n_ff_cross <= 0)
        verdict = "FREE_no_cross_midplane_FF";
    else if (ratio_fn_RR_LL > 5.0)
        verdict = "FREE_attenuated_R_to_L";
    else
        verdict = "FREE_transmission_comparable";

    snprintf(path, sizeof(path), "%s/report/ff_transmission.txt", g_out);
    fp3 = fopen(path, "w");
    printf("[DIAG] FREE layers n=%d/%d/%d/%d uz=%.3e/%.3e/%.3e/%.3e\n",
           n_layer[0], n_layer[1], n_layer[2], n_layer[3],
           uz_layer[0], uz_layer[1], uz_layer[2], uz_layer[3]);
    printf("[DIAG] FF n=%d LL=%d CROSS=%d RR=%d |fn| LL=%.3e CROSS=%.3e RR=%.3e\n",
           n_ff, n_ff_LL, n_ff_cross, n_ff_RR,
           sum_fn_LL, sum_fn_cross, sum_fn_RR);
    printf("[DIAG] FF iface |fn| L->..->R: %.3e / %.3e / %.3e\n",
           iface_fn_abs[0], iface_fn_abs[1], iface_fn_abs[2]);
    printf("[DIAG] FREE verdict=%s\n", verdict);
    if (fp3) {
        fprintf(fp3, "n_ff=%d n_ff_LL=%d n_ff_CROSS=%d n_ff_RR=%d\n",
                n_ff, n_ff_LL, n_ff_cross, n_ff_RR);
        fprintf(fp3, "sum_abs_fn_LL=%.16e\n", sum_fn_LL);
        fprintf(fp3, "sum_abs_fn_CROSS=%.16e\n", sum_fn_cross);
        fprintf(fp3, "sum_abs_fn_RR=%.16e\n", sum_fn_RR);
        fprintf(fp3, "sum_abs_fs_LL=%.16e\n", sum_fs_LL);
        fprintf(fp3, "sum_abs_fs_CROSS=%.16e\n", sum_fs_cross);
        fprintf(fp3, "sum_abs_fs_RR=%.16e\n", sum_fs_RR);
        fprintf(fp3, "sum_abs_ax_fn_LL=%.16e\n", sum_fn_ax_LL);
        fprintf(fp3, "sum_abs_ax_fn_CROSS=%.16e\n", sum_fn_ax_cross);
        fprintf(fp3, "sum_abs_ax_fn_RR=%.16e\n", sum_fn_ax_RR);
        fprintf(fp3, "ratio_abs_fn_RR_over_LL=%.16e\n", ratio_fn_RR_LL);
        fprintf(fp3, "iface01_n=%d abs_fn=%.16e abs_ax=%.16e\n",
                iface_n[0], iface_fn_abs[0], iface_fn_ax[0]);
        fprintf(fp3, "iface12_n=%d abs_fn=%.16e abs_ax=%.16e\n",
                iface_n[1], iface_fn_abs[1], iface_fn_ax[1]);
        fprintf(fp3, "iface23_n=%d abs_fn=%.16e abs_ax=%.16e\n",
                iface_n[2], iface_fn_abs[2], iface_fn_ax[2]);
        fprintf(fp3, "ratio_iface23_over_01=%.16e\n", ratio_iface);
        for (i = 0; i < 4; ++i)
            fprintf(fp3,
                    "layer%d_x=%.6g n=%d mean_ux=%.16e mean_uz=%.16e sum_fx=%.16e sum_fz=%.16e\n",
                    i, layer_x[i], n_layer[i],
                    (n_layer[i] > 0) ? ux_layer[i] : 0.0,
                    (n_layer[i] > 0) ? uz_layer[i] : 0.0,
                    fx_layer[i], fz_layer[i]);
        fprintf(fp3, "mean_ux_Lnear=%.16e mean_uz_Lnear=%.16e\n",
                mean_ux_L, mean_uz_L);
        fprintf(fp3, "mean_ux_Rnear=%.16e mean_uz_Rnear=%.16e\n",
                mean_ux_R, mean_uz_R);
        fprintf(fp3, "duz_R_minus_L=%.16e\n", mean_uz_R - mean_uz_L);
        fprintf(fp3, "dux_R_minus_L=%.16e\n", mean_ux_R - mean_ux_L);
        fprintf(fp3, "verdict=%s\n", verdict);
        if (verdict[0] == 'F' && strstr(verdict, "break"))
            fprintf(fp3, "note=right FF highly loaded; left FF weak; uz almost flat => load not effectively carried L<-R through FREE\n");
        else if (strstr(verdict, "attenuated"))
            fprintf(fp3, "note=FF chain exists but force decays strongly toward left\n");
        else if (strstr(verdict, "no_cross"))
            fprintf(fp3, "note=no FF crossing midplane; L and R FREE disconnected\n");
        else
            fprintf(fp3, "note=FF L/R force levels comparable; transmission plausible\n");
        fclose(fp3);
    }
}

static void dump_proxy_kinematics(void)
{
    char path[512];
    FILE *fp, *fp2, *fp3;
    int i, b, a;
    double sum_abs_dL_L = 0, sum_abs_dL_R = 0;
    double sum_abs_dux_p_L = 0, sum_abs_dux_p_R = 0;
    double sum_abs_dux_f_L = 0, sum_abs_dux_f_R = 0;
    double sum_abs_duz_p_L = 0, sum_abs_duz_p_R = 0;
    double sum_abs_duz_f_L = 0, sum_abs_duz_f_R = 0;
    double mean_abs_ux_p_L = 0, mean_abs_ux_p_R = 0;
    double mean_abs_uz_p_L = 0, mean_abs_uz_p_R = 0;
    int n_p_L = 0, n_p_R = 0, n_pf = 0;
    const char *verdict;
    double ratio_dL, ratio_uz_p, ratio_ux_p;

    /* kinematics from current FEM; refresh proxy positions from T10 shape */
    proxy_update_t10();

    snprintf(path, sizeof(path), "%s/report/proxy_kinematics.csv", g_out);
    fp = fopen(path, "w");
    if (fp)
        fprintf(fp,
                "proxy,side,hostTet,"
                "L1,L2,L3,L4,"
                "N0,N1,N2,N3,N4,N5,N6,N7,N8,N9,"
                "ux,uy,uz,"
                "ux_host,uy_host,uz_host,"
                "err_ux,err_uy,err_uz,"
                "nid0,nid1,nid2,nid3,nid4,nid5,nid6,nid7,nid8,nid9,"
                "uz_n0,uz_n1,uz_n2,uz_n3,uz_n4,uz_n5,uz_n6,uz_n7,uz_n8,uz_n9,"
                "contrib_uz0,contrib_uz1,contrib_uz2,contrib_uz3,contrib_uz4,"
                "contrib_uz5,contrib_uz6,contrib_uz7,contrib_uz8,contrib_uz9\n");

    for (i = 0; i < sphere_num; ++i) {
        int t, nid[10], side;
        double L[4], N[10];
        double px0, py0, pz0, ux, uy, uz;
        double hx, hy, hz;
        double uz_n[10], cuz[10];
        if (sphere_motion_mode[i] != MOTION_PROXY) continue;
        side = proxy_side(i);
        t = sphere_hostTet[i];
        if (t < 0 || fem_t10_tet_nodes(t, nid) != 0) continue;
        L[0] = sphere_N1[i]; L[1] = sphere_N2[i];
        L[2] = sphere_N3[i]; L[3] = sphere_N4[i];
        fem_t10_shape_N(L, N);
        px0 = g_sx0 ? g_sx0[i] : sphere_x[i];
        py0 = g_sy0 ? g_sy0[i] : sphere_y[i];
        pz0 = g_sz0 ? g_sz0[i] : sphere_z[i];
        ux = sphere_x[i] - px0;
        uy = sphere_y[i] - py0;
        uz = sphere_z[i] - pz0;
        hx = hy = hz = 0.0;
        for (a = 0; a < 10; ++a) {
            int p = nid[a];
            double nx = node_x[p] - g_x0[p];
            double ny = node_y[p] - g_y0[p];
            double nz = node_z[p] - g_z0[p];
            uz_n[a] = nz;
            cuz[a] = N[a] * nz;
            hx += N[a] * nx;
            hy += N[a] * ny;
            hz += N[a] * nz;
        }
        if (side < 0) {
            n_p_L++;
            mean_abs_ux_p_L += fabs(ux);
            mean_abs_uz_p_L += fabs(uz);
        } else if (side > 0) {
            n_p_R++;
            mean_abs_ux_p_R += fabs(ux);
            mean_abs_uz_p_R += fabs(uz);
        }
        if (fp) {
            fprintf(fp,
                    "%d,%s,%d,"
                    "%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,"
                    "%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,"
                    "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e\n",
                    i, (side < 0) ? "L" : ((side > 0) ? "R" : "?"), t,
                    L[0], L[1], L[2], L[3],
                    N[0], N[1], N[2], N[3], N[4], N[5], N[6], N[7], N[8], N[9],
                    ux, uy, uz, hx, hy, hz,
                    ux - hx, uy - hy, uz - hz,
                    nid[0], nid[1], nid[2], nid[3], nid[4],
                    nid[5], nid[6], nid[7], nid[8], nid[9],
                    uz_n[0], uz_n[1], uz_n[2], uz_n[3], uz_n[4],
                    uz_n[5], uz_n[6], uz_n[7], uz_n[8], uz_n[9],
                    cuz[0], cuz[1], cuz[2], cuz[3], cuz[4],
                    cuz[5], cuz[6], cuz[7], cuz[8], cuz[9]);
        }
    }
    if (fp) fclose(fp);
    if (n_p_L > 0) {
        mean_abs_ux_p_L /= (double)n_p_L;
        mean_abs_uz_p_L /= (double)n_p_L;
    }
    if (n_p_R > 0) {
        mean_abs_ux_p_R /= (double)n_p_R;
        mean_abs_uz_p_R /= (double)n_p_R;
    }

    /* refresh bond forces for dL consistency with current positions */
    sphere_clear_force();
    proxy_update_t10();
    pp_apply_interaction_law();

    snprintf(path, sizeof(path), "%s/report/pf_dL_source.csv", g_out);
    fp2 = fopen(path, "w");
    if (fp2)
        fprintf(fp2,
                "bond,proxy,free,side,L0,L,dL,"
                "ux_p,uz_p,ux_f,uz_f,"
                "dux,duz,du_axial,"
                "src_end,abs_ux_p,abs_ux_f,abs_uz_p,abs_uz_f\n");

    for (b = 0; b < bond_num; ++b) {
        int aa, cc, ma, mb, ip, ifr, side;
        double dx0, dy0, dz0, L0v, nx, ny, nz;
        double px0, pz0, fx0, fz0;
        double ux_p, uz_p, ux_f, uz_f, dux, duz, du_ax, L, dL;
        const char *src;
        if (bond_active[b] != BOND_ACTIVE) continue;
        aa = bond_sphereA[b];
        cc = bond_sphereB[b];
        if (aa < 0 || cc < 0 || aa >= sphere_num || cc >= sphere_num) continue;
        ma = sphere_motion_mode[aa];
        mb = sphere_motion_mode[cc];
        if (!((ma == MOTION_PROXY && mb == MOTION_FREE) ||
              (ma == MOTION_FREE && mb == MOTION_PROXY)))
            continue;
        ip = (ma == MOTION_PROXY) ? aa : cc;
        ifr = (ma == MOTION_FREE) ? aa : cc;
        side = proxy_side(ip);
        px0 = g_sx0 ? g_sx0[ip] : sphere_x[ip];
        pz0 = g_sz0 ? g_sz0[ip] : sphere_z[ip];
        fx0 = g_sx0 ? g_sx0[ifr] : sphere_x[ifr];
        fz0 = g_sz0 ? g_sz0[ifr] : sphere_z[ifr];
        ux_p = sphere_x[ip] - px0;
        uz_p = sphere_z[ip] - pz0;
        ux_f = sphere_x[ifr] - fx0;
        uz_f = sphere_z[ifr] - fz0;
        dux = ux_p - ux_f;
        duz = uz_p - uz_f;
        /* reference bond axis from rest */
        dx0 = (g_sx0 ? g_sx0[cc] : sphere_x[cc]) - (g_sx0 ? g_sx0[aa] : sphere_x[aa]);
        dy0 = (g_sy0 ? g_sy0[cc] : sphere_y[cc]) - (g_sy0 ? g_sy0[aa] : sphere_y[aa]);
        dz0 = (g_sz0 ? g_sz0[cc] : sphere_z[cc]) - (g_sz0 ? g_sz0[aa] : sphere_z[aa]);
        L0v = sqrt(dx0 * dx0 + dy0 * dy0 + dz0 * dz0);
        if (L0v < 1e-30) L0v = bond_L0[b];
        nx = dx0 / L0v; ny = dy0 / L0v; nz = dz0 / L0v;
        /* relative displacement of free wrt proxy projected on rest axis:
           dL ≈ (u_b - u_a) · n_ab ; use free-proxy with sign from endpoints */
        {
            double uax = sphere_x[aa] - (g_sx0 ? g_sx0[aa] : sphere_x[aa]);
            double uay = sphere_y[aa] - (g_sy0 ? g_sy0[aa] : sphere_y[aa]);
            double uaz = sphere_z[aa] - (g_sz0 ? g_sz0[aa] : sphere_z[aa]);
            double ubx = sphere_x[cc] - (g_sx0 ? g_sx0[cc] : sphere_x[cc]);
            double uby = sphere_y[cc] - (g_sy0 ? g_sy0[cc] : sphere_y[cc]);
            double ubz = sphere_z[cc] - (g_sz0 ? g_sz0[cc] : sphere_z[cc]);
            du_ax = (ubx - uax) * nx + (uby - uay) * ny + (ubz - uaz) * nz;
        }
        L = sqrt((sphere_x[cc] - sphere_x[aa]) * (sphere_x[cc] - sphere_x[aa])
               + (sphere_y[cc] - sphere_y[aa]) * (sphere_y[cc] - sphere_y[aa])
               + (sphere_z[cc] - sphere_z[aa]) * (sphere_z[cc] - sphere_z[aa]));
        dL = L - bond_L0[b];
        if (fabs(ux_p) + fabs(uz_p) > fabs(ux_f) + fabs(uz_f))
            src = "proxy_end";
        else if (fabs(ux_f) + fabs(uz_f) > 1.2 * (fabs(ux_p) + fabs(uz_p) + 1e-30))
            src = "free_end";
        else
            src = "both_or_small";
        n_pf++;
        if (side < 0) {
            sum_abs_dL_L += fabs(dL);
            sum_abs_dux_p_L += fabs(ux_p);
            sum_abs_dux_f_L += fabs(ux_f);
            sum_abs_duz_p_L += fabs(uz_p);
            sum_abs_duz_f_L += fabs(uz_f);
        } else if (side > 0) {
            sum_abs_dL_R += fabs(dL);
            sum_abs_dux_p_R += fabs(ux_p);
            sum_abs_dux_f_R += fabs(ux_f);
            sum_abs_duz_p_R += fabs(uz_p);
            sum_abs_duz_f_R += fabs(uz_f);
        }
        if (fp2)
            fprintf(fp2,
                    "%d,%d,%d,%s,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,"
                    "%s,%.16e,%.16e,%.16e,%.16e\n",
                    b, ip, ifr, (side < 0) ? "L" : ((side > 0) ? "R" : "?"),
                    bond_L0[b], L, dL,
                    ux_p, uz_p, ux_f, uz_f,
                    dux, duz, du_ax,
                    src, fabs(ux_p), fabs(ux_f), fabs(uz_p), fabs(uz_f));
    }
    if (fp2) fclose(fp2);

    ratio_dL = sum_abs_dL_R / (sum_abs_dL_L + 1e-30);
    ratio_uz_p = mean_abs_uz_p_R / (mean_abs_uz_p_L + 1e-30);
    ratio_ux_p = mean_abs_ux_p_R / (mean_abs_ux_p_L + 1e-30);

    /* L and R free near PF have similar |uz|; dL driven by relative ux mostly for axial bonds along x */
    if (ratio_dL > 50.0 &&
        sum_abs_dux_p_R + sum_abs_dux_f_R >
            5.0 * (sum_abs_dux_p_L + sum_abs_dux_f_L + 1e-30))
        verdict = "R_relative_axial_motion_dominates_dL";
    else if (ratio_dL > 50.0 && mean_abs_uz_p_L < 1e-8 && mean_abs_uz_p_R > 1e-6)
        verdict = "L_proxy_overconstrained_almost_zero_disp";
    else if (ratio_dL > 50.0 && ratio_uz_p > 5.0)
        verdict = "R_proxy_FEM_disp_much_larger";
    else if (ratio_dL > 50.0)
        verdict = "dL_asymmetry_from_relative_kinematics";
    else
        verdict = "dL_L_R_comparable";

    snprintf(path, sizeof(path), "%s/report/proxy_kinematics.txt", g_out);
    fp3 = fopen(path, "w");
    printf("[DIAG] proxy |ux| L=%.3e R=%.3e |uz| L=%.3e R=%.3e\n",
           mean_abs_ux_p_L, mean_abs_ux_p_R, mean_abs_uz_p_L, mean_abs_uz_p_R);
    printf("[DIAG] PF sum|dL| L=%.3e R=%.3e ratio_R/L=%.3f\n",
           sum_abs_dL_L, sum_abs_dL_R, ratio_dL);
    printf("[DIAG] proxy_kin verdict=%s\n", verdict);
    if (fp3) {
        fprintf(fp3, "n_proxy_L=%d n_proxy_R=%d n_pf=%d\n", n_p_L, n_p_R, n_pf);
        fprintf(fp3, "mean_abs_ux_proxy_L=%.16e\n", mean_abs_ux_p_L);
        fprintf(fp3, "mean_abs_ux_proxy_R=%.16e\n", mean_abs_ux_p_R);
        fprintf(fp3, "mean_abs_uz_proxy_L=%.16e\n", mean_abs_uz_p_L);
        fprintf(fp3, "mean_abs_uz_proxy_R=%.16e\n", mean_abs_uz_p_R);
        fprintf(fp3, "ratio_abs_uz_proxy_R_over_L=%.16e\n", ratio_uz_p);
        fprintf(fp3, "ratio_abs_ux_proxy_R_over_L=%.16e\n", ratio_ux_p);
        fprintf(fp3, "sum_abs_dL_L=%.16e\n", sum_abs_dL_L);
        fprintf(fp3, "sum_abs_dL_R=%.16e\n", sum_abs_dL_R);
        fprintf(fp3, "ratio_abs_dL_R_over_L=%.16e\n", ratio_dL);
        fprintf(fp3, "sum_abs_ux_proxy_on_PF_L=%.16e\n", sum_abs_dux_p_L);
        fprintf(fp3, "sum_abs_ux_free_on_PF_L=%.16e\n", sum_abs_dux_f_L);
        fprintf(fp3, "sum_abs_ux_proxy_on_PF_R=%.16e\n", sum_abs_dux_p_R);
        fprintf(fp3, "sum_abs_ux_free_on_PF_R=%.16e\n", sum_abs_dux_f_R);
        fprintf(fp3, "sum_abs_uz_proxy_on_PF_L=%.16e\n", sum_abs_duz_p_L);
        fprintf(fp3, "sum_abs_uz_free_on_PF_L=%.16e\n", sum_abs_duz_f_L);
        fprintf(fp3, "sum_abs_uz_proxy_on_PF_R=%.16e\n", sum_abs_duz_p_R);
        fprintf(fp3, "sum_abs_uz_free_on_PF_R=%.16e\n", sum_abs_duz_f_R);
        fprintf(fp3, "verdict=%s\n", verdict);
        fprintf(fp3, "note=target is source of |dL|_R/|dL|_L~150; compare proxy vs free ends and L/R FEM host contrib\n");
        fclose(fp3);
    }
}

static void dump_axial_ux_asymmetry(void)
{
    char path[512];
    FILE *fp, *fp2, *fp3;
    int i, b;
    const double EI = E_MAT * (W_BEAM * H_BEAM * H_BEAM * H_BEAM / 12.0);
    const double gap = CANT_GAP_XMAX - CANT_GAP_XMIN;
    double uxL = 0, uzL = 0, uxR = 0, uzR = 0;
    double thL = 0, thR = 0, duxdx_L = 0, duxdx_R = 0;
    int nL = 0, nR = 0, n_grad_L = 0, n_grad_R = 0;
    double mean_abs_dL_meas_L = 0, mean_abs_dL_meas_R = 0;
    double mean_abs_dL_eb_L = 0, mean_abs_dL_eb_R = 0;
    double mean_abs_dux_meas_L = 0, mean_abs_dux_meas_R = 0;
    double mean_abs_dux_eb_L = 0, mean_abs_dux_eb_R = 0;
    int n_pf_L = 0, n_pf_R = 0;
    double xmin_pL = 1e99, xmax_pL = -1e99, xmin_pR = 1e99, xmax_pR = -1e99;
    double xmin_fL = 1e99, xmax_fR = -1e99;
    double xcur_pL = 0, xcur_pR = 0;
    int npL = 0, npR = 0;
    const char *verdict;
    double ratio_meas, ratio_eb, ratio_meas_over_eb_L, ratio_meas_over_eb_R;

    /* Euler tip-load rotation: theta(x)= P*x*(2L-x)/(2 EI), ux=-z*theta */
    /* use FZ (negative) */

    snprintf(path, sizeof(path), "%s/report/gap_face_nodes.csv", g_out);
    fp = fopen(path, "w");
    if (fp)
        fprintf(fp, "face,node,x0,y0,z0,x,ux,uz,is_corner\n");

    for (i = 0; i < node_num; ++i) {
        int cor = (g_is_corner && g_is_corner[i]) ? 1 : 0;
        double ux = node_x[i] - g_x0[i];
        double uz = node_z[i] - g_z0[i];
        const char *face = NULL;
        if (fabs(g_x0[i] - CANT_GAP_XMIN) <= 1e-9) {
            face = "L";
            uxL += ux; uzL += uz; nL++;
        } else if (fabs(g_x0[i] - CANT_GAP_XMAX) <= 1e-9) {
            face = "R";
            uxR += ux; uzR += uz; nR++;
        }
        if (face && fp)
            fprintf(fp, "%s,%d,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%d\n",
                    face, i, g_x0[i], g_y0[i], g_z0[i], node_x[i], ux, uz, cor);
    }
    if (fp) fclose(fp);
    if (nL > 0) { uxL /= nL; uzL /= nL; }
    if (nR > 0) { uxR /= nR; uzR /= nR; }

    /* rotation & dux/dx from paired nodes at same (y,z), neighbors along x */
    snprintf(path, sizeof(path), "%s/report/gap_face_grad.csv", g_out);
    fp2 = fopen(path, "w");
    if (fp2)
        fprintf(fp2,
                "face,node,y0,z0,x_in,x_out,ux_in,ux_out,uz_in,uz_out,"
                "dux_dx,duz_dx,theta_est,eb_theta,eb_eps_x\n");

    for (i = 0; i < node_num; ++i) {
        int j, j_in = -1, j_out = -1;
        double xface, xin_t, xout_t, dx;
        double ux_i, uz_i, ux_o, uz_o, duxdx, duzdx, th, eb_th, eb_eps;
        const char *face;
        if (fabs(g_x0[i] - CANT_GAP_XMIN) <= 1e-9) {
            face = "L";
            xface = CANT_GAP_XMIN;
            /* inside left FEM: smaller x; outside toward gap: larger x */
            xin_t = xface - (L_BEAM / (double)NX) * 0.5; /* half brick ~0.025? wait NX=20 solid, left has 10 bricks over 0.4875 => dx=0.04875 */
        } else if (fabs(g_x0[i] - CANT_GAP_XMAX) <= 1e-9) {
            face = "R";
            xface = CANT_GAP_XMAX;
            xin_t = xface + (L_BEAM / (double)NX) * 0.5;
        } else
            continue;

        /* brick length on each side: Ll=0.4875 with nxl=10 => dx=0.04875 */
        {
            double dx_brick = (CANT_GAP_XMIN) / (double)(NX / 2);
            if (face[0] == 'L') {
                xin_t = xface - dx_brick;
                xout_t = xface; /* face itself is out toward gap */
            } else {
                xin_t = xface + dx_brick;
                xout_t = xface;
            }
        }

        for (j = 0; j < node_num; ++j) {
            if (fabs(g_y0[j] - g_y0[i]) > 1e-9) continue;
            if (fabs(g_z0[j] - g_z0[i]) > 1e-9) continue;
            if (face[0] == 'L') {
                if (fabs(g_x0[j] - xin_t) <= 1e-6) j_in = j;
                if (fabs(g_x0[j] - xface) <= 1e-9) j_out = j;
            } else {
                if (fabs(g_x0[j] - xin_t) <= 1e-6) j_in = j;
                if (fabs(g_x0[j] - xface) <= 1e-9) j_out = j;
            }
        }
        if (j_in < 0 || j_out < 0) continue;
        ux_i = node_x[j_in] - g_x0[j_in];
        uz_i = node_z[j_in] - g_z0[j_in];
        ux_o = node_x[j_out] - g_x0[j_out];
        uz_o = node_z[j_out] - g_z0[j_out];
        dx = g_x0[j_out] - g_x0[j_in];
        if (fabs(dx) < 1e-12) continue;
        duxdx = (ux_o - ux_i) / dx;
        duzdx = (uz_o - uz_i) / dx;
        th = duzdx; /* small-angle rotation about +y */
        eb_th = FZ * xface * (2.0 * L_BEAM - xface) / (2.0 * EI);
        eb_eps = -g_z0[i] * eb_th; /* εx ≈ -z θ' but use -z θ/L local? use -z*κ, κ=dθ/dx≈P(L-x)/EI */
        {
            double kappa = FZ * (L_BEAM - xface) / EI;
            eb_eps = -g_z0[i] * kappa;
        }
        if (face[0] == 'L') {
            duxdx_L += duxdx; thL += th; n_grad_L++;
        } else {
            duxdx_R += duxdx; thR += th; n_grad_R++;
        }
        if (fp2)
            fprintf(fp2,
                    "%s,%d,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,%.16e\n",
                    face, i, g_y0[i], g_z0[i],
                    g_x0[j_in], g_x0[j_out], ux_i, ux_o, uz_i, uz_o,
                    duxdx, duzdx, th, eb_th, eb_eps);
    }
    if (fp2) fclose(fp2);
    if (n_grad_L > 0) { duxdx_L /= n_grad_L; thL /= n_grad_L; }
    if (n_grad_R > 0) { duxdx_R /= n_grad_R; thR /= n_grad_R; }

    /* PF measured vs EB expected relative axial over L0 */
    snprintf(path, sizeof(path), "%s/report/pf_ux_vs_eb.csv", g_out);
    fp = fopen(path, "w");
    if (fp)
        fprintf(fp,
                "bond,proxy,free,side,z0,L0,dL,dux,"
                "ux_p,ux_f,uz_p,uz_f,"
                "eb_theta_p,eb_theta_f,eb_dux,eb_dL,ratio_dL_meas_eb,"
                "x0_p,x0_f,x_p,x_f\n");

    for (b = 0; b < bond_num; ++b) {
        int a, c, ma, mb, ip, ifr, side;
        double z0, L0v, L, dL, dux;
        double px0, fx0, pz0, fz0, ux_p, ux_f, uz_p, uz_f;
        double th_p, th_f, eb_dux, kappa_m, eb_dL, ratio;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
        ma = sphere_motion_mode[a];
        mb = sphere_motion_mode[c];
        if (!((ma == MOTION_PROXY && mb == MOTION_FREE) ||
              (ma == MOTION_FREE && mb == MOTION_PROXY)))
            continue;
        ip = (ma == MOTION_PROXY) ? a : c;
        ifr = (ma == MOTION_FREE) ? a : c;
        side = proxy_side(ip);
        px0 = g_sx0 ? g_sx0[ip] : sphere_x[ip];
        fx0 = g_sx0 ? g_sx0[ifr] : sphere_x[ifr];
        pz0 = g_sz0 ? g_sz0[ip] : sphere_z[ip];
        fz0 = g_sz0 ? g_sz0[ifr] : sphere_z[ifr];
        z0 = 0.5 * (pz0 + fz0);
        ux_p = sphere_x[ip] - px0;
        ux_f = sphere_x[ifr] - fx0;
        uz_p = sphere_z[ip] - pz0;
        uz_f = sphere_z[ifr] - fz0;
        dux = ux_f - ux_p;
        L0v = bond_L0[b];
        L = sqrt((sphere_x[c] - sphere_x[a]) * (sphere_x[c] - sphere_x[a])
               + (sphere_y[c] - sphere_y[a]) * (sphere_y[c] - sphere_y[a])
               + (sphere_z[c] - sphere_z[a]) * (sphere_z[c] - sphere_z[a]));
        dL = L - L0v;
        th_p = FZ * px0 * (2.0 * L_BEAM - px0) / (2.0 * EI);
        th_f = FZ * fx0 * (2.0 * L_BEAM - fx0) / (2.0 * EI);
        /* plane-sections: ux=-z*theta => dux_eb = -z*(th_f-th_p) */
        eb_dux = -z0 * (th_f - th_p);
        /* for nearly horizontal bond along +x, dL≈dux*(sign of free-proxy x) */
        kappa_m = FZ * (L_BEAM - 0.5 * (px0 + fx0)) / EI;
        eb_dL = -z0 * kappa_m * (fx0 - px0); /* ≈εx*Δx */
        ratio = fabs(dL) / (fabs(eb_dL) + 1e-30);
        if (side < 0) {
            n_pf_L++;
            mean_abs_dL_meas_L += fabs(dL);
            mean_abs_dL_eb_L += fabs(eb_dL);
            mean_abs_dux_meas_L += fabs(dux);
            mean_abs_dux_eb_L += fabs(eb_dux);
            if (px0 < xmin_pL) xmin_pL = px0;
            if (px0 > xmax_pL) xmax_pL = px0;
            if (fx0 < xmin_fL) xmin_fL = fx0;
            xcur_pL += sphere_x[ip];
            npL++;
        } else if (side > 0) {
            n_pf_R++;
            mean_abs_dL_meas_R += fabs(dL);
            mean_abs_dL_eb_R += fabs(eb_dL);
            mean_abs_dux_meas_R += fabs(dux);
            mean_abs_dux_eb_R += fabs(eb_dux);
            if (px0 < xmin_pR) xmin_pR = px0;
            if (px0 > xmax_pR) xmax_pR = px0;
            if (fx0 > xmax_fR) xmax_fR = fx0;
            xcur_pR += sphere_x[ip];
            npR++;
        }
        if (fp)
            fprintf(fp,
                    "%d,%d,%d,%s,%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e\n",
                    b, ip, ifr, (side < 0) ? "L" : ((side > 0) ? "R" : "?"),
                    z0, L0v, dL, dux, ux_p, ux_f, uz_p, uz_f,
                    th_p, th_f, eb_dux, eb_dL, ratio,
                    px0, fx0, sphere_x[ip], sphere_x[ifr]);
    }
    if (fp) fclose(fp);
    if (n_pf_L > 0) {
        mean_abs_dL_meas_L /= n_pf_L;
        mean_abs_dL_eb_L /= n_pf_L;
        mean_abs_dux_meas_L /= n_pf_L;
        mean_abs_dux_eb_L /= n_pf_L;
        xcur_pL /= npL;
    }
    if (n_pf_R > 0) {
        mean_abs_dL_meas_R /= n_pf_R;
        mean_abs_dL_eb_R /= n_pf_R;
        mean_abs_dux_meas_R /= n_pf_R;
        mean_abs_dux_eb_R /= n_pf_R;
        xcur_pR /= npR;
    }

    ratio_meas = mean_abs_dL_meas_R / (mean_abs_dL_meas_L + 1e-30);
    ratio_eb = mean_abs_dL_eb_R / (mean_abs_dL_eb_L + 1e-30);
    ratio_meas_over_eb_L = mean_abs_dL_meas_L / (mean_abs_dL_eb_L + 1e-30);
    ratio_meas_over_eb_R = mean_abs_dL_meas_R / (mean_abs_dL_eb_R + 1e-30);

    /* geometry symmetry of reference */
    {
        double mid = 0.5 * L_BEAM;
        double mirror_err = fabs((mid - xmax_pL) - (xmin_pR - mid))
                          + fabs((mid - xmin_fL) - (xmax_fR - mid));
        if (ratio_eb < 2.0 && ratio_meas > 50.0 &&
            ratio_meas_over_eb_R > 0.3 && ratio_meas_over_eb_R < 3.0 &&
            ratio_meas_over_eb_L < 0.1)
            verdict = "R_dL_real_bending_L_dL_suppressed";
        else if (ratio_meas_over_eb_R > 5.0 && ratio_meas_over_eb_L > 5.0)
            verdict = "both_inflated_vs_EB_possible_reference_artifact";
        else if (mirror_err > 1e-6)
            verdict = "reference_geometry_L_R_asymmetric";
        else if (ratio_meas_over_eb_R > 0.3 && ratio_meas_over_eb_R < 3.0)
            verdict = "R_consistent_with_bending_L_anomalous";
        else
            verdict = "needs_manual_review";
        (void)gap;
    }

    snprintf(path, sizeof(path), "%s/report/axial_ux_asymmetry.txt", g_out);
    fp3 = fopen(path, "w");
    printf("[DIAG] face mean ux L=%.3e R=%.3e uz L=%.3e R=%.3e\n",
           uxL, uxR, uzL, uzR);
    printf("[DIAG] dux/dx L=%.3e R=%.3e theta L=%.3e R=%.3e\n",
           duxdx_L, duxdx_R, thL, thR);
    printf("[DIAG] |dL| meas L=%.3e R=%.3e (ratio=%.1f) EB L=%.3e R=%.3e\n",
           mean_abs_dL_meas_L, mean_abs_dL_meas_R, ratio_meas,
           mean_abs_dL_eb_L, mean_abs_dL_eb_R);
    printf("[DIAG] meas/EB L=%.3f R=%.3f verdict=%s\n",
           ratio_meas_over_eb_L, ratio_meas_over_eb_R, verdict);
    if (fp3) {
        fprintf(fp3, "gap=[%.16e,%.16e] width=%.16e\n",
                CANT_GAP_XMIN, CANT_GAP_XMAX, gap);
        fprintf(fp3, "n_face_L=%d n_face_R=%d\n", nL, nR);
        fprintf(fp3, "mean_ux_face_L=%.16e mean_ux_face_R=%.16e\n", uxL, uxR);
        fprintf(fp3, "mean_uz_face_L=%.16e mean_uz_face_R=%.16e\n", uzL, uzR);
        fprintf(fp3, "mean_dux_dx_L=%.16e mean_dux_dx_R=%.16e\n", duxdx_L, duxdx_R);
        fprintf(fp3, "mean_theta_est_L=%.16e mean_theta_est_R=%.16e\n", thL, thR);
        fprintf(fp3, "eb_theta_Lface=%.16e\n",
                FZ * CANT_GAP_XMIN * (2.0 * L_BEAM - CANT_GAP_XMIN) / (2.0 * EI));
        fprintf(fp3, "eb_theta_Rface=%.16e\n",
                FZ * CANT_GAP_XMAX * (2.0 * L_BEAM - CANT_GAP_XMAX) / (2.0 * EI));
        fprintf(fp3, "proxy_x0_L=[%.16e,%.16e] mean_x_cur=%.16e\n",
                xmin_pL, xmax_pL, xcur_pL);
        fprintf(fp3, "proxy_x0_R=[%.16e,%.16e] mean_x_cur=%.16e\n",
                xmin_pR, xmax_pR, xcur_pR);
        fprintf(fp3, "free_x0_near_L=%.16e free_x0_near_R=%.16e\n",
                xmin_fL, xmax_fR);
        fprintf(fp3, "mean_abs_dL_meas_L=%.16e mean_abs_dL_meas_R=%.16e\n",
                mean_abs_dL_meas_L, mean_abs_dL_meas_R);
        fprintf(fp3, "mean_abs_dL_eb_L=%.16e mean_abs_dL_eb_R=%.16e\n",
                mean_abs_dL_eb_L, mean_abs_dL_eb_R);
        fprintf(fp3, "mean_abs_dux_meas_L=%.16e mean_abs_dux_meas_R=%.16e\n",
                mean_abs_dux_meas_L, mean_abs_dux_meas_R);
        fprintf(fp3, "mean_abs_dux_eb_L=%.16e mean_abs_dux_eb_R=%.16e\n",
                mean_abs_dux_eb_L, mean_abs_dux_eb_R);
        fprintf(fp3, "ratio_dL_meas_R_over_L=%.16e\n", ratio_meas);
        fprintf(fp3, "ratio_dL_eb_R_over_L=%.16e\n", ratio_eb);
        fprintf(fp3, "ratio_meas_over_eb_L=%.16e\n", ratio_meas_over_eb_L);
        fprintf(fp3, "ratio_meas_over_eb_R=%.16e\n", ratio_meas_over_eb_R);
        fprintf(fp3, "verdict=%s\n", verdict);
        fprintf(fp3,
                "note=EB predicts similar |dL| on L/R PF; if R~EB and L<<EB then R Delta_ux is real bending and L is suppressed co-motion\n");
        fclose(fp3);
    }
}

static void dump_lside_fem_proxy_coupling(void)
{
    char path[512];
    FILE *fp, *fp2, *fp3;
    int i, a, j;
    const double EI = E_MAT * (W_BEAM * H_BEAM * H_BEAM * H_BEAM / 12.0);
    double dx_brick = CANT_GAP_XMIN / (double)(NX / 2);
    int n_pair = 0;
    double sum_abs_ux_node_L = 0, sum_abs_ux_node_R = 0;
    double sum_abs_ux_rec_L = 0, sum_abs_ux_rec_R = 0;
    double sum_abs_ux_p_L = 0, sum_abs_ux_p_R = 0;
    double sum_abs_duxdx_L = 0, sum_abs_duxdx_R = 0;
    double sum_abs_ux_eb_L = 0, sum_abs_ux_eb_R = 0;
    const char *verdict;

    proxy_update_t10();

    snprintf(path, sizeof(path), "%s/report/fem_proxy_chain.csv", g_out);
    fp = fopen(path, "w");
    if (fp)
        fprintf(fp,
                "proxy,side,hostTet,host_cx0,"
                "dom_nid,dom_N,dom_x0,dom_y0,dom_z0,"
                "ux_dom,uz_dom,"
                "ux_rec,uz_rec,ux_proxy,uz_proxy,"
                "err_ux,err_uz,"
                "ux_eb,uz_eb,"
                "nid_in,ux_in,uz_in,dux_dx,duz_dx,"
                "L1,L2,L3,L4,N4,N5,N6,N7,N8,N9,"
                "code_path\n");

    for (i = 0; i < sphere_num; ++i) {
        int t, nid[10], side, dom = 0, nid_in = -1;
        double L[4], N[10], Nmax;
        double px0, py0, pz0, ux_p, uy_p, uz_p;
        double ux_rec, uy_rec, uz_rec;
        double hx = 0, hy = 0, hz = 0, cx0 = 0;
        double th_eb, ux_eb, uz_eb;
        double ux_in = 0, uz_in = 0, duxdx = 0, duzdx = 0;
        double xin_t;
        if (sphere_motion_mode[i] != MOTION_PROXY) continue;
        side = proxy_side(i);
        t = sphere_hostTet[i];
        if (t < 0 || fem_t10_tet_nodes(t, nid) != 0) continue;
        L[0] = sphere_N1[i]; L[1] = sphere_N2[i];
        L[2] = sphere_N3[i]; L[3] = sphere_N4[i];
        fem_t10_shape_N(L, N);
        Nmax = -1.0;
        for (a = 0; a < 10; ++a) {
            if (fabs(N[a]) > Nmax) { Nmax = fabs(N[a]); dom = a; }
            cx0 += 0.1 * g_x0[nid[a]];
            hx += N[a] * (node_x[nid[a]] - g_x0[nid[a]]);
            hy += N[a] * (node_y[nid[a]] - g_y0[nid[a]]);
            hz += N[a] * (node_z[nid[a]] - g_z0[nid[a]]);
        }
        px0 = g_sx0 ? g_sx0[i] : sphere_x[i];
        py0 = g_sy0 ? g_sy0[i] : sphere_y[i];
        pz0 = g_sz0 ? g_sz0[i] : sphere_z[i];
        ux_p = sphere_x[i] - px0;
        uy_p = sphere_y[i] - py0;
        uz_p = sphere_z[i] - pz0;
        ux_rec = hx; uy_rec = hy; uz_rec = hz;
        th_eb = FZ * px0 * (2.0 * L_BEAM - px0) / (2.0 * EI);
        ux_eb = -pz0 * th_eb;
        uz_eb = FZ * px0 * px0 * (3.0 * L_BEAM - px0) / (6.0 * EI);

        xin_t = (side < 0) ? (CANT_GAP_XMIN - dx_brick) : (CANT_GAP_XMAX + dx_brick);
        for (j = 0; j < node_num; ++j) {
            if (fabs(g_y0[j] - g_y0[nid[dom]]) > 1e-9) continue;
            if (fabs(g_z0[j] - g_z0[nid[dom]]) > 1e-9) continue;
            if (fabs(g_x0[j] - xin_t) <= 1e-6) { nid_in = j; break; }
        }
        if (nid_in >= 0) {
            double dx;
            ux_in = node_x[nid_in] - g_x0[nid_in];
            uz_in = node_z[nid_in] - g_z0[nid_in];
            dx = g_x0[nid[dom]] - g_x0[nid_in];
            if (fabs(dx) > 1e-12) {
                duxdx = ((node_x[nid[dom]] - g_x0[nid[dom]]) - ux_in) / dx;
                duzdx = ((node_z[nid[dom]] - g_z0[nid[dom]]) - uz_in) / dx;
            }
        }

        if (side < 0) {
            sum_abs_ux_node_L += fabs(node_x[nid[dom]] - g_x0[nid[dom]]);
            sum_abs_ux_rec_L += fabs(ux_rec);
            sum_abs_ux_p_L += fabs(ux_p);
            sum_abs_duxdx_L += fabs(duxdx);
            sum_abs_ux_eb_L += fabs(ux_eb);
            n_pair++;
        } else if (side > 0) {
            sum_abs_ux_node_R += fabs(node_x[nid[dom]] - g_x0[nid[dom]]);
            sum_abs_ux_rec_R += fabs(ux_rec);
            sum_abs_ux_p_R += fabs(ux_p);
            sum_abs_duxdx_R += fabs(duxdx);
            sum_abs_ux_eb_R += fabs(ux_eb);
        }

        if (fp)
            fprintf(fp,
                    "%d,%s,%d,%.16e,"
                    "%d,%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,"
                    "%.16e,%.16e,"
                    "%d,%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
                    "find_hostTet->ProxyLayer->refresh_L->proxy_update_t10(N1-10)\n",
                    i, (side < 0) ? "L" : ((side > 0) ? "R" : "?"), t, cx0,
                    nid[dom], N[dom], g_x0[nid[dom]], g_y0[nid[dom]], g_z0[nid[dom]],
                    node_x[nid[dom]] - g_x0[nid[dom]],
                    node_z[nid[dom]] - g_z0[nid[dom]],
                    ux_rec, uz_rec, ux_p, uz_p,
                    ux_p - ux_rec, uz_p - uz_rec,
                    ux_eb, uz_eb,
                    nid_in, ux_in, uz_in, duxdx, duzdx,
                    L[0], L[1], L[2], L[3],
                    N[4], N[5], N[6], N[7], N[8], N[9]);
    }
    if (fp) fclose(fp);

    /* paired L/R by (y0,z0) of dominant face node */
    snprintf(path, sizeof(path), "%s/report/fem_proxy_LR_pairs.csv", g_out);
    fp2 = fopen(path, "w");
    if (fp2)
        fprintf(fp2,
                "y0,z0,"
                "pL,nidL,ux_dom_L,uz_dom_L,ux_p_L,uz_p_L,dux_dx_L,ux_eb_L,"
                "pR,nidR,ux_dom_R,uz_dom_R,ux_p_R,uz_p_R,dux_dx_R,ux_eb_R,"
                "ratio_abs_ux_p_R_L,ratio_abs_duxdx_R_L\n");
    for (i = 0; i < sphere_num; ++i) {
        int tL, nidL[10], domL = 0, a2, iR, tR, nidR[10], domR = 0, j2, nid_inL = -1, nid_inR = -1;
        double NL[10], LL[4], NR[10], LR[4], Nmax;
        double y0, z0, uxL, uzL, uxPL, uzPL, duxL = 0, uxebL;
        double uxR, uzR, uxPR, uzPR, duxR = 0, uxebR, th;
        if (sphere_motion_mode[i] != MOTION_PROXY) continue;
        if (proxy_side(i) >= 0) continue;
        tL = sphere_hostTet[i];
        if (tL < 0 || fem_t10_tet_nodes(tL, nidL) != 0) continue;
        LL[0] = sphere_N1[i]; LL[1] = sphere_N2[i];
        LL[2] = sphere_N3[i]; LL[3] = sphere_N4[i];
        fem_t10_shape_N(LL, NL);
        Nmax = -1;
        for (a2 = 0; a2 < 10; ++a2)
            if (fabs(NL[a2]) > Nmax) { Nmax = fabs(NL[a2]); domL = a2; }
        y0 = g_y0[nidL[domL]];
        z0 = g_z0[nidL[domL]];
        iR = -1;
        for (j2 = 0; j2 < sphere_num; ++j2) {
            double yR, zR;
            if (sphere_motion_mode[j2] != MOTION_PROXY) continue;
            if (proxy_side(j2) <= 0) continue;
            tR = sphere_hostTet[j2];
            if (tR < 0 || fem_t10_tet_nodes(tR, nidR) != 0) continue;
            LR[0] = sphere_N1[j2]; LR[1] = sphere_N2[j2];
            LR[2] = sphere_N3[j2]; LR[3] = sphere_N4[j2];
            fem_t10_shape_N(LR, NR);
            Nmax = -1; domR = 0;
            for (a2 = 0; a2 < 10; ++a2)
                if (fabs(NR[a2]) > Nmax) { Nmax = fabs(NR[a2]); domR = a2; }
            yR = g_y0[nidR[domR]];
            zR = g_z0[nidR[domR]];
            if (fabs(yR - y0) <= 1e-9 && fabs(zR - z0) <= 1e-9) {
                iR = j2;
                break;
            }
        }
        if (iR < 0) continue;
        uxL = node_x[nidL[domL]] - g_x0[nidL[domL]];
        uzL = node_z[nidL[domL]] - g_z0[nidL[domL]];
        uxPL = sphere_x[i] - (g_sx0 ? g_sx0[i] : sphere_x[i]);
        uzPL = sphere_z[i] - (g_sz0 ? g_sz0[i] : sphere_z[i]);
        th = FZ * (g_sx0 ? g_sx0[i] : sphere_x[i]) *
             (2.0 * L_BEAM - (g_sx0 ? g_sx0[i] : sphere_x[i])) / (2.0 * EI);
        uxebL = -z0 * th;
        uxR = node_x[nidR[domR]] - g_x0[nidR[domR]];
        uzR = node_z[nidR[domR]] - g_z0[nidR[domR]];
        uxPR = sphere_x[iR] - (g_sx0 ? g_sx0[iR] : sphere_x[iR]);
        uzPR = sphere_z[iR] - (g_sz0 ? g_sz0[iR] : sphere_z[iR]);
        th = FZ * (g_sx0 ? g_sx0[iR] : sphere_x[iR]) *
             (2.0 * L_BEAM - (g_sx0 ? g_sx0[iR] : sphere_x[iR])) / (2.0 * EI);
        uxebR = -z0 * th;
        for (j2 = 0; j2 < node_num; ++j2) {
            if (fabs(g_y0[j2] - y0) > 1e-9 || fabs(g_z0[j2] - z0) > 1e-9) continue;
            if (fabs(g_x0[j2] - (CANT_GAP_XMIN - dx_brick)) <= 1e-6) nid_inL = j2;
            if (fabs(g_x0[j2] - (CANT_GAP_XMAX + dx_brick)) <= 1e-6) nid_inR = j2;
        }
        if (nid_inL >= 0) {
            double dx = g_x0[nidL[domL]] - g_x0[nid_inL];
            if (fabs(dx) > 1e-12)
                duxL = (uxL - (node_x[nid_inL] - g_x0[nid_inL])) / dx;
        }
        if (nid_inR >= 0) {
            double dx = g_x0[nidR[domR]] - g_x0[nid_inR];
            if (fabs(dx) > 1e-12)
                duxR = (uxR - (node_x[nid_inR] - g_x0[nid_inR])) / dx;
        }
        if (fp2)
            fprintf(fp2,
                    "%.16e,%.16e,"
                    "%d,%d,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
                    "%d,%d,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e\n",
                    y0, z0,
                    i, nidL[domL], uxL, uzL, uxPL, uzPL, duxL, uxebL,
                    iR, nidR[domR], uxR, uzR, uxPR, uzPR, duxR, uxebR,
                    fabs(uxPR) / (fabs(uxPL) + 1e-30),
                    fabs(duxR) / (fabs(duxL) + 1e-30));
    }
    if (fp2) fclose(fp2);

    {
        double r_node = sum_abs_ux_node_R / (sum_abs_ux_node_L + 1e-30);
        double r_p = sum_abs_ux_p_R / (sum_abs_ux_p_L + 1e-30);
        double r_grad = sum_abs_duxdx_R / (sum_abs_duxdx_L + 1e-30);
        double r_eb = sum_abs_ux_eb_R / (sum_abs_ux_eb_L + 1e-30);
        double frac_L = sum_abs_ux_p_L / (sum_abs_ux_eb_L + 1e-30);
        double frac_R = sum_abs_ux_p_R / (sum_abs_ux_eb_R + 1e-30);
        /* mapping fidelity: rec vs proxy */
        if (fabs(sum_abs_ux_rec_L - sum_abs_ux_p_L) < 1e-12 &&
            fabs(sum_abs_ux_rec_R - sum_abs_ux_p_R) < 1e-12 &&
            frac_L < 0.2 && frac_R > 0.5)
            verdict = "L_FEM_field_ux_too_small_not_proxy_lock";
        else if (fabs(sum_abs_ux_rec_L - sum_abs_ux_p_L) > 1e-9)
            verdict = "L_proxy_update_mismatch_host_reconstruct";
        else if (r_grad > 10.0 && frac_L < 0.2)
            verdict = "L_FEM_duxdx_suppressed_vs_R";
        else if (r_node < 1.5 && r_p > 1.5)
            verdict = "proxy_amplifies_R_beyond_dom_node";
        else
            verdict = "see_fem_proxy_chain_csv";
        (void)r_eb;

        snprintf(path, sizeof(path), "%s/report/lside_fem_proxy.txt", g_out);
        fp3 = fopen(path, "w");
        printf("[DIAG] FEM->Proxy path: find_host->ProxyLayer->refresh_L->proxy_update_t10\n");
        printf("[DIAG] sum|ux| domNode L=%.3e R=%.3e  proxy L=%.3e R=%.3e\n",
               sum_abs_ux_node_L, sum_abs_ux_node_R, sum_abs_ux_p_L, sum_abs_ux_p_R);
        printf("[DIAG] sum|dux/dx| L=%.3e R=%.3e  proxy/EB L=%.3f R=%.3f\n",
               sum_abs_duxdx_L, sum_abs_duxdx_R, frac_L, frac_R);
        printf("[DIAG] L-FEM-Proxy verdict=%s\n", verdict);
        if (fp3) {
            fprintf(fp3, "code_path=sphere_find_host_tet(or refresh)->sphere_apply_proxy_layer_from_mask->fem_t10_refresh_proxy_barycentric->proxy_update_t10\n");
            fprintf(fp3, "force_return=force_mapping_proxy_to_t10 (N1-N10); T4 force_mapping_proxy_to_tet NOT used in this driver\n");
            fprintf(fp3, "ProxyLayer=want_proxy if INTERFACE or DEM near shell; requires host_ok else demoted FREE (proxy_no_host)\n");
            fprintf(fp3, "reference=capture_sphere0 after refresh; g_sx0 is packing rest, not FEM-deformed\n");
            fprintf(fp3, "BC=fem_t10_fix only x0<=0; gap faces not fixed\n");
            fprintf(fp3, "n_proxy_pairs_approx=%d\n", n_pair);
            fprintf(fp3, "sum_abs_ux_domNode_L=%.16e\n", sum_abs_ux_node_L);
            fprintf(fp3, "sum_abs_ux_domNode_R=%.16e\n", sum_abs_ux_node_R);
            fprintf(fp3, "sum_abs_ux_reconstruct_L=%.16e\n", sum_abs_ux_rec_L);
            fprintf(fp3, "sum_abs_ux_reconstruct_R=%.16e\n", sum_abs_ux_rec_R);
            fprintf(fp3, "sum_abs_ux_proxy_L=%.16e\n", sum_abs_ux_p_L);
            fprintf(fp3, "sum_abs_ux_proxy_R=%.16e\n", sum_abs_ux_p_R);
            fprintf(fp3, "sum_abs_duxdx_L=%.16e\n", sum_abs_duxdx_L);
            fprintf(fp3, "sum_abs_duxdx_R=%.16e\n", sum_abs_duxdx_R);
            fprintf(fp3, "sum_abs_ux_eb_L=%.16e\n", sum_abs_ux_eb_L);
            fprintf(fp3, "sum_abs_ux_eb_R=%.16e\n", sum_abs_ux_eb_R);
            fprintf(fp3, "ratio_ux_dom_R_over_L=%.16e\n", r_node);
            fprintf(fp3, "ratio_ux_proxy_R_over_L=%.16e\n", r_p);
            fprintf(fp3, "ratio_duxdx_R_over_L=%.16e\n", r_grad);
            fprintf(fp3, "proxy_over_eb_L=%.16e\n", frac_L);
            fprintf(fp3, "proxy_over_eb_R=%.16e\n", frac_R);
            fprintf(fp3, "verdict=%s\n", verdict);
            fprintf(fp3, "note=if reconstruct==proxy and L proxy/EB<<1 while R~O(1), L dL suppression is FEM host field (too little ux gradient), not ProxyLayer lock or bad N mapping\n");
            fclose(fp3);
        }
    }
}

/* Pure solid T10 FEM: L/R symmetry at virtual seam planes (no V2). */
static void dump_pure_fem_lr_symmetry(void)
{
    char path[512];
    FILE *fp, *fp2, *fp3;
    int i, j, e, a;
    const double EI = E_MAT * (W_BEAM * H_BEAM * H_BEAM * H_BEAM / 12.0);
    double xL = -1e99, xR = 1e99;
    double sum_abs_ux_L = 0, sum_abs_ux_R = 0;
    double sum_abs_uz_L = 0, sum_abs_uz_R = 0;
    double sum_abs_duxdx_L = 0, sum_abs_duxdx_R = 0;
    double sum_abs_exx_L = 0, sum_abs_exx_R = 0;
    double sum_abs_exz_L = 0, sum_abs_exz_R = 0;
    double sum_abs_ux_eb_L = 0, sum_abs_ux_eb_R = 0;
    double sum_abs_exx_eb_L = 0, sum_abs_exx_eb_R = 0;
    int nL = 0, nR = 0, n_pair = 0, n_grad = 0;
    int n_tet_L = 0, n_tet_R = 0, n_neg_L = 0, n_neg_R = 0;
    int nflip = 0, nneg = 0;
    double mirror_err = 0;
    const char *verdict;

    /* nearest solid planes to virtual gap faces */
    for (i = 0; i < node_num; ++i) {
        if (g_x0[i] <= CANT_GAP_XMIN + 1e-12 && g_x0[i] > xL)
            xL = g_x0[i];
        if (g_x0[i] >= CANT_GAP_XMAX - 1e-12 && g_x0[i] < xR)
            xR = g_x0[i];
    }
    mirror_err = fabs((0.5 * L_BEAM - xL) - (xR - 0.5 * L_BEAM));

    snprintf(path, sizeof(path), "%s/report/pure_fem_LR_nodes.csv", g_out);
    fp = fopen(path, "w");
    if (fp)
        fprintf(fp, "face,node,x0,y0,z0,ux,uz,uy,eb_ux,eb_uz,eb_exx\n");

    for (i = 0; i < node_num; ++i) {
        double ux, uy, uz, th, kappa, eb_ux, eb_uz, eb_exx;
        const char *face = NULL;
        double xf;
        if (fabs(g_x0[i] - xL) <= 1e-9) {
            face = "L";
            xf = xL;
            nL++;
        } else if (fabs(g_x0[i] - xR) <= 1e-9) {
            face = "R";
            xf = xR;
            nR++;
        } else
            continue;
        ux = node_x[i] - g_x0[i];
        uy = node_y[i] - g_y0[i];
        uz = node_z[i] - g_z0[i];
        th = FZ * xf * (2.0 * L_BEAM - xf) / (2.0 * EI);
        kappa = FZ * (L_BEAM - xf) / EI;
        eb_ux = -g_z0[i] * th;
        eb_uz = FZ * xf * xf * (3.0 * L_BEAM - xf) / (6.0 * EI);
        eb_exx = -g_z0[i] * kappa;
        if (face[0] == 'L') {
            sum_abs_ux_L += fabs(ux);
            sum_abs_uz_L += fabs(uz);
            sum_abs_ux_eb_L += fabs(eb_ux);
            sum_abs_exx_eb_L += fabs(eb_exx);
        } else {
            sum_abs_ux_R += fabs(ux);
            sum_abs_uz_R += fabs(uz);
            sum_abs_ux_eb_R += fabs(eb_ux);
            sum_abs_exx_eb_R += fabs(eb_exx);
        }
        if (fp)
            fprintf(fp, "%s,%d,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e\n",
                    face, i, g_x0[i], g_y0[i], g_z0[i], ux, uz, uy, eb_ux, eb_uz, eb_exx);
        (void)uy;
    }
    if (fp) fclose(fp);

    snprintf(path, sizeof(path), "%s/report/pure_fem_LR_pairs.csv", g_out);
    fp2 = fopen(path, "w");
    if (fp2)
        fprintf(fp2,
                "y0,z0,nidL,nidR,uxL,uxR,uzL,uzR,"
                "duxdxL,duxdxR,exxL,exxR,exzL,exzR,"
                "eb_uxL,eb_uxR,eb_exxL,eb_exxR,"
                "ratio_abs_ux,ratio_abs_duxdx\n");

    for (i = 0; i < node_num; ++i) {
        int nidR = -1, nid_inL = -1, nid_inR = -1, nid_zL = -1, nid_zR = -1;
        double uxL, uxR, uzL, uzR, duxdxL = 0, duxdxR = 0;
        double duxdzL = 0, duxdzR = 0, duzdxL = 0, duzdxR = 0;
        double exxL, exxR, exzL, exzR;
        double thL, thR, kappaL, kappaR, eb_uxL, eb_uxR, eb_exxL, eb_exxR;
        double dx, dz, best_dxL = 1e99, best_dxR = 1e99, best_dzL = 1e99, best_dzR = 1e99;
        if (fabs(g_x0[i] - xL) > 1e-9) continue;
        for (j = 0; j < node_num; ++j) {
            if (fabs(g_y0[j] - g_y0[i]) > 1e-9) continue;
            if (fabs(g_z0[j] - g_z0[i]) > 1e-9) continue;
            if (fabs(g_x0[j] - xR) <= 1e-9) nidR = j;
            if (g_x0[j] < xL - 1e-12) {
                dx = xL - g_x0[j];
                if (dx < best_dxL) {
                    best_dxL = dx;
                    nid_inL = j;
                }
            }
            if (g_x0[j] > xR + 1e-12) {
                dx = g_x0[j] - xR;
                if (dx < best_dxR) {
                    best_dxR = dx;
                    nid_inR = j;
                }
            }
        }
        for (j = 0; j < node_num; ++j) {
            if (fabs(g_x0[j] - xL) > 1e-9) continue;
            if (fabs(g_y0[j] - g_y0[i]) > 1e-9) continue;
            if (fabs(g_z0[j] - g_z0[i]) <= 1e-12) continue;
            dz = fabs(g_z0[j] - g_z0[i]);
            if (dz < best_dzL) {
                best_dzL = dz;
                nid_zL = j;
            }
        }
        for (j = 0; j < node_num; ++j) {
            if (nidR < 0) break;
            if (fabs(g_x0[j] - xR) > 1e-9) continue;
            if (fabs(g_y0[j] - g_y0[i]) > 1e-9) continue;
            if (fabs(g_z0[j] - g_z0[i]) <= 1e-12) continue;
            dz = fabs(g_z0[j] - g_z0[i]);
            if (dz < best_dzR) {
                best_dzR = dz;
                nid_zR = j;
            }
        }
        if (nidR < 0) continue;
        n_pair++;
        uxL = node_x[i] - g_x0[i];
        uzL = node_z[i] - g_z0[i];
        uxR = node_x[nidR] - g_x0[nidR];
        uzR = node_z[nidR] - g_z0[nidR];
        if (nid_inL >= 0 && best_dxL > 1e-12) {
            duxdxL = (uxL - (node_x[nid_inL] - g_x0[nid_inL])) / best_dxL;
            duzdxL = (uzL - (node_z[nid_inL] - g_z0[nid_inL])) / best_dxL;
            n_grad++;
        }
        if (nid_inR >= 0 && best_dxR > 1e-12) {
            duxdxR = ((node_x[nid_inR] - g_x0[nid_inR]) - uxR) / best_dxR;
            duzdxR = ((node_z[nid_inR] - g_z0[nid_inR]) - uzR) / best_dxR;
        }
        if (nid_zL >= 0 && best_dzL > 1e-12)
            duxdzL = ((node_x[nid_zL] - g_x0[nid_zL]) - uxL) /
                     (g_z0[nid_zL] - g_z0[i]);
        if (nid_zR >= 0 && best_dzR > 1e-12)
            duxdzR = ((node_x[nid_zR] - g_x0[nid_zR]) - uxR) /
                     (g_z0[nid_zR] - g_z0[nidR]);
        exxL = duxdxL;
        exxR = duxdxR;
        exzL = 0.5 * (duxdzL + duzdxL);
        exzR = 0.5 * (duxdzR + duzdxR);
        thL = FZ * xL * (2.0 * L_BEAM - xL) / (2.0 * EI);
        thR = FZ * xR * (2.0 * L_BEAM - xR) / (2.0 * EI);
        kappaL = FZ * (L_BEAM - xL) / EI;
        kappaR = FZ * (L_BEAM - xR) / EI;
        eb_uxL = -g_z0[i] * thL;
        eb_uxR = -g_z0[nidR] * thR;
        eb_exxL = -g_z0[i] * kappaL;
        eb_exxR = -g_z0[nidR] * kappaR;
        sum_abs_duxdx_L += fabs(duxdxL);
        sum_abs_duxdx_R += fabs(duxdxR);
        sum_abs_exx_L += fabs(exxL);
        sum_abs_exx_R += fabs(exxR);
        sum_abs_exz_L += fabs(exzL);
        sum_abs_exz_R += fabs(exzR);
        if (fp2)
            fprintf(fp2,
                    "%.16e,%.16e,%d,%d,%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e\n",
                    g_y0[i], g_z0[i], i, nidR, uxL, uxR, uzL, uzR,
                    duxdxL, duxdxR, exxL, exxR, exzL, exzR,
                    eb_uxL, eb_uxR, eb_exxL, eb_exxR,
                    fabs(uxR) / (fabs(uxL) + 1e-30),
                    fabs(duxdxR) / (fabs(duxdxL) + 1e-30));
    }
    if (fp2) fclose(fp2);

    /* local tet corner orientation near L/R planes (post fem_t10_setup) */
    for (e = 0; e < g_ntet10; ++e) {
        int nid[10];
        double cx = 0, cy = 0, cz = 0;
        double ax, ay, az, bx, by, bz, cxv, cyv, czv, vol6;
        if (fem_t10_tet_nodes(e, nid) != 0) continue;
        for (a = 0; a < 4; ++a) {
            cx += 0.25 * g_x0[nid[a]];
            cy += 0.25 * g_y0[nid[a]];
            cz += 0.25 * g_z0[nid[a]];
        }
        ax = g_x0[nid[1]] - g_x0[nid[0]];
        ay = g_y0[nid[1]] - g_y0[nid[0]];
        az = g_z0[nid[1]] - g_z0[nid[0]];
        bx = g_x0[nid[2]] - g_x0[nid[0]];
        by = g_y0[nid[2]] - g_y0[nid[0]];
        bz = g_z0[nid[2]] - g_z0[nid[0]];
        cxv = g_x0[nid[3]] - g_x0[nid[0]];
        cyv = g_y0[nid[3]] - g_y0[nid[0]];
        czv = g_z0[nid[3]] - g_z0[nid[0]];
        vol6 = ax * (by * czv - bz * cyv)
             - ay * (bx * czv - bz * cxv)
             + az * (bx * cyv - by * cxv);
        if (fabs(cx - xL) <= 0.5 * (L_BEAM / (double)NX) + 1e-9) {
            n_tet_L++;
            if (vol6 <= 0.0) n_neg_L++;
        }
        if (fabs(cx - xR) <= 0.5 * (L_BEAM / (double)NX) + 1e-9) {
            n_tet_R++;
            if (vol6 <= 0.0) n_neg_R++;
        }
        (void)cy; (void)cz;
    }
    fem_t10_orient_stats(&nflip, &nneg);

    {
        double r_ux = sum_abs_ux_R / (sum_abs_ux_L + 1e-30);
        double r_uz = sum_abs_uz_R / (sum_abs_uz_L + 1e-30);
        double r_grad = sum_abs_duxdx_R / (sum_abs_duxdx_L + 1e-30);
        double r_exx = sum_abs_exx_R / (sum_abs_exx_L + 1e-30);
        double r_eb_ux = sum_abs_ux_eb_R / (sum_abs_ux_eb_L + 1e-30);
        double frac_ux_L = sum_abs_ux_L / (sum_abs_ux_eb_L + 1e-30);
        double frac_ux_R = sum_abs_ux_R / (sum_abs_ux_eb_R + 1e-30);
        double frac_exx_L = sum_abs_exx_L / (sum_abs_exx_eb_L + 1e-30);
        double frac_exx_R = sum_abs_exx_R / (sum_abs_exx_eb_R + 1e-30);
        if (mirror_err > 1e-6)
            verdict = "plane_selection_not_mirror_symmetric";
        else if (n_neg_L > 0 || n_neg_R > 0 || nneg > 0)
            verdict = "tet_orientation_issue_near_LR";
        else if (r_grad > 10.0 && frac_ux_L < 0.3 && frac_ux_R > 0.3)
            verdict = "Pure_FEM_already_L_duxdx_suppressed";
        else if (r_grad < 3.0 && r_ux < 3.0 &&
                 frac_ux_L > 0.3 && frac_ux_R > 0.3)
            verdict = "Pure_FEM_LR_symmetric_asymmetry_from_V2";
        else if (r_grad < 3.0 && r_ux < 3.0)
            verdict = "Pure_FEM_LR_comparable_check_EB_fractions";
        else
            verdict = "Pure_FEM_needs_manual_review";

        snprintf(path, sizeof(path), "%s/report/pure_fem_LR_symmetry.txt", g_out);
        fp3 = fopen(path, "w");
        printf("[DIAG_FEM] planes xL=%.6g xR=%.6g mirror_err=%.3e nL=%d nR=%d n_pair=%d\n",
               xL, xR, mirror_err, nL, nR, n_pair);
        printf("[DIAG_FEM] sum|ux| L=%.3e R=%.3e (R/L=%.2f) |uz| R/L=%.2f\n",
               sum_abs_ux_L, sum_abs_ux_R, r_ux, r_uz);
        printf("[DIAG_FEM] sum|dux/dx| L=%.3e R=%.3e (R/L=%.2f)\n",
               sum_abs_duxdx_L, sum_abs_duxdx_R, r_grad);
        printf("[DIAG_FEM] ux/EB L=%.3f R=%.3f  exx/EB L=%.3f R=%.3f\n",
               frac_ux_L, frac_ux_R, frac_exx_L, frac_exx_R);
        printf("[DIAG_FEM] tet near L/R n=%d/%d neg=%d/%d global_nflip=%d nneg=%d\n",
               n_tet_L, n_tet_R, n_neg_L, n_neg_R, nflip, nneg);
        printf("[DIAG_FEM] verdict=%s\n", verdict);
        if (fp3) {
            fprintf(fp3, "mesh=solid_T10_%dx%dx%d\n", NX, NY, NZ);
            fprintf(fp3, "virtual_gap=[%.16e,%.16e]\n", CANT_GAP_XMIN, CANT_GAP_XMAX);
            fprintf(fp3, "plane_xL=%.16e plane_xR=%.16e\n", xL, xR);
            fprintf(fp3, "mirror_err=%.16e\n", mirror_err);
            fprintf(fp3, "n_face_L=%d n_face_R=%d n_pair=%d n_grad_rows=%d\n",
                    nL, nR, n_pair, n_grad);
            fprintf(fp3, "sum_abs_ux_L=%.16e sum_abs_ux_R=%.16e\n",
                    sum_abs_ux_L, sum_abs_ux_R);
            fprintf(fp3, "sum_abs_uz_L=%.16e sum_abs_uz_R=%.16e\n",
                    sum_abs_uz_L, sum_abs_uz_R);
            fprintf(fp3, "sum_abs_duxdx_L=%.16e sum_abs_duxdx_R=%.16e\n",
                    sum_abs_duxdx_L, sum_abs_duxdx_R);
            fprintf(fp3, "sum_abs_exx_L=%.16e sum_abs_exx_R=%.16e\n",
                    sum_abs_exx_L, sum_abs_exx_R);
            fprintf(fp3, "sum_abs_exz_L=%.16e sum_abs_exz_R=%.16e\n",
                    sum_abs_exz_L, sum_abs_exz_R);
            fprintf(fp3, "sum_abs_ux_eb_L=%.16e sum_abs_ux_eb_R=%.16e\n",
                    sum_abs_ux_eb_L, sum_abs_ux_eb_R);
            fprintf(fp3, "sum_abs_exx_eb_L=%.16e sum_abs_exx_eb_R=%.16e\n",
                    sum_abs_exx_eb_L, sum_abs_exx_eb_R);
            fprintf(fp3, "ratio_ux_R_over_L=%.16e\n", r_ux);
            fprintf(fp3, "ratio_uz_R_over_L=%.16e\n", r_uz);
            fprintf(fp3, "ratio_duxdx_R_over_L=%.16e\n", r_grad);
            fprintf(fp3, "ratio_exx_R_over_L=%.16e\n", r_exx);
            fprintf(fp3, "ratio_ux_eb_R_over_L=%.16e\n", r_eb_ux);
            fprintf(fp3, "frac_ux_over_eb_L=%.16e\n", frac_ux_L);
            fprintf(fp3, "frac_ux_over_eb_R=%.16e\n", frac_ux_R);
            fprintf(fp3, "frac_exx_over_eb_L=%.16e\n", frac_exx_L);
            fprintf(fp3, "frac_exx_over_eb_R=%.16e\n", frac_exx_R);
            fprintf(fp3, "n_tet_near_L=%d n_tet_near_R=%d\n", n_tet_L, n_tet_R);
            fprintf(fp3, "n_neg_vol_L=%d n_neg_vol_R=%d\n", n_neg_L, n_neg_R);
            fprintf(fp3, "global_nflip=%d global_nneg_detJ=%d\n", nflip, nneg);
            fprintf(fp3, "verdict=%s\n", verdict);
            fprintf(fp3,
                    "note=if Pure FEM L/R comparable then V2 ~107x dux/dx asymmetry is coupling-path; if Pure FEM already L-suppressed then root is solid T10 field itself\n");
            fclose(fp3);
        }
    }
}

/* Lookup Pure FEM ux/uz by face+y+z from prior diag_fem CSV. */
static int lookup_pure_fem_uyz(char face, double y0, double z0,
                               double *ux, double *uz)
{
    char path[512];
    FILE *fp;
    char line[512], fch;
    double x0, y, z, uxp, uzp, uyp, eb1, eb2, eb3;
    int nid, n = 0;
    snprintf(path, sizeof(path), "%s/report/pure_fem_LR_nodes.csv", OUT_DIR_DIAG);
    fp = fopen(path, "r");
    if (!fp) return 0;
    if (!fgets(line, sizeof(line), fp)) { fclose(fp); return 0; }
    while (fgets(line, sizeof(line), fp)) {
        if (sscanf(line, "%c,%d,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf",
                   &fch, &nid, &x0, &y, &z, &uxp, &uzp, &uyp,
                   &eb1, &eb2, &eb3) < 7)
            continue;
        if (fch != face) continue;
        if (fabs(y - y0) > 1e-9 || fabs(z - z0) > 1e-9) continue;
        *ux = uxp;
        *uz = uzp;
        n = 1;
        break;
    }
    fclose(fp);
    (void)nid; (void)x0; (void)uyp; (void)eb1; (void)eb2; (void)eb3;
    return n;
}

/*
 * V2 -> L-side FEM reaction: Pure vs V2 ux, mapping Fx/Fz (signed + abs),
 * proxy force, fixed flag, internal/residual after assemble.
 */
static void dump_v2_lside_reaction(void)
{
    char path[512];
    FILE *fp, *fp2, *fp3;
    int i, s, a;
    double *fmap_x, *fmap_y, *fmap_z;
    double *fint_x, *fint_z, *fres_x, *fres_z;
    double *wsum, *pfx, *pfz;
    double sum_Fx_L = 0, sum_Fx_R = 0, sum_abs_Fx_L = 0, sum_abs_Fx_R = 0;
    double sum_Fz_L = 0, sum_Fz_R = 0, sum_abs_Fz_L = 0, sum_abs_Fz_R = 0;
    double sum_px_L = 0, sum_px_R = 0, sum_abs_px_L = 0, sum_abs_px_R = 0;
    double sum_pz_L = 0, sum_pz_R = 0, sum_abs_pz_L = 0, sum_abs_pz_R = 0;
    double sum_abs_dux_L = 0, sum_abs_dux_R = 0;
    double sum_abs_ux_v2_L = 0, sum_abs_ux_v2_R = 0;
    double sum_abs_ux_p_L = 0, sum_abs_ux_p_R = 0;
    int nL = 0, nR = 0, n_pure_hit = 0, n_fixed_face = 0;
    int n_proxy_L = 0, n_proxy_R = 0;
    const char *verdict;

    mark_corners();

    fmap_x = (double *)calloc((size_t)node_num, sizeof(double));
    fmap_y = (double *)calloc((size_t)node_num, sizeof(double));
    fmap_z = (double *)calloc((size_t)node_num, sizeof(double));
    fint_x = (double *)calloc((size_t)node_num, sizeof(double));
    fint_z = (double *)calloc((size_t)node_num, sizeof(double));
    fres_x = (double *)calloc((size_t)node_num, sizeof(double));
    fres_z = (double *)calloc((size_t)node_num, sizeof(double));
    wsum = (double *)calloc((size_t)node_num, sizeof(double));
    pfx = (double *)calloc((size_t)node_num, sizeof(double));
    pfz = (double *)calloc((size_t)node_num, sizeof(double));
    if (!fmap_x || !fmap_y || !fmap_z || !fint_x || !fint_z ||
        !fres_x || !fres_z || !wsum || !pfx || !pfz) {
        free(fmap_x); free(fmap_y); free(fmap_z);
        free(fint_x); free(fint_z); free(fres_x); free(fres_z);
        free(wsum); free(pfx); free(pfz);
        return;
    }

    /* 1) DEM forces on proxies, then map to T10 nodes only */
    sphere_clear_force();
    proxy_update_t10();
    pp_apply_interaction_law();

    for (s = 0; s < sphere_num; ++s) {
        int t, nid[10], side;
        double L[4], N[10];
        if (sphere_motion_mode[s] != MOTION_PROXY) continue;
        side = proxy_side(s);
        if (side < 0) {
            n_proxy_L++;
            sum_px_L += sphere_fx[s];
            sum_pz_L += sphere_fz[s];
            sum_abs_px_L += fabs(sphere_fx[s]);
            sum_abs_pz_L += fabs(sphere_fz[s]);
        } else if (side > 0) {
            n_proxy_R++;
            sum_px_R += sphere_fx[s];
            sum_pz_R += sphere_fz[s];
            sum_abs_px_R += fabs(sphere_fx[s]);
            sum_abs_pz_R += fabs(sphere_fz[s]);
        }
        t = sphere_hostTet[s];
        if (t < 0 || fem_t10_tet_nodes(t, nid) != 0) continue;
        L[0] = sphere_N1[s]; L[1] = sphere_N2[s];
        L[2] = sphere_N3[s]; L[3] = sphere_N4[s];
        fem_t10_shape_N(L, N);
        for (a = 0; a < 10; ++a) {
            int p = nid[a];
            if (p < 0 || p >= node_num) continue;
            wsum[p] += N[a];
            pfx[p] += N[a] * sphere_fx[s];
            pfz[p] += N[a] * sphere_fz[s];
        }
    }

    clear_f();
    force_mapping_proxy_to_t10();
    for (i = 0; i < node_num; ++i) {
        fmap_x[i] = node_fx[i];
        fmap_y[i] = node_fy[i];
        fmap_z[i] = node_fz[i];
    }

    /* 2) internal forces only (no map, no tip) */
    clear_f();
    fem_t10_assemble_internal();
    for (i = 0; i < node_num; ++i) {
        fint_x[i] = node_fx[i];
        fint_z[i] = node_fz[i];
    }

    /* 3) residual = map + tip + internal (QS check on faces) */
    clear_f();
    force_mapping_proxy_to_t10();
    tip_load(FZ);
    fem_t10_assemble_internal();
    for (i = 0; i < node_num; ++i) {
        fres_x[i] = node_fx[i];
        fres_z[i] = node_fz[i];
    }

    snprintf(path, sizeof(path), "%s/report/v2_lside_reaction_nodes.csv", g_out);
    fp = fopen(path, "w");
    if (fp)
        fprintf(fp,
                "face,node,x0,y0,z0,is_corner,is_fixed,"
                "ux_pure,ux_v2,dux,uz_pure,uz_v2,duz,"
                "Fmap_x,Fmap_y,Fmap_z,abs_Fmap_x,abs_Fmap_z,"
                "Proxy_fx_attrib,Proxy_fz_attrib,abs_Proxy_fx,abs_Proxy_fz,"
                "Fint_x,Fint_z,abs_Fint_x,abs_Fint_z,"
                "Fres_x,Fres_z,abs_Fres_x,abs_Fres_z,w_sum\n");

    for (i = 0; i < node_num; ++i) {
        char face_ch;
        const char *face;
        int cor, fixed;
        double ux_p = 0, uz_p = 0, ux_v, uz_v, dux, duz;
        int hit;
        if (fabs(g_x0[i] - CANT_GAP_XMIN) <= 1e-9) {
            face = "L"; face_ch = 'L'; nL++;
        } else if (fabs(g_x0[i] - CANT_GAP_XMAX) <= 1e-9) {
            face = "R"; face_ch = 'R'; nR++;
        } else
            continue;
        cor = (g_is_corner && g_is_corner[i]) ? 1 : 0;
        fixed = fem_t10_node_is_fixed(i) ? 1 : 0;
        if (fixed) n_fixed_face++;
        hit = lookup_pure_fem_uyz(face_ch, g_y0[i], g_z0[i], &ux_p, &uz_p);
        if (hit) n_pure_hit++;
        else { ux_p = 0.0 / 0.0; uz_p = 0.0 / 0.0; } /* nan if missing */
        ux_v = node_x[i] - g_x0[i];
        uz_v = node_z[i] - g_z0[i];
        dux = ux_v - (hit ? ux_p : 0.0);
        duz = uz_v - (hit ? uz_p : 0.0);
        if (face_ch == 'L') {
            sum_Fx_L += fmap_x[i];
            sum_Fz_L += fmap_z[i];
            sum_abs_Fx_L += fabs(fmap_x[i]);
            sum_abs_Fz_L += fabs(fmap_z[i]);
            sum_abs_ux_v2_L += fabs(ux_v);
            if (hit) {
                sum_abs_ux_p_L += fabs(ux_p);
                sum_abs_dux_L += fabs(dux);
            }
        } else {
            sum_Fx_R += fmap_x[i];
            sum_Fz_R += fmap_z[i];
            sum_abs_Fx_R += fabs(fmap_x[i]);
            sum_abs_Fz_R += fabs(fmap_z[i]);
            sum_abs_ux_v2_R += fabs(ux_v);
            if (hit) {
                sum_abs_ux_p_R += fabs(ux_p);
                sum_abs_dux_R += fabs(dux);
            }
        }
        if (fp)
            fprintf(fp,
                    "%s,%d,%.16e,%.16e,%.16e,%d,%d,"
                    "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,%.16e\n",
                    face, i, g_x0[i], g_y0[i], g_z0[i], cor, fixed,
                    ux_p, ux_v, (hit ? dux : 0.0 / 0.0),
                    uz_p, uz_v, (hit ? duz : 0.0 / 0.0),
                    fmap_x[i], fmap_y[i], fmap_z[i],
                    fabs(fmap_x[i]), fabs(fmap_z[i]),
                    pfx[i], pfz[i], fabs(pfx[i]), fabs(pfz[i]),
                    fint_x[i], fint_z[i], fabs(fint_x[i]), fabs(fint_z[i]),
                    fres_x[i], fres_z[i], fabs(fres_x[i]), fabs(fres_z[i]),
                    wsum[i]);
    }
    if (fp) fclose(fp);

    /* L/R paired by (y,z) for direct ratio */
    snprintf(path, sizeof(path), "%s/report/v2_lside_reaction_pairs.csv", g_out);
    fp2 = fopen(path, "w");
    if (fp2)
        fprintf(fp2,
                "y0,z0,nidL,nidR,"
                "uxL_pure,uxR_pure,uxL_v2,uxR_v2,duxL,duxR,"
                "Fmap_xL,Fmap_xR,Fmap_zL,Fmap_zR,"
                "abs_Fmap_xL,abs_Fmap_xR,abs_Fmap_zL,abs_Fmap_zR,"
                "ratio_abs_Fmap_x,ratio_abs_ux_v2\n");
    for (i = 0; i < node_num; ++i) {
        int j, nidR = -1;
        double uxLp = 0, uzLp = 0, uxRp = 0, uzRp = 0, uxLv, uxRv;
        if (fabs(g_x0[i] - CANT_GAP_XMIN) > 1e-9) continue;
        for (j = 0; j < node_num; ++j) {
            if (fabs(g_x0[j] - CANT_GAP_XMAX) > 1e-9) continue;
            if (fabs(g_y0[j] - g_y0[i]) > 1e-9) continue;
            if (fabs(g_z0[j] - g_z0[i]) > 1e-9) continue;
            nidR = j;
            break;
        }
        if (nidR < 0) continue;
        (void)lookup_pure_fem_uyz('L', g_y0[i], g_z0[i], &uxLp, &uzLp);
        (void)lookup_pure_fem_uyz('R', g_y0[nidR], g_z0[nidR], &uxRp, &uzRp);
        uxLv = node_x[i] - g_x0[i];
        uxRv = node_x[nidR] - g_x0[nidR];
        if (fp2)
            fprintf(fp2,
                    "%.16e,%.16e,%d,%d,"
                    "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e\n",
                    g_y0[i], g_z0[i], i, nidR,
                    uxLp, uxRp, uxLv, uxRv, uxLv - uxLp, uxRv - uxRp,
                    fmap_x[i], fmap_x[nidR], fmap_z[i], fmap_z[nidR],
                    fabs(fmap_x[i]), fabs(fmap_x[nidR]),
                    fabs(fmap_z[i]), fabs(fmap_z[nidR]),
                    fabs(fmap_x[i]) / (fabs(fmap_x[nidR]) + 1e-30),
                    fabs(uxLv) / (fabs(uxRv) + 1e-30));
        (void)uzLp; (void)uzRp;
    }
    if (fp2) fclose(fp2);

    {
        double r_abs_Fx = sum_abs_Fx_L / (sum_abs_Fx_R + 1e-30);
        double r_abs_Fz = sum_abs_Fz_L / (sum_abs_Fz_R + 1e-30);
        double r_signed_Fx = fabs(sum_Fx_L) / (fabs(sum_Fx_R) + 1e-30);
        double r_proxy_abs_Fx = sum_abs_px_L / (sum_abs_px_R + 1e-30);
        double r_ux_v2 = sum_abs_ux_v2_L / (sum_abs_ux_v2_R + 1e-30);
        double cancel_L = fabs(sum_Fx_L) / (sum_abs_Fx_L + 1e-30);
        double cancel_R = fabs(sum_Fx_R) / (sum_abs_Fx_R + 1e-30);
        if (n_fixed_face > 0)
            verdict = "iface_nodes_unexpectedly_fixed";
        else if (r_abs_Fx > 5.0 && r_ux_v2 < 0.5 && sum_abs_ux_p_L > 1e-20)
            verdict = "L_map_abs_Fx_large_suppresses_ux_vs_Pure";
        else if (r_abs_Fx > 5.0 && cancel_L < 0.05)
            verdict = "L_map_abs_Fx_large_but_signed_cancels";
        else if (r_abs_Fx > 5.0)
            verdict = "L_map_abs_Fx_dominates_R_check_signed";
        else if (r_abs_Fx < 0.2 &&
                 sum_abs_Fx_R / (sum_abs_Fx_L + 1e-30) > 5.0)
            verdict = "R_map_abs_Fx_dominates_L_not_Fx_suppressor";
        else if (r_proxy_abs_Fx > 5.0 && r_abs_Fx < 2.0)
            verdict = "proxy_Fx_asym_but_map_to_face_diluted";
        else if (r_abs_Fx < 3.0 && r_ux_v2 < 0.5 &&
                 sum_abs_ux_v2_L / (sum_abs_ux_p_L + 1e-30) < 0.2)
            verdict = "ux_L_suppressed_but_map_Fx_not_L_dominant";
        else if (r_abs_Fx < 3.0 && r_abs_Fz < 3.0 &&
                 r_abs_Fx > 0.3)
            verdict = "map_FxFz_LR_comparable_look_elsewhere";
        else
            verdict = "v2_reaction_needs_manual_review";

        snprintf(path, sizeof(path), "%s/report/v2_lside_reaction.txt", g_out);
        fp3 = fopen(path, "w");
        printf("[DIAG_REACT] face nodes L=%d R=%d pure_hit=%d fixed_on_face=%d\n",
               nL, nR, n_pure_hit, n_fixed_face);
        printf("[DIAG_REACT] Fmap ΣFx L=%.3e R=%.3e  Σ|Fx| L=%.3e R=%.3e (L/R abs=%.2f)\n",
               sum_Fx_L, sum_Fx_R, sum_abs_Fx_L, sum_abs_Fx_R, r_abs_Fx);
        printf("[DIAG_REACT] Fmap ΣFz L=%.3e R=%.3e  Σ|Fz| L=%.3e R=%.3e\n",
               sum_Fz_L, sum_Fz_R, sum_abs_Fz_L, sum_abs_Fz_R);
        printf("[DIAG_REACT] Proxy Σ|fx| L=%.3e R=%.3e  Σ|fz| L=%.3e R=%.3e\n",
               sum_abs_px_L, sum_abs_px_R, sum_abs_pz_L, sum_abs_pz_R);
        printf("[DIAG_REACT] |ux|_v2 L/R=%.3f  verdict=%s\n", r_ux_v2, verdict);
        if (fp3) {
            fprintf(fp3, "path=sphere_clear->proxy_update_t10->pp_apply_interaction_law->"
                    "clear_f->force_mapping_proxy_to_t10; then assemble_internal variants\n");
            fprintf(fp3, "pure_ref=%s/report/pure_fem_LR_nodes.csv (match face+y+z)\n",
                    OUT_DIR_DIAG);
            fprintf(fp3, "n_face_L=%d n_face_R=%d n_pure_hit=%d n_fixed_face=%d\n",
                    nL, nR, n_pure_hit, n_fixed_face);
            fprintf(fp3, "n_proxy_L=%d n_proxy_R=%d\n", n_proxy_L, n_proxy_R);
            fprintf(fp3, "Fmap_sum_Fx_L=%.16e Fmap_sum_Fx_R=%.16e\n",
                    sum_Fx_L, sum_Fx_R);
            fprintf(fp3, "Fmap_sum_abs_Fx_L=%.16e Fmap_sum_abs_Fx_R=%.16e\n",
                    sum_abs_Fx_L, sum_abs_Fx_R);
            fprintf(fp3, "Fmap_sum_Fz_L=%.16e Fmap_sum_Fz_R=%.16e\n",
                    sum_Fz_L, sum_Fz_R);
            fprintf(fp3, "Fmap_sum_abs_Fz_L=%.16e Fmap_sum_abs_Fz_R=%.16e\n",
                    sum_abs_Fz_L, sum_abs_Fz_R);
            fprintf(fp3, "ratio_Fmap_abs_Fx_L_over_R=%.16e\n", r_abs_Fx);
            fprintf(fp3, "ratio_Fmap_abs_Fz_L_over_R=%.16e\n", r_abs_Fz);
            fprintf(fp3, "ratio_Fmap_signed_absFx_L_over_R=%.16e\n", r_signed_Fx);
            fprintf(fp3, "cancel_ratio_signed_over_abs_Fx_L=%.16e\n", cancel_L);
            fprintf(fp3, "cancel_ratio_signed_over_abs_Fx_R=%.16e\n", cancel_R);
            fprintf(fp3, "Proxy_sum_fx_L=%.16e Proxy_sum_fx_R=%.16e\n",
                    sum_px_L, sum_px_R);
            fprintf(fp3, "Proxy_sum_abs_fx_L=%.16e Proxy_sum_abs_fx_R=%.16e\n",
                    sum_abs_px_L, sum_abs_px_R);
            fprintf(fp3, "Proxy_sum_fz_L=%.16e Proxy_sum_fz_R=%.16e\n",
                    sum_pz_L, sum_pz_R);
            fprintf(fp3, "Proxy_sum_abs_fz_L=%.16e Proxy_sum_abs_fz_R=%.16e\n",
                    sum_abs_pz_L, sum_abs_pz_R);
            fprintf(fp3, "ratio_Proxy_abs_fx_L_over_R=%.16e\n", r_proxy_abs_Fx);
            fprintf(fp3, "sum_abs_ux_pure_L=%.16e sum_abs_ux_pure_R=%.16e\n",
                    sum_abs_ux_p_L, sum_abs_ux_p_R);
            fprintf(fp3, "sum_abs_ux_v2_L=%.16e sum_abs_ux_v2_R=%.16e\n",
                    sum_abs_ux_v2_L, sum_abs_ux_v2_R);
            fprintf(fp3, "sum_abs_dux_L=%.16e sum_abs_dux_R=%.16e\n",
                    sum_abs_dux_L, sum_abs_dux_R);
            fprintf(fp3, "ratio_abs_ux_v2_L_over_R=%.16e\n", r_ux_v2);
            fprintf(fp3, "verdict=%s\n", verdict);
            fprintf(fp3,
                    "note=Σ|F| catches opposing loads; if L Σ|Fx|>>R then L map may suppress; if R Σ|Fx|>>L then L axial loss is NOT from L-side map Fx\n");
            fclose(fp3);
        }
    }

    free(fmap_x); free(fmap_y); free(fmap_z);
    free(fint_x); free(fint_z); free(fres_x); free(fres_z);
    free(wsum); free(pfx); free(pfz);
}

static void write_vtk_spheres_file(const char *path)
{
    FILE *fp;
    int i;
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "# vtk DataFile Version 3.0\nT10V2 spheres\nASCII\n");
    fprintf(fp, "DATASET POLYDATA\nPOINTS %d double\n", sphere_num);
    for (i = 0; i < sphere_num; ++i)
        fprintf(fp, "%.8e %.8e %.8e\n", sphere_x[i], sphere_y[i], sphere_z[i]);
    fprintf(fp, "POINT_DATA %d\n", sphere_num);
    fprintf(fp, "SCALARS mode int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < sphere_num; ++i)
        fprintf(fp, "%d\n", sphere_motion_mode[i]);
    fprintf(fp, "SCALARS side int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] == MOTION_PROXY)
            fprintf(fp, "%d\n", proxy_side(i));
        else
            fprintf(fp, "0\n");
    }
    fprintf(fp, "SCALARS radius double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < sphere_num; ++i)
        fprintf(fp, "%.8e\n", sphere_radius[i]);
    fprintf(fp, "VECTORS disp double\n");
    for (i = 0; i < sphere_num; ++i) {
        double x0 = g_sx0 ? g_sx0[i] : sphere_x[i];
        double y0 = g_sy0 ? g_sy0[i] : sphere_y[i];
        double z0 = g_sz0 ? g_sz0[i] : sphere_z[i];
        fprintf(fp, "%.8e %.8e %.8e\n",
                sphere_x[i] - x0, sphere_y[i] - y0, sphere_z[i] - z0);
    }
    fprintf(fp, "VECTORS force double\n");
    for (i = 0; i < sphere_num; ++i)
        fprintf(fp, "%.8e %.8e %.8e\n",
                sphere_fx[i], sphere_fy[i], sphere_fz[i]);
    fclose(fp);
}

static void write_vtk_bonds_file(const char *path)
{
    FILE *fp;
    int i, b, n_act = 0;
    for (b = 0; b < bond_num; ++b)
        if (bond_active[b] == BOND_ACTIVE) n_act++;
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "# vtk DataFile Version 3.0\nT10V2 bonds\nASCII\n");
    fprintf(fp, "DATASET UNSTRUCTURED_GRID\nPOINTS %d double\n", sphere_num);
    for (i = 0; i < sphere_num; ++i)
        fprintf(fp, "%.8e %.8e %.8e\n", sphere_x[i], sphere_y[i], sphere_z[i]);
    fprintf(fp, "CELLS %d %d\n", n_act, n_act * 3);
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        fprintf(fp, "2 %d %d\n", bond_sphereA[b], bond_sphereB[b]);
    }
    fprintf(fp, "CELL_TYPES %d\n", n_act);
    for (b = 0; b < n_act; ++b) fprintf(fp, "3\n");
    fprintf(fp, "CELL_DATA %d\n", n_act);
    fprintf(fp, "SCALARS kind int 1\nLOOKUP_TABLE default\n");
    for (b = 0; b < bond_num; ++b) {
        int a, c, ma, mb, kind;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        ma = sphere_motion_mode[a];
        mb = sphere_motion_mode[c];
        if (ma == MOTION_PROXY && mb == MOTION_PROXY) kind = 0;
        else if ((ma == MOTION_PROXY && mb == MOTION_FREE) ||
                 (ma == MOTION_FREE && mb == MOTION_PROXY)) kind = 1;
        else kind = 2;
        fprintf(fp, "%d\n", kind);
    }
    fprintf(fp, "SCALARS pf_side int 1\nLOOKUP_TABLE default\n");
    for (b = 0; b < bond_num; ++b) {
        int a, c, ma, mb, ip, side = 0;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        ma = sphere_motion_mode[a];
        mb = sphere_motion_mode[c];
        if ((ma == MOTION_PROXY && mb == MOTION_FREE) ||
            (ma == MOTION_FREE && mb == MOTION_PROXY)) {
            ip = (ma == MOTION_PROXY) ? a : c;
            side = proxy_side(ip);
        }
        fprintf(fp, "%d\n", side);
    }
    fprintf(fp, "SCALARS fn double 1\nLOOKUP_TABLE default\n");
    for (b = 0; b < bond_num; ++b)
        if (bond_active[b] == BOND_ACTIVE)
            fprintf(fp, "%.8e\n", bond_fn[b]);
    fprintf(fp, "SCALARS fs double 1\nLOOKUP_TABLE default\n");
    for (b = 0; b < bond_num; ++b)
        if (bond_active[b] == BOND_ACTIVE)
            fprintf(fp, "%.8e\n", bond_fs[b]);
    fclose(fp);
}

static void write_vtk_fem_file(const char *path)
{
    FILE *fp;
    int i, e, n_cells;
    fp = fopen(path, "w");
    if (!fp) return;
    n_cells = g_ntet10;
    fprintf(fp, "# vtk DataFile Version 3.0\nT10V2 FEM\nASCII\n");
    fprintf(fp, "DATASET UNSTRUCTURED_GRID\nPOINTS %d double\n", node_num);
    for (i = 0; i < node_num; ++i)
        fprintf(fp, "%.8e %.8e %.8e\n", node_x[i], node_y[i], node_z[i]);
    fprintf(fp, "CELLS %d %d\n", n_cells, n_cells * 5);
    for (e = 0; e < g_ntet10; ++e)
        fprintf(fp, "4 %d %d %d %d\n",
                g_tet10[e * 10 + 0], g_tet10[e * 10 + 1],
                g_tet10[e * 10 + 2], g_tet10[e * 10 + 3]);
    fprintf(fp, "CELL_TYPES %d\n", n_cells);
    for (e = 0; e < n_cells; ++e) fprintf(fp, "10\n");
    fprintf(fp, "POINT_DATA %d\n", node_num);
    fprintf(fp, "VECTORS disp double\n");
    for (i = 0; i < node_num; ++i)
        fprintf(fp, "%.8e %.8e %.8e\n",
                node_x[i] - g_x0[i], node_y[i] - g_y0[i], node_z[i] - g_z0[i]);
    fprintf(fp, "SCALARS uz double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < node_num; ++i)
        fprintf(fp, "%.8e\n", node_z[i] - g_z0[i]);
    fprintf(fp, "SCALARS ux double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < node_num; ++i)
        fprintf(fp, "%.8e\n", node_x[i] - g_x0[i]);
    fclose(fp);
}

static void dump_vtk_series_frame(int step)
{
    char path[512];
    if (g_diag_ff_off) return; /* keep formal Diag VTK untouched; no series here */
    if (!(g_diag || g_diag_react)) return;
    if (g_nvtk > 0 && g_vtk_steps[g_nvtk - 1] == step) return;
    if (g_nvtk >= MAX_VTK_FRAMES) return;

    sphere_clear_force();
    if (sphere_num > 0) {
        proxy_update_t10();
        pp_apply_interaction_law();
    }

    snprintf(path, sizeof(path), "%s/vtk/series/spheres_step_%06d.vtk", g_out, step);
    write_vtk_spheres_file(path);
    snprintf(path, sizeof(path), "%s/vtk/series/bonds_step_%06d.vtk", g_out, step);
    write_vtk_bonds_file(path);
    snprintf(path, sizeof(path), "%s/vtk/series/fem_step_%06d.vtk", g_out, step);
    write_vtk_fem_file(path);

    g_vtk_steps[g_nvtk] = step;
    g_vtk_times[g_nvtk] = proto_time;
    g_nvtk++;
    if (step == 0 || step % 20000 == 0 || g_nvtk == 1)
        printf("[VTK] frame step=%d t=%.3e n=%d\n", step, proto_time, g_nvtk);
}

static void write_vtk_pvd(const char *name, const char *file_prefix)
{
    char path[512];
    FILE *fp;
    int i;
    if (g_nvtk <= 0) return;
    snprintf(path, sizeof(path), "%s/vtk/series/%s.pvd", g_out, name);
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "<?xml version=\"1.0\"?>\n");
    fprintf(fp, "<VTKFile type=\"Collection\" version=\"0.1\" "
            "byte_order=\"LittleEndian\">\n");
    fprintf(fp, "  <Collection>\n");
    for (i = 0; i < g_nvtk; ++i)
        fprintf(fp, "    <DataSet timestep=\"%.16e\" group=\"\" part=\"0\" "
                "file=\"%s_step_%06d.vtk\"/>\n",
                g_vtk_times[i], file_prefix, g_vtk_steps[i]);
    fprintf(fp, "  </Collection>\n</VTKFile>\n");
    fclose(fp);
    printf("[VTK] wrote %s frames=%d\n", path, g_nvtk);
}

static void dump_vtk_diag(void)
{
    char path[512];
    /* final single-frame copies */
    snprintf(path, sizeof(path), "%s/vtk/spheres.vtk", g_out);
    write_vtk_spheres_file(path);
    snprintf(path, sizeof(path), "%s/vtk/bonds.vtk", g_out);
    write_vtk_bonds_file(path);
    snprintf(path, sizeof(path), "%s/vtk/fem_mesh.vtk", g_out);
    write_vtk_fem_file(path);
    printf("[DIAG] wrote final vtk + series pvd (frames=%d)\n", g_nvtk);
    write_vtk_pvd("spheres", "spheres");
    write_vtk_pvd("bonds", "bonds");
    write_vtk_pvd("fem", "fem");
}

static void dump_setup_tables(void)
{
    char path[512];
    FILE *fp;
    int i, b;
    snprintf(path, sizeof(path), "%s/report/spheres.csv", g_out);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "id,x,y,z,mode,hostTet,N1,N2,N3,N4,Nsum\n");
        for (i = 0; i < sphere_num; ++i) {
            fprintf(fp, "%d,%.16e,%.16e,%.16e,%d,%d,%.16e,%.16e,%.16e,%.16e,%.16e\n",
                    i, sphere_x[i], sphere_y[i], sphere_z[i],
                    sphere_motion_mode[i], sphere_hostTet[i],
                    sphere_N1[i], sphere_N2[i], sphere_N3[i], sphere_N4[i],
                    sphere_N1[i] + sphere_N2[i] + sphere_N3[i] + sphere_N4[i]);
        }
        fclose(fp);
    }
    snprintf(path, sizeof(path), "%s/report/bonds.csv", g_out);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "id,a,b,ma,mb,kind,active,kn,ks\n");
        for (b = 0; b < bond_num; ++b) {
            int a = bond_sphereA[b], c = bond_sphereB[b];
            int ma = -1, mb = -1, kind = -1;
            if (a >= 0 && a < sphere_num) ma = sphere_motion_mode[a];
            if (c >= 0 && c < sphere_num) mb = sphere_motion_mode[c];
            if (ma == MOTION_PROXY && mb == MOTION_PROXY) kind = 0;
            else if ((ma == MOTION_PROXY && mb == MOTION_FREE) ||
                     (ma == MOTION_FREE && mb == MOTION_PROXY)) kind = 1;
            else if (ma == MOTION_FREE && mb == MOTION_FREE) kind = 2;
            fprintf(fp, "%d,%d,%d,%d,%d,%d,%d,%.16e,%.16e\n",
                    b, a, c, ma, mb, kind, bond_active[b], bond_kn[b], bond_ks[b]);
        }
        fclose(fp);
    }
}

static void dump_setup_topo(void)
{
    char path[512];
    FILE *fp;
    int n_pp, n_pf, n_ff, n_ok, n_bad, n_nsum, i;
    int n_left = 0, n_right = 0, nL_c = 0, nL_m = 0, nR_c = 0, nR_m = 0;
    double fn_pf, fn_ff, fs_sum, max_fn, max_fs;
    double xmin_p = 1e99, xmax_p = -1e99, xmin_f = 1e99, xmax_f = -1e99;
    snprintf(path, sizeof(path), "%s/report/setup_topo.txt", g_out);
    fp = fopen(path, "w");
    bond_census(&n_pp, &n_pf, &n_ff, &fn_pf, &fn_ff, &fs_sum, &max_fn, &max_fs);
    host_census(&n_ok, &n_bad, &n_nsum);
    for (i = 0; i < node_num; ++i) {
        int cor = (g_is_corner && g_is_corner[i]) ? 1 : 0;
        if (fabs(g_x0[i] - CANT_GAP_XMIN) <= 1e-9) {
            n_left++;
            if (cor) nL_c++; else nL_m++;
        }
        if (fabs(g_x0[i] - CANT_GAP_XMAX) <= 1e-9) {
            n_right++;
            if (cor) nR_c++; else nR_m++;
        }
    }
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] == MOTION_PROXY) {
            if (sphere_x[i] < xmin_p) xmin_p = sphere_x[i];
            if (sphere_x[i] > xmax_p) xmax_p = sphere_x[i];
        } else if (sphere_motion_mode[i] == MOTION_FREE) {
            if (sphere_x[i] < xmin_f) xmin_f = sphere_x[i];
            if (sphere_x[i] > xmax_f) xmax_f = sphere_x[i];
        }
    }
    printf("[DIAG] n_proxy=%d n_free=%d n_orph=%d host_ok=%d host_bad=%d Nsum_bad=%d\n",
           g_n_proxy, g_n_free, g_n_orph, n_ok, n_bad, n_nsum);
    printf("[DIAG] n_bond=%d PP=%d PF=%d FF=%d n_faceL=%d(c=%d m=%d) n_faceR=%d(c=%d m=%d)\n",
           bond_num, n_pp, n_pf, n_ff, n_left, nL_c, nL_m, n_right, nR_c, nR_m);
    printf("[DIAG] x_proxy=[%.6g,%.6g] x_free=[%.6g,%.6g]\n",
           xmin_p, xmax_p, xmin_f, xmax_f);
    if (!fp) return;
    fprintf(fp, "n_proxy=%d\n", g_n_proxy);
    fprintf(fp, "n_free=%d\n", g_n_free);
    fprintf(fp, "n_orph=%d\n", g_n_orph);
    fprintf(fp, "host_ok=%d\n", n_ok);
    fprintf(fp, "host_bad=%d\n", n_bad);
    fprintf(fp, "Nsum_ne1=%d\n", n_nsum);
    fprintf(fp, "n_bond=%d\n", bond_num);
    fprintf(fp, "n_PP=%d\n", n_pp);
    fprintf(fp, "n_PF=%d\n", n_pf);
    fprintf(fp, "n_FF=%d\n", n_ff);
    fprintf(fp, "n_faceL=%d corner=%d mid=%d\n", n_left, nL_c, nL_m);
    fprintf(fp, "n_faceR=%d corner=%d mid=%d\n", n_right, nR_c, nR_m);
    fprintf(fp, "gap=[%.16e,%.16e]\n", CANT_GAP_XMIN, CANT_GAP_XMAX);
    fprintf(fp, "x_proxy=[%.16e,%.16e]\n", xmin_p, xmax_p);
    fprintf(fp, "x_free=[%.16e,%.16e]\n", xmin_f, xmax_f);
    fclose(fp);
}

static void fill_diag_snap(int step, double Fnow, double ke_se, DiagSnap *s)
{
    int i, n_nsum;
    double Fface;
    bond_census(&s->n_pp, &s->n_pf, &s->n_ff,
                &s->fn_pf, &s->fn_ff, &s->fs_sum, &s->max_fn, &s->max_fs);
    host_census(&s->n_ok, &s->n_bad, &n_nsum);
    s->step = step;
    s->t = proto_time;
    s->tip = tip_uz();
    s->uzL = face_uz(CANT_GAP_XMIN);
    s->uzR = face_uz(CANT_GAP_XMAX);
    s->duz = s->uzR - s->uzL;
    s->kese = ke_se;
    s->Fnow = Fnow;
    sphere_clear_force();
    proxy_update_t10();
    pp_apply_interaction_law();
    s->pfz = 0.0;
    for (i = 0; i < sphere_num; ++i)
        if (sphere_motion_mode[i] == MOTION_PROXY) s->pfz += sphere_fz[i];
    clear_f();
    force_mapping_proxy_to_t10();
    s->mapL = sum_fz_face(CANT_GAP_XMIN);
    s->mapR = sum_fz_face(CANT_GAP_XMAX);
    s->mapLc = sum_fz_face_kind(CANT_GAP_XMIN, 1);
    s->mapLm = sum_fz_face_kind(CANT_GAP_XMIN, 0);
    s->mapRc = sum_fz_face_kind(CANT_GAP_XMAX, 1);
    s->mapRm = sum_fz_face_kind(CANT_GAP_XMAX, 0);
    s->Fmap = 0.0;
    for (i = 0; i < node_num; ++i) s->Fmap += node_fz[i];
    Fface = s->mapL + s->mapR;
    s->Foff = s->Fmap - Fface;
    clear_f();
    fem_t10_assemble_internal();
    s->Rfix = sum_fz_fixed();
}

static void dump_diag_row(int step, double Fnow, double ke_se)
{
    DiagSnap s;
    int after_ramp;
    if (!g_diag) return;
    fill_diag_snap(step, Fnow, ke_se, &s);
    after_ramp = (proto_time >= T_RAMP);
    if (after_ramp && !g_have_ramp) {
        g_snap_ramp = s;
        g_have_ramp = 1;
        g_tip_ramp = s.tip;
    }
    g_snap_end = s;
    g_have_end = 1;
    if (!g_diag_hist) return;
    fprintf(g_diag_hist,
            "%d,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
            "%.16e,%.16e,%.16e,%.16e,"
            "%d,%d,%d,%.16e,%.16e,%.16e,%.16e,%.16e,%d,%d,%.16e,%.16e\n",
            s.step, s.t, s.tip, s.uzL, s.uzR, s.duz,
            s.mapL, s.mapR, s.Fmap, s.Foff, s.Rfix, s.pfz,
            s.mapLc, s.mapLm, s.mapRc, s.mapRm,
            s.n_pp, s.n_pf, s.n_ff, s.fn_pf, s.fn_ff, s.fs_sum, s.max_fn, s.max_fs,
            s.n_ok, s.n_bad, s.kese, s.Fnow);
    fflush(g_diag_hist);
}

static void write_diagnose(double tip, double resid, double kese, int qs)
{
    char path[512];
    FILE *fp;
    const double tip_fem = -6.3677670194689983e-03;
    const char *branch;
    int topo_break, map_break, face_break, still_growing;
    snprintf(path, sizeof(path), "%s/report/diagnose.txt", g_out);
    fp = fopen(path, "w");
    topo_break = (g_n_orph > 0 || g_snap_end.n_bad > 0 ||
                  g_snap_end.n_pf <= 0 || g_snap_end.n_ff <= 0);
    map_break = (fabs(g_snap_end.Fmap) < 1e-3);
    face_break = (fabs(g_snap_end.mapL) < 1e-4 && fabs(g_snap_end.mapR) < 1e-4);
    still_growing = (g_have_ramp && fabs(tip) > 1.2 * (fabs(g_tip_ramp) + 1e-16));
    if (topo_break || map_break || face_break) branch = "B";
    else if (!qs) branch = "A";
    else branch = "C";
    printf("[DIAG] branch=%s qs=%s topo_break=%d map_break=%d face_break=%d grow=%d\n",
           branch, qs ? "YES" : "NO", topo_break, map_break, face_break, still_growing);
    printf("[DIAG] n_PF=%d n_FF=%d host_bad=%d Fmap=%.3e mapL=%.3e mapR=%.3e Rfix=%.3e\n",
           g_snap_end.n_pf, g_snap_end.n_ff, g_snap_end.n_bad,
           g_snap_end.Fmap, g_snap_end.mapL, g_snap_end.mapR, g_snap_end.Rfix);
    if (!fp) return;
    fprintf(fp, "phase=F1_T10_V2_Diag\n");
    fprintf(fp, "T4_path=UNTOUCHED\n");
    fprintf(fp, "kn_ks=UNCHANGED\n");
    fprintf(fp, "branch=%s\n", branch);
    fprintf(fp, "qs=%s resid=%.16e kese=%.16e\n", qs ? "YES" : "NO", resid, kese);
    fprintf(fp, "tip_V2=%.16e tip_FEM_frozen=%.16e tip_ramp=%.16e\n",
            tip, tip_fem, g_tip_ramp);
    fprintf(fp, "n_proxy=%d n_free=%d n_orph=%d\n", g_n_proxy, g_n_free, g_n_orph);
    fprintf(fp, "n_PP=%d n_PF=%d n_FF=%d host_ok=%d host_bad=%d\n",
            g_snap_end.n_pp, g_snap_end.n_pf, g_snap_end.n_ff,
            g_snap_end.n_ok, g_snap_end.n_bad);
    fprintf(fp, "Fmap=%.16e Foff=%.16e pfz=%.16e\n",
            g_snap_end.Fmap, g_snap_end.Foff, g_snap_end.pfz);
    fprintf(fp, "mapL=%.16e mapR=%.16e mapL_corner=%.16e mapL_mid=%.16e mapR_corner=%.16e mapR_mid=%.16e\n",
            g_snap_end.mapL, g_snap_end.mapR,
            g_snap_end.mapLc, g_snap_end.mapLm, g_snap_end.mapRc, g_snap_end.mapRm);
    fprintf(fp, "uzL=%.16e uzR=%.16e duz=%.16e\n",
            g_snap_end.uzL, g_snap_end.uzR, g_snap_end.duz);
    fprintf(fp, "fn_pf=%.16e fn_ff=%.16e fs_sum=%.16e max_fn=%.16e max_fs=%.16e\n",
            g_snap_end.fn_pf, g_snap_end.fn_ff, g_snap_end.fs_sum,
            g_snap_end.max_fn, g_snap_end.max_fs);
    fprintf(fp, "Rfix_int=%.16e Fnow=%.16e\n", g_snap_end.Rfix, g_snap_end.Fnow);
    fprintf(fp, "topo_break=%d map_break=%d face_break=%d still_growing=%d\n",
            topo_break, map_break, face_break, still_growing);
    if (branch[0] == 'A')
        fprintf(fp, "note=chain counts look connected; QS not reached; extend/adjust solve time\n");
    else if (branch[0] == 'B') {
        if (g_snap_end.n_pf <= 0) fprintf(fp, "break=PF_bond_missing\n");
        if (g_snap_end.n_ff <= 0) fprintf(fp, "break=FF_bond_missing\n");
        if (g_snap_end.n_bad > 0) fprintf(fp, "break=hostTet_invalid\n");
        if (g_n_orph > 0) fprintf(fp, "break=orphan_spheres\n");
        if (map_break) fprintf(fp, "break=mapped_Fz_near_zero\n");
        if (face_break) fprintf(fp, "break=gap_face_mapped_Fz_near_zero\n");
    } else
        fprintf(fp, "note=T10 N1-N10 mapping; mid nodes should receive force\n");
    fprintf(fp, "mapL_mid=%.16e mapR_mid=%.16e\n",
            g_snap_end.mapLm, g_snap_end.mapRm);
    fprintf(fp, "explain_mid_zero=%s\n",
            (fabs(g_snap_end.mapLm) < 1e-30 && fabs(g_snap_end.mapRm) < 1e-30)
            ? "still_T4_four_vertex_or_no_mid_weight"
            : "T10_quadratic_mids_participate");
    fclose(fp);
}

static double w_exact(double x)
{
    double I = W_BEAM * H_BEAM * H_BEAM * H_BEAM / 12.0;
    double EI = E_MAT * I;
    return FZ * x * x * (3.0 * L_BEAM - x) / (6.0 * EI);
}

static double compute_dt(void)
{
    double c = sqrt(E_MAT / RHO_MAT);
    double dx = L_BEAM / (double)NX;
    double dy = W_BEAM / (double)NY;
    double dz = H_BEAM / (double)NZ;
    double h = dx;
    if (dy < h) h = dy;
    if (dz < h) h = dz;
    return CFL * (0.5 * h) / c;
}

static int cmp_dbl(const void *a, const void *b)
{
    double da = *(const double *)a, db = *(const double *)b;
    if (da < db) return -1;
    if (da > db) return 1;
    return 0;
}

static void sample_centerline(Cline *cl)
{
    int i, j, n = 0;
    double *tmp;
    int *cnt;
    cl->n = 0;
    tmp = (double *)malloc(sizeof(double) * (size_t)node_num);
    if (!tmp) return;
    for (i = 0; i < node_num; ++i) tmp[i] = g_x0[i];
    qsort(tmp, (size_t)node_num, sizeof(double), cmp_dbl);
    for (i = 0; i < node_num; ++i) {
        if (n == 0 || fabs(tmp[i] - cl->xs[n - 1]) > 1e-9) {
            if (n >= MAX_CLINE) break;
            cl->xs[n++] = tmp[i];
        }
    }
    free(tmp);
    for (j = 0; j < n; ++j) cl->ws[j] = 0.0;
    cnt = (int *)calloc((size_t)n, sizeof(int));
    if (!cnt) return;
    for (i = 0; i < node_num; ++i) {
        for (j = 0; j < n; ++j) {
            if (fabs(g_x0[i] - cl->xs[j]) <= 1e-9) {
                cl->ws[j] += node_z[i] - g_z0[i];
                cnt[j]++;
                break;
            }
        }
    }
    cl->n = 0;
    for (j = 0; j < n; ++j) {
        if (cnt[j] <= 0) continue;
        cl->xs[cl->n] = cl->xs[j];
        cl->ws[cl->n] = cl->ws[j] / (double)cnt[j];
        cl->n++;
    }
    free(cnt);
}

static double interp_w(const Cline *cl, double x)
{
    int i;
    if (!cl || cl->n <= 0) return 0.0;
    if (x <= cl->xs[0]) return cl->ws[0];
    if (x >= cl->xs[cl->n - 1]) return cl->ws[cl->n - 1];
    for (i = 1; i < cl->n; ++i) {
        if (x <= cl->xs[i]) {
            double x0 = cl->xs[i - 1], x1 = cl->xs[i];
            double a = (x1 > x0) ? (x - x0) / (x1 - x0) : 0.0;
            return cl->ws[i - 1] * (1.0 - a) + cl->ws[i] * a;
        }
    }
    return cl->ws[cl->n - 1];
}

static void apply_bc(void)
{
    int i;
    fem_t10_clear_bc();
    for (i = 0; i < node_num; ++i)
        if (g_x0[i] <= 1.0e-12) fem_t10_fix_node(i);
}

static int generate_section_T2(const PackingBox *box, double mass)
{
    double R = 0.5 * SPACING, sp = SPACING;
    double xmin, xmax, x;
    int count = 0, iy, iz;
    double yc[2], zc[2];

    if (!box || mass <= 0.0) return -1;
    xmin = box->xmin + R;
    xmax = box->xmax - R;
    if (xmax < xmin - 1e-18) return -1;
    yc[0] = box->ymin + R; yc[1] = box->ymax - R;
    zc[0] = box->zmin + R; zc[1] = box->zmax - R;
    sphere_num = 0;
    for (x = xmin; x <= xmax + 1e-12; x += sp) {
        for (iy = 0; iy < 2; ++iy)
            for (iz = 0; iz < 2; ++iz) {
                if (count >= proto_cap_sphere) {
                    sphere_num = count;
                    return -1;
                }
                sphere_x[count] = x;
                sphere_y[count] = yc[iy];
                sphere_z[count] = zc[iz];
                sphere_vx[count] = sphere_vy[count] = sphere_vz[count] = 0.0;
                sphere_ax[count] = sphere_ay[count] = sphere_az[count] = 0.0;
                sphere_fx[count] = sphere_fy[count] = sphere_fz[count] = 0.0;
                sphere_radius[count] = R;
                sphere_mass[count] = mass;
                sphere_motion_mode[count] = MOTION_UNSET;
                sphere_region[count] = REGION_UNSET;
                sphere_hostTet[count] = HOST_INVALID;
                sphere_N1[count] = sphere_N2[count] = 0.0;
                sphere_N3[count] = sphere_N4[count] = 0.0;
                count++;
            }
    }
    sphere_num = count;
    printf("[T10V2] T2 pack sp=%.4g R=%.4g n_gen=%d\n", sp, R, sphere_num);
    return (sphere_num > 0) ? 0 : -1;
}

static int geom_prepart_ok(void)
{
    int t, n = 0;
    const double lo = CANT_GAP_XMIN + 1e-9;
    const double hi = CANT_GAP_XMAX - 1e-9;
    for (t = 0; t < tet_num; ++t) {
        double cx = 0.25 * (node_x[tet_node1[t]] + node_x[tet_node2[t]] +
                            node_x[tet_node3[t]] + node_x[tet_node4[t]]);
        if (cx > lo && cx < hi) n++;
    }
    printf("[T10V2] tet_in_gap=%d\n", n);
    return (n == 0) ? 1 : 0;
}

static void coupling_step_t10(double Fnow)
{
    sphere_clear_force();
    proxy_update_t10();
    pp_apply_interaction_law();
    dem_damp(DEM_DAMP);
    clear_f();
    force_mapping_proxy_to_t10();
    tip_load(Fnow);
    fem_t10_step();
    dem_step();
}

static double static_resid(double Fnow, int with_v2)
{
    if (with_v2) {
        sphere_clear_force();
        proxy_update_t10();
        pp_apply_interaction_law();
    }
    clear_f();
    if (with_v2) force_mapping_proxy_to_t10();
    tip_load(Fnow);
    fem_t10_assemble_internal();
    return max_free_resid() / (fabs(FZ) + 1e-30);
}

static int run_qs(int with_v2, double *tip, double *ke, double *se,
                  double *kese, double *resid, int *steps, Cline *cl)
{
    double dt, Fnow, ke_now = 0, se_now = 0, resid_now = 0;
    double kep = 0, last_peak = -1.0, kese_use;
    int step, settle = 0, n_ke_reset = 0;
    const char *tag = with_v2 ? "V2" : "FEM";

    dt = compute_dt();
    proto_dt = dt;
    proto_time = 0.0;
    printf("[T10V2] %s dt=%.3e nnode=%d ntet=%d nsph=%d nbond=%d\n",
           tag, dt, node_num, g_ntet10, sphere_num, bond_num);

    for (step = 0; step <= STEPS_CAP; ++step) {
        Fnow = (proto_time < T_RAMP) ? FZ * (proto_time / T_RAMP) : FZ;
        if (with_v2) coupling_step_t10(Fnow);
        else {
            clear_f();
            tip_load(Fnow);
            fem_t10_step();
        }
        if (any_nan()) return -5;
        if ((g_diag || g_diag_react) && with_v2 &&
            (step == 0 || step % VTK_FRAME_EVERY == 0))
            dump_vtk_series_frame(step);
        if (proto_time > T_RAMP) {
            fem_t10_energies(&ke_now, &se_now);
            if (ke_now < kep && kep > 1e-16) {
                last_peak = kep;
                zero_vel();
                n_ke_reset++;
                ke_now = 0.0;
            }
            kep = ke_now;
        }
        if (step % SAMPLE == 0) {
            fem_t10_energies(&ke_now, &se_now);
            resid_now = static_resid(Fnow, with_v2);
            kese_use = (se_now > 0.0)
                ? ((last_peak >= 0.0) ? last_peak : ke_now) / se_now
                : 0.0;
            if (step % 20000 == 0)
                printf("[T10V2] %s step=%d t=%.3e tip=%.4e resid=%.3e ke/se=%.3e nDR=%d\n",
                       tag, step, proto_time, tip_uz(), resid_now, kese_use,
                       n_ke_reset);
            if (g_diag && with_v2 &&
                (step == 0 || step % 20000 == 0 ||
                 (proto_time >= T_RAMP && !g_have_ramp)))
                dump_diag_row(step, Fnow, kese_use);
            if (proto_time >= T_MIN && se_now > 0.0 &&
                resid_now < RESID_TOL && kese_use < KE_SE_TOL)
                settle++;
            else
                settle = 0;
            if (settle >= 5) break;
        }
        proto_time += dt;
        if (proto_time > T_END) break;
    }
    fem_t10_energies(&ke_now, &se_now);
    resid_now = static_resid(FZ, with_v2);
    *tip = tip_uz();
    *ke = (last_peak >= 0.0) ? last_peak : ke_now;
    *se = se_now;
    *kese = (se_now > 0.0) ? (*ke) / se_now : 0.0;
    *resid = resid_now;
    *steps = step;
    sample_centerline(cl);
    if (g_diag && with_v2) dump_diag_row(step, FZ, *kese);
    if ((g_diag || g_diag_react) && with_v2)
        dump_vtk_series_frame(step);
    printf("[T10V2] %s end t=%.3e tip=%.6e resid=%.3e ke/se=%.3e nDR=%d qs=%s\n",
           tag, proto_time, *tip, *resid, *kese, n_ke_reset,
           (*kese < KE_SE_TOL && *resid < RESID_TOL) ? "YES" : "NO");
    return 0;
}

static int setup_t10_fem(void)
{
    if (build_t10_solid() != 0) return -1;
    capture_x0();
    fem_t10_set_material(E_MAT, NU_MAT, RHO_MAT);
    fem_t10_set_damping(DAMP);
    if (fem_t10_setup(g_tet10, g_ntet10) != 0) return -2;
    apply_bc();
    {
        int n = 0, i;
        for (i = 0; i < node_num; ++i)
            if (fem_t10_node_is_fixed(i)) n++;
        printf("[T10V2] FEM n_fixed=%d\n", n);
    }
    return 0;
}

static int setup_t10_v2(void)
{
    GeometryExtractConfig gcfg;
    ProtoGeometryContext gctx;
    GeometryMask mask;
    PackingBox box;
    ParticlePackReport prep;
    double R = 0.5 * SPACING;
    double mass = RHO_MAT * SPACING * SPACING * SPACING;
    double iface = 0.5 * SPACING;
    double kn_abs = KN_SCALE * (E_MAT * SPACING);
    double ks_abs = KS_KN * kn_abs;
    int n_proxy = 0, n_free = 0, n_orph = 0, counts[4], b;

    fem_t10_free();
    sphere_num = 0;
    bond_num = 0;
    if (build_t10_gapped() != 0) return -1;
    capture_x0();
    if (!geom_prepart_ok()) return -2;

    memset(&gcfg, 0, sizeof(gcfg));
    gcfg.shape = GEOM_SHAPE_BOX;
    gcfg.plate_source = GEOM_PLATE_FROM_SPECIMEN_EXTENT;
    if (geometry_extract_from_mesh(&gcfg, &gctx) != 0 ||
        geometry_packing_box(&gctx, &box) != 0 ||
        geometry_mask_box_strip(&gctx, CANT_BAND_HALF, iface, 1.0, 0.0, &mask) != 0 ||
        generate_section_T2(&box, mass) != 0 ||
        sphere_clip_to_geometry(&gctx) != 0 ||
        sphere_clip_to_mask(&mask, (1 << GEOM_ZONE_DEM) | (1 << GEOM_ZONE_INTERFACE)) != 0)
        return -3;

    particle_pack_verify(&prep, 1e-12);
    sphere_mask_zone_census(&mask, counts);
    if (prep.overlap_pairs != 0 || counts[GEOM_ZONE_DEM] <= 0) return -4;
    if (sphere_find_host_tet() != 0 ||
        sphere_apply_proxy_layer_from_mask(&mask, SPACING, &n_proxy, &n_free, &n_orph) != 0)
        return -5;
    if (n_proxy <= 0 || n_free <= 0) return -6;

    proto_sphere_radius = R;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1e-9 * R + 1e-12;
    proto_bond_rcut = SPACING * 1.42;
    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) return -7;
    if (bond_num <= 0) return -8;
    for (b = 0; b < bond_num; ++b) {
        bond_kn[b] = kn_abs;
        bond_ks[b] = ks_abs;
    }

    fem_t10_set_material(E_MAT, NU_MAT, RHO_MAT);
    fem_t10_set_damping(DAMP);
    if (fem_t10_setup(g_tet10, g_ntet10) != 0) return -9;
    restore_mesh();
    apply_bc();
    if (fem_t10_refresh_proxy_barycentric() != 0) return -10;
    capture_sphere0();
    g_n_proxy = n_proxy;
    g_n_free = n_free;
    g_n_orph = n_orph;
    printf("[T10V2] V2 n_proxy=%d n_free=%d n_orph=%d n_bond=%d kn=%.4e ks=%.4e\n",
           n_proxy, n_free, n_orph, bond_num, kn_abs, ks_abs);
    if (g_diag_ff_off) {
        int n_off = 0, n_pf_keep = 0, n_pp_keep = 0, n_other = 0;
        for (b = 0; b < bond_num; ++b) {
            int a, c, ma, mb;
            if (bond_active[b] != BOND_ACTIVE) continue;
            a = bond_sphereA[b];
            c = bond_sphereB[b];
            if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
            ma = sphere_motion_mode[a];
            mb = sphere_motion_mode[c];
            if (ma == MOTION_FREE && mb == MOTION_FREE) {
                bond_active[b] = BOND_INACTIVE;
                n_off++;
            } else if ((ma == MOTION_PROXY && mb == MOTION_FREE) ||
                       (ma == MOTION_FREE && mb == MOTION_PROXY)) {
                n_pf_keep++;
            } else if (ma == MOTION_PROXY && mb == MOTION_PROXY) {
                n_pp_keep++;
            } else {
                n_other++;
            }
        }
        g_n_ff_off = n_off;
        printf("[DIAG_FFOFF] deactivated FF bonds=%d; keep PF=%d PP=%d other=%d\n",
               n_off, n_pf_keep, n_pp_keep, n_other);
    }
    if (g_diag && !g_diag_ff_off) {
        mark_corners();
        dump_setup_topo();
        dump_setup_tables();
        dump_iface_mapping("setup");
    }
    return 0;
}

static void write_cline(const char *path, const Cline *cl)
{
    int j;
    FILE *fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "x,w\n");
    for (j = 0; j < cl->n; ++j)
        fprintf(fp, "%.16e,%.16e\n", cl->xs[j], cl->ws[j]);
    fclose(fp);
}

int main(int argc, char **argv)
{
    const double I = W_BEAM * H_BEAM * H_BEAM * H_BEAM / 12.0;
    const double w_eb = FZ * L_BEAM * L_BEAM * L_BEAM / (3.0 * E_MAT * I);
    const double tip_fem_frozen = -6.3677670194689983e-03;
    Cline cl_fem, cl_v2;
    double tip_f = 0, tip_v = 0, ke, se, kese, resid;
    int steps, rc = 0, k, qs;
    FILE *fp;
    char path[512];
    double err_f, err_v, err_vf;

    setvbuf(stdout, NULL, _IONBF, 0);
    if (argc >= 2 && strcmp(argv[1], "diag_ff_off") == 0) {
        g_diag_ff_off = 1;
        g_diag = 1; /* skip Pure FEM; V2-only */
        snprintf(g_out, sizeof(g_out), "%s", OUT_DIR_FFOFF);
    } else if (argc >= 2 && strcmp(argv[1], "diag_react") == 0) {
        g_diag_react = 1;
        g_diag = 1;
        snprintf(g_out, sizeof(g_out), "%s", OUT_DIR_DIAG);
    } else if (argc >= 2 && strcmp(argv[1], "diag_fem") == 0) {
        g_diag_fem = 1;
        snprintf(g_out, sizeof(g_out), "%s", OUT_DIR_DIAG);
    } else if (argc >= 2 && strcmp(argv[1], "diag") == 0) {
        g_diag = 1;
        snprintf(g_out, sizeof(g_out), "%s", OUT_DIR_DIAG);
    }
    memset(&cl_fem, 0, sizeof(cl_fem));
    memset(&cl_v2, 0, sizeof(cl_v2));
    printf("[T10V2] EB -> T10 FEM -> T10-V2%s\n",
           g_diag_ff_off ? " [DIAG_FFOFF FF bonds inactive]" :
           (g_diag_fem ? " [DIAG_FEM Pure only]" :
            (g_diag_react ? " [DIAG_REACT V2 reaction]" :
             (g_diag ? " [DIAG skip FEM]" : ""))));
    printf("[T10V2] P=%.1f sp=%.3f kn_scale=%.1f ks/kn=%.2f w_EB=%.6e out=%s\n",
           FZ, SPACING, KN_SCALE, KS_KN, w_eb, g_out);
    ensure_dirs();

    if (prototype_initialize(16384, 16384, 16384, 131072) != 0) return 1;

    if (g_diag_fem) {
        printf("[T10V2] ---- Pure T10 FEM L/R symmetry ----\n");
        rc = setup_t10_fem();
        if (rc != 0) {
            printf("[T10V2] FEM setup fail rc=%d\n", rc);
            prototype_finalize();
            return 2;
        }
        rc = run_qs(0, &tip_f, &ke, &se, &kese, &resid, &steps, &cl_fem);
        if (rc != 0) {
            printf("[T10V2] FEM run fail rc=%d\n", rc);
            fem_t10_free();
            prototype_finalize();
            return 2;
        }
        snprintf(path, sizeof(path), "%s/curve/centerline_fem.csv", g_out);
        write_cline(path, &cl_fem);
        dump_pure_fem_lr_symmetry();
        err_f = fabs(tip_f - w_eb) / (fabs(w_eb) + 1e-30);
        qs = (kese < KE_SE_TOL && resid < RESID_TOL) ? 1 : 0;
        snprintf(path, sizeof(path), "%s/report/pure_fem_run.txt", g_out);
        fp = fopen(path, "w");
        if (fp) {
            fprintf(fp, "tip_FEM=%.16e w_EB=%.16e err_FEM_EB=%.16e\n",
                    tip_f, w_eb, err_f);
            fprintf(fp, "kese=%.16e resid=%.16e qs=%d steps=%d\n",
                    kese, resid, qs, steps);
            fclose(fp);
        }
        printf("[T10V2] DONE tip_FEM=%.6e err_FEM_EB=%.4f qs=%s\n",
               tip_f, err_f, qs ? "YES" : "NO");
        fem_t10_free();
        free(g_x0); free(g_y0); free(g_z0); free(g_tet10); free(g_is_corner);
        free(g_sx0); free(g_sy0); free(g_sz0);
        prototype_finalize();
        return (rc == 0) ? 0 : 2;
    }

    if (!g_diag) {
        printf("[T10V2] ---- Pure T10 FEM (solid 20x2x2) ----\n");
        rc = setup_t10_fem();
        if (rc != 0) {
            printf("[T10V2] FEM setup fail rc=%d\n", rc);
            prototype_finalize();
            return 2;
        }
        rc = run_qs(0, &tip_f, &ke, &se, &kese, &resid, &steps, &cl_fem);
        if (rc != 0) {
            printf("[T10V2] FEM run fail rc=%d\n", rc);
            fem_t10_free();
            prototype_finalize();
            return 2;
        }
        snprintf(path, sizeof(path), "%s/curve/centerline_fem.csv", g_out);
        write_cline(path, &cl_fem);
    } else {
        tip_f = tip_fem_frozen;
    }

    printf("[T10V2] ---- T10-V2 (gapped, T2) ----\n");
    g_nvtk = 0;
    rc = setup_t10_v2();
    if (rc != 0) {
        printf("[T10V2] V2 setup fail rc=%d\n", rc);
        fem_t10_free();
        prototype_finalize();
        return 3;
    }
    if (g_diag && !g_diag_ff_off) {
        snprintf(path, sizeof(path), "%s/curve/diag_hist.csv", g_out);
        g_diag_hist = fopen(path, "w");
        if (g_diag_hist)
            fprintf(g_diag_hist,
                    "step,t,tip,uzL,uzR,duz,mapL,mapR,Fmap,Foff,Rfix,pfz,"
                    "mapLc,mapLm,mapRc,mapRm,"
                    "n_pp,n_pf,n_ff,fn_pf,fn_ff,fs_sum,max_fn,max_fs,"
                    "n_ok,n_bad,kese,Fnow\n");
        dump_diag_row(0, 0.0, 0.0);
    }
    rc = run_qs(1, &tip_v, &ke, &se, &kese, &resid, &steps, &cl_v2);
    if (rc != 0)
        printf("[T10V2] V2 run fail rc=%d\n", rc);
    snprintf(path, sizeof(path), "%s/curve/centerline_v2.csv", g_out);
    write_cline(path, &cl_v2);
    if (g_diag_hist) {
        fclose(g_diag_hist);
        g_diag_hist = NULL;
    }

    err_f = fabs(tip_f - w_eb) / (fabs(w_eb) + 1e-30);
    err_v = fabs(tip_v - w_eb) / (fabs(w_eb) + 1e-30);
    err_vf = fabs(tip_v - tip_f) / (fabs(tip_f) + 1e-30);

    qs = (kese < KE_SE_TOL && resid < RESID_TOL) ? 1 : 0;
    if (g_diag_ff_off) {
        dump_ff_off_causal(tip_v, resid, kese, qs);
    } else if (g_diag) {
        write_diagnose(tip_v, resid, kese, qs);
        dump_iface_mapping("end");
        dump_pf_force_audit();
        dump_pf_r_fn_source();
        dump_free_ux_force_source();
        dump_ff_force_audit();
        dump_proxy_kinematics();
        dump_axial_ux_asymmetry();
        dump_lside_fem_proxy_coupling();
        if (g_diag_react)
            dump_v2_lside_reaction();
        dump_vtk_diag();
    } else {
        snprintf(path, sizeof(path), "%s/curve/compare.csv", g_out);
        fp = fopen(path, "w");
        if (fp) {
            fprintf(fp, "x,w_eb,w_fem,w_v2\n");
            for (k = 0; k <= 40; ++k) {
                double x = L_BEAM * (double)k / 40.0;
                fprintf(fp, "%.16e,%.16e,%.16e,%.16e\n",
                        x, w_exact(x), interp_w(&cl_fem, x), interp_w(&cl_v2, x));
            }
            fclose(fp);
        }
        snprintf(path, sizeof(path), "%s/report/report.txt", g_out);
        fp = fopen(path, "w");
        if (fp) {
            fprintf(fp, "phase=F1_T10_V2\n");
            fprintf(fp, "T4_path,UNTOUCHED\n");
            fprintf(fp, "V2_orig_driver,UNTOUCHED\n");
            fprintf(fp, "sp=%.16e kn_scale=%.16e ks_kn=%.16e P=%.16e\n",
                    SPACING, KN_SCALE, KS_KN, FZ);
            fprintf(fp, "w_EB=%.16e tip_FEM=%.16e tip_V2=%.16e\n", w_eb, tip_f, tip_v);
            fprintf(fp, "err_FEM_EB=%.16e err_V2_EB=%.16e err_V2_FEM=%.16e\n",
                    err_f, err_v, err_vf);
            fclose(fp);
        }
    }
    printf("[T10V2] DONE tip_FEM=%.6e tip_V2=%.6e\n", tip_f, tip_v);
    printf("[T10V2] err_FEM_EB=%.4f err_V2_EB=%.4f err_V2_FEM=%.4f qs=%s\n",
           err_f, err_v, err_vf, qs ? "YES" : "NO");

    fem_t10_free();
    free(g_x0); free(g_y0); free(g_z0); free(g_tet10); free(g_is_corner);
    free(g_sx0); free(g_sy0); free(g_sz0);
    prototype_finalize();
    return (rc == 0) ? 0 : 3;
}
