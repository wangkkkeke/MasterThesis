/*
 * Case B2 — Static cantilever Scheme A (F1_T10_V2 morphology).
 * Layout: x=0 fixed |-- LEFT FEM --|== DEM gap ==|-- RIGHT FEM --| tip Fz on FEM
 * Freeze: BPM_PACKED + CONTACT + PARALLEL_MIN v0.1 + B.1; no bond failure.
 * Build: make case_b2
 * Run:   proto_case_b2.exe [smoke|audit]
 * Out:   Result/Case_B2_Static/{vtk,curve,report}  (no .pvd)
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
#include "proto_types.h"
#include "fem_t10.h"
#include "bond_pb.h"
#include "sphere_pack_box_dense.h"
#include "candidate_pair.h"
#include "interaction_build.h"
#include "interaction_pp_law.h"
#include "force_mapping_proxy_to_t10.h"
#include "vtk_detail.h"
#include "cantilever_mesh.h"

/* vtk_write_mesh calls fem_tet_stress (T4 path); T10 Case B2 has no per-tet stress. */
int fem_tet_stress(int t, double s[6])
{
    (void)t;
    if (s) {
        s[0] = s[1] = s[2] = s[3] = s[4] = s[5] = 0.0;
    }
    return -1;
}

#ifdef _WIN32
#include <direct.h>
#define MKDIR(p) _mkdir(p)
#else
#include <sys/stat.h>
#define MKDIR(p) mkdir(p, 0755)
#endif

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define OUT_DIR      "Result/Case_B2_Static"
#define L_BEAM       CANT_L_BEAM
#define W_BEAM       CANT_W_BEAM
#define H_BEAM       CANT_H_BEAM
#define GAP_X0       CANT_GAP_XMIN
#define GAP_X1       CANT_GAP_XMAX
#define R_SPH        0.0008
#define RHO_MAT      2000.0
#define E_MAT        6.0e10
#define NU_MAT       0.20
#define PHI_TARGET   0.50
#define PACK_SEED    20260825u
#define GAP_TOL      1.0e-9
#define RCUT_FAC     2.2
#define PACK_STAGES  220
#define PACK_ITER    50
#define PACK_PUSH    0.55
#define PACK_R0      0.42
#define PACK_DR      0.008

#define S_N          2.84
#define S_S          1.21
#define S_B          0.50

#define NX           20
#define NY           2
#define NZ           2
#define CFL          0.32
#define DEM_DAMP     0.95
#define FEM_DAMP     80.0
#define FACE_TOL_FAC 1.5
#define PROXY_OVERLAP_R 2.5

#define FZ           (-1.0)
#define T_RAMP       5.0e-3
#define T_MIN        5.0e-2
#define T_END        2.0e-1
#define T_END_SMOKE  8.0e-2
#define STEPS_CAP    1500000
#define STEPS_CAP_SMOKE 400000
#define SAMPLE       2000
#define RESID_TOL    0.08
#define KE_SE_TOL    1.0e-2
#define TIP_RATE_TOL 1.0e-5
#define VTK_EVERY    20
#define MAX_VTK      80
#define N_STATION    8

static double *g_nx0, *g_ny0, *g_nz0;
static double *g_sx0, *g_sy0, *g_sz0;
static double *g_kn0, *g_ks0;
static int *g_tet10;
static int g_ntet10;
static int *g_is_tip;
static int g_tip_n;
static double g_R, g_xmax_sph;
static int g_smoke;
static int g_vtk_steps[MAX_VTK];
static double g_vtk_times[MAX_VTK];
static int g_nvtk;
static const double g_x_st[N_STATION] = {
    0.10, 0.30, 0.50, 0.70, 0.80, 0.90, 0.95, 1.00
};

typedef struct { int a, b, t, le; } Erec;

static void ensure_dirs(void)
{
    MKDIR("Result");
    MKDIR(OUT_DIR);
    MKDIR(OUT_DIR "/report");
    MKDIR(OUT_DIR "/curve");
    MKDIR(OUT_DIR "/vtk");
}

static double face_band(void) { return FACE_TOL_FAC * 2.0 * g_R; }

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

static int build_t10_gapped(void)
{
    const double Ll = GAP_X0, Lr = L_BEAM - GAP_X1;
    int nxl = NX / 2, nxr = NX - nxl;
    int cap = NX * NY * NZ * 6;
    int *t4, nt4 = 0;
    node_num = 0;
    tet_num = 0;
    t4 = (int *)malloc(sizeof(int) * (size_t)cap * 4);
    if (!t4) return -1;
    if (add_block(nxl, NY, NZ, 0.0, Ll, W_BEAM, H_BEAM, t4, &nt4, cap) != 0) {
        free(t4);
        return -1;
    }
    if (add_block(nxr, NY, NZ, GAP_X1, Lr, W_BEAM, H_BEAM, t4, &nt4, cap) != 0) {
        free(t4);
        return -1;
    }
    if (finish_t10(t4, nt4) != 0) return -1;
    printf("[CaseB2] T10 gapped nnode=%d ntet=%d gap=[%.4g,%.4g]\n",
           node_num, g_ntet10, GAP_X0, GAP_X1);
    return 0;
}

static int capture_nodes(void)
{
    int i;
    free(g_nx0); free(g_ny0); free(g_nz0);
    g_nx0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_ny0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_nz0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    if (!g_nx0 || !g_ny0 || !g_nz0) return -1;
    for (i = 0; i < node_num; ++i) {
        g_nx0[i] = node_x[i];
        g_ny0[i] = node_y[i];
        g_nz0[i] = node_z[i];
    }
    return 0;
}

static int capture_spheres(void)
{
    int i;
    free(g_sx0); free(g_sy0); free(g_sz0);
    g_sx0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_sy0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_sz0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!g_sx0 || !g_sy0 || !g_sz0) return -1;
    for (i = 0; i < sphere_num; ++i) {
        g_sx0[i] = sphere_x[i];
        g_sy0[i] = sphere_y[i];
        g_sz0[i] = sphere_z[i];
    }
    return 0;
}

static void clear_f(void)
{
    int i;
    for (i = 0; i < node_num; ++i)
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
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

static double ramp_F(double t)
{
    if (t <= 0.0) return 0.0;
    if (t >= T_RAMP) return FZ;
    /* smooth sin^2 ramp to held tip load */
    {
        double s = sin(0.5 * M_PI * t / T_RAMP);
        return FZ * s * s;
    }
}

static void tip_load_fem(double Fnow)
{
    int i, n = 0;
    if (Fnow == 0.0) return;
    for (i = 0; i < node_num; ++i)
        if (fabs(g_nx0[i] - L_BEAM) < 1.0e-9) n++;
    if (n <= 0) return;
    for (i = 0; i < node_num; ++i)
        if (fabs(g_nx0[i] - L_BEAM) < 1.0e-9)
            node_fz[i] += Fnow / (double)n;
}

static double tip_uz_fem(void)
{
    int i, n = 0;
    double s = 0.0;
    for (i = 0; i < node_num; ++i) {
        if (fabs(g_nx0[i] - L_BEAM) > 1.0e-9) continue;
        s += node_z[i] - g_nz0[i];
        n++;
    }
    return (n > 0) ? s / (double)n : 0.0;
}

static void mark_tip(void)
{
    int i;
    double band = face_band();
    g_tip_n = 0;
    g_xmax_sph = g_sx0[0];
    for (i = 1; i < sphere_num; ++i)
        if (g_sx0[i] > g_xmax_sph) g_xmax_sph = g_sx0[i];
    for (i = 0; i < sphere_num; ++i) {
        g_is_tip[i] = 0;
        if (g_xmax_sph - g_sx0[i] <= band) {
            g_is_tip[i] = 1;
            g_tip_n++;
        }
    }
}

static int capture_base_stiff(void)
{
    int b;
    free(g_kn0); free(g_ks0);
    g_kn0 = (double *)malloc(sizeof(double) * (size_t)bond_num);
    g_ks0 = (double *)malloc(sizeof(double) * (size_t)bond_num);
    if (!g_kn0 || !g_ks0) return -1;
    for (b = 0; b < bond_num; ++b) {
        g_kn0[b] = bond_pb_kn[b];
        g_ks0[b] = bond_pb_ks[b];
    }
    return 0;
}

static void apply_b1_scales(void)
{
    int b;
    proto_pb_bending_scale = S_B;
    for (b = 0; b < bond_num; ++b) {
        bond_pb_kn[b] = g_kn0[b] * S_N;
        bond_pb_ks[b] = g_ks0[b] * S_S;
        if (bond_kn) bond_kn[b] = bond_pb_kn[b] * bond_A[b];
        if (bond_ks) bond_ks[b] = bond_pb_ks[b] * bond_A[b];
    }
}

static int assign_proxy_layer(void)
{
    int i, n_proxy = 0, n_free = 0, n_orph = 0;

    if (sphere_find_host_tet() != 0) return -1;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_hostTet[i] != HOST_INVALID) {
            sphere_motion_mode[i] = MOTION_PROXY;
            sphere_region[i] = REGION_FEM;
            n_proxy++;
        } else {
            sphere_motion_mode[i] = MOTION_FREE;
            sphere_region[i] = REGION_DEM;
            sphere_hostTet[i] = HOST_INVALID;
            n_free++;
            if (g_sx0[i] < GAP_X0 - g_R || g_sx0[i] > GAP_X1 + g_R)
                n_orph++;
        }
    }
    if (fem_t10_refresh_proxy_barycentric() != 0) return -2;
    printf("[CaseB2] proxy=%d free=%d deep_orph=%d gap=[%.4g,%.4g]\n",
           n_proxy, n_free, n_orph, GAP_X0, GAP_X1);
    if (n_proxy <= 0 || n_free <= 0) return -3;
    return 0;
}

static double compute_dt(void)
{
    double c = sqrt(E_MAT / RHO_MAT);
    double dx = L_BEAM / (double)NX;
    double dy = W_BEAM / (double)NY;
    double dz = H_BEAM / (double)NZ;
    double h = dx, dt_fem, dt_dem, m, kn;
    if (dy < h) h = dy;
    if (dz < h) h = dz;
    dt_fem = CFL * (0.5 * h) / c;
    kn = (bond_num > 0 && bond_kn[0] > 0.0) ? bond_kn[0] : 1.0;
    m = RHO_MAT * (4.0 / 3.0) * M_PI * g_R * g_R * g_R;
    dt_dem = 0.15 * sqrt(m / (kn + 1e-30));
    if (dt_dem < dt_fem) return dt_dem;
    return dt_fem;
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

static void coupling_step(double Fnow)
{
    sphere_clear_force();
    proxy_update_t10();
    pp_apply_interaction_law();
    dem_damp(DEM_DAMP);
    clear_f();
    force_mapping_proxy_to_t10();
    tip_load_fem(Fnow);
    fem_t10_step();
    dem_step();
}

static double sample_uz_at_x(double x)
{
    int i, n = 0;
    double s = 0.0, band = 2.0 * g_R;
    if (x < GAP_X0 - band || x > GAP_X1 + band) {
        for (i = 0; i < node_num; ++i) {
            if (fabs(g_nx0[i] - x) > band) continue;
            if (fabs(g_ny0[i]) > 0.35 * W_BEAM) continue;
            if (fabs(g_nz0[i]) > 0.35 * H_BEAM) continue;
            s += node_z[i] - g_nz0[i];
            n++;
        }
    }
    if (n == 0 || (x >= GAP_X0 - band && x <= GAP_X1 + band)) {
        for (i = 0; i < sphere_num; ++i) {
            if (fabs(g_sx0[i] - x) > band) continue;
            s += sphere_z[i] - g_sz0[i];
            n++;
        }
    }
    return (n > 0) ? s / (double)n : 0.0;
}

static void dump_vtk(int step)
{
    char path[512];
    int rc = 0;
    if (g_nvtk >= MAX_VTK) return;
    vtk_set_sphere_ref(g_sx0, g_sy0, g_sz0, NULL);
    /* Light Particle (glyph points). Heavy triangulated spheres freeze ParaView. */
    snprintf(path, sizeof(path), "%s/vtk/Mesh_step_%06d.vtk", OUT_DIR, step);
    rc |= vtk_write_mesh(path, g_nx0, g_ny0, g_nz0);
    snprintf(path, sizeof(path), "%s/vtk/Particle_step_%06d.vtk", OUT_DIR, step);
    rc |= vtk_write_spheres(path);
    /* Bonds only every 5th frame — optional overlay, not needed for bend. */
    if (g_nvtk % 5 == 0) {
        snprintf(path, sizeof(path), "%s/vtk/Bond_step_%06d.vtk", OUT_DIR, step);
        rc |= vtk_write_bonds(path);
    }
    if (rc != 0) return;
    g_vtk_steps[g_nvtk] = step;
    g_vtk_times[g_nvtk] = proto_time;
    g_nvtk++;
}

static int setup_all(void)
{
    BoxDensePackConfig cfg;
    BoxDensePackReport prep;
    CandidateList cands;
    int need_s, need_b, need_n, need_t, i, b;
    double mass, xpack0, xpack1, L_pack;
    int n_fixed = 0;

    xpack0 = GAP_X0 - PROXY_OVERLAP_R * R_SPH;
    xpack1 = GAP_X1 + PROXY_OVERLAP_R * R_SPH;
    if (xpack0 < 0.0) xpack0 = 0.0;
    if (xpack1 > L_BEAM) xpack1 = L_BEAM;
    L_pack = xpack1 - xpack0;
    need_s = (int)floor(PHI_TARGET * L_pack * W_BEAM * H_BEAM /
                        ((4.0 / 3.0) * M_PI * R_SPH * R_SPH * R_SPH) + 0.5) +
             256;
    if (need_s < 2048) need_s = 2048;
    need_b = need_s * 16;
    if (need_b < 32768) need_b = 32768;
    need_n = 20000;
    need_t = NX * NY * NZ * 6 + 64;

    if (prototype_initialize(need_n, need_t, need_s, need_b) != 0) return -1;
    if (build_t10_gapped() != 0) return -2;
    if (capture_nodes() != 0) return -3;

    fem_t10_set_material(E_MAT, NU_MAT, RHO_MAT);
    fem_t10_set_damping(FEM_DAMP);
    if (fem_t10_setup(g_tet10, g_ntet10) != 0) return -4;
    fem_t10_clear_bc();
    for (i = 0; i < node_num; ++i) {
        if (fabs(g_nx0[i] - 0.0) <= 1.0e-12) {
            fem_t10_fix_node(i);
            n_fixed++;
        }
    }
    printf("[CaseB2] FEM fixed nodes=%d\n", n_fixed);

    memset(&cfg, 0, sizeof(cfg));
    cfg.xmin = xpack0;
    cfg.xmax = xpack1;
    cfg.ymin = -0.5 * W_BEAM;
    cfg.ymax = 0.5 * W_BEAM;
    cfg.zmin = -0.5 * H_BEAM;
    cfg.zmax = 0.5 * H_BEAM;
    cfg.R = R_SPH;
    cfg.rho = RHO_MAT;
    cfg.phi_target = PHI_TARGET;
    cfg.seed = PACK_SEED;
    cfg.sep_eps = 0.0;
    cfg.R_start_frac = PACK_R0;
    cfg.dR_frac = PACK_DR;
    cfg.max_stage = PACK_STAGES;
    cfg.iter_per_stage = PACK_ITER;
    cfg.push_frac = PACK_PUSH;

    if (sphere_generate_box_random_dense(&cfg, &prep) != 0 ||
        prep.overlap_pairs != 0)
        return -5;
    g_R = prep.R;
    mass = RHO_MAT * (4.0 / 3.0) * M_PI * g_R * g_R * g_R;
    for (i = 0; i < sphere_num; ++i) {
        sphere_mass[i] = mass;
        if (sphere_wx) {
            sphere_wx[i] = sphere_wy[i] = sphere_wz[i] = 0.0;
            sphere_tx[i] = sphere_ty[i] = sphere_tz[i] = 0.0;
            sphere_inertia[i] = 0.4 * mass * g_R * g_R;
        }
    }
    if (capture_spheres() != 0) return -6;
    g_is_tip = (int *)calloc((size_t)sphere_num, sizeof(int));
    if (!g_is_tip) return -7;
    mark_tip(); /* legacy mask; tip load is on FEM face (Scheme A) */

    if (assign_proxy_layer() != 0) return -8;

    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = GAP_TOL;
    proto_bond_rcut = RCUT_FAC * g_R;
    proto_sphere_radius = g_R;
    proto_bond_mech_law = BOND_MECH_PARALLEL_MIN;
    proto_pp_interaction_law = PP_LAW_BOND_LED;
    proto_pb_enable_fn = proto_pb_enable_fs = 1;
    proto_pb_enable_mb = proto_pb_enable_mt = 1;
    proto_pb_bending_scale = 1.0;
    bond_num = 0;
    if (candidate_list_init(&cands, proto_cap_bond) != 0) return -9;
    if (neighbor_search_all_pairs(&cands) != 0) {
        candidate_list_free(&cands);
        return -10;
    }
    if (interaction_build_bonds_from_candidates(
            &cands, BUILD_POLICY_LEGACY_BOND_1TO1) != 0) {
        candidate_list_free(&cands);
        return -11;
    }
    candidate_list_free(&cands);
    if (bond_create() != 0) return -12;
    if (bond_pb_calibrate_all(E_MAT, NU_MAT) != 0) return -13;
    if (capture_base_stiff() != 0) return -14;
    apply_b1_scales();
    for (b = 0; b < bond_num; ++b) {
        bond_sig_c[b] = 0.0;
        bond_tau_c[b] = 0.0;
    }

    printf("[CaseB2] N=%d n_bond=%d R=%.6g phi=%.4f tip_sph_mask=%d\n",
           sphere_num, bond_num, g_R, prep.phi_solid, g_tip_n);
    printf("[CaseB2] scales s_n=%.2f s_s=%.2f s_b=%.2f (frozen B.1)\n",
           S_N, S_S, S_B);
    printf("[CaseB2] Scheme A pack x=[%.6g,%.6g] gap=[%.4g,%.4g] "
           "overlap into both FEM faces\n",
           xpack0, xpack1, GAP_X0, GAP_X1);
    return 0;
}

static double I_cont(void)
{
    return W_BEAM * H_BEAM * H_BEAM * H_BEAM / 12.0;
}
static double tip_eb(void)
{
    return FZ * L_BEAM * L_BEAM * L_BEAM / (3.0 * E_MAT * I_cont());
}
static double w_eb_at_x(double x)
{
    return FZ * x * x * (3.0 * L_BEAM - x) / (6.0 * E_MAT * I_cont());
}

static double tip_uz(void) { return tip_uz_fem(); }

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

static double static_resid(double Fnow)
{
    sphere_clear_force();
    proxy_update_t10();
    pp_apply_interaction_law();
    clear_f();
    force_mapping_proxy_to_t10();
    tip_load_fem(Fnow);
    fem_t10_assemble_internal();
    return max_free_resid() / (fabs(FZ) + 1e-30);
}

static void zero_vel(void)
{
    int i;
    for (i = 0; i < node_num; ++i)
        node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
    for (i = 0; i < sphere_num; ++i)
        sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
}

static void write_report(double tip, double resid, double kese, int steps,
                         int qs_ok, double dt)
{
    FILE *fp;
    char path[256];
    double eb = tip_eb();
    double err = fabs(tip - eb) / (fabs(eb) + 1e-30);
    int k;
    snprintf(path, sizeof(path), "%s/report/report.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "Case B2 — Static Scheme A (FEM|DEM-gap|FEM)\n");
    fprintf(fp, "layout: FEM[0,%.4g]|DEM[%.4g,%.4g]|FEM[%.4g,%.3g] tip Fz on FEM\n",
            GAP_X0, GAP_X0, GAP_X1, GAP_X1, L_BEAM);
    fprintf(fp, "T10 NX=%d NY=%d NZ=%d; CONTACT PARALLEL_MIN B.1\n",
            NX, NY, NZ);
    fprintf(fp, "Fz=%.6g T_ramp=%.3e T_end=%.3e dt=%.3e steps=%d qs_ok=%d\n",
            FZ, T_RAMP, g_smoke ? T_END_SMOKE : T_END, dt, steps, qs_ok);
    fprintf(fp, "nnode=%d ntet=%d nsphere=%d nbond=%d tip_sph_mask=%d\n",
            node_num, g_ntet10, sphere_num, bond_num, g_tip_n);
    fprintf(fp, "scales s_n=%.2f s_s=%.2f s_b=%.2f\n", S_N, S_S, S_B);
    fprintf(fp, "tip=%.16e tip_EB=%.16e err_tip=%.6g\n", tip, eb, err);
    fprintf(fp, "resid=%.6g KE/SE=%.6g vtk=%d\n", resid, kese, g_nvtk);
    fprintf(fp, "EB tip error is reported only — not a retune gate.\n");
    fprintf(fp, "station_x,uz,uz_EB\n");
    for (k = 0; k < N_STATION; ++k)
        fprintf(fp, "%.3g,%.16e,%.16e\n",
                g_x_st[k], sample_uz_at_x(g_x_st[k]), w_eb_at_x(g_x_st[k]));
    fclose(fp);
}

static int run_qs(void)
{
    double dt, t_end, Fnow, tip = 0, tip_prev = 0, resid = 0, kese = 0;
    double ke = 0, se = 0, kep = 0, last_peak = -1.0, tip_rate;
    int step, settle = 0, qs_ok = 0, n_ke_reset = 0, sample_i = 0, k, cap;
    FILE *fp;
    char path[256];

    t_end = g_smoke ? T_END_SMOKE : T_END;
    cap = g_smoke ? STEPS_CAP_SMOKE : STEPS_CAP;
    dt = compute_dt();
    if (dt > 1.0e-7) dt = 1.0e-7;
    if (dt < 1.0e-10) dt = 1.0e-10;
    proto_dt = dt;
    proto_time = 0.0;
    g_nvtk = 0;

    snprintf(path, sizeof(path), "%s/curve/trace.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (!fp) return -1;
    fprintf(fp, "step,time,F,tip_uz,resid,KE,SE,KE_SE\n");

    printf("[CaseB2] QS dt=%.3e T_end=%.3e smoke=%d cap=%d\n",
           dt, t_end, g_smoke, cap);
    dump_vtk(0);

    for (step = 1; step <= cap; ++step) {
        Fnow = ramp_F(proto_time);
        coupling_step(Fnow);
        proto_time += dt;
        if (any_nan()) {
            fclose(fp);
            return -2;
        }

        if (proto_time > T_RAMP) {
            fem_t10_energies(&ke, &se);
            if (ke < kep && kep > 1e-16) {
                last_peak = kep;
                zero_vel();
                n_ke_reset++;
                ke = 0.0;
            }
            kep = ke;
        }

        if (step % SAMPLE == 0) {
            tip_prev = tip;
            tip = tip_uz();
            tip_rate = fabs(tip - tip_prev) / (SAMPLE * dt + 1e-30);
            resid = static_resid(Fnow);
            fem_t10_energies(&ke, &se);
            kese = (se > 0.0)
                ? ((last_peak >= 0.0) ? last_peak : ke) / se
                : 0.0;
            fprintf(fp, "%d,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e\n",
                    step, proto_time, Fnow, tip, resid, ke, se, kese);
            fflush(fp);
            if (sample_i % VTK_EVERY == 0)
                dump_vtk(step);
            sample_i++;
            if (step % (SAMPLE * 10) == 0)
                printf("[CaseB2] step=%d t=%.3e tip=%.4e resid=%.3e ke/se=%.3e "
                       "tip_rate=%.2e nDR=%d\n",
                       step, proto_time, tip, resid, kese, tip_rate, n_ke_reset);

            if (proto_time >= T_MIN && fabs(Fnow - FZ) < 1e-15 && se > 0.0 &&
                resid < RESID_TOL && kese < KE_SE_TOL &&
                tip_rate < TIP_RATE_TOL)
                settle++;
            else
                settle = 0;
            if (settle >= 3) {
                qs_ok = 1;
                break;
            }
        }
        if (proto_time >= t_end) break;
    }
    tip = tip_uz();
    resid = static_resid(FZ);
    fem_t10_energies(&ke, &se);
    kese = (se > 0.0) ? ke / se : 0.0;
    dump_vtk(step);
    fclose(fp);

    {
        FILE *fw;
        snprintf(path, sizeof(path), "%s/curve/w_x.csv", OUT_DIR);
        fw = fopen(path, "w");
        if (fw) {
            fprintf(fw, "x,uz,uz_EB\n");
            for (k = 0; k < N_STATION; ++k)
                fprintf(fw, "%.6g,%.16e,%.16e\n",
                        g_x_st[k], sample_uz_at_x(g_x_st[k]),
                        w_eb_at_x(g_x_st[k]));
            fclose(fw);
        }
    }
    write_report(tip, resid, kese, step, qs_ok, dt);
    printf("[CaseB2] done qs_ok=%d steps=%d tip=%.6e EB=%.6e err=%.3g "
           "resid=%.3e vtk=%d -> %s\n",
           qs_ok, step, tip, tip_eb(),
           fabs(tip - tip_eb()) / (fabs(tip_eb()) + 1e-30),
           resid, g_nvtk, OUT_DIR);
    return 0;
}

static int run_cut_audit(void)
{
    FILE *fp;
    char path[256];
    int step, b, i, a, c, side;
    int n_ff[2] = {0, 0}, n_fp[2] = {0, 0}, n_pp[2] = {0, 0};
    int n_cross[2] = {0, 0}, n_act = 0, n_fp_pf[2] = {0, 0};
    double sum_abs_fn_fp[2] = {0.0, 0.0};
    double fz_proxy = 0.0, fz_free = 0.0;
    double fz_root = 0.0, fz_face[2] = {0.0, 0.0};
    double x_cut[2];
    double dt, Fnow;
    const int nstep = 20000;
    const char *cut_name[2] = {"GAP_X0", "GAP_X1"};

    x_cut[0] = GAP_X0;
    x_cut[1] = GAP_X1;
    dt = compute_dt();
    if (dt > 1.0e-7) dt = 1.0e-7;
    proto_dt = dt;
    proto_time = 0.0;
    printf("[CaseB2] CUT AUDIT nstep=%d dt=%.3e Fz=%.3g cuts=%.4g,%.4g\n",
           nstep, dt, FZ, x_cut[0], x_cut[1]);

    for (step = 1; step <= nstep; ++step) {
        Fnow = ramp_F(proto_time);
        coupling_step(Fnow);
        proto_time += dt;
        if (any_nan()) return -2;
        if (step % 5000 == 0)
            printf("[CaseB2] audit step=%d t=%.3e tip=%.3e F=%.3e\n",
                   step, proto_time, tip_uz(), Fnow);
    }

    sphere_clear_force();
    proxy_update_t10();
    pp_apply_interaction_law();

    for (b = 0; b < bond_num; ++b) {
        double xa, xc;
        int ma, mc;
        if (bond_active[b] != BOND_ACTIVE) continue;
        n_act++;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
        xa = g_sx0[a];
        xc = g_sx0[c];
        ma = sphere_motion_mode[a];
        mc = sphere_motion_mode[c];
        for (side = 0; side < 2; ++side) {
            double xc0 = x_cut[side];
            int left, right;
            if (!((xa < xc0 && xc >= xc0) || (xc < xc0 && xa >= xc0)))
                continue;
            n_cross[side]++;
            if (ma == MOTION_FREE && mc == MOTION_FREE) {
                n_ff[side]++;
            } else if (ma == MOTION_PROXY && mc == MOTION_PROXY) {
                n_pp[side]++;
            } else {
                n_fp[side]++;
                sum_abs_fn_fp[side] += fabs(bond_fn[b]);
                left = (xa < xc0) ? a : c;
                right = (xa < xc0) ? c : a;
                if (sphere_motion_mode[left] == MOTION_PROXY &&
                    sphere_motion_mode[right] == MOTION_FREE)
                    n_fp_pf[side]++;
                if (sphere_motion_mode[left] == MOTION_FREE &&
                    sphere_motion_mode[right] == MOTION_PROXY)
                    n_fp_pf[side]++;
            }
        }
    }

    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] == MOTION_PROXY)
            fz_proxy += sphere_fz[i];
        else if (sphere_motion_mode[i] == MOTION_FREE)
            fz_free += sphere_fz[i];
    }

    clear_f();
    force_mapping_proxy_to_t10();
    tip_load_fem(FZ);
    for (i = 0; i < node_num; ++i) {
        if (fabs(g_nx0[i] - 0.0) <= 1e-9)
            fz_root += node_fz[i];
        if (fabs(g_nx0[i] - GAP_X0) <= 0.0025)
            fz_face[0] += node_fz[i];
        if (fabs(g_nx0[i] - GAP_X1) <= 0.0025)
            fz_face[1] += node_fz[i];
    }

    snprintf(path, sizeof(path), "%s/report/cut_bond_audit.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (!fp) return -1;
    fprintf(fp, "Case B2 Scheme A — dual-face gap cut audit\n");
    fprintf(fp, "after %d coupling steps, Fz_hold=%.6g on FEM tip\n\n", nstep, FZ);
    fprintf(fp, "n_active_all=%d\n", n_act);
    for (side = 0; side < 2; ++side) {
        fprintf(fp, "=== Cut %s x=%.6g ===\n", cut_name[side], x_cut[side]);
        fprintf(fp, "n_cross=%d n_FF=%d n_FP=%d n_PP=%d n_FP_bridge=%d\n",
                n_cross[side], n_ff[side], n_fp[side], n_pp[side],
                n_fp_pf[side]);
        fprintf(fp, "sum |fn| FP=%.6e\n", sum_abs_fn_fp[side]);
        fprintf(fp, "FEM face node SigmaFz=%.6e\n\n", fz_face[side]);
    }
    fprintf(fp, "=== Sphere Fz AFTER bonds only ===\n");
    fprintf(fp, "PROXY SigmaFz=%.6e\n", fz_proxy);
    fprintf(fp, "FREE  SigmaFz=%.6e\n", fz_free);
    fprintf(fp, "\n=== FEM after map + tip_load_fem ===\n");
    fprintf(fp, "FEM root node SigmaFz=%.6e  (expect ~ %+g from tip alone "
            "before internal; mapped DEM may alter)\n",
            fz_root, FZ);
    fprintf(fp, "\n=== Verdict ===\n");
    if (n_fp[0] <= 0 || n_fp[1] <= 0)
        fprintf(fp, "CLASS=NO_FREE_PROXY_BRIDGE_ON_ONE_OR_BOTH_FACES\n");
    else if (fabs(fz_proxy) < 0.05 * fabs(FZ))
        fprintf(fp, "CLASS=FP_EXIST_BUT_PROXY_NET_FZ_NEAR_ZERO\n");
    else
        fprintf(fp, "CLASS=PATH_LOOKS_CONNECTED_CHECK_MAGNITUDES\n");
    fclose(fp);

    printf("[CaseB2] cut audit GAP_X0: cross=%d FP=%d | GAP_X1: cross=%d FP=%d\n",
           n_cross[0], n_fp[0], n_cross[1], n_fp[1]);
    printf("[CaseB2] bond-only PROXY_Fz=%.3e face0=%.3e face1=%.3e root=%.3e\n",
           fz_proxy, fz_face[0], fz_face[1], fz_root);
    printf("[CaseB2] wrote %s\n", path);
    return 0;
}

int main(int argc, char **argv)
{
    int rc;
    int do_audit = 0;
    g_smoke = 0;
    if (argc > 1 && strcmp(argv[1], "smoke") == 0) g_smoke = 1;
    if (argc > 1 && strcmp(argv[1], "audit") == 0) do_audit = 1;

    ensure_dirs();
    rc = setup_all();
    if (rc != 0) {
        fprintf(stderr, "[CaseB2] setup failed rc=%d\n", rc);
        return 1;
    }
    if (do_audit) {
        rc = run_cut_audit();
        if (rc != 0) {
            fprintf(stderr, "[CaseB2] audit failed rc=%d\n", rc);
            return 2;
        }
    } else {
        rc = run_qs();
        if (rc != 0) {
            fprintf(stderr, "[CaseB2] run failed rc=%d\n", rc);
            return 2;
        }
    }
    fem_t10_free();
    return 0;
}
