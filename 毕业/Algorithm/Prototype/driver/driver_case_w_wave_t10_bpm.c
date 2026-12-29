/*
 * Case W — Dynamic Wave-Transmission Benchmark (research demo).
 * Layout: x=0 fixed |---- T10 FEM 0.75 ----|==== BPM_PACKED DEM 0.25 ====| tip pulse
 * Freeze: PARALLEL_MIN v0.1 + B.1 scales; BPM_PACKED Stage A packing params;
 *         CONTACT gap_tol=1e-9; no bond failure (sig_c=tau_c=0, no break call).
 * Build: make case_w
 * Run:   proto_case_w.exe [smoke]
 * Out:   Result/Case_W_Wave/{vtk,curve/Uz_xt.csv,report/wavefront.txt}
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

/* vtk_write_mesh calls fem_tet_stress (T4 path); T10 Case W has no per-tet stress. */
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

#define OUT_DIR      "Result/Case_W_Wave"
#define L_BEAM       1.0
#define L_FEM        0.75
#define W_BEAM       0.01
#define H_BEAM       0.01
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

#define NX_FEM       15
#define NY           2
#define NZ           2
#define CFL          0.32
#define DEM_DAMP     0.9995
#define FEM_DAMP     0.0
#define FACE_TOL_FAC 1.5
#define PROXY_OVERLAP_R 2.5

#define TPULSE       5.0e-5
#define TSIM         1.5e-3
#define TSIM_SMOKE   1.5e-4
#define DT_OUT       3.0e-6
#define DT_VTK       6.0e-6   /* lighter ParaView series; CSV stays DT_OUT */
#define P0           50.0
#define STEPS_CAP    5000000
#define MAX_VTK      800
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

static int build_t10_fem(void)
{
    int cap = NX_FEM * NY * NZ * 6;
    int *t4, nt4 = 0;
    node_num = 0;
    tet_num = 0;
    t4 = (int *)malloc(sizeof(int) * (size_t)cap * 4);
    if (!t4) return -1;
    if (add_block(NX_FEM, NY, NZ, 0.0, L_FEM, W_BEAM, H_BEAM, t4, &nt4, cap) != 0) {
        free(t4);
        return -1;
    }
    if (finish_t10(t4, nt4) != 0) return -1;
    printf("[CaseW] T10 FEM [0,%.3g] nnode=%d ntet=%d\n", L_FEM, node_num, g_ntet10);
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

static double pulse_P(double t)
{
    if (t <= 0.0 || t >= TPULSE) return 0.0;
    return P0 * sin(M_PI * t / TPULSE) * sin(M_PI * t / TPULSE);
}

static void apply_tip_pulse(double Fnow)
{
    int i;
    if (g_tip_n <= 0 || Fnow == 0.0) return;
    for (i = 0; i < sphere_num; ++i) {
        if (!g_is_tip[i]) continue;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        sphere_fz[i] += Fnow / (double)g_tip_n;
    }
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
    double x_proxy_max = L_FEM + 4.0 * g_R;

    if (sphere_find_host_tet() != 0) return -1;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_hostTet[i] != HOST_INVALID && g_sx0[i] <= x_proxy_max) {
            sphere_motion_mode[i] = MOTION_PROXY;
            sphere_region[i] = REGION_FEM;
            n_proxy++;
        } else {
            sphere_motion_mode[i] = MOTION_FREE;
            sphere_region[i] = REGION_DEM;
            sphere_hostTet[i] = HOST_INVALID;
            n_free++;
            if (g_sx0[i] < L_FEM - g_R) n_orph++;
        }
    }
    if (fem_t10_refresh_proxy_barycentric() != 0) return -2;
    printf("[CaseW] proxy=%d free=%d deep_orph=%d iface=%.4g\n",
           n_proxy, n_free, n_orph, L_FEM);
    if (n_proxy <= 0) return -3;
    return 0;
}

static double compute_dt(void)
{
    double c = sqrt(E_MAT / RHO_MAT);
    double dx = L_FEM / (double)NX_FEM;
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
    apply_tip_pulse(Fnow);
    dem_damp(DEM_DAMP);
    clear_f();
    force_mapping_proxy_to_t10();
    fem_t10_step();
    dem_step();
}

static double sample_uz_at_x(double x)
{
    int i, n = 0;
    double s = 0.0, band = 2.0 * g_R;
    if (x <= L_FEM + 1.0e-9) {
        for (i = 0; i < node_num; ++i) {
            if (fabs(g_nx0[i] - x) > band) continue;
            if (fabs(g_ny0[i]) > 0.35 * W_BEAM) continue;
            if (fabs(g_nz0[i]) > 0.35 * H_BEAM) continue;
            s += node_z[i] - g_nz0[i];
            n++;
        }
    }
    if (n == 0 || x >= L_FEM - 2.0 * g_R) {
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
    double mass, xpack0;
    int n_fixed = 0;

    xpack0 = L_FEM - PROXY_OVERLAP_R * R_SPH;
    need_s = (int)floor(PHI_TARGET * (L_BEAM - xpack0) * W_BEAM * H_BEAM /
                        ((4.0 / 3.0) * M_PI * R_SPH * R_SPH * R_SPH) + 0.5) +
             256;
    if (need_s < 4096) need_s = 4096;
    need_b = need_s * 16;
    if (need_b < 65536) need_b = 65536;
    need_n = 20000;
    need_t = NX_FEM * NY * NZ * 6 + 64;

    if (prototype_initialize(need_n, need_t, need_s, need_b) != 0) return -1;
    if (build_t10_fem() != 0) return -2;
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
    printf("[CaseW] FEM fixed nodes=%d\n", n_fixed);

    memset(&cfg, 0, sizeof(cfg));
    cfg.xmin = xpack0;
    cfg.xmax = L_BEAM;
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
    mark_tip();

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

    printf("[CaseW] N=%d n_bond=%d R=%.6g phi=%.4f tip=%d\n",
           sphere_num, bond_num, g_R, prep.phi_solid, g_tip_n);
    printf("[CaseW] scales s_n=%.2f s_s=%.2f s_b=%.2f (frozen B.1)\n",
           S_N, S_S, S_B);
    printf("[CaseW] pack box x=[%.6g,%.6g] overlap into FEM for PROXY\n",
           xpack0, L_BEAM);
    return 0;
}

static void write_wavefront_report(double t_sim, double dt, int steps)
{
    FILE *fp;
    char path[256];
    /* EB flexural prior (design remark only; not a pass gate). */
    const double cg_eb = 2819.0;
    double c_bar = sqrt(E_MAT / RHO_MAT);
    double f0 = 1.0 / TPULSE;
    double lam = cg_eb / f0;
    snprintf(path, sizeof(path), "%s/report/wavefront.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "Case W — Dynamic Wave-Transmission Benchmark\n");
    fprintf(fp, "layout: FEM[0,%.3g] | DEM[%.3g,%.3g] tip pulse on DEM\n",
            L_FEM, L_FEM, L_BEAM);
    fprintf(fp, "T10 NX=%d NY=%d NZ=%d; BPM_PACKED CONTACT PARALLEL_MIN B.1\n",
            NX_FEM, NY, NZ);
    fprintf(fp, "P0=%.6g Tp=%.3e T_sim=%.3e dt=%.3e steps=%d\n",
            P0, TPULSE, t_sim, dt, steps);
    fprintf(fp, "nnode=%d ntet=%d nsphere=%d nbond=%d tip=%d\n",
            node_num, g_ntet10, sphere_num, bond_num, g_tip_n);
    fprintf(fp, "scales s_n=%.2f s_s=%.2f s_b=%.2f\n", S_N, S_S, S_B);
    fprintf(fp, "no bond failure: sig_c=tau_c=0; bond_check_break not called\n");
    fprintf(fp, "EB remark only (not pass gate):\n");
    fprintf(fp, "  c_bar~%.6g  c_g_EB_prior~%.6g  f0=%.6g  lambda~%.6g\n",
            c_bar, cg_eb, f0, lam);
    fprintf(fp, "  L_DEM/lambda~%.3g (separability remark)\n",
            (L_BEAM - L_FEM) / (lam + 1e-30));
    fprintf(fp, "Measure c_g from curve/Uz_xt.csv stations — not EB prior.\n");
    fprintf(fp, "vtk frames=%d\n", g_nvtk);
    fclose(fp);
}

static int run_wave(void)
{
    double dt, t_sim, t_next_csv, t_next_vtk, Fnow;
    int step, k;
    FILE *fp;
    char path[256];

    t_sim = g_smoke ? TSIM_SMOKE : TSIM;
    dt = compute_dt();
    if (dt > 5.0e-8) dt = 5.0e-8;
    if (dt < 1.0e-10) dt = 1.0e-10;
    proto_dt = dt;
    proto_time = 0.0;
    g_nvtk = 0;

    snprintf(path, sizeof(path), "%s/curve/Uz_xt.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (!fp) return -1;
    fprintf(fp, "step,time,Fpulse");
    for (k = 0; k < N_STATION; ++k)
        fprintf(fp, ",uz_x%.3g", g_x_st[k]);
    fprintf(fp, "\n");

    printf("[CaseW] run dt=%.3e T_sim=%.3e smoke=%d DT_VTK=%.3e\n",
           dt, t_sim, g_smoke, DT_VTK);
    dump_vtk(0);
    fprintf(fp, "%d,%.16e,%.16e", 0, 0.0, 0.0);
    for (k = 0; k < N_STATION; ++k)
        fprintf(fp, ",%.16e", sample_uz_at_x(g_x_st[k]));
    fprintf(fp, "\n");
    t_next_csv = DT_OUT;
    t_next_vtk = DT_VTK;

    for (step = 1; step <= STEPS_CAP; ++step) {
        Fnow = pulse_P(proto_time);
        coupling_step(Fnow);
        proto_time += dt;
        if (any_nan()) {
            fclose(fp);
            return -2;
        }
        if (proto_time + 0.5 * dt >= t_next_csv || proto_time >= t_sim) {
            fprintf(fp, "%d,%.16e,%.16e", step, proto_time, pulse_P(proto_time));
            for (k = 0; k < N_STATION; ++k)
                fprintf(fp, ",%.16e", sample_uz_at_x(g_x_st[k]));
            fprintf(fp, "\n");
            fflush(fp);
            t_next_csv += DT_OUT;
            if (step % 5000 == 0 || proto_time >= t_sim)
                printf("[CaseW] step=%d t=%.3e F=%.3e tip_uz=%.3e\n",
                       step, proto_time, Fnow, sample_uz_at_x(1.0));
        }
        if (proto_time + 0.5 * dt >= t_next_vtk || proto_time >= t_sim) {
            dump_vtk(step);
            t_next_vtk += DT_VTK;
        }
        if (proto_time >= t_sim) break;
    }
    fclose(fp);

    /* No .pvd (forbidden). Open Mesh_step_*.vtk / Particle_step_*.vtk series. */
    write_wavefront_report(t_sim, dt, step);
    printf("[CaseW] done steps=%d t=%.3e vtk=%d -> %s\n",
           step, proto_time, g_nvtk, OUT_DIR);
    return 0;
}

int main(int argc, char **argv)
{
    int rc;
    g_smoke = 0;
    if (argc > 1 && strcmp(argv[1], "smoke") == 0) g_smoke = 1;

    ensure_dirs();
    rc = setup_all();
    if (rc != 0) {
        fprintf(stderr, "[CaseW] setup failed rc=%d\n", rc);
        return 1;
    }
    rc = run_wave();
    if (rc != 0) {
        fprintf(stderr, "[CaseW] run failed rc=%d\n", rc);
        return 2;
    }
    fem_t10_free();
    return 0;
}
