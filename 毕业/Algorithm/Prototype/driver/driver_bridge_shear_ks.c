/*
 * Phase V2-Design Track B — Bridge Shear ks (extended Track B, no new identity)
 *
 *   Track B
 *     ├── coarse  Result/BridgeShear_Design
 *     ├── fine    Result/BridgeTopology_Design/TrackB_Fine
 *     ├── univ_sp Result/BridgeTopology_Design/TrackB_Universality_SP  (U1)
 *     └── mech    Result/BridgeTopology_Design/TrackB_Mech  (V2 mechanism; not U1)
 *     └── recheck Result/BridgeTopology_Design/TrackB_Cantilever_Recheck_kn08
 *     └── show    Result/BridgeTopology_Design/TrackB_Cantilever_Final
 *
 * U1 official research question (frozen):
 *   Fix topology & kn_scale; change DEM SPACING.
 *   Does a low-ks/kn optimum interval remain, with similar flexural capacity?
 *   NOT: "prove that 0.02 is universal."
 *
 * U1 design freeze:
 *   SPACING ∈ {0.004,0.005,0.006}, R=SPACING/2; T2; gap; kn_scale=2
 *   ks/kn ∈ {0,0.01,0.02,0.03,0.04}
 *   L1: best ks in ~0.01–0.04 (O(10^-2))
 *   L2: best e still Bridge_VERIFIED-class
 *   KPI: Δe = e(0)-e(best)
 *
 * Usage: proto_btd_b [fine|coarse|univ_sp|mech|recheck|show]   default fine
 * Build: make btd_b
 *
 * mech: freeze T2 / spacing=0.005 / kn_scale=2 / dt / Fz. Scan ks/kn only.
 * recheck: one cantilever point kn_scale=0.8, ks/kn=0.05 vs frozen kn=1 Recheck.
 * show: small-deflection pack, Fz=-1 N; freeze sp=0.005 kn=0.8 ks/kn=0.05.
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
#include "mesh_import.h"
#include "cantilever_mesh.h"
#include "geometry_extractor.h"
#include "geometry_mask.h"
#include "sphere_pack_clip.h"
#include "sphere_proxy_layer.h"
#include "coupling_step.h"
#include "fem_setup.h"
#include "vtk_detail.h"

#define E_MAT      6.0e10
#define NU_MAT     0.20
#define RHO_MAT    2000.0
#define FZ_TIP     (-80.0)
#define T_RAMP     2.0e-3
#define DT         1.0e-7
#define STEPS_MAX  600000
#define SAMPLE_EVERY 2000
#define MIN_STEPS  250000
#define DAMP_PURE  120.0
#define DAMP_SYM   200.0
#define DEM_DAMP   0.95

#define BAND_HALF  CANT_BAND_HALF
#define KN_SCALE   2.0
#define N_LAYER    2

#define RESID_TOL  0.20
#define KE_SE_TOL  0.08
#define E_VERIFY   0.25
#define E_ACCEPT   0.50
#define KS_BAND_LO 0.01
#define KS_BAND_HI 0.04

#define MAX_RUNS   48
#define MAX_BC_NODES 512
#define MAX_KS     16
#define MAX_SP     8
#define OUT_LEN    160
#define MAX_CLINE  256
#define N_ANALYTIC 101
#define MAX_FRAMES 400

#define PHASE_FINE    0
#define PHASE_COARSE  1
#define PHASE_UNIV_SP 2
#define PHASE_MECH    3
#define PHASE_RECHECK 4
#define PHASE_SHOW    5

static char g_out[OUT_LEN];
static int g_phase;
static double g_spacing;
static double g_kn_scale = 2.0;
static double g_Fz_amp = FZ_TIP;
static double *g_x0, *g_y0, *g_z0;
static double *g_sph_z0;
static double g_Fz_now;
static int *g_tet_phys;
static int g_fixed[MAX_BC_NODES], g_tip[MAX_BC_NODES];
static int g_n_fixed, g_n_tip;
static unsigned char *g_is_fixed;
static int g_fr_fem[MAX_FRAMES], g_nfr_fem;
static int g_fr_v2[MAX_FRAMES], g_nfr_v2;
static int g_vtk_quiet;

static int write_vtk_disp_mesh(const char *path);
static int write_vtk_analytic_p(const char *path, double p_now);
static void show_dump_frame(const char *tag, int step, int *acc, int *nacc);
static void write_pvd(const char *rel_pvd, const char *file_prefix,
                      const int *steps, int n);

typedef struct RunRow {
    char id[40];
    double spacing;
    double ks_scale;
    double kn, ks;
    int n_sph, n_bond, n_proxy, n_free;
    int n_ff, n_pf, n_pp;
    double coord_mean;
    double tip, e_tip, resid;
    double pf_fn_sum, ff_fn_sum, max_fn, max_fs;
    double fn_sum, ft_sum;
    double share_pf, share_ff;
    double bridge_rot_proxy;
    double bridge_uz_mean;
    double peak_load;
    double tip_over_pure;
    int steps, pack_valid, ok;
} RunRow;

typedef struct SpSummary {
    double spacing;
    double e0;
    double e_best;
    double delta_e; /* e0 - e_best */
    double best_ks;
    double best_tip;
    int accepted;
    int verified;
    int ks_in_band; /* Level-1 */
    int n_ok;
} SpSummary;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\BridgeTopology_Design mkdir Result\\BridgeTopology_Design");
    if (g_phase == PHASE_UNIV_SP) {
        system("if not exist Result\\BridgeTopology_Design\\TrackB_Universality_SP mkdir Result\\BridgeTopology_Design\\TrackB_Universality_SP");
        system("if not exist Result\\BridgeTopology_Design\\TrackB_Universality_SP\\report mkdir Result\\BridgeTopology_Design\\TrackB_Universality_SP\\report");
        system("if not exist Result\\BridgeTopology_Design\\TrackB_Universality_SP\\curve mkdir Result\\BridgeTopology_Design\\TrackB_Universality_SP\\curve");
    } else if (g_phase == PHASE_MECH) {
        system("if not exist Result\\BridgeTopology_Design\\TrackB_Mech mkdir Result\\BridgeTopology_Design\\TrackB_Mech");
        system("if not exist Result\\BridgeTopology_Design\\TrackB_Mech\\report mkdir Result\\BridgeTopology_Design\\TrackB_Mech\\report");
        system("if not exist Result\\BridgeTopology_Design\\TrackB_Mech\\curve mkdir Result\\BridgeTopology_Design\\TrackB_Mech\\curve");
    } else if (g_phase == PHASE_SHOW) {
        system("if not exist Result\\BridgeTopology_Design\\TrackB_Cantilever_Final mkdir Result\\BridgeTopology_Design\\TrackB_Cantilever_Final");
        system("if not exist Result\\BridgeTopology_Design\\TrackB_Cantilever_Final\\report mkdir Result\\BridgeTopology_Design\\TrackB_Cantilever_Final\\report");
        system("if not exist Result\\BridgeTopology_Design\\TrackB_Cantilever_Final\\curve mkdir Result\\BridgeTopology_Design\\TrackB_Cantilever_Final\\curve");
        system("if not exist Result\\BridgeTopology_Design\\TrackB_Cantilever_Final\\vtk mkdir Result\\BridgeTopology_Design\\TrackB_Cantilever_Final\\vtk");
        system("if not exist Result\\BridgeTopology_Design\\TrackB_Cantilever_Final\\vtk\\series mkdir Result\\BridgeTopology_Design\\TrackB_Cantilever_Final\\vtk\\series");
    } else if (g_phase == PHASE_RECHECK) {
        system("if not exist Result\\BridgeTopology_Design\\TrackB_Cantilever_Recheck_kn08 mkdir Result\\BridgeTopology_Design\\TrackB_Cantilever_Recheck_kn08");
        system("if not exist Result\\BridgeTopology_Design\\TrackB_Cantilever_Recheck_kn08\\report mkdir Result\\BridgeTopology_Design\\TrackB_Cantilever_Recheck_kn08\\report");
        system("if not exist Result\\BridgeTopology_Design\\TrackB_Cantilever_Recheck_kn08\\curve mkdir Result\\BridgeTopology_Design\\TrackB_Cantilever_Recheck_kn08\\curve");
    } else if (g_phase == PHASE_FINE) {
        system("if not exist Result\\BridgeTopology_Design\\TrackB_Fine mkdir Result\\BridgeTopology_Design\\TrackB_Fine");
        system("if not exist Result\\BridgeTopology_Design\\TrackB_Fine\\report mkdir Result\\BridgeTopology_Design\\TrackB_Fine\\report");
        system("if not exist Result\\BridgeTopology_Design\\TrackB_Fine\\curve mkdir Result\\BridgeTopology_Design\\TrackB_Fine\\curve");
    } else {
        system("if not exist Result\\BridgeShear_Design mkdir Result\\BridgeShear_Design");
        system("if not exist Result\\BridgeShear_Design\\report mkdir Result\\BridgeShear_Design\\report");
        system("if not exist Result\\BridgeShear_Design\\curve mkdir Result\\BridgeShear_Design\\curve");
    }
#else
    char cmd[512];
    snprintf(cmd, sizeof(cmd), "mkdir -p %s/report %s/curve", g_out, g_out);
    system(cmd);
#endif
}

static void out_path(char *buf, size_t n, const char *rel)
{
    snprintf(buf, n, "%s/%s", g_out, rel);
}

static int load_mesh(const char *path, const int *fem_ids, int n_ids, int *tet_phys)
{
    int rc, i;
    g_n_fixed = g_n_tip = 0;
    rc = mesh_import_gmsh_with_bc(
        path, fem_ids, n_ids, tet_phys,
        CANT_PHY_FIXED_END, g_fixed, MAX_BC_NODES, &g_n_fixed,
        CANT_PHY_TIP_LOAD, g_tip, MAX_BC_NODES, &g_n_tip);
    if (rc != 0) return rc;
    free(g_is_fixed);
    g_is_fixed = (unsigned char *)calloc((size_t)node_num, 1);
    if (!g_is_fixed) return -1;
    for (i = 0; i < g_n_fixed; ++i)
        if (g_fixed[i] >= 0 && g_fixed[i] < node_num)
            g_is_fixed[g_fixed[i]] = 1;
    printf("[BTD-B] mesh %s nodes=%d tets=%d fixed=%d tip=%d\n",
           path, node_num, tet_num, g_n_fixed, g_n_tip);
    return 0;
}

static void apply_bc(void)
{
    int i;
    fem_clear_bc();
    for (i = 0; i < g_n_fixed; ++i)
        fem_fix_node(g_fixed[i]);
}

static void clear_f(void)
{
    int i;
    for (i = 0; i < node_num; ++i)
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
}

static void tip_load(void)
{
    int i;
    if (g_n_tip <= 0) return;
    for (i = 0; i < g_n_tip; ++i)
        node_fz[g_tip[i]] += g_Fz_now / (double)g_n_tip;
}

static void tip_uz(double *uz)
{
    int i;
    double s = 0;
    if (g_n_tip <= 0) { *uz = 0; return; }
    for (i = 0; i < g_n_tip; ++i)
        s += node_z[g_tip[i]] - g_z0[g_tip[i]];
    *uz = s / (double)g_n_tip;
}

static double max_free_resid(void)
{
    int i;
    double b = 0, f;
    for (i = 0; i < node_num; ++i) {
        if (g_is_fixed && g_is_fixed[i]) continue;
        f = sqrt(node_fx[i]*node_fx[i]+node_fy[i]*node_fy[i]+node_fz[i]*node_fz[i]);
        if (f > b) b = f;
    }
    return b;
}

static void restore_mesh(void)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        node_x[i] = g_x0[i]; node_y[i] = g_y0[i]; node_z[i] = g_z0[i];
        node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
    }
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
        sphere_vx[i] *= a; sphere_vy[i] *= a; sphere_vz[i] *= a;
    }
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

static void capture_sph_z0(void)
{
    int i;
    free(g_sph_z0);
    g_sph_z0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!g_sph_z0) return;
    for (i = 0; i < sphere_num; ++i)
        g_sph_z0[i] = sphere_z[i];
}

static double bridge_rot_proxy(void)
{
    int i, n_up = 0, n_lo = 0, n_free = 0;
    double zmid = 0, sum_up = 0, sum_lo = 0;
    if (!g_sph_z0 || sphere_num <= 0) return 0.0;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        zmid += g_sph_z0[i];
        n_free++;
    }
    if (n_free < 2) return 0.0;
    zmid /= (double)n_free;
    for (i = 0; i < sphere_num; ++i) {
        double uz;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        uz = sphere_z[i] - g_sph_z0[i];
        if (g_sph_z0[i] >= zmid - 1e-15) {
            sum_up += uz; n_up++;
        } else {
            sum_lo += uz; n_lo++;
        }
    }
    if (n_up <= 0 || n_lo <= 0) return 0.0;
    return (sum_up / (double)n_up) - (sum_lo / (double)n_lo);
}

static double bridge_uz_mean(void)
{
    int i, n_free = 0;
    double s = 0.0;
    if (!g_sph_z0 || sphere_num <= 0) return 0.0;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        s += sphere_z[i] - g_sph_z0[i];
        n_free++;
    }
    return (n_free > 0) ? (s / (double)n_free) : 0.0;
}

static void bridge_load_path(double *pf_sum, double *ff_sum, double *max_fn,
                             double *max_fs, double *ft_sum,
                             int *n_pf, int *n_ff, int *n_pp)
{
    int b;
    *pf_sum = *ff_sum = *max_fn = *max_fs = 0.0;
    *ft_sum = 0.0;
    *n_pf = *n_ff = *n_pp = 0;
    for (b = 0; b < bond_num; ++b) {
        int a, c, ma, mb;
        double fn, fs;
        int is_pf, is_ff;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        ma = sphere_motion_mode[a];
        mb = sphere_motion_mode[c];
        fn = fabs(bond_fn[b]);
        fs = fabs(bond_fs[b]);
        if (fn > *max_fn) *max_fn = fn;
        if (fs > *max_fs) *max_fs = fs;
        is_pf = ((ma == MOTION_PROXY && mb == MOTION_FREE) ||
                 (ma == MOTION_FREE && mb == MOTION_PROXY));
        is_ff = (ma == MOTION_FREE && mb == MOTION_FREE);
        if (is_pf) {
            *pf_sum += fn; (*n_pf)++;
            *ft_sum += fs;
        } else if (is_ff) {
            *ff_sum += fn; (*n_ff)++;
            *ft_sum += fs;
        } else if (ma == MOTION_PROXY && mb == MOTION_PROXY) {
            (*n_pp)++;
        }
    }
}

static double mean_coord_free(void)
{
    int i, b, n_free = 0;
    double sum_deg = 0.0;
    int *deg;
    if (sphere_num <= 0) return 0.0;
    deg = (int *)calloc((size_t)sphere_num, sizeof(int));
    if (!deg) return 0.0;
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
        deg[a]++; deg[c]++;
    }
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        sum_deg += (double)deg[i];
        n_free++;
    }
    free(deg);
    return (n_free > 0) ? (sum_deg / (double)n_free) : 0.0;
}

static int generate_section_T2(const PackingBox *box, double mass)
{
    double R = 0.5 * g_spacing, sp = g_spacing;
    double xmin, xmax, x;
    double y0, y1, z0, z1;
    int count = 0, iy, iz;
    double yc[2], zc[2];

    if (!box || mass <= 0.0 || g_spacing <= 0.0) return -1;
    xmin = box->xmin + R;
    xmax = box->xmax - R;
    if (xmax < xmin - 1e-18) return -1;
    y0 = box->ymin + R; y1 = box->ymax - R;
    z0 = box->zmin + R; z1 = box->zmax - R;
    yc[0] = y0; yc[1] = y1;
    zc[0] = z0; zc[1] = z1;

    sphere_num = 0;
    for (x = xmin; x <= xmax + 1e-12; x += sp) {
        for (iy = 0; iy < 2; ++iy) {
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
    }
    sphere_num = count;
    printf("[BTD-B] T2 pack sp=%.4g R=%.4g n_gen=%d\n", sp, R, sphere_num);
    return (sphere_num > 0) ? 0 : -1;
}

static int geom_prepart_tet_ok(int *n_tet_gap)
{
    int t;
    const double lo = CANT_GAP_XMIN + 1e-9;
    const double hi = CANT_GAP_XMAX - 1e-9;
    *n_tet_gap = 0;
    for (t = 0; t < tet_num; ++t) {
        double cx = 0.25 * (node_x[tet_node1[t]] + node_x[tet_node2[t]] +
                            node_x[tet_node3[t]] + node_x[tet_node4[t]]);
        if (cx > lo && cx < hi) (*n_tet_gap)++;
    }
    return (*n_tet_gap == 0) ? 1 : 0;
}

static int run_pure(double *tip_out, int *steps_out)
{
    int step, settle = 0;
    double ke = 0, se = 0, kep = 0, resid, tip = 0;
    fem_set_material(E_MAT, NU_MAT, RHO_MAT);
    fem_set_damping(DAMP_PURE);
    if (fem_setup_from_current_mesh() != 0) return 0;
    apply_bc();
    proto_dt = DT;
    proto_time = 0;
    g_Fz_now = 0;
    if (g_phase == PHASE_SHOW)
        show_dump_frame("fem", 0, g_fr_fem, &g_nfr_fem);
    for (step = 0; step <= STEPS_MAX; ++step) {
        g_Fz_now = (proto_time < T_RAMP) ? g_Fz_amp * (proto_time / T_RAMP) : g_Fz_amp;
        clear_f(); tip_load(); fem_step();
        if (any_nan()) return 0;
        if (proto_time > T_RAMP) {
            fem_compute_energies(&ke, &se);
            if (ke < kep && kep > 1e-14) zero_vel();
            kep = ke;
        }
        if (step % SAMPLE_EVERY == 0) {
            resid = max_free_resid() / (fabs(g_Fz_amp) + 1e-30);
            fem_compute_energies(&ke, &se);
            if (proto_time > T_RAMP && resid < RESID_TOL && se > 0 &&
                ke < se * KE_SE_TOL + 1e-12) settle++;
            else settle = 0;
            if (settle >= 10) break;
        }
        if (g_phase == PHASE_SHOW && step > 0 && step % SAMPLE_EVERY == 0)
            show_dump_frame("fem", step, g_fr_fem, &g_nfr_fem);
        proto_time += DT;
    }
    if (g_phase == PHASE_SHOW && (step % SAMPLE_EVERY != 0 || step == 0))
        show_dump_frame("fem", step, g_fr_fem, &g_nfr_fem);
    tip_uz(&tip);
    *tip_out = tip;
    *steps_out = step;
    return 1;
}

static int setup_bridge(double ks_scale, int *n_proxy_out, int *n_free_out)
{
    GeometryExtractConfig gcfg;
    ProtoGeometryContext gctx;
    GeometryMask mask;
    PackingBox box;
    ParticlePackReport prep;
    double sp = g_spacing;
    double R = 0.5 * sp;
    double mass = RHO_MAT * sp * sp * sp;
    double iface = 0.5 * sp;
    double shell = sp;
    double kn_abs = g_kn_scale * (E_MAT * sp);
    double ks_abs = ks_scale * kn_abs;
    int n_proxy = 0, n_free = 0, n_orph = 0, counts[4], b;

    restore_mesh();
    sphere_num = 0;
    bond_num = 0;

    memset(&gcfg, 0, sizeof(gcfg));
    gcfg.tet_physical_id = g_tet_phys;
    gcfg.shape = GEOM_SHAPE_BOX;
    gcfg.plate_source = GEOM_PLATE_FROM_SPECIMEN_EXTENT;

    if (geometry_extract_from_mesh(&gcfg, &gctx) != 0 ||
        geometry_packing_box(&gctx, &box) != 0 ||
        geometry_mask_box_strip(&gctx, BAND_HALF, iface, 1.0, 0.0, &mask) != 0 ||
        generate_section_T2(&box, mass) != 0 ||
        sphere_clip_to_geometry(&gctx) != 0 ||
        sphere_clip_to_mask(&mask, (1 << GEOM_ZONE_DEM) | (1 << GEOM_ZONE_INTERFACE)) != 0)
        return -1;

    particle_pack_verify(&prep, 1e-12);
    sphere_mask_zone_census(&mask, counts);
    if (prep.overlap_pairs != 0 || counts[GEOM_ZONE_DEM] <= 0) return -2;

    if (sphere_find_host_tet() != 0 ||
        sphere_apply_proxy_layer_from_mask(&mask, shell, &n_proxy, &n_free, &n_orph) != 0)
        return -3;
    if (n_proxy <= 0 || n_free <= 0) return -4;

    proto_sphere_radius = R;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1e-9 * R + 1e-12;
    proto_bond_rcut = sp * 1.42;
    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) return -5;
    if (bond_num <= 0) return -7;

    for (b = 0; b < bond_num; ++b) {
        bond_kn[b] = kn_abs;
        bond_ks[b] = ks_abs;
    }

    fem_set_material(E_MAT, NU_MAT, RHO_MAT);
    fem_set_damping(DAMP_SYM);
    if (fem_setup_from_current_mesh() != 0) return -6;
    restore_mesh();
    apply_bc();
    if (n_proxy_out) *n_proxy_out = n_proxy;
    if (n_free_out) *n_free_out = n_free;
    return 0;
}

static int run_bridge(double ks_scale, RunRow *row)
{
    CouplingWallOps wall;
    int step, tip_stable = 0, rc, n_px = 0, n_fr = 0;
    double ke = 0, se = 0, kep = 0, resid = 1e9, tip = 0, tip_prev = 0;
    double pf_s, ff_s, max_fn, max_fs, ft_s;
    int n_pf, n_ff, n_pp;
    double kn_abs = g_kn_scale * (E_MAT * g_spacing);

    memset(row, 0, sizeof(*row));
    row->spacing = g_spacing;
    row->ks_scale = ks_scale;
    row->kn = kn_abs;
    row->ks = ks_scale * kn_abs;

    rc = setup_bridge(ks_scale, &n_px, &n_fr);
    if (rc != 0) {
        fprintf(stderr, "[BTD-B] setup fail rc=%d sp=%.4g ks_scale=%.3g\n",
                rc, g_spacing, ks_scale);
        return 0;
    }
    capture_sph_z0();
    row->n_sph = sphere_num;
    row->n_bond = bond_num;
    row->n_proxy = n_px;
    row->n_free = n_fr;
    row->coord_mean = mean_coord_free();
    row->pack_valid = (bond_num > 0 && n_fr > 0) ? 1 : 0;

    memset(&wall, 0, sizeof(wall));
    wall.apply_fem = tip_load;
    coupling_set_time_mode(COUPLING_TIME_SYNC);
    proto_dt = DT;
    proto_time = 0;
    g_Fz_now = 0;
    row->peak_load = 0.0;
    if (g_phase == PHASE_SHOW)
        show_dump_frame("v2", 0, g_fr_v2, &g_nfr_v2);

    for (step = 0; step <= STEPS_MAX; ++step) {
        g_Fz_now = (proto_time < T_RAMP) ? g_Fz_amp * (proto_time / T_RAMP) : g_Fz_amp;
        if (fabs(g_Fz_now) > row->peak_load) row->peak_load = fabs(g_Fz_now);
        coupling_step(&wall, dem_damp, DEM_DAMP);
        if (any_nan()) return 0;
        resid = max_free_resid() / (fabs(g_Fz_amp) + 1e-30);
        if (proto_time > T_RAMP) {
            fem_compute_energies(&ke, &se);
            if (ke < kep && kep > 1e-12) zero_vel();
            kep = ke;
        }
        proto_time += DT;
        if (step % SAMPLE_EVERY == 0) {
            tip_uz(&tip);
            fem_compute_energies(&ke, &se);
            if (step > MIN_STEPS && proto_time > 3.0 * T_RAMP &&
                resid < RESID_TOL && se > 0 && ke < se * KE_SE_TOL + 1e-12) {
                double d = fabs(tip - tip_prev) / (fabs(tip) > 1e-12 ? fabs(tip) : 1.0);
                if (d < 0.005) tip_stable++;
                else tip_stable = 0;
                if (tip_stable >= 8) break;
            } else tip_stable = 0;
            tip_prev = tip;
        }
        if (g_phase == PHASE_SHOW && step > 0 && step % SAMPLE_EVERY == 0)
            show_dump_frame("v2", step, g_fr_v2, &g_nfr_v2);
    }
    if (g_phase == PHASE_SHOW && (step % SAMPLE_EVERY != 0 || step == 0))
        show_dump_frame("v2", step, g_fr_v2, &g_nfr_v2);

    tip_uz(&tip);
    bridge_load_path(&pf_s, &ff_s, &max_fn, &max_fs, &ft_s, &n_pf, &n_ff, &n_pp);
    row->tip = tip;
    row->resid = resid;
    row->steps = step;
    row->pf_fn_sum = pf_s;
    row->ff_fn_sum = ff_s;
    row->fn_sum = pf_s + ff_s;
    row->ft_sum = ft_s;
    row->max_fn = max_fn;
    row->max_fs = max_fs;
    row->n_pf = n_pf;
    row->n_ff = n_ff;
    row->n_pp = n_pp;
    {
        double tot = pf_s + ff_s;
        row->share_pf = (tot > 1e-30) ? pf_s / tot : 0.0;
        row->share_ff = (tot > 1e-30) ? ff_s / tot : 0.0;
    }
    row->coord_mean = mean_coord_free();
    row->bridge_rot_proxy = bridge_rot_proxy();
    row->bridge_uz_mean = bridge_uz_mean();
    row->ok = (isfinite(tip) && row->pack_valid && n_ff > 0) ? 1 : 0;
    return 1;
}

static double etip(double tip, double tip_pure)
{
    if (fabs(tip_pure) < 1e-18) return 0.0;
    return fabs(tip - tip_pure) / fabs(tip_pure);
}

static double beam_I(void)
{
    return CANT_W_BEAM * CANT_H_BEAM * CANT_H_BEAM * CANT_H_BEAM / 12.0;
}

static double w_exact_p(double x, double P)
{
    double L = CANT_L_BEAM;
    double EI = E_MAT * beam_I();
    return P * x * x * (3.0 * L - x) / (6.0 * EI);
}

static double w_exact(double x)
{
    return w_exact_p(x, g_Fz_amp);
}

static int cmp_dbl(const void *a, const void *b)
{
    double da = *(const double *)a;
    double db = *(const double *)b;
    if (da < db) return -1;
    if (da > db) return 1;
    return 0;
}

static int sample_centerline(double *xs, double *ws, int *n_out)
{
    int i, j, n = 0;
    double *tmp;
    int *cnt;
    if (node_num <= 0 || !g_x0 || !g_z0) {
        *n_out = 0;
        return 0;
    }
    tmp = (double *)malloc(sizeof(double) * (size_t)node_num);
    if (!tmp) { *n_out = 0; return 0; }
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
    if (!cnt) { *n_out = 0; return 0; }
    for (i = 0; i < node_num; ++i) {
        for (j = 0; j < n; ++j) {
            if (fabs(g_x0[i] - xs[j]) <= 1e-9) {
                ws[j] += node_z[i] - g_z0[i];
                cnt[j]++;
                break;
            }
        }
    }
    for (j = 0; j < n; ++j)
        if (cnt[j] > 0) ws[j] /= (double)cnt[j];
    free(cnt);
    *n_out = n;
    return n;
}

static int interp_w(const double *xs, const double *ws, int n, double x, double *out)
{
    int i;
    if (n <= 0 || !xs || !ws || !out) return 0;
    if (x > CANT_GAP_XMIN + 1e-9 && x < CANT_GAP_XMAX - 1e-9) return 0;
    if (x < xs[0] - 1e-8 || x > xs[n - 1] + 1e-8) return 0;
    for (i = 0; i < n - 1; ++i) {
        if (x + 1e-12 < xs[i] || x - 1e-12 > xs[i + 1]) continue;
        if (xs[i] < CANT_GAP_XMIN + 1e-9 && xs[i + 1] > CANT_GAP_XMAX - 1e-9)
            return 0;
        {
            double dx = xs[i + 1] - xs[i];
            if (fabs(dx) < 1e-18) *out = ws[i];
            else *out = ws[i] + (ws[i + 1] - ws[i]) * (x - xs[i]) / dx;
        }
        return 1;
    }
    if (fabs(x - xs[n - 1]) <= 1e-8) { *out = ws[n - 1]; return 1; }
    return 0;
}

static int write_vtk_disp_mesh(const char *path)
{
    FILE *fp;
    int i;
    if (!path || !g_x0 || !g_y0 || !g_z0) return -1;
    fp = fopen(path, "w");
    if (!fp) return -1;
    fprintf(fp, "# vtk DataFile Version 3.0\n");
    fprintf(fp, "Cantilever displacement (rest + VECTORS displacement)\n");
    fprintf(fp, "ASCII\n");
    fprintf(fp, "DATASET UNSTRUCTURED_GRID\n");
    fprintf(fp, "POINTS %d double\n", node_num);
    for (i = 0; i < node_num; ++i)
        fprintf(fp, "%.8e %.8e %.8e\n", g_x0[i], g_y0[i], g_z0[i]);
    fprintf(fp, "CELLS %d %d\n", tet_num, tet_num * 5);
    for (i = 0; i < tet_num; ++i)
        fprintf(fp, "4 %d %d %d %d\n",
                tet_node1[i], tet_node2[i], tet_node3[i], tet_node4[i]);
    fprintf(fp, "CELL_TYPES %d\n", tet_num);
    for (i = 0; i < tet_num; ++i)
        fprintf(fp, "10\n");
    fprintf(fp, "POINT_DATA %d\n", node_num);
    fprintf(fp, "VECTORS displacement double\n");
    for (i = 0; i < node_num; ++i)
        fprintf(fp, "%.8e %.8e %.8e\n",
                node_x[i] - g_x0[i], node_y[i] - g_y0[i], node_z[i] - g_z0[i]);
    fprintf(fp, "SCALARS uz double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < node_num; ++i)
        fprintf(fp, "%.8e\n", node_z[i] - g_z0[i]);
    fclose(fp);
    if (!g_vtk_quiet)
        printf("[VTK] wrote %s\n", path);
    return 0;
}

static int write_vtk_analytic_p(const char *path, double p_now)
{
    FILE *fp;
    int i, n = N_ANALYTIC;
    double L = CANT_L_BEAM, x, w;
    if (!path) return -1;
    fp = fopen(path, "w");
    if (!fp) return -1;
    fprintf(fp, "# vtk DataFile Version 3.0\n");
    fprintf(fp, "Cantilever EB analytic polyline\n");
    fprintf(fp, "ASCII\n");
    fprintf(fp, "DATASET POLYDATA\n");
    fprintf(fp, "POINTS %d double\n", n);
    for (i = 0; i < n; ++i) {
        x = L * (double)i / (double)(n - 1);
        fprintf(fp, "%.8e %.8e %.8e\n", x, 0.0, 0.0);
    }
    fprintf(fp, "LINES 1 %d\n", n + 1);
    fprintf(fp, "%d", n);
    for (i = 0; i < n; ++i)
        fprintf(fp, " %d", i);
    fprintf(fp, "\n");
    fprintf(fp, "POINT_DATA %d\n", n);
    fprintf(fp, "VECTORS displacement double\n");
    for (i = 0; i < n; ++i) {
        x = L * (double)i / (double)(n - 1);
        w = w_exact_p(x, p_now);
        fprintf(fp, "%.8e %.8e %.8e\n", 0.0, 0.0, w);
    }
    fprintf(fp, "SCALARS uz double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < n; ++i) {
        x = L * (double)i / (double)(n - 1);
        fprintf(fp, "%.8e\n", w_exact_p(x, p_now));
    }
    fclose(fp);
    if (!g_vtk_quiet)
        printf("[VTK] wrote %s\n", path);
    return 0;
}

static int write_vtk_analytic(const char *path)
{
    return write_vtk_analytic_p(path, g_Fz_amp);
}

static void show_dump_frame(const char *tag, int step, int *acc, int *nacc)
{
    char rel_m[96], rel_a[96], pm[256], pa[256];
    int prev_q;
    if (g_phase != PHASE_SHOW || !tag || !acc || !nacc) return;
    if (*nacc > 0 && acc[*nacc - 1] == step) return;
    if (*nacc >= MAX_FRAMES) return;
    acc[(*nacc)++] = step;
    snprintf(rel_m, sizeof(rel_m), "vtk/series/%s_step_%06d.vtk", tag, step);
    snprintf(rel_a, sizeof(rel_a), "vtk/series/analytic_%s_step_%06d.vtk",
             tag, step);
    out_path(pm, sizeof(pm), rel_m);
    out_path(pa, sizeof(pa), rel_a);
    prev_q = g_vtk_quiet;
    g_vtk_quiet = 1;
    write_vtk_disp_mesh(pm);
    write_vtk_analytic_p(pa, g_Fz_now);
    g_vtk_quiet = prev_q;
    if (step == 0 || step % 20000 == 0)
        printf("[SHOW] series %s step=%d n=%d\n", tag, step, *nacc);
}

static void write_pvd(const char *rel_pvd, const char *file_prefix,
                      const int *steps, int n)
{
    char path[256];
    FILE *fp;
    int i;
    if (n <= 0) return;
    out_path(path, sizeof(path), rel_pvd);
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "<?xml version=\"1.0\"?>\n");
    fprintf(fp, "<VTKFile type=\"Collection\" version=\"0.1\" "
            "byte_order=\"LittleEndian\">\n");
    fprintf(fp, "  <Collection>\n");
    for (i = 0; i < n; ++i)
        fprintf(fp, "    <DataSet timestep=\"%.8e\" group=\"\" part=\"0\" "
                "file=\"%s_step_%06d.vtk\"/>\n",
                (double)steps[i] * DT, file_prefix, steps[i]);
    fprintf(fp, "  </Collection>\n</VTKFile>\n");
    fclose(fp);
    printf("[VTK] wrote %s frames=%d\n", path, n);
}

static void write_show_csvs(const double *xs_f, const double *ws_f, int nf,
                            const double *xs_v, const double *ws_v, int nv,
                            double tip_fem, double tip_v2)
{
    char path[256];
    FILE *fp;
    int i, n;
    double L = CANT_L_BEAM, A, I, EI, wtip, x, we;
    double sse_f = 0, sse_v = 0, maxr_f = 0, maxr_v = 0;
    int nf_m = 0, nv_m = 0;
    double floor_w;

    A = CANT_W_BEAM * CANT_H_BEAM;
    I = beam_I();
    EI = E_MAT * I;
    wtip = w_exact(L);
    floor_w = 0.01 * fabs(wtip) + 1e-18;

    out_path(path, sizeof(path), "curve/cantilever_analytic.csv");
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "x,w_exact\n");
        for (i = 0; i < N_ANALYTIC; ++i) {
            x = L * (double)i / (double)(N_ANALYTIC - 1);
            fprintf(fp, "%.16e,%.16e\n", x, w_exact(x));
        }
        fclose(fp);
    }

    out_path(path, sizeof(path), "curve/cantilever_compare.csv");
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "x,w_exact,w_fem,w_v2,err_fem,err_v2\n");
        n = nf;
        for (i = 0; i < n; ++i) {
            double wf, wv = 0, has_v;
            x = xs_f[i];
            we = w_exact(x);
            wf = ws_f[i];
            has_v = interp_w(xs_v, ws_v, nv, x, &wv);
            if (has_v)
                fprintf(fp, "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e\n",
                        x, we, wf, wv, wf - we, wv - we);
            else
                fprintf(fp, "%.16e,%.16e,%.16e,,%.16e,\n",
                        x, we, wf, wf - we);
            sse_f += (wf - we) * (wf - we);
            nf_m++;
            if (fabs(we) > floor_w) {
                double r = fabs(wf - we) / fabs(we);
                if (r > maxr_f) maxr_f = r;
            }
            if (has_v) {
                sse_v += (wv - we) * (wv - we);
                nv_m++;
                if (fabs(we) > floor_w) {
                    double r = fabs(wv - we) / fabs(we);
                    if (r > maxr_v) maxr_v = r;
                }
            }
        }
        fclose(fp);
    }

    out_path(path, sizeof(path), "report/report.txt");
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "phase=show COMPLETE=YES\n");
        fprintf(fp, "L=%.16e W=%.16e H=%.16e\n", L, CANT_W_BEAM, CANT_H_BEAM);
        fprintf(fp, "A=%.16e I=%.16e E=%.16e P=%.16e\n", A, I, E_MAT, g_Fz_amp);
        fprintf(fp, "EI=%.16e w_tip_EB=%.16e delta_over_L=%.16e\n",
                EI, wtip, fabs(wtip) / L);
        fprintf(fp, "V2 sp=0.005 kn_scale=0.8 ks/kn=0.05\n");
        fprintf(fp, "tip_fem=%.16e tip_v2=%.16e\n", tip_fem, tip_v2);
        fprintf(fp, "err_tip_fem=%.16e err_tip_v2=%.16e\n",
                fabs(tip_fem - wtip) / (fabs(wtip) + 1e-30),
                fabs(tip_v2 - wtip) / (fabs(wtip) + 1e-30));
        fprintf(fp, "rmse_fem=%.16e rmse_v2=%.16e\n",
                (nf_m > 0) ? sqrt(sse_f / (double)nf_m) : 0.0,
                (nv_m > 0) ? sqrt(sse_v / (double)nv_m) : 0.0);
        fprintf(fp, "max_rel_fem=%.16e max_rel_v2=%.16e\n", maxr_f, maxr_v);
        fclose(fp);
    }

    out_path(path, sizeof(path), "report/gates.csv");
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "gate,result\n");
        fprintf(fp, "phase,show\n");
        fprintf(fp, "P,%.16e\n", g_Fz_amp);
        fprintf(fp, "w_tip_EB,%.16e\n", wtip);
        fprintf(fp, "tip_fem,%.16e\n", tip_fem);
        fprintf(fp, "tip_v2,%.16e\n", tip_v2);
        fprintf(fp, "err_tip_fem,%.16e\n",
                fabs(tip_fem - wtip) / (fabs(wtip) + 1e-30));
        fprintf(fp, "err_tip_v2,%.16e\n",
                fabs(tip_v2 - wtip) / (fabs(wtip) + 1e-30));
        fprintf(fp, "rmse_fem,%.16e\n",
                (nf_m > 0) ? sqrt(sse_f / (double)nf_m) : 0.0);
        fprintf(fp, "rmse_v2,%.16e\n",
                (nv_m > 0) ? sqrt(sse_v / (double)nv_m) : 0.0);
        fprintf(fp, "max_rel_fem,%.16e\n", maxr_f);
        fprintf(fp, "max_rel_v2,%.16e\n", maxr_v);
        fprintf(fp, "kn_scale,0.8\n");
        fprintf(fp, "ks_over_kn,0.05\n");
        fprintf(fp, "spacing,0.005\n");
        fclose(fp);
    }

    out_path(path, sizeof(path), "report/BTD_B_Report.md");
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "# Cantilever small-deflection show\n\n");
        fprintf(fp, "P=%.4g N  w(L)_EB=%.6e  d/L=%.4f%%\n\n",
                g_Fz_amp, wtip, 100.0 * fabs(wtip) / L);
        fprintf(fp, "| | tip | err_tip | RMSE | max_rel |\n");
        fprintf(fp, "|---|---:|---:|---:|---:|\n");
        fprintf(fp, "| EB | %.6e | 0 | 0 | 0 |\n", wtip);
        fprintf(fp, "| FEM | %.6e | %.4f | %.6e | %.4f |\n",
                tip_fem, fabs(tip_fem - wtip) / (fabs(wtip) + 1e-30),
                (nf_m > 0) ? sqrt(sse_f / (double)nf_m) : 0.0, maxr_f);
        fprintf(fp, "| V2 | %.6e | %.4f | %.6e | %.4f |\n",
                tip_v2, fabs(tip_v2 - wtip) / (fabs(wtip) + 1e-30),
                (nv_m > 0) ? sqrt(sse_v / (double)nv_m) : 0.0, maxr_v);
        fclose(fp);
    }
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

static const char *phase_name(void)
{
    if (g_phase == PHASE_UNIV_SP) return "univ_sp";
    if (g_phase == PHASE_MECH) return "mech";
    if (g_phase == PHASE_RECHECK) return "recheck";
    if (g_phase == PHASE_SHOW) return "show";
    if (g_phase == PHASE_COARSE) return "coarse";
    return "fine";
}

int main(int argc, char **argv)
{
    RunRow rows[MAX_RUNS];
    SpSummary sums[MAX_SP];
    int nrun = 0, i, j, pure_steps = 0, n_ks = 0, n_sp = 0;
    double tip_pure = 0;
    double ks_scales[MAX_KS];
    double spacings[MAX_SP];
    int n_tet_gap = 0, n_ok_total = 0, n_target = 0;
    int campaign_complete = 0;
    int l1_pass = 0, l2_pass = 0, n_sum = 0;
    char pathbuf[256];
    FILE *csv, *gates, *rep, *curve, *sumf;
    int mech_nm = 0, mech_idx[MAX_KS], mech_npair = 0;
    int mech_ft_up = 0, mech_kappa_up = 0, mech_e_down = 0;
    int mech_uz_down = 0, mech_rot_down = 0;
    int mech_ks0_ft0 = 0, mech_first = 0;
    double mech_kappa[MAX_KS];
    const char *mech_verdict = "NA";

    double xs_fem[MAX_CLINE], ws_fem[MAX_CLINE];
    double xs_v2[MAX_CLINE], ws_v2[MAX_CLINE];
    int n_fem_cl = 0, n_v2_cl = 0;
    double tip_v2 = 0;

    g_phase = PHASE_FINE;
    g_Fz_amp = FZ_TIP;
    if (argc >= 2) {
        if (strcmp(argv[1], "coarse") == 0) g_phase = PHASE_COARSE;
        else if (strcmp(argv[1], "fine") == 0) g_phase = PHASE_FINE;
        else if (strcmp(argv[1], "univ_sp") == 0 ||
                 strcmp(argv[1], "universality_sp") == 0)
            g_phase = PHASE_UNIV_SP;
        else if (strcmp(argv[1], "mech") == 0) g_phase = PHASE_MECH;
        else if (strcmp(argv[1], "recheck") == 0) g_phase = PHASE_RECHECK;
        else if (strcmp(argv[1], "show") == 0) g_phase = PHASE_SHOW;
    }

    g_kn_scale = 2.0;
    if (g_phase == PHASE_UNIV_SP) {
        snprintf(g_out, sizeof(g_out),
                 "Result/BridgeTopology_Design/TrackB_Universality_SP");
        spacings[0] = 0.004; spacings[1] = 0.005; spacings[2] = 0.006;
        n_sp = 3;
        ks_scales[0] = 0.0; ks_scales[1] = 0.01; ks_scales[2] = 0.02;
        ks_scales[3] = 0.03; ks_scales[4] = 0.04;
        n_ks = 5;
        g_spacing = 0.005;
    } else if (g_phase == PHASE_MECH) {
        snprintf(g_out, sizeof(g_out), "Result/BridgeTopology_Design/TrackB_Mech");
        {
            double m[] = {0.0, 0.05, 0.1, 0.2, 0.5, 1.0};
            n_ks = 6;
            for (i = 0; i < n_ks; ++i) ks_scales[i] = m[i];
        }
        spacings[0] = 0.005; n_sp = 1;
        g_spacing = 0.005;
    } else if (g_phase == PHASE_RECHECK) {
        snprintf(g_out, sizeof(g_out),
                 "Result/BridgeTopology_Design/TrackB_Cantilever_Recheck_kn08");
        ks_scales[0] = 0.05;
        n_ks = 1;
        spacings[0] = 0.005; n_sp = 1;
        g_spacing = 0.005;
        g_kn_scale = 0.8;
    } else if (g_phase == PHASE_SHOW) {
        snprintf(g_out, sizeof(g_out),
                 "Result/BridgeTopology_Design/TrackB_Cantilever_Final");
        ks_scales[0] = 0.05;
        n_ks = 1;
        spacings[0] = 0.005; n_sp = 1;
        g_spacing = 0.005;
        g_kn_scale = 0.8;
        g_Fz_amp = -1.0;
    } else if (g_phase == PHASE_FINE) {
        snprintf(g_out, sizeof(g_out), "Result/BridgeTopology_Design/TrackB_Fine");
        {
            double f[] = {0.0, 0.02, 0.05, 0.08, 0.12, 0.16, 0.20, 0.25};
            n_ks = 8;
            for (i = 0; i < n_ks; ++i) ks_scales[i] = f[i];
        }
        spacings[0] = 0.005; n_sp = 1;
        g_spacing = 0.005;
    } else {
        snprintf(g_out, sizeof(g_out), "Result/BridgeShear_Design");
        {
            double c[] = {0.0, 0.25, 0.5, 1.0, 2.0};
            n_ks = 5;
            for (i = 0; i < n_ks; ++i) ks_scales[i] = c[i];
        }
        spacings[0] = 0.005; n_sp = 1;
        g_spacing = 0.005;
    }
    n_target = n_sp * n_ks;

    printf("[BTD-B] Track B | phase=%s | T2 kn_scale=%.1f\n",
           phase_name(), g_kn_scale);
    printf("[BTD-B] OUT=%s\n", g_out);
    if (g_phase == PHASE_UNIV_SP)
        printf("[BTD-B] U1 SPACING extrap; L1 best_ks band [%.2f,%.2f]; "
               "L2 VERIFY e<=%.2f\n", KS_BAND_LO, KS_BAND_HI, E_VERIFY);
    if (g_phase == PHASE_MECH)
        printf("[BTD-B] mech freeze T2 sp=0.005 kn_scale=2; ks scan only; "
               "no U1 / no kn retune / no V1 5.9%%\n");
    if (g_phase == PHASE_RECHECK)
        printf("[BTD-B] recheck kn_scale=0.8 ks/kn=0.05 vs kn=1 Recheck; "
               "no scan / no U1 / no C2B\n");
    if (g_phase == PHASE_SHOW) {
        double A = CANT_W_BEAM * CANT_H_BEAM;
        double I = beam_I();
        double EI = E_MAT * I;
        double wt = w_exact(CANT_L_BEAM);
        printf("[SHOW] L=%.6e W=%.6e H=%.6e\n",
               CANT_L_BEAM, CANT_W_BEAM, CANT_H_BEAM);
        printf("[SHOW] A=%.6e I=%.6e E=%.6e P=%.6e\n", A, I, E_MAT, g_Fz_amp);
        printf("[SHOW] EI=%.6e w_tip_EB=%.6e delta/L=%.6e\n",
               EI, wt, fabs(wt) / CANT_L_BEAM);
        printf("[SHOW] V2 freeze sp=0.005 kn_scale=0.8 ks/kn=0.05; no scan\n");
    }
    printf("[BTD-B] never C0_VERIFIED\n");
    ensure_dirs();

    if (prototype_initialize(8192, 16384, 16384, 131072) != 0) return 1;

    {
        static const int SOLID[1] = { CANT_PHY_SPECIMEN };
        int *tmp = (int *)malloc(sizeof(int) * 16384);
        if (!tmp) { prototype_finalize(); return 1; }
        if (load_mesh(CANTILEVER_MSH_SOLID_PATH, SOLID, 1, tmp) != 0) {
            free(tmp); prototype_finalize(); return 1;
        }
        free(tmp);
    }
    capture_x0();
    if (!run_pure(&tip_pure, &pure_steps)) {
        fprintf(stderr, "[BTD-B] pure FEM failed\n");
        free(g_x0); free(g_y0); free(g_z0); free(g_is_fixed);
        prototype_finalize();
        return 1;
    }
    {
        RunRow *r = &rows[nrun++];
        memset(r, 0, sizeof(*r));
        snprintf(r->id, sizeof(r->id), "pure_solid");
        r->tip = tip_pure;
        r->ok = 1;
        r->pack_valid = 1;
        r->steps = pure_steps;
        r->tip_over_pure = 1.0;
        r->spacing = 0.0;
    }
    printf("[BTD-B] tip_pure=%.6e steps=%d\n", tip_pure, pure_steps);
    if (g_phase == PHASE_SHOW) {
        sample_centerline(xs_fem, ws_fem, &n_fem_cl);
        out_path(pathbuf, sizeof(pathbuf), "vtk/cantilever_fem.vtk");
        write_vtk_disp_mesh(pathbuf);
        write_pvd("vtk/series/fem.pvd", "fem", g_fr_fem, g_nfr_fem);
        write_pvd("vtk/series/analytic_fem.pvd", "analytic_fem",
                  g_fr_fem, g_nfr_fem);
        printf("[SHOW] FEM series frames=%d\n", g_nfr_fem);
    }

    free(g_x0); free(g_y0); free(g_z0);
    g_x0 = g_y0 = g_z0 = NULL;
    sphere_num = bond_num = 0;
    {
        static const int GAP[2] = {
            CANT_PHY_SPECIMEN_LEFT, CANT_PHY_SPECIMEN_RIGHT
        };
        int *tmp = (int *)malloc(sizeof(int) * 16384);
        if (!tmp) { free(g_is_fixed); prototype_finalize(); return 1; }
        if (load_mesh(CANTILEVER_MSH_PATH, GAP, 2, tmp) != 0) {
            free(tmp); free(g_is_fixed); prototype_finalize(); return 1;
        }
        g_tet_phys = (int *)malloc(sizeof(int) * (size_t)tet_num);
        if (!g_tet_phys) {
            free(tmp); free(g_is_fixed); prototype_finalize(); return 1;
        }
        for (i = 0; i < tet_num; ++i) g_tet_phys[i] = tmp[i];
        free(tmp);
    }
    capture_x0();
    if (!geom_prepart_tet_ok(&n_tet_gap)) {
        fprintf(stderr, "[BTD-B] FAIL tet_in_gap=%d\n", n_tet_gap);
        free(g_x0); free(g_y0); free(g_z0); free(g_tet_phys); free(g_is_fixed);
        prototype_finalize();
        return 1;
    }
    printf("[BTD-B] gap ready tet_in_gap=%d\n", n_tet_gap);

    for (j = 0; j < n_sp; ++j) {
        SpSummary *S = &sums[n_sum];
        double e0 = -1.0, e_best = 1e9, best_ks = -1.0, best_tip = 0;
        int n_ok_sp = 0, best_i_local = -1;

        memset(S, 0, sizeof(*S));
        g_spacing = spacings[j];
        S->spacing = g_spacing;
        printf("[BTD-B] ---- SPACING=%.4g ----\n", g_spacing);

        for (i = 0; i < n_ks; ++i) {
            RunRow r;
            double kss = ks_scales[i];
            printf("[BTD-B] sp=%.4g ks_scale=%.3f ...\n", g_spacing, kss);
            if (!run_bridge(kss, &r)) continue;
            r.e_tip = etip(r.tip, tip_pure);
            r.tip_over_pure = (fabs(tip_pure) > 1e-18) ? (r.tip / tip_pure) : 0.0;
            if (kss < 1e-15)
                snprintf(r.id, sizeof(r.id), "sp%.4g_ks0", g_spacing);
            else
                snprintf(r.id, sizeof(r.id), "sp%.4g_ks%.3f", g_spacing, kss);
            if (nrun < MAX_RUNS) rows[nrun++] = r;
            printf("[BTD-B]   e=%.4f tip=%.4e Ft=%.3e uz=%.3e ok=%d\n",
                   r.e_tip, r.tip, r.ft_sum, r.bridge_uz_mean, r.ok);
            if (!r.ok) continue;
            n_ok_sp++;
            n_ok_total++;
            if (kss < 1e-15) e0 = r.e_tip;
            if (r.e_tip < e_best) {
                e_best = r.e_tip;
                best_ks = kss;
                best_tip = r.tip;
                best_i_local = nrun - 1;
            }
        }

        S->e0 = e0;
        S->e_best = (e_best < 1e100) ? e_best : -1.0;
        S->delta_e = (e0 >= 0.0 && e_best < 1e100) ? (e0 - e_best) : -1.0;
        S->best_ks = best_ks;
        S->best_tip = best_tip;
        S->n_ok = n_ok_sp;
        S->ks_in_band = (best_ks + 1e-15 >= KS_BAND_LO &&
                         best_ks - 1e-15 <= KS_BAND_HI) ? 1 : 0;
        S->accepted = (e_best <= E_ACCEPT && best_i_local >= 0) ? 1 : 0;
        S->verified = (e_best <= E_VERIFY && best_i_local >= 0) ? 1 : 0;
        if (S->ks_in_band) l1_pass++;
        if (S->verified) l2_pass++;
        n_sum++;
        printf("[BTD-B] summary sp=%.4g e0=%.3f e_best=%.3f Δe=%.3f best_ks=%.3f "
               "L1=%s L2_VERIFY=%s\n",
               S->spacing, S->e0, S->e_best, S->delta_e, S->best_ks,
               S->ks_in_band ? "Y" : "N", S->verified ? "Y" : "N");
    }

    if (g_phase == PHASE_SHOW) {
        for (i = 0; i < nrun; ++i) {
            if (strcmp(rows[i].id, "pure_solid") == 0) continue;
            if (rows[i].ok) { tip_v2 = rows[i].tip; break; }
        }
        sample_centerline(xs_v2, ws_v2, &n_v2_cl);
        out_path(pathbuf, sizeof(pathbuf), "vtk/cantilever_v2.vtk");
        write_vtk_disp_mesh(pathbuf);
        out_path(pathbuf, sizeof(pathbuf), "vtk/spheres.vtk");
        vtk_write_spheres(pathbuf);
        out_path(pathbuf, sizeof(pathbuf), "vtk/bonds.vtk");
        vtk_write_bonds(pathbuf);
        out_path(pathbuf, sizeof(pathbuf), "vtk/cantilever_analytic.vtk");
        write_vtk_analytic(pathbuf);
        write_pvd("vtk/series/v2.pvd", "v2", g_fr_v2, g_nfr_v2);
        write_pvd("vtk/series/analytic_v2.pvd", "analytic_v2",
                  g_fr_v2, g_nfr_v2);
        printf("[SHOW] V2 series frames=%d\n", g_nfr_v2);
        write_show_csvs(xs_fem, ws_fem, n_fem_cl, xs_v2, ws_v2, n_v2_cl,
                        tip_pure, tip_v2);
    }

    campaign_complete = (n_ok_total == n_target) ? 1 : 0;

    if (g_phase == PHASE_MECH) {
        FILE *chain;
        for (i = 0; i < nrun && mech_nm < MAX_KS; ++i) {
            if (strcmp(rows[i].id, "pure_solid") == 0) continue;
            if (!rows[i].ok) continue;
            mech_idx[mech_nm] = i;
            mech_kappa[mech_nm] = (fabs(rows[i].tip) > 1e-18) ?
                (fabs(tip_pure) / fabs(rows[i].tip)) : 0.0;
            mech_nm++;
        }
        mech_npair = (mech_nm >= 2) ? (mech_nm - 1) : 0;
        if (mech_nm >= 1 && rows[mech_idx[0]].ks_scale < 1e-15)
            mech_ks0_ft0 = (rows[mech_idx[0]].ft_sum <= 1e-8) ? 1 : 0;
        for (i = 0; i < mech_npair; ++i) {
            RunRow *a = &rows[mech_idx[i]];
            RunRow *b = &rows[mech_idx[i + 1]];
            if (b->ft_sum + 1e-12 >= a->ft_sum) mech_ft_up++;
            if (mech_kappa[i + 1] + 1e-12 >= mech_kappa[i]) mech_kappa_up++;
            if (b->e_tip <= a->e_tip + 1e-12) mech_e_down++;
            if (fabs(b->bridge_uz_mean) <= fabs(a->bridge_uz_mean) + 1e-12)
                mech_uz_down++;
            if (fabs(b->bridge_rot_proxy) <= fabs(a->bridge_rot_proxy) + 1e-18)
                mech_rot_down++;
        }
        if (mech_npair >= 1) {
            RunRow *a = &rows[mech_idx[0]];
            RunRow *b = &rows[mech_idx[1]];
            mech_first = (b->ft_sum > a->ft_sum + 1e-12) &&
                         (b->e_tip < a->e_tip - 1e-12) ? 1 : 0;
        }
        if (mech_nm < 2) mech_verdict = "INCOMPLETE";
        else if (mech_ks0_ft0 && mech_first && mech_ft_up == mech_npair &&
                 mech_e_down == mech_npair && mech_kappa_up == mech_npair)
            mech_verdict = "CAUSAL_SUPPORT_FULL";
        else if (mech_ks0_ft0 && mech_first)
            mech_verdict = "CAUSAL_SUPPORT_PARTIAL";
        else if (mech_npair > 0 && mech_ft_up == mech_npair &&
                 mech_e_down < mech_npair)
            mech_verdict = "CORRELATION_FT_ONLY";
        else
            mech_verdict = "CHAIN_BREAK";

        out_path(pathbuf, sizeof(pathbuf), "curve/mechanism_chain.csv");
        chain = fopen(pathbuf, "w");
        if (chain) {
            fprintf(chain, "ks_scale,tip_U,e_tip,peak_load,fn_sum,ft_sum,"
                    "bridge_uz_mean,bridge_rot,kappa,ok\n");
            for (i = 0; i < mech_nm; ++i) {
                RunRow *r = &rows[mech_idx[i]];
                fprintf(chain, "%.6g,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
                        "%.16e,%.16e,%d\n",
                        r->ks_scale, r->tip, r->e_tip, r->peak_load,
                        r->fn_sum, r->ft_sum, r->bridge_uz_mean,
                        r->bridge_rot_proxy, mech_kappa[i], r->ok);
            }
            fclose(chain);
        }
    }

    out_path(pathbuf, sizeof(pathbuf), "curve/campaign.csv");
    csv = fopen(pathbuf, "w");
    if (csv) {
        fprintf(csv,
                "id,spacing,ks_scale,kn,ks,n_sph,n_bond,n_proxy,n_free,coord_mean,"
                "n_pf,n_ff,tip,e_tip,tip_over_pure,bridge_rot_proxy,bridge_uz_mean,"
                "resid,pf_fn_sum,ff_fn_sum,fn_sum,ft_sum,share_pf,share_ff,"
                "max_fn,max_fs,peak_load,steps,pack_valid,ok\n");
        for (i = 0; i < nrun; ++i) {
            RunRow *r = &rows[i];
            fprintf(csv,
                    "%s,%.6g,%.6g,%.6g,%.6g,%d,%d,%d,%d,%.8g,%d,%d,"
                    "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%d,%d,%d\n",
                    r->id, r->spacing, r->ks_scale, r->kn, r->ks,
                    r->n_sph, r->n_bond, r->n_proxy, r->n_free, r->coord_mean,
                    r->n_pf, r->n_ff,
                    r->tip, r->e_tip, r->tip_over_pure, r->bridge_rot_proxy,
                    r->bridge_uz_mean, r->resid, r->pf_fn_sum, r->ff_fn_sum,
                    r->fn_sum, r->ft_sum, r->share_pf, r->share_ff,
                    r->max_fn, r->max_fs, r->peak_load,
                    r->steps, r->pack_valid, r->ok);
        }
        fclose(csv);
    }

    out_path(pathbuf, sizeof(pathbuf), "curve/e_vs_ks.csv");
    curve = fopen(pathbuf, "w");
    if (curve) {
        fprintf(curve, "spacing,ks_scale,e_tip,tip,tip_over_pure,share_ff,"
                "fn_sum,ft_sum,max_fs,bridge_uz_mean,bridge_rot_proxy,peak_load,ok\n");
        for (i = 0; i < nrun; ++i) {
            RunRow *r = &rows[i];
            if (strcmp(r->id, "pure_solid") == 0) continue;
            fprintf(curve, "%.6g,%.6g,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,%d\n",
                    r->spacing, r->ks_scale, r->e_tip, r->tip,
                    r->tip_over_pure, r->share_ff, r->fn_sum, r->ft_sum,
                    r->max_fs, r->bridge_uz_mean, r->bridge_rot_proxy,
                    r->peak_load, r->ok);
        }
        fclose(curve);
    }

    if (g_phase == PHASE_UNIV_SP) {
        out_path(pathbuf, sizeof(pathbuf), "curve/universality_summary.csv");
        sumf = fopen(pathbuf, "w");
        if (sumf) {
            fprintf(sumf,
                    "spacing,e0,e_best,delta_e,best_ks,ks_in_band,"
                    "Bridge_ACCEPT,Bridge_VERIFIED\n");
            for (i = 0; i < n_sum; ++i) {
                SpSummary *S = &sums[i];
                fprintf(sumf, "%.6g,%.16e,%.16e,%.16e,%.6g,%d,%s,%s\n",
                        S->spacing, S->e0, S->e_best, S->delta_e, S->best_ks,
                        S->ks_in_band,
                        S->accepted ? "YES" : "NO",
                        S->verified ? "YES" : "NO");
            }
            fclose(sumf);
        }
    }

    out_path(pathbuf, sizeof(pathbuf), "report/gates.csv");
    gates = fopen(pathbuf, "w");
    if (gates) {
        fprintf(gates, "gate,result\n");
        fprintf(gates, "baseline,V2_prepartition\n");
        fprintf(gates, "phase,Bridge_Topology_Design_Track_B\n");
        fprintf(gates, "track,B_shear_ks\n");
        fprintf(gates, "subphase,%s\n", phase_name());
        fprintf(gates, "fixed_topology,T2_scheme_A\n");
        fprintf(gates, "fixed_kn_scale,%.6g\n", g_kn_scale);
        fprintf(gates, "tip_pure,%.16e\n", tip_pure);
        fprintf(gates, "verify_target,%.4f\n", E_VERIFY);
        fprintf(gates, "accept_target,%.4f\n", E_ACCEPT);
        fprintf(gates, "C0_VERIFIED,NEVER_V2\n");
        fprintf(gates, "campaign_COMPLETE,%s\n",
                campaign_complete ? "YES" : "NO");
        if (g_phase == PHASE_UNIV_SP) {
            fprintf(gates, "Universality_SP_COMPLETE,%s\n",
                    campaign_complete ? "YES" : "NO");
            fprintf(gates, "Level1_position_band,[%.2f,%.2f]\n",
                    KS_BAND_LO, KS_BAND_HI);
            fprintf(gates, "Level1_pass_count,%d/%d\n", l1_pass, n_sum);
            fprintf(gates, "Level1_position_universal,%s\n",
                    (n_sum > 0 && l1_pass == n_sum) ? "YES" : "NO");
            fprintf(gates, "Level2_effect_VERIFY_pass_count,%d/%d\n",
                    l2_pass, n_sum);
            fprintf(gates, "Level2_effect_universal,%s\n",
                    (n_sum > 0 && l2_pass == n_sum) ? "YES" : "NO");
            for (i = 0; i < n_sum; ++i) {
                SpSummary *S = &sums[i];
                fprintf(gates, "sp_%.4g_e0,%.16e\n", S->spacing, S->e0);
                fprintf(gates, "sp_%.4g_e_best,%.16e\n", S->spacing, S->e_best);
                fprintf(gates, "sp_%.4g_delta_e,%.16e\n", S->spacing, S->delta_e);
                fprintf(gates, "sp_%.4g_best_ks,%.6g\n", S->spacing, S->best_ks);
                fprintf(gates, "sp_%.4g_ks_in_band,%s\n",
                        S->spacing, S->ks_in_band ? "YES" : "NO");
                fprintf(gates, "sp_%.4g_Bridge_VERIFIED,%s\n",
                        S->spacing, S->verified ? "YES" : "NO");
            }
        } else if (g_phase == PHASE_MECH) {
            fprintf(gates, "only_ks_intervened,YES\n");
            fprintf(gates, "U1,NOT_THIS_PHASE\n");
            fprintf(gates, "C2B,NOT_THIS_PHASE\n");
            fprintf(gates, "kn_retune,NO\n");
            fprintf(gates, "chase_v1_5p9,NO\n");
            fprintf(gates, "Bridge_VERIFIED,NOT_THIS_PHASE\n");
            fprintf(gates, "ks0_ft_near_zero,%s\n", mech_ks0_ft0 ? "YES" : "NO");
            fprintf(gates, "first_step_Ft_up_and_e_down,%s\n",
                    mech_first ? "YES" : "NO");
            fprintf(gates, "link1_ks_Ft_nondec,%d/%d\n", mech_ft_up, mech_npair);
            fprintf(gates, "link2_ks_kappa_nondec,%d/%d\n",
                    mech_kappa_up, mech_npair);
            fprintf(gates, "link3_ks_etip_noninc,%d/%d\n",
                    mech_e_down, mech_npair);
            fprintf(gates, "abs_uz_noninc,%d/%d\n", mech_uz_down, mech_npair);
            fprintf(gates, "abs_rot_noninc,%d/%d\n", mech_rot_down, mech_npair);
            fprintf(gates, "mech_verdict,%s\n", mech_verdict);
        } else if (g_phase == PHASE_RECHECK) {
            RunRow *nw = 0;
            double kap = 0;
            const char *v = "INCOMPLETE";
            for (i = 0; i < nrun; ++i) {
                if (strcmp(rows[i].id, "pure_solid") == 0) continue;
                if (rows[i].ok) { nw = &rows[i]; break; }
            }
            if (nw && isfinite(nw->tip) && fabs(nw->tip) > 1e-18)
                kap = fabs(tip_pure) / fabs(nw->tip);
            if (nw) {
                if (kap <= 1.0) v = "OVERSTIFF_GONE";
                else if (kap < 1.10626) v = "KAPPA_CLOSER_TO_ONE";
                else v = "KAPPA_NOT_CLOSER";
            }
            fprintf(gates, "U1,NOT_THIS_PHASE\n");
            fprintf(gates, "C2B,NOT_THIS_PHASE\n");
            fprintf(gates, "ks_over_kn,0.05\n");
            fprintf(gates, "kn_scale,0.8\n");
            fprintf(gates, "ref_pack,TrackB_Cantilever_Recheck\n");
            fprintf(gates, "ref_kn,1\n");
            fprintf(gates, "ref_kappa,1.1062597389350117e+00\n");
            fprintf(gates, "kappa,%.16e\n", kap);
            fprintf(gates, "verdict,%s\n", v);
        } else {
            /* single-spacing gate from last summary slot if any */
            if (n_sum > 0) {
                fprintf(gates, "best_e_tip,%.16e\n", sums[0].e_best);
                fprintf(gates, "best_ks_scale,%.6g\n", sums[0].best_ks);
                fprintf(gates, "Bridge_ACCEPT,%s\n",
                        sums[0].accepted ? "YES" : "NO");
                fprintf(gates, "Bridge_VERIFIED,%s\n",
                        sums[0].verified ? "YES" : "NO");
            }
            if (g_phase == PHASE_FINE) {
                fprintf(gates, "Topology_B_FINE_COMPLETE,%s\n",
                        campaign_complete ? "YES" : "NO");
            } else {
                fprintf(gates, "Shear_Design_COMPLETE,%s\n",
                        campaign_complete ? "YES" : "NO");
            }
        }
        fclose(gates);
    }

    out_path(pathbuf, sizeof(pathbuf), "report/BTD_B_Report.md");
    rep = fopen(pathbuf, "w");
    if (rep) {
        fprintf(rep, "# BTD Track B — %s\n\n", phase_name());
        if (g_phase == PHASE_UNIV_SP) {
            fprintf(rep, "## U1 Universality vs SPACING\n\n");
            fprintf(rep, "Fixed: T2, gap, kn_scale=2. Variable: SPACING × small ks grid.\n\n");
            fprintf(rep, "| SPACING | e(0) | e(best) | Δe | best ks/kn | L1 band | VERIFY |\n");
            fprintf(rep, "|--------:|-----:|--------:|---:|-----------:|:-------:|:------:|\n");
            for (i = 0; i < n_sum; ++i) {
                SpSummary *S = &sums[i];
                fprintf(rep, "| %.4g | %.3f | %.3f | %.3f | %.3f | %s | %s |\n",
                        S->spacing, S->e0, S->e_best, S->delta_e, S->best_ks,
                        S->ks_in_band ? "Y" : "N",
                        S->verified ? "Y" : "N");
            }
            fprintf(rep, "\n- **Level1 position universal:** %s (%d/%d)\n",
                    (n_sum > 0 && l1_pass == n_sum) ? "YES" : "NO",
                    l1_pass, n_sum);
            fprintf(rep, "- **Level2 effect VERIFY universal:** %s (%d/%d)\n",
                    (n_sum > 0 && l2_pass == n_sum) ? "YES" : "NO",
                    l2_pass, n_sum);
            fprintf(rep, "- COMPLETE=%s\n", campaign_complete ? "YES" : "NO");
            fprintf(rep, "\n`curve/universality_summary.csv`\n");
        } else if (g_phase == PHASE_MECH) {
            fprintf(rep, "# V2 Mechanism — shear ks (frozen geometry)\n\n");
            fprintf(rep, "Freeze: T2, spacing=0.005, kn_scale=2, dt/Fz unchanged. "
                    "Only ks/kn scanned. Not U1, not C2B, kn not retuned, "
                    "V1 5.9%% not a target.\n\n");
            fprintf(rep, "tip_pure=%.6e  peak_load frozen = |Fz|=%.1f N\n\n",
                    tip_pure, fabs(FZ_TIP));
            fprintf(rep, "| ks/kn | tip_U | e_tip | peak_load | Fn_sum | Ft_sum | "
                    "uz_mean | rot | kappa |\n");
            fprintf(rep, "|------:|------:|------:|----------:|-------:|-------:|"
                    "--------:|----:|------:|\n");
            for (i = 0; i < mech_nm; ++i) {
                RunRow *r = &rows[mech_idx[i]];
                fprintf(rep, "| %.3f | %.4e | %.4f | %.4g | %.4e | %.4e | "
                        "%.4e | %.4e | %.4f |\n",
                        r->ks_scale, r->tip, r->e_tip, r->peak_load,
                        r->fn_sum, r->ft_sum, r->bridge_uz_mean,
                        r->bridge_rot_proxy, mech_kappa[i]);
            }
            fprintf(rep, "\n## Correlation vs causality\n\n");
            fprintf(rep, "Intervention: only ks changed (experimental causal "
                    "design). Ft = ks*|us| is constitutive, so ks->Ft is not "
                    "an independent fact.\n\n");
            fprintf(rep, "| Check | Result |\n|------|--------|\n");
            fprintf(rep, "| ks=0 => Ft~0 | %s |\n", mech_ks0_ft0 ? "YES" : "NO");
            fprintf(rep, "| first step Ft up and e_tip down | %s |\n",
                    mech_first ? "YES" : "NO");
            fprintf(rep, "| link1 ks↑ => Ft↑ (nondec) | %d/%d |\n",
                    mech_ft_up, mech_npair);
            fprintf(rep, "| link2 ks↑ => kappa↑ (transfer) | %d/%d |\n",
                    mech_kappa_up, mech_npair);
            fprintf(rep, "| link3 ks↑ => e_tip↓ (noninc) | %d/%d |\n",
                    mech_e_down, mech_npair);
            fprintf(rep, "| |uz_mean| noninc | %d/%d |\n",
                    mech_uz_down, mech_npair);
            fprintf(rep, "| |rot| noninc | %d/%d |\n",
                    mech_rot_down, mech_npair);
            fprintf(rep, "| verdict | %s |\n\n", mech_verdict);
            fprintf(rep, "kappa = |tip_pure|/|tip| (bending transfer; 1 = match "
                    "pure FEM). Full monotone chain = CAUSAL_SUPPORT_FULL. "
                    "First step holds but later reversal = "
                    "CAUSAL_SUPPORT_PARTIAL (Ft not a sufficient mediator). "
                    "Do not read this as V1 5.9%% recovery.\n");
            fprintf(rep, "\n`curve/mechanism_chain.csv`\n");
        } else if (g_phase == PHASE_RECHECK) {
            RunRow *nw = 0;
            double kap = 0;
            const char *v = "INCOMPLETE";
            for (i = 0; i < nrun; ++i) {
                if (strcmp(rows[i].id, "pure_solid") == 0) continue;
                if (rows[i].ok) { nw = &rows[i]; break; }
            }
            if (nw && isfinite(nw->tip) && fabs(nw->tip) > 1e-18)
                kap = fabs(tip_pure) / fabs(nw->tip);
            if (nw) {
                if (kap <= 1.0) v = "OVERSTIFF_GONE";
                else if (kap < 1.10626) v = "KAPPA_CLOSER_TO_ONE";
                else v = "KAPPA_NOT_CLOSER";
            }
            fprintf(rep, "# Cantilever recheck — kn_scale=0.8 vs kn=1\n\n");
            fprintf(rep, "Freeze: T2, sp=0.005, ks/kn=0.05, this run kn_scale=0.8. "
                    "Ref from TrackB_Cantilever_Recheck (kn=1). No scan / U1 / C2B.\n\n");
            fprintf(rep, "tip_pure=%.6e  peak_load=|Fz|=80 N\n\n", tip_pure);
            fprintf(rep, "| case | kn_scale | ks/kn | tip_U | e_tip | peak | Fn | Ft | kappa |\n");
            fprintf(rep, "|------|--------:|------:|------:|------:|-----:|---:|---:|------:|\n");
            fprintf(rep, "| Recheck kn=1 | 1 | 0.05 | -1.2245e-02 | 0.0961 | 80 | "
                    "4.338e+04 | 5.627e+03 | 1.106 |\n");
            if (nw)
                fprintf(rep, "| this run | 0.8 | 0.05 | %.4e | %.4f | %.4g | "
                        "%.3e | %.3e | %.3f |\n",
                        nw->tip, nw->e_tip, nw->peak_load,
                        nw->fn_sum, nw->ft_sum, kap);
            fprintf(rep, "\nkappa=|tip_pure|/|tip|; >1 means over-stiff vs pure FEM.\n");
            fprintf(rep, "verdict=%s\n", v);
        } else {
            fprintf(rep, "Spacing fixed=%.4g\n\n", g_spacing);
            fprintf(rep, "| ID | ks/kn | e |\n|----|------:|--:|\n");
            for (i = 0; i < nrun; ++i) {
                if (strcmp(rows[i].id, "pure_solid") == 0) continue;
                fprintf(rep, "| %s | %.3f | %.4f |\n",
                        rows[i].id, rows[i].ks_scale, rows[i].e_tip);
            }
        }
        fclose(rep);
    }

    out_path(pathbuf, sizeof(pathbuf), "report/report.txt");
    {
        FILE *t = fopen(pathbuf, "w");
        if (t) {
            fprintf(t, "phase=%s COMPLETE=%s\n", phase_name(),
                    campaign_complete ? "YES" : "NO");
            if (g_phase == PHASE_UNIV_SP) {
                fprintf(t, "Level1_position_universal=%s (%d/%d)\n",
                        (n_sum > 0 && l1_pass == n_sum) ? "YES" : "NO",
                        l1_pass, n_sum);
                fprintf(t, "Level2_effect_universal=%s (%d/%d)\n",
                        (n_sum > 0 && l2_pass == n_sum) ? "YES" : "NO",
                        l2_pass, n_sum);
                for (i = 0; i < n_sum; ++i)
                    fprintf(t, "sp=%.4g e0=%.4f e_best=%.4f dE=%.4f best_ks=%.3f "
                            "L1=%d VERIFY=%d\n",
                            sums[i].spacing, sums[i].e0, sums[i].e_best,
                            sums[i].delta_e, sums[i].best_ks,
                            sums[i].ks_in_band, sums[i].verified);
            } else if (g_phase == PHASE_MECH) {
                fprintf(t, "verdict=%s ks0_Ft0=%s first=%s\n",
                        mech_verdict, mech_ks0_ft0 ? "YES" : "NO",
                        mech_first ? "YES" : "NO");
                fprintf(t, "link1_Ft=%d/%d link2_kappa=%d/%d link3_e=%d/%d\n",
                        mech_ft_up, mech_npair, mech_kappa_up, mech_npair,
                        mech_e_down, mech_npair);
                for (i = 0; i < mech_nm; ++i) {
                    RunRow *r = &rows[mech_idx[i]];
                    fprintf(t, "ks=%.3f tip=%.6e e=%.4f Ft=%.4e uz=%.4e rot=%.4e\n",
                            r->ks_scale, r->tip, r->e_tip, r->ft_sum,
                            r->bridge_uz_mean, r->bridge_rot_proxy);
                }
            } else if (g_phase == PHASE_RECHECK) {
                RunRow *nw = 0;
                double kap = 0;
                const char *v = "INCOMPLETE";
                for (i = 0; i < nrun; ++i) {
                    if (strcmp(rows[i].id, "pure_solid") == 0) continue;
                    if (rows[i].ok) { nw = &rows[i]; break; }
                }
                if (nw && fabs(nw->tip) > 1e-18)
                    kap = fabs(tip_pure) / fabs(nw->tip);
                if (nw) {
                    if (kap <= 1.0) v = "OVERSTIFF_GONE";
                    else if (kap < 1.10626) v = "KAPPA_CLOSER_TO_ONE";
                    else v = "KAPPA_NOT_CLOSER";
                }
                fprintf(t, "verdict=%s\n", v);
                fprintf(t, "ref kn=1 ks=0.05 tip=-1.2245e-02 e=0.0961 Fn=4.338e4 Ft=5.627e3 kappa=1.106\n");
                if (nw)
                    fprintf(t, "new kn=0.8 ks=0.05 tip=%.6e e=%.4f peak=%.4g Fn=%.4e Ft=%.4e kappa=%.3f\n",
                            nw->tip, nw->e_tip, nw->peak_load,
                            nw->fn_sum, nw->ft_sum, kap);
            } else if (n_sum > 0) {
                fprintf(t, "best_ks=%.3f e=%.4f ACCEPT=%s VERIFY=%s\n",
                        sums[0].best_ks, sums[0].e_best,
                        sums[0].accepted ? "YES" : "NO",
                        sums[0].verified ? "YES" : "NO");
            }
            fclose(t);
        }
    }

    printf("[BTD-B] DONE phase=%s COMPLETE=%s n_ok=%d/%d\n",
           phase_name(), campaign_complete ? "YES" : "NO",
           n_ok_total, n_target);
    if (g_phase == PHASE_UNIV_SP)
        printf("[BTD-B] U1 L1_pos=%s L2_VERIFY=%s\n",
               (n_sum > 0 && l1_pass == n_sum) ? "YES" : "NO",
               (n_sum > 0 && l2_pass == n_sum) ? "YES" : "NO");
    if (g_phase == PHASE_MECH)
        printf("[BTD-B] mech verdict=%s first=%s Ft_mono=%d/%d e_mono=%d/%d\n",
               mech_verdict, mech_first ? "YES" : "NO",
               mech_ft_up, mech_npair, mech_e_down, mech_npair);
    if (g_phase == PHASE_RECHECK)
        printf("[BTD-B] recheck kn_scale=%.1f done\n", g_kn_scale);
    if (g_phase == PHASE_SHOW) {
        write_show_csvs(xs_fem, ws_fem, n_fem_cl, xs_v2, ws_v2, n_v2_cl,
                        tip_pure, tip_v2);
        printf("[SHOW] pack written under %s\n", g_out);
    }

    free(g_x0); free(g_y0); free(g_z0); free(g_sph_z0);
    free(g_tet_phys); free(g_is_fixed);
    prototype_finalize();
    return isfinite(tip_pure) ? 0 : 1;
}
