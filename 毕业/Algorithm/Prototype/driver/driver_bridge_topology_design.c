/*
 * Phase V2-Design — Bridge Topology Design (BTD) Track A, Scheme A
 *
 * Question: Fix kn / gap / Proxy / R / SPACING; change only section layout.
 * Does cross-section topology raise equivalent flexural stiffness?
 *
 * Scheme A (pure topology layout):
 *   R = SPACING/2 fixed. Center pitch in section = 2R where multi-layer.
 *   Never shrink R or change SPACING to force extra layers.
 *   Under H=W=0.01 and SPACING=0.005: only T1 (1 layer), T2 (2×2) feasible.
 *   T3 = INFEASIBLE under Scheme A (would require R shrink / thicker beam).
 *
 * Metrics v1: e_tip, PF/FF Load Path, n_sph, n_bond, mean coordination.
 * Deferred: independent L→R chain count (Phase-2 candidate).
 *
 * Gates: Topology_Design_COMPLETE vs Bridge_VERIFIED (never C0_VERIFIED).
 * Build: make btd → Result/BridgeTopology_Design/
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

#define OUT_DIR "Result/BridgeTopology_Design"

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
/* Scheme A freeze */
#define SPACING    0.005
#define R_FIXED    (0.5 * SPACING)
#define KN_SCALE   2.0
#define KN_REF     (E_MAT * SPACING)
#define KS_FIXED   0.0

#define RESID_TOL  0.20
#define KE_SE_TOL  0.08
#define E_DESIGN   0.25
#define E_ACCEPT   0.50

#define MAX_RUNS   16
#define MAX_BC_NODES 512
#define N_TOPO     2   /* T1, T2 only under Scheme A */

static double *g_x0, *g_y0, *g_z0;
static double g_Fz_now;
static int *g_tet_phys;
static int g_fixed[MAX_BC_NODES], g_tip[MAX_BC_NODES];
static int g_n_fixed, g_n_tip;
static unsigned char *g_is_fixed;

typedef struct RunRow {
    char id[32];
    int n_layer;
    double spacing;
    double R;
    double kn_scale;
    int n_sph;
    int n_bond;
    int n_ff, n_pf, n_pp;
    int n_proxy, n_free;
    double coord_mean;
    int n_z_effective;
    double tip;
    double e_tip;
    double resid;
    double pf_fn_sum, ff_fn_sum, max_fn;
    double share_pf, share_ff;
    int steps;
    int pack_valid; /* n_bond>0 && free>0 after setup */
    int ok;
} RunRow;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\BridgeTopology_Design mkdir Result\\BridgeTopology_Design");
    system("if not exist Result\\BridgeTopology_Design\\report mkdir Result\\BridgeTopology_Design\\report");
    system("if not exist Result\\BridgeTopology_Design\\curve mkdir Result\\BridgeTopology_Design\\curve");
#else
    system("mkdir -p " OUT_DIR "/report " OUT_DIR "/curve");
#endif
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
    printf("[BTD] mesh %s | nodes=%d tets=%d fixed=%d tip=%d\n",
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

static void bridge_load_path(double *pf_sum, double *ff_sum, double *max_fn,
                             int *n_pf, int *n_ff, int *n_pp)
{
    int b;
    *pf_sum = *ff_sum = *max_fn = 0.0;
    *n_pf = *n_ff = *n_pp = 0;
    for (b = 0; b < bond_num; ++b) {
        int a, c, ma, mb;
        double fn;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        ma = sphere_motion_mode[a];
        mb = sphere_motion_mode[c];
        fn = fabs(bond_fn[b]);
        if (fn > *max_fn) *max_fn = fn;
        if ((ma == MOTION_PROXY && mb == MOTION_FREE) ||
            (ma == MOTION_FREE && mb == MOTION_PROXY)) {
            *pf_sum += fn;
            (*n_pf)++;
        } else if (ma == MOTION_FREE && mb == MOTION_FREE) {
            *ff_sum += fn;
            (*n_ff)++;
        } else if (ma == MOTION_PROXY && mb == MOTION_PROXY) {
            (*n_pp)++;
        }
    }
}

/* Mean coordination over FREE spheres. */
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
        deg[a]++;
        deg[c]++;
    }
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        sum_deg += (double)deg[i];
        n_free++;
    }
    free(deg);
    return (n_free > 0) ? (sum_deg / (double)n_free) : 0.0;
}

static int count_z_levels_free(void)
{
    int i, n_lev = 0;
    double levels[64];
    const double tol = 0.25 * SPACING;
    for (i = 0; i < sphere_num; ++i) {
        int k, hit = 0;
        double z;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        z = sphere_z[i];
        for (k = 0; k < n_lev; ++k) {
            if (fabs(levels[k] - z) < tol) { hit = 1; break; }
        }
        if (!hit && n_lev < 64) levels[n_lev++] = z;
    }
    return n_lev;
}

/*
 * Scheme A section generator.
 * n_layer=1: single mid chain (y=mid, z=mid), X spaced by SPACING.
 * n_layer=2: 2×2 YZ at ymin+R / ymax−R and zmin+R / zmax−R (pitch = 2R
 *            when box extent is 2R after inset — designed for H=W=0.01).
 * R is always R_FIXED. No shrink.
 */
static int generate_section_scheme_a(const PackingBox *box, double mass, int n_layer)
{
    double R = R_FIXED;
    double sp = SPACING;
    double xmin, xmax;
    double y_coords[4], z_coords[4];
    int ny, nz, iy, iz, count = 0;
    double x, Ly, Lz;

    if (!box || mass <= 0.0 || (n_layer != 1 && n_layer != 2)) return -1;

    Ly = box->ymax - box->ymin;
    Lz = box->zmax - box->zmin;
    /* Scheme A feasibility: room for non-overlap layer count */
    if (n_layer * 2.0 * R > Ly + 1e-12 || n_layer * 2.0 * R > Lz + 1e-12) {
        fprintf(stderr,
                "[BTD] Scheme A INFEASIBLE: n_layer=%d needs ≥%.4g in YZ; "
                "box Ly=%.4g Lz=%.4g (do not shrink R)\n",
                n_layer, n_layer * 2.0 * R, Ly, Lz);
        return -2;
    }

    xmin = box->xmin + R;
    xmax = box->xmax - R;
    if (xmax < xmin - 1e-18) return -1;

    if (n_layer == 1) {
        ny = nz = 1;
        y_coords[0] = 0.5 * (box->ymin + box->ymax);
        z_coords[0] = 0.5 * (box->zmin + box->zmax);
    } else {
        /* Outer centers inset by R → pitch along extent L−2R; at L=0.01,pitch=0.005=2R */
        ny = nz = 2;
        y_coords[0] = box->ymin + R;
        y_coords[1] = box->ymax - R;
        z_coords[0] = box->zmin + R;
        z_coords[1] = box->zmax - R;
        if (fabs((y_coords[1] - y_coords[0]) - 2.0 * R) > 1e-9 * R + 1e-12 ||
            fabs((z_coords[1] - z_coords[0]) - 2.0 * R) > 1e-9 * R + 1e-12) {
            printf("[BTD] warn: section pitch Y=%.6g Z=%.6g (expect 2R=%.6g)\n",
                   y_coords[1] - y_coords[0], z_coords[1] - z_coords[0],
                   2.0 * R);
        }
    }

    sphere_num = 0;
    for (x = xmin; x <= xmax + 1e-12; x += sp) {
        for (iy = 0; iy < ny; ++iy) {
            for (iz = 0; iz < nz; ++iz) {
                if (count >= proto_cap_sphere) {
                    sphere_num = count;
                    return -1;
                }
                sphere_x[count] = x;
                sphere_y[count] = y_coords[iy];
                sphere_z[count] = z_coords[iz];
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
    printf("[BTD] SchemeA pack n_layer=%d R=%.6g sp=%.6g n_gen=%d\n",
           n_layer, R, sp, sphere_num);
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

    for (step = 0; step <= STEPS_MAX; ++step) {
        g_Fz_now = (proto_time < T_RAMP) ? FZ_TIP * (proto_time / T_RAMP) : FZ_TIP;
        clear_f(); tip_load(); fem_step();
        if (any_nan()) return 0;
        if (proto_time > T_RAMP) {
            fem_compute_energies(&ke, &se);
            if (ke < kep && kep > 1e-14) zero_vel();
            kep = ke;
        }
        if (step % SAMPLE_EVERY == 0) {
            resid = max_free_resid() / (fabs(FZ_TIP) + 1e-30);
            fem_compute_energies(&ke, &se);
            if (proto_time > T_RAMP && resid < RESID_TOL && se > 0 &&
                ke < se * KE_SE_TOL + 1e-12) settle++;
            else settle = 0;
            if (settle >= 10) break;
        }
        proto_time += DT;
    }
    tip_uz(&tip);
    *tip_out = tip;
    *steps_out = step;
    return 1;
}

static int setup_bridge(int n_layer, int *n_proxy_out, int *n_free_out)
{
    GeometryExtractConfig gcfg;
    ProtoGeometryContext gctx;
    GeometryMask mask;
    PackingBox box;
    ParticlePackReport prep;
    double mass = RHO_MAT * SPACING * SPACING * SPACING;
    double iface = 0.5 * SPACING;
    double shell = SPACING;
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
        generate_section_scheme_a(&box, mass, n_layer) != 0 ||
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

    proto_sphere_radius = R_FIXED;
    proto_bond_policy = BOND_POLICY_CONTACT;
    /* tiny tol for exact 2R packing floats */
    proto_bond_gap_tol = 1e-9 * R_FIXED + 1e-12;
    proto_bond_rcut = SPACING * 1.42;
    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) return -5;
    if (bond_num <= 0) {
        fprintf(stderr, "[BTD] FAIL pack: n_bond=0 after contact create "
                "(topology not admissible for e compare)\n");
        return -7;
    }

    for (b = 0; b < bond_num; ++b) {
        bond_kn[b] = KN_SCALE * KN_REF;
        bond_ks[b] = KS_FIXED;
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

static int run_bridge(int n_layer, RunRow *row)
{
    CouplingWallOps wall;
    int step, tip_stable = 0, rc, n_px = 0, n_fr = 0;
    double ke = 0, se = 0, kep = 0, resid = 1e9, tip = 0, tip_prev = 0;
    double pf_s, ff_s, max_fn;
    int n_pf, n_ff, n_pp;

    memset(row, 0, sizeof(*row));
    row->n_layer = n_layer;
    row->spacing = SPACING;
    row->R = R_FIXED;
    row->kn_scale = KN_SCALE;

    rc = setup_bridge(n_layer, &n_px, &n_fr);
    if (rc != 0) {
        fprintf(stderr, "[BTD] setup fail rc=%d n_layer=%d\n", rc, n_layer);
        row->pack_valid = 0;
        return 0;
    }
    row->n_sph = sphere_num;
    row->n_bond = bond_num;
    row->n_proxy = n_px;
    row->n_free = n_fr;
    row->coord_mean = mean_coord_free();
    row->n_z_effective = count_z_levels_free();
    row->pack_valid = (bond_num > 0 && n_fr > 0) ? 1 : 0;

    memset(&wall, 0, sizeof(wall));
    wall.apply_fem = tip_load;
    coupling_set_time_mode(COUPLING_TIME_SYNC);
    proto_dt = DT;
    proto_time = 0;
    g_Fz_now = 0;

    for (step = 0; step <= STEPS_MAX; ++step) {
        g_Fz_now = (proto_time < T_RAMP) ? FZ_TIP * (proto_time / T_RAMP) : FZ_TIP;
        coupling_step(&wall, dem_damp, DEM_DAMP);
        if (any_nan()) return 0;
        resid = max_free_resid() / (fabs(FZ_TIP) + 1e-30);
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
    }

    tip_uz(&tip);
    bridge_load_path(&pf_s, &ff_s, &max_fn, &n_pf, &n_ff, &n_pp);
    row->tip = tip;
    row->resid = resid;
    row->steps = step;
    row->pf_fn_sum = pf_s;
    row->ff_fn_sum = ff_s;
    row->max_fn = max_fn;
    row->n_pf = n_pf;
    row->n_ff = n_ff;
    row->n_pp = n_pp;
    {
        double tot = pf_s + ff_s;
        row->share_pf = (tot > 1e-30) ? pf_s / tot : 0.0;
        row->share_ff = (tot > 1e-30) ? ff_s / tot : 0.0;
    }
    row->coord_mean = mean_coord_free();
    /* admissible for ranking: settle + bonds + free–free path census */
    row->ok = (isfinite(tip) && row->pack_valid && n_ff > 0) ? 1 : 0;
    return 1;
}

static double etip(double tip, double tip_pure)
{
    if (fabs(tip_pure) < 1e-18) return 0.0;
    return fabs(tip - tip_pure) / fabs(tip_pure);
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

int main(void)
{
    RunRow rows[MAX_RUNS];
    int nrun = 0, i, pure_steps = 0;
    double tip_pure = 0;
    int layers[N_TOPO] = {1, 2};
    double best_e = 1e9, best_tip = 0;
    int best_layer = -1, best_i = -1;
    int design_met = 0, bridge_verified = 0;
    int n_ok_topo = 0, n_attempt = 0;
    int n_tet_gap = 0;
    FILE *csv, *rep, *gates, *pathf;

    printf("[BTD] Bridge Topology Design Track A — Scheme A (pure layout)\n");
    printf("[BTD] FIXED: R=%.4g SPACING=%.4g kn_scale=%.1f ks=0 gap Proxy\n",
           R_FIXED, SPACING, KN_SCALE);
    printf("[BTD] VAR: section layout T1/T2 only | T3 INFEASIBLE under A\n");
    printf("[BTD] metrics: e_tip, PF/FF, n_sph, n_bond, coord | no chain count\n");
    printf("[BTD] never C0_VERIFIED\n");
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
        fprintf(stderr, "[BTD] pure FEM failed\n");
        free(g_x0); free(g_y0); free(g_z0); free(g_is_fixed);
        prototype_finalize();
        return 1;
    }
    {
        RunRow *r = &rows[nrun++];
        memset(r, 0, sizeof(*r));
        snprintf(r->id, sizeof(r->id), "pure_solid");
        r->tip = tip_pure;
        r->e_tip = 0.0;
        r->spacing = SPACING;
        r->R = R_FIXED;
        r->steps = pure_steps;
        r->ok = 1;
        r->pack_valid = 1;
    }
    printf("[BTD] tip_pure(solid)=%.6e steps=%d\n", tip_pure, pure_steps);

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
        fprintf(stderr, "[BTD] FAIL: tets in gap (%d)\n", n_tet_gap);
        free(g_x0); free(g_y0); free(g_z0); free(g_tet_phys); free(g_is_fixed);
        prototype_finalize();
        return 1;
    }
    printf("[BTD] gap mesh ready | tet_in_gap=%d\n", n_tet_gap);

    for (i = 0; i < N_TOPO; ++i) {
        RunRow r;
        int nl = layers[i];
        n_attempt++;
        printf("[BTD] TOPO T%d n_layer=%d ...\n", nl, nl);
        if (!run_bridge(nl, &r)) {
            fprintf(stderr, "[BTD] run/setup failed T%d (not ranked)\n", nl);
            continue;
        }
        r.e_tip = etip(r.tip, tip_pure);
        snprintf(r.id, sizeof(r.id), "T%d", nl);
        if (nrun < MAX_RUNS) rows[nrun++] = r;
        printf("[BTD]   tip=%.4e e=%.3f n_sph=%d n_bond=%d coord=%.2f "
               "z_eff=%d pack_ok=%d rank_ok=%d PF/FF=%.2f/%.2f\n",
               r.tip, r.e_tip, r.n_sph, r.n_bond, r.coord_mean,
               r.n_z_effective, r.pack_valid, r.ok, r.share_pf, r.share_ff);
        if (r.ok) {
            n_ok_topo++;
            if (r.e_tip < best_e) {
                best_e = r.e_tip;
                best_tip = r.tip;
                best_layer = nl;
                best_i = nrun - 1;
            }
        }
    }

    design_met = (best_e <= E_DESIGN && best_i >= 0) ? 1 : 0;
    bridge_verified = (best_e <= E_ACCEPT && best_i >= 0 &&
                       rows[best_i].n_pf > 0 && rows[best_i].n_ff > 0) ? 1 : 0;

    csv = fopen(OUT_DIR "/curve/campaign.csv", "w");
    if (csv) {
        fprintf(csv,
                "id,n_layer,spacing,R,kn_scale,n_sph,n_bond,n_proxy,n_free,"
                "coord_mean,n_z_effective,"
                "n_pf,n_ff,n_pp,tip,e_tip,resid,pf_fn_sum,ff_fn_sum,"
                "share_pf,share_ff,max_fn,steps,pack_valid,ok\n");
        for (i = 0; i < nrun; ++i) {
            RunRow *r = &rows[i];
            fprintf(csv,
                    "%s,%d,%.6g,%.6g,%.6g,%d,%d,%d,%d,%.8g,%d,"
                    "%d,%d,%d,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
                    "%d,%d,%d\n",
                    r->id, r->n_layer, r->spacing, r->R, r->kn_scale,
                    r->n_sph, r->n_bond, r->n_proxy, r->n_free,
                    r->coord_mean, r->n_z_effective,
                    r->n_pf, r->n_ff, r->n_pp,
                    r->tip, r->e_tip, r->resid,
                    r->pf_fn_sum, r->ff_fn_sum, r->share_pf, r->share_ff,
                    r->max_fn, r->steps, r->pack_valid, r->ok);
        }
        fclose(csv);
    }

    pathf = fopen(OUT_DIR "/report/bridge_load_path.csv", "w");
    if (pathf) {
        fprintf(pathf,
                "id,n_layer,pf_fn_sum,ff_fn_sum,share_pf,share_ff,max_fn,n_pf,n_ff\n");
        for (i = 0; i < nrun; ++i) {
            RunRow *r = &rows[i];
            if (strcmp(r->id, "pure_solid") == 0) continue;
            fprintf(pathf, "%s,%d,%.16e,%.16e,%.16e,%.16e,%.16e,%d,%d\n",
                    r->id, r->n_layer, r->pf_fn_sum, r->ff_fn_sum,
                    r->share_pf, r->share_ff, r->max_fn, r->n_pf, r->n_ff);
        }
        fclose(pathf);
    }

    gates = fopen(OUT_DIR "/report/gates.csv", "w");
    if (gates) {
        fprintf(gates, "gate,result\n");
        fprintf(gates, "baseline,V2_prepartition\n");
        fprintf(gates, "phase,Bridge_Topology_Design\n");
        fprintf(gates, "track,A_section_layers\n");
        fprintf(gates, "scheme,A_fixed_R_SPACING\n");
        fprintf(gates, "topology_DOF,section_layout_only\n");
        fprintf(gates, "T3_status,INFEASIBLE_under_scheme_A\n");
        fprintf(gates, "prepartition_tet_in_gap,%s\n",
                n_tet_gap == 0 ? "PASS" : "FAIL");
        fprintf(gates, "fixed_spacing,%.6g\n", SPACING);
        fprintf(gates, "fixed_R,%.6g\n", R_FIXED);
        fprintf(gates, "fixed_kn_scale,%.6g\n", KN_SCALE);
        fprintf(gates, "fixed_ks,%.6g\n", KS_FIXED);
        fprintf(gates, "tip_pure,%.16e\n", tip_pure);
        fprintf(gates, "best_e_tip,%.16e\n", best_e < 1e100 ? best_e : -1.0);
        fprintf(gates, "best_n_layer,%d\n", best_layer);
        fprintf(gates, "best_tip,%.16e\n", best_tip);
        fprintf(gates, "design_target,%.4f\n", E_DESIGN);
        fprintf(gates, "accept_target,%.4f\n", E_ACCEPT);
        fprintf(gates, "design_met,%s\n", design_met ? "YES" : "NO");
        fprintf(gates, "Bridge_VERIFIED,%s\n", bridge_verified ? "YES" : "NO");
        fprintf(gates, "C0B_VERIFIED,%s\n", bridge_verified ? "YES" : "NO");
        fprintf(gates, "C0_VERIFIED,NEVER_V2\n");
        /* campaign complete if all attempted layouts finished with pack+run ok */
        fprintf(gates, "Topology_Design_COMPLETE,%s\n",
                (n_ok_topo == N_TOPO && n_attempt == N_TOPO) ? "YES" : "NO");
        fprintf(gates, "n_ok_topo,%d\n", n_ok_topo);
        if (best_i >= 0) {
            fprintf(gates, "best_coord_mean,%.8g\n", rows[best_i].coord_mean);
            fprintf(gates, "best_n_sph,%d\n", rows[best_i].n_sph);
            fprintf(gates, "best_n_bond,%d\n", rows[best_i].n_bond);
            fprintf(gates, "best_share_pf,%.16e\n", rows[best_i].share_pf);
            fprintf(gates, "best_share_ff,%.16e\n", rows[best_i].share_ff);
        }
        fclose(gates);
    }

    rep = fopen(OUT_DIR "/report/BTD_Report.md", "w");
    if (rep) {
        fprintf(rep, "# Bridge Topology Design — Track A / Scheme A\n\n");
        fprintf(rep, "**DOF:** section layout only (fixed R, SPACING, kn).  \n");
        fprintf(rep, "**Cases:** T1 (1 layer mid), T2 (2×2). T3 infeasible under A.  \n");
        fprintf(rep, "**Deferred metric:** independent L→R chains.  \n\n");
        fprintf(rep, "## Freeze\n\n");
        fprintf(rep, "| Item | Value |\n|------|-------|\n");
        fprintf(rep, "| SPACING / R | %.4g / %.4g |\n", SPACING, R_FIXED);
        fprintf(rep, "| kn_scale | %.1f |\n", KN_SCALE);
        fprintf(rep, "| tip_pure | %.6e |\n\n", tip_pure);
        fprintf(rep, "## Campaign\n\n");
        fprintf(rep,
                "| ID | n_layer | tip | e_tip | n_sph | n_bond | coord | "
                "share_FF | ok |\n"
                "|----|--------:|----:|------:|------:|-------:|------:|"
                "--------:|:--:|\n");
        for (i = 0; i < nrun; ++i) {
            RunRow *r = &rows[i];
            if (strcmp(r->id, "pure_solid") == 0) continue;
            fprintf(rep, "| %s | %d | %.4e | %.3f | %d | %d | %.2f | %.3f | %s |\n",
                    r->id, r->n_layer, r->tip, r->e_tip, r->n_sph, r->n_bond,
                    r->coord_mean, r->share_ff, r->ok ? "Y" : "N");
        }
        fprintf(rep, "\n## Status\n\n");
        fprintf(rep, "| Item | Value |\n|------|-------|\n");
        fprintf(rep, "| best n_layer | %d |\n", best_layer);
        fprintf(rep, "| best e_tip | %.4f |\n", best_e < 1e100 ? best_e : -1.0);
        fprintf(rep, "| Topology_Design_COMPLETE | %s |\n",
                (n_ok_topo == N_TOPO) ? "YES" : "NO");
        fprintf(rep, "| Bridge_VERIFIED | %s |\n",
                bridge_verified ? "YES" : "NO");
        fclose(rep);
    }

    {
        FILE *t = fopen(OUT_DIR "/report/report.txt", "w");
        if (t) {
            fprintf(t, "scheme=A Topology_Design_COMPLETE=%s Bridge_VERIFIED=%s\n",
                    (n_ok_topo == N_TOPO) ? "YES" : "NO",
                    bridge_verified ? "YES" : "NO");
            fprintf(t, "best_n_layer=%d e=%.4f tip_sym=%.6e pure=%.6e\n",
                    best_layer, best_e < 1e100 ? best_e : -1.0, best_tip, tip_pure);
            if (best_i >= 0)
                fprintf(t, "n_sph=%d n_bond=%d coord=%.2f PF/FF=%.3f/%.3f\n",
                        rows[best_i].n_sph, rows[best_i].n_bond,
                        rows[best_i].coord_mean,
                        rows[best_i].share_pf, rows[best_i].share_ff);
            fclose(t);
        }
    }

    printf("[BTD] DONE scheme=A Topology_Design_COMPLETE=%s Bridge_VERIFIED=%s "
           "best_T=%d e=%.3f n_ok=%d/%d\n",
           (n_ok_topo == N_TOPO) ? "YES" : "NO",
           bridge_verified ? "YES" : "NO",
           best_layer, best_e < 1e100 ? best_e : -1.0, n_ok_topo, N_TOPO);

    free(g_x0); free(g_y0); free(g_z0); free(g_tet_phys); free(g_is_fixed);
    prototype_finalize();
    return isfinite(tip_pure) ? 0 : 1;
}
