/*
 * Phase V2-Implementation — Equivalent Bridge Stiffness Calibration
 *
 * Baseline V2 (Pre-partition) only. Never writes C0_VERIFIED.
 *
 * Order (frozen):
 *   1) Bridge Topology (SPACING / R → layers)
 *   2) Equivalent Material (kn scale; ks=0 for elastic screen)
 *   3) Interface (deferred — only if bridge OK and path PF-dominated)
 *
 * Observables: tip vs solid pure FEM + Bridge Load Path (PF/FF |Fn|).
 *
 * Spec: docs/VERIF_Baseline_V2_Equivalent_Bridge.md
 * Build: make equiv_bridge  → Result/EquivBridge_Calib/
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

#define OUT_DIR "Result/EquivBridge_Calib"

#define L_BEAM     CANT_L_BEAM
#define W_BEAM     CANT_W_BEAM
#define H_BEAM     CANT_H_BEAM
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
/* Material reference scale fixed — independent of packing spacing */
#define SPACING_REF 0.005
#define KN_REF      (E_MAT * SPACING_REF)

#define RESID_TOL  0.20
#define KE_SE_TOL  0.08
/* Provisional V2 targets (Physics Reset — not V1 5.9% / 10%/15%) */
#define E_DESIGN   0.25
#define E_ACCEPT   0.50

#define MAX_RUNS   64
#define MAX_BC_NODES 512

static double *g_x0, *g_y0, *g_z0;
static double g_Fz_now;
static int *g_tet_phys;
static int g_fixed[MAX_BC_NODES], g_tip[MAX_BC_NODES];
static int g_n_fixed, g_n_tip;
static unsigned char *g_is_fixed;

typedef struct RunRow {
    char id[48];
    char phase[24]; /* pure | topo | mat | retest */
    double spacing;
    double r_sph;
    double kn_scale;
    int n_sph;
    int n_bond;
    int n_ff, n_pf, n_pp;
    int n_proxy, n_free;
    double tip;
    double e_tip;
    double resid;
    double pf_fn_sum, ff_fn_sum, max_fn;
    double share_pf, share_ff;
    int steps;
    int ok;
} RunRow;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\EquivBridge_Calib mkdir Result\\EquivBridge_Calib");
    system("if not exist Result\\EquivBridge_Calib\\report mkdir Result\\EquivBridge_Calib\\report");
    system("if not exist Result\\EquivBridge_Calib\\curve mkdir Result\\EquivBridge_Calib\\curve");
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
    printf("[EBC] mesh %s | nodes=%d tets=%d fixed=%d tip=%d\n",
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

/* Bridge Load Path: PF = Proxy–Free, FF = Free–Free, PP = Proxy–Proxy */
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

static int geom_prepart_ok(int *n_tet_gap, int *n_sph_gap)
{
    int t, i;
    const double lo = CANT_GAP_XMIN + 1e-9;
    const double hi = CANT_GAP_XMAX - 1e-9;
    *n_tet_gap = *n_sph_gap = 0;
    for (t = 0; t < tet_num; ++t) {
        double cx = 0.25 * (node_x[tet_node1[t]] + node_x[tet_node2[t]] +
                            node_x[tet_node3[t]] + node_x[tet_node4[t]]);
        if (cx > lo && cx < hi) (*n_tet_gap)++;
    }
    for (i = 0; i < sphere_num; ++i)
        if (sphere_x[i] > lo && sphere_x[i] < hi) (*n_sph_gap)++;
    return (*n_tet_gap == 0 && *n_sph_gap > 0) ? 1 : 0;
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

/* spacing, r, kn_scale → kn_abs = kn_scale * KN_REF (fixed ref) */
static int setup_bridge(double spacing, double kn_scale,
                        int *n_proxy_out, int *n_free_out)
{
    GeometryExtractConfig gcfg;
    ProtoGeometryContext gctx;
    GeometryMask mask;
    PackingBox box;
    ParticlePackReport prep;
    double R = 0.5 * spacing;
    double mass = RHO_MAT * spacing * spacing * spacing;
    double iface = 0.5 * spacing;
    double shell = spacing;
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
        sphere_generate_in_box(&box, R, mass, spacing, PACK_SCHEME_SC) != 0 ||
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
    proto_bond_gap_tol = 1e-6 * R;
    proto_bond_rcut = spacing * 1.42;
    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) return -5;

    for (b = 0; b < bond_num; ++b) {
        bond_kn[b] = kn_scale * KN_REF;
        bond_ks[b] = 0.0;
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

static int run_bridge(double spacing, double kn_scale, RunRow *row)
{
    CouplingWallOps wall;
    int step, tip_stable = 0, rc, n_px = 0, n_fr = 0;
    double ke = 0, se = 0, kep = 0, resid = 1e9, tip = 0, tip_prev = 0;
    double pf_s, ff_s, max_fn;
    int n_pf, n_ff, n_pp;

    memset(row, 0, sizeof(*row));
    row->spacing = spacing;
    row->r_sph = 0.5 * spacing;
    row->kn_scale = kn_scale;

    rc = setup_bridge(spacing, kn_scale, &n_px, &n_fr);
    if (rc != 0) {
        fprintf(stderr, "[EBC] setup fail rc=%d sp=%.4g kn=%.2f\n",
                rc, spacing, kn_scale);
        return 0;
    }
    row->n_sph = sphere_num;
    row->n_bond = bond_num;
    row->n_proxy = n_px;
    row->n_free = n_fr;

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
    row->ok = isfinite(tip) ? 1 : 0;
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
    /* Topology: packing spacing (R = spacing/2). Smaller → denser bridge layers. */
    double topo_sp[] = {0.006, 0.005, 0.004, 0.003};
    int n_topo = 4;
    double mat_kn[] = {1.0, 2.0, 5.0, 10.0, 20.0, 50.0};
    int n_mat = 6;
    double best_e = 1e9, best_sp = 0.005, best_kn = 1.0, best_tip = 0;
    int best_i = -1;
    int bridge_verified = 0, design_met = 0;
    int n_tet_gap = 0, n_sph_gap = 0;
    FILE *csv, *rep, *gates, *pathf;

    printf("[EBC] Equivalent Bridge Stiffness Calibration (V2)\n");
    printf("[EBC] Topology → Material | design e≤%.0f%% accept e≤%.0f%%\n",
           100.0 * E_DESIGN, 100.0 * E_ACCEPT);
    printf("[EBC] kn_ref = E * %.4g (fixed); never C0_VERIFIED\n", SPACING_REF);
    ensure_dirs();

    if (prototype_initialize(8192, 16384, 16384, 131072) != 0) return 1;

    /* Pure FEM ruler on solid continuum */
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
        fprintf(stderr, "[EBC] pure FEM failed\n");
        free(g_x0); free(g_y0); free(g_z0); free(g_is_fixed);
        prototype_finalize();
        return 1;
    }
    {
        RunRow *r = &rows[nrun++];
        memset(r, 0, sizeof(*r));
        snprintf(r->id, sizeof(r->id), "pure_solid");
        snprintf(r->phase, sizeof(r->phase), "pure");
        r->tip = tip_pure;
        r->e_tip = 0.0;
        r->steps = pure_steps;
        r->ok = 1;
    }
    printf("[EBC] tip_pure(solid)=%.6e steps=%d\n", tip_pure, pure_steps);

    /* Gap mesh for all bridge runs */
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
    if (!geom_prepart_ok(&n_tet_gap, &n_sph_gap)) {
        /* pre-sphere: only tet_gap; allow tet=0; sph rechecked after pack */
        if (n_tet_gap != 0) {
            fprintf(stderr, "[EBC] FAIL: tets still in gap (%d)\n", n_tet_gap);
            free(g_x0); free(g_y0); free(g_z0); free(g_tet_phys); free(g_is_fixed);
            prototype_finalize();
            return 1;
        }
    }
    printf("[EBC] gap mesh ready | tet_in_gap=%d\n", n_tet_gap);

    /* ---- Phase 1: Bridge Topology @ kn_scale=1 ---- */
    for (i = 0; i < n_topo; ++i) {
        RunRow r;
        char id[48];
        snprintf(id, sizeof(id), "topo_sp%.4g", topo_sp[i]);
        printf("[EBC] TOPO %s kn=1.0 ...\n", id);
        if (!run_bridge(topo_sp[i], 1.0, &r)) continue;
        r.e_tip = etip(r.tip, tip_pure);
        snprintf(r.id, sizeof(r.id), "%s", id);
        snprintf(r.phase, sizeof(r.phase), "topo");
        if (nrun < MAX_RUNS) rows[nrun++] = r;
        printf("[EBC]   tip=%.4e e=%.3f n_sph=%d PF/FF share=%.2f/%.2f maxFn=%.3e\n",
               r.tip, r.e_tip, r.n_sph, r.share_pf, r.share_ff, r.max_fn);
        if (r.ok && r.e_tip < best_e) {
            best_e = r.e_tip;
            best_sp = r.spacing;
            best_kn = r.kn_scale;
            best_tip = r.tip;
            best_i = nrun - 1;
        }
    }

    /* ---- Phase 2: Equivalent Material @ best topology ---- */
    printf("[EBC] MAT screen @ best_sp=%.4g (e_best so far=%.3f)\n", best_sp, best_e);
    for (i = 0; i < n_mat; ++i) {
        RunRow r;
        char id[48];
        if (fabs(mat_kn[i] - 1.0) < 1e-12) continue; /* already in topo */
        snprintf(id, sizeof(id), "mat_kn%.0f_sp%.4g", mat_kn[i], best_sp);
        printf("[EBC] MAT %s ...\n", id);
        if (!run_bridge(best_sp, mat_kn[i], &r)) continue;
        r.e_tip = etip(r.tip, tip_pure);
        snprintf(r.id, sizeof(r.id), "%s", id);
        snprintf(r.phase, sizeof(r.phase), "mat");
        if (nrun < MAX_RUNS) rows[nrun++] = r;
        printf("[EBC]   tip=%.4e e=%.3f PF/FF share=%.2f/%.2f\n",
               r.tip, r.e_tip, r.share_pf, r.share_ff);
        if (r.ok && r.e_tip < best_e) {
            best_e = r.e_tip;
            best_sp = r.spacing;
            best_kn = r.kn_scale;
            best_tip = r.tip;
            best_i = nrun - 1;
        }
    }

    design_met = (best_e <= E_DESIGN) ? 1 : 0;
    bridge_verified = (best_e <= E_ACCEPT && best_i >= 0 &&
                       rows[best_i].n_pf > 0 && rows[best_i].n_ff > 0) ? 1 : 0;

    /* CSV campaign */
    csv = fopen(OUT_DIR "/curve/campaign.csv", "w");
    if (csv) {
        fprintf(csv,
                "id,phase,spacing,R,kn_scale,n_sph,n_bond,n_proxy,n_free,"
                "n_pf,n_ff,n_pp,tip,e_tip,resid,pf_fn_sum,ff_fn_sum,"
                "share_pf,share_ff,max_fn,steps,ok\n");
        for (i = 0; i < nrun; ++i) {
            RunRow *r = &rows[i];
            fprintf(csv,
                    "%s,%s,%.6g,%.6g,%.6g,%d,%d,%d,%d,%d,%d,%d,"
                    "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%d,%d\n",
                    r->id, r->phase, r->spacing, r->r_sph, r->kn_scale,
                    r->n_sph, r->n_bond, r->n_proxy, r->n_free,
                    r->n_pf, r->n_ff, r->n_pp,
                    r->tip, r->e_tip, r->resid,
                    r->pf_fn_sum, r->ff_fn_sum, r->share_pf, r->share_ff,
                    r->max_fn, r->steps, r->ok);
        }
        fclose(csv);
    }

    pathf = fopen(OUT_DIR "/report/bridge_load_path.csv", "w");
    if (pathf) {
        fprintf(pathf, "id,phase,pf_fn_sum,ff_fn_sum,share_pf,share_ff,max_fn,n_pf,n_ff\n");
        for (i = 0; i < nrun; ++i) {
            RunRow *r = &rows[i];
            if (strcmp(r->phase, "pure") == 0) continue;
            fprintf(pathf, "%s,%s,%.16e,%.16e,%.16e,%.16e,%.16e,%d,%d\n",
                    r->id, r->phase, r->pf_fn_sum, r->ff_fn_sum,
                    r->share_pf, r->share_ff, r->max_fn, r->n_pf, r->n_ff);
        }
        fclose(pathf);
    }

    gates = fopen(OUT_DIR "/report/gates.csv", "w");
    if (gates) {
        fprintf(gates, "gate,result\n");
        fprintf(gates, "baseline,V2_prepartition\n");
        fprintf(gates, "phase,EquivBridge_Calibration\n");
        fprintf(gates, "prepartition_tet_in_gap,%s\n",
                n_tet_gap == 0 ? "PASS" : "FAIL");
        fprintf(gates, "tip_pure,%.16e\n", tip_pure);
        fprintf(gates, "best_e_tip,%.16e\n", best_e);
        fprintf(gates, "best_spacing,%.6g\n", best_sp);
        fprintf(gates, "best_kn_scale,%.6g\n", best_kn);
        fprintf(gates, "best_tip,%.16e\n", best_tip);
        fprintf(gates, "design_target,%.4f\n", E_DESIGN);
        fprintf(gates, "accept_target,%.4f\n", E_ACCEPT);
        fprintf(gates, "design_met,%s\n", design_met ? "YES" : "NO");
        fprintf(gates, "Bridge_VERIFIED,%s\n", bridge_verified ? "YES" : "NO");
        fprintf(gates, "C0B_VERIFIED,%s\n", bridge_verified ? "YES" : "NO");
        fprintf(gates, "C0_VERIFIED,NEVER_V2\n");
        if (best_i >= 0) {
            fprintf(gates, "best_share_pf,%.16e\n", rows[best_i].share_pf);
            fprintf(gates, "best_share_ff,%.16e\n", rows[best_i].share_ff);
            fprintf(gates, "best_pf_fn_sum,%.16e\n", rows[best_i].pf_fn_sum);
            fprintf(gates, "best_ff_fn_sum,%.16e\n", rows[best_i].ff_fn_sum);
        }
        fclose(gates);
    }

    rep = fopen(OUT_DIR "/report/EBC_Report.md", "w");
    if (rep) {
        fprintf(rep, "# Equivalent Bridge Stiffness Calibration (Baseline V2)\n\n");
        fprintf(rep, "**Phase:** V2-Implementation  \n");
        fprintf(rep, "**Architecture:** LEFT | GAP | RIGHT + DEM fill  \n");
        fprintf(rep, "**Identity:** `Bridge_VERIFIED` (never `C0_VERIFIED`)  \n\n");
        fprintf(rep, "## Ruler\n\n");
        fprintf(rep, "| Item | Value |\n|------|-------|\n");
        fprintf(rep, "| tip_pure (solid mesh) | %.6e |\n", tip_pure);
        fprintf(rep, "| design e_tip | ≤ %.0f%% |\n", 100.0 * E_DESIGN);
        fprintf(rep, "| accept e_tip | ≤ %.0f%% |\n", 100.0 * E_ACCEPT);
        fprintf(rep, "| kn_ref | E×%.4g (fixed) |\n\n", SPACING_REF);
        fprintf(rep, "## Best\n\n");
        fprintf(rep, "| Item | Value |\n|------|-------|\n");
        fprintf(rep, "| spacing | %.4g |\n", best_sp);
        fprintf(rep, "| kn_scale | %.2f |\n", best_kn);
        fprintf(rep, "| tip_sym | %.6e |\n", best_tip);
        fprintf(rep, "| e_tip | %.4f |\n", best_e);
        fprintf(rep, "| Bridge_VERIFIED | **%s** |\n\n",
                bridge_verified ? "YES" : "NO");
        if (best_i >= 0) {
            fprintf(rep, "### Bridge Load Path (best)\n\n");
            fprintf(rep, "| Class | sum\\|Fn\\| | share |\n|-------|----------|-------|\n");
            fprintf(rep, "| PF | %.6e | %.3f |\n",
                    rows[best_i].pf_fn_sum, rows[best_i].share_pf);
            fprintf(rep, "| FF | %.6e | %.3f |\n",
                    rows[best_i].ff_fn_sum, rows[best_i].share_ff);
            fprintf(rep, "| max\\|Fn\\| | %.6e | — |\n\n", rows[best_i].max_fn);
        }
        fprintf(rep, "## Order executed\n\n");
        fprintf(rep, "1. Bridge Topology (spacing screen, kn=1)\n");
        fprintf(rep, "2. Equivalent Material (kn screen @ best spacing)\n");
        fprintf(rep, "3. Interface — deferred (next if Bridge soft-pass but PF-dominated)\n\n");
        fprintf(rep, "Campaign: `curve/campaign.csv` · Load path: `report/bridge_load_path.csv`\n");
        fclose(rep);
    }

    {
        FILE *t = fopen(OUT_DIR "/report/report.txt", "w");
        if (t) {
            fprintf(t, "Bridge_VERIFIED=%s design_met=%s e=%.4f sp=%.4g kn=%.1f\n",
                    bridge_verified ? "YES" : "NO",
                    design_met ? "YES" : "NO",
                    best_e, best_sp, best_kn);
            fprintf(t, "tip pure=%.6e best_sym=%.6e\n", tip_pure, best_tip);
            if (best_i >= 0)
                fprintf(t, "load_path PF/FF share=%.3f/%.3f\n",
                        rows[best_i].share_pf, rows[best_i].share_ff);
            fclose(t);
        }
    }

    printf("[EBC] DONE Bridge_VERIFIED=%s e=%.3f sp=%.4g kn=%.1f tip_sym=%.4e\n",
           bridge_verified ? "YES" : "NO", best_e, best_sp, best_kn, best_tip);

    free(g_x0); free(g_y0); free(g_z0); free(g_tet_phys); free(g_is_fixed);
    prototype_finalize();
    /* Exit 0 if campaign completed with finite pure; Bridge_VERIFIED optional */
    return isfinite(tip_pure) ? 0 : 1;
}
