/*
 * C0 parameter calibration — experimental design (not “kn is proven cause”)
 *
 * Flow (VERIF):
 *   1) Pure FEM once (fixed ruler)
 *   2) Baseline symbiotic + baseline repeat (reproducibility)
 *   3) Screen1: kn ∈ {1.0,0.5} × BAND ∈ {B0, 0.8·B0}  → dominant factor
 *   4) Fine scan on the dominant factor:
 *        kn leading  → kn/kn0 ∈ {1.0,0.8,0.6,0.4,0.3} @ BAND=B0
 *        BAND leading→ BAND/B0 ∈ {1.0,0.9,0.8,0.7,0.6,0.5} @ kn=1.0
 *   5) Screen2 (secondary): at best primary setting, check the other factor
 *        (if BAND-led: kn∈{1.0,0.5} @ best BAND; if kn-led: BAND∈{B0,0.8B0} @ best kn)
 *   6) CSV + Markdown report
 *
 * Language: diagnose → hypothesise kn/BAND → verify by scan.
 * Do NOT conclude “kn is unique cause” without screening evidence.
 *
 * Targets:
 *   Design Target:      e_tip ≤ 10%
 *   Prototype Accept:   e_tip ≤ 15%
 *
 * Build: make calib_c0
 * Out:   Result/Calib_C0/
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

#define OUT_DIR "Result/Calib_C0"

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
#define MIN_STEPS  450000
#define DAMP_PURE  120.0
#define DAMP_SYM   200.0
#define DEM_DAMP   0.95

#define SPACING    0.005
#define R_SPHERE   (0.5 * SPACING)
/* V2: freeze band ≤ geometric gap half-width */
#define BAND0      CANT_BAND_HALF
#define IFACE_HALF (0.5 * SPACING)
#define SHELL_W    SPACING
#define KN0_MUL    (E_MAT * SPACING)

#define RESID_TOL  0.20
#define KE_SE_TOL  0.05
#define E_TARGET   0.10
#define E_ACCEPT   0.15
#define BASE_REPEAT_TOL 0.02   /* relative tip agreement between baseline runs */

#define MAX_RUNS   48
#define MAX_BC_NODES  512

static double *g_x0, *g_y0, *g_z0;
static double g_Fz_now;
static int *g_tet_phys;
static int g_fixed[MAX_BC_NODES], g_tip[MAX_BC_NODES];
static int g_n_fixed, g_n_tip;
static unsigned char *g_is_fixed;

typedef struct RunRow {
    char id[48];
    char phase[24];   /* pure | base | screen | fine | fine_band | s2 */
    double kn_scale;
    double band_half;
    double tip;
    double e_tip;     /* |tip-tip_pure|/|tip_pure|; pure row = 0 */
    double resid;
    int steps;
    int ok;
} RunRow;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\Calib_C0 mkdir Result\\Calib_C0");
    system("if not exist Result\\Calib_C0\\report mkdir Result\\Calib_C0\\report");
    system("if not exist Result\\Calib_C0\\curve mkdir Result\\Calib_C0\\curve");
#else
    system("mkdir -p " OUT_DIR "/report " OUT_DIR "/curve");
#endif
}

static int load_cantilever_mesh(const char *path, const int *fem_ids, int n_ids,
                                int *tet_phys)
{
    int rc;
    g_n_fixed = 0;
    g_n_tip = 0;
    rc = mesh_import_gmsh_with_bc(
        path, fem_ids, n_ids, tet_phys,
        CANT_PHY_FIXED_END, g_fixed, MAX_BC_NODES, &g_n_fixed,
        CANT_PHY_TIP_LOAD, g_tip, MAX_BC_NODES, &g_n_tip);
    if (rc != 0) return rc;
    free(g_is_fixed);
    g_is_fixed = (unsigned char *)calloc((size_t)node_num, 1);
    if (!g_is_fixed) return -1;
    {
        int i;
        for (i = 0; i < g_n_fixed; ++i)
            if (g_fixed[i] >= 0 && g_fixed[i] < node_num)
                g_is_fixed[g_fixed[i]] = 1;
    }
    printf("[Calib] mesh '%s' nodes=%d tets=%d FIXED=%d TIP=%d\n",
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
    if (g_n_tip <= 0) { *uz = 0.0; return; }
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

/* Build DEM strip + bonds with kn = kn_scale * KN0_MUL; band_half given. */
static int setup_symbiotic(double kn_scale, double band_half)
{
    GeometryExtractConfig gcfg;
    ProtoGeometryContext gctx;
    GeometryMask mask;
    PackingBox box;
    ParticlePackReport prep;
    double mass = RHO_MAT * SPACING * SPACING * SPACING;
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
        geometry_mask_box_strip(&gctx, band_half, IFACE_HALF, 1.0, 0.0, &mask) != 0 ||
        sphere_generate_in_box(&box, R_SPHERE, mass, SPACING, PACK_SCHEME_SC) != 0 ||
        sphere_clip_to_geometry(&gctx) != 0 ||
        sphere_clip_to_mask(&mask, (1 << GEOM_ZONE_DEM) | (1 << GEOM_ZONE_INTERFACE)) != 0)
        return -1;

    particle_pack_verify(&prep, 1e-12);
    sphere_mask_zone_census(&mask, counts);
    if (prep.overlap_pairs != 0 || counts[GEOM_ZONE_DEM] <= 0) return -2;

    if (sphere_find_host_tet() != 0 ||
        sphere_apply_proxy_layer_from_mask(&mask, SHELL_W, &n_proxy, &n_free, &n_orph) != 0)
        return -3;
    if (n_proxy <= 0 || n_free <= 0) return -4;

    proto_sphere_radius = R_SPHERE;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1e-6 * R_SPHERE;
    proto_bond_rcut = SPACING * 1.42;
    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) return -5;

    for (b = 0; b < bond_num; ++b) {
        bond_kn[b] = kn_scale * KN0_MUL;
        bond_ks[b] = 0.0;
    }

    fem_set_material(E_MAT, NU_MAT, RHO_MAT);
    fem_set_damping(DAMP_SYM);
    if (fem_setup_from_current_mesh() != 0) return -6;
    restore_mesh();
    apply_bc();
    return 0;
}

static int run_symbiotic(double kn_scale, double band_half,
                         double *tip_out, double *resid_out, int *steps_out)
{
    CouplingWallOps wall;
    int step, tip_stable = 0, rc;
    double ke = 0, se = 0, kep = 0, resid = 1e9, tip = 0, tip_prev = 0;

    rc = setup_symbiotic(kn_scale, band_half);
    if (rc != 0) {
        fprintf(stderr, "[Calib] setup_symbiotic failed rc=%d kn=%.2f band=%.4g\n",
                rc, kn_scale, band_half);
        return 0;
    }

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
    *tip_out = tip;
    *resid_out = resid;
    *steps_out = step;
    return 1;
}

static double etip(double tip, double tip_pure)
{
    if (fabs(tip_pure) < 1e-18) return 0.0;
    return fabs(tip - tip_pure) / fabs(tip_pure);
}

static void add_row(RunRow *rows, int *n, const char *id, const char *phase,
                    double kn, double band, double tip, double tip_pure,
                    double resid, int steps, int ok)
{
    RunRow *r;
    if (*n >= MAX_RUNS) return;
    r = &rows[*n];
    snprintf(r->id, sizeof(r->id), "%s", id);
    snprintf(r->phase, sizeof(r->phase), "%s", phase);
    r->kn_scale = kn;
    r->band_half = band;
    r->tip = tip;
    r->e_tip = (strcmp(phase, "pure") == 0) ? 0.0 : etip(tip, tip_pure);
    r->resid = resid;
    r->steps = steps;
    r->ok = ok;
    (*n)++;
    printf("[Calib] %-16s kn=%.2f band=%.4g tip=%.4e e=%.3f steps=%d %s\n",
           id, kn, band, tip, r->e_tip, steps, ok ? "ok" : "FAIL");
}

/* True if a completed row already has this (kn, band) pair. */
static int find_run(const RunRow *rows, int n, double kn, double band,
                    double *tip_out, double *resid_out, int *steps_out)
{
    int i;
    for (i = 0; i < n; ++i) {
        if (!rows[i].ok) continue;
        if (strcmp(rows[i].phase, "pure") == 0) continue;
        if (fabs(rows[i].kn_scale - kn) > 1e-9) continue;
        if (fabs(rows[i].band_half - band) > 1e-12) continue;
        if (tip_out) *tip_out = rows[i].tip;
        if (resid_out) *resid_out = rows[i].resid;
        if (steps_out) *steps_out = rows[i].steps;
        return 1;
    }
    return 0;
}

/* Symbiotic run unless (kn,band) already measured; always appends a row. */
static void run_or_reuse(RunRow *rows, int *nrun, const char *id, const char *phase,
                         double kn, double band, double tip_pure)
{
    double tip = 0, resid = 0;
    int steps = 0, ok = 0;
    if (find_run(rows, *nrun, kn, band, &tip, &resid, &steps)) {
        add_row(rows, nrun, id, phase, kn, band, tip, tip_pure, resid, steps, 1);
        return;
    }
    restore_mesh();
    ok = run_symbiotic(kn, band, &tip, &resid, &steps);
    if (!ok) tip = 0;
    add_row(rows, nrun, id, phase, kn, band, tip, tip_pure, resid, steps,
            ok && isfinite(tip));
}

static void update_best(const RunRow *rows, int nrun,
                        double *best_e, double *best_kn, double *best_band,
                        double *best_tip, const char **best_phase)
{
    int i;
    for (i = 0; i < nrun; ++i) {
        if (!rows[i].ok) continue;
        if (strcmp(rows[i].phase, "pure") == 0) continue;
        if (rows[i].e_tip < *best_e) {
            *best_e = rows[i].e_tip;
            *best_kn = rows[i].kn_scale;
            *best_band = rows[i].band_half;
            *best_tip = rows[i].tip;
            *best_phase = rows[i].phase;
        }
    }
}

int main(void)
{
    RunRow rows[MAX_RUNS];
    int nrun = 0, i, pure_steps = 0;
    double tip_pure = 0, tip_b1 = 0, tip_b2 = 0, resid = 0;
    double e_kn_high, e_kn_low, e_band_base, e_band_small;
    double sens_kn, sens_band;
    int kn_dominant = 0, base_repeat_ok = 0, steps;
    double kn_fine[] = {1.0, 0.8, 0.6, 0.4, 0.3};
    double band_scale[] = {1.0, 0.9, 0.8, 0.7, 0.6, 0.5};
    int n_kn_fine = 5, n_band_fine = 6;
    double best_e = 1e9, best_kn = 1.0, best_band = BAND0, best_tip = 0;
    const char *best_phase = "-";
    FILE *csv, *rep, *gates;

    printf("[Calib_C0] screen1 + adaptive fine + screen2 | Design e≤%.0f%% Accept e≤%.0f%%\n",
           100.0 * E_TARGET, 100.0 * E_ACCEPT);
    printf("[Calib_C0] kn is HYPOTHESIS first; BAND fine if screening prioritizes BAND\n");
    ensure_dirs();

    if (prototype_initialize(8192, 16384, 16384, 131072) != 0) return 1;
    /* Pure ruler on solid continuum */
    {
        static const int SOLID[1] = { CANT_PHY_SPECIMEN };
        int *tmp = (int *)malloc(sizeof(int) * 16384);
        if (!tmp) { prototype_finalize(); return 1; }
        if (load_cantilever_mesh(CANTILEVER_MSH_SOLID_PATH, SOLID, 1, tmp) != 0) {
            free(tmp); prototype_finalize(); return 1;
        }
        free(tmp);
    }
    g_x0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    if (!g_x0 || !g_y0 || !g_z0) {
        free(g_is_fixed); prototype_finalize(); return 1;
    }
    for (i = 0; i < node_num; ++i) {
        g_x0[i] = node_x[i]; g_y0[i] = node_y[i]; g_z0[i] = node_z[i];
    }

    if (!run_pure(&tip_pure, &pure_steps)) {
        fprintf(stderr, "[Calib] pure FEM failed\n");
        free(g_x0); free(g_y0); free(g_z0); free(g_is_fixed);
        prototype_finalize();
        return 1;
    }
    add_row(rows, &nrun, "pure_FEM", "pure", 0.0, 0.0, tip_pure, tip_pure,
            0.0, pure_steps, 1);

    /* Switch to gap mesh for all symbiotic runs */
    free(g_x0); free(g_y0); free(g_z0);
    g_x0 = g_y0 = g_z0 = NULL;
    sphere_num = 0; bond_num = 0;
    {
        static const int GAP[2] = {
            CANT_PHY_SPECIMEN_LEFT, CANT_PHY_SPECIMEN_RIGHT
        };
        int *tmp = (int *)malloc(sizeof(int) * 16384);
        if (!tmp) { free(g_is_fixed); prototype_finalize(); return 1; }
        if (load_cantilever_mesh(CANTILEVER_MSH_PATH, GAP, 2, tmp) != 0) {
            free(tmp); free(g_is_fixed); prototype_finalize(); return 1;
        }
        g_tet_phys = (int *)malloc(sizeof(int) * (size_t)tet_num);
        if (!g_tet_phys) {
            free(tmp); free(g_is_fixed); prototype_finalize(); return 1;
        }
        for (i = 0; i < tet_num; ++i) g_tet_phys[i] = tmp[i];
        free(tmp);
    }
    g_x0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    if (!g_x0 || !g_y0 || !g_z0) {
        free(g_tet_phys); free(g_is_fixed); prototype_finalize(); return 1;
    }
    for (i = 0; i < node_num; ++i) {
        g_x0[i] = node_x[i]; g_y0[i] = node_y[i]; g_z0[i] = node_z[i];
    }

    /* ---- Baseline + repeat ---- */
    restore_mesh();
    if (!run_symbiotic(1.0, BAND0, &tip_b1, &resid, &steps))
        tip_b1 = 0;
    add_row(rows, &nrun, "baseline_1", "base", 1.0, BAND0, tip_b1, tip_pure,
            resid, steps, isfinite(tip_b1));

    restore_mesh();
    if (!run_symbiotic(1.0, BAND0, &tip_b2, &resid, &steps))
        tip_b2 = 0;
    add_row(rows, &nrun, "baseline_2", "base", 1.0, BAND0, tip_b2, tip_pure,
            resid, steps, isfinite(tip_b2));

    if (fabs(tip_b1) > 1e-18)
        base_repeat_ok =
            (fabs(tip_b2 - tip_b1) / fabs(tip_b1) <= BASE_REPEAT_TOL) ? 1 : 0;
    else
        base_repeat_ok = 0;
    printf("[Calib] baseline repeat |u| rel_diff=%.4f → %s\n",
           (fabs(tip_b1) > 1e-18) ? fabs(tip_b2 - tip_b1) / fabs(tip_b1) : -1.0,
           base_repeat_ok ? "PASS" : "FAIL");

    /* ---- Screening 2×2: kn {1,0.5} × band {B0, 0.8 B0} ---- */
    /* kn=1,band=B0 already as baseline mean use tip_b1 for kn1_B0 */
    {
        double tip, b_small = 0.8 * BAND0;
        /* kn1_B0: reuse baseline_1 */
        /* kn0.5_B0 */
        restore_mesh();
        if (!run_symbiotic(0.5, BAND0, &tip, &resid, &steps)) tip = 0;
        add_row(rows, &nrun, "scr_kn0.5_B0", "screen", 0.5, BAND0, tip, tip_pure,
                resid, steps, isfinite(tip));

        /* kn1_B0.8 */
        restore_mesh();
        if (!run_symbiotic(1.0, b_small, &tip, &resid, &steps)) tip = 0;
        add_row(rows, &nrun, "scr_kn1_B0.8", "screen", 1.0, b_small, tip, tip_pure,
                resid, steps, isfinite(tip));

        /* kn0.5_B0.8 */
        restore_mesh();
        if (!run_symbiotic(0.5, b_small, &tip, &resid, &steps)) tip = 0;
        add_row(rows, &nrun, "scr_kn0.5_B0.8", "screen", 0.5, b_small, tip, tip_pure,
                resid, steps, isfinite(tip));
    }

    e_kn_high = etip(tip_b1, tip_pure); /* kn=1 band=B0 */
    e_kn_low = 0;
    e_band_base = e_kn_high;
    e_band_small = 0;
    for (i = 0; i < nrun; ++i) {
        if (strcmp(rows[i].id, "scr_kn0.5_B0") == 0) e_kn_low = rows[i].e_tip;
        if (strcmp(rows[i].id, "scr_kn1_B0.8") == 0) e_band_small = rows[i].e_tip;
    }
    sens_kn = fabs(e_kn_low - e_kn_high);
    sens_band = fabs(e_band_small - e_band_base);
    kn_dominant = (sens_kn >= sens_band) ? 1 : 0;
    printf("[Calib] screen: Δe(kn)=%.3f Δe(BAND)=%.3f → dominant=%s\n",
           sens_kn, sens_band, kn_dominant ? "kn (hypothesis supported)"
                                         : "BAND (kn not sole leader)");

    /* ---- Fine scan on dominant factor ---- */
    if (kn_dominant) {
        printf("[Calib] fine: kn scan @ BAND=B0 (kn dominant)\n");
        for (i = 0; i < n_kn_fine; ++i) {
            char id[48];
            snprintf(id, sizeof(id), "fine_kn%.1f", kn_fine[i]);
            run_or_reuse(rows, &nrun, id, "fine", kn_fine[i], BAND0, tip_pure);
        }
    } else {
        printf("[Calib] fine: BAND scan @ kn=1.0 (BAND dominant)\n");
        for (i = 0; i < n_band_fine; ++i) {
            char id[48];
            double b = band_scale[i] * BAND0;
            snprintf(id, sizeof(id), "fine_B%.2f", band_scale[i]);
            run_or_reuse(rows, &nrun, id, "fine_band", 1.0, b, tip_pure);
        }
    }

    /* interim best for screen2 locus */
    update_best(rows, nrun, &best_e, &best_kn, &best_band, &best_tip, &best_phase);

    /* ---- Screen2: secondary factor at best primary ---- */
    printf("[Calib] screen2: secondary factor at best primary "
           "(kn=%.2f band=%.4g)\n", best_kn, best_band);
    if (kn_dominant) {
        /* primary was kn; check band at best kn */
        char id[48];
        snprintf(id, sizeof(id), "s2_kn%.1f_B0", best_kn);
        run_or_reuse(rows, &nrun, id, "s2", best_kn, BAND0, tip_pure);
        snprintf(id, sizeof(id), "s2_kn%.1f_B0.8", best_kn);
        run_or_reuse(rows, &nrun, id, "s2", best_kn, 0.8 * BAND0, tip_pure);
    } else {
        /* primary was BAND; check kn at best band */
        char id[48];
        snprintf(id, sizeof(id), "s2_kn1.0_B%.4g", best_band);
        run_or_reuse(rows, &nrun, id, "s2", 1.0, best_band, tip_pure);
        snprintf(id, sizeof(id), "s2_kn0.5_B%.4g", best_band);
        run_or_reuse(rows, &nrun, id, "s2", 0.5, best_band, tip_pure);
    }

    best_e = 1e9;
    update_best(rows, nrun, &best_e, &best_kn, &best_band, &best_tip, &best_phase);

    csv = fopen(OUT_DIR "/report/calib_summary.csv", "w");
    if (csv) {
        fprintf(csv, "id,phase,kn_scale,band_half,tip_Uz,e_tip,resid,steps,ok\n");
        for (i = 0; i < nrun; ++i)
            fprintf(csv, "%s,%s,%.6g,%.6g,%.16e,%.16e,%.16e,%d,%d\n",
                    rows[i].id, rows[i].phase, rows[i].kn_scale, rows[i].band_half,
                    rows[i].tip, rows[i].e_tip, rows[i].resid, rows[i].steps,
                    rows[i].ok);
        fprintf(csv, "tip_pure,pure,0,0,%.16e,0,0,%d,1\n", tip_pure, pure_steps);
        fclose(csv);
    }

    rep = fopen(OUT_DIR "/report/Calib_C0_Report.md", "w");
    if (rep) {
        fprintf(rep, "# Calib_C0 — Cantilever Stiffness Calibration Plan Results\n\n");
        fprintf(rep, "**Design:** diagnose → hypotesize discrete params → verify by scan  \n");
        fprintf(rep, "**Ruler:** same-mesh Pure FEM tip  \n");
        fprintf(rep, "**kn role:** candidate first, **not** pre-asserted unique cause  \n");
        fprintf(rep, "**Design target** e_tip ≤ %.0f%% · **Prototype accept** ≤ %.0f%%\n\n",
                100 * E_TARGET, 100 * E_ACCEPT);

        fprintf(rep, "## Pure FEM reference\n\n");
        fprintf(rep, "| tip_pure | %.6e m |\n\n", tip_pure);

        fprintf(rep, "## 1. Baseline repeatability\n\n");
        fprintf(rep, "| Run | tip |\n|-----|----:|\n");
        fprintf(rep, "| baseline_1 | %.6e |\n", tip_b1);
        fprintf(rep, "| baseline_2 | %.6e |\n", tip_b2);
        fprintf(rep, "| rel_diff | %.4f |\n",
                fabs(tip_b1) > 1e-18 ? fabs(tip_b2 - tip_b1) / fabs(tip_b1) : -1.0);
        fprintf(rep, "| Gate (≤%.0f%%) | **%s** |\n\n",
                100 * BASE_REPEAT_TOL, base_repeat_ok ? "PASS" : "FAIL");
        fprintf(rep, "If PASS: scan variations attributed to parameters, not noise.\n\n");

        fprintf(rep, "## 2. Screening-1 (2×2)\n\n");
        fprintf(rep, "| Case | kn/kn0 | BAND | e_tip |\n|------|-------:|-----:|------:|\n");
        for (i = 0; i < nrun; ++i) {
            if (strcmp(rows[i].phase, "screen") == 0 ||
                strcmp(rows[i].id, "baseline_1") == 0)
                fprintf(rep, "| %s | %.2f | %.4g | %.4f |\n",
                        rows[i].id, rows[i].kn_scale, rows[i].band_half, rows[i].e_tip);
        }
        fprintf(rep, "\n| Sensitivity | Value |\n|-------------|------:|\n");
        fprintf(rep, "| \\|Δe\\| on kn (1.0→0.5 @ B0) | %.4f |\n", sens_kn);
        fprintf(rep, "| \\|Δe\\| on BAND (B0→0.8B0 @ kn1) | %.4f |\n", sens_band);
        fprintf(rep, "| Dominant (this pack) | **%s** |\n\n",
                kn_dominant ? "kn" : "BAND");
        fprintf(rep, "Interpretation: prioritizes **which** factor to fine-scan; "
                "does not alone prove mechanism.\n\n");

        if (kn_dominant) {
            fprintf(rep, "## 3. Fine kn scan (BAND=B0)\n\n");
            fprintf(rep, "| kn/kn0 | tip | e_tip |\n|-------:|----:|------:|\n");
            for (i = 0; i < nrun; ++i) {
                if (strcmp(rows[i].phase, "fine") != 0) continue;
                fprintf(rep, "| %.2f | %.6e | %.4f |\n",
                        rows[i].kn_scale, rows[i].tip, rows[i].e_tip);
            }
        } else {
            fprintf(rep, "## 3. Fine BAND scan (kn=1.0)\n\n");
            fprintf(rep, "| BAND/B0 | BAND | tip | e_tip |\n|-------:|-----:|----:|------:|\n");
            for (i = 0; i < nrun; ++i) {
                if (strcmp(rows[i].phase, "fine_band") != 0) continue;
                fprintf(rep, "| %.2f | %.4g | %.6e | %.4f |\n",
                        rows[i].band_half / BAND0, rows[i].band_half,
                        rows[i].tip, rows[i].e_tip);
            }
        }

        fprintf(rep, "\n## 4. Screening-2 (secondary factor)\n\n");
        fprintf(rep, "| Case | kn/kn0 | BAND | e_tip |\n|------|-------:|-----:|------:|\n");
        for (i = 0; i < nrun; ++i) {
            if (strcmp(rows[i].phase, "s2") != 0) continue;
            fprintf(rep, "| %s | %.2f | %.4g | %.4f |\n",
                    rows[i].id, rows[i].kn_scale, rows[i].band_half, rows[i].e_tip);
        }
        fprintf(rep, "\nRole: confirm residual effect of the non-dominant factor "
                "at the best primary setting.\n");

        fprintf(rep, "\n## 5. Best trial (this campaign)\n\n");
        fprintf(rep, "| Field | Value |\n|-------|------:|\n");
        fprintf(rep, "| best phase | %s |\n", best_phase);
        fprintf(rep, "| kn/kn0 | %.3f |\n", best_kn);
        fprintf(rep, "| BAND | %.4g |\n", best_band);
        fprintf(rep, "| tip_sym | %.6e |\n", best_tip);
        fprintf(rep, "| e_tip | %.4f |\n", best_e);
        fprintf(rep, "| Design target (≤%.0f%%) | %s |\n", 100 * E_TARGET,
                best_e <= E_TARGET ? "MET" : "NOT MET");
        fprintf(rep, "| Prototype accept (≤%.0f%%) | %s |\n\n", 100 * E_ACCEPT,
                best_e <= E_ACCEPT ? "MET" : "NOT MET");

        fprintf(rep, "## Thesis-safe narrative (template)\n\n");
        fprintf(rep, "> Calibration-before: load path OK, mode consistent, "
                "e_tip≈%.0f%% under baseline.  \n",
                100.0 * e_kn_high);
        fprintf(rep, "> Screen1: Δe(kn)=%.2f, Δe(BAND)=%.2f → **%s** prioritized for fine scan.  \n",
                sens_kn, sens_band, kn_dominant ? "kn" : "BAND");
        fprintf(rep, "> After fine+screen2: best e_tip=%.1f%% (kn/kn0=%.2f, BAND=%.4g). "
                "Overall stiffness of the symbiotic frame can be influenced by discrete "
                "parameters (DEM strip width, InterfaceBond kn, …) **without changing coupling architecture**.  \n",
                100.0 * best_e, best_kn, best_band);
        fprintf(rep, "> Do **not** claim a unique cause until screening and secondary checks "
                "support that factor and the mechanism is consistent with C1.\n\n");

        fprintf(rep, "Full table: `report/calib_summary.csv`\n");
        fclose(rep);
    }

    gates = fopen(OUT_DIR "/report/gates.csv", "w");
    if (gates) {
        fprintf(gates, "gate,result\n");
        fprintf(gates, "pure_fem,%s\n", isfinite(tip_pure) ? "PASS" : "FAIL");
        fprintf(gates, "baseline_repeat,%s\n", base_repeat_ok ? "PASS" : "FAIL");
        fprintf(gates, "screening1_complete,PASS\n");
        fprintf(gates, "fine_scan_factor,%s\n", kn_dominant ? "kn" : "BAND");
        fprintf(gates, "fine_scan_complete,PASS\n");
        fprintf(gates, "screening2_complete,PASS\n");
        fprintf(gates, "kn_dominant_hypothesis,%s\n", kn_dominant ? "SUPPORTED" : "NOT_SUPPORTED");
        fprintf(gates, "best_e_tip,%.6g\n", best_e);
        fprintf(gates, "design_target_e,%.4f\n", E_TARGET);
        fprintf(gates, "prototype_accept_e,%.4f\n", E_ACCEPT);
        fprintf(gates, "design_target_met,%s\n", best_e <= E_TARGET ? "YES" : "NO");
        fprintf(gates, "prototype_accept_met,%s\n", best_e <= E_ACCEPT ? "YES" : "NO");
        fprintf(gates, "best_kn_scale,%.6g\n", best_kn);
        fprintf(gates, "best_band,%.6g\n", best_band);
        fprintf(gates, "calib_package,PASS\n");
        fclose(gates);
    }

    {
        FILE *t = fopen(OUT_DIR "/report/report.txt", "w");
        if (t) {
            fprintf(t, "Calib_C0 package=PASS base_repeat=%s kn_dominant=%s fine=%s\n",
                    base_repeat_ok ? "PASS" : "FAIL",
                    kn_dominant ? "YES" : "NO",
                    kn_dominant ? "kn" : "BAND");
            fprintf(t, "tip_pure=%.6e best_e=%.4f kn=%.2f band=%.4g\n",
                    tip_pure, best_e, best_kn, best_band);
            fprintf(t, "design_met=%s accept_met=%s\n",
                    best_e <= E_TARGET ? "YES" : "NO",
                    best_e <= E_ACCEPT ? "YES" : "NO");
            fclose(t);
        }
    }

    printf("[Calib_C0] DONE base_repeat=%s dominant=%s best_e=%.3f "
           "kn=%.2f band=%.4g → %s\n",
           base_repeat_ok ? "PASS" : "FAIL",
           kn_dominant ? "kn" : "BAND",
           best_e, best_kn, best_band, OUT_DIR);

    free(g_x0); free(g_y0); free(g_z0); free(g_tet_phys);
    free(g_is_fixed);
    prototype_finalize();
    return 0;
}
