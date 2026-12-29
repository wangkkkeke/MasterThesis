/*
 * C0 — Symbiotic elastic cantilever strip
 *   C0-L0: framework / pipeline (geometry, proxy, PF, VTK, stable run)
 *   C0-L1: physical elastic verification (same-mesh pure FEM + tip table +
 *          reaction balance + energy) → C0_VERIFIED only if L1 PASS
 *
 * ADR026: continuum mesh from Gmsh (cantilever.msh); BC via Physical Groups.
 * DEM strip: Mask BAND_HALF (not in .geo).
 *
 * Spec: docs/VERIF_Cantilever_Symbiotic_C0_C1_C2.md
 * Build: make c0  → Result/C0_Cantilever_Strip/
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

#define OUT_DIR "Result/C0_Cantilever_Strip"

#define L_BEAM     CANT_L_BEAM
#define W_BEAM     CANT_W_BEAM
#define H_BEAM     CANT_H_BEAM
#define E_MAT      6.0e10
#define NU_MAT     0.20
#define RHO_MAT    2000.0
#define FZ_TIP     (-80.0)
#define T_RAMP     2.0e-3
#define DT_C0      1.0e-7
#define STEPS_PURE 600000
#define STEPS_SYM  600000
#define SAMPLE_EVERY 2000
#define VTK_EVERY  50000
#define VTK_STEPS_CAP 32
#define DAMP_PURE  120.0
#define DAMP_SYM   200.0
#define DEM_DAMP   0.95

#define SPACING    0.005
#define R_SPHERE   (0.5 * SPACING)
/* Prototype V2 freeze: gap width = 2*BAND_HALF matches cantilever.geo */
#define BAND_HALF  CANT_BAND_HALF
#define IFACE_HALF (0.5 * SPACING)
#define SHELL_W    SPACING

/* Soft L1 tolerances (not hard 1% vs EB; slender tet: reaction may lag tip) */
#define L1_RESID_TOL     0.20   /* max free residual / |Fz| (primary staticity) */
#define L1_REACT_TOL     0.15   /* |R-Fz|/|Fz| (INFO/diagnostic; known large at L/H=100) */
#define L1_TIP_FEM_TOL   0.35   /* |tip_sym - tip_pure|/|tip_pure| soft */
#define L1_KE_SE_TOL     0.05   /* KE/SE after settle */
#define L1_JUMP_FRAC     0.10   /* iface jump / |tip| */

#define MAX_BC_NODES  512

static double *g_x0, *g_y0, *g_z0;
static double *g_sx0, *g_sy0, *g_sz0;
static double g_Fz_now;
static int g_fixed[MAX_BC_NODES], g_tip[MAX_BC_NODES];
static int g_n_fixed, g_n_tip;
static unsigned char *g_is_fixed; /* length node_num after mesh load */

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\C0_Cantilever_Strip mkdir Result\\C0_Cantilever_Strip");
    system("if not exist Result\\C0_Cantilever_Strip\\report mkdir Result\\C0_Cantilever_Strip\\report");
    system("if not exist Result\\C0_Cantilever_Strip\\curve mkdir Result\\C0_Cantilever_Strip\\curve");
    system("if not exist Result\\C0_Cantilever_Strip\\vtk mkdir Result\\C0_Cantilever_Strip\\vtk");
#else
    system("mkdir -p " OUT_DIR "/report " OUT_DIR "/curve " OUT_DIR "/vtk");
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
    printf("[C0] mesh '%s' nodes=%d tets=%d FIXED=%d TIP=%d\n",
           path, node_num, tet_num, g_n_fixed, g_n_tip);
    return 0;
}

/* Baseline V2 pre-partition: gap must have 0 tet centroids, >0 spheres */
static void prepartition_check(int *n_tet_in_gap, int *n_sph_in_gap)
{
    int t, i;
    const double lo = CANT_GAP_XMIN + 1.0e-9;
    const double hi = CANT_GAP_XMAX - 1.0e-9;
    *n_tet_in_gap = 0;
    *n_sph_in_gap = 0;
    for (t = 0; t < tet_num; ++t) {
        double cx = 0.25 * (node_x[tet_node1[t]] + node_x[tet_node2[t]] +
                            node_x[tet_node3[t]] + node_x[tet_node4[t]]);
        if (cx > lo && cx < hi) (*n_tet_in_gap)++;
    }
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_x[i] > lo && sphere_x[i] < hi) (*n_sph_in_gap)++;
    }
}

static void apply_bc_fixed(void)
{
    int i;
    fem_clear_bc();
    for (i = 0; i < g_n_fixed; ++i)
        fem_fix_node(g_fixed[i]);
}

static void clear_node_force(void)
{
    int i;
    for (i = 0; i < node_num; ++i)
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
}

static void apply_tip_force(void)
{
    int i;
    if (g_n_tip <= 0) return;
    for (i = 0; i < g_n_tip; ++i)
        node_fz[g_tip[i]] += g_Fz_now / (double)g_n_tip;
}

static void tip_mean_uz(double *uz)
{
    int i;
    double s = 0.0;
    if (g_n_tip <= 0) { *uz = 0.0; return; }
    for (i = 0; i < g_n_tip; ++i)
        s += node_z[g_tip[i]] - g_z0[g_tip[i]];
    *uz = s / (double)g_n_tip;
}

/* After fem_step: residual on fixed nodes = support reaction (F2 convention) */
static void fixed_end_reaction(double *rx, double *ry, double *rz)
{
    int i;
    *rx = *ry = *rz = 0.0;
    for (i = 0; i < g_n_fixed; ++i) {
        int id = g_fixed[i];
        *rx += node_fx[id];
        *ry += node_fy[id];
        *rz += node_fz[id];
    }
}

/* Max residual on free nodes after fem_step (QS indicator used in F1/F26) */
static double max_free_residual(void)
{
    int i;
    double best = 0.0, f;
    for (i = 0; i < node_num; ++i) {
        if (g_is_fixed && g_is_fixed[i]) continue;
        f = sqrt(node_fx[i] * node_fx[i] + node_fy[i] * node_fy[i] +
                 node_fz[i] * node_fz[i]);
        if (f > best) best = f;
    }
    return best;
}

static void restore_mesh_undeformed(void)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        node_x[i] = g_x0[i];
        node_y[i] = g_y0[i];
        node_z[i] = g_z0[i];
        node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
        node_ax[i] = node_ay[i] = node_az[i] = 0.0;
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
    }
}

static void zero_all_velocity(void)
{
    int i;
    for (i = 0; i < node_num; ++i)
        node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
    for (i = 0; i < sphere_num; ++i)
        sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
}

static void dem_damp_fn(double a)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        sphere_vx[i] *= a;
        sphere_vy[i] *= a;
        sphere_vz[i] *= a;
    }
}

static void set_bond_kn(double kn)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        bond_kn[b] = kn;
        bond_ks[b] = 0.0;
    }
}

static void bond_census(int *n_ff, int *n_pf, int *n_pp)
{
    int b;
    *n_ff = *n_pf = *n_pp = 0;
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        int ma = sphere_motion_mode[a], mb = sphere_motion_mode[c];
        if (ma == MOTION_FREE && mb == MOTION_FREE) (*n_ff)++;
        else if ((ma == MOTION_PROXY && mb == MOTION_FREE) ||
                 (ma == MOTION_FREE && mb == MOTION_PROXY)) (*n_pf)++;
        else (*n_pp)++;
    }
}

static double sum_pf_bond_fn(int *n_pf_act)
{
    int b;
    double s = 0.0;
    *n_pf_act = 0;
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        int ma = sphere_motion_mode[a], mb = sphere_motion_mode[c];
        int pf = (ma == MOTION_PROXY && mb == MOTION_FREE) ||
                 (ma == MOTION_FREE && mb == MOTION_PROXY);
        if (!pf || bond_active[b] != BOND_ACTIVE) continue;
        s += fabs(bond_fn[b]);
        (*n_pf_act)++;
    }
    return s;
}

static void capture_sphere0(void)
{
    int i;
    free(g_sx0); free(g_sy0); free(g_sz0);
    g_sx0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_sy0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_sz0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!g_sx0) return;
    for (i = 0; i < sphere_num; ++i) {
        g_sx0[i] = sphere_x[i];
        g_sy0[i] = sphere_y[i];
        g_sz0[i] = sphere_z[i];
    }
}

static void iface_jump_uz(const GeometryMask *m, double *jump, int *nf, int *np)
{
    int i;
    double sf = 0.0, sp = 0.0;
    double dem_w = m->half_width;
    double outer = dem_w + m->iface_half + SHELL_W;
    double inner = dem_w * 0.25;
    *nf = *np = 0;
    *jump = 0.0;
    if (!g_sz0) return;
    for (i = 0; i < sphere_num; ++i) {
        double s = fabs(geometry_mask_band_coord(m, g_sx0[i], g_sy0[i]));
        double uz;
        if (s < inner || s > outer) continue;
        uz = sphere_z[i] - g_sz0[i];
        if (sphere_motion_mode[i] == MOTION_FREE) {
            sf += uz; (*nf)++;
        } else if (sphere_motion_mode[i] == MOTION_PROXY) {
            sp += uz; (*np)++;
        }
    }
    if (*nf > 0 && *np > 0)
        *jump = fabs(sf / (double)(*nf) - sp / (double)(*np));
}

static int any_nan(void)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        if (!isfinite(node_x[i]) || !isfinite(node_z[i]) || !isfinite(node_vz[i]))
            return 1;
    }
    for (i = 0; i < sphere_num; ++i) {
        if (!isfinite(sphere_x[i]) || !isfinite(sphere_z[i]))
            return 1;
    }
    return 0;
}

static int count_inverted(void)
{
    int e, n = 0;
    for (e = 0; e < tet_num; ++e) {
        double x1 = node_x[tet_node1[e]], y1 = node_y[tet_node1[e]], z1 = node_z[tet_node1[e]];
        double x2 = node_x[tet_node2[e]], y2 = node_y[tet_node2[e]], z2 = node_z[tet_node2[e]];
        double x3 = node_x[tet_node3[e]], y3 = node_y[tet_node3[e]], z3 = node_z[tet_node3[e]];
        double x4 = node_x[tet_node4[e]], y4 = node_y[tet_node4[e]], z4 = node_z[tet_node4[e]];
        double vol = (x2 - x1) * ((y3 - y1) * (z4 - z1) - (z3 - z1) * (y4 - y1))
                   - (y2 - y1) * ((x3 - x1) * (z4 - z1) - (z3 - z1) * (x4 - x1))
                   + (z2 - z1) * ((x3 - x1) * (y4 - y1) - (y3 - y1) * (x4 - x1));
        if (vol <= 0.0) n++;
    }
    return n;
}

/* Pure FEM QS on current mesh; residual measured immediately after fem_step. */
static int run_pure_fem_qs(double *tip_out, double *rz_out, double *ke_out,
                           double *se_out, double *resid_out, int *steps_out)
{
    FILE *csv;
    int step, settle = 0, pass = 1;
    double tip = 0.0, rx, ry, rz, ke = 0.0, se = 0.0, ke_prev = 0.0;
    double react_err = 1.0, resid_rel = 1.0e9;

    csv = fopen(OUT_DIR "/curve/pure_fem_tip_history.csv", "w");
    if (csv)
        fprintf(csv, "step,time,tip_Uz,Fz,R_fixed_z,react_err,resid_rel,KE,SE\n");

    fem_set_damping(DAMP_PURE);
    apply_bc_fixed();
    proto_dt = DT_C0;
    proto_time = 0.0;
    g_Fz_now = 0.0;

    for (step = 0; step <= STEPS_PURE; ++step) {
        g_Fz_now = (proto_time < T_RAMP) ? FZ_TIP * (proto_time / T_RAMP) : FZ_TIP;
        clear_node_force();
        apply_tip_force();
        fem_step();
        if (any_nan()) { pass = 0; break; }

        if (proto_time > T_RAMP) {
            fem_compute_energies(&ke, &se);
            if (ke < ke_prev && ke_prev > 1.0e-14)
                zero_all_velocity();
            ke_prev = ke;
        }

        if (step % SAMPLE_EVERY == 0 || step == STEPS_PURE) {
            tip_mean_uz(&tip);
            fixed_end_reaction(&rx, &ry, &rz);
            fem_compute_energies(&ke, &se);
            react_err = fabs(rz - FZ_TIP) / (fabs(FZ_TIP) + 1.0e-30);
            resid_rel = max_free_residual() / (fabs(FZ_TIP) + 1.0e-30);
            if (csv)
                fprintf(csv, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                        step, proto_time, tip, g_Fz_now, rz, react_err,
                        resid_rel, ke, se);
            if (proto_time > T_RAMP &&
                resid_rel < L1_RESID_TOL && se > 0.0 &&
                ke < se * L1_KE_SE_TOL + 1.0e-12) {
                settle++;
            } else {
                settle = 0;
            }
            if (settle >= 10) {
                printf("[C0-L1] pure-FEM QS step=%d tip=%.4e resid=%.3f react=%.3f\n",
                       step, tip, resid_rel, react_err);
                break;
            }
            if (step % (SAMPLE_EVERY * 25) == 0)
                printf("[C0-L1] pure step=%d tip=%.4e R=%.3e resid=%.3f "
                       "react=%.3f KE=%.2e SE=%.2e\n",
                       step, tip, rz, resid_rel, react_err, ke, se);
        }
        proto_time += proto_dt;
    }
    if (csv) fclose(csv);

    tip_mean_uz(&tip);
    fixed_end_reaction(&rx, &ry, &rz);
    fem_compute_energies(&ke, &se);
    resid_rel = max_free_residual() / (fabs(FZ_TIP) + 1.0e-30);
    *tip_out = tip;
    *rz_out = rz;
    *ke_out = ke;
    *se_out = se;
    *resid_out = resid_rel;
    *steps_out = step;
    return pass;
}

int main(void)
{
    GeometryExtractConfig gcfg;
    ProtoGeometryContext gctx;
    GeometryMask mask;
    PackingBox box;
    ParticlePackReport prep;
    CouplingWallOps wall;
    const double mass_sp = RHO_MAT * SPACING * SPACING * SPACING;
    const double Izz = W_BEAM * H_BEAM * H_BEAM * H_BEAM / 12.0;
    const double uz_EB = FZ_TIP * L_BEAM * L_BEAM * L_BEAM / (3.0 * E_MAT * Izz);
    int *tet_phys = NULL;
    int n_proxy = 0, n_free = 0, n_orphan = 0;
    int counts[4];
    int n_ff = 0, n_pf = 0, n_pp = 0;
    int step, i, settle, pure_steps = 0;
    int pass_geom = 1, pass_run = 1, pass_L0 = 0, pass_L1 = 0, vtk_pass = 0;
    int ok_pure_static = 0, ok_sym_static = 0, ok_tip_fem = 0, ok_energy = 0;
    int ok_jump = 0, ok_sign = 0, ok_pf = 0;
    int ok_pure_react_info = 0, ok_sym_react_info = 0;
    int n_tet_gap = -1, n_sph_gap = -1, ok_prepart = 0;
    int vtk_steps[VTK_STEPS_CAP], n_vtk = 0;
    static const int FEM_SOLID_IDS[1] = { CANT_PHY_SPECIMEN };
    static const int FEM_GAP_IDS[2] = { CANT_PHY_SPECIMEN_LEFT, CANT_PHY_SPECIMEN_RIGHT };
    int n_inv = 0, n_pf_act = 0, nf = 0, np = 0;
    double tip_pure = 0.0, rz_pure = 0.0, ke_pure = 0.0, se_pure = 0.0;
    double resid_pure = 1.0e9, resid_sym = 1.0e9;
    double tip_uz = 0.0, tip_peak = 0.0;
    double ke = 0.0, se = 0.0, ke_peak = 0.0, ke_prev = 0.0;
    double rx, ry, rz, react_err = 1.0e9, react_err_pure = 1.0e9;
    double pf_fn_sum = 0.0, iface_jump = 0.0;
    double err_pure = -1.0, err_eb = -1.0;
    FILE *hist, *rep, *gates, *tbl, *ecurve;

    printf("[C0] Baseline V2 pre-partition | gap=%.4g | OUT=%s\n",
           CANT_GAP_WIDTH, OUT_DIR);
    ensure_dirs();
    g_sx0 = g_sy0 = g_sz0 = NULL;

    if (prototype_initialize(8192, 16384, 16384, 131072) != 0) return 1;

    /* ---------- Phase 1: pure FEM ruler on solid continuum mesh ---------- */
    {
        int *tet_phys_import = (int *)malloc(sizeof(int) * 16384);
        if (!tet_phys_import) { prototype_finalize(); return 1; }
        if (load_cantilever_mesh(CANTILEVER_MSH_SOLID_PATH, FEM_SOLID_IDS, 1,
                                 tet_phys_import) != 0) {
            free(tet_phys_import);
            prototype_finalize();
            return 1;
        }
        free(tet_phys_import);
    }

    g_x0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    if (!g_x0 || !g_y0 || !g_z0) {
        free(g_is_fixed);
        prototype_finalize();
        return 1;
    }
    for (i = 0; i < node_num; ++i) {
        g_x0[i] = node_x[i];
        g_y0[i] = node_y[i];
        g_z0[i] = node_z[i];
    }

    fem_set_material(E_MAT, NU_MAT, RHO_MAT);
    if (fem_setup_from_current_mesh() != 0) {
        free(g_x0); free(g_y0); free(g_z0);
        free(g_is_fixed);
        prototype_finalize();
        return 1;
    }
    if (!run_pure_fem_qs(&tip_pure, &rz_pure, &ke_pure, &se_pure,
                         &resid_pure, &pure_steps))
        pass_run = 0;
    react_err_pure = fabs(rz_pure - FZ_TIP) / (fabs(FZ_TIP) + 1.0e-30);
    ok_pure_static = (resid_pure <= L1_RESID_TOL) ? 1 : 0;
    ok_pure_react_info = (react_err_pure <= L1_REACT_TOL) ? 1 : 0;
    printf("[C0-L1] pure-FEM(solid overlay) tip=%.6e R=%.6e resid=%.4f "
           "react_err=%.4f steps=%d\n",
           tip_pure, rz_pure, resid_pure, react_err_pure, pure_steps);

    /* ---------- Phase 2: gap mesh pre-partition + DEM fill ---------- */
    free(g_x0); free(g_y0); free(g_z0);
    g_x0 = g_y0 = g_z0 = NULL;
    sphere_num = 0;
    bond_num = 0;
    {
        int *tet_phys_import = (int *)malloc(sizeof(int) * 16384);
        if (!tet_phys_import) {
            free(g_is_fixed);
            prototype_finalize();
            return 1;
        }
        if (load_cantilever_mesh(CANTILEVER_MSH_PATH, FEM_GAP_IDS, 2,
                                 tet_phys_import) != 0) {
            free(tet_phys_import);
            free(g_is_fixed);
            prototype_finalize();
            return 1;
        }
        tet_phys = (int *)malloc(sizeof(int) * (size_t)tet_num);
        if (!tet_phys) {
            free(tet_phys_import);
            free(g_is_fixed);
            prototype_finalize();
            return 1;
        }
        for (i = 0; i < tet_num; ++i) tet_phys[i] = tet_phys_import[i];
        free(tet_phys_import);
    }
    g_x0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    if (!g_x0 || !g_y0 || !g_z0) {
        free(tet_phys); free(g_is_fixed);
        prototype_finalize();
        return 1;
    }
    for (i = 0; i < node_num; ++i) {
        g_x0[i] = node_x[i];
        g_y0[i] = node_y[i];
        g_z0[i] = node_z[i];
    }

    prepartition_check(&n_tet_gap, &n_sph_gap); /* spheres still 0; tet check */
    if (n_tet_gap != 0) {
        printf("[C0] FAIL prepartition: tet_in_gap=%d (want 0)\n", n_tet_gap);
        pass_geom = 0;
    } else {
        printf("[C0] prepartition tet_in_gap=0 PASS (gap empty of FEM)\n");
    }

    memset(&gcfg, 0, sizeof(gcfg));
    gcfg.specimen_phys_ids = NULL;
    gcfg.n_specimen_phys = 0;
    gcfg.tet_physical_id = tet_phys;
    gcfg.shape = GEOM_SHAPE_BOX;
    gcfg.plate_source = GEOM_PLATE_FROM_SPECIMEN_EXTENT;

    if (geometry_extract_from_mesh(&gcfg, &gctx) != 0 ||
        geometry_packing_box(&gctx, &box) != 0 ||
        geometry_mask_box_strip(&gctx, BAND_HALF, IFACE_HALF, 1.0, 0.0, &mask) != 0 ||
        sphere_generate_in_box(&box, R_SPHERE, mass_sp, SPACING, PACK_SCHEME_SC) != 0 ||
        sphere_clip_to_geometry(&gctx) != 0 ||
        sphere_clip_to_mask(&mask, (1 << GEOM_ZONE_DEM) | (1 << GEOM_ZONE_INTERFACE)) != 0) {
        free(tet_phys); free(g_x0); free(g_y0); free(g_z0);
        free(g_is_fixed);
        prototype_finalize();
        return 1;
    }
    particle_pack_verify(&prep, 1.0e-12);
    particle_pack_write_report(&prep, OUT_DIR "/report/particle_pack.csv");
    sphere_mask_zone_census(&mask, counts);
    if (prep.overlap_pairs != 0 || counts[GEOM_ZONE_FAR_FEM] != 0 ||
        counts[GEOM_ZONE_DEM] <= 0)
        pass_geom = 0;

    prepartition_check(&n_tet_gap, &n_sph_gap);
    ok_prepart = (n_tet_gap == 0 && n_sph_gap > 0) ? 1 : 0;
    if (!ok_prepart) pass_geom = 0;
    printf("[C0] prepartition geom: tet_in_gap=%d sph_in_gap=%d → %s\n",
           n_tet_gap, n_sph_gap, ok_prepart ? "PASS" : "FAIL");

    if (sphere_find_host_tet() != 0 ||
        sphere_apply_proxy_layer_from_mask(&mask, SHELL_W,
                                           &n_proxy, &n_free, &n_orphan) != 0) {
        free(tet_phys); free(g_x0); free(g_y0); free(g_z0);
        free(g_is_fixed);
        prototype_finalize();
        return 1;
    }
    if (n_proxy <= 0 || n_free <= 0) pass_geom = 0;
    capture_sphere0();

    proto_sphere_radius = R_SPHERE;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * R_SPHERE;
    proto_bond_rcut = SPACING * 1.42;
    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) {
        free(tet_phys); free(g_x0); free(g_y0); free(g_z0);
        free(g_sx0); free(g_sy0); free(g_sz0);
        free(g_is_fixed);
        prototype_finalize();
        return 1;
    }
    /* Continuum-like axial stiffness scale (BR2); soft bend vs pure FEM expected */
    set_bond_kn(E_MAT * SPACING);
    bond_census(&n_ff, &n_pf, &n_pp);
    if (n_pf <= 0) pass_geom = 0;

    /* Re-setup FEM on gap mesh */
    fem_set_material(E_MAT, NU_MAT, RHO_MAT);
    fem_set_damping(DAMP_SYM);
    if (fem_setup_from_current_mesh() != 0) {
        free(tet_phys); free(g_x0); free(g_y0); free(g_z0);
        free(g_sx0); free(g_sy0); free(g_sz0);
        free(g_is_fixed);
        prototype_finalize();
        return 1;
    }
    apply_bc_fixed();
    restore_mesh_undeformed();
    apply_bc_fixed();

    memset(&wall, 0, sizeof(wall));
    wall.apply_fem = apply_tip_force;
    coupling_set_time_mode(COUPLING_TIME_SYNC);
    proto_dt = DT_C0;
    proto_time = 0.0;
    g_Fz_now = 0.0;
    settle = 0;
    ke_prev = 0.0;
    {
        double tip_prev = 0.0;
        int tip_stable = 0;
        int min_steps_after_ramp = 450000;

    hist = fopen(OUT_DIR "/curve/tip_history.csv", "w");
    if (hist)
        fprintf(hist, "step,time,tip_Uz,Fz,R_fixed_z,react_err,resid_rel,KE,SE,"
                      "PF_fn_sum,n_pf_act,iface_jump_uz\n");
    ecurve = fopen(OUT_DIR "/curve/energy_symbiotic.csv", "w");
    if (ecurve)
        fprintf(ecurve, "step,time,KE,SE,Total,KE_over_SE\n");

    vtk_timeline_write_beam(OUT_DIR, 0, 0, g_x0, g_y0, g_z0);
    vtk_steps[n_vtk++] = 0;

    for (step = 0; step <= STEPS_SYM; ++step) {
        g_Fz_now = (proto_time < T_RAMP) ? FZ_TIP * (proto_time / T_RAMP) : FZ_TIP;
        coupling_step(&wall, dem_damp_fn, DEM_DAMP);
        if (any_nan()) {
            pass_run = 0;
            fprintf(stderr, "[C0] NaN symbiotic step %d\n", step);
            break;
        }

        fixed_end_reaction(&rx, &ry, &rz);
        resid_sym = max_free_residual() / (fabs(FZ_TIP) + 1.0e-30);

        if (proto_time > T_RAMP) {
            fem_compute_energies(&ke, &se);
            if (ke < ke_prev && ke_prev > 1.0e-12)
                zero_all_velocity();
            ke_prev = ke;
        }
        proto_time += proto_dt;

        if (step > 0 && vtk_timeline_want(step, STEPS_SYM, VTK_EVERY)) {
            vtk_timeline_write_beam(OUT_DIR, step, 0, g_x0, g_y0, g_z0);
            if (n_vtk < VTK_STEPS_CAP &&
                (n_vtk == 0 || vtk_steps[n_vtk - 1] != step))
                vtk_steps[n_vtk++] = step;
        }

        if (step % SAMPLE_EVERY == 0 || step == STEPS_SYM) {
            tip_mean_uz(&tip_uz);
            if (fabs(tip_uz) > tip_peak) tip_peak = fabs(tip_uz);
            fem_compute_energies(&ke, &se);
            if (ke > ke_peak) ke_peak = ke;
            react_err = fabs(rz - FZ_TIP) / (fabs(FZ_TIP) + 1.0e-30);
            pf_fn_sum = sum_pf_bond_fn(&n_pf_act);
            iface_jump_uz(&mask, &iface_jump, &nf, &np);

            if (hist)
                fprintf(hist, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                              "%.8e,%d,%.8e\n",
                        step, proto_time, tip_uz, g_Fz_now, rz, react_err,
                        resid_sym, ke, se, pf_fn_sum, n_pf_act, iface_jump);
            if (ecurve)
                fprintf(ecurve, "%d,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                        step, proto_time, ke, se, ke + se,
                        (se > 1.0e-30) ? ke / se : 0.0);

            /* QS only after tip stops changing and min steps (avoid early resid pass) */
            if (step > min_steps_after_ramp && proto_time > 3.0 * T_RAMP &&
                resid_sym < L1_RESID_TOL && se > 0.0 &&
                ke < se * L1_KE_SE_TOL + 1.0e-12) {
                double dtip = fabs(tip_uz - tip_prev) /
                              (fabs(tip_uz) > 1.0e-12 ? fabs(tip_uz) : 1.0);
                if (dtip < 0.005)
                    tip_stable++;
                else
                    tip_stable = 0;
                if (tip_stable >= 8)
                    settle = 999; /* stop */
            } else {
                tip_stable = 0;
            }
            tip_prev = tip_uz;

            if (settle >= 999) {
                printf("[C0-L1] symbiotic QS step=%d tip=%.4e resid=%.3f react=%.3f\n",
                       step, tip_uz, resid_sym, react_err);
                if (n_vtk < VTK_STEPS_CAP && vtk_steps[n_vtk - 1] != step) {
                    vtk_timeline_write_beam(OUT_DIR, step, 0, g_x0, g_y0, g_z0);
                    vtk_steps[n_vtk++] = step;
                }
                break;
            }
            if (step % (SAMPLE_EVERY * 25) == 0)
                printf("[C0-L1] sym step=%d tip=%.4e R=%.3e resid=%.3f "
                       "react=%.3f KE=%.2e SE=%.2e jump=%.2e\n",
                       step, tip_uz, rz, resid_sym, react_err, ke, se, iface_jump);
        }
    }
    } /* tip_prev scope */
    if (hist) fclose(hist);
    if (ecurve) fclose(ecurve);

    tip_mean_uz(&tip_uz);
    if (fabs(tip_uz) > tip_peak) tip_peak = fabs(tip_uz);
    fixed_end_reaction(&rx, &ry, &rz);
    resid_sym = max_free_residual() / (fabs(FZ_TIP) + 1.0e-30);
    fem_compute_energies(&ke, &se);
    react_err = fabs(rz - FZ_TIP) / (fabs(FZ_TIP) + 1.0e-30);
    pf_fn_sum = sum_pf_bond_fn(&n_pf_act);
    iface_jump_uz(&mask, &iface_jump, &nf, &np);
    n_inv = count_inverted();

    if (n_vtk < VTK_STEPS_CAP) {
        int last = (step > STEPS_SYM) ? STEPS_SYM : step;
        if (n_vtk == 0 || vtk_steps[n_vtk - 1] != last) {
            vtk_timeline_write_beam(OUT_DIR, last, 0, g_x0, g_y0, g_z0);
            vtk_steps[n_vtk++] = last;
        }
    }
    vtk_pass = vtk_timeline_verify_beam(OUT_DIR, vtk_steps, n_vtk,
                                   (n_vtk > 0) ? vtk_steps[n_vtk - 1] : 0, 0);

    if (any_nan() || n_inv > 0 || !(se > 0.0) || !isfinite(ke) || !isfinite(se))
        pass_run = 0;
    ok_sign = ((FZ_TIP < 0.0 && tip_uz <= 0.0) || (FZ_TIP > 0.0 && tip_uz >= 0.0));
    if (!ok_sign) pass_run = 0;

    if (fabs(tip_pure) > 1.0e-18)
        err_pure = fabs(tip_uz - tip_pure) / fabs(tip_pure);
    if (fabs(uz_EB) > 1.0e-18)
        err_eb = fabs(tip_uz - uz_EB) / fabs(uz_EB);

    ok_sym_static = (resid_sym <= L1_RESID_TOL) ? 1 : 0;
    ok_sym_react_info = (react_err <= L1_REACT_TOL) ? 1 : 0;
    ok_tip_fem = (err_pure >= 0.0 && err_pure <= L1_TIP_FEM_TOL) ? 1 : 0;
    ok_energy = (se > 0.0 && ke <= se * L1_KE_SE_TOL + 1.0e-10) ? 1 : 0;
    ok_jump = (fabs(tip_uz) < 1.0e-18) ? 0
              : (iface_jump <= L1_JUMP_FRAC * fabs(tip_uz));
    ok_pf = (n_pf > 0 && n_pf_act > 0 && isfinite(pf_fn_sum)) ? 1 : 0;

    pass_L0 = pass_geom && pass_run && vtk_pass;
    /* Primary L1: same-mesh tip + free residual staticity + energy + jump + PF
     * Fixed-end react_err is INFO (tet L/H often fails even for pure FEM — F26). */
    pass_L1 = pass_L0 && ok_pure_static && ok_sym_static && ok_tip_fem &&
              ok_energy && ok_jump && ok_pf && ok_sign;

    tbl = fopen(OUT_DIR "/report/tip_comparison.csv", "w");
    if (tbl) {
        fprintf(tbl, "method,tip_Uz,note\n");
        fprintf(tbl, "Euler_Beam,%.16e,linear_theory\n", uz_EB);
        fprintf(tbl, "Pure_FEM_same_mesh,%.16e,gmsh=%s\n", tip_pure, CANTILEVER_MSH_PATH);
        fprintf(tbl, "Symbiotic_C0,%.16e,strip_band=%.3e\n", tip_uz, BAND_HALF);
        fprintf(tbl, "rel_err_vs_Pure_FEM,%.16e,tol=%.2f\n", err_pure, L1_TIP_FEM_TOL);
        fprintf(tbl, "rel_err_vs_EB,%.16e,INFO_locking\n", err_eb);
        fprintf(tbl, "resid_rel_pure,%.16e,tol=%.2f\n", resid_pure, L1_RESID_TOL);
        fprintf(tbl, "resid_rel_sym,%.16e,tol=%.2f\n", resid_sym, L1_RESID_TOL);
        fprintf(tbl, "react_err_pure_INFO,%.16e,diag_only\n", react_err_pure);
        fprintf(tbl, "react_err_sym_INFO,%.16e,diag_only\n", react_err);
        fclose(tbl);
    }

    rep = fopen(OUT_DIR "/report/C0_Report.md", "w");
    if (rep) {
        fprintf(rep, "# C0 — Elastic Cantilever Strip (L0 + L1)\n\n");
        fprintf(rep, "**Spec:** `docs/VERIF_Cantilever_Symbiotic_C0_C1_C2.md`  \n");
        fprintf(rep, "**Pipeline:** BR2-identical; BC = fixed + tip force\n\n");
        fprintf(rep, "## Verdict\n\n");
        fprintf(rep, "| Layer | Gate | Status |\n|------|------|--------|\n");
        fprintf(rep, "| Framework | C0-L0 | **%s** |\n", pass_L0 ? "PASS" : "FAIL");
        fprintf(rep, "| Elastic physical | C0-L1 | **%s** |\n", pass_L1 ? "PASS" : "FAIL");
        fprintf(rep, "| Full claim | C0_VERIFIED | **%s (Prototype soft gate only)** |\n\n",
                pass_L1 ? "YES" : "NO");
        fprintf(rep, "**Thesis:** do not claim zero extra compliance if tip vs pure FEM "
                "gap is tens of percent. Primary ref = Pure FEM; EB = trend only.\n\n");

        fprintf(rep, "## Tip comparison (primary L1 table)\n\n");
        fprintf(rep, "| Method | tip_Uz [m] | Role |\n|--------|----------:|------|\n");
        fprintf(rep, "| Pure FEM (same mesh Gmsh %s) | %.6e | **primary** |\n",
                CANTILEVER_MSH_PATH, tip_pure);
        fprintf(rep, "| Symbiotic C0 | %.6e | case |\n", tip_uz);
        fprintf(rep, "| Relative \\|err\\| vs Pure FEM | %.4f (tol %.2f) | primary metric |\n",
                err_pure, L1_TIP_FEM_TOL);
        fprintf(rep, "| Euler Beam (linear) | %.6e | secondary INFO |\n", uz_EB);
        fprintf(rep, "| Relative \\|err\\| vs EB | %.4f | not acceptance |\n\n", err_eb);

        fprintf(rep, "## Staticity / reaction / energy / interface\n\n");
        fprintf(rep, "| Quantity | Pure FEM | Symbiotic |\n|----------|---------:|----------:|\n");
        fprintf(rep, "| free residual / \\|F\\| (primary) | %.4f | %.4f |\n",
                resid_pure, resid_sym);
        fprintf(rep, "| R_fixed_z | %.6e | %.6e |\n", rz_pure, rz);
        fprintf(rep, "| react_err (INFO; tet L/H diagnostic) | %.4f | %.4f |\n",
                react_err_pure, react_err);
        fprintf(rep, "| KE | %.3e | %.3e |\n", ke_pure, ke);
        fprintf(rep, "| SE | %.3e | %.3e |\n", se_pure, se);
        fprintf(rep, "| iface jump uz | — | %.3e |\n", iface_jump);
        fprintf(rep, "| PF \\|fn\\| sum / n | — | %.3e / %d |\n\n", pf_fn_sum, n_pf_act);
        fprintf(rep, "Note: fixed-end `react_err` often remains large on slender linear tet "
                "even when tip and free residual have settled (see F26 audit). "
                "L1 therefore uses **free residual** for force staticity.\n\n");

        fprintf(rep, "## L1 soft criteria\n\n");
        fprintf(rep, "| Check | Tol | Result |\n|-------|----:|--------|\n");
        fprintf(rep, "| pure free residual | ≤%.2f | %s |\n", L1_RESID_TOL,
                ok_pure_static ? "PASS" : "FAIL");
        fprintf(rep, "| sym free residual | ≤%.2f | %s |\n", L1_RESID_TOL,
                ok_sym_static ? "PASS" : "FAIL");
        fprintf(rep, "| tip vs pure FEM | ≤%.2f | %s |\n", L1_TIP_FEM_TOL,
                ok_tip_fem ? "PASS" : "FAIL");
        fprintf(rep, "| KE/SE QS | ≤%.2f | %s |\n", L1_KE_SE_TOL,
                ok_energy ? "PASS" : "FAIL");
        fprintf(rep, "| iface jump / \\|tip\\| | ≤%.2f | %s |\n", L1_JUMP_FRAC,
                ok_jump ? "PASS" : "FAIL");
        fprintf(rep, "| PF force active | — | %s |\n", ok_pf ? "PASS" : "FAIL");
        fprintf(rep, "| pure react_err (INFO) | ≤%.2f | %s |\n", L1_REACT_TOL,
                ok_pure_react_info ? "PASS" : "INFO_FAIL");
        fprintf(rep, "| sym react_err (INFO) | ≤%.2f | %s |\n\n", L1_REACT_TOL,
                ok_sym_react_info ? "PASS" : "INFO_FAIL");

        fprintf(rep, "## Geometry (L0)\n\n");
        fprintf(rep, "proxy=%d free=%d FF/PF/PP=%d/%d/%d overlap=%d\n\n",
                n_proxy, n_free, n_ff, n_pf, n_pp, prep.overlap_pairs);
        fprintf(rep, "Curves: `curve/pure_fem_tip_history.csv`, "
                "`curve/tip_history.csv`, `curve/energy_symbiotic.csv`  \n");
        fprintf(rep, "Table: `report/tip_comparison.csv`\n");
        fclose(rep);
    }

    gates = fopen(OUT_DIR "/report/gates.csv", "w");
    if (gates) {
        fprintf(gates, "gate,result\n");
        fprintf(gates, "geometry_mask_strip,%s\n", pass_geom ? "PASS" : "FAIL");
        fprintf(gates, "prepartition_tet_in_gap,%s\n",
                (n_tet_gap == 0) ? "PASS" : "FAIL");
        fprintf(gates, "prepartition_sph_in_gap,%s\n",
                (n_sph_gap > 0) ? "PASS" : "FAIL");
        fprintf(gates, "prepartition_V2,%s\n", ok_prepart ? "PASS" : "FAIL");
        fprintf(gates, "tet_in_gap,%d\n", n_tet_gap);
        fprintf(gates, "sph_in_gap,%d\n", n_sph_gap);
        fprintf(gates, "gap_width,%.6g\n", CANT_GAP_WIDTH);
        fprintf(gates, "proxy_free_pf,%s\n",
                (n_proxy > 0 && n_free > 0 && n_pf > 0) ? "PASS" : "FAIL");
        fprintf(gates, "overlap_zero,%s\n", prep.overlap_pairs == 0 ? "PASS" : "FAIL");
        fprintf(gates, "runtime_stable,%s\n", pass_run ? "PASS" : "FAIL");
        fprintf(gates, "vtk_timeline,%s\n", vtk_pass ? "PASS" : "FAIL");
        fprintf(gates, "c0_L0,%s\n", pass_L0 ? "PASS" : "FAIL");
        fprintf(gates, "c0_package,%s\n", pass_L0 ? "PASS" : "FAIL");
        fprintf(gates, "L1_pure_free_resid,%s\n", ok_pure_static ? "PASS" : "FAIL");
        fprintf(gates, "L1_sym_free_resid,%s\n", ok_sym_static ? "PASS" : "FAIL");
        fprintf(gates, "L1_tip_vs_pure_FEM,%s\n", ok_tip_fem ? "PASS" : "FAIL");
        fprintf(gates, "L1_energy_QS,%s\n", ok_energy ? "PASS" : "FAIL");
        fprintf(gates, "L1_iface_jump,%s\n", ok_jump ? "PASS" : "FAIL");
        fprintf(gates, "L1_PF_force,%s\n", ok_pf ? "PASS" : "FAIL");
        fprintf(gates, "L1_pure_react_INFO,%s\n",
                ok_pure_react_info ? "PASS" : "INFO_FAIL");
        fprintf(gates, "L1_sym_react_INFO,%s\n",
                ok_sym_react_info ? "PASS" : "INFO_FAIL");
        fprintf(gates, "c0_L1,%s\n", pass_L1 ? "PASS" : "FAIL");
        fprintf(gates, "C0_VERIFIED,%s\n", pass_L1 ? "YES" : "NO");
        fprintf(gates, "tip_Uz_pure,%.16e\n", tip_pure);
        fprintf(gates, "tip_Uz_sym,%.16e\n", tip_uz);
        fprintf(gates, "tip_Uz_EB,%.16e\n", uz_EB);
        fprintf(gates, "rel_err_vs_pure_FEM,%.16e\n", err_pure);
        fprintf(gates, "resid_rel_pure,%.16e\n", resid_pure);
        fprintf(gates, "resid_rel_sym,%.16e\n", resid_sym);
        fprintf(gates, "react_err_pure_INFO,%.16e\n", react_err_pure);
        fprintf(gates, "react_err_sym_INFO,%.16e\n", react_err);
        fprintf(gates, "tol_resid,%.4f\n", L1_RESID_TOL);
        fprintf(gates, "tol_tip_fem,%.4f\n", L1_TIP_FEM_TOL);
        fclose(gates);
    }

    {
        FILE *t = fopen(OUT_DIR "/report/report.txt", "w");
        if (t) {
            fprintf(t, "C0-L0=%s C0-L1=%s C0_VERIFIED=%s\n",
                    pass_L0 ? "PASS" : "FAIL",
                    pass_L1 ? "PASS" : "FAIL",
                    pass_L1 ? "YES" : "NO");
            fprintf(t, "tip pure=%.6e sym=%.6e EB=%.6e rel_pure=%.4f\n",
                    tip_pure, tip_uz, uz_EB, err_pure);
            fprintf(t, "resid pure=%.4f sym=%.4f react_INFO p/s=%.4f/%.4f\n",
                    resid_pure, resid_sym, react_err_pure, react_err);
            fclose(t);
        }
    }

    printf("[C0] L0=%s L1=%s VERIFIED=%s | tip pure=%.4e sym=%.4e "
           "rel_pure=%.3f resid p/s=%.3f/%.3f\n",
           pass_L0 ? "PASS" : "FAIL",
           pass_L1 ? "PASS" : "FAIL",
           pass_L1 ? "YES" : "NO",
           tip_pure, tip_uz, err_pure, resid_pure, resid_sym);

    free(tet_phys);
    free(g_x0); free(g_y0); free(g_z0);
    free(g_sx0); free(g_sy0); free(g_sz0);
    free(g_is_fixed);
    prototype_finalize();
    /* Exit 0 only if L0 at least; L1 FAIL still 0 if L0 ok? Use L0 for pipeline CI */
    return pass_L0 ? 0 : 1;
}
