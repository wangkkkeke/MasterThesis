/*
 * C2A - Cantilever DEM Fracture Zone: Failure Mode Verification
 *
 * Architecture: same BR2 strip pipeline as C0 (Prototype v1 freeze).
 * Geometry freeze: BAND_HALF=0.0125, kn_scale=1.0 (Elastic working point).
 * Bond policy:   FF (DEM bulk) breakable; PF/PP strong (target strip fracture,
 *                not interface peel first).
 *
 * Scope of this pack (C2A = Failure Mode Verification):
 *   - First break + FF/PF census + crack VTK
 *   - Prove initiation is DEM-zone FF, not PF debond first
 * NOT claimed here (C2B Fracture Evolution / Mechanics):
 *   - crack speed, path vs experiment, peak load accuracy, G
 *
 * Spec: docs/VERIF_Cantilever_Symbiotic_C0_C1_C2.md
 * Build: make c2  -> Result/C2_Cantilever_Strip_F/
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

#define OUT_DIR "Result/C2_Cantilever_Strip_F"

#define L_BEAM     CANT_L_BEAM
#define W_BEAM     CANT_W_BEAM
#define H_BEAM     CANT_H_BEAM
#define E_MAT      6.0e10
#define NU_MAT     0.20
#define RHO_MAT    2000.0

/* Same elastic tip load family as C0; slightly higher ceiling to trigger tension break */
#define FZ_TIP     (-120.0)
#define T_RAMP     2.0e-3
#define DT         1.0e-7
#define STEPS_MAX  500000
#define SAMPLE_EVERY 2000
#define VTK_EVERY  50000
#define PRINT_EVERY 50000
#define VTK_STEPS_CAP 32
#define DAMP_SYM   200.0
#define DEM_DAMP   0.95

#define SPACING    0.005
#define R_SPHERE   (0.5 * SPACING)
/* Prototype V2 freeze (DEM Fracture Zone half-width = gap half) */
#define BAND_HALF  CANT_BAND_HALF
#define IFACE_HALF (0.5 * SPACING)
#define SHELL_W    SPACING
#define KN_SCALE   1.0
#define KN0        (E_MAT * SPACING * KN_SCALE)

/* Design tensile strength for DEM bulk (FF). PF/PP remain immortal. */
#define FT_FF      5.0e1
#define FT_STRONG  1.0e12

#define MAX_BC_NODES  512

static double *g_x0, *g_y0, *g_z0;
static double g_Fz_now;
static int g_fixed[MAX_BC_NODES], g_tip[MAX_BC_NODES];
static int g_n_fixed, g_n_tip;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\C2_Cantilever_Strip_F mkdir Result\\C2_Cantilever_Strip_F");
    system("if not exist Result\\C2_Cantilever_Strip_F\\report mkdir Result\\C2_Cantilever_Strip_F\\report");
    system("if not exist Result\\C2_Cantilever_Strip_F\\curve mkdir Result\\C2_Cantilever_Strip_F\\curve");
    system("if not exist Result\\C2_Cantilever_Strip_F\\vtk mkdir Result\\C2_Cantilever_Strip_F\\vtk");
    system("if not exist Result\\C2_Cantilever_Strip_F\\events mkdir Result\\C2_Cantilever_Strip_F\\events");
#else
    system("mkdir -p " OUT_DIR "/report " OUT_DIR "/curve "
                   OUT_DIR "/vtk " OUT_DIR "/events");
#endif
}

static int load_cantilever_mesh(int *tet_phys)
{
    static const int FEM_GAP_IDS[2] = {
        CANT_PHY_SPECIMEN_LEFT, CANT_PHY_SPECIMEN_RIGHT
    };
    int rc;
    g_n_fixed = 0;
    g_n_tip = 0;
    rc = mesh_import_gmsh_with_bc(
        CANTILEVER_MSH_PATH, FEM_GAP_IDS, 2, tet_phys,
        CANT_PHY_FIXED_END, g_fixed, MAX_BC_NODES, &g_n_fixed,
        CANT_PHY_TIP_LOAD, g_tip, MAX_BC_NODES, &g_n_tip);
    if (rc != 0) return rc;
    printf("[C2] gap mesh nodes=%d tets=%d FIXED=%d TIP=%d\n",
           node_num, tet_num, g_n_fixed, g_n_tip);
    return 0;
}

static void apply_bc_fixed(void)
{
    int i;
    fem_clear_bc();
    for (i = 0; i < g_n_fixed; ++i)
        fem_fix_node(g_fixed[i]);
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

static void zero_vel(void)
{
    int i;
    for (i = 0; i < node_num; ++i)
        node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
    for (i = 0; i < sphere_num; ++i)
        sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
}

static void set_bond_kn(double kn)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        bond_kn[b] = kn;
        bond_ks[b] = 0.0;
    }
}

/* FF breakable; PF/PP immortal — target DEM Fracture Zone crack */
static void set_bond_ft_design(void)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        int ma = sphere_motion_mode[a], mb = sphere_motion_mode[c];
        int ff = (ma == MOTION_FREE && mb == MOTION_FREE);
        bond_ft[b] = ff ? FT_FF : FT_STRONG;
    }
}

/* 0=FF, 1=PF, 2=PP */
static int bond_type_of(int b)
{
    int a = bond_sphereA[b], c = bond_sphereB[b];
    int ma = sphere_motion_mode[a], mb = sphere_motion_mode[c];
    if (ma == MOTION_FREE && mb == MOTION_FREE) return 0;
    if ((ma == MOTION_PROXY && mb == MOTION_FREE) ||
        (ma == MOTION_FREE && mb == MOTION_PROXY)) return 1;
    return 2;
}

static int count_broken(void)
{
    int b, n = 0;
    for (b = 0; b < bond_num; ++b)
        if (bond_active[b] == BOND_BROKEN) n++;
    return n;
}

static void census_broken(int *ff_b, int *pf_b, int *pp_b,
                          int *ff_t, int *pf_t, int *pp_t)
{
    int b;
    *ff_b = *pf_b = *pp_b = *ff_t = *pf_t = *pp_t = 0;
    for (b = 0; b < bond_num; ++b) {
        int ty = bond_type_of(b);
        int br = (bond_active[b] == BOND_BROKEN);
        if (ty == 0) { (*ff_t)++; if (br) (*ff_b)++; }
        else if (ty == 1) { (*pf_t)++; if (br) (*pf_b)++; }
        else { (*pp_t)++; if (br) (*pp_b)++; }
    }
}

static int log_new_breaks(FILE *ev, int step, double t)
{
    int b, n = 0;
    if (!ev) return 0;
    for (b = 0; b < bond_num; ++b) {
        if (bond_break_step[b] != step) continue;
        fprintf(ev, "%d,%.8e,%d,%d,%.8e\n",
                step, t, b, bond_type_of(b), bond_break_force[b]);
        n++;
    }
    return n;
}

static double max_active_fn(void)
{
    int b;
    double m = 0.0;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        if (bond_fn[b] > m) m = bond_fn[b];
    }
    return m;
}

static int any_nan(void)
{
    int i;
    for (i = 0; i < node_num; ++i)
        if (!isfinite(node_x[i]) || !isfinite(node_z[i]) || !isfinite(node_vz[i]))
            return 1;
    for (i = 0; i < sphere_num; ++i)
        if (!isfinite(sphere_x[i]) || !isfinite(sphere_z[i]))
            return 1;
    return 0;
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
    int *tet_phys = NULL;
    int n_proxy = 0, n_free = 0, n_orphan = 0;
    int counts[4];
    int n_ff = 0, n_pf = 0, n_pp = 0;
    int step, i, broken0, broken_end, event_count = 0, n_new;
    int fail_geom = 0, fail_break = 0, fail_consist = 0, fail_nan = 0;
    int fail_ff = 0, fail_pf_peel = 0;
    int ff_b = 0, pf_b = 0, pp_b = 0, ff_t = 0, pf_t = 0, pp_t = 0;
    int first_id = -1, first_step = -1, first_type = -1;
    int vtk_steps[VTK_STEPS_CAP], n_vtk = 0;
    int vtk_pass = 0, phase2 = 0, layer3 = 0, mode_ok = 0, package = 0;
    int have_ev = 0, have_bratio = 0;
    double tip_uz = 0.0, ke = 0.0, se = 0.0, ke_prev = 0.0, tip_peak = 0.0;
    double max_fn_peak = 0.0, broken_ratio = 0.0;
    FILE *hist, *bratio, *ev, *rep, *gates;

    printf("[C2] DEM Fracture Zone fracture | freeze BAND=%.4g kn=%.1f | OUT=%s\n",
           BAND_HALF, KN_SCALE, OUT_DIR);
    ensure_dirs();

    if (prototype_initialize(8192, 16384, 16384, 131072) != 0) return 1;
    {
        int *tet_phys_import = (int *)malloc(sizeof(int) * 16384);
        if (!tet_phys_import) { prototype_finalize(); return 1; }
        if (load_cantilever_mesh(tet_phys_import) != 0) {
            free(tet_phys_import);
            prototype_finalize();
            return 1;
        }
        tet_phys = (int *)malloc(sizeof(int) * (size_t)tet_num);
        if (!tet_phys) {
            free(tet_phys_import); prototype_finalize(); return 1;
        }
        for (i = 0; i < tet_num; ++i) tet_phys[i] = tet_phys_import[i];
        free(tet_phys_import);
    }

    g_x0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    if (!g_x0 || !g_y0 || !g_z0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    for (i = 0; i < node_num; ++i) {
        g_x0[i] = node_x[i];
        g_y0[i] = node_y[i];
        g_z0[i] = node_z[i];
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
        prototype_finalize();
        return 1;
    }
    particle_pack_verify(&prep, 1.0e-12);
    particle_pack_write_report(&prep, OUT_DIR "/report/particle_pack.csv");
    sphere_mask_zone_census(&mask, counts);
    if (prep.overlap_pairs != 0 || counts[GEOM_ZONE_FAR_FEM] != 0 ||
        counts[GEOM_ZONE_DEM] <= 0)
        fail_geom = 1;

    if (sphere_find_host_tet() != 0 ||
        sphere_apply_proxy_layer_from_mask(&mask, SHELL_W,
                                           &n_proxy, &n_free, &n_orphan) != 0) {
        free(tet_phys); free(g_x0); free(g_y0); free(g_z0);
        prototype_finalize();
        return 1;
    }
    if (n_proxy <= 0 || n_free <= 0) fail_geom = 1;

    proto_sphere_radius = R_SPHERE;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * R_SPHERE;
    proto_bond_rcut = SPACING * 1.42;
    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) {
        free(tet_phys); free(g_x0); free(g_y0); free(g_z0);
        prototype_finalize();
        return 1;
    }
    set_bond_kn(KN0);
    set_bond_ft_design();
    census_broken(&ff_b, &pf_b, &pp_b, &ff_t, &pf_t, &pp_t);
    n_ff = ff_t; n_pf = pf_t; n_pp = pp_t;
    if (n_ff <= 0 || n_pf <= 0) fail_geom = 1;
    broken0 = count_broken();

    fem_set_material(E_MAT, NU_MAT, RHO_MAT);
    fem_set_damping(DAMP_SYM);
    if (fem_setup_from_current_mesh() != 0) {
        free(tet_phys); free(g_x0); free(g_y0); free(g_z0);
        prototype_finalize();
        return 1;
    }
    apply_bc_fixed();

    memset(&wall, 0, sizeof(wall));
    wall.apply_fem = apply_tip_force;
    coupling_set_time_mode(COUPLING_TIME_SYNC);
    proto_dt = DT;
    proto_time = 0.0;
    g_Fz_now = 0.0;
    ke_prev = 0.0;

    hist = fopen(OUT_DIR "/curve/tip_break_history.csv", "w");
    if (hist)
        fprintf(hist, "step,time,tip_Uz,Fz,KE,SE,max_Fn,broken,events,"
                      "ff_b,pf_b,pp_b\n");
    bratio = fopen(OUT_DIR "/curve/broken_ratio.csv", "w");
    if (bratio) {
        have_bratio = 1;
        fprintf(bratio, "step,time,broken_total,bond_total,broken_ratio,"
                        "PP_broken,PF_broken,FF_broken\n");
    }
    ev = fopen(OUT_DIR "/events/bond_break.csv", "w");
    if (ev) {
        have_ev = 1;
        fprintf(ev, "step,time,bond_id,bond_type,break_Fn\n");
    }

    printf("[C2] n=%d proxy=%d free=%d bonds=%d FF/PF/PP=%d/%d/%d Ft_FF=%.1e\n",
           sphere_num, n_proxy, n_free, bond_num, n_ff, n_pf, n_pp, FT_FF);

    vtk_timeline_write_beam(OUT_DIR, 0, 1, g_x0, g_y0, g_z0);
    vtk_steps[n_vtk++] = 0;

    for (step = 0; step <= STEPS_MAX; ++step) {
        g_Fz_now = (proto_time < T_RAMP) ? FZ_TIP * (proto_time / T_RAMP) : FZ_TIP;
        coupling_step(&wall, dem_damp_fn, DEM_DAMP);
        n_new = bond_check_break(step);
        if (n_new < 0) n_new = 0;
        event_count += log_new_breaks(ev, step, proto_time);

        if (first_id < 0) {
            int b;
            for (b = 0; b < bond_num; ++b) {
                if (bond_break_step[b] == step) {
                    first_id = b;
                    first_step = step;
                    first_type = bond_type_of(b);
                    break;
                }
            }
        }

        if (any_nan()) {
            fail_nan = 1;
            fprintf(stderr, "[C2] NaN at step %d\n", step);
            break;
        }

        if (proto_time > T_RAMP) {
            fem_compute_energies(&ke, &se);
            if (ke < ke_prev && ke_prev > 1.0e-12) zero_vel();
            ke_prev = ke;
        }
        {
            double mfn = max_active_fn();
            if (mfn > max_fn_peak) max_fn_peak = mfn;
        }
        proto_time += proto_dt;

        if (step > 0 && vtk_timeline_want(step, STEPS_MAX, VTK_EVERY)) {
            vtk_timeline_write_beam(OUT_DIR, step, 1, g_x0, g_y0, g_z0);
            if (n_vtk < VTK_STEPS_CAP &&
                (n_vtk == 0 || vtk_steps[n_vtk - 1] != step))
                vtk_steps[n_vtk++] = step;
        }

        if (step % SAMPLE_EVERY == 0 || step == STEPS_MAX) {
            tip_mean_uz(&tip_uz);
            if (fabs(tip_uz) > tip_peak) tip_peak = fabs(tip_uz);
            fem_compute_energies(&ke, &se);
            census_broken(&ff_b, &pf_b, &pp_b, &ff_t, &pf_t, &pp_t);
            if (hist)
                fprintf(hist, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%d,%d,%d,%d,%d\n",
                        step, proto_time, tip_uz, g_Fz_now, ke, se,
                        max_active_fn(), count_broken(), event_count,
                        ff_b, pf_b, pp_b);
            if (bratio) {
                int bt = ff_t + pf_t + pp_t;
                int bb = ff_b + pf_b + pp_b;
                double br = bt > 0 ? (double)bb / (double)bt : 0.0;
                fprintf(bratio, "%d,%.8e,%d,%d,%.8e,%d,%d,%d\n",
                        step, proto_time, bb, bt, br, pp_b, pf_b, ff_b);
            }
        }
        if (step % PRINT_EVERY == 0)
            printf("[C2] step=%d tip=%.3e broken=%d events=%d maxFn=%.3e\n",
                   step, tip_uz, count_broken(), event_count, max_fn_peak);

        /* Early stop: DEM FF fracture cascade has started and tip moves on */
        if (step > 100000 && count_broken() > broken0 + 2 && first_id >= 0) {
            tip_mean_uz(&tip_uz);
            if (fabs(tip_uz) > 2.0 * 0.015) {
                printf("[C2] early-stop post-break: step=%d broken=%d tip=%.3e\n",
                       step, count_broken(), tip_uz);
                break;
            }
        }
    }

    if (n_vtk < VTK_STEPS_CAP) {
        int last = (step > STEPS_MAX) ? STEPS_MAX : step;
        if (n_vtk == 0 || vtk_steps[n_vtk - 1] != last) {
            vtk_timeline_write_beam(OUT_DIR, last, 1, g_x0, g_y0, g_z0);
            vtk_steps[n_vtk++] = last;
        }
    }

    if (hist) fclose(hist);
    if (bratio) fclose(bratio);
    if (ev) fclose(ev);

    broken_end = count_broken();
    census_broken(&ff_b, &pf_b, &pp_b, &ff_t, &pf_t, &pp_t);
    {
        int bt = ff_t + pf_t + pp_t;
        broken_ratio = bt > 0 ? (double)broken_end / (double)bt : 0.0;
    }
    tip_mean_uz(&tip_uz);

    if (broken_end <= broken0) fail_break = 1;
    if (event_count != (broken_end - broken0)) fail_consist = 1;
    if (ff_b <= 0) fail_ff = 1;
    if (pf_b > ff_b && pp_b == 0 && fail_ff == 0) {
        /* peel-dominated: still soft warning; fail only if zero FF */
        fail_pf_peel = (first_type == 1) ? 1 : 0;
    }
    if (first_type != 0 && first_type >= 0) fail_pf_peel = 1;

    vtk_pass = vtk_timeline_verify_beam(OUT_DIR, vtk_steps, n_vtk,
                                   (n_vtk > 0) ? vtk_steps[n_vtk - 1] : 0, 1);

    /* Phase2: pipeline + break path + observations integrity */
    phase2 = (!fail_geom && !fail_break && !fail_consist && !fail_nan &&
              vtk_pass) ? 1 : 0;
    /* Target mode: DEM FF fractures; first event FF; not PF-only */
    mode_ok = (phase2 && !fail_ff && first_type == 0 && pf_b == 0 && pp_b == 0) ? 1 : 0;
    layer3 = (have_ev && have_bratio && first_id >= 0 && broken_end > 0 &&
              vtk_pass) ? 1 : 0;
    package = (phase2 && layer3) ? 1 : 0;

    rep = fopen(OUT_DIR "/report/C2_Report.md", "w");
    if (rep) {
        fprintf(rep, "# C2A — Failure Mode Verification (DEM Fracture Zone)\n\n");
        fprintf(rep, "**Spec:** `docs/VERIF_Cantilever_Symbiotic_C0_C1_C2.md`  \n");
        fprintf(rep, "**Scope:** C2A Failure Mode only — **not** C2B Fracture Mechanics  \n");
        fprintf(rep, "**Geometry freeze:** Prototype v1 (`BAND_HALF=%.4g`, kn_scale=%.1f)  \n",
                BAND_HALF, KN_SCALE);
        fprintf(rep, "**Architecture:** unchanged from C0 elastic pack  \n");
        fprintf(rep, "**Bond design:** FF breakable (Ft=%.1e); PF/PP strong (target strip crack)\n\n",
                FT_FF);

        fprintf(rep, "## Verdict\n\n");
        fprintf(rep, "| Layer | Status |\n|------|--------|\n");
        fprintf(rep, "| C2A Phase2 (break path) | **%s** |\n", phase2 ? "PASS" : "FAIL");
        fprintf(rep, "| C2A Target mode (FF first, PF intact) | **%s** |\n",
                mode_ok ? "PASS" : "REVIEW");
        fprintf(rep, "| Layer3 observation | **%s** |\n",
                layer3 ? "COMPLETE" : "INCOMPLETE");
        fprintf(rep, "| C2A package | **%s** |\n\n", package ? "PASS" : "FAIL");

        fprintf(rep, "## Setup\n\n");
        fprintf(rep, "| Item | Value |\n|------|------:|\n");
        fprintf(rep, "| spheres proxy/free | %d / %d |\n", n_proxy, n_free);
        fprintf(rep, "| bonds (FF/PF/PP) | %d / %d / %d |\n", n_ff, n_pf, n_pp);
        fprintf(rep, "| Fz tip | %.3e N |\n", FZ_TIP);
        fprintf(rep, "| max Fn peak (active) | %.6e N |\n\n", max_fn_peak);

        fprintf(rep, "## Fracture initiation (C2A observables)\n\n");
        fprintf(rep, "| Item | Value |\n|------|------:|\n");
        fprintf(rep, "| broken | %d → %d |\n", broken0, broken_end);
        fprintf(rep, "| events | %d |\n", event_count);
        fprintf(rep, "| first break | id %d type %s @ step %d |\n",
                first_id,
                first_type == 0 ? "FF" : (first_type == 1 ? "PF" : "PP/other"),
                first_step);
        fprintf(rep, "| FF/PF/PP broken | %d / %d / %d |\n", ff_b, pf_b, pp_b);
        fprintf(rep, "| broken_ratio | %.4f |\n", broken_ratio);
        fprintf(rep, "| tip at end | %.6e m |\n\n", tip_uz);

        fprintf(rep, "## Gates\n\n");
        fprintf(rep, "| Gate | Result |\n|------|--------|\n");
        fprintf(rep, "| geometry (zone freeze + FF>0) | %s |\n",
                fail_geom ? "FAIL" : "PASS");
        fprintf(rep, "| broken increases | %s |\n", fail_break ? "FAIL" : "PASS");
        fprintf(rep, "| event_count==Δbroken | %s |\n",
                fail_consist ? "FAIL" : "PASS");
        fprintf(rep, "| no NaN | %s |\n", fail_nan ? "FAIL" : "PASS");
        fprintf(rep, "| FF broken > 0 | %s |\n", fail_ff ? "FAIL" : "PASS");
        fprintf(rep, "| first break is FF (target mode) | %s |\n",
                (first_type == 0) ? "PASS" : "REVIEW");
        fprintf(rep, "| PF peel flag | %s |\n",
                fail_pf_peel ? "FLAG" : "OK");
        fprintf(rep, "| VTK Crack timeline | %s |\n", vtk_pass ? "PASS" : "FAIL");

        fprintf(rep, "\n## Claim boundary (thesis-safe)\n\n");
        fprintf(rep,
                "> **Allowed (C2A):** Prototype 可在预分区 DEM 条带内触发 FF 首断，\n"
                "> 并在设计 Ft 策略下避免 PF 首先脱粘；Crack VTK 可输出。\n"
                "> **Not claimed (C2B):** 裂纹扩展速度、路径与实验一致性、\n"
                "> 峰值载荷精度、能量释放率等断裂力学量。\n"
                "> `FT_FF` 为管线开关，非材料强度标定。\n");
        fprintf(rep, "\nArtifacts: `events/bond_break.csv`, `curve/*`, `vtk/Crack_step_*.vtk`\n");
        fclose(rep);
    }

    gates = fopen(OUT_DIR "/report/gates.csv", "w");
    if (gates) {
        fprintf(gates, "gate,result\n");
        fprintf(gates, "geometry_freeze,%s\n", fail_geom ? "FAIL" : "PASS");
        fprintf(gates, "phase2_break_increase,%s\n", fail_break ? "FAIL" : "PASS");
        fprintf(gates, "phase2_event_consist,%s\n", fail_consist ? "FAIL" : "PASS");
        fprintf(gates, "phase2_no_nan,%s\n", fail_nan ? "FAIL" : "PASS");
        fprintf(gates, "phase2,%s\n", phase2 ? "PASS" : "FAIL");
        fprintf(gates, "ff_broken_gt0,%s\n", fail_ff ? "FAIL" : "PASS");
        fprintf(gates, "first_break_ff,%s\n", (first_type == 0) ? "PASS" : "REVIEW");
        fprintf(gates, "target_mode_dem_ff,%s\n", mode_ok ? "PASS" : "REVIEW");
        fprintf(gates, "vtk_crack_timeline,%s\n", vtk_pass ? "PASS" : "FAIL");
        fprintf(gates, "layer3_observation,%s\n", layer3 ? "COMPLETE" : "INCOMPLETE");
        fprintf(gates, "c2a_failure_mode,%s\n", mode_ok ? "PASS" : "REVIEW");
        fprintf(gates, "c2b_fracture_mechanics,NOT_CLAIMED\n");
        fprintf(gates, "c2_package,%s\n", package ? "PASS" : "FAIL");
        fprintf(gates, "c2a_package,%s\n", package ? "PASS" : "FAIL");
        fprintf(gates, "broken0,%d\n", broken0);
        fprintf(gates, "broken_end,%d\n", broken_end);
        fprintf(gates, "events,%d\n", event_count);
        fprintf(gates, "ff_broken,%d\n", ff_b);
        fprintf(gates, "pf_broken,%d\n", pf_b);
        fprintf(gates, "pp_broken,%d\n", pp_b);
        fprintf(gates, "first_break_id,%d\n", first_id);
        fprintf(gates, "first_break_step,%d\n", first_step);
        fprintf(gates, "first_break_type,%d\n", first_type);
        fprintf(gates, "BAND_HALF,%.6g\n", BAND_HALF);
        fprintf(gates, "FT_FF,%.6g\n", FT_FF);
        fprintf(gates, "tip_end,%.8e\n", tip_uz);
        fclose(gates);
    }

    {
        FILE *t = fopen(OUT_DIR "/report/report.txt", "w");
        if (t) {
            fprintf(t, "C2A package=%s phase2=%s mode=%s layer3=%s (C2B=NOT_CLAIMED)\n",
                    package ? "PASS" : "FAIL",
                    phase2 ? "PASS" : "FAIL",
                    mode_ok ? "PASS" : "REVIEW",
                    layer3 ? "COMPLETE" : "INCOMPLETE");
            fprintf(t, "broken=%d→%d events=%d first=%d type=%d@%d FF/PF/PP=%d/%d/%d\n",
                    broken0, broken_end, event_count, first_id, first_type, first_step,
                    ff_b, pf_b, pp_b);
            fprintf(t, "tip=%.6e maxFn=%.3e BAND=%.4g Ft_FF=%.1e\n",
                    tip_uz, max_fn_peak, BAND_HALF, FT_FF);
            fclose(t);
        }
    }

    printf("[C2A] DONE package=%s phase2=%s mode=%s broken=%d→%d FF/PF=%d/%d "
           "(C2B not claimed) → %s\n",
           package ? "PASS" : "FAIL",
           phase2 ? "PASS" : "FAIL",
           mode_ok ? "PASS" : "REVIEW",
           broken0, broken_end, ff_b, pf_b, OUT_DIR);

    free(tet_phys); free(g_x0); free(g_y0); free(g_z0);
    prototype_finalize();
    return package ? 0 : 1;
}
