/*
 * ADR025 Stage 7 / S4+S6 — BR2_Strip fracture observation
 *
 * Same symbiotic geometry as br2_strip, plus Bond Break (FF/PF).
 * Output: Result/BR2_Strip_F/  — never BR2_F / BR2_G0_F.
 *
 * Phase2 gate: broken increases; event_count == Δbroken; no NaN
 * Layer3: curves + break events + crack VTK (observation complete)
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
#include "geometry_extractor.h"
#include "geometry_mask.h"
#include "sphere_pack_clip.h"
#include "sphere_proxy_layer.h"
#include "body_types.h"
#include "contact_plate.h"
#include "coupling_step.h"
#include "fem_setup.h"
#include "vtk_detail.h"

#define OUT_DIR    "Result/BR2_Strip_F"
#define MSH_PATH   "gmsh/brazilian/disk_br15.msh"
#define RD_META    0.050
#define SPACING    0.005
#define R_SPHERE   (0.5 * SPACING)
#define BAND_HALF  0.0125
#define IFACE_HALF (0.5 * SPACING)
#define SHELL_W    SPACING

/* mesh–analytic gap needs ~2e-3; keep load window as Stage5–6 */
#define U_MAX      2.5e-3
#define T_RAMP     5.0e-4
#define DT_LOAD    1.0e-8
#define STEPS      100000
#define SAMPLE_EVERY 2000
#define VTK_EVERY  20000
#define PRINT_EVERY 10000
#define VTK_STEPS_CAP 32

#define FT_BREAK   5.0e1    /* N; pipeline enable, not calibration */
#define FT_STRONG  1.0e12

static const int FEM_SPECIMEN_IDS[2] = {1, 3};
static PlateContact *g_top, *g_bot;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\BR2_Strip_F mkdir Result\\BR2_Strip_F");
    system("if not exist Result\\BR2_Strip_F\\report mkdir Result\\BR2_Strip_F\\report");
    system("if not exist Result\\BR2_Strip_F\\curve mkdir Result\\BR2_Strip_F\\curve");
    system("if not exist Result\\BR2_Strip_F\\vtk mkdir Result\\BR2_Strip_F\\vtk");
    system("if not exist Result\\BR2_Strip_F\\events mkdir Result\\BR2_Strip_F\\events");
#else
    system("mkdir -p " OUT_DIR "/report " OUT_DIR "/curve "
                   OUT_DIR "/vtk " OUT_DIR "/events");
#endif
}

static void plates_advance(void)
{
    plate_contact_advance(g_top, proto_time);
    plate_contact_advance(g_bot, proto_time);
}

static void plates_apply_fem(void)
{
    plate_contact_apply_to_fem(g_top, NULL);
    plate_contact_apply_to_fem(g_bot, NULL);
}

static void plates_apply_dem(void)
{
    plate_contact_apply_to_dem(g_top, NULL);
    plate_contact_apply_to_dem(g_bot, NULL);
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

static void set_bond_kn(double kn)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        bond_kn[b] = kn;
        bond_ks[b] = 0.0;
    }
}

/* FF/PF breakable; PP immortal */
static void set_bond_ft_fracture(void)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        int ma = sphere_motion_mode[a], mb = sphere_motion_mode[c];
        int ff = (ma == MOTION_FREE && mb == MOTION_FREE);
        int pf = (ma == MOTION_PROXY && mb == MOTION_FREE) ||
                 (ma == MOTION_FREE && mb == MOTION_PROXY);
        bond_ft[b] = (ff || pf) ? FT_BREAK : FT_STRONG;
    }
}

static int bond_type_of(int b)
{
    int a = bond_sphereA[b], c = bond_sphereB[b];
    int ma = sphere_motion_mode[a], mb = sphere_motion_mode[c];
    if (ma == MOTION_FREE && mb == MOTION_FREE) return 0; /* FF */
    if ((ma == MOTION_PROXY && mb == MOTION_FREE) ||
        (ma == MOTION_FREE && mb == MOTION_PROXY)) return 1; /* PF */
    return 2; /* PP */
}

static int count_broken(void)
{
    int b, n = 0;
    for (b = 0; b < bond_num; ++b)
        if (bond_active[b] == BOND_BROKEN) n++;
    return n;
}

static int log_new_breaks(FILE *ev, int step, double t)
{
    int b, n = 0;
    if (!ev) return 0;
    for (b = 0; b < bond_num; ++b) {
        if (bond_break_step[b] != step) continue;
        fprintf(ev, "%d,%.8e,%d,%d\n", step, t, b, bond_type_of(b));
        n++;
    }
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

static int any_sphere_nan(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        if (!isfinite(sphere_x[i]) || !isfinite(sphere_y[i]) || !isfinite(sphere_z[i]))
            return 1;
        if (!isfinite(sphere_vx[i]) || !isfinite(sphere_vy[i]))
            return 1;
    }
    return 0;
}

int main(void)
{
    GeometryExtractConfig gcfg;
    ProtoGeometryContext gctx;
    GeometryMask mask;
    PackingBox box;
    PlateFacePair plates;
    ParticlePackReport prep;
    ProtoBody bodies[PROTO_MAX_BODY];
    int n_body = 0;
    PlateContact top, bottom;
    CouplingWallOps wall;
    int *tet_phys = NULL;
    int n_proxy = 0, n_free = 0, n_orphan = 0;
    int counts[4];
    int step, broken0, broken_end, event_count = 0, n_new;
    int fail_geom = 0, fail_break = 0, fail_consist = 0, fail_nan = 0;
    int ff_b = 0, pf_b = 0, pp_b = 0, ff_t = 0, pf_t = 0, pp_t = 0;
    int cf_max = 0, first_id = -1, first_step = -1;
    int have_vtk = 0, have_ev = 0, have_bratio = 0;
    int phase2 = 0, layer3 = 0, vtk_pass = 0;
    int vtk_steps[VTK_STEPS_CAP], n_vtk = 0;
    double peak_load = 0.0, peak_dem = 0.0, peak_fem = 0.0;
    double load = 0.0, load_dem = 0.0, load_fem = 0.0, disp = 0.0;
    double R_top = 0.0, R_bot = 0.0;
    double broken_ratio = 0.0;
    const double rho = 2000.0;
    const double mass = rho * SPACING * SPACING * SPACING;
    const double E = 60.0e9, nu = 0.20;
    FILE *hist, *ev, *bratio, *rep, *gates, *fb;
    int first_type = -1;
    double first_x = 0.0, first_y = 0.0, first_yf = 0.0;

    printf("[BR2_Strip_F] ADR025 Stage7 S4+S6 fracture | strip symbiotic\n");
    printf("[BR2_Strip_F] OUT=%s Ft=%.1e U_MAX=%.3e BC=OFF\n",
           OUT_DIR, FT_BREAK, U_MAX);
    ensure_dirs();

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0) return 1;
    tet_phys = (int *)malloc(sizeof(int) * 32768);
    if (!tet_phys) { prototype_finalize(); return 1; }

    if (mesh_import_gmsh(MSH_PATH, FEM_SPECIMEN_IDS, 2, tet_phys) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }

    memset(&gcfg, 0, sizeof(gcfg));
    gcfg.specimen_phys_ids = FEM_SPECIMEN_IDS;
    gcfg.n_specimen_phys = 2;
    gcfg.tet_physical_id = tet_phys;
    gcfg.shape = GEOM_SHAPE_DISK_2D;
    gcfg.use_meta_Rd = 1;
    gcfg.meta_Rd = RD_META;
    gcfg.meta_thickness = SPACING;
    gcfg.plate_source = GEOM_PLATE_FROM_METADATA;

    if (geometry_extract_from_mesh(&gcfg, &gctx) != 0 ||
        geometry_packing_box(&gctx, &box) != 0 ||
        geometry_mask_brazilian_strip(&gctx, BAND_HALF, IFACE_HALF, &mask) != 0 ||
        sphere_generate_in_box(&box, R_SPHERE, mass, SPACING, PACK_SCHEME_SC) != 0 ||
        sphere_clip_to_geometry(&gctx) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    if (sphere_clip_to_mask(&mask, (1 << GEOM_ZONE_DEM) | (1 << GEOM_ZONE_INTERFACE)) != 0) {
        free(tet_phys); prototype_finalize(); return 2;
    }
    particle_pack_verify(&prep, 1.0e-12);
    particle_pack_write_report(&prep, OUT_DIR "/report/particle_pack.csv");
    sphere_mask_zone_census(&mask, counts);

    if (prep.overlap_pairs != 0 || counts[GEOM_ZONE_FAR_FEM] != 0 ||
        counts[GEOM_ZONE_DEM] <= 0)
        fail_geom = 1;

    if (geometry_plate_faces(&gctx, &plates) != 0 ||
        sphere_find_host_tet() != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    if (sphere_apply_proxy_layer_from_mask(&mask, SHELL_W,
                                           &n_proxy, &n_free, &n_orphan) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    if (n_proxy <= 0 || n_free <= 0) fail_geom = 1;

    proto_sphere_radius = R_SPHERE;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * R_SPHERE;
    proto_bond_rcut = SPACING * 1.42;
    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    set_bond_kn(E * SPACING);
    set_bond_ft_fracture();
    broken0 = count_broken();

    body_registry_br15(bodies, &n_body);
    memset(&top, 0, sizeof(top));
    top.name = bodies[1].name; top.body_id = bodies[1].id;
    top.normal_sign = -1;
    top.face_y0 = plates.top_face_y0;
    top.kn = E * SPACING;
    top.x_lo = plates.x_lo; top.x_hi = plates.x_hi;
    top.gap_tol = 0.0;
    plate_contact_set_ramp(&top, -U_MAX, T_RAMP);

    memset(&bottom, 0, sizeof(bottom));
    bottom.name = bodies[2].name; bottom.body_id = bodies[2].id;
    bottom.normal_sign = 1;
    bottom.face_y0 = plates.bot_face_y0;
    bottom.kn = E * SPACING;
    bottom.x_lo = plates.x_lo; bottom.x_hi = plates.x_hi;
    bottom.gap_tol = 0.0;
    plate_contact_set_ramp(&bottom, +U_MAX, T_RAMP);

    g_top = &top; g_bot = &bottom;
    memset(&wall, 0, sizeof(wall));
    wall.advance = plates_advance;
    wall.apply_fem = plates_apply_fem;
    wall.apply_dem = plates_apply_dem;

    fem_set_material(E, nu, rho);
    fem_set_damping(200.0);
    if (fem_setup_from_current_mesh() != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }

    proto_dt = DT_LOAD;
    proto_time = 0.0;
    coupling_set_time_mode(COUPLING_TIME_SYNC);

    hist = fopen(OUT_DIR "/curve/force_displacement.csv", "w");
    if (hist)
        fprintf(hist, "step,time,disp,load_total,load_dem,load_fem,"
                      "R_top,R_top_dem,R_top_fem,R_bot,R_bot_dem,R_bot_fem,"
                      "broken,events,ff_broken,pf_broken,pp_broken,"
                      "cd_top,cd_bot,cf_top,cf_bot\n");
    bratio = fopen(OUT_DIR "/curve/broken_ratio.csv", "w");
    if (bratio) {
        have_bratio = 1;
        fprintf(bratio, "step,time,broken_total,bond_total,broken_ratio,"
                        "PP_broken,PF_broken,FF_broken\n");
    }
    ev = fopen(OUT_DIR "/events/bond_break.csv", "w");
    if (ev) {
        have_ev = 1;
        fprintf(ev, "step,time,bond_id,bond_type\n");
    }

    printf("[BR2_Strip_F] setup n=%d proxy=%d free=%d bonds=%d broken0=%d\n",
           sphere_num, n_proxy, n_free, bond_num, broken0);

    vtk_timeline_write(OUT_DIR, 0, 1);
    have_vtk = 1;
    vtk_steps[n_vtk++] = 0;

    for (step = 0; step <= STEPS; ++step) {
        coupling_step(&wall, dem_damp, 0.98);
        n_new = bond_check_break(step);
        if (n_new < 0) n_new = 0;
        event_count += log_new_breaks(ev, step, proto_time);

        if (first_id < 0) {
            int b;
            for (b = 0; b < bond_num; ++b) {
                if (bond_break_step[b] == step) {
                    int a = bond_sphereA[b], c = bond_sphereB[b];
                    first_id = b;
                    first_step = step;
                    first_type = bond_type_of(b);
                    first_x = 0.5 * (sphere_x[a] + sphere_x[c]);
                    first_y = 0.5 * (sphere_y[a] + sphere_y[c]);
                    first_yf = fabs(first_y) / RD_META;
                    break;
                }
            }
        }

        if (any_sphere_nan()) {
            fail_nan = 1;
            fprintf(stderr, "[BR2_Strip_F] NaN at step %d\n", step);
            break;
        }

        R_top = plate_contact_reaction_total(&top);
        R_bot = plate_contact_reaction_total(&bottom);
        load = plate_contact_load_avg(&top, &bottom);
        load_dem = 0.5 * (fabs(top.reaction_dem) + fabs(bottom.reaction_dem));
        load_fem = 0.5 * (fabs(top.reaction_fem) + fabs(bottom.reaction_fem));
        disp = fabs(top.cur_offset);
        if (top.contacts_fem + bottom.contacts_fem > cf_max)
            cf_max = top.contacts_fem + bottom.contacts_fem;
        if (load > peak_load) peak_load = load;
        if (load_dem > peak_dem) peak_dem = load_dem;
        if (load_fem > peak_fem) peak_fem = load_fem;

        proto_time += proto_dt;

        if (step > 0 && vtk_timeline_want(step, STEPS, VTK_EVERY)) {
            vtk_timeline_write(OUT_DIR, step, 1);
            have_vtk = 1;
            if (n_vtk < VTK_STEPS_CAP &&
                (n_vtk == 0 || vtk_steps[n_vtk - 1] != step))
                vtk_steps[n_vtk++] = step;
        }

        if (step % SAMPLE_EVERY == 0 || step == STEPS) {
            census_broken(&ff_b, &pf_b, &pp_b, &ff_t, &pf_t, &pp_t);
            if (hist)
                fprintf(hist,
                        "%d,%.8e,%.8e,%.8e,%.8e,%.8e,"
                        "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                        "%d,%d,%d,%d,%d,%d,%d,%d,%d\n",
                        step, proto_time, disp, load, load_dem, load_fem,
                        R_top, top.reaction_dem, top.reaction_fem,
                        R_bot, bottom.reaction_dem, bottom.reaction_fem,
                        count_broken(), event_count, ff_b, pf_b, pp_b,
                        top.contacts_dem, bottom.contacts_dem,
                        top.contacts_fem, bottom.contacts_fem);
            if (bratio) {
                int bt = ff_t + pf_t + pp_t;
                int bb = ff_b + pf_b + pp_b;
                double br = bt > 0 ? (double)bb / (double)bt : 0.0;
                fprintf(bratio, "%d,%.8e,%d,%d,%.8e,%d,%d,%d\n",
                        step, proto_time, bb, bt, br, pp_b, pf_b, ff_b);
            }
        }

        if (step % PRINT_EVERY == 0)
            printf("[BR2_Strip_F] step=%d disp=%.3e load=%.3e broken=%d events=%d\n",
                   step, disp, load, count_broken(), event_count);
    }

    if (hist) fclose(hist);
    if (bratio) fclose(bratio);
    if (ev) fclose(ev);

    fb = fopen(OUT_DIR "/report/first_break.csv", "w");
    if (fb) {
        fprintf(fb, "bond_id,step,bond_type,type_name,x,y,y_over_Rd,zone\n");
        if (first_id >= 0) {
            const char *tn = (first_type == 0) ? "FF" :
                             (first_type == 1) ? "PF" : "PP";
            const char *zn = (first_yf < 0.30) ? "core" :
                             (first_yf < 0.80) ? "mid" : "polar";
            fprintf(fb, "%d,%d,%d,%s,%.8e,%.8e,%.8e,%s\n",
                    first_id, first_step, first_type, tn,
                    first_x, first_y, first_yf, zn);
        }
        fclose(fb);
    }

    broken_end = count_broken();
    census_broken(&ff_b, &pf_b, &pp_b, &ff_t, &pf_t, &pp_t);
    {
        int bt = ff_t + pf_t + pp_t;
        broken_ratio = bt > 0 ? (double)broken_end / (double)bt : 0.0;
    }

    if (broken_end <= broken0) fail_break = 1;
    if (event_count != (broken_end - broken0)) fail_consist = 1;

    vtk_pass = vtk_timeline_verify(OUT_DIR, vtk_steps, n_vtk, STEPS, 1);
    phase2 = (!fail_geom && !fail_break && !fail_consist && !fail_nan &&
              peak_load > 1.0 && vtk_pass);
    layer3 = (have_vtk && have_ev && have_bratio && first_id >= 0 &&
              broken_end > 0 && vtk_pass) ? 1 : 0;

    rep = fopen(OUT_DIR "/report/BR2_Strip_F_Report.md", "w");
    if (rep) {
        fprintf(rep, "# BR2_Strip_F — ADR025 Stage7 Fracture Observation\n\n");
        fprintf(rep, "**Morphology:** far FEM + DEM strip + Proxy + FF/PF bonds  \n");
        fprintf(rep, "**Bond Break:** ON (Ft_FF/PF=%.1e, PP strong)  \n", FT_BREAK);
        fprintf(rep, "**BC:** OFF\n\n");
        fprintf(rep, "## Setup\n\n");
        fprintf(rep, "| Item | Value |\n|------|------:|\n");
        fprintf(rep, "| spheres (proxy/free) | %d (%d/%d) |\n",
                sphere_num, n_proxy, n_free);
        fprintf(rep, "| FAR spheres | %d |\n", counts[GEOM_ZONE_FAR_FEM]);
        fprintf(rep, "| bonds | %d |\n", bond_num);
        fprintf(rep, "| overlap | %d |\n", prep.overlap_pairs);
        fprintf(rep, "| U_MAX / Ft | %.3e / %.3e |\n\n", U_MAX, FT_BREAK);
        fprintf(rep, "## Fracture\n\n");
        fprintf(rep, "| Item | Value |\n|------|------:|\n");
        fprintf(rep, "| broken | %d → %d |\n", broken0, broken_end);
        fprintf(rep, "| events | %d |\n", event_count);
        fprintf(rep, "| first break | bond %d @ step %d |\n", first_id, first_step);
        if (first_id >= 0) {
            const char *tn = (first_type == 0) ? "FF" :
                             (first_type == 1) ? "PF" : "PP";
            const char *zn = (first_yf < 0.30) ? "core" :
                             (first_yf < 0.80) ? "mid" : "polar";
            fprintf(rep, "| first break type / |y|/Rd / zone | %s / %.4f / %s |\n",
                    tn, first_yf, zn);
        }
        fprintf(rep, "| FF/PF/PP broken | %d / %d / %d |\n", ff_b, pf_b, pp_b);
        fprintf(rep, "| broken_ratio | %.6e |\n", broken_ratio);
        fprintf(rep, "| peak_load (total) | %.6e |\n", peak_load);
        fprintf(rep, "| peak_load_dem (plate→DEM only) | %.6e |\n", peak_dem);
        fprintf(rep, "| peak_load_fem (plate→FEM only) | %.6e |\n", peak_fem);
        fprintf(rep, "| max FEM contacts | %d |\n\n", cf_max);
        fprintf(rep, "## Phase2\n\n");
        fprintf(rep, "| Gate | Result |\n|------|--------|\n");
        fprintf(rep, "| geometry (far=0, proxy/free) | %s |\n",
                fail_geom ? "FAIL" : "PASS");
        fprintf(rep, "| broken increases | %s |\n", fail_break ? "FAIL" : "PASS");
        fprintf(rep, "| event_count==Δbroken | %s |\n",
                fail_consist ? "FAIL" : "PASS");
        fprintf(rep, "| no NaN | %s |\n", fail_nan ? "FAIL" : "PASS");
        fprintf(rep, "| peak_load>1 | %s |\n",
                peak_load > 1.0 ? "PASS" : "FAIL");
        fprintf(rep, "\n**Phase2: %s**\n\n", phase2 ? "PASS" : "FAIL");
        fprintf(rep, "## Layer3 Observation\n\n");
        fprintf(rep, "| Artifact | Present |\n|----------|:-------:|\n");
        fprintf(rep, "| events/bond_break.csv | %s |\n", have_ev ? "YES" : "NO");
        fprintf(rep, "| curve/broken_ratio.csv | %s |\n", have_bratio ? "YES" : "NO");
        fprintf(rep, "| Crack_step_*.vtk | %s |\n", have_vtk ? "YES" : "NO");
        fprintf(rep, "\n**Layer3 Observation Complete: %s**\n",
                layer3 ? "YES" : "NO");
        fprintf(rep, "\nNext: Stage8 `br2_dem` pure DEM ≤20%% (S5).\n");
        fclose(rep);
    }

    gates = fopen(OUT_DIR "/report/gates.csv", "w");
    if (gates) {
        fprintf(gates, "gate,result\n");
        fprintf(gates, "geometry_strip,%s\n", fail_geom ? "FAIL" : "PASS");
        fprintf(gates, "phase2_break_increase,%s\n", fail_break ? "FAIL" : "PASS");
        fprintf(gates, "phase2_event_consist,%s\n", fail_consist ? "FAIL" : "PASS");
        fprintf(gates, "phase2_no_nan,%s\n", fail_nan ? "FAIL" : "PASS");
        fprintf(gates, "phase2,%s\n", phase2 ? "PASS" : "FAIL");
        fprintf(gates, "vtk_timeline,%s\n", vtk_pass ? "PASS" : "FAIL");
        fprintf(gates, "layer3_observation,%s\n", layer3 ? "COMPLETE" : "INCOMPLETE");
        fprintf(gates, "stage7_s4_s6,%s\n",
                (phase2 && layer3) ? "PASS" : "FAIL");
        fprintf(gates, "case_complete,%s\n",
                (phase2 && layer3) ? "ELIGIBLE_AFTER_HUMAN_VTK" : "NO");
        fclose(gates);
    }

    {
        FILE *t = fopen(OUT_DIR "/report/report.txt", "w");
        if (t) {
            fprintf(t, "BR2_Strip_F Phase2=%s Layer3=%s vtk=%s\n",
                    phase2 ? "PASS" : "FAIL",
                    layer3 ? "COMPLETE" : "INCOMPLETE",
                    vtk_pass ? "PASS" : "FAIL");
            fprintf(t, "broken=%d→%d events=%d first=%d@%d peak=%.6e\n",
                    broken0, broken_end, event_count, first_id, first_step,
                    peak_load);
            fprintf(t, "peak_dem=%.6e peak_fem=%.6e\n", peak_dem, peak_fem);
            fclose(t);
        }
    }

    /* DEM-subdomain plate reaction export (verification evidence; not S5 gate) */
    {
        FILE *d = fopen(OUT_DIR "/report/dem_subdomain_reaction.csv", "w");
        if (d) {
            fprintf(d, "metric,value\n");
            fprintf(d, "definition,0.5*(|R_top.reaction_dem|+|R_bot.reaction_dem|)\n");
            fprintf(d, "excludes,plate FEM reaction; proxy self-force; bond internal\n");
            fprintf(d, "model,br2_strip_f\n");
            fprintf(d, "morphology,strip_symbiotic\n");
            fprintf(d, "n_sphere,%d\n", sphere_num);
            fprintf(d, "n_proxy,%d\n", n_proxy);
            fprintf(d, "n_free,%d\n", n_free);
            fprintf(d, "peak_load_total,%.8e\n", peak_load);
            fprintf(d, "peak_load_dem,%.8e\n", peak_dem);
            fprintf(d, "peak_load_fem,%.8e\n", peak_fem);
            fprintf(d, "final_load_dem,%.8e\n", load_dem);
            fprintf(d, "final_load_fem,%.8e\n", load_fem);
            fprintf(d, "dem_share_at_peak_total,%.8e\n",
                    peak_load > 0.0 ? peak_dem / peak_load : 0.0);
            fclose(d);
        }
    }

    printf("[BR2_Strip_F] Phase2=%s Layer3=%s vtk=%s | broken=%d→%d events=%d "
           "first=%d@%d peak=%.3e → %s\n",
           phase2 ? "PASS" : "FAIL",
           layer3 ? "COMPLETE" : "INCOMPLETE",
           vtk_pass ? "PASS" : "FAIL",
           broken0, broken_end, event_count, first_id, first_step,
           peak_load, OUT_DIR);
    printf("[BR2_Strip_F] peak_dem=%.3e peak_fem=%.3e (plate contact split)\n",
           peak_dem, peak_fem);

    free(tet_phys);
    prototype_finalize();
    return (phase2 && layer3) ? 0 : 1;
}
