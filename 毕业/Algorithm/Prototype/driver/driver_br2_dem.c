/*
 * ADR025 Stage 8 / S5 — pure DEM control (br2_dem)
 *
 * Full-disk packing (ADR024 clip, no BC), all FREE, plate→DEM, no FEM/Proxy.
 * Same material / plate / U / Ft protocol as BR2_Strip_F.
 *
 * S5 primary metric (after path-analysis evidence):
 *   P_dem = 0.5*(|R_top.reaction_dem|+|R_bot.reaction_dem|)
 *   |P_dem_pure - P_dem_strip| / P_dem_strip <= 20%
 *   Ref: Result/BR2_Strip_F/report/dem_subdomain_reaction.csv
 *
 * Total plate reaction remains INFO only (path-incomparable).
 * Output: Result/BR2_DEM/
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
#include "sphere_pack_clip.h"
#include "body_types.h"
#include "contact_plate.h"
#include "vtk_detail.h"

#define OUT_DIR      "Result/BR2_DEM"
#define STRIP_REF    "Result/BR2_Strip_F/report/report.txt"
#define STRIP_DEM_CSV "Result/BR2_Strip_F/report/dem_subdomain_reaction.csv"
#define G0_REF       "Result/BR2_G0/report/loading_acceptance.csv"
#define MSH_PATH     "gmsh/brazilian/disk_br15.msh"
#define RD_META      0.050
#define SPACING      0.005
#define R_SPHERE     (0.5 * SPACING)
#define U_MAX        2.5e-3
#define T_RAMP       5.0e-4
#define DT_LOAD      1.0e-8
#define STEPS        100000
#define SAMPLE_EVERY 2000
#define PRINT_EVERY  10000
#define VTK_EVERY    20000
#define VTK_STEPS_CAP 32

#define FT_BREAK     5.0e1
#define S5_TOL       0.20

static const int FEM_SPECIMEN_IDS[2] = {1, 3};
static PlateContact *g_top, *g_bot;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\BR2_DEM mkdir Result\\BR2_DEM");
    system("if not exist Result\\BR2_DEM\\report mkdir Result\\BR2_DEM\\report");
    system("if not exist Result\\BR2_DEM\\curve mkdir Result\\BR2_DEM\\curve");
    system("if not exist Result\\BR2_DEM\\vtk mkdir Result\\BR2_DEM\\vtk");
    system("if not exist Result\\BR2_DEM\\events mkdir Result\\BR2_DEM\\events");
#else
    system("mkdir -p " OUT_DIR "/report " OUT_DIR "/curve "
                   OUT_DIR "/vtk " OUT_DIR "/events");
#endif
}

static void set_all_free(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        sphere_motion_mode[i] = MOTION_FREE;
        sphere_hostTet[i] = HOST_INVALID;
    }
}

static void set_bond_kn(double kn)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        bond_kn[b] = kn;
        bond_ks[b] = 0.0;
        bond_ft[b] = FT_BREAK;
    }
}

static void dem_damp(double a)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        sphere_vx[i] *= a;
        sphere_vy[i] *= a;
        sphere_vz[i] *= a;
    }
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
        fprintf(ev, "%d,%.8e,%d\n", step, t, b);
        n++;
    }
    return n;
}

static int any_nan(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        if (!isfinite(sphere_x[i]) || !isfinite(sphere_y[i])) return 1;
        if (!isfinite(sphere_vx[i]) || !isfinite(sphere_vy[i])) return 1;
    }
    return 0;
}

/* Pure DEM step: wall → bond → damp → plate DEM → integrate FREE */
static void pure_dem_step(void)
{
    plate_contact_advance(g_top, proto_time);
    plate_contact_advance(g_bot, proto_time);
    sphere_clear_force();
    bond_compute_force();
    dem_damp(0.98);
    plate_contact_apply_to_dem(g_top, NULL);
    plate_contact_apply_to_dem(g_bot, NULL);
    dem_step();
}

/* Parse "peak=1.23e+05" or "peak_total=..." from strip report.txt (INFO only) */
static int read_strip_total_peak(double *out)
{
    FILE *fp;
    char line[512];
    *out = 0.0;
    fp = fopen(STRIP_REF, "r");
    if (!fp) return 0;
    while (fgets(line, sizeof(line), fp)) {
        char *p = strstr(line, "peak=");
        if (!p) continue;
        if (sscanf(p, "peak=%lf", out) == 1) {
            fclose(fp);
            return 1;
        }
    }
    fclose(fp);
    return 0;
}

/* S5 primary ref: peak_load_dem from dem_subdomain_reaction.csv */
static int read_csv_metric(const char *path, const char *key, double *out)
{
    FILE *fp;
    char line[512], m[128];
    double v;
    *out = 0.0;
    fp = fopen(path, "r");
    if (!fp) return 0;
    while (fgets(line, sizeof(line), fp)) {
        if (sscanf(line, "%127[^,],%lf", m, &v) == 2 && strcmp(m, key) == 0) {
            *out = v;
            fclose(fp);
            return 1;
        }
    }
    fclose(fp);
    return 0;
}

/* Parse peak_load from G0 loading_acceptance.csv (INFO) */
static int read_g0_peak(double *out)
{
    FILE *fp;
    char line[512];
    *out = 0.0;
    fp = fopen(G0_REF, "r");
    if (!fp) return 0;
    while (fgets(line, sizeof(line), fp)) {
        if (sscanf(line, "peak_load,%lf", out) == 1) {
            fclose(fp);
            return 1;
        }
    }
    fclose(fp);
    return 0;
}

int main(void)
{
    GeometryExtractConfig gcfg;
    ProtoGeometryContext gctx;
    PackingBox box;
    PlateFacePair plates;
    ParticlePackReport prep;
    ProtoBody bodies[PROTO_MAX_BODY];
    int n_body = 0;
    PlateContact top, bottom;
    int *tet_phys = NULL;
    int step, broken0, broken_end, event_count = 0, n_new;
    int fail_geom = 0, fail_break = 0, fail_consist = 0, fail_nan = 0;
    int have_ref = 0, have_tot = 0, have_g0 = 0, pass_s5 = 0, run_ok = 0, vtk_pass = 0;
    int vtk_steps[VTK_STEPS_CAP], n_vtk = 0;
    int cd_max = 0, first_id = -1, first_step = -1;
    double peak_load = 0.0, peak_dem = 0.0, load = 0.0, load_dem = 0.0, disp = 0.0;
    double R_top = 0.0, R_bot = 0.0;
    double peak_strip_dem = 0.0, peak_strip_tot = 0.0, peak_g0 = 0.0;
    double rel_err = 1.0e30, rel_tot = 1.0e30, rel_g0 = 1.0e30;
    const double rho = 2000.0;
    const double mass = rho * SPACING * SPACING * SPACING;
    const double E = 60.0e9;
    FILE *hist, *ev, *rep, *gates, *s5;

    printf("[BR2_DEM] ADR025 Stage8 pure DEM full-disk | no FEM / no Proxy\n");
    printf("[BR2_DEM] OUT=%s S5_tol=%.0f%% vs %s\n", OUT_DIR, S5_TOL * 100.0, STRIP_REF);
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
        sphere_generate_in_box(&box, R_SPHERE, mass, SPACING, PACK_SCHEME_SC) != 0 ||
        sphere_clip_to_geometry(&gctx) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    particle_pack_verify(&prep, 1.0e-12);
    particle_pack_write_report(&prep, OUT_DIR "/report/particle_pack.csv");

    if (prep.overlap_pairs != 0 || sphere_num <= 0)
        fail_geom = 1;

    /* Pure DEM identity: all FREE, full disk */
    set_all_free();
    if (geometry_plate_faces(&gctx, &plates) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }

    proto_sphere_radius = R_SPHERE;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * R_SPHERE;
    proto_bond_rcut = SPACING * 1.42;
    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    set_bond_kn(E * SPACING);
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

    g_top = &top;
    g_bot = &bottom;

    proto_dt = DT_LOAD;
    proto_time = 0.0;

    hist = fopen(OUT_DIR "/curve/force_displacement.csv", "w");
    if (hist)
        fprintf(hist, "step,time,disp,load_total,load_dem,load_fem,"
                      "R_top,R_top_dem,R_top_fem,R_bot,R_bot_dem,R_bot_fem,"
                      "broken,events,cd_top,cd_bot\n");
    ev = fopen(OUT_DIR "/events/bond_break.csv", "w");
    if (ev) fprintf(ev, "step,time,bond_id\n");

    printf("[BR2_DEM] setup n=%d bonds=%d overlap=%d broken0=%d (all FREE)\n",
           sphere_num, bond_num, prep.overlap_pairs, broken0);

    vtk_timeline_write(OUT_DIR, 0, 1);
    vtk_steps[n_vtk++] = 0;

    for (step = 0; step <= STEPS; ++step) {
        pure_dem_step();
        n_new = bond_check_break(step);
        if (n_new < 0) n_new = 0;
        event_count += log_new_breaks(ev, step, proto_time);

        if (first_id < 0) {
            int b;
            for (b = 0; b < bond_num; ++b) {
                if (bond_break_step[b] == step) {
                    first_id = b;
                    first_step = step;
                    break;
                }
            }
        }

        if (any_nan()) {
            fail_nan = 1;
            fprintf(stderr, "[BR2_DEM] NaN at step %d\n", step);
            break;
        }

        R_top = plate_contact_reaction_total(&top);
        R_bot = plate_contact_reaction_total(&bottom);
        load = plate_contact_load_avg(&top, &bottom);
        load_dem = 0.5 * (fabs(top.reaction_dem) + fabs(bottom.reaction_dem));
        disp = fabs(top.cur_offset);
        if (top.contacts_dem + bottom.contacts_dem > cd_max)
            cd_max = top.contacts_dem + bottom.contacts_dem;
        if (load > peak_load) peak_load = load;
        if (load_dem > peak_dem) peak_dem = load_dem;

        proto_time += proto_dt;

        if (step > 0 && vtk_timeline_want(step, STEPS, VTK_EVERY)) {
            vtk_timeline_write(OUT_DIR, step, 1);
            if (n_vtk < VTK_STEPS_CAP &&
                (n_vtk == 0 || vtk_steps[n_vtk - 1] != step))
                vtk_steps[n_vtk++] = step;
        }

        if (step % SAMPLE_EVERY == 0 || step == STEPS) {
            if (hist)
                fprintf(hist,
                        "%d,%.8e,%.8e,%.8e,%.8e,%.8e,"
                        "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                        "%d,%d,%d,%d\n",
                        step, proto_time, disp, load, load_dem, 0.0,
                        R_top, top.reaction_dem, top.reaction_fem,
                        R_bot, bottom.reaction_dem, bottom.reaction_fem,
                        count_broken(), event_count,
                        top.contacts_dem, bottom.contacts_dem);
        }
        if (step % PRINT_EVERY == 0)
            printf("[BR2_DEM] step=%d disp=%.3e load=%.3e broken=%d cd=%d\n",
                   step, disp, load, count_broken(), cd_max);
    }

    if (hist) fclose(hist);
    if (ev) fclose(ev);

    broken_end = count_broken();
    if (broken_end <= broken0) fail_break = 1;
    if (event_count != (broken_end - broken0)) fail_consist = 1;

    vtk_pass = vtk_timeline_verify(OUT_DIR, vtk_steps, n_vtk, STEPS, 1);

    /* S5 primary: plate DEM reaction vs strip export */
    have_ref = read_csv_metric(STRIP_DEM_CSV, "peak_load_dem", &peak_strip_dem);
    have_tot = read_strip_total_peak(&peak_strip_tot);
    if (!have_tot)
        read_csv_metric(STRIP_DEM_CSV, "peak_load_total", &peak_strip_tot);
    have_g0 = read_g0_peak(&peak_g0);

    if (have_ref && peak_strip_dem > 0.0 && peak_dem > 0.0) {
        rel_err = fabs(peak_dem - peak_strip_dem) / peak_strip_dem;
        pass_s5 = (rel_err <= S5_TOL) ? 1 : 0;
    }
    if (peak_strip_tot > 0.0 && peak_load > 0.0)
        rel_tot = fabs(peak_load - peak_strip_tot) / peak_strip_tot;
    if (have_g0 && peak_g0 > 0.0 && peak_load > 0.0)
        rel_g0 = fabs(peak_load - peak_g0) / peak_g0;

    run_ok = (!fail_geom && !fail_break && !fail_consist && !fail_nan &&
              peak_dem > 1.0 && cd_max > 0 && vtk_pass);

    s5 = fopen(OUT_DIR "/report/s5_compare.csv", "w");
    if (s5) {
        fprintf(s5, "metric,value\n");
        fprintf(s5, "S5_primary_metric,P_dem_plate_FREE\n");
        fprintf(s5, "definition,0.5*(|R_top.reaction_dem|+|R_bot.reaction_dem|)\n");
        fprintf(s5, "S5_total_plate,INFO_path_incomparable\n");
        fprintf(s5, "morphology,full_disk_pure_DEM\n");
        fprintf(s5, "n_sphere,%d\n", sphere_num);
        fprintf(s5, "peak_P_dem_pure,%.8e\n", peak_dem);
        fprintf(s5, "peak_P_dem_strip,%.8e\n", peak_strip_dem);
        fprintf(s5, "rel_err_P_dem,%.8e\n", have_ref ? rel_err : -1.0);
        fprintf(s5, "peak_P_total_pure,%.8e\n", peak_load);
        fprintf(s5, "peak_P_total_strip,%.8e\n", peak_strip_tot);
        fprintf(s5, "rel_err_P_total_info,%.8e\n",
                peak_strip_tot > 0.0 ? rel_tot : -1.0);
        fprintf(s5, "peak_g0_total_info,%.8e\n", peak_g0);
        fprintf(s5, "rel_err_vs_g0_total_info,%.8e\n", have_g0 ? rel_g0 : -1.0);
        fprintf(s5, "tol,%.4f\n", S5_TOL);
        fprintf(s5, "have_P_dem_strip_ref,%d\n", have_ref);
        fprintf(s5, "S5_primary,%s\n",
                !have_ref ? "OPEN_NO_REF" : (pass_s5 ? "PASS" : "FAIL"));
        fclose(s5);
    }

    rep = fopen(OUT_DIR "/report/BR2_DEM_Report.md", "w");
    if (rep) {
        fprintf(rep, "# BR2_DEM — Stage8 Pure DEM / S5 (P_dem metric)\n\n");
        fprintf(rep, "**Morphology:** full-disk SC+clip, all FREE, plate→DEM  \n");
        fprintf(rep, "**S5 primary:** P_dem plate contact on FREE spheres  \n");
        fprintf(rep, "**Ref:** `%s`  \n", STRIP_DEM_CSV);
        fprintf(rep, "**Total plate reaction:** INFO only (path-incomparable)\n\n");
        fprintf(rep, "## Setup\n\n");
        fprintf(rep, "| Item | Value |\n|------|------:|\n");
        fprintf(rep, "| spheres | %d (all FREE) |\n", sphere_num);
        fprintf(rep, "| bonds | %d |\n", bond_num);
        fprintf(rep, "| overlap | %d |\n", prep.overlap_pairs);
        fprintf(rep, "| U_MAX / Ft | %.3e / %.3e |\n\n", U_MAX, FT_BREAK);
        fprintf(rep, "## Run\n\n");
        fprintf(rep, "| Item | Value |\n|------|------:|\n");
        fprintf(rep, "| broken | %d → %d |\n", broken0, broken_end);
        fprintf(rep, "| events | %d |\n", event_count);
        fprintf(rep, "| first break | bond %d @ %d |\n", first_id, first_step);
        fprintf(rep, "| peak P_dem | %.6e |\n", peak_dem);
        fprintf(rep, "| peak P_total | %.6e |\n", peak_load);
        fprintf(rep, "| max DEM contacts | %d |\n\n", cd_max);
        fprintf(rep, "## S5 ≤20%% on P_dem\n\n");
        fprintf(rep, "| Item | Value |\n|------|------:|\n");
        fprintf(rep, "| peak P_dem strip | %.6e |\n", peak_strip_dem);
        if (have_ref)
            fprintf(rep, "| rel_err P_dem | %.6e (%.4f%%) |\n",
                    rel_err, rel_err * 100.0);
        if (peak_strip_tot > 0.0)
            fprintf(rep, "| rel_err P_total (info) | %.4f (%.1f%%) |\n",
                    rel_tot, rel_tot * 100.0);
        fprintf(rep, "| tol | %.0f%% |\n", S5_TOL * 100.0);
        fprintf(rep, "| **S5 primary** | **%s** |\n\n",
                !have_ref ? "OPEN_NO_REF" : (pass_s5 ? "PASS" : "FAIL"));
        fprintf(rep, "**Run integrity: %s**\n", run_ok ? "PASS" : "FAIL");
        fclose(rep);
    }

    gates = fopen(OUT_DIR "/report/gates.csv", "w");
    if (gates) {
        fprintf(gates, "gate,result\n");
        fprintf(gates, "geometry_full_disk_all_free,%s\n", fail_geom ? "FAIL" : "PASS");
        fprintf(gates, "break_increase,%s\n", fail_break ? "FAIL" : "PASS");
        fprintf(gates, "event_consist,%s\n", fail_consist ? "FAIL" : "PASS");
        fprintf(gates, "no_nan,%s\n", fail_nan ? "FAIL" : "PASS");
        fprintf(gates, "run_integrity,%s\n", run_ok ? "PASS" : "FAIL");
        fprintf(gates, "vtk_timeline,%s\n", vtk_pass ? "PASS" : "FAIL");
        fprintf(gates, "S5_metric,P_dem_plate_FREE\n");
        fprintf(gates, "S5_le_20pct,%s\n",
                !have_ref ? "OPEN" : (pass_s5 ? "PASS" : "FAIL"));
        fprintf(gates, "S5_total_plate_info,%s\n",
                (peak_strip_tot > 0.0 && rel_tot <= S5_TOL) ? "PASS" :
                (peak_strip_tot > 0.0 ? "FAIL_PATH_INCOMPARABLE" : "OPEN"));
        fprintf(gates, "stage8_br2_dem,%s\n",
                (run_ok && have_ref && pass_s5) ? "PASS" :
                (run_ok && !have_ref) ? "PASS_RUN_S5_OPEN" :
                (run_ok ? "PASS_RUN_S5_FAIL" : "FAIL"));
        fprintf(gates, "case_complete,%s\n",
                (run_ok && have_ref && pass_s5)
                    ? "ELIGIBLE_AFTER_HUMAN_VTK" : "NO");
        fclose(gates);
    }

    {
        FILE *d = fopen(OUT_DIR "/report/dem_subdomain_reaction.csv", "w");
        if (d) {
            fprintf(d, "metric,value\n");
            fprintf(d, "definition,0.5*(|R_top.reaction_dem|+|R_bot.reaction_dem|)\n");
            fprintf(d, "excludes,plate FEM reaction (always 0 in pure DEM)\n");
            fprintf(d, "model,br2_dem\n");
            fprintf(d, "morphology,full_disk_pure_DEM\n");
            fprintf(d, "n_sphere,%d\n", sphere_num);
            fprintf(d, "n_proxy,0\n");
            fprintf(d, "n_free,%d\n", sphere_num);
            fprintf(d, "peak_load_total,%.8e\n", peak_load);
            fprintf(d, "peak_load_dem,%.8e\n", peak_dem);
            fprintf(d, "peak_load_fem,%.8e\n", 0.0);
            fprintf(d, "final_load_dem,%.8e\n", load_dem);
            fprintf(d, "final_load_fem,%.8e\n", 0.0);
            fprintf(d, "dem_share_at_peak_total,1.0\n");
            fclose(d);
        }
    }

    {
        FILE *t = fopen(OUT_DIR "/report/report.txt", "w");
        if (t) {
            fprintf(t, "BR2_DEM run=%s S5=%s metric=P_dem vtk=%s\n",
                    run_ok ? "PASS" : "FAIL",
                    !have_ref ? "OPEN" : (pass_s5 ? "PASS" : "FAIL"),
                    vtk_pass ? "PASS" : "FAIL");
            fprintf(t, "n=%d broken=%d→%d peak_dem=%.6e strip_P_dem=%.6e rel=%.6e\n",
                    sphere_num, broken0, broken_end, peak_dem, peak_strip_dem,
                    have_ref ? rel_err : -1.0);
            fprintf(t, "peak_total=%.6e strip_total=%.6e rel_tot_info=%.4f\n",
                    peak_load, peak_strip_tot,
                    peak_strip_tot > 0.0 ? rel_tot : -1.0);
            fclose(t);
        }
    }

    printf("[BR2_DEM] run=%s S5=%s (P_dem) vtk=%s | n=%d peak_dem=%.3e "
           "strip=%.3e → %s\n",
           run_ok ? "PASS" : "FAIL",
           !have_ref ? "OPEN" : (pass_s5 ? "PASS" : "FAIL"),
           vtk_pass ? "PASS" : "FAIL",
           sphere_num, peak_dem, peak_strip_dem, OUT_DIR);
    if (have_ref)
        printf("[BR2_DEM] S5 |P_dem-pure - P_dem-strip|/P_dem-strip = %.4f%% "
               "(tol 20%%)\n", rel_err * 100.0);
    if (peak_strip_tot > 0.0)
        printf("[BR2_DEM] INFO |P_total| rel = %.2f%% (path-incomparable)\n",
               rel_tot * 100.0);

    free(tet_phys);
    prototype_finalize();
    if (!run_ok) return 1;
    if (have_ref && !pass_s5) return 2;
    return 0;
}
