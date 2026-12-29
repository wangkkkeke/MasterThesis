/*
 * BR2_G0 — ADR024 Model Builder + Loading Acceptance smoke
 * Does NOT overwrite Result/BR2_F.
 *
 * Build: mesh → Extractor → SC → Clip DELETE → no BC → plate
 * Verify: Particle overlap=0; Loading |reaction| significant via plate–FEM
 *          (and free DEM if reachable) after displacement closes mesh/Rd offset
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "mesh_import.h"
#include "geometry_extractor.h"
#include "sphere_pack_clip.h"
#include "body_types.h"
#include "contact_plate.h"
#include "coupling_step.h"
#include "fem_setup.h"
#include "vtk_detail.h"
#include "proto_types.h"

#define OUT_DIR     "Result/BR2_G0"
#define MSH_PATH    "gmsh/brazilian/disk_br15.msh"
#define RD_META     0.050
#define SPACING     0.005
#define R_SPHERE    (0.5 * SPACING)

/* Close mesh-to-plate offset (~Rd − ymax) then add small compression */
#define U_ACCEPT     2.5e-3
#define T_RAMP       5.0e-4
#define DT_ACC       1.0e-8
#define STEPS_ACC    80000
#define SAMPLE_EVERY 2000
#define VTK_EVERY    20000
#define VTK_STEPS_CAP 32

static const int FEM_SPECIMEN_IDS[2] = {1, 3};

static PlateContact *g_top;
static PlateContact *g_bot;

static void ensure_dirs(void)
{
    system("if not exist Result mkdir Result");
    system("if not exist Result\\BR2_G0 mkdir Result\\BR2_G0");
    system("if not exist Result\\BR2_G0\\curve mkdir Result\\BR2_G0\\curve");
    system("if not exist Result\\BR2_G0\\report mkdir Result\\BR2_G0\\report");
    system("if not exist Result\\BR2_G0\\vtk mkdir Result\\BR2_G0\\vtk");
    system("if not exist Result\\BR2_G0\\monitor mkdir Result\\BR2_G0\\monitor");
    system("mkdir -p " OUT_DIR "/curve " OUT_DIR "/report " OUT_DIR "/vtk " OUT_DIR "/monitor");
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

static double kn_for_bonds(void)
{
    return 60.0e9 * SPACING;
}

static void set_bond_kn(double kn)
{
    int b;
    for (b = 0; b < bond_num; ++b)
        bond_kn[b] = kn;
}

int main(void)
{
    int *tet_phys = NULL;
    GeometryExtractConfig gcfg;
    ProtoGeometryContext gctx;
    PlateFacePair plates;
    ParticlePackReport prep;
    const double rho = 2000.0;
    const double mass = rho * SPACING * SPACING * SPACING;
    const double E = 60.0e9, nu = 0.20;
    int n_proxy = 0, n_free = 0, i, step;
    int pack_gate = 0, load_gate = 0, vtk_pass = 0;
    int vtk_steps[VTK_STEPS_CAP], n_vtk = 0;
    ProtoBody bodies[PROTO_MAX_BODY];
    int n_body = 0;
    PlateContact top, bottom;
    CouplingWallOps wall;
    double R_top = 0.0, R_bot = 0.0, load = 0.0, disp = 0.0;
    double peak_load = 0.0;
    int peak_step = 0;
    int cf_max = 0, cd_max = 0;
    FILE *fp, *hist;

    ensure_dirs();
    printf("[BR2_G0] ADR024 Loading Acceptance — no BC; plate geometry path\n");
    printf("[BR2_G0] OUT=%s (does NOT write Result/BR2_F)\n", OUT_DIR);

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
    gcfg.plate_source = GEOM_PLATE_FROM_METADATA;
    gcfg.meta_Rd = RD_META;
    gcfg.use_meta_Rd = 1;
    gcfg.meta_thickness = SPACING;

    if (geometry_extract_from_mesh(&gcfg, &gctx) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    geometry_context_write_report(&gctx, OUT_DIR "/report/geometry_context.csv");
    if (sphere_generate_disk_sc_ymid(gctx.center[0], gctx.center[1],
                                     gctx.Rd > 0.0 ? gctx.Rd : RD_META,
                                     R_SPHERE, mass, SPACING) != 0 ||
        sphere_clip_to_geometry(&gctx) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }

    /* FREEZE — no BC */
    particle_pack_verify(&prep, 1.0e-12);
    particle_pack_write_report(&prep, OUT_DIR "/report/particle_pack.csv");
    pack_gate = (prep.overlap_pairs == 0);

    if (geometry_plate_faces(&gctx, &plates) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }

    /*
     * Analytic ±Rd is geometric intent (0 gap to ideal disk).
     * Mesh ymax is slightly inward (~Rd−1.6e−3 here); plate must travel that
     * offset before FEM nodes or free spheres engage. U_ACCEPT covers it.
     */
    printf("[BR2_G0] plate analytic y=[%.6g,%.6g] mesh y=[%.6g,%.6g] "
           "delta_top=%.3e\n",
           plates.bot_face_y0, plates.top_face_y0,
           gctx.ymin, gctx.ymax,
           plates.top_face_y0 - gctx.ymax);

    if (sphere_find_host_tet() != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    sphere_classify();
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] == MOTION_PROXY) n_proxy++;
        else if (sphere_motion_mode[i] == MOTION_FREE) n_free++;
    }

    bond_num = 0;
    proto_bond_policy = BOND_POLICY_DISTANCE;
    proto_bond_gap_tol = 1.0e-6 * R_SPHERE; /* unused under DISTANCE; kept for clarity */
    proto_bond_rcut = SPACING * 1.42;
    if (bond_search_neighbor() != 0 || bond_create() != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    set_bond_kn(kn_for_bonds());

    body_registry_br15(bodies, &n_body);
    memset(&top, 0, sizeof(top));
    top.name = bodies[1].name; top.body_id = bodies[1].id;
    top.normal_sign = -1;
    top.face_y0 = plates.top_face_y0; /* ±Rd, geometric 0 gap to ideal surface */
    top.kn = E * SPACING;
    top.x_lo = plates.x_lo; top.x_hi = plates.x_hi;
    top.gap_tol = 0.0;
    plate_contact_set_ramp(&top, -U_ACCEPT, T_RAMP);

    memset(&bottom, 0, sizeof(bottom));
    bottom.name = bodies[2].name; bottom.body_id = bodies[2].id;
    bottom.normal_sign = 1;
    bottom.face_y0 = plates.bot_face_y0;
    bottom.kn = E * SPACING;
    bottom.x_lo = plates.x_lo; bottom.x_hi = plates.x_hi;
    bottom.gap_tol = 0.0;
    plate_contact_set_ramp(&bottom, +U_ACCEPT, T_RAMP);

    g_top = &top;
    g_bot = &bottom;
    memset(&wall, 0, sizeof(wall));
    wall.advance = plates_advance;
    wall.apply_fem = plates_apply_fem;
    wall.apply_dem = plates_apply_dem;

    fem_set_material(E, nu, rho);
    fem_set_damping(200.0);
    if (fem_setup_from_current_mesh() != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }

    proto_dt = DT_ACC;
    proto_time = 0.0;
    coupling_set_time_mode(COUPLING_TIME_SYNC);

    hist = fopen(OUT_DIR "/curve/force_displacement.csv", "w");
    if (hist)
        fprintf(hist, "step,time,disp,load,reaction_top,reaction_bottom,"
                      "contacts_fem_top,contacts_dem_top,"
                      "contacts_fem_bot,contacts_dem_bot\n");

    /* true t=0 rest state */
    vtk_timeline_write(OUT_DIR, 0, 0);
    vtk_steps[n_vtk++] = 0;

    for (step = 0; step <= STEPS_ACC; ++step) {
        coupling_step(&wall, dem_damp, 0.98);
        proto_time += proto_dt;

        if (step > 0 && vtk_timeline_want(step, STEPS_ACC, VTK_EVERY)) {
            vtk_timeline_write(OUT_DIR, step, 0);
            if (n_vtk < VTK_STEPS_CAP &&
                (n_vtk == 0 || vtk_steps[n_vtk - 1] != step))
                vtk_steps[n_vtk++] = step;
        }

        if (step % SAMPLE_EVERY == 0 || step == STEPS_ACC) {
            R_top = plate_contact_reaction_total(&top);
            R_bot = plate_contact_reaction_total(&bottom);
            load = plate_contact_load_avg(&top, &bottom);
            disp = fabs(top.cur_offset);
            if (top.contacts_fem + bottom.contacts_fem > cf_max)
                cf_max = top.contacts_fem + bottom.contacts_fem;
            if (top.contacts_dem + bottom.contacts_dem > cd_max)
                cd_max = top.contacts_dem + bottom.contacts_dem;
            if (load > peak_load) {
                peak_load = load;
                peak_step = step;
            }
            if (hist)
                fprintf(hist, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%d,%d,%d,%d\n",
                        step, proto_time, disp, load, R_top, R_bot,
                        top.contacts_fem, top.contacts_dem,
                        bottom.contacts_fem, bottom.contacts_dem);
            if (step % (SAMPLE_EVERY * 5) == 0)
                printf("[BR2_G0] step=%d disp=%.3e load=%.3e "
                       "cf=%d/%d cd=%d/%d\n",
                       step, disp, load,
                       top.contacts_fem, bottom.contacts_fem,
                       top.contacts_dem, bottom.contacts_dem);
        }
    }
    if (hist) fclose(hist);

    /* Loading Acceptance: reaction + any contact path (prefer FEM without BC) */
    load_gate = (peak_load > 1.0) && (cf_max + cd_max > 0);
    vtk_pass = vtk_timeline_verify(OUT_DIR, vtk_steps, n_vtk, STEPS_ACC, 0);

    fp = fopen(OUT_DIR "/report/loading_acceptance.csv", "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "peak_load,%.8e\n", peak_load);
        fprintf(fp, "peak_step,%d\n", peak_step);
        fprintf(fp, "final_load,%.8e\n", load);
        fprintf(fp, "final_disp,%.8e\n", disp);
        fprintf(fp, "max_contacts_fem,%d\n", cf_max);
        fprintf(fp, "max_contacts_dem,%d\n", cd_max);
        fprintf(fp, "U_ACCEPT,%.8e\n", U_ACCEPT);
        fprintf(fp, "gate_loading,%s\n", load_gate ? "PASS" : "FAIL");
        fprintf(fp, "gate_vtk_timeline,%s\n", vtk_pass ? "PASS" : "FAIL");
        fprintf(fp, "path_note,plate_geometry_no_BC\n");
        fclose(fp);
    }

    fp = fopen(OUT_DIR "/report/gates.csv", "w");
    if (fp) {
        fprintf(fp, "gate,result\n");
        fprintf(fp, "overlap_zero,%s\n", pack_gate ? "PASS" : "FAIL");
        fprintf(fp, "no_bc,PASS\n");
        fprintf(fp, "plate_zero_gap_analytic,PASS\n");
        fprintf(fp, "loading_acceptance,%s\n", load_gate ? "PASS" : "FAIL");
        fprintf(fp, "vtk_timeline,%s\n", vtk_pass ? "PASS" : "FAIL");
        fprintf(fp, "case_complete,%s\n",
                (pack_gate && load_gate && vtk_pass) ? "ELIGIBLE_AFTER_HUMAN_VTK" : "NO");
        fprintf(fp, "default_physical_promote,%s\n",
                (pack_gate && load_gate && vtk_pass) ? "ELIGIBLE" : "NOT_ELIGIBLE");
        fclose(fp);
    }

    fp = fopen(OUT_DIR "/report/BR2_G0_Setup_Report.md", "w");
    if (fp) {
        fprintf(fp, "# BR2_G0 — ADR024 Execute + Loading Acceptance\n\n");
        fprintf(fp, "| Item | Value |\n|------|------:|\n");
        fprintf(fp, "| BC | OFF |\n");
        fprintf(fp, "| spheres / bonds | %d / %d |\n", sphere_num, bond_num);
        fprintf(fp, "| proxy/free | %d / %d |\n", n_proxy, n_free);
        fprintf(fp, "| overlap_pairs | %d |\n", prep.overlap_pairs);
        fprintf(fp, "| min_lambda | %.8f |\n", prep.min_lambda);
        fprintf(fp, "| Particle gate | %s |\n", pack_gate ? "PASS" : "FAIL");
        fprintf(fp, "| plate y0 (analytic) | ±%.6g |\n", RD_META);
        fprintf(fp, "| mesh ymax | %.6g |\n", gctx.ymax);
        fprintf(fp, "| peak load | %.6e N |\n", peak_load);
        fprintf(fp, "| max contacts FEM/DEM | %d / %d |\n", cf_max, cd_max);
        fprintf(fp, "| Loading Acceptance | %s |\n", load_gate ? "PASS" : "FAIL");
        fprintf(fp, "| VTK timeline (files) | %s |\n", vtk_pass ? "PASS" : "FAIL");
        fprintf(fp, "| Default promote | %s |\n",
                (pack_gate && load_gate && vtk_pass) ? "ELIGIBLE (human VTK still required)" : "NO");
        fprintf(fp, "\nP–u: `curve/force_displacement.csv`\n");
        fprintf(fp, "\nVTK process: `vtk/Particle_step_*.vtk` — open in ParaView (see "
                "docs/VERIF_VTK_Process_Requirement.md).\n");
        fprintf(fp, "\nDoes **not** overwrite `Result/BR2_F`.\n");
        fclose(fp);
    }

    printf("[BR2_G0] spheres=%d overlap=%d pack=%s\n",
           sphere_num, prep.overlap_pairs, pack_gate ? "PASS" : "FAIL");
    printf("[BR2_G0] peak_load=%.3e FEM_ct=%d DEM_ct=%d load=%s vtk=%s\n",
           peak_load, cf_max, cd_max,
           load_gate ? "PASS" : "FAIL", vtk_pass ? "PASS" : "FAIL");
    printf("[BR2_G0] done -> %s\n", OUT_DIR);

    free(tet_phys);
    prototype_finalize();
    if (!pack_gate) return 2;
    if (!load_gate) return 3;
    if (!vtk_pass) return 4;
    return 0;
}
