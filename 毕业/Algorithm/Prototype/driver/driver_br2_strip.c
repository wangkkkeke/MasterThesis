/*
 * ADR025 Stage 5–6 / D3 entry: br2_strip
 *
 * Far FEM (no spheres) + local DEM strip + Proxy Layer + PF/FF bonds
 * + plate ±Rd loading (no BC).
 * Output: Result/BR2_Strip/  — never Result/BR2_F or BR2_G0_F.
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

#define OUT_DIR    "Result/BR2_Strip"
#define MSH_PATH   "gmsh/brazilian/disk_br15.msh"
#define RD_META    0.050
#define SPACING    0.005
#define R_SPHERE   (0.5 * SPACING)
#define BAND_HALF  0.0125
#define IFACE_HALF (0.5 * SPACING)
#define SHELL_W    SPACING

#define U_LOAD     2.5e-3
#define T_RAMP     5.0e-4
#define DT_LOAD    1.0e-8
#define STEPS      80000
#define SAMPLE_EVERY 2000
#define VTK_EVERY  20000
#define VTK_STEPS_CAP 32

static const int FEM_SPECIMEN_IDS[2] = {1, 3};
static PlateContact *g_top, *g_bot;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\BR2_Strip mkdir Result\\BR2_Strip");
    system("if not exist Result\\BR2_Strip\\report mkdir Result\\BR2_Strip\\report");
    system("if not exist Result\\BR2_Strip\\curve mkdir Result\\BR2_Strip\\curve");
    system("if not exist Result\\BR2_Strip\\vtk mkdir Result\\BR2_Strip\\vtk");
#else
    system("mkdir -p " OUT_DIR "/report " OUT_DIR "/curve " OUT_DIR "/vtk");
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
    for (b = 0; b < bond_num; ++b)
        bond_kn[b] = kn;
}

static void bond_census(int *n_ff, int *n_pf, int *n_pp_act, int *n_pp_in)
{
    int b;
    *n_ff = *n_pf = *n_pp_act = *n_pp_in = 0;
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        int ma = sphere_motion_mode[a], mb = sphere_motion_mode[c];
        int pf = (ma == MOTION_PROXY && mb == MOTION_FREE) ||
                 (ma == MOTION_FREE && mb == MOTION_PROXY);
        int ff = (ma == MOTION_FREE && mb == MOTION_FREE);
        int pp = (ma == MOTION_PROXY && mb == MOTION_PROXY);
        if (ff) (*n_ff)++;
        else if (pf) (*n_pf)++;
        else if (pp) {
            if (bond_active[b] == BOND_ACTIVE) (*n_pp_act)++;
            else (*n_pp_in)++;
        }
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
    int n_ff = 0, n_pf = 0, n_pp_a = 0, n_pp_i = 0;
    int step;
    int pass_geom = 1, pass_load = 1, pass = 1, vtk_pass = 0;
    int vtk_steps[VTK_STEPS_CAP], n_vtk = 0;
    int cf_max = 0, cd_max = 0, peak_step = 0;
    double peak_load = 0.0, load = 0.0, disp = 0.0, R_top = 0.0, R_bot = 0.0;
    const double rho = 2000.0;
    const double mass = rho * SPACING * SPACING * SPACING;
    const double E = 60.0e9, nu = 0.20;
    FILE *hist, *rep, *gates;

    printf("[BR2_Strip] ADR025 D3 symbiotic load | far FEM + DEM strip\n");
    printf("[BR2_Strip] OUT=%s (not BR2_F / not G0_F)\n", OUT_DIR);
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
        pass_geom = 0;

    if (geometry_plate_faces(&gctx, &plates) != 0 ||
        sphere_find_host_tet() != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    if (sphere_apply_proxy_layer_from_mask(&mask, SHELL_W,
                                           &n_proxy, &n_free, &n_orphan) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    if (n_proxy <= 0 || n_free <= 0) pass_geom = 0;

    /* All-pair neighbor; PP become INACTIVE in bond_create */
    proto_sphere_radius = R_SPHERE;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * R_SPHERE;
    proto_bond_rcut = SPACING * 1.42;
    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    set_bond_kn(E * SPACING);
    bond_census(&n_ff, &n_pf, &n_pp_a, &n_pp_i);
    if (n_pf <= 0) pass_geom = 0;

    body_registry_br15(bodies, &n_body);
    memset(&top, 0, sizeof(top));
    top.name = bodies[1].name; top.body_id = bodies[1].id;
    top.normal_sign = -1;
    top.face_y0 = plates.top_face_y0;
    top.kn = E * SPACING;
    top.x_lo = plates.x_lo; top.x_hi = plates.x_hi;
    top.gap_tol = 0.0;
    plate_contact_set_ramp(&top, -U_LOAD, T_RAMP);

    memset(&bottom, 0, sizeof(bottom));
    bottom.name = bodies[2].name; bottom.body_id = bodies[2].id;
    bottom.normal_sign = 1;
    bottom.face_y0 = plates.bot_face_y0;
    bottom.kn = E * SPACING;
    bottom.x_lo = plates.x_lo; bottom.x_hi = plates.x_hi;
    bottom.gap_tol = 0.0;
    plate_contact_set_ramp(&bottom, +U_LOAD, T_RAMP);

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
        fprintf(hist, "step,time,disp,load,R_top,R_bot,"
                      "cf_top,cd_top,cf_bot,cd_bot,n_proxy,n_free\n");

    vtk_timeline_write(OUT_DIR, 0, 0);
    vtk_steps[n_vtk++] = 0;

    for (step = 0; step <= STEPS; ++step) {
        coupling_step(&wall, dem_damp, 0.98);
        if (any_sphere_nan()) {
            pass_load = 0;
            fprintf(stderr, "[BR2_Strip] NaN at step %d\n", step);
            break;
        }
        proto_time += proto_dt;

        if (step > 0 && vtk_timeline_want(step, STEPS, VTK_EVERY)) {
            vtk_timeline_write(OUT_DIR, step, 0);
            if (n_vtk < VTK_STEPS_CAP &&
                (n_vtk == 0 || vtk_steps[n_vtk - 1] != step))
                vtk_steps[n_vtk++] = step;
        }

        if (step % SAMPLE_EVERY == 0 || step == STEPS) {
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
                fprintf(hist, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%d,%d,%d,%d,%d,%d\n",
                        step, proto_time, disp, load, R_top, R_bot,
                        top.contacts_fem, top.contacts_dem,
                        bottom.contacts_fem, bottom.contacts_dem,
                        n_proxy, n_free);
            if (step % (SAMPLE_EVERY * 5) == 0)
                printf("[BR2_Strip] step=%d disp=%.3e load=%.3e cf=%d cd=%d\n",
                       step, disp, load, cf_max, cd_max);
        }
    }
    if (hist) fclose(hist);

    if (!(peak_load > 1.0 && cf_max > 0)) pass_load = 0;
    vtk_pass = vtk_timeline_verify(OUT_DIR, vtk_steps, n_vtk, STEPS, 0);
    pass = pass_geom && pass_load && vtk_pass;

    rep = fopen(OUT_DIR "/report/BR2_Strip_Report.md", "w");
    if (rep) {
        fprintf(rep, "# BR2_Strip — ADR025 D3 Symbiotic Loading\n\n");
        fprintf(rep, "**Morphology:** far FEM (no sphere) + DEM strip + Proxy Layer + bonds  \n");
        fprintf(rep, "**BC:** OFF  |  **plates:** ±Rd analytic\n\n");
        fprintf(rep, "## Geometry / identity\n\n");
        fprintf(rep, "| Item | Value |\n|------|------:|\n");
        fprintf(rep, "| spheres | %d |\n", sphere_num);
        fprintf(rep, "| FAR_FEM spheres | %d |\n", counts[GEOM_ZONE_FAR_FEM]);
        fprintf(rep, "| DEM / IFACE zones | %d / %d |\n",
                counts[GEOM_ZONE_DEM], counts[GEOM_ZONE_INTERFACE]);
        fprintf(rep, "| proxy / free | %d / %d |\n", n_proxy, n_free);
        fprintf(rep, "| shell orphan WARN | %d |\n", n_orphan);
        fprintf(rep, "| bonds total | %d |\n", bond_num);
        fprintf(rep, "| FF / PF / PP_inact | %d / %d / %d |\n", n_ff, n_pf, n_pp_i);
        fprintf(rep, "| overlap | %d |\n\n", prep.overlap_pairs);

        fprintf(rep, "## Loading\n\n");
        fprintf(rep, "| Item | Value |\n|------|------:|\n");
        fprintf(rep, "| U_LOAD | %.3e |\n", U_LOAD);
        fprintf(rep, "| peak_load | %.6e @ step %d |\n", peak_load, peak_step);
        fprintf(rep, "| final_load / disp | %.6e / %.6e |\n", load, disp);
        fprintf(rep, "| max contacts FEM / DEM | %d / %d |\n\n", cf_max, cd_max);

        fprintf(rep, "## Gates\n\n");
        fprintf(rep, "| Gate | Result |\n|------|--------|\n");
        fprintf(rep, "| far-field no sphere + DEM>0 | %s |\n",
                pass_geom && counts[1] == 0 ? "PASS" : "FAIL");
        fprintf(rep, "| proxy & free & PF bonds | %s |\n",
                (n_proxy > 0 && n_free > 0 && n_pf > 0) ? "PASS" : "FAIL");
        fprintf(rep, "| overlap==0 | %s |\n", prep.overlap_pairs == 0 ? "PASS" : "FAIL");
        fprintf(rep, "| loading (peak + FEM contact) | %s |\n",
                pass_load ? "PASS" : "FAIL");
        fprintf(rep, "| VTK timeline (files) | %s |\n", vtk_pass ? "PASS" : "FAIL");
        fprintf(rep, "\n**BR2_Strip Stage 5–6 numeric+files: %s**  \n",
                pass ? "PASS" : "FAIL");
        fprintf(rep, "COMPLETE requires human ParaView review of `vtk/*` "
                "(docs/VERIF_VTK_Process_Requirement.md).\n");
        fclose(rep);
    }

    gates = fopen(OUT_DIR "/report/gates.csv", "w");
    if (gates) {
        fprintf(gates, "gate,result\n");
        fprintf(gates, "geometry_mask_no_far_sphere,%s\n",
                counts[1] == 0 ? "PASS" : "FAIL");
        fprintf(gates, "proxy_free_pf,%s\n",
                (n_proxy > 0 && n_free > 0 && n_pf > 0) ? "PASS" : "FAIL");
        fprintf(gates, "overlap_zero,%s\n", prep.overlap_pairs == 0 ? "PASS" : "FAIL");
        fprintf(gates, "loading_acceptance,%s\n", pass_load ? "PASS" : "FAIL");
        fprintf(gates, "vtk_timeline,%s\n", vtk_pass ? "PASS" : "FAIL");
        fprintf(gates, "stage56_strip,%s\n", pass ? "PASS" : "FAIL");
        fprintf(gates, "case_complete,%s\n",
                pass ? "ELIGIBLE_AFTER_HUMAN_VTK" : "NO");
        fclose(gates);
    }

    {
        FILE *t = fopen(OUT_DIR "/report/report.txt", "w");
        if (t) {
            fprintf(t, "BR2_Strip Stage56=%s geom=%s load=%s vtk=%s\n",
                    pass ? "PASS" : "FAIL",
                    pass_geom ? "PASS" : "FAIL",
                    pass_load ? "PASS" : "FAIL",
                    vtk_pass ? "PASS" : "FAIL");
            fprintf(t, "n=%d proxy=%d free=%d PF=%d peak=%.6e cf=%d\n",
                    sphere_num, n_proxy, n_free, n_pf, peak_load, cf_max);
            fclose(t);
        }
    }

    printf("[BR2_Strip] Stage56=%s | n=%d proxy=%d free=%d PF=%d "
           "peak=%.3e cf=%d vtk=%s → %s\n",
           pass ? "PASS" : "FAIL",
           sphere_num, n_proxy, n_free, n_pf, peak_load, cf_max,
           vtk_pass ? "PASS" : "FAIL", OUT_DIR);

    free(tet_phys);
    prototype_finalize();
    return pass ? 0 : 1;
}
