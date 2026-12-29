/*
 * BR2_G0 vs BR2_F elastic window A/B (ADR024 review).
 * Geometry: G0 ADR024 path (no BC). Motion: matched to BR2_F elastic params.
 * Output: Result/BR2_G0_AB/  — does NOT overwrite BR2_F or BR2_G0 setup.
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
#include "proto_types.h"

#define OUT_DIR   "Result/BR2_G0_AB"
#define MSH_PATH  "gmsh/brazilian/disk_br15.msh"
#define RD_META   0.050
#define SPACING   0.005
#define R_SPHERE  (0.5 * SPACING)

/* Need plate travel > (Rd - mesh_ymax)~1.6e-3 before FEM contact (no BC).
 * Proven in BR2_G0 Loading Acceptance. BR2_F engages earlier via BC. */
#define U_MAX       2.5e-3
#define T_RAMP      5.0e-4
#define DT          1.0e-8
#define MAX_STEPS   80000
#define SAMPLE_EVERY 2000
#define DAMP_DEM    0.995

static const int FEM_SPECIMEN_IDS[2] = {1, 3};
static PlateContact *g_top, *g_bot;

static void ensure_dirs(void)
{
    system("if not exist Result mkdir Result");
    system("if not exist Result\\BR2_G0_AB mkdir Result\\BR2_G0_AB");
    system("if not exist Result\\BR2_G0_AB\\curve mkdir Result\\BR2_G0_AB\\curve");
    system("if not exist Result\\BR2_G0_AB\\report mkdir Result\\BR2_G0_AB\\report");
    system("mkdir -p " OUT_DIR "/curve " OUT_DIR "/report");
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
        sphere_vx[i] *= a; sphere_vy[i] *= a; sphere_vz[i] *= a;
    }
}

static double ke_dem(void)
{
    int i; double ke = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        ke += 0.5 * sphere_mass[i] *
              (sphere_vx[i]*sphere_vx[i] + sphere_vy[i]*sphere_vy[i] +
               sphere_vz[i]*sphere_vz[i]);
    }
    return ke;
}

static double pe_bond(void)
{
    int b; double pe = 0.0;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        pe += 0.5 * bond_fn[b] * bond_fn[b] /
              (bond_kn[b] > 1.0e-30 ? bond_kn[b] : 1.0);
    }
    return pe;
}

static void pf_stats(double *pf_f, int *pf_a)
{
    int b; double f = 0.0; int n = 0;
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        int ma = sphere_motion_mode[a], mb = sphere_motion_mode[c];
        int is_pf = (ma == MOTION_PROXY && mb == MOTION_FREE) ||
                    (ma == MOTION_FREE && mb == MOTION_PROXY);
        if (!is_pf) continue;
        if (bond_active[b] == BOND_ACTIVE) {
            n++;
            f += fabs(bond_fn[b]);
        }
    }
    *pf_f = f; *pf_a = n;
}

static void set_kn(double kn)
{
    int b;
    for (b = 0; b < bond_num; ++b) bond_kn[b] = kn;
}

int main(void)
{
    int *tet_phys = NULL;
    GeometryExtractConfig gcfg;
    ProtoGeometryContext gctx;
    PlateFacePair plates;
    ParticlePackReport prep;
    const double rho = 2000.0, mass = rho * SPACING * SPACING * SPACING;
    const double E = 60.0e9, nu = 0.20;
    ProtoBody bodies[PROTO_MAX_BODY];
    int n_body = 0, step, i, n_proxy = 0, n_free = 0;
    PlateContact top, bottom;
    CouplingWallOps wall;
    FILE *hist;
    double peak_load = 0.0, load_onset_disp = -1.0;
    int peak_step = 0, onset_step = -1;

    ensure_dirs();
    printf("[G0-AB] Elastic A/B window (G0 geom vs frozen BR2_F history)\n");
    printf("[G0-AB] U_MAX=%.3e MAX_STEPS=%d OUT=%s\n", U_MAX, MAX_STEPS, OUT_DIR);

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
        sphere_generate_disk_sc_ymid(gctx.center[0], gctx.center[1],
                                     gctx.Rd > 0.0 ? gctx.Rd : RD_META,
                                     R_SPHERE, mass, SPACING) != 0 ||
        sphere_clip_to_geometry(&gctx) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    particle_pack_verify(&prep, 1.0e-12);
    if (prep.overlap_pairs != 0) {
        fprintf(stderr, "[G0-AB] overlap FAIL\n");
        free(tet_phys); prototype_finalize(); return 2;
    }
    geometry_plate_faces(&gctx, &plates);

    if (sphere_find_host_tet() != 0) { free(tet_phys); prototype_finalize(); return 1; }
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
    set_kn(E * SPACING);
    /* No break in elastic A/B */
    for (i = 0; i < bond_num; ++i) bond_ft[i] = 1.0e12;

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

    fem_set_material(E, nu, rho);
    fem_set_damping(200.0);
    if (fem_setup_from_current_mesh() != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }

    proto_dt = DT;
    proto_time = 0.0;
    coupling_set_time_mode(COUPLING_TIME_SYNC);
    memset(&wall, 0, sizeof(wall));
    wall.advance = plates_advance;
    wall.apply_fem = plates_apply_fem;
    wall.apply_dem = plates_apply_dem;

    hist = fopen(OUT_DIR "/curve/history_elastic.csv", "w");
    if (hist)
        fprintf(hist,
            "step,time,load,disp,reaction_top,reaction_bottom,"
            "KE,SE,TotalEnergy,PF_force,PF_active,"
            "contacts_fem,contacts_dem\n");

    for (step = 0; step <= MAX_STEPS; ++step) {
        double load, disp, pf_f, ke, pe, et;
        int pf_a;
        coupling_step(&wall, dem_damp, DAMP_DEM);
        proto_time += proto_dt;

        if (step % SAMPLE_EVERY != 0 && step != MAX_STEPS) continue;

        load = plate_contact_load_avg(&top, &bottom);
        disp = fabs(top.cur_offset);
        pf_stats(&pf_f, &pf_a);
        ke = ke_dem();
        pe = pe_bond();
        et = ke + pe;
        if (load > peak_load) { peak_load = load; peak_step = step; }
        if (load_onset_disp < 0.0 && load > 1.0) {
            load_onset_disp = disp;
            onset_step = step;
        }
        if (hist)
            fprintf(hist, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%d,%d,%d\n",
                    step, proto_time, load, disp,
                    plate_contact_reaction_total(&top),
                    plate_contact_reaction_total(&bottom),
                    ke, pe, et, pf_f, pf_a,
                    top.contacts_fem + bottom.contacts_fem,
                    top.contacts_dem + bottom.contacts_dem);
        if (step % (SAMPLE_EVERY * 10) == 0)
            printf("[G0-AB] step=%d disp=%.3e load=%.3e PF_a=%d\n",
                   step, disp, load, pf_a);
    }
    if (hist) fclose(hist);

    {
        FILE *m = fopen(OUT_DIR "/report/g0_elastic_meta.csv", "w");
        if (m) {
            fprintf(m, "metric,value\n");
            fprintf(m, "case,BR2_G0\n");
            fprintf(m, "n_spheres,%d\n", sphere_num);
            fprintf(m, "n_proxy,%d\n", n_proxy);
            fprintf(m, "n_free,%d\n", n_free);
            fprintf(m, "bond_num,%d\n", bond_num);
            fprintf(m, "overlap_pairs,%d\n", prep.overlap_pairs);
            fprintf(m, "peak_load,%.8e\n", peak_load);
            fprintf(m, "peak_step,%d\n", peak_step);
            fprintf(m, "load_onset_disp,%.8e\n", load_onset_disp);
            fprintf(m, "onset_step,%d\n", onset_step);
            fprintf(m, "U_MAX,%.8e\n", U_MAX);
            fprintf(m, "MAX_STEPS,%d\n", MAX_STEPS);
            fprintf(m, "BC,0\n");
            fclose(m);
        }
    }

    printf("[G0-AB] done peak_load=%.3e onset_disp=%.3e spheres=%d\n",
           peak_load, load_onset_disp, sphere_num);
    free(tet_phys);
    prototype_finalize();
    return 0;
}
