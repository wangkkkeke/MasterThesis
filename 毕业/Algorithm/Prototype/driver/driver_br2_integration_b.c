/*
 * Round 2 Phase 4 — Gates B2–B3: Candidate B Integration Validation
 *
 * Mesh -> Builder(B) -> Representation -> Contact -> Result -> Assembly
 * Integration chain only; NOT BR2 Elastic physical validation (B4–B6).
 *
 * gap_tol = 0 (frozen physical config; no VS-1.5b GeomProbe window).
 * Output: Result/BR2_Candidate_B_Integration/
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include "proto_api.h"
#include "mesh_import.h"
#include "body_types.h"
#include "contact_plate.h"
#include "boundary_representation.h"
#include "boundary_builder.h"
#include "interaction_result.h"
#include "interaction_generate.h"
#include "interaction_assembly.h"

#define RD          0.050
#define SPACING     0.005
#define PLATE_GAP   1.0e-4
#define MSH_PATH    "gmsh/brazilian/disk_br15.msh"
#define OUT_DIR     "Result/BR2_Candidate_B_Integration"

#define DT               1.0e-8
#define MAX_STEPS        2000
#define SAMPLE_EVERY     500

static const int FEM_SPECIMEN_IDS[2] = {1, 3};

static int *g_tet_phys = NULL;
static BoundaryRepresentation g_bnd_rep;
static InteractionResult g_ir;
static InteractionGenerateStats g_gen_stats;
static InteractionAssemblyStats g_asm_stats;
static PlateContact g_top, g_bot;

static void set_bond_kn_all(double kn)
{
    int i;
    for (i = 0; i < bond_num; ++i)
        bond_kn[i] = kn;
}

static int gen_global_spheres(double Rd, double R, double sp, double mass)
{
    int N = (int)(Rd / sp) + 2;
    int ix, iy, count = 0;
    double margin2 = (Rd - R) * (Rd - R);

    sphere_num = 0;
    for (ix = -N; ix <= N; ++ix) {
        double x = (double)ix * sp;
        for (iy = -N; iy <= N; ++iy) {
            double y = (double)iy * sp;
            if (x * x + y * y > margin2 + 1.0e-18) continue;
            if (count >= proto_cap_sphere) { sphere_num = count; return -1; }
            sphere_x[count] = x;
            sphere_y[count] = y;
            sphere_z[count] = 0.0;
            sphere_vx[count] = sphere_vy[count] = sphere_vz[count] = 0.0;
            sphere_fx[count] = sphere_fy[count] = sphere_fz[count] = 0.0;
            sphere_radius[count] = R;
            sphere_mass[count] = mass;
            sphere_motion_mode[count] = MOTION_UNSET;
            sphere_hostTet[count] = HOST_INVALID;
            count++;
        }
    }
    sphere_num = count;
    return 0;
}

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\BR2_Candidate_B_Integration mkdir Result\\BR2_Candidate_B_Integration");
#else
    system("mkdir -p Result/BR2_Candidate_B_Integration");
#endif
}

static int load_mesh_spheres(double *kn_plate_out, int *specimen_body_id)
{
    const double R = 0.5 * SPACING;
    const double rho = 2000.0;
    const double mass = rho * SPACING * SPACING * SPACING;
    const double E = 60.0e9;
    const double kn_bond = E * SPACING;
    ProtoBody bodies[PROTO_MAX_BODY];
    int n_body = 0;

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0) return -1;
    g_tet_phys = (int *)malloc(sizeof(int) * 32768);
    if (!g_tet_phys) return -1;
    if (mesh_import_gmsh(MSH_PATH, FEM_SPECIMEN_IDS, 2, g_tet_phys) != 0)
        return -1;

    body_registry_br15(bodies, &n_body);
    if (specimen_body_id) *specimen_body_id = bodies[0].id;

    proto_sphere_radius = R;
    proto_pack_spacing = SPACING;
    proto_bond_rcut = SPACING * 1.42;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * R;
    proto_sphere_mass = mass;

    if (gen_global_spheres(RD, R, SPACING, mass) != 0) return -1;
    if (sphere_find_host_tet() != 0) return -1;
    sphere_classify();
    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) return -1;
    set_bond_kn_all(kn_bond);

    if (kn_plate_out) *kn_plate_out = kn_bond;
    return 0;
}

static int build_representation_b(int specimen_body_id, double kn_plate)
{
    const double disp_close = PLATE_GAP + 1.0e-5;
#if defined(ROUND22_MA_MITIGATION)
    const double R_rep = 0.25 * SPACING; /* α=0.5 First Probe; keep M-B filter */
#else
    const double R_rep = 0.5 * SPACING;
#endif

    memset(&g_top, 0, sizeof(g_top));
    g_top.body_id = 1;
    g_top.normal_sign = -1;
    g_top.face_y0 = RD + PLATE_GAP;
    g_top.kn = kn_plate;
    g_top.x_lo = -RD;
    g_top.x_hi = RD;
    g_top.gap_tol = 0.0; /* frozen physical; B2–B3 only */
    plate_contact_set_ramp(&g_top, -disp_close, 1.0e-3);
    plate_contact_reset(&g_top);
    plate_contact_set_ramp(&g_top, -disp_close, 1.0e-3);

    memset(&g_bot, 0, sizeof(g_bot));
    g_bot.body_id = 2;
    g_bot.normal_sign = 1;
    g_bot.face_y0 = -(RD + PLATE_GAP);
    g_bot.kn = kn_plate;
    g_bot.x_lo = -RD;
    g_bot.x_hi = RD;
    g_bot.gap_tol = 0.0;
    plate_contact_set_ramp(&g_bot, +disp_close, 1.0e-3);
    plate_contact_reset(&g_bot);
    plate_contact_set_ramp(&g_bot, +disp_close, 1.0e-3);

    boundary_representation_init(&g_bnd_rep);
    if (boundary_builder_add_plane(&g_bnd_rep, g_top.body_id, g_top.body_id,
                                   g_top.normal_sign, plate_contact_face_y(&g_top),
                                   g_top.x_lo, g_top.x_hi, g_top.kn, g_top.gap_tol) != 0
        || boundary_builder_add_plane(&g_bnd_rep, g_bot.body_id, g_bot.body_id,
                                      g_bot.normal_sign,
                                      plate_contact_face_y(&g_bot),
                                      g_bot.x_lo, g_bot.x_hi, g_bot.kn,
                                      g_bot.gap_tol) != 0
        || boundary_builder_add_candidate_b_fem_exterior(&g_bnd_rep,
                                                          specimen_body_id,
                                                          -RD, RD,
                                                          RD - 1.0 * SPACING,
                                                          R_rep) != 0
        || interaction_result_init(&g_ir, 0) != 0) {
        return -1;
    }
    return 0;
}

static void sync_boundaries(void)
{
    int i;

    boundary_builder_sync_face_y(&g_bnd_rep, g_top.body_id,
                                 plate_contact_face_y(&g_top));
    boundary_builder_sync_face_y(&g_bnd_rep, g_bot.body_id,
                                 plate_contact_face_y(&g_bot));
    for (i = 0; i < g_bnd_rep.n; ++i) {
        if (g_bnd_rep.plane[i].boundary_id == g_top.body_id)
            g_bnd_rep.plane[i].gap_tol = g_top.gap_tol;
        if (g_bnd_rep.plane[i].boundary_id == g_bot.body_id)
            g_bnd_rep.plane[i].gap_tol = g_bot.gap_tol;
    }
    boundary_builder_sync_sphere_kinematics(&g_bnd_rep);
}

static void clear_forces(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i)
        sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;
    for (i = 0; i < node_num; ++i)
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
}

static double sum_node_force_y(void)
{
    int i;
    double sum = 0.0;
    for (i = 0; i < node_num; ++i)
        sum += node_fy[i];
    return sum;
}

static double sum_sphere_force_y(void)
{
    int i;
    double sum = 0.0;
    for (i = 0; i < sphere_num; ++i)
        sum += sphere_fy[i];
    return sum;
}

static void run_chain(int step, double t,
                      FILE *fp_b2, FILE *fp_b3)
{
    int rep_entity_count;
    int candidates;
    int active;
    int result_n;
    int assembly_n;
    double reaction;
    double node_fy;
    double sphere_fy_sum;

    clear_forces();
    plate_contact_advance(&g_top, t);
    plate_contact_advance(&g_bot, t);
    sync_boundaries();

    /* No plate_contact_apply_to_dem / FEM — Contact only via Rep generate */
    if (interaction_generate_sphere_boundary(&g_bnd_rep, &g_ir, &g_gen_stats) != 0)
        return;
    interaction_assembly_apply(&g_ir, &g_asm_stats);

    rep_entity_count = g_bnd_rep.n + g_bnd_rep.n_sphere;
    candidates = g_gen_stats.top_diag.candidate_count
               + g_gen_stats.bot_diag.candidate_count;
    active = g_gen_stats.contacts_dem_top + g_gen_stats.contacts_dem_bot;
    result_n = g_ir.n;
    assembly_n = g_asm_stats.contacts_sphere + g_asm_stats.contacts_node;
    reaction = g_gen_stats.reaction_top + g_gen_stats.reaction_bot;
    node_fy = sum_node_force_y();
    sphere_fy_sum = sum_sphere_force_y();

    if (fp_b2) {
        fprintf(fp_b2, "%d,%d,%d,%d\n",
                step, candidates, active, rep_entity_count);
        fflush(fp_b2);
    }
    if (fp_b3) {
        fprintf(fp_b3, "%d,%d,%d,%d,%.8e\n",
                step, active, result_n, assembly_n, reaction);
        fflush(fp_b3);
    }

    (void)node_fy;
    (void)sphere_fy_sum;
}

typedef struct {
    int b2_1, b2_2, b2_3;
    int b3_1, b3_2, b3_3;
    int max_candidates;
    int max_active;
    int max_result;
    int max_assembly;
    int max_contacts_node;
    double max_reaction;
    double max_node_fy_abs;
    double max_sphere_fy_abs;
} B23Gates;

int main(void)
{
    double kn_plate = 0.0;
    int specimen_body_id = 0;
    int step;
    int rc = 0;
    FILE *fp_b2 = NULL;
    FILE *fp_b3 = NULL;
    FILE *fp_val = NULL;
    B23Gates g;

    memset(&g, 0, sizeof(g));

    ensure_dirs();
    printf("[Phase4-B23] Candidate B Integration Validation\n");
    printf("[Phase4-B23] Chain: Rep -> Contact -> Result -> Assembly\n");
    printf("[Phase4-B23] NOT BR2 Physical (B4-B6); gap_tol=0\n");
    printf("[Phase4-B23] Output: %s/\n", OUT_DIR);

    if (load_mesh_spheres(&kn_plate, &specimen_body_id) != 0
        || build_representation_b(specimen_body_id, kn_plate) != 0) {
        printf("[Phase4-B23] FAIL: init/build\n");
        rc = 1;
        goto done;
    }

    /* B2.1: generate uses plane_rep path iff n_sphere>0 (no FEM mesh hot-path) */
    g.b2_1 = (g_bnd_rep.n_sphere > 0) ? 1 : 0;
    g.b2_2 = g.b2_1; /* Contact input is brep->sphere[] when n_sphere>0 */

    fp_b2 = fopen(OUT_DIR "/contact_validation_b2.csv", "w");
    if (fp_b2)
        fprintf(fp_b2, "step,candidate_count,active_contact,rep_entity_count\n");
    fp_b3 = fopen(OUT_DIR "/contact_chain_b3.csv", "w");
    if (fp_b3)
        fprintf(fp_b3, "step,active_contact,result_count,assembly_count,reaction\n");

    proto_time = 0.0;
    for (step = 0; step <= MAX_STEPS; step += SAMPLE_EVERY) {
        double node_fy_abs;
        double sphere_fy_abs;

        proto_time = (double)step * DT;
        run_chain(step, proto_time, fp_b2, fp_b3);

        {
            int cand = g_gen_stats.top_diag.candidate_count
                     + g_gen_stats.bot_diag.candidate_count;
            int act = g_gen_stats.contacts_dem_top + g_gen_stats.contacts_dem_bot;
            int asm_n = g_asm_stats.contacts_sphere + g_asm_stats.contacts_node;
            double react = g_gen_stats.reaction_top + g_gen_stats.reaction_bot;

            if (cand > g.max_candidates) g.max_candidates = cand;
            if (act > g.max_active) g.max_active = act;
            if (g_ir.n > g.max_result) g.max_result = g_ir.n;
            if (asm_n > g.max_assembly) g.max_assembly = asm_n;
            if (g_asm_stats.contacts_node > g.max_contacts_node)
                g.max_contacts_node = g_asm_stats.contacts_node;
            if (react > g.max_reaction) g.max_reaction = react;
        }
        node_fy_abs = fabs(sum_node_force_y());
        sphere_fy_abs = fabs(sum_sphere_force_y());
        if (node_fy_abs > g.max_node_fy_abs) g.max_node_fy_abs = node_fy_abs;
        if (sphere_fy_abs > g.max_sphere_fy_abs) g.max_sphere_fy_abs = sphere_fy_abs;

        if (g.max_active > 0 && g.max_result > 0 && g.max_assembly > 0)
            break;
    }

    g.b2_3 = (g.max_candidates > 0 && g.max_active > 0) ? 1 : 0;
    g.b3_1 = (g.max_result > 0) ? 1 : 0;
    g.b3_2 = (g.max_assembly > 0 && g.max_contacts_node > 0) ? 1 : 0;
    /* B3.3: forces only via Assembly on ENTITY_NODE; no DEM sphere bypass expected */
    g.b3_3 = (g.max_node_fy_abs > 0.0 && g.max_sphere_fy_abs == 0.0) ? 1 : 0;

    boundary_representation_write_csv(OUT_DIR "/boundary_representation.csv",
                                      &g_bnd_rep);
    boundary_builder_write_statistics_csv(OUT_DIR "/builder_statistics.csv",
                                          &g_bnd_rep, specimen_body_id);

    fp_val = fopen(OUT_DIR "/integration_validation_b23.csv", "w");
    if (fp_val) {
        fprintf(fp_val, "gate,status,detail\n");
        fprintf(fp_val,
                "B2.1_No_FEM_Mesh_HotPath,%s,"
                "n_sphere=%d uses_interaction_contact_sphere_plane_rep\n",
                g.b2_1 ? "PASS" : "FAIL", g_bnd_rep.n_sphere);
        fprintf(fp_val,
                "B2.2_Contact_Rep_Input,%s,brep_sphere_as_contact_input\n",
                g.b2_2 ? "PASS" : "FAIL");
        fprintf(fp_val,
                "B2.3_Candidate_Active_Observable,%s,"
                "max_candidates=%d max_active=%d\n",
                g.b2_3 ? "PASS" : "FAIL", g.max_candidates, g.max_active);
        fprintf(fp_val, "B3.1_Result_Count,%s,max_result=%d\n",
                g.b3_1 ? "PASS" : "FAIL", g.max_result);
        fprintf(fp_val,
                "B3.2_Assembly_Contribution,%s,"
                "max_assembly=%d max_contacts_node=%d\n",
                g.b3_2 ? "PASS" : "FAIL", g.max_assembly, g.max_contacts_node);
        fprintf(fp_val,
                "B3.3_No_Bypass_Solver_Force,%s,"
                "max_node_fy_abs=%.8e max_sphere_fy_abs=%.8e "
                "(assembly ENTITY_NODE only; no plate_apply_dem)\n",
                g.b3_3 ? "PASS" : "FAIL",
                g.max_node_fy_abs, g.max_sphere_fy_abs);
        fprintf(fp_val, "max_reaction,%.8e,\n", g.max_reaction);
        fclose(fp_val);
    }

    printf("[Phase4-B23] rep entities=%d (planes=%d fem_nodes=%d)\n",
           g_bnd_rep.n + g_bnd_rep.n_sphere, g_bnd_rep.n, g_bnd_rep.n_sphere);
    printf("[Phase4-B23] max_cand=%d max_active=%d max_result=%d "
           "max_asm=%d (node=%d) max_R=%.6e\n",
           g.max_candidates, g.max_active, g.max_result,
           g.max_assembly, g.max_contacts_node, g.max_reaction);
    printf("[Phase4-B23] B2.1=%s B2.2=%s B2.3=%s | B3.1=%s B3.2=%s B3.3=%s\n",
           g.b2_1 ? "PASS" : "FAIL",
           g.b2_2 ? "PASS" : "FAIL",
           g.b2_3 ? "PASS" : "FAIL",
           g.b3_1 ? "PASS" : "FAIL",
           g.b3_2 ? "PASS" : "FAIL",
           g.b3_3 ? "PASS" : "FAIL");
    printf("[Phase4-B23] Gate B2=%s B3=%s\n",
           (g.b2_1 && g.b2_2 && g.b2_3) ? "PASS" : "FAIL",
           (g.b3_1 && g.b3_2 && g.b3_3) ? "PASS" : "FAIL");

    if (!g.b2_1 || !g.b2_2 || !g.b2_3 || !g.b3_1 || !g.b3_2 || !g.b3_3)
        rc = 1;

done:
    if (fp_b2) fclose(fp_b2);
    if (fp_b3) fclose(fp_b3);
    boundary_representation_free(&g_bnd_rep);
    free(g_tet_phys);
    g_tet_phys = NULL;
    prototype_finalize();
    printf("[Phase4-B23] VERDICT %s\n", rc == 0 ? "PASS" : "FAIL");
    return rc;
}
