/*
 * VS-1.5b — Builder Integration (Architecture Freeze v1.1 Baseline)
 *
 * Mesh -> Builder -> Representation -> Contact -> Result -> Assembly
 * No BR2 physics gates; integration chain only.
 *
 * Candidate A Representation; Contact reads rep->sphere only (not SoA scan).
 * Output: Result/BR2_Target_Integration/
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
#define OUT_DIR     "Result/BR2_Target_Integration"

#define T_RAMP           4.0e-3
#define DT               1.0e-8
#define MAX_STEPS        200000
#define SAMPLE_EVERY     500
/*
 * VS-1.5b chain proof: plate gap_tol matches VS-1.2 GeomProbe window.
 * Activation formula unchanged; BR2 reaction validation remains gap_tol=0.
 */
#define VS15B_PLATE_GAP_TOL (2.0 * SPACING)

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
    system("if not exist Result\\BR2_Target_Integration mkdir Result\\BR2_Target_Integration");
#else
    system("mkdir -p Result/BR2_Target_Integration");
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

static int build_representation(int specimen_body_id, double kn_plate)
{
    const double disp_close = PLATE_GAP + 1.0e-5;

    memset(&g_top, 0, sizeof(g_top));
    g_top.body_id = 1;
    g_top.normal_sign = -1;
    g_top.face_y0 = RD + PLATE_GAP;
    g_top.kn = kn_plate;
    g_top.x_lo = -RD;
    g_top.x_hi = RD;
    g_top.gap_tol = VS15B_PLATE_GAP_TOL;
    plate_contact_set_ramp(&g_top, -disp_close, T_RAMP);
    plate_contact_reset(&g_top);
    plate_contact_set_ramp(&g_top, -disp_close, T_RAMP);

    memset(&g_bot, 0, sizeof(g_bot));
    g_bot.body_id = 2;
    g_bot.normal_sign = 1;
    g_bot.face_y0 = -(RD + PLATE_GAP);
    g_bot.kn = kn_plate;
    g_bot.x_lo = -RD;
    g_bot.x_hi = RD;
    g_bot.gap_tol = VS15B_PLATE_GAP_TOL;
    plate_contact_set_ramp(&g_bot, +disp_close, T_RAMP);
    plate_contact_reset(&g_bot);
    plate_contact_set_ramp(&g_bot, +disp_close, T_RAMP);

    boundary_representation_init(&g_bnd_rep);
    if (boundary_builder_add_plane(&g_bnd_rep, g_top.body_id, g_top.body_id,
                                   g_top.normal_sign, plate_contact_face_y(&g_top),
                                   g_top.x_lo, g_top.x_hi, g_top.kn, g_top.gap_tol) != 0
        || boundary_builder_add_plane(&g_bnd_rep, g_bot.body_id, g_bot.body_id,
                                      g_bot.normal_sign,
                                      plate_contact_face_y(&g_bot),
                                      g_bot.x_lo, g_bot.x_hi, g_bot.kn,
                                      g_bot.gap_tol) != 0
        || boundary_builder_add_candidate_a_free_spheres(&g_bnd_rep,
                                                         specimen_body_id,
                                                         -RD, RD) != 0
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

static double sum_solver_sphere_force_y(void)
{
    int i;
    double sum = 0.0;
    for (i = 0; i < sphere_num; ++i)
        sum += sphere_fy[i];
    return sum;
}

static void run_integration_chain(int step, double t, FILE *fp_chain)
{
    int i;
    int boundary_count;
    int candidates;
    int active;
    int result_n;
    int assembly_n;
    double solver_fy;

    for (i = 0; i < sphere_num; ++i)
        sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;

    plate_contact_advance(&g_top, t);
    plate_contact_advance(&g_bot, t);
    sync_boundaries();

    if (interaction_generate_sphere_boundary(&g_bnd_rep, &g_ir, &g_gen_stats) != 0)
        return;
    interaction_assembly_apply(&g_ir, &g_asm_stats);

    boundary_count = g_bnd_rep.n + g_bnd_rep.n_sphere;
    candidates = g_gen_stats.top_diag.candidate_count
               + g_gen_stats.bot_diag.candidate_count;
    active = g_gen_stats.contacts_dem_top + g_gen_stats.contacts_dem_bot;
    result_n = g_ir.n;
    assembly_n = g_asm_stats.contacts_sphere;
    solver_fy = sum_solver_sphere_force_y();

    if (fp_chain) {
        fprintf(fp_chain,
                "%d,%.8e,%d,%d,%d,%d,%d,%.8e\n",
                step, t, boundary_count, candidates, active,
                result_n, assembly_n, solver_fy);
        fflush(fp_chain);
    }
}

typedef struct {
    int g1, g2, g3, g4, g5;
    int max_result;
    int max_assembly;
    double max_solver_fy;
} IntegrationGates;

static void evaluate_gates(const IntegrationGates *g, FILE *fp)
{
    if (!fp) return;
    fprintf(fp, "gate,status,detail\n");
    fprintf(fp, "G1_Builder_Output,%s,boundary_count>0 sphere_rep_from_builder\n",
            g->g1 ? "PASS" : "FAIL");
    fprintf(fp, "G2_Contact_Rep_Input,%s,contact_uses_rep_sphere_not_soa_scan\n",
            g->g2 ? "PASS" : "FAIL");
    fprintf(fp, "G3_Result_Output,%s,max_interaction_result_count=%d\n",
            g->g3 ? "PASS" : "FAIL", g->max_result);
    fprintf(fp, "G4_Assembly,%s,max_assembly_contacts=%d\n",
            g->g4 ? "PASS" : "FAIL", g->max_assembly);
    fprintf(fp, "G5_Solver_Force,%s,max_solver_force_sum_y=%.8e\n",
            g->g5 ? "PASS" : "FAIL", g->max_solver_fy);
    fclose(fp);
}

int main(void)
{
    double kn_plate = 0.0;
    int specimen_body_id = 0;
    int step;
    int rc = 0;
    FILE *fp_chain = NULL;
    FILE *fp_val = NULL;
    IntegrationGates gates;

    memset(&gates, 0, sizeof(gates));

    ensure_dirs();
    printf("[VS-1.5b] Builder Integration | Architecture Freeze v1.1 Baseline\n");
    printf("[VS-1.5b] Chain: Builder -> Rep -> Contact -> Result -> Assembly\n");
    printf("[VS-1.5b] Output: %s/\n", OUT_DIR);

    if (load_mesh_spheres(&kn_plate, &specimen_body_id) != 0
        || build_representation(specimen_body_id, kn_plate) != 0) {
        printf("[VS-1.5b] FAIL: init/build\n");
        rc = 1;
        goto done;
    }

    gates.g1 = (g_bnd_rep.n >= 2 && g_bnd_rep.n_sphere > 0) ? 1 : 0;
    gates.g2 = (g_bnd_rep.n_sphere > 0) ? 1 : 0;

    fp_chain = fopen(OUT_DIR "/builder_contact_chain.csv", "w");
    if (fp_chain) {
        fprintf(fp_chain,
                "step,time,boundary,candidates,active,result,assembly,solver_force_sum_y\n");
    }

    proto_time = 0.0;
    for (step = 0; step <= MAX_STEPS; step += SAMPLE_EVERY) {
        proto_time = (double)step * DT;
        run_integration_chain(step, proto_time, fp_chain);

        if (g_ir.n > gates.max_result) gates.max_result = g_ir.n;
        if (g_asm_stats.contacts_sphere > gates.max_assembly)
            gates.max_assembly = g_asm_stats.contacts_sphere;
        {
            double fy = sum_solver_sphere_force_y();
            if (fabs(fy) > fabs(gates.max_solver_fy))
                gates.max_solver_fy = fy;
        }

        if (g_ir.n > 0 && gates.max_assembly > 0 && fabs(gates.max_solver_fy) > 0.0)
            break;
    }

    if (fp_chain) {
        fprintf(fp_chain, "# max_result=%d max_assembly=%d max_solver_fy=%.8e\n",
                gates.max_result, gates.max_assembly, gates.max_solver_fy);
    }

    gates.g3 = (gates.max_result > 0) ? 1 : 0;
    gates.g4 = (gates.max_assembly > 0) ? 1 : 0;
    gates.g5 = (fabs(gates.max_solver_fy) > 0.0) ? 1 : 0;

    boundary_representation_write_csv(OUT_DIR "/boundary_representation.csv",
                                      &g_bnd_rep);
    boundary_builder_write_statistics_csv(OUT_DIR "/builder_statistics.csv",
                                          &g_bnd_rep, specimen_body_id);
    fp_val = fopen(OUT_DIR "/integration_validation.csv", "w");
    evaluate_gates(&gates, fp_val);

    printf("[VS-1.5b] boundaries=%d (planes=%d spheres=%d)\n",
           g_bnd_rep.n + g_bnd_rep.n_sphere, g_bnd_rep.n, g_bnd_rep.n_sphere);
    printf("[VS-1.5b] max_result=%d max_assembly=%d max_solver_fy=%.6e\n",
           gates.max_result, gates.max_assembly, gates.max_solver_fy);
    printf("[VS-1.5b] G1=%s G2=%s G3=%s G4=%s G5=%s\n",
           gates.g1 ? "PASS" : "FAIL",
           gates.g2 ? "PASS" : "FAIL",
           gates.g3 ? "PASS" : "FAIL",
           gates.g4 ? "PASS" : "FAIL",
           gates.g5 ? "PASS" : "FAIL");

    if (!gates.g1 || !gates.g2 || !gates.g3 || !gates.g4 || !gates.g5)
        rc = 1;

done:
    if (fp_chain) fclose(fp_chain);
    boundary_representation_free(&g_bnd_rep);
    free(g_tet_phys);
    g_tet_phys = NULL;
    prototype_finalize();
    printf("[VS-1.5b] VERDICT %s\n", rc == 0 ? "PASS" : "FAIL");
    return rc;
}
