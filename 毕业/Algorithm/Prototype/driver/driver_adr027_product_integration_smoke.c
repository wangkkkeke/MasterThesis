/*
 * ADR027 Product Integration Smoke
 *
 * Wire CAP-N′ → Contact/Bond Builder → Table → Law → State into a minimal
 * product coupling_step (SYNC) scene.
 *
 * Does NOT: change BR2 defaults, replace Proxy, enable PC Projection as default,
 * tune kn/ks/gap_tol for BR2, claim packing/巴西 physics PASS.
 *
 * Local opt-in only inside this driver for consume_table / Law / State.
 * OUT: Result/ADR027_Product_Integration_Smoke/
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "coupling_step.h"
#include "fem_setup.h"
#include "pc_projection_attach.h"
#include "candidate_pair.h"
#include "interaction_build.h"
#include "interaction_pp_law.h"
#include "pp_neighbor_geom.h"
#include "pp_contact_table.h"
#include "pp_state_policy.h"

#define OUT "Result/ADR027_Product_Integration_Smoke"
#define R   0.5
#define KN_BOND 1.0e3
#define KN_CONTACT 5.0e3
#define OVERLAP 0.2
#define FT_LOW 1.0
#define N_STEP 5

static void ensure_dir(void)
{
#ifdef _WIN32
    system("if not exist Result\\ADR027_Product_Integration_Smoke mkdir "
           "Result\\ADR027_Product_Integration_Smoke");
#else
    system("mkdir -p " OUT);
#endif
}

static void gate_write(FILE *fp, const char *name, int ok)
{
    fprintf(fp, "%s,%s\n", name, ok ? "PASS" : "FAIL");
    printf("[Gate] %s %s\n", name, ok ? "PASS" : "FAIL");
}

static int near_eq(double a, double b, double tol)
{
    return fabs(a - b) <= tol;
}

static void clear_sphere_f(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i)
        sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;
}

/* Minimal FEM tet + two FREE spheres on x (PP chain under coupling). */
static int setup_scene_base(void)
{
    int i;
    if (prototype_initialize(16, 8, 16, 64) != 0)
        return -1;
    if (pp_contact_table_init(64) != 0)
        return -1;

    node_num = 4;
    node_x[0] = 0.0; node_y[0] = 0.0; node_z[0] = 0.0;
    node_x[1] = 1.0; node_y[1] = 0.0; node_z[1] = 0.0;
    node_x[2] = 0.0; node_y[2] = 1.0; node_z[2] = 0.0;
    node_x[3] = 0.2; node_y[3] = 0.2; node_z[3] = 0.8;
    for (i = 0; i < 4; ++i) {
        node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
        node_mass[i] = 1.0;
    }
    tet_num = 1;
    tet_node1[0] = 0;
    tet_node2[0] = 1;
    tet_node3[0] = 2;
    tet_node4[0] = 3;
    tet_region[0] = 1;

    sphere_num = 2;
    sphere_x[0] = 0.0; sphere_y[0] = 0.0; sphere_z[0] = 0.0;
    sphere_x[1] = 2.0 * R; sphere_y[1] = 0.0; sphere_z[1] = 0.0;
    for (i = 0; i < 2; ++i) {
        sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
        sphere_ax[i] = sphere_ay[i] = sphere_az[i] = 0.0;
        sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;
        sphere_radius[i] = R;
        sphere_mass[i] = 1.0;
        sphere_motion_mode[i] = MOTION_FREE;
        sphere_region[i] = REGION_DEM;
        sphere_hostTet[i] = HOST_INVALID;
    }

    bond_num = 0;
    proto_sphere_radius = R;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * R;
    proto_bond_rcut = 3.0;
    proto_pp_contact_kn = KN_CONTACT;

    fem_set_material(1.0e7, 0.25, 1000.0);
    fem_set_damping(0.0);
    if (fem_setup_from_current_mesh() != 0)
        return -1;
    fem_clear_bc();
    fem_fix_node(0);
    fem_fix_node(1);
    fem_fix_node(2);

    proto_dt = 1.0e-5;
    proto_time = 0.0;
    coupling_set_time_mode(COUPLING_TIME_SYNC);
    /* Product Integration Smoke: keep Proxy path; do NOT enable PC Projection */
    proto_pc_projection_enable = 0;
    return 0;
}

static int build_pp_topology(int with_contact)
{
    NeighborGeomConfig cfg;
    CandidateList cands;
    memset(&cfg, 0, sizeof(cfg));
    cfg.kind = NEIGHBOR_GEOM_LAMBDA;
    cfg.geom_lambda_max = 1.5;
    cfg.geom_rcut = proto_bond_rcut;
    cfg.R_ref = R;
    cfg.free_free_only = 1;

    if (candidate_list_init(&cands, 64) != 0)
        return -1;
    if (neighbor_search_geom_pairs(&cands, &cfg) != 0 || cands.n < 1) {
        candidate_list_free(&cands);
        return -1;
    }
    if (interaction_build_bonds_with_policy(
            &cands, BUILD_BOND_FROM_CANDIDATE_ALL, 0.0, 0.0) != 0) {
        candidate_list_free(&cands);
        return -1;
    }
    if (with_contact) {
        if (interaction_build_contacts_from_candidates(
                &cands, BUILD_CONTACT_FROM_CANDIDATE_ALL, 0.0) != 0) {
            candidate_list_free(&cands);
            return -1;
        }
        pp_contact_finalize(KN_CONTACT);
    } else {
        pp_contact_table_clear();
    }
    {
        int b;
        for (b = 0; b < bond_num; ++b) {
            bond_kn[b] = KN_BOND;
            bond_ks[b] = 0.0;
            bond_ft[b] = 0.0;
        }
    }
    if (bond_create() != 0) {
        candidate_list_free(&cands);
        return -1;
    }
    candidate_list_free(&cands);
    return 0;
}

static void teardown(void)
{
    pp_contact_table_free();
    prototype_finalize();
}

/*
 * Capture PP force as applied inside one coupling_step by sampling after
 * apply_pp would run: re-run clear+law after a step is lossy. Instead:
 * call sphere_clear_force + proxy_update + pp_apply (same SYNC PP fragment)
 * THEN full coupling_step for dem/fem integration evidence.
 */
static void sync_pp_fragment(void)
{
    sphere_clear_force();
    proxy_update();
    pp_apply_interaction_law();
}

int main(void)
{
    FILE *gates = NULL;
    FILE *rep = NULL;
    int overall = 1;
    int g_ok;
    int n_cand = 0;
    double fx_c, fx_b, fx_both;
    double lim = 2.0 * R;
    double expect_c = -KN_CONTACT * OVERLAP;
    double x1_before, x1_after;
    int step;
    int n_broke;

    ensure_dir();
    gates = fopen(OUT "/gates.csv", "w");
    if (!gates)
        return 1;
    fprintf(gates, "gate,result\n");

    /* ---- P0: product defaults (before local opt-in) ---- */
    prototype_initialize(4, 4, 4, 8);
    g_ok = (proto_pp_contact_consume_table == 0 &&
            proto_pp_state_contact_policy == PP_STATE_CONTACT_NEVER &&
            proto_pp_interaction_law == PP_LAW_BOND_LED &&
            proto_pc_projection_enable == 0);
    gate_write(gates, "P0_product_defaults_safe", g_ok);
    overall &= g_ok;
    prototype_finalize();

    /* ---- P1: CAP-N′ → Builder topology under product-like scene ---- */
    if (setup_scene_base() != 0) {
        overall = 0;
        goto done;
    }
    {
        NeighborGeomConfig cfg;
        CandidateList cands;
        memset(&cfg, 0, sizeof(cfg));
        cfg.kind = NEIGHBOR_GEOM_LAMBDA;
        cfg.geom_lambda_max = 1.005;
        cfg.geom_rcut = proto_bond_rcut;
        cfg.R_ref = R;
        cfg.free_free_only = 1;
        candidate_list_init(&cands, 64);
        /* touch pair → geom cand */
        sphere_x[1] = lim;
        neighbor_search_geom_pairs(&cands, &cfg);
        n_cand = cands.n;
        candidate_list_free(&cands);
    }
    if (build_pp_topology(1) != 0) {
        overall = 0;
        goto done;
    }
    g_ok = (n_cand == 1 && pp_contact_num == 1 && bond_num == 1);
    gate_write(gates, "P1_CAPN_Builder_tables", g_ok);
    overall &= g_ok;

    /* Local opt-in ONLY for this smoke (not BR2 product) */
    proto_pp_contact_consume_table = 1;

    /* ---- P2: Contact-only force via coupling PP fragment ---- */
    sphere_x[1] = lim - OVERLAP;
    proto_pp_interaction_law = PP_LAW_CONTACT_ONLY;
    sync_pp_fragment();
    fx_c = sphere_fx[0];
    g_ok = near_eq(fx_c, expect_c, 1.0e-5);
    gate_write(gates, "P2_Contact_only_via_Law_in_coupling_fragment", g_ok);
    overall &= g_ok;

    /* Full coupling_step must run without crash; dem integrates */
    x1_before = sphere_x[1];
    for (step = 0; step < N_STEP; ++step) {
        coupling_step(NULL, NULL, 0.0);
        proto_time += proto_dt;
    }
    x1_after = sphere_x[1];
    /* repulsion: sphere1 should move +x relative to start of overlap push */
    g_ok = (x1_after > x1_before - 1.0e-18 || fabs(sphere_vx[1]) > 0.0 ||
            fabs(sphere_x[1] - x1_before) > 0.0);
    /* More precise: contact pushes 1 to +x, so x1 increases */
    g_ok = (sphere_x[1] >= x1_before);
    gate_write(gates, "P3_coupling_step_integrates_PP_contact", g_ok);
    overall &= g_ok;

    /* ---- P4: Bond-led stretch via fragment + coupling ---- */
    teardown();
    if (setup_scene_base() != 0 || build_pp_topology(1) != 0) {
        overall = 0;
        goto done;
    }
    proto_pp_contact_consume_table = 1;
    sphere_x[1] = lim + 0.05; /* L0 was lim at create */
    /* rebuild L0: need recreate with rest at lim then stretch */
    teardown();
    if (setup_scene_base() != 0) {
        overall = 0;
        goto done;
    }
    sphere_x[1] = lim;
    if (build_pp_topology(1) != 0) {
        overall = 0;
        goto done;
    }
    proto_pp_contact_consume_table = 1;
    sphere_x[1] = lim + 0.05;
    proto_pp_interaction_law = PP_LAW_BOND_LED;
    sync_pp_fragment();
    fx_b = sphere_fx[0];
    g_ok = near_eq(fx_b, KN_BOND * 0.05, 1.0e-5);
    gate_write(gates, "P4_Bond_led_via_Law", g_ok);
    overall &= g_ok;

    /* ---- P5: Contact+Bond additive ---- */
    sphere_x[1] = lim - OVERLAP; /* L0=lim → compression + overlap */
    clear_sphere_f();
    proto_pp_interaction_law = PP_LAW_CONTACT_ONLY;
    sync_pp_fragment();
    fx_c = sphere_fx[0];
    clear_sphere_f();
    proto_pp_interaction_law = PP_LAW_BOND_LED;
    sync_pp_fragment();
    fx_b = sphere_fx[0];
    clear_sphere_f();
    proto_pp_interaction_law = PP_LAW_CONTACT_PLUS_BOND;
    sync_pp_fragment();
    fx_both = sphere_fx[0];
    g_ok = near_eq(fx_both, fx_c + fx_b, 1.0e-4);
    gate_write(gates, "P5_Contact_plus_Bond_additive", g_ok);
    overall &= g_ok;

    /* coupling_step with C+B must complete */
    for (step = 0; step < N_STEP; ++step)
        coupling_step(NULL, NULL, 0.0);
    gate_write(gates, "P6_coupling_step_CplusB_runs", 1);

    /* ---- P7: State ENABLE after break, then contact force in coupling ---- */
    teardown();
    if (setup_scene_base() != 0) {
        overall = 0;
        goto done;
    }
    sphere_x[1] = lim;
    if (build_pp_topology(1) != 0) {
        overall = 0;
        goto done;
    }
    {
        int b;
        for (b = 0; b < bond_num; ++b)
            bond_ft[b] = FT_LOW;
    }
    pp_contact_active[0] = PP_CONTACT_INACTIVE;
    proto_pp_contact_consume_table = 1;
    proto_pp_state_contact_policy = PP_STATE_CONTACT_ON_BREAK_ENABLE;
    sphere_x[1] = lim + 0.10;
    proto_pp_interaction_law = PP_LAW_BOND_LED;
    sync_pp_fragment();
    n_broke = bond_check_break(1);
    g_ok = (n_broke == 1 && bond_active[0] == BOND_BROKEN &&
            pp_contact_active[0] == PP_CONTACT_ACTIVE);
    gate_write(gates, "P7_State_ENABLE_on_break", g_ok);
    overall &= g_ok;

    sphere_x[1] = lim - OVERLAP;
    clear_sphere_f();
    proto_pp_interaction_law = PP_LAW_CONTACT_PLUS_BOND;
    sync_pp_fragment();
    g_ok = near_eq(sphere_fx[0], expect_c, 1.0e-5);
    gate_write(gates, "P8_post_break_Contact_force", g_ok);
    overall &= g_ok;

    x1_before = sphere_x[1];
    for (step = 0; step < N_STEP; ++step)
        coupling_step(NULL, NULL, 0.0);
    g_ok = (sphere_x[1] >= x1_before);
    gate_write(gates, "P9_coupling_after_State", g_ok);
    overall &= g_ok;

    /* ---- P10: Proxy not replaced; PC still off ---- */
    g_ok = (proto_pc_projection_enable == 0);
    gate_write(gates, "P10_Proxy_path_kept_PC_off", g_ok);
    overall &= g_ok;

    /* restore smoke-local flags (source defaults unchanged) */
    proto_pp_contact_consume_table = 0;
    proto_pp_state_contact_policy = PP_STATE_CONTACT_NEVER;
    proto_pp_interaction_law = PP_LAW_BOND_LED;

    teardown();

done:
    fprintf(gates, "Product_Integration_Smoke_overall,%s\n",
            overall ? "PASS" : "FAIL");
    fclose(gates);

    rep = fopen(OUT "/report.txt", "w");
    if (rep) {
        fprintf(rep,
                "ADR027 Product Integration Smoke\n"
                "Chain: CAP-N'→Builder→Table→Law→State under coupling_step\n"
                "NOT BR2 default change; NOT Proxy replace; NOT param tune\n"
                "overall=%s\n"
                "Evidence class: Product Integration Smoke "
                "(≠ BR2 Physics PASS)\n",
                overall ? "PASS" : "FAIL");
        fclose(rep);
    }

    printf("[PI-Smoke] Product Integration Smoke overall=%s\n",
           overall ? "PASS" : "FAIL");
    return overall ? 0 : 2;
}
