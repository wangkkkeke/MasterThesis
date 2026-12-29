/*
 * ADR027 — PP State / Break→Contact Capability
 *
 * Bond ACTIVE→BROKEN then Contact per PP_STATE_POLICY_*.
 * Decoupled from Neighbor/Builder. No BR2, coupling, gap_tol change.
 * Default policy NEVER remains product-safe no-op.
 *
 * OUT: Result/ADR027_PP_State_Break_Contact/
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "candidate_pair.h"
#include "interaction_build.h"
#include "interaction_pp_law.h"
#include "pp_neighbor_geom.h"
#include "pp_contact_table.h"
#include "pp_state_policy.h"

#define OUT "Result/ADR027_PP_State_Break_Contact"
#define R   0.5
#define SP  1.0
#define KN_BOND 1.0e3
#define KN_CONTACT 5.0e3
#define OVERLAP 0.2
#define FT_LOW 1.0  /* break easily under tension */

static void ensure_dir(void)
{
#ifdef _WIN32
    system("if not exist Result\\ADR027_PP_State_Break_Contact mkdir "
           "Result\\ADR027_PP_State_Break_Contact");
#else
    system("mkdir -p " OUT);
#endif
}

static void clear_f(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i)
        sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;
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

/*
 * Build bond (+ optional contact row). L0 at rest_dist, then move to force_dist.
 * contact_mode: 0=no contact row, 1=contact INACTIVE, 2=contact ACTIVE
 */
static int setup_pair(double rest_dist, double force_dist, int contact_mode)
{
    NeighborGeomConfig cfg;
    CandidateList cands;

    if (prototype_initialize(8, 8, 8, 64) != 0)
        return -1;
    if (pp_contact_table_init(64) != 0)
        return -1;
    if (candidate_list_init(&cands, 64) != 0)
        return -1;

    sphere_num = 2;
    sphere_x[0] = 0.0;
    sphere_y[0] = 0.0;
    sphere_z[0] = 0.0;
    sphere_x[1] = rest_dist;
    sphere_y[1] = 0.0;
    sphere_z[1] = 0.0;
    sphere_radius[0] = sphere_radius[1] = R;
    sphere_mass[0] = sphere_mass[1] = 1.0;
    sphere_motion_mode[0] = sphere_motion_mode[1] = MOTION_FREE;
    sphere_region[0] = sphere_region[1] = REGION_DEM;
    sphere_hostTet[0] = sphere_hostTet[1] = HOST_INVALID;

    proto_sphere_radius = R;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * R;
    proto_bond_rcut = 3.0 * SP;
    proto_pp_contact_kn = KN_CONTACT;
    proto_pp_contact_consume_table = 1;

    memset(&cfg, 0, sizeof(cfg));
    cfg.kind = NEIGHBOR_GEOM_LAMBDA;
    cfg.geom_lambda_max = 1.5;
    cfg.geom_rcut = proto_bond_rcut;
    cfg.R_ref = R;
    cfg.free_free_only = 1;

    if (neighbor_search_geom_pairs(&cands, &cfg) != 0 || cands.n < 1)
        return -1;

    if (interaction_build_bonds_with_policy(
            &cands, BUILD_BOND_FROM_CANDIDATE_ALL, 0.0, 0.0) != 0)
        return -1;

    if (contact_mode > 0) {
        if (interaction_build_contacts_from_candidates(
                &cands, BUILD_CONTACT_FROM_CANDIDATE_ALL, 0.0) != 0)
            return -1;
        pp_contact_finalize(KN_CONTACT);
        if (contact_mode == 1)
            pp_contact_active[0] = PP_CONTACT_INACTIVE;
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
    if (bond_create() != 0)
        return -1;
    {
        int b;
        for (b = 0; b < bond_num; ++b)
            bond_ft[b] = FT_LOW; /* after create: create zeros ft */
    }

    sphere_x[1] = force_dist;
    candidate_list_free(&cands);
    return 0;
}

static void teardown(void)
{
    pp_contact_table_free();
    prototype_finalize();
}

/* Stretch until break: compute force then check_break */
static int force_break_once(int step)
{
    clear_f();
    proto_pp_interaction_law = PP_LAW_BOND_LED;
    pp_apply_interaction_law();
    return bond_check_break(step);
}

int main(void)
{
    FILE *gates = NULL;
    FILE *ev = NULL;
    int overall = 1;
    int g_ok;
    double lim = 2.0 * R;
    double rest = lim;
    double stretch_dist = lim + 0.10; /* Fn = kn*0.10 = 100 >> FT_LOW */
    double overlap_dist = lim - OVERLAP;
    int n_broke;
    int n_contact_before, n_bond_before;
    char contact_before;

    ensure_dir();
    gates = fopen(OUT "/gates.csv", "w");
    ev = fopen(OUT "/state_events.csv", "w");
    if (!gates || !ev) {
        if (gates) fclose(gates);
        if (ev) fclose(ev);
        return 1;
    }
    fprintf(gates, "gate,result\n");
    fprintf(ev, "case,policy,n_broke,n_contact,contact_active,bond_active,fx0,note\n");

    /* S0 default NEVER */
    prototype_initialize(4, 4, 4, 8);
    g_ok = (proto_pp_state_contact_policy == PP_STATE_CONTACT_NEVER);
    gate_write(gates, "S0_default_policy_NEVER", g_ok);
    overall &= g_ok;
    prototype_finalize();

    /* S1 NEVER: contact INACTIVE stays INACTIVE after break */
    proto_pp_state_contact_policy = PP_STATE_CONTACT_NEVER;
    if (setup_pair(rest, stretch_dist, 1) != 0) {
        overall = 0;
        goto done;
    }
    contact_before = pp_contact_active[0];
    n_contact_before = pp_contact_num;
    n_bond_before = bond_num;
    n_broke = force_break_once(1);
    g_ok = (n_broke == 1 && bond_active[0] == BOND_BROKEN &&
            pp_contact_num == n_contact_before &&
            pp_contact_active[0] == contact_before &&
            contact_before == PP_CONTACT_INACTIVE &&
            bond_num == n_bond_before);
    gate_write(gates, "S1_NEVER_no_contact_mutation", g_ok);
    overall &= g_ok;
    fprintf(ev, "S1,%d,%d,%d,%d,%d,0,no_mutate\n",
            PP_STATE_CONTACT_NEVER, n_broke, pp_contact_num,
            (int)pp_contact_active[0], (int)bond_active[0]);
    teardown();

    /* S2 ENABLE: INACTIVE → ACTIVE on break */
    proto_pp_state_contact_policy = PP_STATE_CONTACT_ON_BREAK_ENABLE;
    if (setup_pair(rest, stretch_dist, 1) != 0) {
        overall = 0;
        goto done;
    }
    n_broke = force_break_once(1);
    g_ok = (n_broke == 1 && bond_active[0] == BOND_BROKEN &&
            pp_contact_num == 1 &&
            pp_contact_active[0] == PP_CONTACT_ACTIVE);
    gate_write(gates, "S2_ENABLE_inactive_to_active", g_ok);
    overall &= g_ok;
    fprintf(ev, "S2,%d,%d,%d,%d,%d,0,enable\n",
            PP_STATE_CONTACT_ON_BREAK_ENABLE, n_broke, pp_contact_num,
            (int)pp_contact_active[0], (int)bond_active[0]);
    teardown();

    /* S3 CREATE: no row → create ACTIVE */
    proto_pp_state_contact_policy = PP_STATE_CONTACT_ON_BREAK_CREATE;
    if (setup_pair(rest, stretch_dist, 0) != 0) {
        overall = 0;
        goto done;
    }
    g_ok = (pp_contact_num == 0);
    n_broke = force_break_once(1);
    g_ok = g_ok && (n_broke == 1 && bond_active[0] == BOND_BROKEN &&
                    pp_contact_num == 1 &&
                    pp_contact_active[0] == PP_CONTACT_ACTIVE &&
                    pp_contact_sphereA[0] == 0 && pp_contact_sphereB[0] == 1);
    gate_write(gates, "S3_CREATE_new_contact_row", g_ok);
    overall &= g_ok;
    fprintf(ev, "S3,%d,%d,%d,%d,%d,0,create\n",
            PP_STATE_CONTACT_ON_BREAK_CREATE, n_broke, pp_contact_num,
            (int)pp_contact_active[0], (int)bond_active[0]);
    teardown();

    /* S4 ENABLE without row: does NOT create */
    proto_pp_state_contact_policy = PP_STATE_CONTACT_ON_BREAK_ENABLE;
    if (setup_pair(rest, stretch_dist, 0) != 0) {
        overall = 0;
        goto done;
    }
    n_broke = force_break_once(1);
    g_ok = (n_broke == 1 && pp_contact_num == 0);
    gate_write(gates, "S4_ENABLE_without_row_no_create", g_ok);
    overall &= g_ok;
    teardown();

    /* S5 ALWAYS_OVERLAP: no table mutation */
    proto_pp_state_contact_policy = PP_STATE_CONTACT_ALWAYS_OVERLAP;
    if (setup_pair(rest, stretch_dist, 1) != 0) {
        overall = 0;
        goto done;
    }
    contact_before = pp_contact_active[0];
    n_broke = force_break_once(1);
    g_ok = (n_broke == 1 && pp_contact_active[0] == contact_before &&
            contact_before == PP_CONTACT_INACTIVE);
    gate_write(gates, "S5_ALWAYS_OVERLAP_no_table_mutate", g_ok);
    overall &= g_ok;
    teardown();

    /* S6 after ENABLE: move to overlap, CONTACT_PLUS_BOND → contact force only */
    proto_pp_state_contact_policy = PP_STATE_CONTACT_ON_BREAK_ENABLE;
    if (setup_pair(rest, stretch_dist, 1) != 0) {
        overall = 0;
        goto done;
    }
    n_broke = force_break_once(1);
    sphere_x[1] = overlap_dist; /* post-break geometry: overlap */
    clear_f();
    proto_pp_interaction_law = PP_LAW_CONTACT_PLUS_BOND;
    pp_apply_interaction_law();
    g_ok = (n_broke == 1 && bond_active[0] == BOND_BROKEN &&
            pp_contact_active[0] == PP_CONTACT_ACTIVE &&
            near_eq(sphere_fx[0], -KN_CONTACT * OVERLAP, 1.0e-5));
    gate_write(gates, "S6_break_then_contact_force", g_ok);
    overall &= g_ok;
    fprintf(ev, "S6,%d,%d,%d,%d,%d,%.8e,post_break_force\n",
            PP_STATE_CONTACT_ON_BREAK_ENABLE, n_broke, pp_contact_num,
            (int)pp_contact_active[0], (int)bond_active[0], sphere_fx[0]);
    teardown();

    /* S7 NEVER: after break + overlap + C+B → no contact force (INACTIVE) */
    proto_pp_state_contact_policy = PP_STATE_CONTACT_NEVER;
    if (setup_pair(rest, stretch_dist, 1) != 0) {
        overall = 0;
        goto done;
    }
    n_broke = force_break_once(1);
    sphere_x[1] = overlap_dist;
    clear_f();
    proto_pp_interaction_law = PP_LAW_CONTACT_PLUS_BOND;
    pp_apply_interaction_law();
    g_ok = (n_broke == 1 && fabs(sphere_fx[0]) < 1.0e-12 &&
            pp_contact_active[0] == PP_CONTACT_INACTIVE);
    gate_write(gates, "S7_NEVER_no_contact_after_break", g_ok);
    overall &= g_ok;
    teardown();

    /* S8 BROKEN absorbing + no Neighbor rebuild (bond_num stable) */
    proto_pp_state_contact_policy = PP_STATE_CONTACT_ON_BREAK_ENABLE;
    if (setup_pair(rest, stretch_dist, 1) != 0) {
        overall = 0;
        goto done;
    }
    n_bond_before = bond_num;
    n_broke = force_break_once(1);
    force_break_once(2); /* second call: already BROKEN, n_new=0 */
    g_ok = (n_broke == 1 && bond_active[0] == BOND_BROKEN &&
            bond_num == n_bond_before &&
            bond_check_break(3) == 0);
    gate_write(gates, "S8_BROKEN_absorbing_no_rebuild", g_ok);
    overall &= g_ok;
    teardown();

    /* restore product default */
    proto_pp_state_contact_policy = PP_STATE_CONTACT_NEVER;

done:
    fprintf(gates, "PP_State_Break_Contact_Capability_overall,%s\n",
            overall ? "PASS" : "FAIL");
    fclose(gates);
    fclose(ev);

    {
        FILE *rep = fopen(OUT "/report.txt", "w");
        if (rep) {
            fprintf(rep,
                    "ADR027 PP State / Break→Contact Capability\n"
                    "Neighbor/Builder NOT re-run on break\n"
                    "default policy NEVER = product-safe no-op\n"
                    "overall=%s\n"
                    "NOT: coupling, BR2, packing\n",
                    overall ? "PASS" : "FAIL");
            fclose(rep);
        }
    }

    printf("[State] Break→Contact Capability overall=%s\n",
           overall ? "PASS" : "FAIL");
    return overall ? 0 : 2;
}
