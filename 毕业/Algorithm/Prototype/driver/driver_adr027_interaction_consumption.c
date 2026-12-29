/*
 * ADR027 — Interaction Consumption Capability
 *
 * ContactTable / BondTable → Law consumption (Contact-only / Bond-only / C+B).
 * Opt-in: proto_pp_contact_consume_table=1. Default product path unchanged.
 * No coupling_step change, no BR2, no gap_tol change.
 *
 * OUT: Result/ADR027_Interaction_Consumption/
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

#define OUT "Result/ADR027_Interaction_Consumption"
#define R   0.5
#define SP  1.0
#define KN_BOND 1.0e3
#define KN_CONTACT 5.0e3
#define OVERLAP 0.2
#define STRETCH 0.05

static void ensure_dir(void)
{
#ifdef _WIN32
    system("if not exist Result\\ADR027_Interaction_Consumption mkdir "
           "Result\\ADR027_Interaction_Consumption");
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
 * Two FREE spheres on x-axis.
 * L0 set at rest_dist; then optionally move to force_dist for dynamics snapshot.
 */
static int setup_pair(double rest_dist, double force_dist)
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
    proto_pp_contact_consume_table = 1; /* capability path */

    memset(&cfg, 0, sizeof(cfg));
    cfg.kind = NEIGHBOR_GEOM_LAMBDA;
    cfg.geom_lambda_max = 1.5; /* wide enough for overlap & stretch snapshots */
    cfg.geom_rcut = proto_bond_rcut;
    cfg.R_ref = R;
    cfg.free_free_only = 1;

    if (neighbor_search_geom_pairs(&cands, &cfg) != 0)
        return -1;
    if (cands.n < 1)
        return -1;

    if (interaction_build_contacts_from_candidates(
            &cands, BUILD_CONTACT_FROM_CANDIDATE_ALL, 0.0) != 0)
        return -1;
    if (interaction_build_bonds_with_policy(
            &cands, BUILD_BOND_FROM_CANDIDATE_ALL, 0.0, 0.0) != 0)
        return -1;

    pp_contact_finalize(KN_CONTACT);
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

    /* move to force geometry after L0 freeze */
    sphere_x[1] = force_dist;

    candidate_list_free(&cands);
    return 0;
}

static void teardown(void)
{
    pp_contact_table_free();
    prototype_finalize();
}

int main(void)
{
    FILE *gates = NULL;
    FILE *lawfp = NULL;
    int overall = 1;
    int g_ok;
    double fx_c = 0, fx_b = 0, fx_both = 0;
    double expect_c, expect_b;
    double lim = 2.0 * R;
    double force_overlap_dist = lim - OVERLAP; /* 0.8 when R=0.5 */
    double rest_for_bond = lim;                /* L0 = 2R (touch) */
    double force_stretch_dist = lim + STRETCH;

    ensure_dir();
    gates = fopen(OUT "/gates.csv", "w");
    lawfp = fopen(OUT "/law_consumption.csv", "w");
    if (!gates || !lawfp) {
        if (gates) fclose(gates);
        if (lawfp) fclose(lawfp);
        return 1;
    }
    fprintf(gates, "gate,result\n");
    fprintf(lawfp, "law,fx0,n_contact,n_bond,contact_active,bond_active,note\n");

    /* G0: default consume flag is 0 before we touch setup */
    {
        int saved = proto_pp_contact_consume_table;
        /* re-read global default from a fresh process is hard; check compile-time
         * default by assigning then documenting — instead verify product flag
         * starts 0 in this translation unit after soa init before setup. */
        prototype_initialize(4, 4, 4, 8);
        g_ok = (proto_pp_contact_consume_table == 0);
        gate_write(gates, "G0_consume_table_default_OFF", g_ok);
        overall &= g_ok;
        prototype_finalize();
        (void)saved;
    }

    /* ---- Contact-only: overlap geometry, table ACTIVE ---- */
    if (setup_pair(force_overlap_dist, force_overlap_dist) != 0) {
        overall = 0;
        goto done;
    }
    expect_c = KN_CONTACT * OVERLAP; /* sphere0: +fx (repulsion pushes left sphere left? 
                                      * apply: i=0 j=1, nx = (x0-x1)/dist < 0, f>0
                                      * fx0 += f*nx < 0. Phase3 used fx0_contact negative. */
    /* Phase3 set_overlap 0.8: fx0 was -1000 with kn=5e3 overlap=0.2 → -kn*overlap */
    expect_c = -KN_CONTACT * OVERLAP;

    clear_f();
    proto_pp_interaction_law = PP_LAW_CONTACT_ONLY;
    pp_apply_interaction_law();
    fx_c = sphere_fx[0];
    g_ok = (pp_contact_num == 1 && bond_num == 1 &&
            near_eq(fx_c, expect_c, 1.0e-6));
    gate_write(gates, "C1_Contact_only_table_consume", g_ok);
    overall &= g_ok;
    fprintf(lawfp, "CONTACT_ONLY,%.8e,%d,%d,%d,%d,overlap\n",
            fx_c, pp_contact_num, bond_num,
            (int)pp_contact_active[0], (int)bond_active[0]);

    /* C2: Contact INACTIVE → force 0 under table consume */
    pp_contact_active[0] = PP_CONTACT_INACTIVE;
    clear_f();
    pp_apply_interaction_law();
    g_ok = (fabs(sphere_fx[0]) < 1.0e-12);
    gate_write(gates, "C2_Contact_INACTIVE_no_force", g_ok);
    overall &= g_ok;
    pp_contact_active[0] = PP_CONTACT_ACTIVE;

    /* C3: empty table → no force */
    {
        int save_n = pp_contact_num;
        pp_contact_num = 0;
        clear_f();
        pp_apply_interaction_law();
        g_ok = (fabs(sphere_fx[0]) < 1.0e-12);
        gate_write(gates, "C3_empty_ContactTable_no_force", g_ok);
        overall &= g_ok;
        pp_contact_num = save_n;
    }
    teardown();

    /* ---- Bond-only: stretch, no overlap ---- */
    if (setup_pair(rest_for_bond, force_stretch_dist) != 0) {
        overall = 0;
        goto done;
    }
    /* L0 = rest = 2R; current L = 2R+STRETCH; Fn = kn*(L-L0); force on A:
     * bond_compute: fx = -fn * nx; nx = (xa-xc)/L < 0 if A at 0 B at +L
     * stretch>0 tension → fn>0 → fx0 = -fn*nx > 0 (pull toward B)
     */
    expect_b = KN_BOND * STRETCH; /* |fx|; sign: nx negative, -fn*nx positive */

    clear_f();
    proto_pp_interaction_law = PP_LAW_BOND_LED;
    pp_apply_interaction_law();
    fx_b = sphere_fx[0];
    g_ok = (near_eq(fx_b, expect_b, 1.0e-6) && fabs(sphere_fx[0]) > 1.0e-12);
    gate_write(gates, "B1_Bond_only_table_consume", g_ok);
    overall &= g_ok;
    fprintf(lawfp, "BOND_LED,%.8e,%d,%d,%d,%d,stretch_no_overlap\n",
            fx_b, pp_contact_num, bond_num,
            (int)pp_contact_active[0], (int)bond_active[0]);

    /* B2: BROKEN bond → no bond force */
    bond_active[0] = BOND_BROKEN;
    clear_f();
    pp_apply_interaction_law();
    g_ok = (fabs(sphere_fx[0]) < 1.0e-12);
    gate_write(gates, "B2_Bond_BROKEN_no_force", g_ok);
    overall &= g_ok;
    bond_active[0] = BOND_ACTIVE;
    teardown();

    /* ---- Contact+Bond: overlap geometry with L0 at rest_touch, then overlap ---- */
    if (setup_pair(rest_for_bond, force_overlap_dist) != 0) {
        overall = 0;
        goto done;
    }
    /* L0=2R, L=0.8 → stretch = 0.8-1.0 = -0.2 (compression)
     * fn = kn*(-0.2); nx = (0-0.8)/0.8 = -1; fx0 = -fn*nx = -(-0.2*kn)*(-1) = -0.2*kn
     * contact: expect_c = -KN_CONTACT*OVERLAP
     * both additive
     */
    expect_b = -KN_BOND * OVERLAP; /* compression bond contribution on sphere0 */
    expect_c = -KN_CONTACT * OVERLAP;

    clear_f();
    proto_pp_interaction_law = PP_LAW_CONTACT_ONLY;
    pp_apply_interaction_law();
    fx_c = sphere_fx[0];

    clear_f();
    proto_pp_interaction_law = PP_LAW_BOND_LED;
    pp_apply_interaction_law();
    fx_b = sphere_fx[0];

    clear_f();
    proto_pp_interaction_law = PP_LAW_CONTACT_PLUS_BOND;
    pp_apply_interaction_law();
    fx_both = sphere_fx[0];

    g_ok = near_eq(fx_c, expect_c, 1.0e-5) &&
           near_eq(fx_b, expect_b, 1.0e-5) &&
           near_eq(fx_both, fx_c + fx_b, 1.0e-4);
    gate_write(gates, "CB1_Contact_plus_Bond_additive", g_ok);
    overall &= g_ok;
    fprintf(lawfp, "CONTACT_ONLY_at_overlap,%.8e,%d,%d,%d,%d,\n",
            fx_c, pp_contact_num, bond_num,
            (int)pp_contact_active[0], (int)bond_active[0]);
    fprintf(lawfp, "BOND_LED_at_overlap,%.8e,%d,%d,%d,%d,\n",
            fx_b, pp_contact_num, bond_num,
            (int)pp_contact_active[0], (int)bond_active[0]);
    fprintf(lawfp, "CONTACT_PLUS_BOND,%.8e,%d,%d,%d,%d,fx_c+fx_b\n",
            fx_both, pp_contact_num, bond_num,
            (int)pp_contact_active[0], (int)bond_active[0]);

    /* CB2: Bond BROKEN + Contact ACTIVE → only contact */
    bond_active[0] = BOND_BROKEN;
    clear_f();
    proto_pp_interaction_law = PP_LAW_CONTACT_PLUS_BOND;
    pp_apply_interaction_law();
    g_ok = near_eq(sphere_fx[0], expect_c, 1.0e-5);
    gate_write(gates, "CB2_broken_bond_contact_still", g_ok);
    overall &= g_ok;

    /* CB3: Contact INACTIVE + Bond ACTIVE → only bond */
    bond_active[0] = BOND_ACTIVE;
    pp_contact_active[0] = PP_CONTACT_INACTIVE;
    clear_f();
    pp_apply_interaction_law();
    g_ok = near_eq(sphere_fx[0], expect_b, 1.0e-5);
    gate_write(gates, "CB3_inactive_contact_bond_still", g_ok);
    overall &= g_ok;

    /* CB4: Law CONTACT_ONLY ignores Bond even if ACTIVE */
    pp_contact_active[0] = PP_CONTACT_ACTIVE;
    clear_f();
    proto_pp_interaction_law = PP_LAW_CONTACT_ONLY;
    pp_apply_interaction_law();
    g_ok = near_eq(sphere_fx[0], expect_c, 1.0e-5);
    gate_write(gates, "CB4_Contact_only_ignores_Bond", g_ok);
    overall &= g_ok;

    /* CB5: Law BOND_LED ignores Contact even if ACTIVE+overlap */
    clear_f();
    proto_pp_interaction_law = PP_LAW_BOND_LED;
    pp_apply_interaction_law();
    g_ok = near_eq(sphere_fx[0], expect_b, 1.0e-5);
    gate_write(gates, "CB5_Bond_led_ignores_Contact", g_ok);
    overall &= g_ok;

    teardown();

done:
    fprintf(gates, "Interaction_Consumption_Capability_overall,%s\n",
            overall ? "PASS" : "FAIL");
    fclose(gates);
    fclose(lawfp);

    {
        FILE *rep = fopen(OUT "/report.txt", "w");
        if (rep) {
            fprintf(rep,
                    "ADR027 Interaction Consumption Capability\n"
                    "Evidence: ContactTable/BondTable consumed by Law\n"
                    "proto_pp_contact_consume_table default=0 (product safe)\n"
                    "overall=%s\n"
                    "NOT: coupling hook, BR2, packing, State break-fill\n",
                    overall ? "PASS" : "FAIL");
            fclose(rep);
        }
    }

    printf("[IC] Interaction Consumption Capability overall=%s\n",
           overall ? "PASS" : "FAIL");
    return overall ? 0 : 2;
}
