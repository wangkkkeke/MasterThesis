/*
 * ADR027 — CAP-N′ Builder Capability Verification
 *
 * Topology only: Geometry → CAP-N′ → Candidate → Contact/Bond Builder.
 * NOT product capability. No Contact force, coupling, BR2, gap_tol change.
 *
 * OUT: Result/ADR027_CAP-Nprime_Builder_Capability/
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "candidate_pair.h"
#include "interaction_build.h"
#include "pp_neighbor_geom.h"
#include "pp_contact_table.h"
#include "pp_state_policy.h"

#define OUT "Result/ADR027_CAP-Nprime_Builder_Capability"
#define R   0.0025
#define SP  0.005

static void ensure_dir(void)
{
#ifdef _WIN32
    system("if not exist Result\\ADR027_CAP-Nprime_Builder_Capability mkdir "
           "Result\\ADR027_CAP-Nprime_Builder_Capability");
#else
    system("mkdir -p " OUT);
#endif
}

static int setup_two_spheres(double center_dist)
{
    if (prototype_initialize(8, 8, 8, 64) != 0)
        return -1;
    sphere_num = 2;
    sphere_x[0] = 0.0;
    sphere_y[0] = 0.0;
    sphere_z[0] = 0.0;
    sphere_x[1] = center_dist;
    sphere_y[1] = 0.0;
    sphere_z[1] = 0.0;
    sphere_radius[0] = sphere_radius[1] = R;
    sphere_mass[0] = sphere_mass[1] = 1.0;
    sphere_motion_mode[0] = sphere_motion_mode[1] = MOTION_FREE;
    sphere_region[0] = sphere_region[1] = REGION_DEM;
    sphere_hostTet[0] = sphere_hostTet[1] = HOST_INVALID;
    proto_sphere_radius = R;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * R; /* frozen legacy; must not change */
    proto_bond_rcut = SP * 1.42;
    return 0;
}

static int reset_geom(double center_dist)
{
    prototype_finalize();
    return setup_two_spheres(center_dist);
}

static int fill_legacy(CandidateList *out)
{
    candidate_list_clear(out);
    return neighbor_search_all_pairs(out);
}

static int fill_geom(CandidateList *out)
{
    NeighborGeomConfig cfg;
    memset(&cfg, 0, sizeof(cfg));
    cfg.kind = NEIGHBOR_GEOM_LAMBDA;
    cfg.geom_lambda_max = 1.005;
    cfg.geom_rcut = proto_bond_rcut;
    cfg.R_ref = R;
    cfg.free_free_only = 1;
    candidate_list_clear(out);
    return neighbor_search_geom_pairs(out, &cfg);
}

static void gate_write(FILE *fp, const char *name, int ok)
{
    fprintf(fp, "%s,%s\n", name, ok ? "PASS" : "FAIL");
    printf("[Gate] %s %s\n", name, ok ? "PASS" : "FAIL");
}

static int same_pair(int a0, int b0, int a1, int b1)
{
    int lo0 = a0 < b0 ? a0 : b0;
    int hi0 = a0 < b0 ? b0 : a0;
    int lo1 = a1 < b1 ? a1 : b1;
    int hi1 = a1 < b1 ? b1 : a1;
    return lo0 == lo1 && hi0 == hi1;
}

int main(void)
{
    CandidateList cands;
    FILE *gates = NULL;
    FILE *mat = NULL;
    int overall = 1;
    int g_ok;
    int n_legacy, n_geom;
    double d_touch = 2.0 * R;
    double d_small = 2.0 * R * 1.003;
    double d_large = 2.0 * R * 1.020;
    double gap_tol_frozen;

    ensure_dir();
    if (pp_contact_table_init(64) != 0 || candidate_list_init(&cands, 64) != 0)
        return 1;

    gates = fopen(OUT "/gates.csv", "w");
    mat = fopen(OUT "/capability_matrix.csv", "w");
    if (!gates || !mat) {
        if (gates) fclose(gates);
        if (mat) fclose(mat);
        candidate_list_free(&cands);
        pp_contact_table_free();
        return 1;
    }
    fprintf(gates, "gate,result\n");
    fprintf(mat, "case,n_cand_legacy,n_cand_geom,n_contact,n_bond,"
                 "contact_pair,bond_pair,note\n");

    /* ---- G1 TOUCH ---- */
    if (reset_geom(d_touch) != 0) {
        overall = 0;
        goto done;
    }
    gap_tol_frozen = proto_bond_gap_tol;
    fill_legacy(&cands);
    n_legacy = cands.n;
    fill_geom(&cands);
    n_geom = cands.n;
    g_ok = (n_legacy == 1 && n_geom == 1);
    gate_write(gates, "G1_TOUCH_cand_legacy1_geom1", g_ok);
    overall &= g_ok;
    fprintf(mat, "TOUCH,%d,%d,-,-,-,-,cand_only\n", n_legacy, n_geom);

    /* ---- G2 SMALL_GAP ---- */
    if (reset_geom(d_small) != 0) {
        overall = 0;
        goto done;
    }
    fill_legacy(&cands);
    n_legacy = cands.n;
    fill_geom(&cands);
    n_geom = cands.n;
    g_ok = (n_legacy == 0 && n_geom == 1);
    gate_write(gates, "G2_SMALL_GAP_legacy0_geom1", g_ok);
    overall &= g_ok;
    fprintf(mat, "SMALL_GAP,%d,%d,-,-,-,-,cand_only\n", n_legacy, n_geom);

    /* ---- G3 LARGE_GAP ---- */
    if (reset_geom(d_large) != 0) {
        overall = 0;
        goto done;
    }
    fill_legacy(&cands);
    n_legacy = cands.n;
    fill_geom(&cands);
    n_geom = cands.n;
    g_ok = (n_legacy == 0 && n_geom == 0);
    gate_write(gates, "G3_LARGE_GAP_legacy0_geom0", g_ok);
    overall &= g_ok;
    fprintf(mat, "LARGE_GAP,%d,%d,-,-,-,-,cand_only\n", n_legacy, n_geom);

    /* Rebuild SMALL_GAP Candidate for builder gates */
    if (reset_geom(d_small) != 0 || fill_geom(&cands) != 0) {
        overall = 0;
        goto done;
    }
    n_geom = cands.n;
    if (n_geom != 1) {
        gate_write(gates, "G4_Contact_only", 0);
        gate_write(gates, "G5_Bond_only", 0);
        gate_write(gates, "G6_Contact_plus_Bond", 0);
        gate_write(gates, "G7_pair_state_independent", 0);
        gate_write(gates, "G8_no_1to1_assumption", 0);
        overall = 0;
        goto done;
    }

    /* ---- G4 Contact-only ---- */
    bond_num = 0;
    pp_contact_table_clear();
    g_ok = (interaction_build_contacts_from_candidates(
                &cands, BUILD_CONTACT_FROM_CANDIDATE_ALL, 0.0) == 0 &&
            pp_contact_num == 1 && bond_num == 0);
    gate_write(gates, "G4_Contact_only_nC1_nB0", g_ok);
    overall &= g_ok;
    fprintf(mat, "SMALL_GAP_ContactOnly,%d,%d,%d,%d,(%d,%d),-,topology\n",
            0, n_geom, pp_contact_num, bond_num,
            pp_contact_num > 0 ? pp_contact_sphereA[0] : -1,
            pp_contact_num > 0 ? pp_contact_sphereB[0] : -1);

    /* ---- G5 Bond-only ---- */
    bond_num = 0;
    pp_contact_table_clear();
    g_ok = (interaction_build_bonds_with_policy(
                &cands, BUILD_BOND_LAMBDA_LE, 0.0, 1.005) == 0 &&
            pp_contact_num == 0 && bond_num == 1);
    gate_write(gates, "G5_Bond_only_nC0_nB1", g_ok);
    overall &= g_ok;
    fprintf(mat, "SMALL_GAP_BondOnly,%d,%d,%d,%d,-,(%d,%d),topology\n",
            0, n_geom, pp_contact_num, bond_num,
            bond_num > 0 ? bond_sphereA[0] : -1,
            bond_num > 0 ? bond_sphereB[0] : -1);

    /* ---- G6 Contact+Bond same Candidate ---- */
    bond_num = 0;
    pp_contact_table_clear();
    g_ok = (interaction_build_contacts_from_candidates(
                &cands, BUILD_CONTACT_FROM_CANDIDATE_ALL, 0.0) == 0 &&
            interaction_build_bonds_with_policy(
                &cands, BUILD_BOND_LAMBDA_LE, 0.0, 1.005) == 0 &&
            pp_contact_num == 1 && bond_num == 1 &&
            same_pair(pp_contact_sphereA[0], pp_contact_sphereB[0],
                      bond_sphereA[0], bond_sphereB[0]));
    gate_write(gates, "G6_Contact_plus_Bond_same_pair", g_ok);
    overall &= g_ok;
    fprintf(mat, "SMALL_GAP_CplusB,%d,%d,%d,%d,(%d,%d),(%d,%d),same_pair\n",
            0, n_geom, pp_contact_num, bond_num,
            pp_contact_sphereA[0], pp_contact_sphereB[0],
            bond_sphereA[0], bond_sphereB[0]);

    /* ---- G7 independent state ---- */
    {
        char bond_before, bond_after, contact_before, contact_after;
        if (pp_contact_num != 1 || bond_num != 1) {
            g_ok = 0;
        } else {
            pp_contact_finalize(1.0e3);
            bond_create();
            contact_before = pp_contact_active[0];
            bond_before = bond_active[0];
            /* mutate Contact only */
            pp_contact_active[0] = PP_CONTACT_INACTIVE;
            contact_after = pp_contact_active[0];
            bond_after = bond_active[0];
            g_ok = (contact_before == PP_CONTACT_ACTIVE &&
                    bond_before == BOND_ACTIVE &&
                    contact_after == PP_CONTACT_INACTIVE &&
                    bond_after == BOND_ACTIVE);
            /* mutate Bond only; Contact stays INACTIVE */
            bond_active[0] = BOND_BROKEN;
            g_ok = g_ok &&
                   (pp_contact_active[0] == PP_CONTACT_INACTIVE &&
                    bond_active[0] == BOND_BROKEN);
        }
        gate_write(gates, "G7_pair_state_independent", g_ok);
        overall &= g_ok;
    }

    /* ---- G8 no 1:1 assumption ---- */
    /* Path A: Contact-only → n_cand=1, n_bond=0 */
    bond_num = 0;
    pp_contact_table_clear();
    interaction_build_contacts_from_candidates(
        &cands, BUILD_CONTACT_FROM_CANDIDATE_ALL, 0.0);
    {
        int ok_a = (cands.n == 1 && pp_contact_num == 1 && bond_num == 0);
        /* Path B: Bond TOUCH on SMALL_GAP → n_cand=1, n_bond=0 */
        bond_num = 0;
        pp_contact_table_clear();
        interaction_build_bonds_with_policy(
            &cands, BUILD_BOND_TOUCH_ONLY, 1.0e-6 * R, 1.005);
        {
            int ok_b = (cands.n == 1 && bond_num == 0 && pp_contact_num == 0);
            g_ok = ok_a && ok_b;
            gate_write(gates, "G8_no_n_cand_eq_n_bond_assumption", g_ok);
            overall &= g_ok;
            fprintf(mat,
                    "G8_ContactOnly_path,%d,%d,%d,%d,(%d,%d),-,n_cand!=n_bond\n",
                    0, cands.n, ok_a ? 1 : 0, 0, 0, 1);
            fprintf(mat,
                    "G8_BondTouch_path,%d,%d,%d,%d,-,-,n_cand=1_n_bond=0\n",
                    0, cands.n, 0, ok_b ? 0 : -1);
        }
    }

    /* gap_tol must remain frozen */
    g_ok = (fabs(proto_bond_gap_tol - gap_tol_frozen) < 1.0e-30 &&
            fabs(proto_bond_gap_tol - 1.0e-6 * R) < 1.0e-30);
    gate_write(gates, "G0_gap_tol_unchanged", g_ok);
    overall &= g_ok;

    /* State policy default untouched */
    g_ok = (proto_pp_state_contact_policy == PP_STATE_CONTACT_NEVER);
    gate_write(gates, "G0_pp_state_default_NEVER", g_ok);
    overall &= g_ok;

done:
    fprintf(gates, "Topology_Builder_Capability_overall,%s\n",
            overall ? "PASS" : "FAIL");
    fclose(gates);
    fclose(mat);

    {
        FILE *rep = fopen(OUT "/report.txt", "w");
        if (rep) {
            fprintf(rep,
                    "ADR027 CAP-N' Builder Capability Verification\n"
                    "Evidence class: Topology Builder Capability "
                    "(NOT product; NOT force/coupling/BR2)\n"
                    "overall=%s\n"
                    "Key: SMALL_GAP legacy=0 geom=1 without changing gap_tol\n",
                    overall ? "PASS" : "FAIL");
            fclose(rep);
        }
    }

    candidate_list_free(&cands);
    pp_contact_table_free();
    prototype_finalize();

    printf("[CAP-N'] Topology Builder Capability overall=%s\n",
           overall ? "PASS" : "FAIL");
    return overall ? 0 : 2;
}
