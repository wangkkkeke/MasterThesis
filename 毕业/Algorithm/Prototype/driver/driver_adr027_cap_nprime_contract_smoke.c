/*
 * ADR027 CAP-N′ / Contact Builder / Bond Builder — contract smoke (no BR2).
 * Validates frozen contract matrix on synthetic geometries only.
 * OUT: Result/ADR027_CAP-Nprime_Contract_Smoke/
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

#define OUT "Result/ADR027_CAP-Nprime_Contract_Smoke"
#define R   0.0025
#define SP  0.005

typedef struct {
    const char *name;
    double center_dist;
} GeomCase;

typedef struct {
    const char *name;
    int contact_on;
    int bond_on;
    BuildPolicyContact policy_c;
    InteractionBuildPolicy policy_b;
    double gap_contact_build;
    double gap_bond_build;
    double lambda_bond_max;
} BuilderCombo;

static void ensure_dir(void)
{
#ifdef _WIN32
    system("if not exist Result\\ADR027_CAP-Nprime_Contract_Smoke mkdir "
           "Result\\ADR027_CAP-Nprime_Contract_Smoke");
#else
    system("mkdir -p " OUT);
#endif
}

static int setup_two_spheres(double center_dist)
{
    if (prototype_initialize(8, 8, 8, 64) != 0)
        return -1;
    sphere_num = 2;
    sphere_x[0] = 0.0; sphere_y[0] = 0.0; sphere_z[0] = 0.0;
    sphere_x[1] = center_dist; sphere_y[1] = 0.0; sphere_z[1] = 0.0;
    sphere_radius[0] = sphere_radius[1] = R;
    sphere_mass[0] = sphere_mass[1] = 1.0;
    sphere_motion_mode[0] = sphere_motion_mode[1] = MOTION_FREE;
    sphere_region[0] = sphere_region[1] = REGION_DEM;
    proto_sphere_radius = R;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * R;
    proto_bond_rcut = SP * 1.42;
    return 0;
}

static int run_neighbor_legacy(CandidateList *out, int *n_legacy)
{
    candidate_list_clear(out);
    if (neighbor_search_all_pairs(out) != 0)
        return -1;
    *n_legacy = out->n;
    return 0;
}

static int run_neighbor_geom(CandidateList *out, int *n_geom)
{
    NeighborGeomConfig cfg;
    memset(&cfg, 0, sizeof(cfg));
    cfg.kind = NEIGHBOR_GEOM_LAMBDA;
    cfg.geom_lambda_max = 1.005;
    cfg.geom_rcut = proto_bond_rcut;
    cfg.R_ref = R;
    cfg.free_free_only = 1;
    candidate_list_clear(out);
    if (neighbor_search_geom_pairs(out, &cfg) != 0)
        return -1;
    *n_geom = out->n;
    return 0;
}

static int run_builder_combo(const CandidateList *cands, const BuilderCombo *combo,
                             int *n_contact, int *n_bond)
{
    bond_num = 0;
    pp_contact_table_clear();

    if (combo->contact_on) {
        if (interaction_build_contacts_from_candidates(
                cands, combo->policy_c, combo->gap_contact_build) != 0)
            return -1;
    }
    if (combo->bond_on) {
        if (interaction_build_bonds_with_policy(
                cands, combo->policy_b,
                combo->gap_bond_build, combo->lambda_bond_max) != 0)
            return -1;
    }
    *n_contact = pp_contact_num;
    *n_bond = bond_num;
    return 0;
}

int main(void)
{
    static const GeomCase geoms[] = {
        {"TOUCH",       2.0 * R},
        {"SMALL_GAP",   2.0 * R * 1.003},
        {"LARGE_GAP",   2.0 * R * 1.020},
    };
    static const BuilderCombo combos[] = {
        {"Contact-only/GAP", 1, 0, BUILD_CONTACT_GAP_LE, BUILD_BOND_TOUCH_ONLY,
         5.0e-3 * R, 1.0e-6 * R, 1.005},
        {"Bond-only/TOUCH", 0, 1, BUILD_CONTACT_GAP_LE, BUILD_BOND_TOUCH_ONLY,
         0.0, 1.0e-6 * R, 1.005},
        {"Bond-only/LAMBDA", 0, 1, BUILD_CONTACT_GAP_LE, BUILD_BOND_LAMBDA_LE,
         0.0, 1.0e-6 * R, 1.005},
        {"Contact+Bond/LAMBDA+GAP", 1, 1, BUILD_CONTACT_GAP_LE,
         BUILD_BOND_LAMBDA_LE, 5.0e-3 * R, 1.0e-6 * R, 1.005},
    };
    FILE *fp;
    CandidateList cands;
    int ig, ic, pass = 1;
    int n_geom_cases = (int)(sizeof(geoms) / sizeof(geoms[0]));
    int n_combos = (int)(sizeof(combos) / sizeof(combos[0]));

    ensure_dir();
    if (pp_contact_table_init(256) != 0) {
        fprintf(stderr, "pp_contact_table_init failed\n");
        return 1;
    }
    if (candidate_list_init(&cands, 256) != 0) {
        pp_contact_table_free();
        return 1;
    }

    fp = fopen(OUT "/contract_matrix.csv", "w");
    if (!fp) {
        candidate_list_free(&cands);
        pp_contact_table_free();
        return 1;
    }
    fprintf(fp, "geom,center_dist,gap,lambda,n_cand_legacy,n_cand_geom,"
                "combo,n_contact,n_bond\n");

    for (ig = 0; ig < n_geom_cases; ++ig) {
        int n_legacy = 0, n_geom = 0;
        double gap, lam;

        prototype_finalize();
        if (setup_two_spheres(geoms[ig].center_dist) != 0) {
            pass = 0;
            continue;
        }
        gap = geoms[ig].center_dist - 2.0 * R;
        lam = geoms[ig].center_dist / (2.0 * R);

        if (run_neighbor_legacy(&cands, &n_legacy) != 0 ||
            run_neighbor_geom(&cands, &n_geom) != 0) {
            pass = 0;
            continue;
        }

        printf("[CAP-N'] geom=%s legacy=%d geom=%d gap=%.3e lam=%.6f\n",
               geoms[ig].name, n_legacy, n_geom, gap, lam);

        /* SMALL_GAP: contract expects geom>legacy */
        if (!strcmp(geoms[ig].name, "SMALL_GAP") && !(n_geom > n_legacy))
            pass = 0;

        for (ic = 0; ic < n_combos; ++ic) {
            int n_contact = 0, n_bond = 0;
            if (run_builder_combo(&cands, &combos[ic], &n_contact, &n_bond) != 0) {
                pass = 0;
                continue;
            }
            fprintf(fp, "%s,%.16e,%.16e,%.16e,%d,%d,%s,%d,%d\n",
                    geoms[ig].name, geoms[ig].center_dist, gap, lam,
                    n_legacy, n_geom, combos[ic].name, n_contact, n_bond);
            printf("  combo=%s n_contact=%d n_bond=%d\n",
                   combos[ic].name, n_contact, n_bond);
        }
    }

    fprintf(fp, "overall,%s\n", pass ? "PASS" : "FAIL");
    fclose(fp);

    fp = fopen(OUT "/gates.csv", "w");
    if (fp) {
        fprintf(fp, "gate,result\n");
        fprintf(fp, "cap_nprime_smoke,%s\n", pass ? "PASS" : "FAIL");
        fprintf(fp, "default_pp_state_never,%s\n",
                proto_pp_state_contact_policy == PP_STATE_CONTACT_NEVER ?
                "PASS" : "FAIL");
        fclose(fp);
    }

    candidate_list_free(&cands);
    pp_contact_table_free();
    prototype_finalize();

    printf("[CAP-N'] contract smoke overall=%s\n", pass ? "PASS" : "FAIL");
    return pass ? 0 : 2;
}
