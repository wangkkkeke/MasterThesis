#include <math.h>
#include <stdio.h>

#include "proto_api.h"
#include "candidate_pair.h"
#include "interaction_build.h"

/*
 * ADR027 Phase 2 adapter:
 *   Neighbor → CandidateList → InteractionBuilder (legacy 1:1 bonds)
 *
 * Compatible entry: bond_search_neighbor() preserves prior API & semantics.
 * Mechanical Bond-led behavior unchanged (force/break not touched here).
 *
 * Criteria (unchanged):
 *   CONTACT (default): surface_gap = dist-(Ri+Rj) <= proto_bond_gap_tol
 *   DISTANCE (legacy): dist <= proto_bond_rcut
 *   rcut under CONTACT remains search pre-filter only when > 0.
 */

static int neighbor_fill_contact(CandidateList *out);
static int neighbor_fill_distance(CandidateList *out);
static int bond_search_neighbor_run(void);

int bond_search_neighbor(void)
{
    if (bond_num > 0 && bond_sphereA != 0 && bond_sphereB != 0 &&
        bond_sphereA[0] >= 0 && bond_sphereB[0] >= 0) {
        printf("[Bond] bond_search_neighbor: keep existing %d bonds\n", bond_num);
        return 0;
    }
    return bond_search_neighbor_run();
}

/* CAP-N only: who is a neighbor candidate? */
int neighbor_search_all_pairs(CandidateList *out)
{
    if (!out) return -1;
    candidate_list_clear(out);
    if (proto_bond_policy == BOND_POLICY_DISTANCE)
        return neighbor_fill_distance(out);
    return neighbor_fill_contact(out);
}

static int bond_search_neighbor_run(void)
{
    CandidateList cands;
    int rc;

    if (candidate_list_init(&cands, proto_cap_bond) != 0) {
        fprintf(stderr, "[Neighbor] candidate_list_init failed\n");
        return -1;
    }

    rc = neighbor_search_all_pairs(&cands);
    if (rc != 0) {
        candidate_list_free(&cands);
        return rc;
    }

    printf("[Neighbor] search policy=%s n_cand=%d\n",
           (proto_bond_policy == BOND_POLICY_DISTANCE) ? "DISTANCE" : "CONTACT",
           cands.n);

    rc = interaction_build_bonds_from_candidates(
        &cands, BUILD_POLICY_LEGACY_BOND_1TO1);
    candidate_list_free(&cands);
    if (rc != 0) return rc;

    if (proto_bond_policy == BOND_POLICY_DISTANCE) {
        printf("[Bond] bond_search_neighbor[DISTANCE/legacy]: O(N^2) n_bond=%d "
               "rcut=%.4f\n",
               bond_num, proto_bond_rcut);
    } else {
        printf("[Bond] bond_search_neighbor[CONTACT/default]: O(N^2) n_bond=%d "
               "gap_tol=%.3e rcut_search=%.4f\n",
               bond_num, proto_bond_gap_tol, proto_bond_rcut);
    }
    return 0;
}

static int neighbor_fill_distance(CandidateList *out)
{
    int i, j;
    double dx, dy, dz, dist, rcut;

    rcut = proto_bond_rcut;
    if (rcut <= 0.0) {
        rcut = 2.2 * proto_sphere_radius;
        if (rcut <= 0.0) {
            rcut = 0.25;
        }
        proto_bond_rcut = rcut;
    }

    for (i = 0; i < sphere_num; ++i) {
        for (j = i + 1; j < sphere_num; ++j) {
            double gap;
            dx = sphere_x[i] - sphere_x[j];
            dy = sphere_y[i] - sphere_y[j];
            dz = sphere_z[i] - sphere_z[j];
            dist = sqrt(dx * dx + dy * dy + dz * dz);
            if (dist < rcut - 1.0e-12 || fabs(dist - rcut) <= 1.0e-12) {
                /* gap optional (not criterion); still recorded for diagnostics */
                gap = dist - (sphere_radius[i] + sphere_radius[j]);
                if (candidate_list_push(out, i, j, dist, gap,
                                        CAND_SRC_DISTANCE) != 0)
                    return -1;
            }
        }
    }
    return 0;
}

static int neighbor_fill_contact(CandidateList *out)
{
    int i, j;
    double dx, dy, dz, dist, gap;
    double gap_tol, rcut_search;

    gap_tol = proto_bond_gap_tol;
    rcut_search = proto_bond_rcut;

    for (i = 0; i < sphere_num; ++i) {
        for (j = i + 1; j < sphere_num; ++j) {
            dx = sphere_x[i] - sphere_x[j];
            dy = sphere_y[i] - sphere_y[j];
            dz = sphere_z[i] - sphere_z[j];
            dist = sqrt(dx * dx + dy * dy + dz * dz);

            if (rcut_search > 0.0 && dist > rcut_search)
                continue;

            gap = dist - (sphere_radius[i] + sphere_radius[j]);
            if (gap <= gap_tol) {
                if (candidate_list_push(out, i, j, dist, gap,
                                        CAND_SRC_CONTACT) != 0)
                    return -1;
            }
        }
    }
    return 0;
}
