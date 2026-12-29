#include <math.h>
#include <stdio.h>

#include "proto_api.h"
#include "candidate_pair.h"
#include "interaction_build.h"

/*
 * Phase-3 S3 — Interface pair neighborhood (role filter is Neighbor *source*).
 * ADR027 Phase 2: search → Candidate (id_a < id_b) → legacy 1:1 Builder.
 * Does NOT compute force / mapping / DEM / FEM.
 * Does NOT create Bonds or set kn/ks/active.
 *
 * Keep only PROXY–FREE pairs within rcut. Reject FF and PP.
 * Pair stored with id_a < id_b; legacy A=proxy B=free is Builder-side only.
 */

int neighbor_search_interface_pairs(CandidateList *out)
{
    int i, j;
    int mi, mj;
    double dx, dy, dz, dist, rcut, gap;

    if (!out) return -1;
    candidate_list_clear(out);

    rcut = proto_bond_rcut;
    if (rcut <= 0.0) {
        rcut = 2.2 * proto_sphere_radius;
        if (rcut <= 0.0) {
            rcut = 0.25;
        }
        proto_bond_rcut = rcut;
    }

    for (i = 0; i < sphere_num; ++i) {
        mi = sphere_motion_mode[i];
        if (mi != MOTION_PROXY && mi != MOTION_FREE)
            continue;
        for (j = i + 1; j < sphere_num; ++j) {
            mj = sphere_motion_mode[j];
            if (mj != MOTION_PROXY && mj != MOTION_FREE)
                continue;
            if (!((mi == MOTION_PROXY && mj == MOTION_FREE) ||
                  (mi == MOTION_FREE && mj == MOTION_PROXY)))
                continue;

            dx = sphere_x[i] - sphere_x[j];
            dy = sphere_y[i] - sphere_y[j];
            dz = sphere_z[i] - sphere_z[j];
            dist = sqrt(dx * dx + dy * dy + dz * dz);
            if (dist > rcut + 1.0e-12)
                continue;

            gap = dist - (sphere_radius[i] + sphere_radius[j]);
            /* push normalizes to id_a < id_b */
            if (candidate_list_push(out, i, j, dist, gap,
                                    CAND_SRC_INTERFACE) != 0)
                return -1;
        }
    }
    return 0;
}

int bond_search_interface(void)
{
    CandidateList cands;
    int rc;

    if (candidate_list_init(&cands, proto_cap_bond) != 0) {
        fprintf(stderr, "[Neighbor] interface candidate_list_init failed\n");
        return -1;
    }

    rc = neighbor_search_interface_pairs(&cands);
    if (rc != 0) {
        candidate_list_free(&cands);
        return rc;
    }

    printf("[Neighbor] interface search n_cand=%d rcut=%.4f\n",
           cands.n, proto_bond_rcut);

    rc = interaction_build_bonds_from_candidates(
        &cands, BUILD_POLICY_LEGACY_BOND_1TO1);
    candidate_list_free(&cands);
    if (rc != 0) return rc;

    printf("[Bond] bond_search_interface: n_iface=%d rcut=%.4f\n",
           bond_num, proto_bond_rcut);
    return 0;
}
