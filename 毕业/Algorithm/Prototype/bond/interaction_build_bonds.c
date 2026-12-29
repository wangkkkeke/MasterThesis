#include <math.h>
#include <stdio.h>

#include "proto_api.h"
#include "interaction_build.h"

/*
 * Phase-2 legacy-default builder only (Adapter).
 * Long-term ADR027: Candidate → Bond | Contact | Contact+Bond — NOT here.
 *
 * For CAND_SRC_INTERFACE: rewrite bond ends as A=proxy, B=free to match
 * pre-Phase2 bond_search_interface table convention (force is symmetric;
 * diagnostics / historical layout preserved).
 */

static int bond_cand_accepts(const CandidatePair *p, InteractionBuildPolicy policy,
                             double gap_bond_build, double lambda_bond_max)
{
    double lam, Ri, Rj;

    Ri = sphere_radius[p->id_a];
    Rj = sphere_radius[p->id_b];
    lam = (Ri + Rj > 0.0) ? p->dist / (Ri + Rj) : 0.0;

    switch (policy) {
    case BUILD_POLICY_LEGACY_BOND_1TO1:
    case BUILD_BOND_FROM_CANDIDATE_ALL:
        return 1;
    case BUILD_BOND_TOUCH_ONLY:
        return p->gap <= gap_bond_build + 1.0e-15;
    case BUILD_BOND_LAMBDA_LE:
        return lam <= lambda_bond_max + 1.0e-15;
    default:
        fprintf(stderr, "[BondBuilder] unknown policy %d\n", (int)policy);
        return 0;
    }
}

static int write_bond_rows_from_candidates(const CandidateList *cands,
                                           InteractionBuildPolicy policy,
                                           double gap_bond_build,
                                           double lambda_bond_max)
{
    int i;
    int a, c;

    bond_num = 0;
    for (i = 0; i < cands->n; ++i) {
        if (!bond_cand_accepts(&cands->pairs[i], policy,
                               gap_bond_build, lambda_bond_max))
            continue;
        if (bond_num >= proto_cap_bond) {
            fprintf(stderr, "[Builder] bond overflow cap=%d\n", proto_cap_bond);
            return -1;
        }

        a = cands->pairs[i].id_a;
        c = cands->pairs[i].id_b;
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) {
            fprintf(stderr, "[Builder] invalid sphere ids at cand %d\n", i);
            return -1;
        }
        if (a >= c) {
            fprintf(stderr, "[Builder] candidate not canonical id_a < id_b "
                    "at %d (%d,%d)\n", i, a, c);
            return -1;
        }

        if (cands->pairs[i].flags & CAND_SRC_INTERFACE) {
            int ma = sphere_motion_mode[a];
            int mc = sphere_motion_mode[c];
            if (ma == MOTION_FREE && mc == MOTION_PROXY) {
                int t = a;
                a = c;
                c = t;
            } else if (!(ma == MOTION_PROXY && mc == MOTION_FREE)) {
                fprintf(stderr, "[Builder] INTERFACE cand not PROXY–FREE "
                        "(%d,%d)\n", a, c);
                return -1;
            }
        }

        bond_sphereA[bond_num] = a;
        bond_sphereB[bond_num] = c;
        bond_kn[bond_num] = 1.0e3;
        bond_ks[bond_num] = 0.0;
        bond_active[bond_num] = BOND_ACTIVE;
        bond_num++;
    }
    return 0;
}

int interaction_build_bonds_with_policy(const CandidateList *cands,
                                        InteractionBuildPolicy policy,
                                        double gap_bond_build,
                                        double lambda_bond_max)
{
    int rc;

    if (!cands) {
        fprintf(stderr, "[Builder] null candidates\n");
        return -1;
    }
    if (policy != BUILD_POLICY_LEGACY_BOND_1TO1 &&
        policy != BUILD_BOND_FROM_CANDIDATE_ALL &&
        policy != BUILD_BOND_TOUCH_ONLY &&
        policy != BUILD_BOND_LAMBDA_LE) {
        fprintf(stderr, "[Builder] unsupported policy %d\n", (int)policy);
        return -1;
    }

    rc = write_bond_rows_from_candidates(cands, policy,
                                         gap_bond_build, lambda_bond_max);
    if (rc != 0)
        return rc;

    printf("[Builder] bonds policy=%d n_cand=%d n_bond=%d\n",
           (int)policy, cands->n, bond_num);
    return 0;
}

int interaction_build_bonds_from_candidates(const CandidateList *cands,
                                            InteractionBuildPolicy policy)
{
    int rc;

    if (policy != BUILD_POLICY_LEGACY_BOND_1TO1) {
        fprintf(stderr, "[Builder] unsupported policy %d\n", (int)policy);
        return -1;
    }
    if (!cands) {
        fprintf(stderr, "[Builder] null candidates\n");
        return -1;
    }
    if (cands->n > proto_cap_bond) {
        fprintf(stderr, "[Builder] n_cand=%d > bond cap=%d\n",
                cands->n, proto_cap_bond);
        return -1;
    }

    rc = interaction_build_bonds_with_policy(cands, BUILD_POLICY_LEGACY_BOND_1TO1,
                                           0.0, 0.0);
    if (rc == 0) {
        printf("[Builder] legacy 1:1 bonds from candidates: n_cand=%d n_bond=%d\n",
               cands->n, bond_num);
    }
    return rc;
}
