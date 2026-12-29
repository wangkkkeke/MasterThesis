#ifndef INTERACTION_BUILD_H
#define INTERACTION_BUILD_H

#include "candidate_pair.h"

/*
 * ADR027 Phase 2 — Interaction Builder (topology only).
 *
 * Abstract (long-term): Candidate + BuildPolicy → Interaction
 *   (Bond | Contact | Contact+Bond | …)
 *
 * Phase-2 LEGACY DEFAULT ADAPTER ONLY (not permanent Builder definition):
 *   each Candidate → one bond SoA row (1:1); callers still use bond_create()
 *   for L0 / PROXY-PROXY activation finalize.
 *
 * Does NOT: bond force, contact force, FEM map, time step.
 */

typedef enum {
    /* Phase-2 default: 1 candidate → 1 bond draft row (legacy adapter) */
    BUILD_POLICY_LEGACY_BOND_1TO1 = 0,
    /* ADR027 CAP-Bld-B — subset from Candidate (CAP-N′ path) */
    BUILD_BOND_FROM_CANDIDATE_ALL = 10,
    BUILD_BOND_TOUCH_ONLY         = 11, /* gap <= gap_bond_build */
    BUILD_BOND_LAMBDA_LE          = 12  /* lambda <= lambda_bond_max */
} InteractionBuildPolicy;

typedef enum {
    BUILD_CONTACT_FROM_CANDIDATE_ALL = 0,
    BUILD_CONTACT_OVERLAP_ONLY       = 1, /* overlap > 0 at build time */
    BUILD_CONTACT_GAP_LE             = 2  /* gap <= gap_contact_build */
} BuildPolicyContact;

/*
 * Clear bond_num, write bond_sphereA/B + draft kn/ks/active from candidates.
 * Preserves legacy search defaults: kn=1e3, ks=0, active=BOND_ACTIVE draft.
 * Return 0 ok, -1 error.
 */
int interaction_build_bonds_from_candidates(const CandidateList *cands,
                                            InteractionBuildPolicy policy);

/*
 * CAP-Bld-B with explicit subset gates (CAP-N′ contract path).
 * gap_bond_build / lambda_bond_max ignored unless policy requires them.
 */
int interaction_build_bonds_with_policy(const CandidateList *cands,
                                        InteractionBuildPolicy policy,
                                        double gap_bond_build,
                                        double lambda_bond_max);

/*
 * CAP-Bld-C — write pp_contact_* from Candidate subset.
 * gap_contact_build used by BUILD_CONTACT_GAP_LE.
 */
int interaction_build_contacts_from_candidates(const CandidateList *cands,
                                               BuildPolicyContact policy,
                                               double gap_contact_build);

/* CAP-N: fill out with candidates only (no bond writes). */
int neighbor_search_all_pairs(CandidateList *out);
int neighbor_search_interface_pairs(CandidateList *out);

#endif /* INTERACTION_BUILD_H */
