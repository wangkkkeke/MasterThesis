#ifndef CANDIDATE_PAIR_H
#define CANDIDATE_PAIR_H

/*
 * ADR027 Phase 2 — Neighbor candidate only.
 * Means only: "these two particles satisfy neighborhood criteria."
 * Does NOT mean Bond/Contact already exists or will exist.
 * No kn/ks/ft/active/bond state (those belong to Builder / Bond / Law).
 */

/* flags: Neighbor search *source* only — not Contact/Bond kind */
#define CAND_SRC_NONE       0
#define CAND_SRC_CONTACT    1  /* CONTACT-policy neighborhood (legacy CAP-N) */
#define CAND_SRC_DISTANCE   2  /* DISTANCE-policy neighborhood */
#define CAND_SRC_INTERFACE  4  /* interface (PROXY–FREE) rcut neighborhood */
#define CAND_SRC_GEOM       8  /* CAP-N′ geometric neighbor (ADR027) */

#define CAND_GAP_UNSET      (-1.0e300)  /* gap optional; dist always valid */

typedef struct CandidatePair {
    int id_a;      /* ALWAYS id_a < id_b after push */
    int id_b;
    double dist;   /* always set */
    double gap;    /* optional geometric diagnostic; may be CAND_GAP_UNSET */
    int flags;     /* CAND_SRC_* only */
} CandidatePair;

typedef struct CandidateList {
    CandidatePair *pairs;
    int n;
    int cap;
} CandidateList;

int candidate_list_init(CandidateList *list, int capacity);
void candidate_list_clear(CandidateList *list);
void candidate_list_free(CandidateList *list);

/* Normalizes so stored id_a < id_b. return 0 ok, -1 overflow / invalid */
int candidate_list_push(CandidateList *list, int id_a, int id_b,
                        double dist, double gap, int flags);

#endif /* CANDIDATE_PAIR_H */
