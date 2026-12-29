#ifndef INTERACTION_PP_LAW_H
#define INTERACTION_PP_LAW_H

#include <stdio.h>

/*
 * ADR027 Phase 3 — apply Particle–Particle interaction by selected Law.
 * Topology (Candidate/Builder/Bond table) is separate (Phase 2).
 *
 * Default PP_LAW_BOND_LED: identical to pre-Phase-3 apply_bond_force.
 */

void pp_apply_interaction_law(void);

/* Soft normal contact: if dist < Ri+Rj, repulsive along n (FREE related pairs). */
void pp_contact_compute_force(void);

/* Table-driven contact: ACTIVE rows in pp_contact_* only (CAP-Bld-C consumption). */
void pp_contact_compute_force_from_table(void);

/* 0: no extra counting (default). 1: ledger/dump only; does not change forces. */
extern int proto_pp_diag_enable;

typedef struct {
    int n_overlap;
    int n_applied;
    int n_skip_bond;
    int n_skip_bond_ff;
    int n_skip_bond_pf;
    int n_skip_dist_eps;
    int n_ov_ff;
    int n_ov_fp;
    int n_app_ff;
    int n_app_fp;
    int n_close_cross;
    int n_vdt_gt_Rmin;
    int n_pf_extra;
    double max_rel_pf_extra;
    double max_ov;
    double max_rel;
    double max_f;
    double sum_f;
    double max_vclose_dt;
    double max_vrel_dt;
    double min_dist_over_lim;
} PpContactEvalStats;

void pp_contact_eval_stats_copy(PpContactEvalStats *out);
void pp_contact_set_pair_dump(FILE *fp);

#endif /* INTERACTION_PP_LAW_H */
