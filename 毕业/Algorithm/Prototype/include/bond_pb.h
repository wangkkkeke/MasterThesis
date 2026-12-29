#ifndef BOND_PB_H
#define BOND_PB_H

/*
 * PARALLEL_MIN v0.1 — project calibration + force/break entry.
 * pb_kn/pb_ks: project-chosen stress/displacement stiffness (NOT claimed as
 * the unique Potyondy/PFC formula). Force: kn_eff=pb_kn*A, etc.
 */

/* Fill Rb,A,I,J,pb_kn,pb_ks,beta=1 for one bond from E, nu and sphere radii.
 * Requires bond_L0[b] already set. Returns 0/-1. */
int bond_pb_calibrate_bond(int b, double E, double nu);

/* Calibrate all bonds with current L0. */
int bond_pb_calibrate_all(double E, double nu);

void bond_compute_force_parallel(void);
int bond_check_break_parallel(int step);

const char *bond_pb_calibration_statement(void);

#endif /* BOND_PB_H */
