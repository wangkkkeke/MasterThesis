#include <stdio.h>

#include "proto_api.h"
#include "pp_state_policy.h"
#include "bond_pb.h"
#include "bond_mc.h"

/*
 * G6-5 — Elastic → Fracture Transition (Normal tension only)
 *
 * Criterion (uses existing Fn from bond_compute_force):
 *   stretch = L - L0
 *   Fn = kn * stretch
 *   if ACTIVE and Fn > Ft and stretch > 0  =>  BROKEN
 *
 * Event is frozen on first break:
 *   break_step, break_force written once; never overwritten.
 *
 * BROKEN never returns to ACTIVE. Force path already skips non-ACTIVE
 * and zeros Fn (bond_force.c).
 *
 * After BROKEN: pp_state_on_bond_break (Law/State). Default policy NEVER
 * is a no-op — product Bond-led path unchanged. Not a Neighbor/Builder call.
 *
 * Returns number of bonds that broke at this step (>=0), or -1 on error.
 */
int bond_check_break(int step)
{
    int b;
    int n_new = 0;
    double stretch;

    if (proto_bond_mech_law == BOND_MECH_PARALLEL_MIN)
        return bond_check_break_parallel(step);
    if (proto_bond_mech_law == BOND_MECH_SPRING_MC)
        return bond_check_break_mc(step);

    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) {
            continue;
        }
        if (bond_ft[b] <= 0.0) {
            continue; /* Ft unset => immortal for this step */
        }
        /* AJ2c: marked C12 horiz inward — no tensile break */
        if (proto_aj2_c12_ten_skip_break && proto_aj2_c12_in_mark &&
            proto_aj2_c12_in_mark[b] && bond_fn[b] > 0.0) {
            continue;
        }
        /* tension only: Fn already = kn*(L-L0); break only if tensile */
        if (bond_fn[b] <= bond_ft[b]) {
            continue;
        }
        /* stretch > 0 from Fn>0 with kn>0; belt-and-suspenders */
        stretch = bond_fn[b] / (bond_kn[b] > 0.0 ? bond_kn[b] : 1.0);
        if (stretch <= 0.0) {
            continue;
        }

        bond_active[b] = BOND_BROKEN;
        if (bond_break_mode) bond_break_mode[b] = BOND_BREAK_MODE_T;
        if (bond_break_step[b] < 0) {
            bond_break_step[b] = step;
            bond_break_force[b] = bond_fn[b];
        }
        /* zero force immediately for remaining of "logic"; next dem uses skip */
        bond_fn[b] = 0.0;
        bond_fs[b] = 0.0;
        pp_state_on_bond_break(b, step);
        n_new++;
    }
    return n_new;
}
