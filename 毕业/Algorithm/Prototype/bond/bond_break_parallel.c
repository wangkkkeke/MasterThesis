#include <math.h>
#include <stdio.h>

#include "proto_api.h"
#include "bond_pb.h"
#include "pp_state_policy.h"

/*
 * PARALLEL_MIN v0.1 failure (PFC-style max peripheral stress):
 *   sigma = Fn/A + beta*|Mb|*Rb/I
 *   tau   = |Fs|/A + beta*|Mt|*Rb/J
 *   Fn>0 && sigma > sigma_c  -> tensile break
 *   tau > tau_c              -> shear break
 * sigma_c<=0 or tau_c<=0 disables that criterion.
 */

int bond_check_break_parallel(int step)
{
    int b, n_new = 0;
    const double eps = 1.0e-30;

    for (b = 0; b < bond_num; ++b) {
        double A, Isec, Jsec, Rb, beta;
        double sigma, tau;
        int tensile = 0, shear = 0;

        if (bond_active[b] != BOND_ACTIVE) continue;
        A = bond_A[b];
        Isec = bond_I[b];
        Jsec = bond_J[b];
        Rb = bond_Rb[b];
        beta = bond_beta[b];
        if (A < eps || Isec < eps || Jsec < eps) continue;

        sigma = bond_fn[b] / A + beta * fabs(bond_mb[b]) * Rb / Isec;
        tau = fabs(bond_fs[b]) / A + beta * fabs(bond_mt[b]) * Rb / Jsec;

        if (bond_sig_c[b] > 0.0 && bond_fn[b] > 0.0 && sigma > bond_sig_c[b])
            tensile = 1;
        if (bond_tau_c[b] > 0.0 && tau > bond_tau_c[b])
            shear = 1;
        if (!tensile && !shear) continue;

        bond_active[b] = BOND_BROKEN;
        if (bond_break_step[b] < 0) {
            bond_break_step[b] = step;
            bond_break_force[b] = tensile ? bond_fn[b] : bond_fs[b];
        }
        bond_fn[b] = 0.0;
        bond_fs[b] = 0.0;
        bond_mb[b] = 0.0;
        bond_mt[b] = 0.0;
        pp_state_on_bond_break(b, step);
        n_new++;
    }
    return n_new;
}
