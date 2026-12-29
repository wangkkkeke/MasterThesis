#include <math.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include "proto_api.h"
#include "bond_mc.h"
#include "pp_state_policy.h"

/*
 * MC-Bond fracture (CS force already in bond_fn / bond_fs).
 * Sign: Fn>0 tension. Compression never fails on ft alone.
 * Dual exceed: mode=TS, break_force=Fn (tensile priority).
 */

int bond_mc_fill_area(int b)
{
    int a, c;
    double Ri, Rj, Rb;
    if (b < 0 || b >= bond_num || !bond_A || !bond_Rb)
        return -1;
    a = bond_sphereA[b];
    c = bond_sphereB[b];
    if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num)
        return -1;
    Ri = sphere_radius[a];
    Rj = sphere_radius[c];
    Rb = (Ri < Rj) ? Ri : Rj;
    if (Rb <= 0.0)
        return -1;
    bond_Rb[b] = Rb;
    bond_A[b] = M_PI * Rb * Rb;
    return 0;
}

int bond_mc_fill_area_all(void)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        if (bond_mc_fill_area(b) != 0)
            return -1;
    }
    return 0;
}

void bond_mc_set_strength_all(double ft_pa, double c_pa, double phi_deg)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        bond_ft[b] = ft_pa; /* MC: stress [Pa] */
        if (bond_c) bond_c[b] = c_pa;
        if (bond_phi) bond_phi[b] = phi_deg;
    }
}

int bond_check_break_mc(int step)
{
    int b, n_new = 0;
    const double eps = 1.0e-30;
    const double deg2rad = M_PI / 180.0;

    for (b = 0; b < bond_num; ++b) {
        double A, sigma_n, tau_b, tau_max, c, phi, ft;
        int tensile = 0, shear = 0;

        if (bond_active[b] != BOND_ACTIVE)
            continue;
        A = bond_A[b];
        if (A < eps)
            continue;

        ft = bond_ft[b];
        c = bond_c ? bond_c[b] : 0.0;
        phi = bond_phi ? bond_phi[b] : 0.0;

        sigma_n = bond_fn[b] / A;
        tau_b = fabs(bond_fs[b]) / A;
        tau_max = c - sigma_n * tan(phi * deg2rad);

        /* tension only for ft; compression never fails on ft */
        if (ft > 0.0 && sigma_n > ft)
            tensile = 1;
        /* shear envelope (ks=0 => tau_b=0 => no shear break) */
        if (tau_b > tau_max)
            shear = 1;

        if (!tensile && !shear)
            continue;

        bond_active[b] = BOND_BROKEN;
        if (bond_break_mode) {
            if (tensile && shear)
                bond_break_mode[b] = BOND_BREAK_MODE_TS;
            else if (tensile)
                bond_break_mode[b] = BOND_BREAK_MODE_T;
            else
                bond_break_mode[b] = BOND_BREAK_MODE_S;
        }
        if (bond_break_step[b] < 0) {
            bond_break_step[b] = step;
            /* tensile priority for break_force */
            bond_break_force[b] = tensile ? bond_fn[b] : bond_fs[b];
        }
        bond_fn[b] = 0.0;
        bond_fs[b] = 0.0;
        pp_state_on_bond_break(b, step);
        n_new++;
    }
    return n_new;
}
