#include <math.h>
#include <stdio.h>

#include "proto_api.h"
#include "bond_pb.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/*
 * PARALLEL_MIN v0.1 project calibration (NOT unique Potyondy/PFC formula):
 *   Rb = min(Ri, Rj)
 *   A  = pi*Rb^2
 *   I  = pi*Rb^4/4
 *   J  = pi*Rb^4/2
 *   pb_kn = E / L0          (stress / displacement)
 *   pb_ks = pb_kn / (2(1+nu))
 *   beta = 1
 */

const char *bond_pb_calibration_statement(void)
{
    return "PARALLEL_MIN v0.1 project calibration (not unique Potyondy/PFC): "
           "pb_kn=E/L0, pb_ks=pb_kn/(2(1+nu)), Rb=min(Ri,Rj), beta=1; "
           "pb_* are stress/displacement, forces use pb_kn*A etc.";
}

int bond_pb_calibrate_bond(int b, double E, double nu)
{
    int a, c;
    double Ri, Rj, Rb, L0, pb_kn, pb_ks;

    if (b < 0 || b >= bond_num) return -1;
    if (!bond_Rb || !bond_A || !bond_I || !bond_J || !bond_pb_kn || !bond_pb_ks)
        return -1;
    a = bond_sphereA[b];
    c = bond_sphereB[b];
    if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) return -1;

    L0 = bond_L0[b];
    if (L0 <= 0.0 || E <= 0.0) return -1;

    Ri = sphere_radius[a];
    Rj = sphere_radius[c];
    Rb = (Ri < Rj) ? Ri : Rj;
    if (Rb <= 0.0) return -1;

    bond_Rb[b] = Rb;
    bond_A[b] = M_PI * Rb * Rb;
    bond_I[b] = 0.25 * M_PI * Rb * Rb * Rb * Rb;
    bond_J[b] = 0.5 * M_PI * Rb * Rb * Rb * Rb;
    pb_kn = E / L0;
    pb_ks = pb_kn / (2.0 * (1.0 + nu));
    bond_pb_kn[b] = pb_kn;
    bond_pb_ks[b] = pb_ks;
    bond_beta[b] = 1.0;
    /* compatibility mirrors: effective force stiffness N/m */
    bond_kn[b] = pb_kn * bond_A[b];
    bond_ks[b] = pb_ks * bond_A[b];
    return 0;
}

int bond_pb_calibrate_all(double E, double nu)
{
    int b;
    printf("[BondPB] %s\n", bond_pb_calibration_statement());
    for (b = 0; b < bond_num; ++b) {
        if (bond_pb_calibrate_bond(b, E, nu) != 0) {
            fprintf(stderr, "[BondPB] calibrate failed at bond %d\n", b);
            return -1;
        }
    }
    return 0;
}
