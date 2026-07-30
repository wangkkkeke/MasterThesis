#include <math.h>
#include <stdio.h>

#include "proto_api.h"

/*
 * Phase-3 S3 — Automatic Interface Bond search (topology only).
 *
 * Keep only PROXY–FREE pairs within rcut (one Proxy may bond many Free).
 * Reject FREE–FREE and PROXY–PROXY.
 * Does NOT compute force / mapping / DEM / FEM.
 */
int bond_search_interface(void)
{
    int i, j;
    int count = 0;
    int mi, mj;
    int proxy, free_id;
    double dx, dy, dz, dist, rcut;

    rcut = proto_bond_rcut;
    if (rcut <= 0.0) {
        rcut = 2.2 * proto_sphere_radius;
        if (rcut <= 0.0) {
            rcut = 0.25;
        }
        proto_bond_rcut = rcut;
    }

    bond_num = 0;
    for (i = 0; i < sphere_num; ++i) {
        mi = sphere_motion_mode[i];
        if (mi != MOTION_PROXY && mi != MOTION_FREE) {
            continue;
        }
        for (j = i + 1; j < sphere_num; ++j) {
            mj = sphere_motion_mode[j];
            if (mj != MOTION_PROXY && mj != MOTION_FREE) {
                continue;
            }
            /* Exactly one PROXY and one FREE */
            if (!((mi == MOTION_PROXY && mj == MOTION_FREE) ||
                  (mi == MOTION_FREE && mj == MOTION_PROXY))) {
                continue;
            }

            dx = sphere_x[i] - sphere_x[j];
            dy = sphere_y[i] - sphere_y[j];
            dz = sphere_z[i] - sphere_z[j];
            dist = sqrt(dx * dx + dy * dy + dz * dz);
            if (dist > rcut + 1.0e-12) {
                continue;
            }

            if (count >= proto_cap_bond) {
                fprintf(stderr, "[Bond] interface search overflow cap=%d\n",
                        proto_cap_bond);
                bond_num = count;
                return -1;
            }

            /* Canonical: A=proxy, B=free (for InterfaceBond table clarity) */
            if (mi == MOTION_PROXY) {
                proxy = i;
                free_id = j;
            } else {
                proxy = j;
                free_id = i;
            }
            bond_sphereA[count] = proxy;
            bond_sphereB[count] = free_id;
            bond_kn[count] = 1.0e3;
            bond_ks[count] = 0.0;
            bond_active[count] = BOND_ACTIVE;
            count++;
        }
    }

    bond_num = count;
    printf("[Bond] bond_search_interface: n_iface=%d rcut=%.4f\n",
           bond_num, rcut);
    return 0;
}
