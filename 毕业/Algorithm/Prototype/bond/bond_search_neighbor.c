#include <math.h>
#include <stdio.h>

#include "proto_api.h"

/*
 * O(N^2) neighbor search. No Cell Linked List in Case03.
 * If bond_num already set with valid pairs (Case01/02 manual), keep them.
 *
 * Prototype V2 FROZEN default policy: BOND_POLICY_CONTACT (Initial Contact
 * Bonding). BOND_POLICY_DISTANCE is kept only as legacy/A-B regression.
 * Selected by proto_bond_policy (see proto_types.h for the full rationale
 * and the Phase 3.5 Physical/Topology Audit note):
 *
 *   BOND_POLICY_CONTACT (default):
 *       surface_gap = dist(i,j) - (Ri+Rj) <= proto_bond_gap_tol   (theoretical criterion)
 *       proto_bond_rcut, if > 0, is used ONLY as a search-radius pre-filter
 *       (performance optimization for the O(N^2) loop), NOT a theoretical
 *       criterion. If <= 0, no pre-filter is applied (pure O(N^2)).
 *
 *   BOND_POLICY_DISTANCE (legacy):
 *       dist(i,j) <= proto_bond_rcut     (theoretical criterion)
 *
 * Both policies keep the same bond record fields (bond_kn/bond_ks/bond_active);
 * bond_create() finalizes L0/state exactly as before. InterfaceBond
 * (bond_search_interface.c) is a separate file/policy and is NOT touched here.
 */
static int bond_search_neighbor_contact(void);
static int bond_search_neighbor_distance(void);

int bond_search_neighbor(void)
{
    if (bond_num > 0 && bond_sphereA != 0 && bond_sphereB != 0 &&
        bond_sphereA[0] >= 0 && bond_sphereB[0] >= 0) {
        printf("[Bond] bond_search_neighbor: keep existing %d bonds\n", bond_num);
        return 0;
    }

    if (proto_bond_policy == BOND_POLICY_DISTANCE) {
        return bond_search_neighbor_distance();
    }
    return bond_search_neighbor_contact();
}

/* ---- Legacy: dist(i,j) <= rcut is the theoretical criterion ---- */
static int bond_search_neighbor_distance(void)
{
    int i, j;
    int count = 0;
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
        for (j = i + 1; j < sphere_num; ++j) {
            dx = sphere_x[i] - sphere_x[j];
            dy = sphere_y[i] - sphere_y[j];
            dz = sphere_z[i] - sphere_z[j];
            dist = sqrt(dx * dx + dy * dy + dz * dz);
            if (dist < rcut - 1.0e-12 || fabs(dist - rcut) <= 1.0e-12) {
                if (count >= proto_cap_bond) {
                    fprintf(stderr, "[Bond] search overflow cap=%d\n", proto_cap_bond);
                    bond_num = count;
                    return -1;
                }
                bond_sphereA[count] = i;
                bond_sphereB[count] = j;
                bond_kn[count] = 1.0e3;
                bond_ks[count] = 0.0;
                bond_active[count] = BOND_ACTIVE; /* finalized in bond_create */
                count++;
            }
        }
    }

    bond_num = count;
    printf("[Bond] bond_search_neighbor[DISTANCE/legacy]: O(N^2) n_bond=%d rcut=%.4f\n",
           bond_num, rcut);
    return 0;
}

/* ---- Default (Initial Contact Bonding): surface_gap <= gap_tol is the theoretical criterion ---- */
static int bond_search_neighbor_contact(void)
{
    int i, j;
    int count = 0;
    double dx, dy, dz, dist, gap;
    double gap_tol, rcut_search;

    gap_tol = proto_bond_gap_tol; /* numerical tolerance; 0 is a valid (strict) value */
    rcut_search = proto_bond_rcut; /* <=0 => no pre-filter, pure O(N^2) */

    bond_num = 0;
    for (i = 0; i < sphere_num; ++i) {
        for (j = i + 1; j < sphere_num; ++j) {
            dx = sphere_x[i] - sphere_x[j];
            dy = sphere_y[i] - sphere_y[j];
            dz = sphere_z[i] - sphere_z[j];
            dist = sqrt(dx * dx + dy * dy + dz * dz);

            if (rcut_search > 0.0 && dist > rcut_search) {
                continue; /* search-radius pre-filter only, no theoretical meaning */
            }

            gap = dist - (sphere_radius[i] + sphere_radius[j]);
            if (gap <= gap_tol) {
                if (count >= proto_cap_bond) {
                    fprintf(stderr, "[Bond] search overflow cap=%d\n", proto_cap_bond);
                    bond_num = count;
                    return -1;
                }
                bond_sphereA[count] = i;
                bond_sphereB[count] = j;
                bond_kn[count] = 1.0e3;
                bond_ks[count] = 0.0;
                bond_active[count] = BOND_ACTIVE; /* finalized in bond_create */
                count++;
            }
        }
    }

    bond_num = count;
    printf("[Bond] bond_search_neighbor[CONTACT/default]: O(N^2) n_bond=%d gap_tol=%.3e rcut_search=%.4f\n",
           bond_num, gap_tol, rcut_search);
    return 0;
}
