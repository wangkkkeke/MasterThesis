/*
 * ADR027 Phase 2 topology fingerprint (setup only).
 * Synthetic 2x2x1 SC-like free spheres → neighbor+build+create.
 * Prints sorted pair list + n_cand (implied n_bond before create) gates.
 * No force / no PP-C. Not a physics acceptance case.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"

#define N 4
#define R 0.5
#define SP 1.0  /* centers 1.0 apart → gap=1-1=0 for orthogonal neighbors */

typedef struct { int a, b; } Pair;

static int cmp_pair(const void *x, const void *y)
{
    const Pair *p = (const Pair *)x;
    const Pair *q = (const Pair *)y;
    if (p->a != q->a) return p->a - q->a;
    return p->b - q->b;
}

int main(void)
{
    int i, n_act = 0;
    Pair pairs[64];
    double coords[N][3] = {
        {0.0, 0.0, 0.0},
        {SP, 0.0, 0.0},
        {0.0, SP, 0.0},
        {SP, SP, 0.0}
    };

    if (prototype_initialize(8, 8, 64, 256) != 0) {
        fprintf(stderr, "init fail\n");
        return 1;
    }

    sphere_num = N;
    for (i = 0; i < N; ++i) {
        sphere_x[i] = coords[i][0];
        sphere_y[i] = coords[i][1];
        sphere_z[i] = coords[i][2];
        sphere_radius[i] = R;
        sphere_mass[i] = 1.0;
        sphere_motion_mode[i] = MOTION_FREE;
        sphere_region[i] = REGION_DEM;
        sphere_hostTet[i] = HOST_INVALID;
        sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;
        sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
    }

    /* CONTACT: gap_tol=0 → only exact surface contacts along SC edges */
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-12;
    proto_bond_rcut = 0.0; /* no prefilter */
    proto_sphere_radius = R;

    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) {
        fprintf(stderr, "search/create fail\n");
        prototype_finalize();
        return 1;
    }

    for (i = 0; i < bond_num; ++i) {
        int a = bond_sphereA[i];
        int b = bond_sphereB[i];
        if (a > b) { int t = a; a = b; b = t; }
        pairs[i].a = a;
        pairs[i].b = b;
        if (bond_active[i] == BOND_ACTIVE) n_act++;
    }
    qsort(pairs, (size_t)bond_num, sizeof(Pair), cmp_pair);

    printf("ADR027_P2_TOPO n_bond=%d n_active=%d\n", bond_num, n_act);
    printf("pairs_sorted:");
    for (i = 0; i < bond_num; ++i)
        printf(" (%d,%d)", pairs[i].a, pairs[i].b);
    printf("\n");

    /* 2x2 square: 4 edge bonds, no diagonal if gap_tol strict (diag gap>0) */
    /* edge length SP=1, 2R=1, gap=0. Diag SP*sqrt2-1 > 0 → no diagonal. */
    {
        int expect_n = 4;
        int ok = (bond_num == expect_n && n_act == expect_n);
        /* expect pairs: (0,1)(0,2)(1,3)(2,3) */
        if (ok && pairs[0].a == 0 && pairs[0].b == 1 &&
            pairs[1].a == 0 && pairs[1].b == 2 &&
            pairs[2].a == 1 && pairs[2].b == 3 &&
            pairs[3].a == 2 && pairs[3].b == 3)
            printf("GATE sorted_pairs+bond_num+ACTIVE: PASS\n");
        else {
            printf("GATE sorted_pairs+bond_num+ACTIVE: FAIL "
                   "(expect 4 edges of 2x2)\n");
            prototype_finalize();
            return 2;
        }
    }

    prototype_finalize();
    return 0;
}
