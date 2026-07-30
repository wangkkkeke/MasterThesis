/*
 * Phase-2 G5-2 — Inactive Tet Region (filter only)
 *
 * Input:  Tet mesh + tet_region labels
 * Output: Inactive (REGION_DEM) tet id list
 *         + composite RegionInactive::inside (OR of DEM tets)
 *
 * No Host Search / Packing / Solver / Particles.
 * Result/G5-2/{log,curve}
 */
#include <stdio.h>
#include <stdlib.h>

#include "proto_api.h"
#include "region.h"
#include "region_inactive.h"

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\G5-2 mkdir Result\\G5-2");
    system("if not exist Result\\G5-2\\log mkdir Result\\G5-2\\log");
    system("if not exist Result\\G5-2\\curve mkdir Result\\G5-2\\curve");
#else
    system("mkdir -p Result/G5-2/log Result/G5-2/curve");
#endif
}

static void set_node(int id, double x, double y, double z)
{
    node_x[id] = x;
    node_y[id] = y;
    node_z[id] = z;
    node_vx[id] = node_vy[id] = node_vz[id] = 0.0;
    node_fx[id] = node_fy[id] = node_fz[id] = 0.0;
    node_mass[id] = 1.0;
}

static void set_tet(int tid, int n1, int n2, int n3, int n4, int region)
{
    tet_node1[tid] = n1;
    tet_node2[tid] = n2;
    tet_node3[tid] = n3;
    tet_node4[tid] = n4;
    tet_region[tid] = region;
}

int main(void)
{
    /* Mesh: 3 disjoint unit tets
     *   tet0 FEM  at origin
     *   tet1 DEM  shifted +2 in x  (inactive)
     *   tet2 DEM  shifted +4 in x  (inactive)
     *   tet3 FEM  shifted +6 in x
     */
    int expect_ids[2];
    int got_ids[8];
    int n_got = 0;
    int i, ok = 1;
    int fail_count = 0, fail_ids = 0, fail_fem = 0, fail_inside = 0;
    RegionInactiveTets R;
    FILE *rep, *csv, *lock;
    double cx0, cy0, cz0, cx1, cy1, cz1, cx2, cy2, cz2, cx3, cy3, cz3;

    printf("[G5-2] Inactive Tet Region — filter only\n");
    ensure_dirs();

    if (prototype_initialize(16, 8, 1, 1) != 0) {
        return 1;
    }
    sphere_num = 0;
    bond_num = 0;

    node_num = 16;
    /* tet0 nodes 0..3 */
    set_node(0, 0.0, 0.0, 0.0);
    set_node(1, 1.0, 0.0, 0.0);
    set_node(2, 0.0, 1.0, 0.0);
    set_node(3, 0.0, 0.0, 1.0);
    /* tet1 nodes 4..7 at x+=2 */
    set_node(4, 2.0, 0.0, 0.0);
    set_node(5, 3.0, 0.0, 0.0);
    set_node(6, 2.0, 1.0, 0.0);
    set_node(7, 2.0, 0.0, 1.0);
    /* tet2 nodes 8..11 at x+=4 */
    set_node(8, 4.0, 0.0, 0.0);
    set_node(9, 5.0, 0.0, 0.0);
    set_node(10, 4.0, 1.0, 0.0);
    set_node(11, 4.0, 0.0, 1.0);
    /* tet3 nodes 12..15 at x+=6 */
    set_node(12, 6.0, 0.0, 0.0);
    set_node(13, 7.0, 0.0, 0.0);
    set_node(14, 6.0, 1.0, 0.0);
    set_node(15, 6.0, 0.0, 1.0);

    tet_num = 4;
    set_tet(0, 0, 1, 2, 3, REGION_FEM);
    set_tet(1, 4, 5, 6, 7, REGION_DEM);
    set_tet(2, 8, 9, 10, 11, REGION_DEM);
    set_tet(3, 12, 13, 14, 15, REGION_FEM);

    expect_ids[0] = 1;
    expect_ids[1] = 2;

    if (region_collect_inactive_tets(got_ids, 8, &n_got) != 0) {
        prototype_finalize();
        return 1;
    }

    if (n_got != 2) {
        fail_count = 1;
        ok = 0;
    }
    for (i = 0; i < n_got; ++i) {
        if (got_ids[i] != expect_ids[i]) {
            fail_ids = 1;
            ok = 0;
        }
        if (tet_region[got_ids[i]] != REGION_DEM) {
            fail_fem = 1;
            ok = 0;
        }
    }
    /* FEM ids must not appear */
    for (i = 0; i < n_got; ++i) {
        if (got_ids[i] == 0 || got_ids[i] == 3) {
            fail_fem = 1;
            ok = 0;
        }
    }

    R.tet_ids = got_ids;
    R.n = n_got;

    /* Centroids of each tet */
    cx0 = 0.25;      cy0 = 0.25;      cz0 = 0.25;
    cx1 = 2.0 + 0.25; cy1 = 0.25;      cz1 = 0.25;
    cx2 = 4.0 + 0.25; cy2 = 0.25;      cz2 = 0.25;
    cx3 = 6.0 + 0.25; cy3 = 0.25;      cz3 = 0.25;

    if (region_inactive_inside(cx0, cy0, cz0, &R) != 0) {
        fail_inside = 1;
        ok = 0; /* FEM centroid must be OUT of inactive region */
    }
    if (region_inactive_inside(cx1, cy1, cz1, &R) != 1) {
        fail_inside = 1;
        ok = 0;
    }
    if (region_inactive_inside(cx2, cy2, cz2, &R) != 1) {
        fail_inside = 1;
        ok = 0;
    }
    if (region_inactive_inside(cx3, cy3, cz3, &R) != 0) {
        fail_inside = 1;
        ok = 0;
    }
    /* Far exterior */
    if (region_inactive_inside(10.0, 10.0, 10.0, &R) != 0) {
        fail_inside = 1;
        ok = 0;
    }

    csv = fopen("Result/G5-2/curve/inactive_tets.csv", "w");
    rep = fopen("Result/G5-2/log/report.txt", "w");
    if (!csv || !rep) {
        prototype_finalize();
        return 1;
    }
    fprintf(csv, "tet_id,region\n");
    for (i = 0; i < n_got; ++i) {
        fprintf(csv, "%d,%d\n", got_ids[i], tet_region[got_ids[i]]);
    }

    fprintf(rep, "Phase-2 G5-2 — Inactive Tet Region (filter only)\n");
    fprintf(rep, "Mesh: 4 tets; DEM on ids {1,2}; FEM on {0,3}\n");
    fprintf(rep, "No Host / Packing / Solver / Particles.\n\n");
    fprintf(rep, "Collected n_inactive=%d (expect 2)\n", n_got);
    fprintf(rep, "Ids:");
    for (i = 0; i < n_got; ++i) {
        fprintf(rep, " %d", got_ids[i]);
    }
    fprintf(rep, "\n\nChecks:\n");
    fprintf(rep, "  Count == 2                         %s\n",
            fail_count ? "FAIL" : "PASS");
    fprintf(rep, "  Ids == {1,2}                        %s\n",
            fail_ids ? "FAIL" : "PASS");
    fprintf(rep, "  No FEM in list                      %s\n",
            fail_fem ? "FAIL" : "PASS");
    fprintf(rep, "  Composite inside (DEM IN / FEM OUT) %s\n",
            fail_inside ? "FAIL" : "PASS");
    fprintf(rep, "RESULT: %s\n", ok ? "PASS" : "FAIL");
    if (ok) {
        fprintf(rep, "Next: G5-3 Host Search\n");
    }
    fclose(csv);
    fclose(rep);

    if (ok) {
        lock = fopen("Result/G5-2/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock,
                    "Prototype Phase-2 G5-2 PASS\n"
                    "Inactive Tet filter + composite Region verified.\n"
                    "No Host / Packing / Solver.\n"
                    "Next: G5-3 Host Search\n");
            fclose(lock);
        }
    }

    printf("[G5-2] n_inactive=%d -> %s\n", n_got, ok ? "PASS" : "FAIL");
    printf("[G5-2] Result/G5-2/log/report.txt\n");

    prototype_finalize();
    return ok ? 0 : 1;
}

