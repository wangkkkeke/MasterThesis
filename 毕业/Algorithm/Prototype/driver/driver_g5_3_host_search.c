/*
 * Phase-2 G5-3 — Host Search
 *
 * Duty: assign unique hostTet + barycentric N1..N4 for each DEM particle.
 *
 * Input:  Inactive Tet List + Particle List
 * Output: sphere_hostTet / sphere_N1..N4
 *
 * No Bond / Mapping / Solver / classify / particle motion update.
 * Result/G5-3/{log,curve}
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "proto_api.h"
#include "region_inactive.h"

#define TOL_N 1.0e-9

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\G5-3 mkdir Result\\G5-3");
    system("if not exist Result\\G5-3\\log mkdir Result\\G5-3\\log");
    system("if not exist Result\\G5-3\\curve mkdir Result\\G5-3\\curve");
#else
    system("mkdir -p Result/G5-3/log Result/G5-3/curve");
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

static void add_sphere(int sid, double x, double y, double z)
{
    sphere_x[sid] = x;
    sphere_y[sid] = y;
    sphere_z[sid] = z;
    sphere_vx[sid] = sphere_vy[sid] = sphere_vz[sid] = 0.0;
    sphere_ax[sid] = sphere_ay[sid] = sphere_az[sid] = 0.0;
    sphere_fx[sid] = sphere_fy[sid] = sphere_fz[sid] = 0.0;
    sphere_radius[sid] = 0.05;
    sphere_mass[sid] = 1.0;
    sphere_motion_mode[sid] = MOTION_FREE;
    sphere_region[sid] = REGION_DEM;
    sphere_hostTet[sid] = HOST_INVALID;
    sphere_N1[sid] = sphere_N2[sid] = sphere_N3[sid] = sphere_N4[sid] = 0.0;
}

int main(void)
{
    /*
     * Same 4-tet layout as G5-2:
     *   tet0 FEM @ x=0..1
     *   tet1 DEM @ x=2..3  (inactive)
     *   tet2 DEM @ x=4..5  (inactive)
     *   tet3 FEM @ x=6..7
     *
     * Particles:
     *   P0,P1 inside tet1  -> host 1
     *   P2,P3 inside tet2  -> host 2
     *   P4 outside         -> HOST_INVALID
     *   P5 inside FEM tet0 -> HOST_INVALID (not searched)
     */
    int inactive[8];
    int n_inactive = 0;
    int expect_host[6];
    int i, ok = 1;
    int fail_found = 0, fail_legal = 0, fail_unique = 0;
    int fail_inactive = 0, fail_out = 0, fail_bary = 0;
    double sumN;
    FILE *csv, *rep, *lock;

    printf("[G5-3] Host Search — host_id + barycentric N1..N4\n");
    ensure_dirs();

    if (prototype_initialize(16, 8, 16, 1) != 0) {
        return 1;
    }
    bond_num = 0;

    node_num = 16;
    set_node(0, 0.0, 0.0, 0.0);
    set_node(1, 1.0, 0.0, 0.0);
    set_node(2, 0.0, 1.0, 0.0);
    set_node(3, 0.0, 0.0, 1.0);
    set_node(4, 2.0, 0.0, 0.0);
    set_node(5, 3.0, 0.0, 0.0);
    set_node(6, 2.0, 1.0, 0.0);
    set_node(7, 2.0, 0.0, 1.0);
    set_node(8, 4.0, 0.0, 0.0);
    set_node(9, 5.0, 0.0, 0.0);
    set_node(10, 4.0, 1.0, 0.0);
    set_node(11, 4.0, 0.0, 1.0);
    set_node(12, 6.0, 0.0, 0.0);
    set_node(13, 7.0, 0.0, 0.0);
    set_node(14, 6.0, 1.0, 0.0);
    set_node(15, 6.0, 0.0, 1.0);

    tet_num = 4;
    set_tet(0, 0, 1, 2, 3, REGION_FEM);
    set_tet(1, 4, 5, 6, 7, REGION_DEM);
    set_tet(2, 8, 9, 10, 11, REGION_DEM);
    set_tet(3, 12, 13, 14, 15, REGION_FEM);

    if (region_collect_inactive_tets(inactive, 8, &n_inactive) != 0 ||
        n_inactive != 2) {
        printf("[G5-3] FAIL inactive collect\n");
        prototype_finalize();
        return 1;
    }

    sphere_num = 6;
    add_sphere(0, 2.20, 0.20, 0.20); /* tet1 */
    add_sphere(1, 2.40, 0.30, 0.10); /* tet1 */
    add_sphere(2, 4.25, 0.25, 0.25); /* tet2 */
    add_sphere(3, 4.10, 0.15, 0.20); /* tet2 */
    add_sphere(4, 9.00, 0.00, 0.00); /* outside */
    add_sphere(5, 0.25, 0.25, 0.25); /* FEM tet0 — not inactive */

    expect_host[0] = 1;
    expect_host[1] = 1;
    expect_host[2] = 2;
    expect_host[3] = 2;
    expect_host[4] = HOST_INVALID;
    expect_host[5] = HOST_INVALID;

    if (sphere_assign_host_inactive(inactive, n_inactive) != 0) {
        prototype_finalize();
        return 1;
    }

    /* --- Acceptance --- */
    for (i = 0; i < 4; ++i) {
        if (sphere_hostTet[i] == HOST_INVALID) {
            fail_found = 1;
            ok = 0;
        }
        if (sphere_hostTet[i] != expect_host[i]) {
            fail_found = 1;
            ok = 0;
        }
    }
    for (i = 0; i < sphere_num; ++i) {
        int h = sphere_hostTet[i];
        if (h != HOST_INVALID) {
            if (h < 0 || h >= tet_num) {
                fail_legal = 1;
                ok = 0;
            } else if (tet_region[h] != REGION_DEM) {
                fail_inactive = 1;
                ok = 0;
            }
            sumN = sphere_N1[i] + sphere_N2[i] + sphere_N3[i] + sphere_N4[i];
            if (fabs(sumN - 1.0) > TOL_N) {
                fail_bary = 1;
                ok = 0;
            }
        } else {
            if (fabs(sphere_N1[i]) + fabs(sphere_N2[i]) +
                fabs(sphere_N3[i]) + fabs(sphere_N4[i]) > TOL_N) {
                fail_bary = 1;
                ok = 0;
            }
        }
        /* uniqueness of assignment vs expected: one particle one host field */
        if (h != expect_host[i]) {
            /* already covered; track unique/out explicitly for P4/P5 */
        }
    }
    if (sphere_hostTet[4] != HOST_INVALID || sphere_hostTet[5] != HOST_INVALID) {
        fail_out = 1;
        ok = 0;
    }
    /* One particle stores exactly one host_id (scalar SoA) — always true;
     * verify no dual assignment by checking match to single expected. */
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_hostTet[i] != expect_host[i]) {
            fail_unique = 1;
            ok = 0;
        }
    }

    csv = fopen("Result/G5-3/curve/host_assign.csv", "w");
    rep = fopen("Result/G5-3/log/report.txt", "w");
    if (!csv || !rep) {
        prototype_finalize();
        return 1;
    }
    fprintf(csv, "particle_id,x,y,z,host_id,N1,N2,N3,N4,sumN\n");
    for (i = 0; i < sphere_num; ++i) {
        sumN = sphere_N1[i] + sphere_N2[i] + sphere_N3[i] + sphere_N4[i];
        fprintf(csv, "%d,%.12e,%.12e,%.12e,%d,%.12e,%.12e,%.12e,%.12e,%.12e\n",
                i, sphere_x[i], sphere_y[i], sphere_z[i], sphere_hostTet[i],
                sphere_N1[i], sphere_N2[i], sphere_N3[i], sphere_N4[i], sumN);
    }

    fprintf(rep, "Phase-2 G5-3 — Host Search\n");
    fprintf(rep, "Duty: one DEM particle -> unique hostTet + N1..N4\n");
    fprintf(rep, "Inactive tets:");
    for (i = 0; i < n_inactive; ++i) {
        fprintf(rep, " %d", inactive[i]);
    }
    fprintf(rep, "\nNo Bond / Mapping / Solver.\n\n");
    fprintf(rep, "Assignments:\n");
    for (i = 0; i < sphere_num; ++i) {
        fprintf(rep, "  Particle%d -> Tet%d  N=(%.4f,%.4f,%.4f,%.4f)\n",
                i, sphere_hostTet[i],
                sphere_N1[i], sphere_N2[i], sphere_N3[i], sphere_N4[i]);
    }
    fprintf(rep, "\nChecks:\n");
    fprintf(rep, "  DEM particles found Host       %s\n",
            fail_found ? "FAIL" : "PASS");
    fprintf(rep, "  host_id legal                  %s\n",
            fail_legal ? "FAIL" : "PASS");
    fprintf(rep, "  one Particle one Host          %s\n",
            fail_unique ? "FAIL" : "PASS");
    fprintf(rep, "  Host is Inactive Tet           %s\n",
            fail_inactive ? "FAIL" : "PASS");
    fprintf(rep, "  Outside/FEM -> HOST_INVALID    %s\n",
            fail_out ? "FAIL" : "PASS");
    fprintf(rep, "  barycentric N stored (sum~1)   %s\n",
            fail_bary ? "FAIL" : "PASS");
    fprintf(rep, "RESULT: %s\n", ok ? "PASS" : "FAIL");
    if (ok) {
        fprintf(rep, "Next: G5-4 DEM Region Automatic Filling\n");
    }
    fclose(csv);
    fclose(rep);

    if (ok) {
        lock = fopen("Result/G5-3/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock,
                    "Prototype Phase-2 G5-3 PASS\n"
                    "Host Search: host_id + barycentric N1..N4.\n"
                    "One Tet hosts multiple DEM particles.\n"
                    "Next: G5-4 DEM Region Automatic Filling\n");
            fclose(lock);
        }
    }

    printf("[G5-3] -> %s\n", ok ? "PASS" : "FAIL");
    printf("[G5-3] Result/G5-3/\n");

    prototype_finalize();
    return ok ? 0 : 1;
}

