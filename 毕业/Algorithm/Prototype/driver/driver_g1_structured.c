/*
 * Phase-2 G1 — Structured Particle Generation (no Solver)
 *
 * DEM box 20×20×20 mm, SC 5×5×5 → N=125, R=1 mm.
 * host_id / sphere_hostTet = HOST_INVALID (ready for Point-in-Tet later).
 * No FEM / DEM / Bond / Mapping calls.
 *
 * Result/G1/{vtk,curve,log}
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "vtk_detail.h"

#define NX 5
#define NY 5
#define NZ 5
#define EXPECT_N (NX * NY * NZ)
#define TOL_GRID 1.0e-12

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\G1 mkdir Result\\G1");
    system("if not exist Result\\G1\\vtk mkdir Result\\G1\\vtk");
    system("if not exist Result\\G1\\curve mkdir Result\\G1\\curve");
    system("if not exist Result\\G1\\log mkdir Result\\G1\\log");
#else
    system("mkdir -p Result/G1/vtk Result/G1/curve Result/G1/log");
#endif
}

static double theory_coord(double amin, double amax, double R, int n, int i)
{
    double da;
    if (n <= 1) {
        return 0.5 * (amin + amax);
    }
    da = (amax - amin - 2.0 * R) / (double)(n - 1);
    return amin + R + (double)i * da;
}

int main(void)
{
    /* meters: 20 mm cube, R = 1 mm */
    const double xmin = 0.0, ymin = 0.0, zmin = 0.0;
    const double xmax = 0.020, ymax = 0.020, zmax = 0.020;
    const double R = 0.001;
    const double mass = 1.0;
    const int solver_invoked = 0; /* G1 must keep this 0 */

    int i, j, k, sid, ok = 1;
    int fail_n = 0, fail_inside = 0, fail_id = 0, fail_grid = 0;
    int fail_host = 0, fail_region = 0, fail_dup = 0, fail_bond = 0;
    int fail_solver = 0, fail_R = 0;
    double tx, ty, tz, err;
    FILE *csv, *rep, *lock;
    int *seen;

    printf("[G1] Structured Particle Generation (SC) — no Solver\n");
    ensure_dirs();

    /* Capacity only — no mesh / no physics solve */
    if (prototype_initialize(4, 1, EXPECT_N + 8, 1) != 0) {
        return 1;
    }
    node_num = 0;
    tet_num = 0;
    bond_num = 0;

    if (sphere_generate_structured_box(xmin, ymin, zmin, xmax, ymax, zmax,
                                       R, mass, NX, NY, NZ) != 0) {
        prototype_finalize();
        return 1;
    }

    /* ---- Acceptance ---- */
    if (sphere_num != EXPECT_N) {
        fail_n = 1;
        ok = 0;
    }
    if (bond_num != 0) {
        fail_bond = 1;
        ok = 0;
    }
    if (solver_invoked != 0 || node_num != 0 || tet_num != 0) {
        fail_solver = 1;
        ok = 0;
    }

    seen = (int *)calloc((size_t)sphere_num, sizeof(int));
    if (!seen) {
        prototype_finalize();
        return 1;
    }

    sid = 0;
    for (i = 0; i < NX; ++i) {
        tx = theory_coord(xmin, xmax, R, NX, i);
        for (j = 0; j < NY; ++j) {
            ty = theory_coord(ymin, ymax, R, NY, j);
            for (k = 0; k < NZ; ++k) {
                tz = theory_coord(zmin, zmax, R, NZ, k);

                err = fabs(sphere_x[sid] - tx) + fabs(sphere_y[sid] - ty)
                    + fabs(sphere_z[sid] - tz);
                if (err > TOL_GRID) {
                    fail_grid = 1;
                    ok = 0;
                }

                /* sphere fully inside box */
                if (sphere_x[sid] - R < xmin - TOL_GRID ||
                    sphere_x[sid] + R > xmax + TOL_GRID ||
                    sphere_y[sid] - R < ymin - TOL_GRID ||
                    sphere_y[sid] + R > ymax + TOL_GRID ||
                    sphere_z[sid] - R < zmin - TOL_GRID ||
                    sphere_z[sid] + R > zmax + TOL_GRID) {
                    fail_inside = 1;
                    ok = 0;
                }

                if (sphere_hostTet[sid] != HOST_INVALID) {
                    fail_host = 1;
                    ok = 0;
                }
                if (sphere_region[sid] != REGION_DEM) {
                    fail_region = 1;
                    ok = 0;
                }
                if (fabs(sphere_radius[sid] - R) > TOL_GRID) {
                    fail_R = 1;
                    ok = 0;
                }

                /* ID = container index; uniqueness */
                if (sid < 0 || sid >= sphere_num || seen[sid]) {
                    fail_id = 1;
                    ok = 0;
                } else {
                    seen[sid] = 1;
                }

                sid++;
            }
        }
    }
    if (sid != sphere_num) {
        fail_id = 1;
        ok = 0;
    }

    /* duplicate positions */
    for (i = 0; i < sphere_num; ++i) {
        for (j = i + 1; j < sphere_num; ++j) {
            err = fabs(sphere_x[i] - sphere_x[j])
                + fabs(sphere_y[i] - sphere_y[j])
                + fabs(sphere_z[i] - sphere_z[j]);
            if (err < TOL_GRID) {
                fail_dup = 1;
                ok = 0;
            }
        }
    }
    free(seen);

    csv = fopen("Result/G1/curve/particles.csv", "w");
    rep = fopen("Result/G1/log/report.txt", "w");
    if (!csv || !rep) {
        prototype_finalize();
        return 1;
    }

    fprintf(csv, "sphere_id,x,y,z,radius,region,host_id,motion_mode\n");
    for (i = 0; i < sphere_num; ++i) {
        fprintf(csv, "%d,%.12e,%.12e,%.12e,%.12e,%d,%d,%d\n",
                i, sphere_x[i], sphere_y[i], sphere_z[i], sphere_radius[i],
                sphere_region[i], sphere_hostTet[i], sphere_motion_mode[i]);
    }

    fprintf(rep, "Phase-2 G1 — Structured Particle Generation\n");
    fprintf(rep, "DEM box: [0,20] mm cube (SI meters in code)\n");
    fprintf(rep, "Grid: %dx%dx%d  expect_N=%d  got_N=%d  R=%.6g m\n",
            NX, NY, NZ, EXPECT_N, sphere_num, R);
    fprintf(rep, "bond_num=%d  node_num=%d  tet_num=%d  solver_invoked=%d\n",
            bond_num, node_num, tet_num, solver_invoked);
    fprintf(rep, "Checks:\n");
    fprintf(rep, "  N==125                 %s\n", fail_n ? "FAIL" : "PASS");
    fprintf(rep, "  Radius                 %s\n", fail_R ? "FAIL" : "PASS");
    fprintf(rep, "  All Inside Region      %s\n", fail_inside ? "FAIL" : "PASS");
    fprintf(rep, "  No Duplicate ID        %s\n", fail_id ? "FAIL" : "PASS");
    fprintf(rep, "  No Duplicate Position  %s\n", fail_dup ? "FAIL" : "PASS");
    fprintf(rep, "  Match Theory Lattice   %s\n", fail_grid ? "FAIL" : "PASS");
    fprintf(rep, "  host_id==HOST_INVALID  %s\n", fail_host ? "FAIL" : "PASS");
    fprintf(rep, "  region==DEM            %s\n", fail_region ? "FAIL" : "PASS");
    fprintf(rep, "  bond_num==0            %s\n", fail_bond ? "FAIL" : "PASS");
    fprintf(rep, "  Solver not involved    %s\n", fail_solver ? "FAIL" : "PASS");
    fprintf(rep, "RESULT: %s\n", ok ? "PASS" : "FAIL");

    fclose(csv);
    fclose(rep);

    vtk_write_spheres("Result/G1/vtk/g1_spheres.vtk");

    if (ok) {
        lock = fopen("Result/G1/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock,
                    "Prototype Phase-2 G1 PASS\n"
                    "Structured SC generation verified.\n"
                    "host_id=HOST_INVALID reserved for Point-in-Tet.\n"
                    "Solver Core not invoked.\n"
                    "Next: G2 Automatic Bond Generation\n");
            fclose(lock);
        }
    }

    printf("[G1] N=%d bonds=%d host=HOST_INVALID solver=%d -> %s\n",
           sphere_num, bond_num, solver_invoked, ok ? "PASS" : "FAIL");
    printf("[G1] Result/G1/vtk/g1_spheres.vtk\n");
    printf("[G1] Result/G1/curve/particles.csv\n");
    printf("[G1] Result/G1/log/report.txt\n");

    prototype_finalize();
    return ok ? 0 : 1;
}
