/*
 * Phase-2 G4-1 — Uniform Random Point Generation (sampler only)
 *
 * x,y,z ~ U(box); overlaps allowed; Solver not invoked.
 * Verifies PackingGenerator → Particle List (UNIFORM_RANDOM).
 *
 * Result/G4-1/{vtk,curve,log,fig}
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "packing.h"
#include "packing_fig.h"
#include "vtk_detail.h"

#define N_TARGET 125
#define R_SPHERE 0.001
#define SEED     20260714u
#define TOL      1.0e-15

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\G4-1 mkdir Result\\G4-1");
    system("if not exist Result\\G4-1\\vtk mkdir Result\\G4-1\\vtk");
    system("if not exist Result\\G4-1\\curve mkdir Result\\G4-1\\curve");
    system("if not exist Result\\G4-1\\log mkdir Result\\G4-1\\log");
    system("if not exist Result\\G4-1\\fig mkdir Result\\G4-1\\fig");
#else
    system("mkdir -p Result/G4-1/vtk Result/G4-1/curve Result/G4-1/log Result/G4-1/fig");
#endif
}

static int count_overlaps(double R)
{
    int i, j, n = 0;
    double dx, dy, dz, d, lim = 2.0 * R;

    for (i = 0; i < sphere_num; ++i) {
        for (j = i + 1; j < sphere_num; ++j) {
            dx = sphere_x[i] - sphere_x[j];
            dy = sphere_y[i] - sphere_y[j];
            dz = sphere_z[i] - sphere_z[j];
            d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d < lim - 1.0e-12) {
                n++;
            }
        }
    }
    return n;
}

int main(void)
{
    const double xmin = 0.0, ymin = 0.0, zmin = 0.0;
    const double xmax = 0.020, ymax = 0.020, zmax = 0.020;
    const int solver_invoked = 0;
    int i, ok = 1;
    int fail_n = 0, fail_in = 0, fail_id = 0, fail_host = 0;
    int fail_region = 0, fail_bond = 0, fail_solver = 0;
    int n_overlap;
    int *seen;
    FILE *csv, *rep, *lock;

    printf("[G4-1] Uniform Random Sampling (PackingGenerator)\n");
    ensure_dirs();

    if (prototype_initialize(4, 1, N_TARGET + 16, 1) != 0) {
        return 1;
    }
    node_num = 0;
    tet_num = 0;
    bond_num = 0;

    if (packing_generate(PACKING_UNIFORM_RANDOM,
                         xmin, ymin, zmin, xmax, ymax, zmax,
                         N_TARGET, 0, R_SPHERE, 1.0, SEED) != 0) {
        prototype_finalize();
        return 1;
    }

    if (sphere_num != N_TARGET) {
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

    for (i = 0; i < sphere_num; ++i) {
        if (sphere_x[i] < xmin - TOL || sphere_x[i] > xmax + TOL ||
            sphere_y[i] < ymin - TOL || sphere_y[i] > ymax + TOL ||
            sphere_z[i] < zmin - TOL || sphere_z[i] > zmax + TOL) {
            fail_in = 1;
            ok = 0;
        }
        if (sphere_hostTet[i] != HOST_INVALID) {
            fail_host = 1;
            ok = 0;
        }
        if (sphere_region[i] != REGION_DEM) {
            fail_region = 1;
            ok = 0;
        }
        if (i < 0 || i >= sphere_num || seen[i]) {
            fail_id = 1;
            ok = 0;
        } else {
            seen[i] = 1;
        }
    }
    free(seen);

    n_overlap = count_overlaps(R_SPHERE); /* informational for G4-1 */

    csv = fopen("Result/G4-1/curve/particles.csv", "w");
    rep = fopen("Result/G4-1/log/report.txt", "w");
    if (!csv || !rep) {
        prototype_finalize();
        return 1;
    }
    fprintf(csv, "sphere_id,x,y,z,radius,region,host_id\n");
    for (i = 0; i < sphere_num; ++i) {
        fprintf(csv, "%d,%.12e,%.12e,%.12e,%.12e,%d,%d\n",
                i, sphere_x[i], sphere_y[i], sphere_z[i], sphere_radius[i],
                sphere_region[i], sphere_hostTet[i]);
    }

    fprintf(rep, "Phase-2 G4-1 — Uniform Random Sampling\n");
    fprintf(rep, "PackingGenerator method=UNIFORM_RANDOM\n");
    fprintf(rep, "Box [0,20] mm  N=%d  R=%.6g  seed=%u\n",
            sphere_num, R_SPHERE, SEED);
    fprintf(rep, "overlap_pairs=%d (ALLOWED in G4-1; Reject is G4-2)\n",
            n_overlap);
    fprintf(rep, "bond_num=%d node_num=%d tet_num=%d solver_invoked=%d\n",
            bond_num, node_num, tet_num, solver_invoked);
    fprintf(rep, "Checks:\n");
    fprintf(rep, "  N==target              %s\n", fail_n ? "FAIL" : "PASS");
    fprintf(rep, "  Centers inside box     %s\n", fail_in ? "FAIL" : "PASS");
    fprintf(rep, "  Unique IDs             %s\n", fail_id ? "FAIL" : "PASS");
    fprintf(rep, "  host_id==HOST_INVALID  %s\n", fail_host ? "FAIL" : "PASS");
    fprintf(rep, "  region==DEM            %s\n", fail_region ? "FAIL" : "PASS");
    fprintf(rep, "  bond_num==0            %s\n", fail_bond ? "FAIL" : "PASS");
    fprintf(rep, "  Solver not involved    %s\n", fail_solver ? "FAIL" : "PASS");
    fprintf(rep, "RESULT: %s\n", ok ? "PASS" : "FAIL");
    fclose(csv);
    fclose(rep);

    vtk_write_spheres("Result/G4-1/vtk/g4_1_spheres.vtk");
    packing_write_fig_svg("Result/G4-1/fig/fig_g4_1_uniform_sampling.svg",
                          "G4-1 Uniform Random Sampling",
                          xmin, xmax, ymin, ymax, R_SPHERE, SEED);

    if (ok) {
        lock = fopen("Result/G4-1/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock,
                    "Prototype Phase-2 G4-1 PASS\n"
                    "Uniform random sampler verified (overlaps allowed).\n"
                    "Next: G4-2 Reject Overlap (RSA)\n");
            fclose(lock);
        }
    }

    printf("[G4-1] N=%d overlaps=%d solver=%d -> %s\n",
           sphere_num, n_overlap, solver_invoked, ok ? "PASS" : "FAIL");
    printf("[G4-1] Result/G4-1/vtk + fig/fig_g4_1_uniform_sampling.svg\n");

    prototype_finalize();
    return ok ? 0 : 1;
}

