/*
 * Phase-2 G4-2 — Reject Overlap (classic RSA)
 *
 * while (N < target): sample uniform; if dist <= 2R reject; else accept.
 * No makeup / local fix / relaxation. Solver not invoked.
 *
 * Result/G4-2/{vtk,curve,log,fig}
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
#define TOL      1.0e-12

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\G4-2 mkdir Result\\G4-2");
    system("if not exist Result\\G4-2\\vtk mkdir Result\\G4-2\\vtk");
    system("if not exist Result\\G4-2\\curve mkdir Result\\G4-2\\curve");
    system("if not exist Result\\G4-2\\log mkdir Result\\G4-2\\log");
    system("if not exist Result\\G4-2\\fig mkdir Result\\G4-2\\fig");
#else
    system("mkdir -p Result/G4-2/vtk Result/G4-2/curve Result/G4-2/log Result/G4-2/fig");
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

static double min_pair_distance(void)
{
    int i, j;
    double dx, dy, dz, d, m = 1.0e300;

    if (sphere_num < 2) {
        return 0.0;
    }
    for (i = 0; i < sphere_num; ++i) {
        for (j = i + 1; j < sphere_num; ++j) {
            dx = sphere_x[i] - sphere_x[j];
            dy = sphere_y[i] - sphere_y[j];
            dz = sphere_z[i] - sphere_z[j];
            d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d < m) {
                m = d;
            }
        }
    }
    return m;
}

int main(void)
{
    const double xmin = 0.0, ymin = 0.0, zmin = 0.0;
    const double xmax = 0.020, ymax = 0.020, zmax = 0.020;
    const int solver_invoked = 0;
    int i, ok = 1;
    int fail_n = 0, fail_in = 0, fail_ov = 0, fail_min = 0;
    int fail_host = 0, fail_bond = 0, fail_solver = 0;
    int n_overlap;
    double dmin, lim;
    FILE *csv, *rep, *lock;

    printf("[G4-2] RSA Reject Overlap (PackingGenerator)\n");
    ensure_dirs();

    if (prototype_initialize(4, 1, N_TARGET + 16, 1) != 0) {
        return 1;
    }
    node_num = 0;
    tet_num = 0;
    bond_num = 0;

    if (packing_generate(PACKING_RSA,
                         xmin, ymin, zmin, xmax, ymax, zmax,
                         N_TARGET, 0, R_SPHERE, 1.0, SEED) != 0) {
        prototype_finalize();
        return 1;
    }

    lim = 2.0 * R_SPHERE;
    n_overlap = count_overlaps(R_SPHERE);
    dmin = min_pair_distance();

    if (sphere_num != N_TARGET) {
        fail_n = 1;
        ok = 0;
    }
    if (n_overlap != 0) {
        fail_ov = 1;
        ok = 0;
    }
    if (dmin < lim - TOL) {
        fail_min = 1;
        ok = 0;
    }
    if (bond_num != 0) {
        fail_bond = 1;
        ok = 0;
    }
    if (solver_invoked || node_num != 0 || tet_num != 0) {
        fail_solver = 1;
        ok = 0;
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
    }

    csv = fopen("Result/G4-2/curve/particles.csv", "w");
    rep = fopen("Result/G4-2/log/report.txt", "w");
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

    fprintf(rep, "Phase-2 G4-2 — RSA Reject Overlap\n");
    fprintf(rep, "PackingGenerator method=RSA\n");
    fprintf(rep, "Box [0,20] mm  N=%d  R=%.6g  seed=%u\n",
            sphere_num, R_SPHERE, SEED);
    fprintf(rep, "overlap_pairs=%d  min_dist=%.12e  2R=%.12e\n",
            n_overlap, dmin, lim);
    fprintf(rep, "bond_num=%d solver_invoked=%d\n", bond_num, solver_invoked);
    fprintf(rep, "Checks:\n");
    fprintf(rep, "  N==target              %s\n", fail_n ? "FAIL" : "PASS");
    fprintf(rep, "  Centers inside box     %s\n", fail_in ? "FAIL" : "PASS");
    fprintf(rep, "  No overlap             %s\n", fail_ov ? "FAIL" : "PASS");
    fprintf(rep, "  min_dist >= 2R         %s\n", fail_min ? "FAIL" : "PASS");
    fprintf(rep, "  host_id==HOST_INVALID  %s\n", fail_host ? "FAIL" : "PASS");
    fprintf(rep, "  bond_num==0            %s\n", fail_bond ? "FAIL" : "PASS");
    fprintf(rep, "  Solver not involved    %s\n", fail_solver ? "FAIL" : "PASS");
    fprintf(rep, "RESULT: %s\n", ok ? "PASS" : "FAIL");
    fclose(csv);
    fclose(rep);

    vtk_write_spheres("Result/G4-2/vtk/g4_2_spheres.vtk");
    packing_write_fig_svg("Result/G4-2/fig/fig_g4_2_rsa.svg",
                          "G4-2 RSA Reject Overlap",
                          xmin, xmax, ymin, ymax, R_SPHERE, SEED);

    if (ok) {
        lock = fopen("Result/G4-2/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock,
                    "Prototype Phase-2 G4-2 PASS (FROZEN)\n"
                    "RSA reject-overlap verified (min_dist >= 2R).\n"
                    "Seed=20260714 fixed for reproducibility.\n"
                    "Next: G4-3 Arbitrary Region Clipping\n");
            fclose(lock);
        }
    }

    printf("[G4-2] N=%d overlaps=%d min_d=%.6g (2R=%.6g) -> %s\n",
           sphere_num, n_overlap, dmin, lim, ok ? "PASS" : "FAIL");
    printf("[G4-2] Result/G4-2/\n");

    prototype_finalize();
    return ok ? 0 : 1;
}

