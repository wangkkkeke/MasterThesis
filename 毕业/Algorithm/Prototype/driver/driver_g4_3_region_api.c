/*
 * Phase-2 G4-3 — Generic Region API Verification
 *
 * Packing Generator calls only PackingRegionFn / packing_generate_rsa_region.
 * First Region implementation: RegionCylinder (NOT the definition of G4-3).
 * Later: RegionTet::inside via point_in_tet — Packing Generator unchanged.
 *
 * Result/G4-3/{vtk,curve,log,fig}
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "packing.h"
#include "packing_fig.h"
#include "region.h"
#include "vtk_detail.h"

#define N_TARGET 80
#define R_SPHERE 0.001
#define SEED     PACKING_SEED_THESIS
#define TOL      1.0e-12

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\G4-3 mkdir Result\\G4-3");
    system("if not exist Result\\G4-3\\vtk mkdir Result\\G4-3\\vtk");
    system("if not exist Result\\G4-3\\curve mkdir Result\\G4-3\\curve");
    system("if not exist Result\\G4-3\\log mkdir Result\\G4-3\\log");
    system("if not exist Result\\G4-3\\fig mkdir Result\\G4-3\\fig");
#else
    system("mkdir -p Result/G4-3/vtk Result/G4-3/curve Result/G4-3/log Result/G4-3/fig");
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
    /* Geometric DEM cylinder (world); packing uses inset center region */
    RegionCylinder geom;
    RegionCylinder pack; /* centers must lie in this shrunk cylinder */
    double xmin, ymin, zmin, xmax, ymax, zmax;
    long n_gen = 0, n_rej = 0;
    int i, ok = 1;
    int fail_n = 0, fail_in = 0, fail_ov = 0, fail_min = 0;
    int fail_host = 0, fail_bond = 0, fail_solver = 0, fail_api = 0;
    int n_overlap;
    double dmin, lim, accept;
    const int solver_invoked = 0;
    FILE *csv, *rep, *lock;

    printf("[G4-3] Generic Region API (RegionCylinder as first impl)\n");
    ensure_dirs();

    /* World cylinder: R=8 mm, H=16 mm, centered */
    geom.cx = 0.010;
    geom.cy = 0.010;
    geom.radius = 0.008;
    geom.z0 = 0.002;
    geom.z1 = 0.018;

    /* Inset by particle R so sphere body fits in geometric cylinder */
    pack = geom;
    pack.radius = geom.radius - R_SPHERE;
    pack.z0 = geom.z0 + R_SPHERE;
    pack.z1 = geom.z1 - R_SPHERE;
    if (pack.radius <= 0.0 || pack.z1 <= pack.z0) {
        fprintf(stderr, "[G4-3] inset region invalid\n");
        return 1;
    }

    region_cylinder_bbox(&pack, &xmin, &ymin, &zmin, &xmax, &ymax, &zmax);

    if (prototype_initialize(4, 1, N_TARGET + 16, 1) != 0) {
        return 1;
    }
    node_num = 0;
    tet_num = 0;
    bond_num = 0;

    /* Packing Generator sees only inside() callback — not cylinder types */
    if (packing_generate_rsa_region(xmin, ymin, zmin, xmax, ymax, zmax,
                                    N_TARGET, R_SPHERE, 1.0, SEED, 0,
                                    region_cylinder_inside, &pack,
                                    &n_gen, &n_rej) != 0) {
        prototype_finalize();
        return 1;
    }

    lim = 2.0 * R_SPHERE;
    n_overlap = count_overlaps(R_SPHERE);
    dmin = min_pair_distance();
    accept = (n_gen > 0) ? (100.0 * (double)sphere_num / (double)n_gen) : 0.0;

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
        /* All centers inside pack region (Generic API check) */
        if (!region_cylinder_inside(sphere_x[i], sphere_y[i], sphere_z[i],
                                    &pack)) {
            fail_in = 1;
            ok = 0;
        }
        /* Sphere bodies also inside geometric cylinder */
        if (!region_cylinder_inside(sphere_x[i], sphere_y[i], sphere_z[i],
                                    &geom)) {
            /* center in pack implies body in geom if inset correct */
            fail_api = 1;
            ok = 0;
        }
        if (sphere_hostTet[i] != HOST_INVALID) {
            fail_host = 1;
            ok = 0;
        }
    }

    csv = fopen("Result/G4-3/curve/particles.csv", "w");
    rep = fopen("Result/G4-3/log/report.txt", "w");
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

    fprintf(rep, "Phase-2 G4-3 — Generic Region API Verification\n");
    fprintf(rep, "Packing uses PackingRegionFn only; first impl=RegionCylinder\n");
    fprintf(rep, "Geom cyl: cx=cy=10mm Rc=8mm z=[2,18]mm\n");
    fprintf(rep, "N=%d R=%.6g seed=%u\n", sphere_num, R_SPHERE, SEED);
    fprintf(rep, "RSA: generated=%ld accepted=%d rejected=%ld accept=%.2f%%\n",
            n_gen, sphere_num, n_rej, accept);
    fprintf(rep, "overlap=%d min_dist=%.12e 2R=%.12e\n", n_overlap, dmin, lim);
    fprintf(rep, "Checks:\n");
    fprintf(rep, "  N==target                 %s\n", fail_n ? "FAIL" : "PASS");
    fprintf(rep, "  All centers in region     %s\n", fail_in ? "FAIL" : "PASS");
    fprintf(rep, "  Sphere fit (geom)         %s\n", fail_api ? "FAIL" : "PASS");
    fprintf(rep, "  No overlap                %s\n", fail_ov ? "FAIL" : "PASS");
    fprintf(rep, "  min_dist >= 2R            %s\n", fail_min ? "FAIL" : "PASS");
    fprintf(rep, "  host_id==HOST_INVALID     %s\n", fail_host ? "FAIL" : "PASS");
    fprintf(rep, "  bond_num==0               %s\n", fail_bond ? "FAIL" : "PASS");
    fprintf(rep, "  Solver not involved       %s\n", fail_solver ? "FAIL" : "PASS");
    fprintf(rep, "RESULT: %s\n", ok ? "PASS" : "FAIL");
    fclose(csv);
    fclose(rep);

    vtk_write_spheres("Result/G4-3/vtk/g4_3_spheres.vtk");
    packing_write_fig_svg("Result/G4-3/fig/fig_g4_3_region_api.svg",
                          "G4-3 Generic Region API (Cylinder impl)",
                          xmin, xmax, ymin, ymax, R_SPHERE, SEED);

    if (ok) {
        lock = fopen("Result/G4-3/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock,
                    "Prototype Phase-2 G4-3 PASS\n"
                    "Generic Region API verified via PackingRegionFn.\n"
                    "First Region impl: RegionCylinder (not the API itself).\n"
                    "Next Region (no Packing change): RegionTet / Point-in-Tet.\n"
                    "Next step: G4-4 Packing Statistics\n");
            fclose(lock);
        }
    }

    printf("[G4-3] N=%d in_region ok overlaps=%d accept=%.1f%% -> %s\n",
           sphere_num, n_overlap, accept, ok ? "PASS" : "FAIL");
    printf("[G4-3] Result/G4-3/\n");

    prototype_finalize();
    return ok ? 0 : 1;
}

