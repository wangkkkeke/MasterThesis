/*
 * Phase-2 G2 — Brute-force Neighbor + Automatic Bond Generation
 *
 * Input:  same SC field as G1 (125 particles, 20 mm box, R=1 mm)
 * Algo:   O(N^2) i<j, dist <= rcut  (no Cell Linked List)
 * rcut:   face-neighbor only = lattice_spacing * 1.01
 * Output: Bond list + VTK (spheres + lines)
 * Solver: not invoked
 *
 * Result/G2/{vtk,curve,log}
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
#define TOL 1.0e-12

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\G2 mkdir Result\\G2");
    system("if not exist Result\\G2\\vtk mkdir Result\\G2\\vtk");
    system("if not exist Result\\G2\\curve mkdir Result\\G2\\curve");
    system("if not exist Result\\G2\\log mkdir Result\\G2\\log");
#else
    system("mkdir -p Result/G2/vtk Result/G2/curve Result/G2/log");
#endif
}

/* SC face bonds only (orthogonal nearest neighbors) */
static int theory_face_bond_count(int nx, int ny, int nz)
{
    return ny * nz * (nx - 1)
         + nx * nz * (ny - 1)
         + nx * ny * (nz - 1);
}

static int theory_bruteforce_count(double rcut)
{
    int i, j, n = 0;
    double dx, dy, dz, dist;

    for (i = 0; i < sphere_num; ++i) {
        for (j = i + 1; j < sphere_num; ++j) {
            dx = sphere_x[i] - sphere_x[j];
            dy = sphere_y[i] - sphere_y[j];
            dz = sphere_z[i] - sphere_z[j];
            dist = sqrt(dx * dx + dy * dy + dz * dz);
            if (dist <= rcut + TOL) {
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
    const double R = 0.001;
    const double mass = 1.0;
    const int solver_invoked = 0;
    const int cap_bond = 8192;

    double spacing, rcut;
    int expect_face, expect_bf;
    int b, j, a, c, lo, hi;
    int ok = 1;
    int fail_n = 0, fail_count = 0, fail_dup = 0, fail_self = 0;
    int fail_L0 = 0, fail_idx = 0, fail_active = 0, fail_solver = 0;
    double dx, dy, dz, L, err;
    FILE *csv, *rep, *lock;

    printf("[G2] Brute-force Neighbor + Automatic Bond Generation\n");
    ensure_dirs();

    if (prototype_initialize(4, 1, EXPECT_N + 8, cap_bond) != 0) {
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
    if (sphere_num != EXPECT_N) {
        fail_n = 1;
        ok = 0;
    }

    spacing = (xmax - xmin - 2.0 * R) / (double)(NX - 1);
    rcut = spacing * 1.01;
    proto_bond_rcut = rcut;
    proto_sphere_radius = R;

    expect_face = theory_face_bond_count(NX, NY, NZ);
    expect_bf = theory_bruteforce_count(rcut);

    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) {
        prototype_finalize();
        return 1;
    }

    /* ---- Acceptance ---- */
    if (solver_invoked != 0 || node_num != 0 || tet_num != 0) {
        fail_solver = 1;
        ok = 0;
    }
    if (bond_num != expect_face || bond_num != expect_bf) {
        fail_count = 1;
        ok = 0;
    }

    /* pair uniqueness: pack (min,max) into mark set via O(B^2) */
    for (b = 0; b < bond_num; ++b) {
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) {
            fail_idx = 1;
            ok = 0;
            continue;
        }
        if (a == c) {
            fail_self = 1;
            ok = 0;
        }
        if (bond_active[b] != BOND_ACTIVE) {
            fail_active = 1;
            ok = 0;
        }

        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        err = fabs(L - bond_L0[b]);
        if (err > TOL || fabs(bond_fn[b]) > TOL) {
            fail_L0 = 1;
            ok = 0;
        }

        for (j = b + 1; j < bond_num; ++j) {
            lo = bond_sphereA[j];
            hi = bond_sphereB[j];
            if ((a == lo && c == hi) || (a == hi && c == lo)) {
                fail_dup = 1;
                ok = 0;
            }
        }
    }

    csv = fopen("Result/G2/curve/bonds.csv", "w");
    rep = fopen("Result/G2/log/report.txt", "w");
    if (!csv || !rep) {
        prototype_finalize();
        return 1;
    }

    fprintf(csv, "bond_id,particle_i,particle_j,L0,L,active\n");
    for (b = 0; b < bond_num; ++b) {
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        fprintf(csv, "%d,%d,%d,%.12e,%.12e,%d\n",
                b, a, c, bond_L0[b], L, (int)bond_active[b]);
    }

    fprintf(rep, "Phase-2 G2 — Brute-force Neighbor + Automatic Bond Generation\n");
    fprintf(rep, "Particles N=%d  spacing=%.6g m  rcut=%.6g m\n",
            sphere_num, spacing, rcut);
    fprintf(rep, "expect_face=%d  expect_bruteforce=%d  bond_num=%d\n",
            expect_face, expect_bf, bond_num);
    fprintf(rep, "node_num=%d tet_num=%d solver_invoked=%d\n",
            node_num, tet_num, solver_invoked);
    fprintf(rep, "Checks:\n");
    fprintf(rep, "  Particle N==125          %s\n", fail_n ? "FAIL" : "PASS");
    fprintf(rep, "  Bond count correct       %s\n", fail_count ? "FAIL" : "PASS");
    fprintf(rep, "  No duplicate Bond        %s\n", fail_dup ? "FAIL" : "PASS");
    fprintf(rep, "  No self Bond             %s\n", fail_self ? "FAIL" : "PASS");
    fprintf(rep, "  Initial L==L0 (fn=0)     %s\n", fail_L0 ? "FAIL" : "PASS");
    fprintf(rep, "  Endpoints valid          %s\n", fail_idx ? "FAIL" : "PASS");
    fprintf(rep, "  All ACTIVE               %s\n", fail_active ? "FAIL" : "PASS");
    fprintf(rep, "  Solver not involved      %s\n", fail_solver ? "FAIL" : "PASS");
    fprintf(rep, "RESULT: %s\n", ok ? "PASS" : "FAIL");

    fclose(csv);
    fclose(rep);

    vtk_write_spheres("Result/G2/vtk/g2_spheres.vtk");
    vtk_write_bonds("Result/G2/vtk/g2_bonds.vtk");

    if (ok) {
        lock = fopen("Result/G2/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock,
                    "Prototype Phase-2 G2 PASS\n"
                    "Brute-force Neighbor + Bond Generation verified.\n"
                    "No Cell Linked List (deferred to G4).\n"
                    "Solver Core not invoked.\n"
                    "Next: G3 Structured DEM Test (Bond + Solver)\n");
            fclose(lock);
        }
    }

    printf("[G2] N=%d bonds=%d (expect %d) solver=%d -> %s\n",
           sphere_num, bond_num, expect_face, solver_invoked,
           ok ? "PASS" : "FAIL");
    printf("[G2] Result/G2/vtk/g2_spheres.vtk + g2_bonds.vtk\n");
    printf("[G2] Result/G2/curve/bonds.csv\n");

    prototype_finalize();
    return ok ? 0 : 1;
}

