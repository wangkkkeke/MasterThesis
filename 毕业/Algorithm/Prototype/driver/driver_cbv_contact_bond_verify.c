/*
 * Prototype V2 — CBV: Initial Contact Bonding Minimal Verification
 *
 * Purpose: verify the NEW bonding criterion
 *              surface_gap = dist(i,j) - (Ri + Rj)
 *              bond  <=>  surface_gap <= gap_tol
 *          BEFORE touching bond_search_neighbor.c / any Benchmark driver.
 *
 * This driver does NOT call bond_search_neighbor() (old rcut criterion).
 * It implements contact_bond_search() locally so the production Bond
 * Search code is left untouched until this check is confirmed PASS.
 *
 * Field: SC 5x5x5 (125 particles), same layout as G2.
 *
 * Case A (exact contact, gap=0):
 *   spacing == 2R  ->  surface_gap == 0 for face neighbors
 *   expect: bond_num == theory_face_bond_count (face-only, NO diagonals)
 *
 * Case B (sub-tolerance gap, floating-point noise):
 *   spacing == 2R + 0.1*gap_tol  ->  surface_gap ~ 0.1*gap_tol < gap_tol
 *   expect: same bond_num as Case A (tolerance absorbs the tiny gap)
 *
 * Case C (super-tolerance gap, real separation):
 *   spacing == 2R + 10*gap_tol   ->  surface_gap ~ 10*gap_tol > gap_tol
 *   expect: bond_num == 0 (nothing is in contact anymore)
 *
 * Output: Result/CBV/{vtk,curve,log}
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "proto_api.h"
#include "vtk_detail.h"

#define NX 5
#define NY 5
#define NZ 5
#define EXPECT_N (NX * NY * NZ)
#define R 0.001
#define GAP_TOL 1.0e-6 /* numerical tolerance placeholder; not a frozen value */

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\CBV mkdir Result\\CBV");
    system("if not exist Result\\CBV\\vtk mkdir Result\\CBV\\vtk");
    system("if not exist Result\\CBV\\curve mkdir Result\\CBV\\curve");
    system("if not exist Result\\CBV\\log mkdir Result\\CBV\\log");
#else
    system("mkdir -p Result/CBV/vtk Result/CBV/curve Result/CBV/log");
#endif
}

/* SC face bonds only (orthogonal nearest neighbors) — same as G2 */
static int theory_face_bond_count(int nx, int ny, int nz)
{
    return ny * nz * (nx - 1)
         + nx * nz * (ny - 1)
         + nx * ny * (nz - 1);
}

/*
 * Local reimplementation of the NEW criterion. Deliberately kept OUT of
 * bond/bond_search_neighbor.c until this minimal check passes.
 *
 *   contact  <=>  surface_gap = dist(i,j) - (Ri + Rj) <= gap_tol
 *
 * No rcut is used as a theoretical criterion here; O(N^2) is acceptable
 * for this 125-particle check (search-radius pre-filter is an
 * Infrastructure-stage optimization, not part of this verification).
 */
static int contact_bond_search(double gap_tol, int cap_bond, int *out_count)
{
    int i, j, count = 0;
    double dx, dy, dz, dist, gap;

    for (i = 0; i < sphere_num; ++i) {
        for (j = i + 1; j < sphere_num; ++j) {
            dx = sphere_x[i] - sphere_x[j];
            dy = sphere_y[i] - sphere_y[j];
            dz = sphere_z[i] - sphere_z[j];
            dist = sqrt(dx * dx + dy * dy + dz * dz);
            gap = dist - (sphere_radius[i] + sphere_radius[j]);
            if (gap <= gap_tol) {
                if (count >= cap_bond) {
                    fprintf(stderr, "[CBV] contact_bond_search overflow cap=%d\n", cap_bond);
                    return -1;
                }
                bond_sphereA[count] = i;
                bond_sphereB[count] = j;
                bond_kn[count] = 1.0e3;
                bond_ks[count] = 0.0;
                bond_active[count] = BOND_ACTIVE;
                count++;
            }
        }
    }
    bond_num = count;
    *out_count = count;
    return 0;
}

/* count bonds whose endpoints are NOT axis-aligned face neighbors */
static int count_diagonal_bonds(void)
{
    int b, a, c, diag = 0;
    double dx, dy, dz, adx, ady, adz;

    for (b = 0; b < bond_num; ++b) {
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        adx = fabs(dx);
        ady = fabs(dy);
        adz = fabs(dz);
        /* face neighbor: exactly one axis has |delta| > tol, other two ~ 0 */
        {
            int nz_axes = (adx > 1.0e-9) + (ady > 1.0e-9) + (adz > 1.0e-9);
            if (nz_axes != 1) diag++;
        }
    }
    return diag;
}

static int run_case(const char *name, double spacing, double gap_tol,
                    int expect_bond_num, int expect_zero_diag,
                    FILE *rep, int *case_ok)
{
    double xmin = 0.0, ymin = 0.0, zmin = 0.0;
    double xmax, ymax, zmax;
    int count = 0;
    int diag;
    int ok = 1;

    xmax = spacing * (NX - 1) + 2.0 * R;
    ymax = spacing * (NY - 1) + 2.0 * R;
    zmax = spacing * (NZ - 1) + 2.0 * R;

    sphere_num = 0;
    bond_num = 0;
    if (sphere_generate_structured_box(xmin, ymin, zmin, xmax, ymax, zmax,
                                       R, 1.0, NX, NY, NZ) != 0) {
        fprintf(rep, "[%s] sphere_generate_structured_box FAILED\n", name);
        *case_ok = 0;
        return -1;
    }
    if (sphere_num != EXPECT_N) {
        fprintf(rep, "[%s] particle count mismatch: %d != %d\n", name, sphere_num, EXPECT_N);
        ok = 0;
    }

    if (contact_bond_search(gap_tol, proto_cap_bond, &count) != 0) {
        fprintf(rep, "[%s] contact_bond_search FAILED\n", name);
        *case_ok = 0;
        return -1;
    }
    if (bond_create() != 0) {
        fprintf(rep, "[%s] bond_create FAILED\n", name);
        *case_ok = 0;
        return -1;
    }

    diag = count_diagonal_bonds();

    fprintf(rep, "[%s] spacing=%.12g gap_tol=%.3e bond_num=%d (expect %d) diag=%d (expect %s)\n",
            name, spacing, gap_tol, bond_num, expect_bond_num,
            diag, expect_zero_diag ? "0" : ">=0, not checked");

    if (bond_num != expect_bond_num) {
        fprintf(rep, "[%s] FAIL: bond_num mismatch\n", name);
        ok = 0;
    }
    if (expect_zero_diag && diag != 0) {
        fprintf(rep, "[%s] FAIL: diagonal bonds present (should be 0)\n", name);
        ok = 0;
    }

    fprintf(rep, "[%s] RESULT: %s\n\n", name, ok ? "PASS" : "FAIL");
    *case_ok = ok;
    return 0;
}

int main(void)
{
    const int cap_bond = 8192;
    int expect_face;
    int okA = 0, okB = 0, okC = 0;
    int ok;
    FILE *rep, *csv, *lock;
    int b, a, c;
    double dx, dy, dz, L;

    printf("[CBV] Prototype V2 - Initial Contact Bonding Minimal Verification\n");
    ensure_dirs();

    if (prototype_initialize(4, 1, EXPECT_N + 8, cap_bond) != 0) {
        return 1;
    }
    node_num = 0;
    tet_num = 0;
    proto_sphere_radius = R;

    expect_face = theory_face_bond_count(NX, NY, NZ);

    rep = fopen("Result/CBV/log/report.txt", "w");
    if (!rep) {
        prototype_finalize();
        return 1;
    }
    fprintf(rep, "Prototype V2 - CBV: Initial Contact Bonding Minimal Verification\n");
    fprintf(rep, "Criterion: surface_gap = dist(i,j) - (Ri+Rj) <= gap_tol\n");
    fprintf(rep, "Field: SC %dx%dx%d (N=%d), R=%.6g, GAP_TOL=%.3e (placeholder, not frozen)\n\n",
            NX, NY, NZ, EXPECT_N, R, GAP_TOL);
    fprintf(rep, "theory_face_bond_count = %d\n\n", expect_face);

    /* Case A: exact contact, gap = 0 */
    run_case("CaseA_exact_contact", 2.0 * R, GAP_TOL, expect_face, 1, rep, &okA);

    /* Case B: sub-tolerance gap (floating-point noise) -> must still bond */
    run_case("CaseB_subtolerance_gap", 2.0 * R + 0.1 * GAP_TOL, GAP_TOL, expect_face, 1, rep, &okB);

    /* Case C: super-tolerance gap (real separation) -> must NOT bond */
    run_case("CaseC_supertolerance_gap", 2.0 * R + 10.0 * GAP_TOL, GAP_TOL, 0, 0, rep, &okC);

    ok = okA && okB && okC;
    fprintf(rep, "OVERALL RESULT: %s\n", ok ? "PASS" : "FAIL");

    /* Dump last state (Case C, zero bonds) is not useful visually;
       re-run Case A once more so VTK/CSV reflect the exact-contact topology. */
    {
        int dummy_count = 0;
        double xmin = 0.0, ymin = 0.0, zmin = 0.0;
        double xmax = 2.0 * R * (NX - 1) + 2.0 * R;
        double ymax = 2.0 * R * (NY - 1) + 2.0 * R;
        double zmax = 2.0 * R * (NZ - 1) + 2.0 * R;
        sphere_num = 0;
        bond_num = 0;
        sphere_generate_structured_box(xmin, ymin, zmin, xmax, ymax, zmax,
                                       R, 1.0, NX, NY, NZ);
        contact_bond_search(GAP_TOL, cap_bond, &dummy_count);
        bond_create();
    }

    csv = fopen("Result/CBV/curve/bonds.csv", "w");
    if (csv) {
        fprintf(csv, "bond_id,particle_i,particle_j,L0,L\n");
        for (b = 0; b < bond_num; ++b) {
            a = bond_sphereA[b];
            c = bond_sphereB[b];
            dx = sphere_x[a] - sphere_x[c];
            dy = sphere_y[a] - sphere_y[c];
            dz = sphere_z[a] - sphere_z[c];
            L = sqrt(dx * dx + dy * dy + dz * dz);
            fprintf(csv, "%d,%d,%d,%.12e,%.12e\n", b, a, c, bond_L0[b], L);
        }
        fclose(csv);
    }

    vtk_write_spheres("Result/CBV/vtk/cbv_spheres.vtk");
    vtk_write_bonds("Result/CBV/vtk/cbv_bonds.vtk");

    if (ok) {
        lock = fopen("Result/CBV/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock,
                    "Prototype V2 CBV PASS\n"
                    "Initial Contact Bonding criterion (surface_gap <= gap_tol) verified:\n"
                    "  - exact contact -> face bonds only, no diagonals\n"
                    "  - sub-tolerance gap -> still bonded (fp-noise absorption)\n"
                    "  - super-tolerance gap -> zero bonds (real separation)\n"
                    "bond_search_neighbor.c NOT modified yet.\n"
                    "Next: migrate criterion into bond_search_neighbor.c,\n"
                    "      remove B1R/B1 1.42*spacing diagonal special-case,\n"
                    "      re-verify B1R / B2 / B2+ / B3.\n");
            fclose(lock);
        }
    }

    fclose(rep);

    printf("[CBV] CaseA=%s CaseB=%s CaseC=%s -> OVERALL %s\n",
           okA ? "PASS" : "FAIL", okB ? "PASS" : "FAIL", okC ? "PASS" : "FAIL",
           ok ? "PASS" : "FAIL");
    printf("[CBV] Result/CBV/log/report.txt\n");
    printf("[CBV] Result/CBV/vtk/cbv_spheres.vtk + cbv_bonds.vtk\n");

    prototype_finalize();
    return ok ? 0 : 1;
}
