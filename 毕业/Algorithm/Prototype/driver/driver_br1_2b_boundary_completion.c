/*
 * BR1.2 Phase B -- Boundary Completion Audit
 *
 * Acceptance indicators (per spec): min boundary gap before/after
 * completion, and number of inserted boundary spheres, for both the top
 * and bottom analytical walls. Diagnostic-only, no PASS/FAIL threshold
 * yet -- BR1 itself (with the completed boundary) is the real test.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "mesh_import.h"
#include "contact_wall.h"
#include "dem_boundary_completion.h"

#define RD          0.050
#define SPACING     0.005
#define BAND_HALF   0.0125
#define SPH_BUFFER  (2.0 * SPACING)
#define SPH_X_HALF  (BAND_HALF + SPH_BUFFER)
#define THETA_C_DEG 25.0

static const int FEM_PHYSICAL_IDS[2] = {1, 3};

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\BR1_2 mkdir Result\\BR1_2");
    system("if not exist Result\\BR1_2\\log mkdir Result\\BR1_2\\log");
#else
    system("mkdir -p Result/BR1_2/log");
#endif
}

static int uf_find(int *parent, int i)
{
    while (parent[i] != i) { parent[i] = parent[parent[i]]; i = parent[i]; }
    return i;
}
static void uf_union(int *parent, int *size, int a, int b)
{
    int ra = uf_find(parent, a), rb = uf_find(parent, b);
    if (ra == rb) return;
    if (size[ra] < size[rb]) { int t = ra; ra = rb; rb = t; }
    parent[rb] = ra; size[ra] += size[rb];
}

static int gen_strip_spheres(double Rd, double R, double sp, double mass)
{
    int N = (int)(Rd / sp);
    int Nx = (int)(SPH_X_HALF / sp) + 1;
    int dimx = 2 * Nx + 1, dimy = 2 * N + 1;
    int total = dimx * dimy;
    double margin2 = (Rd - R) * (Rd - R);
    int *included, *parent, *csize;
    int ix, iy, idx, count = 0;
    int best_root = -1, best_size = 0;

    included = (int *)calloc((size_t)total, sizeof(int));
    parent = (int *)malloc(sizeof(int) * (size_t)total);
    csize = (int *)malloc(sizeof(int) * (size_t)total);
    if (!included || !parent || !csize) { free(included); free(parent); free(csize); return -1; }

    for (ix = 0; ix < dimx; ++ix) {
        double x = (double)(ix - Nx) * sp;
        for (iy = 0; iy < dimy; ++iy) {
            double y = (double)(iy - N) * sp;
            idx = ix * dimy + iy;
            included[idx] = (fabs(x) <= SPH_X_HALF + 1.0e-9 && x * x + y * y <= margin2) ? 1 : 0;
            parent[idx] = idx; csize[idx] = 1;
        }
    }
    for (ix = 0; ix < dimx; ++ix) {
        for (iy = 0; iy < dimy; ++iy) {
            idx = ix * dimy + iy;
            if (!included[idx]) continue;
            if (ix + 1 < dimx) { int idx2 = (ix + 1) * dimy + iy; if (included[idx2]) uf_union(parent, csize, idx, idx2); }
            if (iy + 1 < dimy) { int idx2 = ix * dimy + (iy + 1); if (included[idx2]) uf_union(parent, csize, idx, idx2); }
        }
    }
    for (idx = 0; idx < total; ++idx) {
        int r;
        if (!included[idx]) continue;
        r = uf_find(parent, idx);
        if (csize[r] > best_size) { best_size = csize[r]; best_root = r; }
    }
    for (ix = 0; ix < dimx; ++ix) {
        double x = (double)(ix - Nx) * sp;
        for (iy = 0; iy < dimy; ++iy) {
            double y = (double)(iy - N) * sp;
            idx = ix * dimy + iy;
            if (!included[idx] || uf_find(parent, idx) != best_root) continue;
            if (count >= proto_cap_sphere) { sphere_num = count; free(included); free(parent); free(csize); return -1; }
            sphere_x[count] = x; sphere_y[count] = y; sphere_z[count] = 0.0;
            sphere_vx[count] = sphere_vy[count] = sphere_vz[count] = 0.0;
            sphere_ax[count] = sphere_ay[count] = sphere_az[count] = 0.0;
            sphere_fx[count] = sphere_fy[count] = sphere_fz[count] = 0.0;
            sphere_radius[count] = R;
            sphere_mass[count] = mass;
            sphere_motion_mode[count] = MOTION_UNSET;
            sphere_region[count] = REGION_UNSET;
            sphere_hostTet[count] = HOST_INVALID;
            sphere_N1[count] = sphere_N2[count] = 0.0;
            sphere_N3[count] = sphere_N4[count] = 0.0;
            count++;
        }
    }
    sphere_num = count;
    free(included); free(parent); free(csize);
    return 0;
}

static double disc_profile(double x, double z, void *ctx)
{
    double sign = *(double *)ctx;
    double val = RD * RD - x * x;
    (void)z;
    if (val < 0.0) val = 0.0;
    return sign * sqrt(val);
}

int main(void)
{
    const double R = 0.5 * SPACING;
    const double mass = 2000.0 * SPACING * SPACING * SPACING;
    const double x_half = RD * sin(THETA_C_DEG * 3.14159265358979323846 / 180.0);
    const double sign_pos = 1.0, sign_neg = -1.0;
    const double skip_gap_tol = 1.0e-6 * R;
    double min_top_before, min_bot_before, min_top_after, min_bot_after;
    int added_top = 0, added_bot = 0;
    int n_before;
    FILE *rep;

    printf("[BR1.2-B] Boundary Completion Audit\n");
    ensure_dirs();

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0) return 1;
    if (mesh_import_gmsh("gmsh/brazilian/disk_br1.msh", FEM_PHYSICAL_IDS, 2, NULL) != 0) {
        printf("[BR1.2-B] mesh_import_gmsh FAILED\n");
        return 1;
    }

    proto_sphere_radius = R;
    proto_pack_spacing = SPACING;
    proto_sphere_mass = mass;

    if (gen_strip_spheres(RD, R, SPACING, mass) != 0) return 1;
    n_before = sphere_num;

    min_top_before = dem_boundary_min_gap(disc_profile, (void *)&sign_pos, -1, -x_half, x_half);
    min_bot_before = dem_boundary_min_gap(disc_profile, (void *)&sign_neg, +1, -x_half, x_half);

    if (dem_boundary_complete(disc_profile, (void *)&sign_pos, -1, -x_half, x_half,
                               0.5 * SPACING, R, mass, skip_gap_tol, &added_top) != 0) {
        printf("[BR1.2-B] dem_boundary_complete(top) FAILED (capacity?)\n");
        return 1;
    }
    if (dem_boundary_complete(disc_profile, (void *)&sign_neg, +1, -x_half, x_half,
                               0.5 * SPACING, R, mass, skip_gap_tol, &added_bot) != 0) {
        printf("[BR1.2-B] dem_boundary_complete(bottom) FAILED (capacity?)\n");
        return 1;
    }

    min_top_after = dem_boundary_min_gap(disc_profile, (void *)&sign_pos, -1, -x_half, x_half);
    min_bot_after = dem_boundary_min_gap(disc_profile, (void *)&sign_neg, +1, -x_half, x_half);

    /* Now run the normal downstream pipeline (Host Search -> Classify ->
     * Bond Search) to confirm the newly-inserted spheres integrate with
     * zero special-casing, exactly as designed. */
    if (sphere_find_host_tet() != 0) return 1;
    sphere_classify();
    proto_bond_rcut = SPACING * 1.42;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * R;
    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) return 1;

    rep = fopen("Result/BR1_2/log/report_boundary_completion.txt", "w");
    if (!rep) return 1;
    fprintf(rep, "BR1.2 Phase B -- Boundary Completion Audit\n\n");
    fprintf(rep, "spheres before completion : %d\n", n_before);
    fprintf(rep, "spheres after  completion : %d\n", sphere_num);
    fprintf(rep, "\n== Top wall ==\n");
    fprintf(rep, "  min gap before : %.6e m\n", min_top_before);
    fprintf(rep, "  min gap after  : %.6e m\n", min_top_after);
    fprintf(rep, "  spheres added  : %d\n", added_top);
    fprintf(rep, "\n== Bottom wall ==\n");
    fprintf(rep, "  min gap before : %.6e m\n", min_bot_before);
    fprintf(rep, "  min gap after  : %.6e m\n", min_bot_after);
    fprintf(rep, "  spheres added  : %d\n", added_bot);
    fprintf(rep, "\n== Downstream pipeline sanity (no special-casing needed) ==\n");
    fprintf(rep, "  find_host_tet + classify + bond_search ran without modification\n");
    fprintf(rep, "  bond_num after re-search : %d\n", bond_num);
    fclose(rep);

    printf("[BR1.2-B] top: min_gap %.4e -> %.4e (added %d)\n", min_top_before, min_top_after, added_top);
    printf("[BR1.2-B] bot: min_gap %.4e -> %.4e (added %d)\n", min_bot_before, min_bot_after, added_bot);
    printf("[BR1.2-B] bond_num after re-search = %d\n", bond_num);
    printf("[BR1.2-B] done -- Result/BR1_2/log/report_boundary_completion.txt\n");

    prototype_finalize();
    return 0;
}
