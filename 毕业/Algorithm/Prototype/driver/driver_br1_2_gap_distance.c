/*
 * BR1.2 Phase A -- Wall Gap Distance Audit (static, t=0, no time stepping)
 *
 * Single question: how far are the DEM Free spheres actually sitting from
 * the analytical wall profile at t=0, BEFORE deciding what gap_tol should
 * be? This must be measured, not assumed -- per user instruction, do NOT
 * pick a gap_tol before this number is known.
 *
 * For every FREE sphere within each wall's [x_lo,x_hi] band, computes the
 * unsigned gap (distance from the sphere's near surface to the wall's
 * reference profile, at the wall's t=0 position, i.e. before any ramp
 * offset is applied): gap_top = wall_top_y(x,z) - (y+R), gap_bot = (y-R)
 * - wall_bot_y(x,z). Reports min/mean/max and a histogram.
 *
 * This is diagnostic-only: it does not touch gap_tol, does not run any
 * dynamics, and produces no PASS/FAIL. Output: Result/BR1_2/log/report.txt
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "fem_setup.h"
#include "mesh_import.h"
#include "contact_wall.h"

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

/* histogram bin edges (m), gaps are always >= 0 here (spheres are inside disc) */
static const double BIN_EDGES[] = {
    0.0, 1e-9, 5e-9, 1e-8, 5e-8, 1e-7, 5e-7, 1e-6, 5e-6, 1e-5, 5e-5, 1e-4, 5e-4, 1e300
};
#define NBINS ((int)(sizeof(BIN_EDGES) / sizeof(BIN_EDGES[0])) - 1)

static void histogram_report(FILE *rep, const char *label, double *vals, int n)
{
    int i, b;
    double vmin = 1e300, vmax = -1e300, vsum = 0.0;
    int counts[NBINS];
    memset(counts, 0, sizeof(counts));

    for (i = 0; i < n; ++i) {
        double v = vals[i];
        if (v < vmin) vmin = v;
        if (v > vmax) vmax = v;
        vsum += v;
        for (b = 0; b < NBINS; ++b) {
            if (v >= BIN_EDGES[b] && v < BIN_EDGES[b + 1]) { counts[b]++; break; }
        }
    }
    fprintf(rep, "\n== %s (n=%d) ==\n", label, n);
    if (n == 0) { fprintf(rep, "  (no spheres in this wall's x_lo..x_hi band)\n"); return; }
    fprintf(rep, "  min    = %.6e m\n", vmin);
    fprintf(rep, "  mean   = %.6e m\n", vsum / n);
    fprintf(rep, "  max    = %.6e m\n", vmax);
    fprintf(rep, "  (sphere radius R = %.6e m, for reference)\n", 0.5 * SPACING);
    fprintf(rep, "  histogram (gap range [m) : count):\n");
    for (b = 0; b < NBINS; ++b) {
        fprintf(rep, "    [%.1e, %.1e) : %d\n", BIN_EDGES[b], BIN_EDGES[b + 1], counts[b]);
    }
    printf("  %s: min=%.6e mean=%.6e max=%.6e (n=%d)\n", label, vmin, vsum / n, vmax, n);
}

int main(void)
{
    const double R = 0.5 * SPACING;
    const double mass = 2000.0 * SPACING * SPACING * SPACING;
    const double x_half = RD * sin(THETA_C_DEG * 3.14159265358979323846 / 180.0);
    const double sign_pos = 1.0, sign_neg = -1.0;
    int i, n_top = 0, n_bot = 0;
    double *gap_top, *gap_bot;
    FILE *rep;

    printf("[BR1.2-A] Wall Gap Distance Audit (static, t=0)\n");
    ensure_dirs();

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0) return 1;
    if (mesh_import_gmsh("gmsh/brazilian/disk_br1.msh", FEM_PHYSICAL_IDS, 2, NULL) != 0) {
        printf("[BR1.2-A] mesh_import_gmsh FAILED\n");
        return 1;
    }

    proto_sphere_radius = R;
    proto_pack_spacing = SPACING;
    proto_bond_rcut = SPACING * 1.42;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * R;
    proto_sphere_mass = mass;

    if (gen_strip_spheres(RD, R, SPACING, mass) != 0) return 1;
    if (sphere_find_host_tet() != 0) return 1;
    sphere_classify();

    gap_top = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    gap_bot = (double *)malloc(sizeof(double) * (size_t)sphere_num);

    for (i = 0; i < sphere_num; ++i) {
        double x, y, z, wall_top, wall_bot;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        x = sphere_x[i]; y = sphere_y[i]; z = sphere_z[i];

        if (x >= -x_half && x <= x_half) {
            wall_top = disc_profile(x, z, (void *)&sign_pos);
            gap_top[n_top++] = wall_top - (y + R);
            wall_bot = disc_profile(x, z, (void *)&sign_neg);
            gap_bot[n_bot++] = (y - R) - wall_bot;
        }
    }

    rep = fopen("Result/BR1_2/log/report.txt", "w");
    if (!rep) return 1;
    fprintf(rep, "BR1.2 Phase A -- Wall Gap Distance Audit (static, t=0)\n");
    fprintf(rep, "sphere_num=%d (free spheres within top/bottom x_lo..x_hi band: top n=%d bot n=%d)\n",
            sphere_num, n_top, n_bot);
    fprintf(rep, "Sphere radius R = %.6e m, spacing = %.6e m\n", R, (double)SPACING);
    histogram_report(rep, "gap_top (wall_top_y - (y+R))", gap_top, n_top);
    histogram_report(rep, "gap_bot ((y-R) - wall_bot_y)", gap_bot, n_bot);
    fclose(rep);

    printf("[BR1.2-A] done -- Result/BR1_2/log/report.txt\n");
    free(gap_top); free(gap_bot);
    prototype_finalize();
    return 0;
}
