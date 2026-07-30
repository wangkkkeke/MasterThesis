/*
 * Phase-2 G4-4 — Packing Statistics (Generator freeze)
 *
 * No new packing algorithm. Reuses G4-3 Generic Region API + RSA.
 * Outputs thesis-ready stats, NN histogram, BBox, VTK/fig.
 *
 * Result/G4-4/{vtk,curve,log,fig}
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
#define HIST_NBIN 20
#define HIST_MIN  (2.0 * R_SPHERE)       /* 2.00 mm */
#define HIST_MAX  (4.0 * R_SPHERE)       /* 4.00 mm */

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\G4-4 mkdir Result\\G4-4");
    system("if not exist Result\\G4-4\\vtk mkdir Result\\G4-4\\vtk");
    system("if not exist Result\\G4-4\\curve mkdir Result\\G4-4\\curve");
    system("if not exist Result\\G4-4\\log mkdir Result\\G4-4\\log");
    system("if not exist Result\\G4-4\\fig mkdir Result\\G4-4\\fig");
#else
    system("mkdir -p Result/G4-4/vtk Result/G4-4/curve Result/G4-4/log Result/G4-4/fig");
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

/* Nearest-neighbor distance for each particle -> nn[i] */
static void compute_nn(double *nn)
{
    int i, j;
    double dx, dy, dz, d, best;

    for (i = 0; i < sphere_num; ++i) {
        best = 1.0e300;
        for (j = 0; j < sphere_num; ++j) {
            if (j == i) {
                continue;
            }
            dx = sphere_x[i] - sphere_x[j];
            dy = sphere_y[i] - sphere_y[j];
            dz = sphere_z[i] - sphere_z[j];
            d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d < best) {
                best = d;
            }
        }
        nn[i] = best;
    }
}

static void nn_stats(const double *nn, int n,
                     double *omin, double *omean, double *omax, double *ostd)
{
    int i;
    double s = 0.0, s2 = 0.0, mn, mx, mean, var;

    if (n < 1) {
        *omin = *omean = *omax = *ostd = 0.0;
        return;
    }
    mn = mx = nn[0];
    for (i = 0; i < n; ++i) {
        s += nn[i];
        if (nn[i] < mn) mn = nn[i];
        if (nn[i] > mx) mx = nn[i];
    }
    mean = s / (double)n;
    for (i = 0; i < n; ++i) {
        s2 += (nn[i] - mean) * (nn[i] - mean);
    }
    var = (n > 1) ? s2 / (double)(n - 1) : 0.0;
    *omin = mn;
    *omean = mean;
    *omax = mx;
    *ostd = sqrt(var);
}

static void write_neighbor_hist(const char *path, const double *nn, int n)
{
    FILE *fp;
    int i, b, hist[HIST_NBIN];
    double width, lo, hi, mm;
    int bar, maxc = 1;

    for (i = 0; i < HIST_NBIN; ++i) {
        hist[i] = 0;
    }
    width = (HIST_MAX - HIST_MIN) / (double)HIST_NBIN;
    for (i = 0; i < n; ++i) {
        if (nn[i] < HIST_MIN) {
            b = 0;
        } else if (nn[i] >= HIST_MAX) {
            b = HIST_NBIN - 1;
        } else {
            b = (int)((nn[i] - HIST_MIN) / width);
            if (b < 0) b = 0;
            if (b >= HIST_NBIN) b = HIST_NBIN - 1;
        }
        hist[b]++;
        if (hist[b] > maxc) {
            maxc = hist[b];
        }
    }

    fp = fopen(path, "w");
    if (!fp) {
        return;
    }
    fprintf(fp, "bin,lo_m,hi_m,lo_mm,hi_mm,count\n");
    for (b = 0; b < HIST_NBIN; ++b) {
        lo = HIST_MIN + (double)b * width;
        hi = lo + width;
        fprintf(fp, "%d,%.12e,%.12e,%.6f,%.6f,%d\n",
                b, lo, hi, lo * 1000.0, hi * 1000.0, hist[b]);
    }
    fclose(fp);

    /* ASCII bars into log fragment also written by caller via report */
    (void)bar;
    (void)mm;
}

static void write_hist_ascii(FILE *rep, const double *nn, int n)
{
    int i, b, hist[HIST_NBIN];
    double width, lo, hi;
    int maxc = 1, bars, k;

    for (i = 0; i < HIST_NBIN; ++i) {
        hist[i] = 0;
    }
    width = (HIST_MAX - HIST_MIN) / (double)HIST_NBIN;
    for (i = 0; i < n; ++i) {
        if (nn[i] < HIST_MIN) {
            b = 0;
        } else if (nn[i] >= HIST_MAX) {
            b = HIST_NBIN - 1;
        } else {
            b = (int)((nn[i] - HIST_MIN) / width);
            if (b < 0) b = 0;
            if (b >= HIST_NBIN) b = HIST_NBIN - 1;
        }
        hist[b]++;
        if (hist[b] > maxc) {
            maxc = hist[b];
        }
    }

    fprintf(rep, "\nNearest-Neighbor Distance Histogram (mm):\n");
    for (b = 0; b < HIST_NBIN; ++b) {
        lo = (HIST_MIN + (double)b * width) * 1000.0;
        hi = (HIST_MIN + (double)(b + 1) * width) * 1000.0;
        bars = (maxc > 0) ? (40 * hist[b] / maxc) : 0;
        fprintf(rep, "  %5.2f~%5.2f  %4d |", lo, hi, hist[b]);
        for (k = 0; k < bars; ++k) {
            fputc('#', rep);
        }
        fputc('\n', rep);
    }
}

int main(void)
{
    RegionCylinder geom, pack;
    double xmin, ymin, zmin, xmax, ymax, zmax;
    double bx0, by0, bz0, bx1, by1, bz1;
    long n_gen = 0, n_rej = 0;
    double *nn;
    double nn_min, nn_mean, nn_max, nn_std;
    double V_region, V_particles, phi, accept;
    double lim, dmin_pair;
    int i, ok = 1;
    int fail_n = 0, fail_ov = 0, fail_min = 0, fail_in = 0;
    int fail_bbox = 0, fail_solver = 0, fail_phi = 0;
    int n_overlap;
    const int solver_invoked = 0;
    FILE *csv, *sum, *rep, *lock;

    printf("[G4-4] Packing Statistics (Generator freeze)\n");
    ensure_dirs();

    geom.cx = 0.010;
    geom.cy = 0.010;
    geom.radius = 0.008;
    geom.z0 = 0.002;
    geom.z1 = 0.018;

    pack = geom;
    pack.radius = geom.radius - R_SPHERE;
    pack.z0 = geom.z0 + R_SPHERE;
    pack.z1 = geom.z1 - R_SPHERE;

    region_cylinder_bbox(&pack, &xmin, &ymin, &zmin, &xmax, &ymax, &zmax);
    /* Region volume = geometric cylinder (world DEM) */
    V_region = M_PI * geom.radius * geom.radius * (geom.z1 - geom.z0);

    if (prototype_initialize(4, 1, N_TARGET + 16, 1) != 0) {
        return 1;
    }
    node_num = 0;
    tet_num = 0;
    bond_num = 0;

    if (packing_generate_rsa_region(xmin, ymin, zmin, xmax, ymax, zmax,
                                    N_TARGET, R_SPHERE, 1.0, SEED, 0,
                                    region_cylinder_inside, &pack,
                                    &n_gen, &n_rej) != 0) {
        prototype_finalize();
        return 1;
    }

    nn = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!nn) {
        prototype_finalize();
        return 1;
    }
    compute_nn(nn);
    nn_stats(nn, sphere_num, &nn_min, &nn_mean, &nn_max, &nn_std);

    lim = 2.0 * R_SPHERE;
    n_overlap = count_overlaps(R_SPHERE);
    dmin_pair = nn_min;
    V_particles = (double)sphere_num * (4.0 / 3.0) * M_PI
                * R_SPHERE * R_SPHERE * R_SPHERE;
    phi = V_particles / V_region;
    accept = (n_gen > 0) ? (100.0 * (double)sphere_num / (double)n_gen) : 0.0;

    bx0 = bx1 = sphere_x[0];
    by0 = by1 = sphere_y[0];
    bz0 = bz1 = sphere_z[0];
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_x[i] < bx0) bx0 = sphere_x[i];
        if (sphere_x[i] > bx1) bx1 = sphere_x[i];
        if (sphere_y[i] < by0) by0 = sphere_y[i];
        if (sphere_y[i] > by1) by1 = sphere_y[i];
        if (sphere_z[i] < bz0) bz0 = sphere_z[i];
        if (sphere_z[i] > bz1) bz1 = sphere_z[i];
        if (!region_cylinder_inside(sphere_x[i], sphere_y[i], sphere_z[i],
                                    &pack)) {
            fail_in = 1;
            ok = 0;
        }
    }

    if (sphere_num != N_TARGET) {
        fail_n = 1;
        ok = 0;
    }
    if (n_overlap != 0) {
        fail_ov = 1;
        ok = 0;
    }
    if (nn_min < lim - TOL) {
        fail_min = 1;
        ok = 0;
    }
    if (solver_invoked || node_num != 0 || tet_num != 0 || bond_num != 0) {
        fail_solver = 1;
        ok = 0;
    }
    /* BBox of centers must nest inside pack AABB (no missing / escaped) */
    if (bx0 < xmin - TOL || bx1 > xmax + TOL ||
        by0 < ymin - TOL || by1 > ymax + TOL ||
        bz0 < zmin - TOL || bz1 > zmax + TOL) {
        fail_bbox = 1;
        ok = 0;
    }
    if (!(phi > 0.0 && phi < 1.0)) {
        fail_phi = 1;
        ok = 0;
    }

    write_neighbor_hist("Result/G4-4/curve/neighbor_hist.csv", nn, sphere_num);

    csv = fopen("Result/G4-4/curve/particles.csv", "w");
    sum = fopen("Result/G4-4/curve/stats_summary.csv", "w");
    rep = fopen("Result/G4-4/log/report.txt", "w");
    if (!csv || !sum || !rep) {
        free(nn);
        prototype_finalize();
        return 1;
    }

    fprintf(csv, "sphere_id,x,y,z,radius,nn_dist\n");
    for (i = 0; i < sphere_num; ++i) {
        fprintf(csv, "%d,%.12e,%.12e,%.12e,%.12e,%.12e\n",
                i, sphere_x[i], sphere_y[i], sphere_z[i],
                sphere_radius[i], nn[i]);
    }

    fprintf(sum,
            "particles,radius_m,radius_mm,region_volume_m3,packing_density,"
            "generated,accepted,rejected,acceptance_pct,"
            "nn_min_m,nn_mean_m,nn_max_m,nn_std_m,"
            "bbox_xmin,bbox_xmax,bbox_ymin,bbox_ymax,bbox_zmin,bbox_zmax,seed\n");
    fprintf(sum,
            "%d,%.12e,%.6f,%.12e,%.12e,%ld,%d,%ld,%.6f,"
            "%.12e,%.12e,%.12e,%.12e,"
            "%.12e,%.12e,%.12e,%.12e,%.12e,%.12e,%u\n",
            sphere_num, R_SPHERE, R_SPHERE * 1000.0, V_region, phi,
            n_gen, sphere_num, n_rej, accept,
            nn_min, nn_mean, nn_max, nn_std,
            bx0, bx1, by0, by1, bz0, bz1, SEED);

    fprintf(rep, "Phase-2 G4-4 — Packing Statistics (Generator Freeze)\n");
    fprintf(rep, "No new algorithm; G4-3 Region API + RSA reused.\n\n");
    fprintf(rep, "=== Basic Statistics ===\n");
    fprintf(rep, "Particles            = %d\n", sphere_num);
    fprintf(rep, "Radius               = %.3g mm\n", R_SPHERE * 1000.0);
    fprintf(rep, "Region Volume        = %.6e m^3\n", V_region);
    fprintf(rep, "Particle Volume sum  = %.6e m^3\n", V_particles);
    fprintf(rep, "Packing Density      = %.6f\n", phi);
    fprintf(rep, "Generated            = %ld\n", n_gen);
    fprintf(rep, "Accepted             = %d\n", sphere_num);
    fprintf(rep, "Rejected             = %ld\n", n_rej);
    fprintf(rep, "Acceptance Ratio     = %.2f%%\n", accept);
    fprintf(rep, "Seed                 = %u\n", SEED);
    fprintf(rep, "\n=== Nearest Neighbor ===\n");
    fprintf(rep, "Min                  = %.6e m  (%.4f mm)\n",
            nn_min, nn_min * 1000.0);
    fprintf(rep, "Mean                 = %.6e m  (%.4f mm)\n",
            nn_mean, nn_mean * 1000.0);
    fprintf(rep, "Max                  = %.6e m  (%.4f mm)\n",
            nn_max, nn_max * 1000.0);
    fprintf(rep, "Std                  = %.6e m  (%.4f mm)\n",
            nn_std, nn_std * 1000.0);
    write_hist_ascii(rep, nn, sphere_num);
    fprintf(rep, "\n=== Bounding Box (centers) ===\n");
    fprintf(rep, "xmin xmax = %.6e  %.6e\n", bx0, bx1);
    fprintf(rep, "ymin ymax = %.6e  %.6e\n", by0, by1);
    fprintf(rep, "zmin zmax = %.6e  %.6e\n", bz0, bz1);
    fprintf(rep, "\n=== Acceptance Checks ===\n");
    fprintf(rep, "  N==target              %s\n", fail_n ? "FAIL" : "PASS");
    fprintf(rep, "  All in region          %s\n", fail_in ? "FAIL" : "PASS");
    fprintf(rep, "  No overlap             %s\n", fail_ov ? "FAIL" : "PASS");
    fprintf(rep, "  min_NN >= 2R           %s\n", fail_min ? "FAIL" : "PASS");
    fprintf(rep, "  BBox in sample AABB    %s\n", fail_bbox ? "FAIL" : "PASS");
    fprintf(rep, "  0 < phi < 1            %s\n", fail_phi ? "FAIL" : "PASS");
    fprintf(rep, "  Solver not involved    %s\n", fail_solver ? "FAIL" : "PASS");
    fprintf(rep, "RESULT: %s\n", ok ? "PASS" : "FAIL");
    if (ok) {
        fprintf(rep, "\n*** G4 Particle Packing Generator FROZEN ***\n");
        fprintf(rep, "Next: G5 Tet Region Integration\n");
    }

    fclose(csv);
    fclose(sum);
    fclose(rep);

    vtk_write_spheres("Result/G4-4/vtk/g4_4_spheres.vtk");
    packing_write_fig_svg("Result/G4-4/fig/fig_g4_4_packing_stats.svg",
                          "G4-4 Packing Statistics",
                          xmin, xmax, ymin, ymax, R_SPHERE, SEED);

    if (ok) {
        lock = fopen("Result/G4-4/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock,
                    "Prototype Phase-2 G4 COMPLETE / FROZEN\n"
                    "G4-1 Uniform Random\n"
                    "G4-2 RSA Reject Overlap\n"
                    "G4-3 Generic Region API\n"
                    "G4-4 Packing Statistics\n"
                    "Generator → Particle List verified.\n"
                    "Next: G5 Tet Region Integration (Tet → DEM)\n");
            fclose(lock);
        }
    }

    printf("[G4-4] N=%d phi=%.4f accept=%.1f%% nn_min=%.4fmm -> %s\n",
           sphere_num, phi, accept, nn_min * 1000.0, ok ? "PASS" : "FAIL");
    if (ok) {
        printf("[G4-4] *** G4 Packing Generator FROZEN ***\n");
    }
    printf("[G4-4] Result/G4-4/\n");

    free(nn);
    (void)dmin_pair;
    prototype_finalize();
    return ok ? 0 : 1;
}
