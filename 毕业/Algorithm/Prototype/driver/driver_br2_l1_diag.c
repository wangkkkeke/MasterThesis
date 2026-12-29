/*
 * L1 static packing diagnosis — read-only.
 *
 * Reads the frozen L1 output (sphere_list.csv, sphere_list_pre_rattler.csv)
 * and separates two competing explanations for phi < 0.80:
 *   ALGO_JAM         : the expansion/relaxation stopped while sites big enough
 *                      for another particle remain, and/or Z stays below the
 *                      2D frictionless isostatic value 4.
 *   BOUNDARY_DEFICIT : the interior is dense and saturated; the deficit lives
 *                      in the rim shell of the disk.
 *
 * Does not link the generator, does not repack, does not change any L1 gate.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define REPORT_DIR  "Result/BR2_L1_PACK/report"
#define RD          0.050
#define N_RAD_BIN   10
#define N_YBAND     20
#define MAXP        8192
#define MAX_POCKET  200000
#define SAMPLE_DIV  8       /* sample step = R_min_actual / SAMPLE_DIV */
#define Z_ISO       4.0
#define Z_JAM_THR   3.9
#define PHI_THR     0.80

static double px[MAXP], py[MAXP], pR[MAXP];
static int pZ[MAXP];
static int n_post = 0;

static double qx[MAXP], qy[MAXP], qR[MAXP];
static int n_pre = 0;

static double R_min_a = 1.0e300, R_max_a = -1.0e300;

/* Uniform cell grid over the disk for nearest-surface queries. */
static int *g_head = NULL;
static int g_next[MAXP];
static double g_cell, g_xlo, g_ylo;
static int g_nx, g_ny;

static int load_post(void)
{
    FILE *fp = fopen(REPORT_DIR "/sphere_list.csv", "r");
    char line[1024];
    if (!fp) {
        fprintf(stderr, "[L1D] cannot open sphere_list.csv\n");
        return -1;
    }
    if (!fgets(line, sizeof(line), fp)) { fclose(fp); return -1; }
    while (fgets(line, sizeof(line), fp)) {
        int id, mode, z;
        double x, y, zc, R, m;
        if (sscanf(line, "%d,%lf,%lf,%lf,%lf,%lf,%d,%d",
                   &id, &x, &y, &zc, &R, &m, &mode, &z) != 8)
            continue;
        if (n_post >= MAXP) break;
        px[n_post] = x; py[n_post] = y; pR[n_post] = R; pZ[n_post] = z;
        if (R < R_min_a) R_min_a = R;
        if (R > R_max_a) R_max_a = R;
        n_post++;
    }
    fclose(fp);
    return (n_post > 0) ? 0 : -1;
}

static int load_pre(void)
{
    FILE *fp = fopen(REPORT_DIR "/sphere_list_pre_rattler.csv", "r");
    char line[1024];
    if (!fp) {
        fprintf(stderr, "[L1D] cannot open sphere_list_pre_rattler.csv\n");
        return -1;
    }
    if (!fgets(line, sizeof(line), fp)) { fclose(fp); return -1; }
    while (fgets(line, sizeof(line), fp)) {
        int id;
        double x, y, R;
        if (sscanf(line, "%d,%lf,%lf,%lf", &id, &x, &y, &R) != 4)
            continue;
        if (n_pre >= MAXP) break;
        qx[n_pre] = x; qy[n_pre] = y; qR[n_pre] = R;
        n_pre++;
    }
    fclose(fp);
    return (n_pre > 0) ? 0 : -1;
}

static int build_grid(void)
{
    int i, k;
    g_cell = 2.0 * R_max_a;
    g_nx = (int)ceil(2.0 * RD / g_cell) + 3;
    g_ny = g_nx;
    g_xlo = -RD - g_cell;
    g_ylo = -RD - g_cell;
    g_head = (int *)malloc(sizeof(int) * (size_t)(g_nx * g_ny));
    if (!g_head) return -1;
    for (k = 0; k < g_nx * g_ny; ++k) g_head[k] = -1;
    for (i = 0; i < n_post; ++i) {
        int cx = (int)((px[i] - g_xlo) / g_cell);
        int cy = (int)((py[i] - g_ylo) / g_cell);
        if (cx < 0) cx = 0;
        if (cy < 0) cy = 0;
        if (cx >= g_nx) cx = g_nx - 1;
        if (cy >= g_ny) cy = g_ny - 1;
        k = cy * g_nx + cx;
        g_next[i] = g_head[k];
        g_head[k] = i;
    }
    return 0;
}

/* Signed distance from (x,y) to the nearest particle surface.
 * Negative inside a particle. Expanding Chebyshev rings with a proven stop. */
static double nearest_surface(double x, double y)
{
    int cx = (int)((x - g_xlo) / g_cell);
    int cy = (int)((y - g_ylo) / g_cell);
    double best = 1.0e300;
    int k;
    if (cx < 0) cx = 0;
    if (cy < 0) cy = 0;
    if (cx >= g_nx) cx = g_nx - 1;
    if (cy >= g_ny) cy = g_ny - 1;

    for (k = 0; k < g_nx; ++k) {
        int ix, iy;
        if (k > 0 && best <= (double)(k - 1) * g_cell - R_max_a)
            break;
        for (iy = cy - k; iy <= cy + k; ++iy) {
            if (iy < 0 || iy >= g_ny) continue;
            for (ix = cx - k; ix <= cx + k; ++ix) {
                int j;
                if (ix < 0 || ix >= g_nx) continue;
                /* ring only: skip the interior already scanned */
                if (k > 0 && abs(ix - cx) != k && abs(iy - cy) != k) continue;
                for (j = g_head[iy * g_nx + ix]; j >= 0; j = g_next[j]) {
                    double dx = x - px[j];
                    double dy = y - py[j];
                    double d = sqrt(dx * dx + dy * dy) - pR[j];
                    if (d < best) best = d;
                }
            }
        }
    }
    return best;
}

int main(void)
{
    double h, r_int_lim, area_disk;
    double phi_global, phi_interior, r_void_max = 0.0, x_void = 0.0, y_void = 0.0;
    double z_int_all = 0.0, z_int_ge3 = 0.0, rattler_area = 0.0;
    long ns_tot = 0, ns_solid = 0, ns_int_tot = 0, ns_int_solid = 0;
    long rad_tot[N_RAD_BIN], rad_solid[N_RAD_BIN];
    long yb_tot[N_YBAND], yb_solid[N_YBAND];
    double rad_z[N_RAD_BIN], yb_z[N_YBAND];
    int rad_n[N_RAD_BIN], yb_n[N_YBAND];
    int hist_depth[11];
    double *pk_x = NULL, *pk_y = NULL, *pk_r = NULL;
    char *pk_used = NULL;
    int n_pk = 0, n_pocket = 0;
    int n_int = 0, n_int_ge3 = 0, n_ge3 = 0, n_ge4 = 0, n_rattler = 0;
    int i, j, k, ix, iy, nside;
    const char *verdict;
    FILE *fp;

    printf("[L1D] L1 static packing diagnosis (read-only)\n");
    if (load_post() != 0) return 1;
    if (load_pre() != 0) return 1;
    if (build_grid() != 0) return 1;
    printf("[L1D] loaded post=%d pre=%d R=[%.6g,%.6g]\n",
           n_post, n_pre, R_min_a, R_max_a);

    pk_x = (double *)malloc(sizeof(double) * MAX_POCKET);
    pk_y = (double *)malloc(sizeof(double) * MAX_POCKET);
    pk_r = (double *)malloc(sizeof(double) * MAX_POCKET);
    pk_used = (char *)malloc((size_t)MAX_POCKET);
    if (!pk_x || !pk_y || !pk_r || !pk_used) return 1;

    h = R_min_a / (double)SAMPLE_DIV;
    nside = (int)ceil(2.0 * RD / h) + 1;
    r_int_lim = RD - 2.0 * R_max_a;
    area_disk = M_PI * RD * RD;

    for (k = 0; k < N_RAD_BIN; ++k) {
        rad_tot[k] = rad_solid[k] = 0;
        rad_z[k] = 0.0; rad_n[k] = 0;
    }
    for (k = 0; k < N_YBAND; ++k) {
        yb_tot[k] = yb_solid[k] = 0;
        yb_z[k] = 0.0; yb_n[k] = 0;
    }
    for (k = 0; k <= 10; ++k) hist_depth[k] = 0;

    for (iy = 0; iy < nside; ++iy) {
        double y = -RD + (double)iy * h;
        for (ix = 0; ix < nside; ++ix) {
            double x = -RD + (double)ix * h;
            double r = sqrt(x * x + y * y);
            double d, r_void;
            int rb, yb;
            if (r > RD) continue;

            d = nearest_surface(x, y);
            ns_tot++;
            rb = (int)floor((double)N_RAD_BIN * (r * r) / (RD * RD));
            if (rb < 0) rb = 0;
            if (rb >= N_RAD_BIN) rb = N_RAD_BIN - 1;
            yb = (int)floor((y + RD) / (2.0 * RD / (double)N_YBAND));
            if (yb < 0) yb = 0;
            if (yb >= N_YBAND) yb = N_YBAND - 1;
            rad_tot[rb]++;
            yb_tot[yb]++;
            if (r <= r_int_lim) ns_int_tot++;

            if (d <= 0.0) {
                ns_solid++;
                rad_solid[rb]++;
                yb_solid[yb]++;
                if (r <= r_int_lim) ns_int_solid++;
                continue;
            }

            r_void = (RD - r < d) ? (RD - r) : d;
            k = (int)floor(10.0 * d / R_min_a);
            if (k < 0) k = 0;
            if (k > 10) k = 10;
            hist_depth[k]++;
            if (r_void > r_void_max) {
                r_void_max = r_void;
                x_void = x;
                y_void = y;
            }
            if (r_void >= R_min_a && n_pk < MAX_POCKET) {
                pk_x[n_pk] = x; pk_y[n_pk] = y; pk_r[n_pk] = r_void;
                pk_used[n_pk] = 0;
                n_pk++;
            }
        }
    }

    phi_global = (ns_tot > 0) ? ((double)ns_solid / (double)ns_tot) : 0.0;
    phi_interior = (ns_int_tot > 0)
                   ? ((double)ns_int_solid / (double)ns_int_tot) : 0.0;

    /* Distinct pockets: greedy pick of the deepest site, then suppress every
     * site it already covers. */
    fp = fopen(REPORT_DIR "/void_stats.csv", "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "n_samples,%ld\n", ns_tot);
        fprintf(fp, "sample_step,%.16e\n", h);
        fprintf(fp, "phi_global_sampled,%.6f\n", phi_global);
        fprintf(fp, "void_fraction,%.6f\n", 1.0 - phi_global);
        fprintf(fp, "R_min_actual,%.16e\n", R_min_a);
        fprintf(fp, "R_max_actual,%.16e\n", R_max_a);
        fprintf(fp, "r_void_max,%.16e\n", r_void_max);
        fprintf(fp, "r_void_max_over_Rmin,%.6f\n", r_void_max / R_min_a);
        fprintf(fp, "r_void_max_x,%.16e\n", x_void);
        fprintf(fp, "r_void_max_y,%.16e\n", y_void);
        fprintf(fp, "n_sites_r_void_ge_Rmin,%d\n", n_pk);
        for (k = 0; k <= 10; ++k)
            fprintf(fp, "depth_hist_%.1f_Rmin,%d\n", 0.1 * (double)k,
                    hist_depth[k]);
    }

    for (;;) {
        int best = -1;
        double bestr = 0.0;
        for (i = 0; i < n_pk; ++i) {
            if (pk_used[i]) continue;
            if (pk_r[i] > bestr) { bestr = pk_r[i]; best = i; }
        }
        if (best < 0) break;
        n_pocket++;
        if (fp && n_pocket <= 20)
            fprintf(fp, "pocket%d_x_y_r,%.8e|%.8e|%.8e\n",
                    n_pocket, pk_x[best], pk_y[best], pk_r[best]);
        for (i = 0; i < n_pk; ++i) {
            double dx = pk_x[i] - pk_x[best];
            double dy = pk_y[i] - pk_y[best];
            if (pk_used[i]) continue;
            if (sqrt(dx * dx + dy * dy) <= pk_r[best]) pk_used[i] = 1;
        }
    }
    if (fp) {
        fprintf(fp, "n_distinct_pockets,%d\n", n_pocket);
        fclose(fp);
    }

    /* Per-bin coordination from particle centers. */
    for (i = 0; i < n_post; ++i) {
        double r = sqrt(px[i] * px[i] + py[i] * py[i]);
        int rb = (int)floor((double)N_RAD_BIN * (r * r) / (RD * RD));
        int yb = (int)floor((py[i] + RD) / (2.0 * RD / (double)N_YBAND));
        if (rb < 0) rb = 0;
        if (rb >= N_RAD_BIN) rb = N_RAD_BIN - 1;
        if (yb < 0) yb = 0;
        if (yb >= N_YBAND) yb = N_YBAND - 1;
        rad_z[rb] += pZ[i]; rad_n[rb]++;
        yb_z[yb] += pZ[i]; yb_n[yb]++;
        if (pZ[i] >= 3) n_ge3++;
        if (pZ[i] >= 4) n_ge4++;
        if (r <= r_int_lim) {
            n_int++;
            z_int_all += pZ[i];
            if (pZ[i] >= 3) { z_int_ge3 += pZ[i]; n_int_ge3++; }
        }
    }
    z_int_all = (n_int > 0) ? (z_int_all / (double)n_int) : 0.0;
    z_int_ge3 = (n_int_ge3 > 0) ? (z_int_ge3 / (double)n_int_ge3) : 0.0;

    fp = fopen(REPORT_DIR "/density_radial.csv", "w");
    if (fp) {
        fprintf(fp, "bin,r_lo,r_hi,phi_local,n_samples,n_centers,Z_mean\n");
        for (k = 0; k < N_RAD_BIN; ++k) {
            double r_lo = RD * sqrt((double)k / (double)N_RAD_BIN);
            double r_hi = RD * sqrt((double)(k + 1) / (double)N_RAD_BIN);
            fprintf(fp, "%d,%.6f,%.6f,%.6f,%ld,%d,%.4f\n",
                    k, r_lo, r_hi,
                    (rad_tot[k] > 0)
                        ? ((double)rad_solid[k] / (double)rad_tot[k]) : 0.0,
                    rad_tot[k], rad_n[k],
                    (rad_n[k] > 0) ? (rad_z[k] / (double)rad_n[k]) : 0.0);
        }
        fclose(fp);
    }

    fp = fopen(REPORT_DIR "/density_yband.csv", "w");
    if (fp) {
        fprintf(fp, "band,y_lo,y_hi,phi_local,n_samples,n_centers,Z_mean\n");
        for (k = 0; k < N_YBAND; ++k) {
            double bw = 2.0 * RD / (double)N_YBAND;
            fprintf(fp, "%d,%.6f,%.6f,%.6f,%ld,%d,%.4f\n",
                    k, -RD + (double)k * bw, -RD + (double)(k + 1) * bw,
                    (yb_tot[k] > 0)
                        ? ((double)yb_solid[k] / (double)yb_tot[k]) : 0.0,
                    yb_tot[k], yb_n[k],
                    (yb_n[k] > 0) ? (yb_z[k] / (double)yb_n[k]) : 0.0);
        }
        fclose(fp);
    }

    /* Rattlers = pre-list entries with no coordinate match in the post list. */
    fp = fopen(REPORT_DIR "/rattler_audit.csv", "w");
    if (fp) fprintf(fp, "pre_id,x,y,R,r_over_Rd,absy_over_Rd\n");
    for (i = 0; i < n_pre; ++i) {
        int matched = 0;
        for (j = 0; j < n_post; ++j) {
            if (fabs(qx[i] - px[j]) <= 1.0e-12 &&
                fabs(qy[i] - py[j]) <= 1.0e-12) { matched = 1; break; }
        }
        if (matched) continue;
        n_rattler++;
        rattler_area += qR[i] * qR[i];
        if (fp)
            fprintf(fp, "%d,%.8e,%.8e,%.8e,%.6f,%.6f\n",
                    i, qx[i], qy[i], qR[i],
                    sqrt(qx[i] * qx[i] + qy[i] * qy[i]) / RD,
                    fabs(qy[i]) / RD);
    }
    rattler_area = rattler_area / (RD * RD); /* area fraction of the disk */
    if (fp) {
        fprintf(fp, "n_rattler,%d,,,,\n", n_rattler);
        fprintf(fp, "rattler_phi_share,%.6f,,,,\n", rattler_area);
        fclose(fp);
    }

    if (r_void_max >= R_min_a || z_int_ge3 < Z_JAM_THR)
        verdict = "ALGO_JAM";
    else if (phi_interior >= PHI_THR && r_void_max < R_min_a &&
             z_int_ge3 >= Z_JAM_THR)
        verdict = "BOUNDARY_DEFICIT";
    else
        verdict = "MIXED";

    fp = fopen(REPORT_DIR "/jam_indicator.csv", "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "n_particles,%d\n", n_post);
        fprintf(fp, "phi_global_sampled,%.6f\n", phi_global);
        fprintf(fp, "phi_interior_sampled,%.6f\n", phi_interior);
        fprintf(fp, "r_interior_limit,%.16e\n", r_int_lim);
        fprintf(fp, "Z_int_all,%.4f\n", z_int_all);
        fprintf(fp, "Z_int_excl_rattler,%.4f\n", z_int_ge3);
        fprintf(fp, "n_interior,%d\n", n_int);
        fprintf(fp, "frac_Z_ge3,%.4f\n",
                (n_post > 0) ? ((double)n_ge3 / (double)n_post) : 0.0);
        fprintf(fp, "frac_Z_ge4,%.4f\n",
                (n_post > 0) ? ((double)n_ge4 / (double)n_post) : 0.0);
        fprintf(fp, "Z_iso_2d_frictionless,%.1f\n", (double)Z_ISO);
        fprintf(fp, "Z_jam_threshold,%.1f\n", (double)Z_JAM_THR);
        fprintf(fp, "r_void_max_over_Rmin,%.6f\n", r_void_max / R_min_a);
        fprintf(fp, "n_distinct_pockets,%d\n", n_pocket);
        fprintf(fp, "n_rattler_removed,%d\n", n_rattler);
        fprintf(fp, "rattler_phi_share,%.6f\n", rattler_area);
        fprintf(fp, "verdict,%s\n", verdict);
        fclose(fp);
    }

    printf("[L1D] phi global=%.4f interior=%.4f (r<=%.6g)\n",
           phi_global, phi_interior, r_int_lim);
    printf("[L1D] Z interior all=%.3f excl_rattler=%.3f (iso=%.1f) "
           "fracZ>=3=%.3f fracZ>=4=%.3f\n",
           z_int_all, z_int_ge3, (double)Z_ISO,
           (n_post > 0) ? ((double)n_ge3 / (double)n_post) : 0.0,
           (n_post > 0) ? ((double)n_ge4 / (double)n_post) : 0.0);
    printf("[L1D] r_void_max=%.6g (=%.3f Rmin) at (%.5f,%.5f) "
           "sites=%d pockets=%d\n",
           r_void_max, r_void_max / R_min_a, x_void, y_void, n_pk, n_pocket);
    printf("[L1D] rattlers=%d phi_share=%.4f\n", n_rattler, rattler_area);
    printf("[L1D] verdict=%s\n", verdict);
    printf("[L1D] area_disk=%.6g (reference)\n", area_disk);

    free(pk_x); free(pk_y); free(pk_r); free(pk_used); free(g_head);
    return 0;
}
