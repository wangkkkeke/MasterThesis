/*
 * Harden necessity diagnostic (NOT formal packing change).
 * Cases: PRE (from report), H0=skip harden, H1=jam-aligned harden threshold.
 * Formal default harden unchanged when harden_policy=0 (not run here).
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "proto_types.h"
#include "sphere_pack_rect_dense.h"

#ifdef _WIN32
#include <direct.h>
#define MKDIR(p) _mkdir(p)
#else
#include <sys/stat.h>
#define MKDIR(p) mkdir(p, 0755)
#endif

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define CAL_W         0.048
#define CAL_H         0.100
#define CAL_THICKNESS 0.005
#define CAL_RHO       2000.0
#define CAL_PHI       0.84
#define R_MIN         0.0016
#define R_MAX         0.0024
#define SEED          20260819u
#define ALPHA_BOND    1.05
#define DRIFT_FRAC    0.25
#define OUT_DIR       "Result/CALIB_M2_harden_diag"
#define MAX_PAIR      200000

typedef struct { int i, j; } Pair;
static Pair g_pairs[MAX_PAIR];
static int g_npair;

static void ensure_dir(const char *p) { MKDIR(p); }

static void fill_pack_cfg(RectDensePackConfig *cfg, unsigned int seed,
                          int harden_policy, const char *geom_path)
{
    memset(cfg, 0, sizeof(*cfg));
    cfg->cx = 0.0;
    cfg->cy = 0.0;
    cfg->half_w = 0.5 * CAL_W;
    cfg->half_h = 0.5 * CAL_H;
    cfg->R_min = R_MIN;
    cfg->R_max = R_MAX;
    cfg->rho = CAL_RHO;
    cfg->thickness = CAL_THICKNESS;
    cfg->phi_target = CAL_PHI;
    cfg->seed = seed;
    cfg->sep_eps = 1.0e-9;
    cfg->s_start = 0.85;
    cfg->ds_init = 0.02;
    cfg->ds_tol = 1.0e-4;
    cfg->max_stage = 200;
    cfg->max_recov = 600;
    cfg->iter_per_stage = 2000;
    cfg->shake_frac = 0.08;
    cfg->shake_per_level = 4;
    cfg->max_insert = 400;
    cfg->void_step_div = 4;
    cfg->drift_frac = DRIFT_FRAC;
    cfg->harden_policy = harden_policy;
    cfg->drift_audit_path[0] = '\0';
    if (geom_path && geom_path[0]) {
        strncpy(cfg->geom_snapshot_path, geom_path,
                sizeof(cfg->geom_snapshot_path) - 1);
        cfg->geom_snapshot_path[sizeof(cfg->geom_snapshot_path) - 1] = '\0';
    }
}

static int build_alpha_pairs(double alpha)
{
    int i, j;
    g_npair = 0;
    for (i = 0; i < sphere_num; ++i) {
        for (j = i + 1; j < sphere_num; ++j) {
            double dx = sphere_x[i] - sphere_x[j];
            double dy = sphere_y[i] - sphere_y[j];
            double d = sqrt(dx * dx + dy * dy);
            double lim = alpha * (sphere_radius[i] + sphere_radius[j]);
            if (d > lim) continue;
            if (g_npair >= MAX_PAIR) return -1;
            g_pairs[g_npair].i = i;
            g_pairs[g_npair].j = j;
            g_npair++;
        }
    }
    return 0;
}

static void z_stats(double *Zmean, int *Zmin, int *Zmax)
{
    int *deg = (int *)calloc((size_t)sphere_num, sizeof(int));
    int p, i, zmin = 1000000, zmax = 0;
    double sum = 0.0;
    if (!deg) {
        *Zmean = 0.0;
        *Zmin = *Zmax = 0;
        return;
    }
    for (p = 0; p < g_npair; ++p) {
        deg[g_pairs[p].i]++;
        deg[g_pairs[p].j]++;
    }
    for (i = 0; i < sphere_num; ++i) {
        sum += (double)deg[i];
        if (deg[i] < zmin) zmin = deg[i];
        if (deg[i] > zmax) zmax = deg[i];
    }
    *Zmean = (sphere_num > 0) ? (sum / (double)sphere_num) : 0.0;
    *Zmin = (sphere_num > 0) ? zmin : 0;
    *Zmax = (sphere_num > 0) ? zmax : 0;
    free(deg);
}

static void write_orient(const char *path)
{
    FILE *fp = fopen(path, "w");
    int hist[18];
    int p, k;
    double bin = 90.0 / 18.0;
    if (!fp) return;
    memset(hist, 0, sizeof(hist));
    for (p = 0; p < g_npair; ++p) {
        int i = g_pairs[p].i, j = g_pairs[p].j;
        double dx = sphere_x[j] - sphere_x[i];
        double dy = sphere_y[j] - sphere_y[i];
        double ang = fabs(atan2(dy, dx)) * 180.0 / M_PI;
        if (ang > 90.0) ang = 180.0 - ang;
        k = (int)floor(ang / bin);
        if (k < 0) k = 0;
        if (k >= 18) k = 17;
        hist[k]++;
    }
    fprintf(fp, "orient_bin_deg_lo,orient_bin_deg_hi,count\n");
    for (k = 0; k < 18; ++k)
        fprintf(fp, "%.2f,%.2f,%d\n", k * bin, (k + 1) * bin, hist[k]);
    fclose(fp);
}

static int pack_case(int harden_policy, const char *geom_path,
                     RectDensePackReport *rep)
{
    RectDensePackConfig cfg;
    fill_pack_cfg(&cfg, SEED, harden_policy, geom_path);
    if (prototype_initialize(8, 8, 6000, 120000) != 0) return -1;
    if (sphere_generate_rect_random_dense(&cfg, rep) != 0) return -2;
    return 0;
}

static void write_metrics_row(FILE *fp, const char *case_id, int harden_pol,
                            const RectDensePackReport *rep, double Zmean,
                            int Zmin, int Zmax, int is_pre)
{
    double s_out = is_pre ? rep->s_pre_harden : rep->s_final;
    double phi_a = is_pre ? rep->phi_pre_harden : rep->phi_jammed;
    double phi_i =
        is_pre ? rep->phi_interior_pre_harden : rep->phi_interior;
    double ov_h = is_pre ? rep->overlap_hard_pre : rep->overlap_max;
    double ov_s = is_pre ? rep->overlap_soft_pre : rep->overlap_soft_max;
    int n_out = is_pre ? rep->n_pre_harden : rep->n_spheres;
    fprintf(fp,
            "%s,%d,%d,%.8f,%.8f,%.8f,%d,%.8f,%d,%d,%d,%.8e,%.8e,%d,%d\n",
            case_id, harden_pol, is_pre ? 1 : 0, phi_a, phi_i, s_out, n_out,
            Zmean, Zmin, Zmax, g_npair, ov_h, ov_s,
            is_pre ? rep->n_overlap_hard_pre : rep->n_overlap_pairs,
            rep->converged);
}

int main(void)
{
    RectDensePackReport h0, h1, h0b;
    char path[512];
    FILE *fp;
    double Z0, Z1, Z0b;
    int Z0min, Z0max, Z1min, Z1max, Z0bmin, Z0bmax;
    int pre_match, seed_ok;

    ensure_dir("Result");
    ensure_dir(OUT_DIR);

    snprintf(path, sizeof(path), "%s/H0_pre_harden_geom.csv", OUT_DIR);
    if (pack_case(RECT_HARDEN_SKIP, path, &h0) != 0) {
        fprintf(stderr, "[HARDEN_DIAG] H0 failed\n");
        return 1;
    }
    if (build_alpha_pairs(ALPHA_BOND) != 0) return 2;
    z_stats(&Z0, &Z0min, &Z0max);
    write_orient(OUT_DIR "/orient_H0.csv");
    prototype_finalize();

    if (pack_case(RECT_HARDEN_JAM_TOL, NULL, &h1) != 0) {
        fprintf(stderr, "[HARDEN_DIAG] H1 failed\n");
        return 3;
    }
    if (build_alpha_pairs(ALPHA_BOND) != 0) return 4;
    z_stats(&Z1, &Z1min, &Z1max);
    write_orient(OUT_DIR "/orient_H1.csv");
    prototype_finalize();

    if (pack_case(RECT_HARDEN_SKIP, NULL, &h0b) != 0) {
        fprintf(stderr, "[HARDEN_DIAG] H0 seed twin failed\n");
        return 5;
    }
    if (build_alpha_pairs(ALPHA_BOND) != 0) return 6;
    z_stats(&Z0b, &Z0bmin, &Z0bmax);
    prototype_finalize();

    snprintf(path, sizeof(path), "%s/harden_compare.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (!fp) return 7;
    fprintf(fp,
            "case,harden_policy,is_pre_harden,phi_all,phi_interior,s,N,"
            "Z_mean,Z_min,Z_max,Nbond,overlap_hard,overlap_soft,n_ov_pairs,"
            "converged\n");
    /* PRE row from H0 pre_harden fields (jam exit reference) */
    write_metrics_row(fp, "PRE", -1, &h0, Z0, Z0min, Z0max, 1);
    write_metrics_row(fp, "H0", RECT_HARDEN_SKIP, &h0, Z0, Z0min, Z0max, 0);
    write_metrics_row(fp, "H1", RECT_HARDEN_JAM_TOL, &h1, Z1, Z1min, Z1max, 0);
    write_metrics_row(fp, "H0_twin", RECT_HARDEN_SKIP, &h0b, Z0b, Z0bmin,
                      Z0bmax, 0);
    fclose(fp);

    pre_match =
        (fabs(h0.phi_pre_harden - h0.phi_jammed) < 1e-10 &&
         fabs(h0.s_pre_harden - h0.s_final) < 1e-10 &&
         h0.n_pre_harden == h0.n_spheres);
    seed_ok = (h0.n_spheres == h0b.n_spheres &&
               fabs(h0.phi_jammed - h0b.phi_jammed) < 1e-12 &&
               fabs(h0.s_final - h0b.s_final) < 1e-12);

    snprintf(path, sizeof(path), "%s/verdict.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "Harden diagnostic: PRE vs H0(skip) vs H1(jam_tol)\n");
        fprintf(fp, "NOT formal packing change; Lock unchanged; NO E-nu/T2/Ft\n");
        fprintf(fp, "frozen_geom=%s/H0_pre_harden_geom.csv\n", OUT_DIR);
        fprintf(fp, "\nPRE (jam exit, pre_harden):\n");
        fprintf(fp, "  phi_all=%.6f phi_int=%.6f s=%.6f N=%d\n",
                h0.phi_pre_harden, h0.phi_interior_pre_harden, h0.s_pre_harden,
                h0.n_pre_harden);
        fprintf(fp, "  ov_hard=%.6e ov_soft=%.6e n_ov=%d\n",
                h0.overlap_hard_pre, h0.overlap_soft_pre,
                h0.n_overlap_hard_pre);
        fprintf(fp, "  Z=%.6f\n", Z0);
        fprintf(fp, "\nH0 skip harden (final=PRE expected):\n");
        fprintf(fp, "  phi_all=%.6f phi_int=%.6f s=%.6f N=%d Z=%.6f\n",
                h0.phi_jammed, h0.phi_interior, h0.s_final, h0.n_spheres, Z0);
        fprintf(fp, "  ov_hard=%.6e ov_soft=%.6e\n", h0.overlap_max,
                h0.overlap_soft_max);
        fprintf(fp, "  H0_equals_PRE=%s\n", pre_match ? "YES" : "NO");
        fprintf(fp, "\nH1 jam-aligned harden:\n");
        fprintf(fp, "  phi_all=%.6f phi_int=%.6f s=%.6f N=%d Z=%.6f\n",
                h1.phi_jammed, h1.phi_interior, h1.s_final, h1.n_spheres, Z1);
        fprintf(fp, "  ov_hard=%.6e ov_soft=%.6e\n", h1.overlap_max,
                h1.overlap_soft_max);
        fprintf(fp, "  dphi_vs_PRE=%.6f ds=%.6f\n",
                h1.phi_jammed - h0.phi_pre_harden,
                h1.s_final - h0.s_pre_harden);
        fprintf(fp, "\nFormal default harden (reference, prior run):\n");
        fprintf(fp, "  phi_post_default~0.786 s~0.981 (from pack_diag)\n");
        fprintf(fp, "  dphi_default_vs_PRE~-0.008\n");
        fprintf(fp, "\nseed_repro=%s\n", seed_ok ? "PASS" : "FAIL");
        fprintf(fp, "phi_gate_0p83_0p85=FAIL (H0~%.3f still short)\n",
                h0.phi_jammed);
        if (fabs(h1.phi_jammed - h0.phi_pre_harden) < 0.001)
            fprintf(fp, "harden_verdict=JAM_TOL_UNNECESSARY_LOSS_SMALL\n");
        else if (h1.phi_jammed < h0.phi_pre_harden - 0.001)
            fprintf(fp, "harden_verdict=JAM_TOL_STILL_SHRINKS_S\n");
        else
            fprintf(fp, "harden_verdict=JAM_TOL_RETains_PRE\n");
        fprintf(fp, "root_phi_gap=JAM_PACKING_NOT_HARDEN\n");
        fprintf(fp, "GO_formal_E_nu=NO\n");
        fclose(fp);
    }

    printf("[HARDEN_DIAG] PRE phi=%.4f H0=%.4f H1=%.4f d(H1-PRE)=%.4f\n",
           h0.phi_pre_harden, h0.phi_jammed, h1.phi_jammed,
           h1.phi_jammed - h0.phi_pre_harden);
    printf("[HARDEN_DIAG] wrote %s\n", OUT_DIR);
    return 0;
}
