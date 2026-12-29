/*
 * M2 packing densification diagnostic (NOT calibration).
 * Path: pack(drift→void-fill→jam) → case-C alpha network metrics.
 * No E–ν formal, no Ft, no T2, no Lock gate change.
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
#define OUT_DIR       "Result/CALIB_M2_pack_diag"
#define MAX_PAIR      200000

typedef struct {
    int i, j;
} Pair;

static Pair g_pairs[MAX_PAIR];
static int g_npair;

static void ensure_dir(const char *p) { MKDIR(p); }

static void fill_pack_cfg(RectDensePackConfig *cfg, unsigned int seed)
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
    printf("[PACK_DIAG] ALPHA pairs alpha=%.3f n=%d\n", alpha, g_npair);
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

static void write_orient(FILE *fp)
{
    int hist[18];
    int p, k;
    double bin = 90.0 / 18.0;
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
}

static void write_R_hist(FILE *fp)
{
    int hist[10];
    int i, k;
    double lo = R_MIN, hi = R_MAX, w;
    memset(hist, 0, sizeof(hist));
    w = (hi - lo) / 10.0;
    if (w < 1e-18) w = 1e-18;
    for (i = 0; i < sphere_num; ++i) {
        double R = sphere_radius[i];
        k = (int)floor((R - lo) / w);
        if (k < 0) k = 0;
        if (k >= 10) k = 9;
        hist[k]++;
    }
    fprintf(fp, "R_bin_lo,R_bin_hi,count,R_contract_lo,R_contract_hi\n");
    for (k = 0; k < 10; ++k)
        fprintf(fp, "%.6e,%.6e,%d,%.6e,%.6e\n", lo + k * w, lo + (k + 1) * w,
                hist[k], R_MIN, R_MAX);
}

static int pack_run(unsigned int seed, RectDensePackReport *prep)
{
    RectDensePackConfig cfg;
    char audit_path[512];
    fill_pack_cfg(&cfg, seed);
    snprintf(audit_path, sizeof(audit_path), "%s/drift_audit.csv", OUT_DIR);
    strncpy(cfg.drift_audit_path, audit_path, sizeof(cfg.drift_audit_path) - 1);
    cfg.drift_audit_path[sizeof(cfg.drift_audit_path) - 1] = '\0';
    if (prototype_initialize(8, 8, 6000, 120000) != 0) return -1;
    if (sphere_generate_rect_random_dense(&cfg, prep) != 0) return -2;
    return 0;
}

static void write_row(FILE *fp, const char *tag, unsigned int seed,
                      const RectDensePackReport *prep, double Zmean, int Zmin,
                      int Zmax)
{
    double u_lo = (prep->s_final > 1e-18) ? prep->R_min_actual / prep->s_final
                                          : 0.0;
    double u_hi = (prep->s_final > 1e-18) ? prep->R_max_actual / prep->s_final
                                          : 0.0;
    int r_ok = (u_lo >= R_MIN * 0.999 && u_hi <= R_MAX * 1.001);
    fprintf(fp,
            "%s,%u,%d,%d,%d,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%d,%.6e,%.6e,%.6e,%d,"
            "%.6f,%d,%d,%d,%.6e,%.6e,%d,%s\n",
            tag, seed, prep->n_spheres, prep->n_inserted, prep->n_drift,
            prep->phi_jammed, prep->phi_interior, prep->s_final,
            prep->s_pre_harden, prep->phi_pre_harden,
            prep->phi_interior_pre_harden, prep->n_pre_harden,
            prep->R_min_actual, prep->R_max_actual, prep->R_mean, g_npair,
            Zmean, Zmin, Zmax, prep->n_overlap_pairs, prep->overlap_max,
            prep->overlap_sum, prep->converged, r_ok ? "KEEP" : "CHANGED");
}

int main(void)
{
    RectDensePackReport a, b;
    char path[512];
    FILE *fp;
    double Za, Zb;
    int Zmina, Zmaxa, Zminb, Zmaxb;
    int phi_ok, z_ok, ov_ok, seed_ok;

    ensure_dir("Result");
    ensure_dir(OUT_DIR);

    printf("[PACK_DIAG] drift_frac=%.3f alpha=%.2f target_phi_band=[0.83,0.85]\n",
           DRIFT_FRAC, ALPHA_BOND);

    if (pack_run(SEED, &a) != 0) {
        fprintf(stderr, "[PACK_DIAG] pack A failed\n");
        return 1;
    }
    if (build_alpha_pairs(ALPHA_BOND) != 0) return 2;
    z_stats(&Za, &Zmina, &Zmaxa);

    snprintf(path, sizeof(path), "%s/orient_C_alpha.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        write_orient(fp);
        fclose(fp);
    }
    snprintf(path, sizeof(path), "%s/R_hist.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        write_R_hist(fp);
        fclose(fp);
    }

    snprintf(path, sizeof(path), "%s/pack_metrics.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (!fp) return 3;
    fprintf(fp,
            "run,seed,N,n_inserted,n_drift,phi_all,phi_interior,s_final,"
            "s_pre_harden,phi_pre_harden,phi_int_pre_harden,n_pre_harden,"
            "Rmin,Rmax,Rmean,Nbond,Z_mean,Z_min,Z_max,n_overlap_pairs,"
            "overlap_max,overlap_sum,converged,R_family\n");
    write_row(fp, "A", SEED, &a, Za, Zmina, Zmaxa);
    prototype_finalize();

    if (pack_run(SEED, &b) != 0) {
        fprintf(stderr, "[PACK_DIAG] pack B (seed twin) failed\n");
        fclose(fp);
        return 4;
    }
    if (build_alpha_pairs(ALPHA_BOND) != 0) {
        fclose(fp);
        return 5;
    }
    z_stats(&Zb, &Zminb, &Zmaxb);
    write_row(fp, "B_seed_twin", SEED, &b, Zb, Zminb, Zmaxb);
    fclose(fp);
    prototype_finalize();

    phi_ok = (a.phi_jammed >= 0.83 && a.phi_jammed <= 0.85);
    z_ok = (Za >= 3.5 && Za <= 4.5);
    ov_ok = (a.n_overlap_pairs == 0 || a.overlap_max < 1e-12);
    seed_ok = (a.n_spheres == b.n_spheres &&
               fabs(a.phi_jammed - b.phi_jammed) < 1e-12 &&
               fabs(a.s_final - b.s_final) < 1e-12 &&
               a.n_inserted == b.n_inserted);

    snprintf(path, sizeof(path), "%s/verdict.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "M2 packing diagnostic: recovery-only drift + void-fill + jam\n");
        fprintf(fp, "NOT calibration; Lock phi gate unchanged; no terminal drift\n");
        fprintf(fp, "drift_frac=%.3f (once per failed expansion only)\n", DRIFT_FRAC);
        fprintf(fp, "phi_all=%.6f phi_interior=%.6f band=[0.83,0.85]\n",
                a.phi_jammed, a.phi_interior);
        fprintf(fp, "pre_harden: s=%.6f N=%d phi_all=%.6f phi_int=%.6f\n",
                a.s_pre_harden, a.n_pre_harden, a.phi_pre_harden,
                a.phi_interior_pre_harden);
        fprintf(fp, "post_harden: s=%.6f N=%d phi_all=%.6f phi_int=%.6f\n",
                a.s_final, a.n_spheres, a.phi_jammed, a.phi_interior);
        fprintf(fp, "delta_harden: ds=%.6f dphi_all=%.6f dN=%d\n",
                a.s_final - a.s_pre_harden,
                a.phi_jammed - a.phi_pre_harden,
                a.n_spheres - a.n_pre_harden);
        fprintf(fp, "N=%d n_ins=%d n_drift=%d Z_caseC=%.6f\n", a.n_spheres,
                a.n_inserted, a.n_drift, Za);
        fprintf(fp, "overlap_max=%.6e n_ov=%d\n", a.overlap_max,
                a.n_overlap_pairs);
        fprintf(fp, "R=[%.6e,%.6e] mean=%.6e unit_family=%s\n", a.R_min_actual,
                a.R_max_actual, a.R_mean,
                (a.s_final > 1e-18 &&
                 a.R_min_actual / a.s_final >= R_MIN * 0.999 &&
                 a.R_max_actual / a.s_final <= R_MAX * 1.001)
                    ? "KEEP"
                    : "CHANGED");
        fprintf(fp, "drift_audit=%s/drift_audit.csv\n", OUT_DIR);
        fprintf(fp, "seed_repro=%s\n", seed_ok ? "PASS" : "FAIL");
        fprintf(fp, "phi_gate=%s\n", phi_ok ? "PASS_BAND" : "FAIL_SHORT");
        fprintf(fp, "Z_gate=%s\n", z_ok ? "PASS" : "FAIL");
        fprintf(fp, "overlap_gate=%s\n", ov_ok ? "PASS" : "FAIL");
        fprintf(fp, "GO_formal_E_nu=NO\n");
        fclose(fp);
    }

    printf("[PACK_DIAG] phi_all=%.4f phi_int=%.4f Z=%.3f n_ins=%d n_drift=%d "
           "ov=%d seed_repro=%s\n",
           a.phi_jammed, a.phi_interior, Za, a.n_inserted, a.n_drift,
           a.n_overlap_pairs, seed_ok ? "PASS" : "FAIL");
    printf("[PACK_DIAG] wrote %s\n", OUT_DIR);
    return 0;
}
