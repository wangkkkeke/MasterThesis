/*
 * Jam densification path sensitivity (NOT formal calibration).
 * Cases:
 *   B0  baseline (quench_mult=1, no requench)
 *   J1  thorough quench (quench_mult=4)
 *   J3  requench + retry expand after rearrange (mult=2, requench_rounds=2)
 * All: harden SKIP; same seed/R family; no kn/ks/Ft.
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
#define OUT_DIR       "Result/CALIB_M2_jam_sens"
#define MAX_PAIR      200000

typedef struct { int i, j; } Pair;
static Pair g_pairs[MAX_PAIR];
static int g_npair;

static void ensure_dir(const char *p) { MKDIR(p); }

static void fill_base(RectDensePackConfig *cfg)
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
    cfg->seed = SEED;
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
    cfg->harden_policy = RECT_HARDEN_SKIP;
    cfg->jam_accept_check_hard = 1;
    cfg->jam_quench_mult = 1;
    cfg->jam_requench_rounds = 0;
}

static int build_alpha(double alpha)
{
    int i, j;
    g_npair = 0;
    for (i = 0; i < sphere_num; ++i) {
        for (j = i + 1; j < sphere_num; ++j) {
            double dx = sphere_x[i] - sphere_x[j];
            double dy = sphere_y[i] - sphere_y[j];
            double d = sqrt(dx * dx + dy * dy);
            if (d > alpha * (sphere_radius[i] + sphere_radius[j])) continue;
            if (g_npair >= MAX_PAIR) return -1;
            g_pairs[g_npair].i = i;
            g_pairs[g_npair].j = j;
            g_npair++;
        }
    }
    return 0;
}

static void z_regions(double *Z_all, double *Z_int, double *Z_bnd, int *n_int,
                      int *n_bnd)
{
    int *deg = (int *)calloc((size_t)sphere_num, sizeof(int));
    double Rmean = 0.0, band;
    int p, i, ni = 0, nb = 0;
    double sa = 0.0, si = 0.0, sb = 0.0;
    if (!deg) {
        *Z_all = *Z_int = *Z_bnd = 0.0;
        *n_int = *n_bnd = 0;
        return;
    }
    for (i = 0; i < sphere_num; ++i) Rmean += sphere_radius[i];
    Rmean /= (double)sphere_num;
    band = 2.0 * Rmean;
    for (p = 0; p < g_npair; ++p) {
        deg[g_pairs[p].i]++;
        deg[g_pairs[p].j]++;
    }
    for (i = 0; i < sphere_num; ++i) {
        int bnd = (fabs(sphere_x[i]) > 0.5 * CAL_W - band) ||
                  (fabs(sphere_y[i]) > 0.5 * CAL_H - band);
        sa += (double)deg[i];
        if (bnd) {
            sb += (double)deg[i];
            nb++;
        } else {
            si += (double)deg[i];
            ni++;
        }
    }
    *Z_all = sa / (double)sphere_num;
    *Z_int = (ni > 0) ? si / (double)ni : 0.0;
    *Z_bnd = (nb > 0) ? sb / (double)nb : 0.0;
    *n_int = ni;
    *n_bnd = nb;
    free(deg);
}

static void write_orient(const char *path)
{
    FILE *fp = fopen(path, "w");
    int hist[18] = {0};
    int p, k;
    double bin = 90.0 / 18.0;
    if (!fp) return;
    for (p = 0; p < g_npair; ++p) {
        double dx = sphere_x[g_pairs[p].j] - sphere_x[g_pairs[p].i];
        double dy = sphere_y[g_pairs[p].j] - sphere_y[g_pairs[p].i];
        double ang = fabs(atan2(dy, dx)) * 180.0 / M_PI;
        if (ang > 90.0) ang = 180.0 - ang;
        k = (int)floor(ang / bin);
        if (k < 0) k = 0;
        if (k >= 18) k = 17;
        hist[k]++;
    }
    fprintf(fp, "deg_lo,deg_hi,count\n");
    for (k = 0; k < 18; ++k)
        fprintf(fp, "%.2f,%.2f,%d\n", k * bin, (k + 1) * bin, hist[k]);
    fclose(fp);
}

typedef struct {
    const char *name;
    int quench_mult;
    int requench_rounds;
} CaseDef;

static int run_case(const CaseDef *cd, FILE *summary)
{
    RectDensePackConfig cfg;
    RectDensePackReport rep;
    char traj[512], orient[512];
    double Za, Zi, Zb;
    int ni, nb;
    int rc;

    fill_base(&cfg);
    cfg.jam_quench_mult = cd->quench_mult;
    cfg.jam_requench_rounds = cd->requench_rounds;
    snprintf(traj, sizeof(traj), "%s/traj_%s.csv", OUT_DIR, cd->name);
    snprintf(orient, sizeof(orient), "%s/orient_%s.csv", OUT_DIR, cd->name);
    strncpy(cfg.jam_traj_path, traj, sizeof(cfg.jam_traj_path) - 1);

    printf("[JAM_SENS] === %s  mult=%d requench=%d ===\n", cd->name,
           cd->quench_mult, cd->requench_rounds);
    if (prototype_initialize(8, 8, 6000, 120000) != 0) return -1;
    rc = sphere_generate_rect_random_dense(&cfg, &rep);
    if (rc != 0) {
        prototype_finalize();
        return -2;
    }
    if (build_alpha(ALPHA_BOND) != 0) {
        prototype_finalize();
        return -3;
    }
    z_regions(&Za, &Zi, &Zb, &ni, &nb);
    write_orient(orient);

    fprintf(summary,
            "%s,%u,%d,%d,%d,%.8f,%.8f,%.8f,%.8f,%.6e,%.6e,%d,%.6f,%.6f,%.6f,"
            "%d,%d,%d,%d\n",
            cd->name, SEED, cd->quench_mult, cd->requench_rounds, rep.n_spheres,
            rep.phi_pre_harden, rep.phi_interior_pre_harden, rep.s_pre_harden,
            rep.phi_jammed, rep.overlap_hard_pre, rep.overlap_soft_pre,
            rep.n_overlap_hard_pre, Za, Zi, Zb, ni, nb, rep.stages_used,
            rep.recov_used);
    printf("[JAM_SENS] %s phi=%.4f s=%.4f ov_h=%.3e n_ov=%d Z_int=%.3f\n",
           cd->name, rep.phi_pre_harden, rep.s_pre_harden, rep.overlap_hard_pre,
           rep.n_overlap_hard_pre, Zi);
    prototype_finalize();
    return 0;
}

int main(void)
{
    CaseDef cases[3];
    FILE *fp;
    char path[512];
    int i;

    cases[0].name = "B0";
    cases[0].quench_mult = 1;
    cases[0].requench_rounds = 0;
    cases[1].name = "J1";
    cases[1].quench_mult = 4;
    cases[1].requench_rounds = 0;
    cases[2].name = "J3";
    cases[2].quench_mult = 2;
    cases[2].requench_rounds = 2;

    ensure_dir("Result");
    ensure_dir(OUT_DIR);

    snprintf(path, sizeof(path), "%s/compare.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (!fp) return 1;
    fprintf(fp,
            "case,seed,quench_mult,requench_rounds,N,phi_all,phi_int,s,"
            "phi_final_same,ov_hard,ov_soft,n_ov_hard,Z_all,Z_int,Z_bnd,"
            "n_int,n_bnd,stages,recov\n");

    for (i = 0; i < 3; ++i) {
        if (run_case(&cases[i], fp) != 0) {
            fprintf(stderr, "[JAM_SENS] case %s failed\n", cases[i].name);
            fclose(fp);
            return 2;
        }
    }
    fclose(fp);

    snprintf(path, sizeof(path), "%s/verdict.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "Jam densification sensitivity (harden SKIP)\n");
        fprintf(fp, "NOT formal; Lock unchanged; NO E-nu/T2/Ft\n");
        fprintf(fp, "B0: baseline quench_mult=1\n");
        fprintf(fp, "J1: quench_mult=4 (thorough quench)\n");
        fprintf(fp, "J3: quench_mult=2 + requench_rounds=2 + retry expand\n");
        fprintf(fp, "See compare.csv and traj_*.csv for s-phi-ov curves.\n");
        fprintf(fp, "Success: ov_max down AND s/phi up vs B0; Z_int~4.\n");
        fprintf(fp, "GO_formal_E_nu=NO\n");
        fclose(fp);
    }
    printf("[JAM_SENS] wrote %s\n", OUT_DIR);
    return 0;
}
