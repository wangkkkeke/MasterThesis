/*
 * J3 local refinement probe (NOT formal packing / NOT calibration).
 * Stronger J3: quench_mult=4, requench_rounds=4, harden SKIP.
 * Success requires phi in [0.83,0.85] AND ov/Z/orient/R-family/seed OK.
 * First phi>=0.83 alone is ONLY a candidate.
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
#define OUT_DIR       "Result/CALIB_M2_j3_refine"
#define OV_HARD_OK    2.0e-6 /* soft residual scale; not "buy phi with overlap" */
#define Z_INT_LO      3.7
#define Z_INT_HI      5.0
#define ANISO_MAX     1.8 /* max/min of 3 angle thirds */

static void ensure_dir(const char *p) { MKDIR(p); }

static void fill_j3(RectDensePackConfig *cfg, unsigned int seed,
                    const char *traj, const char *acc, const char *cand)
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
    cfg->max_stage = 250;
    cfg->max_recov = 800;
    cfg->iter_per_stage = 2000;
    cfg->shake_frac = 0.08;
    cfg->shake_per_level = 4;
    cfg->max_insert = 400;
    cfg->void_step_div = 4;
    cfg->drift_frac = DRIFT_FRAC;
    cfg->harden_policy = RECT_HARDEN_SKIP;
    cfg->jam_quench_mult = 4;
    cfg->jam_requench_rounds = 4;
    cfg->jam_accept_check_hard = 1;
    cfg->jam_alpha_z = ALPHA_BOND;
    cfg->jam_phi_cand_gate = 0.83;
    if (traj) {
        strncpy(cfg->jam_traj_path, traj, sizeof(cfg->jam_traj_path) - 1);
    }
    if (acc) {
        strncpy(cfg->jam_accept_metrics_path, acc,
                sizeof(cfg->jam_accept_metrics_path) - 1);
    }
    if (cand) {
        strncpy(cfg->jam_phi_cand_path, cand, sizeof(cfg->jam_phi_cand_path) - 1);
    }
}

static int run_once(unsigned int seed, const char *tag, RectDensePackReport *rep)
{
    RectDensePackConfig cfg;
    char traj[512], acc[512], cand[512];
    snprintf(traj, sizeof(traj), "%s/traj_%s.csv", OUT_DIR, tag);
    snprintf(acc, sizeof(acc), "%s/accept_%s.csv", OUT_DIR, tag);
    snprintf(cand, sizeof(cand), "%s/cand_phi083_%s.csv", OUT_DIR, tag);
    fill_j3(&cfg, seed, traj, acc, cand);
    if (prototype_initialize(8, 8, 6000, 120000) != 0) return -1;
    if (sphere_generate_rect_random_dense(&cfg, rep) != 0) {
        prototype_finalize();
        return -2;
    }
    prototype_finalize();
    return 0;
}

static int gate_ok(const RectDensePackReport *r)
{
    int phi_ok =
        (r->phi_pre_harden >= 0.83 && r->phi_pre_harden <= 0.85);
    int ov_ok = (r->overlap_hard_pre <= OV_HARD_OK);
    int z_ok = (r->Z_int_exit >= Z_INT_LO && r->Z_int_exit <= Z_INT_HI);
    int an_ok = (r->orient_aniso_exit > 0.0 && r->orient_aniso_exit <= ANISO_MAX);
    int r_ok = (r->s_pre_harden > 1e-18 &&
                r->R_min_actual / r->s_pre_harden >= R_MIN * 0.999 &&
                r->R_max_actual / r->s_pre_harden <= R_MAX * 1.001);
    return phi_ok && ov_ok && z_ok && an_ok && r_ok;
}

/* Scan accept CSV: find first phi>=0.83; report neighbor rows quality. */
static void analyze_accepts(const char *path, FILE *vout)
{
    FILE *fp = fopen(path, "r");
    char line[1024];
    int idx, stage, n, n_ov, r_ok;
    double s, phi_a, phi_i, ov, Za, Zi, aniso, ulo, uhi;
    int found = -1;
    int rows = 0;
    double best_phi = 0.0;
    int best_idx = -1;
    typedef struct {
        int idx, stage, n, n_ov, r_ok;
        double s, phi_a, phi_i, ov, Za, Zi, aniso;
    } Acc;
    Acc buf[512];
    int nb = 0;

    if (!fp) {
        fprintf(vout, "accept_file=MISSING\n");
        return;
    }
    if (!fgets(line, sizeof(line), fp)) {
        fclose(fp);
        return;
    }
    while (fgets(line, sizeof(line), fp) && nb < 512) {
        if (sscanf(line, "%d,%d,%lf,%d,%lf,%lf,%lf,%d,%lf,%lf,%lf,%lf,%lf,%d",
                   &idx, &stage, &s, &n, &phi_a, &phi_i, &ov, &n_ov, &Za, &Zi,
                   &aniso, &ulo, &uhi, &r_ok) != 14)
            continue;
        buf[nb].idx = idx;
        buf[nb].stage = stage;
        buf[nb].s = s;
        buf[nb].n = n;
        buf[nb].phi_a = phi_a;
        buf[nb].phi_i = phi_i;
        buf[nb].ov = ov;
        buf[nb].n_ov = n_ov;
        buf[nb].Za = Za;
        buf[nb].Zi = Zi;
        buf[nb].aniso = aniso;
        buf[nb].r_ok = r_ok;
        if (phi_a > best_phi) {
            best_phi = phi_a;
            best_idx = nb;
        }
        if (found < 0 && phi_a >= 0.83) found = nb;
        nb++;
        rows++;
    }
    fclose(fp);

    fprintf(vout, "accept_rows=%d best_phi=%.6f best_idx=%d\n", rows, best_phi,
            best_idx);
    if (found < 0) {
        fprintf(vout, "first_phi083=NONE\n");
        if (best_idx >= 0) {
            Acc *b = &buf[best_idx];
            fprintf(vout,
                    "best_accept: idx=%d s=%.6f phi=%.6f phi_int=%.6f "
                    "ov=%.3e n_ov=%d Z_int=%.3f aniso=%.3f Rfam=%d\n",
                    b->idx, b->s, b->phi_a, b->phi_i, b->ov, b->n_ov, b->Zi,
                    b->aniso, b->r_ok);
        }
        return;
    }
    fprintf(vout, "first_phi083_idx=%d (candidate only)\n", buf[found].idx);
    {
        int k;
        for (k = found - 1; k <= found + 1; ++k) {
            Acc *a;
            int ov_ok, z_ok, an_ok, phi_band;
            if (k < 0 || k >= nb) continue;
            a = &buf[k];
            ov_ok = (a->ov <= OV_HARD_OK);
            z_ok = (a->Zi >= Z_INT_LO && a->Zi <= Z_INT_HI);
            an_ok = (a->aniso > 0.0 && a->aniso <= ANISO_MAX);
            phi_band = (a->phi_a >= 0.83 && a->phi_a <= 0.85);
            fprintf(vout,
                    "neighbor[%s]: idx=%d s=%.6f phi=%.6f phi_int=%.6f "
                    "ov=%.3e n_ov=%d Z_int=%.3f aniso=%.3f Rfam=%d "
                    "phi_band=%s ov_ok=%s z_ok=%s aniso_ok=%s\n",
                    (k == found) ? "HIT" : ((k < found) ? "PREV" : "NEXT"),
                    a->idx, a->s, a->phi_a, a->phi_i, a->ov, a->n_ov, a->Zi,
                    a->aniso, a->r_ok, phi_band ? "Y" : "N", ov_ok ? "Y" : "N",
                    z_ok ? "Y" : "N", an_ok ? "Y" : "N");
        }
    }
}

int main(void)
{
    RectDensePackReport a, b;
    char path[512];
    FILE *fp;
    int seed_ok, exit_ok;

    ensure_dir("Result");
    ensure_dir(OUT_DIR);

    printf("[J3_REFINE] quench_mult=4 requench=4 harden=SKIP gate=[0.83,0.85]\n");
    if (run_once(SEED, "A", &a) != 0) {
        fprintf(stderr, "[J3_REFINE] run A failed\n");
        return 1;
    }
    if (run_once(SEED, "B_twin", &b) != 0) {
        fprintf(stderr, "[J3_REFINE] run B failed\n");
        return 2;
    }

    seed_ok = (a.n_spheres == b.n_spheres &&
               fabs(a.phi_pre_harden - b.phi_pre_harden) < 1e-12 &&
               fabs(a.s_pre_harden - b.s_pre_harden) < 1e-12 &&
               a.n_overlap_hard_pre == b.n_overlap_hard_pre);
    exit_ok = gate_ok(&a);

    snprintf(path, sizeof(path), "%s/summary.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp,
                "run,seed,N,s,phi_all,phi_int,ov_hard,n_ov,Z_all,Z_int,"
                "orient_aniso,phi_cand,s_cand,cand_captured\n");
        fprintf(fp,
                "A,%u,%d,%.8f,%.8f,%.8f,%.6e,%d,%.6f,%.6f,%.4f,%.8f,%.8f,%d\n",
                SEED, a.n_spheres, a.s_pre_harden, a.phi_pre_harden,
                a.phi_interior_pre_harden, a.overlap_hard_pre,
                a.n_overlap_hard_pre, a.Z_all_exit, a.Z_int_exit,
                a.orient_aniso_exit, a.phi_cand, a.s_cand, a.phi_cand_captured);
        fprintf(fp,
                "B_twin,%u,%d,%.8f,%.8f,%.8f,%.6e,%d,%.6f,%.6f,%.4f,%.8f,%.8f,"
                "%d\n",
                SEED, b.n_spheres, b.s_pre_harden, b.phi_pre_harden,
                b.phi_interior_pre_harden, b.overlap_hard_pre,
                b.n_overlap_hard_pre, b.Z_all_exit, b.Z_int_exit,
                b.orient_aniso_exit, b.phi_cand, b.s_cand, b.phi_cand_captured);
        fclose(fp);
    }

    snprintf(path, sizeof(path), "%s/verdict.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "J3 refinement probe\n");
        fprintf(fp, "NOT formal packing; harden SKIP; Lock unchanged\n");
        fprintf(fp, "params: quench_mult=4 requench_rounds=4 ds_tol=1e-4\n");
        fprintf(fp, "\nEXIT A:\n");
        fprintf(fp, "  phi_all=%.6f phi_int=%.6f s=%.6f\n", a.phi_pre_harden,
                a.phi_interior_pre_harden, a.s_pre_harden);
        fprintf(fp, "  ov_hard=%.6e n_ov=%d\n", a.overlap_hard_pre,
                a.n_overlap_hard_pre);
        fprintf(fp, "  Z_all=%.4f Z_int=%.4f orient_aniso=%.4f\n", a.Z_all_exit,
                a.Z_int_exit, a.orient_aniso_exit);
        fprintf(fp, "  phi_cand_captured=%d phi_cand=%.6f s_cand=%.6f\n",
                a.phi_cand_captured, a.phi_cand, a.s_cand);
        fprintf(fp, "  seed_repro=%s\n", seed_ok ? "PASS" : "FAIL");
        fprintf(fp, "\nACCEPT PATH:\n");
        analyze_accepts(OUT_DIR "/accept_A.csv", fp);
        fprintf(fp, "\nQ1_natural_phi_band_0p83_0p85=%s\n",
                exit_ok ? "YES" : "NO");
        if (!exit_ok) {
            fprintf(fp, "Q2_stuck_mechanism=");
            if (a.phi_pre_harden < 0.83)
                fprintf(fp, "PHI_SHORT");
            else if (a.overlap_hard_pre > OV_HARD_OK)
                fprintf(fp, "OVERLAP_TOO_HIGH");
            else if (a.Z_int_exit < Z_INT_LO || a.Z_int_exit > Z_INT_HI)
                fprintf(fp, "Z_INT_OUT_OF_BAND");
            else if (a.orient_aniso_exit > ANISO_MAX)
                fprintf(fp, "ORIENT_ANISO");
            else
                fprintf(fp, "OTHER_GATE");
            fprintf(fp, " (exit_phi=%.4f s=%.4f; growth near s~1 with residual "
                        "soft contacts)\n",
                    a.phi_pre_harden, a.s_pre_harden);
        } else {
            fprintf(fp, "Q2_stuck_mechanism=N/A\n");
        }
        fprintf(fp, "NOTE: first phi>=0.83 is candidate only; see neighbors.\n");
        fprintf(fp, "GO_formal_E_nu=NO\n");
        fclose(fp);
    }

    printf("[J3_REFINE] phi=%.4f s=%.4f ov=%.3e Z_int=%.3f cand=%d "
           "seed=%s gate=%s\n",
           a.phi_pre_harden, a.s_pre_harden, a.overlap_hard_pre, a.Z_int_exit,
           a.phi_cand_captured, seed_ok ? "PASS" : "FAIL",
           exit_ok ? "PASS" : "FAIL");
    printf("[J3_REFINE] wrote %s\n", OUT_DIR);
    return 0;
}
