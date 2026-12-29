/*
 * M2 Fabric Acceptance Filter — small probe (NO E-nu).
 * Fixed N+{Ri}; existing packing; arrangement_seed only.
 * Logs ALL attempts; draft F<=0.015 is provisional column only.
 * Does NOT edit configurations, freeze gate, lock kn, or open T2.
 * BUILD_STAMP=fabric_accept_probe_20260826
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "proto_types.h"
#include "sphere_pack_rect_dense.h"
#include "candidate_pair.h"
#include "interaction_build.h"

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

#define OUT_DIR          "Result/CALIB_M2_fabric_accept_probe"
#define CAL_W            0.048
#define CAL_H            0.100
#define CAL_THICKNESS    0.005
#define CAL_RHO          2000.0
#define CAL_PHI          0.84
#define R_MIN            0.0016
#define R_MAX            0.0024
#define COMPOSITION_SEED 20260819u
#define ARR_SEED0        20260819u
#define N_TRY            24
#define DRAFT_F_GATE     0.015
#define GAP_TOL          1.0e-9
#define GAP_REL          0.01
#define KN_DUMMY         4.0e8
#define KS_DUMMY         1.16e8

static double g_Rmean;

typedef struct {
    unsigned int seed;
    int ok;
    int N, Nb;
    double phi_int, Z_int, fabric;
    int dir_x, dir_y, dir_diag;
    double frac_ortho;
} Attempt;

static unsigned int g_rng = 1u;
static void rng_seed(unsigned int s) { g_rng = (s != 0u) ? s : 1u; }
static double rng_u01(void)
{
    g_rng ^= (g_rng << 13);
    g_rng ^= (g_rng >> 17);
    g_rng ^= (g_rng << 5);
    return (double)(g_rng & 0x00FFFFFFu) / (double)0x01000000u;
}

static int cmp_desc_d(const void *a, const void *b)
{
    double da = *(const double *)a, db = *(const double *)b;
    if (da < db) return 1;
    if (da > db) return -1;
    return 0;
}

static void ensure_dirs(void)
{
    MKDIR("Result");
    MKDIR(OUT_DIR);
    MKDIR(OUT_DIR "/report");
}

static int build_master_units(double **units_out, int *n_out)
{
    double area = CAL_W * CAL_H, ER2, *u;
    int N0, i;
    if (R_MAX - R_MIN > 1e-18)
        ER2 = (R_MAX * R_MAX * R_MAX - R_MIN * R_MIN * R_MIN) /
              (3.0 * (R_MAX - R_MIN));
    else
        ER2 = R_MIN * R_MIN;
    N0 = (int)floor(CAL_PHI * area / (M_PI * ER2) + 0.5);
    if (N0 < 2) return -1;
    u = (double *)malloc(sizeof(double) * (size_t)N0);
    if (!u) return -1;
    rng_seed(COMPOSITION_SEED);
    for (i = 0; i < N0; ++i)
        u[i] = R_MIN + (R_MAX - R_MIN) * rng_u01();
    qsort(u, (size_t)N0, sizeof(double), cmp_desc_d);
    *units_out = u;
    *n_out = N0;
    return 0;
}

static void fill_cfg(RectDensePackConfig *cfg, unsigned int arr,
                     const double *units, int n_units)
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
    cfg->seed = COMPOSITION_SEED;
    cfg->sep_eps = 1.0e-9;
    cfg->s_start = 0.85;
    cfg->ds_init = 0.02;
    cfg->ds_tol = 1.0e-4;
    cfg->max_stage = 200;
    cfg->max_recov = 600;
    cfg->iter_per_stage = 2000;
    cfg->shake_frac = 0.08;
    cfg->shake_per_level = 4;
    cfg->max_insert = 0;
    cfg->void_step_div = 4;
    cfg->drift_frac = 0.25;
    cfg->harden_policy = RECT_HARDEN_SKIP;
    cfg->jam_quench_mult = 2;
    cfg->jam_requench_rounds = 2;
    cfg->unit_preset = units;
    cfg->n_preset = n_units;
    cfg->arrangement_seed = arr;
    cfg->lock_composition = 1;
}

static double phi_int_now(void)
{
    double band = 2.0 * g_Rmean;
    double hw = 0.5 * CAL_W - band, hh = 0.5 * CAL_H - band, s = 0.0;
    int i;
    if (hw <= 0.0 || hh <= 0.0) return 0.0;
    for (i = 0; i < sphere_num; ++i) {
        if (fabs(sphere_x[i]) > hw || fabs(sphere_y[i]) > hh) continue;
        s += sphere_radius[i] * sphere_radius[i];
    }
    return M_PI * s / (4.0 * hw * hh);
}

static int install_contact(void)
{
    CandidateList cands;
    int i, j, b;
    bond_num = 0;
    if (bond_sphereA) bond_sphereA[0] = -1;
    if (bond_sphereB) bond_sphereB[0] = -1;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = GAP_TOL;
    proto_bond_rcut = 0.0;
    proto_sphere_radius = g_Rmean;
    proto_bond_mech_law = BOND_MECH_SPRING_CENTER;
    proto_pp_interaction_law = PP_LAW_BOND_LED;
    if (candidate_list_init(&cands, proto_cap_bond) != 0) return -1;
    for (i = 0; i < sphere_num; ++i) {
        for (j = i + 1; j < sphere_num; ++j) {
            double d = hypot(sphere_x[i] - sphere_x[j],
                             sphere_y[i] - sphere_y[j]);
            double sumR = sphere_radius[i] + sphere_radius[j];
            double gap = d - sumR;
            double tol = GAP_REL * sumR;
            if (tol < GAP_TOL) tol = GAP_TOL;
            if (gap > tol) continue;
            if (candidate_list_push(&cands, i, j, d, gap, CAND_SRC_CONTACT) !=
                0) {
                candidate_list_free(&cands);
                return -2;
            }
        }
    }
    if (interaction_build_bonds_from_candidates(
            &cands, BUILD_POLICY_LEGACY_BOND_1TO1) != 0) {
        candidate_list_free(&cands);
        return -3;
    }
    candidate_list_free(&cands);
    if (bond_create() != 0) return -4;
    for (b = 0; b < bond_num; ++b) {
        bond_kn[b] = KN_DUMMY;
        bond_ks[b] = KS_DUMMY;
        bond_ft[b] = 1.0e12;
        bond_active[b] = BOND_ACTIVE;
    }
    return 0;
}

static int measure_post_pack(Attempt *a)
{
    int *deg = (int *)calloc((size_t)sphere_num, sizeof(int));
    int i, b, ni = 0;
    double band, sa = 0.0, si = 0.0;
    double Fxx = 0.0, Fyy = 0.0, Fxy = 0.0;

    memset(a, 0, sizeof(*a));
    a->seed = 0;
    g_Rmean = 0.0;
    for (i = 0; i < sphere_num; ++i) g_Rmean += sphere_radius[i];
    if (sphere_num > 0) g_Rmean /= (double)sphere_num;
    a->N = sphere_num;
    a->phi_int = phi_int_now();
    if (install_contact() != 0) {
        free(deg);
        return -1;
    }
    a->Nb = bond_num;
    band = 2.0 * g_Rmean;
    if (!deg) return -2;
    for (b = 0; b < bond_num; ++b) {
        int p = bond_sphereA[b], q = bond_sphereB[b];
        double dx = sphere_x[p] - sphere_x[q];
        double dy = sphere_y[p] - sphere_y[q];
        double d = hypot(dx, dy), ang, nx, ny;
        deg[p]++;
        deg[q]++;
        if (d < 1e-18) continue;
        nx = dx / d;
        ny = dy / d;
        Fxx += nx * nx;
        Fyy += ny * ny;
        Fxy += nx * ny;
        ang = fabs(atan2(dy, dx)) * 180.0 / M_PI;
        if (ang > 90.0) ang = 180.0 - ang;
        if (ang < 15.0) a->dir_x++;
        else if (ang > 75.0) a->dir_y++;
        else a->dir_diag++;
    }
    for (i = 0; i < sphere_num; ++i) {
        int bnd = (fabs(sphere_x[i]) > 0.5 * CAL_W - band) ||
                  (fabs(sphere_y[i]) > 0.5 * CAL_H - band);
        sa += (double)deg[i];
        if (!bnd) {
            si += (double)deg[i];
            ni++;
        }
    }
    a->Z_int = (ni > 0) ? si / (double)ni : 0.0;
    if (bond_num > 0) {
        double fxx = Fxx / (double)bond_num, fyy = Fyy / (double)bond_num;
        double fxy = Fxy / (double)bond_num;
        double tr = fxx + fyy;
        double disc = sqrt((fxx - fyy) * (fxx - fyy) + 4.0 * fxy * fxy);
        double l1 = 0.5 * (tr + disc), l2 = 0.5 * (tr - disc);
        a->frac_ortho = (double)(a->dir_x + a->dir_y) / (double)bond_num;
        if (l1 + l2 > 1e-30) a->fabric = (l1 - l2) / (l1 + l2);
    }
    free(deg);
    a->ok = 1;
    return 0;
}

static int run_attempt(Attempt *a, unsigned int arr, const double *units,
                       int n_units)
{
    RectDensePackConfig cfg;
    RectDensePackReport rep;
    memset(a, 0, sizeof(*a));
    a->seed = arr;
    fill_cfg(&cfg, arr, units, n_units);
    if (prototype_initialize(8, 8, 6000, 120000) != 0) return -1;
    if (sphere_generate_rect_random_dense(&cfg, &rep) != 0 || !rep.converged ||
        sphere_num != n_units) {
        prototype_finalize();
        return -2;
    }
    if (measure_post_pack(a) != 0) {
        prototype_finalize();
        return -3;
    }
    a->seed = arr;
    prototype_finalize();
    return 0;
}

static int cmp_attempt_f(const void *pa, const void *pb)
{
    const Attempt *a = (const Attempt *)pa, *b = (const Attempt *)pb;
    if (a->fabric < b->fabric) return -1;
    if (a->fabric > b->fabric) return 1;
    return 0;
}

static void write_reports(Attempt *att, int n)
{
    FILE *fp;
    int i, chain = 0, resamp = 0;
    int n_ok = 0;
    double fmin = 1e300, fmax = -1e300, fsum = 0.0;
    double cuts[] = {0.010, 0.015, 0.020, 0.025, 0.030, 0.040};
    int ncuts = (int)(sizeof(cuts) / sizeof(cuts[0]));
    Attempt *sorted;

    fp = fopen(OUT_DIR "/report/attempts.csv", "w");
    if (fp) {
        fprintf(fp,
                "attempt_idx,arrangement_seed,ok,N,Nb,phi_int,Z_int,fabric,"
                "frac_ortho,dir_x,dir_y,dir_diag,draft_pass_F015,status,"
                "chain_id,resample_count_in_chain,accepted_seed\n");
        for (i = 0; i < n; ++i) {
            int pass = (att[i].ok && att[i].fabric <= DRAFT_F_GATE) ? 1 : 0;
            long accepted = -1;
            const char *st;
            if (!att[i].ok) st = "PACK_FAIL";
            else if (pass) {
                st = "PASS";
                accepted = (long)att[i].seed;
            } else
                st = "FAIL";
            fprintf(fp,
                    "%d,%u,%d,%d,%d,%.8f,%.6f,%.6f,%.4f,%d,%d,%d,%d,%s,%d,%d,%ld\n",
                    i, att[i].seed, att[i].ok, att[i].N, att[i].Nb,
                    att[i].phi_int, att[i].Z_int, att[i].fabric,
                    att[i].frac_ortho, att[i].dir_x, att[i].dir_y,
                    att[i].dir_diag, pass, st, chain, resamp, accepted);
            if (!att[i].ok) {
                /* pack fail ends chain without accept */
                chain++;
                resamp = 0;
            } else if (pass) {
                chain++;
                resamp = 0;
            } else {
                resamp++;
            }
        }
        fclose(fp);
    }

    /* Resampling-chain view: sequential filter simulation on same attempts */
    fp = fopen(OUT_DIR "/report/resample_chains.csv", "w");
    if (fp) {
        int cid = 0, rc = 0;
        unsigned int origin = 0;
        fprintf(fp,
                "chain_id,original_seed,try_seed,resample_count,fabric,"
                "draft_pass_F015,status,accepted_seed\n");
        for (i = 0; i < n; ++i) {
            int pass = (att[i].ok && att[i].fabric <= DRAFT_F_GATE) ? 1 : 0;
            if (rc == 0) origin = att[i].seed;
            if (!att[i].ok) {
                fprintf(fp, "%d,%u,%u,%d,nan,0,PACK_FAIL,-1\n", cid, origin,
                        att[i].seed, rc);
                cid++;
                rc = 0;
            } else if (pass) {
                fprintf(fp, "%d,%u,%u,%d,%.6f,1,PASS,%u\n", cid, origin,
                        att[i].seed, rc, att[i].fabric, att[i].seed);
                cid++;
                rc = 0;
            } else {
                fprintf(fp, "%d,%u,%u,%d,%.6f,0,FAIL,-1\n", cid, origin,
                        att[i].seed, rc, att[i].fabric);
                rc++;
            }
        }
        if (rc > 0)
            fprintf(fp,
                    "%d,%u,-1,%d,nan,0,CHAIN_OPEN_NO_ACCEPT,-1\n", cid, origin,
                    rc);
        fclose(fp);
    }

    sorted = (Attempt *)malloc(sizeof(Attempt) * (size_t)n);
    if (!sorted) return;
    memcpy(sorted, att, sizeof(Attempt) * (size_t)n);
    qsort(sorted, (size_t)n, sizeof(Attempt), cmp_attempt_f);

    fp = fopen(OUT_DIR "/report/fabric_distribution.txt", "w");
    if (fp) {
        fprintf(fp, "M2 fabric acceptance probe — distribution\n");
        fprintf(fp, "BUILD_STAMP=fabric_accept_probe_20260826\n");
        fprintf(fp, "N_TRY=%d ARR_SEED0=%u composition_seed=%u\n", N_TRY,
                ARR_SEED0, COMPOSITION_SEED);
        fprintf(fp, "draft_F_gate=%.3f (NOT frozen; column only)\n\n",
                DRAFT_F_GATE);
        for (i = 0; i < n; ++i) {
            if (!att[i].ok) continue;
            n_ok++;
            fsum += att[i].fabric;
            if (att[i].fabric < fmin) fmin = att[i].fabric;
            if (att[i].fabric > fmax) fmax = att[i].fabric;
        }
        fprintf(fp, "n_ok=%d / %d\n", n_ok, n);
        if (n_ok > 0) {
            double mean = fsum / (double)n_ok;
            double med;
            int i0 = 0;
            while (i0 < n && !sorted[i0].ok) i0++;
            /* median among ok: walk sorted */
            {
                Attempt *okb =
                    (Attempt *)malloc(sizeof(Attempt) * (size_t)n_ok);
                int k = 0, j;
                for (j = 0; j < n; ++j)
                    if (sorted[j].ok) okb[k++] = sorted[j];
                if (n_ok % 2)
                    med = okb[n_ok / 2].fabric;
                else
                    med = 0.5 * (okb[n_ok / 2 - 1].fabric +
                                 okb[n_ok / 2].fabric);
                fprintf(fp, "fabric min=%.6f median=%.6f mean=%.6f max=%.6f\n",
                        fmin, med, mean, fmax);
                fprintf(fp, "\nSorted fabric (ok only):\n");
                for (j = 0; j < n_ok; ++j)
                    fprintf(fp, "  seed=%u  F=%.6f  Nb=%d  Z=%.3f  phi=%.4f  "
                                "draft015=%s\n",
                            okb[j].seed, okb[j].fabric, okb[j].Nb, okb[j].Z_int,
                            okb[j].phi_int,
                            (okb[j].fabric <= DRAFT_F_GATE) ? "PASS" : "FAIL");
                free(okb);
            }
            fprintf(fp, "\nAcceptance rate at candidate cuts (ALL ok attempts):\n");
            for (i = 0; i < ncuts; ++i) {
                int np = 0, j;
                for (j = 0; j < n; ++j)
                    if (att[j].ok && att[j].fabric <= cuts[i]) np++;
                fprintf(fp, "  F<=%.3f : %d / %d = %.3f\n", cuts[i], np, n_ok,
                        (n_ok > 0) ? (double)np / (double)n_ok : 0.0);
            }
        }
        fprintf(fp, "\nNOTE: 0.015 not frozen; use distribution to judge if it\n");
        fprintf(fp, "separates a dense bulk from a high-F tail (e.g. ~0.045).\n");
        fprintf(fp, "GO_lock_kn_ks: NO\nE-nu: HOLD\nT2/Ft: HOLD\n");
        fclose(fp);
    }

    fp = fopen(OUT_DIR "/report/probe_verdict.txt", "w");
    if (fp) {
        int np015 = 0, nok2 = 0;
        for (i = 0; i < n; ++i) {
            if (!att[i].ok) continue;
            nok2++;
            if (att[i].fabric <= DRAFT_F_GATE) np015++;
        }
        fprintf(fp, "Fabric Acceptance Filter probe\n");
        fprintf(fp, "BUILD_STAMP=fabric_accept_probe_20260826\n");
        fprintf(fp, "design: report/filter_design.txt\n");
        fprintf(fp, "attempts: report/attempts.csv (ALL tries retained)\n");
        fprintf(fp, "chains: report/resample_chains.csv\n");
        fprintf(fp, "distribution: report/fabric_distribution.txt\n\n");
        fprintf(fp, "n_try=%d n_ok=%d draft015_pass=%d rate=%.3f\n", n, nok2,
                np015, (nok2 > 0) ? (double)np015 / (double)nok2 : 0.0);
        fprintf(fp, "F_gate: NOT FROZEN\n");
        fprintf(fp, "filter edits configs: NO\n");
        fprintf(fp, "GO_lock_kn_ks: NO\nE-nu: HOLD\nT2/Ft: HOLD\n");
        fclose(fp);
    }
    free(sorted);
}

int main(void)
{
    double *units = NULL;
    int n_units = 0, i;
    Attempt att[N_TRY];

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    printf("[PROBE] BUILD_STAMP=fabric_accept_probe_20260826 N_TRY=%d\n",
           N_TRY);
    if (build_master_units(&units, &n_units) != 0) return 1;

    for (i = 0; i < N_TRY; ++i) {
        unsigned int seed = ARR_SEED0 + (unsigned int)i;
        int rc = run_attempt(&att[i], seed, units, n_units);
        if (rc != 0) {
            memset(&att[i], 0, sizeof(att[i]));
            att[i].seed = seed;
            att[i].ok = 0;
            printf("[PROBE] seed=%u PACK_FAIL rc=%d\n", seed, rc);
        } else {
            printf("[PROBE] seed=%u F=%.4f Nb=%d Z=%.3f phi=%.4f draft015=%s\n",
                   seed, att[i].fabric, att[i].Nb, att[i].Z_int,
                   att[i].phi_int,
                   (att[i].fabric <= DRAFT_F_GATE) ? "PASS" : "FAIL");
        }
    }

    write_reports(att, N_TRY);
    free(units);
    printf("[PROBE] done -> %s/report/\n", OUT_DIR);
    return 0;
}
