/*
 * M2 v2 fabric stage diagnostic (READ-ONLY).
 * Fixed N+{Ri}; arrangement seeds 19/20/21/23 (arr22 skipped).
 * Logs jam accept orient_aniso + CONTACT fabric post_pack / post_ovclean.
 * Does NOT change packing algorithm, kn/r, Ft, fabric gate, or lock.
 * BUILD_STAMP=fabric_stage_diag_20260826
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

#define OUT_DIR          "Result/CALIB_M2_fabric_stage_diag"
#define CAL_W            0.048
#define CAL_H            0.100
#define CAL_THICKNESS    0.005
#define CAL_RHO          2000.0
#define CAL_PHI          0.84
#define R_MIN            0.0016
#define R_MAX            0.0024
#define COMPOSITION_SEED 20260819u
#define KN               4.0e8
#define KS               1.16e8
#define GAP_TOL          1.0e-9
#define GAP_REL          0.01
#define OV_HARD_TOL      1.0e-10 /* frozen C cut; measurement only */
#define N_ARR            4

static const unsigned int g_arr[N_ARR] = {
    20260819u, 20260820u, 20260821u, 20260823u};

static double g_Rmean, g_s_frozen;

typedef struct {
    int N, Nb, n_ov;
    double phi_int, Z_int, fabric, frac_ortho;
    int dir_x, dir_y, dir_diag;
    double ov_h;
} Snap;

typedef struct {
    unsigned int arr;
    int n_accept, n_reject, n_recov_phases;
    double first_aniso, last_aniso, max_aniso, exit_aniso_alpha;
    double first_Z, last_Z;
    double first_phi, last_phi;
    Snap post_pack;
    Snap post_ov;
    double dF_ov;
} Row;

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
    char buf[640];
    int i;
    MKDIR("Result");
    MKDIR(OUT_DIR);
    MKDIR(OUT_DIR "/report");
    for (i = 0; i < N_ARR; ++i) {
        snprintf(buf, sizeof(buf), "%s/arr_%u", OUT_DIR, g_arr[i]);
        MKDIR(buf);
    }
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
                     const double *units, int n_units, const char *adir)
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
    cfg->jam_accept_check_hard = 1;
    cfg->jam_alpha_z = 1.05;
    cfg->unit_preset = units;
    cfg->n_preset = n_units;
    cfg->arrangement_seed = arr;
    cfg->lock_composition = 1;
    snprintf(cfg->jam_traj_path, sizeof(cfg->jam_traj_path), "%s/jam_traj.csv",
             adir);
    snprintf(cfg->jam_accept_metrics_path, sizeof(cfg->jam_accept_metrics_path),
             "%s/jam_accept.csv", adir);
    snprintf(cfg->drift_audit_path, sizeof(cfg->drift_audit_path),
             "%s/drift_audit.csv", adir);
    snprintf(cfg->geom_snapshot_path, sizeof(cfg->geom_snapshot_path),
             "%s/geom_pre_harden.csv", adir);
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

static void count_ov(double *ov_h, int *nh)
{
    int i, j, n = 0;
    double mx = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        for (j = i + 1; j < sphere_num; ++j) {
            double d = hypot(sphere_x[i] - sphere_x[j],
                             sphere_y[i] - sphere_y[j]);
            double oh = (sphere_radius[i] + sphere_radius[j]) - d;
            if (oh > OV_HARD_TOL) {
                n++;
                if (oh > mx) mx = oh;
            }
        }
    }
    *ov_h = mx;
    *nh = n;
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
        bond_kn[b] = KN;
        bond_ks[b] = KS;
        bond_ft[b] = 1.0e12;
        bond_active[b] = BOND_ACTIVE;
    }
    return 0;
}

static void measure(Snap *o)
{
    int *deg = (int *)calloc((size_t)sphere_num, sizeof(int));
    int i, b, ni = 0;
    double band, sa = 0.0, si = 0.0;
    double Fxx = 0.0, Fyy = 0.0, Fxy = 0.0;

    memset(o, 0, sizeof(*o));
    g_Rmean = 0.0;
    for (i = 0; i < sphere_num; ++i) g_Rmean += sphere_radius[i];
    if (sphere_num > 0) g_Rmean /= (double)sphere_num;
    o->N = sphere_num;
    o->phi_int = phi_int_now();
    count_ov(&o->ov_h, &o->n_ov);
    if (install_contact() != 0) {
        free(deg);
        return;
    }
    o->Nb = bond_num;
    band = 2.0 * g_Rmean;
    if (!deg) return;
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        double dx = sphere_x[a] - sphere_x[c];
        double dy = sphere_y[a] - sphere_y[c];
        double d = hypot(dx, dy), ang, nx, ny;
        deg[a]++;
        deg[c]++;
        if (d < 1e-18) continue;
        nx = dx / d;
        ny = dy / d;
        Fxx += nx * nx;
        Fyy += ny * ny;
        Fxy += nx * ny;
        ang = fabs(atan2(dy, dx)) * 180.0 / M_PI;
        if (ang > 90.0) ang = 180.0 - ang;
        if (ang < 15.0) o->dir_x++;
        else if (ang > 75.0) o->dir_y++;
        else o->dir_diag++;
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
    o->Z_int = (ni > 0) ? si / (double)ni : 0.0;
    if (bond_num > 0) {
        double fxx = Fxx / (double)bond_num, fyy = Fyy / (double)bond_num;
        double fxy = Fxy / (double)bond_num;
        double tr = fxx + fyy;
        double disc = sqrt((fxx - fyy) * (fxx - fyy) + 4.0 * fxy * fxy);
        double l1 = 0.5 * (tr + disc), l2 = 0.5 * (tr - disc);
        o->frac_ortho = (double)(o->dir_x + o->dir_y) / (double)bond_num;
        if (l1 + l2 > 1e-30) o->fabric = (l1 - l2) / (l1 + l2);
    }
    free(deg);
}

static void light_ovclean(void)
{
    int nh = 0, sw = 0, i;
    double ov = 0.0;
    double *R_snap = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!R_snap) return;
    for (i = 0; i < sphere_num; ++i) R_snap[i] = sphere_radius[i];
    sphere_rect_fixed_radii_geom_unstack(0.0, 0.0, 0.5 * CAL_W, 0.5 * CAL_H,
                                         40000, OV_HARD_TOL, &ov, &nh, &sw);
    if (ov > OV_HARD_TOL)
        sphere_rect_fixed_radii_hard_quench(
            0.0, 0.0, 0.5 * CAL_W, 0.5 * CAL_H, CAL_RHO, CAL_THICKNESS, 80000,
            OV_HARD_TOL, &ov, &nh, &sw);
    if (ov > OV_HARD_TOL)
        sphere_rect_fixed_radii_geom_unstack(0.0, 0.0, 0.5 * CAL_W, 0.5 * CAL_H,
                                             40000, OV_HARD_TOL, &ov, &nh,
                                             &sw);
    for (i = 0; i < sphere_num; ++i) {
        sphere_radius[i] = R_snap[i];
        sphere_mass[i] = CAL_RHO * M_PI * sphere_radius[i] * sphere_radius[i] *
                         CAL_THICKNESS;
        sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
    }
    free(R_snap);
}

static void parse_accept(const char *path, Row *r)
{
    FILE *fp = fopen(path, "r");
    char line[512];
    int first = 1;
    r->n_accept = 0;
    r->first_aniso = r->last_aniso = r->max_aniso = 0.0;
    r->first_Z = r->last_Z = 0.0;
    r->first_phi = r->last_phi = 0.0;
    if (!fp) return;
    if (!fgets(line, sizeof(line), fp)) {
        fclose(fp);
        return;
    }
    while (fgets(line, sizeof(line), fp)) {
        int idx, stage, N, n_ov, rok;
        double s, phi_a, phi_i, ov_h, Za, Zi, aniso, ulo, uhi;
        if (sscanf(line,
                   "%d,%d,%lf,%d,%lf,%lf,%lf,%d,%lf,%lf,%lf,%lf,%lf,%d", &idx,
                   &stage, &s, &N, &phi_a, &phi_i, &ov_h, &n_ov, &Za, &Zi,
                   &aniso, &ulo, &uhi, &rok) < 11)
            continue;
        if (first) {
            r->first_aniso = aniso;
            r->first_Z = Zi;
            r->first_phi = phi_i;
            r->max_aniso = aniso;
            first = 0;
        }
        r->last_aniso = aniso;
        r->last_Z = Zi;
        r->last_phi = phi_i;
        if (aniso > r->max_aniso) r->max_aniso = aniso;
        r->n_accept++;
    }
    fclose(fp);
}

static void parse_traj(const char *path, Row *r)
{
    FILE *fp = fopen(path, "r");
    char line[512], phase[64];
    r->n_reject = 0;
    r->n_recov_phases = 0;
    if (!fp) return;
    if (!fgets(line, sizeof(line), fp)) {
        fclose(fp);
        return;
    }
    while (fgets(line, sizeof(line), fp)) {
        int ev, stage, N, nh, acc;
        double s, st, pa, pi, ovs, tol, ovh;
        if (sscanf(line, "%d,%d,%63[^,],%lf,%lf,%d,%lf,%lf,%lf,%lf,%lf,%d,%d",
                   &ev, &stage, phase, &s, &st, &N, &pa, &pi, &ovs, &tol, &ovh,
                   &nh, &acc) < 3)
            continue;
        if (strcmp(phase, "reject") == 0) r->n_reject++;
        if (strcmp(phase, "ds_halve") == 0) r->n_recov_phases++;
    }
    fclose(fp);
}

static int run_one(Row *r, unsigned int arr, const double *units, int n_units)
{
    RectDensePackConfig cfg;
    RectDensePackReport rep;
    char adir[640], path[700];
    int rc;

    memset(r, 0, sizeof(*r));
    r->arr = arr;
    snprintf(adir, sizeof(adir), "%s/arr_%u", OUT_DIR, arr);
    fill_cfg(&cfg, arr, units, n_units, adir);
    printf("[FAB] pack arr=%u ...\n", arr);
    fflush(stdout);
    if (prototype_initialize(8, 8, 6000, 120000) != 0) return -1;
    rc = sphere_generate_rect_random_dense(&cfg, &rep);
    if (rc != 0 || !rep.converged) {
        printf("[FAB] pack FAIL arr=%u rc=%d\n", arr, rc);
        prototype_finalize();
        return -1;
    }
    g_s_frozen = rep.s_final;
    r->exit_aniso_alpha = rep.orient_aniso_exit;
    snprintf(path, sizeof(path), "%s/jam_accept.csv", adir);
    parse_accept(path, r);
    snprintf(path, sizeof(path), "%s/jam_traj.csv", adir);
    parse_traj(path, r);

    measure(&r->post_pack);
    {
        FILE *fp;
        snprintf(path, sizeof(path), "%s/contact_post_pack.csv", adir);
        fp = fopen(path, "w");
        if (fp) {
            fprintf(fp,
                    "N,Nb,phi_int,Z_int,fabric,frac_ortho,dir_x,dir_y,dir_diag,"
                    "ov_h,n_ov\n");
            fprintf(fp, "%d,%d,%.6f,%.4f,%.6f,%.4f,%d,%d,%d,%.6e,%d\n",
                    r->post_pack.N, r->post_pack.Nb, r->post_pack.phi_int,
                    r->post_pack.Z_int, r->post_pack.fabric,
                    r->post_pack.frac_ortho, r->post_pack.dir_x,
                    r->post_pack.dir_y, r->post_pack.dir_diag, r->post_pack.ov_h,
                    r->post_pack.n_ov);
            fclose(fp);
        }
    }

    light_ovclean();
    measure(&r->post_ov);
    r->dF_ov = r->post_ov.fabric - r->post_pack.fabric;
    {
        FILE *fp;
        snprintf(path, sizeof(path), "%s/contact_post_ov.csv", adir);
        fp = fopen(path, "w");
        if (fp) {
            fprintf(fp,
                    "N,Nb,phi_int,Z_int,fabric,frac_ortho,dir_x,dir_y,dir_diag,"
                    "ov_h,n_ov\n");
            fprintf(fp, "%d,%d,%.6f,%.4f,%.6f,%.4f,%d,%d,%d,%.6e,%d\n",
                    r->post_ov.N, r->post_ov.Nb, r->post_ov.phi_int,
                    r->post_ov.Z_int, r->post_ov.fabric, r->post_ov.frac_ortho,
                    r->post_ov.dir_x, r->post_ov.dir_y, r->post_ov.dir_diag,
                    r->post_ov.ov_h, r->post_ov.n_ov);
            fclose(fp);
        }
    }

    printf("[FAB] arr=%u first_aniso=%.3f last=%.3f max=%.3f "
           "F_pack=%.4f F_ov=%.4f dF=%.4f Nb=%d Z=%.3f dir_y=%d\n",
           arr, r->first_aniso, r->last_aniso, r->max_aniso,
           r->post_pack.fabric, r->post_ov.fabric, r->dF_ov, r->post_ov.Nb,
           r->post_ov.Z_int, r->post_ov.dir_y);
    prototype_finalize();
    return 0;
}

static void write_reports(Row *rows)
{
    FILE *fp;
    int i;
    int i23 = -1, iref[3], nr = 0;
    double f_med = 0.0, a_first = 0.0, a_last = 0.0;

    fp = fopen(OUT_DIR "/report/stage_summary.csv", "w");
    if (fp) {
        fprintf(fp,
                "arr,n_accept,n_reject,n_ds_halve,first_aniso,last_aniso,"
                "max_aniso,exit_aniso_alpha,first_Z,last_Z,first_phi,last_phi,"
                "pack_Nb,pack_Z,pack_F,pack_dir_y,pack_frac_ortho,"
                "ov_Nb,ov_Z,ov_F,ov_dir_y,dF_ov\n");
        for (i = 0; i < N_ARR; ++i)
            fprintf(fp,
                    "%u,%d,%d,%d,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.6f,%.6f,"
                    "%d,%.4f,%.6f,%d,%.4f,%d,%.4f,%.6f,%d,%.6f\n",
                    rows[i].arr, rows[i].n_accept, rows[i].n_reject,
                    rows[i].n_recov_phases, rows[i].first_aniso,
                    rows[i].last_aniso, rows[i].max_aniso,
                    rows[i].exit_aniso_alpha, rows[i].first_Z, rows[i].last_Z,
                    rows[i].first_phi, rows[i].last_phi, rows[i].post_pack.Nb,
                    rows[i].post_pack.Z_int, rows[i].post_pack.fabric,
                    rows[i].post_pack.dir_y, rows[i].post_pack.frac_ortho,
                    rows[i].post_ov.Nb, rows[i].post_ov.Z_int,
                    rows[i].post_ov.fabric, rows[i].post_ov.dir_y,
                    rows[i].dF_ov);
        fclose(fp);
    }

    for (i = 0; i < N_ARR; ++i) {
        if (rows[i].arr == 20260823u) i23 = i;
        else if (nr < 3) iref[nr++] = i;
    }

    fp = fopen(OUT_DIR "/report/fabric_stage_verdict.txt", "w");
    if (!fp) return;
    fprintf(fp, "M2 v2 fabric stage diagnostic\n");
    fprintf(fp, "BUILD_STAMP=fabric_stage_diag_20260826\n");
    fprintf(fp, "lock_composition=1; arr22 skipped; packing algorithm unchanged\n\n");

    fprintf(fp, "NOTE on stages under v2:\n");
    fprintf(fp, "  PLACE = overlap-allowed random positions (NOT classical RSA)\n");
    fprintf(fp, "  START_QUENCH = first MD quench at s_start\n");
    fprintf(fp, "  JAM = growth accepts (alpha orient_aniso logged)\n");
    fprintf(fp, "  RECOVERY = reject -> drift/shake/requench\n");
    fprintf(fp, "  OVCLEAN = positions-only cleanup\n\n");

    if (i23 < 0 || nr < 3) {
        fprintf(fp, "INCOMPLETE rows\n");
        fclose(fp);
        return;
    }

    for (i = 0; i < nr; ++i) {
        f_med += rows[iref[i]].post_ov.fabric;
        a_first += rows[iref[i]].first_aniso;
        a_last += rows[iref[i]].last_aniso;
    }
    f_med /= (double)nr;
    a_first /= (double)nr;
    a_last /= (double)nr;

    fprintf(fp, "=== Q1: where does arr23 fabric outlier form? ===\n");
    fprintf(fp, "ref mean(19/20/21):\n");
    fprintf(fp, "  first_accept orient_aniso = %.4f\n", a_first);
    fprintf(fp, "  last_accept  orient_aniso = %.4f\n", a_last);
    fprintf(fp, "  CONTACT fabric post_ov    = %.4f\n", f_med);
    fprintf(fp, "arr23:\n");
    fprintf(fp, "  first_accept orient_aniso = %.4f  (d=%+.4f)\n",
            rows[i23].first_aniso, rows[i23].first_aniso - a_first);
    fprintf(fp, "  last_accept  orient_aniso = %.4f  (d=%+.4f)\n",
            rows[i23].last_aniso, rows[i23].last_aniso - a_last);
    fprintf(fp, "  max_accept   orient_aniso = %.4f\n", rows[i23].max_aniso);
    fprintf(fp, "  CONTACT fabric post_pack  = %.4f\n",
            rows[i23].post_pack.fabric);
    fprintf(fp, "  CONTACT fabric post_ov    = %.4f  (d vs ref=%+.4f)\n",
            rows[i23].post_ov.fabric, rows[i23].post_ov.fabric - f_med);
    fprintf(fp, "  dF(ov-pack)               = %+.4f\n", rows[i23].dF_ov);
    fprintf(fp, "  dir_y post_ov             = %d (ref:", rows[i23].post_ov.dir_y);
    for (i = 0; i < nr; ++i)
        fprintf(fp, " %d", rows[iref[i]].post_ov.dir_y);
    fprintf(fp, ")\n");
    fprintf(fp, "  n_reject / n_ds_halve     = %d / %d\n",
            rows[i23].n_reject, rows[i23].n_recov_phases);

    {
        double d_first = rows[i23].first_aniso - a_first;
        double d_last = rows[i23].last_aniso - a_last;
        double dF = rows[i23].post_ov.fabric - f_med;
        int early = (fabs(d_first) > 0.15) ||
                    (rows[i23].first_aniso > a_first * 1.15);
        int jam_amp = (d_last - d_first > 0.10);
        int ov_make = (fabs(rows[i23].dF_ov) > 0.01);
        fprintf(fp, "\nSTAGE CALL:\n");
        if (ov_make)
            fprintf(fp, "  OVclean materially changes fabric (unexpected).\n");
        else
            fprintf(fp, "  OVclean does NOT create the fabric outlier "
                        "(|dF_ov|<0.01).\n");
        if (early && !jam_amp)
            fprintf(fp,
                    "  PRIMARY: EARLY (PLACE/START_QUENCH -> first jam accept)\n"
                    "  Directionality already elevated at first accept; jam "
                    "does not need to amplify further.\n");
        else if (early && jam_amp)
            fprintf(fp,
                    "  PRIMARY: EARLY seed + JAM amplification\n"
                    "  first accept already high; jam increases gap further.\n");
        else if (!early && jam_amp)
            fprintf(fp,
                    "  PRIMARY: JAM / RECOVERY amplification\n"
                    "  first accept near cohort; anisotropy grows during "
                    "growth/recovery.\n");
        else
            fprintf(fp,
                    "  PRIMARY: LATE CONTACT expression\n"
                    "  alpha-orient trajectory near cohort, but CONTACT fabric "
                    "at exit is high (direction binning / contact threshold).\n");
        fprintf(fp, "  fabric gap vs ref at exit: %+.4f\n", dF);
    }

    fprintf(fp, "\n=== Q2: why Z/Nb converge but fabric can outlier ===\n");
    fprintf(fp, "Cohort post_ov Nb/Z/F:\n");
    for (i = 0; i < N_ARR; ++i)
        fprintf(fp, "  arr=%u Nb=%d Z=%.3f F=%.4f frac_ortho=%.3f dir_y=%d\n",
                rows[i].arr, rows[i].post_ov.Nb, rows[i].post_ov.Z_int,
                rows[i].post_ov.fabric, rows[i].post_ov.frac_ortho,
                rows[i].post_ov.dir_y);
    fprintf(fp,
            "MECHANISM:\n"
            "  Fixed N+{Ri} + jam to similar phi constrains coordination "
            "(Z) and contact count (Nb) into a narrow band.\n"
            "  Fabric is a SECOND-MOMENT / orientation statistic: same "
            "number of contacts can align differently (e.g. more near-vertical).\n"
            "  Arrangement RNG only shuffles positions; overlap-allowed PLACE "
            "plus quench/jam can freeze a preferred contact direction without "
            "changing degree much.\n");

    fprintf(fp, "\n=== Q3: worth changing arrangement strategy? which layer? ===\n");
    fprintf(fp,
            "WORTH_MODIFY: YES (arrangement generation), NOT jam physics, "
            "NOT material kn/r.\n"
            "PRIORITY order:\n"
            "  1) PLACE / initial position draw under lock_composition\n"
            "     (current: independent uniform in inscribed box; overlaps OK)\n"
            "     -> highest leverage on early orient seed.\n"
            "  2) Optional: reject/resample arrangement if post_pack fabric "
            "outside band (gate-level filter; keeps jam algorithm unchanged).\n"
            "  3) Do NOT prioritize: OVclean, void-fill (already off), kn/r.\n"
            "  4) Jam recovery (drift/shake) only if Q1 shows jam amplification "
            "as primary — otherwise leave jam loop alone.\n");

    fprintf(fp, "\nHOLD: fabric gate STRICT; kn/ks NO-GO; T2/Ft HOLD; no E-nu.\n");
    fclose(fp);
}

int main(void)
{
    double *units = NULL;
    int n_units = 0, i;
    Row rows[N_ARR];

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    printf("[FAB] BUILD_STAMP=fabric_stage_diag_20260826\n");
    if (build_master_units(&units, &n_units) != 0) return 1;

    for (i = 0; i < N_ARR; ++i) {
        if (run_one(&rows[i], g_arr[i], units, n_units) != 0) {
            free(units);
            return 10 + i;
        }
    }
    write_reports(rows);
    free(units);
    printf("[FAB] done -> %s/report/fabric_stage_verdict.txt\n", OUT_DIR);
    return 0;
}
