/*
 * M2 packing-variance root-cause audit (READ-ONLY).
 * Seeds focus: 20260820 vs 20260823 (+19 reference).
 * Stages: RSA/start → jam accepts → recovery/drift → jam_exit → OVclean.
 * Does NOT change packing algorithm, kn/ks, Lock, T2/Ft, Bond law, nu formula.
 * BUILD_STAMP=pack_var_audit_20260826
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

#define OUT_DIR       "Result/CALIB_M2_pack_var_audit"
#define CAL_W         0.048
#define CAL_H         0.100
#define CAL_THICKNESS 0.005
#define CAL_RHO       2000.0
#define CAL_PHI       0.84
#define R_MIN         0.0016
#define R_MAX         0.0024
#define KN            4.0e8
#define KS            1.16e8
#define GAP_TOL       1.0e-9
#define GAP_REL       0.01
#define OV_HARD_TOL   1.0e-11
#define N_SEED        3

static const unsigned int g_seeds[N_SEED] = {
    20260819u, 20260820u, 20260823u};

static double g_Rmean, g_s_frozen;

typedef struct {
    int N, n_bond, n_cand, n_ov;
    double s, phi_all, phi_int, ov_h;
    double Z_mean, Z_int, frac_ortho, frac_diag, fabric_aniso;
} ContactSnap;

typedef struct {
    unsigned int seed;
    int stages, recov, n_ins, n_drift, converged, geom_clean;
    double s_final, phi_jam, phi_int_jam;
    double Z_all_alpha, Z_int_alpha, orient_aniso_alpha;
    /* traj summaries */
    int n_accept, n_reject, n_ds_halve, n_requench_acc, n_requench_rej;
    int n_discard, n_drift_events;
    double start_N, start_phi, start_phi_int, start_s;
    double exit_N, exit_phi, exit_phi_int, exit_s;
    double first_acc_N, first_acc_Z, first_acc_aniso, first_acc_phi;
    double last_acc_N, last_acc_Z, last_acc_aniso, last_acc_phi;
    ContactSnap post_pack;
    ContactSnap post_ov;
} AuditRow;

static void ensure_dirs(void)
{
    MKDIR("Result");
    MKDIR(OUT_DIR);
    MKDIR(OUT_DIR "/report");
    MKDIR(OUT_DIR "/seed_20260819");
    MKDIR(OUT_DIR "/seed_20260820");
    MKDIR(OUT_DIR "/seed_20260823");
}

static void fill_j3(RectDensePackConfig *cfg, unsigned int seed,
                    const char *seed_dir)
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
    cfg->drift_frac = 0.25;
    cfg->harden_policy = RECT_HARDEN_SKIP;
    cfg->jam_quench_mult = 2;
    cfg->jam_requench_rounds = 2;
    cfg->jam_accept_check_hard = 1;
    cfg->jam_alpha_z = 1.05;
    snprintf(cfg->jam_traj_path, sizeof(cfg->jam_traj_path),
             "%s/jam_traj.csv", seed_dir);
    snprintf(cfg->jam_accept_metrics_path, sizeof(cfg->jam_accept_metrics_path),
             "%s/jam_accept.csv", seed_dir);
    snprintf(cfg->drift_audit_path, sizeof(cfg->drift_audit_path),
             "%s/drift_audit.csv", seed_dir);
    snprintf(cfg->geom_snapshot_path, sizeof(cfg->geom_snapshot_path),
             "%s/geom_pre_harden.csv", seed_dir);
}

static double phi_all_now(void)
{
    int i;
    double s = 0.0;
    for (i = 0; i < sphere_num; ++i)
        s += sphere_radius[i] * sphere_radius[i];
    return M_PI * s / (CAL_W * CAL_H);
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

static int install_contact(int *n_cand)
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
    *n_cand = 0;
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
    *n_cand = cands.n;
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

static void measure_contact(ContactSnap *o)
{
    int *deg = (int *)calloc((size_t)sphere_num, sizeof(int));
    int i, b, ni = 0, dx = 0, dy = 0, dd = 0, n_cand = 0;
    double band, sa = 0.0, si = 0.0;
    double Fxx = 0.0, Fyy = 0.0, Fxy = 0.0;

    memset(o, 0, sizeof(*o));
    g_Rmean = 0.0;
    for (i = 0; i < sphere_num; ++i) g_Rmean += sphere_radius[i];
    g_Rmean /= (double)sphere_num;
    o->N = sphere_num;
    o->s = g_s_frozen;
    o->phi_all = phi_all_now();
    o->phi_int = phi_int_now();
    count_ov(&o->ov_h, &o->n_ov);
    if (install_contact(&n_cand) != 0) {
        free(deg);
        return;
    }
    o->n_cand = n_cand;
    o->n_bond = bond_num;
    band = 2.0 * g_Rmean;
    if (!deg) return;
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        double ddx = sphere_x[a] - sphere_x[c];
        double ddy = sphere_y[a] - sphere_y[c];
        double d = hypot(ddx, ddy);
        double ang, nx, ny;
        deg[a]++; deg[c]++;
        if (d < 1e-18) continue;
        nx = ddx / d; ny = ddy / d;
        Fxx += nx * nx; Fyy += ny * ny; Fxy += nx * ny;
        ang = fabs(atan2(ddy, ddx)) * 180.0 / M_PI;
        if (ang > 90.0) ang = 180.0 - ang;
        if (ang < 15.0) dx++;
        else if (ang > 75.0) dy++;
        else dd++;
    }
    for (i = 0; i < sphere_num; ++i) {
        int bnd = (fabs(sphere_x[i]) > 0.5 * CAL_W - band) ||
                  (fabs(sphere_y[i]) > 0.5 * CAL_H - band);
        sa += (double)deg[i];
        if (!bnd) { si += (double)deg[i]; ni++; }
    }
    o->Z_mean = (sphere_num > 0) ? sa / (double)sphere_num : 0.0;
    o->Z_int = (ni > 0) ? si / (double)ni : 0.0;
    if (bond_num > 0) {
        double tr = (Fxx + Fyy) / (double)bond_num;
        double fxx = Fxx / (double)bond_num, fyy = Fyy / (double)bond_num;
        double fxy = Fxy / (double)bond_num;
        double disc = sqrt((fxx - fyy) * (fxx - fyy) + 4.0 * fxy * fxy);
        double l1 = 0.5 * (tr + disc), l2 = 0.5 * (tr - disc);
        o->frac_ortho = (double)(dx + dy) / (double)bond_num;
        o->frac_diag = (double)dd / (double)bond_num;
        if (l1 + l2 > 1e-30) o->fabric_aniso = (l1 - l2) / (l1 + l2);
    }
    free(deg);
}

static int geom_exit_clean(void)
{
    int rc_g, rc_m, nh = 0, sw = 0, i, r_ok = 1;
    double ov_h = 0.0;
    double *R_snap = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!R_snap) return 0;
    for (i = 0; i < sphere_num; ++i) R_snap[i] = sphere_radius[i];
    rc_g = sphere_rect_fixed_radii_geom_unstack(
        0.0, 0.0, 0.5 * CAL_W, 0.5 * CAL_H, 40000, OV_HARD_TOL, &ov_h, &nh,
        &sw);
    if (!(rc_g == 0 && ov_h <= OV_HARD_TOL)) {
        rc_m = sphere_rect_fixed_radii_hard_quench(
            0.0, 0.0, 0.5 * CAL_W, 0.5 * CAL_H, CAL_RHO, CAL_THICKNESS, 80000,
            OV_HARD_TOL, &ov_h, &nh, &sw);
        if (!(rc_m == 0 && ov_h <= OV_HARD_TOL)) {
            int sw2 = 0;
            sphere_rect_fixed_radii_geom_unstack(
                0.0, 0.0, 0.5 * CAL_W, 0.5 * CAL_H, 40000, OV_HARD_TOL, &ov_h,
                &nh, &sw2);
        }
    }
    for (i = 0; i < sphere_num; ++i) {
        if (fabs(sphere_radius[i] - R_snap[i]) > 0.0) r_ok = 0;
        sphere_mass[i] = CAL_RHO * M_PI * sphere_radius[i] * sphere_radius[i] *
                         CAL_THICKNESS;
        sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
    }
    free(R_snap);
    return (r_ok && ov_h <= OV_HARD_TOL) ? 1 : 0;
}

static void parse_traj(const char *path, AuditRow *row)
{
    FILE *fp = fopen(path, "r");
    char line[1024], phase[64];
    int event, stage, N, n_ov, acc;
    double s, s_try, phi, phi_i, ov_s, ov_tol, ov_h;
    if (!fp) return;
    if (!fgets(line, sizeof(line), fp)) { fclose(fp); return; }
    while (fgets(line, sizeof(line), fp)) {
        if (sscanf(line,
                   "%d,%d,%63[^,],%lf,%lf,%d,%lf,%lf,%lf,%lf,%lf,%d,%d",
                   &event, &stage, phase, &s, &s_try, &N, &phi, &phi_i, &ov_s,
                   &ov_tol, &ov_h, &n_ov, &acc) < 13)
            continue;
        if (strcmp(phase, "start") == 0) {
            row->start_N = (double)N;
            row->start_phi = phi;
            row->start_phi_int = phi_i;
            row->start_s = s;
        } else if (strcmp(phase, "accept") == 0 ||
                   strcmp(phase, "accept_after_requench") == 0) {
            row->n_accept++;
            if (strcmp(phase, "accept_after_requench") == 0)
                row->n_requench_acc++;
        } else if (strcmp(phase, "reject") == 0)
            row->n_reject++;
        else if (strcmp(phase, "reject_after_requench") == 0) {
            row->n_reject++;
            row->n_requench_rej++;
        } else if (strcmp(phase, "ds_halve") == 0)
            row->n_ds_halve++;
        else if (strcmp(phase, "discard_rearrange") == 0)
            row->n_discard++;
        else if (strcmp(phase, "jam_exit") == 0) {
            row->exit_N = (double)N;
            row->exit_phi = phi;
            row->exit_phi_int = phi_i;
            row->exit_s = s;
        }
    }
    fclose(fp);
}

static void parse_accept(const char *path, AuditRow *row)
{
    FILE *fp = fopen(path, "r");
    char line[1024];
    int idx, stage, N, n_ov, r_ok;
    double s, phi, phi_i, ov_h, Za, Zi, aniso, ulo, uhi;
    int first = 1;
    if (!fp) return;
    if (!fgets(line, sizeof(line), fp)) { fclose(fp); return; }
    while (fgets(line, sizeof(line), fp)) {
        if (sscanf(line,
                   "%d,%d,%lf,%d,%lf,%lf,%lf,%d,%lf,%lf,%lf,%lf,%lf,%d",
                   &idx, &stage, &s, &N, &phi, &phi_i, &ov_h, &n_ov, &Za, &Zi,
                   &aniso, &ulo, &uhi, &r_ok) < 14)
            continue;
        if (first) {
            row->first_acc_N = (double)N;
            row->first_acc_Z = Zi;
            row->first_acc_aniso = aniso;
            row->first_acc_phi = phi;
            first = 0;
        }
        row->last_acc_N = (double)N;
        row->last_acc_Z = Zi;
        row->last_acc_aniso = aniso;
        row->last_acc_phi = phi;
    }
    fclose(fp);
}

static void parse_drift(const char *path, AuditRow *row)
{
    FILE *fp = fopen(path, "r");
    char line[1024], phase[64];
    int event, stage, N;
    double s, phi, phi_i;
    if (!fp) return;
    if (!fgets(line, sizeof(line), fp)) { fclose(fp); return; }
    while (fgets(line, sizeof(line), fp)) {
        if (sscanf(line, "%d,%d,%63[^,],%lf,%d,%lf,%lf", &event, &stage, phase,
                   &s, &N, &phi, &phi_i) < 7)
            continue;
        if (strstr(phase, "drift")) row->n_drift_events++;
    }
    fclose(fp);
}

static void write_snap_csv(const char *path, const char *tag,
                           const ContactSnap *o)
{
    FILE *fp = fopen(path, "a");
    if (!fp) return;
    fprintf(fp, "%s,%d,%d,%d,%.10f,%.10f,%.10f,%.6e,%d,%.6f,%.6f,%.6f,%.6f,"
                "%.6f\n",
            tag, o->N, o->n_bond, o->n_cand, o->s, o->phi_all, o->phi_int,
            o->ov_h, o->n_ov, o->Z_mean, o->Z_int, o->frac_ortho, o->frac_diag,
            o->fabric_aniso);
    fclose(fp);
}

static int run_seed(unsigned int seed, AuditRow *row)
{
    RectDensePackConfig cfg;
    RectDensePackReport prep;
    char seed_dir[256], path[640];
    int i;

    memset(row, 0, sizeof(*row));
    row->seed = seed;
    snprintf(seed_dir, sizeof(seed_dir), "%s/seed_%u", OUT_DIR, seed);
    fill_j3(&cfg, seed, seed_dir);

    if (prototype_initialize(8, 8, 6000, 120000) != 0) return -1;
    if (sphere_generate_rect_random_dense(&cfg, &prep) != 0) {
        prototype_finalize();
        return -2;
    }
    g_s_frozen = prep.s_pre_harden;
    row->stages = prep.stages_used;
    row->recov = prep.recov_used;
    row->n_ins = prep.n_inserted;
    row->n_drift = prep.n_drift;
    row->converged = prep.converged;
    row->s_final = prep.s_final;
    row->phi_jam = prep.phi_jammed;
    row->phi_int_jam = prep.phi_interior;
    row->Z_all_alpha = prep.Z_all_exit;
    row->Z_int_alpha = prep.Z_int_exit;
    row->orient_aniso_alpha = prep.orient_aniso_exit;

    for (i = 0; i < sphere_num; ++i) {
        sphere_mass[i] = CAL_RHO * M_PI * sphere_radius[i] * sphere_radius[i] *
                         CAL_THICKNESS;
        sphere_motion_mode[i] = MOTION_FREE;
        sphere_region[i] = REGION_DEM;
        sphere_z[i] = 0.0;
    }

    snprintf(path, sizeof(path), "%s/jam_traj.csv", seed_dir);
    parse_traj(path, row);
    snprintf(path, sizeof(path), "%s/jam_accept.csv", seed_dir);
    parse_accept(path, row);
    snprintf(path, sizeof(path), "%s/drift_audit.csv", seed_dir);
    parse_drift(path, row);

    snprintf(path, sizeof(path), "%s/contact_snaps.csv", seed_dir);
    {
        FILE *fp = fopen(path, "w");
        if (fp) {
            fprintf(fp, "tag,N,n_bond,n_cand,s,phi_all,phi_int,ov_h,n_ov,"
                        "Z_mean,Z_int,frac_ortho,frac_diag,fabric_aniso\n");
            fclose(fp);
        }
    }
    measure_contact(&row->post_pack);
    write_snap_csv(path, "POST_PACK", &row->post_pack);
    printf("[AUDIT] seed=%u POST_PACK N=%d Nb=%d Z_int=%.3f fabric=%.4f "
           "phi_int=%.4f\n",
           seed, row->post_pack.N, row->post_pack.n_bond, row->post_pack.Z_int,
           row->post_pack.fabric_aniso, row->post_pack.phi_int);

    row->geom_clean = geom_exit_clean();
    measure_contact(&row->post_ov);
    write_snap_csv(path, "POST_OVCLEAN", &row->post_ov);
    printf("[AUDIT] seed=%u POST_OVCLEAN clean=%d Nb=%d Z_int=%.3f fabric=%.4f "
           "dNb=%d dZ=%.3f dF=%.4f\n",
           seed, row->geom_clean, row->post_ov.n_bond, row->post_ov.Z_int,
           row->post_ov.fabric_aniso,
           row->post_ov.n_bond - row->post_pack.n_bond,
           row->post_ov.Z_int - row->post_pack.Z_int,
           row->post_ov.fabric_aniso - row->post_pack.fabric_aniso);

    prototype_finalize();
    return 0;
}

static void write_reports(AuditRow *rows)
{
    FILE *fp;
    int i, i20 = -1, i23 = -1, i19 = -1;
    AuditRow *a, *b;

    for (i = 0; i < N_SEED; ++i) {
        if (rows[i].seed == 20260819u) i19 = i;
        if (rows[i].seed == 20260820u) i20 = i;
        if (rows[i].seed == 20260823u) i23 = i;
    }

    fp = fopen(OUT_DIR "/report/stage_summary.csv", "w");
    if (fp) {
        fprintf(fp,
                "seed,stages,recov,n_ins,n_drift,n_accept,n_reject,n_ds_halve,"
                "n_requench_acc,n_requench_rej,n_discard,n_drift_events,"
                "start_N,start_phi,start_phi_int,exit_N,exit_phi,exit_phi_int,"
                "exit_s,first_acc_N,first_acc_Z,first_acc_aniso,last_acc_N,"
                "last_acc_Z,last_acc_aniso,Z_alpha_exit,orient_alpha_exit,"
                "pack_Nb,pack_Z,pack_fabric,ov_Nb,ov_Z,ov_fabric,geom_clean,"
                "dNb_ov,dZ_ov,dF_ov\n");
        for (i = 0; i < N_SEED; ++i) {
            AuditRow *r = &rows[i];
            fprintf(fp,
                    "%u,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,"
                    "%.0f,%.6f,%.6f,%.0f,%.6f,%.6f,%.6f,"
                    "%.0f,%.4f,%.4f,%.0f,%.4f,%.4f,%.4f,%.4f,"
                    "%d,%.4f,%.4f,%d,%.4f,%.4f,%d,%d,%.4f,%.4f\n",
                    r->seed, r->stages, r->recov, r->n_ins, r->n_drift,
                    r->n_accept, r->n_reject, r->n_ds_halve, r->n_requench_acc,
                    r->n_requench_rej, r->n_discard, r->n_drift_events,
                    r->start_N, r->start_phi, r->start_phi_int, r->exit_N,
                    r->exit_phi, r->exit_phi_int, r->exit_s, r->first_acc_N,
                    r->first_acc_Z, r->first_acc_aniso, r->last_acc_N,
                    r->last_acc_Z, r->last_acc_aniso, r->Z_int_alpha,
                    r->orient_aniso_alpha, r->post_pack.n_bond,
                    r->post_pack.Z_int, r->post_pack.fabric_aniso,
                    r->post_ov.n_bond, r->post_ov.Z_int,
                    r->post_ov.fabric_aniso, r->geom_clean,
                    r->post_ov.n_bond - r->post_pack.n_bond,
                    r->post_ov.Z_int - r->post_pack.Z_int,
                    r->post_ov.fabric_aniso - r->post_pack.fabric_aniso);
        }
        fclose(fp);
    }

    fp = fopen(OUT_DIR "/report/bifurcation_20_vs_23.txt", "w");
    if (fp && i20 >= 0 && i23 >= 0) {
        a = &rows[i20];
        b = &rows[i23];
        fprintf(fp, "Bifurcation audit: seed20 vs seed23\n");
        fprintf(fp, "BUILD_STAMP=pack_var_audit_20260826\n");
        fprintf(fp, "NOTE: 'start' = RSA + first quench + first void-fill "
                    "(earliest logged; pure-RSA not instrumented).\n\n");

        fprintf(fp, "=== 1) Initial / start ===\n");
        fprintf(fp, "start_N:      20=%.0f  23=%.0f  d=%+.0f\n", a->start_N,
                b->start_N, b->start_N - a->start_N);
        fprintf(fp, "start_phi:    20=%.5f  23=%.5f  d=%+.5f\n", a->start_phi,
                b->start_phi, b->start_phi - a->start_phi);
        fprintf(fp, "start_phi_int:20=%.5f  23=%.5f  d=%+.5f\n",
                a->start_phi_int, b->start_phi_int,
                b->start_phi_int - a->start_phi_int);

        fprintf(fp, "\n=== 2) Jam path / stop ===\n");
        fprintf(fp, "stages:       20=%d  23=%d  d=%+d\n", a->stages, b->stages,
                b->stages - a->stages);
        fprintf(fp, "recov:        20=%d  23=%d  d=%+d\n", a->recov, b->recov,
                b->recov - a->recov);
        fprintf(fp, "n_accept:     20=%d  23=%d  d=%+d\n", a->n_accept,
                b->n_accept, b->n_accept - a->n_accept);
        fprintf(fp, "n_reject:     20=%d  23=%d  d=%+d\n", a->n_reject,
                b->n_reject, b->n_reject - a->n_reject);
        fprintf(fp, "n_ds_halve:   20=%d  23=%d  d=%+d\n", a->n_ds_halve,
                b->n_ds_halve, b->n_ds_halve - a->n_ds_halve);
        fprintf(fp, "n_ins:        20=%d  23=%d  d=%+d\n", a->n_ins, b->n_ins,
                b->n_ins - a->n_ins);
        fprintf(fp, "exit_s:       20=%.6f  23=%.6f  d=%+.6f\n", a->exit_s,
                b->exit_s, b->exit_s - a->exit_s);
        fprintf(fp, "exit_N:       20=%.0f  23=%.0f  d=%+.0f\n", a->exit_N,
                b->exit_N, b->exit_N - a->exit_N);
        fprintf(fp, "exit_phi:     20=%.5f  23=%.5f  d=%+.5f\n", a->exit_phi,
                b->exit_phi, b->exit_phi - a->exit_phi);
        fprintf(fp, "first_acc_Z:  20=%.4f  23=%.4f  d=%+.4f\n", a->first_acc_Z,
                b->first_acc_Z, b->first_acc_Z - a->first_acc_Z);
        fprintf(fp, "last_acc_Z:   20=%.4f  23=%.4f  d=%+.4f\n", a->last_acc_Z,
                b->last_acc_Z, b->last_acc_Z - a->last_acc_Z);
        fprintf(fp, "Z_alpha_exit: 20=%.4f  23=%.4f  d=%+.4f\n", a->Z_int_alpha,
                b->Z_int_alpha, b->Z_int_alpha - a->Z_int_alpha);
        fprintf(fp, "orient_alpha: 20=%.4f  23=%.4f  d=%+.4f\n",
                a->orient_aniso_alpha, b->orient_aniso_alpha,
                b->orient_aniso_alpha - a->orient_aniso_alpha);

        fprintf(fp, "\n=== 3) Recovery / drift ===\n");
        fprintf(fp, "n_drift(rep): 20=%d  23=%d  d=%+d\n", a->n_drift,
                b->n_drift, b->n_drift - a->n_drift);
        fprintf(fp, "drift_events: 20=%d  23=%d  d=%+d\n", a->n_drift_events,
                b->n_drift_events, b->n_drift_events - a->n_drift_events);
        fprintf(fp, "requench_acc: 20=%d  23=%d\n", a->n_requench_acc,
                b->n_requench_acc);
        fprintf(fp, "requench_rej: 20=%d  23=%d\n", a->n_requench_rej,
                b->n_requench_rej);
        fprintf(fp, "discard:      20=%d  23=%d\n", a->n_discard, b->n_discard);

        fprintf(fp, "\n=== 4) CONTACT topology POST_PACK (jam exit, SKIP harden)"
                    " ===\n");
        fprintf(fp, "Nb:           20=%d  23=%d  d=%+d\n", a->post_pack.n_bond,
                b->post_pack.n_bond,
                b->post_pack.n_bond - a->post_pack.n_bond);
        fprintf(fp, "Z_int:        20=%.4f  23=%.4f  d=%+.4f\n",
                a->post_pack.Z_int, b->post_pack.Z_int,
                b->post_pack.Z_int - a->post_pack.Z_int);
        fprintf(fp, "fabric:       20=%.4f  23=%.4f  d=%+.4f\n",
                a->post_pack.fabric_aniso, b->post_pack.fabric_aniso,
                b->post_pack.fabric_aniso - a->post_pack.fabric_aniso);
        fprintf(fp, "phi_int:      20=%.5f  23=%.5f  d=%+.5f\n",
                a->post_pack.phi_int, b->post_pack.phi_int,
                b->post_pack.phi_int - a->post_pack.phi_int);

        fprintf(fp, "\n=== 5) OVclean effect (POST_OVCLEAN - POST_PACK) ===\n");
        fprintf(fp, "geom_clean:   20=%d  23=%d\n", a->geom_clean, b->geom_clean);
        fprintf(fp, "dNb:          20=%+d  23=%+d\n",
                a->post_ov.n_bond - a->post_pack.n_bond,
                b->post_ov.n_bond - b->post_pack.n_bond);
        fprintf(fp, "dZ_int:       20=%+.4f  23=%+.4f\n",
                a->post_ov.Z_int - a->post_pack.Z_int,
                b->post_ov.Z_int - b->post_pack.Z_int);
        fprintf(fp, "d_fabric:     20=%+.4f  23=%+.4f\n",
                a->post_ov.fabric_aniso - a->post_pack.fabric_aniso,
                b->post_ov.fabric_aniso - b->post_pack.fabric_aniso);
        fprintf(fp, "POST_OV Nb:   20=%d  23=%d  d=%+d\n", a->post_ov.n_bond,
                b->post_ov.n_bond, b->post_ov.n_bond - a->post_ov.n_bond);

        fprintf(fp, "\n=== Bifurcation call ===\n");
        {
            double dN0 = fabs(b->start_N - a->start_N);
            double dNb = fabs((double)(b->post_pack.n_bond - a->post_pack.n_bond));
            double dZ = fabs(b->post_pack.Z_int - a->post_pack.Z_int);
            double dF = fabs(b->post_pack.fabric_aniso - a->post_pack.fabric_aniso);
            double dNb_ov20 = fabs((double)(a->post_ov.n_bond - a->post_pack.n_bond));
            double dNb_ov23 = fabs((double)(b->post_ov.n_bond - b->post_pack.n_bond));
            if (dNb_ov20 <= 5.0 && dNb_ov23 <= 5.0 &&
                fabs(a->post_ov.fabric_aniso - a->post_pack.fabric_aniso) < 0.01 &&
                fabs(b->post_ov.fabric_aniso - b->post_pack.fabric_aniso) < 0.01)
                fprintf(fp, "OVclean: NOT the main Nb/Z/fabric bifurcation "
                            "(small PRE→POST deltas).\n");
            else
                fprintf(fp, "OVclean: MAY amplify topology (check dNb/dF).\n");
            if (dN0 >= 5.0 || fabs(b->start_phi - a->start_phi) > 0.01)
                fprintf(fp, "RSA/start: ALREADY diverged (N/phi at start).\n");
            else
                fprintf(fp, "RSA/start: similar N/phi; bifurcation later.\n");
            if (fabs((double)(b->n_accept - a->n_accept)) >= 3 ||
                fabs((double)(b->recov - a->recov)) >= 20 ||
                fabs(b->exit_s - a->exit_s) > 0.005)
                fprintf(fp, "Jam path/stop: DIFFERENT (accept/recov/s).\n");
            else
                fprintf(fp, "Jam path/stop: similar counters; check Z on "
                            "accept traj.\n");
            if (fabs((double)(b->n_drift - a->n_drift)) >= 1 ||
                fabs((double)(b->n_discard - a->n_discard)) >= 1)
                fprintf(fp, "Recovery/drift: DIFFERENT rearrange history.\n");
            else
                fprintf(fp, "Recovery/drift: similar event counts.\n");
            fprintf(fp, "Topology gap at POST_PACK: dNb=%.0f dZ=%.3f dF=%.4f\n",
                    dNb, dZ, dF);
            if (i19 >= 0)
                fprintf(fp, "Reference seed19 POST_PACK Nb=%d Z=%.3f F=%.4f\n",
                        rows[i19].post_pack.n_bond, rows[i19].post_pack.Z_int,
                        rows[i19].post_pack.fabric_aniso);
        }
        fclose(fp);
    }

    fp = fopen(OUT_DIR "/report/gate_draft.txt", "w");
    if (fp) {
        fprintf(fp, "DRAFT only — NOT frozen this round.\n\n");
        fprintf(fp, "Proposed GEOMETRY GENERATION GATES (hard candidates):\n");
        fprintf(fp, "  1. phi_int          (density floor/ceiling)\n");
        fprintf(fp, "  2. Z_int            (CONTACT after pack or after OVclean)\n");
        fprintf(fp, "  3. Nb               (CONTACT bond count; strong nu corr)\n");
        fprintf(fp, "  4. fabric_aniso     (CONTACT fabric; strong nu corr)\n\n");
        fprintf(fp, "Observation-only (not gates this draft):\n");
        fprintf(fp, "  - E, nu, R2\n");
        fprintf(fp, "  - EA_x/EA_y (downstream stiffness)\n");
        fprintf(fp, "  - frac_ortho (weaker nu corr than fabric/Nb)\n");
        fprintf(fp, "  - phi_bin_CV\n\n");
        fprintf(fp, "Suggested use: multi-seed pack is FAIL unless gates pass "
                    "with narrow CV;\n");
        fprintf(fp, "do NOT lock kn/ks until geometry gates hold.\n");
        fprintf(fp, "Numeric thresholds: DEFER (need more packs after fix).\n");
        fclose(fp);
    }

    fp = fopen(OUT_DIR "/report/audit_verdict.txt", "w");
    if (fp) {
        fprintf(fp, "M2 packing-variance root-cause audit\n");
        fprintf(fp, "BUILD_STAMP=pack_var_audit_20260826\n");
        fprintf(fp, "scope: read-only; no algorithm change; no lock; no T2\n");
        fprintf(fp, "focus: seed20 vs seed23 (+19 ref)\n");
        fprintf(fp, "details: report/bifurcation_20_vs_23.txt\n");
        fprintf(fp, "gates: report/gate_draft.txt (DRAFT, not frozen)\n");
        fprintf(fp, "GO_lock_kn_ks: NO\n");
        fprintf(fp, "GO_T2_Ft: HOLD\n");
        fclose(fp);
    }
}

int main(void)
{
    AuditRow rows[N_SEED];
    int i;

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    printf("[AUDIT] BUILD_STAMP=pack_var_audit_20260826 seeds=19,20,23\n");
    printf("[AUDIT] read-only stage logging; no kn/r scan; no lock\n");

    for (i = 0; i < N_SEED; ++i) {
        if (run_seed(g_seeds[i], &rows[i]) != 0)
            printf("[AUDIT] seed=%u FAILED\n", g_seeds[i]);
    }
    write_reports(rows);
    printf("[AUDIT] wrote %s\n", OUT_DIR);
    return 0;
}
