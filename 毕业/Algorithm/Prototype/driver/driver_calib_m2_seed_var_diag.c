/*
 * M2 seed-variance diagnostic (NOT a kn/r search, NOT a lock).
 * kn=4.0e8, ks=1.16e8 fixed. Seeds 20260819..20260823.
 * 20260822 = COMPLETENESS_RERUN only (not a physical FAIL if geom lags).
 * PRIMARY analysis set = 19/20/21/23.
 * GO_lock_kn_ks=NO  GO_T2_Ft=HOLD
 * BUILD_STAMP=seed_var_diag_20260826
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

#define OUT_DIR       "Result/CALIB_M2_seed_var_diag"
#define CAL_W         0.048
#define CAL_H         0.100
#define CAL_THICKNESS 0.005
#define CAL_RHO       2000.0
#define CAL_PHI       0.84
#define R_MIN         0.0016
#define R_MAX         0.0024
#define KN_FIX        4.0e8
#define KS_FIX        1.16e8
#define FT_IMMORTAL   1.0e12
#define GAP_TOL       1.0e-9
#define GAP_REL       0.01
#define OV_HARD_TOL   1.0e-11
#define QS_MASS_FAC   1.0e3
#define GRIP_LAYERS   2.0
#define DEM_DAMP      0.995
#define SAMPLE_EVERY  200
#define STEPS_CAP     800000
#define EPS_A_MAX     5.0e-4
#define V_LOAD        2.0e-2
#define EPS_AX_PROBE  1.0e-6
#define GAMMA_SH      1.0e-6
#define N_SEED        5
#define SEED_COMP     20260822u
#define NX_BIN        4
#define NY_BIN        8
#define N_ANG         6

static const unsigned int g_seeds[N_SEED] = {
    20260819u, 20260820u, 20260821u, 20260822u, 20260823u};

static double *g_x0, *g_y0;
static int *g_is_bot, *g_is_top, *g_is_gauge;
static int g_n_bot, g_n_top, g_n_gauge, g_n_mid;
static double g_Rmean, g_w0_mid, g_meanx0, g_rmsx0, g_s_frozen;

typedef struct {
    unsigned int seed;
    int role_completeness; /* 1 = seed 22 ledger only */
    int geom_clean, elastic_ok, N, n_bond, n_cand;
    int n_bot, n_top, n_gauge, n_mid, nfit;
    int dir_x, dir_y, dir_diag, n_ov, sweeps;
    int extra_rounds;
    double s, phi_all, phi_int, ov_h;
    double Z_mean, Z_int, frac_ortho, frac_diag;
    double Fxx, Fyy, Fxy, fabric_aniso;
    double phi_bin_cv, EA_x, EA_y, GA, EA_ratio;
    double E, R2;
    double nu_bbox_mean, nu_ols, nu_end_win, nu_late;
    double nu_meanx_mean, nu_rms_mean;
    double nu_bbox_std, eps_lat_mean, lat_force_ratio;
    double Fx_bot, Fx_top, Fy_bot, Fy_top;
    double w0_mid;
} SeedRow;

static void ensure_dirs(void)
{
    MKDIR("Result");
    MKDIR(OUT_DIR);
    MKDIR(OUT_DIR "/report");
    MKDIR(OUT_DIR "/sigma_eps");
    MKDIR(OUT_DIR "/geom");
}

static void fill_j3(RectDensePackConfig *cfg, unsigned int seed)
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
}

static void free_grips_x0(void)
{
    free(g_x0); g_x0 = NULL;
    free(g_y0); g_y0 = NULL;
    free(g_is_bot); g_is_bot = NULL;
    free(g_is_top); g_is_top = NULL;
    free(g_is_gauge); g_is_gauge = NULL;
}

static int capture_x0(void)
{
    int i;
    free(g_x0); free(g_y0);
    g_x0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!g_x0 || !g_y0) return -1;
    g_Rmean = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        g_x0[i] = sphere_x[i];
        g_y0[i] = sphere_y[i];
        sphere_z[i] = 0.0;
        g_Rmean += sphere_radius[i];
    }
    g_Rmean /= (double)sphere_num;
    return 0;
}

static void refresh_x0(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        g_x0[i] = sphere_x[i];
        g_y0[i] = sphere_y[i];
    }
}

static void restore_x0(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        sphere_x[i] = g_x0[i];
        sphere_y[i] = g_y0[i];
        sphere_z[i] = 0.0;
        sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
    }
}

static int in_midband(int i)
{
    double y_lo = -0.1 * CAL_H, y_hi = 0.1 * CAL_H;
    return (g_is_gauge[i] && g_y0[i] >= y_lo && g_y0[i] <= y_hi);
}

static void mark_grips(void)
{
    int i;
    double ymin = 1e300, ymax = -1e300, grip_h;
    double xmin = 1e300, xmax = -1e300, sx = 0.0, sxx = 0.0;
    free(g_is_bot); free(g_is_top); free(g_is_gauge);
    g_n_bot = g_n_top = g_n_gauge = g_n_mid = 0;
    g_is_bot = (int *)calloc((size_t)sphere_num, sizeof(int));
    g_is_top = (int *)calloc((size_t)sphere_num, sizeof(int));
    g_is_gauge = (int *)calloc((size_t)sphere_num, sizeof(int));
    if (!g_is_bot || !g_is_top || !g_is_gauge) return;
    for (i = 0; i < sphere_num; ++i) {
        if (g_y0[i] < ymin) ymin = g_y0[i];
        if (g_y0[i] > ymax) ymax = g_y0[i];
    }
    grip_h = GRIP_LAYERS * 2.0 * g_Rmean;
    for (i = 0; i < sphere_num; ++i) {
        if (g_y0[i] - ymin <= grip_h + 1e-12) {
            g_is_bot[i] = 1; g_n_bot++;
            sphere_motion_mode[i] = MOTION_UNSET;
        } else if (ymax - g_y0[i] <= grip_h + 1e-12) {
            g_is_top[i] = 1; g_n_top++;
            sphere_motion_mode[i] = MOTION_UNSET;
        } else {
            g_is_gauge[i] = 1; g_n_gauge++;
            sphere_motion_mode[i] = MOTION_FREE;
        }
    }
    g_meanx0 = 0.0;
    g_w0_mid = CAL_W;
    for (i = 0; i < sphere_num; ++i) {
        if (!in_midband(i)) continue;
        g_n_mid++;
        if (g_x0[i] < xmin) xmin = g_x0[i];
        if (g_x0[i] > xmax) xmax = g_x0[i];
        sx += fabs(g_x0[i]);
        sxx += g_x0[i] * g_x0[i];
    }
    if (g_n_mid >= 4) {
        g_w0_mid = xmax - xmin;
        g_meanx0 = sx / (double)g_n_mid;
        g_rmsx0 = sqrt(sxx / (double)g_n_mid);
    } else {
        g_meanx0 = 0.25 * CAL_W;
        g_rmsx0 = 0.25 * CAL_W;
    }
}

static void dem_damp(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        sphere_vx[i] *= DEM_DAMP;
        sphere_vy[i] *= DEM_DAMP;
        sphere_vz[i] *= DEM_DAMP;
    }
}

static void drive_grips(double uy_bot, double uy_top)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        if (g_is_bot[i]) {
            sphere_x[i] = g_x0[i];
            sphere_y[i] = g_y0[i] + uy_bot;
            sphere_z[i] = 0.0;
            sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
        } else if (g_is_top[i]) {
            sphere_x[i] = g_x0[i];
            sphere_y[i] = g_y0[i] + uy_top;
            sphere_z[i] = 0.0;
            sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
        }
    }
}

static void grip_reaction(double *Fbx, double *Fby, double *Ftx, double *Fty)
{
    int i;
    *Fbx = *Fby = *Ftx = *Fty = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        if (g_is_bot[i]) { *Fbx += sphere_fx[i]; *Fby += sphere_fy[i]; }
        if (g_is_top[i]) { *Ftx += sphere_fx[i]; *Fty += sphere_fy[i]; }
    }
}

static void measure_strains(double *eps_a, double *eps_bbox, double *eps_meanx,
                            double *eps_rms, int *n_mid)
{
    int i, nb = 0, nt = 0, n = 0;
    double dy_bot = 0.0, dy_top = 0.0;
    double xmin = 1e300, xmax = -1e300, sx = 0.0, sxx = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        if (g_is_bot[i]) { dy_bot += sphere_y[i] - g_y0[i]; nb++; }
        if (g_is_top[i]) { dy_top += sphere_y[i] - g_y0[i]; nt++; }
    }
    if (nb > 0) dy_bot /= (double)nb;
    if (nt > 0) dy_top /= (double)nt;
    *eps_a = (dy_top - dy_bot) / CAL_H;
    for (i = 0; i < sphere_num; ++i) {
        if (!in_midband(i)) continue;
        if (sphere_x[i] < xmin) xmin = sphere_x[i];
        if (sphere_x[i] > xmax) xmax = sphere_x[i];
        sx += fabs(sphere_x[i]);
        sxx += sphere_x[i] * sphere_x[i];
        n++;
    }
    *n_mid = n;
    if (n >= 4 && g_w0_mid > 0.0)
        *eps_bbox = ((xmax - xmin) - g_w0_mid) / g_w0_mid;
    else
        *eps_bbox = 0.0;
    if (n >= 4 && g_meanx0 > 0.0)
        *eps_meanx = (sx / (double)n - g_meanx0) / g_meanx0;
    else
        *eps_meanx = 0.0;
    if (n >= 4 && g_rmsx0 > 0.0)
        *eps_rms = (sqrt(sxx / (double)n) - g_rmsx0) / g_rmsx0;
    else
        *eps_rms = 0.0;
}

static double compute_dt(void)
{
    double m = CAL_RHO * M_PI * g_Rmean * g_Rmean * CAL_THICKNESS * QS_MASS_FAC;
    double dt = 0.15 * sqrt(m / (KN_FIX + 1e-30));
    if (dt > 5e-7) dt = 5e-7;
    if (dt < 1e-9) dt = 1e-9;
    return dt;
}

static int geom_pass(double *ov_h, int *nh, int *sweeps)
{
    int rc_g, rc_m, sw_g = 0, sw_m = 0, sw2 = 0;
    rc_g = sphere_rect_fixed_radii_geom_unstack(
        0.0, 0.0, 0.5 * CAL_W, 0.5 * CAL_H, 40000, OV_HARD_TOL, ov_h, nh,
        &sw_g);
    *sweeps += sw_g;
    if (rc_g == 0 && *ov_h <= OV_HARD_TOL) return 1;
    rc_m = sphere_rect_fixed_radii_hard_quench(
        0.0, 0.0, 0.5 * CAL_W, 0.5 * CAL_H, CAL_RHO, CAL_THICKNESS, 80000,
        OV_HARD_TOL, ov_h, nh, &sw_m);
    *sweeps += sw_m;
    if (rc_m == 0 && *ov_h <= OV_HARD_TOL) return 1;
    rc_g = sphere_rect_fixed_radii_geom_unstack(
        0.0, 0.0, 0.5 * CAL_W, 0.5 * CAL_H, 40000, OV_HARD_TOL, ov_h, nh,
        &sw2);
    *sweeps += sw2;
    return (rc_g == 0 && *ov_h <= OV_HARD_TOL) ? 1 : 0;
}

static int geom_exit_clean(int extra_rounds, double *ov_h, int *nh, int *sweeps)
{
    int i, r, r_ok = 1, clean;
    double *R_snap = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!R_snap) return 0;
    for (i = 0; i < sphere_num; ++i) R_snap[i] = sphere_radius[i];
    *ov_h = 0.0;
    *nh = 0;
    *sweeps = 0;
    clean = geom_pass(ov_h, nh, sweeps);
    for (r = 0; r < extra_rounds && !clean; ++r)
        clean = geom_pass(ov_h, nh, sweeps);
    for (i = 0; i < sphere_num; ++i) {
        if (fabs(sphere_radius[i] - R_snap[i]) > 0.0) r_ok = 0;
        sphere_mass[i] = CAL_RHO * M_PI * sphere_radius[i] * sphere_radius[i] *
                         CAL_THICKNESS * QS_MASS_FAC;
        sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
    }
    free(R_snap);
    return (r_ok && clean) ? 1 : 0;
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
        bond_kn[b] = KN_FIX;
        bond_ks[b] = KS_FIX;
        bond_ft[b] = FT_IMMORTAL;
        bond_active[b] = BOND_ACTIVE;
    }
    return 0;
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

static void write_particles(unsigned int seed)
{
    FILE *fp;
    char path[640];
    int i;
    snprintf(path, sizeof(path), "%s/geom/seed_%u_particles.csv", OUT_DIR, seed);
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "id,x,y,R,role\n");
    for (i = 0; i < sphere_num; ++i) {
        const char *role = "other";
        if (g_is_bot && g_is_bot[i]) role = "bot";
        else if (g_is_top && g_is_top[i]) role = "top";
        else if (g_is_gauge && g_is_gauge[i])
            role = in_midband(i) ? "mid" : "gauge";
        fprintf(fp, "%d,%.10e,%.10e,%.10e,%s\n", i, sphere_x[i], sphere_y[i],
                sphere_radius[i], role);
    }
    fclose(fp);
}

static void topo_and_fabric(SeedRow *row, unsigned int seed)
{
    int *deg = (int *)calloc((size_t)sphere_num, sizeof(int));
    int angc[N_ANG];
    int i, b, ni = 0, k;
    double band = 2.0 * g_Rmean, sa = 0.0, si = 0.0;
    double area[NX_BIN * NY_BIN];
    FILE *fp;
    char path[640];

    memset(angc, 0, sizeof(angc));
    memset(area, 0, sizeof(area));
    row->dir_x = row->dir_y = row->dir_diag = 0;
    row->Fxx = row->Fyy = row->Fxy = row->fabric_aniso = 0.0;
    if (!deg) return;
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        double dx = sphere_x[a] - sphere_x[c];
        double dy = sphere_y[a] - sphere_y[c];
        double d = hypot(dx, dy);
        double ang, nx, ny;
        int bin;
        deg[a]++; deg[c]++;
        if (d < 1e-18) continue;
        nx = dx / d; ny = dy / d;
        row->Fxx += nx * nx;
        row->Fyy += ny * ny;
        row->Fxy += nx * ny;
        ang = fabs(atan2(dy, dx)) * 180.0 / M_PI;
        if (ang > 90.0) ang = 180.0 - ang;
        if (ang < 15.0) row->dir_x++;
        else if (ang > 75.0) row->dir_y++;
        else row->dir_diag++;
        bin = (int)(ang / 15.0);
        if (bin >= N_ANG) bin = N_ANG - 1;
        if (bin < 0) bin = 0;
        angc[bin]++;
    }
    if (bond_num > 0) {
        double tr, disc, l1, l2;
        row->Fxx /= (double)bond_num;
        row->Fyy /= (double)bond_num;
        row->Fxy /= (double)bond_num;
        tr = row->Fxx + row->Fyy;
        disc = sqrt((row->Fxx - row->Fyy) * (row->Fxx - row->Fyy) +
                    4.0 * row->Fxy * row->Fxy);
        l1 = 0.5 * (tr + disc);
        l2 = 0.5 * (tr - disc);
        if (l1 + l2 > 1e-30)
            row->fabric_aniso = (l1 - l2) / (l1 + l2);
        row->frac_ortho =
            (double)(row->dir_x + row->dir_y) / (double)bond_num;
        row->frac_diag = (double)row->dir_diag / (double)bond_num;
    }
    for (i = 0; i < sphere_num; ++i) {
        int bnd = (fabs(sphere_x[i]) > 0.5 * CAL_W - band) ||
                  (fabs(sphere_y[i]) > 0.5 * CAL_H - band);
        int ix, iy, id;
        sa += (double)deg[i];
        if (!bnd) { si += (double)deg[i]; ni++; }
        ix = (int)((sphere_x[i] + 0.5 * CAL_W) / CAL_W * NX_BIN);
        iy = (int)((sphere_y[i] + 0.5 * CAL_H) / CAL_H * NY_BIN);
        if (ix < 0) ix = 0;
        if (ix >= NX_BIN) ix = NX_BIN - 1;
        if (iy < 0) iy = 0;
        if (iy >= NY_BIN) iy = NY_BIN - 1;
        id = iy * NX_BIN + ix;
        area[id] += M_PI * sphere_radius[i] * sphere_radius[i];
    }
    row->Z_mean = (sphere_num > 0) ? sa / (double)sphere_num : 0.0;
    row->Z_int = (ni > 0) ? si / (double)ni : 0.0;
    {
        double cell = (CAL_W / NX_BIN) * (CAL_H / NY_BIN);
        double m = 0.0, s2 = 0.0, cv;
        int nb = NX_BIN * NY_BIN;
        for (k = 0; k < nb; ++k) m += area[k] / cell;
        m /= (double)nb;
        for (k = 0; k < nb; ++k) {
            double d = area[k] / cell - m;
            s2 += d * d;
        }
        cv = (m > 1e-30) ? sqrt(s2 / (double)nb) / m : 0.0;
        row->phi_bin_cv = cv;
        snprintf(path, sizeof(path), "%s/geom/seed_%u_spatial.csv", OUT_DIR,
                 seed);
        fp = fopen(path, "w");
        if (fp) {
            fprintf(fp, "ix,iy,phi_bin\n");
            for (k = 0; k < nb; ++k)
                fprintf(fp, "%d,%d,%.6f\n", k % NX_BIN, k / NX_BIN,
                        area[k] / cell);
            fclose(fp);
        }
    }
    snprintf(path, sizeof(path), "%s/geom/seed_%u_orient_hist.csv", OUT_DIR,
             seed);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "ang_lo,ang_hi,count,frac\n");
        for (k = 0; k < N_ANG; ++k)
            fprintf(fp, "%d,%d,%d,%.6f\n", k * 15, (k + 1) * 15, angc[k],
                    (bond_num > 0) ? (double)angc[k] / (double)bond_num : 0.0);
        fclose(fp);
    }
    free(deg);
}

static void force_eval(void)
{
    sphere_clear_force();
    bond_compute_force();
}

static void probe_stiff(SeedRow *row)
{
    int i;
    double Fx = 0.0, Fy = 0.0, Fs = 0.0;
    double Ax = CAL_H * CAL_THICKNESS, Ay = CAL_W * CAL_THICKNESS;
    restore_x0();
    for (i = 0; i < sphere_num; ++i) {
        sphere_x[i] = g_x0[i] + EPS_AX_PROBE * g_x0[i];
        sphere_y[i] = g_y0[i];
    }
    force_eval();
    for (i = 0; i < sphere_num; ++i)
        if (g_x0[i] > 0.5 * CAL_W - 2.0 * g_Rmean) Fx += sphere_fx[i];
    row->EA_x = fabs(Fx) / (EPS_AX_PROBE * Ax + 1e-30);
    restore_x0();
    for (i = 0; i < sphere_num; ++i) {
        sphere_x[i] = g_x0[i];
        sphere_y[i] = g_y0[i] + EPS_AX_PROBE * g_y0[i];
    }
    force_eval();
    for (i = 0; i < sphere_num; ++i)
        if (g_y0[i] > 0.5 * CAL_H - 2.0 * g_Rmean) Fy += sphere_fy[i];
    row->EA_y = fabs(Fy) / (EPS_AX_PROBE * Ay + 1e-30);
    restore_x0();
    for (i = 0; i < sphere_num; ++i) {
        sphere_x[i] = g_x0[i] + GAMMA_SH * g_y0[i];
        sphere_y[i] = g_y0[i];
    }
    force_eval();
    for (i = 0; i < sphere_num; ++i)
        if (g_y0[i] > 0.5 * CAL_H - 2.0 * g_Rmean) Fs += sphere_fx[i];
    row->GA = fabs(Fs) / (GAMMA_SH * Ay + 1e-30);
    restore_x0();
    if (row->EA_y > 1e-30) {
        row->EA_ratio = row->EA_x / row->EA_y;
        if (row->EA_ratio < 1.0) row->EA_ratio = 1.0 / row->EA_ratio;
    }
}

static int run_elastic(SeedRow *row, const char *sig_path)
{
    FILE *fp;
    int step, nfit = 0, i, nbuf = 0, cap = 4096, n_mid;
    double dt, uy = 0.0, eps_a, eps_b, eps_m, eps_r, Fbx, Fby, Ftx, Fty, F, sig;
    double sxe = 0.0, see = 0.0, sx = 0.0, se = 0.0;
    double s_el = 0.0, s_ee2 = 0.0, s_ll = 0.0;
    double nu_acc = 0.0, nu2_acc = 0.0, nu_mx_acc = 0.0, nu_rms_acc = 0.0;
    double elat_acc = 0.0, fxb = 0.0, fxt = 0.0, fyb = 0.0, fyt = 0.0;
    double ss_res = 0.0, ss_tot = 0.0, sig_mean = 0.0;
    double E_fit = 0.0, R2 = 0.0, nu_ols = 0.0;
    double A = CAL_W * CAL_THICKNESS;
    double *eps_buf, *sig_buf;
    double nu_end = 0.0, nu_late = 0.0;
    int b;

    restore_x0();
    for (b = 0; b < bond_num; ++b) {
        bond_kn[b] = KN_FIX;
        bond_ks[b] = KS_FIX;
        bond_ft[b] = FT_IMMORTAL;
        bond_active[b] = BOND_ACTIVE;
    }
    dt = compute_dt();
    proto_dt = dt;
    eps_buf = (double *)malloc(sizeof(double) * (size_t)cap);
    sig_buf = (double *)malloc(sizeof(double) * (size_t)cap);
    if (!eps_buf || !sig_buf) {
        free(eps_buf); free(sig_buf);
        return -1;
    }
    fp = fopen(sig_path, "w");
    if (!fp) { free(eps_buf); free(sig_buf); return -2; }
    fprintf(fp, "step,uy,eps_a,eps_lat_bbox,eps_lat_meanx,eps_lat_rms,"
                "F_avg,sigma,nu_bbox,nu_meanx,nu_rms,Fx_bot,Fy_bot,Fx_top,"
                "Fy_top,n_mid\n");
    for (step = 0; step <= STEPS_CAP; ++step) {
        uy = V_LOAD * proto_dt * (double)step;
        drive_grips(+0.5 * uy, -0.5 * uy);
        sphere_clear_force();
        bond_compute_force();
        dem_step();
        drive_grips(+0.5 * uy, -0.5 * uy);
        dem_damp();
        if (step % SAMPLE_EVERY == 0) {
            double nu_b, nu_mx, nu_rm, eps_signed;
            sphere_clear_force();
            bond_compute_force();
            grip_reaction(&Fbx, &Fby, &Ftx, &Fty);
            F = 0.5 * (fabs(Fby) + fabs(Fty));
            measure_strains(&eps_signed, &eps_b, &eps_m, &eps_r, &n_mid);
            eps_a = fabs(eps_signed);
            sig = F / A;
            nu_b = (fabs(eps_signed) > 1e-12) ? (-eps_b / eps_signed) : 0.0;
            nu_mx = (fabs(eps_signed) > 1e-12) ? (-eps_m / eps_signed) : 0.0;
            nu_rm = (fabs(eps_signed) > 1e-12) ? (-eps_r / eps_signed) : 0.0;
            nu_late = nu_b;
            fprintf(fp,
                    "%d,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,"
                    "%.6e,%.6e,%.6e,%.6e,%d\n",
                    step, uy, eps_a, eps_b, eps_m, eps_r, F, sig, nu_b, nu_mx,
                    nu_rm, Fbx, Fby, Ftx, Fty, n_mid);
            if (eps_a >= 0.1 * EPS_A_MAX && eps_a <= 0.4 * EPS_A_MAX) {
                sxe += sig * eps_a; see += eps_a * eps_a;
                sx += sig; se += eps_a;
                s_el += eps_signed * eps_b;
                s_ee2 += eps_signed * eps_signed;
                s_ll += eps_b * eps_b;
                nu_acc += nu_b; nu2_acc += nu_b * nu_b;
                nu_mx_acc += nu_mx; nu_rms_acc += nu_rm;
                elat_acc += eps_b;
                fxb += Fbx; fxt += Ftx; fyb += Fby; fyt += Fty;
                nu_end = nu_b;
                if (nbuf >= cap) {
                    cap *= 2;
                    eps_buf = (double *)realloc(eps_buf,
                                                sizeof(double) * (size_t)cap);
                    sig_buf = (double *)realloc(sig_buf,
                                                sizeof(double) * (size_t)cap);
                    if (!eps_buf || !sig_buf) {
                        fclose(fp); free(eps_buf); free(sig_buf);
                        return -3;
                    }
                }
                eps_buf[nbuf] = eps_a; sig_buf[nbuf] = sig; nbuf++; nfit++;
            }
        }
        if (fabs(uy) / CAL_H >= EPS_A_MAX) break;
    }
    fclose(fp);
    if (nfit >= 3 && see > 0.0) {
        double den = (double)nfit * see - se * se;
        double a0 = 0.0;
        if (fabs(den) > 1e-30)
            E_fit = ((double)nfit * sxe - sx * se) / den;
        a0 = (sx - E_fit * se) / (double)nfit;
        for (i = 0; i < nbuf; ++i) sig_mean += sig_buf[i];
        sig_mean /= (double)nbuf;
        for (i = 0; i < nbuf; ++i) {
            double pred = a0 + E_fit * eps_buf[i];
            double r = sig_buf[i] - pred;
            double t = sig_buf[i] - sig_mean;
            ss_res += r * r; ss_tot += t * t;
        }
        R2 = (ss_tot > 1e-30) ? (1.0 - ss_res / ss_tot) : 0.0;
        if (s_ee2 > 1e-30) nu_ols = -s_el / s_ee2;
        row->nu_bbox_mean = nu_acc / (double)nfit;
        row->nu_meanx_mean = nu_mx_acc / (double)nfit;
        row->nu_rms_mean = nu_rms_acc / (double)nfit;
        row->nu_bbox_std = sqrt(fmax(0.0, nu2_acc / (double)nfit -
                                            row->nu_bbox_mean * row->nu_bbox_mean));
        row->eps_lat_mean = elat_acc / (double)nfit;
        row->Fx_bot = fxb / (double)nfit;
        row->Fx_top = fxt / (double)nfit;
        row->Fy_bot = fyb / (double)nfit;
        row->Fy_top = fyt / (double)nfit;
        {
            double fax = 0.5 * (fabs(row->Fy_bot) + fabs(row->Fy_top));
            double flx = 0.5 * (fabs(row->Fx_bot) + fabs(row->Fx_top));
            row->lat_force_ratio = (fax > 1e-30) ? flx / fax : 0.0;
        }
    }
    free(eps_buf); free(sig_buf);
    row->E = E_fit;
    row->R2 = R2;
    row->nu_ols = nu_ols;
    row->nu_end_win = nu_end;
    row->nu_late = nu_late;
    row->nfit = nfit;
    return (nfit >= 3 && E_fit > 0.0 && R2 >= 0.90) ? 0 : 1;
}

static double pearson(const double *x, const double *y, int n)
{
    int i;
    double sx = 0.0, sy = 0.0, sxx = 0.0, syy = 0.0, sxy = 0.0, den;
    if (n < 3) return 0.0;
    for (i = 0; i < n; ++i) {
        sx += x[i]; sy += y[i];
        sxx += x[i] * x[i]; syy += y[i] * y[i];
        sxy += x[i] * y[i];
    }
    den = sqrt(fmax(0.0, (double)n * sxx - sx * sx) *
               fmax(0.0, (double)n * syy - sy * sy));
    if (den < 1e-30) return 0.0;
    return ((double)n * sxy - sx * sy) / den;
}

static const char *r_tag(double r)
{
    double a = fabs(r);
    if (a >= 0.75) return "STRONG";
    if (a >= 0.45) return "MODERATE";
    return "WEAK";
}

static int run_one_seed(unsigned int seed, SeedRow *row)
{
    RectDensePackConfig cfg;
    RectDensePackReport prep;
    char path[640];
    int i, extra, n_cand = 0;

    memset(row, 0, sizeof(*row));
    row->seed = seed;
    row->role_completeness = (seed == SEED_COMP) ? 1 : 0;
    extra = row->role_completeness ? 3 : 0;
    row->extra_rounds = extra;
    fill_j3(&cfg, seed);

    if (prototype_initialize(8, 8, 6000, 120000) != 0) return -1;
    if (sphere_generate_rect_random_dense(&cfg, &prep) != 0) {
        prototype_finalize();
        return -2;
    }
    g_s_frozen = prep.s_pre_harden;
    for (i = 0; i < sphere_num; ++i) {
        sphere_mass[i] = CAL_RHO * M_PI * sphere_radius[i] * sphere_radius[i] *
                         CAL_THICKNESS * QS_MASS_FAC;
        sphere_motion_mode[i] = MOTION_FREE;
        sphere_region[i] = REGION_DEM;
    }
    if (capture_x0() != 0) { prototype_finalize(); return -3; }
    row->geom_clean = geom_exit_clean(extra, &row->ov_h, &row->n_ov,
                                      &row->sweeps);
    printf("[M2_VAR] seed=%u role=%s geom ov_h=%.3e n_ov=%d sweeps=%d extra=%d "
           "clean=%d\n",
           seed, row->role_completeness ? "COMPLETENESS_RERUN" : "PRIMARY",
           row->ov_h, row->n_ov, row->sweeps, extra, row->geom_clean);
    refresh_x0();
    mark_grips();
    row->N = sphere_num;
    row->s = g_s_frozen;
    row->phi_all = phi_all_now();
    row->phi_int = phi_int_now();
    row->n_bot = g_n_bot;
    row->n_top = g_n_top;
    row->n_gauge = g_n_gauge;
    row->n_mid = g_n_mid;
    row->w0_mid = g_w0_mid;
    write_particles(seed);

    if (!row->geom_clean) {
        printf("[M2_VAR] seed=%u geom NOT_CLEAN (elastic skipped)%s\n", seed,
               row->role_completeness ? " [completeness, not physical FAIL]"
                                      : "");
        free_grips_x0();
        prototype_finalize();
        return 0;
    }
    if (g_n_bot < 3 || g_n_top < 3 || install_contact(&n_cand) != 0) {
        printf("[M2_VAR] seed=%u install FAIL\n", seed);
        free_grips_x0();
        prototype_finalize();
        return 0;
    }
    row->n_cand = n_cand;
    row->n_bond = bond_num;
    topo_and_fabric(row, seed);
    probe_stiff(row);
    snprintf(path, sizeof(path), "%s/sigma_eps/seed_%u.csv", OUT_DIR, seed);
    if (run_elastic(row, path) == 0)
        row->elastic_ok = 1;
    printf("[M2_VAR] seed=%u N=%d Nb=%d Z_int=%.3f aniso=%.3f E=%.4e "
           "nu_bbox=%.4f nu_ols=%.4f nu_late=%.4f latF=%.3e R2=%.4f\n",
           seed, row->N, row->n_bond, row->Z_int, row->fabric_aniso, row->E,
           row->nu_bbox_mean, row->nu_ols, row->nu_late, row->lat_force_ratio,
           row->R2);
    free_grips_x0();
    prototype_finalize();
    return 0;
}

static void write_reports(SeedRow *rows)
{
    FILE *fp;
    int i, n_pri = 0, n_pri_el = 0, i20 = -1, i23 = -1, i22 = -1;
    double vE[N_SEED], vnu[N_SEED], vZ[N_SEED], vNb[N_SEED], van[N_SEED];
    double vor[N_SEED], vphi[N_SEED], vEA[N_SEED], vcv[N_SEED], vlat[N_SEED];
    double r_nuZ, r_nuNb, r_nuAn, r_nuOr, r_nuPhi, r_nuEA, r_nuCV, r_nuLat;
    double r_EZ, r_ENb, r_EAn, r_EOr, r_EPhi, r_EEA;
    int n_strong_nu = 0, n_strong_E = 0, est_disagree = 0, lat_anom = 0;
    const char *cause;

    fp = fopen(OUT_DIR "/report/seed_table.csv", "w");
    if (fp) {
        fprintf(fp,
                "seed,role,geom_clean,elastic_ok,N,n_bond,n_cand,s,phi_all,"
                "phi_int,ov_h,n_ov,sweeps,Z_mean,Z_int,dir_x,dir_y,dir_diag,"
                "frac_ortho,frac_diag,Fxx,Fyy,Fxy,fabric_aniso,phi_bin_cv,"
                "EA_x,EA_y,GA,EA_ratio,n_bot,n_top,n_gauge,n_mid,w0_mid,nfit,"
                "E,R2,nu_bbox_mean,nu_bbox_std,nu_ols,nu_end_win,nu_late,"
                "nu_meanx,nu_rms,eps_lat_mean,Fx_bot,Fy_bot,Fx_top,Fy_top,"
                "lat_force_ratio\n");
        for (i = 0; i < N_SEED; ++i) {
            SeedRow *r = &rows[i];
            fprintf(fp,
                    "%u,%s,%d,%d,%d,%d,%d,%.10f,%.10f,%.10f,%.6e,%d,%d,"
                    "%.6f,%.6f,%d,%d,%d,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,"
                    "%.6e,%.6e,%.6e,%.6f,%d,%d,%d,%d,%.6e,%d,%.6e,%.6f,"
                    "%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,"
                    "%.6e,%.6e,%.6e\n",
                    r->seed,
                    r->role_completeness ? "COMPLETENESS_RERUN" : "PRIMARY",
                    r->geom_clean, r->elastic_ok, r->N, r->n_bond, r->n_cand,
                    r->s, r->phi_all, r->phi_int, r->ov_h, r->n_ov, r->sweeps,
                    r->Z_mean, r->Z_int, r->dir_x, r->dir_y, r->dir_diag,
                    r->frac_ortho, r->frac_diag, r->Fxx, r->Fyy, r->Fxy,
                    r->fabric_aniso, r->phi_bin_cv, r->EA_x, r->EA_y, r->GA,
                    r->EA_ratio, r->n_bot, r->n_top, r->n_gauge, r->n_mid,
                    r->w0_mid, r->nfit, r->E, r->R2, r->nu_bbox_mean,
                    r->nu_bbox_std, r->nu_ols, r->nu_end_win, r->nu_late,
                    r->nu_meanx_mean, r->nu_rms_mean, r->eps_lat_mean,
                    r->Fx_bot, r->Fy_bot, r->Fx_top, r->Fy_top,
                    r->lat_force_ratio);
        }
        fclose(fp);
    }

    for (i = 0; i < N_SEED; ++i) {
        if (rows[i].seed == 20260820u) i20 = i;
        if (rows[i].seed == 20260823u) i23 = i;
        if (rows[i].seed == SEED_COMP) i22 = i;
        if (rows[i].role_completeness) continue;
        n_pri++;
        if (!rows[i].elastic_ok) continue;
        vE[n_pri_el] = rows[i].E;
        vnu[n_pri_el] = rows[i].nu_bbox_mean;
        vZ[n_pri_el] = rows[i].Z_int;
        vNb[n_pri_el] = (double)rows[i].n_bond;
        van[n_pri_el] = rows[i].fabric_aniso;
        vor[n_pri_el] = rows[i].frac_ortho;
        vphi[n_pri_el] = rows[i].phi_int;
        vEA[n_pri_el] = rows[i].EA_ratio;
        vcv[n_pri_el] = rows[i].phi_bin_cv;
        vlat[n_pri_el] = rows[i].lat_force_ratio;
        n_pri_el++;
    }

    r_nuZ = pearson(vnu, vZ, n_pri_el);
    r_nuNb = pearson(vnu, vNb, n_pri_el);
    r_nuAn = pearson(vnu, van, n_pri_el);
    r_nuOr = pearson(vnu, vor, n_pri_el);
    r_nuPhi = pearson(vnu, vphi, n_pri_el);
    r_nuEA = pearson(vnu, vEA, n_pri_el);
    r_nuCV = pearson(vnu, vcv, n_pri_el);
    r_nuLat = pearson(vnu, vlat, n_pri_el);
    r_EZ = pearson(vE, vZ, n_pri_el);
    r_ENb = pearson(vE, vNb, n_pri_el);
    r_EAn = pearson(vE, van, n_pri_el);
    r_EOr = pearson(vE, vor, n_pri_el);
    r_EPhi = pearson(vE, vphi, n_pri_el);
    r_EEA = pearson(vE, vEA, n_pri_el);

    if (fabs(r_nuZ) >= 0.75) n_strong_nu++;
    if (fabs(r_nuNb) >= 0.75) n_strong_nu++;
    if (fabs(r_nuAn) >= 0.75) n_strong_nu++;
    if (fabs(r_nuOr) >= 0.75) n_strong_nu++;
    if (fabs(r_nuPhi) >= 0.75) n_strong_nu++;
    if (fabs(r_EZ) >= 0.75) n_strong_E++;
    if (fabs(r_ENb) >= 0.75) n_strong_E++;
    if (fabs(r_EAn) >= 0.75) n_strong_E++;
    if (fabs(r_EOr) >= 0.75) n_strong_E++;
    if (fabs(r_EPhi) >= 0.75) n_strong_E++;

    for (i = 0; i < N_SEED; ++i) {
        double lo, hi, span;
        if (!rows[i].elastic_ok) continue;
        lo = rows[i].nu_bbox_mean;
        hi = rows[i].nu_bbox_mean;
        if (rows[i].nu_meanx_mean < lo) lo = rows[i].nu_meanx_mean;
        if (rows[i].nu_meanx_mean > hi) hi = rows[i].nu_meanx_mean;
        if (rows[i].nu_rms_mean < lo) lo = rows[i].nu_rms_mean;
        if (rows[i].nu_rms_mean > hi) hi = rows[i].nu_rms_mean;
        if (rows[i].nu_ols < lo) lo = rows[i].nu_ols;
        if (rows[i].nu_ols > hi) hi = rows[i].nu_ols;
        span = hi - lo;
        if (span > 0.03) est_disagree = 1;
        if (rows[i].lat_force_ratio > 0.15) lat_anom = 1;
    }

    if (n_strong_nu >= 1 || n_strong_E >= 1)
        cause = "PACKING_REPRODUCIBILITY_FIRST";
    else if (est_disagree || lat_anom ||
             (fabs(r_nuZ) < 0.45 && fabs(r_nuNb) < 0.45 &&
              fabs(r_nuAn) < 0.45 && fabs(r_nuOr) < 0.45))
        cause = "MECHANICS_OR_NU_DEFINITION_FIRST";
    else
        cause = "MIXED_INCONCLUSIVE";

    fp = fopen(OUT_DIR "/report/corr.txt", "w");
    if (fp) {
        fprintf(fp, "PRIMARY-only Pearson (n=%d elastic). Completeness seed "
                    "excluded.\n",
                n_pri_el);
        fprintf(fp, "nu vs Z_int     r=%+.4f  %s\n", r_nuZ, r_tag(r_nuZ));
        fprintf(fp, "nu vs N_bond    r=%+.4f  %s\n", r_nuNb, r_tag(r_nuNb));
        fprintf(fp, "nu vs fabric    r=%+.4f  %s\n", r_nuAn, r_tag(r_nuAn));
        fprintf(fp, "nu vs ortho     r=%+.4f  %s\n", r_nuOr, r_tag(r_nuOr));
        fprintf(fp, "nu vs phi_int   r=%+.4f  %s\n", r_nuPhi, r_tag(r_nuPhi));
        fprintf(fp, "nu vs EA_ratio  r=%+.4f  %s\n", r_nuEA, r_tag(r_nuEA));
        fprintf(fp, "nu vs phi_binCV r=%+.4f  %s\n", r_nuCV, r_tag(r_nuCV));
        fprintf(fp, "nu vs latF      r=%+.4f  %s\n", r_nuLat, r_tag(r_nuLat));
        fprintf(fp, "E  vs Z_int     r=%+.4f  %s\n", r_EZ, r_tag(r_EZ));
        fprintf(fp, "E  vs N_bond    r=%+.4f  %s\n", r_ENb, r_tag(r_ENb));
        fprintf(fp, "E  vs fabric    r=%+.4f  %s\n", r_EAn, r_tag(r_EAn));
        fprintf(fp, "E  vs ortho     r=%+.4f  %s\n", r_EOr, r_tag(r_EOr));
        fprintf(fp, "E  vs phi_int   r=%+.4f  %s\n", r_EPhi, r_tag(r_EPhi));
        fprintf(fp, "E  vs EA_ratio  r=%+.4f  %s\n", r_EEA, r_tag(r_EEA));
        if (i20 >= 0 && i23 >= 0 && rows[i20].elastic_ok &&
            rows[i23].elastic_ok) {
            SeedRow *a = &rows[i20], *b = &rows[i23];
            fprintf(fp, "\nPAIR seed20 vs seed23 (nu extremes from prior run)\n");
            fprintf(fp, "d_nu_bbox=%.4f  d_nu_ols=%.4f  d_nu_late=%.4f\n",
                    b->nu_bbox_mean - a->nu_bbox_mean,
                    b->nu_ols - a->nu_ols, b->nu_late - a->nu_late);
            fprintf(fp, "d_Z_int=%.4f  d_Nb=%d  d_aniso=%.4f  d_ortho=%.4f\n",
                    b->Z_int - a->Z_int, b->n_bond - a->n_bond,
                    b->fabric_aniso - a->fabric_aniso,
                    b->frac_ortho - a->frac_ortho);
            fprintf(fp, "d_phi_int=%.4f  d_EA_ratio=%.4f  d_E=%.4e\n",
                    b->phi_int - a->phi_int, b->EA_ratio - a->EA_ratio,
                    b->E - a->E);
            fprintf(fp, "d_n_mid=%d  d_latF=%.4e  d_nu_std=%.4f\n",
                    b->n_mid - a->n_mid,
                    b->lat_force_ratio - a->lat_force_ratio,
                    b->nu_bbox_std - a->nu_bbox_std);
        }
        fprintf(fp, "\ncause=%s\n", cause);
        fclose(fp);
    }

    fp = fopen(OUT_DIR "/report/primary_vs_completeness.txt", "w");
    if (fp) {
        fprintf(fp, "PRIMARY_SET=20260819,20260820,20260821,20260823\n");
        fprintf(fp, "COMPLETENESS_SEED=20260822\n");
        fprintf(fp, "NOTE: seed 22 is a ledger rerun, NOT a physical FAIL.\n");
        fprintf(fp, "primary_n=%d  primary_elastic_ok=%d\n", n_pri, n_pri_el);
        if (i22 >= 0) {
            fprintf(fp, "seed22_geom_clean=%d\n", rows[i22].geom_clean);
            fprintf(fp, "seed22_elastic_ok=%d\n", rows[i22].elastic_ok);
            fprintf(fp, "seed22_ov_h=%.6e n_ov=%d extra_rounds=%d sweeps=%d\n",
                    rows[i22].ov_h, rows[i22].n_ov, rows[i22].extra_rounds,
                    rows[i22].sweeps);
            if (rows[i22].elastic_ok)
                fprintf(fp, "seed22_E=%.6e seed22_nu_bbox=%.6f (listed "
                            "separately; not in PRIMARY corr)\n",
                        rows[i22].E, rows[i22].nu_bbox_mean);
            else
                fprintf(fp, "seed22_elastic=NOT_RUN_OR_FAIL (completeness "
                            "only)\n");
        }
        fclose(fp);
    }

    fp = fopen(OUT_DIR "/report/nu_estimators.csv", "w");
    if (fp) {
        fprintf(fp, "seed,role,n_mid,w0_mid,nu_bbox,nu_ols,nu_end_win,nu_late,"
                    "nu_meanx,nu_rms,nu_bbox_std,span_estimators\n");
        for (i = 0; i < N_SEED; ++i) {
            double lo, hi;
            if (!rows[i].elastic_ok) continue;
            lo = rows[i].nu_bbox_mean;
            hi = rows[i].nu_bbox_mean;
            if (rows[i].nu_ols < lo) lo = rows[i].nu_ols;
            if (rows[i].nu_ols > hi) hi = rows[i].nu_ols;
            if (rows[i].nu_meanx_mean < lo) lo = rows[i].nu_meanx_mean;
            if (rows[i].nu_meanx_mean > hi) hi = rows[i].nu_meanx_mean;
            if (rows[i].nu_rms_mean < lo) lo = rows[i].nu_rms_mean;
            if (rows[i].nu_rms_mean > hi) hi = rows[i].nu_rms_mean;
            fprintf(fp, "%u,%s,%d,%.6e,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,"
                        "%.6f\n",
                    rows[i].seed,
                    rows[i].role_completeness ? "COMPLETENESS_RERUN"
                                              : "PRIMARY",
                    rows[i].n_mid, rows[i].w0_mid, rows[i].nu_bbox_mean,
                    rows[i].nu_ols, rows[i].nu_end_win, rows[i].nu_late,
                    rows[i].nu_meanx_mean, rows[i].nu_rms_mean,
                    rows[i].nu_bbox_std, hi - lo);
        }
        fclose(fp);
    }

    fp = fopen(OUT_DIR "/report/verdict.txt", "w");
    if (fp) {
        fprintf(fp, "M2 seed-variance diagnostic\n");
        fprintf(fp, "BUILD_STAMP=seed_var_diag_20260826\n");
        fprintf(fp, "kn=%.6e ks=%.6e (fixed; NOT locked)\n", KN_FIX, KS_FIX);
        fprintf(fp, "PRIMARY_SET=19/20/21/23  COMPLETENESS=22\n");
        fprintf(fp, "primary_elastic_ok=%d / %d\n", n_pri_el, n_pri);
        fprintf(fp, "nu_estimator_span>0.03_any_seed=%s\n",
                est_disagree ? "YES" : "NO");
        fprintf(fp, "lat_force_ratio>0.15_any_seed=%s\n",
                lat_anom ? "YES" : "NO");
        fprintf(fp, "n_strong_corr_nu=%d  n_strong_corr_E=%d\n", n_strong_nu,
                n_strong_E);
        fprintf(fp, "CAUSE: %s\n", cause);
        fprintf(fp, "GO_lock_kn_ks: NO\n");
        fprintf(fp, "GO_T2_Ft: HOLD\n");
        fprintf(fp, "Brazilian: HOLD\n");
        fprintf(fp, "NOTE: this run does not lock kn/ks and does not open T2.\n");
        fclose(fp);
    }
    printf("[M2_VAR] cause=%s wrote %s\n", cause, OUT_DIR);
}

int main(void)
{
    SeedRow rows[N_SEED];
    int i;

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    printf("[M2_VAR] BUILD_STAMP=seed_var_diag_20260826 kn=%.3e ks=%.3e\n",
           KN_FIX, KS_FIX);
    printf("[M2_VAR] seed22=COMPLETENESS_RERUN; PRIMARY=19/20/21/23; no lock\n");

    for (i = 0; i < N_SEED; ++i)
        run_one_seed(g_seeds[i], &rows[i]);

    write_reports(rows);
    return 0;
}
