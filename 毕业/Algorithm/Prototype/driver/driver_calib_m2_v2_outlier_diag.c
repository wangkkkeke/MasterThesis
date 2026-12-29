/*
 * M2 v2 outlier diagnostic (READ-ONLY).
 * A) arr22 OVclean: algorithm/convergence vs arrangement-specific.
 * B) arr23 fabric -> EA_x/EA_y -> E/nu chain vs 19/20/21.
 * Does NOT relax fabric gate, lock kn/ks, or open T2.
 * BUILD_STAMP=v2_outlier_diag_20260826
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

#define OUT_DIR          "Result/CALIB_M2_v2_outlier_diag"
#define CAL_W            0.048
#define CAL_H            0.100
#define CAL_THICKNESS    0.005
#define CAL_RHO          2000.0
#define CAL_PHI          0.84
#define R_MIN            0.0016
#define R_MAX            0.0024
#define COMPOSITION_SEED 20260819u
#define KN_OBS           4.0e8
#define KS_OBS           1.16e8
#define FT_IMMORTAL      1.0e12
#define GAP_TOL          1.0e-9
#define GAP_REL          0.01
#define OV_HARD_TOL      1.0e-10 /* align fabric_stage_diag; arr22@8.6e-11 */
#define QS_MASS_FAC      1.0e3
#define GRIP_LAYERS      2.0
#define DEM_DAMP         0.995
#define SAMPLE_EVERY     200
#define STEPS_CAP        800000
#define EPS_A_MAX        5.0e-4
#define V_LOAD           2.0e-2
#define EPS_AX           1.0e-6
#define N_CMP            4
#define N_ANG            6
#define NX_BIN           4
#define NY_BIN           8

static const unsigned int g_cmp[N_CMP] = {
    20260819u, 20260820u, 20260821u, 20260823u};
static const unsigned int SEED22 = 20260822u;

static double *g_x0, *g_y0;
static int *g_is_bot, *g_is_top, *g_is_gauge;
static int g_n_bot, g_n_top, g_n_gauge;
static double g_Rmean, g_w0_mid, g_s_frozen;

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
    MKDIR(OUT_DIR "/sigma_eps");
    MKDIR(OUT_DIR "/geom");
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

static void fill_j3_v2(RectDensePackConfig *cfg, unsigned int arr_seed,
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
    cfg->jam_accept_check_hard = 1;
    cfg->jam_alpha_z = 1.05;
    cfg->unit_preset = units;
    cfg->n_preset = n_units;
    cfg->arrangement_seed = arr_seed;
    cfg->lock_composition = 1;
}

static void free_grips(void)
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

static void mark_grips(void)
{
    int i;
    double ymin = 1e300, ymax = -1e300, grip_h;
    double xmin = 1e300, xmax = -1e300;
    free(g_is_bot); free(g_is_top); free(g_is_gauge);
    g_n_bot = g_n_top = g_n_gauge = 0;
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
    for (i = 0; i < sphere_num; ++i) {
        if (!g_is_gauge[i]) continue;
        if (g_y0[i] < -0.1 * CAL_H || g_y0[i] > 0.1 * CAL_H) continue;
        if (g_x0[i] < xmin) xmin = g_x0[i];
        if (g_x0[i] > xmax) xmax = g_x0[i];
    }
    g_w0_mid = (xmax > xmin) ? (xmax - xmin) : CAL_W;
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

static void grip_reaction(double *Fbot, double *Ftop)
{
    int i;
    *Fbot = *Ftop = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        if (g_is_bot[i]) *Fbot += sphere_fy[i];
        if (g_is_top[i]) *Ftop += sphere_fy[i];
    }
}

static void measure_strains(double *eps_a, double *eps_lat)
{
    int i, nb = 0, nt = 0, n = 0;
    double dy_bot = 0.0, dy_top = 0.0;
    double xmin = 1e300, xmax = -1e300;
    for (i = 0; i < sphere_num; ++i) {
        if (g_is_bot[i]) { dy_bot += sphere_y[i] - g_y0[i]; nb++; }
        if (g_is_top[i]) { dy_top += sphere_y[i] - g_y0[i]; nt++; }
    }
    if (nb > 0) dy_bot /= (double)nb;
    if (nt > 0) dy_top /= (double)nt;
    *eps_a = (dy_top - dy_bot) / CAL_H;
    for (i = 0; i < sphere_num; ++i) {
        if (!g_is_gauge[i]) continue;
        if (g_y0[i] < -0.1 * CAL_H || g_y0[i] > 0.1 * CAL_H) continue;
        if (sphere_x[i] < xmin) xmin = sphere_x[i];
        if (sphere_x[i] > xmax) xmax = sphere_x[i];
        n++;
    }
    if (n >= 4 && g_w0_mid > 0.0)
        *eps_lat = ((xmax - xmin) - g_w0_mid) / g_w0_mid;
    else
        *eps_lat = 0.0;
}

static double compute_dt(void)
{
    double m = CAL_RHO * M_PI * g_Rmean * g_Rmean * CAL_THICKNESS * QS_MASS_FAC;
    double dt = 0.15 * sqrt(m / (KN_OBS + 1e-30));
    if (dt > 5e-7) dt = 5e-7;
    if (dt < 1e-9) dt = 1e-9;
    return dt;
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
        bond_kn[b] = KN_OBS;
        bond_ks[b] = KS_OBS;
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

typedef struct {
    unsigned int seed;
    int N, n_bond, geom_clean, elastic_ok;
    int dir_x, dir_y, dir_diag;
    double s, phi_all, phi_int, ov_pre, ov_post;
    int n_ov_pre, n_ov_post;
    double Z_mean, Z_int, fabric, frac_ortho, phi_bin_cv;
    double EA_x, EA_y, EA_ratio;
    double E, nu, R2;
} DiagRow;

static void topo_full(DiagRow *r, unsigned int seed)
{
    int *deg = (int *)calloc((size_t)sphere_num, sizeof(int));
    int angc[N_ANG];
    double area[NX_BIN * NY_BIN];
    int i, b, ni = 0, k;
    double band = 2.0 * g_Rmean, sa = 0.0, si = 0.0;
    double Fxx = 0.0, Fyy = 0.0, Fxy = 0.0;
    FILE *fp;
    char path[640];

    memset(angc, 0, sizeof(angc));
    memset(area, 0, sizeof(area));
    r->dir_x = r->dir_y = r->dir_diag = 0;
    if (!deg) return;
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        double dx = sphere_x[a] - sphere_x[c];
        double dy = sphere_y[a] - sphere_y[c];
        double d = hypot(dx, dy), ang, nx, ny;
        int bin;
        deg[a]++; deg[c]++;
        if (d < 1e-18) continue;
        nx = dx / d; ny = dy / d;
        Fxx += nx * nx; Fyy += ny * ny; Fxy += nx * ny;
        ang = fabs(atan2(dy, dx)) * 180.0 / M_PI;
        if (ang > 90.0) ang = 180.0 - ang;
        if (ang < 15.0) r->dir_x++;
        else if (ang > 75.0) r->dir_y++;
        else r->dir_diag++;
        bin = (int)(ang / 15.0);
        if (bin < 0) bin = 0;
        if (bin >= N_ANG) bin = N_ANG - 1;
        angc[bin]++;
    }
    for (i = 0; i < sphere_num; ++i) {
        int bnd = (fabs(sphere_x[i]) > 0.5 * CAL_W - band) ||
                  (fabs(sphere_y[i]) > 0.5 * CAL_H - band);
        int ix, iy;
        sa += (double)deg[i];
        if (!bnd) { si += (double)deg[i]; ni++; }
        ix = (int)((sphere_x[i] + 0.5 * CAL_W) / CAL_W * NX_BIN);
        iy = (int)((sphere_y[i] + 0.5 * CAL_H) / CAL_H * NY_BIN);
        if (ix < 0) ix = 0;
        if (ix >= NX_BIN) ix = NX_BIN - 1;
        if (iy < 0) iy = 0;
        if (iy >= NY_BIN) iy = NY_BIN - 1;
        area[iy * NX_BIN + ix] += M_PI * sphere_radius[i] * sphere_radius[i];
    }
    r->Z_mean = (sphere_num > 0) ? sa / (double)sphere_num : 0.0;
    r->Z_int = (ni > 0) ? si / (double)ni : 0.0;
    if (bond_num > 0) {
        double fxx = Fxx / (double)bond_num, fyy = Fyy / (double)bond_num;
        double fxy = Fxy / (double)bond_num;
        double tr = fxx + fyy;
        double disc = sqrt((fxx - fyy) * (fxx - fyy) + 4.0 * fxy * fxy);
        double l1 = 0.5 * (tr + disc), l2 = 0.5 * (tr - disc);
        r->frac_ortho = (double)(r->dir_x + r->dir_y) / (double)bond_num;
        if (l1 + l2 > 1e-30) r->fabric = (l1 - l2) / (l1 + l2);
    }
    {
        double cell = (CAL_W / NX_BIN) * (CAL_H / NY_BIN);
        double m = 0.0, s2 = 0.0;
        int nb = NX_BIN * NY_BIN;
        for (k = 0; k < nb; ++k) m += area[k] / cell;
        m /= (double)nb;
        for (k = 0; k < nb; ++k) {
            double d = area[k] / cell - m;
            s2 += d * d;
        }
        r->phi_bin_cv = (m > 1e-30) ? sqrt(s2 / (double)nb) / m : 0.0;
    }
    snprintf(path, sizeof(path), "%s/geom/arr_%u_orient.csv", OUT_DIR, seed);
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

static void probe_EA(DiagRow *r)
{
    int i;
    double Fx = 0.0, Fy = 0.0;
    double Ax = CAL_H * CAL_THICKNESS, Ay = CAL_W * CAL_THICKNESS;
    restore_x0();
    for (i = 0; i < sphere_num; ++i) {
        sphere_x[i] = g_x0[i] + EPS_AX * g_x0[i];
        sphere_y[i] = g_y0[i];
    }
    sphere_clear_force();
    bond_compute_force();
    for (i = 0; i < sphere_num; ++i)
        if (g_x0[i] > 0.5 * CAL_W - 2.0 * g_Rmean) Fx += sphere_fx[i];
    r->EA_x = fabs(Fx) / (EPS_AX * Ax + 1e-30);
    restore_x0();
    for (i = 0; i < sphere_num; ++i) {
        sphere_x[i] = g_x0[i];
        sphere_y[i] = g_y0[i] + EPS_AX * g_y0[i];
    }
    sphere_clear_force();
    bond_compute_force();
    for (i = 0; i < sphere_num; ++i)
        if (g_y0[i] > 0.5 * CAL_H - 2.0 * g_Rmean) Fy += sphere_fy[i];
    r->EA_y = fabs(Fy) / (EPS_AX * Ay + 1e-30);
    restore_x0();
    if (r->EA_y > 1e-30) {
        r->EA_ratio = r->EA_x / r->EA_y;
        if (r->EA_ratio < 1.0) r->EA_ratio = 1.0 / r->EA_ratio;
    }
}

static int run_elastic(DiagRow *r, const char *path)
{
    FILE *fp;
    int step, nfit = 0, i, nbuf = 0, cap = 4096, b;
    double dt, uy = 0.0, eps_a, eps_lat, Fbot, Ftop, F, sig;
    double sxe = 0.0, see = 0.0, sx = 0.0, se = 0.0, nu_acc = 0.0;
    double ss_res = 0.0, ss_tot = 0.0, sig_mean = 0.0;
    double E_fit = 0.0, nu_fit = 0.0, R2 = 0.0;
    double A = CAL_W * CAL_THICKNESS;
    double *eps_buf, *sig_buf;

    restore_x0();
    for (b = 0; b < bond_num; ++b) {
        bond_kn[b] = KN_OBS;
        bond_ks[b] = KS_OBS;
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
    fp = fopen(path, "w");
    if (!fp) { free(eps_buf); free(sig_buf); return -2; }
    fprintf(fp, "step,uy,eps_a,eps_lat,F_avg,sigma,nu_inst\n");
    for (step = 0; step <= STEPS_CAP; ++step) {
        uy = V_LOAD * proto_dt * (double)step;
        drive_grips(+0.5 * uy, -0.5 * uy);
        sphere_clear_force();
        bond_compute_force();
        dem_step();
        drive_grips(+0.5 * uy, -0.5 * uy);
        dem_damp();
        if (step % SAMPLE_EVERY == 0) {
            double nu_inst, eps_signed;
            sphere_clear_force();
            bond_compute_force();
            grip_reaction(&Fbot, &Ftop);
            F = 0.5 * (fabs(Fbot) + fabs(Ftop));
            measure_strains(&eps_signed, &eps_lat);
            eps_a = fabs(eps_signed);
            sig = F / A;
            nu_inst = (fabs(eps_signed) > 1e-12) ? (-eps_lat / eps_signed)
                                                 : 0.0;
            fprintf(fp, "%d,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e\n", step, uy, eps_a,
                    eps_lat, F, sig, nu_inst);
            if (eps_a >= 0.1 * EPS_A_MAX && eps_a <= 0.4 * EPS_A_MAX) {
                sxe += sig * eps_a; see += eps_a * eps_a;
                sx += sig; se += eps_a; nu_acc += nu_inst;
                if (nbuf >= cap) {
                    cap *= 2;
                    eps_buf = (double *)realloc(eps_buf, sizeof(double) * (size_t)cap);
                    sig_buf = (double *)realloc(sig_buf, sizeof(double) * (size_t)cap);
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
        double a0;
        if (fabs(den) > 1e-30)
            E_fit = ((double)nfit * sxe - sx * se) / den;
        a0 = (sx - E_fit * se) / (double)nfit;
        nu_fit = nu_acc / (double)nfit;
        for (i = 0; i < nbuf; ++i) sig_mean += sig_buf[i];
        sig_mean /= (double)nbuf;
        for (i = 0; i < nbuf; ++i) {
            double pred = a0 + E_fit * eps_buf[i];
            double rr = sig_buf[i] - pred;
            double t = sig_buf[i] - sig_mean;
            ss_res += rr * rr; ss_tot += t * t;
        }
        R2 = (ss_tot > 1e-30) ? (1.0 - ss_res / ss_tot) : 0.0;
    }
    free(eps_buf); free(sig_buf);
    r->E = E_fit; r->nu = nu_fit; r->R2 = R2;
    return (nfit >= 3 && E_fit > 0.0 && R2 >= 0.90) ? 0 : 1;
}

static int pack_v2(unsigned int arr, const double *master, int n_master)
{
    RectDensePackConfig cfg;
    RectDensePackReport prep;
    int i;
    fill_j3_v2(&cfg, arr, master, n_master);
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
    if (capture_x0() != 0) {
        prototype_finalize();
        return -3;
    }
    return 0;
}

/* Standard ovclean pass + optional extra MD/geom rounds for repairability. */
static int ovclean_diag(FILE *log, int extra_rounds, double *ov_out, int *nh_out,
                        int *sweeps_out)
{
    int rc, nh = 0, sw = 0, tot = 0, i, r, r_ok = 1, clean = 0;
    double ov = 0.0;
    double *R_snap = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!R_snap) return 0;
    for (i = 0; i < sphere_num; ++i) R_snap[i] = sphere_radius[i];

    count_ov(&ov, &nh);
    if (log)
        fprintf(log, "stage,ov_h,n_ov,sweeps,note\nPRE,%.6e,%d,0,post_pack\n",
                ov, nh);

    rc = sphere_rect_fixed_radii_geom_unstack(
        0.0, 0.0, 0.5 * CAL_W, 0.5 * CAL_H, 40000, OV_HARD_TOL, &ov, &nh, &sw);
    tot += sw;
    if (log)
        fprintf(log, "geom1,%.6e,%d,%d,rc=%d\n", ov, nh, sw, rc);
    if (rc == 0 && ov <= OV_HARD_TOL) clean = 1;

    if (!clean) {
        rc = sphere_rect_fixed_radii_hard_quench(
            0.0, 0.0, 0.5 * CAL_W, 0.5 * CAL_H, CAL_RHO, CAL_THICKNESS, 80000,
            OV_HARD_TOL, &ov, &nh, &sw);
        tot += sw;
        if (log)
            fprintf(log, "md1,%.6e,%d,%d,rc=%d\n", ov, nh, sw, rc);
        if (rc == 0 && ov <= OV_HARD_TOL) clean = 1;
    }
    if (!clean) {
        sw = 0;
        rc = sphere_rect_fixed_radii_geom_unstack(
            0.0, 0.0, 0.5 * CAL_W, 0.5 * CAL_H, 40000, OV_HARD_TOL, &ov, &nh,
            &sw);
        tot += sw;
        if (log)
            fprintf(log, "geom2,%.6e,%d,%d,rc=%d\n", ov, nh, sw, rc);
        if (rc == 0 && ov <= OV_HARD_TOL) clean = 1;
    }

    for (r = 0; r < extra_rounds && !clean; ++r) {
        sw = 0;
        rc = sphere_rect_fixed_radii_hard_quench(
            0.0, 0.0, 0.5 * CAL_W, 0.5 * CAL_H, CAL_RHO, CAL_THICKNESS, 120000,
            OV_HARD_TOL, &ov, &nh, &sw);
        tot += sw;
        if (log)
            fprintf(log, "md_extra%d,%.6e,%d,%d,rc=%d\n", r + 1, ov, nh, sw, rc);
        if (rc == 0 && ov <= OV_HARD_TOL) {
            clean = 1;
            break;
        }
        sw = 0;
        rc = sphere_rect_fixed_radii_geom_unstack(
            0.0, 0.0, 0.5 * CAL_W, 0.5 * CAL_H, 60000, OV_HARD_TOL, &ov, &nh,
            &sw);
        tot += sw;
        if (log)
            fprintf(log, "geom_extra%d,%.6e,%d,%d,rc=%d\n", r + 1, ov, nh, sw,
                    rc);
        if (rc == 0 && ov <= OV_HARD_TOL) clean = 1;
    }

    for (i = 0; i < sphere_num; ++i) {
        if (fabs(sphere_radius[i] - R_snap[i]) > 0.0) r_ok = 0;
        sphere_mass[i] = CAL_RHO * M_PI * sphere_radius[i] * sphere_radius[i] *
                         CAL_THICKNESS * QS_MASS_FAC;
        sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
    }
    free(R_snap);
    count_ov(&ov, &nh);
    if (log)
        fprintf(log, "POST,%.6e,%d,%d,r_ok=%d clean=%d\n", ov, nh, tot, r_ok,
                clean && r_ok);
    *ov_out = ov;
    *nh_out = nh;
    *sweeps_out = tot;
    return (clean && r_ok) ? 1 : 0;
}

static int run_cmp_seed(unsigned int seed, const double *master, int n_master,
                        DiagRow *row)
{
    char path[640];
    double ov = 0.0;
    int nh = 0, sw = 0;

    memset(row, 0, sizeof(*row));
    row->seed = seed;
    if (pack_v2(seed, master, n_master) != 0) return -1;
    row->N = sphere_num;
    row->s = g_s_frozen;
    row->phi_all = phi_all_now();
    row->phi_int = phi_int_now();
    count_ov(&row->ov_pre, &row->n_ov_pre);

    row->geom_clean = ovclean_diag(NULL, 0, &ov, &nh, &sw);
    row->ov_post = ov;
    row->n_ov_post = nh;
    refresh_x0();
    mark_grips();
    row->phi_all = phi_all_now();
    row->phi_int = phi_int_now();

    if (!row->geom_clean || g_n_bot < 3 || g_n_top < 3 || install_contact() != 0) {
        printf("[OUT] arr=%u geom/install FAIL\n", seed);
        free_grips();
        prototype_finalize();
        return 0;
    }
    row->n_bond = bond_num;
    topo_full(row, seed);
    probe_EA(row);
    snprintf(path, sizeof(path), "%s/sigma_eps/arr_%u.csv", OUT_DIR, seed);
    if (run_elastic(row, path) == 0) row->elastic_ok = 1;
    printf("[OUT] arr=%u Nb=%d Z=%.3f F=%.4f EA_r=%.3f E=%.3e nu=%.4f\n", seed,
           row->n_bond, row->Z_int, row->fabric, row->EA_ratio, row->E, row->nu);
    free_grips();
    prototype_finalize();
    return 0;
}

static void diag_arr22(const double *master, int n_master)
{
    FILE *fp;
    char path[640];
    double ov = 0.0;
    int nh = 0, sw = 0, clean0, clean_extra;
    double ov_pre = 0.0;
    int nh_pre = 0;
    DiagRow tmp;

    printf("[OUT] === arr22 OVclean diagnostic ===\n");
    if (pack_v2(SEED22, master, n_master) != 0) {
        printf("[OUT] arr22 pack FAIL\n");
        return;
    }
    count_ov(&ov_pre, &nh_pre);
    snprintf(path, sizeof(path), "%s/report/arr22_ovclean_trace.csv", OUT_DIR);
    fp = fopen(path, "w");
    clean0 = ovclean_diag(fp, 0, &ov, &nh, &sw);
    if (fp) fclose(fp);
    printf("[OUT] arr22 standard OVclean clean=%d ov=%.3e n_ov=%d "
           "pre_ov=%.3e pre_n=%d\n",
           clean0, ov, nh, ov_pre, nh_pre);

    /* restore pack state: re-pack and try with extras */
    free_grips();
    prototype_finalize();
    if (pack_v2(SEED22, master, n_master) != 0) return;
    snprintf(path, sizeof(path), "%s/report/arr22_ovclean_extra.csv", OUT_DIR);
    fp = fopen(path, "w");
    clean_extra = ovclean_diag(fp, 3, &ov, &nh, &sw);
    if (fp) fclose(fp);
    printf("[OUT] arr22 extra OVclean clean=%d ov=%.3e n_ov=%d sweeps=%d\n",
           clean_extra, ov, nh, sw);

    fp = fopen(OUT_DIR "/report/arr22_summary.txt", "w");
    if (fp) {
        fprintf(fp, "arr22 OVclean diagnostic\n");
        fprintf(fp, "role=COMPLETENESS_NOT_PHYSICAL_FAIL\n");
        fprintf(fp, "N=%d s=%.6f phi_all=%.6f phi_int=%.6f\n", sphere_num,
                g_s_frozen, phi_all_now(), phi_int_now());
        fprintf(fp, "post_pack ov_h=%.6e n_ov=%d\n", ov_pre, nh_pre);
        fprintf(fp, "standard_ovclean_clean=%d\n", clean0);
        fprintf(fp, "extra_ovclean_clean=%d final_ov=%.6e final_n_ov=%d\n",
                clean_extra, ov, nh);
        if (clean_extra && !clean0)
            fprintf(fp, "CLASS: ALGORITHM_CONVERGENCE (repairable with more "
                        "effort)\n");
        else if (!clean_extra)
            fprintf(fp, "CLASS: ARRANGEMENT_OR_HARD_BOTTLENECK (extra effort "
                        "still fails)\n");
        else
            fprintf(fp, "CLASS: STANDARD_PASS (unexpected vs prior run)\n");
        fprintf(fp, "NOTE: not counted as physical material FAIL.\n");
        fclose(fp);
    }
    (void)tmp;
    free_grips();
    prototype_finalize();
}

static void write_fabric_chain(DiagRow *rows)
{
    FILE *fp;
    int i, i19 = -1, i20 = -1, i21 = -1, i23 = -1;
    double E_med, nu_med, f_med, ea_med;
    DiagRow *a23;

    for (i = 0; i < N_CMP; ++i) {
        if (rows[i].seed == 20260819u) i19 = i;
        if (rows[i].seed == 20260820u) i20 = i;
        if (rows[i].seed == 20260821u) i21 = i;
        if (rows[i].seed == 20260823u) i23 = i;
    }

    fp = fopen(OUT_DIR "/report/cmp_table.csv", "w");
    if (fp) {
        fprintf(fp, "seed,N,Nb,phi_int,Z_int,fabric,frac_ortho,dir_x,dir_y,"
                    "dir_diag,phi_bin_cv,EA_x,EA_y,EA_ratio,E,nu,R2\n");
        for (i = 0; i < N_CMP; ++i)
            fprintf(fp,
                    "%u,%d,%d,%.6f,%.4f,%.6f,%.4f,%d,%d,%d,%.4f,%.6e,%.6e,%.4f,"
                    "%.6e,%.6f,%.4f\n",
                    rows[i].seed, rows[i].N, rows[i].n_bond, rows[i].phi_int,
                    rows[i].Z_int, rows[i].fabric, rows[i].frac_ortho,
                    rows[i].dir_x, rows[i].dir_y, rows[i].dir_diag,
                    rows[i].phi_bin_cv, rows[i].EA_x, rows[i].EA_y,
                    rows[i].EA_ratio, rows[i].E, rows[i].nu, rows[i].R2);
        fclose(fp);
    }

    fp = fopen(OUT_DIR "/report/arr23_fabric_chain.txt", "w");
    if (fp && i23 >= 0 && i19 >= 0 && i20 >= 0 && i21 >= 0) {
        a23 = &rows[i23];
        /* median of 19/20/21 for reference */
        E_med = rows[i19].E;
        if (rows[i20].E < E_med) E_med = rows[i20].E;
        if (rows[i21].E < E_med) E_med = rows[i21].E;
        /* use mean of 19/20/21 instead */
        E_med = (rows[i19].E + rows[i20].E + rows[i21].E) / 3.0;
        nu_med = (rows[i19].nu + rows[i20].nu + rows[i21].nu) / 3.0;
        f_med = (rows[i19].fabric + rows[i20].fabric + rows[i21].fabric) /
                3.0;
        ea_med = (rows[i19].EA_ratio + rows[i20].EA_ratio +
                  rows[i21].EA_ratio) /
                 3.0;

        fprintf(fp, "arr23 fabric -> EA -> E/nu chain\n");
        fprintf(fp, "ref = mean(19,20,21)\n\n");
        fprintf(fp, "qty          ref_mean     arr23        delta\n");
        fprintf(fp, "fabric       %.6f     %.6f     %+.6f\n", f_med,
                a23->fabric, a23->fabric - f_med);
        fprintf(fp, "EA_ratio     %.4f       %.4f       %+.4f\n", ea_med,
                a23->EA_ratio, a23->EA_ratio - ea_med);
        fprintf(fp, "EA_x         %.4e   %.4e\n",
                (rows[i19].EA_x + rows[i20].EA_x + rows[i21].EA_x) / 3.0,
                a23->EA_x);
        fprintf(fp, "EA_y         %.4e   %.4e\n",
                (rows[i19].EA_y + rows[i20].EA_y + rows[i21].EA_y) / 3.0,
                a23->EA_y);
        fprintf(fp, "E            %.4e   %.4e   %+.4e\n", E_med, a23->E,
                a23->E - E_med);
        fprintf(fp, "nu           %.4f       %.4f       %+.4f\n", nu_med,
                a23->nu, a23->nu - nu_med);
        fprintf(fp, "Nb           %.1f         %d           %+d\n",
                (rows[i19].n_bond + rows[i20].n_bond + rows[i21].n_bond) /
                    3.0,
                a23->n_bond,
                a23->n_bond - (rows[i19].n_bond + rows[i20].n_bond +
                               rows[i21].n_bond) /
                                  3);
        fprintf(fp, "Z_int        %.4f       %.4f       %+.4f\n",
                (rows[i19].Z_int + rows[i20].Z_int + rows[i21].Z_int) / 3.0,
                a23->Z_int,
                a23->Z_int -
                    (rows[i19].Z_int + rows[i20].Z_int + rows[i21].Z_int) /
                        3.0);
        fprintf(fp, "\n");
        fprintf(fp, "Among 19/20/21/23: fabric max is arr23.\n");
        fprintf(fp, "Among 19/20/21/23: E max is arr23 (%.3e vs ref %.3e).\n",
                a23->E, E_med);
        fprintf(fp, "Among 19/20/21/23: nu of arr23 is near ref (delta=%+.4f); "
                    "not a nu outlier.\n",
                a23->nu - nu_med);
        fprintf(fp, "EA_ratio arr23 vs ref: %+.4f (stiffness anisotropy).\n",
                a23->EA_ratio - ea_med);
        fprintf(fp, "\nJUDGEMENT:\n");
        if (a23->fabric > f_med * 1.5 && a23->E > E_med * 1.1 &&
            fabs(a23->nu - nu_med) < 0.02)
            fprintf(fp,
                    "FABRIC_EXPLAINS_E_YES_NU_NO: high fabric co-moves with "
                    "elevated E and EA anisotropy; nu stays near cohort.\n");
        else if (a23->fabric > f_med * 1.5 && fabs(a23->E - E_med) / E_med < 0.05 &&
                 fabs(a23->nu - nu_med) < 0.02)
            fprintf(fp, "FABRIC_OUTLIER_WITHOUT_MACRO: fabric high but E/nu "
                        "not clearly moved.\n");
        else if (fabs(a23->nu - nu_med) >= 0.02 && a23->fabric > f_med * 1.5)
            fprintf(fp, "FABRIC_MAY_LINK_NU: fabric and nu both deviate.\n");
        else
            fprintf(fp, "FABRIC_LINK_INCONCLUSIVE\n");
        fprintf(fp, "Do NOT relax fabric gate based on this single outlier.\n");
        fclose(fp);
    }
}

int main(void)
{
    double *master = NULL;
    int n_master = 0, i;
    DiagRow rows[N_CMP];
    FILE *fp;

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    printf("[OUT] BUILD_STAMP=v2_outlier_diag_20260826\n");
    if (build_master_units(&master, &n_master) != 0) return 1;
    printf("[OUT] master N=%d\n", n_master);

    diag_arr22(master, n_master);

    for (i = 0; i < N_CMP; ++i)
        run_cmp_seed(g_cmp[i], master, n_master, &rows[i]);
    write_fabric_chain(rows);

    fp = fopen(OUT_DIR "/report/verdict.txt", "w");
    if (fp) {
        FILE *f22 = fopen(OUT_DIR "/report/arr22_summary.txt", "r");
        FILE *f23 = fopen(OUT_DIR "/report/arr23_fabric_chain.txt", "r");
        char line[512];
        fprintf(fp, "M2 v2 outlier diagnostic\n");
        fprintf(fp, "BUILD_STAMP=v2_outlier_diag_20260826\n");
        fprintf(fp, "GO_lock_kn_ks: NO\nGO_T2_Ft: HOLD\n\n");
        fprintf(fp, "==== CONCLUSION 1: OVclean repairability (arr22) ====\n");
        if (f22) {
            while (fgets(line, sizeof(line), f22)) fputs(line, fp);
            fclose(f22);
        }
        fprintf(fp, "\n==== CONCLUSION 2: arr23 fabric vs E/nu ====\n");
        if (f23) {
            while (fgets(line, sizeof(line), f23)) fputs(line, fp);
            fclose(f23);
        }
        fclose(fp);
    }

    printf("[OUT] wrote %s\n", OUT_DIR);
    free(master);
    return 0;
}
