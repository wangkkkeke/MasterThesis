/*
 * M2 Packing Reproducibility v2 — fixed composition, arrangement seeds only.
 * N and {Ri} frozen from COMPOSITION_SEED; arrangement_seed varies.
 * Void-fill that would change composition is off (lock_composition).
 * Jam / OVclean algorithms unchanged. kn/ks NOT locked; E/nu observation only.
 * BUILD_STAMP=pack_repro_v2_20260826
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

#define OUT_DIR         "Result/CALIB_M2_pack_repro_v2"
#define CAL_W           0.048
#define CAL_H           0.100
#define CAL_THICKNESS   0.005
#define CAL_RHO         2000.0
#define CAL_PHI         0.84
#define R_MIN           0.0016
#define R_MAX           0.0024
#define COMPOSITION_SEED 20260819u
#define KN_OBS          4.0e8
#define KS_OBS          1.16e8
#define FT_IMMORTAL     1.0e12
#define GAP_TOL         1.0e-9
#define GAP_REL         0.01
#define OV_HARD_TOL     1.0e-11
#define QS_MASS_FAC     1.0e3
#define GRIP_LAYERS     2.0
#define DEM_DAMP        0.995
#define SAMPLE_EVERY    200
#define STEPS_CAP       800000
#define EPS_A_MAX       5.0e-4
#define V_LOAD          2.0e-2
#define N_ARR           5
/* Soft geometry convergence vs v1 dNb~56 */
#define NB_SPAN_MAX     20
#define Z_SPAN_MAX      0.15
#define FAB_SPAN_MAX    0.015

static const unsigned int g_arr_seeds[N_ARR] = {
    20260819u, 20260820u, 20260821u, 20260822u, 20260823u};

static double *g_x0, *g_y0;
static int *g_is_bot, *g_is_top, *g_is_gauge;
static int g_n_bot, g_n_top, g_n_gauge;
static double g_Rmean, g_w0_mid, g_s_frozen;

/* Same xorshift as sphere_pack_rect_dense.c */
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

static int units_equal(const double *a, const double *b, int n)
{
    int i;
    for (i = 0; i < n; ++i)
        if (fabs(a[i] - b[i]) > 1.0e-12) return 0;
    return 1;
}

static void ensure_dirs(void)
{
    MKDIR("Result");
    MKDIR(OUT_DIR);
    MKDIR(OUT_DIR "/report");
    MKDIR(OUT_DIR "/sigma_eps");
    MKDIR(OUT_DIR "/geom");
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
                         CAL_THICKNESS * QS_MASS_FAC;
        sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
    }
    free(R_snap);
    return (r_ok && ov_h <= OV_HARD_TOL) ? 1 : 0;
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

static void topo_metrics(double *Z_mean, double *Z_int, double *fabric)
{
    int *deg = (int *)calloc((size_t)sphere_num, sizeof(int));
    int i, b, ni = 0;
    double band = 2.0 * g_Rmean, sa = 0.0, si = 0.0;
    double Fxx = 0.0, Fyy = 0.0, Fxy = 0.0;
    *Z_mean = *Z_int = *fabric = 0.0;
    if (!deg) return;
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        double dx = sphere_x[a] - sphere_x[c];
        double dy = sphere_y[a] - sphere_y[c];
        double d = hypot(dx, dy), nx, ny;
        deg[a]++; deg[c]++;
        if (d < 1e-18) continue;
        nx = dx / d; ny = dy / d;
        Fxx += nx * nx; Fyy += ny * ny; Fxy += nx * ny;
    }
    for (i = 0; i < sphere_num; ++i) {
        int bnd = (fabs(sphere_x[i]) > 0.5 * CAL_W - band) ||
                  (fabs(sphere_y[i]) > 0.5 * CAL_H - band);
        sa += (double)deg[i];
        if (!bnd) { si += (double)deg[i]; ni++; }
    }
    *Z_mean = (sphere_num > 0) ? sa / (double)sphere_num : 0.0;
    *Z_int = (ni > 0) ? si / (double)ni : 0.0;
    if (bond_num > 0) {
        double fxx = Fxx / (double)bond_num, fyy = Fyy / (double)bond_num;
        double fxy = Fxy / (double)bond_num;
        double tr = fxx + fyy;
        double disc = sqrt((fxx - fyy) * (fxx - fyy) + 4.0 * fxy * fxy);
        double l1 = 0.5 * (tr + disc), l2 = 0.5 * (tr - disc);
        if (l1 + l2 > 1e-30) *fabric = (l1 - l2) / (l1 + l2);
    }
    free(deg);
}

static int run_elastic(double *E, double *nu, double *R2, const char *path)
{
    FILE *fp;
    int step, nfit = 0, i, nbuf = 0, cap = 4096, b;
    double dt, uy = 0.0, eps_a, eps_lat, Fbot, Ftop, F, sig;
    double sxe = 0.0, see = 0.0, sx = 0.0, se = 0.0, nu_acc = 0.0;
    double ss_res = 0.0, ss_tot = 0.0, sig_mean = 0.0;
    double E_fit = 0.0, nu_fit = 0.0, r2 = 0.0;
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
            double r = sig_buf[i] - pred;
            double t = sig_buf[i] - sig_mean;
            ss_res += r * r; ss_tot += t * t;
        }
        r2 = (ss_tot > 1e-30) ? (1.0 - ss_res / ss_tot) : 0.0;
    }
    free(eps_buf); free(sig_buf);
    *E = E_fit; *nu = nu_fit; *R2 = r2;
    return (nfit >= 3 && E_fit > 0.0 && r2 >= 0.90) ? 0 : 1;
}

typedef struct {
    unsigned int arr_seed;
    int ok, N, n_bond, geom_clean, elastic_ok, ri_match;
    double s, phi_all, phi_int, Z_mean, Z_int, fabric;
    double E, nu, R2;
} Row;

static int extract_units_from_spheres(double *u, int n, double s)
{
    int i;
    if (s <= 0.0) return -1;
    for (i = 0; i < n; ++i) u[i] = sphere_radius[i] / s;
    qsort(u, (size_t)n, sizeof(double), cmp_desc_d);
    return 0;
}

static int run_one(unsigned int arr_seed, const double *master, int n_master,
                   Row *row)
{
    RectDensePackConfig cfg;
    RectDensePackReport prep;
    char path[640];
    double *u_got;
    int i;

    memset(row, 0, sizeof(*row));
    row->arr_seed = arr_seed;
    fill_j3_v2(&cfg, arr_seed, master, n_master);

    if (prototype_initialize(8, 8, 6000, 120000) != 0) return -1;
    if (sphere_generate_rect_random_dense(&cfg, &prep) != 0) {
        printf("[V2] seed=%u pack FAIL\n", arr_seed);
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

    u_got = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!u_got) { free_grips(); prototype_finalize(); return -3; }
    extract_units_from_spheres(u_got, sphere_num,
                               g_s_frozen > 0.0 ? g_s_frozen : 1.0);
    row->N = sphere_num;
    row->ri_match =
        (sphere_num == n_master) && units_equal(u_got, master, n_master);
    free(u_got);

    row->geom_clean = geom_exit_clean();
    refresh_x0();
    mark_grips();
    row->s = g_s_frozen;
    row->phi_all = phi_all_now();
    row->phi_int = phi_int_now();

    if (!row->geom_clean || g_n_bot < 3 || g_n_top < 3 ||
        install_contact() != 0) {
        printf("[V2] seed=%u geom/install FAIL clean=%d\n", arr_seed,
               row->geom_clean);
        free_grips();
        prototype_finalize();
        return 0;
    }
    row->n_bond = bond_num;
    topo_metrics(&row->Z_mean, &row->Z_int, &row->fabric);

    snprintf(path, sizeof(path), "%s/sigma_eps/arr_%u.csv", OUT_DIR, arr_seed);
    if (run_elastic(&row->E, &row->nu, &row->R2, path) == 0)
        row->elastic_ok = 1;

    row->ok = (row->N == n_master && row->ri_match && row->geom_clean &&
               row->n_bond > 0);
    printf("[V2] arr=%u N=%d Nb=%d phi_int=%.4f Z=%.3f F=%.4f E=%.3e nu=%.4f "
           "Ri_match=%d ok=%d\n",
           arr_seed, row->N, row->n_bond, row->phi_int, row->Z_int, row->fabric,
           row->E, row->nu, row->ri_match, row->ok);
    free_grips();
    prototype_finalize();
    return 0;
}

int main(void)
{
    double *master = NULL;
    int n_master = 0, i, n_ok = 0;
    Row rows[N_ARR];
    FILE *fp;
    int N0_same = 1, ri_same = 1;
    double nb_min = 1e300, nb_max = -1e300;
    double z_min = 1e300, z_max = -1e300;
    double f_min = 1e300, f_max = -1e300;
    double phi_min = 1e300, phi_max = -1e300;
    int geom_pass;

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    printf("[V2] BUILD_STAMP=pack_repro_v2_20260826\n");
    printf("[V2] composition_seed=%u; arrangement seeds=19..23; no kn lock\n",
           COMPOSITION_SEED);

    if (build_master_units(&master, &n_master) != 0) {
        printf("[V2] master units FAIL\n");
        return 1;
    }
    fp = fopen(OUT_DIR "/geom/master_units.csv", "w");
    if (fp) {
        fprintf(fp, "i,unit\n");
        for (i = 0; i < n_master; ++i)
            fprintf(fp, "%d,%.16e\n", i, master[i]);
        fclose(fp);
    }
    printf("[V2] master N=%d\n", n_master);

    for (i = 0; i < N_ARR; ++i)
        run_one(g_arr_seeds[i], master, n_master, &rows[i]);

    fp = fopen(OUT_DIR "/report/seed_table.csv", "w");
    if (fp) {
        fprintf(fp, "arr_seed,ok,N,n_bond,ri_match,s,phi_all,phi_int,Z_mean,"
                    "Z_int,fabric,geom_clean,elastic_ok,E,nu,R2\n");
        for (i = 0; i < N_ARR; ++i)
            fprintf(fp,
                    "%u,%d,%d,%d,%d,%.10f,%.10f,%.10f,%.6f,%.6f,%.6f,%d,%d,"
                    "%.6e,%.6e,%.6f\n",
                    rows[i].arr_seed, rows[i].ok, rows[i].N, rows[i].n_bond,
                    rows[i].ri_match, rows[i].s, rows[i].phi_all,
                    rows[i].phi_int, rows[i].Z_mean, rows[i].Z_int,
                    rows[i].fabric, rows[i].geom_clean, rows[i].elastic_ok,
                    rows[i].E, rows[i].nu, rows[i].R2);
        fclose(fp);
    }

    for (i = 0; i < N_ARR; ++i) {
        if (!rows[i].ok) continue;
        n_ok++;
        if (rows[i].N != n_master) N0_same = 0;
        if (!rows[i].ri_match) ri_same = 0;
        if ((double)rows[i].n_bond < nb_min) nb_min = (double)rows[i].n_bond;
        if ((double)rows[i].n_bond > nb_max) nb_max = (double)rows[i].n_bond;
        if (rows[i].Z_int < z_min) z_min = rows[i].Z_int;
        if (rows[i].Z_int > z_max) z_max = rows[i].Z_int;
        if (rows[i].fabric < f_min) f_min = rows[i].fabric;
        if (rows[i].fabric > f_max) f_max = rows[i].fabric;
        if (rows[i].phi_int < phi_min) phi_min = rows[i].phi_int;
        if (rows[i].phi_int > phi_max) phi_max = rows[i].phi_int;
    }

    geom_pass = (n_ok == N_ARR) && N0_same && ri_same &&
                (nb_max - nb_min <= NB_SPAN_MAX) &&
                (z_max - z_min <= Z_SPAN_MAX) &&
                (f_max - f_min <= FAB_SPAN_MAX);

    fp = fopen(OUT_DIR "/report/verdict.txt", "w");
    if (fp) {
        fprintf(fp, "M2 Packing Reproducibility v2\n");
        fprintf(fp, "BUILD_STAMP=pack_repro_v2_20260826\n");
        fprintf(fp, "composition_seed=%u N_master=%d\n", COMPOSITION_SEED,
                n_master);
        fprintf(fp, "n_ok=%d / %d\n", n_ok, N_ARR);
        fprintf(fp, "N_identical=%s\n", N0_same ? "YES" : "NO");
        fprintf(fp, "Ri_multiset_identical=%s\n", ri_same ? "YES" : "NO");
        fprintf(fp, "Nb_span=%.0f (max-min)  gate<=%d\n",
                (n_ok > 0) ? (nb_max - nb_min) : -1.0, NB_SPAN_MAX);
        fprintf(fp, "Z_span=%.4f  gate<=%.2f\n",
                (n_ok > 0) ? (z_max - z_min) : -1.0, Z_SPAN_MAX);
        fprintf(fp, "fabric_span=%.4f  gate<=%.3f\n",
                (n_ok > 0) ? (f_max - f_min) : -1.0, FAB_SPAN_MAX);
        fprintf(fp, "phi_int_span=%.5f\n",
                (n_ok > 0) ? (phi_max - phi_min) : -1.0);
        fprintf(fp, "GEOM_REPRO_V2: %s\n", geom_pass ? "PASS" : "FAIL");
        fprintf(fp, "NOTE: E/nu below are OBSERVATION only; kn/ks NOT locked.\n");
        for (i = 0; i < N_ARR; ++i)
            if (rows[i].elastic_ok)
                fprintf(fp, "obs arr=%u E=%.4e nu=%.4f\n", rows[i].arr_seed,
                        rows[i].E, rows[i].nu);
        fprintf(fp, "GO_lock_kn_ks: NO\n");
        fprintf(fp, "GO_T2_Ft: HOLD\n");
        fclose(fp);
    }

    printf("[V2] GEOM_REPRO_V2=%s Nb_span=%.0f Z_span=%.3f F_span=%.4f\n",
           geom_pass ? "PASS" : "FAIL",
           (n_ok > 0) ? (nb_max - nb_min) : -1.0,
           (n_ok > 0) ? (z_max - z_min) : -1.0,
           (n_ok > 0) ? (f_max - f_min) : -1.0);
    free(master);
    return geom_pass ? 0 : 9;
}
