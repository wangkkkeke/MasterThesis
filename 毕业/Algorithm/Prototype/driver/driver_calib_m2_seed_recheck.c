/*
 * M2 seed recheck for elastic candidate (kn,ks) fixed.
 * kn=4.0e8, ks=1.16e8 (r=0.29). Seeds 20260819..20260823.
 * Report E,nu,R2,phi,Z,anisotropy,Nbond + mean/std/CV/max-dev.
 * Pass => upgrade to lockable working point candidate; else remain unlocked.
 * NO T2/Ft this run.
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

#define OUT_DIR       "Result/CALIB_M2_seed_recheck"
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
#define N_SEED        5
#define E_TARGET      60.0e9
#define NU_TARGET     0.26
#define E_MEAN_TOL    2.0e9
#define NU_MEAN_TOL   0.01
#define CV_E_MAX      0.05
#define CV_NU_MAX     0.05

static const unsigned int g_seeds[N_SEED] = {
    20260819u, 20260820u, 20260821u, 20260822u, 20260823u};

static double *g_x0, *g_y0;
static int *g_is_bot, *g_is_top, *g_is_gauge;
static int g_n_bot, g_n_top, g_n_gauge;
static double g_Rmean, g_w0_mid, g_s_frozen;
static int g_n_bond_frozen;

static void ensure_dirs(void)
{
    MKDIR("Result");
    MKDIR(OUT_DIR);
    MKDIR(OUT_DIR "/report");
    MKDIR(OUT_DIR "/sigma_eps");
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

static void mark_grips(void)
{
    int i;
    double ymin = 1e300, ymax = -1e300, grip_h;
    double y_lo, y_hi, xmin = 1e300, xmax = -1e300;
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
    y_lo = -0.1 * CAL_H;
    y_hi = 0.1 * CAL_H;
    for (i = 0; i < sphere_num; ++i) {
        if (!g_is_gauge[i]) continue;
        if (g_y0[i] < y_lo || g_y0[i] > y_hi) continue;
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
    double y_lo = -0.1 * CAL_H, y_hi = 0.1 * CAL_H;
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
        if (g_y0[i] < y_lo || g_y0[i] > y_hi) continue;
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
    double dt = 0.15 * sqrt(m / (KN_FIX + 1e-30));
    if (dt > 5e-7) dt = 5e-7;
    if (dt < 1e-9) dt = 1e-9;
    return dt;
}

static int geom_exit_clean(void)
{
    int rc_g, rc_m, nh = 0, sw_g = 0, sw_m = 0, i, r_ok = 1;
    double ov_h = 0.0;
    double *R_snap = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!R_snap) return 0;
    for (i = 0; i < sphere_num; ++i) R_snap[i] = sphere_radius[i];
    /* Same multi-pass as ovclean: geom -> MD -> geom2; more sweeps for seed variance. */
    rc_g = sphere_rect_fixed_radii_geom_unstack(
        0.0, 0.0, 0.5 * CAL_W, 0.5 * CAL_H, 40000, OV_HARD_TOL, &ov_h, &nh,
        &sw_g);
    if (!(rc_g == 0 && ov_h <= OV_HARD_TOL)) {
        rc_m = sphere_rect_fixed_radii_hard_quench(
            0.0, 0.0, 0.5 * CAL_W, 0.5 * CAL_H, CAL_RHO, CAL_THICKNESS, 80000,
            OV_HARD_TOL, &ov_h, &nh, &sw_m);
        if (!(rc_m == 0 && ov_h <= OV_HARD_TOL)) {
            int sw2 = 0;
            rc_g = sphere_rect_fixed_radii_geom_unstack(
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
    if (!(r_ok && ov_h <= OV_HARD_TOL))
        printf("[M2_SEED] geom residual ov_h=%.3e n_ov=%d\n", ov_h, nh);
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
        bond_kn[b] = KN_FIX;
        bond_ks[b] = KS_FIX;
        bond_ft[b] = FT_IMMORTAL;
        bond_active[b] = BOND_ACTIVE;
    }
    g_n_bond_frozen = bond_num;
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

static void topo_metrics(double *Z_mean, double *Z_int, double *frac_ortho,
                         double *frac_diag)
{
    int *deg = (int *)calloc((size_t)sphere_num, sizeof(int));
    int i, b, ni = 0, dx = 0, dy = 0, dd = 0;
    double band = 2.0 * g_Rmean, sa = 0.0, si = 0.0;
    *Z_mean = *Z_int = *frac_ortho = *frac_diag = 0.0;
    if (!deg) return;
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        double ang;
        deg[a]++; deg[c]++;
        ang = fabs(atan2(sphere_y[a] - sphere_y[c], sphere_x[a] - sphere_x[c])) *
              180.0 / M_PI;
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
    *Z_mean = (sphere_num > 0) ? sa / (double)sphere_num : 0.0;
    *Z_int = (ni > 0) ? si / (double)ni : 0.0;
    if (bond_num > 0) {
        *frac_ortho = (double)(dx + dy) / (double)bond_num;
        *frac_diag = (double)dd / (double)bond_num;
    }
    free(deg);
}

typedef struct {
    unsigned int seed;
    int N, n_bond, ok;
    double s, phi_all, phi_int, Z_mean, Z_int, frac_ortho, frac_diag;
    double E, nu, R2;
} SeedRow;

static int run_elastic(double *E_out, double *nu_out, double *R2_out,
                       const char *sig_path)
{
    FILE *fp;
    int step, nfit = 0, i, nbuf = 0, cap = 4096;
    double dt, uy = 0.0, eps_a, eps_lat, Fbot, Ftop, F, sig;
    double sxe = 0.0, see = 0.0, sx = 0.0, se = 0.0, nu_acc = 0.0;
    double ss_res = 0.0, ss_tot = 0.0, sig_mean = 0.0;
    double E_fit = 0.0, nu_fit = 0.0, R2 = 0.0;
    double A = CAL_W * CAL_THICKNESS;
    double *eps_buf, *sig_buf;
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
        double a0 = 0.0;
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
        R2 = (ss_tot > 1e-30) ? (1.0 - ss_res / ss_tot) : 0.0;
    }
    free(eps_buf); free(sig_buf);
    *E_out = E_fit; *nu_out = nu_fit; *R2_out = R2;
    return (nfit >= 3 && E_fit > 0.0 && R2 >= 0.90) ? 0 : 1;
}

static void stats1(const double *v, int n, double *mean, double *std,
                   double *cv, double *maxdev)
{
    int i;
    double m = 0.0, s2 = 0.0, md = 0.0;
    for (i = 0; i < n; ++i) m += v[i];
    m /= (double)n;
    for (i = 0; i < n; ++i) {
        double d = v[i] - m;
        s2 += d * d;
        if (fabs(d) > md) md = fabs(d);
    }
    *mean = m;
    *std = (n > 1) ? sqrt(s2 / (double)(n - 1)) : 0.0;
    *cv = (fabs(m) > 1e-30) ? (*std / fabs(m)) : 0.0;
    *maxdev = md;
}

static int run_one_seed(unsigned int seed, SeedRow *row)
{
    RectDensePackConfig cfg;
    RectDensePackReport prep;
    char path[640];
    int i;

    memset(row, 0, sizeof(*row));
    row->seed = seed;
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
    if (!geom_exit_clean()) {
        printf("[M2_SEED] seed=%u geom exit FAIL\n", seed);
        free_grips_x0();
        prototype_finalize();
        return -4;
    }
    refresh_x0();
    mark_grips();
    if (g_n_bot < 3 || g_n_top < 3 || install_contact() != 0) {
        free_grips_x0();
        prototype_finalize();
        return -5;
    }
    row->N = sphere_num;
    row->n_bond = bond_num;
    row->s = g_s_frozen;
    row->phi_all = phi_all_now();
    row->phi_int = phi_int_now();
    topo_metrics(&row->Z_mean, &row->Z_int, &row->frac_ortho, &row->frac_diag);

    snprintf(path, sizeof(path), "%s/sigma_eps/seed_%u.csv", OUT_DIR, seed);
    if (run_elastic(&row->E, &row->nu, &row->R2, path) != 0) {
        printf("[M2_SEED] seed=%u elastic FAIL\n", seed);
        free_grips_x0();
        prototype_finalize();
        return -6;
    }
    row->ok = 1;
    printf("[M2_SEED] seed=%u N=%d Nb=%d phi_int=%.4f Z_int=%.3f ortho=%.3f "
           "E=%.4e nu=%.4f R2=%.4f\n",
           seed, row->N, row->n_bond, row->phi_int, row->Z_int, row->frac_ortho,
           row->E, row->nu, row->R2);
    free_grips_x0();
    prototype_finalize();
    return 0;
}

int main(void)
{
    SeedRow rows[N_SEED];
    FILE *fp;
    int i, n_ok = 0, pass = 0;
    double vE[N_SEED], vnu[N_SEED], vR2[N_SEED], vphi[N_SEED], vZ[N_SEED];
    double vor[N_SEED], vNb[N_SEED];
    double mE, sE, cE, dE, mnu, snu, cnu, dnu, mR, sR, cR, dR;
    double mphi, sphi, cphi, dphi, mZ, sZ, cZ, dZ, mor, sor, cor, dor;
    double mNb, sNb, cNb, dNb;
    int gate_E, gate_nu, gate_R2, gate_pack, gate_all;

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    printf("[M2_SEED] recheck kn=%.3e ks=%.3e; 5 seeds; no lock yet\n", KN_FIX,
           KS_FIX);

    for (i = 0; i < N_SEED; ++i) {
        if (run_one_seed(g_seeds[i], &rows[i]) != 0) {
            rows[i].ok = 0;
            continue;
        }
        vE[n_ok] = rows[i].E;
        vnu[n_ok] = rows[i].nu;
        vR2[n_ok] = rows[i].R2;
        vphi[n_ok] = rows[i].phi_int;
        vZ[n_ok] = rows[i].Z_int;
        vor[n_ok] = rows[i].frac_ortho;
        vNb[n_ok] = (double)rows[i].n_bond;
        n_ok++;
    }

    fp = fopen(OUT_DIR "/report/seed_table.csv", "w");
    if (fp) {
        fprintf(fp, "seed,ok,N,n_bond,s,phi_all,phi_int,Z_mean,Z_int,"
                    "frac_ortho,frac_diag,E,nu,R2\n");
        for (i = 0; i < N_SEED; ++i)
            fprintf(fp, "%u,%d,%d,%d,%.10f,%.10f,%.10f,%.6f,%.6f,%.6f,%.6f,"
                        "%.6e,%.6e,%.6f\n",
                    rows[i].seed, rows[i].ok, rows[i].N, rows[i].n_bond,
                    rows[i].s, rows[i].phi_all, rows[i].phi_int,
                    rows[i].Z_mean, rows[i].Z_int, rows[i].frac_ortho,
                    rows[i].frac_diag, rows[i].E, rows[i].nu, rows[i].R2);
        fclose(fp);
    }

    if (n_ok < N_SEED) {
        fp = fopen(OUT_DIR "/report/verdict.txt", "w");
        if (fp) {
            fprintf(fp, "M2 seed recheck\n");
            fprintf(fp, "n_ok=%d / %d\n", n_ok, N_SEED);
            fprintf(fp, "SEED_RECHECK: FAIL (incomplete)\n");
            fprintf(fp, "GO_lock_kn_ks: NO\nGO_T2_Ft: NO\n");
            fclose(fp);
        }
        printf("[M2_SEED] incomplete n_ok=%d\n", n_ok);
        return 8;
    }

    stats1(vE, n_ok, &mE, &sE, &cE, &dE);
    stats1(vnu, n_ok, &mnu, &snu, &cnu, &dnu);
    stats1(vR2, n_ok, &mR, &sR, &cR, &dR);
    stats1(vphi, n_ok, &mphi, &sphi, &cphi, &dphi);
    stats1(vZ, n_ok, &mZ, &sZ, &cZ, &dZ);
    stats1(vor, n_ok, &mor, &sor, &cor, &dor);
    stats1(vNb, n_ok, &mNb, &sNb, &cNb, &dNb);

    gate_E = (fabs(mE - E_TARGET) <= E_MEAN_TOL) && (cE <= CV_E_MAX);
    gate_nu = (fabs(mnu - NU_TARGET) <= NU_MEAN_TOL) && (cnu <= CV_NU_MAX);
    gate_R2 = 1;
    for (i = 0; i < n_ok; ++i)
        if (!(vR2[i] >= 0.90)) gate_R2 = 0;
    /* packing/topo: no wild seed-to-seed drift */
    gate_pack = (cphi <= 0.02) && (cZ <= 0.08) && (cNb <= 0.08) &&
                (mor <= 0.92) && (dor <= 0.10);
    gate_all = gate_E && gate_nu && gate_R2 && gate_pack;
    pass = gate_all;

    fp = fopen(OUT_DIR "/report/seed_stats.txt", "w");
    if (fp) {
        fprintf(fp, "M2 seed recheck kn=%.3e ks=%.3e r=0.29\n", KN_FIX, KS_FIX);
        fprintf(fp, "seeds=20260819..20260823  n=%d\n\n", n_ok);
        fprintf(fp, "%10s %14s %12s %10s %12s\n", "qty", "mean", "std", "CV",
                "maxdev");
        fprintf(fp, "%10s %14.6e %12.3e %10.4f %12.3e\n", "E", mE, sE, cE, dE);
        fprintf(fp, "%10s %14.6f %12.4f %10.4f %12.4f\n", "nu", mnu, snu, cnu,
                dnu);
        fprintf(fp, "%10s %14.6f %12.4f %10.4f %12.4f\n", "R2", mR, sR, cR, dR);
        fprintf(fp, "%10s %14.6f %12.4f %10.4f %12.4f\n", "phi_int", mphi, sphi,
                cphi, dphi);
        fprintf(fp, "%10s %14.6f %12.4f %10.4f %12.4f\n", "Z_int", mZ, sZ, cZ,
                dZ);
        fprintf(fp, "%10s %14.6f %12.4f %10.4f %12.4f\n", "ortho", mor, sor, cor,
                dor);
        fprintf(fp, "%10s %14.3f %12.3f %10.4f %12.3f\n", "Nbond", mNb, sNb, cNb,
                dNb);
        fprintf(fp, "\ngate_E(|mean-60|<=2GPa,CV<=5%%)=%s\n",
                gate_E ? "PASS" : "FAIL");
        fprintf(fp, "gate_nu(|mean-0.26|<=0.01,CV<=5%%)=%s\n",
                gate_nu ? "PASS" : "FAIL");
        fprintf(fp, "gate_R2(all>=0.90)=%s\n", gate_R2 ? "PASS" : "FAIL");
        fprintf(fp, "gate_pack(phi/Z/Nb/aniso)=%s\n",
                gate_pack ? "PASS" : "FAIL");
        fclose(fp);
    }

    fp = fopen(OUT_DIR "/report/verdict.txt", "w");
    if (fp) {
        fprintf(fp, "M2 seed recheck\n");
        fprintf(fp, "kn=%.6e ks=%.6e (fixed candidate)\n", KN_FIX, KS_FIX);
        fprintf(fp, "n_ok=%d\n", n_ok);
        fprintf(fp, "E_mean=%.6e E_std=%.3e E_CV=%.4f\n", mE, sE, cE);
        fprintf(fp, "nu_mean=%.6f nu_std=%.4f nu_CV=%.4f\n", mnu, snu, cnu);
        fprintf(fp, "gate_E=%s gate_nu=%s gate_R2=%s gate_pack=%s\n",
                gate_E ? "PASS" : "FAIL", gate_nu ? "PASS" : "FAIL",
                gate_R2 ? "PASS" : "FAIL", gate_pack ? "PASS" : "FAIL");
        if (pass) {
            fprintf(fp, "SEED_RECHECK: PASS\n");
            fprintf(fp, "M2_elastic_working_point: LOCKABLE\n");
            fprintf(fp, "kn_star=%.6e\n", KN_FIX);
            fprintf(fp, "ks_star=%.6e\n", KS_FIX);
            fprintf(fp, "GO_lock_kn_ks: READY (await explicit lock)\n");
            fprintf(fp, "GO_T2_Ft: READY_AFTER_LOCK\n");
        } else {
            fprintf(fp, "SEED_RECHECK: FAIL\n");
            fprintf(fp, "M2_elastic_working_point: NOT_LOCKABLE\n");
            fprintf(fp, "GO_lock_kn_ks: NO\n");
            fprintf(fp, "GO_T2_Ft: NO\n");
        }
        fprintf(fp, "NOTE: this run does NOT write formal Lock; wait order.\n");
        fclose(fp);
    }

    printf("[M2_SEED] %s E_mean=%.4e nu_mean=%.4f wrote %s\n",
           pass ? "PASS" : "FAIL", mE, mnu, OUT_DIR);
    return pass ? 0 : 9;
}
