/*
 * M2 formal r=ks/kn → ν map (round-1 only).
 * Freeze: J3+ovclean geom, CONTACT topology, kn=2.4e8, Ft immortal, P–u.
 * Scan ONLY: r = ks/kn. Do NOT lock (kn,ks); do NOT open T2.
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

#define OUT_DIR       "Result/CALIB_M2_r_to_nu"
#define GEOM_FALLBACK "Result/CALIB_M2_kn_to_E/frozen_geom.csv"
#define CAL_W         0.048
#define CAL_H         0.100
#define CAL_THICKNESS 0.005
#define CAL_RHO       2000.0
#define CAL_PHI       0.84
#define R_MIN         0.0016
#define R_MAX         0.0024
#define SEED          20260819u
#define KN_FIXED      2.4e8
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
#define N_R           5
#define NU_TARGET     0.26

static const double g_r_scan[N_R] = {0.15, 0.20, 0.25, 0.30, 0.35};

static double *g_x0, *g_y0;
static int *g_is_bot, *g_is_top, *g_is_gauge;
static int g_n_bot, g_n_top, g_n_gauge;
static double g_Rmean, g_w0_mid, g_s_frozen;
static int g_n_bond_frozen, g_n_cand;

static void ensure_dirs(void)
{
    MKDIR("Result");
    MKDIR(OUT_DIR);
    MKDIR(OUT_DIR "/report");
    MKDIR(OUT_DIR "/sigma_eps");
}

static void fill_j3(RectDensePackConfig *cfg)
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
    cfg->drift_frac = 0.25;
    cfg->harden_policy = RECT_HARDEN_SKIP;
    cfg->jam_quench_mult = 2;
    cfg->jam_requench_rounds = 2;
    cfg->jam_accept_check_hard = 1;
    cfg->jam_alpha_z = 1.05;
    strncpy(cfg->geom_snapshot_path, OUT_DIR "/frozen_geom_pre.csv",
            sizeof(cfg->geom_snapshot_path) - 1);
    strncpy(cfg->jam_traj_path, OUT_DIR "/jam_traj.csv",
            sizeof(cfg->jam_traj_path) - 1);
}

static int capture_x0(void)
{
    int i;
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
            g_is_bot[i] = 1;
            g_n_bot++;
            sphere_motion_mode[i] = MOTION_UNSET;
        } else if (ymax - g_y0[i] <= grip_h + 1e-12) {
            g_is_top[i] = 1;
            g_n_top++;
            sphere_motion_mode[i] = MOTION_UNSET;
        } else {
            g_is_gauge[i] = 1;
            g_n_gauge++;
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
        if (g_is_bot[i]) {
            dy_bot += sphere_y[i] - g_y0[i];
            nb++;
        }
        if (g_is_top[i]) {
            dy_top += sphere_y[i] - g_y0[i];
            nt++;
        }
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

static double compute_dt(double kn)
{
    double m = CAL_RHO * M_PI * g_Rmean * g_Rmean * CAL_THICKNESS * QS_MASS_FAC;
    double dt = 0.15 * sqrt(m / (kn + 1e-30));
    if (dt > 5e-7) dt = 5e-7;
    if (dt < 1e-9) dt = 1e-9;
    return dt;
}

static int geom_exit_clean(int *sweeps, double *ov_out)
{
    int rc_g, rc_m, nh = 0, sw_g = 0, sw_m = 0;
    double ov_h = 0.0;
    double *R_snap;
    int i, r_ok = 1;

    R_snap = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!R_snap) return 0;
    for (i = 0; i < sphere_num; ++i) R_snap[i] = sphere_radius[i];

    rc_g = sphere_rect_fixed_radii_geom_unstack(
        0.0, 0.0, 0.5 * CAL_W, 0.5 * CAL_H, 20000, OV_HARD_TOL, &ov_h, &nh,
        &sw_g);
    printf("[M2_R_NU] geom-unstack sweeps=%d ov_h=%.3e n_ov=%d rc=%d\n", sw_g,
           ov_h, nh, rc_g);
    if (!(rc_g == 0 && ov_h <= OV_HARD_TOL)) {
        rc_m = sphere_rect_fixed_radii_hard_quench(
            0.0, 0.0, 0.5 * CAL_W, 0.5 * CAL_H, CAL_RHO, CAL_THICKNESS, 50000,
            OV_HARD_TOL, &ov_h, &nh, &sw_m);
        printf("[M2_R_NU] MD quench steps=%d ov_h=%.3e n_ov=%d rc=%d\n", sw_m,
               ov_h, nh, rc_m);
        if (!(rc_m == 0 && ov_h <= OV_HARD_TOL)) {
            int sw2 = 0;
            rc_g = sphere_rect_fixed_radii_geom_unstack(
                0.0, 0.0, 0.5 * CAL_W, 0.5 * CAL_H, 20000, OV_HARD_TOL, &ov_h,
                &nh, &sw2);
            sw_g += sw2;
            printf("[M2_R_NU] geom-unstack2 sweeps=%d ov_h=%.3e n_ov=%d rc=%d\n",
                   sw2, ov_h, nh, rc_g);
        }
    }
    for (i = 0; i < sphere_num; ++i) {
        if (fabs(sphere_radius[i] - R_snap[i]) > 0.0) r_ok = 0;
        sphere_mass[i] = CAL_RHO * M_PI * sphere_radius[i] * sphere_radius[i] *
                         CAL_THICKNESS * QS_MASS_FAC;
        sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
    }
    free(R_snap);
    *sweeps = sw_g + sw_m;
    *ov_out = ov_h;
    return (r_ok && ov_h <= OV_HARD_TOL) ? 1 : 0;
}

static int install_contact_frozen(void)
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
    g_n_cand = cands.n;
    if (interaction_build_bonds_from_candidates(
            &cands, BUILD_POLICY_LEGACY_BOND_1TO1) != 0) {
        candidate_list_free(&cands);
        return -3;
    }
    candidate_list_free(&cands);
    if (bond_create() != 0) return -4;
    for (b = 0; b < bond_num; ++b) {
        bond_kn[b] = KN_FIXED;
        bond_ks[b] = 0.25 * KN_FIXED;
        bond_ft[b] = FT_IMMORTAL;
        bond_active[b] = BOND_ACTIVE;
    }
    g_n_bond_frozen = bond_num;
    printf("[M2_R_NU] CONTACT frozen n_cand=%d n_bond=%d kn=%.3e Ft=immortal\n",
           g_n_cand, g_n_bond_frozen, KN_FIXED);
    return 0;
}

static void apply_r(double r)
{
    int b;
    double ks = r * KN_FIXED;
    for (b = 0; b < bond_num; ++b) {
        bond_kn[b] = KN_FIXED;
        bond_ks[b] = ks;
        bond_ft[b] = FT_IMMORTAL;
        bond_active[b] = BOND_ACTIVE;
    }
}

typedef struct {
    double kn, ks, r, E_model, nu_model, R2;
    int nfit, n_bond;
} RNuPoint;

static int run_elastic_one(double r, RNuPoint *out, const char *sig_path)
{
    FILE *fp;
    int step, nfit = 0;
    double dt, uy = 0.0, eps_a, eps_lat, Fbot, Ftop, F, sig;
    double sxe = 0.0, see = 0.0, sx = 0.0, se = 0.0, nu_acc = 0.0;
    double ss_res = 0.0, ss_tot = 0.0, sig_mean = 0.0;
    double E_fit = 0.0, nu_fit = 0.0, R2 = 0.0;
    double A = CAL_W * CAL_THICKNESS;
    double *eps_buf = NULL, *sig_buf = NULL;
    int nbuf = 0, cap = 4096, i;
    double ks = r * KN_FIXED;

    restore_x0();
    apply_r(r);
    if (bond_num != g_n_bond_frozen) {
        printf("[M2_R_NU] ERROR: bond topology mutated %d vs %d\n", bond_num,
               g_n_bond_frozen);
        return -1;
    }
    dt = compute_dt(KN_FIXED);
    proto_dt = dt;

    eps_buf = (double *)malloc(sizeof(double) * (size_t)cap);
    sig_buf = (double *)malloc(sizeof(double) * (size_t)cap);
    if (!eps_buf || !sig_buf) {
        free(eps_buf);
        free(sig_buf);
        return -2;
    }

    fp = fopen(sig_path, "w");
    if (!fp) {
        free(eps_buf);
        free(sig_buf);
        return -3;
    }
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
                sxe += sig * eps_a;
                see += eps_a * eps_a;
                sx += sig;
                se += eps_a;
                nu_acc += nu_inst;
                if (nbuf >= cap) {
                    cap *= 2;
                    eps_buf = (double *)realloc(eps_buf,
                                                sizeof(double) * (size_t)cap);
                    sig_buf = (double *)realloc(sig_buf,
                                                sizeof(double) * (size_t)cap);
                    if (!eps_buf || !sig_buf) {
                        fclose(fp);
                        free(eps_buf);
                        free(sig_buf);
                        return -4;
                    }
                }
                eps_buf[nbuf] = eps_a;
                sig_buf[nbuf] = sig;
                nbuf++;
                nfit++;
            }
            if (step % (SAMPLE_EVERY * 40) == 0)
                printf("[M2_R_NU] r=%.2f step=%d eps=%.3e sig=%.3e\n", r, step,
                       eps_a, sig);
        }
        if (fabs(uy) / CAL_H >= EPS_A_MAX) break;
    }
    fclose(fp);

    if (nfit >= 3 && see > 0.0) {
        double den = (double)nfit * see - se * se;
        double a0 = 0.0;
        if (fabs(den) > 1e-30)
            E_fit = ((double)nfit * sxe - sx * se) / den;
        a0 = ((double)nfit > 0) ? (sx - E_fit * se) / (double)nfit : 0.0;
        nu_fit = nu_acc / (double)nfit;
        for (i = 0; i < nbuf; ++i) sig_mean += sig_buf[i];
        sig_mean /= (double)nbuf;
        for (i = 0; i < nbuf; ++i) {
            double pred = a0 + E_fit * eps_buf[i];
            double resid = sig_buf[i] - pred;
            double t = sig_buf[i] - sig_mean;
            ss_res += resid * resid;
            ss_tot += t * t;
        }
        R2 = (ss_tot > 1e-30) ? (1.0 - ss_res / ss_tot) : 0.0;
    }
    free(eps_buf);
    free(sig_buf);

    out->kn = KN_FIXED;
    out->ks = ks;
    out->r = r;
    out->E_model = E_fit;
    out->nu_model = nu_fit;
    out->R2 = R2;
    out->nfit = nfit;
    out->n_bond = bond_num;
    printf("[M2_R_NU] r=%.2f ks=%.3e => E=%.4e nu=%.4f R2=%.4f nfit=%d\n", r,
           ks, E_fit, nu_fit, R2, nfit);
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

static int load_frozen_geom(const char *path)
{
    FILE *fp;
    char line[512];
    int idx, n = 0;
    double x, y, z, R, s;
    fp = fopen(path, "r");
    if (!fp) return -1;
    if (!fgets(line, sizeof(line), fp)) {
        fclose(fp);
        return -1;
    }
    while (fgets(line, sizeof(line), fp)) {
        if (sscanf(line, "%d,%lf,%lf,%lf,%lf,%lf", &idx, &x, &y, &z, &R, &s) !=
            6)
            continue;
        if (n >= proto_cap_sphere) {
            fclose(fp);
            return -2;
        }
        sphere_x[n] = x;
        sphere_y[n] = y;
        sphere_z[n] = z;
        sphere_radius[n] = R;
        sphere_mass[n] =
            CAL_RHO * M_PI * R * R * CAL_THICKNESS * QS_MASS_FAC;
        sphere_vx[n] = sphere_vy[n] = sphere_vz[n] = 0.0;
        sphere_motion_mode[n] = MOTION_FREE;
        sphere_region[n] = REGION_DEM;
        g_s_frozen = s;
        n++;
        (void)idx;
    }
    fclose(fp);
    if (n < 2) return -3;
    sphere_num = n;
    return 0;
}

static void save_frozen_geom(void)
{
    FILE *fg = fopen(OUT_DIR "/frozen_geom.csv", "w");
    int i;
    if (!fg) return;
    fprintf(fg, "i,x,y,z,R,s_scale\n");
    for (i = 0; i < sphere_num; ++i)
        fprintf(fg, "%d,%.16e,%.16e,%.16e,%.16e,%.16e\n", i, sphere_x[i],
                sphere_y[i], sphere_z[i], sphere_radius[i], g_s_frozen);
    fclose(fg);
}

int main(void)
{
    RectDensePackConfig cfg;
    RectDensePackReport prep;
    RNuPoint pts[N_R];
    FILE *fp;
    char path[640];
    int i, sweeps = 0, cleared = 1;
    double ov_h = 0.0, phi_a, phi_i;
    int mono_nu = 1, fit_ok = 1, topo_ok = 1, e_ok = 1;
    int reuse = 0;
    int ibest = 0;
    double dnu_best = 1e300;
    double E_min, E_max;
    char mono_dir[32];

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    fill_j3(&cfg);

    printf("[M2_R_NU] formal r=ks/kn -> nu map; kn=%.3e fixed; no lock\n",
           KN_FIXED);
    if (prototype_initialize(8, 8, 6000, 120000) != 0) return 1;

    if (load_frozen_geom(OUT_DIR "/frozen_geom.csv") == 0 ||
        load_frozen_geom(GEOM_FALLBACK) == 0) {
        reuse = 1;
        printf("[M2_R_NU] reuse frozen geom N=%d s=%.6f\n", sphere_num,
               g_s_frozen);
        if (capture_x0() != 0) return 3;
        save_frozen_geom();
    } else {
        if (sphere_generate_rect_random_dense(&cfg, &prep) != 0) {
            printf("[M2_R_NU] pack failed\n");
            prototype_finalize();
            return 2;
        }
        g_s_frozen = prep.s_pre_harden;
        for (i = 0; i < sphere_num; ++i) {
            sphere_mass[i] =
                CAL_RHO * M_PI * sphere_radius[i] * sphere_radius[i] *
                CAL_THICKNESS * QS_MASS_FAC;
            sphere_motion_mode[i] = MOTION_FREE;
            sphere_region[i] = REGION_DEM;
        }
        if (capture_x0() != 0) return 3;
        cleared = geom_exit_clean(&sweeps, &ov_h);
        refresh_x0();
        if (!cleared) {
            printf("[M2_R_NU] GEOM_EXIT not clean; abort\n");
            prototype_finalize();
            return 4;
        }
        save_frozen_geom();
    }
    phi_a = phi_all_now();
    phi_i = phi_int_now();
    printf("[M2_R_NU] geom N=%d s=%.6f phi_all=%.6f phi_int=%.6f reuse=%d\n",
           sphere_num, g_s_frozen, phi_a, phi_i, reuse);

    mark_grips();
    if (g_n_bot < 3 || g_n_top < 3) {
        printf("[M2_R_NU] grip too small bot=%d top=%d\n", g_n_bot, g_n_top);
        prototype_finalize();
        return 5;
    }
    if (install_contact_frozen() != 0) {
        printf("[M2_R_NU] CONTACT install failed\n");
        prototype_finalize();
        return 6;
    }

    fp = fopen(OUT_DIR "/baseline.txt", "w");
    if (fp) {
        fprintf(fp, "M2 formal r=ks/kn -> nu round-1\n");
        fprintf(fp, "geometry=J3+ovclean seed=%u N=%d s=%.10f\n", SEED,
                sphere_num, g_s_frozen);
        fprintf(fp, "phi_all=%.10f phi_int=%.10f\n", phi_a, phi_i);
        fprintf(fp, "bond_policy=CONTACT_poly gap<=max(%.1e,%.2f*sumR)\n",
                GAP_TOL, GAP_REL);
        fprintf(fp, "n_cand=%d n_bond=%d (topology FROZEN)\n", g_n_cand,
                g_n_bond_frozen);
        fprintf(fp, "kn=%.6e FIXED this round (NOT locked material final)\n",
                KN_FIXED);
        fprintf(fp, "Ft=immortal\n");
        fprintf(fp, "protocol=M1-like grip compression eps_a_max=%.1e\n",
                EPS_A_MAX);
        fprintf(fp, "scan_r=");
        for (i = 0; i < N_R; ++i)
            fprintf(fp, "%.2f%s", g_r_scan[i], (i + 1 < N_R) ? " " : "\n");
        fprintf(fp, "nu_target_obs=%.2f (map only; do not lock r)\n", NU_TARGET);
        fprintf(fp, "E_anchors_obs: 60 GPa case; 68-69 GPa LDB\n");
        fclose(fp);
    }

    for (i = 0; i < N_R; ++i) {
        snprintf(path, sizeof(path), "%s/sigma_eps/r_%.2f.csv", OUT_DIR,
                 g_r_scan[i]);
        if (run_elastic_one(g_r_scan[i], &pts[i], path) != 0) {
            printf("[M2_R_NU] elastic failed at r=%.2f\n", g_r_scan[i]);
            prototype_finalize();
            return 7;
        }
        if (pts[i].n_bond != g_n_bond_frozen) topo_ok = 0;
        if (pts[i].nfit < 3 || !(pts[i].E_model > 0.0) || pts[i].R2 < 0.90)
            fit_ok = 0;
    }

    /* Identifiable = strictly monotonic nu(r), either direction. */
    {
        int inc = 1, dec = 1;
        for (i = 1; i < N_R; ++i) {
            if (!(pts[i].nu_model > pts[i - 1].nu_model + 1e-6)) inc = 0;
            if (!(pts[i].nu_model < pts[i - 1].nu_model - 1e-6)) dec = 0;
        }
        mono_nu = (inc || dec) ? 1 : 0;
        if (inc)
            snprintf(mono_dir, sizeof(mono_dir), "INCREASING");
        else if (dec)
            snprintf(mono_dir, sizeof(mono_dir), "DECREASING");
        else
            snprintf(mono_dir, sizeof(mono_dir), "NONE");
    }
    E_min = E_max = pts[0].E_model;
    for (i = 0; i < N_R; ++i) {
        double d = fabs(pts[i].nu_model - NU_TARGET);
        if (d < dnu_best) {
            dnu_best = d;
            ibest = i;
        }
        if (pts[i].E_model < E_min) E_min = pts[i].E_model;
        if (pts[i].E_model > E_max) E_max = pts[i].E_model;
    }
    /* Acceptable E band for this kn magnitude: not absurdly far from case/LDB */
    e_ok = (E_min > 10.0e9) && (E_max < 120.0e9) &&
           ((E_max - E_min) / (0.5 * (E_min + E_max) + 1e-30) < 0.35);

    fp = fopen(OUT_DIR "/report/r_nu_map.csv", "w");
    if (fp) {
        fprintf(fp, "kn,ks,r,E_model,nu_model,R2,nfit,n_bond\n");
        for (i = 0; i < N_R; ++i)
            fprintf(fp, "%.6e,%.6e,%.6f,%.6e,%.6e,%.6f,%d,%d\n", pts[i].kn,
                    pts[i].ks, pts[i].r, pts[i].E_model, pts[i].nu_model,
                    pts[i].R2, pts[i].nfit, pts[i].n_bond);
        fclose(fp);
    }

    fp = fopen(OUT_DIR "/report/r_nu_map.txt", "w");
    if (fp) {
        fprintf(fp, "M2 r=ks/kn -> nu_model map (kn fixed, topology frozen)\n");
        fprintf(fp, "kn_fixed=%.6e  Ft=immortal\n\n", KN_FIXED);
        fprintf(fp, "%6s %12s %14s %10s %8s %6s\n", "r", "ks", "E_model", "nu",
                "R2", "nfit");
        for (i = 0; i < N_R; ++i)
            fprintf(fp, "%6.2f %12.3e %14.6e %10.4f %8.4f %6d\n", pts[i].r,
                    pts[i].ks, pts[i].E_model, pts[i].nu_model, pts[i].R2,
                    pts[i].nfit);
        fprintf(fp, "\nmonotonic nu(r): %s (%s)\n", mono_nu ? "YES" : "NO",
                mono_dir);
        fprintf(fp, "E range: %.4e .. %.4e  e_band_ok=%s\n", E_min, E_max,
                e_ok ? "YES" : "NO");
        fprintf(fp, "fit_ok: %s  topo_ok: %s\n", fit_ok ? "YES" : "NO",
                topo_ok ? "YES" : "NO");
        fprintf(fp, "NOTE: under fixed kn, higher r raises E mildly and "
                    "lowers nu (DEM bond network).\n");
        fprintf(fp, "\nClosest to nu=%.2f (OBS only, NOT locked):\n", NU_TARGET);
        fprintf(fp, "  r=%.2f ks=%.3e E=%.4e nu=%.4f |dnu|=%.4f\n",
                pts[ibest].r, pts[ibest].ks, pts[ibest].E_model,
                pts[ibest].nu_model, dnu_best);
        fprintf(fp, "  vs60=%.3f  vs68.5=%.3f\n", pts[ibest].E_model / 60.0e9,
                pts[ibest].E_model / 68.5e9);
        fclose(fp);
    }

    fp = fopen(OUT_DIR "/report/verdict.txt", "w");
    if (fp) {
        fprintf(fp, "M2 formal r=ks/kn -> nu round-1\n");
        fprintf(fp, "kn_fixed=%.6e (NOT locked)\n", KN_FIXED);
        fprintf(fp, "phi_all=%.6f phi_int=%.6f N=%d n_bond=%d\n", phi_a, phi_i,
                sphere_num, g_n_bond_frozen);
        fprintf(fp, "map_points=%d mono_nu=%s(%s) fit_ok=%s topo_ok=%s e_ok=%s\n",
                N_R, mono_nu ? "YES" : "NO", mono_dir, fit_ok ? "YES" : "NO",
                topo_ok ? "YES" : "NO", e_ok ? "YES" : "NO");
        fprintf(fp, "closest_r_obs=%.2f nu=%.4f E=%.4e (NOT locked)\n",
                pts[ibest].r, pts[ibest].nu_model, pts[ibest].E_model);
        if (mono_nu && fit_ok && topo_ok && e_ok) {
            fprintf(fp, "R_TO_NU_MAP: PASS (identifiable)\n");
            fprintf(fp, "r_working_point: NOT_LOCKED\n");
            fprintf(fp, "GO_joint_kn_r_tune: READY\n");
        } else {
            fprintf(fp, "R_TO_NU_MAP: FAIL\n");
            fprintf(fp, "GO_joint_kn_r_tune: NO\n");
        }
        fprintf(fp, "GO_lock_kn_ks: NO\n");
        fprintf(fp, "GO_T2_Ft: NO\n");
        fclose(fp);
    }

    printf("[M2_R_NU] map done mono_nu=%d fit=%d e_ok=%d wrote %s\n", mono_nu,
           fit_ok, e_ok, OUT_DIR);
    prototype_finalize();
    return (mono_nu && fit_ok && topo_ok && e_ok) ? 0 : 8;
}
