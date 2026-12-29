/*
 * M2 joint fine-tune round-1: fix r=ks/kn=0.15 (nu candidate, NOT locked),
 * scan kn only. Geometry/topology/protocol frozen. No (kn,ks) lock, no T2, no 2x2.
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

#define OUT_DIR       "Result/CALIB_M2_joint_kn_r015"
#define GEOM_FALLBACK "Result/CALIB_M2_kn_to_E/frozen_geom.csv"
#define CAL_W         0.048
#define CAL_H         0.100
#define CAL_THICKNESS 0.005
#define CAL_RHO       2000.0
#define CAL_PHI       0.84
#define R_MIN         0.0016
#define R_MAX         0.0024
#define SEED          20260819u
#define R_FIXED       0.15 /* nu candidate only */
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
#define N_KN          5
#define E_TARGET      60.0e9
#define NU_TARGET     0.26

static const double g_kn_scan[N_KN] = {4.0e8, 4.5e8, 5.0e8, 5.5e8, 6.0e8};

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
    if (!(rc_g == 0 && ov_h <= OV_HARD_TOL)) {
        rc_m = sphere_rect_fixed_radii_hard_quench(
            0.0, 0.0, 0.5 * CAL_W, 0.5 * CAL_H, CAL_RHO, CAL_THICKNESS, 50000,
            OV_HARD_TOL, &ov_h, &nh, &sw_m);
        if (!(rc_m == 0 && ov_h <= OV_HARD_TOL)) {
            int sw2 = 0;
            rc_g = sphere_rect_fixed_radii_geom_unstack(
                0.0, 0.0, 0.5 * CAL_W, 0.5 * CAL_H, 20000, OV_HARD_TOL, &ov_h,
                &nh, &sw2);
            sw_g += sw2;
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
        bond_kn[b] = g_kn_scan[0];
        bond_ks[b] = R_FIXED * g_kn_scan[0];
        bond_ft[b] = FT_IMMORTAL;
        bond_active[b] = BOND_ACTIVE;
    }
    g_n_bond_frozen = bond_num;
    printf("[M2_JOINT] CONTACT frozen n_cand=%d n_bond=%d r=%.2f Ft=immortal\n",
           g_n_cand, g_n_bond_frozen, R_FIXED);
    return 0;
}

static void apply_kn_r(double kn)
{
    int b;
    double ks = R_FIXED * kn;
    for (b = 0; b < bond_num; ++b) {
        bond_kn[b] = kn;
        bond_ks[b] = ks;
        bond_ft[b] = FT_IMMORTAL;
        bond_active[b] = BOND_ACTIVE;
    }
}

typedef struct {
    double kn, ks, r, E_model, nu_model, R2;
    int nfit, n_bond;
} JointPoint;

static int run_elastic_one(double kn, JointPoint *out, const char *sig_path)
{
    FILE *fp;
    int step, nfit = 0, i, nbuf = 0, cap = 4096;
    double dt, uy = 0.0, eps_a, eps_lat, Fbot, Ftop, F, sig;
    double sxe = 0.0, see = 0.0, sx = 0.0, se = 0.0, nu_acc = 0.0;
    double ss_res = 0.0, ss_tot = 0.0, sig_mean = 0.0;
    double E_fit = 0.0, nu_fit = 0.0, R2 = 0.0;
    double A = CAL_W * CAL_THICKNESS;
    double *eps_buf, *sig_buf;
    double ks = R_FIXED * kn;

    restore_x0();
    apply_kn_r(kn);
    if (bond_num != g_n_bond_frozen) return -1;
    dt = compute_dt(kn);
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
                printf("[M2_JOINT] kn=%.3e step=%d eps=%.3e sig=%.3e\n", kn,
                       step, eps_a, sig);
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

    out->kn = kn;
    out->ks = ks;
    out->r = R_FIXED;
    out->E_model = E_fit;
    out->nu_model = nu_fit;
    out->R2 = R2;
    out->nfit = nfit;
    out->n_bond = bond_num;
    printf("[M2_JOINT] kn=%.3e ks=%.3e => E=%.4e nu=%.4f R2=%.4f\n", kn, ks,
           E_fit, nu_fit, R2);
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
    JointPoint pts[N_KN];
    FILE *fp;
    char path[640];
    int i, sweeps = 0, cleared = 1, reuse = 0;
    double ov_h = 0.0, phi_a, phi_i;
    int mono_E = 1, fit_ok = 1, topo_ok = 1, crossed_60 = 0;
    int ibest = 0;
    double dE_best = 1e300;

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    fill_j3(&cfg);

    printf("[M2_JOINT] r=%.2f fixed (nu candidate); scan kn; no lock\n",
           R_FIXED);
    if (prototype_initialize(8, 8, 6000, 120000) != 0) return 1;

    if (load_frozen_geom(OUT_DIR "/frozen_geom.csv") == 0 ||
        load_frozen_geom(GEOM_FALLBACK) == 0 ||
        load_frozen_geom("Result/CALIB_M2_r_to_nu/frozen_geom.csv") == 0) {
        reuse = 1;
        printf("[M2_JOINT] reuse frozen geom N=%d s=%.6f\n", sphere_num,
               g_s_frozen);
        if (capture_x0() != 0) return 3;
        save_frozen_geom();
    } else {
        if (sphere_generate_rect_random_dense(&cfg, &prep) != 0) {
            printf("[M2_JOINT] pack failed\n");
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
            printf("[M2_JOINT] GEOM_EXIT not clean\n");
            prototype_finalize();
            return 4;
        }
        save_frozen_geom();
    }
    phi_a = phi_all_now();
    phi_i = phi_int_now();
    printf("[M2_JOINT] geom N=%d phi_all=%.6f phi_int=%.6f reuse=%d\n",
           sphere_num, phi_a, phi_i, reuse);

    mark_grips();
    if (g_n_bot < 3 || g_n_top < 3) {
        prototype_finalize();
        return 5;
    }
    if (install_contact_frozen() != 0) {
        prototype_finalize();
        return 6;
    }

    fp = fopen(OUT_DIR "/baseline.txt", "w");
    if (fp) {
        fprintf(fp, "M2 joint fine-tune round-1\n");
        fprintf(fp, "r=%.2f FIXED this round (nu candidate; NOT locked)\n",
                R_FIXED);
        fprintf(fp, "scan_kn=4.0e8 4.5e8 5.0e8 5.5e8 6.0e8; ks=r*kn\n");
        fprintf(fp, "seed=%u N=%d n_bond=%d\n", SEED, sphere_num,
                g_n_bond_frozen);
        fprintf(fp, "E_target_primary=60 GPa; LDB=68-69 contrast; nu~0.26\n");
        fprintf(fp, "NO lock kn/ks; NO T2; NO 2x2 this round\n");
        fclose(fp);
    }

    for (i = 0; i < N_KN; ++i) {
        snprintf(path, sizeof(path), "%s/sigma_eps/kn_%.3e.csv", OUT_DIR,
                 g_kn_scan[i]);
        if (run_elastic_one(g_kn_scan[i], &pts[i], path) != 0) {
            printf("[M2_JOINT] elastic failed kn=%.3e\n", g_kn_scan[i]);
            prototype_finalize();
            return 7;
        }
        if (pts[i].n_bond != g_n_bond_frozen) topo_ok = 0;
        if (pts[i].nfit < 3 || !(pts[i].E_model > 0.0) || pts[i].R2 < 0.90)
            fit_ok = 0;
        if (pts[i].E_model >= E_TARGET) crossed_60 = 1;
    }

    for (i = 1; i < N_KN; ++i) {
        if (!(pts[i].E_model > pts[i - 1].E_model)) mono_E = 0;
    }
    for (i = 0; i < N_KN; ++i) {
        double d = fabs(pts[i].E_model - E_TARGET);
        if (d < dE_best) {
            dE_best = d;
            ibest = i;
        }
    }

    fp = fopen(OUT_DIR "/report/joint_kn_map.csv", "w");
    if (fp) {
        fprintf(fp, "kn,ks,r,E_model,nu_model,R2,nfit,E_over_60,nu_minus_0p26\n");
        for (i = 0; i < N_KN; ++i)
            fprintf(fp, "%.6e,%.6e,%.6f,%.6e,%.6e,%.6f,%d,%.6f,%.6e\n",
                    pts[i].kn, pts[i].ks, pts[i].r, pts[i].E_model,
                    pts[i].nu_model, pts[i].R2, pts[i].nfit,
                    pts[i].E_model / E_TARGET, pts[i].nu_model - NU_TARGET);
        fclose(fp);
    }

    fp = fopen(OUT_DIR "/report/joint_kn_map.txt", "w");
    if (fp) {
        fprintf(fp, "M2 joint kn scan at r=%.2f (nu candidate, NOT locked)\n\n",
                R_FIXED);
        fprintf(fp, "%12s %12s %14s %10s %8s %8s %10s\n", "kn", "ks", "E_model",
                "nu", "R2", "E/60", "nu-0.26");
        for (i = 0; i < N_KN; ++i)
            fprintf(fp, "%12.3e %12.3e %14.6e %10.4f %8.4f %8.3f %10.4f\n",
                    pts[i].kn, pts[i].ks, pts[i].E_model, pts[i].nu_model,
                    pts[i].R2, pts[i].E_model / E_TARGET,
                    pts[i].nu_model - NU_TARGET);
        fprintf(fp, "\nmonotonic E(kn): %s\n", mono_E ? "YES" : "NO");
        fprintf(fp, "crossed E=60 GPa: %s\n", crossed_60 ? "YES" : "NO");
        fprintf(fp, "fit_ok: %s  topo_ok: %s\n", fit_ok ? "YES" : "NO",
                topo_ok ? "YES" : "NO");
        fprintf(fp, "\nClosest to E=60 GPa (OBS only, NOT locked):\n");
        fprintf(fp, "  kn=%.3e ks=%.3e E=%.4e nu=%.4f |dE|/60=%.3f\n",
                pts[ibest].kn, pts[ibest].ks, pts[ibest].E_model,
                pts[ibest].nu_model, dE_best / E_TARGET);
        fprintf(fp, "  vs68.5=%.3f  dnu=%.4f\n", pts[ibest].E_model / 68.5e9,
                pts[ibest].nu_model - NU_TARGET);
        fclose(fp);
    }

    fp = fopen(OUT_DIR "/report/verdict.txt", "w");
    if (fp) {
        fprintf(fp, "M2 joint fine-tune round-1 (r=%.2f fixed)\n", R_FIXED);
        fprintf(fp, "r_status=NU_CANDIDATE_NOT_LOCKED\n");
        fprintf(fp, "phi_all=%.6f phi_int=%.6f N=%d n_bond=%d\n", phi_a, phi_i,
                sphere_num, g_n_bond_frozen);
        fprintf(fp, "mono_E=%s fit_ok=%s topo_ok=%s crossed_60=%s\n",
                mono_E ? "YES" : "NO", fit_ok ? "YES" : "NO",
                topo_ok ? "YES" : "NO", crossed_60 ? "YES" : "NO");
        fprintf(fp, "closest_E60_obs kn=%.3e E=%.4e nu=%.4f (NOT locked)\n",
                pts[ibest].kn, pts[ibest].E_model, pts[ibest].nu_model);
        if (mono_E && fit_ok && topo_ok && crossed_60) {
            fprintf(fp, "JOINT_KN_SCAN: PASS\n");
            fprintf(fp, "GO_local_2x2: READY\n");
        } else if (mono_E && fit_ok && topo_ok) {
            fprintf(fp, "JOINT_KN_SCAN: PASS_PARTIAL (no cross 60; widen kn)\n");
            fprintf(fp, "GO_local_2x2: NO\n");
        } else {
            fprintf(fp, "JOINT_KN_SCAN: FAIL\n");
            fprintf(fp, "GO_local_2x2: NO\n");
        }
        fprintf(fp, "GO_lock_kn_ks: NO\n");
        fprintf(fp, "GO_T2_Ft: NO\n");
        fclose(fp);
    }

    printf("[M2_JOINT] done mono_E=%d crossed60=%d wrote %s\n", mono_E,
           crossed_60, OUT_DIR);
    prototype_finalize();
    return (mono_E && fit_ok && topo_ok) ? 0 : 8;
}
