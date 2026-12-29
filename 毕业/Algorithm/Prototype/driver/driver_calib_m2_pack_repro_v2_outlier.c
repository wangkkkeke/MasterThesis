/*
 * v2 outlier diagnostic (READ-ONLY conclusions; no kn lock / no T2).
 * Focus: arr22 OVclean fixability; arr23 fabric -> EA -> E/nu chain.
 * Same composition freeze as pack_repro_v2. Does not change jam/OVclean product path.
 * BUILD_STAMP=pack_repro_v2_outlier_20260826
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

#define OUT_DIR          "Result/CALIB_M2_pack_repro_v2_outlier"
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
#define OV_HARD_TOL      1.0e-10 /* align fabric_stage_diag */
#define QS_MASS_FAC      1.0e3
#define GRIP_LAYERS      2.0
#define DEM_DAMP         0.995
#define SAMPLE_EVERY     200
#define STEPS_CAP        800000
#define EPS_A_MAX        5.0e-4
#define V_LOAD           2.0e-2
#define EPS_AX           1.0e-6
#define N_ARR            5
#define N_ANG            6
#define NX_BIN           4
#define NY_BIN           8

static const unsigned int g_arr[N_ARR] = {
    20260819u, 20260820u, 20260821u, 20260822u, 20260823u};

static double *g_x0, *g_y0;
static int *g_is_bot, *g_is_top, *g_is_gauge;
static int g_n_bot, g_n_top, g_n_gauge;
static double g_Rmean, g_w0_mid, g_s_frozen;

static unsigned int g_rng = 1u;
static void rng_seed(unsigned int s) { g_rng = s ? s : 1u; }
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
    MKDIR(OUT_DIR "/ovclean");
    MKDIR(OUT_DIR "/geom");
}

static int build_master(double **u_out, int *n_out)
{
    double area = CAL_W * CAL_H, ER2, *u;
    int N0, i;
    ER2 = (R_MAX * R_MAX * R_MAX - R_MIN * R_MIN * R_MIN) /
          (3.0 * (R_MAX - R_MIN));
    N0 = (int)floor(CAL_PHI * area / (M_PI * ER2) + 0.5);
    u = (double *)malloc(sizeof(double) * (size_t)N0);
    if (!u) return -1;
    rng_seed(COMPOSITION_SEED);
    for (i = 0; i < N0; ++i)
        u[i] = R_MIN + (R_MAX - R_MIN) * rng_u01();
    qsort(u, (size_t)N0, sizeof(double), cmp_desc_d);
    *u_out = u;
    *n_out = N0;
    return 0;
}

static void fill_v2(RectDensePackConfig *cfg, unsigned int arr,
                    const double *u, int n)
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
    cfg->unit_preset = u;
    cfg->n_preset = n;
    cfg->arrangement_seed = arr;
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

static void grip_fy(double *Fbot, double *Ftop)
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
    double dy_bot = 0.0, dy_top = 0.0, xmin = 1e300, xmax = -1e300;
    for (i = 0; i < sphere_num; ++i) {
        if (g_is_bot[i]) { dy_bot += sphere_y[i] - g_y0[i]; nb++; }
        if (g_is_top[i]) { dy_top += sphere_y[i] - g_y0[i]; nt++; }
    }
    if (nb) dy_bot /= (double)nb;
    if (nt) dy_top /= (double)nt;
    *eps_a = (dy_top - dy_bot) / CAL_H;
    for (i = 0; i < sphere_num; ++i) {
        if (!g_is_gauge[i]) continue;
        if (g_y0[i] < -0.1 * CAL_H || g_y0[i] > 0.1 * CAL_H) continue;
        if (sphere_x[i] < xmin) xmin = sphere_x[i];
        if (sphere_x[i] > xmax) xmax = sphere_x[i];
        n++;
    }
    *eps_lat = (n >= 4 && g_w0_mid > 0.0)
                   ? ((xmax - xmin) - g_w0_mid) / g_w0_mid
                   : 0.0;
}

static double compute_dt(void)
{
    double m = CAL_RHO * M_PI * g_Rmean * g_Rmean * CAL_THICKNESS * QS_MASS_FAC;
    double dt = 0.15 * sqrt(m / (KN_OBS + 1e-30));
    if (dt > 5e-7) dt = 5e-7;
    if (dt < 1e-9) dt = 1e-9;
    return dt;
}

typedef struct {
    double ov_h;
    int n_ov, sweeps, clean;
    double ov_after_g1, ov_after_md, ov_after_g2;
    int nh_g1, nh_md, nh_g2;
    int std_clean;
    int extra_tried, extra_clean;
    double ov_extra;
    int nh_extra;
} OvLog;

static int ovclean_std(OvLog *L, FILE *fp, unsigned int arr)
{
    int rc, nh = 0, sw = 0, i, r_ok = 1;
    double ov = 0.0;
    double *R_snap = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    memset(L, 0, sizeof(*L));
    if (!R_snap) return 0;
    for (i = 0; i < sphere_num; ++i) R_snap[i] = sphere_radius[i];

    rc = sphere_rect_fixed_radii_geom_unstack(
        0.0, 0.0, 0.5 * CAL_W, 0.5 * CAL_H, 40000, OV_HARD_TOL, &ov, &nh, &sw);
    L->ov_after_g1 = ov; L->nh_g1 = nh; L->sweeps += sw;
    if (fp)
        fprintf(fp, "%u,geom1,%d,%.6e,%d,%d\n", arr, rc, ov, nh, sw);

    if (!(rc == 0 && ov <= OV_HARD_TOL)) {
        rc = sphere_rect_fixed_radii_hard_quench(
            0.0, 0.0, 0.5 * CAL_W, 0.5 * CAL_H, CAL_RHO, CAL_THICKNESS, 80000,
            OV_HARD_TOL, &ov, &nh, &sw);
        L->ov_after_md = ov; L->nh_md = nh; L->sweeps += sw;
        if (fp)
            fprintf(fp, "%u,md1,%d,%.6e,%d,%d\n", arr, rc, ov, nh, sw);
        if (!(rc == 0 && ov <= OV_HARD_TOL)) {
            int sw2 = 0;
            rc = sphere_rect_fixed_radii_geom_unstack(
                0.0, 0.0, 0.5 * CAL_W, 0.5 * CAL_H, 40000, OV_HARD_TOL, &ov,
                &nh, &sw2);
            L->ov_after_g2 = ov; L->nh_g2 = nh; L->sweeps += sw2;
            if (fp)
                fprintf(fp, "%u,geom2,%d,%.6e,%d,%d\n", arr, rc, ov, nh, sw2);
        } else {
            L->ov_after_g2 = ov; L->nh_g2 = nh;
        }
    } else {
        L->ov_after_md = ov; L->nh_md = nh;
        L->ov_after_g2 = ov; L->nh_g2 = nh;
    }

    L->ov_h = ov;
    L->n_ov = nh;
    L->std_clean = (ov <= OV_HARD_TOL) ? 1 : 0;
    L->clean = L->std_clean;

    /* Diagnostic-only extra effort for unclean (esp. arr22): not product path. */
    if (!L->std_clean) {
        int swx = 0;
        L->extra_tried = 1;
        rc = sphere_rect_fixed_radii_hard_quench(
            0.0, 0.0, 0.5 * CAL_W, 0.5 * CAL_H, CAL_RHO, CAL_THICKNESS, 160000,
            OV_HARD_TOL, &ov, &nh, &swx);
        L->sweeps += swx;
        if (!(rc == 0 && ov <= OV_HARD_TOL)) {
            int sw2 = 0;
            sphere_rect_fixed_radii_geom_unstack(
                0.0, 0.0, 0.5 * CAL_W, 0.5 * CAL_H, 80000, OV_HARD_TOL, &ov,
                &nh, &sw2);
            L->sweeps += sw2;
        }
        L->ov_extra = ov;
        L->nh_extra = nh;
        L->extra_clean = (ov <= OV_HARD_TOL) ? 1 : 0;
        if (fp)
            fprintf(fp, "%u,extra_diag,%d,%.6e,%d,%d\n", arr, rc, ov, nh,
                    L->sweeps);
        if (L->extra_clean) {
            L->clean = 1;
            L->ov_h = ov;
            L->n_ov = nh;
        }
    }

    for (i = 0; i < sphere_num; ++i) {
        if (fabs(sphere_radius[i] - R_snap[i]) > 0.0) r_ok = 0;
        sphere_mass[i] = CAL_RHO * M_PI * sphere_radius[i] * sphere_radius[i] *
                         CAL_THICKNESS * QS_MASS_FAC;
        sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
    }
    free(R_snap);
    if (!r_ok) L->clean = 0;
    return L->clean;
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
    unsigned int arr;
    int N, n_bond, geom_std_clean, geom_final_clean, elastic_ok;
    int is_22, is_23;
    OvLog ov;
    double s, phi_all, phi_int, Z_int, fabric, frac_ortho;
    double Fxx, Fyy, Fxy, phi_bin_cv;
    double EA_x, EA_y, EA_ratio;
    double E, nu, R2;
    int ang[N_ANG];
} Row;

static void topo_full(Row *r, unsigned int arr)
{
    int *deg = (int *)calloc((size_t)sphere_num, sizeof(int));
    double area[NX_BIN * NY_BIN];
    int i, b, ni = 0, dx = 0, dy = 0, dd = 0, k;
    double band = 2.0 * g_Rmean, sa = 0.0, si = 0.0;
    double Fxx = 0.0, Fyy = 0.0, Fxy = 0.0;
    FILE *fp;
    char path[640];
    memset(area, 0, sizeof(area));
    memset(r->ang, 0, sizeof(r->ang));
    if (!deg) return;
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        double ddx = sphere_x[a] - sphere_x[c];
        double ddy = sphere_y[a] - sphere_y[c];
        double d = hypot(ddx, ddy), ang, nx, ny;
        int bin;
        deg[a]++; deg[c]++;
        if (d < 1e-18) continue;
        nx = ddx / d; ny = ddy / d;
        Fxx += nx * nx; Fyy += ny * ny; Fxy += nx * ny;
        ang = fabs(atan2(ddy, ddx)) * 180.0 / M_PI;
        if (ang > 90.0) ang = 180.0 - ang;
        if (ang < 15.0) dx++;
        else if (ang > 75.0) dy++;
        else dd++;
        bin = (int)(ang / 15.0);
        if (bin >= N_ANG) bin = N_ANG - 1;
        if (bin < 0) bin = 0;
        r->ang[bin]++;
    }
    for (i = 0; i < sphere_num; ++i) {
        int bnd = (fabs(sphere_x[i]) > 0.5 * CAL_W - band) ||
                  (fabs(sphere_y[i]) > 0.5 * CAL_H - band);
        int ix = (int)((sphere_x[i] + 0.5 * CAL_W) / CAL_W * NX_BIN);
        int iy = (int)((sphere_y[i] + 0.5 * CAL_H) / CAL_H * NY_BIN);
        sa += (double)deg[i];
        if (!bnd) { si += (double)deg[i]; ni++; }
        if (ix < 0) ix = 0;
        if (ix >= NX_BIN) ix = NX_BIN - 1;
        if (iy < 0) iy = 0;
        if (iy >= NY_BIN) iy = NY_BIN - 1;
        area[iy * NX_BIN + ix] += M_PI * sphere_radius[i] * sphere_radius[i];
    }
    r->Z_int = (ni > 0) ? si / (double)ni : 0.0;
    r->n_bond = bond_num;
    if (bond_num > 0) {
        double tr, disc, l1, l2;
        r->Fxx = Fxx / (double)bond_num;
        r->Fyy = Fyy / (double)bond_num;
        r->Fxy = Fxy / (double)bond_num;
        tr = r->Fxx + r->Fyy;
        disc = sqrt((r->Fxx - r->Fyy) * (r->Fxx - r->Fyy) +
                    4.0 * r->Fxy * r->Fxy);
        l1 = 0.5 * (tr + disc);
        l2 = 0.5 * (tr - disc);
        if (l1 + l2 > 1e-30) r->fabric = (l1 - l2) / (l1 + l2);
        r->frac_ortho = (double)(dx + dy) / (double)bond_num;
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
    snprintf(path, sizeof(path), "%s/geom/arr_%u_orient.csv", OUT_DIR, arr);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "ang_lo,ang_hi,count,frac\n");
        for (k = 0; k < N_ANG; ++k)
            fprintf(fp, "%d,%d,%d,%.6f\n", k * 15, (k + 1) * 15, r->ang[k],
                    bond_num ? (double)r->ang[k] / (double)bond_num : 0.0);
        fclose(fp);
    }
    free(deg);
}

static void probe_EA(Row *r)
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

static int run_elastic(Row *r, const char *path)
{
    FILE *fp;
    int step, nfit = 0, i, nbuf = 0, cap = 4096, b;
    double dt, uy, eps_a, eps_lat, Fbot, Ftop, F, sig;
    double sxe = 0.0, see = 0.0, sx = 0.0, se = 0.0, nu_acc = 0.0;
    double ss_res = 0.0, ss_tot = 0.0, sig_mean = 0.0, E_fit = 0.0, R2 = 0.0;
    double A = CAL_W * CAL_THICKNESS;
    double *eps_buf, *sig_buf;
    restore_x0();
    for (b = 0; b < bond_num; ++b) {
        bond_kn[b] = KN_OBS; bond_ks[b] = KS_OBS;
        bond_ft[b] = FT_IMMORTAL; bond_active[b] = BOND_ACTIVE;
    }
    dt = compute_dt();
    proto_dt = dt;
    eps_buf = (double *)malloc(sizeof(double) * (size_t)cap);
    sig_buf = (double *)malloc(sizeof(double) * (size_t)cap);
    if (!eps_buf || !sig_buf) { free(eps_buf); free(sig_buf); return -1; }
    fp = fopen(path, "w");
    if (!fp) { free(eps_buf); free(sig_buf); return -2; }
    fprintf(fp, "step,eps_a,eps_lat,sigma,nu_inst\n");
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
            grip_fy(&Fbot, &Ftop);
            F = 0.5 * (fabs(Fbot) + fabs(Ftop));
            measure_strains(&eps_signed, &eps_lat);
            eps_a = fabs(eps_signed);
            sig = F / A;
            nu_inst = (fabs(eps_signed) > 1e-12) ? (-eps_lat / eps_signed) : 0.0;
            fprintf(fp, "%d,%.6e,%.6e,%.6e,%.6e\n", step, eps_a, eps_lat, sig,
                    nu_inst);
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
        double den = (double)nfit * see - se * se, a0;
        if (fabs(den) > 1e-30)
            E_fit = ((double)nfit * sxe - sx * se) / den;
        a0 = (sx - E_fit * se) / (double)nfit;
        r->nu = nu_acc / (double)nfit;
        for (i = 0; i < nbuf; ++i) sig_mean += sig_buf[i];
        sig_mean /= (double)nbuf;
        for (i = 0; i < nbuf; ++i) {
            double pred = a0 + E_fit * eps_buf[i];
            double rr = sig_buf[i] - pred, t = sig_buf[i] - sig_mean;
            ss_res += rr * rr; ss_tot += t * t;
        }
        R2 = (ss_tot > 1e-30) ? (1.0 - ss_res / ss_tot) : 0.0;
    }
    free(eps_buf); free(sig_buf);
    r->E = E_fit; r->R2 = R2;
    return (nfit >= 3 && E_fit > 0.0 && R2 >= 0.90) ? 0 : 1;
}

static int run_one(unsigned int arr, const double *master, int n_master,
                   Row *row, FILE *ovfp)
{
    RectDensePackConfig cfg;
    RectDensePackReport prep;
    char path[640];
    int i;

    memset(row, 0, sizeof(*row));
    row->arr = arr;
    row->is_22 = (arr == 20260822u);
    row->is_23 = (arr == 20260823u);
    fill_v2(&cfg, arr, master, n_master);

    if (prototype_initialize(8, 8, 6000, 120000) != 0) return -1;
    if (sphere_generate_rect_random_dense(&cfg, &prep) != 0) {
        printf("[OUT] arr=%u pack FAIL\n", arr);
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
    row->N = sphere_num;
    row->s = g_s_frozen;
    row->phi_all = phi_all_now();
    row->phi_int = phi_int_now();

    row->geom_final_clean = ovclean_std(&row->ov, ovfp, arr);
    row->geom_std_clean = row->ov.std_clean;

    printf("[OUT] arr=%u role=%s ov_g2=%.3e nh=%d std_clean=%d extra=%d "
           "extra_clean=%d final=%d\n",
           arr, row->is_22 ? "OVCLEAN_DIAG" : (row->is_23 ? "FABRIC_FOCUS" : "REF"),
           row->ov.ov_after_g2, row->ov.nh_g2, row->geom_std_clean,
           row->ov.extra_tried, row->ov.extra_clean, row->geom_final_clean);

    if (!row->geom_final_clean) {
        printf("[OUT] arr=%u OVclean unclean (not counted as physical FAIL)\n",
               arr);
        free_grips();
        prototype_finalize();
        return 0;
    }

    refresh_x0();
    mark_grips();
    if (g_n_bot < 3 || g_n_top < 3 || install_contact() != 0) {
        free_grips();
        prototype_finalize();
        return 0;
    }
    topo_full(row, arr);
    probe_EA(row);
    snprintf(path, sizeof(path), "%s/sigma_eps/arr_%u.csv", OUT_DIR, arr);
    if (run_elastic(row, path) == 0) row->elastic_ok = 1;
    printf("[OUT] arr=%u Nb=%d Z=%.3f F=%.4f EA_r=%.3f E=%.3e nu=%.4f\n", arr,
           row->n_bond, row->Z_int, row->fabric, row->EA_ratio, row->E, row->nu);
    free_grips();
    prototype_finalize();
    return 0;
}

static void write_conclusions(Row *rows)
{
    FILE *fp;
    int i, i19 = -1, i20 = -1, i21 = -1, i22 = -1, i23 = -1;
    double E_med, nu_med, f_med, ea_med;
    Row *r23, *refs[3];
    int nref = 0;

    for (i = 0; i < N_ARR; ++i) {
        if (rows[i].arr == 20260819u) i19 = i;
        if (rows[i].arr == 20260820u) i20 = i;
        if (rows[i].arr == 20260821u) i21 = i;
        if (rows[i].arr == 20260822u) i22 = i;
        if (rows[i].arr == 20260823u) i23 = i;
    }

    fp = fopen(OUT_DIR "/report/compare_table.csv", "w");
    if (fp) {
        fprintf(fp,
                "arr,role,N,std_clean,final_clean,extra_tried,extra_clean,"
                "ov_g1,ov_md,ov_g2,ov_extra,nh_g2,Nb,Z_int,fabric,frac_ortho,"
                "phi_int,phi_bin_cv,EA_x,EA_y,EA_ratio,E,nu,R2\n");
        for (i = 0; i < N_ARR; ++i) {
            Row *r = &rows[i];
            const char *role = r->is_22 ? "OVCLEAN_DIAG"
                                        : (r->is_23 ? "FABRIC_FOCUS" : "REF");
            fprintf(fp,
                    "%u,%s,%d,%d,%d,%d,%d,%.6e,%.6e,%.6e,%.6e,%d,%d,%.6f,%.6f,"
                    "%.6f,%.6f,%.6f,%.6e,%.6e,%.6f,%.6e,%.6f,%.6f\n",
                    r->arr, role, r->N, r->geom_std_clean, r->geom_final_clean,
                    r->ov.extra_tried, r->ov.extra_clean, r->ov.ov_after_g1,
                    r->ov.ov_after_md, r->ov.ov_after_g2, r->ov.ov_extra,
                    r->ov.nh_g2, r->n_bond, r->Z_int, r->fabric, r->frac_ortho,
                    r->phi_int, r->phi_bin_cv, r->EA_x, r->EA_y, r->EA_ratio,
                    r->E, r->nu, r->R2);
        }
        fclose(fp);
    }

    fp = fopen(OUT_DIR "/report/conclusions.txt", "w");
    if (!fp) return;

    fprintf(fp, "v2 outlier diagnostic conclusions\n");
    fprintf(fp, "BUILD_STAMP=pack_repro_v2_outlier_20260826\n");
    fprintf(fp, "kn/ks NOT locked; T2/Ft HOLD; fabric gate NOT relaxed.\n\n");

    /* ---- Conclusion 1: arr22 OVclean ---- */
    fprintf(fp, "============================================================\n");
    fprintf(fp, "CONCLUSION 1 — arr22 OVclean\n");
    fprintf(fp, "============================================================\n");
    if (i22 >= 0) {
        Row *r = &rows[i22];
        fprintf(fp, "label: OVCLEAN_DIAG (NOT a physical material FAIL)\n");
        fprintf(fp, "pack: N=%d s=%.6f phi_int=%.5f (composition OK)\n", r->N,
                r->s, r->phi_int);
        fprintf(fp, "std path ov: g1=%.3e md=%.3e g2=%.3e nh_g2=%d\n",
                r->ov.ov_after_g1, r->ov.ov_after_md, r->ov.ov_after_g2,
                r->ov.nh_g2);
        fprintf(fp, "std_clean=%d\n", r->geom_std_clean);
        fprintf(fp, "extra_diag (2x MD + geom): tried=%d clean=%d ov=%.3e nh=%d\n",
                r->ov.extra_tried, r->ov.extra_clean, r->ov.ov_extra,
                r->ov.nh_extra);
        fprintf(fp, "final_clean=%d\n", r->geom_final_clean);
        if (r->ov.std_clean) {
            fprintf(fp, "VERDICT: OVclean FIXABLE_AS_STD — std path already "
                        "clean this rerun (prior fail may be flaky/stall).\n");
        } else if (r->ov.extra_clean) {
            fprintf(fp, "VERDICT: OVclean FIXABLE_WITH_MORE_EFFORT — "
                        "arrangement not pathological; product OVclean budget "
                        "insufficient for this seed.\n");
        } else {
            fprintf(fp, "VERDICT: OVclean ARRANGEMENT_HARD — residual persists "
                        "after extra effort; special local geometry / wall "
                        "jam likely, not mere RNG noise.\n");
        }
    } else {
        fprintf(fp, "VERDICT: UNKNOWN (arr22 missing)\n");
    }

    /* ---- Conclusion 2: arr23 fabric chain ---- */
    fprintf(fp, "\n============================================================\n");
    fprintf(fp, "CONCLUSION 2 — arr23 fabric -> EA -> E/nu\n");
    fprintf(fp, "============================================================\n");
    if (i19 >= 0 && rows[i19].elastic_ok) refs[nref++] = &rows[i19];
    if (i20 >= 0 && rows[i20].elastic_ok) refs[nref++] = &rows[i20];
    if (i21 >= 0 && rows[i21].elastic_ok) refs[nref++] = &rows[i21];
    r23 = (i23 >= 0 && rows[i23].elastic_ok) ? &rows[i23] : NULL;

    if (!r23 || nref < 2) {
        fprintf(fp, "VERDICT: INCONCLUSIVE (missing elastic data)\n");
    } else {
        /* median-ish mean of refs */
        E_med = nu_med = f_med = ea_med = 0.0;
        for (i = 0; i < nref; ++i) {
            E_med += refs[i]->E;
            nu_med += refs[i]->nu;
            f_med += refs[i]->fabric;
            ea_med += refs[i]->EA_ratio;
        }
        E_med /= (double)nref;
        nu_med /= (double)nref;
        f_med /= (double)nref;
        ea_med /= (double)nref;

        fprintf(fp, "refs(19/20/21 mean): fabric=%.4f EA_ratio=%.3f E=%.4e "
                    "nu=%.4f\n",
                f_med, ea_med, E_med, nu_med);
        fprintf(fp, "arr23:               fabric=%.4f EA_ratio=%.3f E=%.4e "
                    "nu=%.4f\n",
                r23->fabric, r23->EA_ratio, r23->E, r23->nu);
        fprintf(fp, "delta23-ref: dF=%+.4f dEA_r=%+.3f dE=%+.3e dnu=%+.4f\n",
                r23->fabric - f_med, r23->EA_ratio - ea_med, r23->E - E_med,
                r23->nu - nu_med);
        fprintf(fp, "arr23 Nb=%d Z=%.3f phi_int=%.4f (refs Nb~570-586)\n",
                r23->n_bond, r23->Z_int, r23->phi_int);
        fprintf(fp, "Fxx=%.4f Fyy=%.4f Fxy=%.4f\n", r23->Fxx, r23->Fyy,
                r23->Fxy);

        {
            int fabric_hi = (r23->fabric > f_med + 0.015);
            int ea_hi = (r23->EA_ratio > ea_med + 0.15);
            int E_hi = (r23->E > E_med * 1.10); /* >10% */
            int nu_out = (fabs(r23->nu - nu_med) > 0.02);
            fprintf(fp, "flags: fabric_hi=%d ea_hi=%d E_hi(>10%%)=%d "
                        "nu_out(>0.02)=%d\n",
                    fabric_hi, ea_hi, E_hi, nu_out);
            if (fabric_hi && ea_hi && E_hi) {
                fprintf(fp, "VERDICT: fabric OUTLIER EXPLAINS E (via EA "
                            "anisotropy). ");
                if (nu_out)
                    fprintf(fp, "nu also deviant — fabric/EA may contribute.\n");
                else
                    fprintf(fp, "nu NOT strongly deviant vs refs — fabric "
                                "outlier is mainly an E/stiffness-anisotropy "
                                "issue, not a nu spike.\n");
            } else if (fabric_hi && !E_hi && !nu_out) {
                fprintf(fp, "VERDICT: fabric OUTLIER does NOT explain "
                            "downstream E/nu (macro metrics stay in band). "
                            "Do NOT relax fabric gate solely on this; treat "
                            "as topology flag, not proof of macro failure.\n");
            } else if (fabric_hi && E_hi && !ea_hi) {
                fprintf(fp, "VERDICT: E high with fabric high but EA_ratio "
                            "not elevated — fabric alone is INCOMPLETE "
                            "explanation; other stiffness channels matter.\n");
            } else {
                fprintf(fp, "VERDICT: MIXED — inspect compare_table.csv; "
                            "no single clean fabric->macro chain.\n");
            }
        }
        fprintf(fp, "NOTE: fabric gate NOT relaxed this round.\n");
    }

    fprintf(fp, "\nGO_lock_kn_ks: NO\nGO_T2_Ft: HOLD\n");
    fclose(fp);
}

int main(void)
{
    double *master = NULL;
    int n_master = 0, i;
    Row rows[N_ARR];
    FILE *ovfp;

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    printf("[OUT] BUILD_STAMP=pack_repro_v2_outlier_20260826\n");

    if (build_master(&master, &n_master) != 0) return 1;
    ovfp = fopen(OUT_DIR "/ovclean/stage_log.csv", "w");
    if (ovfp)
        fprintf(ovfp, "arr,stage,rc,ov_h,n_ov,sweeps_or_steps\n");

    for (i = 0; i < N_ARR; ++i)
        run_one(g_arr[i], master, n_master, &rows[i], ovfp);

    if (ovfp) fclose(ovfp);
    write_conclusions(rows);
    printf("[OUT] wrote %s/report/conclusions.txt\n", OUT_DIR);
    free(master);
    return 0;
}
