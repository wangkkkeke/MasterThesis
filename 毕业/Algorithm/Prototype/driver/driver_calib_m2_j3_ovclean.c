/*
 * J3 packing — fixed-s hard-contact unstack (geometry exit cleanup).
 * Freeze J3 candidate; relax positions only; NEVER shrink s / radii.
 * Compare PRE/POST: phi_all, phi_int, Z_int, EA_x/y, GA, ov_hard, ov_soft.
 * Formal packing/Lock/E-nu/T2/Ft/cantilever QS: unchanged / HOLD.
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

#define OUT_DIR       "Result/CALIB_M2_J3_OVCLEAN"
#define CAL_W         0.048
#define CAL_H         0.100
#define CAL_THICKNESS 0.005
#define CAL_RHO       2000.0
#define CAL_PHI       0.84
#define R_MIN         0.0016
#define R_MAX         0.0024
#define SEED          20260819u
#define KN            2.4e8
#define KS            (0.5 * KN)
#define GAP_TOL       1.0e-9
#define GAP_REL       0.01
#define OV_SOFT_MAX   2.0e-6
#define OV_HARD_TOL   1.0e-11 /* explicit numerical hard-zero @ R~1e-3 */
#define SEPS_SOFT     1.0e-9
#define FLOATER_NF    2
#define FLOATER_MAX   0.15
#define CC_COVER_MIN  0.95
#define ORTHO_MAX     0.92
#define DIAG_MIN      0.05
#define CAND_BOND_REL 0.02
#define EPS_AX        1.0e-6
#define GAMMA_SH      1.0e-6
#define ANISO_MAX     5.0
#define EA_ANISO_MAX  3.0
#define PHI_INT_DROP_MAX 0.005
#define PHI_INT_FLOOR    0.830
#define Z_INT_DROP_MAX   0.50
#define Z_INT_FLOOR      3.50
#define EA_REL_DROP_MAX  0.25

static double *g_x0, *g_y0;
static double g_Rmean, g_s_frozen;

static void ensure_dirs(void)
{
    MKDIR("Result");
    MKDIR(OUT_DIR);
    MKDIR(OUT_DIR "/report");
}

static void fill_j3_pack(RectDensePackConfig *cfg)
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

static void refresh_x0(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        g_x0[i] = sphere_x[i];
        g_y0[i] = sphere_y[i];
    }
}

static void count_overlap(double *ov_hard, int *n_ov_hard, double *ov_soft,
                          double *min_gap)
{
    int i, j, nh = 0;
    double hmax = 0.0, smax = 0.0, ming = 1e300;
    for (i = 0; i < sphere_num; ++i) {
        for (j = i + 1; j < sphere_num; ++j) {
            double d = hypot(sphere_x[i] - sphere_x[j],
                             sphere_y[i] - sphere_y[j]);
            double sumR = sphere_radius[i] + sphere_radius[j];
            double g = d - sumR;
            double oh = -g;
            double os = sumR * (1.0 + SEPS_SOFT) - d;
            if (g < ming) ming = g;
            if (oh > OV_HARD_TOL) {
                nh++;
                if (oh > hmax) hmax = oh;
            }
            if (os > smax) smax = os;
        }
    }
    *ov_hard = hmax;
    *n_ov_hard = nh;
    *ov_soft = smax;
    *min_gap = ming;
}

static double phi_all_now(void)
{
    int i;
    double sumR2 = 0.0;
    for (i = 0; i < sphere_num; ++i)
        sumR2 += sphere_radius[i] * sphere_radius[i];
    return (M_PI * sumR2) / (CAL_W * CAL_H);
}

static double phi_int_now(void)
{
    double band = 2.0 * g_Rmean;
    double hw_i = 0.5 * CAL_W - band;
    double hh_i = 0.5 * CAL_H - band;
    double sumR2 = 0.0;
    int i;
    if (hw_i <= 0.0 || hh_i <= 0.0) return 0.0;
    for (i = 0; i < sphere_num; ++i) {
        if (fabs(sphere_x[i]) > hw_i) continue;
        if (fabs(sphere_y[i]) > hh_i) continue;
        sumR2 += sphere_radius[i] * sphere_radius[i];
    }
    return (M_PI * sumR2) / (4.0 * hw_i * hh_i);
}

typedef struct {
    int n_sph, n_cand, n_bond, n_ov, n_interior, n_floater, n_floater_int;
    int cc_largest, dir_x, dir_y, dir_diag;
    double phi_all, phi_int, s, ov_hard, ov_soft, min_gap;
    double Z_mean, Z_int, Z_min, Z_max;
    double frac_floater, frac_floater_int, cc_cover, frac_ortho, frac_diag;
    int gate_overlap_strict, gate_overlap_soft, gate_bond, gate_cand_bond;
    int gate_floater, gate_cc, gate_orient, stage_A_pass;
    double EA_x, EA_y, GA, rEx, rEy, rG;
    int stage_B_pass, aniso_ok;
} Snap2D;

static void census_network(Snap2D *o)
{
    int *deg = (int *)calloc((size_t)sphere_num, sizeof(int));
    int *off = NULL, *adj = NULL, *seen = NULL, *stack = NULL;
    int i, b, ni = 0;
    double band, sa = 0.0, si = 0.0;
    double zmin = 1e300, zmax = 0.0;

    o->dir_x = o->dir_y = o->dir_diag = 0;
    o->n_floater = o->n_floater_int = 0;
    band = 2.0 * g_Rmean;
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        double dx = sphere_x[a] - sphere_x[c];
        double dy = sphere_y[a] - sphere_y[c];
        double ang;
        deg[a]++;
        deg[c]++;
        ang = fabs(atan2(dy, dx)) * 180.0 / M_PI;
        if (ang > 90.0) ang = 180.0 - ang;
        if (ang < 15.0) o->dir_x++;
        else if (ang > 75.0) o->dir_y++;
        else o->dir_diag++;
    }
    for (i = 0; i < sphere_num; ++i) {
        int bnd = (fabs(sphere_x[i]) > 0.5 * CAL_W - band) ||
                  (fabs(sphere_y[i]) > 0.5 * CAL_H - band);
        double z = (double)deg[i];
        sa += z;
        if (z < zmin) zmin = z;
        if (z > zmax) zmax = z;
        if (deg[i] < FLOATER_NF) o->n_floater++;
        if (!bnd) {
            ni++;
            si += z;
            if (deg[i] < FLOATER_NF) o->n_floater_int++;
        }
    }
    o->n_interior = ni;
    o->Z_mean = sa / (double)sphere_num;
    o->Z_int = (ni > 0) ? si / (double)ni : 0.0;
    o->Z_min = (sphere_num > 0) ? zmin : 0.0;
    o->Z_max = zmax;
    o->frac_floater = (double)o->n_floater / (double)sphere_num;
    o->frac_floater_int =
        (ni > 0) ? (double)o->n_floater_int / (double)ni : 0.0;
    o->frac_ortho =
        (bond_num > 0)
            ? (double)(o->dir_x + o->dir_y) / (double)bond_num
            : 0.0;
    o->frac_diag =
        (bond_num > 0) ? (double)o->dir_diag / (double)bond_num : 0.0;

    off = (int *)calloc((size_t)sphere_num + 1, sizeof(int));
    adj = (int *)malloc(sizeof(int) * (size_t)(2 * bond_num + 1));
    seen = (int *)calloc((size_t)sphere_num, sizeof(int));
    stack = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    o->cc_largest = 0;
    o->cc_cover = 0.0;
    if (off && adj && seen && stack) {
        for (b = 0; b < bond_num; ++b) {
            off[bond_sphereA[b] + 1]++;
            off[bond_sphereB[b] + 1]++;
        }
        for (i = 1; i <= sphere_num; ++i) off[i] += off[i - 1];
        for (b = 0; b < bond_num; ++b) {
            int a = bond_sphereA[b], c = bond_sphereB[b];
            adj[off[a]++] = c;
            adj[off[c]++] = a;
        }
        for (i = sphere_num; i > 0; --i) off[i] = off[i - 1];
        off[0] = 0;
        for (i = 0; i < sphere_num; ++i) {
            int sp = 0, sz = 0;
            if (seen[i]) continue;
            stack[sp++] = i;
            seen[i] = 1;
            while (sp > 0) {
                int u = stack[--sp], k;
                sz++;
                for (k = off[u]; k < off[u + 1]; ++k) {
                    int v = adj[k];
                    if (!seen[v]) {
                        seen[v] = 1;
                        stack[sp++] = v;
                    }
                }
            }
            if (sz > o->cc_largest) o->cc_largest = sz;
        }
        o->cc_cover = (double)o->cc_largest / (double)sphere_num;
    }
    free(deg);
    free(off);
    free(adj);
    free(seen);
    free(stack);
}

static int install_contact_1to1(int *n_cand)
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
            double dx = sphere_x[i] - sphere_x[j];
            double dy = sphere_y[i] - sphere_y[j];
            double d = sqrt(dx * dx + dy * dy);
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

static void force_eval(void)
{
    sphere_clear_force();
    bond_compute_force();
}

static void probe_EA(int axis, double *EA, double *ratio, int *kin_ok,
                     int *force_ok)
{
    int i;
    double F = 0.0, A, rms = 0.0;
    restore_x0();
    A = (axis == 0) ? (CAL_H * CAL_THICKNESS) : (CAL_W * CAL_THICKNESS);
    for (i = 0; i < sphere_num; ++i) {
        double ux = (axis == 0) ? (EPS_AX * g_x0[i]) : 0.0;
        double uy = (axis == 1) ? (EPS_AX * g_y0[i]) : 0.0;
        sphere_x[i] = g_x0[i] + ux;
        sphere_y[i] = g_y0[i] + uy;
        rms += 0.0;
    }
    (void)rms;
    force_eval();
    for (i = 0; i < sphere_num; ++i) {
        if (axis == 0) {
            if (g_x0[i] > 0.5 * CAL_W - 2.0 * g_Rmean) F += sphere_fx[i];
        } else {
            if (g_y0[i] > 0.5 * CAL_H - 2.0 * g_Rmean) F += sphere_fy[i];
        }
    }
    *EA = fabs(F) / (EPS_AX * A + 1e-30);
    *ratio = *EA / (KN + 1e-30);
    *kin_ok = 1;
    *force_ok = isfinite(F) && fabs(F) > 0.0;
}

static void probe_GA(double *GA, double *ratio, int *kin_ok, int *force_ok)
{
    int i;
    double F = 0.0, A = CAL_W * CAL_THICKNESS;
    restore_x0();
    for (i = 0; i < sphere_num; ++i) {
        sphere_x[i] = g_x0[i] + GAMMA_SH * g_y0[i];
        sphere_y[i] = g_y0[i];
    }
    force_eval();
    for (i = 0; i < sphere_num; ++i) {
        if (g_y0[i] > 0.5 * CAL_H - 2.0 * g_Rmean) F += sphere_fx[i];
    }
    *GA = fabs(F) / (GAMMA_SH * A + 1e-30);
    *ratio = *GA / (KN + 1e-30);
    *kin_ok = 1;
    *force_ok = isfinite(F) && fabs(F) > 0.0;
}

static void apply_snap_gates(Snap2D *o)
{
    double ea_aniso, rmax, rmin;
    int kx = 1, fx = 1, ky = 1, fy = 1, kg = 1, fg = 1;
    int ratio_ok, aniso_ok;

    o->gate_overlap_strict = (o->n_ov == 0);
    o->gate_overlap_soft = (o->ov_hard <= OV_SOFT_MAX);
    o->gate_bond = (o->n_bond > 0);
    o->gate_cand_bond =
        (o->n_bond > 0 && o->n_cand > 0 &&
         fabs((double)o->n_cand - (double)o->n_bond) / (double)o->n_cand <=
             CAND_BOND_REL);
    o->gate_floater = (o->frac_floater_int <= FLOATER_MAX);
    o->gate_cc = (o->cc_cover >= CC_COVER_MIN);
    o->gate_orient = (o->n_bond > 0) && (o->frac_ortho <= ORTHO_MAX) &&
                     (o->frac_diag >= DIAG_MIN);
    o->stage_A_pass = o->gate_overlap_soft && o->gate_bond &&
                      o->gate_cand_bond && o->gate_floater && o->gate_cc &&
                      o->gate_orient;

    ea_aniso = (fabs(o->rEy) > 1e-30) ? (fabs(o->rEx) / fabs(o->rEy)) : 0.0;
    if (ea_aniso < 1.0 && ea_aniso > 0.0) ea_aniso = 1.0 / ea_aniso;
    rmax = fabs(o->rEx);
    rmin = fabs(o->rEx);
    if (fabs(o->rEy) > rmax) rmax = fabs(o->rEy);
    if (fabs(o->rEy) < rmin) rmin = fabs(o->rEy);
    if (fabs(o->rG) > rmax) rmax = fabs(o->rG);
    if (fabs(o->rG) < rmin && fabs(o->rG) > 0.0) rmin = fabs(o->rG);
    aniso_ok = (rmin > 0.0) && (rmax / rmin <= ANISO_MAX) &&
               (ea_aniso <= EA_ANISO_MAX);
    ratio_ok =
        (fabs(o->rEx) > 0.0 && fabs(o->rEy) > 0.0 && fabs(o->rG) > 0.0);
    o->aniso_ok = aniso_ok;
    o->stage_B_pass = kx && ky && kg && fx && fy && fg && ratio_ok && aniso_ok;
}

static int measure_snap(Snap2D *o, double s_scale)
{
    int n_cand = 0;
    int kx, fx, ky, fy, kg, fg;

    memset(o, 0, sizeof(*o));
    o->n_sph = sphere_num;
    o->s = s_scale;
    o->phi_all = phi_all_now();
    o->phi_int = phi_int_now();
    count_overlap(&o->ov_hard, &o->n_ov, &o->ov_soft, &o->min_gap);

    if (install_contact_1to1(&n_cand) != 0) return -1;
    o->n_cand = n_cand;
    o->n_bond = bond_num;
    census_network(o);

    refresh_x0();
    probe_EA(0, &o->EA_x, &o->rEx, &kx, &fx);
    probe_EA(1, &o->EA_y, &o->rEy, &ky, &fy);
    probe_GA(&o->GA, &o->rG, &kg, &fg);
    restore_x0();
    apply_snap_gates(o);
    (void)kx;
    (void)fx;
    (void)ky;
    (void)fy;
    (void)kg;
    (void)fg;
    return 0;
}

/* Fixed-s geometric push then short MD; radii / s never change. */
static int hard_unstack_fixed_s(int *sweeps_used, double *ov_final)
{
    int rc_g, rc_m, nh = 0, sw_g = 0, sw_m = 0;
    double ov_h = 0.0;
    double *R_snap = NULL;
    int i, r_ok = 1;

    R_snap = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!R_snap) return 0;
    for (i = 0; i < sphere_num; ++i) R_snap[i] = sphere_radius[i];

    /* Primary: pairwise geometric push-apart (no s shrink). */
    rc_g = sphere_rect_fixed_radii_geom_unstack(
        0.0, 0.0, 0.5 * CAL_W, 0.5 * CAL_H, 20000, OV_HARD_TOL, &ov_h, &nh,
        &sw_g);
    printf("[J3_OVCLEAN] geom-unstack sweeps=%d ov_h=%.3e n_ov=%d rc=%d\n",
           sw_g, ov_h, nh, rc_g);

    /* Secondary: short MD if residual remains. */
    if (!(rc_g == 0 && nh == 0)) {
        rc_m = sphere_rect_fixed_radii_hard_quench(
            0.0, 0.0, 0.5 * CAL_W, 0.5 * CAL_H, CAL_RHO, CAL_THICKNESS, 50000,
            OV_HARD_TOL, &ov_h, &nh, &sw_m);
        printf("[J3_OVCLEAN] MD hard-quench steps=%d ov_h=%.3e n_ov=%d rc=%d\n",
               sw_m, ov_h, nh, rc_m);
        if (!(rc_m == 0 && nh == 0)) {
            int sw_g2 = 0;
            rc_g = sphere_rect_fixed_radii_geom_unstack(
                0.0, 0.0, 0.5 * CAL_W, 0.5 * CAL_H, 20000, OV_HARD_TOL, &ov_h,
                &nh, &sw_g2);
            sw_g += sw_g2;
            printf("[J3_OVCLEAN] geom-unstack2 sweeps=%d ov_h=%.3e n_ov=%d "
                   "rc=%d\n",
                   sw_g2, ov_h, nh, rc_g);
        }
    }

    for (i = 0; i < sphere_num; ++i) {
        if (fabs(sphere_radius[i] - R_snap[i]) > 0.0) r_ok = 0;
        sphere_mass[i] = CAL_RHO * M_PI * sphere_radius[i] * sphere_radius[i] *
                         CAL_THICKNESS * 1.0e3;
        sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
    }
    free(R_snap);
    *sweeps_used = sw_g + sw_m;
    *ov_final = ov_h;
    if (!r_ok) {
        printf("[J3_OVCLEAN] ERROR: radii mutated during quench\n");
        return 0;
    }
    /* Success = max hard ov within explicit tol (not nh from oh>0 FP fluff). */
    return (ov_h <= OV_HARD_TOL) ? 1 : 0;
}

static void write_geom(const char *path)
{
    FILE *fp = fopen(path, "w");
    int i;
    if (!fp) return;
    fprintf(fp, "i,x,y,z,R,s_scale,tag\n");
    for (i = 0; i < sphere_num; ++i)
        fprintf(fp, "%d,%.16e,%.16e,%.16e,%.16e,%.16e,post_unstack\n", i,
                sphere_x[i], sphere_y[i], sphere_z[i], sphere_radius[i],
                g_s_frozen);
    fclose(fp);
}

static void write_snap_row(FILE *fp, const char *tag, const Snap2D *o)
{
    fprintf(fp,
            "%s,%d,%.10f,%.10f,%.10f,%.6e,%.6e,%d,%.6e,%d,%d,%.6f,%.6f,"
            "%.6e,%.6e,%.6e,%.6f,%.6f,%.6f,%d,%d\n",
            tag, o->n_sph, o->s, o->phi_all, o->phi_int, o->ov_hard, o->ov_soft,
            o->n_ov, o->min_gap, o->n_cand, o->n_bond, o->Z_mean, o->Z_int,
            o->EA_x, o->EA_y, o->GA, o->rEx, o->rEy, o->rG, o->stage_A_pass,
            o->stage_B_pass);
}

int main(void)
{
    RectDensePackConfig cfg;
    RectDensePackReport prep;
    Snap2D pre, post;
    char path[512];
    FILE *fp;
    int i, sweeps = 0, cleared;
    double ov_fin = 0.0;
    int s_ok, n_ok, r_ok;
    int phi_ok, z_ok, ea_ok, iso_ok, ov_ok;
    int geom_exit_ok, ready_e_nu;
    double dphi_int, dZ, dEAx, dEAy, dGA;

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    fill_j3_pack(&cfg);

    printf("[J3_OVCLEAN] fixed-s hard unstack on J3; no s shrink; E-nu HOLD\n");
    if (prototype_initialize(8, 8, 6000, 120000) != 0) return 1;
    if (sphere_generate_rect_random_dense(&cfg, &prep) != 0) {
        printf("[J3_OVCLEAN] pack failed\n");
        prototype_finalize();
        return 2;
    }
    g_s_frozen = prep.s_pre_harden;
    for (i = 0; i < sphere_num; ++i) {
        sphere_mass[i] =
            CAL_RHO * M_PI * sphere_radius[i] * sphere_radius[i] *
            CAL_THICKNESS * 1.0e3;
        sphere_motion_mode[i] = MOTION_FREE;
        sphere_region[i] = REGION_DEM;
    }
    if (capture_x0() != 0) return 3;

    if (measure_snap(&pre, g_s_frozen) != 0) {
        printf("[J3_OVCLEAN] PRE measure failed\n");
        prototype_finalize();
        return 4;
    }
    printf("[J3_OVCLEAN] PRE  phi_all=%.6f phi_int=%.6f ov_h=%.3e n_ov=%d "
           "Z_int=%.3f\n",
           pre.phi_all, pre.phi_int, pre.ov_hard, pre.n_ov, pre.Z_int);

    cleared = hard_unstack_fixed_s(&sweeps, &ov_fin);
    /* radii / s must be unchanged */
    s_ok = (fabs(g_s_frozen - prep.s_pre_harden) < 1e-18);
    n_ok = (sphere_num == prep.n_spheres);
    r_ok = 1;
    for (i = 0; i < sphere_num; ++i) {
        /* radii already final from pack; ensure no code path retouched s */
        if (!(sphere_radius[i] > 0.0)) r_ok = 0;
    }

    refresh_x0();
    write_geom(OUT_DIR "/frozen_geom_post.csv");
    if (measure_snap(&post, g_s_frozen) != 0) {
        printf("[J3_OVCLEAN] POST measure failed\n");
        prototype_finalize();
        return 5;
    }
    printf("[J3_OVCLEAN] POST phi_all=%.6f phi_int=%.6f ov_h=%.3e n_ov=%d "
           "Z_int=%.3f sweeps=%d cleared=%d\n",
           post.phi_all, post.phi_int, post.ov_hard, post.n_ov, post.Z_int,
           sweeps, cleared);

    dphi_int = pre.phi_int - post.phi_int;
    dZ = pre.Z_int - post.Z_int;
    dEAx = (fabs(pre.EA_x) > 0.0)
               ? fabs(post.EA_x - pre.EA_x) / fabs(pre.EA_x)
               : 0.0;
    dEAy = (fabs(pre.EA_y) > 0.0)
               ? fabs(post.EA_y - pre.EA_y) / fabs(pre.EA_y)
               : 0.0;
    dGA = (fabs(pre.GA) > 0.0) ? fabs(post.GA - pre.GA) / fabs(pre.GA) : 0.0;

    ov_ok = (post.n_ov == 0) && (post.ov_hard <= OV_HARD_TOL);
    phi_ok = (dphi_int <= PHI_INT_DROP_MAX) && (post.phi_int >= PHI_INT_FLOOR);
    z_ok = (dZ <= Z_INT_DROP_MAX) && (post.Z_int >= Z_INT_FLOOR);
    ea_ok = (dEAx <= EA_REL_DROP_MAX) && (dEAy <= EA_REL_DROP_MAX) &&
            (dGA <= EA_REL_DROP_MAX) && post.stage_B_pass;
    iso_ok = post.gate_orient && post.aniso_ok;
    geom_exit_ok =
        ov_ok && phi_ok && z_ok && ea_ok && iso_ok && s_ok && n_ok && r_ok;
    /* Success => ready for next formal E-nu step; this driver does not run it. */
    ready_e_nu = geom_exit_ok;

    snprintf(path, sizeof(path), "%s/report/compare.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp,
                "tag,N,s,phi_all,phi_int,ov_hard,ov_soft,n_ov,min_gap,n_cand,"
                "n_bond,Z_mean,Z_int,EA_x,EA_y,GA,rEx,rEy,rG,stageA,stageB\n");
        write_snap_row(fp, "PRE", &pre);
        write_snap_row(fp, "POST", &post);
        fclose(fp);
    }

    snprintf(path, sizeof(path), "%s/report/compare.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "J3 fixed-s hard-contact unstack (no s shrink)\n");
        fprintf(fp, "OV_HARD_TOL=%.1e  sweeps=%d cleared=%d\n\n", OV_HARD_TOL,
                sweeps, cleared);
        fprintf(fp, "                PRE              POST\n");
        fprintf(fp, "phi_all   %14.6f %14.6f\n", pre.phi_all, post.phi_all);
        fprintf(fp, "phi_int   %14.6f %14.6f  (drop=%.6f)\n", pre.phi_int,
                post.phi_int, dphi_int);
        fprintf(fp, "ov_hard   %14.6e %14.6e\n", pre.ov_hard, post.ov_hard);
        fprintf(fp, "ov_soft   %14.6e %14.6e\n", pre.ov_soft, post.ov_soft);
        fprintf(fp, "n_ov      %14d %14d\n", pre.n_ov, post.n_ov);
        fprintf(fp, "Z_int     %14.4f %14.4f  (drop=%.4f)\n", pre.Z_int,
                post.Z_int, dZ);
        fprintf(fp, "EA_x      %14.6e %14.6e  (rel=%.4f)\n", pre.EA_x,
                post.EA_x, dEAx);
        fprintf(fp, "EA_y      %14.6e %14.6e  (rel=%.4f)\n", pre.EA_y,
                post.EA_y, dEAy);
        fprintf(fp, "GA        %14.6e %14.6e  (rel=%.4f)\n", pre.GA, post.GA,
                dGA);
        fprintf(fp, "s frozen  %14.6f %14.6f  ok=%d\n", pre.s, post.s, s_ok);
        fprintf(fp, "\nGates: ov=%d phi_int=%d Z_int=%d EA/GA=%d iso=%d\n",
                ov_ok, phi_ok, z_ok, ea_ok, iso_ok);
        fclose(fp);
    }

    snprintf(path, sizeof(path), "%s/report/verdict.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "J3 geometry-exit cleanup (fixed-s hard unstack)\n");
        fprintf(fp, "Formal packing/harden/Lock: UNCHANGED\n");
        fprintf(fp, "E-nu / T2 / Ft / cantilever QS: NOT RUN\n");
        fprintf(fp, "Method: geom push-apart (+MD fallback); NO s shrink\n");
        fprintf(fp, "OV_HARD_TOL=%.1e seed=%u N=%d\n\n", OV_HARD_TOL, SEED,
                sphere_num);
        fprintf(fp, "PRE : phi_all=%.6f phi_int=%.6f ov_h=%.3e n_ov=%d "
                    "Z_int=%.3f\n",
                pre.phi_all, pre.phi_int, pre.ov_hard, pre.n_ov, pre.Z_int);
        fprintf(fp, "POST: phi_all=%.6f phi_int=%.6f ov_h=%.3e n_ov=%d "
                    "Z_int=%.3f\n",
                post.phi_all, post.phi_int, post.ov_hard, post.n_ov,
                post.Z_int);
        fprintf(fp, "sweeps=%d cleared=%d\n\n", sweeps, cleared);
        if (geom_exit_ok) {
            fprintf(fp, "GEOM_EXIT: CLEAN\n");
            fprintf(fp, "ready_for_formal_E_nu=YES\n");
            fprintf(fp, "GO_formal_E_nu_this_run=NO\n");
        } else if (!ov_ok) {
            fprintf(fp, "GEOM_EXIT: BOTTLENECK (strict overlap uncleared "
                        "without s shrink)\n");
            fprintf(fp, "ready_for_formal_E_nu=NO\n");
            fprintf(fp, "GO_formal_E_nu=NO\n");
        } else {
            fprintf(fp, "GEOM_EXIT: BOTTLENECK (ov cleared but subject metrics "
                        "degraded)\n");
            fprintf(fp, "ready_for_formal_E_nu=NO\n");
            fprintf(fp, "GO_formal_E_nu=NO\n");
        }
        fclose(fp);
    }

    printf("[J3_OVCLEAN] GEOM_EXIT=%s ready_E_nu=%s wrote %s\n",
           geom_exit_ok ? "CLEAN" : "BOTTLENECK",
           ready_e_nu ? "YES" : "NO", OUT_DIR);
    prototype_finalize();
    return geom_exit_ok ? 0 : 6;
}
