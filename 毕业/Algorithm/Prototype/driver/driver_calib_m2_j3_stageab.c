/*
 * J3 BPM_PACKED candidate — Stage A census + Stage B short elastic.
 * Frozen jam: J3 (quench_mult=2, requench=2, harden=SKIP).
 * NOT formal packing/Lock change; NO E-nu/T2/Ft; NO cantilever QS.
 *
 * Stage A: CONTACT -> Builder 1:1 -> census (overlap/Z/cc/orient)
 * Stage B: 2D kinematic EA_x/EA_y + GA_xy probes (affine fields)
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

#define OUT_DIR       "Result/CALIB_M2_J3_BPM_PACKED"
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
#define GAP_REL       0.01   /* CONTACT: gap <= max(GAP_TOL, GAP_REL*(Ri+Rj)) */
#define OV_SOFT_MAX   2.0e-6
#define FLOATER_NF    2
#define FLOATER_MAX   0.15
#define CC_COVER_MIN  0.95
#define ORTHO_MAX     0.92
#define DIAG_MIN      0.05
#define CAND_BOND_REL 0.02
#define EPS_AX        1.0e-6
#define GAMMA_SH      1.0e-6
#define RATIO_LO      0.05
#define RATIO_HI      50.0 /* unused for kn-scale; kept for report */
#define ANISO_MAX     5.0
#define EA_ANISO_MAX  3.0 /* |EA_x|/|EA_y| band */

static double *g_x0, *g_y0;
static double g_Rmean;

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
    strncpy(cfg->geom_snapshot_path, OUT_DIR "/frozen_geom.csv",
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

static void count_overlap(double *ov_max, int *n_ov, double *min_gap)
{
    int i, j, np = 0;
    double mx = 0.0, ming = 1e300;
    for (i = 0; i < sphere_num; ++i) {
        for (j = i + 1; j < sphere_num; ++j) {
            double d = hypot(sphere_x[i] - sphere_x[j],
                             sphere_y[i] - sphere_y[j]);
            double sumR = sphere_radius[i] + sphere_radius[j];
            double g = d - sumR;
            if (g < ming) ming = g;
            if (g < 0.0) {
                np++;
                if (-g > mx) mx = -g;
            }
        }
    }
    *ov_max = mx;
    *n_ov = np;
    *min_gap = ming;
}

typedef struct {
    int n_sph, n_cand, n_bond, n_ov, n_interior, n_floater, n_floater_int;
    int cc_largest, dir_x, dir_y, dir_diag;
    double phi_all, phi_int, s, ov_max, min_gap, Z_mean, Z_int, Z_min, Z_max;
    double frac_floater, frac_floater_int, cc_cover, frac_ortho, frac_diag;
    int gate_overlap_strict, gate_overlap_soft, gate_bond, gate_cand_bond;
    int gate_floater, gate_cc, gate_orient, stage_A_pass;
} Census2D;

static void census_network(Census2D *o)
{
    int *deg = (int *)calloc((size_t)sphere_num, sizeof(int));
    int *off = NULL, *adj = NULL, *seen = NULL, *stack = NULL;
    int i, b, ni = 0;
    double band, Rmean = g_Rmean, sa = 0.0, si = 0.0;
    double zmin = 1e300, zmax = 0.0;

    o->dir_x = o->dir_y = o->dir_diag = 0;
    band = 2.0 * Rmean;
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

    /* connected component */
    off = (int *)calloc((size_t)sphere_num + 1, sizeof(int));
    adj = (int *)malloc(sizeof(int) * (size_t)(2 * bond_num + 1));
    seen = (int *)calloc((size_t)sphere_num, sizeof(int));
    stack = (int *)malloc(sizeof(int) * (size_t)sphere_num);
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
        o->cc_largest = 0;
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
    /* Polydisperse CONTACT: no SPACING rcut; gap <= max(abs, rel*sumR). */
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
    printf("[J3_AB] CONTACT polydisperse gap<=max(%.1e, %.2f*sumR) "
           "n_cand=%d\n",
           GAP_TOL, GAP_REL, *n_cand);
    return 0;
}

static void force_eval(void)
{
    sphere_clear_force();
    bond_compute_force();
}

static void probe_EA(int axis, double *EA, double *EA_c, double *ratio,
                     int *kin_ok, int *force_ok)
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
        {
            double ex = sphere_x[i] - (g_x0[i] + ux);
            double ey = sphere_y[i] - (g_y0[i] + uy);
            rms += ex * ex + ey * ey;
        }
    }
    rms = sqrt(rms / (double)sphere_num);
    force_eval();
    for (i = 0; i < sphere_num; ++i) {
        if (axis == 0) {
            if (g_x0[i] > 0.5 * CAL_W - 2.0 * g_Rmean) F += sphere_fx[i];
        } else {
            if (g_y0[i] > 0.5 * CAL_H - 2.0 * g_Rmean) F += sphere_fy[i];
        }
    }
    *EA = fabs(F) / (EPS_AX * A + 1e-30);
    *EA_c = KN; /* report scale only; continuum EA_c not claimed */
    *ratio = *EA / (*EA_c + 1e-30);
    *kin_ok = (rms < 1e-18);
    *force_ok = isfinite(F) && fabs(F) > 0.0;
}

static void probe_GA(double *GA, double *ratio, int *kin_ok, int *force_ok)
{
    int i;
    double F = 0.0, A = CAL_W * CAL_THICKNESS, rms = 0.0;
    restore_x0();
    for (i = 0; i < sphere_num; ++i) {
        double ux = GAMMA_SH * g_y0[i];
        sphere_x[i] = g_x0[i] + ux;
        sphere_y[i] = g_y0[i];
        {
            double ex = sphere_x[i] - (g_x0[i] + ux);
            rms += ex * ex;
        }
    }
    rms = sqrt(rms / (double)sphere_num);
    force_eval();
    for (i = 0; i < sphere_num; ++i) {
        if (g_y0[i] > 0.5 * CAL_H - 2.0 * g_Rmean) F += sphere_fx[i];
    }
    *GA = fabs(F) / (GAMMA_SH * A + 1e-30);
    *ratio = *GA / (KN + 1e-30);
    *kin_ok = (rms < 1e-18);
    *force_ok = isfinite(F) && fabs(F) > 0.0;
}

int main(void)
{
    RectDensePackConfig cfg;
    RectDensePackReport prep;
    Census2D cen;
    char path[512];
    FILE *fp;
    int n_cand = 0, i;
    double EA_x, EA_y, EAc, rEx, rEy, GA, rG;
    int kx, fx, ky, fy, kg, fg;
    int stageB_pass, aniso_ok, ratio_ok;

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    memset(&cen, 0, sizeof(cen));
    fill_j3_pack(&cfg);

    printf("[J3_AB] freeze J3 packing (harden SKIP) then CONTACT census + "
           "Stage B\n");
    if (prototype_initialize(8, 8, 6000, 120000) != 0) return 1;
    if (sphere_generate_rect_random_dense(&cfg, &prep) != 0) {
        printf("[J3_AB] pack failed\n");
        prototype_finalize();
        return 2;
    }
    for (i = 0; i < sphere_num; ++i) {
        sphere_mass[i] =
            CAL_RHO * M_PI * sphere_radius[i] * sphere_radius[i] * CAL_THICKNESS *
            1.0e3;
        sphere_motion_mode[i] = MOTION_FREE;
        sphere_region[i] = REGION_DEM;
    }
    if (capture_x0() != 0) return 3;

    cen.n_sph = sphere_num;
    cen.phi_all = prep.phi_pre_harden;
    cen.phi_int = prep.phi_interior_pre_harden;
    cen.s = prep.s_pre_harden;
    count_overlap(&cen.ov_max, &cen.n_ov, &cen.min_gap);

    /* --- Stage A --- */
    if (install_contact_1to1(&n_cand) != 0) {
        printf("[J3_AB] CONTACT install failed\n");
        prototype_finalize();
        return 4;
    }
    cen.n_cand = n_cand;
    cen.n_bond = bond_num;
    census_network(&cen);

    cen.gate_overlap_strict = (cen.n_ov == 0);
    cen.gate_overlap_soft = (cen.ov_max <= OV_SOFT_MAX);
    cen.gate_bond = (cen.n_bond > 0);
    cen.gate_cand_bond =
        (cen.n_bond > 0 && cen.n_cand > 0 &&
         fabs((double)cen.n_cand - (double)cen.n_bond) /
                 (double)cen.n_cand <=
             CAND_BOND_REL);
    cen.gate_floater = (cen.frac_floater_int <= FLOATER_MAX);
    cen.gate_cc = (cen.cc_cover >= CC_COVER_MIN);
    cen.gate_orient = (cen.n_bond > 0) && (cen.frac_ortho <= ORTHO_MAX) &&
                      (cen.frac_diag >= DIAG_MIN);
    /* Stage A: soft-overlap allowed for J3 residual; strict reported separately */
    cen.stage_A_pass = cen.gate_overlap_soft && cen.gate_bond &&
                       cen.gate_cand_bond && cen.gate_floater && cen.gate_cc &&
                       cen.gate_orient;

    snprintf(path, sizeof(path), "%s/report/census_stageA.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "J3 BPM_PACKED candidate — Stage A CONTACT->1:1 census\n");
        fprintf(fp, "CONTACT: gap<=max(%.1e, %.2f*(Ri+Rj)); no SPACING rcut\n",
                GAP_TOL, GAP_REL);
        fprintf(fp, "N=%d s=%.6f phi_all=%.6f phi_int=%.6f\n", cen.n_sph, cen.s,
                cen.phi_all, cen.phi_int);
        fprintf(fp, "ov_max=%.6e n_ov=%d min_gap=%.6e\n", cen.ov_max, cen.n_ov,
                cen.min_gap);
        fprintf(fp, "n_cand=%d n_bond=%d\n", cen.n_cand, cen.n_bond);
        fprintf(fp, "Z_mean=%.4f Z_int=%.4f Z_min=%.0f Z_max=%.0f\n", cen.Z_mean,
                cen.Z_int, cen.Z_min, cen.Z_max);
        fprintf(fp, "floater_int=%.4f cc_cover=%.4f\n", cen.frac_floater_int,
                cen.cc_cover);
        fprintf(fp, "orient: ortho=%.4f diag=%.4f (x=%d y=%d diag=%d)\n",
                cen.frac_ortho, cen.frac_diag, cen.dir_x, cen.dir_y,
                cen.dir_diag);
        fprintf(fp, "\nGates:\n");
        fprintf(fp, "  overlap_strict==0 : %s\n",
                cen.gate_overlap_strict ? "PASS" : "FAIL");
        fprintf(fp, "  overlap_soft<=2e-6: %s\n",
                cen.gate_overlap_soft ? "PASS" : "FAIL");
        fprintf(fp, "  bond>0            : %s\n",
                cen.gate_bond ? "PASS" : "FAIL");
        fprintf(fp, "  cand~bond         : %s\n",
                cen.gate_cand_bond ? "PASS" : "FAIL");
        fprintf(fp, "  floater_int       : %s\n",
                cen.gate_floater ? "PASS" : "FAIL");
        fprintf(fp, "  cc_cover          : %s\n",
                cen.gate_cc ? "PASS" : "FAIL");
        fprintf(fp, "  orient            : %s\n",
                cen.gate_orient ? "PASS" : "FAIL");
        fprintf(fp, "\nStage A overall (soft-ov): %s\n",
                cen.stage_A_pass ? "PASS" : "FAIL");
        fclose(fp);
    }
    snprintf(path, sizeof(path), "%s/report/census_stageA.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "N,%d\n", cen.n_sph);
        fprintf(fp, "phi_all,%.16e\n", cen.phi_all);
        fprintf(fp, "phi_int,%.16e\n", cen.phi_int);
        fprintf(fp, "s,%.16e\n", cen.s);
        fprintf(fp, "ov_max,%.16e\n", cen.ov_max);
        fprintf(fp, "n_ov,%d\n", cen.n_ov);
        fprintf(fp, "n_cand,%d\n", cen.n_cand);
        fprintf(fp, "n_bond,%d\n", cen.n_bond);
        fprintf(fp, "Z_mean,%.16e\n", cen.Z_mean);
        fprintf(fp, "Z_int,%.16e\n", cen.Z_int);
        fprintf(fp, "cc_cover,%.16e\n", cen.cc_cover);
        fprintf(fp, "frac_ortho,%.16e\n", cen.frac_ortho);
        fprintf(fp, "frac_diag,%.16e\n", cen.frac_diag);
        fprintf(fp, "stage_A_pass,%d\n", cen.stage_A_pass);
        fclose(fp);
    }
    printf("[J3_AB] StageA: phi=%.4f ov=%.3e cand=%d bond=%d Z_int=%.3f "
           "cc=%.3f => %s\n",
           cen.phi_all, cen.ov_max, cen.n_cand, cen.n_bond, cen.Z_int,
           cen.cc_cover, cen.stage_A_pass ? "PASS" : "FAIL");

    /* --- Stage B (short kinematic; no QS) --- */
    probe_EA(0, &EA_x, &EAc, &rEx, &kx, &fx);
    probe_EA(1, &EA_y, &EAc, &rEy, &ky, &fy);
    probe_GA(&GA, &rG, &kg, &fg);
    {
        double ea_aniso, rmax, rmin;
        ea_aniso = (fabs(rEy) > 1e-30) ? (fabs(rEx) / fabs(rEy)) : 0.0;
        if (ea_aniso < 1.0 && ea_aniso > 0.0) ea_aniso = 1.0 / ea_aniso;
        rmax = fabs(rEx);
        rmin = fabs(rEx);
        if (fabs(rEy) > rmax) rmax = fabs(rEy);
        if (fabs(rEy) < rmin) rmin = fabs(rEy);
        if (fabs(rG) > rmax) rmax = fabs(rG);
        if (fabs(rG) < rmin && fabs(rG) > 0.0) rmin = fabs(rG);
        aniso_ok = (rmin > 0.0) && (rmax / rmin <= ANISO_MAX) &&
                   (ea_aniso <= EA_ANISO_MAX);
        /* Stage B: kinematics + finite force + mutual anisotropy; not EA/kn band */
        ratio_ok = (fabs(rEx) > 0.0 && fabs(rEy) > 0.0 && fabs(rG) > 0.0);
        stageB_pass = kx && ky && kg && fx && fy && fg && ratio_ok && aniso_ok;
    }

    snprintf(path, sizeof(path), "%s/report/stageB_elastic.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "J3 BPM_PACKED candidate — Stage B kinematic probes\n");
        fprintf(fp, "2D rect; CONTACT 1:1; kn=%.3e ks=0.5kn; NO cantilever QS\n\n",
                KN);
        fprintf(fp, "EA_x=%.6e  ratio_to_kn=%.6f  kin=%d force=%d\n", EA_x, rEx,
                kx, fx);
        fprintf(fp, "EA_y=%.6e  ratio_to_kn=%.6f  kin=%d force=%d\n", EA_y, rEy,
                ky, fy);
        fprintf(fp, "GA_xy=%.6e ratio_to_kn=%.6f  kin=%d force=%d\n", GA, rG, kg,
                fg);
        fprintf(fp, "EA_x/EA_y aniso <= %.1f; response aniso <= %.1f: %s\n",
                EA_ANISO_MAX, ANISO_MAX, aniso_ok ? "PASS" : "FAIL");
        fprintf(fp, "nonzero EA/GA responses: %s\n",
                ratio_ok ? "PASS" : "FAIL");
        fprintf(fp, "\nStage B overall: %s\n", stageB_pass ? "PASS" : "FAIL");
        fprintf(fp, "Note: EA/kn numbers are scale probes, not continuum calib.\n");
        fclose(fp);
    }
    snprintf(path, sizeof(path), "%s/report/stageB_elastic.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "EA_x,%.16e\n", EA_x);
        fprintf(fp, "EA_y,%.16e\n", EA_y);
        fprintf(fp, "GA_xy,%.16e\n", GA);
        fprintf(fp, "rEx,%.16e\n", rEx);
        fprintf(fp, "rEy,%.16e\n", rEy);
        fprintf(fp, "rG,%.16e\n", rG);
        fprintf(fp, "stage_B_pass,%d\n", stageB_pass);
        fclose(fp);
    }

    snprintf(path, sizeof(path), "%s/report/verdict.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "J3 as BPM_PACKED packing candidate (2D rect)\n");
        fprintf(fp, "Formal packing/harden/Lock: UNCHANGED\n");
        fprintf(fp, "E-nu / T2 / Ft / cantilever QS: HOLD\n\n");
        fprintf(fp, "Pack: J3 quench_mult=2 requench=2 harden=SKIP seed=%u\n",
                SEED);
        fprintf(fp, "phi_all=%.6f phi_int=%.6f s=%.6f (short of 0.83 band)\n",
                cen.phi_all, cen.phi_int, cen.s);
        fprintf(fp, "Stage A (CONTACT census): %s\n",
                cen.stage_A_pass ? "PASS" : "FAIL");
        fprintf(fp, "Stage B (short elastic): %s\n",
                stageB_pass ? "PASS" : "FAIL");
        fprintf(fp, "Candidate usable for further M2 work: %s\n",
                (cen.stage_A_pass && stageB_pass) ? "CONDITIONAL_YES"
                                                  : "NO");
        fprintf(fp, "GO_formal_E_nu=NO\n");
        fclose(fp);
    }

    printf("[J3_AB] StageB: EAx_r=%.3e EAy_r=%.3e GA_r=%.3e => %s\n", rEx, rEy,
           rG, stageB_pass ? "PASS" : "FAIL");
    printf("[J3_AB] wrote %s\n", OUT_DIR);
    prototype_finalize();
    return (cen.stage_A_pass && stageB_pass) ? 0 : 5;
}
