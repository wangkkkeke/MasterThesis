/*
 * BPM CS material calibration drivers (rect specimen).
 *
 * Modes (exactly one):
 *   BR2_BPM_CAL_UCS_ELASTIC    — immortal Ft; measure emergent E_model, nu_model
 *   BR2_BPM_CAL_DIRECT_TENSION — scan Ft; Ft_micro -> sigma_t_macro
 *   BR2_BPM_CAL_UCS_BREAKING   — MC-Bond compression failure (requires CAL_USE_MC_BOND)
 *   BR2_BPM_CAL_DIRECT_SHEAR   — MC-Bond S0 direct shear (requires CAL_USE_MC_BOND)
 *   BR2_BPM_CAL_BIAXIAL        — MC-Bond biaxial; ft immortal isolates shear (CAL_USE_MC_BOND)
 *
 * Phase-1: kn fixed 2.4e8 (historical); Ft* from direct tension.
 * Phase-2: Elastic-only kn scan (-DCAL_KN=...); Ft immortal; no DT/Brazilian.
 *   CS, Rbase PSD, packing/seeds frozen. LDB E/nu are report contrasts only.
 * Optional -DCAL_USE_MC_BOND: same CS force + MC fracture (ft in Pa).
 *   Pure-tension regression: c set huge (shear off). Not Brazilian material.
 * UCS_BREAKING / DIRECT_SHEAR: ft_MC_trial + temporary (c,phi) — not frozen cstar/phistar.
 *   No Brazilian. Does not change CS default path. No Tri in S0 path.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef isfinite
#ifdef _MSC_VER
#define isfinite(x) _finite(x)
#endif
#endif

#include "proto_api.h"
#include "proto_types.h"
#include "candidate_pair.h"
#include "interaction_build.h"
#include "sphere_pack_rect_dense.h"
#include "bond_mc.h"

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

#if defined(BR2_BPM_CAL_UCS_ELASTIC) + defined(BR2_BPM_CAL_DIRECT_TENSION) + \
    defined(BR2_BPM_CAL_UCS_BREAKING) + defined(BR2_BPM_CAL_DIRECT_SHEAR) + \
    defined(BR2_BPM_CAL_BIAXIAL) != 1
#error "Choose exactly one cal mode"
#endif
#if defined(BR2_BPM_CAL_UCS_BREAKING) || defined(BR2_BPM_CAL_DIRECT_SHEAR) || \
    defined(BR2_BPM_CAL_BIAXIAL)
#ifndef CAL_USE_MC_BOND
#error "UCS_BREAKING / DIRECT_SHEAR / BIAXIAL requires -DCAL_USE_MC_BOND"
#endif
#endif

#ifndef BPM_PACK_SEED
#define BPM_PACK_SEED 20260819u
#endif
#ifndef BPM_R_MIN
#define BPM_R_MIN 0.0016
#endif
#ifndef BPM_R_MAX
#define BPM_R_MAX 0.0024
#endif

#ifndef CAL_KN
#define CAL_KN          2.4e8
#endif
/* Shear/normal ratio for CS capability check (ks = rk * kn). Default 0. */
#ifndef CAL_KS_OVER_KN
#define CAL_KS_OVER_KN  0.0
#endif
#define CAL_W           0.05
#ifdef BR2_BPM_CAL_DIRECT_SHEAR
#define CAL_H           0.05 /* frozen Stage-A / controlled-shear box */
#else
#define CAL_H           0.10
#endif
#define CAL_THICKNESS   0.005
#define CAL_RHO         2000.0
#define CAL_PHI         0.84
#define CAL_PHI_MIN     0.785  /* align seed_pool audit; reject loose packs */
#define CAL_GAP_TOL_REL 0.05
#define SIGMA_T_TARGET  6.9e6   /* LDB direct tensile; tension map only */
#define UCS_TARGET      220.0e6 /* LDB lab peak; report contrast only — not retune here */
#define E_TARGET_LO     68.0e9  /* LDB contrast only — do not retune kn */
#define E_TARGET_HI     69.0e9
#define NU_TARGET       0.26

#ifdef BR2_BPM_CAL_UCS_ELASTIC
#define FT_IMMORTAL     1.0e12
#ifdef CAL_USE_MC_BOND
#define FT_IMMORTAL_MC  1.0e30   /* Pa; immortal on MC path */
#ifndef CAL_MC_C_SHEAR_OFF
#define CAL_MC_C_SHEAR_OFF 1.0e30
#endif
#ifndef CAL_MC_PHI_SHEAR_OFF
#define CAL_MC_PHI_SHEAR_OFF 0.0
#endif
#define OUT_ROOT        "Result/BR2_BPM_CAL_elastic_ucs_Rbase_ks_mc"
#else
#define OUT_ROOT        "Result/BR2_BPM_CAL_elastic_ucs_Rbase_ks"
#endif
#elif defined(BR2_BPM_CAL_UCS_BREAKING)
/* Capability-only MC UCS: ft_MC_trial NOT frozen ft*; c/phi temporary search only. */
#ifndef CAL_MC_FT_TRIAL
#define CAL_MC_FT_TRIAL 2.40e7
#endif
#ifndef FT_BREAK
#define FT_BREAK        CAL_MC_FT_TRIAL
#endif
#define FT_IMMORTAL     1.0e12
#define FT_IMMORTAL_MC  1.0e30
#ifndef CAL_MC_C_SHEAR_OFF
#define CAL_MC_C_SHEAR_OFF 1.0e30
#endif
#ifndef CAL_MC_C
#define CAL_MC_C        50.0e6
#endif
#ifndef CAL_MC_PHI_DEG
#define CAL_MC_PHI_DEG  30.0
#endif
#define OUT_ROOT        "Result/BR2_BPM_CAL_ucs_break_Rbase_mc"
#elif defined(BR2_BPM_CAL_DIRECT_SHEAR)
/* Controlled shear (doc 16): SB MC-breakable; BLK locked; ft immortal.
 * c/phi = pathway trial only — NOT cstar/phistar. No Brazilian. */
#ifndef CAL_MC_FT_TRIAL
#define CAL_MC_FT_TRIAL 1.0e12 /* Stage-A default: immortal tensile */
#endif
#ifndef FT_BREAK
#define FT_BREAK        CAL_MC_FT_TRIAL
#endif
#define FT_IMMORTAL     1.0e12
#define FT_IMMORTAL_MC  1.0e30
#ifndef CAL_MC_C_SHEAR_OFF
#define CAL_MC_C_SHEAR_OFF 1.0e30
#endif
#ifndef CAL_MC_C
#define CAL_MC_C        50.0e6 /* pathway trial only */
#endif
#ifndef CAL_MC_PHI_DEG
#define CAL_MC_PHI_DEG  30.0 /* phi_trial; also used for BLK phi */
#endif
#ifndef CAL_SIGMA_N
#define CAL_SIGMA_N     10.0e6
#endif
#ifndef CAL_S0_FORCE_SERVO
#define CAL_S0_FORCE_SERVO 1 /* Stage-A: normal stress servo */
#endif
#ifndef CAL_S0_SERVO_ALPHA
#define CAL_S0_SERVO_ALPHA 1.20
#endif
#ifndef CAL_S0_SB_NLAYERS
#define CAL_S0_SB_NLAYERS 4.0 /* h_sb = NLAYERS * d, d=2*Rmean */
#endif
#ifndef CAL_BLK_C
#define CAL_BLK_C       1.0e9 /* Pa; BLK lock */
#endif
#ifndef CAL_S0_HOLD_TOL
#define CAL_S0_HOLD_TOL 0.02 /* |sn-target|/target */
#endif
#ifndef CAL_S0_BLK_FRAC_MAX
#define CAL_S0_BLK_FRAC_MAX 0.05
#endif
#ifndef CAL_S0_N_SUB_MAX
#define CAL_S0_N_SUB_MAX 80 /* normal recovery iters before one ux step */
#endif
#ifndef CAL_S0_SN_LP_ALPHA
#define CAL_S0_SN_LP_ALPHA 0.25 /* σn moving average */
#endif
#ifndef CAL_S0_VWALL_FAC
#define CAL_S0_VWALL_FAC 6.0 /* |duy/dt| <= FAC * V_LOAD */
#endif
#ifndef CAL_S0_SERVO_GAIN
#define CAL_S0_SERVO_GAIN 2.0 /* duy ~= GAIN * err * A / k_ax */
#endif
#ifndef CAL_S0_LOW_SN
#define CAL_S0_LOW_SN 12.0e6 /* below: mid/low hold path (covers 5 & 10 MPa) */
#endif
#ifndef CAL_S0_LOW_LP_ALPHA
#define CAL_S0_LOW_LP_ALPHA 0.05 /* heavier LP for long-time hold */
#endif
#ifndef CAL_S0_LOW_N_SUB_MAX
#define CAL_S0_LOW_N_SUB_MAX 360 /* more normal recovery before ux */
#endif
#ifndef CAL_S0_LOW_SERVO_GAIN
#define CAL_S0_LOW_SERVO_GAIN 5.0
#endif
#ifndef CAL_S0_LOW_VWALL_FAC
#define CAL_S0_LOW_VWALL_FAC 4.0 /* enough authority after break bursts */
#endif
#ifndef CAL_S0_LOW_VMIN_FAC
#define CAL_S0_LOW_VMIN_FAC 0.35 /* min |v_uy| when out of tol */
#endif
#ifndef CAL_S0_LOW_DUX_FAC
#define CAL_S0_LOW_DUX_FAC 0.08 /* slower tangential at mid/low σn */
#endif
#ifndef CAL_S0_LOW_DUX_MISS_FAC
#define CAL_S0_LOW_DUX_MISS_FAC 0.05 /* if !held: soft-throttle ux */
#endif
#ifndef CAL_S0_SETTLE_NEED
#define CAL_S0_SETTLE_NEED 60 /* consecutive held before first ux */
#endif
#ifndef CAL_S0_SETTLE_MAX
#define CAL_S0_SETTLE_MAX 4000 /* soft cap; no infinite wait */
#endif
#define PHI_MACRO_REF   59.0 /* LDB continuum ref only — not Bond input */
#ifdef CAL_S0_STAGE_A
#define OUT_ROOT        "Result/BR2_BPM_CAL_shear_stageA_Rbase_mc"
#else
#define OUT_ROOT        "Result/BR2_BPM_CAL_shear_S0_Rbase_mc"
#endif
#elif defined(BR2_BPM_CAL_BIAXIAL)
/* Shear-isolation biaxial: ft immortal; c/phi temporary; NOT cstar/phistar. */
#ifndef FT_BREAK
#define FT_BREAK        1.0e12 /* Pa; immortal tensile — isolate MC shear */
#endif
#define FT_IMMORTAL     1.0e12
#define FT_IMMORTAL_MC  1.0e30
#ifndef CAL_MC_C_SHEAR_OFF
#define CAL_MC_C_SHEAR_OFF 1.0e30
#endif
#ifndef CAL_MC_C
#define CAL_MC_C        50.0e6
#endif
#ifndef CAL_MC_PHI_DEG
#define CAL_MC_PHI_DEG  30.0
#endif
#ifndef CAL_SIGMA_3
#define CAL_SIGMA_3     10.0e6
#endif
#ifndef CAL_BX_SERVO_ALPHA
#define CAL_BX_SERVO_ALPHA 0.35
#endif
#ifndef CAL_BX_HOLD_TOL
#define CAL_BX_HOLD_TOL 0.02 /* |err|/target; pause axial if exceeded */
#endif
#ifndef CAL_BX_LP_ALPHA
#define CAL_BX_LP_ALPHA 0.20 /* low-pass on measured sigma3 */
#endif
#ifndef CAL_BX_VWALL_FAC
#define CAL_BX_VWALL_FAC 4.0 /* max |v_wall| = FAC * V_LOAD */
#endif
#ifndef CAL_BX_SETTLE_N
#define CAL_BX_SETTLE_N 50 /* consecutive hold-ok samples before axial */
#endif
#ifndef CAL_BX_RESUME_N
#define CAL_BX_RESUME_N 20 /* consecutive hold-ok samples to resume axial */
#endif
#ifndef CAL_BX_RUNAWAY_N
#define CAL_BX_RUNAWAY_N 100 /* consecutive steps sigma3_lp > 3*target */
#endif
#ifndef CAL_BX_VWALL_UNLOAD_FAC
#define CAL_BX_VWALL_UNLOAD_FAC 8.0 /* faster unload than reload */
#endif
#define PHI_MACRO_REF   59.0
#define OUT_ROOT        "Result/BR2_BPM_CAL_biax_Rbase_mc"
#else
#ifndef FT_BREAK
#define FT_BREAK        500.0
#endif
#define FT_IMMORTAL     1.0e12
#ifdef CAL_USE_MC_BOND
#define FT_IMMORTAL_MC  1.0e30
/* Pure-tension regression: shear envelope disabled (not a calibrated c/phi). */
#ifndef CAL_MC_C_SHEAR_OFF
#define CAL_MC_C_SHEAR_OFF 1.0e30
#endif
#ifndef CAL_MC_PHI_SHEAR_OFF
#define CAL_MC_PHI_SHEAR_OFF 0.0
#endif
#define OUT_ROOT        "Result/BR2_BPM_CAL_tension_Rbase_mc"
#else
#define OUT_ROOT        "Result/BR2_BPM_CAL_tension_Rbase"
#endif
#endif

#define DEM_DAMP        0.995
#define GRIP_LAYERS     2.0
#define GRIP_NMIN       16
#define GRIP_ASYM_MAX   0.15  /* |nb-nt|/mean; equal-count path keeps ~0 */
#define SAMPLE_EVERY    200
#define STEPS_CAP       2000000
#define EPS_A_MAX_UCS   5.0e-4
/* Tension / UCS breaking: safety strain cap only (right-censor if no failure). */
#define EPS_A_SAFE_TENS 5.0e-2
#define EPS_A_SAFE_UCSB 5.0e-2
#define GAMMA_SAFE_S0   5.0e-2 /* |ux_rel|/H safety for direct shear */
#define EPS_A_SAFE_BIAX 5.0e-2
#define V_LOAD          2.0e-2   /* grip speed (m/s), quasi-static with mass scale */
#define QS_MASS_FAC     1.0e3
#define DT_CFL_FRAC     0.35     /* dt = FRAC * dt_cfl; never use fixed 5e-7 cap */
#define TEN_POSTPEAK_FRAC 0.70   /* stop when F < this * Ppeak after breaks */
#define TEN_CASCADE_N     3      /* consecutive samples: nb up + F down */
#define TEN_NMIN_BROKEN   3      /* min breaks for valid UTS/UCS/S0 mapping */
#ifdef BR2_BPM_CAL_DIRECT_SHEAR
#ifndef CAL_S0_CASCADE_SB_FRAC
#define CAL_S0_CASCADE_SB_FRAC 0.30 /* shear-only: cascade needs SB frac */
#endif
#endif

static double *g_x0, *g_y0;
static int *g_is_bot, *g_is_top, *g_is_gauge;
static int g_n_bot, g_n_top, g_n_gauge;
static int *g_is_left, *g_is_right;
static int g_n_left, g_n_right;
static double g_Rmean, g_grip_h, g_grip_w, g_w0_mid;
static char g_outdir[512];
#ifdef BR2_BPM_CAL_DIRECT_SHEAR
static signed char *g_bond_zone; /* 1=SB, 0=BLK, -1=grip */
static double g_h_sb;
static int g_n_bond_sb, g_n_bond_blk;
#endif

static void ensure_dir(const char *p) { MKDIR(p); }

static void make_outdir(void)
{
    ensure_dir("Result");
#ifdef BR2_BPM_CAL_UCS_ELASTIC
    /* kn + ks/kn tags for (kn, rk) capability matrix */
    snprintf(g_outdir, sizeof(g_outdir), "%s_kn%.3e_rk%.3f_s%uu", OUT_ROOT,
             (double)CAL_KN, (double)CAL_KS_OVER_KN, (unsigned)BPM_PACK_SEED);
#elif defined(BR2_BPM_CAL_UCS_BREAKING)
    snprintf(g_outdir, sizeof(g_outdir),
             "%s_kn%.3e_rk%.3f_ft%.3e_c%.3e_phi%.1f_s%uu", OUT_ROOT,
             (double)CAL_KN, (double)CAL_KS_OVER_KN, (double)FT_BREAK,
             (double)CAL_MC_C, (double)CAL_MC_PHI_DEG, (unsigned)BPM_PACK_SEED);
#elif defined(BR2_BPM_CAL_DIRECT_SHEAR)
    snprintf(g_outdir, sizeof(g_outdir),
             "%s_kn%.3e_rk%.3f_ft%.3e_c%.3e_phi%.1f_sn%.3e_%s_s%uu", OUT_ROOT,
             (double)CAL_KN, (double)CAL_KS_OVER_KN, (double)FT_BREAK,
             (double)CAL_MC_C, (double)CAL_MC_PHI_DEG, (double)CAL_SIGMA_N,
             (CAL_S0_FORCE_SERVO ? "nservo" : "uylock"),
             (unsigned)BPM_PACK_SEED);
#elif defined(BR2_BPM_CAL_BIAXIAL)
    snprintf(g_outdir, sizeof(g_outdir),
             "%s_kn%.3e_rk%.3f_ftIMM_c%.3e_phi%.1f_s3%.3e_srv2_s%uu", OUT_ROOT,
             (double)CAL_KN, (double)CAL_KS_OVER_KN, (double)CAL_MC_C,
             (double)CAL_MC_PHI_DEG, (double)CAL_SIGMA_3,
             (unsigned)BPM_PACK_SEED);
#else
#ifdef CAL_USE_MC_BOND
    /* MC: FT_BREAK is stress ft [Pa] */
    snprintf(g_outdir, sizeof(g_outdir), "%s_kn%.3e_rk%.3f_ft%.3e_s%uu",
             OUT_ROOT, (double)CAL_KN, (double)CAL_KS_OVER_KN, (double)FT_BREAK,
             (unsigned)BPM_PACK_SEED);
#else
    /* Phase-2 DT: tag kn/rk so Ft* remaps do not overwrite Phase-1 */
    snprintf(g_outdir, sizeof(g_outdir), "%s_kn%.3e_rk%.3f_Ft%.0f_s%uu",
             OUT_ROOT, (double)CAL_KN, (double)CAL_KS_OVER_KN, (double)FT_BREAK,
             (unsigned)BPM_PACK_SEED);
#endif
#endif
    ensure_dir(g_outdir);
}

static int capture_x0(void)
{
    int i;
    g_x0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!g_x0 || !g_y0) return -1;
    for (i = 0; i < sphere_num; ++i) {
        g_x0[i] = sphere_x[i];
        g_y0[i] = sphere_y[i];
    }
    return 0;
}

static int cmp_y0_idx(const void *a, const void *b)
{
    int ia = *(const int *)a, ib = *(const int *)b;
    if (g_y0[ia] < g_y0[ib]) return -1;
    if (g_y0[ia] > g_y0[ib]) return 1;
    return 0;
}

/* Symmetric grips: equal count from specimen ends (hard gate on asymmetry). */
static int mark_grips(void)
{
    int i, *ord = NULL, n_grip, n_bot_geom = 0, n_top_geom = 0;
    double ymin = 1e300, ymax = -1e300;
    double y_lo, y_hi, xmin = 1e300, xmax = -1e300;
    double h, m_bot = 0.0, m_top = 0.0, asym;

    g_n_bot = g_n_top = g_n_gauge = 0;
    g_is_bot = (int *)calloc((size_t)sphere_num, sizeof(int));
    g_is_top = (int *)calloc((size_t)sphere_num, sizeof(int));
    g_is_gauge = (int *)calloc((size_t)sphere_num, sizeof(int));
    ord = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    if (!g_is_bot || !g_is_top || !g_is_gauge || !ord) {
        free(ord);
        return -1;
    }
    for (i = 0; i < sphere_num; ++i) {
        ord[i] = i;
        if (g_y0[i] < ymin) ymin = g_y0[i];
        if (g_y0[i] > ymax) ymax = g_y0[i];
    }
    g_grip_h = GRIP_LAYERS * 2.0 * g_Rmean;
    h = g_grip_h;
    /* Expand band until both ends can supply GRIP_NMIN (geometry reference). */
    for (;;) {
        n_bot_geom = n_top_geom = 0;
        for (i = 0; i < sphere_num; ++i) {
            if (g_y0[i] - ymin <= h) n_bot_geom++;
            if (ymax - g_y0[i] <= h) n_top_geom++;
        }
        if (n_bot_geom >= GRIP_NMIN && n_top_geom >= GRIP_NMIN) break;
        h *= 1.25;
        if (h > 0.25 * CAL_H) break;
    }
    g_grip_h = h;
    n_grip = n_bot_geom < n_top_geom ? n_bot_geom : n_top_geom;
    if (n_grip < GRIP_NMIN) {
        fprintf(stderr,
                "[CAL] grip gate FAIL: cannot form symmetric grips "
                "bot_geom=%d top_geom=%d h=%.4e\n",
                n_bot_geom, n_top_geom, h);
        free(ord);
        return -1;
    }
    qsort(ord, (size_t)sphere_num, sizeof(int), cmp_y0_idx);
    for (i = 0; i < sphere_num; ++i) {
        g_is_bot[i] = g_is_top[i] = g_is_gauge[i] = 0;
        sphere_motion_mode[i] = MOTION_FREE;
    }
    for (i = 0; i < n_grip; ++i) {
        int ib = ord[i], it = ord[sphere_num - 1 - i];
        g_is_bot[ib] = 1;
        g_is_top[it] = 1;
        sphere_motion_mode[ib] = MOTION_UNSET;
        sphere_motion_mode[it] = MOTION_UNSET;
        m_bot += sphere_mass[ib];
        m_top += sphere_mass[it];
        g_n_bot++;
        g_n_top++;
    }
    for (i = 0; i < sphere_num; ++i) {
        if (g_is_bot[i] || g_is_top[i]) continue;
        g_is_gauge[i] = 1;
        g_n_gauge++;
    }
    free(ord);
    asym = fabs((double)g_n_bot - (double)g_n_top) /
           (0.5 * ((double)g_n_bot + (double)g_n_top) + 1e-30);
    if (asym > GRIP_ASYM_MAX || g_n_bot < GRIP_NMIN || g_n_top < GRIP_NMIN) {
        fprintf(stderr,
                "[CAL] grip gate FAIL: bot=%d top=%d asym=%.3f (max %.3f)\n",
                g_n_bot, g_n_top, asym, GRIP_ASYM_MAX);
        return -1;
    }
    if (fabs(m_bot - m_top) / (0.5 * (m_bot + m_top) + 1e-30) > 0.35) {
        fprintf(stderr,
                "[CAL] grip gate FAIL: mass asymmetry m_bot=%.3e m_top=%.3e\n",
                m_bot, m_top);
        return -1;
    }
    printf("[CAL] grip OK bot=%d top=%d h=%.4e m_bot=%.3e m_top=%.3e "
           "(equal-count ends)\n",
           g_n_bot, g_n_top, g_grip_h, m_bot, m_top);

    y_lo = -0.1 * CAL_H;
    y_hi = 0.1 * CAL_H;
    g_w0_mid = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        if (!g_is_gauge[i]) continue;
        if (g_y0[i] < y_lo || g_y0[i] > y_hi) continue;
        if (g_x0[i] < xmin) xmin = g_x0[i];
        if (g_x0[i] > xmax) xmax = g_x0[i];
    }
    g_w0_mid = (xmax > xmin) ? (xmax - xmin) : CAL_W;
    return 0;
}

static int cmp_x0_idx(const void *a, const void *b)
{
    int ia = *(const int *)a, ib = *(const int *)b;
    if (g_x0[ia] < g_x0[ib]) return -1;
    if (g_x0[ia] > g_x0[ib]) return 1;
    return 0;
}

/* Left/right grips among non-axial-grip particles (corners stay axial). */
static int mark_side_grips(void)
{
    int i, *cand = NULL, n_cand = 0, n_grip, *ord = NULL;
    double xmin = 1e300, xmax = -1e300, w, asym;

    g_n_left = g_n_right = 0;
    g_is_left = (int *)calloc((size_t)sphere_num, sizeof(int));
    g_is_right = (int *)calloc((size_t)sphere_num, sizeof(int));
    cand = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    if (!g_is_left || !g_is_right || !cand) {
        free(cand);
        return -1;
    }
    for (i = 0; i < sphere_num; ++i) {
        if (g_is_bot[i] || g_is_top[i]) continue;
        cand[n_cand++] = i;
        if (g_x0[i] < xmin) xmin = g_x0[i];
        if (g_x0[i] > xmax) xmax = g_x0[i];
    }
    if (n_cand < 2 * GRIP_NMIN) {
        fprintf(stderr, "[CAL] side grip FAIL: n_cand=%d\n", n_cand);
        free(cand);
        return -1;
    }
    w = 2.0 * g_Rmean;
    for (;;) {
        int nl = 0, nr = 0;
        for (i = 0; i < n_cand; ++i) {
            int id = cand[i];
            if (g_x0[id] - xmin <= w) nl++;
            if (xmax - g_x0[id] <= w) nr++;
        }
        if (nl >= GRIP_NMIN && nr >= GRIP_NMIN) break;
        w *= 1.25;
        if (w > 0.25 * CAL_W) break;
    }
    g_grip_w = w;
    ord = (int *)malloc(sizeof(int) * (size_t)n_cand);
    if (!ord) {
        free(cand);
        return -1;
    }
    for (i = 0; i < n_cand; ++i) ord[i] = cand[i];
    qsort(ord, (size_t)n_cand, sizeof(int), cmp_x0_idx);
    n_grip = GRIP_NMIN;
    {
        int nl = 0, nr = 0;
        for (i = 0; i < n_cand; ++i) {
            if (g_x0[ord[i]] - xmin <= w) nl++;
            if (xmax - g_x0[ord[n_cand - 1 - i]] <= w) nr++;
        }
        n_grip = nl < nr ? nl : nr;
        if (n_grip < GRIP_NMIN) n_grip = GRIP_NMIN;
        if (n_grip > nl) n_grip = nl;
        if (n_grip > nr) n_grip = nr;
    }
    for (i = 0; i < n_grip; ++i) {
        int il = ord[i], ir = ord[n_cand - 1 - i];
        g_is_left[il] = 1;
        g_is_right[ir] = 1;
        g_is_gauge[il] = 0;
        g_is_gauge[ir] = 0;
        sphere_motion_mode[il] = MOTION_UNSET;
        sphere_motion_mode[ir] = MOTION_UNSET;
        g_n_left++;
        g_n_right++;
    }
    g_n_gauge = 0;
    for (i = 0; i < sphere_num; ++i)
        if (g_is_gauge[i]) g_n_gauge++;
    free(ord);
    free(cand);
    asym = fabs((double)g_n_left - (double)g_n_right) /
           (0.5 * ((double)g_n_left + (double)g_n_right) + 1e-30);
    if (asym > GRIP_ASYM_MAX || g_n_left < GRIP_NMIN || g_n_right < GRIP_NMIN) {
        fprintf(stderr,
                "[CAL] side grip FAIL: L=%d R=%d asym=%.3f\n", g_n_left,
                g_n_right, asym);
        return -1;
    }
    printf("[CAL] side grip OK L=%d R=%d w=%.4e gauge=%d\n", g_n_left,
           g_n_right, g_grip_w, g_n_gauge);
    return 0;
}

static int install_cs_bonds(double ft_gauge)
{
    CandidateList cands;
    int i, j, b, n_ff = 0;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 0.0;
    proto_bond_rcut = 2.5 * (BPM_R_MAX);
#ifdef CAL_USE_MC_BOND
    proto_bond_mech_law = BOND_MECH_SPRING_MC;
#else
    proto_bond_mech_law = BOND_MECH_SPRING_CENTER;
#endif
    proto_pp_interaction_law = PP_LAW_BOND_LED;
    bond_num = 0;
    if (candidate_list_init(&cands, proto_cap_bond) != 0) return -1;
    for (i = 0; i < sphere_num; ++i) {
        for (j = i + 1; j < sphere_num; ++j) {
            double dx = sphere_x[i] - sphere_x[j];
            double dy = sphere_y[i] - sphere_y[j];
            double dz = sphere_z[i] - sphere_z[j];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            double sumR = sphere_radius[i] + sphere_radius[j];
            double gap = d - sumR;
            if (sumR <= 0.0) continue;
            if (d > sumR * (1.0 + CAL_GAP_TOL_REL)) continue;
            if (candidate_list_push(&cands, i, j, d, gap, CAND_SRC_CONTACT) !=
                0) {
                candidate_list_free(&cands);
                return -1;
            }
            n_ff++;
        }
    }
    if (interaction_build_bonds_from_candidates(
            &cands, BUILD_POLICY_LEGACY_BOND_1TO1) != 0) {
        candidate_list_free(&cands);
        return -1;
    }
    candidate_list_free(&cands);
    if (bond_create() != 0) return -1;
#ifdef CAL_USE_MC_BOND
    if (bond_mc_fill_area_all() != 0) {
        fprintf(stderr, "[CAL] bond_mc_fill_area_all failed\n");
        return -1;
    }
#endif
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        int in_grip = (g_is_bot[a] || g_is_top[a] || g_is_bot[c] || g_is_top[c]);
#ifdef BR2_BPM_CAL_BIAXIAL
        if (g_is_left && g_is_right)
            in_grip = in_grip || g_is_left[a] || g_is_right[a] || g_is_left[c] ||
                      g_is_right[c];
#endif
        bond_kn[b] = CAL_KN;
        bond_ks[b] = (double)CAL_KS_OVER_KN * (double)CAL_KN;
        bond_active[b] = BOND_ACTIVE;
#ifdef CAL_USE_MC_BOND
#ifdef BR2_BPM_CAL_UCS_ELASTIC
        /* MC: bond_ft is stress [Pa]. Immortal elastic window. */
        (void)ft_gauge;
        (void)in_grip;
        bond_ft[b] = FT_IMMORTAL_MC;
        if (bond_c) bond_c[b] = CAL_MC_C_SHEAR_OFF;
        if (bond_phi) bond_phi[b] = CAL_MC_PHI_SHEAR_OFF;
#elif defined(BR2_BPM_CAL_UCS_BREAKING) || defined(BR2_BPM_CAL_BIAXIAL)
        /* MC UCS/Biax: grip immortal; gauge uses ft + temp c/phi. */
        bond_ft[b] = in_grip ? FT_IMMORTAL_MC : ft_gauge; /* Pa */
        if (bond_c) bond_c[b] = in_grip ? CAL_MC_C_SHEAR_OFF : (double)CAL_MC_C;
        if (bond_phi)
            bond_phi[b] = in_grip ? 0.0 : (double)CAL_MC_PHI_DEG;
        if (bond_break_mode) bond_break_mode[b] = BOND_BREAK_MODE_NONE;
#elif defined(BR2_BPM_CAL_DIRECT_SHEAR)
        /* Controlled shear: grip immortal; SB = trial MC; BLK = c_lock. */
        {
            double yb, half_sb;
            int is_sb;
            if (!g_bond_zone) {
                g_bond_zone =
                    (signed char *)malloc(sizeof(signed char) * (size_t)bond_num);
                if (!g_bond_zone) return -1;
                g_h_sb = (double)CAL_S0_SB_NLAYERS * 2.0 * g_Rmean;
                g_n_bond_sb = g_n_bond_blk = 0;
            }
            half_sb = 0.5 * g_h_sb;
            yb = 0.5 * (sphere_y[a] + sphere_y[c]);
            is_sb = (fabs(yb) <= half_sb + 1.0e-15) ? 1 : 0;
            if (in_grip) {
                g_bond_zone[b] = -1;
                bond_ft[b] = FT_IMMORTAL_MC;
                if (bond_c) bond_c[b] = CAL_MC_C_SHEAR_OFF;
                if (bond_phi) bond_phi[b] = 0.0;
            } else if (is_sb) {
                g_bond_zone[b] = 1;
                g_n_bond_sb++;
                bond_ft[b] = ft_gauge; /* Stage-A: immortal Pa */
                if (bond_c) bond_c[b] = (double)CAL_MC_C;
                if (bond_phi) bond_phi[b] = (double)CAL_MC_PHI_DEG;
            } else {
                g_bond_zone[b] = 0;
                g_n_bond_blk++;
                bond_ft[b] = 1.0e12; /* Pa immortal */
                if (bond_c) bond_c[b] = (double)CAL_BLK_C;
                if (bond_phi) bond_phi[b] = (double)CAL_MC_PHI_DEG;
            }
            if (bond_break_mode) bond_break_mode[b] = BOND_BREAK_MODE_NONE;
        }
#else
        /* Pure-tension regression: shear envelope disabled. */
        bond_ft[b] = in_grip ? FT_IMMORTAL_MC : ft_gauge; /* Pa */
        if (bond_c) bond_c[b] = CAL_MC_C_SHEAR_OFF;
        if (bond_phi) bond_phi[b] = CAL_MC_PHI_SHEAR_OFF;
#endif
#else
#ifdef BR2_BPM_CAL_UCS_ELASTIC
        (void)ft_gauge;
        (void)in_grip;
        bond_ft[b] = FT_IMMORTAL;
#else
        bond_ft[b] = in_grip ? FT_IMMORTAL : ft_gauge; /* N */
#endif
#endif
    }
#ifdef CAL_USE_MC_BOND
#if defined(BR2_BPM_CAL_BIAXIAL)
    printf("[CAL] bonds=%d (pairs=%d) kn=%.3e ks=%.3e rk=%.3f law=MC "
           "ft=IMMORTAL(%.3ePa) c_tmp=%.3e phi_tmp=%.1fdeg "
           "sigma3_target=%.3e shear-isolation biaxial grip=ends+sides\n",
           bond_num, n_ff, (double)CAL_KN,
           (double)CAL_KS_OVER_KN * (double)CAL_KN, (double)CAL_KS_OVER_KN,
           (double)FT_BREAK, (double)CAL_MC_C, (double)CAL_MC_PHI_DEG,
           (double)CAL_SIGMA_3);
#elif defined(BR2_BPM_CAL_DIRECT_SHEAR)
    printf("[CAL] bonds=%d (pairs=%d) kn=%.3e ks=%.3e rk=%.3f law=MC "
           "ft_SB=%.3ePa c_trial=%.3e phi_trial=%.1f "
           "BLK c_lock=%.3e phi_BLK=phi_trial "
           "h_sb=%.4e (=%.1f*d) n_SB=%d n_BLK=%d sn_target=%.3e "
           "W=%.3f H=%.3f (pathway trial; NOT cstar/phistar; no Brazilian)\n",
           bond_num, n_ff, (double)CAL_KN,
           (double)CAL_KS_OVER_KN * (double)CAL_KN, (double)CAL_KS_OVER_KN,
           (double)FT_BREAK, (double)CAL_MC_C, (double)CAL_MC_PHI_DEG,
           (double)CAL_BLK_C, g_h_sb, (double)CAL_S0_SB_NLAYERS, g_n_bond_sb,
           g_n_bond_blk, (double)CAL_SIGMA_N, (double)CAL_W, (double)CAL_H);
#elif defined(BR2_BPM_CAL_UCS_BREAKING)
    printf("[CAL] bonds=%d (pairs=%d) kn=%.3e ks=%.3e rk=%.3f law=MC "
           "ft_MC_trial=%.3ePa (NOT frozen ft*) c_tmp=%.3e phi_tmp=%.1fdeg "
           "UCS_target=%.3e(report-only) grip_immortal=ends\n",
           bond_num, n_ff, (double)CAL_KN,
           (double)CAL_KS_OVER_KN * (double)CAL_KN, (double)CAL_KS_OVER_KN,
           (double)FT_BREAK, (double)CAL_MC_C, (double)CAL_MC_PHI_DEG,
           UCS_TARGET);
#elif defined(BR2_BPM_CAL_UCS_ELASTIC)
    printf("[CAL] bonds=%d (pairs=%d) kn=%.3e ks=%.3e rk=%.3f law=MC "
           "ft_unit=Pa shear=OFF(c=%.3e,phi=%.1f) grip_immortal=all\n",
           bond_num, n_ff, (double)CAL_KN,
           (double)CAL_KS_OVER_KN * (double)CAL_KN, (double)CAL_KS_OVER_KN,
           (double)CAL_MC_C_SHEAR_OFF, (double)CAL_MC_PHI_SHEAR_OFF);
#else
    printf("[CAL] bonds=%d (pairs=%d) kn=%.3e ks=%.3e rk=%.3f law=MC "
           "ft_unit=Pa shear=OFF(c=%.3e,phi=%.1f) grip_immortal=ends\n",
           bond_num, n_ff, (double)CAL_KN,
           (double)CAL_KS_OVER_KN * (double)CAL_KN, (double)CAL_KS_OVER_KN,
           (double)CAL_MC_C_SHEAR_OFF, (double)CAL_MC_PHI_SHEAR_OFF);
#endif
#else
    printf("[CAL] bonds=%d (pairs=%d) kn=%.3e ks=%.3e rk=ks/kn=%.3f CS "
           "grip_immortal=%s\n",
           bond_num, n_ff, (double)CAL_KN,
           (double)CAL_KS_OVER_KN * (double)CAL_KN, (double)CAL_KS_OVER_KN,
#ifdef BR2_BPM_CAL_UCS_ELASTIC
           "all"
#else
           "ends"
#endif
    );
#endif
    return 0;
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

static void drive_grips_xy(double ux_bot, double uy_bot, double ux_top,
                           double uy_top)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        if (g_is_bot[i]) {
            sphere_x[i] = g_x0[i] + ux_bot;
            sphere_y[i] = g_y0[i] + uy_bot;
            sphere_z[i] = 0.0;
            sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
        } else if (g_is_top[i]) {
            sphere_x[i] = g_x0[i] + ux_top;
            sphere_y[i] = g_y0[i] + uy_top;
            sphere_z[i] = 0.0;
            sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
        }
    }
}

#ifdef BR2_BPM_CAL_BIAXIAL
static void drive_biax(double ux_L, double ux_R, double uy_B, double uy_T)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        if (g_is_bot[i]) {
            sphere_x[i] = g_x0[i];
            sphere_y[i] = g_y0[i] + uy_B;
        } else if (g_is_top[i]) {
            sphere_x[i] = g_x0[i];
            sphere_y[i] = g_y0[i] + uy_T;
        } else if (g_is_left[i]) {
            sphere_x[i] = g_x0[i] + ux_L;
            sphere_y[i] = g_y0[i];
        } else if (g_is_right[i]) {
            sphere_x[i] = g_x0[i] + ux_R;
            sphere_y[i] = g_y0[i];
        } else
            continue;
        sphere_z[i] = 0.0;
        sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
    }
}

static void grip_reaction_biax(double *FL, double *FR, double *FB, double *FT)
{
    int i;
    *FL = *FR = *FB = *FT = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        if (g_is_left[i]) *FL += sphere_fx[i];
        if (g_is_right[i]) *FR += sphere_fx[i];
        if (g_is_bot[i]) *FB += sphere_fy[i];
        if (g_is_top[i]) *FT += sphere_fy[i];
    }
}
#endif

static void drive_grips(double uy_bot, double uy_top)
{
    drive_grips_xy(0.0, uy_bot, 0.0, uy_top);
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

static void grip_reaction_xy(double *Fbx, double *Fby, double *Ftx, double *Fty)
{
    int i;
    *Fbx = *Fby = *Ftx = *Fty = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        if (g_is_bot[i]) {
            *Fbx += sphere_fx[i];
            *Fby += sphere_fy[i];
        }
        if (g_is_top[i]) {
            *Ftx += sphere_fx[i];
            *Fty += sphere_fy[i];
        }
    }
}

#ifdef BR2_BPM_CAL_DIRECT_SHEAR
/* Compression-only normal force (no fabs tension contamination).
 * Bot moves +y, top -y under compression → expect Fby<=0, Fty>=0 on grips. */
static double s0_fn_compression(double Fby, double Fty)
{
    double fb = (-Fby > 0.0) ? -Fby : 0.0;
    double ft = (Fty > 0.0) ? Fty : 0.0;
    return 0.5 * (fb + ft);
}

static void s0_measure_sn_fs(double A, double *Fn, double *Fs, double *sn)
{
    double Fbx, Fby, Ftx, Fty;
    sphere_clear_force();
    bond_compute_force();
    grip_reaction_xy(&Fbx, &Fby, &Ftx, &Fty);
    *Fn = s0_fn_compression(Fby, Fty);
    *Fs = 0.5 * (fabs(Fbx) + fabs(Ftx));
    *sn = (*Fn) / (A + 1e-30);
}
#endif

static void measure_strains(double H0, double W0, double *eps_a, double *eps_lat)
{
    int i;
    double y_lo = -0.1 * H0;
    double y_hi = 0.1 * H0;
    double dy_bot = 0.0, dy_top = 0.0;
    int nb = 0, nt = 0;
    double xmin = 1e300, xmax = -1e300;
    int n = 0;
    (void)W0;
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
    *eps_a = (dy_top - dy_bot) / H0;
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

static double compute_dt(double *dt_cfl_out)
{
    double m = CAL_RHO * M_PI * g_Rmean * g_Rmean * CAL_THICKNESS * QS_MASS_FAC;
    double ks = (double)CAL_KS_OVER_KN * (double)CAL_KN;
    double keff = (double)CAL_KN + ks;
    double dt_cfl = 0.15 * sqrt(m / (keff + 1e-30));
    double dt = DT_CFL_FRAC * dt_cfl;
    if (dt < 1.0e-9) dt = 1.0e-9;
    if (dt_cfl_out) *dt_cfl_out = dt_cfl;
    return dt;
}

static void write_pack_metrics(const RectDensePackReport *prep, double Z_mean)
{
    char path[640];
    FILE *fp;
    snprintf(path, sizeof(path), "%s/pack_metrics.csv", g_outdir);
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp,
            "N,phi,phi_interior,s_final,converged,n_inserted,bonds,Z_mean,"
            "bot,top,gauge,grip_h,Rmean,Rmin,Rmax,phi_target,phi_min_gate,"
            "ovclean_applied,ovclean_clean,ov_post\n");
    fprintf(fp,
            "%d,%.6e,%.6e,%.6e,%d,%d,%d,%.6e,%d,%d,%d,%.6e,%.6e,%.6e,%.6e,"
            "%.6e,%.6e,%d,%d,%.6e\n",
            prep->n_spheres, prep->phi_jammed, prep->phi_interior, prep->s_final,
            prep->converged, prep->n_inserted, bond_num, Z_mean, g_n_bot, g_n_top,
            g_n_gauge, g_grip_h, prep->R_mean, prep->R_min_actual,
            prep->R_max_actual, CAL_PHI, CAL_PHI_MIN,
            prep->post_ovclean_applied, prep->post_ovclean_clean,
            prep->overlap_max_post_ovclean);
    fclose(fp);
}

static int setup_pack_and_bonds(double ft_gauge)
{
    RectDensePackConfig cfg;
    RectDensePackReport prep;
    int need_s, need_b, i;
    double mass_fac = QS_MASS_FAC;
    double Z_mean;

    memset(&cfg, 0, sizeof(cfg));
    cfg.cx = 0.0;
    cfg.cy = 0.0;
    cfg.half_w = 0.5 * CAL_W;
    cfg.half_h = 0.5 * CAL_H;
    cfg.R_min = BPM_R_MIN;
    cfg.R_max = BPM_R_MAX;
    cfg.rho = CAL_RHO;
    cfg.thickness = CAL_THICKNESS;
    cfg.phi_target = CAL_PHI; /* TRUE φ=Σ(πR²)/Area; N0 includes π */
    cfg.seed = (unsigned)BPM_PACK_SEED;
    cfg.sep_eps = 1.0e-9;
    /* Dense O'Hern: start closer to jam, limit void-fill (was max_insert=800
     * → φ≈0.40 early stall). */
    cfg.s_start = 0.72;
    cfg.ds_init = 0.018;
    cfg.ds_tol = 2.0e-5;
    cfg.max_stage = 500;
    cfg.max_recov = 300;
    cfg.iter_per_stage = 700;
    cfg.shake_frac = 0.06;
    cfg.shake_per_level = 5;
    cfg.max_insert = 120;
    /* Keep jam-exit density; default harden can shrink s and drop φ. */
    cfg.harden_policy = RECT_HARDEN_SKIP;
    cfg.post_ovclean_enable = 1;
    cfg.post_ovclean_tol = 1.0e-10;

    need_s = 6000;
    need_b = 120000;
    if (prototype_initialize(8, 8, need_s, need_b) != 0) return -1;
    if (sphere_generate_rect_random_dense(&cfg, &prep) != 0) return -2;
    g_Rmean = prep.R_mean;
    if (prep.phi_jammed < CAL_PHI_MIN || prep.converged == 0) {
        fprintf(stderr,
                "[CAL] pack gate FAIL: phi=%.4f (min %.2f) conv=%d N=%d "
                "s=%.4f ins=%d (target %.2f, TRUE area fraction with π)\n",
                prep.phi_jammed, CAL_PHI_MIN, prep.converged, prep.n_spheres,
                prep.s_final, prep.n_inserted, CAL_PHI);
        return -6;
    }
    for (i = 0; i < sphere_num; ++i) {
        sphere_mass[i] *= mass_fac;
        sphere_z[i] = 0.0;
        sphere_vz[i] = 0.0;
    }
    if (capture_x0() != 0) return -3;
    if (mark_grips() != 0) return -4;
#ifdef BR2_BPM_CAL_BIAXIAL
    if (mark_side_grips() != 0) return -4;
#endif
    if (g_n_bot < GRIP_NMIN || g_n_top < GRIP_NMIN) {
        fprintf(stderr, "[CAL] grip too small bot=%d top=%d\n", g_n_bot,
                g_n_top);
        return -4;
    }
    if (install_cs_bonds(ft_gauge) != 0) return -5;
    Z_mean = (sphere_num > 0) ? (2.0 * (double)bond_num / (double)sphere_num)
                              : 0.0;
    write_pack_metrics(&prep, Z_mean);
    printf("[CAL] N=%d Rmean=%.4e bot=%d top=%d gauge=%d phi=%.4f "
           "(target %.2f) Z=%.3f bonds=%d\n",
           sphere_num, g_Rmean, g_n_bot, g_n_top, g_n_gauge, prep.phi_jammed,
           CAL_PHI, Z_mean, bond_num);
    return 0;
}

#ifdef BR2_BPM_CAL_UCS_ELASTIC
static int run_ucs_elastic(void)
{
    FILE *fp, *fit;
    char path[640];
    int step, step_end = 0;
    double dt, H0 = CAL_H, W0 = CAL_W, A = CAL_W * CAL_THICKNESS;
    double uy = 0.0, eps_a, eps_lat, Fbot, Ftop, F, sig;
    double sxx = 0.0, sxe = 0.0, see = 0.0, sx = 0.0, se = 0.0;
    double ss_res = 0.0, ss_tot = 0.0, sig_mean = 0.0;
    double fit_lo = 0.1 * EPS_A_MAX_UCS, fit_hi = 0.4 * EPS_A_MAX_UCS;
    double dt_cfl;
    int nfit = 0;
    double E_fit = 0.0, b_fit = 0.0, nu_fit = 0.0, R2 = 0.0;

    dt = compute_dt(&dt_cfl);
    proto_dt = dt;
    if (dt / (dt_cfl + 1e-30) > 0.40 + 1e-12) {
        fprintf(stderr, "[CAL] dt gate FAIL: dt/dt_cfl=%.3f > 0.40\n",
                dt / dt_cfl);
        return -2;
    }
    snprintf(path, sizeof(path), "%s/sigma_eps.csv", g_outdir);
    fp = fopen(path, "w");
    if (!fp) return -1;
    fprintf(fp, "step,uy,eps_a,eps_lat,F_avg,sigma,nu_inst\n");

    for (step = 0; step <= STEPS_CAP; ++step) {
        uy = V_LOAD * proto_dt * (double)step; /* compression: ends approach */
        drive_grips(+0.5 * uy, -0.5 * uy);
        sphere_clear_force();
        bond_compute_force();
        dem_step();
        drive_grips(+0.5 * uy, -0.5 * uy);
        dem_damp();
        if (step % SAMPLE_EVERY == 0) {
            sphere_clear_force();
            bond_compute_force();
            grip_reaction(&Fbot, &Ftop);
            F = 0.5 * (fabs(Fbot) + fabs(Ftop));
            measure_strains(H0, W0, &eps_a, &eps_lat);
            /* compression: report positive eps_a=|ε_axial|.
             * Continuum ν = -ε_lat/ε_axial. With ε_axial<0 under compression and
             * lateral expansion ε_lat>0, ν>0. Using |ε_a|: ν = +ε_lat/|ε_a|. */
            eps_a = fabs(eps_a);
            sig = F / A;
            fprintf(fp, "%d,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e\n", step, uy, eps_a,
                    eps_lat, F, sig,
                    (fabs(eps_a) > 1e-12) ? (eps_lat / eps_a) : 0.0);
            if (eps_a >= fit_lo && eps_a <= fit_hi) {
                sxx += sig * sig;
                sxe += sig * eps_a;
                see += eps_a * eps_a;
                sx += sig;
                se += eps_a;
                nu_fit += (fabs(eps_a) > 1e-12) ? (eps_lat / eps_a) : 0.0;
                nfit++;
            }
            if (step % (SAMPLE_EVERY * 20) == 0)
                printf("[UCS] step=%d eps_a=%.3e sigma=%.3e\n", step, eps_a,
                       sig);
        }
        proto_time += dt;
        step_end = step;
        if (fabs(uy) / H0 >= EPS_A_MAX_UCS) break;
    }
    fclose(fp);
    if (nfit >= 3 && see > 0.0) {
        /* E = OLS slope WITH intercept; R2 uses same model (protocol fix). */
        double den = (double)nfit * see - se * se;
        if (fabs(den) > 1e-30) {
            E_fit = ((double)nfit * sxe - sx * se) / den;
            b_fit = (sx - E_fit * se) / (double)nfit;
        }
        nu_fit /= (double)nfit;
        sig_mean = sx / (double)nfit;
        {
            FILE *rp = fopen(path, "r");
            char line[512];
            if (rp) {
                if (fgets(line, sizeof(line), rp)) { /* header */
                    while (fgets(line, sizeof(line), rp)) {
                        int st;
                        double uy_r, ea, el, Fa, sg, ni;
                        if (sscanf(line, "%d,%lf,%lf,%lf,%lf,%lf,%lf", &st,
                                   &uy_r, &ea, &el, &Fa, &sg, &ni) != 7)
                            continue;
                        if (ea < fit_lo || ea > fit_hi) continue;
                        {
                            double pred = b_fit + E_fit * ea;
                            double d = sg - pred;
                            double dm = sg - sig_mean;
                            ss_res += d * d;
                            ss_tot += dm * dm;
                        }
                    }
                }
                fclose(rp);
            }
        }
        if (ss_tot > 1e-30) R2 = 1.0 - ss_res / ss_tot;
    }
    snprintf(path, sizeof(path), "%s/E_nu_fit.csv", g_outdir);
    fit = fopen(path, "w");
    if (fit) {
        fprintf(fit,
                "kn,ks,rk,E_model,nu_model,E_target_lo,E_target_hi,nu_target,"
                "nfit,R2,intercept,fit_eps_lo,fit_eps_hi,dt,dt_cfl,dt_over_cfl,"
                "steps,note\n");
        fprintf(fit,
                "%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%d,%.6e,%.6e,%.6e,%.6e,"
                "%.6e,%.6e,%.6e,%d,ks_capability_intercept_R2_nu_sign_fixed\n",
                (double)CAL_KN, (double)CAL_KS_OVER_KN * (double)CAL_KN,
                (double)CAL_KS_OVER_KN, E_fit, nu_fit, E_TARGET_LO, E_TARGET_HI,
                NU_TARGET, nfit, R2, b_fit, fit_lo, fit_hi, dt, dt_cfl,
                dt / (dt_cfl + 1e-30), step_end);
        fclose(fit);
    }
    printf("[UCS] DONE E_model=%.4e Pa nu_model=%.4f R2=%.4f (intercept OLS) "
           "kn=%.3e rk=%.3f dt=%.3e dt_cfl=%.3e dt/cfl=%.3f steps=%d\n",
           E_fit, nu_fit, R2, (double)CAL_KN, (double)CAL_KS_OVER_KN, dt,
           dt_cfl, dt / (dt_cfl + 1e-30), step_end);
    return 0;
}
#endif

#if defined(BR2_BPM_CAL_UCS_BREAKING) || defined(BR2_BPM_CAL_DIRECT_SHEAR) || \
    defined(BR2_BPM_CAL_BIAXIAL)
static void count_break_modes(int *n_broken, int *n_T, int *n_S, int *n_TS)
{
    int b;
    *n_broken = *n_T = *n_S = *n_TS = 0;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_BROKEN) continue;
        (*n_broken)++;
        if (!bond_break_mode) continue;
        if (bond_break_mode[b] == BOND_BREAK_MODE_T)
            (*n_T)++;
        else if (bond_break_mode[b] == BOND_BREAK_MODE_S)
            (*n_S)++;
        else if (bond_break_mode[b] == BOND_BREAK_MODE_TS)
            (*n_TS)++;
    }
}

static void write_broken_band(const char *path)
{
    FILE *fp;
    int b;
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "bond,xa,ya,xb,yb,ymid,xmid,mode,break_step,break_force\n");
    for (b = 0; b < bond_num; ++b) {
        int a, c, mode;
        double xa, ya, xb, yb;
        if (bond_active[b] != BOND_BROKEN) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        xa = sphere_x[a];
        ya = sphere_y[a];
        xb = sphere_x[c];
        yb = sphere_y[c];
        mode = bond_break_mode ? bond_break_mode[b] : 0;
        fprintf(fp, "%d,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%d,%d,%.6e\n", b, xa, ya,
                xb, yb, 0.5 * (ya + yb), 0.5 * (xa + xb), mode,
                bond_break_step[b], bond_break_force[b]);
    }
    fclose(fp);
}

#ifdef BR2_BPM_CAL_UCS_BREAKING
/* MC-Bond UCS capability: real peak/post-peak; c/phi temporary; no Brazilian. */
static int run_ucs_breaking(void)
{
    FILE *fp, *fpd, *sum;
    char path[640];
    int step, first_break = -1, first_a = -1, first_c = -1;
    int end_effect = 0;
    int n_broken_final = 0, n_T = 0, n_S = 0, n_TS = 0;
    int valid = 0, censor = 0;
    int cascade = 0, nb_prev = -1;
    double F_prev = -1.0;
    double dt, H0 = CAL_H, W0 = CAL_W, A = CAL_W * CAL_THICKNESS;
    double uy = 0.0, eps_a, eps_lat, Fbot, Ftop, F, sig;
    double Ppeak = 0.0, eps_peak = 0.0, y_break = 0.0;
    double y_band_mean = 0.0, y_band_std = 0.0;
    double dt_cfl;
    const char *stop_reason = "steps_cap";

    dt = compute_dt(&dt_cfl);
    proto_dt = dt;
    if (dt / (dt_cfl + 1e-30) > 0.40 + 1e-12) {
        fprintf(stderr, "[CAL] dt gate FAIL: dt/dt_cfl=%.3f > 0.40\n",
                dt / dt_cfl);
        return -2;
    }

    snprintf(path, sizeof(path), "%s/sigma_eps.csv", g_outdir);
    fp = fopen(path, "w");
    if (!fp) return -1;
    fprintf(fp,
            "step,uy,eps_a,eps_lat,F_avg,sigma,n_broken,n_T,n_S,n_TS\n");

    snprintf(path, sizeof(path), "%s/P_delta.csv", g_outdir);
    fpd = fopen(path, "w");
    if (!fpd) {
        fclose(fp);
        return -1;
    }
    fprintf(fpd, "step,delta,P_avg,n_broken\n");

    for (step = 0; step <= STEPS_CAP; ++step) {
        uy = V_LOAD * proto_dt * (double)step; /* compression: ends approach */
        drive_grips(+0.5 * uy, -0.5 * uy);
        sphere_clear_force();
        bond_compute_force();
        bond_check_break(step);
        dem_step();
        drive_grips(+0.5 * uy, -0.5 * uy);
        dem_damp();

        if (first_break < 0) {
            int b;
            for (b = 0; b < bond_num; ++b) {
                if (bond_active[b] == BOND_BROKEN && bond_break_step[b] == step) {
                    first_break = step;
                    first_a = bond_sphereA[b];
                    first_c = bond_sphereB[b];
                    y_break = 0.5 * (sphere_y[first_a] + sphere_y[first_c]);
                    if (g_is_bot[first_a] || g_is_top[first_a] ||
                        g_is_bot[first_c] || g_is_top[first_c])
                        end_effect = 1;
                    break;
                }
            }
        }

        if (step % SAMPLE_EVERY == 0 || first_break == step) {
            int nb, nT, nS, nTS;
            sphere_clear_force();
            bond_compute_force();
            grip_reaction(&Fbot, &Ftop);
            F = 0.5 * (fabs(Fbot) + fabs(Ftop));
            measure_strains(H0, W0, &eps_a, &eps_lat);
            eps_a = fabs(eps_a);
            sig = F / A;
            count_break_modes(&nb, &nT, &nS, &nTS);
            n_broken_final = nb;
            n_T = nT;
            n_S = nS;
            n_TS = nTS;
            fprintf(fp, "%d,%.6e,%.6e,%.6e,%.6e,%.6e,%d,%d,%d,%d\n", step, uy,
                    eps_a, eps_lat, F, sig, nb, nT, nS, nTS);
            fprintf(fpd, "%d,%.6e,%.6e,%d\n", step, uy, F, nb);
            if (F > Ppeak) {
                Ppeak = F;
                eps_peak = eps_a;
            }
            if (nb_prev >= 0 && nb > nb_prev && F_prev >= 0.0 && F < F_prev &&
                first_break >= 0)
                cascade++;
            else
                cascade = 0;
            nb_prev = nb;
            F_prev = F;

            if (step % (SAMPLE_EVERY * 20) == 0)
                printf("[UCSB] step=%d eps=%.3e sigma=%.3e F=%.3e broken=%d "
                       "T/S/TS=%d/%d/%d cascade=%d\n",
                       step, eps_a, sig, F, nb, nT, nS, nTS, cascade);

            if (Ppeak > 0.0 && first_break >= 0 &&
                F < TEN_POSTPEAK_FRAC * Ppeak) {
                stop_reason = "post_peak";
                break;
            }
            if (cascade >= TEN_CASCADE_N) {
                stop_reason = "cascade";
                break;
            }
        }
        proto_time += dt;
        if (fabs(uy) / H0 >= EPS_A_SAFE_UCSB) {
            if (first_break < 0 || n_broken_final < 1) {
                stop_reason = "safety_censor_no_failure";
                censor = 1;
            } else {
                stop_reason = "safety_cap_with_breaks";
            }
            break;
        }
    }
    fclose(fp);
    fclose(fpd);

    {
        int b, nband = 0;
        double sumy = 0.0, sumy2 = 0.0;
        for (b = 0; b < bond_num; ++b) {
            double ym;
            if (bond_active[b] != BOND_BROKEN) continue;
            ym = 0.5 * (sphere_y[bond_sphereA[b]] + sphere_y[bond_sphereB[b]]);
            sumy += ym;
            sumy2 += ym * ym;
            nband++;
        }
        if (nband > 0) {
            y_band_mean = sumy / (double)nband;
            y_band_std =
                sqrt(((sumy2 / (double)nband - y_band_mean * y_band_mean) > 0.0)
                         ? (sumy2 / (double)nband - y_band_mean * y_band_mean)
                         : 0.0);
        }
    }
    snprintf(path, sizeof(path), "%s/broken_band.csv", g_outdir);
    write_broken_band(path);

    valid = 1;
    if (censor || first_break < 0 || n_broken_final < TEN_NMIN_BROKEN ||
        end_effect)
        valid = 0;
    else if (strcmp(stop_reason, "post_peak") != 0 &&
             strcmp(stop_reason, "cascade") != 0)
        valid = 0; /* safety_cap / steps_cap: not a UCS capability lock point */

    snprintf(path, sizeof(path), "%s/ucs_break_summary.csv", g_outdir);
    sum = fopen(path, "w");
    if (sum) {
        fprintf(sum,
                "ft_MC_trial,ft_frozen,c_tmp,phi_tmp_deg,Ppeak,UCS_peak,eps_peak,"
                "first_break_step,y_break,end_effect,n_broken_final,n_T,n_S,n_TS,"
                "y_band_mean,y_band_std,censor,stop_reason,valid,UCS_target,"
                "kn,ks,rk,dt,dt_cfl,dt_over_cfl,note\n");
        fprintf(sum,
                "%.6e,0,%.6e,%.6e,%.6e,%.6e,%.6e,%d,%.6e,%d,%d,%d,%d,%d,%.6e,"
                "%.6e,%d,%s,%d,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,"
                "capability_only_not_cstar_phistar\n",
                (double)FT_BREAK, (double)CAL_MC_C, (double)CAL_MC_PHI_DEG,
                Ppeak, Ppeak / A, eps_peak, first_break, y_break, end_effect,
                n_broken_final, n_T, n_S, n_TS, y_band_mean, y_band_std, censor,
                stop_reason, valid, UCS_TARGET, (double)CAL_KN,
                (double)CAL_KS_OVER_KN * (double)CAL_KN, (double)CAL_KS_OVER_KN,
                dt, dt_cfl, dt / (dt_cfl + 1e-30));
        fclose(sum);
    }
    printf("[UCSB] ft_MC_trial=%.3ePa (NOT ft*) c_tmp=%.3e phi_tmp=%.1f "
           "UCS_peak=%.4e Pa (target %.3e report-only) Ppeak=%.4e "
           "eps_peak=%.3e nb=%d T/S/TS=%d/%d/%d y_band=%.3e+/-%.3e "
           "end=%d censor=%d stop=%s valid=%d kn=%.3e rk=%.3f\n",
           (double)FT_BREAK, (double)CAL_MC_C, (double)CAL_MC_PHI_DEG,
           Ppeak / A, UCS_TARGET, Ppeak, eps_peak, n_broken_final, n_T, n_S,
           n_TS, y_band_mean, y_band_std, end_effect, censor, stop_reason,
           valid, (double)CAL_KN, (double)CAL_KS_OVER_KN);
    return 0;
}
#endif /* BR2_BPM_CAL_UCS_BREAKING */

#ifdef BR2_BPM_CAL_DIRECT_SHEAR
/*
 * Controlled shear (doc 16 / Stage A):
 *   Phase N: compress to CAL_SIGMA_N; Phase S: ux + Fn servo.
 *   SB = MC trial; BLK = c_lock; ft immortal. Pathway only — no Brazilian.
 */
static int run_direct_shear(void)
{
    FILE *fp, *sum;
    char path[640];
    int step, shear_step = 0, first_break = -1, first_a = -1, first_c = -1;
    int end_effect = 0;
    int n_broken_final = 0, n_T = 0, n_S = 0, n_TS = 0;
    int n_brk_sb = 0, n_brk_blk = 0, n_brk_grip = 0;
    int valid = 0, censor = 0;
    int cascade = 0, nb_prev = -1;
    int phase_shear = 0;
    int n_sn_samp = 0;
    double F_prev = -1.0;
    double dt, H0 = CAL_H, A = CAL_W * CAL_THICKNESS;
    double uy = 0.0, ux = 0.0, uy_hold = 0.0;
    double Fbx, Fby, Ftx, Fty, Fn, Fs, sigma_n, tau;
    double sigma_n_at_peak = 0.0, tau_peak = 0.0, gamma_peak = 0.0;
    double sigma_n_sum = 0.0, sigma_n_mean = 0.0;
    double hold_err_max = 0.0, hold_err_at_peak = 0.0;
    double y_break = 0.0, y_abs_med = 0.0, dt_cfl;
    double sn_lp = 0.0;
    double *yabs_brk = NULL;
    int n_yabs = 0, yabs_cap = 0;
    int sn_lp_init = 0;
    int n_hold_try = 0, n_hold_miss = 0;
    int settle_ok_run = 0, n_settle = 0;
    int low_sn = ((double)CAL_SIGMA_N < (double)CAL_S0_LOW_SN) ? 1 : 0;
    int settled = low_sn ? 0 : 1; /* settle only for low-σn path */
    const double lp_a =
        low_sn ? (double)CAL_S0_LOW_LP_ALPHA : (double)CAL_S0_SN_LP_ALPHA;
    const int n_sub_max =
        low_sn ? (int)CAL_S0_LOW_N_SUB_MAX : (int)CAL_S0_N_SUB_MAX;
    const double servo_gain =
        low_sn ? (double)CAL_S0_LOW_SERVO_GAIN : (double)CAL_S0_SERVO_GAIN;
    const double vwall_fac =
        low_sn ? (double)CAL_S0_LOW_VWALL_FAC : (double)CAL_S0_VWALL_FAC;
    const double vmin_fac = low_sn ? (double)CAL_S0_LOW_VMIN_FAC : 0.0;
    const double dux_fac = low_sn ? (double)CAL_S0_LOW_DUX_FAC : 1.0;
    /* Effective axial stiffness estimate for servo (E~69 GPa * A / H). */
    const double k_ax = 69.0e9 * A / H0;
    const char *stop_reason = "steps_cap";
    const char *n_mode = CAL_S0_FORCE_SERVO ? "dual_loop" : "uylock";

    dt = compute_dt(&dt_cfl);
    proto_dt = dt;
    if (dt / (dt_cfl + 1e-30) > 0.40 + 1e-12) {
        fprintf(stderr, "[CAL] dt gate FAIL: dt/dt_cfl=%.3f > 0.40\n",
                dt / dt_cfl);
        return -2;
    }

    snprintf(path, sizeof(path), "%s/tau_gamma.csv", g_outdir);
    fp = fopen(path, "w");
    if (!fp) return -1;
    fprintf(fp,
            "step,phase,uy,ux,gamma,Fn,Fs,sigma_n,tau,n_broken,n_T,n_S,n_TS,"
            "n_brk_SB,n_brk_BLK,hold_err\n");

    printf("[S0] dual-loop servo mode=%s target_sn=%.3e gain=%.2f "
           "n_sub_max=%d lp=%.2f vwall_fac=%.1f vmin_fac=%.2f dux_fac=%.2f "
           "low_sn=%d h_sb=%.4e hold_tol=%.2f\n",
           n_mode, (double)CAL_SIGMA_N, servo_gain, n_sub_max, lp_a, vwall_fac,
           vmin_fac, dux_fac, low_sn, g_h_sb, (double)CAL_S0_HOLD_TOL);

    for (step = 0; step <= STEPS_CAP; ++step) {
        if (!phase_shear) {
            uy = V_LOAD * proto_dt * (double)step;
            drive_grips_xy(0.0, +0.5 * uy, 0.0, -0.5 * uy);
            sphere_clear_force();
            bond_compute_force();
            bond_check_break(step);
            dem_step();
            drive_grips_xy(0.0, +0.5 * uy, 0.0, -0.5 * uy);
            dem_damp();
            /* Enter shear every step (avoid SAMPLE_EVERY overshoot at low σn). */
            {
                double Fn_e, Fs_e, sn_e;
                s0_measure_sn_fs(A, &Fn_e, &Fs_e, &sn_e);
                if (sn_e >= (double)CAL_SIGMA_N) {
                    uy_hold = uy;
                    phase_shear = 1;
                    shear_step = 0;
                    ux = 0.0;
                    sn_lp = sn_e;
                    sn_lp_init = 1;
                    sigma_n = sn_e;
                    Fn = Fn_e;
                    Fs = Fs_e;
                    printf("[S0] enter shear sigma_n=%.3e (target %.3e) "
                           "uy=%.3e mode=dual_loop step=%d\n",
                           sn_e, (double)CAL_SIGMA_N, uy, step);
                } else if (fabs(uy) / H0 >= EPS_A_SAFE_UCSB) {
                    stop_reason = "safety_censor_no_normal";
                    censor = 1;
                    break;
                }
            }
        } else if (CAL_S0_FORCE_SERVO) {
            /* Dual loop: bounded normal recovery, then one ux increment (soft).
             * Low-σn: heavier LP, more sub-iters, min wall speed, settle first. */
            int n_sub, held = 0;
            double v_uy_max = vwall_fac * V_LOAD;
            double v_uy_min = vmin_fac * V_LOAD;
            double dux = V_LOAD * dt * dux_fac;
            int allow_ux = 1;

            for (n_sub = 0; n_sub < n_sub_max; ++n_sub) {
                double Fn_s, Fs_s, sn_raw, err, duy, hold_err;
                s0_measure_sn_fs(A, &Fn_s, &Fs_s, &sn_raw);
                if (!sn_lp_init) {
                    sn_lp = sn_raw;
                    sn_lp_init = 1;
                } else {
                    sn_lp = lp_a * sn_raw + (1.0 - lp_a) * sn_lp;
                }
                err = (double)CAL_SIGMA_N - sn_lp;
                hold_err = fabs(err) / ((double)CAL_SIGMA_N + 1e-30);
                if (hold_err <= (double)CAL_S0_HOLD_TOL) {
                    held = 1;
                    break;
                }
                duy = servo_gain * err * A / (k_ax + 1e-30);
                if (v_uy_min > 0.0 && fabs(duy) < v_uy_min * dt) {
                    duy = (err >= 0.0 ? 1.0 : -1.0) * v_uy_min * dt;
                }
                if (duy > v_uy_max * dt) duy = v_uy_max * dt;
                if (duy < -v_uy_max * dt) duy = -v_uy_max * dt;
                uy += duy;
                /* Allow mild unload (uy<0): post-break dilatancy can push
                 * σn above target; clamping uy>=0 freezes over-compression. */
                if (uy < -0.02 * H0) uy = -0.02 * H0;
                drive_grips_xy(-0.5 * ux, +0.5 * uy, +0.5 * ux, -0.5 * uy);
                sphere_clear_force();
                bond_compute_force();
                bond_check_break(step);
                dem_step();
                drive_grips_xy(-0.5 * ux, +0.5 * uy, +0.5 * ux, -0.5 * uy);
                dem_damp();
                /* Normal recovery must not burn STEPS_CAP: keep wall-clock
                 * via proto_time only; outer loop advances step once. */
                proto_time += dt;
            }
            /* Gate metric: |err| after normal sub-cycle, before ux step. */
            {
                double hold_pre =
                    fabs(sn_lp - (double)CAL_SIGMA_N) /
                    ((double)CAL_SIGMA_N + 1e-30);
                if (hold_pre > hold_err_max) hold_err_max = hold_pre;
                if (!held) {
                    n_hold_miss++;
                }
                n_hold_try++;
            }

            /* Soft settle: require consecutive held before first ux (low-σn). */
            if (!settled) {
                n_settle++;
                if (held)
                    settle_ok_run++;
                else
                    settle_ok_run = 0;
                if (settle_ok_run >= (int)CAL_S0_SETTLE_NEED) {
                    settled = 1;
                    printf("[S0] settle OK sn_lp=%.3e after %d cycles "
                           "(need %d held)\n",
                           sn_lp, n_settle, (int)CAL_S0_SETTLE_NEED);
                } else if (n_settle >= (int)CAL_S0_SETTLE_MAX) {
                    settled = 1; /* soft escape; hold gate still applies */
                    printf("[S0] settle soft-escape n=%d held_run=%d "
                           "sn_lp=%.3e\n",
                           n_settle, settle_ok_run, sn_lp);
                } else {
                    allow_ux = 0;
                }
            }

            if (allow_ux) {
                /* Soft throttle when still off-tol: slow ux, never hard-pause. */
                if (low_sn && !held)
                    dux *= (double)CAL_S0_LOW_DUX_MISS_FAC;
                ux += dux;
                shear_step++;
                drive_grips_xy(-0.5 * ux, +0.5 * uy, +0.5 * ux, -0.5 * uy);
                sphere_clear_force();
                bond_compute_force();
                bond_check_break(step);
                dem_step();
                drive_grips_xy(-0.5 * ux, +0.5 * uy, +0.5 * ux, -0.5 * uy);
                dem_damp();
            }
        } else {
            ux = V_LOAD * proto_dt * (double)shear_step;
            drive_grips_xy(-0.5 * ux, +0.5 * uy_hold, +0.5 * ux, -0.5 * uy_hold);
            sphere_clear_force();
            bond_compute_force();
            bond_check_break(step);
            dem_step();
            drive_grips_xy(-0.5 * ux, +0.5 * uy_hold, +0.5 * ux, -0.5 * uy_hold);
            dem_damp();
            shear_step++;
        }

        if (first_break < 0) {
            int b;
            for (b = 0; b < bond_num; ++b) {
                if (bond_active[b] == BOND_BROKEN && bond_break_step[b] == step) {
                    first_break = step;
                    first_a = bond_sphereA[b];
                    first_c = bond_sphereB[b];
                    y_break = 0.5 * (sphere_y[first_a] + sphere_y[first_c]);
                    if (g_is_bot[first_a] || g_is_top[first_a] ||
                        g_is_bot[first_c] || g_is_top[first_c])
                        end_effect = 1;
                    break;
                }
            }
        }

        if (step % SAMPLE_EVERY == 0 || first_break == step) {
            int nb, nT, nS, nTS, b;
            double gamma, hold_err = 0.0;
            s0_measure_sn_fs(A, &Fn, &Fs, &sigma_n);
            if (phase_shear) {
                if (!sn_lp_init) {
                    sn_lp = sigma_n;
                    sn_lp_init = 1;
                } else {
                    sn_lp = (double)CAL_S0_SN_LP_ALPHA * sigma_n +
                            (1.0 - (double)CAL_S0_SN_LP_ALPHA) * sn_lp;
                }
            }
            tau = Fs / A;
            gamma = fabs(ux) / H0;
            count_break_modes(&nb, &nT, &nS, &nTS);
            n_broken_final = nb;
            n_T = nT;
            n_S = nS;
            n_TS = nTS;

            n_brk_sb = n_brk_blk = n_brk_grip = 0;
            n_yabs = 0;
            for (b = 0; b < bond_num; ++b) {
                double yb;
                if (bond_active[b] != BOND_BROKEN) continue;
                if (g_bond_zone) {
                    if (g_bond_zone[b] == 1)
                        n_brk_sb++;
                    else if (g_bond_zone[b] == 0)
                        n_brk_blk++;
                    else
                        n_brk_grip++;
                }
                yb = 0.5 * (sphere_y[bond_sphereA[b]] +
                            sphere_y[bond_sphereB[b]]);
                if (n_yabs >= yabs_cap) {
                    int ncap = yabs_cap > 0 ? yabs_cap * 2 : 64;
                    double *ny = (double *)realloc(
                        yabs_brk, sizeof(double) * (size_t)ncap);
                    if (!ny) break;
                    yabs_brk = ny;
                    yabs_cap = ncap;
                }
                yabs_brk[n_yabs++] = fabs(yb);
            }
            if (phase_shear && (double)CAL_SIGMA_N > 0.0) {
                hold_err = fabs(sn_lp - (double)CAL_SIGMA_N) /
                           (double)CAL_SIGMA_N;
                /* hold_err_max is updated in dual-loop pre-ux; sample is log-only */
            }

            fprintf(fp,
                    "%d,%s,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%d,%d,%d,%d,"
                    "%d,%d,%.6e\n",
                    step, phase_shear ? "S" : "N", uy, ux, gamma, Fn, Fs,
                    sn_lp_init ? sn_lp : sigma_n, tau, nb, nT, nS, nTS,
                    n_brk_sb, n_brk_blk, hold_err);

            if (!phase_shear) {
                /* enter handled every-step above; keep sample log only */
                (void)0;
            } else {
                sigma_n_sum += (sn_lp_init ? sn_lp : sigma_n);
                n_sn_samp++;
                if (tau > tau_peak) {
                    tau_peak = tau;
                    sigma_n_at_peak = sn_lp_init ? sn_lp : sigma_n;
                    gamma_peak = gamma;
                    hold_err_at_peak = hold_err;
                }
                if (nb_prev >= 0 && nb > nb_prev && F_prev >= 0.0 &&
                    Fs < F_prev && first_break >= 0)
                    cascade++;
                else
                    cascade = 0;
                nb_prev = nb;
                F_prev = Fs;

                if (step % (SAMPLE_EVERY * 20) == 0)
                    printf("[S0] step=%d gamma=%.3e tau=%.3e sn_lp=%.3e "
                           "broken=%d SB/BLK=%d/%d hold_err=%.3f "
                           "shear_step=%d cascade=%d\n",
                           step, gamma, tau, sn_lp, nb, n_brk_sb, n_brk_blk,
                           hold_err, shear_step, cascade);

                if (tau_peak > 0.0 && first_break >= 0 &&
                    Fs < TEN_POSTPEAK_FRAC * (tau_peak * A)) {
                    stop_reason = "post_peak";
                    break;
                }
                /* Shear-only cascade: trend + mature SB damage.
                 * Avoid early local chains (e.g. 7/122) aborting before
                 * through-going band; Tension/UCS keep TEN_CASCADE_N alone. */
                {
                    double sb_frac =
                        (g_n_bond_sb > 0)
                            ? ((double)n_brk_sb / (double)g_n_bond_sb)
                            : 0.0;
                    if (cascade >= TEN_CASCADE_N &&
                        sb_frac >= (double)CAL_S0_CASCADE_SB_FRAC) {
                        stop_reason = "cascade";
                        break;
                    }
                }
                if (gamma >= GAMMA_SAFE_S0) {
                    if (first_break < 0 || n_broken_final < 1) {
                        stop_reason = "safety_censor_no_failure";
                        censor = 1;
                    } else {
                        stop_reason = "safety_cap_with_breaks";
                    }
                    break;
                }
            }
        }
        proto_time += dt;
    }
    fclose(fp);

    if (n_sn_samp > 0) sigma_n_mean = sigma_n_sum / (double)n_sn_samp;

    if (n_yabs > 0 && yabs_brk) {
        int i, j;
        for (i = 1; i < n_yabs; ++i) {
            double key = yabs_brk[i];
            j = i - 1;
            while (j >= 0 && yabs_brk[j] > key) {
                yabs_brk[j + 1] = yabs_brk[j];
                j--;
            }
            yabs_brk[j + 1] = key;
        }
        y_abs_med = yabs_brk[n_yabs / 2];
    }
    free(yabs_brk);

    snprintf(path, sizeof(path), "%s/broken_band.csv", g_outdir);
    write_broken_band(path);

    {
        double blk_frac =
            (n_broken_final > 0)
                ? ((double)n_brk_blk / (double)n_broken_final)
                : 0.0;
        int sb_ok = (n_yabs > 0 && y_abs_med <= 0.5 * g_h_sb + 1.0e-12);
        int hold_ok = (hold_err_max <= (double)CAL_S0_HOLD_TOL + 1.0e-12);
        int blk_ok = (blk_frac <= (double)CAL_S0_BLK_FRAC_MAX + 1.0e-12);
        int shear_moved = (shear_step > 10);

        valid = 1;
        if (censor || !phase_shear || first_break < 0 ||
            n_broken_final < TEN_NMIN_BROKEN || end_effect || !shear_moved)
            valid = 0;
        else if (strcmp(stop_reason, "post_peak") != 0 &&
                 strcmp(stop_reason, "cascade") != 0)
            valid = 0;
        else if (!hold_ok || !blk_ok || !sb_ok)
            valid = 0;

        snprintf(path, sizeof(path), "%s/shear_stageA_summary.csv", g_outdir);
        sum = fopen(path, "w");
        if (sum) {
            fprintf(sum,
                    "ft_Pa,c_trial,phi_trial_deg,c_BLK,sigma_n_target,"
                    "sigma_n_at_peak,sigma_n_mean_shear,tau_peak,gamma_peak,"
                    "hold_err_max,hold_err_at_peak,hold_ok,"
                    "first_break_step,y_first_break,y_abs_med_broken,"
                    "h_sb,sb_zone_ok,end_effect,"
                    "n_broken,n_brk_SB,n_brk_BLK,n_brk_grip,blk_frac,blk_ok,"
                    "n_bond_SB,n_bond_BLK,censor,stop_reason,valid,"
                    "phi_macro_ref,kn,ks,rk,W,H,normal_mode,note\n");
            fprintf(sum,
                    "%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,"
                    "%.6e,%.6e,%d,"
                    "%d,%.6e,%.6e,%.6e,%d,%d,"
                    "%d,%d,%d,%d,%.6e,%d,"
                    "%d,%d,%d,%s,%d,"
                    "%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%s,"
                    "stageA_pathway_trial_NOT_cstar_phistar\n",
                    (double)FT_BREAK, (double)CAL_MC_C, (double)CAL_MC_PHI_DEG,
                    (double)CAL_BLK_C, (double)CAL_SIGMA_N, sigma_n_at_peak,
                    sigma_n_mean, tau_peak, gamma_peak, hold_err_max,
                    hold_err_at_peak, hold_ok ? 1 : 0, first_break, y_break,
                    y_abs_med, g_h_sb, sb_ok ? 1 : 0, end_effect,
                    n_broken_final, n_brk_sb, n_brk_blk, n_brk_grip, blk_frac,
                    blk_ok ? 1 : 0, g_n_bond_sb, g_n_bond_blk, censor,
                    stop_reason, valid, PHI_MACRO_REF, (double)CAL_KN,
                    (double)CAL_KS_OVER_KN * (double)CAL_KN,
                    (double)CAL_KS_OVER_KN, (double)CAL_W, (double)CAL_H,
                    n_mode);
            fclose(sum);
        }

        printf("[S0] STAGE_A sn=%.3e tau_peak=%.3e hold_err_max=%.3f(%s) "
               "hold_miss=%d/%d SB/BLK_brk=%d/%d blk_frac=%.3f(%s) "
               "y_med=%.3e sb_ok=%d shear_step=%d stop=%s valid=%d "
               "(dual-loop pre-ux hold; pathway only; no Brazilian)\n",
               (double)CAL_SIGMA_N, tau_peak, hold_err_max,
               hold_ok ? "OK" : "FAIL", n_hold_miss, n_hold_try, n_brk_sb,
               n_brk_blk, blk_frac, blk_ok ? "OK" : "FAIL", y_abs_med,
               sb_ok ? 1 : 0, shear_step, stop_reason, valid);
    }
    return 0;
}
#endif /* BR2_BPM_CAL_DIRECT_SHEAR */

#ifdef BR2_BPM_CAL_BIAXIAL
/*
 * Biaxial shear-isolation (srv2):
 *   Lateral velocity closed-loop on low-pass sigma3.
 *   |err|/target >= HOLD_TOL => pause axial, recover confinement first.
 *   Areas: A1 = W*t, A3 = (H-2*grip_h)*t.
 */
static int run_biaxial(void)
{
    FILE *fp, *sum;
    char path[640];
    int step, ax_step = 0, first_break = -1, first_a = -1, first_c = -1;
    int end_effect = 0;
    int n_broken_final = 0, n_T = 0, n_S = 0, n_TS = 0;
    int valid = 0, censor = 0;
    int cascade = 0, nb_prev = -1;
    int phase_axial = 0;
    int n_s3_samp = 0, settle_ok = 0, resume_ok = 0;
    int pause_axial = 0, n_pause = 0, runaway = 0, runaway_n = 0;
    double F_prev = -1.0;
    double dt, H0 = CAL_H, A1 = CAL_W * CAL_THICKNESS;
    double H_free = CAL_H - 2.0 * g_grip_h;
    double A3, ux = 0.0, uy = 0.0;
    double FL, FR, FB, FT, F1, F3, sigma1, sigma3, sigma3_lp = 0.0;
    double v_wall = 0.0, ax_fac = 0.0;
    double sigma1_peak = 0.0, sigma3_at_peak = 0.0, eps_peak = 0.0;
    double sigma3_sum = 0.0, sigma3_mean = 0.0, y_break = 0.0, dt_cfl;
    double hold_err_max = 0.0;
    const double v_wall_max = (double)CAL_BX_VWALL_FAC * V_LOAD;
    const double v_wall_unload = (double)CAL_BX_VWALL_UNLOAD_FAC * V_LOAD;
    const double Kp = V_LOAD / (0.10 * (double)CAL_SIGMA_3 + 1e-30);
    const char *stop_reason = "steps_cap";

    if (H_free < 0.5 * CAL_H) H_free = 0.5 * CAL_H;
    A3 = H_free * CAL_THICKNESS;

    dt = compute_dt(&dt_cfl);
    proto_dt = dt;
    if (dt / (dt_cfl + 1e-30) > 0.40 + 1e-12) {
        fprintf(stderr, "[CAL] dt gate FAIL: dt/dt_cfl=%.3f > 0.40\n",
                dt / dt_cfl);
        return -2;
    }

    snprintf(path, sizeof(path), "%s/sigma_path.csv", g_outdir);
    fp = fopen(path, "w");
    if (!fp) return -1;
    fprintf(fp,
            "step,phase,pause,ux,uy,v_wall,eps_a,F1,F3,sigma1,sigma3,sigma3_lp,"
            "hold_err,n_broken,n_T,n_S,n_TS\n");

    printf("[BX] srv2 ft=IMMORTAL c=%.3e phi=%.1f s3_target=%.3e "
           "hold_tol=%.2f vwall_max=%.3e Kp=%.3e\n",
           (double)CAL_MC_C, (double)CAL_MC_PHI_DEG, (double)CAL_SIGMA_3,
           (double)CAL_BX_HOLD_TOL, v_wall_max, Kp);

    for (step = 0; step <= STEPS_CAP; ++step) {
        double err, hold_err, v_cmd, dv, dux, eps_a;
        int nb = 0, nT = 0, nS = 0, nTS = 0;

        drive_biax(+0.5 * ux, -0.5 * ux, phase_axial ? +0.5 * uy : 0.0,
                   phase_axial ? -0.5 * uy : 0.0);
        sphere_clear_force();
        bond_compute_force();
        grip_reaction_biax(&FL, &FR, &FB, &FT);
        F1 = 0.5 * (fabs(FB) + fabs(FT));
        /* Confinement = compression only (left fx<0, right fx>0).
         * fabs would count wall-pull tension as sigma3 and runaway on expand. */
        F3 = 0.5 * (((FL < 0.0) ? -FL : 0.0) + ((FR > 0.0) ? FR : 0.0));
        sigma1 = F1 / A1;
        sigma3 = F3 / A3;
        if (step == 0)
            sigma3_lp = sigma3;
        else
            sigma3_lp = (1.0 - (double)CAL_BX_LP_ALPHA) * sigma3_lp +
                        (double)CAL_BX_LP_ALPHA * sigma3;

        err = (double)CAL_SIGMA_3 - sigma3_lp;
        hold_err = fabs(err) / ((double)CAL_SIGMA_3 + 1e-30);

        v_cmd = Kp * err;
        {
            double vmax = (err < 0.0) ? v_wall_unload : v_wall_max;
            if (v_cmd > vmax) v_cmd = vmax;
            if (v_cmd < -vmax) v_cmd = -vmax;
        }
        dv = v_cmd - v_wall;
        {
            double dv_max = 2.0 * V_LOAD;
            if (dv > dv_max) dv = dv_max;
            if (dv < -dv_max) dv = -dv_max;
        }
        v_wall += dv;
        dux = v_wall * dt;
        {
            double dux_cap = v_wall_unload * dt;
            if (dux > dux_cap) dux = dux_cap;
            if (dux < -dux_cap) dux = -dux_cap;
        }
        ux += dux;
        {
            double ux_min = -0.05 * CAL_W; /* allow wall expansion (unload) */
            double ux_max = 0.20 * CAL_W;
            if (ux < ux_min) {
                ux = ux_min;
                if (v_wall < 0.0) v_wall = 0.0;
            }
            if (ux > ux_max) {
                ux = ux_max;
                if (v_wall > 0.0) v_wall = 0.0;
            }
        }

        pause_axial = 0;
        ax_fac = 0.0;
        if (phase_axial) {
            if (hold_err >= (double)CAL_BX_HOLD_TOL) {
                pause_axial = 1;
                resume_ok = 0;
                n_pause++;
                ax_fac = 0.0;
            } else if (resume_ok < CAL_BX_RESUME_N) {
                resume_ok++;
                pause_axial = 1;
                ax_fac = 0.0;
            } else {
                ax_fac = 1.0;
            }
            if (sigma3_lp > 3.0 * (double)CAL_SIGMA_3) {
                runaway_n++;
                if (runaway_n >= CAL_BX_RUNAWAY_N) {
                    runaway = 1;
                    stop_reason = "servo_runaway_s3";
                    censor = 1;
                    break;
                }
            } else {
                runaway_n = 0;
            }
        }

        if (phase_axial && ax_fac > 0.0) {
            ax_step++;
            uy = V_LOAD * proto_dt * (double)ax_step;
        }
        drive_biax(+0.5 * ux, -0.5 * ux, phase_axial ? +0.5 * uy : 0.0,
                   phase_axial ? -0.5 * uy : 0.0);

        sphere_clear_force();
        bond_compute_force();
        bond_check_break(step);
        dem_step();
        drive_biax(+0.5 * ux, -0.5 * ux, phase_axial ? +0.5 * uy : 0.0,
                   phase_axial ? -0.5 * uy : 0.0);
        dem_damp();

        if (first_break < 0) {
            int b;
            for (b = 0; b < bond_num; ++b) {
                if (bond_active[b] == BOND_BROKEN && bond_break_step[b] == step) {
                    first_break = step;
                    first_a = bond_sphereA[b];
                    first_c = bond_sphereB[b];
                    y_break = 0.5 * (sphere_y[first_a] + sphere_y[first_c]);
                    if (g_is_bot[first_a] || g_is_top[first_a] ||
                        g_is_bot[first_c] || g_is_top[first_c] ||
                        g_is_left[first_a] || g_is_right[first_a] ||
                        g_is_left[first_c] || g_is_right[first_c])
                        end_effect = 1;
                    break;
                }
            }
        }

        if (step % SAMPLE_EVERY == 0 || first_break == step) {
            sphere_clear_force();
            bond_compute_force();
            grip_reaction_biax(&FL, &FR, &FB, &FT);
            F1 = 0.5 * (fabs(FB) + fabs(FT));
            F3 = 0.5 * (((FL < 0.0) ? -FL : 0.0) + ((FR > 0.0) ? FR : 0.0));
            sigma1 = F1 / A1;
            sigma3 = F3 / A3;
            eps_a = fabs(uy) / H0;
            count_break_modes(&nb, &nT, &nS, &nTS);
            n_broken_final = nb;
            n_T = nT;
            n_S = nS;
            n_TS = nTS;
            fprintf(fp,
                    "%d,%s,%d,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,"
                    "%.6e,%d,%d,%d,%d\n",
                    step, phase_axial ? (pause_axial ? "PAUSE" : "AX") : "S3",
                    pause_axial, ux, uy, v_wall, eps_a, F1, F3, sigma1, sigma3,
                    sigma3_lp, hold_err, nb, nT, nS, nTS);

            if (!phase_axial) {
                if (hold_err < (double)CAL_BX_HOLD_TOL &&
                    sigma3_lp > 0.5 * (double)CAL_SIGMA_3)
                    settle_ok++;
                else
                    settle_ok = 0;
                if (settle_ok >= CAL_BX_SETTLE_N) {
                    phase_axial = 1;
                    ax_step = 0;
                    uy = 0.0;
                    v_wall = 0.0;
                    resume_ok = CAL_BX_RESUME_N;
                    printf("[BX] enter axial s3_lp=%.3e (target %.3e) "
                           "hold_err=%.3f ux=%.3e step=%d\n",
                           sigma3_lp, (double)CAL_SIGMA_3, hold_err, ux, step);
                } else if (fabs(ux) / CAL_W >= EPS_A_SAFE_BIAX) {
                    stop_reason = "safety_censor_no_confinement";
                    censor = 1;
                    break;
                }
            } else {
                if (hold_err > hold_err_max) hold_err_max = hold_err;
                sigma3_sum += sigma3_lp;
                n_s3_samp++;
                /* Peak/post-peak/cascade even during PAUSE: failure often
                 * drops F while axial is held for sigma3 recovery. */
                if (sigma1 > sigma1_peak) {
                    sigma1_peak = sigma1;
                    sigma3_at_peak = sigma3_lp;
                    eps_peak = eps_a;
                }
                if (nb_prev >= 0 && nb > nb_prev && F_prev >= 0.0 &&
                    F1 < F_prev && first_break >= 0)
                    cascade++;
                else
                    cascade = 0;
                nb_prev = nb;
                F_prev = F1;

                if (step % (SAMPLE_EVERY * 20) == 0)
                    printf("[BX] step=%d eps=%.3e s1=%.3e s3_lp=%.3e "
                           "hold=%.3f pause=%d broken=%d T/S/TS=%d/%d/%d "
                           "cascade=%d\n",
                           step, eps_a, sigma1, sigma3_lp, hold_err,
                           pause_axial, nb, nT, nS, nTS, cascade);

                if (sigma1_peak > 0.0 && first_break >= 0 &&
                    F1 < TEN_POSTPEAK_FRAC * (sigma1_peak * A1)) {
                    stop_reason = "post_peak";
                    break;
                }
                if (cascade >= TEN_CASCADE_N) {
                    stop_reason = "cascade";
                    break;
                }
                if (eps_a >= EPS_A_SAFE_BIAX) {
                    if (first_break < 0 || n_broken_final < 1) {
                        stop_reason = "safety_censor_no_failure";
                        censor = 1;
                    } else {
                        stop_reason = "safety_cap_with_breaks";
                    }
                    break;
                }
            }
        }
        proto_time += dt;
    }
    fclose(fp);

    if (n_s3_samp > 0) sigma3_mean = sigma3_sum / (double)n_s3_samp;

    snprintf(path, sizeof(path), "%s/broken_band.csv", g_outdir);
    write_broken_band(path);

    {
        double hold_mean =
            fabs(sigma3_mean - (double)CAL_SIGMA_3) /
            ((double)CAL_SIGMA_3 + 1e-30);
        double sfrac =
            (n_broken_final > 0)
                ? ((double)(n_S + n_TS) / (double)n_broken_final)
                : 0.0;

        valid = 1;
        if (censor || runaway || !phase_axial || first_break < 0 ||
            n_broken_final < TEN_NMIN_BROKEN || end_effect)
            valid = 0;
        else if (strcmp(stop_reason, "post_peak") != 0 &&
                 strcmp(stop_reason, "cascade") != 0)
            valid = 0;
        else if (hold_mean >= (double)CAL_BX_HOLD_TOL)
            valid = 0;
        else if (sfrac < 0.5)
            valid = 0;

        snprintf(path, sizeof(path), "%s/biax_summary.csv", g_outdir);
        sum = fopen(path, "w");
        if (sum) {
            fprintf(sum,
                    "ft_immortal,c_trial,phi_Bond_deg,sigma3_target,"
                    "sigma3_at_peak,sigma3_mean_axial,sigma1_peak,eps_peak,"
                    "first_break_step,y_break,end_effect,n_broken_final,n_T,"
                    "n_S,n_TS,S_frac,hold_err,hold_err_max,n_pause,runaway,"
                    "censor,stop_reason,valid,servo,kn,ks,rk,note\n");
            fprintf(sum,
                    "1,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%d,%.6e,%d,%d,%d,%d,"
                    "%d,%.6e,%.6e,%.6e,%d,%d,%d,%s,%d,srv2,%.6e,%.6e,%.6e,"
                    "ft_immortal_shear_isolation_servo_v2\n",
                    (double)CAL_MC_C, (double)CAL_MC_PHI_DEG,
                    (double)CAL_SIGMA_3, sigma3_at_peak, sigma3_mean,
                    sigma1_peak, eps_peak, first_break, y_break, end_effect,
                    n_broken_final, n_T, n_S, n_TS, sfrac, hold_mean,
                    hold_err_max, n_pause, runaway, censor, stop_reason, valid,
                    (double)CAL_KN, (double)CAL_KS_OVER_KN * (double)CAL_KN,
                    (double)CAL_KS_OVER_KN);
            fclose(sum);
        }
        printf("[BX] srv2 ft=IMMORTAL c=%.3e phi=%.1f s3_tgt=%.3e "
               "s3_mean=%.3e s1_peak=%.3e hold=%.3f hold_max=%.3f "
               "nb=%d T/S/TS=%d/%d/%d n_pause=%d runaway=%d stop=%s valid=%d\n",
               (double)CAL_MC_C, (double)CAL_MC_PHI_DEG, (double)CAL_SIGMA_3,
               sigma3_mean, sigma1_peak, hold_mean, hold_err_max,
               n_broken_final, n_T, n_S, n_TS, n_pause, runaway, stop_reason,
               valid);
    }
    return 0;
}
#endif /* BR2_BPM_CAL_BIAXIAL */

#endif /* UCS_BREAKING || DIRECT_SHEAR || BIAXIAL */

#ifdef BR2_BPM_CAL_DIRECT_TENSION
static int run_direct_tension(void)
{
    FILE *fp, *sum;
    char path[640];
    int step, first_break = -1, first_a = -1, first_c = -1;
    int end_effect = 0;
    int n_broken_final = 0, valid = 0, censor = 0;
    int cascade = 0, nb_prev = -1;
    double F_prev = -1.0;
    double dt, H0 = CAL_H, W0 = CAL_W, A = CAL_W * CAL_THICKNESS;
    double uy = 0.0, eps_a, eps_lat, Fbot, Ftop, F, sig;
    double Ppeak = 0.0, eps_peak = 0.0, y_break = 0.0;
    const char *stop_reason = "steps_cap";

    dt = compute_dt(NULL);
    proto_dt = dt;
    snprintf(path, sizeof(path), "%s/sigma_eps.csv", g_outdir);
    fp = fopen(path, "w");
    if (!fp) return -1;
    fprintf(fp, "step,uy,eps_a,eps_lat,F_avg,sigma,n_broken\n");

    for (step = 0; step <= STEPS_CAP; ++step) {
        uy = V_LOAD * proto_dt * (double)step;
        drive_grips(-0.5 * uy, +0.5 * uy);
        sphere_clear_force();
        bond_compute_force();
        bond_check_break(step);
        dem_step();
        drive_grips(-0.5 * uy, +0.5 * uy);
        dem_damp();

        if (first_break < 0) {
            int b;
            for (b = 0; b < bond_num; ++b) {
                if (bond_active[b] == BOND_BROKEN && bond_break_step[b] == step) {
                    first_break = step;
                    first_a = bond_sphereA[b];
                    first_c = bond_sphereB[b];
                    y_break = 0.5 * (sphere_y[first_a] + sphere_y[first_c]);
                    if (g_is_bot[first_a] || g_is_top[first_a] ||
                        g_is_bot[first_c] || g_is_top[first_c])
                        end_effect = 1;
                    break;
                }
            }
        }

        if (step % SAMPLE_EVERY == 0 || first_break == step) {
            int nb = 0, b;
            sphere_clear_force();
            bond_compute_force();
            grip_reaction(&Fbot, &Ftop);
            F = 0.5 * (fabs(Fbot) + fabs(Ftop));
            measure_strains(H0, W0, &eps_a, &eps_lat);
            eps_a = fabs(eps_a);
            sig = F / A;
            for (b = 0; b < bond_num; ++b)
                if (bond_active[b] == BOND_BROKEN) nb++;
            n_broken_final = nb;
            fprintf(fp, "%d,%.6e,%.6e,%.6e,%.6e,%.6e,%d\n", step, uy, eps_a,
                    eps_lat, F, sig, nb);
            if (F > Ppeak) {
                Ppeak = F;
                eps_peak = eps_a;
            }
            if (nb_prev >= 0 && nb > nb_prev && F_prev >= 0.0 && F < F_prev &&
                first_break >= 0)
                cascade++;
            else
                cascade = 0;
            nb_prev = nb;
            F_prev = F;

            if (step % (SAMPLE_EVERY * 20) == 0)
                printf("[TEN] step=%d eps=%.3e F=%.3e broken=%d cascade=%d\n",
                       step, eps_a, F, nb, cascade);

            if (Ppeak > 0.0 && first_break >= 0 &&
                F < TEN_POSTPEAK_FRAC * Ppeak) {
                stop_reason = "post_peak";
                break;
            }
            if (cascade >= TEN_CASCADE_N) {
                stop_reason = "cascade";
                break;
            }
        }
        proto_time += dt;
        if (fabs(uy) / H0 >= EPS_A_SAFE_TENS) {
            if (first_break < 0 || n_broken_final < 1) {
                stop_reason = "safety_censor_no_failure";
                censor = 1;
            } else {
                stop_reason = "safety_cap_with_breaks";
            }
            break;
        }
    }
    fclose(fp);

    valid = 1;
    if (censor || first_break < 0 || n_broken_final < TEN_NMIN_BROKEN ||
        end_effect)
        valid = 0;
    else if (strcmp(stop_reason, "post_peak") != 0 &&
             strcmp(stop_reason, "cascade") != 0)
        valid = 0; /* safety_cap_with_breaks / steps_cap: not mapped as UTS */

    snprintf(path, sizeof(path), "%s/tension_summary.csv", g_outdir);
    sum = fopen(path, "w");
    if (sum) {
        fprintf(sum,
                "Ft_micro,Ppeak,sigma_t_macro,eps_peak,first_break_step,"
                "y_break,end_effect,n_broken_final,censor,stop_reason,valid,"
                "SIGMA_T_TARGET,kn,ks,rk,law,ft_unit,c_placeholder,phi_placeholder\n");
        fprintf(sum,
                "%.6e,%.6e,%.6e,%.6e,%d,%.6e,%d,%d,%d,%s,%d,%.6e,%.6e,%.6e,"
                "%.6e,%s,%s,%.6e,%.6e\n",
                (double)FT_BREAK, Ppeak, Ppeak / A, eps_peak, first_break,
                y_break, end_effect, n_broken_final, censor, stop_reason, valid,
                SIGMA_T_TARGET, (double)CAL_KN,
                (double)CAL_KS_OVER_KN * (double)CAL_KN, (double)CAL_KS_OVER_KN,
#ifdef CAL_USE_MC_BOND
                "MC", "Pa", (double)CAL_MC_C_SHEAR_OFF,
                (double)CAL_MC_PHI_SHEAR_OFF
#else
                "CS", "N", 0.0, 0.0
#endif
        );
        fclose(sum);
    }
#ifdef CAL_USE_MC_BOND
    printf("[TEN] ft=%.6e Pa (NOT N) sigma_t=%.4e Pa peakF=%.4e nb=%d end=%d "
           "censor=%d stop=%s valid=%d target=%.3e kn=%.3e rk=%.3f law=MC "
           "shear=OFF\n",
           (double)FT_BREAK, Ppeak / A, Ppeak, n_broken_final, end_effect,
           censor, stop_reason, valid, SIGMA_T_TARGET, (double)CAL_KN,
           (double)CAL_KS_OVER_KN);
#else
    printf("[TEN] Ft=%.0f sigma_t=%.4e Pa peakF=%.4e nb=%d end=%d censor=%d "
           "stop=%s valid=%d target=%.3e kn=%.3e rk=%.3f\n",
           (double)FT_BREAK, Ppeak / A, Ppeak, n_broken_final, end_effect,
           censor, stop_reason, valid, SIGMA_T_TARGET, (double)CAL_KN,
           (double)CAL_KS_OVER_KN);
#endif
    return 0;
}
#endif

int main(void)
{
    double ft =
#if defined(BR2_BPM_CAL_DIRECT_TENSION) || defined(BR2_BPM_CAL_UCS_BREAKING) || \
    defined(BR2_BPM_CAL_DIRECT_SHEAR) || defined(BR2_BPM_CAL_BIAXIAL)
        (double)FT_BREAK;
#else
        FT_IMMORTAL;
#endif
    make_outdir();
    printf("[CAL] out=%s kn=%.3e FIXED (emergent E,nu — not input E=60GPa)\n",
           g_outdir, CAL_KN);
#ifdef BR2_BPM_CAL_BIAXIAL
    printf("[CAL] law=MC-Bond BIAXIAL shear-isolation; ft=IMMORTAL(%.3e Pa); "
           "c_trial=%.3e (NOT cstar); phi_Bond=%.1fdeg (NOT phistar); "
           "sigma3=%.3e; no S0; no Brazilian\n",
           (double)FT_BREAK, (double)CAL_MC_C, (double)CAL_MC_PHI_DEG,
           (double)CAL_SIGMA_3);
#elif defined(BR2_BPM_CAL_DIRECT_SHEAR)
    printf("[CAL] law=MC-Bond CONTROLLED SHEAR Stage-A; "
           "ft=%.3e Pa (immortal isolate); "
           "c_trial=%.3e NOT cstar; phi_trial=%.1f NOT phistar; "
           "BLK c_lock=%.3e; SB=%.1f*d; W=%.3f H=%.3f; "
           "sigma_n=%.3e; normal=%s; no Brazilian\n",
           (double)FT_BREAK, (double)CAL_MC_C, (double)CAL_MC_PHI_DEG,
           (double)CAL_BLK_C, (double)CAL_S0_SB_NLAYERS, (double)CAL_W,
           (double)CAL_H, (double)CAL_SIGMA_N,
           (CAL_S0_FORCE_SERVO ? "force_servo" : "uy_lock"));
#elif defined(BR2_BPM_CAL_UCS_BREAKING)
    printf("[CAL] law=MC-Bond UCS BREAKING capability; "
           "ft_MC_trial=%.3e Pa (NOT frozen ft*); "
           "c_tmp=%.3e phi_tmp=%.1fdeg (NOT cstar/phistar); "
           "UCS_target=%.3e report-only; no Brazilian\n",
           (double)FT_BREAK, (double)CAL_MC_C, (double)CAL_MC_PHI_DEG,
           UCS_TARGET);
#elif defined(CAL_USE_MC_BOND)
    printf("[CAL] law=MC-Bond (CS elastic + MC fracture); ft in Pa; "
           "c/phi NOT calibrated (shear OFF for this regression)\n");
#else
    printf("[CAL] law=CS (Ft in N)\n");
#endif
    printf("[CAL] LDB benchmark: SIGMA_T_TARGET=%.3e Pa; UCS_TARGET=%.3e Pa; "
           "E contrast 68-69 GPa; nu=0.26; BTS=8.8 MPa not used for Ft*\n",
           SIGMA_T_TARGET, UCS_TARGET);
    if (setup_pack_and_bonds(ft) != 0) {
        fprintf(stderr, "[CAL] setup failed\n");
        return 1;
    }
#ifdef BR2_BPM_CAL_UCS_ELASTIC
    if (run_ucs_elastic() != 0) return 2;
#elif defined(BR2_BPM_CAL_UCS_BREAKING)
    if (run_ucs_breaking() != 0) return 2;
#elif defined(BR2_BPM_CAL_DIRECT_SHEAR)
    if (run_direct_shear() != 0) return 2;
#elif defined(BR2_BPM_CAL_BIAXIAL)
    if (run_biaxial() != 0) return 2;
#else
    if (run_direct_tension() != 0) return 2;
#endif
    prototype_finalize();
    return 0;
}
