/*
 * BPM_PACKED Stage C — pure DEM end-force cantilever QS (final check).
 * Freeze: Stage A packing + CONTACT + PARALLEL_MIN v0.1 + B.1 scales
 *   s_n=2.84, s_s=1.21, s_b=0.50
 * Single QS run; no param sweep; no err_EB hard gate; no retune.
 * No T10/V2/BR2; no SC/T4.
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
#include "bond_pb.h"
#include "sphere_pack_box_dense.h"
#include "candidate_pair.h"
#include "interaction_build.h"
#include "interaction_pp_law.h"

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

#define OUT_DIR      "Result/Bond_PB_BPM_Packed"
#define L_BEAM       1.0
#define W_BEAM       0.01
#define H_BEAM       0.01
#define R_SPH        0.0008
#define RHO_MAT      2000.0
#define E_MAT        6.0e10
#define NU_MAT       0.20
#define FZ           (-1.0)
#define PHI_TARGET   0.50
#define PACK_SEED    20260825u
#define GAP_TOL      1.0e-9
#define RCUT_FAC     2.2
#define PACK_STAGES  220
#define PACK_ITER    50
#define PACK_PUSH    0.55
#define PACK_R0      0.42
#define PACK_DR      0.008

#define S_N          2.84
#define S_S          1.21
#define S_B          0.50

#define FACE_TOL_FAC 1.5
#define NBIN_XW      40

#define T_RAMP_SHORT 5.0e-2
#define T_END_SHORT  8.0e-2
#define T_RAMP_FULL  5.0e-2
#define T_END_FULL   2.0e-1
#define T_MIN        5.0e-2
#define SAMPLE       2000
#define STEPS_CAP    8000000
#define STEPS_CAP_SHORT 2000000
#define DEM_DAMP     0.995
#define RESID_TOL    0.05
#define KE_SE_TOL    1.0e-2
#define RZ_TOL       0.15
#define TIP_RATE_TOL 1.0e-5
#define NBIN_FCUT    20
/* Inertial scale for QS only (statics unchanged; speeds critical dt). */
#define QS_MASS_FAC  1.0e4

static double *g_x0, *g_y0, *g_z0, *g_thy;
static double *g_kn0, *g_ks0;
static double *g_fbx, *g_fby, *g_fbz;
static int *g_is_fixed, *g_is_tip;
static int g_fixed_n, g_tip_n;
static double g_R, g_xmin, g_xmax;

static void ensure_dirs(void)
{
    MKDIR("Result");
    MKDIR(OUT_DIR);
    MKDIR(OUT_DIR "/report");
    MKDIR(OUT_DIR "/curve");
}

static double I_cont(void)
{
    return W_BEAM * H_BEAM * H_BEAM * H_BEAM / 12.0;
}
static double EI_cont(void) { return E_MAT * I_cont(); }
static double tip_eb(void)
{
    return FZ * L_BEAM * L_BEAM * L_BEAM / (3.0 * EI_cont());
}
static double w_eb_at_x(double x)
{
    /* cantilever: w(x) = F x^2 (3L-x) / (6 EI), F=FZ (signed) */
    return FZ * x * x * (3.0 * L_BEAM - x) / (6.0 * EI_cont());
}
static double face_band(void) { return FACE_TOL_FAC * 2.0 * g_R; }

static void free_all(void)
{
    free(g_x0); free(g_y0); free(g_z0); free(g_thy);
    free(g_kn0); free(g_ks0);
    free(g_fbx); free(g_fby); free(g_fbz);
    free(g_is_fixed); free(g_is_tip);
    g_x0 = g_y0 = g_z0 = g_thy = g_kn0 = g_ks0 = 0;
    g_fbx = g_fby = g_fbz = 0;
    g_is_fixed = g_is_tip = 0;
}

static int capture_x0(void)
{
    int i;
    size_t n = (size_t)sphere_num;
    free(g_x0); free(g_y0); free(g_z0); free(g_thy);
    g_x0 = (double *)malloc(n * sizeof(double));
    g_y0 = (double *)malloc(n * sizeof(double));
    g_z0 = (double *)malloc(n * sizeof(double));
    g_thy = (double *)calloc(n, sizeof(double));
    if (!g_x0 || !g_y0 || !g_z0 || !g_thy) return -1;
    for (i = 0; i < sphere_num; ++i) {
        g_x0[i] = sphere_x[i];
        g_y0[i] = sphere_y[i];
        g_z0[i] = sphere_z[i];
    }
    return 0;
}

static int capture_base_stiff(void)
{
    int b;
    free(g_kn0); free(g_ks0);
    g_kn0 = (double *)malloc(sizeof(double) * (size_t)bond_num);
    g_ks0 = (double *)malloc(sizeof(double) * (size_t)bond_num);
    if (!g_kn0 || !g_ks0) return -1;
    for (b = 0; b < bond_num; ++b) {
        g_kn0[b] = bond_pb_kn[b];
        g_ks0[b] = bond_pb_ks[b];
    }
    return 0;
}

static void apply_b1_scales(void)
{
    int b;
    proto_pb_bending_scale = S_B;
    for (b = 0; b < bond_num; ++b) {
        bond_pb_kn[b] = g_kn0[b] * S_N;
        bond_pb_ks[b] = g_ks0[b] * S_S;
        if (bond_kn) bond_kn[b] = bond_pb_kn[b] * bond_A[b];
        if (bond_ks) bond_ks[b] = bond_pb_ks[b] * bond_A[b];
    }
}

static void mark_bc(void)
{
    int i;
    double band = face_band();
    g_fixed_n = g_tip_n = 0;
    g_xmin = g_x0[0];
    g_xmax = g_x0[0];
    for (i = 1; i < sphere_num; ++i) {
        if (g_x0[i] < g_xmin) g_xmin = g_x0[i];
        if (g_x0[i] > g_xmax) g_xmax = g_x0[i];
    }
    for (i = 0; i < sphere_num; ++i) {
        g_is_fixed[i] = g_is_tip[i] = 0;
        if (g_x0[i] - g_xmin <= band) {
            g_is_fixed[i] = 1;
            sphere_motion_mode[i] = MOTION_UNSET;
            g_fixed_n++;
        } else if (g_xmax - g_x0[i] <= band) {
            g_is_tip[i] = 1;
            sphere_motion_mode[i] = MOTION_FREE;
            g_tip_n++;
        } else {
            sphere_motion_mode[i] = MOTION_FREE;
        }
    }
}

static void apply_tip_load(double Fnow)
{
    int i;
    double fi;
    if (g_tip_n <= 0) return;
    fi = Fnow / (double)g_tip_n;
    for (i = 0; i < sphere_num; ++i)
        if (g_is_tip[i]) sphere_fz[i] += fi;
}

/* Smooth ramp 0→1: sin²(π/2·u), u=t/T_ramp */
static double ramp_factor(double t, double T_ramp)
{
    double u, s;
    if (t >= T_ramp) return 1.0;
    if (t <= 0.0) return 0.0;
    u = t / T_ramp;
    s = sin(0.5 * M_PI * u);
    return s * s;
}

static double ramp_P(double t, double T_ramp)
{
    return FZ * ramp_factor(t, T_ramp);
}

static void snapshot_bond_forces(void)
{
    int i;
    sphere_clear_force();
    pp_apply_interaction_law();
    for (i = 0; i < sphere_num; ++i) {
        g_fbx[i] = sphere_fx[i];
        g_fby[i] = sphere_fy[i];
        g_fbz[i] = sphere_fz[i];
    }
}

/* F_cut_z at x_cut: sum bond forces on all nodes with x0 > x_cut (tip-side). */
static double fcut_z_at(double x_cut)
{
    int i;
    double s = 0.0;
    for (i = 0; i < sphere_num; ++i)
        if (g_x0[i] > x_cut) s += g_fbz[i];
    return s;
}

static void fcut_profile(double *fz_out, int nbin)
{
    int k;
    double span = g_xmax - g_xmin;
    for (k = 0; k < nbin; ++k) {
        double x_cut = g_xmin + (k + 1) * span / (double)nbin;
        fz_out[k] = fcut_z_at(x_cut);
    }
}

static void reset_qs_state(void)
{
    int i, b;
    proto_time = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        sphere_x[i] = g_x0[i];
        sphere_y[i] = g_y0[i];
        sphere_z[i] = g_z0[i];
        sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
        if (sphere_wx)
            sphere_wx[i] = sphere_wy[i] = sphere_wz[i] = 0.0;
        g_thy[i] = 0.0;
    }
    for (b = 0; b < bond_num; ++b) {
        bond_usx[b] = bond_usy[b] = bond_usz[b] = 0.0;
        bond_thbx[b] = bond_thby[b] = bond_thbz[b] = 0.0;
        bond_tht[b] = 0.0;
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
        if (sphere_wx) {
            sphere_wx[i] *= DEM_DAMP;
            sphere_wy[i] *= DEM_DAMP;
            sphere_wz[i] *= DEM_DAMP;
        }
    }
}

static void pin_fixed(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        if (!g_is_fixed[i]) continue;
        sphere_x[i] = g_x0[i];
        sphere_y[i] = g_y0[i];
        sphere_z[i] = g_z0[i];
        sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
        if (sphere_wx)
            sphere_wx[i] = sphere_wy[i] = sphere_wz[i] = 0.0;
        g_thy[i] = 0.0;
    }
}

static void accum_thy(double dt)
{
    int i;
    if (!sphere_wy) return;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        g_thy[i] += sphere_wy[i] * dt;
    }
}

static double tip_uz(void)
{
    int i, n = 0;
    double s = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        if (!g_is_tip[i]) continue;
        s += sphere_z[i] - g_z0[i];
        n++;
    }
    return (n > 0) ? s / (double)n : 0.0;
}

static double kinetic(void)
{
    int i;
    double ke = 0.0, m, I;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        m = sphere_mass[i];
        ke += 0.5 * m * (sphere_vx[i] * sphere_vx[i] +
                         sphere_vy[i] * sphere_vy[i] +
                         sphere_vz[i] * sphere_vz[i]);
        if (sphere_inertia && sphere_wx) {
            I = sphere_inertia[i];
            if (I > 0.0)
                ke += 0.5 * I * (sphere_wx[i] * sphere_wx[i] +
                                 sphere_wy[i] * sphere_wy[i] +
                                 sphere_wz[i] * sphere_wz[i]);
        }
    }
    return ke;
}

static double bond_pe(void)
{
    int b;
    double pe = 0.0;
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        double dx, dy, dz, L, un, us2, thb2;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        un = L - bond_L0[b];
        us2 = bond_usx[b] * bond_usx[b] + bond_usy[b] * bond_usy[b] +
              bond_usz[b] * bond_usz[b];
        thb2 = bond_thbx[b] * bond_thbx[b] + bond_thby[b] * bond_thby[b] +
               bond_thbz[b] * bond_thbz[b];
        pe += 0.5 * bond_pb_kn[b] * bond_A[b] * un * un;
        pe += 0.5 * bond_pb_ks[b] * bond_A[b] * us2;
        pe += 0.5 * proto_pb_bending_scale * bond_pb_kn[b] * bond_I[b] * thb2;
        pe += 0.5 * bond_pb_ks[b] * bond_J[b] * bond_tht[b] * bond_tht[b];
    }
    return pe;
}

static double static_resid(double Fnow)
{
    int i;
    double rmax = 0.0, rm, fref = fabs(Fnow) + 1e-30, Rz = 0.0, react;
    /* Free-particle imbalance (tip still excluded from local force check). */
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        if (g_is_tip[i]) continue;
        rm = sqrt(sphere_fx[i] * sphere_fx[i] + sphere_fy[i] * sphere_fy[i] +
                  sphere_fz[i] * sphere_fz[i]) /
             fref;
        if (rm > rmax) rmax = rm;
    }
    /* Fixed-end reaction MUST enter residual (cannot substitute tip F known). */
    for (i = 0; i < sphere_num; ++i)
        if (g_is_fixed[i]) Rz += sphere_fz[i];
    react = fabs(Rz - (-Fnow)) / fref;
    if (react > rmax) rmax = react;
    return rmax;
}

static void fixed_Rz(double *Rz)
{
    int i;
    *Rz = 0.0;
    for (i = 0; i < sphere_num; ++i)
        if (g_is_fixed[i]) *Rz += sphere_fz[i];
}

static double compute_dt(void)
{
    double kn = (bond_num > 0 && bond_kn[0] > 0.0) ? bond_kn[0] : 1.0;
    double m = RHO_MAT * (4.0 / 3.0) * M_PI * g_R * g_R * g_R * QS_MASS_FAC;
    double dt = 0.15 * sqrt(m / (kn + 1e-30));
    if (dt > 5.0e-7) dt = 5.0e-7;
    if (dt < 1.0e-8) dt = 1.0e-8;
    return dt;
}

static int setup_material(void)
{
    BoxDensePackConfig cfg;
    BoxDensePackReport prep;
    CandidateList cands;
    int need_s, need_b, i, b;
    double mass;

    memset(&cfg, 0, sizeof(cfg));
    cfg.xmin = 0.0;
    cfg.xmax = L_BEAM;
    cfg.ymin = -0.5 * W_BEAM;
    cfg.ymax = 0.5 * W_BEAM;
    cfg.zmin = -0.5 * H_BEAM;
    cfg.zmax = 0.5 * H_BEAM;
    cfg.R = R_SPH;
    cfg.rho = RHO_MAT;
    cfg.phi_target = PHI_TARGET;
    cfg.seed = PACK_SEED;
    cfg.sep_eps = 0.0;
    cfg.R_start_frac = PACK_R0;
    cfg.dR_frac = PACK_DR;
    cfg.max_stage = PACK_STAGES;
    cfg.iter_per_stage = PACK_ITER;
    cfg.push_frac = PACK_PUSH;

    need_s = (int)floor(PHI_TARGET * L_BEAM * W_BEAM * H_BEAM /
                        ((4.0 / 3.0) * M_PI * R_SPH * R_SPH * R_SPH) + 0.5) +
             128;
    if (need_s < 4096) need_s = 4096;
    need_b = need_s * 16;
    if (need_b < 65536) need_b = 65536;
    if (prototype_initialize(16, 16, need_s, need_b) != 0) return -1;
    if (sphere_generate_box_random_dense(&cfg, &prep) != 0 ||
        prep.overlap_pairs != 0)
        return -2;
    g_R = prep.R;
    mass = RHO_MAT * (4.0 / 3.0) * M_PI * g_R * g_R * g_R * QS_MASS_FAC;
    for (i = 0; i < sphere_num; ++i) {
        sphere_mass[i] = mass;
        if (sphere_wx) {
            sphere_wx[i] = sphere_wy[i] = sphere_wz[i] = 0.0;
            sphere_tx[i] = sphere_ty[i] = sphere_tz[i] = 0.0;
            sphere_inertia[i] = 0.4 * mass * g_R * g_R;
        }
    }
    if (capture_x0() != 0) return -3;
    g_is_fixed = (int *)calloc((size_t)sphere_num, sizeof(int));
    g_is_tip = (int *)calloc((size_t)sphere_num, sizeof(int));
    g_fbx = (double *)calloc((size_t)sphere_num, sizeof(double));
    g_fby = (double *)calloc((size_t)sphere_num, sizeof(double));
    g_fbz = (double *)calloc((size_t)sphere_num, sizeof(double));
    if (!g_is_fixed || !g_is_tip || !g_fbx || !g_fby || !g_fbz) return -4;
    mark_bc();

    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = GAP_TOL;
    proto_bond_rcut = RCUT_FAC * g_R;
    proto_sphere_radius = g_R;
    proto_bond_mech_law = BOND_MECH_PARALLEL_MIN;
    proto_pp_interaction_law = PP_LAW_BOND_LED;
    proto_pb_enable_fn = proto_pb_enable_fs = 1;
    proto_pb_enable_mb = proto_pb_enable_mt = 1;
    proto_pb_bending_scale = 1.0;
    bond_num = 0;
    if (candidate_list_init(&cands, proto_cap_bond) != 0) return -5;
    if (neighbor_search_all_pairs(&cands) != 0) {
        candidate_list_free(&cands);
        return -6;
    }
    if (interaction_build_bonds_from_candidates(
            &cands, BUILD_POLICY_LEGACY_BOND_1TO1) != 0) {
        candidate_list_free(&cands);
        return -7;
    }
    candidate_list_free(&cands);
    if (bond_create() != 0) return -8;
    if (bond_pb_calibrate_all(E_MAT, NU_MAT) != 0) return -9;
    if (capture_base_stiff() != 0) return -10;
    apply_b1_scales();
    for (b = 0; b < bond_num; ++b) {
        bond_sig_c[b] = 0.0;
        bond_tau_c[b] = 0.0;
    }
    printf("[BPM_C] N=%d n_bond=%d R=%.6g phi=%.4f fixed=%d tip=%d\n",
           sphere_num, bond_num, g_R, prep.phi_solid, g_fixed_n, g_tip_n);
    printf("[BPM_C] scales s_n=%.2f s_s=%.2f s_b=%.2f (frozen B.1)\n", S_N, S_S,
           S_B);
    return 0;
}

typedef struct {
    double T_ramp;
    double T_end;
    int steps_cap;
    const char *tag;
    FILE *trace_fp;
} QsRunCfg;

/* returns 1 if QS settled, 0 if timed out */
static int run_qs(QsRunCfg *cfg, double *tip_out, double *resid_out,
                  double *kese_out, double *Rz_out, double *fcut_tip_out,
                  double *fcut_root_out)
{
    int step, settle = 0, qs_ok = 0;
    double dt, Fnow, ke, se, kese, resid, tip_prev = 0.0, tip_now, Rz;
    double tip_eb_abs = fabs(tip_eb()) + 1e-30;
    double fcut_bins[NBIN_FCUT];
    double x_tip_cut = g_xmax - face_band();
    double x_root_cut = g_xmin + face_band();

    dt = compute_dt();
    proto_dt = dt;
    proto_time = 0.0;
    printf("[BPM_C] QS[%s] dt=%.3e cap=%d T_ramp=%.3g T_end=%.3g\n", cfg->tag, dt,
           cfg->steps_cap, cfg->T_ramp, cfg->T_end);
    if (cfg->trace_fp)
        fprintf(cfg->trace_fp,
                "tag,step,t,P,KE,SE,KE_SE,resid,Rz,Fcut_tip,Fcut_mid,Fcut_root,"
                "tip_uz\n");

    for (step = 0; step <= cfg->steps_cap; ++step) {
        Fnow = ramp_P(proto_time, cfg->T_ramp);
        snapshot_bond_forces();
        sphere_clear_force();
        pp_apply_interaction_law();
        apply_tip_load(Fnow);
        dem_step();
        pin_fixed();
        dem_damp();
        accum_thy(dt);

        if (step % SAMPLE == 0) {
            tip_now = tip_uz();
            ke = kinetic();
            se = bond_pe();
            kese = (se > 0.0) ? ke / se : 0.0;
            sphere_clear_force();
            pp_apply_interaction_law();
            {
                int ii;
                for (ii = 0; ii < sphere_num; ++ii) {
                    g_fbx[ii] = sphere_fx[ii];
                    g_fby[ii] = sphere_fy[ii];
                    g_fbz[ii] = sphere_fz[ii];
                }
            }
            apply_tip_load(Fnow);
            resid = static_resid(Fnow);
            fixed_Rz(&Rz);
            fcut_profile(fcut_bins, NBIN_FCUT);

            if (cfg->trace_fp)
                fprintf(cfg->trace_fp,
                        "%s,%d,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
                        "%.16e,%.16e,%.16e,%.16e\n",
                        cfg->tag, step, proto_time, Fnow, ke, se, kese, resid,
                        Rz, fcut_z_at(x_tip_cut),
                        fcut_bins[NBIN_FCUT / 2], fcut_z_at(x_root_cut),
                        tip_now);

            if (step % (SAMPLE * 10) == 0)
                printf("[BPM_C][%s] step=%d t=%.3e P=%.4e tip=%.4e resid=%.3e "
                       "kese=%.2e Rz=%.4e Fcut_tip=%.4e\n",
                       cfg->tag, step, proto_time, Fnow, tip_now, resid, kese,
                       Rz, fcut_z_at(x_tip_cut));

            if (proto_time >= T_MIN && se > 0.0 && resid < RESID_TOL &&
                kese < KE_SE_TOL &&
                fabs(tip_now - tip_prev) / tip_eb_abs < TIP_RATE_TOL)
                settle++;
            else
                settle = 0;
            tip_prev = tip_now;
            *resid_out = resid;
            *kese_out = kese;
            *Rz_out = Rz;
            *fcut_tip_out = fcut_z_at(x_tip_cut);
            *fcut_root_out = fcut_z_at(x_root_cut);
            if (settle >= 5) {
                qs_ok = 1;
                break;
            }
        }
        proto_time += dt;
        if (proto_time > cfg->T_end) break;
        if (!isfinite(tip_uz())) {
            *tip_out = tip_uz();
            return 0;
        }
    }
    *tip_out = tip_uz();
    return qs_ok;
}

static void bond_fs_mb(double *sfs, double *smb)
{
    int b;
    *sfs = *smb = 0.0;
    sphere_clear_force();
    proto_dt = 0.0;
    bond_compute_force_parallel();
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        *sfs += fabs(bond_fs[b]);
        *smb += fabs(bond_mb[b]);
    }
}

static void write_fcut_csv(const char *suffix)
{
    char path[512];
    FILE *fp;
    int k;
    double span = g_xmax - g_xmin;
    double fz_bins[NBIN_FCUT];

    snapshot_bond_forces();
    fcut_profile(fz_bins, NBIN_FCUT);
    snprintf(path, sizeof(path), "%s/curve/stageC_fcut_%s.csv", OUT_DIR, suffix);
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "x_cut,Fcut_z\n");
    for (k = 0; k < NBIN_FCUT; ++k) {
        double x_cut = g_xmin + (k + 1) * span / (double)NBIN_FCUT;
        fprintf(fp, "%.16e,%.16e\n", x_cut, fz_bins[k]);
    }
    fclose(fp);
}

static void write_xw(void)
{
    char path[512];
    FILE *fp;
    int k, i;
    double dx = (g_xmax - g_xmin) / (double)NBIN_XW;
    snprintf(path, sizeof(path), "%s/curve/xw_stageC.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "x,w_dem,w_eb\n");
    for (k = 0; k < NBIN_XW; ++k) {
        double xlo = g_xmin + k * dx;
        double xhi = xlo + dx;
        double xmid = xlo + 0.5 * dx;
        double sw = 0.0, sx = 0.0;
        int n = 0;
        for (i = 0; i < sphere_num; ++i) {
            if (g_x0[i] < xlo || g_x0[i] >= xhi) continue;
            sw += sphere_z[i] - g_z0[i];
            sx += g_x0[i];
            n++;
        }
        if (n == 0) continue;
        sx /= (double)n;
        sw /= (double)n;
        fprintf(fp, "%.16e,%.16e,%.16e\n", sx, sw, w_eb_at_x(xmid - g_xmin));
    }
    fclose(fp);
}

static void write_report(double tip, int qs_ok, double resid, double kese,
                         double Rz, double react_err, double fcut_tip,
                         double fcut_root, double EI_ratio, double fs_mb,
                         double sum_fs, double sum_mb, const char *mode_tag)
{
    char path[512];
    FILE *fp;
    double tip_EB = tip_eb();
    double err_EB = fabs(tip - tip_EB) / (fabs(tip_EB) + 1e-30);

    snprintf(path, sizeof(path), "%s/report/stageC_cantilever.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "BPM_PACKED Stage C — pure DEM end-force cantilever QS\n");
    fprintf(fp, "Mode: %s  ramp=sin²(0→P)  QS gates: KE/SE≤%.3e resid≤%.3e\n",
            mode_tag, KE_SE_TOL, RESID_TOL);
    fprintf(fp, "Frozen: Stage A packing+CONTACT+PARALLEL_MIN v0.1\n");
    fprintf(fp, "Frozen B.1 scales: s_n=%.2f s_s=%.2f s_b=%.2f\n", S_N, S_S,
            S_B);
    fprintf(fp, "L=%g W=H=%g E=%.3e nu=%.2f P=%g\n", L_BEAM, W_BEAM, E_MAT,
            NU_MAT, FZ);
    fprintf(fp, "No err_EB hard gate; no retune; no T10/V2/BR2\n");
    fprintf(fp, "QS_MASS_FAC=%.3e (inertial scale only)\n\n", QS_MASS_FAC);

    fprintf(fp, "N=%d n_bond=%d R=%.6g fixed=%d tip=%d\n\n", sphere_num,
            bond_num, g_R, g_fixed_n, g_tip_n);

    fprintf(fp, "=== Results (report only; judge after) ===\n");
    fprintf(fp, "  QS: %s\n", qs_ok ? "PASS" : "FAIL");
    fprintf(fp, "  static_resid=%.4e  ke/se=%.4e\n", resid, kese);
    fprintf(fp, "  Rz=%.6e  react_err=|Rz+P|/|P|=%.4e\n", Rz, react_err);
    fprintf(fp, "  Fcut_tip=%.6e  Fcut_root=%.6e\n", fcut_tip, fcut_root);
    fprintf(fp, "  tip=%.6e\n", tip);
    fprintf(fp, "  tip_EB=%.6e\n", tip_EB);
    fprintf(fp, "  err_EB=%.6f\n", err_EB);
    fprintf(fp, "  |tip_EB/tip|=%.6f\n", fabs(tip_EB) / (fabs(tip) + 1e-30));
    fprintf(fp, "  EI_eff/EI=%.6f\n", EI_ratio);
    fprintf(fp, "  sum|Fs|/sum|Mb|=%.6f\n", fs_mb);
    fprintf(fp, "  sum|Fs|=%.6e  sum|Mb|=%.6e\n", sum_fs, sum_mb);
    fprintf(fp, "  trace: %s/curve/stageC_qs_trace.csv\n", OUT_DIR);
    fprintf(fp, "  Fcut:  %s/curve/stageC_fcut_%s.csv\n", OUT_DIR, mode_tag);
    fprintf(fp, "  x-w:   %s/curve/xw_stageC.csv\n", OUT_DIR);
    fprintf(fp, "\nHard gate this round: QS (KE/SE + static_resid).\n");
    fprintf(fp, "Stage C overall (QS): %s\n", qs_ok ? "PASS" : "FAIL");
    fclose(fp);

    snprintf(path, sizeof(path), "%s/report/stageC_cantilever.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "metric,value\n");
    fprintf(fp, "mode,%s\n", mode_tag);
    fprintf(fp, "s_n,%.16e\n", S_N);
    fprintf(fp, "s_s,%.16e\n", S_S);
    fprintf(fp, "s_b,%.16e\n", S_B);
    fprintf(fp, "tip,%.16e\n", tip);
    fprintf(fp, "tip_EB,%.16e\n", tip_EB);
    fprintf(fp, "err_EB,%.16e\n", err_EB);
    fprintf(fp, "EI_eff_over_EI,%.16e\n", EI_ratio);
    fprintf(fp, "Fs_over_Mb,%.16e\n", fs_mb);
    fprintf(fp, "sum_abs_Fs,%.16e\n", sum_fs);
    fprintf(fp, "sum_abs_Mb,%.16e\n", sum_mb);
    fprintf(fp, "resid,%.16e\n", resid);
    fprintf(fp, "kese,%.16e\n", kese);
    fprintf(fp, "Rz,%.16e\n", Rz);
    fprintf(fp, "react_err,%.16e\n", react_err);
    fprintf(fp, "Fcut_tip,%.16e\n", fcut_tip);
    fprintf(fp, "Fcut_root,%.16e\n", fcut_root);
    fprintf(fp, "qs_pass,%d\n", qs_ok);
    fclose(fp);
}

int main(int argc, char **argv)
{
    double tip = 0.0, resid = 0.0, kese = 0.0, Rz = 0.0;
    double fcut_tip = 0.0, fcut_root = 0.0;
    double EI_eff, EI_ratio, sum_fs, sum_mb, fs_mb, err_EB, react_err;
    int rc, qs_ok, short_ok = 0, run_full = 1;
    QsRunCfg qcfg;
    FILE *trace_fp = 0;
    char trace_path[512];
    const char *mode_tag = "full";

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    if (argc > 1 && strcmp(argv[1], "short") == 0)
        run_full = 0;
    else if (argc > 1 && strcmp(argv[1], "full") == 0)
        run_full = 1;

    printf("[BPM_C] Stage C QS: smooth ramp + static_resid gate\n");

    rc = setup_material();
    if (rc != 0) {
        printf("[BPM_C] setup fail rc=%d\n", rc);
        prototype_finalize();
        free_all();
        return 2;
    }

    snprintf(trace_path, sizeof(trace_path), "%s/curve/stageC_qs_trace.csv",
             OUT_DIR);
    trace_fp = fopen(trace_path, "w");
    if (trace_fp)
        fprintf(trace_fp,
                "tag,step,t,P,KE,SE,KE_SE,resid,Rz,Fcut_tip,Fcut_mid,Fcut_root,"
                "tip_uz\n");

    /* --- short ramp trial --- */
    reset_qs_state();
    qcfg.T_ramp = T_RAMP_SHORT;
    qcfg.T_end = T_END_SHORT;
    qcfg.steps_cap = STEPS_CAP_SHORT;
    qcfg.tag = "short";
    qcfg.trace_fp = trace_fp;
    qs_ok = run_qs(&qcfg, &tip, &resid, &kese, &Rz, &fcut_tip, &fcut_root);
    react_err = fabs(Rz + FZ) / (fabs(FZ) + 1e-30);
    write_fcut_csv("short");
    printf("[BPM_C] SHORT done QS=%s Rz=%.4e react_err=%.4e Fcut_tip=%.4e "
           "Fcut_root=%.4e\n",
           qs_ok ? "PASS" : "FAIL", Rz, react_err, fcut_tip, fcut_root);

    if (fabs(Rz - (-FZ)) / (fabs(FZ) + 1e-30) <= RZ_TOL)
        short_ok = 1;
    else
        printf("[BPM_C] SHORT Rz gate FAIL (need Rz≈+%.1f N)\n", -FZ);

    if (!run_full) {
        if (trace_fp) fclose(trace_fp);
        EI_eff = fabs(FZ) * L_BEAM * L_BEAM * L_BEAM / (3.0 * fabs(tip) + 1e-30);
        EI_ratio = EI_eff / EI_cont();
        bond_fs_mb(&sum_fs, &sum_mb);
        fs_mb = sum_fs / (sum_mb + 1e-30);
        write_xw();
        write_report(tip, qs_ok && short_ok, resid, kese, Rz, react_err,
                     fcut_tip, fcut_root, EI_ratio, fs_mb, sum_fs, sum_mb,
                     "short");
        prototype_finalize();
        free_all();
        return (qs_ok && short_ok) ? 0 : 3;
    }

    if (!short_ok) {
        printf("[BPM_C] skip FULL QS until short Rz≈+1 N\n");
        if (trace_fp) fclose(trace_fp);
        prototype_finalize();
        free_all();
        return 3;
    }

    /* --- full QS --- */
    reset_qs_state();
    mode_tag = "full";
    qcfg.T_ramp = T_RAMP_FULL;
    qcfg.T_end = T_END_FULL;
    qcfg.steps_cap = STEPS_CAP;
    qcfg.tag = "full";
    qcfg.trace_fp = trace_fp;
    qs_ok = run_qs(&qcfg, &tip, &resid, &kese, &Rz, &fcut_tip, &fcut_root);
    react_err = fabs(Rz + FZ) / (fabs(FZ) + 1e-30);
    if (trace_fp) fclose(trace_fp);
    write_fcut_csv("full");

    EI_eff = fabs(FZ) * L_BEAM * L_BEAM * L_BEAM / (3.0 * fabs(tip) + 1e-30);
    EI_ratio = EI_eff / EI_cont();
    bond_fs_mb(&sum_fs, &sum_mb);
    fs_mb = sum_fs / (sum_mb + 1e-30);
    err_EB = fabs(tip - tip_eb()) / (fabs(tip_eb()) + 1e-30);
    write_xw();
    write_report(tip, qs_ok, resid, kese, Rz, react_err, fcut_tip, fcut_root,
                 EI_ratio, fs_mb, sum_fs, sum_mb, mode_tag);

    printf("[BPM_C] FULL QS=%s tip=%.4e tip_EB=%.4e err_EB=%.4f Rz=%.4e "
           "Fcut_tip=%.4e Fcut_root=%.4e EI_eff/EI=%.3f\n",
           qs_ok ? "PASS" : "FAIL", tip, tip_eb(), err_EB, Rz, fcut_tip,
           fcut_root, EI_ratio);
    printf("[BPM_C] wrote %s/report/stageC_cantilever.txt\n", OUT_DIR);

    prototype_finalize();
    free_all();
    return qs_ok ? 0 : 3;
}
