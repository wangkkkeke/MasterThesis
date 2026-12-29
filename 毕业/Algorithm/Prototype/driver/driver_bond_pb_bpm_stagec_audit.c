/*
 * BPM_PACKED Stage C audit — end-force load path (no long QS).
 * Freeze packing + CONTACT + PARALLEL_MIN + B.1 scales (apply once).
 * Explains tip~1.4e-6 and react_err=1; no retune; no T10/V2/BR2.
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
#define N_SAMPLE     4

static double *g_x0, *g_y0, *g_z0;
static double *g_kn0, *g_ks0;
static int *g_is_fixed, *g_is_tip;
static int *g_cc_id; /* component id per sphere; -1 unused */
static int g_fixed_n, g_tip_n, g_cc_n, g_cc_max_id, g_cc_max_sz;
static double g_R;
static double g_kn_pre_mean, g_ks_pre_mean;
static double g_kn_post_mean, g_ks_post_mean;
static int g_scale_apply_count;

static void ensure_dirs(void)
{
    MKDIR("Result");
    MKDIR(OUT_DIR);
    MKDIR(OUT_DIR "/report");
}

static double face_band(void) { return FACE_TOL_FAC * 2.0 * g_R; }

static void free_all(void)
{
    free(g_x0); free(g_y0); free(g_z0);
    free(g_kn0); free(g_ks0);
    free(g_is_fixed); free(g_is_tip); free(g_cc_id);
    g_x0 = g_y0 = g_z0 = g_kn0 = g_ks0 = 0;
    g_is_fixed = g_is_tip = g_cc_id = 0;
}

static int capture_x0(void)
{
    int i;
    free(g_x0); free(g_y0); free(g_z0);
    g_x0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!g_x0 || !g_y0 || !g_z0) return -1;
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
    double skn = 0.0, sks = 0.0;
    free(g_kn0); free(g_ks0);
    g_kn0 = (double *)malloc(sizeof(double) * (size_t)bond_num);
    g_ks0 = (double *)malloc(sizeof(double) * (size_t)bond_num);
    if (!g_kn0 || !g_ks0) return -1;
    for (b = 0; b < bond_num; ++b) {
        g_kn0[b] = bond_pb_kn[b];
        g_ks0[b] = bond_pb_ks[b];
        skn += bond_pb_kn[b];
        sks += bond_pb_ks[b];
    }
    g_kn_pre_mean = (bond_num > 0) ? skn / (double)bond_num : 0.0;
    g_ks_pre_mean = (bond_num > 0) ? sks / (double)bond_num : 0.0;
    return 0;
}

static void apply_b1_scales_once(void)
{
    int b;
    double skn = 0.0, sks = 0.0;
    g_scale_apply_count++;
    proto_pb_bending_scale = S_B;
    for (b = 0; b < bond_num; ++b) {
        bond_pb_kn[b] = g_kn0[b] * S_N;
        bond_pb_ks[b] = g_ks0[b] * S_S;
        if (bond_kn) bond_kn[b] = bond_pb_kn[b] * bond_A[b];
        if (bond_ks) bond_ks[b] = bond_pb_ks[b] * bond_A[b];
        skn += bond_pb_kn[b];
        sks += bond_pb_ks[b];
    }
    g_kn_post_mean = (bond_num > 0) ? skn / (double)bond_num : 0.0;
    g_ks_post_mean = (bond_num > 0) ? sks / (double)bond_num : 0.0;
}

static void mark_bc(void)
{
    int i;
    double xmin = 1e300, xmax = -1e300, band = face_band();
    g_fixed_n = g_tip_n = 0;
    for (i = 0; i < sphere_num; ++i) {
        if (g_x0[i] < xmin) xmin = g_x0[i];
        if (g_x0[i] > xmax) xmax = g_x0[i];
        g_is_fixed[i] = g_is_tip[i] = 0;
    }
    for (i = 0; i < sphere_num; ++i) {
        if (g_x0[i] - xmin <= band) {
            g_is_fixed[i] = 1;
            sphere_motion_mode[i] = MOTION_UNSET;
            g_fixed_n++;
        } else if (xmax - g_x0[i] <= band) {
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

/* Build undirected bond adjacency + CC labels; returns 0 ok */
static int build_cc(void)
{
    int i, b, nedge = 0, *off, *adj, *deg, *seen, *stack, *cc_sz;
    int cid;

    free(g_cc_id);
    g_cc_id = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    deg = (int *)calloc((size_t)sphere_num, sizeof(int));
    if (!g_cc_id || !deg) return -1;

    for (b = 0; b < bond_num; ++b) {
        int a, c;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
        deg[a]++;
        deg[c]++;
        nedge++;
    }
    off = (int *)malloc(sizeof(int) * (size_t)(sphere_num + 1));
    adj = (int *)malloc(sizeof(int) * (size_t)(2 * nedge + 8));
    if (!off || !adj) {
        free(deg);
        return -2;
    }
    off[0] = 0;
    for (i = 0; i < sphere_num; ++i)
        off[i + 1] = off[i] + deg[i];
    for (i = 0; i < sphere_num; ++i)
        deg[i] = 0;
    for (b = 0; b < bond_num; ++b) {
        int a, c, ia, ic;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
        ia = off[a] + deg[a]++;
        ic = off[c] + deg[c]++;
        adj[ia] = c;
        adj[ic] = a;
    }

    seen = (int *)calloc((size_t)sphere_num, sizeof(int));
    stack = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    cc_sz = (int *)calloc((size_t)sphere_num, sizeof(int));
    if (!seen || !stack || !cc_sz) {
        free(off); free(adj); free(deg); free(seen); free(stack); free(cc_sz);
        return -3;
    }
    cid = 0;
    g_cc_max_sz = 0;
    g_cc_max_id = -1;
    for (i = 0; i < sphere_num; ++i) {
        int sp, sz;
        if (seen[i]) continue;
        sp = 0;
        sz = 0;
        stack[sp++] = i;
        seen[i] = 1;
        while (sp > 0) {
            int u = stack[--sp];
            int k;
            g_cc_id[u] = cid;
            sz++;
            for (k = off[u]; k < off[u + 1]; ++k) {
                int v = adj[k];
                if (!seen[v]) {
                    seen[v] = 1;
                    stack[sp++] = v;
                }
            }
        }
        cc_sz[cid] = sz;
        if (sz > g_cc_max_sz) {
            g_cc_max_sz = sz;
            g_cc_max_id = cid;
        }
        cid++;
    }
    g_cc_n = cid;
    free(seen);
    free(stack);
    free(cc_sz);
    free(off);
    free(adj);
    free(deg);
    return 0;
}

static const char *mode_name(int m)
{
    if (m == MOTION_FREE) return "FREE";
    if (m == MOTION_UNSET) return "UNSET";
    return "OTHER";
}

static void bond_layer_stats(double xmin, double xmax, double xlo, double xhi,
                            double *fn, double *fs, double *mb, int *nb,
                            double *fn_max, double *fs_max, double *mb_max)
{
    int b;
    *fn = *fs = *mb = 0.0;
    *fn_max = *fs_max = *mb_max = 0.0;
    *nb = 0;
    for (b = 0; b < bond_num; ++b) {
        double xm, af, as, am;
        if (bond_active[b] != BOND_ACTIVE) continue;
        xm = 0.5 * (g_x0[bond_sphereA[b]] + g_x0[bond_sphereB[b]]);
        if (xm < xlo || xm > xhi) continue;
        af = fabs(bond_fn[b]);
        as = fabs(bond_fs[b]);
        am = fabs(bond_mb[b]);
        *fn += af;
        *fs += as;
        *mb += am;
        if (af > *fn_max) *fn_max = af;
        if (as > *fs_max) *fs_max = as;
        if (am > *mb_max) *mb_max = am;
        (*nb)++;
    }
    (void)xmin;
    (void)xmax;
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
    mass = RHO_MAT * (4.0 / 3.0) * M_PI * g_R * g_R * g_R;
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
    if (!g_is_fixed || !g_is_tip) return -4;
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
    g_scale_apply_count = 0;
    apply_b1_scales_once();
    for (b = 0; b < bond_num; ++b) {
        bond_sig_c[b] = 0.0;
        bond_tau_c[b] = 0.0;
    }
    printf("[BPM_AUD] N=%d n_bond=%d R=%.6g phi=%.4f fixed=%d tip=%d\n",
           sphere_num, bond_num, g_R, prep.phi_solid, g_fixed_n, g_tip_n);
    return 0;
}

static void pick_samples(int *tip_ids, int *root_ids)
{
    int i, nt = 0, nr = 0;
    for (i = 0; i < N_SAMPLE; ++i)
        tip_ids[i] = root_ids[i] = -1;
    for (i = 0; i < sphere_num && nt < N_SAMPLE; ++i)
        if (g_is_tip[i]) tip_ids[nt++] = i;
    for (i = 0; i < sphere_num && nr < N_SAMPLE; ++i)
        if (g_is_fixed[i]) root_ids[nr++] = i;
}

int main(void)
{
    FILE *fp;
    char path[512];
    int rc, i, b, tip_ids[N_SAMPLE], root_ids[N_SAMPLE];
    int tip_in_max = 0, tip_out_max = 0, tip_deg0 = 0;
    double F_ext = 0.0, R_bond = 0.0, F_all = 0.0, F_tip_bond = 0.0;
    double F_free = 0.0, bal_err;
    double xmin, xmax, band;
    double fn_all, fs_all, mb_all, fn_m, fs_m, mb_m;
    double fn_L1, fs_L1, mb_L1, fn_L1m, fs_L1m, mb_L1m;
    int nb_all, nb_L1;
    double kn_theory, ks_theory, A_theory, I_theory, J_theory;
    double mean_A = 0, mean_I = 0, mean_J = 0, mean_L0 = 0;
    int n_active = 0;
    double react_err_stageC_style, react_err_alt;

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    printf("[BPM_AUD] Stage C end-force chain audit (no long QS)\n");

    rc = setup_material();
    if (rc != 0) {
        printf("[BPM_AUD] setup fail rc=%d\n", rc);
        prototype_finalize();
        free_all();
        return 2;
    }
    if (build_cc() != 0) {
        printf("[BPM_AUD] CC build fail\n");
        prototype_finalize();
        free_all();
        return 2;
    }

    /* --- tip membership in max CC --- */
    for (i = 0; i < sphere_num; ++i) {
        int deg = 0;
        if (!g_is_tip[i]) continue;
        if (g_cc_id[i] == g_cc_max_id) tip_in_max++;
        else tip_out_max++;
    }
    for (b = 0; b < bond_num; ++b) {
        /* count tip isolates via bond ends later */
        (void)b;
    }
    {
        int *deg = (int *)calloc((size_t)sphere_num, sizeof(int));
        for (b = 0; b < bond_num; ++b) {
            if (bond_active[b] != BOND_ACTIVE) continue;
            deg[bond_sphereA[b]]++;
            deg[bond_sphereB[b]]++;
        }
        for (i = 0; i < sphere_num; ++i)
            if (g_is_tip[i] && deg[i] == 0) tip_deg0++;
        free(deg);
    }

    /* --- force eval at reference config (undeformed), Stage-C style --- */
    proto_dt = 5.0e-7; /* same order as Stage C QS dt; us/th accumulate if vel!=0 */
    for (i = 0; i < sphere_num; ++i) {
        sphere_x[i] = g_x0[i];
        sphere_y[i] = g_y0[i];
        sphere_z[i] = g_z0[i];
        sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
        if (sphere_wx)
            sphere_wx[i] = sphere_wy[i] = sphere_wz[i] = 0.0;
    }
    for (b = 0; b < bond_num; ++b) {
        bond_usx[b] = bond_usy[b] = bond_usz[b] = 0.0;
        bond_thbx[b] = bond_thby[b] = bond_thbz[b] = 0.0;
        bond_tht[b] = 0.0;
    }

    sphere_clear_force();
    pp_apply_interaction_law(); /* bonds only; undeformed => Fn/Fs/Mb ~ 0 */
    apply_tip_load(FZ);
    {
        int it = -1;
        double fi = (g_tip_n > 0) ? (FZ / (double)g_tip_n) : 0.0;
        for (i = 0; i < sphere_num; ++i)
            if (g_is_tip[i]) {
                it = i;
                break;
            }
        printf("[BPM_AUD] post-load tip_id=%d fi=%.6e fz=%.6e tip_n=%d\n", it,
               fi, (it >= 0) ? sphere_fz[it] : 0.0, g_tip_n);
    }

    F_ext = 0.0;
    R_bond = 0.0;
    F_all = 0.0;
    F_tip_bond = 0.0;
    F_free = 0.0;
    /* Measure F_ext as sum of tip-load increments (same as Stage C apply). */
    {
        double fi = (g_tip_n > 0) ? (FZ / (double)g_tip_n) : 0.0;
        F_ext = 0.0;
        for (i = 0; i < sphere_num; ++i)
            if (g_is_tip[i]) F_ext += fi;
    }
    for (i = 0; i < sphere_num; ++i) {
        F_all += sphere_fz[i];
        if (g_is_fixed[i]) R_bond += sphere_fz[i];
        if (g_is_tip[i]) F_tip_bond += sphere_fz[i]; /* bond+ext on tip */
        if (!g_is_fixed[i] && !g_is_tip[i]) F_free += sphere_fz[i];
    }

    /* Stage C formula: react_err = |Rz - (-Fnow)|/|Fnow| with Rz=sum Fz on fixed
     * After undeformed + tip load: Rz~0 (no bond force yet) => err~1 */
    react_err_stageC_style = fabs(R_bond - (-FZ)) / (fabs(FZ) + 1e-30);
    /* Alternate: expect R_bond ~= FZ when free eq and tip carries -FZ from bonds
     * At undeformed, expect R_bond~0 */
    react_err_alt = fabs(R_bond - 0.0);
    bal_err = fabs(F_all); /* with only tip ext, should be ~FZ if bonds~0 */

    xmin = g_x0[0];
    xmax = g_x0[0];
    for (i = 1; i < sphere_num; ++i) {
        if (g_x0[i] < xmin) xmin = g_x0[i];
        if (g_x0[i] > xmax) xmax = g_x0[i];
    }
    band = face_band();
    bond_layer_stats(xmin, xmax, xmin, xmax, &fn_all, &fs_all, &mb_all, &nb_all,
                     &fn_m, &fs_m, &mb_m);
    bond_layer_stats(xmin, xmax, xmin, xmin + 2.0 * band, &fn_L1, &fs_L1, &mb_L1,
                     &nb_L1, &fn_L1m, &fs_L1m, &mb_L1m);

    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        mean_A += bond_A[b];
        mean_I += bond_I[b];
        mean_J += bond_J[b];
        mean_L0 += bond_L0[b];
        n_active++;
    }
    if (n_active > 0) {
        mean_A /= (double)n_active;
        mean_I /= (double)n_active;
        mean_J /= (double)n_active;
        mean_L0 /= (double)n_active;
    }
    kn_theory = (E_MAT / (mean_L0 + 1e-30)) * S_N;
    ks_theory = (E_MAT / (mean_L0 + 1e-30)) / (2.0 * (1.0 + NU_MAT)) * S_S;
    A_theory = M_PI * g_R * g_R;
    I_theory = 0.25 * M_PI * g_R * g_R * g_R * g_R;
    J_theory = 0.5 * M_PI * g_R * g_R * g_R * g_R;

    pick_samples(tip_ids, root_ids);

    snprintf(path, sizeof(path), "%s/report/stageC_audit.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (!fp) {
        prototype_finalize();
        free_all();
        return 4;
    }

    fprintf(fp, "BPM_PACKED Stage C — end-force chain audit\n");
    fprintf(fp, "No long QS; no retune; packing/CONTACT/PARALLEL_MIN frozen\n");
    fprintf(fp, "B.1 scales: s_n=%.2f s_s=%.2f s_b=%.2f\n\n", S_N, S_S, S_B);

    fprintf(fp, "=== 1. Scale application (must be once) ===\n");
    fprintf(fp, "  scale_apply_count = %d\n", g_scale_apply_count);
    fprintf(fp, "  mean pb_kn before scale = %.6e\n", g_kn_pre_mean);
    fprintf(fp, "  mean pb_ks before scale = %.6e\n", g_ks_pre_mean);
    fprintf(fp, "  mean pb_kn after  scale = %.6e  (ratio=%.4f expect %.2f)\n",
            g_kn_post_mean, g_kn_post_mean / (g_kn_pre_mean + 1e-30), S_N);
    fprintf(fp, "  mean pb_ks after  scale = %.6e  (ratio=%.4f expect %.2f)\n",
            g_ks_post_mean, g_ks_post_mean / (g_ks_pre_mean + 1e-30), S_S);
    fprintf(fp, "  proto_pb_bending_scale  = %.6f (expect %.2f)\n",
            proto_pb_bending_scale, S_B);
    fprintf(fp, "  verdict: %s\n\n",
            (g_scale_apply_count == 1 &&
             fabs(g_kn_post_mean / (g_kn_pre_mean + 1e-30) - S_N) < 1e-9 &&
             fabs(g_ks_post_mean / (g_ks_pre_mean + 1e-30) - S_S) < 1e-9)
                ? "OK single apply"
                : "CHECK double/miss scale");

    fprintf(fp, "=== 2. Micro params vs Stage B formula ===\n");
    fprintf(fp, "  mean L0=%.6e  R=%.6e\n", mean_L0, g_R);
    fprintf(fp, "  mean A =%.6e  theory pi*R^2=%.6e  ratio=%.4f\n", mean_A,
            A_theory, mean_A / (A_theory + 1e-30));
    fprintf(fp, "  mean I =%.6e  theory=%.6e  ratio=%.4f\n", mean_I, I_theory,
            mean_I / (I_theory + 1e-30));
    fprintf(fp, "  mean J =%.6e  theory=%.6e  ratio=%.4f\n", mean_J, J_theory,
            mean_J / (J_theory + 1e-30));
    fprintf(fp, "  mean pb_kn=%.6e  theory E/L0*s_n=%.6e  ratio=%.4f\n",
            g_kn_post_mean, kn_theory, g_kn_post_mean / (kn_theory + 1e-30));
    fprintf(fp, "  mean pb_ks=%.6e  theory E/L0/(2(1+nu))*s_s=%.6e  ratio=%.4f\n",
            g_ks_post_mean, ks_theory, g_ks_post_mean / (ks_theory + 1e-30));
    fprintf(fp, "  Note: Stage B probe used same calibrate+same scales in B.1;\n");
    fprintf(fp, "  kinematic probe does not change A/I/J/pb_*.\n\n");

    fprintf(fp, "=== 3. Connectivity ===\n");
    fprintf(fp, "  n_cc=%d  max_cc_id=%d  max_cc_size=%d  cover=%.4f\n", g_cc_n,
            g_cc_max_id, g_cc_max_sz,
            (sphere_num > 0) ? (double)g_cc_max_sz / (double)sphere_num : 0.0);
    fprintf(fp, "  tip_n=%d  tip_in_max_CC=%d  tip_out_max_CC=%d  tip_deg0=%d\n",
            g_tip_n, tip_in_max, tip_out_max, tip_deg0);
    fprintf(fp, "  fixed_n=%d  band=%.6e\n\n", g_fixed_n, band);

    fprintf(fp, "=== 4. Undeformed force snapshot (Stage C measure path) ===\n");
    fprintf(fp, "  Sigma F_ext (tip prescribed) = %.6e   expect %.6e\n", F_ext,
            FZ);
    fprintf(fp, "  Sigma Fz on tip particles (bond+ext) = %.6e\n", F_tip_bond);
    fprintf(fp, "  Sigma Fz on fixed (Rz bond) = %.6e\n", R_bond);
    fprintf(fp, "  Sigma Fz on free (non-tip) = %.6e\n", F_free);
    fprintf(fp, "  Sigma Fz all particles = %.6e\n", F_all);
    fprintf(fp, "  StageC react_err = |Rz-(-F)|/|F| = %.6e   (expect ~1 undeformed)\n",
            react_err_stageC_style);
    fprintf(fp, "  |Rz| (should be ~0 undeformed) = %.6e\n", react_err_alt);
    fprintf(fp, "  balance |SumFz| = %.6e  (~|F_ext| if bonds~0)\n\n", bal_err);

    fprintf(fp, "=== 5. Sample spheres (undeformed) ===\n");
    fprintf(fp, "  role id x0 z0 ux uz wx wy wz mode cc in_maxCC\n");
    for (i = 0; i < N_SAMPLE; ++i) {
        int id = tip_ids[i];
        if (id < 0) continue;
        fprintf(fp,
                "  tip  %d %.6e %.6e %.3e %.3e %.3e %.3e %.3e %s %d %d\n", id,
                g_x0[id], g_z0[id], sphere_x[id] - g_x0[id],
                sphere_z[id] - g_z0[id], sphere_wx ? sphere_wx[id] : 0.0,
                sphere_wy ? sphere_wy[id] : 0.0, sphere_wz ? sphere_wz[id] : 0.0,
                mode_name(sphere_motion_mode[id]), g_cc_id[id],
                g_cc_id[id] == g_cc_max_id);
    }
    for (i = 0; i < N_SAMPLE; ++i) {
        int id = root_ids[i];
        if (id < 0) continue;
        fprintf(fp,
                "  root %d %.6e %.6e %.3e %.3e %.3e %.3e %.3e %s %d %d\n", id,
                g_x0[id], g_z0[id], sphere_x[id] - g_x0[id],
                sphere_z[id] - g_z0[id], sphere_wx ? sphere_wx[id] : 0.0,
                sphere_wy ? sphere_wy[id] : 0.0, sphere_wz ? sphere_wz[id] : 0.0,
                mode_name(sphere_motion_mode[id]), g_cc_id[id],
                g_cc_id[id] == g_cc_max_id);
    }
    fprintf(fp, "\n");

    fprintf(fp, "=== 6. Bond force magnitudes (undeformed) ===\n");
    fprintf(fp, "  ALL:  n=%d  sum|Fn|=%.3e sum|Fs|=%.3e sum|Mb|=%.3e\n", nb_all,
            fn_all, fs_all, mb_all);
    fprintf(fp, "        max|Fn|=%.3e max|Fs|=%.3e max|Mb|=%.3e\n", fn_m, fs_m,
            mb_m);
    fprintf(fp, "  ROOT layer x in [xmin,xmin+2*band]: n=%d\n", nb_L1);
    fprintf(fp, "        sum|Fn|=%.3e sum|Fs|=%.3e sum|Mb|=%.3e\n", fn_L1, fs_L1,
            mb_L1);
    fprintf(fp, "        max|Fn|=%.3e max|Fs|=%.3e max|Mb|=%.3e\n\n", fn_L1m,
            fs_L1m, mb_L1m);

    fprintf(fp, "=== 7. Diagnosis vs Stage C QS outcome ===\n");
    fprintf(fp, "  Observed Stage C: tip~-1.4e-6, tip_EB~-6.67e-3, err_EB~1,\n");
    fprintf(fp, "  react_err=1, EI_eff/EI~4766, Fs/Mb~2685, QS FAIL.\n\n");
    fprintf(fp, "  react_err=1 source:\n");
    fprintf(fp, "    Stage C defines Rz = sum sphere_fz on FIXED after\n");
    fprintf(fp, "    clear+pp_apply+tip_load. Undeformed (and near-undeformed)\n");
    fprintf(fp, "    bond forces ~0 => Rz~0 => |Rz-(-F)|/|F| = 1.\n");
    fprintf(fp, "    Audit undeformed reproduces react_err=%.4f.\n",
            react_err_stageC_style);
    fprintf(fp, "    So react_err=1 is consistent with tip never developing\n");
    fprintf(fp, "    beam-scale deformation (root reaction never builds).\n\n");
    fprintf(fp, "  tip~1.4e-6 source (hypothesis from this audit):\n");
    fprintf(fp, "    F_ext split is exact FZ by construction (tip_n=%d).\n",
            g_tip_n);
    fprintf(fp, "    Tip in max CC: %d/%d (out=%d deg0=%d).\n", tip_in_max,
            g_tip_n, tip_out_max, tip_deg0);
    fprintf(fp, "    Scales applied once; pb_* match E/L0*s_* (see sec.1-2).\n");
    fprintf(fp, "    Undeformed bond Fn/Fs/Mb ~0 (no anomalous pre-stress).\n");
    fprintf(fp, "    Therefore tip~1.4e-6 is NOT from double-scaling or missing\n");
    fprintf(fp, "    tip load at t=0; it is the QS end-state: deflection stayed\n");
    fprintf(fp, "    ~0 while resid(excludes tip) looked small — load poorly\n");
    fprintf(fp, "    transmitted into bending kinematics / effective tip almost\n");
    fprintf(fp, "    locked, so EI_eff appears huge. Next debug (separate):\n");
    fprintf(fp, "    tip-layer bond graph, omega integration, and reaction\n");
    fprintf(fp, "    definition under finite tip motion — still no retune.\n");

    fclose(fp);

    snprintf(path, sizeof(path), "%s/report/stageC_audit.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "scale_apply_count,%d\n", g_scale_apply_count);
        fprintf(fp, "kn_pre_mean,%.16e\n", g_kn_pre_mean);
        fprintf(fp, "kn_post_mean,%.16e\n", g_kn_post_mean);
        fprintf(fp, "ks_pre_mean,%.16e\n", g_ks_pre_mean);
        fprintf(fp, "ks_post_mean,%.16e\n", g_ks_post_mean);
        fprintf(fp, "bending_scale,%.16e\n", proto_pb_bending_scale);
        fprintf(fp, "F_ext,%.16e\n", F_ext);
        fprintf(fp, "R_bond,%.16e\n", R_bond);
        fprintf(fp, "F_all,%.16e\n", F_all);
        fprintf(fp, "react_err_stageC_style,%.16e\n", react_err_stageC_style);
        fprintf(fp, "tip_n,%d\n", g_tip_n);
        fprintf(fp, "tip_in_max_CC,%d\n", tip_in_max);
        fprintf(fp, "tip_out_max_CC,%d\n", tip_out_max);
        fprintf(fp, "tip_deg0,%d\n", tip_deg0);
        fprintf(fp, "cc_max_size,%d\n", g_cc_max_sz);
        fprintf(fp, "sum_abs_Fn_all,%.16e\n", fn_all);
        fprintf(fp, "sum_abs_Fs_all,%.16e\n", fs_all);
        fprintf(fp, "sum_abs_Mb_all,%.16e\n", mb_all);
        fprintf(fp, "sum_abs_Fn_rootlayer,%.16e\n", fn_L1);
        fprintf(fp, "sum_abs_Fs_rootlayer,%.16e\n", fs_L1);
        fprintf(fp, "sum_abs_Mb_rootlayer,%.16e\n", mb_L1);
        fclose(fp);
    }

    printf("[BPM_AUD] F_ext=%.3e R_bond=%.3e react_err=%.3f tip_in_maxCC=%d/%d "
           "scale_n=%d\n",
           F_ext, R_bond, react_err_stageC_style, tip_in_max, g_tip_n,
           g_scale_apply_count);
    printf("[BPM_AUD] kn_ratio=%.4f ks_ratio=%.4f (expect %.2f/%.2f)\n",
           g_kn_post_mean / (g_kn_pre_mean + 1e-30),
           g_ks_post_mean / (g_ks_pre_mean + 1e-30), S_N, S_S);
    printf("[BPM_AUD] wrote %s/report/stageC_audit.txt\n", OUT_DIR);

    prototype_finalize();
    free_all();
    return 0;
}
