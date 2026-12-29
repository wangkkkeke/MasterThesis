/*
 * BPM_PACKED Stage C — tip→bond→root force-path diagnosis.
 * Freeze packing/CONTACT/PARALLEL_MIN + B.1 scales. No long QS. No retune.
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
#define NBIN         20
#define SHORT_STEPS  2000
#define DEM_DAMP     0.99

static double *g_x0, *g_y0, *g_z0;
static double *g_kn0, *g_ks0;
static int *g_is_fixed, *g_is_tip, *g_is_iso_tip;
static int *g_cc_id, *g_deg;
static int *g_off, *g_adj; /* CSR adjacency */
static int g_fixed_n, g_tip_n, g_iso_tip_n;
static int g_cc_max_id, g_cc_max_sz, g_cc_n;
static double g_R, g_xmin, g_xmax;

static void ensure_dirs(void)
{
    MKDIR("Result");
    MKDIR(OUT_DIR);
    MKDIR(OUT_DIR "/report");
    MKDIR(OUT_DIR "/curve");
}

static double face_band(void) { return FACE_TOL_FAC * 2.0 * g_R; }

static void free_all(void)
{
    free(g_x0); free(g_y0); free(g_z0);
    free(g_kn0); free(g_ks0);
    free(g_is_fixed); free(g_is_tip); free(g_is_iso_tip);
    free(g_cc_id); free(g_deg); free(g_off); free(g_adj);
    g_x0 = g_y0 = g_z0 = g_kn0 = g_ks0 = 0;
    g_is_fixed = g_is_tip = g_is_iso_tip = g_cc_id = g_deg = 0;
    g_off = g_adj = 0;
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

static void apply_b1_once(void)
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
    }
}

static int build_graph_and_cc(void)
{
    int i, b, nedge = 0, *seen, *stack, *cc_sz, cid;

    free(g_deg); free(g_off); free(g_adj); free(g_cc_id); free(g_is_iso_tip);
    g_deg = (int *)calloc((size_t)sphere_num, sizeof(int));
    g_cc_id = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    g_is_iso_tip = (int *)calloc((size_t)sphere_num, sizeof(int));
    if (!g_deg || !g_cc_id || !g_is_iso_tip) return -1;

    for (b = 0; b < bond_num; ++b) {
        int a, c;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
        g_deg[a]++;
        g_deg[c]++;
        nedge++;
    }
    g_off = (int *)malloc(sizeof(int) * (size_t)(sphere_num + 1));
    g_adj = (int *)malloc(sizeof(int) * (size_t)(2 * nedge + 8));
    if (!g_off || !g_adj) return -2;
    g_off[0] = 0;
    for (i = 0; i < sphere_num; ++i)
        g_off[i + 1] = g_off[i] + g_deg[i];
    for (i = 0; i < sphere_num; ++i)
        g_deg[i] = 0;
    for (b = 0; b < bond_num; ++b) {
        int a, c, ia, ic;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
        ia = g_off[a] + g_deg[a]++;
        ic = g_off[c] + g_deg[c]++;
        g_adj[ia] = c;
        g_adj[ic] = a;
    }

    g_iso_tip_n = 0;
    for (i = 0; i < sphere_num; ++i) {
        if (g_is_tip[i] && g_deg[i] == 0) {
            g_is_iso_tip[i] = 1;
            g_iso_tip_n++;
        }
    }

    seen = (int *)calloc((size_t)sphere_num, sizeof(int));
    stack = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    cc_sz = (int *)calloc((size_t)sphere_num, sizeof(int));
    if (!seen || !stack || !cc_sz) {
        free(seen); free(stack); free(cc_sz);
        return -3;
    }
    cid = 0;
    g_cc_max_sz = 0;
    g_cc_max_id = -1;
    for (i = 0; i < sphere_num; ++i) {
        int sp = 0, sz = 0;
        if (seen[i]) continue;
        stack[sp++] = i;
        seen[i] = 1;
        while (sp > 0) {
            int u = stack[--sp], k;
            g_cc_id[u] = cid;
            sz++;
            for (k = g_off[u]; k < g_off[u + 1]; ++k) {
                int v = g_adj[k];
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
    return 0;
}

/* BFS: can tip reach any fixed sphere in max CC? */
static int tip_reaches_root(int tip, int *dist_out, int *via_max_cc)
{
    int *seen, *q, *dist, qh = 0, qt = 0, found = 0;
    if (tip < 0 || tip >= sphere_num) return 0;
    if (g_is_iso_tip[tip] || g_deg[tip] == 0) {
        if (dist_out) *dist_out = -1;
        if (via_max_cc) *via_max_cc = 0;
        return 0;
    }
    seen = (int *)calloc((size_t)sphere_num, sizeof(int));
    q = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    dist = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    if (!seen || !q || !dist) {
        free(seen); free(q); free(dist);
        return 0;
    }
    q[qt++] = tip;
    seen[tip] = 1;
    dist[tip] = 0;
    while (qh < qt) {
        int u = q[qh++], k;
        if (g_is_fixed[u] && g_cc_id[u] == g_cc_max_id) {
            found = 1;
            if (dist_out) *dist_out = dist[u];
            if (via_max_cc) *via_max_cc = 1;
            break;
        }
        for (k = g_off[u]; k < g_off[u + 1]; ++k) {
            int v = g_adj[k];
            if (seen[v]) continue;
            seen[v] = 1;
            dist[v] = dist[u] + 1;
            q[qt++] = v;
        }
    }
    if (!found) {
        if (dist_out) *dist_out = -1;
        if (via_max_cc) *via_max_cc = (g_cc_id[tip] == g_cc_max_id);
    }
    free(seen);
    free(q);
    free(dist);
    return found;
}

static double compute_dt(void)
{
    double kn = (bond_num > 0 && bond_kn[0] > 0.0) ? bond_kn[0] : 1.0;
    double m = RHO_MAT * (4.0 / 3.0) * M_PI * g_R * g_R * g_R;
    double dt = 0.1 * sqrt(m / (kn + 1e-30));
    if (dt > 5.0e-7) dt = 5.0e-7;
    if (dt < 1.0e-8) dt = 1.0e-8;
    return dt;
}

static void section_Fz(double *sum_fz, double *sum_fz_tip, double *sum_fz_fix,
                       double *sum_fz_root, int *nbin_use)
{
    int i, k;
    double dx = (g_xmax - g_xmin) / (double)NBIN;
    for (k = 0; k < NBIN; ++k) {
        sum_fz[k] = sum_fz_tip[k] = sum_fz_fix[k] = sum_fz_root[k] = 0.0;
    }
    for (i = 0; i < sphere_num; ++i) {
        k = (int)floor((g_x0[i] - g_xmin) / (dx + 1e-30));
        if (k < 0) k = 0;
        if (k >= NBIN) k = NBIN - 1;
        sum_fz[k] += sphere_fz[i];
        if (g_is_tip[i]) sum_fz_tip[k] += sphere_fz[i];
        else if (g_is_fixed[i]) sum_fz_root[k] += sphere_fz[i];
        else sum_fz_fix[k] += sphere_fz[i];
    }
    *nbin_use = NBIN;
    (void)dx;
}

/* Layer bonds by bond midpoint x; accumulate Fn/Fs from tip toward root */
static void layer_bond_fs(double *sum_fn, double *sum_fs, double *sum_fn_pf,
                          double *sum_fs_pf, double *sum_fn_ff, double *sum_fs_ff,
                          int *nb, int *nb_pf, int *nb_ff)
{
    int b, k;
    double dx = (g_xmax - g_xmin) / (double)NBIN;
    for (k = 0; k < NBIN; ++k) {
        sum_fn[k] = sum_fs[k] = sum_fn_pf[k] = sum_fs_pf[k] = 0.0;
        sum_fn_ff[k] = sum_fs_ff[k] = 0.0;
        nb[k] = nb_pf[k] = nb_ff[k] = 0;
    }
    for (b = 0; b < bond_num; ++b) {
        int a, c, tip_end, free_end, both_free;
        double xm, afn, afs;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        xm = 0.5 * (g_x0[a] + g_x0[c]);
        k = (int)floor((xm - g_xmin) / (dx + 1e-30));
        if (k < 0) k = 0;
        if (k >= NBIN) k = NBIN - 1;
        afn = fabs(bond_fn[b]);
        afs = fabs(bond_fs[b]);
        sum_fn[k] += afn;
        sum_fs[k] += afs;
        nb[k]++;
        tip_end = (g_is_tip[a] || g_is_tip[c]);
        both_free = (!g_is_tip[a] && !g_is_fixed[a] && !g_is_tip[c] &&
                     !g_is_fixed[c]);
        free_end = ((!g_is_tip[a] && !g_is_fixed[a]) ||
                    (!g_is_tip[c] && !g_is_fixed[c]));
        /* PF: tip–free bond; FF: free–free bond */
        if (tip_end && free_end && !(g_is_tip[a] && g_is_tip[c])) {
            sum_fn_pf[k] += afn;
            sum_fs_pf[k] += afs;
            nb_pf[k]++;
        } else if (both_free) {
            sum_fn_ff[k] += afn;
            sum_fs_ff[k] += afs;
            nb_ff[k]++;
        }
    }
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
    apply_b1_once();
    for (b = 0; b < bond_num; ++b) {
        bond_sig_c[b] = 0.0;
        bond_tau_c[b] = 0.0;
    }
    printf("[BPM_XF] N=%d n_bond=%d R=%.6g phi=%.4f tip=%d fixed=%d\n",
           sphere_num, bond_num, g_R, prep.phi_solid, g_tip_n, g_fixed_n);
    return 0;
}

int main(void)
{
    FILE *fp, *fc;
    char path[512];
    int rc, i, step, tip_ok = 0, tip_fail = 0;
    int *tip_ids, n_tip_list = 0;
    double dt;
    double sum_fz[NBIN], sum_fz_tip[NBIN], sum_fz_free[NBIN], sum_fz_root[NBIN];
    double sum_fn[NBIN], sum_fs[NBIN], sum_fn_pf[NBIN], sum_fs_pf[NBIN];
    double sum_fn_ff[NBIN], sum_fs_ff[NBIN];
    int nb[NBIN], nb_pf[NBIN], nb_ff[NBIN], nbin_use;
    double Rz, F_ext, tip_uz, cum_fn = 0, cum_fs = 0;
    double w_max = 0, ty_max = 0, wy_max = 0;
    int sample_free = -1, omega_ok = 0, torque_seen = 0;
    double wy_before = 0, wy_after = 0, ty_sample = 0;

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    printf("[BPM_XF] tip→bond→root diagnosis (no long QS)\n");

    rc = setup_material();
    if (rc != 0) {
        printf("[BPM_XF] setup fail rc=%d\n", rc);
        prototype_finalize();
        free_all();
        return 2;
    }
    if (build_graph_and_cc() != 0) {
        printf("[BPM_XF] graph fail\n");
        prototype_finalize();
        free_all();
        return 2;
    }

    tip_ids = (int *)malloc(sizeof(int) * (size_t)(g_tip_n + 1));
    for (i = 0; i < sphere_num; ++i)
        if (g_is_tip[i]) tip_ids[n_tip_list++] = i;

    snprintf(path, sizeof(path), "%s/report/stageC_xforce.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (!fp) {
        prototype_finalize();
        free_all();
        return 4;
    }

    fprintf(fp, "BPM_PACKED Stage C — tip→bond→root force-path diagnosis\n");
    fprintf(fp, "Frozen packing/CONTACT/PARALLEL_MIN + B.1 scales; no long QS\n\n");

    fprintf(fp, "=== 1. Tip connectivity to root (max CC) ===\n");
    fprintf(fp, "  tip_n=%d  iso_tip_n=%d  max_cc_size=%d cover=%.4f\n",
            g_tip_n, g_iso_tip_n, g_cc_max_sz,
            (double)g_cc_max_sz / (double)sphere_num);
    fprintf(fp, "  id x0 deg iso reach_root dist in_maxCC\n");
    for (i = 0; i < n_tip_list; ++i) {
        int id = tip_ids[i], dist = -1, via = 0, reach;
        reach = tip_reaches_root(id, &dist, &via);
        if (reach) tip_ok++;
        else tip_fail++;
        fprintf(fp, "  %d %.6e %d %d %d %d %d\n", id, g_x0[id], g_deg[id],
                g_is_iso_tip[id], reach, dist,
                g_cc_id[id] == g_cc_max_id);
    }
    fprintf(fp, "  summary: reach_root=%d  fail=%d  (iso counted in fail)\n\n",
            tip_ok, tip_fail);

    /* pick a free non-tip sample for omega check */
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        if (g_is_tip[i] || g_is_fixed[i]) continue;
        if (g_x0[i] > g_xmax - 4.0 * face_band()) {
            sample_free = i;
            break;
        }
    }

    dt = compute_dt();
    proto_dt = dt;
    printf("[BPM_XF] short run steps=%d dt=%.3e\n", SHORT_STEPS, dt);

    /* zero bond state */
    for (i = 0; i < bond_num; ++i) {
        bond_usx[i] = bond_usy[i] = bond_usz[i] = 0.0;
        bond_thbx[i] = bond_thby[i] = bond_thbz[i] = 0.0;
        bond_tht[i] = 0.0;
    }

    snprintf(path, sizeof(path), "%s/curve/stageC_xforce_sections.csv", OUT_DIR);
    fc = fopen(path, "w");
    if (fc)
        fprintf(fc,
                "step,bin,x_mid,sum_Fz,sum_Fz_tip,sum_Fz_free,sum_Fz_root,"
                "sum_abs_Fn,sum_abs_Fs,sum_abs_Fn_PF,sum_abs_Fs_PF,"
                "sum_abs_Fn_FF,sum_abs_Fs_FF,n_bond,n_PF,n_FF\n");

    for (step = 0; step <= SHORT_STEPS; ++step) {
        sphere_clear_force();
        pp_apply_interaction_law();
        apply_tip_load(FZ);

        if (step == 0 || step == SHORT_STEPS / 2 || step == SHORT_STEPS) {
            section_Fz(sum_fz, sum_fz_tip, sum_fz_free, sum_fz_root, &nbin_use);
            layer_bond_fs(sum_fn, sum_fs, sum_fn_pf, sum_fs_pf, sum_fn_ff,
                          sum_fs_ff, nb, nb_pf, nb_ff);
            Rz = 0.0;
            F_ext = 0.0;
            tip_uz = 0.0;
            {
                int nt = 0;
                for (i = 0; i < sphere_num; ++i) {
                    if (g_is_fixed[i]) Rz += sphere_fz[i];
                    if (g_is_tip[i]) {
                        F_ext += FZ / (double)g_tip_n;
                        tip_uz += sphere_z[i] - g_z0[i];
                        nt++;
                    }
                }
                if (nt > 0) tip_uz /= (double)nt;
            }
            fprintf(fp, "=== Snapshot step=%d t=%.4e tip_uz=%.4e ===\n", step,
                    step * dt, tip_uz);
            fprintf(fp, "  F_ext=%.6e  Rz(fixed)=%.6e  react_err=%.6e\n", F_ext,
                    Rz, fabs(Rz - (-FZ)) / (fabs(FZ) + 1e-30));
            fprintf(fp, "  react_balance |Rz+F_ext|=%.6e  (0 if load reaches root)\n",
                    fabs(Rz + F_ext));
            fprintf(fp, "  bin x_mid  ΣFz  ΣFz_tip  ΣFz_free  ΣFz_root  "
                        "Σ|Fn| Σ|Fs| Σ|Fn|_PF Σ|Fs|_PF\n");
            for (i = 0; i < NBIN; ++i) {
                double xmid =
                    g_xmin + (i + 0.5) * (g_xmax - g_xmin) / (double)NBIN;
                fprintf(fp,
                        "  %2d %.4f  %.3e  %.3e  %.3e  %.3e  %.3e %.3e %.3e %.3e\n",
                        i, xmid, sum_fz[i], sum_fz_tip[i], sum_fz_free[i],
                        sum_fz_root[i], sum_fn[i], sum_fs[i], sum_fn_pf[i],
                        sum_fs_pf[i]);
                if (fc)
                    fprintf(fc,
                            "%d,%d,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
                            "%.16e,%.16e,%.16e,%.16e,%d,%d,%d\n",
                            step, i, xmid, sum_fz[i], sum_fz_tip[i],
                            sum_fz_free[i], sum_fz_root[i], sum_fn[i],
                            sum_fs[i], sum_fn_pf[i], sum_fs_pf[i], sum_fn_ff[i],
                            sum_fs_ff[i], nb[i], nb_pf[i], nb_ff[i]);
            }
            /* tip-first layer = last bins (high x) */
            fprintf(fp, "  tip-layer (bins %d-%d) PF n=%d Fn=%.3e Fs=%.3e; "
                        "FF n=%d Fn=%.3e Fs=%.3e\n",
                    NBIN - 2, NBIN - 1, nb_pf[NBIN - 1] + nb_pf[NBIN - 2],
                    sum_fn_pf[NBIN - 1] + sum_fn_pf[NBIN - 2],
                    sum_fs_pf[NBIN - 1] + sum_fs_pf[NBIN - 2],
                    nb_ff[NBIN - 1] + nb_ff[NBIN - 2],
                    sum_fn_ff[NBIN - 1] + sum_fn_ff[NBIN - 2],
                    sum_fs_ff[NBIN - 1] + sum_fs_ff[NBIN - 2]);
            cum_fn = cum_fs = 0.0;
            fprintf(fp, "  cumulative |Fn|/|Fs| from tip→root (high→low bin):\n");
            for (i = NBIN - 1; i >= 0; --i) {
                cum_fn += sum_fn[i];
                cum_fs += sum_fs[i];
                fprintf(fp, "    through bin>=%d: cumFn=%.3e cumFs=%.3e\n", i,
                        cum_fn, cum_fs);
            }
            fprintf(fp, "\n");
        }

        /* omega / torque probe on one step mid-run */
        if (step == SHORT_STEPS / 4 && sample_free >= 0 && sphere_wy &&
            sphere_ty) {
            wy_before = sphere_wy[sample_free];
            ty_sample = sphere_ty[sample_free];
            if (fabs(ty_sample) > 1e-30) torque_seen = 1;
        }

        dem_step();
        pin_fixed();
        dem_damp();

        if (step == SHORT_STEPS / 4 && sample_free >= 0 && sphere_wy) {
            wy_after = sphere_wy[sample_free];
            if (fabs(wy_after - wy_before) > 1e-20) omega_ok = 1;
        }

        for (i = 0; i < sphere_num; ++i) {
            double w, t;
            if (sphere_motion_mode[i] != MOTION_FREE) continue;
            w = 0.0;
            t = 0.0;
            if (sphere_wy) w = fabs(sphere_wy[i]);
            if (sphere_ty) t = fabs(sphere_ty[i]);
            if (w > wy_max) wy_max = w;
            if (t > ty_max) ty_max = t;
            {
                double uz = fabs(sphere_z[i] - g_z0[i]);
                if (uz > w_max) w_max = uz;
            }
        }
    }
    if (fc) fclose(fc);

    fprintf(fp, "=== 2. Rotation / torque path ===\n");
    fprintf(fp, "  sample_free=%d  ty=%.3e  wy_before=%.3e wy_after=%.3e\n",
            sample_free, ty_sample, wy_before, wy_after);
    fprintf(fp, "  torque_seen=%d  omega_integrated=%d\n", torque_seen,
            omega_ok);
    fprintf(fp, "  max|uz|=%.3e  max|wy|=%.3e  max|ty|=%.3e over short run\n",
            w_max, wy_max, ty_max);
    fprintf(fp, "  dem_step integrates omega from torque/I when inertia>0;\n");
    fprintf(fp, "  bond_force_parallel uses omega in vs (us) and relative wr\n");
    fprintf(fp, "  (thb) when proto_dt>0. Short-run evidence above.\n\n");

    fprintf(fp, "=== 3. Where does -1 N disappear? ===\n");
    fprintf(fp, "  At step=0 (no deformation): ΣFz only on tip bins; Rz=0.\n");
    fprintf(fp, "  If after short steps Rz still ~0 and free-bin ΣFz~0 while\n");
    fprintf(fp, "  tip_uz stays << tip_EB, load is not transmitted into beam\n");
    fprintf(fp, "  shear/bending channels (see section tables).\n");
    fprintf(fp, "  Isolated tips (%d): carry load share but have no bond path.\n\n",
            g_iso_tip_n);

    fprintf(fp, "=== 4. QS residual fix note ===\n");
    fprintf(fp, "  Stage C static_resid updated: includes fixed-end reaction\n");
    fprintf(fp, "  imbalance |Rz-(-F)|/|F| inside residual (not tip-known only).\n");

    fclose(fp);
    free(tip_ids);

    printf("[BPM_XF] tip_reach=%d/%d iso=%d Rz_final check in report\n", tip_ok,
           g_tip_n, g_iso_tip_n);
    printf("[BPM_XF] omega_ok=%d torque_seen=%d max_uz=%.3e\n", omega_ok,
           torque_seen, w_max);
    printf("[BPM_XF] wrote %s/report/stageC_xforce.txt\n", OUT_DIR);

    prototype_finalize();
    free_all();
    return 0;
}
