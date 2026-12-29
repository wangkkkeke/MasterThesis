/*
 * BPM_PACKED Stage C — full-beam layer-to-layer force-chain diagnosis.
 * Same packing + CONTACT + PARALLEL_MIN + B.1 as tipcensus/xsection.
 * Trace tip→root adjacent x-layers; locate first ΣFz drop to ~0.
 * No scale / gap_tol / packing / Bond Law change. Short probe only.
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
#define SHORT_STEPS  2000
#define DEM_DAMP     0.99
#define FZ_DROP_ABS  1.0e-3   /* |ΣFz| below this ≈ 0 */
#define FZ_ALIVE_ABS 1.0e-2   /* |ΣFz| above this = clearly nonzero */
#define MAX_LAYERS   512

static double *g_x0, *g_y0, *g_z0;
static double *g_kn0, *g_ks0;
static int *g_is_fixed, *g_is_tip;
static int *g_layer;      /* 0=tip shell ... increasing toward root */
static int *g_deg;        /* global bond degree */
static int g_fixed_n, g_tip_n, g_nlayer;
static double g_R, g_xmin, g_xmax;

typedef struct {
    int layer_i, layer_j; /* tip-ward, root-ward */
    int n_cand, n_bond;
    int n_pf, n_ff, n_ot;
    double Fx, Fz, My;
    double Fx_pf, Fz_pf, My_pf;
    double Fx_ff, Fz_ff, My_ff;
    double sum_abs_Fn, sum_abs_Fs, sum_abs_Mb;
    double max_abs_Fn, max_abs_Fs, max_abs_Mb;
    double mean_abs_Fn, mean_abs_Fs, mean_abs_Mb;
    /* per-layer stats (i and j) */
    int ni, nj;
    int cc_i, cc_j;           /* max intra-layer CC size */
    int floater_i, floater_j; /* deg_global==0 */
    int in_maxcc_i, in_maxcc_j;
} LayerCut;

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
    free(g_is_fixed); free(g_is_tip); free(g_layer); free(g_deg);
    g_x0 = g_y0 = g_z0 = g_kn0 = g_ks0 = 0;
    g_is_fixed = g_is_tip = g_layer = g_deg = 0;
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

static void mark_bc_and_layers(void)
{
    int i;
    double band = face_band();
    double span;
    g_fixed_n = g_tip_n = 0;
    g_xmin = g_x0[0];
    g_xmax = g_x0[0];
    for (i = 1; i < sphere_num; ++i) {
        if (g_x0[i] < g_xmin) g_xmin = g_x0[i];
        if (g_x0[i] > g_xmax) g_xmax = g_x0[i];
    }
    span = g_xmax - g_xmin;
    g_nlayer = (int)ceil(span / band + 1e-12);
    if (g_nlayer < 2) g_nlayer = 2;
    if (g_nlayer > MAX_LAYERS) g_nlayer = MAX_LAYERS;

    for (i = 0; i < sphere_num; ++i) {
        double dx = g_xmax - g_x0[i];
        int L = (int)floor(dx / band);
        if (L < 0) L = 0;
        if (L >= g_nlayer) L = g_nlayer - 1;
        g_layer[i] = L;
        g_is_fixed[i] = g_is_tip[i] = 0;
        if (g_x0[i] - g_xmin <= band) {
            g_is_fixed[i] = 1;
            sphere_motion_mode[i] = MOTION_UNSET;
            g_fixed_n++;
        } else if (L == 0) {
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

static void reset_state(void)
{
    int i, b;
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

static void bond_force_on_A(int b, double *fx, double *fy, double *fz,
                            double *Fn, double *Fs, double *Mb)
{
    int a, c;
    double dx, dy, dz, L, nx, ny, nz, un;
    double Fs_x, Fs_y, Fs_z, Mbx, Mby, Mbz;
    double A, Isec, pb_kn, pb_ks, eps = 1e-30;

    *fx = *fy = *fz = 0.0;
    *Fn = *Fs = *Mb = 0.0;
    if (bond_active[b] != BOND_ACTIVE) return;
    a = bond_sphereA[b];
    c = bond_sphereB[b];
    dx = sphere_x[a] - sphere_x[c];
    dy = sphere_y[a] - sphere_y[c];
    dz = sphere_z[a] - sphere_z[c];
    L = sqrt(dx * dx + dy * dy + dz * dz);
    if (L < eps) return;
    nx = dx / L;
    ny = dy / L;
    nz = dz / L;
    A = bond_A[b];
    Isec = bond_I[b];
    pb_kn = bond_pb_kn[b];
    pb_ks = bond_pb_ks[b];
    un = L - bond_L0[b];
    *Fn = proto_pb_enable_fn ? (pb_kn * A * un) : 0.0;
    Fs_x = proto_pb_enable_fs ? (-pb_ks * A * bond_usx[b]) : 0.0;
    Fs_y = proto_pb_enable_fs ? (-pb_ks * A * bond_usy[b]) : 0.0;
    Fs_z = proto_pb_enable_fs ? (-pb_ks * A * bond_usz[b]) : 0.0;
    *Fs = sqrt(Fs_x * Fs_x + Fs_y * Fs_y + Fs_z * Fs_z);
    Mbx = proto_pb_enable_mb
              ? (-proto_pb_bending_scale * pb_kn * Isec * bond_thbx[b])
              : 0.0;
    Mby = proto_pb_enable_mb
              ? (-proto_pb_bending_scale * pb_kn * Isec * bond_thby[b])
              : 0.0;
    Mbz = proto_pb_enable_mb
              ? (-proto_pb_bending_scale * pb_kn * Isec * bond_thbz[b])
              : 0.0;
    *Mb = sqrt(Mbx * Mbx + Mby * Mby + Mbz * Mbz);
    *fx = -(*Fn) * nx + Fs_x;
    *fy = -(*Fn) * ny + Fs_y;
    *fz = -(*Fn) * nz + Fs_z;
}

static int bond_class_pf_ff(int a, int c)
{
    int tip_end = g_is_tip[a] || g_is_tip[c];
    int both_free = !g_is_tip[a] && !g_is_fixed[a] && !g_is_tip[c] &&
                    !g_is_fixed[c];
    int free_end = (!g_is_tip[a] && !g_is_fixed[a]) ||
                   (!g_is_tip[c] && !g_is_fixed[c]);
    if (tip_end && free_end && !(g_is_tip[a] && g_is_tip[c])) return 1;
    if (both_free) return 2;
    return 0;
}

static void build_global_deg(void)
{
    int b, i;
    free(g_deg);
    g_deg = (int *)calloc((size_t)sphere_num, sizeof(int));
    if (!g_deg) return;
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
        g_deg[a]++;
        g_deg[c]++;
    }
    (void)i;
}

/* Max CC size among particles with g_layer==L using only intra-layer bonds. */
static int layer_max_cc(int L)
{
    int i, b, n = 0, *map, *imap, *off, *adj, *deg, *seen, *stack;
    int e = 0, maxsz = 0;

    map = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    if (!map) return 0;
    for (i = 0; i < sphere_num; ++i) map[i] = -1;
    for (i = 0; i < sphere_num; ++i) {
        if (g_layer[i] != L) continue;
        map[i] = n++;
    }
    if (n == 0) {
        free(map);
        return 0;
    }
    imap = (int *)malloc(sizeof(int) * (size_t)n);
    deg = (int *)calloc((size_t)n, sizeof(int));
    if (!imap || !deg) {
        free(map); free(imap); free(deg);
        return 0;
    }
    for (i = 0; i < sphere_num; ++i)
        if (map[i] >= 0) imap[map[i]] = i;

    for (b = 0; b < bond_num; ++b) {
        int a, c, ia, ic;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        ia = map[a];
        ic = map[c];
        if (ia < 0 || ic < 0) continue;
        deg[ia]++;
        deg[ic]++;
        e++;
    }
    off = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    adj = (int *)malloc(sizeof(int) * (size_t)(2 * e + 4));
    if (!off || !adj) {
        free(map); free(imap); free(deg); free(off); free(adj);
        return 0;
    }
    off[0] = 0;
    for (i = 0; i < n; ++i) off[i + 1] = off[i] + deg[i];
    for (i = 0; i < n; ++i) deg[i] = 0;
    for (b = 0; b < bond_num; ++b) {
        int a, c, ia, ic, pa, pc;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        ia = map[a];
        ic = map[c];
        if (ia < 0 || ic < 0) continue;
        pa = off[ia] + deg[ia]++;
        pc = off[ic] + deg[ic]++;
        adj[pa] = ic;
        adj[pc] = ia;
    }
    seen = (int *)calloc((size_t)n, sizeof(int));
    stack = (int *)malloc(sizeof(int) * (size_t)n);
    if (!seen || !stack) {
        free(map); free(imap); free(deg); free(off); free(adj);
        free(seen); free(stack);
        return 0;
    }
    for (i = 0; i < n; ++i) {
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
        if (sz > maxsz) maxsz = sz;
    }
    free(map); free(imap); free(deg); free(off); free(adj);
    free(seen); free(stack);
    return maxsz;
}

/* Global max-CC id cover count per layer. */
static void global_maxcc_per_layer(int *in_maxcc, int nlayer)
{
    int i, b, *deg, *off, *adj, *seen, *stack, *cc_sz, *cc_id;
    int e = 0, cid = 0, max_id = -1, max_sz = 0;

    for (i = 0; i < nlayer; ++i) in_maxcc[i] = 0;
    deg = (int *)calloc((size_t)sphere_num, sizeof(int));
    cc_id = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    if (!deg || !cc_id) {
        free(deg); free(cc_id);
        return;
    }
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        deg[a]++;
        deg[c]++;
        e++;
    }
    off = (int *)malloc(sizeof(int) * (size_t)(sphere_num + 1));
    adj = (int *)malloc(sizeof(int) * (size_t)(2 * e + 4));
    if (!off || !adj) {
        free(deg); free(cc_id); free(off); free(adj);
        return;
    }
    off[0] = 0;
    for (i = 0; i < sphere_num; ++i) off[i + 1] = off[i] + deg[i];
    for (i = 0; i < sphere_num; ++i) deg[i] = 0;
    for (b = 0; b < bond_num; ++b) {
        int a, c, ia, ic;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        ia = off[a] + deg[a]++;
        ic = off[c] + deg[c]++;
        adj[ia] = c;
        adj[ic] = a;
    }
    seen = (int *)calloc((size_t)sphere_num, sizeof(int));
    stack = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    cc_sz = (int *)calloc((size_t)sphere_num, sizeof(int));
    if (!seen || !stack || !cc_sz) {
        free(deg); free(cc_id); free(off); free(adj);
        free(seen); free(stack); free(cc_sz);
        return;
    }
    for (i = 0; i < sphere_num; ++i) {
        int sp = 0, sz = 0;
        if (seen[i]) continue;
        stack[sp++] = i;
        seen[i] = 1;
        while (sp > 0) {
            int u = stack[--sp], k;
            cc_id[u] = cid;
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
        if (sz > max_sz) {
            max_sz = sz;
            max_id = cid;
        }
        cid++;
    }
    for (i = 0; i < sphere_num; ++i) {
        int L = g_layer[i];
        if (L < 0 || L >= nlayer) continue;
        if (cc_id[i] == max_id) in_maxcc[L]++;
    }
    free(deg); free(cc_id); free(off); free(adj);
    free(seen); free(stack); free(cc_sz);
}

static int setup_material(CandidateList *all_cands)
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
    g_layer = (int *)calloc((size_t)sphere_num, sizeof(int));
    if (!g_is_fixed || !g_is_tip || !g_layer) return -4;
    mark_bc_and_layers();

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
    /* Keep full CONTACT candidate list for layer cand counts. */
    if (candidate_list_init(all_cands, cands.n + 8) != 0) {
        candidate_list_free(&cands);
        return -5;
    }
    for (i = 0; i < cands.n; ++i) {
        if (candidate_list_push(all_cands, cands.pairs[i].id_a,
                                cands.pairs[i].id_b, cands.pairs[i].dist,
                                cands.pairs[i].gap,
                                cands.pairs[i].flags) != 0) {
            candidate_list_free(&cands);
            candidate_list_free(all_cands);
            return -5;
        }
    }
    if (interaction_build_bonds_from_candidates(
            &cands, BUILD_POLICY_LEGACY_BOND_1TO1) != 0) {
        candidate_list_free(&cands);
        candidate_list_free(all_cands);
        return -7;
    }
    candidate_list_free(&cands);
    if (bond_create() != 0) {
        candidate_list_free(all_cands);
        return -8;
    }
    if (bond_pb_calibrate_all(E_MAT, NU_MAT) != 0) {
        candidate_list_free(all_cands);
        return -9;
    }
    if (capture_base_stiff() != 0) {
        candidate_list_free(all_cands);
        return -10;
    }
    apply_b1_once();
    for (b = 0; b < bond_num; ++b) {
        bond_sig_c[b] = 0.0;
        bond_tau_c[b] = 0.0;
    }
    build_global_deg();
    printf("[BPM_LC] N=%d n_bond=%d tip=%d fixed=%d nlayer=%d cand=%d\n",
           sphere_num, bond_num, g_tip_n, g_fixed_n, g_nlayer, all_cands->n);
    return 0;
}

static void fill_cut(LayerCut *cut, int Li, int Lj, const CandidateList *cands,
                     const int *n_layer, const int *floater,
                     const int *in_maxcc, const int *cc_intra)
{
    int k, b;
    double yc = 0, zc = 0;
    int ncent = 0;

    memset(cut, 0, sizeof(*cut));
    cut->layer_i = Li;
    cut->layer_j = Lj;
    cut->ni = n_layer[Li];
    cut->nj = n_layer[Lj];
    cut->floater_i = floater[Li];
    cut->floater_j = floater[Lj];
    cut->in_maxcc_i = in_maxcc[Li];
    cut->in_maxcc_j = in_maxcc[Lj];
    cut->cc_i = cc_intra[Li];
    cut->cc_j = cc_intra[Lj];

    for (k = 0; k < cands->n; ++k) {
        int a = cands->pairs[k].id_a;
        int c = cands->pairs[k].id_b;
        int la = g_layer[a], lc = g_layer[c];
        if ((la == Li && lc == Lj) || (la == Lj && lc == Li)) cut->n_cand++;
    }

    for (k = 0; k < sphere_num; ++k) {
        if (g_layer[k] != Li) continue;
        yc += g_y0[k];
        zc += g_z0[k];
        ncent++;
    }
    if (ncent > 0) {
        yc /= (double)ncent;
        zc /= (double)ncent;
    }

    for (b = 0; b < bond_num; ++b) {
        int a, c, la, lc, tip_side_a, cls;
        double fx, fy, fz, Fn, Fs, Mb;
        double Fx, Fz, My, rx, rz, x_cut;
        double band = face_band();
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        la = g_layer[a];
        lc = g_layer[c];
        if (!((la == Li && lc == Lj) || (la == Lj && lc == Li))) continue;
        cut->n_bond++;
        cls = bond_class_pf_ff(a, c);
        if (cls == 1) cut->n_pf++;
        else if (cls == 2) cut->n_ff++;
        else cut->n_ot++;

        bond_force_on_A(b, &fx, &fy, &fz, &Fn, &Fs, &Mb);
        {
            double aFn = fabs(Fn), aFs = fabs(Fs), aMb = fabs(Mb);
            cut->sum_abs_Fn += aFn;
            cut->sum_abs_Fs += aFs;
            cut->sum_abs_Mb += aMb;
            if (aFn > cut->max_abs_Fn) cut->max_abs_Fn = aFn;
            if (aFs > cut->max_abs_Fs) cut->max_abs_Fs = aFs;
            if (aMb > cut->max_abs_Mb) cut->max_abs_Mb = aMb;
        }
        /* tip-side = layer Li (smaller layer index, closer to tip) */
        tip_side_a = (la == Li);
        if (tip_side_a) {
            Fx = fx;
            Fz = fz;
            rx = g_x0[a];
            rz = g_z0[a] - zc;
        } else {
            Fx = -fx;
            Fz = -fz;
            rx = g_x0[c];
            rz = g_z0[c] - zc;
        }
        /* cut plane ~ boundary between Li and Lj */
        x_cut = g_xmax - (Li + 1) * band;
        My = rz * Fx - (rx - x_cut) * Fz;
        cut->Fx += Fx;
        cut->Fz += Fz;
        cut->My += My;
        if (cls == 1) {
            cut->Fx_pf += Fx;
            cut->Fz_pf += Fz;
            cut->My_pf += My;
        } else if (cls == 2) {
            cut->Fx_ff += Fx;
            cut->Fz_ff += Fz;
            cut->My_ff += My;
        }
    }
    if (cut->n_bond > 0) {
        cut->mean_abs_Fn = cut->sum_abs_Fn / (double)cut->n_bond;
        cut->mean_abs_Fs = cut->sum_abs_Fs / (double)cut->n_bond;
        cut->mean_abs_Mb = cut->sum_abs_Mb / (double)cut->n_bond;
    }
}

int main(void)
{
    CandidateList all_cands;
    LayerCut *cuts = 0;
    FILE *fp, *fc;
    char path[512];
    int rc, i, step, ncut, cut_loc = -1;
    int *n_layer, *floater, *in_maxcc, *cc_intra;
    double dt, Rz;
    const char *cause = "UNKNOWN";
    double prev_abs = 0.0;

    memset(&all_cands, 0, sizeof(all_cands));
    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    printf("[BPM_LC] full-beam layer force-chain diagnosis (no long QS)\n");

    rc = setup_material(&all_cands);
    if (rc != 0) {
        printf("[BPM_LC] setup fail rc=%d\n", rc);
        prototype_finalize();
        free_all();
        return 2;
    }

    ncut = g_nlayer - 1;
    cuts = (LayerCut *)calloc((size_t)ncut, sizeof(LayerCut));
    n_layer = (int *)calloc((size_t)g_nlayer, sizeof(int));
    floater = (int *)calloc((size_t)g_nlayer, sizeof(int));
    in_maxcc = (int *)calloc((size_t)g_nlayer, sizeof(int));
    cc_intra = (int *)calloc((size_t)g_nlayer, sizeof(int));
    if (!cuts || !n_layer || !floater || !in_maxcc || !cc_intra) {
        printf("[BPM_LC] alloc fail\n");
        candidate_list_free(&all_cands);
        prototype_finalize();
        free_all();
        return 3;
    }
    for (i = 0; i < sphere_num; ++i) {
        int L = g_layer[i];
        if (L < 0 || L >= g_nlayer) continue;
        n_layer[L]++;
        if (g_deg && g_deg[i] == 0) floater[L]++;
    }
    global_maxcc_per_layer(in_maxcc, g_nlayer);
    for (i = 0; i < g_nlayer; ++i)
        cc_intra[i] = layer_max_cc(i);

    dt = compute_dt();
    proto_dt = dt;
    reset_state();
    printf("[BPM_LC] short probe steps=%d dt=%.3e ncut=%d\n", SHORT_STEPS, dt,
           ncut);
    for (step = 0; step <= SHORT_STEPS; ++step) {
        sphere_clear_force();
        pp_apply_interaction_law();
        apply_tip_load(FZ);
        if (step < SHORT_STEPS) {
            dem_step();
            pin_fixed();
            dem_damp();
        }
    }
    Rz = 0.0;
    for (i = 0; i < sphere_num; ++i)
        if (g_is_fixed[i]) Rz += sphere_fz[i];

    for (i = 0; i < ncut; ++i)
        fill_cut(&cuts[i], i, i + 1, &all_cands, n_layer, floater, in_maxcc,
                 cc_intra);

    /* tip→root: first cut where ΣFz goes from alive to ≈0 */
    for (i = 0; i < ncut; ++i) {
        double a = fabs(cuts[i].Fz);
        if (i == 0) {
            prev_abs = a;
            continue;
        }
        if (prev_abs >= FZ_ALIVE_ABS && a <= FZ_DROP_ABS) {
            cut_loc = i;
            break;
        }
        /* also: sudden collapse (drop by >10x and now small) */
        if (prev_abs >= FZ_ALIVE_ABS && a < 0.1 * prev_abs &&
            a <= FZ_DROP_ABS * 10.0) {
            cut_loc = i;
            break;
        }
        prev_abs = a;
    }
    /* if never alive then first zero-bond cut */
    if (cut_loc < 0) {
        for (i = 0; i < ncut; ++i) {
            if (fabs(cuts[i].Fz) >= FZ_ALIVE_ABS) break;
        }
        for (; i < ncut; ++i) {
            if (fabs(cuts[i].Fz) <= FZ_DROP_ABS) {
                cut_loc = i;
                break;
            }
        }
    }

    if (cut_loc >= 0) {
        LayerCut *c = &cuts[cut_loc];
        LayerCut *p = (cut_loc > 0) ? &cuts[cut_loc - 1] : 0;
        int bond_drop = (p && p->n_bond > 0 &&
                         c->n_bond * 5 <= p->n_bond) ||
                        (c->n_bond == 0);
        int force_dead = (c->n_bond > 0) && (fabs(c->Fz) <= FZ_DROP_ABS) &&
                         (c->mean_abs_Fn + c->mean_abs_Fs < 1e-6);
        int force_cancel = (c->n_bond > 0) && (fabs(c->Fz) <= FZ_DROP_ABS) &&
                           (c->sum_abs_Fn + c->sum_abs_Fs > 1e-3);
        int cc_drop =
            (c->cc_j * 2 < c->nj && c->nj > 10) ||
            (c->in_maxcc_j * 2 < c->nj && c->nj > 10);
        int float_spike =
            (c->floater_j * 5 >= c->nj && c->nj > 5) ||
            (p && c->floater_j > p->floater_j + 5);

        if (c->n_bond == 0 || bond_drop)
            cause = "NO_CROSS_BOND";
        else if (force_dead)
            cause = "BOND_BUT_NO_FORCE";
        else if (force_cancel)
            cause = "BOND_FORCE_CANCEL_OR_LOCAL";
        else if (float_spike || cc_drop)
            cause = "FLOATER_OR_SMALL_CC";
        else if (c->n_pf > 0 && fabs(c->Fz_pf) > 10.0 * fabs(c->Fz_ff + 1e-30) &&
                 fabs(c->Fz) <= FZ_DROP_ABS)
            cause = "PF_FF_CHANNEL";
        else if (c->n_bond > 0 && fabs(c->Fz) <= FZ_DROP_ABS)
            cause = "BOND_BUT_NO_FORCE";
        else
            cause = "MIXED_OR_DEEPER";
    } else {
        cause = "NO_CLEAR_DROP";
    }

    snprintf(path, sizeof(path), "%s/report/stageC_layerchain.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (!fp) {
        candidate_list_free(&all_cands);
        free(cuts); free(n_layer); free(floater); free(in_maxcc); free(cc_intra);
        prototype_finalize();
        free_all();
        return 4;
    }
    snprintf(path, sizeof(path), "%s/curve/stageC_layerchain.csv", OUT_DIR);
    fc = fopen(path, "w");
    if (fc)
        fprintf(fc,
                "cut,Li,Lj,n_cand,n_bond,n_pf,n_ff,n_ot,"
                "Fx,Fz,My,Fz_pf,Fz_ff,"
                "mean_Fn,mean_Fs,mean_Mb,max_Fn,max_Fs,max_Mb,"
                "ni,nj,cc_i,cc_j,floater_i,floater_j,in_maxcc_i,in_maxcc_j\n");

    fprintf(fp, "BPM_PACKED Stage C — full-beam layer force-chain diagnosis\n");
    fprintf(fp, "Same packing+CONTACT+PARALLEL_MIN+B.1; short probe only\n");
    fprintf(fp, "band=%.6e (=%.2f*2R) nlayer=%d ncut=%d\n", face_band(),
            FACE_TOL_FAC, g_nlayer, ncut);
    fprintf(fp, "SHORT_STEPS=%d dt=%.3e Rz=%.6e tip_n=%d\n", SHORT_STEPS, dt, Rz,
            g_tip_n);
    fprintf(fp, "FZ_ALIVE=%.3e FZ_DROP=%.3e\n\n", FZ_ALIVE_ABS, FZ_DROP_ABS);

    fprintf(fp, "=== Layer roster (tip=0 → root) ===\n");
    fprintf(fp, "  L  n  floater  intra_maxCC  in_global_maxCC\n");
    for (i = 0; i < g_nlayer; ++i)
        fprintf(fp, "  %3d %5d %5d %5d %5d\n", i, n_layer[i], floater[i],
                cc_intra[i], in_maxcc[i]);
    fprintf(fp, "\n");

    fprintf(fp, "=== Adjacent cuts layer_i ↔ layer_{i+1} (tip→root) ===\n");
    fprintf(fp,
            "cut Li Lj  cand bond PF FF OT  ΣFx ΣFz ΣMy  Fz_PF Fz_FF  "
            "mean|Fn| mean|Fs| mean|Mb|  max|Fn| max|Fs| max|Mb|  "
            "ni nj cc_i cc_j flt_i flt_j maxcc_i maxcc_j\n");
    for (i = 0; i < ncut; ++i) {
        LayerCut *c = &cuts[i];
        fprintf(fp,
                "%3d %3d %3d  %4d %4d %3d %3d %3d  "
                "%.3e %.3e %.3e  %.3e %.3e  "
                "%.3e %.3e %.3e  %.3e %.3e %.3e  "
                "%d %d %d %d %d %d %d %d%s\n",
                i, c->layer_i, c->layer_j, c->n_cand, c->n_bond, c->n_pf,
                c->n_ff, c->n_ot, c->Fx, c->Fz, c->My, c->Fz_pf, c->Fz_ff,
                c->mean_abs_Fn, c->mean_abs_Fs, c->mean_abs_Mb, c->max_abs_Fn,
                c->max_abs_Fs, c->max_abs_Mb, c->ni, c->nj, c->cc_i, c->cc_j,
                c->floater_i, c->floater_j, c->in_maxcc_i, c->in_maxcc_j,
                (i == cut_loc) ? "  <-- CUT_LOC" : "");
        if (fc)
            fprintf(fc,
                    "%d,%d,%d,%d,%d,%d,%d,%d,%.16e,%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%d,%d,%d,%d,%d,%d,"
                    "%d,%d\n",
                    i, c->layer_i, c->layer_j, c->n_cand, c->n_bond, c->n_pf,
                    c->n_ff, c->n_ot, c->Fx, c->Fz, c->My, c->Fz_pf, c->Fz_ff,
                    c->mean_abs_Fn, c->mean_abs_Fs, c->mean_abs_Mb,
                    c->max_abs_Fn, c->max_abs_Fs, c->max_abs_Mb, c->ni, c->nj,
                    c->cc_i, c->cc_j, c->floater_i, c->floater_j, c->in_maxcc_i,
                    c->in_maxcc_j);
    }
    fprintf(fp, "\n");

    fprintf(fp, "=== CUT_LOC verdict ===\n");
    if (cut_loc < 0) {
        fprintf(fp, "  CUT_LOC=NONE (no tip→root ΣFz drop detected)\n");
        fprintf(fp, "  cause=%s\n", cause);
    } else {
        LayerCut *c = &cuts[cut_loc];
        LayerCut *p = (cut_loc > 0) ? &cuts[cut_loc - 1] : 0;
        fprintf(fp, "  CUT_LOC=%d  (layer_%d ↔ layer_%d)\n", cut_loc,
                c->layer_i, c->layer_j);
        fprintf(fp, "  x_cut≈%.6e  (xmax-(Li+1)*band)\n",
                g_xmax - (c->layer_i + 1) * face_band());
        if (p)
            fprintf(fp, "  prev cut ΣFz=%.6e n_bond=%d\n", p->Fz, p->n_bond);
        fprintf(fp, "  this cut ΣFz=%.6e n_bond=%d n_cand=%d\n", c->Fz,
                c->n_bond, c->n_cand);
        fprintf(fp, "  Fz_PF=%.6e Fz_FF=%.6e\n", c->Fz_pf, c->Fz_ff);
        fprintf(fp, "  mean|Fn|=%.3e |Fs|=%.3e |Mb|=%.3e\n", c->mean_abs_Fn,
                c->mean_abs_Fs, c->mean_abs_Mb);
        fprintf(fp, "  layer_i: n=%d floater=%d intraCC=%d in_maxCC=%d\n", c->ni,
                c->floater_i, c->cc_i, c->in_maxcc_i);
        fprintf(fp, "  layer_j: n=%d floater=%d intraCC=%d in_maxCC=%d\n", c->nj,
                c->floater_j, c->cc_j, c->in_maxcc_j);
        fprintf(fp, "  ROOT_CAUSE_CLASS=%s\n", cause);
        fprintf(fp, "  classes: NO_CROSS_BOND | BOND_BUT_NO_FORCE | "
                    "BOND_FORCE_CANCEL_OR_LOCAL | PF_FF_CHANNEL | "
                    "FLOATER_OR_SMALL_CC | MIXED_OR_DEEPER | NO_CLEAR_DROP\n");
    }
    fprintf(fp, "\nEND layerchain\n");
    fclose(fp);
    if (fc) fclose(fc);

    printf("[BPM_LC] CUT_LOC=%d cause=%s Rz=%.3e\n", cut_loc, cause, Rz);
    printf("[BPM_LC] wrote %s/report/stageC_layerchain.txt\n", OUT_DIR);

    candidate_list_free(&all_cands);
    free(cuts); free(n_layer); free(floater); free(in_maxcc); free(cc_intra);
    prototype_finalize();
    free_all();
    return 0;
}
