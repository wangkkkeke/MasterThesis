/*
 * BPM_PACKED Stage C — tip↔next-layer CONTACT/bond census.
 * Diagnose free-end last shell vs second shell: candidates, bonds, soft
 * near-miss gaps, per-load-tip cross-layer neighbors, cross-layer Fz.
 * No scale / Bond Law / packing change. Short probe only (no long QS).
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
/* soft near-miss relative to sumR=Ri+Rj (packing may leave tiny gaps) */
#define SOFT_GAP_REL_01  0.01
#define SOFT_GAP_REL_02  0.02
#define SOFT_GAP_REL_05  0.05

static double *g_x0, *g_y0, *g_z0;
static double *g_kn0, *g_ks0;
static int *g_is_fixed, *g_is_tip, *g_is_next;
static int g_fixed_n, g_tip_n, g_next_n;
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
    free(g_is_fixed); free(g_is_tip); free(g_is_next);
    g_x0 = g_y0 = g_z0 = g_kn0 = g_ks0 = 0;
    g_is_fixed = g_is_tip = g_is_next = 0;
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
    g_fixed_n = g_tip_n = g_next_n = 0;
    g_xmin = g_x0[0];
    g_xmax = g_x0[0];
    for (i = 1; i < sphere_num; ++i) {
        if (g_x0[i] < g_xmin) g_xmin = g_x0[i];
        if (g_x0[i] > g_xmax) g_xmax = g_x0[i];
    }
    for (i = 0; i < sphere_num; ++i) {
        double dx_tip = g_xmax - g_x0[i];
        g_is_fixed[i] = g_is_tip[i] = g_is_next[i] = 0;
        if (g_x0[i] - g_xmin <= band) {
            g_is_fixed[i] = 1;
            sphere_motion_mode[i] = MOTION_UNSET;
            g_fixed_n++;
        } else if (dx_tip <= band) {
            g_is_tip[i] = 1;
            sphere_motion_mode[i] = MOTION_FREE;
            g_tip_n++;
        } else if (dx_tip <= 2.0 * band) {
            g_is_next[i] = 1;
            sphere_motion_mode[i] = MOTION_FREE;
            g_next_n++;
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

#ifndef NAN
#define NAN (0.0 / 0.0)
#endif

/* Force on sphere A from bond (stored us/thb; no re-accumulate). */
static void bond_force_on_A(int b, double *fx, double *fy, double *fz)
{
    int a, c;
    double dx, dy, dz, L, nx, ny, nz, un, Fn;
    double Fs_x, Fs_y, Fs_z;
    double A, Isec, Jsec, pb_kn, pb_ks, eps = 1e-30;

    *fx = *fy = *fz = 0.0;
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
    Jsec = bond_J[b];
    pb_kn = bond_pb_kn[b];
    pb_ks = bond_pb_ks[b];
    un = L - bond_L0[b];
    Fn = proto_pb_enable_fn ? (pb_kn * A * un) : 0.0;
    Fs_x = proto_pb_enable_fs ? (-pb_ks * A * bond_usx[b]) : 0.0;
    Fs_y = proto_pb_enable_fs ? (-pb_ks * A * bond_usy[b]) : 0.0;
    Fs_z = proto_pb_enable_fs ? (-pb_ks * A * bond_usz[b]) : 0.0;
    *fx = -Fn * nx + Fs_x;
    *fy = -Fn * ny + Fs_y;
    *fz = -Fn * nz + Fs_z;
    (void)Isec;
    (void)Jsec;
}

static int bond_class_pf_ff(int a, int c)
{
    int tip_end = g_is_tip[a] || g_is_tip[c];
    int both_free = !g_is_tip[a] && !g_is_fixed[a] && !g_is_tip[c] &&
                    !g_is_fixed[c];
    int free_end = (!g_is_tip[a] && !g_is_fixed[a]) ||
                   (!g_is_tip[c] && !g_is_fixed[c]);
    if (tip_end && free_end && !(g_is_tip[a] && g_is_tip[c])) return 1; /* PF */
    if (both_free) return 2; /* FF */
    return 0;
}

static const char *cls_name(int cls)
{
    if (cls == 1) return "PF";
    if (cls == 2) return "FF";
    return "OT";
}

static int is_tip_next_pair(int a, int c)
{
    return (g_is_tip[a] && g_is_next[c]) || (g_is_tip[c] && g_is_next[a]);
}

/* Force on tip endpoint from tip↔next bond (signed +z on tip). */
static double bond_Fz_on_tip(int b)
{
    int a, c;
    double fx, fy, fz;
    bond_force_on_A(b, &fx, &fy, &fz);
    a = bond_sphereA[b];
    c = bond_sphereB[b];
    if (g_is_tip[a]) return fz;
    if (g_is_tip[c]) return -fz;
    return 0.0;
}

static int setup_material(CandidateList *cands_keep)
{
    BoxDensePackConfig cfg;
    BoxDensePackReport prep;
    CandidateList cands;
    int need_s, need_b, i, b, k;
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
    g_is_next = (int *)calloc((size_t)sphere_num, sizeof(int));
    if (!g_is_fixed || !g_is_tip || !g_is_next) return -4;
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
    /* Keep tip↔next CONTACT candidates for census. */
    if (candidate_list_init(cands_keep, cands.n + 8) != 0) {
        candidate_list_free(&cands);
        return -5;
    }
    for (k = 0; k < cands.n; ++k) {
        int a = cands.pairs[k].id_a;
        int c = cands.pairs[k].id_b;
        if (!is_tip_next_pair(a, c)) continue;
        if (candidate_list_push(cands_keep, a, c, cands.pairs[k].dist,
                                cands.pairs[k].gap,
                                cands.pairs[k].flags) != 0) {
            candidate_list_free(&cands);
            candidate_list_free(cands_keep);
            return -5;
        }
    }
    if (interaction_build_bonds_from_candidates(
            &cands, BUILD_POLICY_LEGACY_BOND_1TO1) != 0) {
        candidate_list_free(&cands);
        candidate_list_free(cands_keep);
        return -7;
    }
    candidate_list_free(&cands);
    if (bond_create() != 0) {
        candidate_list_free(cands_keep);
        return -8;
    }
    if (bond_pb_calibrate_all(E_MAT, NU_MAT) != 0) {
        candidate_list_free(cands_keep);
        return -9;
    }
    if (capture_base_stiff() != 0) {
        candidate_list_free(cands_keep);
        return -10;
    }
    apply_b1_once();
    for (b = 0; b < bond_num; ++b) {
        bond_sig_c[b] = 0.0;
        bond_tau_c[b] = 0.0;
    }
    printf("[BPM_TC] N=%d n_bond=%d tip=%d next=%d fixed=%d tip_next_cand=%d\n",
           sphere_num, bond_num, g_tip_n, g_next_n, g_fixed_n, cands_keep->n);
    return 0;
}

int main(void)
{
    CandidateList tip_next_cands;
    FILE *fp, *fc;
    char path[512];
    int rc, i, j, b, step;
    int n_bond_tn = 0, n_pf = 0, n_ff = 0, n_ot = 0;
    int n_tip_tip = 0, n_tip_deep = 0;
    int soft01 = 0, soft02 = 0, soft05 = 0, soft_rcut = 0;
    int soft_no_cand = 0, soft_no_bond = 0;
    int tip_with_cross_bond = 0, tip_with_soft_nb = 0, tip_iso = 0;
    int tip_soft_nobond = 0;
    int n_cand_tn = 0;
    double sumR, gap01, gap02, gap05, rcut;
    double sum_Fz_cross = 0.0, sum_abs_Fz = 0.0;
    double min_gap_soft = 1e300, max_gap_bond = -1e300;
    double dt, Rz;
    int *tip_ids, n_tip_list = 0;
    int *bn_a = 0, *bn_b = 0, n_bn = 0;

    memset(&tip_next_cands, 0, sizeof(tip_next_cands));
    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    printf("[BPM_TC] tip↔next CONTACT/bond census (no long QS)\n");

    rc = setup_material(&tip_next_cands);
    if (rc != 0) {
        printf("[BPM_TC] setup fail rc=%d\n", rc);
        prototype_finalize();
        free_all();
        return 2;
    }

    sumR = 2.0 * g_R;
    gap01 = SOFT_GAP_REL_01 * sumR;
    gap02 = SOFT_GAP_REL_02 * sumR;
    gap05 = SOFT_GAP_REL_05 * sumR;
    rcut = RCUT_FAC * g_R;

    tip_ids = (int *)malloc(sizeof(int) * (size_t)(g_tip_n + 1));
    for (i = 0; i < sphere_num; ++i)
        if (g_is_tip[i]) tip_ids[n_tip_list++] = i;
    n_cand_tn = tip_next_cands.n;

    /* Index tip↔next bonds for O(1)-ish pair checks */
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (is_tip_next_pair(a, c)) n_bn++;
    }
    bn_a = (int *)malloc(sizeof(int) * (size_t)(n_bn + 1));
    bn_b = (int *)malloc(sizeof(int) * (size_t)(n_bn + 1));
    n_bn = 0;
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (!is_tip_next_pair(a, c)) continue;
        bn_a[n_bn] = a;
        bn_b[n_bn] = c;
        n_bn++;
    }

    snprintf(path, sizeof(path), "%s/report/stageC_tipcensus.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (!fp) {
        candidate_list_free(&tip_next_cands);
        free(tip_ids);
        free(bn_a);
        free(bn_b);
        prototype_finalize();
        free_all();
        return 4;
    }
    snprintf(path, sizeof(path), "%s/curve/stageC_tipcensus_pairs.csv", OUT_DIR);
    fc = fopen(path, "w");
    if (fc)
        fprintf(fc,
                "kind,id_tip,id_next,dist,gap,L0,nx,ny,nz,cls,bond_id,"
                "in_cand,Fz_on_tip\n");

    fprintf(fp, "BPM_PACKED Stage C — tip↔next CONTACT/bond census\n");
    fprintf(fp, "Frozen packing/CONTACT/PARALLEL_MIN + B.1; short probe only\n");
    fprintf(fp, "CONTACT: surface_gap=dist-(Ri+Rj) <= gap_tol=%.3e\n", GAP_TOL);
    fprintf(fp, "packing sep_eps=0; rcut_search=%.3e (=%.2f R)\n\n", rcut,
            RCUT_FAC);

    fprintf(fp, "=== 1. Layer definition ===\n");
    fprintf(fp, "  face_band=%.6e (=%.2f*2R)  R=%.6e\n", face_band(),
            FACE_TOL_FAC, g_R);
    fprintf(fp, "  tip  : xmax-x <= 1*band   n=%d\n", g_tip_n);
    fprintf(fp, "  next : band < xmax-x <= 2*band   n=%d\n", g_next_n);
    fprintf(fp, "  fixed: xmin side band   n=%d\n", g_fixed_n);
    fprintf(fp, "  xmax=%.6e xmin=%.6e\n\n", g_xmax, g_xmin);

    /* Count tip-tip / tip-deep bonds */
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (g_is_tip[a] && g_is_tip[c]) n_tip_tip++;
        else if (is_tip_next_pair(a, c)) {
            n_bond_tn++;
            {
                int cls = bond_class_pf_ff(a, c);
                if (cls == 1) n_pf++;
                else if (cls == 2) n_ff++;
                else n_ot++;
            }
        } else if ((g_is_tip[a] || g_is_tip[c]) &&
                   !(g_is_tip[a] && g_is_tip[c]))
            n_tip_deep++;
    }

    fprintf(fp, "=== 2. CONTACT candidates tip↔next ===\n");
    fprintf(fp, "  n_cand_tip_next=%d\n", tip_next_cands.n);
    fprintf(fp, "  id_a id_b dist gap (all tip↔next CONTACT cands)\n");
    for (i = 0; i < tip_next_cands.n; ++i) {
        CandidatePair *p = &tip_next_cands.pairs[i];
        fprintf(fp, "  %d %d %.6e %.6e\n", p->id_a, p->id_b, p->dist, p->gap);
    }
    fprintf(fp, "\n");

    fprintf(fp, "=== 3. Bonds tip↔next ===\n");
    fprintf(fp, "  n_bond_tip_next=%d  PF=%d FF=%d OT=%d\n", n_bond_tn, n_pf,
            n_ff, n_ot);
    fprintf(fp, "  tip-tip bonds=%d  tip↔deeper(non-next)=%d\n", n_tip_tip,
            n_tip_deep);
    fprintf(fp, "  (Fz filled after short probe)\n");
    fprintf(fp,
            "  bond id_tip id_next L0 gap0 nx ny nz cls\n");
    for (b = 0; b < bond_num; ++b) {
        int a, c, it, in, cls;
        double dx, dy, dz, L, nx, ny, nz, gap0;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (!is_tip_next_pair(a, c)) continue;
        it = g_is_tip[a] ? a : c;
        in = g_is_tip[a] ? c : a;
        dx = g_x0[a] - g_x0[c];
        dy = g_y0[a] - g_y0[c];
        dz = g_z0[a] - g_z0[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        nx = (L > 1e-30) ? dx / L : 0.0;
        ny = (L > 1e-30) ? dy / L : 0.0;
        nz = (L > 1e-30) ? dz / L : 0.0;
        gap0 = L - (sphere_radius[a] + sphere_radius[c]);
        cls = bond_class_pf_ff(a, c);
        if (gap0 > max_gap_bond) max_gap_bond = gap0;
        fprintf(fp, "  %d %d %d %.6e %.6e %.4f %.4f %.4f %s\n", b, it, in,
                bond_L0[b], gap0, nx, ny, nz, cls_name(cls));
        if (fc)
            fprintf(fc,
                    "bond,%d,%d,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%s,%d,1,"
                    "nan\n",
                    it, in, L, gap0, bond_L0[b], nx, ny, nz, cls_name(cls), b);
    }
    fprintf(fp, "\n");

    /* Soft spatial tip↔next scan (undeformed x0) */
    fprintf(fp, "=== 4. Soft spatial tip↔next (packing near-miss) ===\n");
    fprintf(fp, "  thresholds on gap=dist-(Ri+Rj):\n");
    fprintf(fp, "    CONTACT gap_tol=%.3e\n", GAP_TOL);
    fprintf(fp, "    soft 1%% sumR=%.6e  2%%=%.6e  5%%=%.6e\n", gap01, gap02,
            gap05);
    fprintf(fp, "    rcut center dist<=%.6e (gap<=%.6e)\n", rcut, rcut - sumR);
    fprintf(fp, "  pairs within soft5%% without CONTACT cand = near-miss\n");
    for (i = 0; i < sphere_num; ++i) {
        if (!g_is_tip[i]) continue;
        for (j = 0; j < sphere_num; ++j) {
            double dx, dy, dz, dist, gap;
            int in_cand = 0, has_bond, k;
            if (!g_is_next[j]) continue;
            dx = g_x0[i] - g_x0[j];
            dy = g_y0[i] - g_y0[j];
            dz = g_z0[i] - g_z0[j];
            dist = sqrt(dx * dx + dy * dy + dz * dz);
            if (dist > rcut) continue;
            gap = dist - sumR;
            soft_rcut++;
            if (gap <= gap01) soft01++;
            if (gap <= gap02) soft02++;
            if (gap <= gap05) soft05++;
            if (gap < min_gap_soft) min_gap_soft = gap;
            for (k = 0; k < tip_next_cands.n; ++k) {
                CandidatePair *p = &tip_next_cands.pairs[k];
                if ((p->id_a == i && p->id_b == j) ||
                    (p->id_a == j && p->id_b == i)) {
                    in_cand = 1;
                    break;
                }
            }
            has_bond = 0;
            for (k = 0; k < n_bn; ++k) {
                if ((bn_a[k] == i && bn_b[k] == j) ||
                    (bn_a[k] == j && bn_b[k] == i)) {
                    has_bond = 1;
                    break;
                }
            }
            if (gap <= gap05 && !in_cand) {
                soft_no_cand++;
                if (fc)
                    fprintf(fc,
                            "near_miss_no_cand,%d,%d,%.16e,%.16e,nan,nan,nan,"
                            "nan,NA,-1,0,nan\n",
                            i, j, dist, gap);
            }
            if (gap <= gap05 && !has_bond) soft_no_bond++;
            if (gap <= gap05 && !in_cand && !has_bond) {
                /* already counted */
            }
        }
    }
    fprintf(fp, "  n_pairs dist<=rcut: %d\n", soft_rcut);
    fprintf(fp, "  n_pairs gap<=1%%sumR: %d\n", soft01);
    fprintf(fp, "  n_pairs gap<=2%%sumR: %d\n", soft02);
    fprintf(fp, "  n_pairs gap<=5%%sumR: %d\n", soft05);
    fprintf(fp, "  soft5%% & NOT CONTACT cand: %d  (spatially near, no cand)\n",
            soft_no_cand);
    fprintf(fp, "  soft5%% & NOT bonded: %d\n", soft_no_bond);
    fprintf(fp, "  min_gap among tip↔next with dist<=rcut: %.6e\n",
            (soft_rcut > 0) ? min_gap_soft : NAN);
    fprintf(fp, "  max gap0 among tip↔next bonds: %.6e\n\n",
            (n_bond_tn > 0) ? max_gap_bond : NAN);

    /* Per tip-load ball */
    fprintf(fp, "=== 5. Per tip-load ball: cross-layer neighbor? ===\n");
    fprintf(fp,
            "  id deg_all n_bond_tip_tip n_bond_tip_next n_soft5_next "
            "min_gap_next reason\n");
    for (i = 0; i < n_tip_list; ++i) {
        int id = tip_ids[i];
        int deg = 0, n_tt = 0, n_tn = 0, n_soft = 0;
        double min_gap = 1e300;
        const char *reason;
        for (b = 0; b < bond_num; ++b) {
            int a, c, other;
            if (bond_active[b] != BOND_ACTIVE) continue;
            a = bond_sphereA[b];
            c = bond_sphereB[b];
            if (a != id && c != id) continue;
            deg++;
            other = (a == id) ? c : a;
            if (g_is_tip[other]) n_tt++;
            if (g_is_next[other]) n_tn++;
        }
        for (j = 0; j < sphere_num; ++j) {
            double dx, dy, dz, dist, gap;
            if (!g_is_next[j]) continue;
            dx = g_x0[id] - g_x0[j];
            dy = g_y0[id] - g_y0[j];
            dz = g_z0[id] - g_z0[j];
            dist = sqrt(dx * dx + dy * dy + dz * dz);
            gap = dist - sumR;
            if (gap < min_gap) min_gap = gap;
            if (gap <= gap05) n_soft++;
        }
        if (n_tn > 0) tip_with_cross_bond++;
        if (n_soft > 0) tip_with_soft_nb++;
        if (deg == 0) tip_iso++;
        if (n_soft > 0 && n_tn == 0) tip_soft_nobond++;

        if (deg == 0 && n_soft == 0)
            reason = "isolated_no_soft_next";
        else if (deg == 0 && n_soft > 0)
            reason = "isolated_but_soft_next_NO_BOND";
        else if (n_tn == 0 && n_soft > 0)
            reason = "has_soft_next_but_NO_cross_bond";
        else if (n_tn == 0 && n_tt > 0)
            reason = "only_tip_tip_bonds";
        else if (n_tn > 0)
            reason = "HAS_cross_bond_check_Fz";
        else
            reason = "no_cross_no_soft";

        fprintf(fp, "  %d %d %d %d %d %.6e %s\n", id, deg, n_tt, n_tn, n_soft,
                (min_gap < 1e299) ? min_gap : NAN, reason);
    }
    fprintf(fp, "  summary tip_n=%d iso=%d with_cross_bond=%d "
                "with_soft5_next=%d soft_but_no_bond=%d\n\n",
            g_tip_n, tip_iso, tip_with_cross_bond, tip_with_soft_nb,
            tip_soft_nobond);

    /* Short probe for Fz */
    dt = compute_dt();
    proto_dt = dt;
    reset_state();
    printf("[BPM_TC] short probe steps=%d dt=%.3e\n", SHORT_STEPS, dt);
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

    fprintf(fp, "=== 6. Cross-layer Fz after short probe (steps=%d) ===\n",
            SHORT_STEPS);
    fprintf(fp, "  Rz(fixed)=%.6e  (expect ~+1 if path reaches root)\n", Rz);
    fprintf(fp, "  bond id_tip id_next L0 nx ny nz cls Fz_on_tip |Fn_est|\n");
    sum_Fz_cross = 0.0;
    sum_abs_Fz = 0.0;
    for (b = 0; b < bond_num; ++b) {
        int a, c, it, in, cls;
        double dx, dy, dz, L, nx, ny, nz, Fz_t, fx, fy, fz, Fn_est;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (!is_tip_next_pair(a, c)) continue;
        it = g_is_tip[a] ? a : c;
        in = g_is_tip[a] ? c : a;
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        nx = (L > 1e-30) ? dx / L : 0.0;
        ny = (L > 1e-30) ? dy / L : 0.0;
        nz = (L > 1e-30) ? dz / L : 0.0;
        cls = bond_class_pf_ff(a, c);
        Fz_t = bond_Fz_on_tip(b);
        bond_force_on_A(b, &fx, &fy, &fz);
        Fn_est = -(fx * nx + fy * ny + fz * nz); /* approx |projection| */
        sum_Fz_cross += Fz_t;
        sum_abs_Fz += fabs(Fz_t);
        fprintf(fp, "  %d %d %d %.6e %.4f %.4f %.4f %s %.6e %.6e\n", b, it, in,
                bond_L0[b], nx, ny, nz, cls_name(cls), Fz_t, fabs(Fn_est));
        if (fc)
            fprintf(fc,
                    "bond_Fz,%d,%d,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%s,%d,1,"
                    "%.16e\n",
                    it, in, L, L - sumR, bond_L0[b], nx, ny, nz, cls_name(cls),
                    b, Fz_t);
    }
    fprintf(fp, "  SUM Fz_on_tip (tip↔next bonds)=%.6e  SUM|Fz|=%.6e\n",
            sum_Fz_cross, sum_abs_Fz);
    fprintf(fp, "  n_bond_tip_next=%d\n\n", n_bond_tn);

    fprintf(fp, "=== 7. Why cross-layer Fz ~ 0? ===\n");
    if (n_bond_tn == 0) {
        fprintf(fp, "  ROOT: zero tip↔next bonds. Load cannot leave tip shell "
                    "via CONTACT network.\n");
        if (soft_no_cand > 0)
            fprintf(fp,
                    "  CONTACT gap_tol=%.3e too tight vs packing: %d tip↔next "
                    "pairs within soft5%%sumR but gap>tol => not candidate.\n",
                    GAP_TOL, soft_no_cand);
        else if (soft05 == 0)
            fprintf(fp, "  Even soft5%% finds no tip↔next near pairs "
                        "(geometry/layer gap).\n");
        else
            fprintf(fp, "  Soft neighbors exist but none passed CONTACT; "
                        "check gap distribution.\n");
    } else if (sum_abs_Fz < 1e-12) {
        fprintf(fp, "  Bonds exist but |Fz|~0 after short probe: undeformed "
                    "shear not yet transmitted, or tip-side force loops.\n");
        fprintf(fp, "  Tip-tip bonds=%d may close load inside tip shell.\n",
                n_tip_tip);
    } else {
        fprintf(fp, "  Nonzero local Fz on tip↔next, but check if net cancels "
                    "and/or Rz still ~0 (path deeper).\n");
        fprintf(fp, "  tip-tip bonds=%d may still dominate tip-layer closure.\n",
                n_tip_tip);
    }
    fprintf(fp, "  tip_with_cross_bond=%d / tip_n=%d\n", tip_with_cross_bond,
            g_tip_n);
    fprintf(fp, "  tip_soft_but_no_cross_bond=%d\n", tip_soft_nobond);
    fprintf(fp, "\nEND tipcensus\n");

    fclose(fp);
    if (fc) fclose(fc);
    printf("[BPM_TC] wrote %s/report/stageC_tipcensus.txt\n", OUT_DIR);
    printf("[BPM_TC] tip_next_cand=%d bond_tn=%d soft5_no_cand=%d "
           "sumFz_cross=%.3e Rz=%.3e\n",
           n_cand_tn, n_bond_tn, soft_no_cand, sum_Fz_cross, Rz);

    candidate_list_free(&tip_next_cands);
    free(tip_ids);
    free(bn_a);
    free(bn_b);
    prototype_finalize();
    free_all();
    return 0;
}
