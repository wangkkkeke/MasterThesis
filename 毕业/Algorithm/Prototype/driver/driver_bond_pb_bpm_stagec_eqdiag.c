/*
 * BPM_PACKED Stage C — static equilibrium diagnosis at short-probe state.
 * Same packing+CONTACT+PARALLEL_MIN+B.1. No long QS.
 * Cut force = sum of bond forces on ALL nodes of tip-side free body.
 * Check F_cut + F_ext_left ≈ 0; classify NOT_QS vs QS_BUT_LOCALIZED.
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
#define MAX_LAYERS   512
#define BAL_TOL      0.05    /* |F_cut+F_ext|/|F| */
#define KE_SE_TOL    1.0e-2
#define RES_TOL      0.05    /* max |F|/|Fext| on free non-tip */
#define FCUT_FLAT    0.70    /* |F_cut_z| stay above this if QS+transmit */

static double *g_x0, *g_y0, *g_z0;
static double *g_kn0, *g_ks0;
static int *g_is_fixed, *g_is_tip, *g_layer;
static int g_fixed_n, g_tip_n, g_nlayer;
static double g_R, g_xmin, g_xmax;

static double *g_fbx, *g_fby, *g_fbz; /* bond-only */
static double *g_fex, *g_fey, *g_fez; /* external */
static double *g_ftx, *g_fty, *g_ftz; /* total = bond+ext (+other in pp) */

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
    free(g_is_fixed); free(g_is_tip); free(g_layer);
    free(g_fbx); free(g_fby); free(g_fbz);
    free(g_fex); free(g_fey); free(g_fez);
    free(g_ftx); free(g_fty); free(g_ftz);
    g_x0 = g_y0 = g_z0 = g_kn0 = g_ks0 = 0;
    g_is_fixed = g_is_tip = g_layer = 0;
    g_fbx = g_fby = g_fbz = g_fex = g_fey = g_fez = 0;
    g_ftx = g_fty = g_ftz = 0;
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

static int alloc_fbuf(void)
{
    size_t n = (size_t)sphere_num;
    g_fbx = (double *)calloc(n, sizeof(double));
    g_fby = (double *)calloc(n, sizeof(double));
    g_fbz = (double *)calloc(n, sizeof(double));
    g_fex = (double *)calloc(n, sizeof(double));
    g_fey = (double *)calloc(n, sizeof(double));
    g_fez = (double *)calloc(n, sizeof(double));
    g_ftx = (double *)calloc(n, sizeof(double));
    g_fty = (double *)calloc(n, sizeof(double));
    g_ftz = (double *)calloc(n, sizeof(double));
    return (g_fbx && g_fby && g_fbz && g_fex && g_fey && g_fez && g_ftx &&
            g_fty && g_ftz)
               ? 0
               : -1;
}

/* Snapshot forces at current geometry/state (no time step). */
static void snapshot_forces(void)
{
    int i;
    sphere_clear_force();
    pp_apply_interaction_law();
    for (i = 0; i < sphere_num; ++i) {
        g_fbx[i] = sphere_fx[i];
        g_fby[i] = sphere_fy[i];
        g_fbz[i] = sphere_fz[i];
    }
    apply_tip_load(FZ);
    for (i = 0; i < sphere_num; ++i) {
        g_ftx[i] = sphere_fx[i];
        g_fty[i] = sphere_fy[i];
        g_ftz[i] = sphere_fz[i];
        g_fex[i] = g_ftx[i] - g_fbx[i];
        g_fey[i] = g_fty[i] - g_fby[i];
        g_fez[i] = g_ftz[i] - g_fbz[i];
    }
}

static double particle_ke(int i)
{
    double ke, m, I;
    if (sphere_motion_mode[i] != MOTION_FREE) return 0.0;
    m = sphere_mass[i];
    ke = 0.5 * m * (sphere_vx[i] * sphere_vx[i] + sphere_vy[i] * sphere_vy[i] +
                    sphere_vz[i] * sphere_vz[i]);
    if (sphere_inertia && sphere_wx) {
        I = sphere_inertia[i];
        if (I > 0.0)
            ke += 0.5 * I *
                  (sphere_wx[i] * sphere_wx[i] + sphere_wy[i] * sphere_wy[i] +
                   sphere_wz[i] * sphere_wz[i]);
    }
    return ke;
}

static double bond_pe_one(int b)
{
    int a, c;
    double dx, dy, dz, L, un, us2, thb2, pe;
    if (bond_active[b] != BOND_ACTIVE) return 0.0;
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
    pe = 0.5 * bond_pb_kn[b] * bond_A[b] * un * un;
    pe += 0.5 * bond_pb_ks[b] * bond_A[b] * us2;
    pe += 0.5 * proto_pb_bending_scale * bond_pb_kn[b] * bond_I[b] * thb2;
    pe += 0.5 * bond_pb_ks[b] * bond_J[b] * bond_tht[b] * bond_tht[b];
    return pe;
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
    if (alloc_fbuf() != 0) return -11;
    printf("[BPM_EQ] N=%d n_bond=%d tip=%d fixed=%d nlayer=%d\n", sphere_num,
           bond_num, g_tip_n, g_fixed_n, g_nlayer);
    return 0;
}

int main(void)
{
    FILE *fp, *fc, *fl;
    char path[512];
    int rc, i, b, step, ncut, n_bal_ok = 0, n_bal_fail = 0;
    int *n_layer;
    double *ke_L, *se_L, *sumR_L, *maxR_L, *meanA_L, *maxA_L;
    double *Fcut_x, *Fcut_y, *Fcut_z, *Fext_x, *Fext_y, *Fext_z;
    double *imb_x, *imb_y, *imb_z, *sma_x, *sma_y, *sma_z;
    double dt, KE, SE, kese, Rz, Fext_tot_z;
    double max_res_free = 0.0, max_res_tip = 0.0, max_a = 0.0;
    double min_abs_imb = 1e300, max_abs_imb = 0.0;
    double Fcut_tip, Fcut_mid, Fcut_root;
    int mid_cut, root_cut;
    const char *verdict;
    double fref = fabs(FZ) + 1e-30;

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    printf("[BPM_EQ] static equilibrium diagnosis (no long QS)\n");

    rc = setup_material();
    if (rc != 0) {
        printf("[BPM_EQ] setup fail rc=%d\n", rc);
        prototype_finalize();
        free_all();
        return 2;
    }

    /* tip-side = layers 0..k; leave ≥1 root-side layer (fixed end). */
    ncut = g_nlayer - 1;
    if (ncut < 1) ncut = 1;
    n_layer = (int *)calloc((size_t)g_nlayer, sizeof(int));
    ke_L = (double *)calloc((size_t)g_nlayer, sizeof(double));
    se_L = (double *)calloc((size_t)g_nlayer, sizeof(double));
    sumR_L = (double *)calloc((size_t)g_nlayer, sizeof(double));
    maxR_L = (double *)calloc((size_t)g_nlayer, sizeof(double));
    meanA_L = (double *)calloc((size_t)g_nlayer, sizeof(double));
    maxA_L = (double *)calloc((size_t)g_nlayer, sizeof(double));
    Fcut_x = (double *)calloc((size_t)ncut, sizeof(double));
    Fcut_y = (double *)calloc((size_t)ncut, sizeof(double));
    Fcut_z = (double *)calloc((size_t)ncut, sizeof(double));
    Fext_x = (double *)calloc((size_t)ncut, sizeof(double));
    Fext_y = (double *)calloc((size_t)ncut, sizeof(double));
    Fext_z = (double *)calloc((size_t)ncut, sizeof(double));
    imb_x = (double *)calloc((size_t)ncut, sizeof(double));
    imb_y = (double *)calloc((size_t)ncut, sizeof(double));
    imb_z = (double *)calloc((size_t)ncut, sizeof(double));
    sma_x = (double *)calloc((size_t)ncut, sizeof(double));
    sma_y = (double *)calloc((size_t)ncut, sizeof(double));
    sma_z = (double *)calloc((size_t)ncut, sizeof(double));
    if (!n_layer || !ke_L || !se_L || !sumR_L || !maxR_L || !meanA_L ||
        !maxA_L || !Fcut_x || !Fcut_z || !imb_z || !sma_z) {
        printf("[BPM_EQ] alloc fail\n");
        prototype_finalize();
        free_all();
        return 3;
    }

    dt = compute_dt();
    proto_dt = dt;
    reset_state();
    printf("[BPM_EQ] short probe steps=%d dt=%.3e\n", SHORT_STEPS, dt);
    for (step = 0; step < SHORT_STEPS; ++step) {
        sphere_clear_force();
        pp_apply_interaction_law();
        apply_tip_load(FZ);
        dem_step();
        pin_fixed();
        dem_damp();
    }
    /* Freeze: recompute forces at current positions/velocities (no extra step). */
    snapshot_forces();

    KE = SE = 0.0;
    Fext_tot_z = 0.0;
    Rz = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        int L = g_layer[i];
        double res, ax, ay, az, amag, m;
        n_layer[L]++;
        ke_L[L] += particle_ke(i);
        KE += particle_ke(i);
        Fext_tot_z += g_fez[i];
        if (g_is_fixed[i]) Rz += g_ftz[i];

        res = sqrt(g_ftx[i] * g_ftx[i] + g_fty[i] * g_fty[i] +
                   g_ftz[i] * g_ftz[i]);
        m = sphere_mass[i] + 1e-30;
        ax = g_ftx[i] / m;
        ay = g_fty[i] / m;
        az = g_ftz[i] / m;
        amag = sqrt(ax * ax + ay * ay + az * az);
        sumR_L[L] += res;
        if (res > maxR_L[L]) maxR_L[L] = res;
        meanA_L[L] += amag;
        if (amag > maxA_L[L]) maxA_L[L] = amag;
        if (amag > max_a) max_a = amag;

        if (sphere_motion_mode[i] == MOTION_FREE) {
            if (g_is_tip[i]) {
                if (res > max_res_tip) max_res_tip = res;
            } else {
                if (res > max_res_free) max_res_free = res;
            }
        }
    }
    for (i = 0; i < g_nlayer; ++i)
        if (n_layer[i] > 0) meanA_L[i] /= (double)n_layer[i];

    for (b = 0; b < bond_num; ++b) {
        int a, c, La, Lc, Lmin;
        double pe;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        pe = bond_pe_one(b);
        SE += pe;
        La = g_layer[a];
        Lc = g_layer[c];
        Lmin = (La < Lc) ? La : Lc;
        se_L[Lmin] += pe; /* assign to tip-ward layer of the bond */
    }
    kese = KE / (SE + 1e-30);

    /* Tip-side free body after layer k: all particles with layer <= k */
    for (i = 0; i < sphere_num; ++i) {
        int L = g_layer[i], k;
        for (k = L; k < ncut; ++k) {
            /* particle i is on tip-side of cut k (left includes layers 0..k) */
            Fcut_x[k] += g_fbx[i];
            Fcut_y[k] += g_fby[i];
            Fcut_z[k] += g_fbz[i];
            Fext_x[k] += g_fex[i];
            Fext_y[k] += g_fey[i];
            Fext_z[k] += g_fez[i];
            /* a = Ftot/m ⇒ m a = Ftot */
            sma_x[k] += g_ftx[i];
            sma_y[k] += g_fty[i];
            sma_z[k] += g_ftz[i];
        }
    }
    for (i = 0; i < ncut; ++i) {
        double az;
        imb_x[i] = Fcut_x[i] + Fext_x[i];
        imb_y[i] = Fcut_y[i] + Fext_y[i];
        imb_z[i] = Fcut_z[i] + Fext_z[i];
        az = fabs(imb_z[i]);
        if (az < min_abs_imb) min_abs_imb = az;
        if (az > max_abs_imb) max_abs_imb = az;
        if (az / fref <= BAL_TOL) n_bal_ok++;
        else n_bal_fail++;
    }

    mid_cut = ncut / 2;
    root_cut = ncut - 1;
    Fcut_tip = Fcut_z[0];
    Fcut_mid = Fcut_z[mid_cut];
    Fcut_root = Fcut_z[root_cut];

    /* Verdict */
    {
        int qs_energy = (kese < KE_SE_TOL);
        int qs_resid = (max_res_free / fref < RES_TOL);
        int qs_bal = (n_bal_fail == 0) ||
                     (max_abs_imb / fref < BAL_TOL && n_bal_ok > n_bal_fail);
        int transmit =
            (fabs(Fcut_tip) >= FCUT_FLAT && fabs(Fcut_mid) >= FCUT_FLAT * 0.5 &&
             fabs(Fcut_root) >= FCUT_FLAT * 0.5);
        int localized =
            (fabs(Fcut_tip) >= 0.2 && fabs(Fcut_mid) < 0.1 &&
             fabs(Fcut_root) < 0.1);

        if (!qs_bal || !qs_resid || !qs_energy) {
            if (localized)
                verdict = "NOT_QS_AND_FORCE_DECAYS";
            else
                verdict = "NOT_QS";
        } else if (qs_bal && qs_resid && localized) {
            verdict = "QS_BUT_LOCALIZED";
        } else if (qs_bal && qs_resid && transmit) {
            verdict = "QS_AND_TRANSMITTING";
        } else {
            verdict = "QS_MARGINAL_OR_MIXED";
        }
    }

    snprintf(path, sizeof(path), "%s/report/stageC_eqdiag.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (!fp) {
        prototype_finalize();
        free_all();
        return 4;
    }
    snprintf(path, sizeof(path), "%s/curve/stageC_eqdiag_cuts.csv", OUT_DIR);
    fc = fopen(path, "w");
    snprintf(path, sizeof(path), "%s/curve/stageC_eqdiag_layers.csv", OUT_DIR);
    fl = fopen(path, "w");
    if (fc)
        fprintf(fc,
                "cut,x_cut,Fcut_x,Fcut_y,Fcut_z,Fext_x,Fext_y,Fext_z,"
                "imb_x,imb_y,imb_z,sma_x,sma_y,sma_z,bal_ok\n");
    if (fl)
        fprintf(fl,
                "layer,n,sum_res,max_res,KE,SE,mean_a,max_a,KE_SE\n");

    fprintf(fp, "BPM_PACKED Stage C — static equilibrium diagnosis\n");
    fprintf(fp, "Frozen packing/CONTACT/PARALLEL_MIN+B.1; SHORT_STEPS=%d\n",
            SHORT_STEPS);
    fprintf(fp, "Cut def: F_cut = sum of bond forces on ALL tip-side nodes "
                "(layers<=k)\n");
    fprintf(fp, "Check: F_cut + F_ext_left ≈ 0  (equiv. sum ma on tip-side)\n\n");

    fprintf(fp, "=== Global snapshot ===\n");
    fprintf(fp, "  KE=%.6e  SE=%.6e  KE/SE=%.6e  (tol %.3e)\n", KE, SE, kese,
            KE_SE_TOL);
    fprintf(fp, "  max|F|_free=%.6e  max|F|_tip=%.6e  max|a|=%.6e\n",
            max_res_free, max_res_tip, max_a);
    fprintf(fp, "  F_ext_tot_z=%.6e  Rz(fixed from Ftot)=%.6e\n", Fext_tot_z,
            Rz);
    fprintf(fp, "  cut balance: ok=%d fail=%d  |imb_z| min=%.3e max=%.3e "
                "(tol %.3e*|F|)\n\n",
            n_bal_ok, n_bal_fail, min_abs_imb, max_abs_imb, BAL_TOL);

    fprintf(fp, "=== Per-layer residual / KE / SE / |a| ===\n");
    fprintf(fp, "  L  n  sum|F|  max|F|  KE  SE  mean|a|  max|a|\n");
    for (i = 0; i < g_nlayer; ++i) {
        fprintf(fp, "  %3d %5d  %.3e %.3e  %.3e %.3e  %.3e %.3e\n", i,
                n_layer[i], sumR_L[i], maxR_L[i], ke_L[i], se_L[i], meanA_L[i],
                maxA_L[i]);
        if (fl)
            fprintf(fl, "%d,%d,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e\n", i,
                    n_layer[i], sumR_L[i], maxR_L[i], ke_L[i], se_L[i],
                    meanA_L[i], maxA_L[i],
                    ke_L[i] / (se_L[i] + 1e-30));
    }
    fprintf(fp, "\n");

    fprintf(fp, "=== Cuts (tip-side = layers 0..k) ===\n");
    fprintf(fp, "  k x_cut  Fcut_z  Fext_z  imb_z  sma_z  |imb|/|F|  bal\n");
    for (i = 0; i < ncut; ++i) {
        double x_cut = g_xmax - (i + 1) * face_band();
        double rel = fabs(imb_z[i]) / fref;
        int ok = (rel <= BAL_TOL);
        /* print tip, every 10th, mid, root, and all fails near tip */
        if (i < 40 || i % 20 == 0 || i == mid_cut || i == root_cut || !ok) {
            fprintf(fp, "  %3d %.4f  %.4e %.4e %.4e %.4e  %.3e  %s\n", i, x_cut,
                    Fcut_z[i], Fext_z[i], imb_z[i], sma_z[i], rel,
                    ok ? "OK" : "FAIL");
        }
        if (fc)
            fprintf(fc,
                    "%d,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%d\n",
                    i, x_cut, Fcut_x[i], Fcut_y[i], Fcut_z[i], Fext_x[i],
                    Fext_y[i], Fext_z[i], imb_x[i], imb_y[i], imb_z[i],
                    sma_x[i], sma_y[i], sma_z[i], ok);
    }
    fprintf(fp, "  (full table in curve/stageC_eqdiag_cuts.csv)\n\n");

    fprintf(fp, "=== F_cut_z profile anchors ===\n");
    fprintf(fp, "  tip  cut0:     Fcut_z=%.6e  Fext_z=%.6e  imb=%.6e\n",
            Fcut_z[0], Fext_z[0], imb_z[0]);
    fprintf(fp, "  mid  cut%d: Fcut_z=%.6e  Fext_z=%.6e  imb=%.6e\n", mid_cut,
            Fcut_z[mid_cut], Fext_z[mid_cut], imb_z[mid_cut]);
    fprintf(fp, "  root cut%d: Fcut_z=%.6e  Fext_z=%.6e  imb=%.6e\n\n",
            root_cut, Fcut_z[root_cut], Fext_z[root_cut], imb_z[root_cut]);

    fprintf(fp, "=== VERDICT ===\n");
    fprintf(fp, "  %s\n", verdict);
    fprintf(fp, "  criteria: KE/SE<%.3e  max|F|_free/|F|<%.3e  "
                "|F_cut+F_ext|/|F|<%.3e\n",
            KE_SE_TOL, RES_TOL, BAL_TOL);
    fprintf(fp, "  meaning:\n");
    fprintf(fp, "    NOT_QS: inertia/unbalanced; F_cut+F_ext != 0\n");
    fprintf(fp, "    NOT_QS_AND_FORCE_DECAYS: not QS and F_cut dies along beam\n");
    fprintf(fp, "    QS_BUT_LOCALIZED: balanced but F_cut does not carry load\n");
    fprintf(fp, "    QS_AND_TRANSMITTING: balanced and F_cut ~ -F_ext along beam\n");
    fprintf(fp, "\nEND eqdiag\n");
    fclose(fp);
    if (fc) fclose(fc);
    if (fl) fclose(fl);

    printf("[BPM_EQ] VERDICT=%s  KE/SE=%.3e  bal_fail=%d/%d  "
           "Fcut_z tip/mid/root=%.3e/%.3e/%.3e\n",
           verdict, kese, n_bal_fail, ncut, Fcut_tip, Fcut_mid, Fcut_root);
    printf("[BPM_EQ] wrote %s/report/stageC_eqdiag.txt\n", OUT_DIR);

    free(n_layer); free(ke_L); free(se_L); free(sumR_L); free(maxR_L);
    free(meanA_L); free(maxA_L);
    free(Fcut_x); free(Fcut_y); free(Fcut_z);
    free(Fext_x); free(Fext_y); free(Fext_z);
    free(imb_x); free(imb_y); free(imb_z);
    free(sma_x); free(sma_y); free(sma_z);
    prototype_finalize();
    free_all();
    return 0;
}
