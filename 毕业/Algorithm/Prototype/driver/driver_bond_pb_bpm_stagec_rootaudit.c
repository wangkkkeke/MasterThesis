/*
 * BPM_PACKED Stage C pause — tip→fixed-root bond graph / reaction audit.
 * Same packing+CONTACT+PARALLEL_MIN+B.1. Short ramp only; no long QS.
 * Find why P=-1 N still yields Rz≈0 / Fcut_root≈0.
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
#define QS_MASS_FAC  1.0e4
#define T_RAMP       1.5e-2
#define T_END        2.5e-2
#define DEM_DAMP     0.995
#define SAMPLE       2000

static double *g_x0, *g_y0, *g_z0;
static double *g_kn0, *g_ks0;
static int *g_is_fixed, *g_is_tip, *g_is_root_nb;
static int *g_deg, *g_off, *g_adj, *g_dist_tip, *g_dist_fix;
static int g_fixed_n, g_tip_n, g_root_nb_n;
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
    free(g_is_fixed); free(g_is_tip); free(g_is_root_nb);
    free(g_deg); free(g_off); free(g_adj);
    free(g_dist_tip); free(g_dist_fix);
    g_x0 = g_y0 = g_z0 = g_kn0 = g_ks0 = 0;
    g_is_fixed = g_is_tip = g_is_root_nb = 0;
    g_deg = g_off = g_adj = g_dist_tip = g_dist_fix = 0;
}

static int capture_x0(void)
{
    int i;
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
    g_kn0 = (double *)malloc(sizeof(double) * (size_t)bond_num);
    g_ks0 = (double *)malloc(sizeof(double) * (size_t)bond_num);
    if (!g_kn0 || !g_ks0) return -1;
    for (b = 0; b < bond_num; ++b) {
        g_kn0[b] = bond_pb_kn[b];
        g_ks0[b] = bond_pb_ks[b];
    }
    return 0;
}

static void apply_b1(void)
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
    g_fixed_n = g_tip_n = g_root_nb_n = 0;
    g_xmin = g_x0[0];
    g_xmax = g_x0[0];
    for (i = 1; i < sphere_num; ++i) {
        if (g_x0[i] < g_xmin) g_xmin = g_x0[i];
        if (g_x0[i] > g_xmax) g_xmax = g_x0[i];
    }
    for (i = 0; i < sphere_num; ++i) {
        g_is_fixed[i] = g_is_tip[i] = g_is_root_nb[i] = 0;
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
            if (g_x0[i] - g_xmin <= 2.0 * band) {
                g_is_root_nb[i] = 1;
                g_root_nb_n++;
            }
        }
    }
}

static double ramp_P(double t)
{
    double u, s;
    if (t >= T_RAMP) return FZ;
    if (t <= 0.0) return 0.0;
    u = t / T_RAMP;
    s = sin(0.5 * M_PI * u);
    return FZ * s * s;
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

static double compute_dt(void)
{
    double kn = (bond_num > 0 && bond_kn[0] > 0.0) ? bond_kn[0] : 1.0;
    double m = RHO_MAT * (4.0 / 3.0) * M_PI * g_R * g_R * g_R * QS_MASS_FAC;
    double dt = 0.15 * sqrt(m / (kn + 1e-30));
    if (dt > 5.0e-7) dt = 5.0e-7;
    if (dt < 1.0e-8) dt = 1.0e-8;
    return dt;
}

static int build_graph(void)
{
    int i, b, nedge = 0;
    free(g_deg); free(g_off); free(g_adj);
    g_deg = (int *)calloc((size_t)sphere_num, sizeof(int));
    if (!g_deg) return -1;
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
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
        ia = g_off[a] + g_deg[a]++;
        ic = g_off[c] + g_deg[c]++;
        g_adj[ia] = c;
        g_adj[ic] = a;
    }
    return 0;
}

/* Multi-source BFS. dist[i]=-1 unreachable. Returns reached count. */
static int bfs_from_mask(const int *src_mask, int *dist)
{
    int i, head = 0, tail = 0, reached = 0;
    int *q = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    if (!q) return -1;
    for (i = 0; i < sphere_num; ++i)
        dist[i] = -1;
    for (i = 0; i < sphere_num; ++i) {
        if (!src_mask[i]) continue;
        dist[i] = 0;
        q[tail++] = i;
        reached++;
    }
    while (head < tail) {
        int u = q[head++], k;
        for (k = g_off[u]; k < g_off[u + 1]; ++k) {
            int v = g_adj[k];
            if (dist[v] >= 0) continue;
            dist[v] = dist[u] + 1;
            q[tail++] = v;
            reached++;
        }
    }
    free(q);
    return reached;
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
    g_is_root_nb = (int *)calloc((size_t)sphere_num, sizeof(int));
    if (!g_is_fixed || !g_is_tip || !g_is_root_nb) return -4;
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
    apply_b1();
    for (b = 0; b < bond_num; ++b) {
        bond_sig_c[b] = 0.0;
        bond_tau_c[b] = 0.0;
    }
    printf("[BPM_RA] N=%d n_bond=%d tip=%d fixed=%d root_nb=%d\n", sphere_num,
           bond_num, g_tip_n, g_fixed_n, g_root_nb_n);
    return 0;
}

int main(void)
{
    FILE *fp, *fc;
    char path[512];
    int rc, i, b, step, tip_reach_fix = 0, tip_fail = 0;
    int n_root_cross = 0, n_fixed_isol = 0, n_fixed_bonded = 0;
    int n_fixed_only_fixed = 0;
    double dt, Fnow, Rz_sph = 0.0, Rz_bond = 0.0, Rz_bond_from_A = 0.0;
    double sum_Fn = 0, sum_Fs = 0, sum_Mb = 0, max_Fn = 0, max_Fs = 0, max_Mb = 0;
    double fcut_root = 0.0, x_root_cut;
    double ke = 0, se = 0;
    const char *cause;
    int *tip_ids, n_tip_list = 0;
    int steps_end;

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    printf("[BPM_RA] tip→root bond graph / reaction audit (no long QS)\n");

    rc = setup_material();
    if (rc != 0) {
        printf("[BPM_RA] setup fail rc=%d\n", rc);
        prototype_finalize();
        free_all();
        return 2;
    }
    if (build_graph() != 0) {
        printf("[BPM_RA] graph fail\n");
        prototype_finalize();
        free_all();
        return 2;
    }
    g_dist_tip = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    g_dist_fix = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    if (!g_dist_tip || !g_dist_fix) {
        prototype_finalize();
        free_all();
        return 3;
    }
    bfs_from_mask(g_is_tip, g_dist_tip);
    bfs_from_mask(g_is_fixed, g_dist_fix);

    tip_ids = (int *)malloc(sizeof(int) * (size_t)(g_tip_n + 1));
    for (i = 0; i < sphere_num; ++i)
        if (g_is_tip[i]) tip_ids[n_tip_list++] = i;

    for (i = 0; i < n_tip_list; ++i) {
        int id = tip_ids[i];
        /* tip reaches fixed if some fixed has finite dist from tip BFS */
        if (g_dist_fix[id] >= 0) tip_reach_fix++;
        else tip_fail++;
    }

    /* Count root-crossing bonds: fixed ↔ non-fixed */
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (g_is_fixed[a] != g_is_fixed[c]) n_root_cross++;
    }
    for (i = 0; i < sphere_num; ++i) {
        int k, to_free = 0, to_fix = 0;
        if (!g_is_fixed[i]) continue;
        if (g_deg[i] == 0) {
            n_fixed_isol++;
            continue;
        }
        n_fixed_bonded++;
        for (k = g_off[i]; k < g_off[i + 1]; ++k) {
            int v = g_adj[k];
            if (g_is_fixed[v]) to_fix++;
            else to_free++;
        }
        if (to_free == 0) n_fixed_only_fixed++;
    }

    /* Short ramp to same end state as Stage C short trial */
    dt = compute_dt();
    proto_dt = dt;
    proto_time = 0.0;
    steps_end = (int)(T_END / dt) + 1;
    printf("[BPM_RA] short ramp steps≈%d dt=%.3e\n", steps_end, dt);
    for (step = 0; step <= steps_end; ++step) {
        Fnow = ramp_P(proto_time);
        sphere_clear_force();
        pp_apply_interaction_law();
        apply_tip_load(Fnow);
        dem_step();
        pin_fixed();
        dem_damp();
        proto_time += dt;
        if (proto_time > T_END) break;
        if (step % (SAMPLE * 4) == 0)
            printf("[BPM_RA] step=%d t=%.3e P=%.4e\n", step, proto_time, Fnow);
    }

    /* Freeze forces: bond-only then +ext */
    sphere_clear_force();
    pp_apply_interaction_law();

    /* Rz from sphere_fz on fixed (same as Stage C extraction) */
    for (i = 0; i < sphere_num; ++i)
        if (g_is_fixed[i]) Rz_sph += sphere_fz[i];

    /* Independently: sum bond force ON fixed endpoint from each root-cross bond */
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        double fx, fy, fz, Fn, Fs, Mb, Fz_on_fixed;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (g_is_fixed[a] == g_is_fixed[c]) continue;
        bond_force_on_A(b, &fx, &fy, &fz, &Fn, &Fs, &Mb);
        if (g_is_fixed[a])
            Fz_on_fixed = fz;
        else
            Fz_on_fixed = -fz;
        Rz_bond += Fz_on_fixed;
        sum_Fn += fabs(Fn);
        sum_Fs += fabs(Fs);
        sum_Mb += fabs(Mb);
        if (fabs(Fn) > max_Fn) max_Fn = fabs(Fn);
        if (Fs > max_Fs) max_Fs = Fs;
        if (Mb > max_Mb) max_Mb = Mb;
        (void)fy;
        (void)fx;
    }
    /* Also: for every bond touching a fixed sphere, force on that fixed end */
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        double fx, fy, fz, Fn, Fs, Mb;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (!g_is_fixed[a] && !g_is_fixed[c]) continue;
        bond_force_on_A(b, &fx, &fy, &fz, &Fn, &Fs, &Mb);
        if (g_is_fixed[a]) Rz_bond_from_A += fz;
        if (g_is_fixed[c]) Rz_bond_from_A += -fz;
    }

    x_root_cut = g_xmin + face_band();
    fcut_root = 0.0;
    for (i = 0; i < sphere_num; ++i)
        if (g_x0[i] > x_root_cut) fcut_root += sphere_fz[i];

    for (i = 0; i < sphere_num; ++i) {
        double m;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        m = sphere_mass[i];
        ke += 0.5 * m *
              (sphere_vx[i] * sphere_vx[i] + sphere_vy[i] * sphere_vy[i] +
               sphere_vz[i] * sphere_vz[i]);
    }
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
        se += 0.5 * bond_pb_kn[b] * bond_A[b] * un * un;
        se += 0.5 * bond_pb_ks[b] * bond_A[b] * us2;
        se += 0.5 * proto_pb_bending_scale * bond_pb_kn[b] * bond_I[b] * thb2;
        se += 0.5 * bond_pb_ks[b] * bond_J[b] * bond_tht[b] * bond_tht[b];
    }

    /* Cause class */
    if (n_root_cross == 0)
        cause = "NO_ROOT_CROSSING_BOND";
    else if (tip_reach_fix == 0)
        cause = "NO_TIP_TO_FIXED_PATH";
    else if (fabs(Rz_bond) < 1e-9 && fabs(Rz_sph) < 1e-9 &&
             (sum_Fn + sum_Fs) < 1e-9)
        cause = "PATH_EXISTS_BUT_ZERO_FORCE_AT_ROOT";
    else if (fabs(Rz_bond) < 1e-6 && (sum_Fn + sum_Fs) > 1e-3)
        cause = "ROOT_FORCE_CANCEL";
    else if (fabs(Rz_sph - Rz_bond) > 1e-3 && fabs(Rz_bond) > 1e-3)
        cause = "REACTION_EXTRACTION_MISMATCH";
    else if (fabs(Rz_sph) < 0.1 && tip_reach_fix > 0 && n_root_cross > 0)
        cause = "PATH_EXISTS_FORCE_NOT_REACHING_ROOT";
    else
        cause = "MIXED_OR_OTHER";

    snprintf(path, sizeof(path), "%s/report/stageC_rootaudit.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (!fp) {
        free(tip_ids);
        prototype_finalize();
        free_all();
        return 4;
    }
    snprintf(path, sizeof(path), "%s/curve/stageC_rootaudit_bonds.csv", OUT_DIR);
    fc = fopen(path, "w");
    if (fc)
        fprintf(fc,
                "bond,id_fixed,id_free,L0,nx,ny,nz,Fn,Fs,Mb,Fz_on_fixed,"
                "dist_from_tip_free,dist_from_fixed_free\n");

    fprintf(fp, "BPM_PACKED Stage C pause — tip→root bond / reaction audit\n");
    fprintf(fp, "Frozen packing/CONTACT/PARALLEL_MIN+B.1; short ramp only\n");
    fprintf(fp, "band=%.6e tip=%d fixed=%d root_nb=%d n_bond=%d\n\n",
            face_band(), g_tip_n, g_fixed_n, g_root_nb_n, bond_num);

    fprintf(fp, "=== 1. Tip→fixed connectivity ===\n");
    fprintf(fp, "  tip_n=%d  tip_reach_fixed=%d  tip_fail=%d\n", g_tip_n,
            tip_reach_fix, tip_fail);
    fprintf(fp, "  (reach = BFS on bond graph from tip to any fixed)\n");
    fprintf(fp, "  tip id deg dist_to_fixed\n");
    for (i = 0; i < n_tip_list; ++i) {
        int id = tip_ids[i];
        fprintf(fp, "  %d %d %d\n", id, g_deg[id], g_dist_fix[id]);
    }
    fprintf(fp, "\n");

    fprintf(fp, "=== 2. Fixed-end / root-crossing bonds ===\n");
    fprintf(fp, "  n_root_cross (fixed↔free)=%d\n", n_root_cross);
    fprintf(fp, "  fixed isol (deg=0)=%d  bonded=%d  only_fixed-fixed=%d\n",
            n_fixed_isol, n_fixed_bonded, n_fixed_only_fixed);
    fprintf(fp, "  root_nb layer (band<x-xmin<=2band) n=%d\n\n", g_root_nb_n);

    fprintf(fp, "=== 3. End-state root-cross Fn/Fs/Mb ===\n");
    fprintf(fp, "  KE=%.3e SE=%.3e KE/SE=%.3e\n", ke, se, ke / (se + 1e-30));
    fprintf(fp, "  n_root_cross=%d  sum|Fn|=%.3e sum|Fs|=%.3e sum|Mb|=%.3e\n",
            n_root_cross, sum_Fn, sum_Fs, sum_Mb);
    fprintf(fp, "  max|Fn|=%.3e max|Fs|=%.3e max|Mb|=%.3e\n", max_Fn, max_Fs,
            max_Mb);
    fprintf(fp, "  bond idF idFree L0 nx ny nz Fn Fs Mb Fz_on_fixed\n");
    for (b = 0; b < bond_num; ++b) {
        int a, c, idF, idFree;
        double fx, fy, fz, Fn, Fs, Mb, L, nx, ny, nz, dx, dy, dz, FzF;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (g_is_fixed[a] == g_is_fixed[c]) continue;
        idF = g_is_fixed[a] ? a : c;
        idFree = g_is_fixed[a] ? c : a;
        bond_force_on_A(b, &fx, &fy, &fz, &Fn, &Fs, &Mb);
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz) + 1e-30;
        nx = dx / L;
        ny = dy / L;
        nz = dz / L;
        FzF = g_is_fixed[a] ? fz : -fz;
        fprintf(fp, "  %d %d %d %.6e %.4f %.4f %.4f %.3e %.3e %.3e %.3e\n", b,
                idF, idFree, bond_L0[b], nx, ny, nz, Fn, Fs, Mb, FzF);
        if (fc)
            fprintf(fc,
                    "%d,%d,%d,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
                    "%d,%d\n",
                    b, idF, idFree, bond_L0[b], nx, ny, nz, Fn, Fs, Mb, FzF,
                    g_dist_tip[idFree], g_dist_fix[idFree]);
    }
    fprintf(fp, "\n");

    fprintf(fp, "=== 4. Reaction extraction check ===\n");
    fprintf(fp, "  MOTION_UNSET on fixed: dem_step skips integrate; "
                "bond force still written to sphere_f*\n");
    fprintf(fp, "  Rz_sphere_fz (Stage C method)=%.6e\n", Rz_sph);
    fprintf(fp, "  Rz_bond_root_cross (Fz on fixed end)=%.6e\n", Rz_bond);
    fprintf(fp, "  Rz_bond_all_touching_fixed=%.6e\n", Rz_bond_from_A);
    fprintf(fp, "  |Rz_sph - Rz_bond_cross|=%.3e\n", fabs(Rz_sph - Rz_bond));
    fprintf(fp, "  |Rz_sph - Rz_bond_all|=%.3e\n",
            fabs(Rz_sph - Rz_bond_from_A));
    fprintf(fp, "  Fcut_root (tip-side bond ΣFz, x>xmin+band)=%.6e\n",
            fcut_root);
    fprintf(fp, "  expected if load reaches root: Rz≈+1, Fcut_root≈+1 "
                "(sign convention: tip free-body)\n\n");

    fprintf(fp, "=== 5. Verdict ===\n");
    fprintf(fp, "  ROOT_CAUSE_CLASS=%s\n", cause);
    fprintf(fp, "  classes: NO_ROOT_CROSSING_BOND | NO_TIP_TO_FIXED_PATH | "
                "PATH_EXISTS_BUT_ZERO_FORCE_AT_ROOT | ROOT_FORCE_CANCEL | "
                "REACTION_EXTRACTION_MISMATCH | "
                "PATH_EXISTS_FORCE_NOT_REACHING_ROOT | MIXED_OR_OTHER\n");
    fprintf(fp, "\nEND rootaudit\n");
    fclose(fp);
    if (fc) fclose(fc);

    printf("[BPM_RA] tip_reach_fixed=%d/%d root_cross=%d Rz_sph=%.3e "
           "Rz_bond=%.3e cause=%s\n",
           tip_reach_fix, g_tip_n, n_root_cross, Rz_sph, Rz_bond, cause);
    printf("[BPM_RA] wrote %s/report/stageC_rootaudit.txt\n", OUT_DIR);

    free(tip_ids);
    prototype_finalize();
    free_all();
    return 0;
}
