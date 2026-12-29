/*
 * BPM_PACKED Stage C — short x-section net force balance (A/B tip load).
 * ΣFx/ΣFz/ΣMy about each section centroid; split Ext / PF / FF / Total.
 * Crossing-cut bond forces (true transmission). Short probe only.
 * No scale / Bond Law / packing change. No long QS.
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
#define NCUT         19
#define SHORT_STEPS  4000
#define DEM_DAMP     0.99
#define RZ_TARGET    1.0
#define RZ_TOL       0.15

static double *g_x0, *g_y0, *g_z0;
static double *g_kn0, *g_ks0;
static int *g_is_fixed, *g_is_tip, *g_is_iso_tip, *g_tip_load;
static int *g_cc_id, *g_deg, *g_off, *g_adj;
static int g_fixed_n, g_tip_n, g_iso_tip_n, g_tip_load_n;
static int g_cc_max_id, g_cc_max_sz;
static double g_R, g_xmin, g_xmax;

typedef struct {
    double Fx, Fz, My;
} SecF;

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
    free(g_is_fixed); free(g_is_tip); free(g_is_iso_tip); free(g_tip_load);
    free(g_cc_id); free(g_deg); free(g_off); free(g_adj);
    g_x0 = g_y0 = g_z0 = g_kn0 = g_ks0 = 0;
    g_is_fixed = g_is_tip = g_is_iso_tip = g_tip_load = 0;
    g_cc_id = g_deg = g_off = g_adj = 0;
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

/* scheme 0=A all tip; 1=B max-CC tip only */
static void set_tip_load_mask(int scheme_B)
{
    int i;
    g_tip_load_n = 0;
    for (i = 0; i < sphere_num; ++i) {
        g_tip_load[i] = 0;
        if (!g_is_tip[i]) continue;
        if (scheme_B) {
            if (g_is_iso_tip[i]) continue;
            if (g_cc_id[i] != g_cc_max_id) continue;
        }
        g_tip_load[i] = 1;
        g_tip_load_n++;
    }
}

static void apply_tip_load(double Fnow)
{
    int i;
    double fi;
    if (g_tip_load_n <= 0) return;
    fi = Fnow / (double)g_tip_load_n;
    for (i = 0; i < sphere_num; ++i)
        if (g_tip_load[i]) sphere_fz[i] += fi;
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

static int build_graph_and_cc(void)
{
    int i, b, nedge = 0, *seen, *stack, *cc_sz, cid;

    free(g_deg); free(g_off); free(g_adj); free(g_cc_id); free(g_is_iso_tip);
    free(g_tip_load);
    g_deg = (int *)calloc((size_t)sphere_num, sizeof(int));
    g_cc_id = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    g_is_iso_tip = (int *)calloc((size_t)sphere_num, sizeof(int));
    g_tip_load = (int *)calloc((size_t)sphere_num, sizeof(int));
    if (!g_deg || !g_cc_id || !g_is_iso_tip || !g_tip_load) return -1;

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
    free(seen);
    free(stack);
    free(cc_sz);
    return 0;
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

static void cross3(double ax, double ay, double az, double bx, double by,
                   double bz, double *cx, double *cy, double *cz)
{
    *cx = ay * bz - az * by;
    *cy = az * bx - ax * bz;
    *cz = ax * by - ay * bx;
}

/* Bond force on sphere a from bond (same as bond_force_parallel one bond). */
static void bond_force_on_A(int b, double *fx, double *fy, double *fz,
                            double *tx, double *ty, double *tz)
{
    int a, c;
    double dx, dy, dz, L, nx, ny, nz, un, Fn;
    double rAx, rAy, rAz, rBx, rBy, rBz;
    double wAx, wAy, wAz, wBx, wBy, wBz;
    double tAx, tAy, tAz, tBx, tBy, tBz;
    double vrx, vry, vrz, vn, vsx, vsy, vsz, usn;
    double wrx, wry, wrz, wtn;
    double Mbx, Mby, Mbz, Mt;
    double Fs_x, Fs_y, Fs_z, mx, my, mz;
    double A, Isec, Jsec, pb_kn, pb_ks, dt, eps = 1e-30;

    *fx = *fy = *fz = *tx = *ty = *tz = 0.0;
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

    rAx = -0.5 * L * nx;
    rAy = -0.5 * L * ny;
    rAz = -0.5 * L * nz;
    rBx = 0.5 * L * nx;
    rBy = 0.5 * L * ny;
    rBz = 0.5 * L * nz;

    /* Use stored us/thb (already integrated); do not re-accumulate here. */
    Fs_x = proto_pb_enable_fs ? (-pb_ks * A * bond_usx[b]) : 0.0;
    Fs_y = proto_pb_enable_fs ? (-pb_ks * A * bond_usy[b]) : 0.0;
    Fs_z = proto_pb_enable_fs ? (-pb_ks * A * bond_usz[b]) : 0.0;
    Mbx = proto_pb_enable_mb
              ? (-proto_pb_bending_scale * pb_kn * Isec * bond_thbx[b])
              : 0.0;
    Mby = proto_pb_enable_mb
              ? (-proto_pb_bending_scale * pb_kn * Isec * bond_thby[b])
              : 0.0;
    Mbz = proto_pb_enable_mb
              ? (-proto_pb_bending_scale * pb_kn * Isec * bond_thbz[b])
              : 0.0;
    Mt = proto_pb_enable_mt ? (-pb_ks * Jsec * bond_tht[b]) : 0.0;

    *fx = -Fn * nx + Fs_x;
    *fy = -Fn * ny + Fs_y;
    *fz = -Fn * nz + Fs_z;
    cross3(rAx, rAy, rAz, *fx, *fy, *fz, &mx, &my, &mz);
    *tx = mx + Mbx + Mt * nx;
    *ty = my + Mby + Mt * ny;
    *tz = mz + Mbz + Mt * nz;
    (void)wAx;
    (void)wAy;
    (void)wAz;
    (void)wBx;
    (void)wBy;
    (void)wBz;
    (void)tAx;
    (void)tAy;
    (void)tAz;
    (void)tBx;
    (void)tBy;
    (void)tBz;
    (void)vrx;
    (void)vry;
    (void)vrz;
    (void)vn;
    (void)vsx;
    (void)vsy;
    (void)vsz;
    (void)usn;
    (void)wrx;
    (void)wry;
    (void)wrz;
    (void)wtn;
    (void)dt;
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
    return 0; /* other (tip-tip, tip-fixed, free-fixed) */
}

/*
 * Cut at x_cut: tip free-body is x > x_cut.
 * Ext: tip loads on tip-side.
 * PF/FF/Other: forces on tip-side from crossing bonds.
 * My about section centroid (yc,zc) of tip-side particles near cut band.
 */
static void section_balance(double x_cut, SecF *ext, SecF *pf, SecF *ff,
                            SecF *oth, SecF *tot, double *yc_out,
                            double *zc_out, int *n_cross)
{
    int i, b, ncent = 0;
    double yc = 0, zc = 0, band = face_band();
    double fi = (g_tip_load_n > 0) ? (FZ / (double)g_tip_load_n) : 0.0;

    memset(ext, 0, sizeof(*ext));
    memset(pf, 0, sizeof(*pf));
    memset(ff, 0, sizeof(*ff));
    memset(oth, 0, sizeof(*oth));
    memset(tot, 0, sizeof(*tot));
    *n_cross = 0;

    for (i = 0; i < sphere_num; ++i) {
        if (g_x0[i] <= x_cut) continue;
        if (fabs(g_x0[i] - x_cut) > 3.0 * band && g_x0[i] < x_cut + 0.05)
            ; /* still include all tip-side for centroid of near-cut band */
        if (g_x0[i] > x_cut && g_x0[i] < x_cut + 4.0 * band) {
            yc += g_y0[i];
            zc += g_z0[i];
            ncent++;
        }
    }
    if (ncent == 0) {
        for (i = 0; i < sphere_num; ++i) {
            if (g_x0[i] <= x_cut) continue;
            yc += g_y0[i];
            zc += g_z0[i];
            ncent++;
        }
    }
    if (ncent > 0) {
        yc /= (double)ncent;
        zc /= (double)ncent;
    }
    *yc_out = yc;
    *zc_out = zc;

    /* External load on tip-side */
    for (i = 0; i < sphere_num; ++i) {
        double ry, rz, My;
        if (!g_tip_load[i]) continue;
        if (g_x0[i] <= x_cut) continue;
        ext->Fz += fi;
        ry = g_y0[i] - yc;
        rz = g_z0[i] - zc;
        /* M = r×F with F=(0,0,fi); My = rz*0 - 0*fi = 0 from Fz alone if rx=0
         * Use r from centroid in yz: My = -ry*0 + ... standard My = z*Fx - x*Fz
         * with rx=0: My = rz*Fx. For Fz: Mx = -ry*Fz? User wants My.
         * My = (z-zc)*Fx - (x-x_cut)*Fz ≈ -(x-x_cut)*Fz for pure Fz. */
        My = -(g_x0[i] - x_cut) * fi;
        ext->My += My;
        (void)ry;
        (void)rz;
    }

    for (b = 0; b < bond_num; ++b) {
        int a, c, a_tip, c_tip, cls;
        double fx, fy, fz, tx, ty, tz;
        double Fx, Fz, My, rx, rz;
        SecF *slot;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        a_tip = (g_x0[a] > x_cut);
        c_tip = (g_x0[c] > x_cut);
        if (a_tip == c_tip) continue; /* not crossing */
        (*n_cross)++;
        bond_force_on_A(b, &fx, &fy, &fz, &tx, &ty, &tz);
        /* Force on tip-side endpoint */
        if (a_tip) {
            Fx = fx;
            Fz = fz;
            rx = g_x0[a] - x_cut;
            rz = g_z0[a] - zc;
        } else {
            Fx = -fx;
            Fz = -fz;
            rx = g_x0[c] - x_cut;
            rz = g_z0[c] - zc;
        }
        My = rz * Fx - rx * Fz;
        cls = bond_class_pf_ff(a, c);
        if (cls == 1) slot = pf;
        else if (cls == 2) slot = ff;
        else slot = oth;
        slot->Fx += Fx;
        slot->Fz += Fz;
        slot->My += My;
        (void)fy;
        (void)tx;
        (void)ty;
        (void)tz;
    }

    tot->Fx = ext->Fx + pf->Fx + ff->Fx + oth->Fx;
    tot->Fz = ext->Fz + pf->Fz + ff->Fz + oth->Fz;
    tot->My = ext->My + pf->My + ff->My + oth->My;
}

static double root_Rz(void)
{
    int i;
    double Rz = 0.0;
    for (i = 0; i < sphere_num; ++i)
        if (g_is_fixed[i]) Rz += sphere_fz[i];
    return Rz;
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
    printf("[BPM_XS] N=%d n_bond=%d tip=%d fixed=%d\n", sphere_num, bond_num,
           g_tip_n, g_fixed_n);
    return 0;
}

static void run_scheme(FILE *fp, FILE *fc, const char *tag, int scheme_B)
{
    int step, k, i;
    double dt, Rz, tip_uz;
    double cuts[NCUT];
    int pass_rz = 0, pass_cont = 0;

    set_tip_load_mask(scheme_B);
    reset_state();
    dt = compute_dt();
    proto_dt = dt;

    fprintf(fp, "\n######## Scheme %s: tip_load_n=%d (iso_tip=%d) ########\n",
            tag, g_tip_load_n, g_iso_tip_n);
    fprintf(fp, "  isolated tip DOFs (no bond):");
    {
        int nprint = 0;
        for (i = 0; i < sphere_num; ++i) {
            if (!g_is_iso_tip[i]) continue;
            fprintf(fp, " %d", i);
            nprint++;
        }
        if (!nprint) fprintf(fp, " (none)");
        fprintf(fp, "\n");
    }

    for (k = 0; k < NCUT; ++k)
        cuts[k] = g_xmin + (k + 1) * (g_xmax - g_xmin) / (double)(NCUT + 1);

    for (step = 0; step <= SHORT_STEPS; ++step) {
        sphere_clear_force();
        pp_apply_interaction_law();
        apply_tip_load(FZ);

        if (step == 0 || step == SHORT_STEPS / 2 || step == SHORT_STEPS) {
            tip_uz = 0.0;
            {
                int nt = 0;
                for (i = 0; i < sphere_num; ++i) {
                    if (!g_is_tip[i]) continue;
                    tip_uz += sphere_z[i] - g_z0[i];
                    nt++;
                }
                if (nt > 0) tip_uz /= (double)nt;
            }
            Rz = root_Rz();
            fprintf(fp, "\n=== %s step=%d t=%.4e tip_uz=%.4e Rz=%.6e "
                        "(target +1) ===\n",
                    tag, step, step * dt, tip_uz, Rz);
            fprintf(fp, "cut x_cut  ExtFz  PF_Fz  FF_Fz  Oth_Fz  Tot_Fz  "
                        "Tot_Fx  Tot_My  n_cross  yc zc\n");

            for (k = 0; k < NCUT; ++k) {
                SecF ext, pf, ff, oth, tot;
                double yc, zc;
                int ncross;
                section_balance(cuts[k], &ext, &pf, &ff, &oth, &tot, &yc, &zc,
                                &ncross);
                fprintf(fp,
                        "%2d %.4f  %.3e %.3e %.3e %.3e %.3e  %.3e %.3e  %d  "
                        "%.4e %.4e\n",
                        k, cuts[k], ext.Fz, pf.Fz, ff.Fz, oth.Fz, tot.Fz,
                        tot.Fx, tot.My, ncross, yc, zc);
                if (fc)
                    fprintf(fc,
                            "%s,%d,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
                            "%.16e,%.16e,%.16e,%.16e,%.16e,%d,%.16e,%.16e\n",
                            tag, step, cuts[k], ext.Fx, ext.Fz, ext.My, pf.Fx,
                            pf.Fz, pf.My, ff.Fx, ff.Fz, ff.My, tot.Fx, tot.Fz,
                            tot.My, ncross, yc, zc);
            }

            /* Continuity: tip-side Tot_Fz should be ~0 (ext+bonds) if local
             * balance; transmission = -bond_crossing net = Ext on tip side
             * when static. For tip free-body: Ext+F_cross≈0 => F_cross≈-Ext.
             * Root reaction builds when cuts near root have Tot≈0 and Rz→+1. */
            {
                SecF e1, p1, f1, o1, t_tip;
                SecF e2, p2, f2, o2, t_mid;
                SecF e3, p3, f3, o3, t_root;
                double yc, zc;
                int ncross;
                double x_near_tip = cuts[NCUT - 1];
                double x_near_root = cuts[0];
                double x_mid = cuts[NCUT / 2];
                section_balance(x_near_tip, &e1, &p1, &f1, &o1, &t_tip, &yc, &zc,
                                &ncross);
                fprintf(fp, "  diagnose: tip_cut Tot_Fz=%.3e Ext=%.3e PF=%.3e "
                            "FF=%.3e Oth=%.3e ncross=%d\n",
                        t_tip.Fz, e1.Fz, p1.Fz, f1.Fz, o1.Fz, ncross);
                section_balance(x_mid, &e2, &p2, &f2, &o2, &t_mid, &yc, &zc,
                                &ncross);
                fprintf(fp, "            mid_cut Tot_Fz=%.3e Ext=%.3e PF=%.3e "
                            "FF=%.3e ncross=%d\n",
                        t_mid.Fz, e2.Fz, p2.Fz, f2.Fz, ncross);
                section_balance(x_near_root, &e3, &p3, &f3, &o3, &t_root, &yc,
                                &zc, &ncross);
                fprintf(fp, "            root_cut Tot_Fz=%.3e Ext=%.3e PF=%.3e "
                            "FF=%.3e ncross=%d\n",
                        t_root.Fz, e3.Fz, p3.Fz, f3.Fz, ncross);
                if (step == SHORT_STEPS) {
                    pass_rz = (fabs(Rz - RZ_TARGET) <= RZ_TOL);
                    pass_cont = pass_rz && (fabs(t_mid.Fz) < 0.3) &&
                                (fabs(t_root.Fz) < 0.3);
                    fprintf(fp, "  GATE short-probe: Rz≈+1 -> %s (Rz=%.4f)\n",
                            pass_rz ? "PASS" : "FAIL", Rz);
                    fprintf(fp, "  GATE section continuity -> %s\n",
                            pass_cont ? "PASS" : "FAIL");
                }
            }
        }

        dem_step();
        pin_fixed();
        dem_damp();
    }
    fprintf(fp, "Scheme %s final: Rz=%.6e pass_rz=%d pass_cont=%d\n", tag, Rz,
            pass_rz, pass_cont);
}

int main(void)
{
    FILE *fp, *fc;
    char path[512];
    int rc;

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    printf("[BPM_XS] x-section net balance A/B (short probe)\n");

    rc = setup_material();
    if (rc != 0) {
        printf("[BPM_XS] setup fail %d\n", rc);
        prototype_finalize();
        free_all();
        return 2;
    }
    if (build_graph_and_cc() != 0) {
        printf("[BPM_XS] graph fail\n");
        prototype_finalize();
        free_all();
        return 2;
    }

    snprintf(path, sizeof(path), "%s/report/stageC_xsection.txt", OUT_DIR);
    fp = fopen(path, "w");
    snprintf(path, sizeof(path), "%s/curve/stageC_xsection.csv", OUT_DIR);
    fc = fopen(path, "w");
    if (!fp) {
        prototype_finalize();
        free_all();
        return 4;
    }
    fprintf(fp, "BPM_PACKED Stage C — x-section net Fx/Fz/My (centroid)\n");
    fprintf(fp, "Crossing-cut bond forces; Ext/PF/FF/Other/Total\n");
    fprintf(fp, "A=all tip load; B=max-CC tip only (iso tip unloaded)\n");
    fprintf(fp, "No scale/Law/packing change; short probe only\n");
    fprintf(fp, "iso_tip_n=%d  max_cc=%d\n", g_iso_tip_n, g_cc_max_sz);
    if (fc)
        fprintf(fc,
                "scheme,step,x_cut,Ext_Fx,Ext_Fz,Ext_My,PF_Fx,PF_Fz,PF_My,"
                "FF_Fx,FF_Fz,FF_My,Tot_Fx,Tot_Fz,Tot_My,n_cross,yc,zc\n");

    run_scheme(fp, fc, "A", 0);
    run_scheme(fp, fc, "B", 1);

    fprintf(fp, "\n=== Interpretation ===\n");
    fprintf(fp, "If tip_cut Tot_Fz≈0 with Ext≈-1 and PF+FF+Oth≈+1, tip-local\n");
    fprintf(fp, "bonds close the load inside the tip free-body; a cut slightly\n");
    fprintf(fp, "rootward with n_cross~0 or Tot channels ~0 means net shear is\n");
    fprintf(fp, "NOT handed to the next section (local closure).\n");
    fprintf(fp, "Long QS only after Rz≈+1 and section continuity PASS.\n");

    fclose(fp);
    if (fc) fclose(fc);
    printf("[BPM_XS] wrote %s/report/stageC_xsection.txt\n", OUT_DIR);
    prototype_finalize();
    free_all();
    return 0;
}
