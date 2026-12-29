/*
 * DEM pure-bend / four-point-bend QS vs end-force cantilever QS.
 * PARALLEL_MIN v0.1, sp=0.005, 2x2. Bond Law unchanged. No T10/V2/BR2.
 *
 * Case P: equal opposite end My, left section translation pinned (no root theta lock).
 * Case F: four-point bend, constant-M midspan; supports pin uz (+ one support ux/uy).
 * Report EI_eff/EI = |M|/(|kappa|*EI), Fs/Mb, kappa; contrast tip QS ~23.67.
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
#include "bond_pb.h"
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

#define OUT_DIR   "Result/Bond_PB_PureBend"
#define L_BEAM    1.0
#define W_BEAM    0.01
#define H_BEAM    0.01
#define E_MAT     6.0e10
#define NU_MAT    0.20
#define RHO_MAT   2000.0
#define M_APP     1.0          /* match cantilever root |M|=|P|L with P=-1 */
#define SPACING   0.005
#define R_SPH     (0.5 * SPACING)
#define NX 200
#define NY 2
#define NZ 2

/* 4PB geometry fractions of L */
#define XA_FRAC   0.20
#define XB_FRAC   0.80
#define X1_FRAC   0.35
#define X2_FRAC   0.65

#define T_RAMP    2.0e-3
#define T_MIN     8.0e-2
#define T_END     2.5e-1
#define SAMPLE    2000
#define STEPS_CAP 4000000
#define DEM_DAMP  0.995
#define RESID_TOL 0.05
#define KE_SE_TOL 1.0e-2
#define KAP_RATE_TOL 1.0e-4
#define TIP_QS_REF 23.6666

enum { CASE_P = 0, CASE_F = 1 };

static double *g_x0, *g_y0, *g_z0, *g_thy;
static int g_left_n, g_right_n, g_supA_n, g_supB_n, g_load1_n, g_load2_n;
static int g_is_left[4096], g_is_right[4096];
static int g_is_supA[4096], g_is_supB[4096];
static int g_is_load1[4096], g_is_load2[4096];
static int g_case;
static double g_xmin, g_xmax, g_cxL, g_cyL, g_czL;

static void ensure_dirs(void)
{
    MKDIR("Result");
    MKDIR(OUT_DIR);
    MKDIR(OUT_DIR "/report");
    MKDIR(OUT_DIR "/curve");
}

static double mass_rho(void)
{
    return RHO_MAT * (4.0 / 3.0) * M_PI * R_SPH * R_SPH * R_SPH;
}

static double I_cont(void)
{
    return W_BEAM * H_BEAM * H_BEAM * H_BEAM / 12.0;
}

static double EI_cont(void)
{
    return E_MAT * I_cont();
}

static void free_x0(void)
{
    free(g_x0); g_x0 = 0;
    free(g_y0); g_y0 = 0;
    free(g_z0); g_z0 = 0;
    free(g_thy); g_thy = 0;
}

static int capture_x0(void)
{
    int i;
    free_x0();
    g_x0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_thy = (double *)calloc((size_t)sphere_num, sizeof(double));
    if (!g_x0 || !g_y0 || !g_z0 || !g_thy) return -1;
    g_xmin = g_xmax = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        g_x0[i] = sphere_x[i];
        g_y0[i] = sphere_y[i];
        g_z0[i] = sphere_z[i];
        if (i == 0) {
            g_xmin = g_xmax = g_x0[i];
        } else {
            if (g_x0[i] < g_xmin) g_xmin = g_x0[i];
            if (g_x0[i] > g_xmax) g_xmax = g_x0[i];
        }
    }
    return 0;
}

static void clear_marks(void)
{
    int i;
    g_left_n = g_right_n = 0;
    g_supA_n = g_supB_n = g_load1_n = g_load2_n = 0;
    g_cxL = g_cyL = g_czL = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        g_is_left[i] = g_is_right[i] = 0;
        g_is_supA[i] = g_is_supB[i] = 0;
        g_is_load1[i] = g_is_load2[i] = 0;
        sphere_motion_mode[i] = MOTION_FREE;
    }
}

static void mark_ends(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        if (fabs(g_x0[i] - g_xmin) < 1e-9) {
            g_is_left[i] = 1;
            g_cxL += g_x0[i];
            g_cyL += g_y0[i];
            g_czL += g_z0[i];
            g_left_n++;
        } else if (fabs(g_x0[i] - g_xmax) < 1e-9) {
            g_is_right[i] = 1;
            g_right_n++;
        }
    }
    if (g_left_n > 0) {
        g_cxL /= (double)g_left_n;
        g_cyL /= (double)g_left_n;
        g_czL /= (double)g_left_n;
    }
}

static void mark_near_x(double xtarget, int *flag, int *count)
{
    int i, n = 0;
    double best = 1e30;
    /* first pass: find min |x-xtarget| */
    for (i = 0; i < sphere_num; ++i) {
        double d = fabs(g_x0[i] - xtarget);
        if (d < best) best = d;
    }
    for (i = 0; i < sphere_num; ++i) {
        if (fabs(g_x0[i] - xtarget) <= best + 1e-12) {
            flag[i] = 1;
            n++;
        }
    }
    *count = n;
}

static void mark_bc(void)
{
    clear_marks();
    mark_ends();
    if (g_case == CASE_F) {
        double span = g_xmax - g_xmin;
        mark_near_x(g_xmin + XA_FRAC * span, g_is_supA, &g_supA_n);
        mark_near_x(g_xmin + XB_FRAC * span, g_is_supB, &g_supB_n);
        mark_near_x(g_xmin + X1_FRAC * span, g_is_load1, &g_load1_n);
        mark_near_x(g_xmin + X2_FRAC * span, g_is_load2, &g_load2_n);
    }
}

/* Case P: pin each left-end sphere translation; rotation free. */
static void apply_bc_P(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        if (!g_is_left[i]) continue;
        sphere_x[i] = g_x0[i];
        sphere_y[i] = g_y0[i];
        sphere_z[i] = g_z0[i];
        sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
    }
}

/* Case F: pin support uz; pin support A also ux,uy (RBM). */
static void apply_bc_F(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        if (g_is_supA[i]) {
            sphere_x[i] = g_x0[i];
            sphere_y[i] = g_y0[i];
            sphere_z[i] = g_z0[i];
            sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
        } else if (g_is_supB[i]) {
            sphere_z[i] = g_z0[i];
            sphere_vz[i] = 0.0;
        }
    }
}

static void apply_bc(void)
{
    if (g_case == CASE_P)
        apply_bc_P();
    else
        apply_bc_F();
}

/* Sagging: Fz tip QS uses FZ=-1. End My for constant M: +M on left, -M on right
 * (torque into sphere_ty). Magnitude M_APP. */
static void apply_loads_P(double Mnow)
{
    int i;
    double mi;
    if (g_left_n <= 0 || g_right_n <= 0 || !sphere_ty) return;
    mi = Mnow / (double)g_left_n;
    for (i = 0; i < sphere_num; ++i)
        if (g_is_left[i]) sphere_ty[i] += mi;
    mi = -Mnow / (double)g_right_n;
    for (i = 0; i < sphere_num; ++i)
        if (g_is_right[i]) sphere_ty[i] += mi;
}

/* 4PB: each load F = M_APP / lever; lever = (x1-xa). */
static double f4_each(void)
{
    double span = g_xmax - g_xmin;
    double lever = (X1_FRAC - XA_FRAC) * span;
    if (lever < 1e-12) lever = 0.15 * L_BEAM;
    return M_APP / lever;
}

static void apply_loads_F(double Fscale)
{
    int i;
    double F = -f4_each() * Fscale; /* downward */
    double fi;
    if (g_load1_n > 0) {
        fi = F / (double)g_load1_n;
        for (i = 0; i < sphere_num; ++i)
            if (g_is_load1[i]) sphere_fz[i] += fi;
    }
    if (g_load2_n > 0) {
        fi = F / (double)g_load2_n;
        for (i = 0; i < sphere_num; ++i)
            if (g_is_load2[i]) sphere_fz[i] += fi;
    }
}

static void apply_loads(double scale)
{
    if (g_case == CASE_P)
        apply_loads_P(M_APP * scale);
    else
        apply_loads_F(scale);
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

static void accum_thy(double dt)
{
    int i;
    if (!sphere_wy) return;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        g_thy[i] += sphere_wy[i] * dt;
    }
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
        pe += 0.5 * bond_pb_kn[b] * bond_I[b] * thb2;
        pe += 0.5 * bond_pb_ks[b] * bond_J[b] * bond_tht[b] * bond_tht[b];
    }
    return pe;
}

static double bond_pe_fs_mb(double *pe_fs, double *pe_mb)
{
    int b;
    double pe = 0.0, pfs = 0.0, pmb = 0.0;
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        double dx, dy, dz, L, un, us2, thb2, efs, emb;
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
        efs = 0.5 * bond_pb_ks[b] * bond_A[b] * us2;
        emb = 0.5 * bond_pb_kn[b] * bond_I[b] * thb2;
        pe += 0.5 * bond_pb_kn[b] * bond_A[b] * un * un;
        pe += efs + emb;
        pe += 0.5 * bond_pb_ks[b] * bond_J[b] * bond_tht[b] * bond_tht[b];
        pfs += efs;
        pmb += emb;
    }
    if (pe_fs) *pe_fs = pfs;
    if (pe_mb) *pe_mb = pmb;
    return pe;
}

static double fref_char(void)
{
    if (g_case == CASE_P)
        return fabs(M_APP) / (H_BEAM + 1e-30);
    return fabs(f4_each());
}

static double static_resid(void)
{
    int i;
    double rmax = 0.0, rm, fref = fref_char() + 1e-30;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        if (g_case == CASE_P && g_is_left[i]) continue;
        if (g_case == CASE_F && (g_is_supA[i] || g_is_supB[i])) continue;
        if (g_case == CASE_F && (g_is_load1[i] || g_is_load2[i])) continue;
        rm = sqrt(sphere_fx[i] * sphere_fx[i] + sphere_fy[i] * sphere_fy[i] +
                  sphere_fz[i] * sphere_fz[i]) / fref;
        if (rm > rmax) rmax = rm;
    }
    return rmax;
}

static int setup(void)
{
    int i, b;
    double mass = mass_rho();
    sphere_num = 0;
    bond_num = 0;
    if (sphere_generate_structured_box(0.0, -0.5 * W_BEAM, -0.5 * H_BEAM,
                                       L_BEAM, 0.5 * W_BEAM, 0.5 * H_BEAM,
                                       R_SPH, mass, NX, NY, NZ) != 0)
        return -1;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_wx) {
            sphere_wx[i] = sphere_wy[i] = sphere_wz[i] = 0.0;
            sphere_tx[i] = sphere_ty[i] = sphere_tz[i] = 0.0;
            sphere_inertia[i] = 0.4 * mass * R_SPH * R_SPH;
        }
    }
    if (capture_x0() != 0) return -2;
    mark_bc();
    proto_bond_policy = BOND_POLICY_DISTANCE;
    proto_bond_rcut = SPACING * 1.01;
    proto_sphere_radius = R_SPH;
    proto_bond_mech_law = BOND_MECH_PARALLEL_MIN;
    proto_pp_interaction_law = PP_LAW_BOND_LED;
    proto_pb_enable_fn = proto_pb_enable_fs = 1;
    proto_pb_enable_mb = proto_pb_enable_mt = 1;
    proto_pb_bending_scale = 1.0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) return -3;
    if (bond_pb_calibrate_all(E_MAT, NU_MAT) != 0) return -4;
    for (b = 0; b < bond_num; ++b) {
        bond_sig_c[b] = 0.0;
        bond_tau_c[b] = 0.0;
    }
    return 0;
}

static double compute_dt(void)
{
    double kn = bond_kn[0];
    double m = mass_rho();
    double dt = 0.1 * sqrt(m / (kn + 1e-30));
    if (dt > 5.0e-7) dt = 5.0e-7;
    if (dt < 1.0e-8) dt = 1.0e-8;
    return dt;
}

/* Fit theta from ux~a+theta*z at station near x0 within 0.6*sp. */
static double theta_at_x(double xstat)
{
    int i, n = 0;
    double s1 = 0, sz = 0, su = 0, szz = 0, szu = 0;
    double det, a, th;
    for (i = 0; i < sphere_num; ++i) {
        double z, ux;
        if (fabs(g_x0[i] - xstat) > 0.6 * SPACING) continue;
        z = g_z0[i];
        ux = sphere_x[i] - g_x0[i];
        s1 += 1.0;
        sz += z;
        su += ux;
        szz += z * z;
        szu += z * ux;
        n++;
    }
    if (n < 2) return 0.0;
    det = s1 * szz - sz * sz;
    if (fabs(det) < 1e-30) return 0.0;
    a = (su * szz - sz * szu) / det;
    th = (s1 * szu - sz * su) / det;
    (void)a;
    return th;
}

static double mid_kappa(void)
{
    double span = g_xmax - g_xmin;
    double x1 = g_xmin + 0.40 * span;
    double x2 = g_xmin + 0.60 * span;
    double th1 = theta_at_x(x1);
    double th2 = theta_at_x(x2);
    if (fabs(x2 - x1) < 1e-30) return 0.0;
    return (th2 - th1) / (x2 - x1);
}

static double mid_uz(void)
{
    int i, n = 0;
    double s = 0.0;
    double xm = 0.5 * (g_xmin + g_xmax);
    for (i = 0; i < sphere_num; ++i) {
        if (fabs(g_x0[i] - xm) > 0.6 * SPACING) continue;
        s += sphere_z[i] - g_z0[i];
        n++;
    }
    return (n > 0) ? s / (double)n : 0.0;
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

static int run_qs(double *kap_out)
{
    int step, settle = 0;
    double dt, scale, ke, se, kese, resid, kap_prev = 0.0, kap_now;
    double kap_eb = M_APP / (EI_cont() + 1e-30);
    dt = compute_dt();
    proto_dt = dt;
    proto_time = 0.0;
    for (step = 0; step <= STEPS_CAP; ++step) {
        scale = (proto_time < T_RAMP) ? (proto_time / T_RAMP) : 1.0;
        sphere_clear_force();
        pp_apply_interaction_law();
        apply_loads(scale);
        dem_step();
        apply_bc();
        dem_damp();
        accum_thy(dt);
        if (step % SAMPLE == 0) {
            kap_now = mid_kappa();
            ke = kinetic();
            se = bond_pe();
            kese = (se > 0.0) ? ke / se : 0.0;
            sphere_clear_force();
            pp_apply_interaction_law();
            apply_loads(scale);
            resid = static_resid();
            if (step % (SAMPLE * 10) == 0)
                printf("[PureBend] case=%d step=%d kap=%.4e resid=%.3e kese=%.2e\n",
                       g_case, step, kap_now, resid, kese);
            if (proto_time >= T_MIN && se > 0.0 && resid < RESID_TOL &&
                kese < KE_SE_TOL &&
                fabs(kap_now - kap_prev) / (fabs(kap_eb) + 1e-30) < KAP_RATE_TOL)
                settle++;
            else
                settle = 0;
            kap_prev = kap_now;
            if (settle >= 5) break;
        }
        proto_time += dt;
        if (proto_time > T_END) break;
        if (!isfinite(mid_uz())) return -5;
    }
    *kap_out = mid_kappa();
    return 0;
}

typedef struct {
    const char *name;
    int mode;
    double M_nom;
    double kappa;
    double kappa_EB;
    double kap_ratio;
    double EI_eff;
    double EI_ratio;
    double sum_fs, sum_mb, fs_over_mb;
    double pe_fs, pe_mb, pe_fs_over_mb;
    double mid_uz;
    int qs_ok;
} CaseOut;

static int run_case(int mode, CaseOut *o)
{
    double kap;
    int rc;
    const char *names[] = {"P_pure_moment", "F_four_point"};

    g_case = mode;
    memset(o, 0, sizeof(*o));
    o->name = names[mode];
    o->mode = mode;
    o->M_nom = M_APP;
    o->kappa_EB = M_APP / EI_cont();

    if (prototype_initialize(16, 16, 4096, 16384) != 0) return -1;
    rc = setup();
    if (rc != 0) {
        prototype_finalize();
        return rc;
    }
    printf("[PureBend] === %s === left=%d right=%d "
           "supA=%d supB=%d load1=%d load2=%d\n",
           o->name, g_left_n, g_right_n,
           g_supA_n, g_supB_n, g_load1_n, g_load2_n);

    rc = run_qs(&kap);
    if (rc != 0) {
        prototype_finalize();
        return rc;
    }
    o->qs_ok = 1;
    o->kappa = kap;
    o->kap_ratio = fabs(kap) / (fabs(o->kappa_EB) + 1e-30);
    o->EI_eff = fabs(M_APP) / (fabs(kap) + 1e-30);
    o->EI_ratio = o->EI_eff / EI_cont();
    o->mid_uz = mid_uz();
    bond_fs_mb(&o->sum_fs, &o->sum_mb);
    o->fs_over_mb = o->sum_fs / (o->sum_mb + 1e-30);
    bond_pe_fs_mb(&o->pe_fs, &o->pe_mb);
    o->pe_fs_over_mb = o->pe_fs / (o->pe_mb + 1e-30);

    printf("[PureBend] %s kappa=%.4e k/kEB=%.3f EI_eff/EI=%.2f "
           "Fs/Mb=%.2f peFs/peMb=%.2f uz_mid=%.3e\n",
           o->name, o->kappa, o->kap_ratio, o->EI_ratio,
           o->fs_over_mb, o->pe_fs_over_mb, o->mid_uz);

    prototype_finalize();
    free_x0();
    return 0;
}

int main(void)
{
    CaseOut cases[2];
    int i;
    FILE *fp;
    char path[512];

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    printf("[PureBend] P/F QS; PARALLEL_MIN v0.1; compare tip QS=%.2f\n",
           TIP_QS_REF);

    for (i = 0; i < 2; ++i) {
        if (run_case(i, &cases[i]) != 0) {
            printf("[PureBend] case %d failed\n", i);
            return 2 + i;
        }
    }

    snprintf(path, sizeof(path), "%s/report/purebend.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "case,M_nom,kappa,kappa_EB,kappa_over_EB,EI_eff,EI_eff_over_EI,"
                    "sum_abs_fs,sum_abs_mb,fs_over_mb,"
                    "pe_fs,pe_mb,pe_fs_over_mb,mid_uz,tip_QS_EI_ref\n");
        for (i = 0; i < 2; ++i)
            fprintf(fp, "%s,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
                        "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e\n",
                    cases[i].name, cases[i].M_nom, cases[i].kappa,
                    cases[i].kappa_EB, cases[i].kap_ratio,
                    cases[i].EI_eff, cases[i].EI_ratio,
                    cases[i].sum_fs, cases[i].sum_mb, cases[i].fs_over_mb,
                    cases[i].pe_fs, cases[i].pe_mb, cases[i].pe_fs_over_mb,
                    cases[i].mid_uz, TIP_QS_REF);
        fclose(fp);
    }

    snprintf(path, sizeof(path), "%s/report/purebend.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "DEM pure-bend / four-point-bend QS\n");
        fprintf(fp, "PARALLEL_MIN v0.1 unchanged; sp=0.005 2x2; M_nom=%.3g\n",
                M_APP);
        fprintf(fp, "P: end +/- My, left u pinned, theta free (no cantilever tip P)\n");
        fprintf(fp, "F: 4PB supports @%.0f%%/%.0f%% L, loads @%.0f%%/%.0f%% L,"
                    " mid M=M_nom\n",
                XA_FRAC * 100, XB_FRAC * 100, X1_FRAC * 100, X2_FRAC * 100);
        fprintf(fp, "EI_eff = |M|/|kappa|; kappa from ux(z) fit dtheta/dx @0.4-0.6L\n");
        fprintf(fp, "End-force tip QS reference EI_eff/EI = %.4f\n\n", TIP_QS_REF);

        for (i = 0; i < 2; ++i) {
            fprintf(fp, "%s:\n", cases[i].name);
            fprintf(fp, "  kappa=%.6e  kappa_EB=%.6e  |k/kEB|=%.4f\n",
                    cases[i].kappa, cases[i].kappa_EB, cases[i].kap_ratio);
            fprintf(fp, "  EI_eff/EI=%.4f  (tip QS ref=%.4f)\n",
                    cases[i].EI_ratio, TIP_QS_REF);
            fprintf(fp, "  sum|Fs|/sum|Mb|=%.4f  pe_Fs/pe_Mb=%.4f\n",
                    cases[i].fs_over_mb, cases[i].pe_fs_over_mb);
            fprintf(fp, "  mid_uz=%.6e\n\n", cases[i].mid_uz);
        }

        fprintf(fp, "Verdict (Bond Law/lattice vs end-force shear lock):\n");
        {
            double rP = cases[0].EI_ratio;
            double rF = cases[1].EI_ratio;
            double rT = TIP_QS_REF;
            fprintf(fp, "  EI_eff/EI: P=%.2f  F=%.2f  tipQS=%.2f\n", rP, rF, rT);
            if (rP < 0.4 * rT && rF < 0.4 * rT)
                fprintf(fp, "  P/F much softer than tip QS => ~24x is mainly "
                            "end-force BVP discrete shear path, not Bond Law alone.\n");
            else if (rP > 0.6 * rT && rF > 0.6 * rT)
                fprintf(fp, "  P/F still near tip QS stiff => constitutive/lattice "
                            "bending path dominates even under pure M.\n");
            else
                fprintf(fp, "  Mixed: inspect Fs/Mb and kappa ratios; partial BVP "
                            "vs constitutive contribution.\n");
        }
        fclose(fp);
    }

    printf("[PureBend] wrote %s/report/purebend.txt\n", OUT_DIR);
    return 0;
}
