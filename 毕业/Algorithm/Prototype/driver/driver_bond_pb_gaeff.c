/*
 * Effective shear stiffness GA_eff diagnostic.
 * PARALLEL_MIN v0.1, sp=0.005, 2x2. Bond Law unchanged. No T10/V2/BR2.
 *
 * A) Pure transverse-shear kinematic probe -> GA_probe (frozen field, dt=0).
 * B) End-force cantilever QS -> tip; Timoshenko split delta_EB + delta_shear;
 *    invert GA_cant; bond Fs / shear strain stats vs probe.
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

#define OUT_DIR   "Result/Bond_PB_GAeff"
#define L_BEAM    1.0
#define W_BEAM    0.01
#define H_BEAM    0.01
#define E_MAT     6.0e10
#define NU_MAT    0.20
#define RHO_MAT   2000.0
#define FZ        (-1.0)
#define SPACING   0.005
#define R_SPH     (0.5 * SPACING)
#define NX 200
#define NY 2
#define NZ 2
#define DU_SH     1.0e-7

#define T_RAMP    2.0e-3
#define T_MIN     8.0e-2
#define T_END     2.5e-1
#define SAMPLE    2000
#define STEPS_CAP 4000000
#define DEM_DAMP  0.995
#define RESID_TOL 0.05
#define KE_SE_TOL 1.0e-2
#define REACT_TOL 0.05
#define TIP_RATE_TOL 1.0e-5

static double *g_x0, *g_y0, *g_z0;
static int g_fixed_n, g_tip_n;
static int g_is_fixed[4096];
static int g_is_tip[4096];

typedef struct {
    double GA_cont;
    double GA_probe;
    double GA_probe_ratio;
    double sum_fs_probe, sum_mb_probe, fs_mb_probe;
    double pe_fs_probe, pe_mb_probe, pe_fn_probe;
    double V_probe, gamma_probe;
    /* cantilever */
    double tip, tip_eb, tip_ratio;
    double delta_EB, delta_shear_cont, delta_total;
    double delta_shear_resid;
    double GA_cant_inv;
    double GA_cant_field;
    double GA_cant_ratio_vs_cont;
    double GA_cant_ratio_vs_probe;
    double sum_fs_cant, sum_mb_cant, fs_mb_cant;
    double pe_fs_cant, pe_mb_cant, pe_fn_cant;
    double gamma_mid, gamma_root, gamma_tip;
    double uz_warp_rms;
    double stiff_factor;
} DiagOut;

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

static double GA_cont(void)
{
    return E_MAT / (2.0 * (1.0 + NU_MAT)) * W_BEAM * H_BEAM;
}

static double tip_eb(void)
{
    return FZ * L_BEAM * L_BEAM * L_BEAM / (3.0 * E_MAT * I_cont());
}

static double delta_shear_cont(void)
{
    return FZ * L_BEAM / (GA_cont() + 1e-30);
}

static void free_x0(void)
{
    free(g_x0); g_x0 = 0;
    free(g_y0); g_y0 = 0;
    free(g_z0); g_z0 = 0;
}

static int capture_x0(void)
{
    int i;
    free_x0();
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

static void restore_x0(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        sphere_x[i] = g_x0[i];
        sphere_y[i] = g_y0[i];
        sphere_z[i] = g_z0[i];
        sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
        if (sphere_wx)
            sphere_wx[i] = sphere_wy[i] = sphere_wz[i] = 0.0;
    }
}

static void clear_bond_state(void)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        bond_usx[b] = bond_usy[b] = bond_usz[b] = 0.0;
        bond_thbx[b] = bond_thby[b] = bond_thbz[b] = 0.0;
        bond_tht[b] = 0.0;
    }
}

static void set_bond_state_from_field(void)
{
    int b;
    const double eps = 1e-30;
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        double dx, dy, dz, L, nx, ny, nz;
        double ux, uy, uz, un;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        if (L < eps) continue;
        nx = dx / L; ny = dy / L; nz = dz / L;
        ux = (sphere_x[a] - g_x0[a]) - (sphere_x[c] - g_x0[c]);
        uy = (sphere_y[a] - g_y0[a]) - (sphere_y[c] - g_y0[c]);
        uz = (sphere_z[a] - g_z0[a]) - (sphere_z[c] - g_z0[c]);
        un = ux * nx + uy * ny + uz * nz;
        bond_usx[b] = ux - un * nx;
        bond_usy[b] = uy - un * ny;
        bond_usz[b] = uz - un * nz;
        bond_thbx[b] = bond_thby[b] = bond_thbz[b] = 0.0;
        bond_tht[b] = 0.0;
    }
}

static void sum_tip_force(double xmax, double *Fx, double *Fy, double *Fz)
{
    int i;
    *Fx = *Fy = *Fz = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        if (fabs(g_x0[i] - xmax) > 1e-9) continue;
        *Fx += sphere_fx[i];
        *Fy += sphere_fy[i];
        *Fz += sphere_fz[i];
    }
}

static void bond_channel_sums(double *sfn, double *sfs, double *smb,
                              double *pe_fn, double *pe_fs, double *pe_mb)
{
    int b;
    *sfn = *sfs = *smb = 0.0;
    *pe_fn = *pe_fs = *pe_mb = 0.0;
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        double dx, dy, dz, L, un, us2, thb2, efn, efs, emb;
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
        efn = 0.5 * bond_pb_kn[b] * bond_A[b] * un * un;
        efs = 0.5 * bond_pb_ks[b] * bond_A[b] * us2;
        emb = 0.5 * bond_pb_kn[b] * bond_I[b] * thb2;
        *sfn += fabs(bond_fn[b]);
        *sfs += fabs(bond_fs[b]);
        *smb += fabs(bond_mb[b]);
        *pe_fn += efn;
        *pe_fs += efs;
        *pe_mb += emb;
    }
}

static void apply_shear_field(double du)
{
    int i;
    double xmin = g_x0[0], xmax = g_x0[0];
    for (i = 1; i < sphere_num; ++i) {
        if (g_x0[i] < xmin) xmin = g_x0[i];
        if (g_x0[i] > xmax) xmax = g_x0[i];
    }
    restore_x0();
    clear_bond_state();
    for (i = 0; i < sphere_num; ++i) {
        double s = (g_x0[i] - xmin) / L_BEAM;
        if (s < 0.0) s = 0.0;
        if (s > 1.0) s = 1.0;
        sphere_x[i] = g_x0[i];
        sphere_y[i] = g_y0[i];
        sphere_z[i] = g_z0[i] + s * du;
    }
    set_bond_state_from_field();
}

/* gamma = d(ux)/dx from ux(z) fit ux = a + gamma*z at station xstat */
static int fit_gamma_at_x(double xstat, double *gamma_out, double *rms_out)
{
    int i, n = 0;
    double s1 = 0, sz = 0, su = 0, szz = 0, szu = 0;
    double det, a, g, rms = 0.0;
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
    if (n < 2) {
        *gamma_out = *rms_out = 0.0;
        return -1;
    }
    det = s1 * szz - sz * sz;
    if (fabs(det) < 1e-30) {
        *gamma_out = *rms_out = 0.0;
        return -1;
    }
    a = (su * szz - sz * szu) / det;
    g = (s1 * szu - sz * su) / det;
    for (i = 0; i < sphere_num; ++i) {
        double z, ux, e;
        if (fabs(g_x0[i] - xstat) > 0.6 * SPACING) continue;
        z = g_z0[i];
        ux = sphere_x[i] - g_x0[i];
        e = ux - (a + g * z);
        rms += e * e;
    }
    *gamma_out = g;
    *rms_out = sqrt(rms / (double)n);
    (void)a;
    return 0;
}

static double uz_warp_rms_mid(void)
{
    int i, n = 0;
    double xmin = g_x0[0], xmax = g_x0[0];
    double xmid, uz_mean = 0.0, rms = 0.0;
    for (i = 1; i < sphere_num; ++i) {
        if (g_x0[i] < xmin) xmin = g_x0[i];
        if (g_x0[i] > xmax) xmax = g_x0[i];
    }
    xmid = 0.5 * (xmin + xmax);
    for (i = 0; i < sphere_num; ++i) {
        if (fabs(g_x0[i] - xmid) > 0.6 * SPACING) continue;
        uz_mean += sphere_z[i] - g_z0[i];
        n++;
    }
    if (n <= 0) return 0.0;
    uz_mean /= (double)n;
    for (i = 0; i < sphere_num; ++i) {
        double e;
        if (fabs(g_x0[i] - xmid) > 0.6 * SPACING) continue;
        e = (sphere_z[i] - g_z0[i]) - uz_mean;
        rms += e * e;
    }
    return sqrt(rms / (double)n);
}

static int setup_mesh(void)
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
        sphere_motion_mode[i] = MOTION_FREE;
        if (sphere_wx) {
            sphere_wx[i] = sphere_wy[i] = sphere_wz[i] = 0.0;
            sphere_tx[i] = sphere_ty[i] = sphere_tz[i] = 0.0;
            sphere_inertia[i] = 0.4 * mass * R_SPH * R_SPH;
        }
    }
    if (capture_x0() != 0) return -2;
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

static void mark_cant_bc(void)
{
    int i;
    double xmin = 1e30, xmax = -1e30;
    g_fixed_n = g_tip_n = 0;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_x[i] < xmin) xmin = sphere_x[i];
        if (sphere_x[i] > xmax) xmax = sphere_x[i];
        g_is_fixed[i] = g_is_tip[i] = 0;
    }
    for (i = 0; i < sphere_num; ++i) {
        if (fabs(sphere_x[i] - xmin) < 1e-9) {
            g_is_fixed[i] = 1;
            sphere_motion_mode[i] = MOTION_UNSET;
            g_fixed_n++;
        } else if (fabs(sphere_x[i] - xmax) < 1e-9) {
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
        pe += 0.5 * bond_pb_kn[b] * bond_I[b] * thb2;
        pe += 0.5 * bond_pb_ks[b] * bond_J[b] * bond_tht[b] * bond_tht[b];
    }
    return pe;
}

static double static_resid(double Fnow)
{
    int i;
    double rmax = 0.0, rm, fref = fabs(Fnow) + 1e-30;
    for (i = 0; i < sphere_num; ++i) {
        if (g_is_fixed[i] || g_is_tip[i]) continue;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        rm = sqrt(sphere_fx[i] * sphere_fx[i] + sphere_fy[i] * sphere_fy[i] +
                  sphere_fz[i] * sphere_fz[i]) / fref;
        if (rm > rmax) rmax = rm;
    }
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
    double kn = bond_kn[0];
    double m = mass_rho();
    double dt = 0.1 * sqrt(m / (kn + 1e-30));
    if (dt > 5.0e-7) dt = 5.0e-7;
    if (dt < 1.0e-8) dt = 1.0e-8;
    return dt;
}

static int run_probe_shear(DiagOut *o)
{
    int i;
    double xmax, xmin, Fx, Fy, Fz, rms;
    o->GA_cont = GA_cont();
    xmin = xmax = g_x0[0];
    for (i = 1; i < sphere_num; ++i) {
        if (g_x0[i] > xmax) xmax = g_x0[i];
        if (g_x0[i] < xmin) xmin = g_x0[i];
    }
    apply_shear_field(DU_SH);
    sphere_clear_force();
    proto_dt = 0.0;
    bond_compute_force_parallel();
    sum_tip_force(xmax, &Fx, &Fy, &Fz);
    o->V_probe = -Fz;
    o->GA_probe = (-Fz) * L_BEAM / DU_SH;
    o->GA_probe_ratio = o->GA_probe / (o->GA_cont + 1e-30);
    fit_gamma_at_x(0.5 * (xmin + xmax), &o->gamma_probe, &rms);
    {
        double sfn;
        bond_channel_sums(&sfn, &o->sum_fs_probe, &o->sum_mb_probe,
                          &o->pe_fn_probe, &o->pe_fs_probe, &o->pe_mb_probe);
        (void)sfn;
    }
    o->fs_mb_probe = o->sum_fs_probe / (o->sum_mb_probe + 1e-30);
    printf("[GAeff] probe GA=%.4e GA/GA_c=%.4f Fs/Mb=%.2f peFs/peMb=%.3f\n",
           o->GA_probe, o->GA_probe_ratio, o->fs_mb_probe,
           o->pe_fs_probe / (o->pe_mb_probe + 1e-30));
    return 0;
}

static int run_cantilever_qs(double *tip_out)
{
    int step, settle = 0;
    double dt, Fnow, ke, se, kese, resid, tip_prev = 0.0, tip_now, Rz, react_err;
    double tip_eb_abs = fabs(tip_eb()) + 1e-30;
    mark_cant_bc();
    dt = compute_dt();
    proto_dt = dt;
    proto_time = 0.0;
    for (step = 0; step <= STEPS_CAP; ++step) {
        Fnow = (proto_time < T_RAMP) ? FZ * (proto_time / T_RAMP) : FZ;
        sphere_clear_force();
        pp_apply_interaction_law();
        apply_tip_load(Fnow);
        dem_step();
        pin_fixed();
        dem_damp();
        if (step % SAMPLE == 0) {
            tip_now = tip_uz();
            ke = kinetic();
            se = bond_pe();
            kese = (se > 0.0) ? ke / se : 0.0;
            sphere_clear_force();
            pp_apply_interaction_law();
            apply_tip_load(Fnow);
            resid = static_resid(Fnow);
            fixed_Rz(&Rz);
            react_err = fabs(Rz - (-Fnow)) / (fabs(Fnow) + 1e-30);
            if (step % (SAMPLE * 10) == 0)
                printf("[GAeff] cant step=%d tip=%.4e resid=%.3e react=%.3e\n",
                       step, tip_now, resid, react_err);
            if (proto_time >= T_MIN && se > 0.0 && resid < RESID_TOL &&
                kese < KE_SE_TOL && react_err < REACT_TOL &&
                fabs(tip_now - tip_prev) / tip_eb_abs < TIP_RATE_TOL)
                settle++;
            else
                settle = 0;
            tip_prev = tip_now;
            if (settle >= 5) break;
        }
        proto_time += dt;
        if (proto_time > T_END) break;
        if (!isfinite(tip_uz())) return -5;
    }
    *tip_out = tip_uz();
    return 0;
}

static void analyze_cantilever(double tip, DiagOut *o)
{
    int i;
    double xmin = g_x0[0], xmax = g_x0[0], xmid, rms;
    double P = FZ;
    o->tip = tip;
    o->tip_eb = tip_eb();
    o->tip_ratio = fabs(o->tip_eb) / (fabs(tip) + 1e-30);
    o->delta_total = tip;
    o->delta_EB = o->tip_eb;
    o->delta_shear_cont = delta_shear_cont();
    o->delta_shear_resid = tip - o->tip_eb - o->delta_shear_cont;
    o->stiff_factor = o->tip_ratio;

    /* Timoshenko inversion with continuum EI: delta = delta_EB + P*L/(GA_eff)
     * => GA_eff = P*L / (delta - delta_EB) when denominator < 0 (downward). */
    {
        double denom = tip - o->tip_eb;
        if (denom < -1e-15)
            o->GA_cant_inv = fabs(P) * L_BEAM / fabs(denom);
        else
            o->GA_cant_inv = 1.0e30; /* stiff: no extra shear flexibility */
    }

    for (i = 1; i < sphere_num; ++i) {
        if (g_x0[i] < xmin) xmin = g_x0[i];
        if (g_x0[i] > xmax) xmax = g_x0[i];
    }
    xmid = 0.5 * (xmin + xmax);
    fit_gamma_at_x(xmin, &o->gamma_root, &rms);
    fit_gamma_at_x(xmid, &o->gamma_mid, &rms);
    fit_gamma_at_x(xmax, &o->gamma_tip, &rms);
    o->uz_warp_rms = uz_warp_rms_mid();

    /* Field GA at mid: V ~ P, gamma from ux(z); GA = V/gamma (sign convention) */
    if (fabs(o->gamma_mid) > 1e-20)
        o->GA_cant_field = fabs(P) / fabs(o->gamma_mid);
    else
        o->GA_cant_field = 1.0e30;

    o->GA_cant_ratio_vs_cont = o->GA_cant_field / (o->GA_cont + 1e-30);
    o->GA_cant_ratio_vs_probe = o->GA_cant_field / (o->GA_probe + 1e-30);

    sphere_clear_force();
    proto_dt = 0.0;
    bond_compute_force_parallel();
    {
        double pfn;
        bond_channel_sums(&pfn, &o->sum_fs_cant, &o->sum_mb_cant,
                          &o->pe_fn_cant, &o->pe_fs_cant, &o->pe_mb_cant);
        (void)pfn;
    }
    o->fs_mb_cant = o->sum_fs_cant / (o->sum_mb_cant + 1e-30);
}

static void write_curve(const DiagOut *o)
{
    char path[512];
    FILE *fp;
    int i, b;
    double xmin = g_x0[0], xmax = g_x0[0];
    for (i = 1; i < sphere_num; ++i) {
        if (g_x0[i] < xmin) xmin = g_x0[i];
        if (g_x0[i] > xmax) xmax = g_x0[i];
    }
    snprintf(path, sizeof(path), "%s/curve/gamma_along_x.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        double x, g, rms;
        fprintf(fp, "x,gamma_fit,rms,GA_field=V/gamma\n");
        for (x = xmin; x <= xmax + 0.25 * SPACING; x += 0.05 * L_BEAM) {
            if (fit_gamma_at_x(x, &g, &rms) == 0)
                fprintf(fp, "%.16e,%.16e,%.16e,%.16e\n",
                        x - xmin, g, rms,
                        (fabs(g) > 1e-20) ? fabs(FZ) / fabs(g) : 0.0);
        }
        fclose(fp);
    }
    snprintf(path, sizeof(path), "%s/curve/bond_fs_along_x.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "bond,x_mid,fn,fs,mb,us_mag\n");
        for (b = 0; b < bond_num; ++b) {
            int a, c;
            double xm, us2;
            if (bond_active[b] != BOND_ACTIVE) continue;
            a = bond_sphereA[b];
            c = bond_sphereB[b];
            xm = 0.5 * (g_x0[a] + g_x0[c]);
            us2 = bond_usx[b] * bond_usx[b] + bond_usy[b] * bond_usy[b] +
                  bond_usz[b] * bond_usz[b];
            fprintf(fp, "%d,%.16e,%.16e,%.16e,%.16e,%.16e\n",
                    b, xm - xmin, bond_fn[b], bond_fs[b], bond_mb[b],
                    sqrt(us2));
        }
        fclose(fp);
    }
    (void)o;
}

static void write_report(const DiagOut *o)
{
    char path[512];
    FILE *fp;
    snprintf(path, sizeof(path), "%s/report/gaeff.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (!fp) return;

    fprintf(fp, "DEM effective shear stiffness GA_eff diagnostic\n");
    fprintf(fp, "PARALLEL_MIN v0.1 unchanged; sp=0.005 2x2; P=%.3g\n\n", FZ);

    fprintf(fp, "Continuum: GA_c=E*W*H/(2(1+nu))=%.6e\n", o->GA_cont);
    fprintf(fp, "Continuum Timoshenko delta_shear=P*L/GA_c=%.6e (negligible vs EB)\n",
            o->delta_shear_cont);
    fprintf(fp, "Continuum delta_EB=%.6e\n\n", o->delta_EB);

    fprintf(fp, "A) Pure transverse-shear probe (uz=s*DU_SH, DU=%.1e):\n", DU_SH);
    fprintf(fp, "  GA_probe=%.6e  GA_probe/GA_c=%.4f\n",
            o->GA_probe, o->GA_probe_ratio);
    fprintf(fp, "  V_probe=%.6e  gamma_probe=%.6e\n",
            o->V_probe, o->gamma_probe);
    fprintf(fp, "  sum|Fs|/sum|Mb|=%.4f  pe_Fs/pe_Mb=%.4f\n\n",
            o->fs_mb_probe, o->pe_fs_probe / (o->pe_mb_probe + 1e-30));

    fprintf(fp, "B) End-force cantilever QS:\n");
    fprintf(fp, "  tip=%.6e  tip_EB=%.6e  |tip_EB/tip|=%.4f\n",
            o->tip, o->tip_eb, o->tip_ratio);
    fprintf(fp, "  delta_total=%.6e  delta_EB=%.6e  delta_shear_cont=%.6e\n",
            o->delta_total, o->delta_EB, o->delta_shear_cont);
    fprintf(fp, "  delta_shear_resid=delta-(delta_EB+delta_s_cont)=%.6e\n",
            o->delta_shear_resid);
    fprintf(fp, "  Timoshenko GA_inv=P*L/(delta-delta_EB): %.6e  (GA_c/GA_inv=%.4e)\n",
            o->GA_cant_inv,
            (o->GA_cant_inv > 1e20) ? 0.0 : (o->GA_cont / o->GA_cant_inv));
    fprintf(fp, "  Field mid gamma=%.6e  GA_field=V/gamma=%.6e\n",
            o->gamma_mid, o->GA_cant_field);
    fprintf(fp, "  GA_field/GA_c=%.4f  GA_field/GA_probe=%.4f\n",
            o->GA_cant_ratio_vs_cont, o->GA_cant_ratio_vs_probe);
    fprintf(fp, "  gamma root/mid/tip: %.3e / %.3e / %.3e\n",
            o->gamma_root, o->gamma_mid, o->gamma_tip);
    fprintf(fp, "  uz_warp_rms(mid)=%.6e\n", o->uz_warp_rms);
    fprintf(fp, "  sum|Fs|/sum|Mb|=%.4f  pe_Fs/pe_Mb=%.4f\n\n",
            o->fs_mb_cant, o->pe_fs_cant / (o->pe_mb_cant + 1e-30));

    fprintf(fp, "Comparison / verdict on 23.7x vs discrete shear stiffness:\n");
    fprintf(fp, "  stiff_factor |tip_EB/tip|=%.4f\n", o->stiff_factor);
    fprintf(fp, "  probe GA/GA_c=%.4f (pure shear ~continuum-soft)\n", o->GA_probe_ratio);
    fprintf(fp, "  cantilever GA_field/GA_probe=%.4f\n", o->GA_cant_ratio_vs_probe);
    fprintf(fp, "  cantilever Fs/Mb=%.1f vs probe Fs/Mb=%.1f\n",
            o->fs_mb_cant, o->fs_mb_probe);

    if (o->GA_cant_ratio_vs_probe > 5.0 && o->fs_mb_cant > 10.0)
        fprintf(fp, "  Cantilever path shows much higher field GA_eff and Fs>>Mb "
                    "=> end-load BVP activates anomalously stiff discrete shear "
                    "network (consistent with ~24x not from pure-shear probe GA).\n");
    else if (o->GA_cant_inv > 1.0e20)
        fprintf(fp, "  Timoshenko split: beam stiffer than EB-only; cannot assign "
                    "extra flexibility to shear — excess stiffness is non-Timoshenko "
                    "shear compliance (locked lattice bending/shear path).\n");
    else if (fabs(o->GA_cant_ratio_vs_probe - 1.0) < 0.3)
        fprintf(fp, "  Field GA similar to probe; 23.7x likely not from GA mismatch alone.\n");
    else
        fprintf(fp, "  Mixed; see GA ratios and Fs channel totals.\n");

    fclose(fp);

    snprintf(path, sizeof(path), "%s/report/gaeff.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "quantity,value\n");
        fprintf(fp, "GA_cont,%.16e\n", o->GA_cont);
        fprintf(fp, "GA_probe,%.16e\n", o->GA_probe);
        fprintf(fp, "GA_probe_over_GA_cont,%.16e\n", o->GA_probe_ratio);
        fprintf(fp, "tip,%.16e\n", o->tip);
        fprintf(fp, "tip_EB,%.16e\n", o->tip_eb);
        fprintf(fp, "tip_EB_over_tip,%.16e\n", o->tip_ratio);
        fprintf(fp, "delta_shear_cont,%.16e\n", o->delta_shear_cont);
        fprintf(fp, "delta_shear_resid,%.16e\n", o->delta_shear_resid);
        fprintf(fp, "GA_cant_inv,%.16e\n", o->GA_cant_inv);
        fprintf(fp, "GA_cant_field,%.16e\n", o->GA_cant_field);
        fprintf(fp, "GA_field_over_GA_probe,%.16e\n", o->GA_cant_ratio_vs_probe);
        fprintf(fp, "gamma_mid,%.16e\n", o->gamma_mid);
        fprintf(fp, "fs_mb_cant,%.16e\n", o->fs_mb_cant);
        fprintf(fp, "fs_mb_probe,%.16e\n", o->fs_mb_probe);
        fprintf(fp, "pe_fs_cant,%.16e\n", o->pe_fs_cant);
        fprintf(fp, "pe_mb_cant,%.16e\n", o->pe_mb_cant);
        fclose(fp);
    }
}

int main(void)
{
    DiagOut o;
    double tip;
    int rc;

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    memset(&o, 0, sizeof(o));

    if (prototype_initialize(16, 16, 4096, 16384) != 0) return 1;
    rc = setup_mesh();
    if (rc != 0) {
        printf("[GAeff] setup fail rc=%d\n", rc);
        prototype_finalize();
        return 2;
    }

    printf("[GAeff] === pure shear probe ===\n");
    run_probe_shear(&o);

    printf("[GAeff] === cantilever QS ===\n");
    rc = run_cantilever_qs(&tip);
    if (rc != 0) {
        printf("[GAeff] cantilever fail rc=%d\n", rc);
        prototype_finalize();
        free_x0();
        return 3;
    }
    analyze_cantilever(tip, &o);
    printf("[GAeff] tip=%.4e ratio=%.2f GA_field/GA_probe=%.2f Fs/Mb=%.1f\n",
           o.tip, o.tip_ratio, o.GA_cant_ratio_vs_probe, o.fs_mb_cant);

    write_curve(&o);
    write_report(&o);

    prototype_finalize();
    free_x0();
    printf("[GAeff] wrote %s/report/gaeff.txt\n", OUT_DIR);
    return 0;
}
