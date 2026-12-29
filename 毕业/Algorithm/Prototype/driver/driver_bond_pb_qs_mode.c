/*
 * PARALLEL_MIN cantilever QS deformation vs EB (diagnostic).
 * sp=0.005 2x2 P=-1; formal law unchanged.
 * Accumulate particle thy += wy*dt during QS.
 * Compare ux,uz,thy to EB; Fs/Mb/Fn and M(x) along beam.
 * No T10/V2/BR2. No param retune.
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

#define OUT_DIR   "Result/Bond_PB_QS_Mode"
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
#define NBIN      40

static double *g_x0, *g_y0, *g_z0, *g_thy;
static int g_fixed_n, g_tip_n;
static int g_is_fixed[4096];
static int g_is_tip[4096];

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

static double tip_eb(void)
{
    return FZ * L_BEAM * L_BEAM * L_BEAM / (3.0 * E_MAT * I_cont());
}

static double uz_eb(double x)
{
    if (x < 0.0) x = 0.0;
    if (x > L_BEAM) x = L_BEAM;
    return FZ * x * x * (3.0 * L_BEAM - x) / (6.0 * E_MAT * I_cont());
}

static double thy_eb(double x)
{
    if (x < 0.0) x = 0.0;
    if (x > L_BEAM) x = L_BEAM;
    return FZ * x * (2.0 * L_BEAM - x) / (2.0 * E_MAT * I_cont());
}

static double ux_eb(double x, double z)
{
    return thy_eb(x) * z; /* consistent Kirchhoff: ux = theta_y * z */
}

static double M_theory(double x)
{
    /* tip load FZ at x=L; section moment ~ FZ*(L-x) */
    if (x < 0.0) x = 0.0;
    if (x > L_BEAM) x = L_BEAM;
    return FZ * (L_BEAM - x);
}

static void capture_x0(void)
{
    int i;
    free(g_x0); free(g_y0); free(g_z0); free(g_thy);
    g_x0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_thy = (double *)calloc((size_t)sphere_num, sizeof(double));
    for (i = 0; i < sphere_num; ++i) {
        g_x0[i] = sphere_x[i];
        g_y0[i] = sphere_y[i];
        g_z0[i] = sphere_z[i];
    }
}

static void mark_bc(void)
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
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        if (g_is_tip[i]) continue;
        rm = sqrt(sphere_fx[i] * sphere_fx[i] + sphere_fy[i] * sphere_fy[i] +
                  sphere_fz[i] * sphere_fz[i]) / fref;
        if (rm > rmax) rmax = rm;
    }
    return rmax;
}

static void fixed_reaction(double *Rx, double *Ry, double *Rz)
{
    int i;
    *Rx = *Ry = *Rz = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        if (!g_is_fixed[i]) continue;
        *Rx += sphere_fx[i];
        *Ry += sphere_fy[i];
        *Rz += sphere_fz[i];
    }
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
    capture_x0();
    mark_bc();
    proto_bond_policy = BOND_POLICY_DISTANCE;
    proto_bond_rcut = SPACING * 1.01;
    proto_sphere_radius = R_SPH;
    proto_bond_mech_law = BOND_MECH_PARALLEL_MIN;
    proto_pp_interaction_law = PP_LAW_BOND_LED;
    proto_pb_enable_fn = proto_pb_enable_fs = 1;
    proto_pb_enable_mb = proto_pb_enable_mt = 1;
    proto_pb_bending_scale = 1.0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) return -2;
    if (bond_pb_calibrate_all(E_MAT, NU_MAT) != 0) return -3;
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

static int run_qs(double *tip_out)
{
    int step, settle = 0;
    double dt, Fnow, ke, se, kese, resid, tip_prev = 0.0, tip_now;
    double Rx, Ry, Rz, react_err;
    double tip_eb_abs = fabs(tip_eb()) + 1e-30;
    dt = compute_dt();
    proto_dt = dt;
    proto_time = 0.0;
    printf("[QSMode] QS dt=%.3e n_sph=%d n_bond=%d\n", dt, sphere_num, bond_num);

    for (step = 0; step <= STEPS_CAP; ++step) {
        Fnow = (proto_time < T_RAMP) ? FZ * (proto_time / T_RAMP) : FZ;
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
            resid = static_resid(Fnow);
            sphere_clear_force();
            pp_apply_interaction_law();
            apply_tip_load(Fnow);
            fixed_reaction(&Rx, &Ry, &Rz);
            react_err = fabs(Rz - (-Fnow)) / (fabs(Fnow) + 1e-30);
            if (step % (SAMPLE * 10) == 0)
                printf("[QSMode] step=%d t=%.3e tip=%.4e resid=%.3e\n",
                       step, proto_time, tip_now, resid);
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

/* Moment about (x_cut,0,0) of bond-only forces on particles with x0 > x_cut */
static double M_right_bonds(double x_cut)
{
    int i;
    double My = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        if (g_x0[i] <= x_cut) continue;
        My += -(sphere_z[i]) * sphere_fx[i]
            + (g_x0[i] - x_cut) * sphere_fz[i];
        if (sphere_ty) My += sphere_ty[i];
    }
    return My;
}

static void write_diagnostics(double tip)
{
    char path[512];
    FILE *fp;
    int i, b, k;
    double xmin, xmax, dxbin;
    double rms_uz = 0, rms_ux = 0, rms_th = 0;
    double max_uz_eb = 0, max_ux_eb = 0, max_th_eb = 0;
    double sum_uz = 0, sum_ux = 0, sum_th = 0;
    int n_free = 0;
    double tip_ratio;
    double bin_fn[NBIN], bin_fs[NBIN], bin_mb[NBIN], bin_n[NBIN];
    double bin_uz[NBIN], bin_uz_eb[NBIN], bin_ux[NBIN], bin_th[NBIN];
    double bin_nu[NBIN], bin_M[NBIN], bin_Mt[NBIN];
    double shear_proxy = 0.0, bend_proxy = 0.0;

    xmin = xmax = g_x0[0];
    for (i = 1; i < sphere_num; ++i) {
        if (g_x0[i] < xmin) xmin = g_x0[i];
        if (g_x0[i] > xmax) xmax = g_x0[i];
    }
    dxbin = (xmax - xmin) / (double)NBIN;
    if (dxbin < 1e-12) dxbin = SPACING;
    for (k = 0; k < NBIN; ++k) {
        bin_fn[k] = bin_fs[k] = bin_mb[k] = bin_n[k] = 0.0;
        bin_uz[k] = bin_uz_eb[k] = bin_ux[k] = bin_th[k] = 0.0;
        bin_nu[k] = bin_M[k] = bin_Mt[k] = 0.0;
    }

    /* sphere field dump */
    snprintf(path, sizeof(path), "%s/report/sphere_vs_eb.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "id,x0,y0,z0,ux,uz,thy,ux_eb,uz_eb,thy_eb,"
                    "err_ux,err_uz,err_thy,ux_over_z\n");
        for (i = 0; i < sphere_num; ++i) {
            double x = g_x0[i] - xmin;
            double z = g_z0[i];
            double ux = sphere_x[i] - g_x0[i];
            double uz = sphere_z[i] - g_z0[i];
            double th = g_thy[i];
            double uxe = ux_eb(x, z);
            double uze = uz_eb(x);
            double the = thy_eb(x);
            double eux = ux - uxe, euz = uz - uze, eth = th - the;
            fprintf(fp,
                    "%d,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e\n",
                    i, g_x0[i], g_y0[i], g_z0[i], ux, uz, th,
                    uxe, uze, the, eux, euz, eth,
                    (fabs(z) > 1e-12) ? (ux / z) : 0.0);
            if (!g_is_fixed[i]) {
                rms_uz += euz * euz;
                rms_ux += eux * eux;
                rms_th += eth * eth;
                sum_uz += fabs(uze);
                sum_ux += fabs(uxe);
                sum_th += fabs(the);
                if (fabs(uze) > max_uz_eb) max_uz_eb = fabs(uze);
                if (fabs(uxe) > max_ux_eb) max_ux_eb = fabs(uxe);
                if (fabs(the) > max_th_eb) max_th_eb = fabs(the);
                n_free++;
                k = (int)((g_x0[i] - xmin) / dxbin);
                if (k < 0) k = 0;
                if (k >= NBIN) k = NBIN - 1;
                bin_uz[k] += uz;
                bin_uz_eb[k] += uze;
                bin_ux[k] += ux;
                bin_th[k] += th;
                bin_nu[k] += 1.0;
            }
        }
        fclose(fp);
    }
    if (n_free > 0) {
        rms_uz = sqrt(rms_uz / n_free);
        rms_ux = sqrt(rms_ux / n_free);
        rms_th = sqrt(rms_th / n_free);
    }

    /* bond forces along x (midpoint) */
    sphere_clear_force();
    proto_dt = 0.0;
    bond_compute_force_parallel();
    snprintf(path, sizeof(path), "%s/report/bond_along_x.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "bond,x_mid,fn,fs,mb,mt\n");
        for (b = 0; b < bond_num; ++b) {
            int a, c;
            double xm;
            if (bond_active[b] != BOND_ACTIVE) continue;
            a = bond_sphereA[b];
            c = bond_sphereB[b];
            xm = 0.5 * (g_x0[a] + g_x0[c]);
            fprintf(fp, "%d,%.16e,%.16e,%.16e,%.16e,%.16e\n",
                    b, xm, bond_fn[b], bond_fs[b], bond_mb[b], bond_mt[b]);
            k = (int)((xm - xmin) / dxbin);
            if (k < 0) k = 0;
            if (k >= NBIN) k = NBIN - 1;
            bin_fn[k] += fabs(bond_fn[b]);
            bin_fs[k] += fabs(bond_fs[b]);
            bin_mb[k] += fabs(bond_mb[b]);
            bin_n[k] += 1.0;
            bend_proxy += fabs(bond_mb[b]);
            shear_proxy += fabs(bond_fs[b]);
        }
        fclose(fp);
    }

    /* M(x) from bond forces on right of cut (no tip load in this eval) */
    snprintf(path, sizeof(path), "%s/curve/M_x.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "x,M_dem_bonds_right,M_theory_P_Lmx,ratio\n");
        for (k = 0; k < NBIN; ++k) {
            double xcut = xmin + (k + 0.5) * dxbin;
            double x_rel = xcut - xmin;
            double Md, Mt, rat;
            sphere_clear_force();
            bond_compute_force_parallel();
            Md = M_right_bonds(xcut);
            Mt = M_theory(x_rel);
            /* bonds-only moment on right should balance -M_theory if tip were
             * the only external; with FZ<0, M_theory<0, expect Md ~ -Mt? 
             * Tip downward: M_theory=FZ*(L-x)<0. Right subsystem needs upward
             * shear from left; bond forces on right ~ opposite of cut traction.
             * Compare |Md| to |Mt|. */
            rat = (fabs(Mt) > 1e-30) ? (Md / Mt) : 0.0;
            bin_M[k] = Md;
            bin_Mt[k] = Mt;
            fprintf(fp, "%.16e,%.16e,%.16e,%.16e\n", x_rel, Md, Mt, rat);
        }
        fclose(fp);
    }

    snprintf(path, sizeof(path), "%s/curve/field_along_x.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "x,uz_mean,uz_eb,ux_mean,thy_mean,thy_eb,"
                    "mean_abs_fn,mean_abs_fs,mean_abs_mb\n");
        for (k = 0; k < NBIN; ++k) {
            double x = xmin + (k + 0.5) * dxbin - xmin;
            double nn = bin_nu[k] + 1e-30;
            double nb = bin_n[k] + 1e-30;
            fprintf(fp, "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e\n",
                    x,
                    bin_uz[k] / nn, bin_uz_eb[k] / nn,
                    bin_ux[k] / nn,
                    bin_th[k] / nn, thy_eb(x),
                    bin_fn[k] / nb, bin_fs[k] / nb, bin_mb[k] / nb);
        }
        fclose(fp);
    }

    tip_ratio = fabs(tip_eb()) / (fabs(tip) + 1e-30);

    /* section warping / shear proxy: for each x-bin, std of uz across z */
    {
        double warp_rms = 0.0;
        int nwarp = 0;
        for (k = 0; k < NBIN; ++k) {
            double mean = 0.0, var = 0.0;
            int cnt = 0, j;
            double xlo = xmin + k * dxbin;
            double xhi = xlo + dxbin;
            for (j = 0; j < sphere_num; ++j) {
                if (g_x0[j] < xlo || g_x0[j] >= xhi) continue;
                if (g_is_fixed[j]) continue;
                mean += sphere_z[j] - g_z0[j];
                cnt++;
            }
            if (cnt < 2) continue;
            mean /= (double)cnt;
            for (j = 0; j < sphere_num; ++j) {
                double uz;
                if (g_x0[j] < xlo || g_x0[j] >= xhi) continue;
                if (g_is_fixed[j]) continue;
                uz = sphere_z[j] - g_z0[j];
                var += (uz - mean) * (uz - mean);
            }
            var = sqrt(var / (double)cnt);
            warp_rms += var;
            nwarp++;
        }
        if (nwarp > 0) warp_rms /= (double)nwarp;

        snprintf(path, sizeof(path), "%s/report/qs_mode.txt", OUT_DIR);
        fp = fopen(path, "w");
        if (fp) {
            fprintf(fp, "PARALLEL_MIN QS mode vs EB (law unchanged)\n");
            fprintf(fp, "sp=0.005 2x2 P=-1; thy integrated from wy*dt\n\n");
            fprintf(fp, "tip_DEM=%.6e tip_EB=%.6e |tip_EB/tip|=%.4f\n\n",
                    tip, tip_eb(), tip_ratio);
            fprintf(fp, "Field RMS error vs EB (free spheres):\n");
            fprintf(fp, "  RMS(uz-uz_EB)=%.6e  / max|uz_EB|=%.4f\n",
                    rms_uz, rms_uz / (max_uz_eb + 1e-30));
            fprintf(fp, "  RMS(ux-ux_EB)=%.6e  / max|ux_EB|=%.4f\n",
                    rms_ux, rms_ux / (max_ux_eb + 1e-30));
            fprintf(fp, "  RMS(thy-thy_EB)=%.6e / max|thy_EB|=%.4f\n",
                    rms_th, rms_th / (max_th_eb + 1e-30));
            fprintf(fp, "  mean|uz| scale: DEM tip small => uz_EB not matched in amp\n");
            fprintf(fp, "\nBond channel totals (sum | | over bonds):\n");
            fprintf(fp, "  sum|Fs|=%.6e  sum|Mb|=%.6e  sum|Fs|/sum|Mb|=%.4f\n",
                    shear_proxy, bend_proxy,
                    shear_proxy / (bend_proxy + 1e-30));
            fprintf(fp, "  section uz scatter (warp proxy RMS)=%.6e\n", warp_rms);
            fprintf(fp, "\nVerdict:\n");
            if (tip_ratio > 10.0 && shear_proxy > 5.0 * bend_proxy)
                fprintf(fp, "  SHEAR/LATTICE-dominated: tip<<EB and Fs>>Mb.\n");
            else if (tip_ratio > 10.0)
                fprintf(fp, "  Stiff vs EB; check ux/thy shape vs EB (lattice/shear likely).\n");
            else if (rms_uz / (max_uz_eb + 1e-30) < 0.2)
                fprintf(fp, "  Bending-like: uz close to EB shape/amplitude.\n");
            else
                fprintf(fp, "  Mixed: see curve/field_along_x.csv and sphere_vs_eb.csv.\n");
            fprintf(fp, "Note: compare uz shape after scaling tip to tip_EB if needed.\n");
            fclose(fp);
        }
    }

    /* scaled shape error: scale DEM uz so tip matches tip_EB */
    {
        double s = (fabs(tip) > 1e-30) ? (tip_eb() / tip) : 1.0;
        double rms_shape = 0.0;
        int n = 0;
        for (i = 0; i < sphere_num; ++i) {
            double x, uz, uze, e;
            if (g_is_fixed[i]) continue;
            x = g_x0[i] - xmin;
            uz = (sphere_z[i] - g_z0[i]) * s;
            uze = uz_eb(x);
            e = uz - uze;
            rms_shape += e * e;
            n++;
        }
        if (n > 0) rms_shape = sqrt(rms_shape / n);
        snprintf(path, sizeof(path), "%s/report/qs_mode.txt", OUT_DIR);
        fp = fopen(path, "a");
        if (fp) {
            fprintf(fp, "Scaled uz shape: scale=tip_EB/tip_DEM=%.4f\n", s);
            fprintf(fp, "  RMS(scale*uz - uz_EB)=%.6e / max|uz_EB|=%.4f\n",
                    rms_shape, rms_shape / (max_uz_eb + 1e-30));
            if (rms_shape / (max_uz_eb + 1e-30) > 0.3)
                fprintf(fp, "  Scaled shape still far from EB => non-EB mode (shear/lattice).\n");
            else
                fprintf(fp, "  Scaled uz shape near EB => mainly amplitude (stiffness) issue.\n");
            fclose(fp);
        }
    }

    printf("[QSMode] wrote %s/report/qs_mode.txt tip_ratio=%.3f\n",
           OUT_DIR, tip_ratio);
}

int main(void)
{
    double tip;
    int rc;

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    printf("[QSMode] PARALLEL_MIN QS field vs EB; no law change\n");

    if (prototype_initialize(16, 16, 4096, 16384) != 0) return 2;
    rc = setup();
    if (rc != 0) {
        printf("[QSMode] setup fail %d\n", rc);
        prototype_finalize();
        return 3;
    }
    rc = run_qs(&tip);
    if (rc != 0) {
        prototype_finalize();
        return 4;
    }
    write_diagnostics(tip);
    prototype_finalize();
    free(g_x0); free(g_y0); free(g_z0); free(g_thy);
    printf("[QSMode] DONE\n");
    return 0;
}
