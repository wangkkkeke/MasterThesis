/*
 * End-force QS section kinematics vs EB (PARALLEL_MIN, 2x2).
 * Bond Law unchanged. No section scan 4x4/6x6. No T10/V2/BR2.
 * After QS: per x-bin mean uz, ux(z)->theta_fit, kappa~dtheta/dx,
 * M(x), Fn/Fs/Mb; compare M_EB, kappa_EB.
 * Judge: curvature suppressed (overall stiff) vs M/kappa anomaly.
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

#define OUT_DIR   "Result/Bond_PB_QS_SecKin"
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

static double EI_cont(void)
{
    return E_MAT * I_cont();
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

static double kappa_eb(double x)
{
    /* kappa = M/EI = P(L-x)/EI */
    if (x < 0.0) x = 0.0;
    if (x > L_BEAM) x = L_BEAM;
    return FZ * (L_BEAM - x) / EI_cont();
}

static double M_eb(double x)
{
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

static void fixed_Rz(double *Rz)
{
    int i;
    *Rz = 0.0;
    for (i = 0; i < sphere_num; ++i)
        if (g_is_fixed[i]) *Rz += sphere_fz[i];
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
    double dt, Fnow, ke, se, kese, resid, tip_prev = 0.0, tip_now, Rz, react_err;
    double tip_eb_abs = fabs(tip_eb()) + 1e-30;
    dt = compute_dt();
    proto_dt = dt;
    proto_time = 0.0;
    printf("[SecKin] QS dt=%.3e\n", dt);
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
            fixed_Rz(&Rz);
            react_err = fabs(Rz - (-Fnow)) / (fabs(Fnow) + 1e-30);
            if (step % (SAMPLE * 10) == 0)
                printf("[SecKin] step=%d tip=%.4e resid=%.3e\n",
                       step, tip_now, resid);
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

static double M_right(double x_cut)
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

/* Fit ux = a + theta*z  (least squares). Returns theta; n_pts via *n_out. */
static int fit_theta_ux_z(double xlo, double xhi, double *theta_out, double *a_out,
                          double *rms_out, int *n_out)
{
    int i, n = 0;
    double s1 = 0, sz = 0, su = 0, szz = 0, szu = 0;
    double a, th, rms = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        double z, ux;
        if (g_x0[i] < xlo || g_x0[i] >= xhi) continue;
        if (g_is_fixed[i]) continue;
        z = g_z0[i];
        ux = sphere_x[i] - g_x0[i];
        s1 += 1.0;
        sz += z;
        su += ux;
        szz += z * z;
        szu += z * ux;
        n++;
    }
    *n_out = n;
    if (n < 2) {
        *theta_out = *a_out = *rms_out = 0.0;
        return -1;
    }
    {
        double det = s1 * szz - sz * sz;
        if (fabs(det) < 1e-30) {
            *theta_out = *a_out = *rms_out = 0.0;
            return -1;
        }
        a = (su * szz - sz * szu) / det;
        th = (s1 * szu - sz * su) / det;
    }
    for (i = 0; i < sphere_num; ++i) {
        double z, ux, e;
        if (g_x0[i] < xlo || g_x0[i] >= xhi) continue;
        if (g_is_fixed[i]) continue;
        z = g_z0[i];
        ux = sphere_x[i] - g_x0[i];
        e = ux - (a + th * z);
        rms += e * e;
    }
    *theta_out = th;
    *a_out = a;
    *rms_out = sqrt(rms / (double)n);
    return 0;
}

static void write_seckin(double tip)
{
    char path[512];
    FILE *fp;
    int k, i, b;
    double xmin, xmax, dxbin;
    double th[NBIN], uzm[NBIN], thym[NBIN], Md[NBIN];
    double sfn[NBIN], sfs[NBIN], smb[NBIN], nb[NBIN];
    double kap_fd[NBIN];
    double mean_kap_ratio = 0, mean_M_ratio = 0, mean_Mk_ratio = 0;
    int n_mid = 0;
    double tip_ratio = fabs(tip_eb()) / (fabs(tip) + 1e-30);
    double EI = EI_cont();

    xmin = xmax = g_x0[0];
    for (i = 1; i < sphere_num; ++i) {
        if (g_x0[i] < xmin) xmin = g_x0[i];
        if (g_x0[i] > xmax) xmax = g_x0[i];
    }
    dxbin = (xmax - xmin) / (double)NBIN;

    for (k = 0; k < NBIN; ++k) {
        th[k] = uzm[k] = thym[k] = Md[k] = 0.0;
        sfn[k] = sfs[k] = smb[k] = nb[k] = 0.0;
        kap_fd[k] = 0.0;
    }

    sphere_clear_force();
    proto_dt = 0.0;
    bond_compute_force_parallel();

    for (k = 0; k < NBIN; ++k) {
        double xlo = xmin + k * dxbin;
        double xhi = xlo + dxbin;
        double xmid = xlo + 0.5 * dxbin;
        double xrel = xmid - xmin;
        double theta, a, rms;
        int nfit, nuz = 0;
        double suz = 0, sth = 0;

        fit_theta_ux_z(xlo, xhi, &theta, &a, &rms, &nfit);
        th[k] = theta;
        for (i = 0; i < sphere_num; ++i) {
            if (g_x0[i] < xlo || g_x0[i] >= xhi) continue;
            if (g_is_fixed[i]) continue;
            suz += sphere_z[i] - g_z0[i];
            sth += g_thy[i];
            nuz++;
        }
        if (nuz > 0) {
            uzm[k] = suz / (double)nuz;
            thym[k] = sth / (double)nuz;
        }
        Md[k] = M_right(xmid);

        for (b = 0; b < bond_num; ++b) {
            double xm;
            if (bond_active[b] != BOND_ACTIVE) continue;
            xm = 0.5 * (g_x0[bond_sphereA[b]] + g_x0[bond_sphereB[b]]);
            if (xm < xlo || xm >= xhi) continue;
            sfn[k] += fabs(bond_fn[b]);
            sfs[k] += fabs(bond_fs[b]);
            smb[k] += fabs(bond_mb[b]);
            nb[k] += 1.0;
        }
        (void)xrel;
        (void)rms;
    }

    /* kappa from central difference of theta_fit */
    for (k = 0; k < NBIN; ++k) {
        if (k == 0)
            kap_fd[k] = (th[1] - th[0]) / dxbin;
        else if (k == NBIN - 1)
            kap_fd[k] = (th[NBIN - 1] - th[NBIN - 2]) / dxbin;
        else
            kap_fd[k] = (th[k + 1] - th[k - 1]) / (2.0 * dxbin);
    }

    snprintf(path, sizeof(path), "%s/curve/section_kin_vs_eb.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp,
                "x,uz_mean,uz_eb,theta_fit_uxz,theta_wy,theta_eb,"
                "kappa_dtheta_dx,kappa_eb,M_dem,M_eb,"
                "kappa_from_M_dem,M_over_EI_kappa,"
                "kap_over_kap_eb,M_over_M_eb,"
                "sum_abs_fn,sum_abs_fs,sum_abs_mb\n");
        for (k = 0; k < NBIN; ++k) {
            double xrel = xmin + (k + 0.5) * dxbin - xmin;
            double keb = kappa_eb(xrel);
            double Meb = M_eb(xrel);
            double kap_M = Md[k] / (EI + 1e-30);
            double M_over_EIk = 0.0;
            double kap_ratio, M_ratio;
            if (fabs(kap_fd[k]) > 1e-16)
                M_over_EIk = Md[k] / (EI * kap_fd[k]);
            kap_ratio = (fabs(keb) > 1e-16) ? (kap_fd[k] / keb) : 0.0;
            M_ratio = (fabs(Meb) > 1e-16) ? (Md[k] / Meb) : 0.0;
            fprintf(fp,
                    "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e\n",
                    xrel, uzm[k], uz_eb(xrel), th[k], thym[k], thy_eb(xrel),
                    kap_fd[k], keb, Md[k], Meb,
                    kap_M, M_over_EIk, kap_ratio, M_ratio,
                    sfn[k], sfs[k], smb[k]);
            if (xrel > 0.1 * L_BEAM && xrel < 0.9 * L_BEAM &&
                fabs(keb) > 1e-12) {
                mean_kap_ratio += kap_ratio;
                mean_M_ratio += M_ratio;
                if (fabs(kap_fd[k]) > 1e-16)
                    mean_Mk_ratio += M_over_EIk;
                n_mid++;
            }
        }
        fclose(fp);
    }
    if (n_mid > 0) {
        mean_kap_ratio /= (double)n_mid;
        mean_M_ratio /= (double)n_mid;
        mean_Mk_ratio /= (double)n_mid;
    }

    snprintf(path, sizeof(path), "%s/report/qs_seckin.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "End-force QS section kinematics vs EB\n");
        fprintf(fp, "PARALLEL_MIN v0.1 unchanged; 2x2 sp=0.005 P=-1\n");
        fprintf(fp, "theta_fit from ux = a + theta*z per x-bin; kappa~dtheta/dx\n");
        fprintf(fp, "M_dem from bond forces on right of cut (no tip in f)\n\n");
        fprintf(fp, "tip_DEM=%.6e tip_EB=%.6e |tip_EB/tip|=%.4f\n",
                tip, tip_eb(), tip_ratio);
        fprintf(fp, "EI_continuum=%.6e\n\n", EI);
        fprintf(fp, "Mid-beam (0.1L..0.9L) mean ratios:\n");
        fprintf(fp, "  <kappa_dem/kappa_EB> = %.4f\n", mean_kap_ratio);
        fprintf(fp, "  <M_dem/M_EB>         = %.4f\n", mean_M_ratio);
        fprintf(fp, "  <M_dem/(EI*kappa)>   = %.4f   (1 => continuum EI holds)\n\n",
                mean_Mk_ratio);
        fprintf(fp, "Verdict:\n");
        /* tip_ratio ~ 24 means tip uz ~ 1/24 of EB.
         * If kappa also ~1/24 of EB and M~M_EB, then overall stiff (EI_eff large).
         * If kappa ~ EB but M/(EI*k) wrong, constitutive anomaly. */
        {
            double inv = tip_ratio;
            int curv_low = (fabs(mean_kap_ratio) > 1e-6 &&
                            fabs(mean_kap_ratio) < 0.2);
            int M_ok = (fabs(mean_M_ratio - 1.0) < 0.5 ||
                        fabs(mean_M_ratio + 1.0) < 0.5);
            /* signs: FZ<0 so M_eb<0, kappa_eb<0; ratios should be ~+1 if same sign */
            int Mk_anom = (fabs(mean_Mk_ratio) > 5.0 ||
                           (fabs(mean_Mk_ratio) < 0.2 && fabs(mean_kap_ratio) > 0.05));
            fprintf(fp, "  tip amplitude factor ~%.1fx\n", inv);
            fprintf(fp, "  curvature ratio vs EB ~%.3f\n", mean_kap_ratio);
            fprintf(fp, "  moment ratio vs EB ~%.3f\n", mean_M_ratio);
            fprintf(fp, "  M/(EI*kappa) ~%.3f\n", mean_Mk_ratio);
            if (curv_low && !Mk_anom)
                fprintf(fp, "  => 23.7x mainly from SUPPRESSED CURVATURE "
                            "(overall stiff / large EI_eff);\n"
                            "     not from a wildly broken M-kappa law at continuum EI.\n");
            else if (Mk_anom)
                fprintf(fp, "  => M/kappa relation anomalous vs continuum EI "
                            "(path/constitutive issue).\n");
            else
                fprintf(fp, "  => Mixed; see curve/section_kin_vs_eb.csv.\n");
            (void)M_ok;
        }
        fclose(fp);
    }
    printf("[SecKin] mid <k/k_EB>=%.3f <M/M_EB>=%.3f <M/(EI*k)>=%.3f tip_ratio=%.2f\n",
           mean_kap_ratio, mean_M_ratio, mean_Mk_ratio, tip_ratio);
}

int main(void)
{
    double tip;
    int rc;

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    printf("[SecKin] QS section kinematics vs EB; law unchanged\n");

    if (prototype_initialize(16, 16, 4096, 16384) != 0) return 2;
    rc = setup();
    if (rc != 0) {
        printf("[SecKin] setup fail %d\n", rc);
        prototype_finalize();
        return 3;
    }
    rc = run_qs(&tip);
    if (rc != 0) {
        prototype_finalize();
        return 4;
    }
    write_seckin(tip);
    prototype_finalize();
    free(g_x0); free(g_y0); free(g_z0); free(g_thy);
    printf("[SecKin] DONE Result/Bond_PB_QS_SecKin/report/qs_seckin.txt\n");
    return 0;
}
