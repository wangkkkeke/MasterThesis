/*
 * PARALLEL_MIN cantilever: section rotation / BC kinematics diagnostic.
 * 2x2 end-force QS; Bond Law unchanged. No T10/V2/BR2.
 * Per x-section: dump all spheres uz,ux,thy,wy; fit theta from ux(z);
 * check uz scatter (rigid section); tip/root vs EB; BC lock on thy;
 * check omega evolution + us vs omega x r participation.
 * Goal: why kappa/kappa_EB~0.14 while M/(EI*kappa)~O(1).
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

#define OUT_DIR   "Result/Bond_PB_QS_RotKin"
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
static double g_thy_peak_abs; /* max |thy| seen during QS */
static double g_wy_peak_abs;  /* max |wy| during QS */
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

static double thy_eb(double x)
{
    if (x < 0.0) x = 0.0;
    if (x > L_BEAM) x = L_BEAM;
    return FZ * x * (2.0 * L_BEAM - x) / (2.0 * E_MAT * I_cont());
}

static double kappa_eb(double x)
{
    if (x < 0.0) x = 0.0;
    if (x > L_BEAM) x = L_BEAM;
    return FZ * (L_BEAM - x) / EI_cont();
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
        double aw;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        aw = fabs(sphere_wy[i]);
        if (aw > g_wy_peak_abs) g_wy_peak_abs = aw;
        g_thy[i] += sphere_wy[i] * dt;
        if (fabs(g_thy[i]) > g_thy_peak_abs) g_thy_peak_abs = fabs(g_thy[i]);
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
    g_thy_peak_abs = g_wy_peak_abs = 0.0;
    dt = compute_dt();
    proto_dt = dt;
    proto_time = 0.0;
    printf("[RotKin] QS dt=%.3e fixed_mode=UNSET+pin tip=FREE\n", dt);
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
                printf("[RotKin] step=%d tip=%.4e |thy|_peak=%.3e |wy|_peak=%.3e\n",
                       step, tip_now, g_thy_peak_abs, g_wy_peak_abs);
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

static void cross(double ax, double ay, double az,
                  double bx, double by, double bz,
                  double *cx, double *cy, double *cz)
{
    *cx = ay * bz - az * by;
    *cy = az * bx - ax * bz;
    *cz = ax * by - ay * bx;
}

static int fit_ux_z(double xlo, double xhi, double *th, double *a, double *rms, int *n_out)
{
    int i, n = 0;
    double s1 = 0, sz = 0, su = 0, szz = 0, szu = 0;
    for (i = 0; i < sphere_num; ++i) {
        double z, ux;
        if (g_x0[i] < xlo || g_x0[i] >= xhi) continue;
        z = g_z0[i];
        ux = sphere_x[i] - g_x0[i];
        s1 += 1.0; sz += z; su += ux; szz += z * z; szu += z * ux;
        n++;
    }
    *n_out = n;
    if (n < 2) { *th = *a = *rms = 0; return -1; }
    {
        double det = s1 * szz - sz * sz;
        if (fabs(det) < 1e-30) return -1;
        *a = (su * szz - sz * szu) / det;
        *th = (s1 * szu - sz * su) / det;
    }
    *rms = 0;
    for (i = 0; i < sphere_num; ++i) {
        double z, ux, e;
        if (g_x0[i] < xlo || g_x0[i] >= xhi) continue;
        z = g_z0[i];
        ux = sphere_x[i] - g_x0[i];
        e = ux - (*a + (*th) * z);
        *rms += e * e;
    }
    *rms = sqrt(*rms / (double)n);
    return 0;
}

static void write_rotkin(double tip)
{
    char path[512];
    FILE *fp;
    int i, k, b;
    double xmin, xmax, dxbin;
    double th_fit[NBIN], th_wy[NBIN], uz_mean[NBIN], uz_std[NBIN];
    double kap[NBIN];
    double tip_thy_mean = 0, root_thy = 0, tip_th_fit = 0;
    int n_tip = 0, n_root = 0;
    double mean_th_ratio = 0, mean_kap_ratio = 0;
    int n_mid = 0;
    double us_mag_mean = 0, us_rot_mean = 0, us_trans_mean = 0;
    int n_bond_s = 0;
    double tip_ratio = fabs(tip_eb()) / (fabs(tip) + 1e-30);

    xmin = xmax = g_x0[0];
    for (i = 1; i < sphere_num; ++i) {
        if (g_x0[i] < xmin) xmin = g_x0[i];
        if (g_x0[i] > xmax) xmax = g_x0[i];
    }
    dxbin = (xmax - xmin) / (double)NBIN;

    /* Per-sphere dump */
    snprintf(path, sizeof(path), "%s/report/sphere_ux_uz_wy.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "id,x0,y0,z0,end,mode,ux,uz,thy,wy,thy_eb,ux_eb\n");
        for (i = 0; i < sphere_num; ++i) {
            double x = g_x0[i] - xmin;
            double ux = sphere_x[i] - g_x0[i];
            double uz = sphere_z[i] - g_z0[i];
            double te = thy_eb(x);
            const char *end = g_is_fixed[i] ? "fixed" : (g_is_tip[i] ? "tip" : "mid");
            fprintf(fp, "%d,%.16e,%.16e,%.16e,%s,%d,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e\n",
                    i, g_x0[i], g_y0[i], g_z0[i], end, (int)sphere_motion_mode[i],
                    ux, uz, g_thy[i],
                    sphere_wy ? sphere_wy[i] : 0.0,
                    te, te * g_z0[i]);
            if (g_is_tip[i]) {
                tip_thy_mean += g_thy[i];
                n_tip++;
            }
            if (g_is_fixed[i]) {
                root_thy += g_thy[i];
                n_root++;
            }
        }
        fclose(fp);
    }
    if (n_tip > 0) tip_thy_mean /= (double)n_tip;
    if (n_root > 0) root_thy /= (double)n_root;

    /* Section summaries + per-section sphere table */
    snprintf(path, sizeof(path), "%s/report/section_spheres.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "ibin,x,id,y0,z0,ux,uz,thy,wy\n");
        for (k = 0; k < NBIN; ++k) {
            double xlo = xmin + k * dxbin;
            double xhi = xlo + dxbin;
            double xrel = xlo + 0.5 * dxbin - xmin;
            double a, th, rms, suz = 0, sth = 0, suz2 = 0;
            int nfit, n = 0;
            fit_ux_z(xlo, xhi, &th, &a, &rms, &nfit);
            th_fit[k] = th;
            for (i = 0; i < sphere_num; ++i) {
                double ux, uz;
                if (g_x0[i] < xlo || g_x0[i] >= xhi) continue;
                ux = sphere_x[i] - g_x0[i];
                uz = sphere_z[i] - g_z0[i];
                suz += uz;
                suz2 += uz * uz;
                sth += g_thy[i];
                n++;
                fprintf(fp, "%d,%.16e,%d,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e\n",
                        k, xrel, i, g_y0[i], g_z0[i], ux, uz, g_thy[i],
                        sphere_wy ? sphere_wy[i] : 0.0);
            }
            if (n > 0) {
                uz_mean[k] = suz / (double)n;
                uz_std[k] = sqrt(fmax(0.0, suz2 / (double)n - uz_mean[k] * uz_mean[k]));
                th_wy[k] = sth / (double)n;
            } else {
                uz_mean[k] = uz_std[k] = th_wy[k] = 0.0;
            }
            if (k == NBIN - 1) tip_th_fit = th;
        }
        fclose(fp);
    }

    for (k = 0; k < NBIN; ++k) {
        if (k == 0) kap[k] = (th_fit[1] - th_fit[0]) / dxbin;
        else if (k == NBIN - 1) kap[k] = (th_fit[NBIN-1] - th_fit[NBIN-2]) / dxbin;
        else kap[k] = (th_fit[k+1] - th_fit[k-1]) / (2.0 * dxbin);
    }

    snprintf(path, sizeof(path), "%s/curve/section_theta_kappa.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "x,theta_fit,theta_thy,theta_eb,kappa_fit,kappa_eb,"
                    "th_over_eb,kap_over_eb,uz_mean,uz_std,uz_std_over_meanabs\n");
        for (k = 0; k < NBIN; ++k) {
            double xrel = xmin + (k + 0.5) * dxbin - xmin;
            double te = thy_eb(xrel);
            double ke = kappa_eb(xrel);
            double tr = (fabs(te) > 1e-16) ? (th_fit[k] / te) : 0.0;
            double kr = (fabs(ke) > 1e-16) ? (kap[k] / ke) : 0.0;
            fprintf(fp, "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e\n",
                    xrel, th_fit[k], th_wy[k], te, kap[k], ke, tr, kr,
                    uz_mean[k], uz_std[k],
                    uz_std[k] / (fabs(uz_mean[k]) + 1e-30));
            if (xrel > 0.15 * L_BEAM && xrel < 0.85 * L_BEAM && fabs(te) > 1e-12) {
                mean_th_ratio += fabs(tr);
                mean_kap_ratio += fabs(kr);
                n_mid++;
            }
        }
        fclose(fp);
    }
    if (n_mid > 0) {
        mean_th_ratio /= (double)n_mid;
        mean_kap_ratio /= (double)n_mid;
    }

    /* us participation: compare bond_us to tang(uA-uB) vs tang(th x r) using thy */
    sphere_clear_force();
    proto_dt = 0.0;
    bond_compute_force_parallel();
    snprintf(path, sizeof(path), "%s/report/us_omega_participation.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "bond,x_mid,us_mag,us_trans_mag,us_rot_thy_mag,us_dot_rot,thb_mag\n");
        for (b = 0; b < bond_num; ++b) {
            int a, c;
            double dx, dy, dz, L, nx, ny, nz;
            double rAx, rAy, rAz, rBx, rBy, rBz;
            double uax, uay, uaz, ubx, uby, ubz;
            double tAx, tAy, tAz, tBx, tBy, tBz;
            double utx, uty, utz, urx, ury, urz, un;
            double usm, utm, urm, dot, thbm;
            if (bond_active[b] != BOND_ACTIVE) continue;
            a = bond_sphereA[b];
            c = bond_sphereB[b];
            dx = sphere_x[a] - sphere_x[c];
            dy = sphere_y[a] - sphere_y[c];
            dz = sphere_z[a] - sphere_z[c];
            L = sqrt(dx * dx + dy * dy + dz * dz) + 1e-30;
            nx = dx / L; ny = dy / L; nz = dz / L;
            rAx = -0.5 * L * nx; rAy = -0.5 * L * ny; rAz = -0.5 * L * nz;
            rBx = 0.5 * L * nx; rBy = 0.5 * L * ny; rBz = 0.5 * L * nz;
            uax = sphere_x[a] - g_x0[a];
            uay = sphere_y[a] - g_y0[a];
            uaz = sphere_z[a] - g_z0[a];
            ubx = sphere_x[c] - g_x0[c];
            uby = sphere_y[c] - g_y0[c];
            ubz = sphere_z[c] - g_z0[c];
            utx = uax - ubx; uty = uay - uby; utz = uaz - ubz;
            un = utx * nx + uty * ny + utz * nz;
            utx -= un * nx; uty -= un * ny; utz -= un * nz;
            cross(0.0, g_thy[a], 0.0, rAx, rAy, rAz, &tAx, &tAy, &tAz);
            cross(0.0, g_thy[c], 0.0, rBx, rBy, rBz, &tBx, &tBy, &tBz);
            urx = tAx - tBx; ury = tAy - tBy; urz = tAz - tBz;
            un = urx * nx + ury * ny + urz * nz;
            urx -= un * nx; ury -= un * ny; urz -= un * nz;
            usm = sqrt(bond_usx[b]*bond_usx[b]+bond_usy[b]*bond_usy[b]+bond_usz[b]*bond_usz[b]);
            utm = sqrt(utx*utx+uty*uty+utz*utz);
            urm = sqrt(urx*urx+ury*ury+urz*urz);
            dot = (usm > 1e-30 && urm > 1e-30)
                      ? (bond_usx[b]*urx + bond_usy[b]*ury + bond_usz[b]*urz) / (usm * urm)
                      : 0.0;
            thbm = sqrt(bond_thbx[b]*bond_thbx[b]+bond_thby[b]*bond_thby[b]+bond_thbz[b]*bond_thbz[b]);
            us_mag_mean += usm;
            us_trans_mean += utm;
            us_rot_mean += urm;
            n_bond_s++;
            if (n_bond_s <= 2000)
                fprintf(fp, "%d,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e\n",
                        b, 0.5*(g_x0[a]+g_x0[c]), usm, utm, urm, dot, thbm);
        }
        fclose(fp);
    }
    if (n_bond_s > 0) {
        us_mag_mean /= (double)n_bond_s;
        us_trans_mean /= (double)n_bond_s;
        us_rot_mean /= (double)n_bond_s;
    }

    snprintf(path, sizeof(path), "%s/report/qs_rotkin.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        double tip_te = thy_eb(L_BEAM);
        double mean_uz_std = 0;
        int kk;
        for (kk = 0; kk < NBIN; ++kk) mean_uz_std += uz_std[kk];
        mean_uz_std /= (double)NBIN;

        fprintf(fp, "Section rotation / BC kinematics (PARALLEL_MIN unchanged)\n");
        fprintf(fp, "2x2 end-force QS; tip=%.6e |tip_EB/tip|=%.4f\n\n", tip, tip_ratio);

        fprintf(fp, "=== BC / omega evolution ===\n");
        fprintf(fp, "fixed: MOTION_UNSET + pin; thy forced 0 each step (rotation LOCKED)\n");
        fprintf(fp, "tip/mid: MOTION_FREE; thy += wy*dt during QS\n");
        fprintf(fp, "peak |wy| during QS = %.6e\n", g_wy_peak_abs);
        fprintf(fp, "peak |thy| during QS = %.6e\n", g_thy_peak_abs);
        fprintf(fp, "end-state tip mean |wy| ~ 0 if settled (check sphere csv)\n");
        fprintf(fp, "root mean thy = %.6e (expect 0)\n", root_thy);
        fprintf(fp, "tip  mean thy = %.6e  tip theta_fit = %.6e  EB tip theta = %.6e\n",
                tip_thy_mean, tip_th_fit, tip_te);
        fprintf(fp, "  |thy_tip/theta_EB| = %.4f\n",
                fabs(tip_thy_mean) / (fabs(tip_te) + 1e-30));
        fprintf(fp, "  |theta_fit_tip/theta_EB| = %.4f\n\n",
                fabs(tip_th_fit) / (fabs(tip_te) + 1e-30));

        fprintf(fp, "=== Rigid section check (uz scatter) ===\n");
        fprintf(fp, "mean uz_std over bins = %.6e\n", mean_uz_std);
        fprintf(fp, "(small uz_std => nearly rigid translation of section)\n\n");

        fprintf(fp, "=== Mid-beam |theta_fit/theta_EB| mean = %.4f ===\n", mean_th_ratio);
        fprintf(fp, "=== Mid-beam |kappa/kappa_EB| mean = %.4f ===\n\n", mean_kap_ratio);

        fprintf(fp, "=== us vs omega/thy participation ===\n");
        fprintf(fp, "mean |us| (integrated in QS) = %.6e\n", us_mag_mean);
        fprintf(fp, "mean |us_trans| from uA-uB   = %.6e\n", us_trans_mean);
        fprintf(fp, "mean |us_rot| from thy x r   = %.6e\n", us_rot_mean);
        fprintf(fp, "ratio |us_rot|/|us_trans|    = %.4f\n",
                us_rot_mean / (us_trans_mean + 1e-30));
        fprintf(fp, "(formal law integrates vs with w x r into us during QS)\n\n");

        fprintf(fp, "=== Why kappa/kappa_EB~0.14 while M/(EI*kappa)~O(1) ===\n");
        if (fabs(tip_thy_mean) / (fabs(tip_te) + 1e-30) < 0.3 &&
            mean_kap_ratio < 0.3)
            fprintf(fp, "Rotation theta (and thus kappa=dtheta/dx) is SUPPRESSED\n"
                        "vs EB (~ same factor as tip), while M scales with kappa\n"
                        "so M/(EI*kappa) stays O(1). Root locks thy=0 on 4 spheres;\n"
                        "wy DOES evolve (peak=%.3e) and thy accumulates on free\n"
                        "spheres, and us includes omega x r path — but the\n"
                        "equilibrium rotation amplitude remains small (stiff lattice).\n",
                    g_wy_peak_abs);
        else
            fprintf(fp, "See tip thy ratios and mid kap ratios in curves.\n");
        fclose(fp);
    }
    printf("[RotKin] tip_thy/EB=%.3f th_fit/EB=%.3f mid|k/k_EB|=%.3f wy_peak=%.3e\n",
           fabs(tip_thy_mean) / (fabs(thy_eb(L_BEAM)) + 1e-30),
           fabs(tip_th_fit) / (fabs(thy_eb(L_BEAM)) + 1e-30),
           mean_kap_ratio, g_wy_peak_abs);
}

int main(void)
{
    double tip;
    int rc;

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    printf("[RotKin] section rotation/BC kinematics; law unchanged\n");

    if (prototype_initialize(16, 16, 4096, 16384) != 0) return 2;
    rc = setup();
    if (rc != 0) {
        printf("[RotKin] setup fail %d\n", rc);
        prototype_finalize();
        return 3;
    }
    rc = run_qs(&tip);
    if (rc != 0) {
        prototype_finalize();
        return 4;
    }
    write_rotkin(tip);
    prototype_finalize();
    free(g_x0); free(g_y0); free(g_z0); free(g_thy);
    printf("[RotKin] DONE %s/report/qs_rotkin.txt\n", OUT_DIR);
    return 0;
}
