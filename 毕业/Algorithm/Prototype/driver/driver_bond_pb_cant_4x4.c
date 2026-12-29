/*
 * PARALLEL_MIN 4x4 end-force cantilever QS (same logic as 2x2 seckin/cant).
 * sp=0.0025, nx=400, ny=nz=4. Bond Law v0.1 unchanged. No T10/V2/BR2.
 * Bond/BC/load: BOND_POLICY_DISTANCE, rcut=sp*1.01, root MOTION_UNSET pin,
 * tip FZ split, same QS tolerances. Only section count differs from 2x2.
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

#define OUT_DIR   "Result/Bond_PB_Cant_4x4"
#define L_BEAM    1.0
#define W_BEAM    0.01
#define H_BEAM    0.01
#define E_MAT     6.0e10
#define NU_MAT    0.20
#define RHO_MAT   2000.0
#define FZ        (-1.0)
#define SPACING   0.0025
#define R_SPH     (0.5 * SPACING)
#define NX 400
#define NY 4
#define NZ 4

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

/* 2x2 baseline (frozen prior runs) */
#define REF_TIP           (-2.816915e-04)
#define REF_TIP_RATIO     23.6666
#define REF_EI_RATIO      23.6666
#define REF_FS_MB         43.4425
#define REF_KAP_RATIO     0.1358

static double *g_x0, *g_y0, *g_z0, *g_thy;
static int g_fixed_n, g_tip_n;
static int *g_is_fixed, *g_is_tip;

static void ensure_dirs(void)
{
    MKDIR("Result");
    MKDIR(OUT_DIR);
    MKDIR(OUT_DIR "/report");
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

static double kappa_eb_mid(void)
{
    return FZ * (L_BEAM - 0.5 * L_BEAM) / EI_cont();
}

static void free_all(void)
{
    free(g_x0); g_x0 = 0;
    free(g_y0); g_y0 = 0;
    free(g_z0); g_z0 = 0;
    free(g_thy); g_thy = 0;
    free(g_is_fixed); g_is_fixed = 0;
    free(g_is_tip); g_is_tip = 0;
}

static int alloc_markers(void)
{
    size_t n = (size_t)sphere_num;
    g_is_fixed = (int *)calloc(n, sizeof(int));
    g_is_tip = (int *)calloc(n, sizeof(int));
    return (g_is_fixed && g_is_tip) ? 0 : -1;
}

static int capture_x0(void)
{
    int i;
    size_t n = (size_t)sphere_num;
    free(g_x0); free(g_y0); free(g_z0); free(g_thy);
    g_x0 = (double *)malloc(n * sizeof(double));
    g_y0 = (double *)malloc(n * sizeof(double));
    g_z0 = (double *)malloc(n * sizeof(double));
    g_thy = (double *)calloc(n, sizeof(double));
    if (!g_x0 || !g_y0 || !g_z0 || !g_thy) return -1;
    for (i = 0; i < sphere_num; ++i) {
        g_x0[i] = sphere_x[i];
        g_y0[i] = sphere_y[i];
        g_z0[i] = sphere_z[i];
    }
    return 0;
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
    if (capture_x0() != 0) return -2;
    if (alloc_markers() != 0) return -3;
    mark_bc();
    proto_bond_policy = BOND_POLICY_DISTANCE;
    proto_bond_rcut = SPACING * 1.01;
    proto_sphere_radius = R_SPH;
    proto_bond_mech_law = BOND_MECH_PARALLEL_MIN;
    proto_pp_interaction_law = PP_LAW_BOND_LED;
    proto_pb_enable_fn = proto_pb_enable_fs = 1;
    proto_pb_enable_mb = proto_pb_enable_mt = 1;
    proto_pb_bending_scale = 1.0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) return -4;
    if (bond_pb_calibrate_all(E_MAT, NU_MAT) != 0) return -5;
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
    printf("[Cant4x4] QS dt=%.3e n_sph=%d n_bond=%d fixed=%d tip=%d\n",
           dt, sphere_num, bond_num, g_fixed_n, g_tip_n);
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
                printf("[Cant4x4] step=%d tip=%.4e resid=%.3e kese=%.2e\n",
                       step, tip_now, resid, kese);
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
        if (!isfinite(tip_uz())) return -6;
    }
    *tip_out = tip_uz();
    return 0;
}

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

static double mid_kappa_ratio(void)
{
    double xmin = g_x0[0], xmax = g_x0[0];
    double x1, x2, th1, th2, keb;
    int i;
    for (i = 1; i < sphere_num; ++i) {
        if (g_x0[i] < xmin) xmin = g_x0[i];
        if (g_x0[i] > xmax) xmax = g_x0[i];
    }
    x1 = xmin + 0.4 * (xmax - xmin);
    x2 = xmin + 0.6 * (xmax - xmin);
    th1 = theta_at_x(x1);
    th2 = theta_at_x(x2);
    keb = kappa_eb_mid();
    if (fabs(keb) < 1e-30 || fabs(x2 - x1) < 1e-30) return 0.0;
    return fabs(((th2 - th1) / (x2 - x1)) / keb);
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

static void write_report(double tip, double kap_ratio, double EI_ratio,
                         double fs_mb, double sum_fs, double sum_mb)
{
    char path[512];
    FILE *fp;
    double tip_ratio = fabs(tip_eb()) / (fabs(tip) + 1e-30);

    snprintf(path, sizeof(path), "%s/report/cant_4x4.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (!fp) return;

    fprintf(fp, "PARALLEL_MIN v0.1 end-force cantilever QS — 4x4 section\n");
    fprintf(fp, "sp=0.0025 nx=400 ny=nz=4; L=%g W=H=%g E=%g nu=%g P=%g\n",
            L_BEAM, W_BEAM, E_MAT, NU_MAT, FZ);
    fprintf(fp, "Bond/BC/load: same as 2x2 (DISTANCE rcut=1.01*sp, root pin, tip split)\n\n");

    fprintf(fp, "4x4 results:\n");
    fprintf(fp, "  tip=%.6e\n", tip);
    fprintf(fp, "  |tip_EB/tip|=%.4f\n", tip_ratio);
    fprintf(fp, "  EI_eff/EI=%.4f\n", EI_ratio);
    fprintf(fp, "  sum|Fs|/sum|Mb|=%.4f\n", fs_mb);
    fprintf(fp, "  |kappa/kappa_EB|~%.4f (mid 0.4-0.6L ux(z) fit)\n\n", kap_ratio);

    fprintf(fp, "2x2 baseline (frozen):\n");
    fprintf(fp, "  tip=%.6e\n", REF_TIP);
    fprintf(fp, "  |tip_EB/tip|=%.4f\n", REF_TIP_RATIO);
    fprintf(fp, "  EI_eff/EI=%.4f\n", REF_EI_RATIO);
    fprintf(fp, "  sum|Fs|/sum|Mb|=%.4f\n", REF_FS_MB);
    fprintf(fp, "  |kappa/kappa_EB|~%.4f\n\n", REF_KAP_RATIO);

    fprintf(fp, "Ratios 4x4 / 2x2:\n");
    fprintf(fp, "  tip_ratio: %.4f / %.4f = %.4f\n",
            tip_ratio, REF_TIP_RATIO, tip_ratio / REF_TIP_RATIO);
    fprintf(fp, "  EI_eff/EI: %.4f / %.4f = %.4f\n",
            EI_ratio, REF_EI_RATIO, EI_ratio / REF_EI_RATIO);
    fprintf(fp, "  Fs/Mb: %.4f / %.4f = %.4f\n",
            fs_mb, REF_FS_MB, fs_mb / REF_FS_MB);
    fprintf(fp, "  k/k_EB: %.4f / %.4f = %.4f\n\n",
            kap_ratio, REF_KAP_RATIO, kap_ratio / (REF_KAP_RATIO + 1e-30));

    fprintf(fp, "Verdict (23.7x vs 2x2 under-resolution):\n");
    if (tip_ratio < 0.5 * REF_TIP_RATIO)
        fprintf(fp, "  4x4 much softer than 2x2 => ~24x was strongly tied to 2x2 section.\n");
    else if (fabs(tip_ratio - REF_TIP_RATIO) / REF_TIP_RATIO < 0.15)
        fprintf(fp, "  4x4 tip ratio still ~%.1fx (vs 2x2 %.1fx) => ~24x NOT mainly 2x2 coarse section.\n",
                tip_ratio, REF_TIP_RATIO);
    else
        fprintf(fp, "  Partial change: tip_ratio 4x4=%.2f vs 2x2=%.2f; inspect Fs/Mb and k/k_EB.\n",
                tip_ratio, REF_TIP_RATIO);

    fclose(fp);

    snprintf(path, sizeof(path), "%s/report/cant_4x4.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "section,tip,tip_EB_over_tip,EI_eff_over_EI,fs_over_mb,kappa_over_kEB,"
                    "sum_abs_fs,sum_abs_mb\n");
        fprintf(fp, "4x4,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e\n",
                tip, tip_ratio, EI_ratio, fs_mb, kap_ratio, sum_fs, sum_mb);
        fprintf(fp, "2x2_ref,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e\n",
                REF_TIP, REF_TIP_RATIO, REF_EI_RATIO, REF_FS_MB, REF_KAP_RATIO,
                0.0, 0.0);
        fclose(fp);
    }
}

int main(void)
{
    double tip, kap_ratio, EI_eff, EI_ratio, sum_fs, sum_mb, fs_mb;
    int rc;

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    printf("[Cant4x4] PARALLEL_MIN 4x4 cantilever QS; law unchanged\n");

    if (prototype_initialize(16, 16, 8192, 65536) != 0) return 1;
    rc = setup();
    if (rc != 0) {
        printf("[Cant4x4] setup fail rc=%d\n", rc);
        prototype_finalize();
        free_all();
        return 2;
    }

    rc = run_qs(&tip);
    if (rc != 0) {
        printf("[Cant4x4] QS fail rc=%d\n", rc);
        prototype_finalize();
        free_all();
        return 3;
    }

    kap_ratio = mid_kappa_ratio();
    EI_eff = fabs(FZ) * L_BEAM * L_BEAM * L_BEAM / (3.0 * fabs(tip) + 1e-30);
    EI_ratio = EI_eff / EI_cont();
    bond_fs_mb(&sum_fs, &sum_mb);
    fs_mb = sum_fs / (sum_mb + 1e-30);

    printf("[Cant4x4] tip=%.4e |tip_EB/tip|=%.2f EI_eff/EI=%.2f "
           "Fs/Mb=%.2f k/kEB=%.3f\n",
           tip, fabs(tip_eb()) / (fabs(tip) + 1e-30), EI_ratio, fs_mb, kap_ratio);

    write_report(tip, kap_ratio, EI_ratio, fs_mb, sum_fs, sum_mb);

    prototype_finalize();
    free_all();
    printf("[Cant4x4] wrote %s/report/cant_4x4.txt\n", OUT_DIR);
    return 0;
}
