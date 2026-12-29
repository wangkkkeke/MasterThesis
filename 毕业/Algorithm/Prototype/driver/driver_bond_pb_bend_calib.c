/*
 * PARALLEL_MIN macro bending-stiffness calibration diagnostic.
 * End-force QS (P=-1), sp=0.005, 2x2. Formal law unchanged.
 * After QS: freeze displacement; channel gates diagnose Fn/Fs/Mb/Mt.
 * Channel outputs are NOT physical EI pieces (do not sum to EI_dem).
 * No T10/V2/BR2.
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

#define OUT_DIR   "Result/Bond_PB_Bend_Calib"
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

static double *g_x0, *g_y0, *g_z0;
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

static void capture_x0(void)
{
    int i;
    free(g_x0); free(g_y0); free(g_z0);
    g_x0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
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

static void pe_channels(double *U_fn, double *U_fs, double *U_mb, double *U_mt)
{
    int b;
    *U_fn = *U_fs = *U_mb = *U_mt = 0.0;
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
        *U_fn += 0.5 * bond_pb_kn[b] * bond_A[b] * un * un;
        *U_fs += 0.5 * bond_pb_ks[b] * bond_A[b] * us2;
        *U_mb += 0.5 * bond_pb_kn[b] * bond_I[b] * thb2;
        *U_mt += 0.5 * bond_pb_ks[b] * bond_J[b] * bond_tht[b] * bond_tht[b];
    }
}

static double bond_pe(void)
{
    double a, b, c, d;
    pe_channels(&a, &b, &c, &d);
    return a + b + c + d;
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

static void tip_bond_force(double *Fx, double *Fy, double *Fz)
{
    int i;
    *Fx = *Fy = *Fz = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        if (!g_is_tip[i]) continue;
        *Fx += sphere_fx[i];
        *Fy += sphere_fy[i];
        *Fz += sphere_fz[i];
    }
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

static void zero_vel(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
        if (sphere_wx)
            sphere_wx[i] = sphere_wy[i] = sphere_wz[i] = 0.0;
    }
}

static void set_enables(int fn, int fs, int mb, int mt)
{
    proto_pb_enable_fn = fn;
    proto_pb_enable_fs = fs;
    proto_pb_enable_mb = mb;
    proto_pb_enable_mt = mt;
}

/* Evaluate forces at frozen QS state; us/thb unchanged (dt=0). */
static void eval_frozen(double *tip_fz, double *Rz, double *max_fn, double *max_fs,
                        double *max_mb, double *max_mt)
{
    int b;
    double tx, ty, tz, rx, ry, rz;
    proto_dt = 0.0;
    sphere_clear_force();
    bond_compute_force_parallel();
    tip_bond_force(&tx, &ty, tip_fz);
    fixed_reaction(&rx, &ry, Rz);
    (void)tz; (void)ry;
    *max_fn = *max_fs = *max_mb = *max_mt = 0.0;
    for (b = 0; b < bond_num; ++b) {
        double v;
        if (bond_active[b] != BOND_ACTIVE) continue;
        v = fabs(bond_fn[b]); if (v > *max_fn) *max_fn = v;
        v = fabs(bond_fs[b]); if (v > *max_fs) *max_fs = v;
        v = fabs(bond_mb[b]); if (v > *max_mb) *max_mb = v;
        v = fabs(bond_mt[b]); if (v > *max_mt) *max_mt = v;
    }
}

static void write_scale_audit(void)
{
    char path[512];
    FILE *fp;
    int b, n = 0, n_axial = 0;
    double sRb = 0, sA = 0, sI = 0, sJ = 0, sL0 = 0, skn = 0, sks = 0;
    double EA_b, GA_b, EI_b, GJ_b, G;
    double EA_est, GA_est, EI_bond_sum, GJ_bond_sum;
    double Rb, A_beam, I_beam;

    for (b = 0; b < bond_num; ++b) {
        double nx, L;
        int a, c;
        double dx, dy, dz;
        if (bond_active[b] != BOND_ACTIVE) continue;
        n++;
        sRb += bond_Rb[b];
        sA += bond_A[b];
        sI += bond_I[b];
        sJ += bond_J[b];
        sL0 += bond_L0[b];
        skn += bond_pb_kn[b];
        sks += bond_pb_ks[b];
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        dx = g_x0[a] - g_x0[c];
        dy = g_y0[a] - g_y0[c];
        dz = g_z0[a] - g_z0[c];
        L = sqrt(dx * dx + dy * dy + dz * dz) + 1e-30;
        nx = fabs(dx) / L;
        if (nx > 0.9) n_axial++;
    }
    G = E_MAT / (2.0 * (1.0 + NU_MAT));
    A_beam = W_BEAM * H_BEAM;
    I_beam = I_cont();
    EA_b = E_MAT * A_beam;
    GA_b = G * A_beam;
    EI_b = E_MAT * I_beam;
    /* rectangle polar approx */
    GJ_b = G * (W_BEAM * H_BEAM * (W_BEAM * W_BEAM + H_BEAM * H_BEAM) / 12.0);

    Rb = R_SPH;
    /* n_sec parallel axial chains, each kn_f = pb_kn*A = E/L0 * pi Rb^2 */
    EA_est = (double)(NY * NZ) * E_MAT * (M_PI * Rb * Rb);
    GA_est = (double)(NY * NZ) * G * (M_PI * Rb * Rb);
    /* sum of bond bending rigidities kn*I (not beam EI) */
    EI_bond_sum = (n > 0) ? (skn / n) * (sI / n) * (double)n : 0.0;
    GJ_bond_sum = (n > 0) ? (sks / n) * (sJ / n) * (double)n : 0.0;

    snprintf(path, sizeof(path), "%s/report/scale_audit.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "qty,value,note\n");
        fprintf(fp, "n_bond,%d,\n", n);
        fprintf(fp, "n_axial_like,%d,|nx|>0.9\n", n_axial);
        fprintf(fp, "mean_Rb,%.16e,\n", sRb / (n + 1e-30));
        fprintf(fp, "mean_A,%.16e,pi*Rb^2\n", sA / (n + 1e-30));
        fprintf(fp, "mean_I,%.16e,pi*Rb^4/4\n", sI / (n + 1e-30));
        fprintf(fp, "mean_J,%.16e,pi*Rb^4/2\n", sJ / (n + 1e-30));
        fprintf(fp, "mean_L0,%.16e,\n", sL0 / (n + 1e-30));
        fprintf(fp, "mean_pb_kn,%.16e,E/L0\n", skn / (n + 1e-30));
        fprintf(fp, "mean_pb_ks,%.16e,pb_kn/(2(1+nu))\n", sks / (n + 1e-30));
        fprintf(fp, "EA_beam,%.16e,E*W*H\n", EA_b);
        fprintf(fp, "GA_beam,%.16e,G*W*H\n", GA_b);
        fprintf(fp, "EI_beam,%.16e,E*I\n", EI_b);
        fprintf(fp, "GJ_beam_approx,%.16e,\n", GJ_b);
        fprintf(fp, "EA_est_nsec_piR2,%.16e,(ny*nz)*E*pi*R^2\n", EA_est);
        fprintf(fp, "GA_est_nsec_piR2,%.16e,\n", GA_est);
        fprintf(fp, "EA_est_over_EA,%.16e,expect pi/4 for 2x2\n", EA_est / EA_b);
        fprintf(fp, "sum_pb_kn_I,%.16e,network sum (not beam EI)\n", EI_bond_sum);
        fprintf(fp, "sum_pb_ks_J,%.16e,\n", GJ_bond_sum);
        fprintf(fp, "A_bond_over_A_beam,%.16e,mean_A/(W*H)\n",
                (sA / (n + 1e-30)) / A_beam);
        fprintf(fp, "I_bond_over_I_beam,%.16e,mean_I/I_beam\n",
                (sI / (n + 1e-30)) / I_beam);
        fclose(fp);
    }
    snprintf(path, sizeof(path), "%s/report/scale_audit.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "PARALLEL_MIN v0.1 scale audit (calibrated pack, undeformed)\n");
    fprintf(fp, "Rb=min(Ri,Rj)=R=%.6e  A=pi Rb^2  I=pi Rb^4/4  J=pi Rb^4/2\n", Rb);
    fprintf(fp, "pb_kn=E/L0  pb_ks=pb_kn/(2(1+nu))\n");
    fprintf(fp, "n_bond=%d  n_axial_like=%d  n_sec=%d\n", n, n_axial, NY * NZ);
    fprintf(fp, "mean Rb=%.6e A=%.6e I=%.6e J=%.6e L0=%.6e\n",
            sRb / n, sA / n, sI / n, sJ / n, sL0 / n);
    fprintf(fp, "mean pb_kn=%.6e pb_ks=%.6e\n", skn / n, sks / n);
    fprintf(fp, "\nContinuum beam: EA=%.6e GA=%.6e EI=%.6e\n", EA_b, GA_b, EI_b);
    fprintf(fp, "DEM axial estimate (ny*nz)*E*pi*R^2 = %.6e\n", EA_est);
    fprintf(fp, "EA_est/EA_beam = %.6e  (theory pi/4=%.6e for full disk fill)\n",
            EA_est / EA_b, M_PI / 4.0);
    fprintf(fp, "mean_I/I_beam = %.6e  (single bond I vs beam I)\n",
            (sI / n) / I_beam);
    fprintf(fp, "NOTE: sum(pb_kn*I) is not macro EI; use tip-based EI_dem for that.\n");
    fclose(fp);
}

static void write_xw(void)
{
    char path[512];
    FILE *fp;
    int i, k, nk = 0;
    double xs[256], wsum[256];
    int wn[256];
    for (i = 0; i < sphere_num; ++i) {
        double x = g_x0[i], w = sphere_z[i] - g_z0[i];
        int found = 0;
        for (k = 0; k < nk; ++k) {
            if (fabs(xs[k] - x) < 1e-9) {
                wsum[k] += w;
                wn[k]++;
                found = 1;
                break;
            }
        }
        if (!found && nk < 256) {
            xs[nk] = x;
            wsum[nk] = w;
            wn[nk] = 1;
            nk++;
        }
    }
    /* sort xs bubble */
    for (i = 0; i < nk; ++i) {
        int j;
        for (j = i + 1; j < nk; ++j) {
            if (xs[j] < xs[i]) {
                double tx = xs[i], tw = wsum[i];
                int tn = wn[i];
                xs[i] = xs[j]; wsum[i] = wsum[j]; wn[i] = wn[j];
                xs[j] = tx; wsum[j] = tw; wn[j] = tn;
            }
        }
    }
    snprintf(path, sizeof(path), "%s/curve/xw_PARALLEL_MIN.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "x,w_dem,w_eb\n");
    for (k = 0; k < nk; ++k) {
        double x = xs[k];
        double w = wsum[k] / (double)wn[k];
        double web = FZ * x * x * (3.0 * L_BEAM - x) / (6.0 * E_MAT * I_cont());
        fprintf(fp, "%.16e,%.16e,%.16e\n", x, w, web);
    }
    fclose(fp);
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
    if (bond_search_neighbor() != 0 || bond_create() != 0) return -2;
    if (bond_pb_calibrate_all(E_MAT, NU_MAT) != 0) return -3;
    for (b = 0; b < bond_num; ++b) {
        bond_sig_c[b] = 0.0;
        bond_tau_c[b] = 0.0;
    }
    set_enables(1, 1, 1, 1);
    proto_pb_bending_scale = 1.0;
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

static int run_qs(double *tip_out, double *resid_out, int *steps_out)
{
    int step, settle = 0;
    double dt, Fnow, ke, se, kese, resid, tip_prev = 0.0, tip_now;
    double Rx, Ry, Rz, react_err;
    double tip_eb_abs = fabs(tip_eb()) + 1e-30;
    dt = compute_dt();
    proto_dt = dt;
    proto_time = 0.0;
    printf("[BendCalib] QS dt=%.3e n_sph=%d n_bond=%d\n", dt, sphere_num, bond_num);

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
            resid = static_resid(Fnow);
            sphere_clear_force();
            pp_apply_interaction_law();
            apply_tip_load(Fnow);
            fixed_reaction(&Rx, &Ry, &Rz);
            react_err = fabs(Rz - (-Fnow)) / (fabs(Fnow) + 1e-30);
            if (step % (SAMPLE * 10) == 0)
                printf("[BendCalib] step=%d t=%.3e tip=%.4e resid=%.3e ke/se=%.3e\n",
                       step, proto_time, tip_now, resid, kese);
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
    *resid_out = static_resid(FZ);
    *steps_out = step;
    return 0;
}

typedef struct {
    const char *name;
    int fn, fs, mb, mt;
    double tip_fz, Rz;
    double max_fn, max_fs, max_mb, max_mt;
} ChanRow;

int main(void)
{
    double tip, tip_EB, EI_eb, EI_dem, ratio_tip, resid;
    double U_fn, U_fs, U_mb, U_mt, U_tot;
    int steps, rc, i;
    FILE *fp;
    char path[512];
    ChanRow rows[5];
    double tip_fz_full = 0.0;

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    printf("[BendCalib] PARALLEL_MIN bend calib diag; end-force QS; no law change\n");

    if (prototype_initialize(16, 16, 4096, 16384) != 0) return 2;
    rc = setup();
    if (rc != 0) {
        printf("[BendCalib] setup fail %d\n", rc);
        prototype_finalize();
        return 3;
    }
    write_scale_audit();

    rc = run_qs(&tip, &resid, &steps);
    if (rc != 0) {
        prototype_finalize();
        return 4;
    }
    tip_EB = tip_eb();
    EI_eb = E_MAT * I_cont();
    EI_dem = fabs(FZ) * L_BEAM * L_BEAM * L_BEAM / (3.0 * fabs(tip) + 1e-30);
    ratio_tip = fabs(tip_EB) / (fabs(tip) + 1e-30);
    printf("[BendCalib] tip=%.6e tip_EB=%.6e |tip_EB/tip|=%.4f EI_dem/EI=%.4f\n",
           tip, tip_EB, ratio_tip, EI_dem / EI_eb);

    write_xw();
    zero_vel();
    pe_channels(&U_fn, &U_fs, &U_mb, &U_mt);
    U_tot = U_fn + U_fs + U_mb + U_mt;

    rows[0] = (ChanRow){"Full", 1, 1, 1, 1, 0, 0, 0, 0, 0, 0};
    rows[1] = (ChanRow){"Fn_only", 1, 0, 0, 0, 0, 0, 0, 0, 0, 0};
    rows[2] = (ChanRow){"Fs_only", 0, 1, 0, 0, 0, 0, 0, 0, 0, 0};
    rows[3] = (ChanRow){"Mb_only", 0, 0, 1, 0, 0, 0, 0, 0, 0, 0};
    rows[4] = (ChanRow){"Mt_only", 0, 0, 0, 1, 0, 0, 0, 0, 0, 0};

    for (i = 0; i < 5; ++i) {
        set_enables(rows[i].fn, rows[i].fs, rows[i].mb, rows[i].mt);
        eval_frozen(&rows[i].tip_fz, &rows[i].Rz,
                    &rows[i].max_fn, &rows[i].max_fs,
                    &rows[i].max_mb, &rows[i].max_mt);
        if (i == 0) tip_fz_full = rows[i].tip_fz;
        printf("[BendCalib] %s tip_Fz=%.4e Rz=%.4e maxFs=%.3e maxMb=%.3e\n",
               rows[i].name, rows[i].tip_fz, rows[i].Rz,
               rows[i].max_fs, rows[i].max_mb);
    }
    set_enables(1, 1, 1, 1); /* restore formal */

    snprintf(path, sizeof(path), "%s/report/channel_frozen.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "channel,tip_Fz_bond,Rz_fixed,frac_tipFz_of_Full,"
                    "max_fn,max_fs,max_mb,max_mt,NOTE\n");
        for (i = 0; i < 5; ++i) {
            double frac = (fabs(tip_fz_full) > 1e-30)
                              ? (rows[i].tip_fz / tip_fz_full) : 0.0;
            fprintf(fp, "%s,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
                        "frozen_QS_field_NOT_physical_EI\n",
                    rows[i].name, rows[i].tip_fz, rows[i].Rz, frac,
                    rows[i].max_fn, rows[i].max_fs, rows[i].max_mb,
                    rows[i].max_mt);
        }
        fclose(fp);
    }

    snprintf(path, sizeof(path), "%s/report/energy_partition.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "channel,U,frac_of_Utot,NOTE\n");
        fprintf(fp, "Fn,%.16e,%.16e,linear_energy_on_frozen_QS\n",
                U_fn, U_fn / (U_tot + 1e-30));
        fprintf(fp, "Fs,%.16e,%.16e,linear_energy_on_frozen_QS\n",
                U_fs, U_fs / (U_tot + 1e-30));
        fprintf(fp, "Mb,%.16e,%.16e,linear_energy_on_frozen_QS\n",
                U_mb, U_mb / (U_tot + 1e-30));
        fprintf(fp, "Mt,%.16e,%.16e,linear_energy_on_frozen_QS\n",
                U_mt, U_mt / (U_tot + 1e-30));
        fprintf(fp, "Total,%.16e,1.0,sum_ok_for_energy_NOT_for_EI\n", U_tot);
        fclose(fp);
    }

    snprintf(path, sizeof(path), "%s/report/bend_calib.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "tag=bend_calib_diag\n");
        fprintf(fp, "PARALLEL_MIN v0.1 UNCHANGED; end-force QS; no T10/V2/BR2\n");
        fprintf(fp, "sp=0.005 2x2 P=-1N L=1 W=H=0.01 E=6e10 nu=0.2\n\n");

        fprintf(fp, "=== Macro EI from tip (physical equivalent) ===\n");
        fprintf(fp, "tip_DEM=%.16e\n", tip);
        fprintf(fp, "tip_EB =%.16e\n", tip_EB);
        fprintf(fp, "|tip_EB/tip_DEM|=%.6f\n", ratio_tip);
        fprintf(fp, "EI_EB =%.16e\n", EI_eb);
        fprintf(fp, "EI_dem=|P|L^3/(3|tip|)=%.16e\n", EI_dem);
        fprintf(fp, "EI_dem/EI_EB=%.6f  (same as tip ratio if tip~PL^3/3EI)\n",
                EI_dem / EI_eb);
        fprintf(fp, "resid=%.3e steps=%d\n\n", resid, steps);

        fprintf(fp, "=== Frozen-QS channel FORCE diagnostic ===\n");
        fprintf(fp, "WARNING: fractions are on FIXED displacement/us/thb from Full QS.\n");
        fprintf(fp, "Do NOT interpret channel tip_Fz as EI_i, and do NOT sum them as EI.\n");
        fprintf(fp, "Linear force channels: tip_Fz_i may sum toward tip_Fz_Full.\n");
        for (i = 0; i < 5; ++i) {
            double frac = (fabs(tip_fz_full) > 1e-30)
                              ? (rows[i].tip_fz / tip_fz_full) : 0.0;
            fprintf(fp, "  %-8s tip_Fz=%.6e  frac_of_Full=%.4f  Rz=%.6e\n",
                    rows[i].name, rows[i].tip_fz, frac, rows[i].Rz);
        }

        fprintf(fp, "\n=== Frozen-QS ENERGY partition (linear; may sum to U_tot) ===\n");
        fprintf(fp, "Also NOT physical EI pieces.\n");
        fprintf(fp, "  U_Fn=%.6e (%.2f%%)\n", U_fn, 100.0 * U_fn / (U_tot + 1e-30));
        fprintf(fp, "  U_Fs=%.6e (%.2f%%)\n", U_fs, 100.0 * U_fs / (U_tot + 1e-30));
        fprintf(fp, "  U_Mb=%.6e (%.2f%%)\n", U_mb, 100.0 * U_mb / (U_tot + 1e-30));
        fprintf(fp, "  U_Mt=%.6e (%.2f%%)\n", U_mt, 100.0 * U_mt / (U_tot + 1e-30));
        fprintf(fp, "  U_tot=%.6e\n\n", U_tot);

        fprintf(fp, "=== Source of ~24.6 stiff factor (interpretation) ===\n");
        fprintf(fp, "Measured EI_dem/EI_EB ~= |tip_EB/tip| ~= %.2f\n", ratio_tip);
        fprintf(fp, "Scale: EA_est/EA = (ny*nz)*pi*R^2/(W*H) = pi/4 ~= 0.785 (axial soft),\n");
        fprintf(fp, "so axial calib is NOT the 24x bending stiffening source.\n");
        fprintf(fp, "On this QS field, see which frozen channel dominates tip_Fz/energy:\n");
        fprintf(fp, "that channel carries most of the restoring work under the DEM mode shape.\n");
        fprintf(fp, "Mb uses I=pi Rb^4/4 per bond; lattice+Fs(contact) together set macro EI.\n");
        fprintf(fp, "See scale_audit.txt and channel_frozen.csv.\n");
        fclose(fp);
    }

    snprintf(path, sizeof(path), "%s/report/ei_macro.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "tip_dem,tip_eb,tip_eb_over_tip,EI_eb,EI_dem,EI_dem_over_EI,resid,steps\n");
        fprintf(fp, "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%d\n",
                tip, tip_EB, ratio_tip, EI_eb, EI_dem, EI_dem / EI_eb, resid, steps);
        fclose(fp);
    }

    prototype_finalize();
    free(g_x0); free(g_y0); free(g_z0);
    printf("[BendCalib] DONE out=%s/report/bend_calib.txt\n", OUT_DIR);
    return 0;
}
