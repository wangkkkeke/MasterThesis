/*
 * M1 Calibration Driver (independent specimen — NOT BR2 geometry)
 *
 * Lock: docs/Calibration_Baseline_Lock_20260826/
 *   SPACING=0.004, R=0.002, DISTANCE, rcut=1.05*SPACING
 *   W=0.048, H=0.100 (12x25 SC integer-aligned)
 *   Calibration specimen ≠ BR2 specimen
 *
 * Modes (exactly one):
 *   CALIB_M1_ELASTIC         — immortal Ft; kn/ks -> E_model, nu_model
 *   CALIB_M1_DIRECT_TENSION  — Ft* candidate (no retune in v0; observation only)
 *
 * kn/ks are CALIBRATABLE working points (not locked material finals).
 * M1 is a clean discrete baseline, NOT random-dense equivalent.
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

#if defined(CALIB_M1_ELASTIC) && defined(CALIB_M1_DIRECT_TENSION)
#error "Choose exactly one of CALIB_M1_ELASTIC / CALIB_M1_DIRECT_TENSION"
#endif
#if !defined(CALIB_M1_ELASTIC) && !defined(CALIB_M1_DIRECT_TENSION)
#error "Define CALIB_M1_ELASTIC or CALIB_M1_DIRECT_TENSION"
#endif

/* ---- M1 geometry lock (integer-aligned SC) ---- */
#define SPACING     0.004
#define R_SPH       (0.5 * SPACING)   /* 0.002 */
#define NX          12
#define NY          25
#define NZ          1
#define CAL_W       ((NX - 1) * SPACING + 2.0 * R_SPH)  /* 0.048 */
#define CAL_H       ((NY - 1) * SPACING + 2.0 * R_SPH)  /* 0.100 */
#define CAL_THICKNESS 0.005
#define CAL_RHO     2000.0
#define RCUT_FAC    1.05
#define RCUT        (RCUT_FAC * SPACING)

/* CALIBRATABLE working points (observation chain; not material finals) */
#ifndef CAL_KN
#define CAL_KN      (60.0e9 * SPACING)  /* 2.4e8; E_cont*SPACING recipe */
#endif
#ifndef CAL_KS
#define CAL_KS      0.0                 /* first round: isolate kn */
#endif

#define FT_IMMORTAL 1.0e12
#ifndef FT_BREAK
#define FT_BREAK    500.0               /* T2 placeholder only; not Ft* lock */
#endif

#define DEM_DAMP        0.995
#define GRIP_LAYERS     2.0
#define SAMPLE_EVERY    200
#define STEPS_CAP       800000
#define EPS_A_MAX_ELAS  5.0e-4
#define EPS_A_SAFE_TENS 1.0e-2
#define V_LOAD          2.0e-2
#define QS_MASS_FAC     1.0e3
#define TEN_POSTPEAK_FRAC 0.70
#define TEN_CASCADE_N     3
#define TEN_NMIN_BROKEN   3

#ifdef CALIB_M1_ELASTIC
#define OUT_ROOT "Result/CALIB_M1_elastic"
#else
#define OUT_ROOT "Result/CALIB_M1_tension"
#endif

/* E-target discipline (do not retune kn to chase LDB 68–69 GPa in M1):
 *   60 GPa  = current continuum case assumption / kn recipe anchor
 *   68–69 GPa = LDB literature contrast only
 * M1 round-1 builds kn/ks maps; final E target is a later material decision. */

static double *g_x0, *g_y0;
static int *g_is_bot, *g_is_top, *g_is_gauge;
static int g_n_bot, g_n_top, g_n_gauge;
static double g_w0_mid;
static char g_outdir[512];

static void ensure_dir(const char *p) { MKDIR(p); }

static void make_outdir(void)
{
    ensure_dir("Result");
#ifdef CALIB_M1_ELASTIC
    /* tag by ks so kn-freeze / ks-scan runs do not overwrite each other */
    snprintf(g_outdir, sizeof(g_outdir), "%s_kn%.3e_ks%.3e", OUT_ROOT,
             (double)CAL_KN, (double)CAL_KS);
#else
    snprintf(g_outdir, sizeof(g_outdir), "%s_Ft%.0f_kn%.3e_ks%.3e", OUT_ROOT,
             (double)FT_BREAK, (double)CAL_KN, (double)CAL_KS);
#endif
    ensure_dir(g_outdir);
}

static void write_baseline_txt(void)
{
    char path[640];
    FILE *fp;
    snprintf(path, sizeof(path), "%s/baseline.txt", g_outdir);
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp,
            "Calibration Baseline Lock M1\n"
            "Calibration specimen != BR2 specimen\n"
            "M1 != random-dense equivalent\n"
            "SPACING=%.6e R=%.6e\n"
            "W=%.6e H=%.6e thickness=%.6e\n"
            "NX=%d NY=%d NZ=%d\n"
            "bond_policy=DISTANCE rcut_fac=%.3f rcut=%.6e\n"
            "kn=%.6e ks=%.6e (CALIBRATABLE working points)\n"
            "mech=SPRING_CENTER pp_law=BOND_LED\n",
            SPACING, R_SPH, CAL_W, CAL_H, CAL_THICKNESS, NX, NY, NZ, RCUT_FAC,
            RCUT, (double)CAL_KN, (double)CAL_KS);
#ifdef CALIB_M1_ELASTIC
    fprintf(fp, "mode=ELASTIC Ft=immortal\n");
#else
    fprintf(fp, "mode=DIRECT_TENSION Ft_break=%.6e (candidate; not Ft* lock)\n",
            (double)FT_BREAK);
#endif
    fclose(fp);
}

static int capture_x0(void)
{
    int i;
    g_x0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!g_x0 || !g_y0) return -1;
    for (i = 0; i < sphere_num; ++i) {
        g_x0[i] = sphere_x[i];
        g_y0[i] = sphere_y[i];
    }
    return 0;
}

static void mark_grips(void)
{
    int i;
    double ymin = 1e300, ymax = -1e300;
    double grip_h, y_lo, y_hi, xmin = 1e300, xmax = -1e300;
    g_n_bot = g_n_top = g_n_gauge = 0;
    g_is_bot = (int *)calloc((size_t)sphere_num, sizeof(int));
    g_is_top = (int *)calloc((size_t)sphere_num, sizeof(int));
    g_is_gauge = (int *)calloc((size_t)sphere_num, sizeof(int));
    if (!g_is_bot || !g_is_top || !g_is_gauge) return;
    for (i = 0; i < sphere_num; ++i) {
        if (g_y0[i] < ymin) ymin = g_y0[i];
        if (g_y0[i] > ymax) ymax = g_y0[i];
    }
    grip_h = GRIP_LAYERS * 2.0 * R_SPH;
    for (i = 0; i < sphere_num; ++i) {
        if (g_y0[i] - ymin <= grip_h + 1e-12) {
            g_is_bot[i] = 1;
            g_n_bot++;
            sphere_motion_mode[i] = MOTION_UNSET;
        } else if (ymax - g_y0[i] <= grip_h + 1e-12) {
            g_is_top[i] = 1;
            g_n_top++;
            sphere_motion_mode[i] = MOTION_UNSET;
        } else {
            g_is_gauge[i] = 1;
            g_n_gauge++;
            sphere_motion_mode[i] = MOTION_FREE;
        }
    }
    y_lo = -0.1 * CAL_H;
    y_hi = 0.1 * CAL_H;
    g_w0_mid = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        if (!g_is_gauge[i]) continue;
        if (g_y0[i] < y_lo || g_y0[i] > y_hi) continue;
        if (g_x0[i] < xmin) xmin = g_x0[i];
        if (g_x0[i] > xmax) xmax = g_x0[i];
    }
    g_w0_mid = (xmax > xmin) ? (xmax - xmin) : CAL_W;
}

static void dem_damp(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        sphere_vx[i] *= DEM_DAMP;
        sphere_vy[i] *= DEM_DAMP;
        sphere_vz[i] *= DEM_DAMP;
    }
}

static void drive_grips(double uy_bot, double uy_top)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        if (g_is_bot[i]) {
            sphere_x[i] = g_x0[i];
            sphere_y[i] = g_y0[i] + uy_bot;
            sphere_z[i] = 0.0;
            sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
        } else if (g_is_top[i]) {
            sphere_x[i] = g_x0[i];
            sphere_y[i] = g_y0[i] + uy_top;
            sphere_z[i] = 0.0;
            sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
        }
    }
}

static void grip_reaction(double *Fbot, double *Ftop)
{
    int i;
    *Fbot = *Ftop = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        if (g_is_bot[i]) *Fbot += sphere_fy[i];
        if (g_is_top[i]) *Ftop += sphere_fy[i];
    }
}

static void measure_strains(double H0, double *eps_a, double *eps_lat)
{
    int i, nb = 0, nt = 0, n = 0;
    double dy_bot = 0.0, dy_top = 0.0;
    double y_lo = -0.1 * H0, y_hi = 0.1 * H0;
    double xmin = 1e300, xmax = -1e300;
    for (i = 0; i < sphere_num; ++i) {
        if (g_is_bot[i]) {
            dy_bot += sphere_y[i] - g_y0[i];
            nb++;
        }
        if (g_is_top[i]) {
            dy_top += sphere_y[i] - g_y0[i];
            nt++;
        }
    }
    if (nb > 0) dy_bot /= (double)nb;
    if (nt > 0) dy_top /= (double)nt;
    *eps_a = (dy_top - dy_bot) / H0;
    for (i = 0; i < sphere_num; ++i) {
        if (!g_is_gauge[i]) continue;
        if (g_y0[i] < y_lo || g_y0[i] > y_hi) continue;
        if (sphere_x[i] < xmin) xmin = sphere_x[i];
        if (sphere_x[i] > xmax) xmax = sphere_x[i];
        n++;
    }
    if (n >= 4 && g_w0_mid > 0.0)
        *eps_lat = ((xmax - xmin) - g_w0_mid) / g_w0_mid;
    else
        *eps_lat = 0.0;
}

static double compute_dt(void)
{
    double m = CAL_RHO * M_PI * R_SPH * R_SPH * CAL_THICKNESS * QS_MASS_FAC;
    double dt = 0.15 * sqrt(m / ((double)CAL_KN + 1e-30));
    if (dt > 5.0e-7) dt = 5.0e-7;
    if (dt < 1.0e-9) dt = 1.0e-9;
    return dt;
}

static int write_topo_census(void)
{
    char path[640];
    FILE *fp;
    int i, j, z, zsum = 0, zmin = 999999, zmax = 0;
    int *deg;
    deg = (int *)calloc((size_t)sphere_num, sizeof(int));
    if (!deg) return -1;
    for (i = 0; i < bond_num; ++i) {
        int a = bond_sphereA[i], c = bond_sphereB[i];
        if (a < 0 || c < 0) continue;
        deg[a]++;
        deg[c]++;
    }
    for (i = 0; i < sphere_num; ++i) {
        z = deg[i];
        zsum += z;
        if (z < zmin) zmin = z;
        if (z > zmax) zmax = z;
    }
    snprintf(path, sizeof(path), "%s/topo_census.txt", g_outdir);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "Nparticle=%d\n", sphere_num);
        fprintf(fp, "Nbond=%d\n", bond_num);
        fprintf(fp, "Z_mean=%.6f\n",
                sphere_num > 0 ? (double)zsum / (double)sphere_num : 0.0);
        fprintf(fp, "Z_min=%d\n", sphere_num > 0 ? zmin : 0);
        fprintf(fp, "Z_max=%d\n", zmax);
        fprintf(fp, "expect_audit_N=300 expect_audit_Nbond_rcut1p05=563\n");
        fprintf(fp, "policy=DISTANCE rcut=%.6e\n", RCUT);
        fclose(fp);
    }
    printf("[CALIB_M1] topo N=%d Nbonds=%d Z_mean=%.4f Z=[%d,%d] "
           "(audit expect N=300 Nb=563)\n",
           sphere_num, bond_num,
           sphere_num > 0 ? (double)zsum / (double)sphere_num : 0.0, zmin,
           zmax);
    free(deg);
    (void)j;
    return 0;
}

static int setup_m1(void)
{
    int i, b;
    double mass0, xmin, xmax, ymin, ymax, zmin, zmax;

    if (prototype_initialize(8, 8, 4096, 32768) != 0) return -1;

    mass0 = CAL_RHO * M_PI * R_SPH * R_SPH * CAL_THICKNESS;
    xmin = -0.5 * CAL_W;
    xmax = 0.5 * CAL_W;
    ymin = -0.5 * CAL_H;
    ymax = 0.5 * CAL_H;
    zmin = -R_SPH;
    zmax = R_SPH;

    if (sphere_generate_structured_box(xmin, ymin, zmin, xmax, ymax, zmax,
                                       R_SPH, mass0, NX, NY, NZ) != 0)
        return -2;

    for (i = 0; i < sphere_num; ++i) {
        sphere_mass[i] *= QS_MASS_FAC;
        sphere_z[i] = 0.0;
        sphere_vz[i] = 0.0;
    }

    if (capture_x0() != 0) return -3;
    mark_grips();
    if (g_n_bot < 3 || g_n_top < 3) {
        fprintf(stderr, "[CALIB_M1] grip too small bot=%d top=%d\n", g_n_bot,
                g_n_top);
        return -4;
    }

    proto_sphere_radius = R_SPH;
    proto_pack_spacing = SPACING;
    proto_bond_policy = BOND_POLICY_DISTANCE;
    proto_bond_rcut = RCUT;
    proto_bond_gap_tol = 0.0;
    proto_bond_mech_law = BOND_MECH_SPRING_CENTER;
    proto_pp_interaction_law = PP_LAW_BOND_LED;
    bond_num = 0;

    if (bond_search_neighbor() != 0) return -5;
    if (bond_create() != 0) return -6;

    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        int in_grip =
            (g_is_bot[a] || g_is_top[a] || g_is_bot[c] || g_is_top[c]);
        bond_kn[b] = (double)CAL_KN;
        bond_ks[b] = (double)CAL_KS;
        bond_active[b] = BOND_ACTIVE;
#ifdef CALIB_M1_ELASTIC
        (void)in_grip;
        bond_ft[b] = FT_IMMORTAL;
#else
        bond_ft[b] = in_grip ? FT_IMMORTAL : (double)FT_BREAK;
#endif
    }

    write_topo_census();
    printf("[CALIB_M1] specimen W=%.4f H=%.4f (NOT BR2) N=%d bot=%d top=%d "
           "gauge=%d kn=%.3e ks=%.3e\n",
           CAL_W, CAL_H, sphere_num, g_n_bot, g_n_top, g_n_gauge,
           (double)CAL_KN, (double)CAL_KS);
    return 0;
}

#ifdef CALIB_M1_ELASTIC
static int run_elastic(void)
{
    FILE *fp, *fit;
    char path[640];
    int step;
    double dt, H0 = CAL_H, A = CAL_W * CAL_THICKNESS;
    double uy = 0.0, eps_a, eps_lat, Fbot, Ftop, F, sig;
    double sxe = 0.0, see = 0.0, sx = 0.0, se = 0.0;
    int nfit = 0;
    double E_fit = 0.0, nu_fit = 0.0;

    dt = compute_dt();
    proto_dt = dt;
    snprintf(path, sizeof(path), "%s/sigma_eps.csv", g_outdir);
    fp = fopen(path, "w");
    if (!fp) return -1;
    fprintf(fp, "step,uy,eps_a,eps_lat,F_avg,sigma,nu_inst\n");

    for (step = 0; step <= STEPS_CAP; ++step) {
        uy = V_LOAD * proto_dt * (double)step;
        drive_grips(+0.5 * uy, -0.5 * uy);
        sphere_clear_force();
        bond_compute_force();
        dem_step();
        drive_grips(+0.5 * uy, -0.5 * uy);
        dem_damp();
        if (step % SAMPLE_EVERY == 0) {
            sphere_clear_force();
            bond_compute_force();
            grip_reaction(&Fbot, &Ftop);
            F = 0.5 * (fabs(Fbot) + fabs(Ftop));
            measure_strains(H0, &eps_a, &eps_lat);
            eps_a = fabs(eps_a);
            sig = F / A;
            fprintf(fp, "%d,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e\n", step, uy, eps_a,
                    eps_lat, F, sig,
                    (fabs(eps_a) > 1e-12) ? (-eps_lat / eps_a) : 0.0);
            if (eps_a >= 0.1 * EPS_A_MAX_ELAS &&
                eps_a <= 0.4 * EPS_A_MAX_ELAS) {
                sxe += sig * eps_a;
                see += eps_a * eps_a;
                sx += sig;
                se += eps_a;
                nu_fit += (fabs(eps_a) > 1e-12) ? (-eps_lat / eps_a) : 0.0;
                nfit++;
            }
            if (step % (SAMPLE_EVERY * 20) == 0)
                printf("[ELAS] step=%d eps_a=%.3e sigma=%.3e\n", step, eps_a,
                       sig);
        }
        proto_time += dt;
        if (fabs(uy) / H0 >= EPS_A_MAX_ELAS) break;
    }
    fclose(fp);

    if (nfit >= 3 && see > 0.0) {
        double den = (double)nfit * see - se * se;
        if (fabs(den) > 1e-30)
            E_fit = ((double)nfit * sxe - sx * se) / den;
        nu_fit /= (double)nfit;
    }

    snprintf(path, sizeof(path), "%s/E_nu_fit.csv", g_outdir);
    fit = fopen(path, "w");
    if (fit) {
        fprintf(fit,
                "kn,ks,E_model,nu_model,nfit,SPACING,rcut,W,H,note\n");
        fprintf(fit,
                "%.6e,%.6e,%.6e,%.6e,%d,%.6e,%.6e,%.6e,%.6e,"
                "M1_SC_DISTANCE_CALIBRATABLE_kn_ks_not_final\n",
                (double)CAL_KN, (double)CAL_KS, E_fit, nu_fit, nfit, SPACING,
                RCUT, CAL_W, CAL_H);
        fclose(fit);
    }
    printf("[ELAS] DONE E_model=%.4e Pa nu_model=%.4f nfit=%d "
           "kn=%.3e ks=%.3e (CALIBRATABLE; M1 baseline only)\n",
           E_fit, nu_fit, nfit, (double)CAL_KN, (double)CAL_KS);
    return 0;
}
#endif

#ifdef CALIB_M1_DIRECT_TENSION
static int run_direct_tension(void)
{
    FILE *fp, *sum;
    char path[640];
    int step, first_break = -1, first_a = -1, first_c = -1;
    int end_effect = 0;
    int n_broken_final = 0, valid = 0, censor = 0;
    int cascade = 0, nb_prev = -1;
    double F_prev = -1.0;
    double dt, H0 = CAL_H, A = CAL_W * CAL_THICKNESS;
    double uy = 0.0, eps_a, eps_lat, Fbot, Ftop, F, sig;
    double Ppeak = 0.0, eps_peak = 0.0, y_break = 0.0;
    const char *stop_reason = "steps_cap";

    dt = compute_dt();
    proto_dt = dt;
    snprintf(path, sizeof(path), "%s/sigma_eps.csv", g_outdir);
    fp = fopen(path, "w");
    if (!fp) return -1;
    fprintf(fp, "step,uy,eps_a,eps_lat,F_avg,sigma,n_broken\n");

    for (step = 0; step <= STEPS_CAP; ++step) {
        uy = V_LOAD * proto_dt * (double)step;
        drive_grips(-0.5 * uy, +0.5 * uy);
        sphere_clear_force();
        bond_compute_force();
        bond_check_break(step);
        dem_step();
        drive_grips(-0.5 * uy, +0.5 * uy);
        dem_damp();

        if (first_break < 0) {
            int b;
            for (b = 0; b < bond_num; ++b) {
                if (bond_active[b] == BOND_BROKEN &&
                    bond_break_step[b] == step) {
                    first_break = step;
                    first_a = bond_sphereA[b];
                    first_c = bond_sphereB[b];
                    y_break = 0.5 * (sphere_y[first_a] + sphere_y[first_c]);
                    if (g_is_bot[first_a] || g_is_top[first_a] ||
                        g_is_bot[first_c] || g_is_top[first_c])
                        end_effect = 1;
                    break;
                }
            }
        }

        if (step % SAMPLE_EVERY == 0 || first_break == step) {
            int nb = 0, b;
            sphere_clear_force();
            bond_compute_force();
            grip_reaction(&Fbot, &Ftop);
            F = 0.5 * (fabs(Fbot) + fabs(Ftop));
            measure_strains(H0, &eps_a, &eps_lat);
            eps_a = fabs(eps_a);
            sig = F / A;
            for (b = 0; b < bond_num; ++b)
                if (bond_active[b] == BOND_BROKEN) nb++;
            n_broken_final = nb;
            fprintf(fp, "%d,%.6e,%.6e,%.6e,%.6e,%.6e,%d\n", step, uy, eps_a,
                    eps_lat, F, sig, nb);
            if (F > Ppeak) {
                Ppeak = F;
                eps_peak = eps_a;
            }
            if (nb_prev >= 0 && nb > nb_prev && F_prev >= 0.0 && F < F_prev &&
                first_break >= 0)
                cascade++;
            else
                cascade = 0;
            nb_prev = nb;
            F_prev = F;
            if (Ppeak > 0.0 && first_break >= 0 &&
                F < TEN_POSTPEAK_FRAC * Ppeak) {
                stop_reason = "post_peak";
                break;
            }
            if (cascade >= TEN_CASCADE_N) {
                stop_reason = "cascade";
                break;
            }
        }
        proto_time += dt;
        if (fabs(uy) / H0 >= EPS_A_SAFE_TENS) {
            if (first_break < 0 || n_broken_final < 1) {
                stop_reason = "safety_censor_no_failure";
                censor = 1;
            } else {
                stop_reason = "safety_cap_with_breaks";
            }
            break;
        }
    }
    fclose(fp);

    valid = 1;
    if (censor || first_break < 0 || n_broken_final < TEN_NMIN_BROKEN ||
        end_effect)
        valid = 0;
    else if (strcmp(stop_reason, "post_peak") != 0 &&
             strcmp(stop_reason, "cascade") != 0)
        valid = 0;

    snprintf(path, sizeof(path), "%s/tension_summary.csv", g_outdir);
    sum = fopen(path, "w");
    if (sum) {
        fprintf(sum,
                "Ft_micro,Ppeak,sigma_t_macro,eps_peak,first_break_step,"
                "y_break,end_effect,n_broken_final,censor,stop_reason,valid,"
                "kn,ks,note\n");
        fprintf(sum,
                "%.6e,%.6e,%.6e,%.6e,%d,%.6e,%d,%d,%d,%s,%d,%.6e,%.6e,"
                "M1_T2_candidate_not_Ft_star_lock\n",
                (double)FT_BREAK, Ppeak, Ppeak / A, eps_peak, first_break,
                y_break, end_effect, n_broken_final, censor, stop_reason,
                valid, (double)CAL_KN, (double)CAL_KS);
        fclose(sum);
    }
    printf("[TEN] Ft=%.0f sigma_t=%.4e peakF=%.4e nb=%d valid=%d "
           "(T2 scaffold; do not treat as Ft* lock)\n",
           (double)FT_BREAK, Ppeak / A, Ppeak, n_broken_final, valid);
    return 0;
}
#endif

int main(void)
{
    make_outdir();
    write_baseline_txt();
    printf("[CALIB_M1] out=%s\n", g_outdir);
    printf("[CALIB_M1] Calibration specimen != BR2 specimen\n");
    printf("[CALIB_M1] M1 SC+DISTANCE rcut=1.05; NOT random-dense equivalent\n");
    printf("[CALIB_M1] kn=%.3e ks=%.3e CALIBRATABLE working points\n",
           (double)CAL_KN, (double)CAL_KS);
    if (setup_m1() != 0) {
        fprintf(stderr, "[CALIB_M1] setup failed\n");
        return 1;
    }
#ifdef CALIB_M1_ELASTIC
    if (run_elastic() != 0) return 2;
#else
    if (run_direct_tension() != 0) return 2;
#endif
    prototype_finalize();
    return 0;
}
