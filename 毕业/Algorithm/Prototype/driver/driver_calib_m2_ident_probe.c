/*
 * M2 identifiability probe (NOT a calibration driver).
 * Question: under random-dense rect packing, can DISTANCE bonding yield a
 * network where shear (ks) participates under uniaxial load and nu responds?
 *
 * Outputs under Result/CALIB_M2_ident_probe/
 * Does not freeze Ft / does not claim E-nu calibration.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "proto_types.h"
#include "sphere_pack_rect_dense.h"
#include "candidate_pair.h"
#include "interaction_build.h"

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

#define SPACING     0.004
#define CAL_W       0.048
#define CAL_H       0.100
#define CAL_THICKNESS 0.005
#define CAL_RHO     2000.0
#define CAL_PHI     0.84
#define R_MIN       0.0016
#define R_MAX       0.0024
#define SEED        20260819u
#define KN          2.4e8
#define QS_MASS_FAC 1.0e3
#define GRIP_LAYERS 2.0
#define ALPHA_BOND  1.05   /* PENDING DECISION semantics: d <= α(Ri+Rj) */
#define OUT_DIR     "Result/CALIB_M2_ident_probe"

static double *g_x0, *g_y0, g_Rmean, g_w0_mid;
static int *g_is_bot, *g_is_top, *g_is_gauge;
static int g_n_bot, g_n_top, g_n_gauge;

static void ensure_dir(const char *p) { MKDIR(p); }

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
    double ymin = 1e300, ymax = -1e300, grip_h;
    double y_lo, y_hi, xmin = 1e300, xmax = -1e300;
    g_n_bot = g_n_top = g_n_gauge = 0;
    g_is_bot = (int *)calloc((size_t)sphere_num, sizeof(int));
    g_is_top = (int *)calloc((size_t)sphere_num, sizeof(int));
    g_is_gauge = (int *)calloc((size_t)sphere_num, sizeof(int));
    if (!g_is_bot || !g_is_top || !g_is_gauge) return;
    for (i = 0; i < sphere_num; ++i) {
        if (g_y0[i] < ymin) ymin = g_y0[i];
        if (g_y0[i] > ymax) ymax = g_y0[i];
    }
    grip_h = GRIP_LAYERS * 2.0 * g_Rmean;
    for (i = 0; i < sphere_num; ++i) {
        if (g_y0[i] - ymin <= grip_h + 1e-12) {
            g_is_bot[i] = 1; g_n_bot++;
            sphere_motion_mode[i] = MOTION_UNSET;
        } else if (ymax - g_y0[i] <= grip_h + 1e-12) {
            g_is_top[i] = 1; g_n_top++;
            sphere_motion_mode[i] = MOTION_UNSET;
        } else {
            g_is_gauge[i] = 1; g_n_gauge++;
            sphere_motion_mode[i] = MOTION_FREE;
        }
    }
    y_lo = -0.1 * CAL_H;
    y_hi = 0.1 * CAL_H;
    for (i = 0; i < sphere_num; ++i) {
        if (!g_is_gauge[i]) continue;
        if (g_y0[i] < y_lo || g_y0[i] > y_hi) continue;
        if (g_x0[i] < xmin) xmin = g_x0[i];
        if (g_x0[i] > xmax) xmax = g_x0[i];
    }
    g_w0_mid = (xmax > xmin) ? (xmax - xmin) : CAL_W;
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

static void dem_damp(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        sphere_vx[i] *= 0.995;
        sphere_vy[i] *= 0.995;
        sphere_vz[i] *= 0.995;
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

static void measure_strains(double *eps_a, double *eps_lat)
{
    int i, nb = 0, nt = 0, n = 0;
    double dy_bot = 0.0, dy_top = 0.0;
    double y_lo = -0.1 * CAL_H, y_hi = 0.1 * CAL_H;
    double xmin = 1e300, xmax = -1e300;
    for (i = 0; i < sphere_num; ++i) {
        if (g_is_bot[i]) { dy_bot += sphere_y[i] - g_y0[i]; nb++; }
        if (g_is_top[i]) { dy_top += sphere_y[i] - g_y0[i]; nt++; }
    }
    if (nb > 0) dy_bot /= (double)nb;
    if (nt > 0) dy_top /= (double)nt;
    *eps_a = (dy_top - dy_bot) / CAL_H;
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

static void bond_energy_stats(double *En, double *Es, double *sum_us, int *n_shear)
{
    int b;
    *En = *Es = *sum_us = 0.0;
    *n_shear = 0;
    for (b = 0; b < bond_num; ++b) {
        double dx, dy, dz, L, nx, ny, nz, ux, uy, uz, un, us;
        int a, c;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        if (L < 1e-30) continue;
        nx = dx / L; ny = dy / L; nz = dz / L;
        *En += 0.5 * bond_kn[b] * (L - bond_L0[b]) * (L - bond_L0[b]);
        ux = dx - bond_rx0[b];
        uy = dy - bond_ry0[b];
        uz = dz - bond_rz0[b];
        un = ux * nx + uy * ny + uz * nz;
        us = sqrt((ux - un * nx) * (ux - un * nx) +
                  (uy - un * ny) * (uy - un * ny) +
                  (uz - un * nz) * (uz - un * nz));
        *sum_us += us;
        if (us > 1e-16) (*n_shear)++;
        if (bond_ks[b] > 0.0)
            *Es += 0.5 * bond_ks[b] * us * us;
    }
}

static void write_orient_hist(FILE *fp)
{
    int b, k;
    int hist[18];
    double dx, dy, ang, bin;
    memset(hist, 0, sizeof(hist));
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        ang = atan2(fabs(dy), fabs(dx)); /* [0, pi/2] */
        if (ang < 0.0) ang = 0.0;
        if (ang > 0.5 * M_PI) ang = 0.5 * M_PI;
        k = (int)floor(ang / (0.5 * M_PI) * 18.0);
        if (k < 0) k = 0;
        if (k > 17) k = 17;
        hist[k]++;
    }
    fprintf(fp, "orient_bin_deg_lo,orient_bin_deg_hi,count\n");
    bin = 90.0 / 18.0;
    for (k = 0; k < 18; ++k)
        fprintf(fp, "%.2f,%.2f,%d\n", k * bin, (k + 1) * bin, hist[k]);
}

static int pack_once(RectDensePackReport *prep)
{
    RectDensePackConfig cfg;
    int i;
    memset(&cfg, 0, sizeof(cfg));
    cfg.cx = 0.0;
    cfg.cy = 0.0;
    cfg.half_w = 0.5 * CAL_W;
    cfg.half_h = 0.5 * CAL_H;
    cfg.R_min = R_MIN;
    cfg.R_max = R_MAX;
    cfg.rho = CAL_RHO;
    cfg.thickness = CAL_THICKNESS;
    cfg.phi_target = CAL_PHI;
    cfg.seed = SEED;
    cfg.sep_eps = 1.0e-9;
    /* Align toward disk L1 successful jam settings (rect specimen still) */
    cfg.s_start = 0.85;
    cfg.ds_init = 0.02;
    cfg.ds_tol = 1.0e-4;
    cfg.max_stage = 200;
    cfg.max_recov = 600;
    cfg.iter_per_stage = 2000;
    cfg.shake_frac = 0.08;
    cfg.shake_per_level = 4;
    cfg.max_insert = 400; /* enable void-fill densification (same R family) */
    cfg.void_step_div = 4;
    cfg.drift_frac = 0.25; /* recovery-only; no terminal drift */
    if (prototype_initialize(8, 8, 6000, 120000) != 0) return -1;
    if (sphere_generate_rect_random_dense(&cfg, prep) != 0) return -2;
    g_Rmean = prep->R_mean;
    for (i = 0; i < sphere_num; ++i) {
        sphere_mass[i] *= QS_MASS_FAC;
        sphere_z[i] = 0.0;
        sphere_vz[i] = 0.0;
        sphere_motion_mode[i] = MOTION_FREE;
        sphere_region[i] = REGION_DEM;
    }
    if (capture_x0() != 0) return -3;
    mark_grips();
    return 0;
}

static int install_distance(double rcut)
{
    int b;
    bond_num = 0;
    if (bond_sphereA) bond_sphereA[0] = -1;
    if (bond_sphereB) bond_sphereB[0] = -1;
    proto_bond_policy = BOND_POLICY_DISTANCE;
    proto_bond_rcut = rcut;
    proto_bond_gap_tol = 0.0;
    proto_bond_mech_law = BOND_MECH_SPRING_CENTER;
    proto_pp_interaction_law = PP_LAW_BOND_LED;
    proto_sphere_radius = g_Rmean;
    proto_pack_spacing = SPACING;
    if (bond_search_neighbor() != 0) return -1;
    if (bond_create() != 0) return -2;
    for (b = 0; b < bond_num; ++b) {
        bond_kn[b] = KN;
        bond_ks[b] = 0.0;
        bond_ft[b] = 1.0e12;
        bond_active[b] = BOND_ACTIVE;
    }
    return 0;
}

static int install_alpha(double alpha)
{
    CandidateList cands;
    int i, j, b;
    bond_num = 0;
    if (bond_sphereA) bond_sphereA[0] = -1;
    if (bond_sphereB) bond_sphereB[0] = -1;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_rcut = 0.0;
    proto_bond_gap_tol = 0.0;
    proto_bond_mech_law = BOND_MECH_SPRING_CENTER;
    proto_pp_interaction_law = PP_LAW_BOND_LED;
    if (candidate_list_init(&cands, proto_cap_bond) != 0) return -1;
    for (i = 0; i < sphere_num; ++i) {
        for (j = i + 1; j < sphere_num; ++j) {
            double dx = sphere_x[i] - sphere_x[j];
            double dy = sphere_y[i] - sphere_y[j];
            double dz = sphere_z[i] - sphere_z[j];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            double sumR = sphere_radius[i] + sphere_radius[j];
            double gap = d - sumR;
            if (sumR <= 0.0) continue;
            if (d > alpha * sumR) continue;
            if (candidate_list_push(&cands, i, j, d, gap, CAND_SRC_CONTACT) !=
                0) {
                candidate_list_free(&cands);
                return -2;
            }
        }
    }
    if (interaction_build_bonds_from_candidates(
            &cands, BUILD_POLICY_LEGACY_BOND_1TO1) != 0) {
        candidate_list_free(&cands);
        return -3;
    }
    candidate_list_free(&cands);
    if (bond_create() != 0) return -4;
    for (b = 0; b < bond_num; ++b) {
        bond_kn[b] = KN;
        bond_ks[b] = 0.0;
        bond_ft[b] = 1.0e12;
        bond_active[b] = BOND_ACTIVE;
    }
    printf("[M2_IDENT] ALPHA bonds alpha=%.3f n_bond=%d\n", alpha, bond_num);
    return 0;
}

static void z_stats(double *Zmean, int *Zmin, int *Zmax)
{
    int i, z, zsum = 0;
    int *deg = (int *)calloc((size_t)sphere_num, sizeof(int));
    *Zmin = 999999;
    *Zmax = 0;
    for (i = 0; i < bond_num; ++i) {
        deg[bond_sphereA[i]]++;
        deg[bond_sphereB[i]]++;
    }
    for (i = 0; i < sphere_num; ++i) {
        z = deg[i];
        zsum += z;
        if (z < *Zmin) *Zmin = z;
        if (z > *Zmax) *Zmax = z;
    }
    *Zmean = sphere_num > 0 ? (double)zsum / (double)sphere_num : 0.0;
    free(deg);
}

static int smoke_elastic(double ks, double eps_target, double *E_out,
                         double *nu_out, double *En, double *Es,
                         double *sum_us, int *n_shear)
{
    int b, step, nfit = 0;
    double dt, uy = 0.0, eps_a, eps_lat, Fbot, Ftop, F, sig;
    double sxe = 0.0, see = 0.0, sx = 0.0, se = 0.0, nu_acc = 0.0;
    double A = CAL_W * CAL_THICKNESS;
    double m = CAL_RHO * M_PI * g_Rmean * g_Rmean * CAL_THICKNESS * QS_MASS_FAC;
    const double V_LOAD = 2.0e-2;
    const int SAMPLE = 200;

    for (b = 0; b < bond_num; ++b) {
        bond_ks[b] = ks;
        bond_kn[b] = KN;
    }
    /* reset positions */
    {
        int i;
        for (i = 0; i < sphere_num; ++i) {
            sphere_x[i] = g_x0[i];
            sphere_y[i] = g_y0[i];
            sphere_z[i] = 0.0;
            sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
        }
    }
    dt = 0.15 * sqrt(m / (KN + 1e-30));
    if (dt > 5e-7) dt = 5e-7;
    if (dt < 1e-9) dt = 1e-9;
    proto_dt = dt;

    for (step = 0; step < 400000; ++step) {
        uy = V_LOAD * dt * (double)step;
        drive_grips(+0.5 * uy, -0.5 * uy);
        sphere_clear_force();
        bond_compute_force();
        dem_step();
        drive_grips(+0.5 * uy, -0.5 * uy);
        dem_damp();
        if (step % SAMPLE == 0) {
            sphere_clear_force();
            bond_compute_force();
            grip_reaction(&Fbot, &Ftop);
            F = 0.5 * (fabs(Fbot) + fabs(Ftop));
            measure_strains(&eps_a, &eps_lat);
            eps_a = fabs(eps_a);
            sig = F / A;
            if (eps_a >= 0.1 * eps_target && eps_a <= 0.4 * eps_target) {
                sxe += sig * eps_a;
                see += eps_a * eps_a;
                sx += sig;
                se += eps_a;
                nu_acc += (eps_a > 1e-12) ? (-eps_lat / eps_a) : 0.0;
                nfit++;
            }
        }
        if (fabs(uy) / CAL_H >= eps_target) break;
    }
    bond_energy_stats(En, Es, sum_us, n_shear);
    *E_out = 0.0;
    *nu_out = 0.0;
    if (nfit >= 3 && see > 0.0) {
        double den = (double)nfit * see - se * se;
        if (fabs(den) > 1e-30)
            *E_out = ((double)nfit * sxe - sx * se) / den;
        *nu_out = nu_acc / (double)nfit;
    }
    return nfit;
}

int main(void)
{
    RectDensePackReport prep;
    FILE *fp, *fo;
    char path[512];
    double Zmean;
    int Zmin, Zmax;
    double rcut_A, rcut_B;
    double E0, nu0, En0, Es0, us0, E1, nu1, En1, Es1, us1;
    int nsh0, nsh1, nfit0, nfit1;

    ensure_dir("Result");
    ensure_dir(OUT_DIR);

    printf("[M2_IDENT] pack phi_target=%.2f W=%.3f H=%.3f (calib specimen size)\n",
           CAL_PHI, CAL_W, CAL_H);
    if (pack_once(&prep) != 0) {
        fprintf(stderr, "[M2_IDENT] pack failed\n");
        return 1;
    }
    printf("[M2_IDENT] N=%d phi_jammed=%.4f phi_int=%.4f n_ins=%d "
           "ov_max=%.3e bot=%d top=%d gauge=%d\n",
           sphere_num, prep.phi_jammed, prep.phi_interior, prep.n_inserted,
           prep.overlap_max, g_n_bot, g_n_top, g_n_gauge);

    rcut_A = 1.05 * SPACING;          /* lock-numeric */
    rcut_B = 1.05 * (2.0 * g_Rmean);  /* mean-diameter */

    snprintf(path, sizeof(path), "%s/topo_compare.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (!fp) return 2;
    fprintf(fp,
            "case,policy,rcut,N,phi_jammed,Rmean,Nbond,Z_mean,Z_min,Z_max,"
            "note\n");

    /* A: DISTANCE rcut=1.05*SPACING (diagnostic only — NOT contact scale) */
    if (install_distance(rcut_A) != 0) return 3;
    z_stats(&Zmean, &Zmin, &Zmax);
    fprintf(fp, "A,DISTANCE,%.6e,%d,%.6f,%.6e,%d,%.6f,%d,%d,"
                "rcut=1.05*SPACING_diag_only\n",
            rcut_A, sphere_num, prep.phi_jammed, g_Rmean, bond_num, Zmean,
            Zmin, Zmax);
    snprintf(path, sizeof(path), "%s/orient_A_distance_sp.csv", OUT_DIR);
    fo = fopen(path, "w");
    if (fo) { write_orient_hist(fo); fclose(fo); }

    /* B: DISTANCE rcut=1.05*2Rmean */
    if (install_distance(rcut_B) != 0) return 4;
    z_stats(&Zmean, &Zmin, &Zmax);
    fprintf(fp, "B,DISTANCE,%.6e,%d,%.6f,%.6e,%d,%.6f,%d,%d,"
                "rcut=1.05*2Rmean\n",
            rcut_B, sphere_num, prep.phi_jammed, g_Rmean, bond_num, Zmean,
            Zmin, Zmax);
    snprintf(path, sizeof(path), "%s/orient_B_distance_2Rmean.csv", OUT_DIR);
    fo = fopen(path, "w");
    if (fo) { write_orient_hist(fo); fclose(fo); }

    /* C: d <= α(Ri+Rj) — preferred polydisperse neighbor sense (PENDING Lock) */
    if (install_alpha(ALPHA_BOND) != 0) return 5;
    z_stats(&Zmean, &Zmin, &Zmax);
    fprintf(fp, "C,ALPHA_RiRj,%.6e,%d,%.6f,%.6e,%d,%.6f,%d,%d,"
                "d_le_alpha_sumR_alpha=%.2f\n",
            ALPHA_BOND, sphere_num, prep.phi_jammed, g_Rmean, bond_num, Zmean,
            Zmin, Zmax, ALPHA_BOND);
    snprintf(path, sizeof(path), "%s/orient_C_alpha.csv", OUT_DIR);
    fo = fopen(path, "w");
    if (fo) { write_orient_hist(fo); fclose(fo); }
    fclose(fp);

    printf("[M2_IDENT] using case C alpha network for ks smoke: Nbonds=%d Z=%.3f\n",
           bond_num, Zmean);

    nfit0 = smoke_elastic(0.0, 5.0e-4, &E0, &nu0, &En0, &Es0, &us0, &nsh0);
    nfit1 = smoke_elastic(0.5 * KN, 5.0e-4, &E1, &nu1, &En1, &Es1, &us1, &nsh1);

    snprintf(path, sizeof(path), "%s/ks_smoke.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp,
                "ks,ks_over_kn,E_model,nu_model,nfit,En,Es,sum_us,n_bonds_with_"
                "us,network\n");
        fprintf(fp, "%.6e,0.00,%.6e,%.6e,%d,%.6e,%.6e,%.6e,%d,C_ALPHA_1p05\n",
                0.0, E0, nu0, nfit0, En0, Es0, us0, nsh0);
        fprintf(fp, "%.6e,0.50,%.6e,%.6e,%d,%.6e,%.6e,%.6e,%d,C_ALPHA_1p05\n",
                0.5 * KN, E1, nu1, nfit1, En1, Es1, us1, nsh1);
        fclose(fp);
    }

    snprintf(path, sizeof(path), "%s/verdict.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        int phi_ok =
            (prep.phi_jammed >= 0.83 && prep.phi_jammed <= 0.85);
        int z_ok = (Zmean >= 3.5 && Zmean <= 4.5);
        int ov_ok = (prep.n_overlap_pairs == 0 || prep.overlap_max < 1.0e-12);
        fprintf(fp, "M2 identifiability probe AFTER rect void-fill densify\n");
        fprintf(fp, "NOT calibration; NOT T2; disk L1 is REFERENCE ONLY\n");
        fprintf(fp, "phi_jammed_TRUE=%.6f phi_interior=%.6f target_band=[0.83,0.85]\n",
                prep.phi_jammed, prep.phi_interior);
        fprintf(fp, "N=%d n_inserted=%d Rmean=%.6e s_final=%.6f conv=%d\n",
                sphere_num, prep.n_inserted, g_Rmean, prep.s_final,
                prep.converged);
        fprintf(fp, "overlap_max=%.6e overlap_sum=%.6e n_overlap_pairs=%d\n",
                prep.overlap_max, prep.overlap_sum, prep.n_overlap_pairs);
        fprintf(fp, "caseA SPACING rcut = diagnostic only\n");
        fprintf(fp, "caseB 2Rmean rcut = secondary\n");
        fprintf(fp, "caseC alpha(Ri+Rj)=%.2f = preferred Z sense (PENDING)\n",
                ALPHA_BOND);
        fprintf(fp, "Z_caseC=%.6f (smoke network)\n", Zmean);
        fprintf(fp, "ks=0:  E=%.6e nu=%.6e Es=%.6e sum_us=%.6e n_us=%d\n",
                E0, nu0, Es0, us0, nsh0);
        fprintf(fp, "ks=0.5kn: E=%.6e nu=%.6e Es=%.6e sum_us=%.6e n_us=%d\n",
                E1, nu1, Es1, us1, nsh1);
        fprintf(fp, "nu_responds_to_ks=%s\n",
                (fabs(nu1 - nu0) > 1e-4) ? "YES" : "NO/WEAK");
        fprintf(fp, "ks_enters_energy=%s\n",
                (Es1 > 1e-12 && Es1 > 10.0 * Es0) ? "YES" : "NO/WEAK");
        fprintf(fp, "phi_gate=%s\n",
                phi_ok ? "PASS_BAND"
                : (prep.phi_jammed >= 0.80 ? "NEAR_STILL_SHORT" : "FAIL"));
        fprintf(fp, "overlap_gate=%s\n", ov_ok ? "PASS" : "FAIL");
        fprintf(fp, "Z_caseC_gate=%s\n", z_ok ? "PASS" : "FAIL");
        fprintf(fp,
                "GO_M2_calib_driver=%s\n",
                (phi_ok && z_ok && ov_ok && fabs(nu1 - nu0) > 1e-4 &&
                 Es1 > 1e-12)
                    ? "CONDITIONAL_YES_probe_only"
                    : "NO");
        fclose(fp);
    }

    printf("[M2_IDENT] ks=0    E=%.4e nu=%.4f Es=%.3e us=%.3e\n", E0, nu0, Es0,
           us0);
    printf("[M2_IDENT] ks=0.5kn E=%.4e nu=%.4f Es=%.3e us=%.3e\n", E1, nu1, Es1,
           us1);
    printf("[M2_IDENT] wrote %s\n", OUT_DIR);
    prototype_finalize();
    return 0;
}
