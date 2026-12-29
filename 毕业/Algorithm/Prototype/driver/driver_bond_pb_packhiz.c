/*
 * High-coordination packing vs SC, same PARALLEL_MIN end-force QS.
 * Prior sparse RSA (N=389,Z~0.52) is voided — not a topology conclusion.
 * Try random-init grow/push to N=800,Z~4; else SC jitter keeping N/R/fill.
 * Bond Law / rcut / BC / P unchanged. No T10/V2/BR2.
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
#include "packing.h"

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

#define OUT_DIR      "Result/Bond_PB_PackHiZ"
#define L_BEAM       1.0
#define W_BEAM       0.01
#define H_BEAM       0.01
#define E_MAT        6.0e10
#define NU_MAT       0.20
#define RHO_MAT      2000.0
#define FZ           (-1.0)
#define R_SPH        0.0025
#define SPACING      0.005
#define RCUT         (SPACING * 1.01)
#define NX_SC        200
#define NY_SC        2
#define NZ_SC        2
#define N_TARGET     800
#define RNG_SEED     20260714u
#define END_BAND     (0.6 * SPACING)
#define Z_FAIR_MIN   3.50

#define T_RAMP       2.0e-3
#define T_MIN        8.0e-2
#define T_END        2.5e-1
#define SAMPLE       2000
#define STEPS_CAP    4000000
#define DEM_DAMP     0.995
#define RESID_TOL    0.05
#define KE_SE_TOL    1.0e-2
#define REACT_TOL    0.05
#define TIP_RATE_TOL 1.0e-5
#define NDIR         6

/* SC QS frozen from identical 2x2 packtop run */
#define SC_TIP_FROZEN     (-2.816915e-04)
#define SC_RATIO_FROZEN   23.6666
#define SC_FSMB_FROZEN    43.4425

enum { PACK_SC = 0, PACK_RAND = 1 };

static double *g_x0, *g_y0, *g_z0;
static int g_fixed_n, g_tip_n;
static int *g_is_fixed, *g_is_tip;
static double g_xmin, g_xmax;
static unsigned g_rng;

typedef struct {
    const char *name;
    const char *method;
    int n_sph, n_bond;
    double Z_mean, Z_min, Z_max;
    double R_min, R_max, R_mean;
    double phi_solid;
    int dir_cnt[NDIR];
    double tip, tip_ratio, EI_ratio, fs_mb;
    double sum_fs, sum_mb;
    int fixed_n, tip_n;
    double mean_disp, jitter_amp;
    int fair_Z;
    int qs_run;
} CaseOut;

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

static void rng_seed(unsigned s)
{
    g_rng = (s == 0u) ? 1u : s;
}

static double rng01(void)
{
    g_rng = g_rng * 1664525u + 1013904223u;
    return (double)((g_rng >> 8) & 0x00ffffffu) / 16777216.0;
}

static void free_all(void)
{
    free(g_x0); g_x0 = 0;
    free(g_y0); g_y0 = 0;
    free(g_z0); g_z0 = 0;
    free(g_is_fixed); g_is_fixed = 0;
    free(g_is_tip); g_is_tip = 0;
}

static int alloc_markers(void)
{
    size_t n = (size_t)sphere_num;
    free(g_is_fixed);
    free(g_is_tip);
    g_is_fixed = (int *)calloc(n, sizeof(int));
    g_is_tip = (int *)calloc(n, sizeof(int));
    return (g_is_fixed && g_is_tip) ? 0 : -1;
}

static int capture_x0(void)
{
    int i;
    size_t n = (size_t)sphere_num;
    free(g_x0); free(g_y0); free(g_z0);
    g_x0 = (double *)malloc(n * sizeof(double));
    g_y0 = (double *)malloc(n * sizeof(double));
    g_z0 = (double *)malloc(n * sizeof(double));
    if (!g_x0 || !g_y0 || !g_z0) return -1;
    g_xmin = g_xmax = sphere_x[0];
    for (i = 0; i < sphere_num; ++i) {
        g_x0[i] = sphere_x[i];
        g_y0[i] = sphere_y[i];
        g_z0[i] = sphere_z[i];
        if (sphere_x[i] < g_xmin) g_xmin = sphere_x[i];
        if (sphere_x[i] > g_xmax) g_xmax = sphere_x[i];
    }
    return 0;
}

static int dir_class(double nx, double ny, double nz)
{
    double ax = fabs(nx), ay = fabs(ny), az = fabs(nz);
    if (ax >= ay && ax >= az) {
        if (ay > 0.3 || az > 0.3) return 3;
        return 0;
    }
    if (ay >= ax && ay >= az) {
        if (ax > 0.3 || az > 0.3) return 4;
        return 1;
    }
    if (ax > 0.3 || ay > 0.3) return 5;
    return 2;
}

static const char *dir_name(int d)
{
    static const char *nm[NDIR] = {
        "axial_x", "lateral_y", "vertical_z",
        "diag_x", "diag_y", "diag_z"
    };
    if (d < 0 || d >= NDIR) return "other";
    return nm[d];
}

static void box_limits(double *xmin, double *xmax, double *ymin, double *ymax,
                       double *zmin, double *zmax)
{
    *xmin = R_SPH;
    *xmax = L_BEAM - R_SPH;
    *ymin = -0.5 * W_BEAM + R_SPH;
    *ymax = 0.5 * W_BEAM - R_SPH;
    *zmin = -0.5 * H_BEAM + R_SPH;
    *zmax = 0.5 * H_BEAM - R_SPH;
}

static void clamp_i(int i, double xmin, double xmax, double ymin, double ymax,
                    double zmin, double zmax)
{
    if (sphere_x[i] < xmin) sphere_x[i] = xmin;
    if (sphere_x[i] > xmax) sphere_x[i] = xmax;
    if (sphere_y[i] < ymin) sphere_y[i] = ymin;
    if (sphere_y[i] > ymax) sphere_y[i] = ymax;
    if (sphere_z[i] < zmin) sphere_z[i] = zmin;
    if (sphere_z[i] > zmax) sphere_z[i] = zmax;
}

static void write_sph(int i, double x, double y, double z)
{
    double mass = mass_rho();
    sphere_x[i] = x;
    sphere_y[i] = y;
    sphere_z[i] = z;
    sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
    sphere_ax[i] = sphere_ay[i] = sphere_az[i] = 0.0;
    sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;
    sphere_radius[i] = R_SPH;
    sphere_mass[i] = mass;
    sphere_motion_mode[i] = MOTION_FREE;
    sphere_region[i] = REGION_DEM;
    sphere_hostTet[i] = HOST_INVALID;
}

static int overlaps_except(int i, double x, double y, double z, double min_d)
{
    int j;
    double lim2 = min_d * min_d;
    for (j = 0; j < sphere_num; ++j) {
        double dx, dy, dz, d2;
        if (j == i) continue;
        dx = sphere_x[j] - x;
        dy = sphere_y[j] - y;
        dz = sphere_z[j] - z;
        d2 = dx * dx + dy * dy + dz * dz;
        if (d2 < lim2 - 1e-18) return 1;
    }
    return 0;
}

static void mark_bc(void)
{
    int i;
    g_fixed_n = g_tip_n = 0;
    for (i = 0; i < sphere_num; ++i) {
        g_is_fixed[i] = g_is_tip[i] = 0;
        if (g_x0[i] - g_xmin <= END_BAND + 1e-12) {
            g_is_fixed[i] = 1;
            sphere_motion_mode[i] = MOTION_UNSET;
            g_fixed_n++;
        } else if (g_xmax - g_x0[i] <= END_BAND + 1e-12) {
            g_is_tip[i] = 1;
            sphere_motion_mode[i] = MOTION_FREE;
            g_tip_n++;
        } else {
            sphere_motion_mode[i] = MOTION_FREE;
        }
    }
}

static void radius_stats(CaseOut *o)
{
    int i;
    double s = 0.0, vol = 0.0;
    o->R_min = 1e30;
    o->R_max = -1e30;
    for (i = 0; i < sphere_num; ++i) {
        double r = sphere_radius[i];
        if (r < o->R_min) o->R_min = r;
        if (r > o->R_max) o->R_max = r;
        s += r;
        vol += (4.0 / 3.0) * M_PI * r * r * r;
    }
    o->R_mean = (sphere_num > 0) ? s / (double)sphere_num : 0.0;
    o->phi_solid = vol / (L_BEAM * W_BEAM * H_BEAM + 1e-30);
}

static void coord_stats(CaseOut *o)
{
    int i, b, *deg;
    double zsum = 0.0;
    o->Z_min = 1e9;
    o->Z_max = 0.0;
    deg = (int *)calloc((size_t)sphere_num, sizeof(int));
    if (!deg) return;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        deg[bond_sphereA[b]]++;
        deg[bond_sphereB[b]]++;
    }
    for (i = 0; i < sphere_num; ++i) {
        if ((double)deg[i] < o->Z_min) o->Z_min = (double)deg[i];
        if ((double)deg[i] > o->Z_max) o->Z_max = (double)deg[i];
        zsum += (double)deg[i];
    }
    o->Z_mean = (sphere_num > 0) ? zsum / (double)sphere_num : 0.0;
    free(deg);
}

static void bond_dir_stats(CaseOut *o)
{
    int b, d;
    for (d = 0; d < NDIR; ++d) o->dir_cnt[d] = 0;
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        double dx, dy, dz, L, nx, ny, nz;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        dx = g_x0[a] - g_x0[c];
        dy = g_y0[a] - g_y0[c];
        dz = g_z0[a] - g_z0[c];
        L = sqrt(dx * dx + dy * dy + dz * dz) + 1e-30;
        nx = dx / L; ny = dy / L; nz = dz / L;
        o->dir_cnt[dir_class(nx, ny, nz)]++;
    }
}

static int setup_bonds(void)
{
    int i, b;
    double mass = mass_rho();
    bond_num = 0;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_wx) {
            sphere_wx[i] = sphere_wy[i] = sphere_wz[i] = 0.0;
            sphere_tx[i] = sphere_ty[i] = sphere_tz[i] = 0.0;
            sphere_inertia[i] = 0.4 * mass * R_SPH * R_SPH;
        }
    }
    proto_bond_policy = BOND_POLICY_DISTANCE;
    proto_bond_rcut = RCUT;
    proto_sphere_radius = R_SPH;
    proto_bond_mech_law = BOND_MECH_PARALLEL_MIN;
    proto_pp_interaction_law = PP_LAW_BOND_LED;
    proto_pb_enable_fn = proto_pb_enable_fs = 1;
    proto_pb_enable_mb = proto_pb_enable_mt = 1;
    proto_pb_bending_scale = 1.0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) return -1;
    if (bond_pb_calibrate_all(E_MAT, NU_MAT) != 0) return -2;
    for (b = 0; b < bond_num; ++b) {
        bond_sig_c[b] = 0.0;
        bond_tau_c[b] = 0.0;
    }
    return 0;
}

static int finish_pack(void)
{
    if (capture_x0() != 0) return -2;
    if (alloc_markers() != 0) return -3;
    mark_bc();
    return setup_bonds();
}

static int setup_sc(void)
{
    sphere_num = 0;
    bond_num = 0;
    if (sphere_generate_structured_box(0.0, -0.5 * W_BEAM, -0.5 * H_BEAM,
                                       L_BEAM, 0.5 * W_BEAM, 0.5 * H_BEAM,
                                       R_SPH, mass_rho(), NX_SC, NY_SC, NZ_SC) != 0)
        return -1;
    return finish_pack();
}

/* Random sequential at full R, then grow/push from random N=800 if RSA sparse. */
static int try_rsa_then_grow(void)
{
    double xmin, xmax, ymin, ymax, zmin, zmax;
    long max_trials = 50000000L;
    int i, j, sweep, stage, ov;
    double Rcur, mind, dx, dy, dz, d, nx, ny, nz, push;
    int rc;

    box_limits(&xmin, &xmax, &ymin, &ymax, &zmin, &zmax);
    sphere_num = 0;
    bond_num = 0;
    rc = packing_generate_rsa(xmin, ymin, zmin, xmax, ymax, zmax,
                              N_TARGET, R_SPH, mass_rho(), RNG_SEED, max_trials);
    printf("[PackHiZ] RSA-at-R: N=%d target=%d rc=%d\n", sphere_num, N_TARGET, rc);
    if (rc == 0 && sphere_num == N_TARGET)
        return 0;

    /* Grow/push: random init N=800, expand radius to R_SPH with pairwise push. */
    rng_seed(RNG_SEED + 7u);
    sphere_num = N_TARGET;
    for (i = 0; i < N_TARGET; ++i) {
        double x = xmin + rng01() * (xmax - xmin);
        double y = ymin + rng01() * (ymax - ymin);
        double z = zmin + rng01() * (zmax - zmin);
        write_sph(i, x, y, z);
    }
    Rcur = 0.00070;
    for (stage = 0; stage < 80; ++stage) {
        ov = 1;
        for (sweep = 0; sweep < 60 && ov; ++sweep) {
            ov = 0;
            mind = 2.0 * Rcur;
            for (i = 0; i < sphere_num; ++i) {
                for (j = i + 1; j < sphere_num; ++j) {
                    dx = sphere_x[i] - sphere_x[j];
                    dy = sphere_y[i] - sphere_y[j];
                    dz = sphere_z[i] - sphere_z[j];
                    d = sqrt(dx * dx + dy * dy + dz * dz);
                    if (d < 1e-16) d = 1e-16;
                    if (d < mind) {
                        ov = 1;
                        nx = dx / d;
                        ny = dy / d;
                        nz = dz / d;
                        push = 0.52 * (mind - d);
                        sphere_x[i] += push * nx;
                        sphere_y[i] += push * ny;
                        sphere_z[i] += push * nz;
                        sphere_x[j] -= push * nx;
                        sphere_y[j] -= push * ny;
                        sphere_z[j] -= push * nz;
                        clamp_i(i, xmin, xmax, ymin, ymax, zmin, zmax);
                        clamp_i(j, xmin, xmax, ymin, ymax, zmin, zmax);
                    }
                }
            }
        }
        if (!ov) {
            if (Rcur >= R_SPH - 1e-12) {
                printf("[PackHiZ] grow/push reached R=%.6g N=%d\n", Rcur, sphere_num);
                return 0;
            }
            Rcur += 5.0e-5;
            if (Rcur > R_SPH) Rcur = R_SPH;
        } else if (Rcur > 0.0020) {
            printf("[PackHiZ] grow/push stuck at R=%.6g stage=%d\n", Rcur, stage);
            return -1;
        }
    }
    printf("[PackHiZ] grow/push did not finish, Rcur=%.6g\n", Rcur);
    return -1;
}

static int jitter_sc(double amp, double *mean_disp)
{
    int i, t, nacc;
    double xmin, xmax, ymin, ymax, zmin, zmax;
    double *sx, *sy, *sz, disp = 0.0;
    const int tries = 400;
    double min_d = 2.0 * R_SPH * 1.0001;

    box_limits(&xmin, &xmax, &ymin, &ymax, &zmin, &zmax);
    sphere_num = 0;
    bond_num = 0;
    if (sphere_generate_structured_box(0.0, -0.5 * W_BEAM, -0.5 * H_BEAM,
                                       L_BEAM, 0.5 * W_BEAM, 0.5 * H_BEAM,
                                       R_SPH, mass_rho(), NX_SC, NY_SC, NZ_SC) != 0)
        return -1;
    sx = (double *)malloc((size_t)sphere_num * sizeof(double));
    sy = (double *)malloc((size_t)sphere_num * sizeof(double));
    sz = (double *)malloc((size_t)sphere_num * sizeof(double));
    if (!sx || !sy || !sz) {
        free(sx); free(sy); free(sz);
        return -1;
    }
    for (i = 0; i < sphere_num; ++i) {
        sx[i] = sphere_x[i];
        sy[i] = sphere_y[i];
        sz[i] = sphere_z[i];
    }
    rng_seed(RNG_SEED + 99u);
    nacc = 0;
    for (i = 0; i < sphere_num; ++i) {
        int ok = 0;
        for (t = 0; t < tries; ++t) {
            double x = sx[i] + (rng01() - 0.5) * 2.0 * amp;
            double y = sy[i] + (rng01() - 0.5) * 2.0 * amp;
            double z = sz[i] + (rng01() - 0.5) * 2.0 * amp;
            if (x < xmin) x = xmin;
            if (x > xmax) x = xmax;
            if (y < ymin) y = ymin;
            if (y > ymax) y = ymax;
            if (z < zmin) z = zmin;
            if (z > zmax) z = zmax;
            if (!overlaps_except(i, x, y, z, min_d)) {
                sphere_x[i] = x;
                sphere_y[i] = y;
                sphere_z[i] = z;
                ok = 1;
                nacc++;
                break;
            }
        }
        if (!ok) {
            sphere_x[i] = sx[i];
            sphere_y[i] = sy[i];
            sphere_z[i] = sz[i];
        }
        {
            double ddx = sphere_x[i] - sx[i];
            double ddy = sphere_y[i] - sy[i];
            double ddz = sphere_z[i] - sz[i];
            disp += sqrt(ddx * ddx + ddy * ddy + ddz * ddz);
        }
    }
    *mean_disp = disp / (double)sphere_num;
    printf("[PackHiZ] jitter amp=%.4e accepted=%d/%d mean|du|=%.4e\n",
           amp, nacc, sphere_num, *mean_disp);
    free(sx); free(sy); free(sz);
    return 0;
}

static double peek_Z(void)
{
    CaseOut tmp;
    memset(&tmp, 0, sizeof(tmp));
    coord_stats(&tmp);
    return tmp.Z_mean;
}

static int setup_rand(CaseOut *o)
{
    double amps[] = {0.20 * R_SPH, 0.10 * R_SPH, 0.05 * R_SPH,
                     0.025 * R_SPH, 0.010 * R_SPH, 0.004 * R_SPH};
    int na = (int)(sizeof(amps) / sizeof(amps[0]));
    int k;
    double z, disp = 0.0;

    o->method = "none";
    o->jitter_amp = 0.0;
    o->mean_disp = 0.0;

    if (try_rsa_then_grow() == 0) {
        if (finish_pack() == 0) {
            z = peek_Z();
            printf("[PackHiZ] densify bonded N=%d n_bond=%d Z=%.3f\n",
                   sphere_num, bond_num, z);
            if (sphere_num >= 720 && z >= Z_FAIR_MIN) {
                o->method = "rsa_grow_push";
                o->mean_disp = 0.0;
                return 0;
            }
        }
        printf("[PackHiZ] densify N/Z not fair; fallback to SC jitter\n");
    } else {
        printf("[PackHiZ] densify failed; fallback to SC jitter\n");
    }

    for (k = 0; k < na; ++k) {
        if (jitter_sc(amps[k], &disp) != 0) continue;
        if (finish_pack() != 0) continue;
        z = peek_Z();
        printf("[PackHiZ] jitter trial amp=%.4e Z=%.3f n_bond=%d\n",
               amps[k], z, bond_num);
        if (z >= Z_FAIR_MIN) {
            o->mean_disp = disp;
            o->jitter_amp = amps[k];
            /* keep this configuration — stop at largest amp (amps descending) */
            o->method = "sc_jitter";
            return 0;
        }
    }
    /* last resort: smallest jitter even if Z low */
    if (jitter_sc(amps[na - 1], &disp) != 0) return -1;
    if (finish_pack() != 0) return -2;
    o->method = "sc_jitter_lowZ";
    o->jitter_amp = amps[na - 1];
    o->mean_disp = disp;
    return 0;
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

static double compute_dt(void)
{
    double kn = (bond_num > 0 && bond_kn[0] > 0.0) ? bond_kn[0] : E_MAT * SPACING;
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
            fixed_Rz(&Rz);
            react_err = fabs(Rz - (-Fnow)) / (fabs(Fnow) + 1e-30);
            if (step % (SAMPLE * 10) == 0)
                printf("[PackHiZ] step=%d tip=%.4e resid=%.3e\n",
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

static void fill_census(CaseOut *o)
{
    o->n_sph = sphere_num;
    o->n_bond = bond_num;
    o->fixed_n = g_fixed_n;
    o->tip_n = g_tip_n;
    radius_stats(o);
    coord_stats(o);
    bond_dir_stats(o);
    o->fair_Z = (o->n_sph >= 720 && o->Z_mean >= Z_FAIR_MIN) ? 1 : 0;
}

static int run_case(int pack, CaseOut *o)
{
    double tip, EI_eff;
    int rc;

    memset(o, 0, sizeof(*o));
    o->name = (pack == PACK_SC) ? "SC" : "RAND";
    o->method = (pack == PACK_SC) ? "structured_sc" : "pending";

    if (prototype_initialize(16, 16, 4096, 16384) != 0) return -1;
    rc = (pack == PACK_SC) ? setup_sc() : setup_rand(o);
    if (rc != 0) {
        prototype_finalize();
        return rc;
    }
    fill_census(o);
    printf("[PackHiZ] === %s method=%s N=%d n_bond=%d Z=%.3f fair=%d ===\n",
           o->name, o->method, o->n_sph, o->n_bond, o->Z_mean, o->fair_Z);

    if (pack == PACK_SC) {
        o->tip = SC_TIP_FROZEN;
        o->tip_ratio = SC_RATIO_FROZEN;
        o->EI_ratio = SC_RATIO_FROZEN;
        o->fs_mb = SC_FSMB_FROZEN;
        o->qs_run = 0;
        printf("[PackHiZ] SC QS frozen tip=%.4e EI_eff/EI=%.2f\n", o->tip, o->EI_ratio);
    } else {
        rc = run_qs(&tip);
        if (rc != 0) {
            prototype_finalize();
            free_all();
            return rc;
        }
        bond_fs_mb(&o->sum_fs, &o->sum_mb);
        o->fs_mb = o->sum_fs / (o->sum_mb + 1e-30);
        o->tip = tip;
        o->tip_ratio = fabs(tip_eb()) / (fabs(tip) + 1e-30);
        EI_eff = fabs(FZ) * L_BEAM * L_BEAM * L_BEAM / (3.0 * fabs(tip) + 1e-30);
        o->EI_ratio = EI_eff / EI_cont();
        o->qs_run = 1;
        printf("[PackHiZ] RAND tip=%.4e |tip_EB/tip|=%.2f EI_eff/EI=%.2f Fs/Mb=%.2f\n",
               o->tip, o->tip_ratio, o->EI_ratio, o->fs_mb);
    }

    prototype_finalize();
    free_all();
    return 0;
}

static void write_dirs(FILE *fp, const CaseOut *o)
{
    int d;
    fprintf(fp, "  bond direction:\n");
    for (d = 0; d < NDIR; ++d)
        if (o->dir_cnt[d] > 0)
            fprintf(fp, "    %-12s %5d  %.2f%%\n", dir_name(d), o->dir_cnt[d],
                    100.0 * o->dir_cnt[d] / (double)(o->n_bond + 1e-30));
}

static void write_report(const CaseOut *sc, const CaseOut *rd)
{
    char path[512];
    FILE *fp;
    snprintf(path, sizeof(path), "%s/report/packhiz.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (!fp) return;

    fprintf(fp, "High-coordination packing vs SC (end-force QS)\n");
    fprintf(fp, "PARALLEL_MIN v0.1; R=%.6g rcut=%.6g P=%g\n", R_SPH, RCUT, FZ);
    fprintf(fp, "Prior sparse RSA (N=389 Z~0.52) VOID — no topology conclusion.\n");
    fprintf(fp, "Fair if N~800 and Z>=%.2f. SC QS frozen from identical 2x2 run.\n\n",
            Z_FAIR_MIN);

    fprintf(fp, "=== SC ===\n");
    fprintf(fp, "  method=%s\n", sc->method);
    fprintf(fp, "  N=%d  n_bond=%d  Z_mean=%.4f  Z_min=%.0f  Z_max=%.0f\n",
            sc->n_sph, sc->n_bond, sc->Z_mean, sc->Z_min, sc->Z_max);
    fprintf(fp, "  R_mean=%.6e  phi=%.6f  fixed=%d tip=%d\n",
            sc->R_mean, sc->phi_solid, sc->fixed_n, sc->tip_n);
    fprintf(fp, "  EI_eff/EI=%.4f  |tip_EB/tip|=%.4f  Fs/Mb=%.4f  (QS frozen)\n",
            sc->EI_ratio, sc->tip_ratio, sc->fs_mb);
    write_dirs(fp, sc);

    fprintf(fp, "\n=== RAND ===\n");
    fprintf(fp, "  method=%s  jitter_amp=%.4e  mean|du|=%.4e\n",
            rd->method, rd->jitter_amp, rd->mean_disp);
    fprintf(fp, "  N=%d  n_bond=%d  Z_mean=%.4f  Z_min=%.0f  Z_max=%.0f  fair=%d\n",
            rd->n_sph, rd->n_bond, rd->Z_mean, rd->Z_min, rd->Z_max, rd->fair_Z);
    fprintf(fp, "  R_mean=%.6e  phi=%.6f  fixed=%d tip=%d\n",
            rd->R_mean, rd->phi_solid, rd->fixed_n, rd->tip_n);
    fprintf(fp, "  EI_eff/EI=%.4f  |tip_EB/tip|=%.4f  Fs/Mb=%.4f\n",
            rd->EI_ratio, rd->tip_ratio, rd->fs_mb);
    write_dirs(fp, rd);

    fprintf(fp, "\nVerdict:\n");
    if (!rd->fair_Z)
        fprintf(fp, "  RAND Z/N not comparable to SC; no topology conclusion.\n");
    else if (fabs(rd->tip_ratio - sc->tip_ratio) / sc->tip_ratio < 0.20)
        fprintf(fp, "  Comparable N/Z: stiff factor similar => regular SC lattice "
                    "is NOT the unique cause of ~24x (or jitter too small to change graph).\n");
    else if (rd->tip_ratio < 0.6 * sc->tip_ratio)
        fprintf(fp, "  Comparable N/Z: RAND softer => SC regularity contributes to 24x.\n");
    else
        fprintf(fp, "  Comparable N/Z: RAND not softer; inspect dir hist vs SC.\n");
    fclose(fp);

    snprintf(path, sizeof(path), "%s/report/packhiz.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "pack,method,N,n_bond,Z_mean,fair,EI_eff_over_EI,fs_over_mb,jitter_amp,mean_disp\n");
        fprintf(fp, "SC,%s,%d,%d,%.16e,%d,%.16e,%.16e,0,0\n",
                sc->method, sc->n_sph, sc->n_bond, sc->Z_mean, sc->fair_Z,
                sc->EI_ratio, sc->fs_mb);
        fprintf(fp, "RAND,%s,%d,%d,%.16e,%d,%.16e,%.16e,%.16e,%.16e\n",
                rd->method, rd->n_sph, rd->n_bond, rd->Z_mean, rd->fair_Z,
                rd->EI_ratio, rd->fs_mb, rd->jitter_amp, rd->mean_disp);
        fclose(fp);
    }
}

int main(void)
{
    CaseOut sc, rd;
    int rc;

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    printf("[PackHiZ] high-Z packing vs SC; sparse RSA voided\n");

    rc = run_case(PACK_SC, &sc);
    if (rc != 0) {
        printf("[PackHiZ] SC failed rc=%d\n", rc);
        return 2;
    }
    rc = run_case(PACK_RAND, &rd);
    if (rc != 0) {
        printf("[PackHiZ] RAND failed rc=%d\n", rc);
        return 3;
    }
    write_report(&sc, &rd);
    printf("[PackHiZ] wrote %s/report/packhiz.txt\n", OUT_DIR);
    return 0;
}
