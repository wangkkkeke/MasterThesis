/*
 * Packing/topology对照: SC vs RSA + PARALLEL_MIN end-force cantilever QS.
 * Same R=0.0025, bond/BC/load/QS as 2x2 SC baseline. Bond Law v0.1 unchanged.
 * Report actual N, Z, radius stats, n_bond, bond direction, tip, EI_eff/EI, Fs/Mb.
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

#define OUT_DIR     "Result/Bond_PB_PackTop"
#define L_BEAM      1.0
#define W_BEAM      0.01
#define H_BEAM      0.01
#define E_MAT       6.0e10
#define NU_MAT      0.20
#define RHO_MAT     2000.0
#define FZ          (-1.0)
#define R_SPH       0.0025
#define SPACING     0.005
#define RCUT        (SPACING * 1.01)
#define NX_SC       200
#define NY_SC       2
#define NZ_SC       2
#define RSA_SEED    20260714u
#define RSA_TARGET  800
#define END_BAND    (0.6 * SPACING)

#define T_RAMP      2.0e-3
#define T_MIN       8.0e-2
#define T_END       2.5e-1
#define SAMPLE      2000
#define STEPS_CAP   4000000
#define DEM_DAMP    0.995
#define RESID_TOL   0.05
#define KE_SE_TOL   1.0e-2
#define REACT_TOL   0.05
#define TIP_RATE_TOL 1.0e-5
#define NDIR        6

#define REF_TIP_RATIO 23.6666

enum { PACK_SC = 0, PACK_RSA = 1 };

static double *g_x0, *g_y0, *g_z0;
static int g_fixed_n, g_tip_n;
static int *g_is_fixed, *g_is_tip;
static double g_xmin, g_xmax;

typedef struct {
    const char *name;
    int pack;
    int n_sph, n_bond;
    double Z_mean, Z_min, Z_max;
    double R_min, R_max, R_mean, R_std;
    double phi_solid;
    int dir_cnt[NDIR];
    double tip, tip_ratio, EI_ratio, fs_mb;
    double sum_fs, sum_mb;
    int fixed_n, tip_n;
    long rsa_trials;
    int rsa_target;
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
    double s = 0.0, s2 = 0.0, vol = 0.0;
    o->R_min = 1e30;
    o->R_max = -1e30;
    for (i = 0; i < sphere_num; ++i) {
        double r = sphere_radius[i];
        if (r < o->R_min) o->R_min = r;
        if (r > o->R_max) o->R_max = r;
        s += r;
        s2 += r * r;
        vol += (4.0 / 3.0) * M_PI * r * r * r;
    }
    if (sphere_num > 0) {
        o->R_mean = s / (double)sphere_num;
        o->R_std = sqrt(fabs(s2 / (double)sphere_num - o->R_mean * o->R_mean));
    }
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
        d = dir_class(nx, ny, nz);
        o->dir_cnt[d]++;
    }
}

static int setup_bonds(void)
{
    int i, b;
    double mass = mass_rho();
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

static int setup_sc(void)
{
    sphere_num = 0;
    bond_num = 0;
    if (sphere_generate_structured_box(0.0, -0.5 * W_BEAM, -0.5 * H_BEAM,
                                       L_BEAM, 0.5 * W_BEAM, 0.5 * H_BEAM,
                                       R_SPH, mass_rho(), NX_SC, NY_SC, NZ_SC) != 0)
        return -1;
    if (capture_x0() != 0) return -2;
    if (alloc_markers() != 0) return -3;
    mark_bc();
    return setup_bonds();
}

static int setup_rsa(CaseOut *o)
{
    double bx0, by0, bz0, bx1, by1, bz1;
    int rc;
    long max_trials = (long)RSA_TARGET * 500000L;
    if (max_trials < 50000000L) max_trials = 50000000L;

    sphere_num = 0;
    bond_num = 0;
    bx0 = R_SPH;
    by0 = -0.5 * W_BEAM + R_SPH;
    bz0 = -0.5 * H_BEAM + R_SPH;
    bx1 = L_BEAM - R_SPH;
    by1 = 0.5 * W_BEAM - R_SPH;
    bz1 = 0.5 * H_BEAM - R_SPH;

    o->rsa_target = RSA_TARGET;
    rc = packing_generate_rsa(bx0, by0, bz0, bx1, by1, bz1,
                              RSA_TARGET, R_SPH, mass_rho(),
                              RSA_SEED, max_trials);
    o->rsa_trials = max_trials;
    if (rc != 0 && sphere_num <= 0) {
        printf("[PackTop] RSA failed: no spheres placed\n");
        return -1;
    }
    if (rc != 0)
        printf("[PackTop] RSA partial fill N=%d / target=%d (box limit at 2R)\n",
               sphere_num, RSA_TARGET);

    if (capture_x0() != 0) return -2;
    if (alloc_markers() != 0) return -3;
    mark_bc();
    if (g_fixed_n <= 0 || g_tip_n <= 0) {
        printf("[PackTop] RSA BC warn: fixed=%d tip=%d (end band=%.4g)\n",
               g_fixed_n, g_tip_n, END_BAND);
    }
    return setup_bonds();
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
                printf("[PackTop] step=%d tip=%.4e resid=%.3e\n",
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

static void write_case_csv(const CaseOut *o, const char *tag)
{
    char path[512];
    FILE *fp;
    int d;
    snprintf(path, sizeof(path), "%s/report/dir_hist_%s.csv", OUT_DIR, tag);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "dir,count,frac\n");
        for (d = 0; d < NDIR; ++d)
            if (o->dir_cnt[d] > 0)
                fprintf(fp, "%s,%d,%.16e\n", dir_name(d), o->dir_cnt[d],
                        o->dir_cnt[d] / (double)(o->n_bond + 1e-30));
        fclose(fp);
    }
    snprintf(path, sizeof(path), "%s/report/radius_%s.csv", OUT_DIR, tag);
    fp = fopen(path, "w");
    if (fp) {
        int i;
        fprintf(fp, "idx,R\n");
        for (i = 0; i < sphere_num; ++i)
            fprintf(fp, "%d,%.16e\n", i, sphere_radius[i]);
        fclose(fp);
    }
}

static int run_case(int pack, CaseOut *o)
{
    double tip, EI_eff;
    int rc;
    const char *names[] = {"SC", "RSA"};

    memset(o, 0, sizeof(*o));
    o->pack = pack;
    o->name = names[pack];

    if (prototype_initialize(16, 16, 4096, 16384) != 0) return -1;
    rc = (pack == PACK_SC) ? setup_sc() : setup_rsa(o);
    if (rc != 0) {
        prototype_finalize();
        return rc;
    }

    o->n_sph = sphere_num;
    o->n_bond = bond_num;
    o->fixed_n = g_fixed_n;
    o->tip_n = g_tip_n;
    radius_stats(o);
    coord_stats(o);
    bond_dir_stats(o);

    printf("[PackTop] === %s === N=%d n_bond=%d Z_mean=%.3f fixed=%d tip=%d "
           "R=[%.6g,%.6g] phi=%.4f\n",
           o->name, o->n_sph, o->n_bond, o->Z_mean, o->fixed_n, o->tip_n,
           o->R_min, o->R_max, o->phi_solid);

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

    printf("[PackTop] %s tip=%.4e |tip_EB/tip|=%.2f EI_eff/EI=%.2f Fs/Mb=%.2f\n",
           o->name, o->tip, o->tip_ratio, o->EI_ratio, o->fs_mb);

    write_case_csv(o, o->name);
    prototype_finalize();
    free_all();
    return 0;
}

static void write_report(const CaseOut *sc, const CaseOut *rsa)
{
    char path[512];
    FILE *fp;
    int d;

    snprintf(path, sizeof(path), "%s/report/packtop.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (!fp) return;

    fprintf(fp, "Packing/topology vs end-force cantilever QS\n");
    fprintf(fp, "PARALLEL_MIN v0.1 unchanged; R=%.6g rcut=%.6g P=%g\n",
            R_SPH, RCUT, FZ);
    fprintf(fp, "Same bond policy DISTANCE, root pin, tip split, QS tolerances\n\n");

    for (d = 0; d < 2; ++d) {
        const CaseOut *o = (d == 0) ? sc : rsa;
        int k;
        fprintf(fp, "=== %s ===\n", o->name);
        fprintf(fp, "  N_sphere=%d  n_bond=%d  Z_mean=%.4f  Z_min=%.0f  Z_max=%.0f\n",
                o->n_sph, o->n_bond, o->Z_mean, o->Z_min, o->Z_max);
        fprintf(fp, "  R_min=%.6e  R_max=%.6e  R_mean=%.6e  R_std=%.6e\n",
                o->R_min, o->R_max, o->R_mean, o->R_std);
        fprintf(fp, "  phi_solid=%.6f  fixed_n=%d  tip_n=%d\n",
                o->phi_solid, o->fixed_n, o->tip_n);
        if (o->pack == PACK_RSA)
            fprintf(fp, "  RSA target=%d seed=%u (actual N=%d)\n",
                    o->rsa_target, RSA_SEED, o->n_sph);
        fprintf(fp, "  tip=%.6e  |tip_EB/tip|=%.4f  EI_eff/EI=%.4f\n",
                o->tip, o->tip_ratio, o->EI_ratio);
        fprintf(fp, "  sum|Fs|/sum|Mb|=%.4f\n", o->fs_mb);
        fprintf(fp, "  bond direction (count / frac):\n");
        for (k = 0; k < NDIR; ++k)
            if (o->dir_cnt[k] > 0)
                fprintf(fp, "    %-12s %5d  %.2f%%\n", dir_name(k),
                        o->dir_cnt[k],
                        100.0 * o->dir_cnt[k] / (double)(o->n_bond + 1e-30));
        fprintf(fp, "\n");
    }

    fprintf(fp, "2x2 SC baseline reference: |tip_EB/tip|=%.4f\n\n", REF_TIP_RATIO);

    fprintf(fp, "Comparison SC vs RSA:\n");
    fprintf(fp, "  N: %d vs %d\n", sc->n_sph, rsa->n_sph);
    fprintf(fp, "  n_bond: %d vs %d\n", sc->n_bond, rsa->n_bond);
    fprintf(fp, "  Z_mean: %.3f vs %.3f\n", sc->Z_mean, rsa->Z_mean);
    fprintf(fp, "  |tip_EB/tip|: %.2f vs %.2f\n", sc->tip_ratio, rsa->tip_ratio);
    fprintf(fp, "  EI_eff/EI: %.2f vs %.2f\n", sc->EI_ratio, rsa->EI_ratio);
    fprintf(fp, "  Fs/Mb: %.1f vs %.1f\n\n", sc->fs_mb, rsa->fs_mb);

    fprintf(fp, "Verdict (SC lattice topology vs RSA):\n");
    if (fabs(rsa->tip_ratio - sc->tip_ratio) / (sc->tip_ratio + 1e-30) < 0.20)
        fprintf(fp, "  QS stiff factor similar => end-force anomaly NOT mainly SC lattice topology.\n");
    else if (rsa->tip_ratio < 0.6 * sc->tip_ratio)
        fprintf(fp, "  RSA much softer => SC regular lattice likely contributes to ~24x stiffening.\n");
    else if (rsa->tip_ratio > 1.4 * sc->tip_ratio)
        fprintf(fp, "  RSA stiffer than SC => irregular packing adds constraint; SC not sole cause of 24x.\n");
    else
        fprintf(fp, "  Partial difference; compare Z and bond-direction fractions for attribution.\n");
    fclose(fp);

    snprintf(path, sizeof(path), "%s/report/packtop.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "pack,N,n_bond,Z_mean,Z_min,Z_max,R_min,R_max,R_mean,R_std,"
                    "phi,fixed_n,tip_n,tip,tip_EB_over_tip,EI_eff_over_EI,fs_over_mb\n");
        fprintf(fp, "SC,%d,%d,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
                    "%d,%d,%.16e,%.16e,%.16e,%.16e\n",
                sc->n_sph, sc->n_bond, sc->Z_mean, sc->Z_min, sc->Z_max,
                sc->R_min, sc->R_max, sc->R_mean, sc->R_std, sc->phi_solid,
                sc->fixed_n, sc->tip_n, sc->tip, sc->tip_ratio, sc->EI_ratio, sc->fs_mb);
        fprintf(fp, "RSA,%d,%d,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
                    "%d,%d,%.16e,%.16e,%.16e,%.16e\n",
                rsa->n_sph, rsa->n_bond, rsa->Z_mean, rsa->Z_min, rsa->Z_max,
                rsa->R_min, rsa->R_max, rsa->R_mean, rsa->R_std, rsa->phi_solid,
                rsa->fixed_n, rsa->tip_n, rsa->tip, rsa->tip_ratio, rsa->EI_ratio, rsa->fs_mb);
        fclose(fp);
    }
}

int main(void)
{
    CaseOut sc, rsa;
    int rc;

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    printf("[PackTop] SC vs RSA packing topology; law unchanged\n");

    rc = run_case(PACK_SC, &sc);
    if (rc != 0) {
        printf("[PackTop] SC case failed rc=%d\n", rc);
        return 2;
    }
    rc = run_case(PACK_RSA, &rsa);
    if (rc != 0) {
        printf("[PackTop] RSA case failed rc=%d\n", rc);
        return 3;
    }
    write_report(&sc, &rsa);
    printf("[PackTop] wrote %s/report/packtop.txt\n", OUT_DIR);
    return 0;
}
