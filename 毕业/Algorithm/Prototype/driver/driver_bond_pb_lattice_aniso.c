/*
 * 2x2 DEM lattice anisotropy diagnostic.
 * PARALLEL_MIN v0.1, sp=0.005 (2x2) vs sp=0.0025 (4x4) same macro W,H,L.
 * Bond Law unchanged. No T10/V2/BR2.
 *
 * A) Geometry: bond direction n histogram, coordination
 * B) 2x2 end-force QS: Fs by direction/x, section SumFs/SumMb/M(x), mirror pairs
 * C) Short consistent-EB kinematic probe 2x2 vs 4x4: EI_dem & Fs share of My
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

#define OUT_DIR   "Result/Bond_PB_Lattice_Aniso"
#define L_BEAM    1.0
#define W_BEAM    0.01
#define H_BEAM    0.01
#define E_MAT     6.0e10
#define NU_MAT    0.20
#define RHO_MAT   2000.0
#define FZ        (-1.0)
#define KAPPA     1.0e-5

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
#define NBIN_X    40
#define NDIR      6

static double *g_x0, *g_y0, *g_z0;
static int g_fixed_n, g_tip_n;
static int g_is_fixed[16384];
static int g_is_tip[16384];

static void ensure_dirs(void)
{
    MKDIR("Result");
    MKDIR(OUT_DIR);
    MKDIR(OUT_DIR "/report");
    MKDIR(OUT_DIR "/curve");
}

static double mass_rho(double R)
{
    return RHO_MAT * (4.0 / 3.0) * M_PI * R * R * R;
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

/* Classify bond direction by dominant |n| component (reference config). */
static int dir_class(double nx, double ny, double nz)
{
    double ax = fabs(nx), ay = fabs(ny), az = fabs(nz);
    if (ax >= ay && ax >= az) {
        if (ay > 0.3 || az > 0.3) return 3; /* axial-diagonal */
        return 0; /* axial ~ex */
    }
    if (ay >= ax && ay >= az) {
        if (ax > 0.3 || az > 0.3) return 4;
        return 1; /* lateral ~ey */
    }
    if (ax > 0.3 || ay > 0.3) return 5;
    return 2; /* vertical ~ez */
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

static void cross(double ax, double ay, double az,
                  double bx, double by, double bz,
                  double *cx, double *cy, double *cz)
{
    *cx = ay * bz - az * by;
    *cy = az * bx - ax * bz;
    *cz = ax * by - ay * bx;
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

static void set_channels(int fn, int fs, int mb, int mt)
{
    proto_pb_enable_fn = fn;
    proto_pb_enable_fs = fs;
    proto_pb_enable_mb = mb;
    proto_pb_enable_mt = mt;
    proto_pb_bending_scale = 1.0;
}

/* ---------- pack setup ---------- */
static int setup_pack(int nx, int ny, int nz, double spacing, int with_bc)
{
    int i, b;
    double R = 0.5 * spacing;
    double mass = mass_rho(R);

    sphere_num = 0;
    bond_num = 0;
    if (sphere_generate_structured_box(0.0, -0.5 * W_BEAM, -0.5 * H_BEAM,
                                       L_BEAM, 0.5 * W_BEAM, 0.5 * H_BEAM,
                                       R, mass, nx, ny, nz) != 0)
        return -1;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_wx) {
            sphere_wx[i] = sphere_wy[i] = sphere_wz[i] = 0.0;
            sphere_tx[i] = sphere_ty[i] = sphere_tz[i] = 0.0;
            sphere_inertia[i] = 0.4 * mass * R * R;
        }
        sphere_motion_mode[i] = MOTION_FREE;
    }
    if (capture_x0() != 0) return -2;

    g_fixed_n = g_tip_n = 0;
    if (with_bc) {
        double xmin = 1e30, xmax = -1e30;
        for (i = 0; i < sphere_num; ++i) {
            if (g_x0[i] < xmin) xmin = g_x0[i];
            if (g_x0[i] > xmax) xmax = g_x0[i];
            g_is_fixed[i] = g_is_tip[i] = 0;
        }
        for (i = 0; i < sphere_num; ++i) {
            if (fabs(g_x0[i] - xmin) < 1e-9) {
                g_is_fixed[i] = 1;
                sphere_motion_mode[i] = MOTION_UNSET;
                g_fixed_n++;
            } else if (fabs(g_x0[i] - xmax) < 1e-9) {
                g_is_tip[i] = 1;
                g_tip_n++;
            }
        }
    }

    proto_bond_policy = BOND_POLICY_DISTANCE;
    proto_bond_rcut = spacing * 1.01;
    proto_sphere_radius = R;
    proto_bond_mech_law = BOND_MECH_PARALLEL_MIN;
    proto_pp_interaction_law = PP_LAW_BOND_LED;
    set_channels(1, 1, 1, 1);
    if (bond_search_neighbor() != 0 || bond_create() != 0) return -3;
    if (bond_pb_calibrate_all(E_MAT, NU_MAT) != 0) return -4;
    for (b = 0; b < bond_num; ++b) {
        bond_sig_c[b] = 0.0;
        bond_tau_c[b] = 0.0;
    }
    return 0;
}

static void write_dir_hist(const char *tag)
{
    char path[512];
    FILE *fp;
    int b, d, cnt[NDIR];
    double sum_fs[NDIR];
    int coord_sum = 0;

    for (d = 0; d < NDIR; ++d) {
        cnt[d] = 0;
        sum_fs[d] = 0.0;
    }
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
        cnt[d]++;
    }
    {
        int i, *deg = (int *)calloc((size_t)sphere_num, sizeof(int));
        for (b = 0; b < bond_num; ++b) {
            if (bond_active[b] != BOND_ACTIVE) continue;
            deg[bond_sphereA[b]]++;
            deg[bond_sphereB[b]]++;
        }
        for (i = 0; i < sphere_num; ++i) coord_sum += deg[i];
        free(deg);
    }

    snprintf(path, sizeof(path), "%s/report/dir_hist_%s.csv", OUT_DIR, tag);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "dir,count,frac\n");
        for (d = 0; d < NDIR; ++d)
            fprintf(fp, "%s,%d,%.16e\n", dir_name(d), cnt[d],
                    cnt[d] / (double)(bond_num + 1e-30));
        fclose(fp);
    }
    printf("[Aniso] %s n_sph=%d n_bond=%d mean_coord=%.3f\n",
           tag, sphere_num, bond_num,
           coord_sum / (double)(sphere_num + 1e-30));
    for (d = 0; d < NDIR; ++d)
        if (cnt[d] > 0)
            printf("  %s: %d (%.1f%%)\n", dir_name(d), cnt[d],
                   100.0 * cnt[d] / (bond_num + 1e-30));
    (void)sum_fs;
}

/* ---------- QS helpers (2x2 only) ---------- */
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
    double kn = bond_kn[0];
    double m = sphere_mass[0];
    double dt = 0.1 * sqrt(m / (kn + 1e-30));
    if (dt > 5.0e-7) dt = 5.0e-7;
    if (dt < 1.0e-8) dt = 1.0e-8;
    return dt;
}

static int run_qs_2x2(double *tip_out)
{
    int step, settle = 0;
    double dt, Fnow, ke, se, kese, resid, tip_prev = 0.0, tip_now, Rz, react_err;
    double tip_eb_abs = fabs(tip_eb()) + 1e-30;
    dt = compute_dt();
    proto_dt = dt;
    proto_time = 0.0;
    printf("[Aniso] QS 2x2 dt=%.3e\n", dt);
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
                printf("[Aniso] step=%d tip=%.4e resid=%.3e\n",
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

static void write_qs_aniso(double tip)
{
    char path[512];
    FILE *fp;
    int b, d, k;
    double xmin, xmax, dxbin;
    int cnt[NDIR];
    double sum_fs[NDIR], sum_fn[NDIR], sum_mb[NDIR];
    double bin_fs[NBIN_X], bin_mb[NBIN_X], bin_n[NBIN_X];
    int n_mirror = 0, n_mirror_ok = 0;
    double mirror_err_fs = 0.0, mirror_err_un = 0.0;

    for (d = 0; d < NDIR; ++d) {
        cnt[d] = 0;
        sum_fs[d] = sum_fn[d] = sum_mb[d] = 0.0;
    }
    for (k = 0; k < NBIN_X; ++k)
        bin_fs[k] = bin_mb[k] = bin_n[k] = 0.0;

    xmin = xmax = g_x0[0];
    {
        int i;
        for (i = 1; i < sphere_num; ++i) {
            if (g_x0[i] < xmin) xmin = g_x0[i];
            if (g_x0[i] > xmax) xmax = g_x0[i];
        }
    }
    dxbin = (xmax - xmin) / (double)NBIN_X;

    sphere_clear_force();
    proto_dt = 0.0;
    bond_compute_force_parallel();

    snprintf(path, sizeof(path), "%s/report/fs_by_dir_2x2.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "bond,dir,x_mid,nx,ny,nz,fn,fs,mb,us_mag,un\n");
        for (b = 0; b < bond_num; ++b) {
            int a, c;
            double dx, dy, dz, L, nx, ny, nz, xm, usm, un;
            if (bond_active[b] != BOND_ACTIVE) continue;
            a = bond_sphereA[b];
            c = bond_sphereB[b];
            dx = g_x0[a] - g_x0[c];
            dy = g_y0[a] - g_y0[c];
            dz = g_z0[a] - g_z0[c];
            L = sqrt(dx * dx + dy * dy + dz * dz) + 1e-30;
            nx = dx / L; ny = dy / L; nz = dz / L;
            d = dir_class(nx, ny, nz);
            xm = 0.5 * (g_x0[a] + g_x0[c]);
            usm = sqrt(bond_usx[b] * bond_usx[b] + bond_usy[b] * bond_usy[b] +
                       bond_usz[b] * bond_usz[b]);
            {
                double dx2 = sphere_x[a] - sphere_x[c];
                double dy2 = sphere_y[a] - sphere_y[c];
                double dz2 = sphere_z[a] - sphere_z[c];
                double L2 = sqrt(dx2 * dx2 + dy2 * dy2 + dz2 * dz2);
                un = L2 - bond_L0[b];
            }
            cnt[d]++;
            sum_fs[d] += fabs(bond_fs[b]);
            sum_fn[d] += fabs(bond_fn[b]);
            sum_mb[d] += fabs(bond_mb[b]);
            k = (int)((xm - xmin) / dxbin);
            if (k < 0) k = 0;
            if (k >= NBIN_X) k = NBIN_X - 1;
            bin_fs[k] += fabs(bond_fs[b]);
            bin_mb[k] += fabs(bond_mb[b]);
            bin_n[k] += 1.0;
            fprintf(fp, "%d,%s,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e\n",
                    b, dir_name(d), xm, nx, ny, nz,
                    bond_fn[b], bond_fs[b], bond_mb[b], usm, un);
        }
        fclose(fp);
    }

    snprintf(path, sizeof(path), "%s/report/fs_dir_summary_2x2.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "dir,count,sum_abs_fs,sum_abs_fn,sum_abs_mb,frac_fs\n");
        {
            double tot_fs = 0.0;
            for (d = 0; d < NDIR; ++d) tot_fs += sum_fs[d];
            for (d = 0; d < NDIR; ++d)
                fprintf(fp, "%s,%d,%.16e,%.16e,%.16e,%.16e\n",
                        dir_name(d), cnt[d], sum_fs[d], sum_fn[d], sum_mb[d],
                        sum_fs[d] / (tot_fs + 1e-30));
        }
        fclose(fp);
    }

    snprintf(path, sizeof(path), "%s/curve/section_Fs_Mb_M_2x2.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "x,sum_abs_fs,sum_abs_mb,M_dem,M_theory\n");
        for (k = 0; k < NBIN_X; ++k) {
            double xcut = xmin + (k + 0.5) * dxbin;
            double xrel = xcut - xmin;
            sphere_clear_force();
            bond_compute_force_parallel();
            fprintf(fp, "%.16e,%.16e,%.16e,%.16e,%.16e\n",
                    xrel, bin_fs[k], bin_mb[k], M_right(xcut),
                    FZ * (L_BEAM - xrel));
        }
        fclose(fp);
    }

    /* Mirror pairs across z=0 (same x,y, opposite z of midpoints / endpoints) */
    snprintf(path, sizeof(path), "%s/report/mirror_pairs_2x2.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "b1,b2,dir,fs1,fs2,un1,un2,dfs,dun\n");
        for (b = 0; b < bond_num; ++b) {
            int a, c, b2, a2, c2, found;
            double dx, dy, dz, L, nx, ny, nz;
            double y1, z1, y2, z2, x1, x2;
            double un1, un2;
            if (bond_active[b] != BOND_ACTIVE) continue;
            a = bond_sphereA[b];
            c = bond_sphereB[b];
            /* only look for pairs with b2 > b */
            dx = g_x0[a] - g_x0[c];
            dy = g_y0[a] - g_y0[c];
            dz = g_z0[a] - g_z0[c];
            L = sqrt(dx * dx + dy * dy + dz * dz) + 1e-30;
            nx = dx / L; ny = dy / L; nz = dz / L;
            d = dir_class(nx, ny, nz);
            x1 = 0.5 * (g_x0[a] + g_x0[c]);
            y1 = 0.5 * (g_y0[a] + g_y0[c]);
            z1 = 0.5 * (g_z0[a] + g_z0[c]);
            if (z1 <= 1e-12) continue; /* +z side only */
            found = 0;
            b2 = -1;
            for (b2 = 0; b2 < bond_num; ++b2) {
                if (b2 == b || bond_active[b2] != BOND_ACTIVE) continue;
                a2 = bond_sphereA[b2];
                c2 = bond_sphereB[b2];
                x2 = 0.5 * (g_x0[a2] + g_x0[c2]);
                y2 = 0.5 * (g_y0[a2] + g_y0[c2]);
                z2 = 0.5 * (g_z0[a2] + g_z0[c2]);
                if (fabs(x2 - x1) < 1e-9 && fabs(y2 - y1) < 1e-9 &&
                    fabs(z2 + z1) < 1e-9) {
                    found = 1;
                    break;
                }
            }
            if (!found || b2 < b) continue; /* emit each pair once */
            {
                double dx1 = sphere_x[a] - sphere_x[c];
                double dy1 = sphere_y[a] - sphere_y[c];
                double dz1 = sphere_z[a] - sphere_z[c];
                double dx2 = sphere_x[a2] - sphere_x[c2];
                double dy2 = sphere_y[a2] - sphere_y[c2];
                double dz2 = sphere_z[a2] - sphere_z[c2];
                un1 = sqrt(dx1 * dx1 + dy1 * dy1 + dz1 * dz1) - bond_L0[b];
                un2 = sqrt(dx2 * dx2 + dy2 * dy2 + dz2 * dz2) - bond_L0[b2];
            }
            n_mirror++;
            {
                double dfs = fabs(fabs(bond_fs[b]) - fabs(bond_fs[b2]));
                double dun = fabs(un1 - un2);
                mirror_err_fs += dfs;
                mirror_err_un += dun;
                if (dfs < 1e-6 * (fabs(bond_fs[b]) + fabs(bond_fs[b2]) + 1e-30) + 1e-12)
                    n_mirror_ok++;
                fprintf(fp, "%d,%d,%s,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e\n",
                        b, b2, dir_name(d), bond_fs[b], bond_fs[b2], un1, un2,
                        dfs, dun);
            }
        }
        fclose(fp);
    }

    snprintf(path, sizeof(path), "%s/report/qs_aniso_2x2.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        double tot_fs = 0, tot_mb = 0;
        for (d = 0; d < NDIR; ++d) {
            tot_fs += sum_fs[d];
            tot_mb += sum_mb[d];
        }
        fprintf(fp, "2x2 QS lattice anisotropy (PARALLEL_MIN unchanged)\n");
        fprintf(fp, "tip=%.6e |tip_EB/tip|=%.4f\n\n", tip,
                fabs(tip_eb()) / (fabs(tip) + 1e-30));
        fprintf(fp, "Fs by direction (sum|Fs|):\n");
        for (d = 0; d < NDIR; ++d)
            if (cnt[d] > 0)
                fprintf(fp, "  %-12s n=%4d  sum|Fs|=%.4e  (%.1f%%)  sum|Mb|=%.4e\n",
                        dir_name(d), cnt[d], sum_fs[d],
                        100.0 * sum_fs[d] / (tot_fs + 1e-30), sum_mb[d]);
        fprintf(fp, "sum|Fs|/sum|Mb|=%.4f\n", tot_fs / (tot_mb + 1e-30));
        fprintf(fp, "\nMirror pairs z<->-z: n=%d  mean|dFs|=%.4e  mean|dun|=%.4e\n",
                n_mirror,
                mirror_err_fs / (n_mirror + 1e-30),
                mirror_err_un / (n_mirror + 1e-30));
        fprintf(fp, "near-equal |Fs| pairs: %d / %d\n", n_mirror_ok, n_mirror);
        fclose(fp);
    }
}

/* ---------- Consistent EB kinematic probe ---------- */
static void apply_eb(double *wy)
{
    int i;
    double xmin = g_x0[0];
    for (i = 1; i < sphere_num; ++i)
        if (g_x0[i] < xmin) xmin = g_x0[i];
    for (i = 0; i < sphere_num; ++i) {
        double x = g_x0[i] - xmin;
        double z0 = g_z0[i];
        sphere_x[i] = g_x0[i] + KAPPA * x * z0;
        sphere_y[i] = g_y0[i];
        sphere_z[i] = g_z0[i] - 0.5 * KAPPA * x * x;
        wy[i] = KAPPA * x;
    }
}

static void set_us_contact(const double *wy)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        double dx, dy, dz, L, nx, ny, nz;
        double rAx, rAy, rAz, rBx, rBy, rBz;
        double uax, uay, uaz, ubx, uby, ubz;
        double tAx, tAy, tAz, tBx, tBy, tBz;
        double urx, ury, urz, un, wry, wtn;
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
        cross(0.0, wy[a], 0.0, rAx, rAy, rAz, &tAx, &tAy, &tAz);
        cross(0.0, wy[c], 0.0, rBx, rBy, rBz, &tBx, &tBy, &tBz);
        urx = (uax + tAx) - (ubx + tBx);
        ury = (uay + tAy) - (uby + tBy);
        urz = (uaz + tAz) - (ubz + tBz);
        un = urx * nx + ury * ny + urz * nz;
        bond_usx[b] = urx - un * nx;
        bond_usy[b] = ury - un * ny;
        bond_usz[b] = urz - un * nz;
        wry = wy[a] - wy[c];
        wtn = wry * ny;
        bond_tht[b] = wtn;
        bond_thbx[b] = -wtn * nx;
        bond_thby[b] = wry - wtn * ny;
        bond_thbz[b] = -wtn * nz;
    }
}

static void sum_tip_My(double *My)
{
    int i;
    double xmax = g_x0[0];
    *My = 0.0;
    for (i = 1; i < sphere_num; ++i)
        if (g_x0[i] > xmax) xmax = g_x0[i];
    for (i = 0; i < sphere_num; ++i) {
        if (fabs(g_x0[i] - xmax) > 1e-9) continue;
        *My += -(sphere_z[i]) * sphere_fx[i]
             + (g_x0[i] - xmax) * sphere_fz[i];
        if (sphere_ty) *My += sphere_ty[i];
    }
}

static void eb_probe(const char *tag, double *ei_full, double *ei_fs,
                     double *mean_us, double *fs_My_frac)
{
    double *wy;
    double My_f, My_s;
    int b, n = 0;
    double sus = 0.0;

    wy = (double *)calloc((size_t)sphere_num, sizeof(double));
    restore_x0();
    apply_eb(wy);
    clear_bond_state();
    set_us_contact(wy);
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        sus += sqrt(bond_usx[b] * bond_usx[b] + bond_usy[b] * bond_usy[b] +
                    bond_usz[b] * bond_usz[b]);
        n++;
    }
    *mean_us = sus / (n + 1e-30);

    set_channels(1, 1, 1, 1);
    sphere_clear_force();
    proto_dt = 0.0;
    bond_compute_force_parallel();
    sum_tip_My(&My_f);
    *ei_full = fabs(My_f) / KAPPA;

    set_channels(0, 1, 0, 0);
    sphere_clear_force();
    bond_compute_force_parallel();
    sum_tip_My(&My_s);
    *ei_fs = fabs(My_s) / KAPPA;
    *fs_My_frac = fabs(My_s) / (fabs(My_f) + fabs(My_s) + 1e-30);
    /* better: |My_s|/(|My_f|+eps) as share if same sign field */
    *fs_My_frac = fabs(My_s) / (fabs(My_f) + 1e-30);

    set_channels(1, 1, 1, 1);
    printf("[Aniso] EB probe %s: EI_dem/EI=%.4e  Fs|My|/|My_full|=%.4e  mean|us|=%.3e\n",
           tag, (*ei_full) / EI_cont(), *fs_My_frac, *mean_us);
    free(wy);
}

int main(void)
{
    double tip;
    double ei2, ei2fs, us2, frac2;
    double ei4, ei4fs, us4, frac4;
    int rc;
    FILE *fp;
    char path[512];

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    printf("[Aniso] 2x2 lattice anisotropy + 2x2/4x4 EB probe; law unchanged\n");

    /* ---- Geometry 2x2 ---- */
    if (prototype_initialize(16, 16, 4096, 16384) != 0) return 2;
    rc = setup_pack(200, 2, 2, 0.005, 0);
    if (rc != 0) { printf("setup 2x2 geom fail %d\n", rc); return 3; }
    write_dir_hist("2x2");
    prototype_finalize();
    free_x0();

    /* ---- Geometry 4x4 ---- */
    if (prototype_initialize(16, 16, 8192, 65536) != 0) return 2;
    rc = setup_pack(400, 4, 4, 0.0025, 0);
    if (rc != 0) { printf("setup 4x4 geom fail %d\n", rc); return 3; }
    write_dir_hist("4x4");

    /* EB probe 4x4 while pack alive */
    eb_probe("4x4", &ei4, &ei4fs, &us4, &frac4);
    prototype_finalize();
    free_x0();

    /* EB probe 2x2 */
    if (prototype_initialize(16, 16, 4096, 16384) != 0) return 2;
    rc = setup_pack(200, 2, 2, 0.005, 0);
    if (rc != 0) return 3;
    eb_probe("2x2", &ei2, &ei2fs, &us2, &frac2);
    prototype_finalize();
    free_x0();

    /* QS 2x2 for Fs anisotropy under end load */
    if (prototype_initialize(16, 16, 4096, 16384) != 0) return 2;
    rc = setup_pack(200, 2, 2, 0.005, 1);
    if (rc != 0) return 3;
    rc = run_qs_2x2(&tip);
    if (rc != 0) {
        prototype_finalize();
        return 4;
    }
    write_qs_aniso(tip);
    prototype_finalize();
    free_x0();

    snprintf(path, sizeof(path), "%s/report/lattice_aniso.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "2x2 DEM lattice anisotropy diagnostic\n");
        fprintf(fp, "PARALLEL_MIN v0.1 UNCHANGED\n\n");
        fprintf(fp, "=== Consistent EB kinematic (no QS) ===\n");
        fprintf(fp, "2x2: EI_dem/EI=%.6e  |My_Fs|/|My_Full|=%.6e  mean|us|=%.3e\n",
                ei2 / EI_cont(), frac2, us2);
        fprintf(fp, "4x4: EI_dem/EI=%.6e  |My_Fs|/|My_Full|=%.6e  mean|us|=%.3e\n",
                ei4 / EI_cont(), frac4, us4);
        fprintf(fp, "Under consistent EB, Fs contribution to My should be ~0;\n");
        fprintf(fp, "both resolutions should be soft-ish (EA disk fill), not 24x stiff.\n\n");
        fprintf(fp, "=== 2x2 end-force QS ===\n");
        fprintf(fp, "tip_DEM=%.6e  |tip_EB/tip|=%.4f\n", tip,
                fabs(tip_eb()) / (fabs(tip) + 1e-30));
        fprintf(fp, "See fs_dir_summary_2x2.csv, section_Fs_Mb_M_2x2.csv,\n");
        fprintf(fp, "mirror_pairs_2x2.csv, qs_aniso_2x2.txt\n\n");
        fprintf(fp, "=== Verdict ===\n");
        if (frac2 < 0.05 && frac4 < 0.05 &&
            fabs(tip_eb()) / (fabs(tip) + 1e-30) > 10.0)
            fprintf(fp, "23.7x is NOT from Bond Law under pure EB (Fs~0 there).\n"
                        "It appears under end-load QS on coarse 2x2 SC lattice\n"
                        "(low coordination / anisotropic bond paths with Fs).\n"
                        "4x4 EB probe also lacks spurious Fs — points to discrete\n"
                        "lattice under cantilever loading, not pb_kn/pb_ks formula.\n");
        else
            fprintf(fp, "See numbers above; inspect direction Fs shares.\n");
        fclose(fp);
    }

    printf("[Aniso] DONE %s/report/lattice_aniso.txt\n", OUT_DIR);
    return 0;
}
