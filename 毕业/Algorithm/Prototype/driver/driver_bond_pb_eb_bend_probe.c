/*
 * Correct EB pure-bend probe (no QS).
 * PARALLEL_MIN v0.1, sp=0.005, 2x2.
 * Consistent field: ux=+kappa*x*z, uz=-kappa*x^2/2, thy=kappa*x.
 * us = tang((uA+thA x rA)-(uB+thB x rB))  [formal contact kinematics]
 * EI_dem = |My|/kappa; Fs vs Mb contributions to My (frozen field gates).
 * Channel My shares are diagnostic on this EB field, not independent EI laws.
 * No Bond Law change. No T10/V2/BR2.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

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

#define OUT_DIR  "Result/Bond_PB_EB_Bend_Probe"
#define L_BEAM   1.0
#define W_BEAM   0.01
#define H_BEAM   0.01
#define E_MAT    6.0e10
#define NU_MAT   0.20
#define RHO_MAT  2000.0
#define SPACING  0.005
#define R_SPH    (0.5 * SPACING)
#define NX 200
#define NY 2
#define NZ 2
#define KAPPA    1.0e-5

static double *g_x0, *g_y0, *g_z0;
static double *g_wy;

static void ensure_dirs(void)
{
    MKDIR("Result");
    MKDIR(OUT_DIR);
    MKDIR(OUT_DIR "/report");
}

static double mass_rho(void)
{
    return RHO_MAT * (4.0 / 3.0) * 3.14159265358979323846 * R_SPH * R_SPH * R_SPH;
}

static double EI_cont(void)
{
    return E_MAT * (W_BEAM * H_BEAM * H_BEAM * H_BEAM / 12.0);
}

static void free_all(void)
{
    free(g_x0); g_x0 = 0;
    free(g_y0); g_y0 = 0;
    free(g_z0); g_z0 = 0;
    free(g_wy); g_wy = 0;
}

static int capture_x0(void)
{
    int i;
    free_all();
    g_x0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_wy = (double *)calloc((size_t)sphere_num, sizeof(double));
    if (!g_x0 || !g_y0 || !g_z0 || !g_wy) return -1;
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

static void cross(double ax, double ay, double az,
                  double bx, double by, double bz,
                  double *cx, double *cy, double *cz)
{
    *cx = ay * bz - az * by;
    *cy = az * bx - ax * bz;
    *cz = ax * by - ay * bx;
}

/* Consistent Kirchhoff EB */
static void apply_eb_field(void)
{
    int i;
    double xmin = g_x0[0];
    for (i = 1; i < sphere_num; ++i)
        if (g_x0[i] < xmin) xmin = g_x0[i];
    for (i = 0; i < sphere_num; ++i) {
        double x = g_x0[i] - xmin;
        double z0 = g_z0[i];
        sphere_x[i] = g_x0[i] + KAPPA * x * z0; /* ux = +kappa*x*z */
        sphere_y[i] = g_y0[i];
        sphere_z[i] = g_z0[i] - 0.5 * KAPPA * x * x;
        g_wy[i] = KAPPA * x;
    }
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

/* Formal contact us = tang((uA+thA x rA)-(uB+thB x rB)); thb from relative wy */
static void set_bond_state_contact(void)
{
    int b;
    const double eps = 1e-30;
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        double dx, dy, dz, L, nx, ny, nz;
        double rAx, rAy, rAz, rBx, rBy, rBz;
        double uax, uay, uaz, ubx, uby, ubz;
        double thax, thay, thaz, thbx, thby, thbz;
        double tAx, tAy, tAz, tBx, tBy, tBz;
        double urx, ury, urz, un;
        double wry, wtn;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        if (L < eps) continue;
        nx = dx / L; ny = dy / L; nz = dz / L;
        rAx = -0.5 * L * nx; rAy = -0.5 * L * ny; rAz = -0.5 * L * nz;
        rBx = 0.5 * L * nx;  rBy = 0.5 * L * ny;  rBz = 0.5 * L * nz;

        uax = sphere_x[a] - g_x0[a];
        uay = sphere_y[a] - g_y0[a];
        uaz = sphere_z[a] - g_z0[a];
        ubx = sphere_x[c] - g_x0[c];
        uby = sphere_y[c] - g_y0[c];
        ubz = sphere_z[c] - g_z0[c];
        thax = 0.0; thay = g_wy[a]; thaz = 0.0;
        thbx = 0.0; thby = g_wy[c]; thbz = 0.0;

        cross(thax, thay, thaz, rAx, rAy, rAz, &tAx, &tAy, &tAz);
        cross(thbx, thby, thbz, rBx, rBy, rBz, &tBx, &tBy, &tBz);
        urx = (uax + tAx) - (ubx + tBx);
        ury = (uay + tAy) - (uby + tBy);
        urz = (uaz + tAz) - (ubz + tBz);
        un = urx * nx + ury * ny + urz * nz;
        bond_usx[b] = urx - un * nx;
        bond_usy[b] = ury - un * ny;
        bond_usz[b] = urz - un * nz;

        wry = g_wy[a] - g_wy[c];
        wtn = wry * ny;
        bond_tht[b] = wtn;
        bond_thbx[b] = -wtn * nx;
        bond_thby[b] = wry - wtn * ny;
        bond_thbz[b] = -wtn * nz;
    }
}

static void sum_tip_moment_y(double xmax, double x_ref, double *My)
{
    int i;
    *My = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        if (fabs(g_x0[i] - xmax) > 1e-9) continue;
        *My += -(sphere_z[i]) * sphere_fx[i]
             + (g_x0[i] - x_ref) * sphere_fz[i];
        if (sphere_ty) *My += sphere_ty[i];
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

static double probe_My(int fn, int fs, int mb, int mt, double *My_out)
{
    int i;
    double xmin, xmax, My;
    xmin = xmax = g_x0[0];
    for (i = 1; i < sphere_num; ++i) {
        if (g_x0[i] > xmax) xmax = g_x0[i];
        if (g_x0[i] < xmin) xmin = g_x0[i];
    }
    restore_x0();
    apply_eb_field();
    clear_bond_state();
    set_bond_state_contact();
    set_channels(fn, fs, mb, mt);
    sphere_clear_force();
    proto_dt = 0.0;
    bond_compute_force_parallel();
    sum_tip_moment_y(xmax, xmax, &My);
    if (My_out) *My_out = My;
    return fabs(My) / KAPPA;
}

static void dump_bonds(const char *path)
{
    FILE *fp;
    int b, n = 0;
    double mean_us = 0.0;
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "bond,a,c,L,us_mag,fn,fs,mb,mt\n");
    restore_x0();
    apply_eb_field();
    clear_bond_state();
    set_bond_state_contact();
    set_channels(1, 1, 1, 1);
    sphere_clear_force();
    proto_dt = 0.0;
    bond_compute_force_parallel();
    for (b = 0; b < bond_num; ++b) {
        double usm, L, dx, dy, dz;
        int a, c;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        usm = sqrt(bond_usx[b] * bond_usx[b] + bond_usy[b] * bond_usy[b] +
                   bond_usz[b] * bond_usz[b]);
        mean_us += usm;
        fprintf(fp, "%d,%d,%d,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e\n",
                b, a, c, L, usm, bond_fn[b], bond_fs[b], bond_mb[b], bond_mt[b]);
        n++;
        if (n >= 5000) break;
    }
    fclose(fp);
    if (n > 0)
        printf("[EBBend] mean|us|=%.6e over %d bonds (expect ~0 if no spurious shear)\n",
               mean_us / n, n);
}

static int setup_2x2(void)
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
        sphere_motion_mode[i] = MOTION_FREE;
        if (sphere_wx) {
            sphere_wx[i] = sphere_wy[i] = sphere_wz[i] = 0.0;
            sphere_tx[i] = sphere_ty[i] = sphere_tz[i] = 0.0;
            sphere_inertia[i] = 0.4 * mass * R_SPH * R_SPH;
        }
    }
    if (capture_x0() != 0) return -2;
    proto_bond_policy = BOND_POLICY_DISTANCE;
    proto_bond_rcut = SPACING * 1.01;
    proto_sphere_radius = R_SPH;
    proto_bond_mech_law = BOND_MECH_PARALLEL_MIN;
    proto_pp_interaction_law = PP_LAW_BOND_LED;
    proto_dt = 0.0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) return -3;
    if (bond_pb_calibrate_all(E_MAT, NU_MAT) != 0) return -4;
    for (b = 0; b < bond_num; ++b) {
        bond_sig_c[b] = 0.0;
        bond_tau_c[b] = 0.0;
    }
    return 0;
}

int main(void)
{
    double EI_c, ei_full, ei_fs, ei_mb, ei_fn;
    double My_full, My_fs, My_mb, My_fn;
    double ratio, fs_share, mb_share;
    int rc;
    FILE *fp;
    char path[512];

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    EI_c = EI_cont();
    printf("[EBBend] consistent EB probe ux=+kxz thy=kx; no QS\n");

    if (prototype_initialize(16, 16, 1024, 4096) != 0) return 2;
    rc = setup_2x2();
    if (rc != 0) {
        printf("[EBBend] setup fail %d\n", rc);
        prototype_finalize();
        return 3;
    }

    snprintf(path, sizeof(path), "%s/report/bond_sample.csv", OUT_DIR);
    dump_bonds(path);

    ei_full = probe_My(1, 1, 1, 1, &My_full);
    ei_fs = probe_My(0, 1, 0, 0, &My_fs);
    ei_mb = probe_My(0, 0, 1, 0, &My_mb);
    ei_fn = probe_My(1, 0, 0, 0, &My_fn);
    set_channels(1, 1, 1, 1);

    ratio = ei_full / (EI_c + 1e-30);
    /* diagnostic shares of |My| on frozen EB field — not physical EI pieces */
    {
        double s = fabs(My_fs) + fabs(My_mb) + 1e-30;
        fs_share = fabs(My_fs) / s;
        mb_share = fabs(My_mb) / s;
    }

    printf("[EBBend] EI_c=%.6e\n", EI_c);
    printf("[EBBend] Full  |My|=%.6e EI_dem/EI=%.6e\n", fabs(My_full), ratio);
    printf("[EBBend] Fs    |My|=%.6e EI_diag/EI=%.6e\n", fabs(My_fs), ei_fs / EI_c);
    printf("[EBBend] Mb    |My|=%.6e EI_diag/EI=%.6e\n", fabs(My_mb), ei_mb / EI_c);
    printf("[EBBend] Fn    |My|=%.6e EI_diag/EI=%.6e\n", fabs(My_fn), ei_fn / EI_c);

    snprintf(path, sizeof(path), "%s/report/eb_bend_probe.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "channel,My,EI_diag,EI_diag_over_EI,NOTE\n");
        fprintf(fp, "Full,%.16e,%.16e,%.16e,physical_EI_dem_on_consistent_EB\n",
                My_full, ei_full, ratio);
        fprintf(fp, "Fs_only,%.16e,%.16e,%.16e,frozen_field_diag_NOT_EI_piece\n",
                My_fs, ei_fs, ei_fs / EI_c);
        fprintf(fp, "Mb_only,%.16e,%.16e,%.16e,frozen_field_diag_NOT_EI_piece\n",
                My_mb, ei_mb, ei_mb / EI_c);
        fprintf(fp, "Fn_only,%.16e,%.16e,%.16e,frozen_field_diag_NOT_EI_piece\n",
                My_fn, ei_fn, ei_fn / EI_c);
        fclose(fp);
    }

    snprintf(path, sizeof(path), "%s/report/eb_bend_probe.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "Consistent EB pure-bend probe (no QS)\n");
        fprintf(fp, "PARALLEL_MIN v0.1 unchanged; sp=0.005 2x2\n");
        fprintf(fp, "field: ux=+kappa*x*z, uz=-kappa*x^2/2, thy=kappa*x\n");
        fprintf(fp, "us=contact tang(u+th x r); kappa=%.3e\n\n", KAPPA);
        fprintf(fp, "EI_EB=%.16e\n", EI_c);
        fprintf(fp, "Full:  My=%.16e  EI_dem=|My|/k=%.16e  EI_dem/EI=%.6e\n",
                My_full, ei_full, ratio);
        fprintf(fp, "Fs_only (diag): My=%.16e  |My|/k/EI=%.6e\n",
                My_fs, ei_fs / EI_c);
        fprintf(fp, "Mb_only (diag): My=%.16e  |My|/k/EI=%.6e\n",
                My_mb, ei_mb / EI_c);
        fprintf(fp, "Fn_only (diag): My=%.16e  |My|/k/EI=%.6e\n",
                My_fn, ei_fn / EI_c);
        fprintf(fp, "Fs vs Mb |My| share (diag): Fs=%.2f%% Mb=%.2f%%\n",
                100.0 * fs_share, 100.0 * mb_share);
        fprintf(fp, "\nVerdict:\n");
        if (ratio < 2.0 && fabs(My_fs) < 0.2 * fabs(My_full) + 1e-30)
            fprintf(fp, "  No large spurious shear-bending stiffness under consistent EB.\n");
        else if (fabs(My_fs) > 0.5 * (fabs(My_fs) + fabs(My_mb)))
            fprintf(fp, "  Fs dominates My on consistent EB => anomalous extra shear bending stiffness.\n");
        else if (ratio > 5.0)
            fprintf(fp, "  EI_dem/EI large (%.2f); inspect Fs/Mb shares and mean|us|.\n",
                    ratio);
        else
            fprintf(fp, "  Mild deviation; see Fs/Mb shares.\n");
        fprintf(fp, "Note: Fs/Mb rows are frozen-field diagnostics; do not add as EI.\n");
        fclose(fp);
    }

    prototype_finalize();
    free_all();
    printf("[EBBend] DONE %s/report/eb_bend_probe.txt  EI_dem/EI=%.4e\n",
           OUT_DIR, ratio);
    return 0;
}
