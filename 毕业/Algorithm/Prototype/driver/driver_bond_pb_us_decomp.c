/*
 * PARALLEL_MIN us/Fs kinematics diagnostic (no formal param change).
 * sp=0.005, 2x2, same pure-bend kinematic probe.
 * Per-bond: us_trans, us_rot, Fs, n, rA/rB.
 * Modes: both | translation-only | rotation-only -> EI_dem/EI.
 * Driver sets bond_us* (dt=0); formal force law unchanged.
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

#define OUT_DIR  "Result/Bond_PB_Us_Decomp"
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

enum { US_BOTH = 0, US_TRANS = 1, US_ROT = 2 };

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

static void clear_bond_state(void)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        bond_usx[b] = bond_usy[b] = bond_usz[b] = 0.0;
        bond_thbx[b] = bond_thby[b] = bond_thbz[b] = 0.0;
        bond_tht[b] = 0.0;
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

static void apply_bend_field(void)
{
    int i;
    double xmin = g_x0[0];
    for (i = 1; i < sphere_num; ++i)
        if (g_x0[i] < xmin) xmin = g_x0[i];
    for (i = 0; i < sphere_num; ++i) {
        double x = g_x0[i] - xmin;
        double z0 = g_z0[i];
        sphere_x[i] = g_x0[i] - KAPPA * x * z0;
        sphere_y[i] = g_y0[i];
        sphere_z[i] = g_z0[i] - 0.5 * KAPPA * x * x;
        g_wy[i] = KAPPA * x;
    }
}

/* Contact kinematics:
 *   u_rel_c = (uA + thetaA x rA) - (uB + thetaB x rB)
 *   us = u_rel_c - (u_rel_c · n) n
 *   us_trans from uA-uB only; us_rot from theta x r only.
 */
static void compute_us_parts(int b,
                             double *ustx, double *usty, double *ustz,
                             double *usrx, double *usry, double *usrz,
                             double *nx, double *ny, double *nz,
                             double *rAx, double *rAy, double *rAz,
                             double *rBx, double *rBy, double *rBz,
                             double *L_out)
{
    int a = bond_sphereA[b], c = bond_sphereB[b];
    double dx, dy, dz, L, nxx, nyy, nzz;
    double uax, uay, uaz, ubx, uby, ubz;
    double thax, thay, thaz, thbx, thby, thbz;
    double tAx, tAy, tAz, tBx, tBy, tBz;
    double utx, uty, utz, unt;
    double urrx, urry, urrz, unr;
    const double eps = 1e-30;

    dx = sphere_x[a] - sphere_x[c];
    dy = sphere_y[a] - sphere_y[c];
    dz = sphere_z[a] - sphere_z[c];
    L = sqrt(dx * dx + dy * dy + dz * dz);
    if (L < eps) {
        *ustx = *usty = *ustz = 0.0;
        *usrx = *usry = *usrz = 0.0;
        *nx = *ny = *nz = 0.0;
        *rAx = *rAy = *rAz = *rBx = *rBy = *rBz = 0.0;
        *L_out = 0.0;
        return;
    }
    nxx = dx / L; nyy = dy / L; nzz = dz / L;
    *nx = nxx; *ny = nyy; *nz = nzz;
    *L_out = L;
    *rAx = -0.5 * L * nxx;
    *rAy = -0.5 * L * nyy;
    *rAz = -0.5 * L * nzz;
    *rBx = 0.5 * L * nxx;
    *rBy = 0.5 * L * nyy;
    *rBz = 0.5 * L * nzz;

    uax = sphere_x[a] - g_x0[a];
    uay = sphere_y[a] - g_y0[a];
    uaz = sphere_z[a] - g_z0[a];
    ubx = sphere_x[c] - g_x0[c];
    uby = sphere_y[c] - g_y0[c];
    ubz = sphere_z[c] - g_z0[c];

    thax = 0.0; thay = g_wy[a]; thaz = 0.0;
    thbx = 0.0; thby = g_wy[c]; thbz = 0.0;

    /* translation: uA - uB */
    utx = uax - ubx;
    uty = uay - uby;
    utz = uaz - ubz;
    unt = utx * nxx + uty * nyy + utz * nzz;
    *ustx = utx - unt * nxx;
    *usty = uty - unt * nyy;
    *ustz = utz - unt * nzz;

    /* rotation: (thetaA x rA) - (thetaB x rB) */
    cross(thax, thay, thaz, *rAx, *rAy, *rAz, &tAx, &tAy, &tAz);
    cross(thbx, thby, thbz, *rBx, *rBy, *rBz, &tBx, &tBy, &tBz);
    urrx = tAx - tBx;
    urry = tAy - tBy;
    urrz = tAz - tBz;
    unr = urrx * nxx + urry * nyy + urrz * nzz;
    *usrx = urrx - unr * nxx;
    *usry = urry - unr * nyy;
    *usrz = urrz - unr * nzz;
}

static void set_us_mode(int mode)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        double ustx, usty, ustz, usrx, usry, usrz;
        double nx, ny, nz, rAx, rAy, rAz, rBx, rBy, rBz, L;
        double wry, wtn;
        int a, c;
        if (bond_active[b] != BOND_ACTIVE) continue;
        compute_us_parts(b, &ustx, &usty, &ustz, &usrx, &usry, &usrz,
                         &nx, &ny, &nz, &rAx, &rAy, &rAz, &rBx, &rBy, &rBz, &L);
        if (mode == US_TRANS) {
            bond_usx[b] = ustx;
            bond_usy[b] = usty;
            bond_usz[b] = ustz;
        } else if (mode == US_ROT) {
            bond_usx[b] = usrx;
            bond_usy[b] = usry;
            bond_usz[b] = usrz;
        } else {
            bond_usx[b] = ustx + usrx;
            bond_usy[b] = usty + usry;
            bond_usz[b] = ustz + usrz;
        }
        /* thb from relative wy (for Mb; formal when moments enabled) */
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        wry = g_wy[a] - g_wy[c];
        wtn = wry * ny;
        bond_tht[b] = wtn;
        bond_thbx[b] = -wtn * nx;
        bond_thby[b] = wry - wtn * ny;
        bond_thbz[b] = -wtn * nz;
    }
}

static void dump_bond_us(const char *path)
{
    FILE *fp;
    int b, n = 0;
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp,
            "bond,a,c,L,nx,ny,nz,rAx,rAy,rAz,rBx,rBy,rBz,"
            "us_trans_x,us_trans_y,us_trans_z,us_trans_mag,"
            "us_rot_x,us_rot_y,us_rot_z,us_rot_mag,"
            "us_both_mag,Fs,fn,mb,mt\n");
    /* evaluate Full us + force once for Fs dump */
    restore_x0();
    apply_bend_field();
    clear_bond_state();
    set_us_mode(US_BOTH);
    sphere_clear_force();
    proto_dt = 0.0;
    proto_pb_enable_fn = 1;
    proto_pb_enable_fs = 1;
    proto_pb_enable_mb = 1;
    proto_pb_enable_mt = 1;
    bond_compute_force_parallel();

    for (b = 0; b < bond_num; ++b) {
        double ustx, usty, ustz, usrx, usry, usrz;
        double nx, ny, nz, rAx, rAy, rAz, rBx, rBy, rBz, L;
        double mt, mr, mboth;
        if (bond_active[b] != BOND_ACTIVE) continue;
        compute_us_parts(b, &ustx, &usty, &ustz, &usrx, &usry, &usrz,
                         &nx, &ny, &nz, &rAx, &rAy, &rAz, &rBx, &rBy, &rBz, &L);
        mt = sqrt(ustx * ustx + usty * usty + ustz * ustz);
        mr = sqrt(usrx * usrx + usry * usry + usrz * usrz);
        mboth = sqrt((ustx + usrx) * (ustx + usrx) +
                     (usty + usry) * (usty + usry) +
                     (ustz + usrz) * (ustz + usrz));
        fprintf(fp,
                "%d,%d,%d,%.16e,%.16e,%.16e,%.16e,"
                "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
                "%.16e,%.16e,%.16e,%.16e,"
                "%.16e,%.16e,%.16e,%.16e,"
                "%.16e,%.16e,%.16e,%.16e,%.16e\n",
                b, bond_sphereA[b], bond_sphereB[b], L, nx, ny, nz,
                rAx, rAy, rAz, rBx, rBy, rBz,
                ustx, usty, ustz, mt,
                usrx, usry, usrz, mr,
                mboth, bond_fs[b], bond_fn[b], bond_mb[b], bond_mt[b]);
        n++;
        if (n >= 5000) break; /* cap file size; topology small anyway */
    }
    fclose(fp);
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

static double probe_EI(int us_mode)
{
    int i;
    double xmin, xmax, My;
    xmin = xmax = g_x0[0];
    for (i = 1; i < sphere_num; ++i) {
        if (g_x0[i] > xmax) xmax = g_x0[i];
        if (g_x0[i] < xmin) xmin = g_x0[i];
    }
    restore_x0();
    apply_bend_field();
    clear_bond_state();
    set_us_mode(us_mode);
    /* formal channels on */
    proto_pb_enable_fn = 1;
    proto_pb_enable_fs = 1;
    proto_pb_enable_mb = 1;
    proto_pb_enable_mt = 1;
    proto_pb_bending_scale = 1.0;
    sphere_clear_force();
    proto_dt = 0.0;
    bond_compute_force_parallel();
    sum_tip_moment_y(xmax, xmax, &My);
    return fabs(My) / KAPPA;
}

static double probe_EI_fs_only(int us_mode)
{
    int i;
    double xmin, xmax, My;
    xmin = xmax = g_x0[0];
    for (i = 1; i < sphere_num; ++i) {
        if (g_x0[i] > xmax) xmax = g_x0[i];
        if (g_x0[i] < xmin) xmin = g_x0[i];
    }
    restore_x0();
    apply_bend_field();
    clear_bond_state();
    set_us_mode(us_mode);
    proto_pb_enable_fn = 0;
    proto_pb_enable_fs = 1;
    proto_pb_enable_mb = 0;
    proto_pb_enable_mt = 0;
    proto_pb_bending_scale = 1.0;
    sphere_clear_force();
    proto_dt = 0.0;
    bond_compute_force_parallel();
    sum_tip_moment_y(xmax, xmax, &My);
    /* restore enables */
    proto_pb_enable_fn = proto_pb_enable_fs = 1;
    proto_pb_enable_mb = proto_pb_enable_mt = 1;
    return fabs(My) / KAPPA;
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
    double EI_c, e_both, e_trans, e_rot;
    double f_both, f_trans, f_rot;
    double e_fs_both, e_fs_trans, e_fs_rot;
    int rc;
    FILE *fp;
    char path[512];

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    EI_c = EI_cont();
    printf("[UsDecomp] us trans/rot probe; sp=0.005 2x2\n");

    if (prototype_initialize(16, 16, 1024, 4096) != 0) return 2;
    rc = setup_2x2();
    if (rc != 0) {
        printf("[UsDecomp] setup fail %d\n", rc);
        prototype_finalize();
        return 3;
    }

    snprintf(path, sizeof(path), "%s/report/bond_us_parts.csv", OUT_DIR);
    dump_bond_us(path);
    printf("[UsDecomp] wrote %s\n", path);

    e_both = probe_EI(US_BOTH);
    e_trans = probe_EI(US_TRANS);
    e_rot = probe_EI(US_ROT);
    f_both = e_both / (EI_c + 1e-30);
    f_trans = e_trans / (EI_c + 1e-30);
    f_rot = e_rot / (EI_c + 1e-30);

    e_fs_both = probe_EI_fs_only(US_BOTH);
    e_fs_trans = probe_EI_fs_only(US_TRANS);
    e_fs_rot = probe_EI_fs_only(US_ROT);

    printf("[UsDecomp] Full channels:\n");
    printf("  both        EI_dem/EI=%.6e\n", f_both);
    printf("  trans-only  EI_dem/EI=%.6e\n", f_trans);
    printf("  rot-only    EI_dem/EI=%.6e\n", f_rot);
    printf("[UsDecomp] Fs-only channels:\n");
    printf("  both        EI_dem/EI=%.6e\n", e_fs_both / EI_c);
    printf("  trans-only  EI_dem/EI=%.6e\n", e_fs_trans / EI_c);
    printf("  rot-only    EI_dem/EI=%.6e\n", e_fs_rot / EI_c);

    snprintf(path, sizeof(path), "%s/report/us_decomp.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "mode,scope,EI_c,EI_dem,EI_dem_over_EI\n");
        fprintf(fp, "both,Full,%.16e,%.16e,%.16e\n", EI_c, e_both, f_both);
        fprintf(fp, "trans_only,Full,%.16e,%.16e,%.16e\n", EI_c, e_trans, f_trans);
        fprintf(fp, "rot_only,Full,%.16e,%.16e,%.16e\n", EI_c, e_rot, f_rot);
        fprintf(fp, "both,Fs_only,%.16e,%.16e,%.16e\n",
                EI_c, e_fs_both, e_fs_both / EI_c);
        fprintf(fp, "trans_only,Fs_only,%.16e,%.16e,%.16e\n",
                EI_c, e_fs_trans, e_fs_trans / EI_c);
        fprintf(fp, "rot_only,Fs_only,%.16e,%.16e,%.16e\n",
                EI_c, e_fs_rot, e_fs_rot / EI_c);
        fclose(fp);
    }
    snprintf(path, sizeof(path), "%s/report/us_decomp.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "PARALLEL_MIN us kinematics decomposition\n");
        fprintf(fp, "sp=0.005 2x2; pure-bend probe; dt=0 driver-set us\n");
        fprintf(fp, "us_trans = tang(uA-uB); us_rot = tang(thetaA x rA - thetaB x rB)\n");
        fprintf(fp, "both = us_trans + us_rot\n");
        fprintf(fp, "EI_c=%.16e\n\n", EI_c);
        fprintf(fp, "Full (Fn+Fs+Mb+Mt):\n");
        fprintf(fp, "  both       EI_dem/EI=%.6e\n", f_both);
        fprintf(fp, "  trans-only EI_dem/EI=%.6e\n", f_trans);
        fprintf(fp, "  rot-only   EI_dem/EI=%.6e\n", f_rot);
        fprintf(fp, "Fs-only:\n");
        fprintf(fp, "  both       EI_dem/EI=%.6e\n", e_fs_both / EI_c);
        fprintf(fp, "  trans-only EI_dem/EI=%.6e\n", e_fs_trans / EI_c);
        fprintf(fp, "  rot-only   EI_dem/EI=%.6e\n", e_fs_rot / EI_c);
        fprintf(fp, "\nVerdict:\n");
        if (f_trans > 10.0 * f_rot && f_trans > 0.5 * f_both)
            fprintf(fp, "  ~100x dominated by translational us (center relative)\n");
        else if (f_rot > 10.0 * f_trans && f_rot > 0.5 * f_both)
            fprintf(fp, "  ~100x dominated by rotational us (theta x r)\n");
        else
            fprintf(fp, "  ~100x from combination of trans and rot us\n");
        fprintf(fp, "Per-bond dump: report/bond_us_parts.csv\n");
        fprintf(fp, "Formal PARALLEL_MIN v0.1 not changed.\n");
        fclose(fp);
    }

    prototype_finalize();
    free_all();
    printf("[UsDecomp] DONE out=%s/report/us_decomp.txt\n", OUT_DIR);
    return 0;
}
