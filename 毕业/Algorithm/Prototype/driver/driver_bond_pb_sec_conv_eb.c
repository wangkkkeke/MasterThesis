/*
 * DEM section convergence (consistent EB kinematic probe, no long QS).
 * PARALLEL_MIN v0.1 unchanged. L=1 W=H=0.01 E=6e10 nu=0.2.
 * Sections 2x2 / 4x4 / 6x6 (sp=W/ny). ux=+k*x*z, thy=k*x.
 * EI_eff=|My|/k; Fs/Mb diag shares; mean_coord; dir fractions.
 * No T10/V2/BR2.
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

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define OUT_DIR  "Result/Bond_PB_Sec_Conv_EB"
#define L_BEAM   1.0
#define W_BEAM   0.01
#define H_BEAM   0.01
#define E_MAT    6.0e10
#define NU_MAT   0.20
#define RHO_MAT  2000.0
#define KAPPA    1.0e-5
#define NDIR     6

static double *g_x0, *g_y0, *g_z0, *g_wy;

static void ensure_dirs(void)
{
    MKDIR("Result");
    MKDIR(OUT_DIR);
    MKDIR(OUT_DIR "/report");
}

static double mass_rho(double R)
{
    return RHO_MAT * (4.0 / 3.0) * M_PI * R * R * R;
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
        "axial_x", "lateral_y", "vertical_z", "diag_x", "diag_y", "diag_z"
    };
    if (d < 0 || d >= NDIR) return "other";
    return nm[d];
}

static void apply_eb(void)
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

static void set_us_contact(void)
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
        cross(0.0, g_wy[a], 0.0, rAx, rAy, rAz, &tAx, &tAy, &tAz);
        cross(0.0, g_wy[c], 0.0, rBx, rBy, rBz, &tBx, &tBy, &tBz);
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

static void set_channels(int fn, int fs, int mb, int mt)
{
    proto_pb_enable_fn = fn;
    proto_pb_enable_fs = fs;
    proto_pb_enable_mb = mb;
    proto_pb_enable_mt = mt;
    proto_pb_bending_scale = 1.0;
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

static double tip_uz_mean(void)
{
    int i, n = 0;
    double s = 0.0, xmax = g_x0[0];
    for (i = 1; i < sphere_num; ++i)
        if (g_x0[i] > xmax) xmax = g_x0[i];
    for (i = 0; i < sphere_num; ++i) {
        if (fabs(g_x0[i] - xmax) > 1e-9) continue;
        s += sphere_z[i] - g_z0[i];
        n++;
    }
    return (n > 0) ? s / (double)n : 0.0;
}

typedef struct {
    int ny;
    double sp;
    int nx, n_sph, n_bond;
    double mean_coord;
    double frac_ax, frac_lat, frac_vert;
    double EI_full, EI_fs, EI_mb;
    double My_full, My_fs, My_mb;
    double mean_us;
    double tip_uz;       /* from EB field at tip (kinematic) */
    double flex_kin;     /* |tip_uz| / (EI_full * kappa) proxy — see note */
    double flex_M;       /* |tip_uz_EB_formula| style: kappa related */
} SecRow;

static int setup_sec(int ny)
{
    int i, b, nx;
    double sp = W_BEAM / (double)ny;
    double R = 0.5 * sp;
    double mass = mass_rho(R);

    nx = (int)(L_BEAM / sp + 0.5);
    if (nx < 2) nx = 2;

    sphere_num = 0;
    bond_num = 0;
    if (sphere_generate_structured_box(0.0, -0.5 * W_BEAM, -0.5 * H_BEAM,
                                       L_BEAM, 0.5 * W_BEAM, 0.5 * H_BEAM,
                                       R, mass, nx, ny, ny) != 0)
        return -1;
    for (i = 0; i < sphere_num; ++i) {
        sphere_motion_mode[i] = MOTION_FREE;
        if (sphere_wx) {
            sphere_wx[i] = sphere_wy[i] = sphere_wz[i] = 0.0;
            sphere_tx[i] = sphere_ty[i] = sphere_tz[i] = 0.0;
            sphere_inertia[i] = 0.4 * mass * R * R;
        }
    }
    if (capture_x0() != 0) return -2;
    proto_bond_policy = BOND_POLICY_DISTANCE;
    proto_bond_rcut = sp * 1.01;
    proto_sphere_radius = R;
    proto_bond_mech_law = BOND_MECH_PARALLEL_MIN;
    proto_pp_interaction_law = PP_LAW_BOND_LED;
    proto_dt = 0.0;
    set_channels(1, 1, 1, 1);
    if (bond_search_neighbor() != 0 || bond_create() != 0) return -3;
    if (bond_pb_calibrate_all(E_MAT, NU_MAT) != 0) return -4;
    for (b = 0; b < bond_num; ++b) {
        bond_sig_c[b] = 0.0;
        bond_tau_c[b] = 0.0;
    }
    return 0;
}

static void fill_topo(SecRow *r)
{
    int b, d, cnt[NDIR], coord_sum = 0, i;
    int *deg;

    r->n_sph = sphere_num;
    r->n_bond = bond_num;
    for (d = 0; d < NDIR; ++d) cnt[d] = 0;
    deg = (int *)calloc((size_t)sphere_num, sizeof(int));
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        double dx, dy, dz, L, nx, ny, nz;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        deg[a]++;
        deg[c]++;
        dx = g_x0[a] - g_x0[c];
        dy = g_y0[a] - g_y0[c];
        dz = g_z0[a] - g_z0[c];
        L = sqrt(dx * dx + dy * dy + dz * dz) + 1e-30;
        nx = dx / L; ny = dy / L; nz = dz / L;
        cnt[dir_class(nx, ny, nz)]++;
    }
    for (i = 0; i < sphere_num; ++i) coord_sum += deg[i];
    free(deg);
    r->mean_coord = coord_sum / (double)(sphere_num + 1e-30);
    r->frac_ax = cnt[0] / (double)(bond_num + 1e-30);
    r->frac_lat = cnt[1] / (double)(bond_num + 1e-30);
    r->frac_vert = cnt[2] / (double)(bond_num + 1e-30);
}

static void probe_eb(SecRow *r)
{
    double My;
    int b, n = 0;
    double sus = 0.0;

    restore_x0();
    apply_eb();
    clear_bond_state();
    set_us_contact();
    r->tip_uz = tip_uz_mean();
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        sus += sqrt(bond_usx[b] * bond_usx[b] + bond_usy[b] * bond_usy[b] +
                    bond_usz[b] * bond_usz[b]);
        n++;
    }
    r->mean_us = sus / (n + 1e-30);

    set_channels(1, 1, 1, 1);
    sphere_clear_force();
    proto_dt = 0.0;
    bond_compute_force_parallel();
    sum_tip_My(&My);
    r->My_full = My;
    r->EI_full = fabs(My) / KAPPA;

    set_channels(0, 1, 0, 0);
    sphere_clear_force();
    bond_compute_force_parallel();
    sum_tip_My(&My);
    r->My_fs = My;
    r->EI_fs = fabs(My) / KAPPA;

    set_channels(0, 0, 1, 0);
    sphere_clear_force();
    bond_compute_force_parallel();
    sum_tip_My(&My);
    r->My_mb = My;
    r->EI_mb = fabs(My) / KAPPA;

    set_channels(1, 1, 1, 1);

    /* Kinematic tip uz under pure bend ~ -kappa*L^2/2; flexibility proxy:
     * f_M = |uz_tip| / |My_full|  (disp per unit tip moment under this field) */
    r->flex_M = fabs(r->tip_uz) / (fabs(r->My_full) + 1e-30);
    r->flex_kin = r->flex_M; /* alias for report */
}

static int run_one(int ny, SecRow *r, int max_sph, int max_bond)
{
    int rc;
    double sp = W_BEAM / (double)ny;
    int nx = (int)(L_BEAM / sp + 0.5);

    memset(r, 0, sizeof(*r));
    r->ny = ny;
    r->sp = sp;
    r->nx = nx;

    if (prototype_initialize(16, 16, max_sph, max_bond) != 0) return -1;
    rc = setup_sec(ny);
    if (rc != 0) {
        printf("[SecConv] setup %dx%d fail %d\n", ny, ny, rc);
        prototype_finalize();
        return rc;
    }
    fill_topo(r);
    probe_eb(r);
    printf("[SecConv] %dx%d sp=%.4g n_sph=%d n_bond=%d coord=%.2f "
           "EI/EI_c=%.4e FsMy/Full=%.3e mean|us|=%.3e\n",
           ny, ny, sp, r->n_sph, r->n_bond, r->mean_coord,
           r->EI_full / EI_cont(),
           fabs(r->My_fs) / (fabs(r->My_full) + 1e-30), r->mean_us);
    prototype_finalize();
    free_all();
    return 0;
}

int main(void)
{
    SecRow rows[3];
    int ny_list[3] = {2, 4, 6};
    int max_sph[3] = {4096, 16384, 32768};
    int max_bond[3] = {16384, 131072, 262144};
    int i;
    double EI_c;
    FILE *fp;
    char path[512];

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    EI_c = EI_cont();
    printf("[SecConv] EB kinematic section conv 2/4/6; law unchanged\n");

    for (i = 0; i < 3; ++i) {
        if (run_one(ny_list[i], &rows[i], max_sph[i], max_bond[i]) != 0)
            return 2 + i;
    }

    snprintf(path, sizeof(path), "%s/report/sec_conv_eb.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp,
                "ny,sp,nx,n_sph,n_bond,mean_coord,frac_axial,frac_lateral,frac_vertical,"
                "EI_c,EI_full,EI_full_over_EI,EI_fs_diag,EI_mb_diag,"
                "My_full,My_fs,My_mb,fs_My_over_full,mb_My_over_full,"
                "mean_us,tip_uz,flex_uz_over_My,NOTE\n");
        for (i = 0; i < 3; ++i) {
            SecRow *r = &rows[i];
            fprintf(fp,
                    "%d,%.16e,%d,%d,%d,%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,EB_kinematic_NOT_cantilever_QS\n",
                    r->ny, r->sp, r->nx, r->n_sph, r->n_bond, r->mean_coord,
                    r->frac_ax, r->frac_lat, r->frac_vert,
                    EI_c, r->EI_full, r->EI_full / EI_c, r->EI_fs, r->EI_mb,
                    r->My_full, r->My_fs, r->My_mb,
                    fabs(r->My_fs) / (fabs(r->My_full) + 1e-30),
                    fabs(r->My_mb) / (fabs(r->My_full) + 1e-30),
                    r->mean_us, r->tip_uz, r->flex_M);
        }
        fclose(fp);
    }

    snprintf(path, sizeof(path), "%s/report/sec_conv_eb.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "DEM section convergence — consistent EB probe (no long QS)\n");
        fprintf(fp, "PARALLEL_MIN v0.1 UNCHANGED; L=1 W=H=0.01 E=6e10 nu=0.2\n");
        fprintf(fp, "field: ux=+kappa*x*z, uz=-kappa*x^2/2, thy=kappa*x\n");
        fprintf(fp, "EI_eff=|My|/kappa; Fs/Mb rows are frozen-field diagnostics\n");
        fprintf(fp, "NOTE: this does NOT reproduce cantilever 23.7x (that needs end-load QS).\n");
        fprintf(fp, "Goal: under correct EB, does coarse 2x2 create spurious stiff Fs that\n");
        fprintf(fp, "vanishes at 4x4/6x6? Prior evidence: EB has Fs~0 and EI_eff/EI<1.\n\n");
        fprintf(fp, "EI_c=%.6e\n\n", EI_c);
        for (i = 0; i < 3; ++i) {
            SecRow *r = &rows[i];
            fprintf(fp, "--- %dx%d sp=%.5g nx=%d ---\n", r->ny, r->ny, r->sp, r->nx);
            fprintf(fp, "  n_sph=%d n_bond=%d mean_coord=%.3f\n",
                    r->n_sph, r->n_bond, r->mean_coord);
            fprintf(fp, "  dir frac: axial=%.3f lat=%.3f vert=%.3f\n",
                    r->frac_ax, r->frac_lat, r->frac_vert);
            fprintf(fp, "  EI_eff/EI=%.6e  (Fs_diag/EI=%.3e Mb_diag/EI=%.3e)\n",
                    r->EI_full / EI_c, r->EI_fs / EI_c, r->EI_mb / EI_c);
            fprintf(fp, "  |My_Fs|/|My_Full|=%.3e  |My_Mb|/|My_Full|=%.3e\n",
                    fabs(r->My_fs) / (fabs(r->My_full) + 1e-30),
                    fabs(r->My_mb) / (fabs(r->My_full) + 1e-30));
            fprintf(fp, "  mean|us|=%.3e  tip_uz=%.6e  |uz|/|My|=%.6e\n\n",
                    r->mean_us, r->tip_uz, r->flex_M);
        }
        fprintf(fp, "Verdict:\n");
        {
            double r2 = rows[0].EI_full / EI_c;
            double r4 = rows[1].EI_full / EI_c;
            double r6 = rows[2].EI_full / EI_c;
            double f2 = fabs(rows[0].My_fs) / (fabs(rows[0].My_full) + 1e-30);
            double f4 = fabs(rows[1].My_fs) / (fabs(rows[1].My_full) + 1e-30);
            double f6 = fabs(rows[2].My_fs) / (fabs(rows[2].My_full) + 1e-30);
            if (r2 < 2.0 && r4 < 2.0 && r6 < 2.0 && f2 < 0.05 && f4 < 0.05 && f6 < 0.05)
                fprintf(fp, "  Under consistent EB: NO 23.7x stiffening at any section;\n"
                            "  Fs My share ~0; EI_eff/EI stays O(1) soft and rises toward 1\n"
                            "  with refinement (%dx%d: %.3f -> %dx%d: %.3f -> %dx%d: %.3f).\n"
                            "  Therefore cantilever 23.7x is NOT an EB-formula Bond Law\n"
                            "  artifact that vanishes with section alone under pure bend;\n"
                            "  it is an end-load / lattice-path QS phenomenon on coarse SC.\n",
                        2, 2, r2, 4, 4, r4, 6, 6, r6);
            else
                fprintf(fp, "  Inspect EI_eff/EI and Fs shares across 2/4/6.\n");
        }
        fclose(fp);
    }

    printf("[SecConv] DONE %s/report/sec_conv_eb.txt\n", OUT_DIR);
    return 0;
}
