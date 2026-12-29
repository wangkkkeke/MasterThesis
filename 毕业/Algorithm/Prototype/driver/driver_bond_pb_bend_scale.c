/*
 * Bending-scale probe (diagnostic only).
 * sp=0.005, 2x2 SC, formal pb_kn/pb_ks (Fn/Fs/Mt unchanged).
 * Temporary proto_pb_bending_scale in {1, 0.1, 0.05, 0.01} on Mb only.
 * Kinematic EI probe -> scale vs EI_dem/EI. No cantilever QS. No T10/V2/BR2.
 * Formal PARALLEL_MIN v0.1 <=> scale=1.0.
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

#define OUT_DIR  "Result/Bond_PB_Bend_Scale"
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

static void clear_bond_state(void)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        bond_usx[b] = bond_usy[b] = bond_usz[b] = 0.0;
        bond_thbx[b] = bond_thby[b] = bond_thbz[b] = 0.0;
        bond_tht[b] = 0.0;
    }
}

static void set_bond_state_from_field(const double *wy)
{
    int b;
    const double eps = 1e-30;
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        double dx, dy, dz, L, nx, ny, nz;
        double ux, uy, uz, un;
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

        ux = (sphere_x[a] - g_x0[a]) - (sphere_x[c] - g_x0[c]);
        uy = (sphere_y[a] - g_y0[a]) - (sphere_y[c] - g_y0[c]);
        uz = (sphere_z[a] - g_z0[a]) - (sphere_z[c] - g_z0[c]);
        un = ux * nx + uy * ny + uz * nz;
        bond_usx[b] = ux - un * nx;
        bond_usy[b] = uy - un * ny;
        bond_usz[b] = uz - un * nz;

        wry = wy[a] - wy[c];
        wtn = wry * ny; /* wr=(0,wry,0) */
        bond_tht[b] = wtn;
        bond_thbx[b] = 0.0 - wtn * nx;
        bond_thby[b] = wry - wtn * ny;
        bond_thbz[b] = 0.0 - wtn * nz;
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
    proto_pb_bending_scale = 1.0;

    if (bond_search_neighbor() != 0 || bond_create() != 0) return -3;
    if (bond_pb_calibrate_all(E_MAT, NU_MAT) != 0) return -4;
    for (b = 0; b < bond_num; ++b) {
        bond_sig_c[b] = 0.0;
        bond_tau_c[b] = 0.0;
    }
    return 0;
}

static double probe_EI_at_scale(double scale)
{
    int i;
    double xmin, xmax, My, *wy;
    xmin = xmax = g_x0[0];
    for (i = 1; i < sphere_num; ++i) {
        if (g_x0[i] > xmax) xmax = g_x0[i];
        if (g_x0[i] < xmin) xmin = g_x0[i];
    }
    wy = (double *)calloc((size_t)sphere_num, sizeof(double));
    if (!wy) return 0.0;

    proto_pb_bending_scale = scale;
    restore_x0();
    clear_bond_state();
    for (i = 0; i < sphere_num; ++i) {
        double x = g_x0[i] - xmin;
        double z0 = g_z0[i];
        sphere_x[i] = g_x0[i] - KAPPA * x * z0;
        sphere_y[i] = g_y0[i];
        sphere_z[i] = g_z0[i] - 0.5 * KAPPA * x * x;
        wy[i] = KAPPA * x;
    }
    set_bond_state_from_field(wy);
    sphere_clear_force();
    proto_dt = 0.0;
    bond_compute_force_parallel();
    sum_tip_moment_y(xmax, xmax, &My);
    free(wy);
    proto_pb_bending_scale = 1.0; /* restore formal default */
    return fabs(My) / KAPPA;
}

int main(void)
{
    static const double scales[] = {1.0, 0.1, 0.05, 0.01};
    const int nsc = 4;
    double EI_c, EI_dem[4], ratio[4];
    double scale_for_unity;
    int i, rc;
    FILE *fp;
    char path[512];

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    EI_c = EI_cont();

    printf("[BendScale] Mb-only scale probe; Fn/Fs/Mt formal; sp=0.005 2x2\n");
    printf("[BendScale] EI_c=%.6e  (formal v0.1 <=> scale=1)\n", EI_c);

    if (prototype_initialize(16, 16, 1024, 4096) != 0) return 2;
    rc = setup_2x2();
    if (rc != 0) {
        printf("[BendScale] setup fail %d\n", rc);
        prototype_finalize();
        return 3;
    }
    printf("[BendScale] n_sph=%d n_bond=%d pb_kn=%.4e kn_eff=%.4e\n",
           sphere_num, bond_num, bond_pb_kn[0], bond_kn[0]);

    for (i = 0; i < nsc; ++i) {
        EI_dem[i] = probe_EI_at_scale(scales[i]);
        ratio[i] = EI_dem[i] / (EI_c + 1e-30);
        printf("[BendScale] scale=%.3g  EI_dem=%.6e  EI_dem/EI=%.6e\n",
               scales[i], EI_dem[i], ratio[i]);
    }

    /* linear interpolate scale where ratio~1 between nearest brackets */
    scale_for_unity = -1.0;
    for (i = 0; i < nsc - 1; ++i) {
        if ((ratio[i] - 1.0) * (ratio[i + 1] - 1.0) <= 0.0) {
            double r0 = ratio[i], r1 = ratio[i + 1];
            double s0 = scales[i], s1 = scales[i + 1];
            if (fabs(r1 - r0) > 1e-30)
                scale_for_unity = s0 + (1.0 - r0) * (s1 - s0) / (r1 - r0);
            break;
        }
    }
    if (scale_for_unity < 0.0 && ratio[0] > 1.0) {
        /* assume EI_dem/EI ∝ scale for Mb-dominated; also try scale/ratio[0] */
        scale_for_unity = scales[0] / ratio[0];
        printf("[BendScale] no bracket of 1; Mb-linear guess scale~%.4e "
               "(=1/ratio_at_1)\n", scale_for_unity);
    }

    snprintf(path, sizeof(path), "%s/report/bend_scale.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "bending_scale,EI_c,EI_dem,EI_dem_over_EI\n");
        for (i = 0; i < nsc; ++i)
            fprintf(fp, "%.16e,%.16e,%.16e,%.16e\n",
                    scales[i], EI_c, EI_dem[i], ratio[i]);
        fclose(fp);
    }
    snprintf(path, sizeof(path), "%s/report/bend_scale.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "PARALLEL_MIN bending_scale probe (Mb channel only)\n");
        fprintf(fp, "sp=0.005 2x2; pb_kn/pb_ks formal; Fn/Fs/Mt unscaled\n");
        fprintf(fp, "proto_pb_bending_scale default=1 => formal v0.1\n");
        fprintf(fp, "EI_c=%.16e\n\n", EI_c);
        for (i = 0; i < nsc; ++i)
            fprintf(fp, "scale=%g  EI_dem/EI=%.6e\n", scales[i], ratio[i]);
        fprintf(fp, "\n");
        fprintf(fp, "source of ~100x: at scale=1, EI_dem/EI=%.4e\n", ratio[0]);
        if (fabs(ratio[0] - 1.0) > 1e-6 && fabs(ratio[nsc - 1]) > 1e-30) {
            fprintf(fp, "if EI ~ a + b*scale (chord + Mb): use table above.\n");
            fprintf(fp, "Mb-only linear guess for EI_dem/EI=1: scale~%.6e\n",
                    scale_for_unity);
        }
        fprintf(fp, "\nNote: residual EI at tiny scale is chord/geometry path "
                    "(Fn/Fs), not Mb.\n");
        fclose(fp);
    }

    prototype_finalize();
    free_x0();
    printf("[BendScale] DONE suggested_scale_for_EI~1: %.6e\n", scale_for_unity);
    printf("[BendScale] out=%s/report/bend_scale.txt\n", OUT_DIR);
    return 0;
}
