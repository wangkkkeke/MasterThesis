/*
 * ADR027 Phase AA1 — single-bond kinematic unit test (NOT BR2).
 *
 * Given ATTACH→hop1 geometry, impose controlled relative displacements,
 * call bond_compute_force, and record hop1 radial outward component.
 *
 * Cases:
 *   H_STRETCH   horiz, attach moves outward  → expect tension, fout_h1>0
 *   H_COMPRESS  horiz, attach moves inward   → expect compression, fout_h1<0
 *   O_STRETCH   oblique 45°, stretch along bond → tension, frad_h1>0 (toward attach)
 *   O_BR_VERT   oblique 45°, Brazilian uy=-eps*y → compression, fout_h1<0
 *   O_ATT_OUT   oblique 45°, attach +dx only → tension, fout_h1>0
 *
 * FREEZE: packing / kn product / Proxy / BR2 load path unused.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"

#define ATT 0
#define H1  1
#define KN  1.0e6
#define EPS 1.0e-5

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result\\BR2_Projection_PhaseAA_AA1\\report "
           "mkdir Result\\BR2_Projection_PhaseAA_AA1\\report");
#else
    system("mkdir -p Result/BR2_Projection_PhaseAA_AA1/report");
#endif
}

static void clear_f(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i)
        sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;
}

static void setup_pair(double xa, double ya, double xh, double yh)
{
    sphere_num = 2;
    sphere_x[ATT] = xa; sphere_y[ATT] = ya; sphere_z[ATT] = 0.0;
    sphere_x[H1]  = xh; sphere_y[H1]  = yh; sphere_z[H1]  = 0.0;
    sphere_radius[ATT] = sphere_radius[H1] = 0.0025;
    sphere_mass[ATT] = sphere_mass[H1] = 1.0;
    sphere_motion_mode[ATT] = sphere_motion_mode[H1] = MOTION_FREE;
    sphere_vx[ATT] = sphere_vy[ATT] = sphere_vz[ATT] = 0.0;
    sphere_vx[H1] = sphere_vy[H1] = sphere_vz[H1] = 0.0;

    bond_num = 1;
    bond_sphereA[0] = ATT;
    bond_sphereB[0] = H1;
    bond_kn[0] = KN;
    bond_ks[0] = 0.0;
    bond_ft[0] = 0.0;
    bond_create();
}

static void sample(const char *tag, FILE *fp, int *n_pass, int *n_fail,
                   int expect_comp, int expect_fout_sign)
{
    double dx, dy, L, nx, ny, fn, fxa, fya, fxh, fyh;
    double rh, erx, ery, fout, frad, ftan;
    double sx;
    const char *mode;
    int ok_mode, ok_fout, pass;

    clear_f();
    bond_compute_force();

    dx = sphere_x[ATT] - sphere_x[H1];
    dy = sphere_y[ATT] - sphere_y[H1];
    L = sqrt(dx * dx + dy * dy);
    if (L < 1.0e-30) {
        fprintf(stderr, "[AA1] %s L~0\n", tag);
        (*n_fail)++;
        return;
    }
    nx = dx / L;
    ny = dy / L;
    fn = bond_fn[0];
    fxa = -fn * nx;
    fya = -fn * ny;
    fxh = -fxa;
    fyh = -fya;

    rh = sqrt(sphere_x[H1] * sphere_x[H1] + sphere_y[H1] * sphere_y[H1]);
    if (rh < 1.0e-15) {
        erx = 1.0;
        ery = 0.0;
    } else {
        erx = sphere_x[H1] / rh;
        ery = sphere_y[H1] / rh;
    }
    sx = (sphere_x[H1] >= 0.0) ? 1.0 : -1.0;
    fout = fxh * sx;
    frad = fxh * erx + fyh * ery;
    ftan = fxh * (-ery) + fyh * erx;
    mode = (fn > 1.0e-12) ? "tension" : ((fn < -1.0e-12) ? "compression" : "zero");

    ok_mode = expect_comp ? (fn < -1.0e-12) : (fn > 1.0e-12);
    if (expect_fout_sign > 0)
        ok_fout = (fout > 0.0);
    else if (expect_fout_sign < 0)
        ok_fout = (fout < 0.0);
    else
        ok_fout = 1;
    pass = ok_mode && ok_fout;
    if (pass) (*n_pass)++;
    else (*n_fail)++;

    fprintf(fp,
            "%s,%s,%d,%d,%d,"
            "%.8e,%.8e,%.8e,%.8e,"
            "%.8e,%.8e,%.8e,%.8e,"
            "%.8e,%.8e,%.8e,%.8e,%.8e\n",
            tag, mode, expect_comp, expect_fout_sign, pass,
            fn, L, bond_L0[0], (L - bond_L0[0]) / bond_L0[0],
            fxa, fya, fxh, fyh,
            fout, frad, ftan, nx, ny);

    printf("[AA1] %s mode=%s fn=%.3e fout_h1=%.3e frad=%.3e %s\n",
           tag, mode, fn, fout, frad, pass ? "PASS" : "FAIL");
}

int main(void)
{
    FILE *fp, *sum;
    int n_pass = 0, n_fail = 0;
    double xa, ya, xh, yh;
    double eps = EPS;

    printf("[AA1] Phase AA single-bond kinematic unit test\n");
    ensure_dirs();

    if (prototype_initialize(16, 16, 16, 8) != 0)
        return 1;
    node_num = 0;
    tet_num = 0;

    fp = fopen("Result/BR2_Projection_PhaseAA_AA1/report/aa1_cases.csv", "w");
    if (!fp) {
        prototype_finalize();
        return 1;
    }
    fprintf(fp,
            "case,mode,expect_comp,expect_fout_sign,pass,"
            "fn,L,L0,eng,"
            "fx_att,fy_att,fx_h1,fy_h1,"
            "fout_h1,frad_h1,ftan_h1,nx,ny\n");

    /* --- Horizontal baseline (right half) --- */
    xa = 0.0125; ya = 0.0;
    xh = 0.0075; yh = 0.0;
    setup_pair(xa, ya, xh, yh);
    /* H_STRETCH: attach outward */
    sphere_x[ATT] = xa + eps;
    sample("H_STRETCH", fp, &n_pass, &n_fail, 0, +1);
    /* H_COMPRESS: attach inward */
    setup_pair(xa, ya, xh, yh);
    sphere_x[ATT] = xa - eps;
    sample("H_COMPRESS", fp, &n_pass, &n_fail, 1, -1);

    /* --- Oblique 45° (Z1-like): attach outer, hop1 inner+up --- */
    xa = 0.0125; ya = -0.040;
    xh = 0.0075; yh = -0.035;
    setup_pair(xa, ya, xh, yh);
    /* O_STRETCH: move attach along bond away from hop1 */
    {
        double dx = xa - xh, dy = ya - yh, LL = sqrt(dx * dx + dy * dy);
        sphere_x[ATT] = xa + eps * (dx / LL);
        sphere_y[ATT] = ya + eps * (dy / LL);
    }
    sample("O_STRETCH", fp, &n_pass, &n_fail, 0, +1);

    /* O_ATT_OUT: attach pure +x */
    setup_pair(xa, ya, xh, yh);
    sphere_x[ATT] = xa + eps;
    sample("O_ATT_OUT", fp, &n_pass, &n_fail, 0, +1);

    /* O_BR_VERT: Brazilian uy = -eps_strain * y (x fixed) */
    setup_pair(xa, ya, xh, yh);
    {
        double strain = 2.0e-3; /* enough to get clear compression */
        sphere_y[ATT] = ya * (1.0 - strain);
        sphere_y[H1]  = yh * (1.0 - strain);
    }
    sample("O_BR_VERT", fp, &n_pass, &n_fail, 1, -1);

    fclose(fp);

    sum = fopen("Result/BR2_Projection_PhaseAA_AA1/report/aa1_summary.csv", "w");
    if (sum) {
        fprintf(sum, "metric,value\n");
        fprintf(sum, "n_pass,%d\n", n_pass);
        fprintf(sum, "n_fail,%d\n", n_fail);
        fprintf(sum, "overall,%s\n", (n_fail == 0) ? "PASS" : "FAIL");
        fprintf(sum, "kn,%.8e\n", KN);
        fprintf(sum, "note,kinematic_unit_not_BR2\n");
        fclose(sum);
    }

    printf("[AA1] overall=%s pass=%d fail=%d\n",
           (n_fail == 0) ? "PASS" : "FAIL", n_pass, n_fail);
    prototype_finalize();
    return (n_fail == 0) ? 0 : 2;
}
