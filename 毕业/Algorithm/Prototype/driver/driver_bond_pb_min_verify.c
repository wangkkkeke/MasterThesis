/*
 * PARALLEL_MIN v0.1 independent verify — no cantilever / V2 / BR2.
 * Order: tension -> shear -> pure bend -> tensile/shear break -> F/M balance.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>

#include "proto_api.h"
#include "bond_pb.h"

#ifdef _WIN32
#include <direct.h>
#define MKDIR(p) _mkdir(p)
#else
#define MKDIR(p) mkdir(p, 0755)
#endif

#define E_MAT   6.0e10
#define NU_MAT  0.2
#define R_SPH   0.0025
#define OUT_DIR "Result/Bond_PB_Min_Verify"

static int g_fail = 0;

static void ensure_dir(void)
{
    MKDIR("Result");
    MKDIR(OUT_DIR);
    MKDIR(OUT_DIR "/report");
}

static int near(double a, double b, double tol, const char *tag)
{
    double e = fabs(a - b);
    double s = fabs(b) + 1e-30;
    double rel = e / s;
    if (e > tol && rel > tol) {
        printf("[FAIL] %s got=%.6e expect=%.6e abs=%.3e rel=%.3e\n",
               tag, a, b, e, rel);
        g_fail++;
        return 0;
    }
    printf("[PASS] %s got=%.6e expect=%.6e\n", tag, a, b);
    return 1;
}

static void reset_two_sphere_bond(void)
{
    int b;
    sphere_num = 2;
    bond_num = 1;
    sphere_x[0] = 0.0;
    sphere_y[0] = 0.0;
    sphere_z[0] = 0.0;
    sphere_x[1] = 2.0 * R_SPH;
    sphere_y[1] = 0.0;
    sphere_z[1] = 0.0;
    sphere_vx[0] = sphere_vy[0] = sphere_vz[0] = 0.0;
    sphere_vx[1] = sphere_vy[1] = sphere_vz[1] = 0.0;
    sphere_wx[0] = sphere_wy[0] = sphere_wz[0] = 0.0;
    sphere_wx[1] = sphere_wy[1] = sphere_wz[1] = 0.0;
    sphere_radius[0] = sphere_radius[1] = R_SPH;
    sphere_mass[0] = sphere_mass[1] = 1.0;
    sphere_inertia[0] = sphere_inertia[1] = 0.4 * 1.0 * R_SPH * R_SPH;
    sphere_motion_mode[0] = MOTION_FREE;
    sphere_motion_mode[1] = MOTION_FREE;
    bond_sphereA[0] = 0;
    bond_sphereB[0] = 1;
    bond_create();
    bond_pb_calibrate_all(E_MAT, NU_MAT);
    for (b = 0; b < bond_num; ++b) {
        bond_sig_c[b] = 0.0;
        bond_tau_c[b] = 0.0;
        bond_usx[b] = bond_usy[b] = bond_usz[b] = 0.0;
        bond_thbx[b] = bond_thby[b] = bond_thbz[b] = 0.0;
        bond_tht[b] = 0.0;
    }
    proto_dt = 0.0;
}

static void stage_tension(FILE *fp)
{
    double un = 1.0e-6;
    double Fn_exp;
    printf("\n==== 1 tension ====\n");
    reset_two_sphere_bond();
    sphere_x[0] = -un * 0.5;
    sphere_x[1] = 2.0 * R_SPH + un * 0.5;
    sphere_clear_force();
    bond_compute_force_parallel();
    Fn_exp = bond_pb_kn[0] * bond_A[0] * un;
    near(bond_fn[0], Fn_exp, 1e-9, "Fn=pb_kn*A*un");
    near(fabs(bond_fs[0]), 0.0, 1e-12, "Fs~0");
    near(fabs(bond_mb[0]), 0.0, 1e-18, "Mb~0");
    fprintf(fp, "tension,Fn,%.16e,%.16e,%s\n",
            bond_fn[0], Fn_exp, (g_fail == 0) ? "PASS" : "CHECK");
}

static void stage_shear(FILE *fp)
{
    double us = 1.0e-6;
    double Fs_exp;
    int fail0 = g_fail;
    printf("\n==== 2 shear (us + rotation contrib) ====\n");
    reset_two_sphere_bond();
    /* pure us without omega */
    bond_usy[0] = us;
    sphere_clear_force();
    bond_compute_force_parallel();
    Fs_exp = bond_pb_ks[0] * bond_A[0] * us;
    near(bond_fs[0], Fs_exp, 1e-9, "Fs=pb_ks*A*|us|");
    near(bond_fn[0], 0.0, 1e-12, "Fn~0 at L=L0");

    /* rotation contribution: omega builds us over dt */
    reset_two_sphere_bond();
    proto_dt = 1.0e-4;
    /* equal opposite spin about z -> contact tangential velocity */
    sphere_wz[0] = 1.0;
    sphere_wz[1] = -1.0;
    sphere_clear_force();
    bond_compute_force_parallel();
    /* rA = (-L/2,0,0), wA=(0,0,1) => wA x rA = (0, -L/2, 0)? 
     * w x r = |i    j    k|
     *        |0    0    wz|
     *        |rAx  0    0 | = j*(wz*rAx) - ... wait
     * i(0) - j(0) + ... actually: (wy*rz - wz*ry, wz*rx - wx*rz, wx*ry - wy*rx)
     * = (0, wz*rAx, 0) with rAx=-L/2 => (0, -wz*L/2, 0)
     * Similarly wB=(0,0,-1), rB=(L/2,0,0): (0, (-1)*(L/2), 0)=(0,-L/2,0)
     * v_rel = (0,-L/2,0) - (0,-L/2,0) = 0  -- same sign cancels!
     * Need same-direction spin or one sphere only.
     */
    reset_two_sphere_bond();
    proto_dt = 1.0e-4;
    sphere_wz[0] = 1.0;
    sphere_wz[1] = 0.0;
    sphere_clear_force();
    bond_compute_force_parallel();
    {
        double L = bond_L0[0];
        double vs_expect = fabs(1.0 * (-0.5 * L)); /* |wz * rAx| */
        double us_expect = vs_expect * proto_dt;
        double Fs_rot = bond_pb_ks[0] * bond_A[0] * us_expect;
        near(fabs(bond_usy[0]) + fabs(bond_usz[0]), us_expect, 1e-9,
             "|us| from omega x r");
        near(bond_fs[0], Fs_rot, 1e-6, "Fs from rotational us");
    }
    fprintf(fp, "shear,Fs,%.16e,pass_delta=%d\n",
            bond_fs[0], g_fail - fail0);
}

static void stage_bend(FILE *fp)
{
    double thb = 1.0e-4;
    double Mb_exp;
    printf("\n==== 3 pure bend ====\n");
    reset_two_sphere_bond();
    bond_thby[0] = thb;
    sphere_clear_force();
    bond_compute_force_parallel();
    Mb_exp = bond_pb_kn[0] * bond_I[0] * thb;
    near(bond_mb[0], Mb_exp, 1e-9, "Mb=pb_kn*I*|thb|");
    near(fabs(bond_mt[0]), 0.0, 1e-18, "Mt~0");
    /* moments on spheres opposite for bond Mb part */
    {
        double ty_sum = sphere_ty[0] + sphere_ty[1];
        near(ty_sum, 0.0, 1e-12, "Ty0+Ty1~0 (Mb pair)");
    }
    fprintf(fp, "bend,Mb,%.16e,%.16e\n", bond_mb[0], Mb_exp);
}

static void stage_break(FILE *fp)
{
    double un = 1.0e-4;
    int n;
    printf("\n==== 4 tensile / shear break ====\n");
    reset_two_sphere_bond();
    sphere_x[0] = -un * 0.5;
    sphere_x[1] = 2.0 * R_SPH + un * 0.5;
    bond_sig_c[0] = 1.0; /* low */
    bond_tau_c[0] = 1.0e30;
    sphere_clear_force();
    bond_compute_force_parallel();
    n = bond_check_break_parallel(1);
    near((double)n, 1.0, 1e-12, "tensile break count");
    near((double)bond_active[0], (double)BOND_BROKEN, 1e-12, "ACTIVE->BROKEN");

    reset_two_sphere_bond();
    bond_usy[0] = 1.0e-4;
    bond_sig_c[0] = 1.0e30;
    bond_tau_c[0] = 1.0; /* low */
    sphere_clear_force();
    bond_compute_force_parallel();
    n = bond_check_break_parallel(2);
    near((double)n, 1.0, 1e-12, "shear break count");
    near((double)bond_active[0], (double)BOND_BROKEN, 1e-12, "shear BROKEN");
    fprintf(fp, "break,tensile_and_shear,ok\n");
}

static void stage_balance(FILE *fp)
{
    double un = 5.0e-7;
    double thb = 2.0e-5;
    double us = 3.0e-7;
    double hx, hy, hz;
    printf("\n==== 5 force/moment balance ====\n");
    reset_two_sphere_bond();
    sphere_x[0] = -un * 0.5;
    sphere_x[1] = 2.0 * R_SPH + un * 0.5;
    bond_usy[0] = us;
    bond_thbz[0] = thb;
    bond_tht[0] = 1.0e-5;
    sphere_clear_force();
    bond_compute_force_parallel();
    near(sphere_fx[0] + sphere_fx[1], 0.0, 1e-9, "Fx sum");
    near(sphere_fy[0] + sphere_fy[1], 0.0, 1e-9, "Fy sum");
    near(sphere_fz[0] + sphere_fz[1], 0.0, 1e-9, "Fz sum");
    /* global angular momentum: sum (x x F + T_center) == 0 */
    hx = (sphere_y[0] * sphere_fz[0] - sphere_z[0] * sphere_fy[0]) +
         (sphere_y[1] * sphere_fz[1] - sphere_z[1] * sphere_fy[1]) +
         sphere_tx[0] + sphere_tx[1];
    hy = (sphere_z[0] * sphere_fx[0] - sphere_x[0] * sphere_fz[0]) +
         (sphere_z[1] * sphere_fx[1] - sphere_x[1] * sphere_fz[1]) +
         sphere_ty[0] + sphere_ty[1];
    hz = (sphere_x[0] * sphere_fy[0] - sphere_y[0] * sphere_fx[0]) +
         (sphere_x[1] * sphere_fy[1] - sphere_y[1] * sphere_fx[1]) +
         sphere_tz[0] + sphere_tz[1];
    near(hx, 0.0, 1e-12, "Hx=sum(x x F + T)");
    near(hy, 0.0, 1e-12, "Hy=sum(x x F + T)");
    near(hz, 0.0, 1e-12, "Hz=sum(x x F + T)");
    fprintf(fp, "balance,F_and_global_M,ok\n");
}

int main(void)
{
    FILE *fp;
    char path[256];

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dir();
    printf("[PBMin] PARALLEL_MIN v0.1 verify\n");
    printf("[PBMin] %s\n", bond_pb_calibration_statement());

    if (prototype_initialize(8, 8, 8, 8) != 0) {
        fprintf(stderr, "init fail\n");
        return 2;
    }
    proto_bond_mech_law = BOND_MECH_PARALLEL_MIN;
    proto_pp_interaction_law = PP_LAW_BOND_LED;

    snprintf(path, sizeof(path), "%s/report/verify.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp)
        fprintf(fp, "stage,metric,value,expect_or_note\n");

    stage_tension(fp);
    stage_shear(fp);
    stage_bend(fp);
    stage_break(fp);
    stage_balance(fp);

    if (fp) {
        fprintf(fp, "summary,fail_count,%d,%s\n",
                g_fail, g_fail == 0 ? "ALL_PASS" : "HAS_FAIL");
        fprintf(fp, "note,%s\n", bond_pb_calibration_statement());
        fclose(fp);
    }

    {
        FILE *fr;
        snprintf(path, sizeof(path), "%s/report/frozen_spec.txt", OUT_DIR);
        fr = fopen(path, "w");
        if (fr) {
            fprintf(fr, "PARALLEL_MIN v0.1\n");
            fprintf(fr, "%s\n", bond_pb_calibration_statement());
            fprintf(fr, "law: Fn=pb_kn*A*un; Fs=-pb_ks*A*us(us incl omega x r)\n");
            fprintf(fr, "     Mb=-pb_kn*I*thb; Mt=-pb_ks*J*tht\n");
            fprintf(fr, "fail: sigma=Fn/A+beta*|Mb|*Rb/I; tau=|Fs|/A+beta*|Mt|*Rb/J\n");
            fprintf(fr, "      Fn>0 && sigma>sig_c -> tensile; tau>tau_c -> shear\n");
            fprintf(fr, "beta=1 default\n");
            fprintf(fr, "verify_fail_count=%d\n", g_fail);
            fclose(fr);
        }
    }

    prototype_finalize();
    printf("\n[PBMin] DONE fail=%d -> %s\n", g_fail,
           g_fail == 0 ? "ALL_PASS" : "HAS_FAIL");
    return (g_fail == 0) ? 0 : 1;
}
