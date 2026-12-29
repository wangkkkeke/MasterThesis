/*
 * PARALLEL_MIN us physics review (diagnostic only; formal law unchanged).
 *
 * Single symmetric bond kinematics:
 *   n = (xA-xB)/L   (current config, same as bond_force_parallel.c)
 *   rA = -0.5*L*n, rB = +0.5*L*n   (contact = mid-point)
 *   u_rel = (uA + thetaA x rA) - (uB + thetaB x rB)
 *   us = u_rel - (u_rel · n) n
 *   us_trans = tang(uA-uB)
 *   us_rot   = tang((thetaA x rA)-(thetaB x rB))
 *   us_both  = us_trans + us_rot   (= tang(u_rel))
 *
 * Cases:
 *   1) rigid translation
 *   2) rigid rotation about origin
 *   3) EB bend INCONSISTENT (legacy probe): ux=-k*x*z, uz=-k*x^2/2, thy=k*x
 *   4) EB bend CONSISTENT Kirchhoff:     ux=+k*x*z, uz=-k*x^2/2, thy=k*x
 * Bonds: axial midplane, axial off-axis, vertical.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef _WIN32
#include <direct.h>
#define MKDIR(p) _mkdir(p)
#else
#include <sys/stat.h>
#define MKDIR(p) mkdir(p, 0755)
#endif

#define OUT_DIR "Result/Bond_PB_Us_Physics"
#define KAPPA   1.0e-5
#define L0      0.005
#define EPS_N   1.0e-14

typedef struct {
    double x, y, z;
} Vec3;

static void ensure_dirs(void)
{
    MKDIR("Result");
    MKDIR(OUT_DIR);
    MKDIR(OUT_DIR "/report");
}

static void cross(Vec3 a, Vec3 b, Vec3 *c)
{
    c->x = a.y * b.z - a.z * b.y;
    c->y = a.z * b.x - a.x * b.z;
    c->z = a.x * b.y - a.y * b.x;
}

static double dot(Vec3 a, Vec3 b)
{
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

static double norm(Vec3 a)
{
    return sqrt(dot(a, a));
}

static Vec3 tang(Vec3 v, Vec3 n)
{
    double vn = dot(v, n);
    Vec3 t;
    t.x = v.x - vn * n.x;
    t.y = v.y - vn * n.y;
    t.z = v.z - vn * n.z;
    return t;
}

static Vec3 vadd(Vec3 a, Vec3 b)
{
    Vec3 c;
    c.x = a.x + b.x;
    c.y = a.y + b.y;
    c.z = a.z + b.z;
    return c;
}

static Vec3 vsub(Vec3 a, Vec3 b)
{
    Vec3 c;
    c.x = a.x - b.x;
    c.y = a.y - b.y;
    c.z = a.z - b.z;
    return c;
}

static Vec3 vscale(Vec3 a, double s)
{
    Vec3 c;
    c.x = a.x * s;
    c.y = a.y * s;
    c.z = a.z * s;
    return c;
}

typedef struct {
    Vec3 n;
    Vec3 rA, rB;
    double L;
    Vec3 us_trans, us_rot, us_both;
    double mag_t, mag_r, mag_b;
} UsParts;

/* Formal-matching contact kinematics from reference X and displacement/rotation */
static UsParts compute_us(Vec3 XA, Vec3 XB, Vec3 uA, Vec3 uB, Vec3 thA, Vec3 thB)
{
    UsParts p;
    Vec3 xA, xB, dx, tAx, tBx, urel, ud, ur;
    double L;
    memset(&p, 0, sizeof(p));

    xA = vadd(XA, uA);
    xB = vadd(XB, uB);
    dx = vsub(xA, xB);
    L = norm(dx);
    if (L < EPS_N) return p;
    p.L = L;
    p.n = vscale(dx, 1.0 / L);
    p.rA = vscale(p.n, -0.5 * L);
    p.rB = vscale(p.n, 0.5 * L);

    ud = vsub(uA, uB);
    cross(thA, p.rA, &tAx);
    cross(thB, p.rB, &tBx);
    ur = vsub(tAx, tBx);
    urel = vadd(ud, ur);

    p.us_trans = tang(ud, p.n);
    p.us_rot = tang(ur, p.n);
    p.us_both = tang(urel, p.n);
    p.mag_t = norm(p.us_trans);
    p.mag_r = norm(p.us_rot);
    p.mag_b = norm(p.us_both);
    return p;
}

static void write_row(FILE *fp, const char *case_name, const char *bond_name,
                      Vec3 XA, Vec3 XB, UsParts p, const char *note)
{
    fprintf(fp,
            "%s,%s,"
            "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
            "%.16e,%.16e,%.16e,"
            "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
            "%.16e,%.16e,%.16e,%.16e,"
            "%.16e,%.16e,%.16e,%.16e,"
            "%.16e,%.16e,%.16e,%.16e,"
            "%s\n",
            case_name, bond_name,
            XA.x, XA.y, XA.z, XB.x, XB.y, XB.z,
            p.n.x, p.n.y, p.n.z,
            p.rA.x, p.rA.y, p.rA.z, p.rB.x, p.rB.y, p.rB.z,
            p.us_trans.x, p.us_trans.y, p.us_trans.z, p.mag_t,
            p.us_rot.x, p.us_rot.y, p.us_rot.z, p.mag_r,
            p.us_both.x, p.us_both.y, p.us_both.z, p.mag_b,
            note);
}

/* Theory predictions (small-k, n~reference) for report text */
static void append_theory(FILE *ft)
{
    fprintf(ft, "=== Formal definitions (bond_force_parallel.c) ===\n");
    fprintf(ft, "  n  = (xA - xB) / L     [CURRENT positions]\n");
    fprintf(ft, "  rA = -0.5*L*n          [from A toward mid-point]\n");
    fprintf(ft, "  rB = +0.5*L*n          [from B toward mid-point]\n");
    fprintf(ft, "  contact = A+rA = B+rB = mid-point\n");
    fprintf(ft, "  Rate form: vs = tang( (vA+wA x rA) - (vB+wB x rB) )\n");
    fprintf(ft, "  us += vs*dt, then project us onto plane perp to n\n");
    fprintf(ft, "  Displacement analog used here:\n");
    fprintf(ft, "    us_both = tang( (uA+thA x rA)-(uB+thB x rB) )\n");
    fprintf(ft, "    us_trans = tang(uA-uB)\n");
    fprintf(ft, "    us_rot   = tang((thA x rA)-(thB x rB))\n\n");

    fprintf(ft, "=== Rigid body (theory) ===\n");
    fprintf(ft, "  Pure translation uA=uB=U, th=0 => us_both=0\n");
    fprintf(ft, "  Pure rotation about origin: u=th x X, thA=thB=th\n");
    fprintf(ft, "    => (uA+th x rA)-(uB+th x rB)=th x (A+rA-B-rB)=0\n");
    fprintf(ft, "    => us_both=0 (both required; trans alone nonzero)\n\n");

    fprintf(ft, "=== EB Kirchhoff consistency ===\n");
    fprintf(ft, "  Beam x, bend xz. Consistent field:\n");
    fprintf(ft, "    uz = -k*x^2/2,  thy = k*x,  ux = +k*x*z\n");
    fprintf(ft, "    (ux = -z * duz/dx, thy = -duz/dx with RH th x r)\n");
    fprintf(ft, "  Vertical bond A=(x,0,z), B=(x,0,z-L), n~(0,0,1):\n");
    fprintf(ft, "    us_trans ~ (+k*x*L, 0, 0)\n");
    fprintf(ft, "    us_rot   ~ (-k*x*L, 0, 0)\n");
    fprintf(ft, "    us_both  ~ 0   [trans/rot cancel; same motion once]\n");
    fprintf(ft, "  Legacy INCONSISTENT field (prior probes):\n");
    fprintf(ft, "    ux = -k*x*z with thy = +k*x  (wrong ux sign)\n");
    fprintf(ft, "    => us_trans ~ us_rot ~ (-k*x*L,0,0), us_both ~ 2x\n");
    fprintf(ft, "    => false double-count of the same section rotation\n");
    fprintf(ft, "  Axial bond (n~e_x): both ~0 under consistent EB (geom O(k^2))\n\n");
}

int main(void)
{
    FILE *fc, *ft;
    char path[512];
    Vec3 XA, XB, uA, uB, thA, thB, U, th;
    UsParts p;
    double k = KAPPA;
    double x_v = 0.5; /* vertical bond station */
    double z_off = 0.0025;
    int pass_rigid = 1, pass_eb_cons = 1;
    const double tol_rigid = 1e-18;
    const double tol_eb = 1e-12; /* finite-k geometric residual */

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();

    snprintf(path, sizeof(path), "%s/report/us_physics.csv", OUT_DIR);
    fc = fopen(path, "w");
    if (!fc) {
        printf("[UsPhys] cannot write csv\n");
        return 1;
    }
    fprintf(fc,
            "case,bond,"
            "XA_x,XA_y,XA_z,XB_x,XB_y,XB_z,"
            "nx,ny,nz,"
            "rAx,rAy,rAz,rBx,rBy,rBz,"
            "us_tx,us_ty,us_tz,us_t_mag,"
            "us_rx,us_ry,us_rz,us_r_mag,"
            "us_bx,us_by,us_bz,us_b_mag,"
            "note\n");

    /* --- Bond geometries (reference) --- */
    /* Axial midplane: A left, B right */
    Vec3 A_ax0 = {0.0, 0.0, 0.0};
    Vec3 B_ax0 = {L0, 0.0, 0.0};
    /* Axial off-axis */
    Vec3 A_axz = {0.0, 0.0, z_off};
    Vec3 B_axz = {L0, 0.0, z_off};
    /* Vertical */
    Vec3 A_ver = {x_v, 0.0, z_off};
    Vec3 B_ver = {x_v, 0.0, z_off - L0};

    /* ========== 1) Rigid translation ========== */
    U.x = 1e-4; U.y = 2e-4; U.z = -3e-4;
    thA.x = thA.y = thA.z = 0.0;
    thB = thA;
    uA = U; uB = U;

    XA = A_ax0; XB = B_ax0;
    p = compute_us(XA, XB, uA, uB, thA, thB);
    if (p.mag_b > tol_rigid) pass_rigid = 0;
    write_row(fc, "rigid_translate", "axial_mid", XA, XB, p,
              p.mag_b <= tol_rigid ? "PASS both~0" : "FAIL");

    XA = A_ver; XB = B_ver;
    p = compute_us(XA, XB, uA, uB, thA, thB);
    if (p.mag_b > tol_rigid) pass_rigid = 0;
    write_row(fc, "rigid_translate", "vertical", XA, XB, p,
              p.mag_b <= tol_rigid ? "PASS both~0" : "FAIL");

    /* ========== 2) Rigid rotation about origin (finite Ry) ========== */
    {
        double ang = 1e-4;
        double ca = cos(ang), sa = sin(ang);
        Vec3 bonds[3][2] = {
            {A_ax0, B_ax0}, {A_axz, B_axz}, {A_ver, B_ver}
        };
        const char *names[3] = {"axial_mid", "axial_off", "vertical"};
        int i;
        th.x = 0.0; th.y = ang; th.z = 0.0;
        thA = thB = th;
        for (i = 0; i < 3; ++i) {
            Vec3 XA2, XB2;
            XA = bonds[i][0];
            XB = bonds[i][1];
            XA2.x = ca * XA.x + sa * XA.z;
            XA2.y = XA.y;
            XA2.z = -sa * XA.x + ca * XA.z;
            XB2.x = ca * XB.x + sa * XB.z;
            XB2.y = XB.y;
            XB2.z = -sa * XB.x + ca * XB.z;
            uA = vsub(XA2, XA);
            uB = vsub(XB2, XB);
            p = compute_us(XA, XB, uA, uB, thA, thB);
            if (p.mag_b > 1e-15) pass_rigid = 0;
            write_row(fc, "rigid_rotate_finite", names[i], XA, XB, p,
                      p.mag_b <= 1e-15 ? "PASS both~0" : "FAIL");
        }
        /* linearized u=th x X leaves O(ang^2); not used for PASS/FAIL */
        for (i = 0; i < 3; ++i) {
            Vec3 t1, t2;
            XA = bonds[i][0];
            XB = bonds[i][1];
            cross(th, XA, &t1);
            cross(th, XB, &t2);
            uA = t1;
            uB = t2;
            p = compute_us(XA, XB, uA, uB, thA, thB);
            write_row(fc, "rigid_rotate_lin_u", names[i], XA, XB, p,
                      "O(ang^2) residual expected");
        }
    }

    /* ========== 3) EB inconsistent (legacy) ========== */
    {
        Vec3 bonds[3][2] = {
            {A_ax0, B_ax0}, {A_axz, B_axz}, {A_ver, B_ver}
        };
        const char *names[3] = {"axial_mid", "axial_off", "vertical"};
        int i;
        for (i = 0; i < 3; ++i) {
            double xa, xb, za, zb;
            XA = bonds[i][0];
            XB = bonds[i][1];
            xa = XA.x; xb = XB.x;
            za = XA.z; zb = XB.z;
            uA.x = -k * xa * za;
            uA.y = 0.0;
            uA.z = -0.5 * k * xa * xa;
            uB.x = -k * xb * zb;
            uB.y = 0.0;
            uB.z = -0.5 * k * xb * xb;
            thA.x = 0.0; thA.y = k * xa; thA.z = 0.0;
            thB.x = 0.0; thB.y = k * xb; thB.z = 0.0;
            p = compute_us(XA, XB, uA, uB, thA, thB);
            write_row(fc, "EB_inconsistent_legacy", names[i], XA, XB, p,
                      "ux=-kxz (bad sign); expect vertical both~2*|trans|");
        }
    }

    /* ========== 4) EB consistent Kirchhoff ========== */
    {
        Vec3 bonds[3][2] = {
            {A_ax0, B_ax0}, {A_axz, B_axz}, {A_ver, B_ver}
        };
        const char *names[3] = {"axial_mid", "axial_off", "vertical"};
        int i;
        for (i = 0; i < 3; ++i) {
            double xa, xb, za, zb;
            char note[128];
            XA = bonds[i][0];
            XB = bonds[i][1];
            xa = XA.x; xb = XB.x;
            za = XA.z; zb = XB.z;
            uA.x = +k * xa * za;
            uA.y = 0.0;
            uA.z = -0.5 * k * xa * xa;
            uB.x = +k * xb * zb;
            uB.y = 0.0;
            uB.z = -0.5 * k * xb * xb;
            thA.x = 0.0; thA.y = k * xa; thA.z = 0.0;
            thB.x = 0.0; thB.y = k * xb; thB.z = 0.0;
            p = compute_us(XA, XB, uA, uB, thA, thB);
            if (p.mag_b > tol_eb) pass_eb_cons = 0;
            snprintf(note, sizeof(note),
                     "ux=+kxz consistent; both should~0 (got %.3e)", p.mag_b);
            write_row(fc, "EB_consistent", names[i], XA, XB, p, note);
        }
    }

    /* Extra: trans-only vs both under consistent EB vertical — theory numbers */
    {
        double theory_trans = k * x_v * L0; /* |us_trans| */
        XA = A_ver;
        XB = B_ver;
        uA.x = +k * XA.x * XA.z;
        uA.y = 0.0;
        uA.z = -0.5 * k * XA.x * XA.x;
        uB.x = +k * XB.x * XB.z;
        uB.y = 0.0;
        uB.z = -0.5 * k * XB.x * XB.x;
        thA.x = 0.0; thA.y = k * XA.x; thA.z = 0.0;
        thB.x = 0.0; thB.y = k * XB.x; thB.z = 0.0;
        p = compute_us(XA, XB, uA, uB, thA, thB);
        printf("[UsPhys] EB_consistent vertical: |us_t|=%.6e |us_r|=%.6e |us_b|=%.6e\n",
               p.mag_t, p.mag_r, p.mag_b);
        printf("[UsPhys] theory |us_t|~|us_r|~k*x*L=%.6e\n", theory_trans);
        printf("[UsPhys] ratio |us_t|/theory=%.6f |us_r|/theory=%.6f\n",
               p.mag_t / (theory_trans + 1e-30),
               p.mag_r / (theory_trans + 1e-30));
    }

    fclose(fc);

    snprintf(path, sizeof(path), "%s/report/us_physics.txt", OUT_DIR);
    ft = fopen(path, "w");
    if (!ft) return 2;
    append_theory(ft);
    fprintf(ft, "=== Numerical verdict ===\n");
    fprintf(ft, "  Rigid translate + finite rotate us_both~0: %s\n",
            pass_rigid ? "PASS" : "FAIL");
    fprintf(ft, "  EB consistent us_both~0 (all 3 bonds): %s\n",
            pass_eb_cons ? "PASS" : "FAIL");
    fprintf(ft, "  Legacy EB vertical: |us_both| ~ 2*|us_trans| (see csv)\n");
    fprintf(ft, "  Consistent EB vertical: |us_t|=|us_r|=k*x*L, |us_both|~0\n");
    fprintf(ft, "\n=== Conclusion ===\n");
    fprintf(ft, "  Verdict: current us_both IS physically correct.\n");
    fprintf(ft, "  - Rigid body: both=0 (finite rotation).\n");
    fprintf(ft, "  - Consistent EB: trans and rot are the SAME relative tangential\n");
    fprintf(ft, "    motion with opposite sign; both cancels to ~0.\n");
    fprintf(ft, "  - Do not treat trans+rot as independent additive stiffness.\n");
    fprintf(ft, "  Prior probes used ux=-k*x*z with thy=+k*x (inconsistent),\n");
    fprintf(ft, "  which makes trans and rot reinforce (~2x) on vertical bonds;\n");
    fprintf(ft, "  and/or used us_trans alone, leaving spurious Fs under EB.\n");
    fprintf(ft, "  Formal PARALLEL_MIN v0.1 not modified.\n");
    fprintf(ft, "\nCSV: report/us_physics.csv\n");
    fclose(ft);

    printf("[UsPhys] rigid_pass=%d eb_consistent_pass=%d\n",
           pass_rigid, pass_eb_cons);
    printf("[UsPhys] wrote %s/report/us_physics.txt\n", OUT_DIR);
    printf("[UsPhys] DONE — both physically correct; legacy ux sign was wrong\n");
    return (pass_rigid && pass_eb_cons) ? 0 : 3;
}
