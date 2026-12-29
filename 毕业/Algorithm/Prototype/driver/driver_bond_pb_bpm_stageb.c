/*
 * BPM_PACKED Stage B — short macro elastic kinematic probes (no cantilever QS).
 * Freeze Stage A packing + CONTACT + PARALLEL_MIN v0.1.
 * Reports EA/EA_c, GA/GA_c, EI/EI_c and x/y/z + xy/xz/yz symmetry.
 * No Bond Law / packing change. No T10/V2/BR2.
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
#include "proto_types.h"
#include "bond_pb.h"
#include "sphere_pack_box_dense.h"
#include "candidate_pair.h"
#include "interaction_build.h"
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

#define OUT_DIR      "Result/Bond_PB_BPM_Packed"
#define L_BEAM       1.0
#define W_BEAM       0.01
#define H_BEAM       0.01
#define R_SPH        0.0008
#define RHO_MAT      2000.0
#define E_MAT        6.0e10
#define NU_MAT       0.20
#define PHI_TARGET   0.50
#define PACK_SEED    20260825u
#define GAP_TOL      1.0e-9
#define RCUT_FAC     2.2
#define PACK_STAGES  220
#define PACK_ITER    50
#define PACK_PUSH    0.55
#define PACK_R0      0.42
#define PACK_DR      0.008

#define EPS_AX       1.0e-7
#define GAMMA_SH     1.0e-7
#define KAPPA_BD     1.0e-5
#define FACE_TOL_FAC 1.5   /* * mean spacing for face selection */

/* Soft Stage-B gates (report FAIL but do not retune here) */
#define RATIO_LO     0.05
#define RATIO_HI     20.0
#define ANISO_MAX    3.0

static double *g_x0, *g_y0, *g_z0;
static double *g_thx, *g_thy, *g_thz;
static double g_R;

static void ensure_dirs(void)
{
    MKDIR("Result");
    MKDIR(OUT_DIR);
    MKDIR(OUT_DIR "/report");
}

static double G_mat(void) { return E_MAT / (2.0 * (1.0 + NU_MAT)); }
static double A_yz(void) { return W_BEAM * H_BEAM; }
static double A_xz(void) { return L_BEAM * H_BEAM; }
static double A_xy(void) { return L_BEAM * W_BEAM; }
static double I_y(void) { return W_BEAM * H_BEAM * H_BEAM * H_BEAM / 12.0; }
static double I_z(void) { return H_BEAM * W_BEAM * W_BEAM * W_BEAM / 12.0; }

static void free_x0(void)
{
    free(g_x0); free(g_y0); free(g_z0);
    free(g_thx); free(g_thy); free(g_thz);
    g_x0 = g_y0 = g_z0 = g_thx = g_thy = g_thz = 0;
}

static int capture_x0(void)
{
    int i;
    free_x0();
    g_x0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_thx = (double *)calloc((size_t)sphere_num, sizeof(double));
    g_thy = (double *)calloc((size_t)sphere_num, sizeof(double));
    g_thz = (double *)calloc((size_t)sphere_num, sizeof(double));
    if (!g_x0 || !g_y0 || !g_z0 || !g_thx || !g_thy || !g_thz) return -1;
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
        if (sphere_wx) {
            sphere_wx[i] = sphere_wy[i] = sphere_wz[i] = 0.0;
            sphere_tx[i] = sphere_ty[i] = sphere_tz[i] = 0.0;
        }
        g_thx[i] = g_thy[i] = g_thz[i] = 0.0;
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

/* Formal contact us/th from current u,theta vs x0 (dt=0 path). */
static void set_bond_state_contact(void)
{
    int b;
    const double eps = 1e-30;
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        double dx, dy, dz, L, nx, ny, nz;
        double rAx, rAy, rAz, rBx, rBy, rBz;
        double uax, uay, uaz, ubx, uby, ubz;
        double tAx, tAy, tAz, tBx, tBy, tBz;
        double urx, ury, urz, un, wrx, wry, wrz, wtn;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        dx = g_x0[a] - g_x0[c];
        dy = g_y0[a] - g_y0[c];
        dz = g_z0[a] - g_z0[c];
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
        cross(g_thx[a], g_thy[a], g_thz[a], rAx, rAy, rAz, &tAx, &tAy, &tAz);
        cross(g_thx[c], g_thy[c], g_thz[c], rBx, rBy, rBz, &tBx, &tBy, &tBz);
        urx = (uax + tAx) - (ubx + tBx);
        ury = (uay + tAy) - (uby + tBy);
        urz = (uaz + tAz) - (ubz + tBz);
        un = urx * nx + ury * ny + urz * nz;
        bond_usx[b] = urx - un * nx;
        bond_usy[b] = ury - un * ny;
        bond_usz[b] = urz - un * nz;
        wrx = g_thx[a] - g_thx[c];
        wry = g_thy[a] - g_thy[c];
        wrz = g_thz[a] - g_thz[c];
        wtn = wrx * nx + wry * ny + wrz * nz;
        bond_tht[b] = wtn;
        bond_thbx[b] = wrx - wtn * nx;
        bond_thby[b] = wry - wtn * ny;
        bond_thbz[b] = wrz - wtn * nz;
    }
}

static void force_eval(void)
{
    sphere_clear_force();
    proto_dt = 0.0;
    clear_bond_state();
    set_bond_state_contact();
    bond_compute_force_parallel();
}

static double face_band(void)
{
    return FACE_TOL_FAC * 2.0 * g_R;
}

typedef struct {
    double EA_c[3], EA[3], EA_r[3];
    double F_ax[3];
    int kin_ax[3], force_ax[3];
    double GA_c_beam, GA_xy, GA_xz, GA_yz;
    double GA_r_xy, GA_r_xz, GA_r_yz;
    double F_sh[3];
    int kin_sh[3], force_sh[3];
    double EI_c_y, EI_c_z, EI_y, EI_z, EI_r_y, EI_r_z;
    double My, Mz;
    int kin_bd[2], force_bd[2];
    double aniso_EA, aniso_GA, aniso_EI;
    double sym_EA_yz, sym_GA_xyxz, sym_EI_yz;
    int gate_kin, gate_force, gate_ratio, gate_aniso, stage_B_pass;
} StageBOut;

static int ratio_ok(double r)
{
    return isfinite(r) && r >= RATIO_LO && r <= RATIO_HI;
}

static double absmax3(double a, double b, double c)
{
    double aa = fabs(a), bb = fabs(b), cc = fabs(c);
    double m = aa;
    if (bb > m) m = bb;
    if (cc > m) m = cc;
    return m;
}
static double absmin3(double a, double b, double c)
{
    double aa = fabs(a), bb = fabs(b), cc = fabs(c);
    double m = aa;
    if (bb < m) m = bb;
    if (cc < m) m = cc;
    return m;
}
static double sym2(double a, double b)
{
    double aa = fabs(a), bb = fabs(b);
    double lo = (aa < bb) ? aa : bb;
    double hi = (aa > bb) ? aa : bb;
    return lo / (hi + 1e-30);
}

/* dir: 0=x,1=y,2=z uniaxial extension */
static void probe_EA(StageBOut *o, int dir)
{
    int i, nface = 0;
    double cmin = 1e300, cmax = -1e300, F = 0.0, A, eps = EPS_AX;
    double rms = 0.0, band = face_band();
    restore_x0();
    for (i = 0; i < sphere_num; ++i) {
        double c = (dir == 0) ? g_x0[i] : (dir == 1) ? g_y0[i] : g_z0[i];
        if (c < cmin) cmin = c;
        if (c > cmax) cmax = c;
    }
    for (i = 0; i < sphere_num; ++i) {
        double c = (dir == 0) ? g_x0[i] : (dir == 1) ? g_y0[i] : g_z0[i];
        double u = eps * (c - cmin);
        double ux = 0, uy = 0, uz = 0;
        if (dir == 0) ux = u;
        else if (dir == 1) uy = u;
        else uz = u;
        sphere_x[i] = g_x0[i] + ux;
        sphere_y[i] = g_y0[i] + uy;
        sphere_z[i] = g_z0[i] + uz;
        {
            double ex = sphere_x[i] - (g_x0[i] + ux);
            double ey = sphere_y[i] - (g_y0[i] + uy);
            double ez = sphere_z[i] - (g_z0[i] + uz);
            rms += ex * ex + ey * ey + ez * ez;
        }
    }
    rms = sqrt(rms / (double)sphere_num);
    force_eval();
    for (i = 0; i < sphere_num; ++i) {
        double c = (dir == 0) ? g_x0[i] : (dir == 1) ? g_y0[i] : g_z0[i];
        if (cmax - c > band) continue;
        nface++;
        if (dir == 0) F += sphere_fx[i];
        else if (dir == 1) F += sphere_fy[i];
        else F += sphere_fz[i];
    }
    /* +stretch => reaction on +face opposes => tensile F = -sum */
    F = -F;
    A = (dir == 0) ? A_yz() : (dir == 1) ? A_xz() : A_xy();
    o->EA_c[dir] = E_MAT * A;
    o->F_ax[dir] = F;
    o->EA[dir] = F / (eps + 1e-30);
    o->EA_r[dir] = o->EA[dir] / (o->EA_c[dir] + 1e-30);
    o->kin_ax[dir] = (rms < 1e-18);
    o->force_ax[dir] = isfinite(F) && nface > 0 && fabs(F) > 0.0;
    printf("[BPM_B] EA_%c F=%.3e EA/EA_c=%.4f nface=%d kin=%d\n",
           "xyz"[dir], F, o->EA_r[dir], nface, o->kin_ax[dir]);
}

/* mode: 0=xy (uy~x), 1=xz (uz~x), 2=yz (uz~y) */
static void probe_GA(StageBOut *o, int mode)
{
    int i, nface = 0;
    double amin = 1e300, amax = -1e300, F = 0.0, Llen, A, gam = GAMMA_SH;
    double rms = 0.0, band = face_band();
    restore_x0();
    for (i = 0; i < sphere_num; ++i) {
        double a = (mode == 2) ? g_y0[i] : g_x0[i];
        if (a < amin) amin = a;
        if (a > amax) amax = a;
    }
    Llen = amax - amin;
    for (i = 0; i < sphere_num; ++i) {
        double a = (mode == 2) ? g_y0[i] : g_x0[i];
        double u = gam * (a - amin);
        double ux = 0, uy = 0, uz = 0;
        if (mode == 0) uy = u;
        else uz = u;
        sphere_x[i] = g_x0[i] + ux;
        sphere_y[i] = g_y0[i] + uy;
        sphere_z[i] = g_z0[i] + uz;
        {
            double ex = sphere_x[i] - (g_x0[i] + ux);
            double ey = sphere_y[i] - (g_y0[i] + uy);
            double ez = sphere_z[i] - (g_z0[i] + uz);
            rms += ex * ex + ey * ey + ez * ez;
        }
    }
    rms = sqrt(rms / (double)sphere_num);
    force_eval();
    for (i = 0; i < sphere_num; ++i) {
        double a = (mode == 2) ? g_y0[i] : g_x0[i];
        if (amax - a > band) continue;
        nface++;
        if (mode == 0) F += sphere_fy[i];
        else F += sphere_fz[i];
    }
    /* +gamma => reaction opposes => shear F = -sum */
    F = -F;
    A = (mode == 2) ? A_xz() : A_yz();
    o->GA_c_beam = G_mat() * A_yz();
    o->F_sh[mode] = F;
    {
        double GA = F / (gam + 1e-30);
        double GAc = G_mat() * A;
        if (mode == 0) {
            o->GA_xy = GA;
            o->GA_r_xy = GA / (GAc + 1e-30);
        } else if (mode == 1) {
            o->GA_xz = GA;
            o->GA_r_xz = GA / (GAc + 1e-30);
        } else {
            o->GA_yz = GA;
            o->GA_r_yz = GA / (GAc + 1e-30);
        }
        printf("[BPM_B] GA_%s F=%.3e GA/GA_c=%.4f L=%.4g nface=%d\n",
               (mode == 0) ? "xy" : (mode == 1) ? "xz" : "yz", F,
               GA / (GAc + 1e-30), Llen, nface);
    }
    o->kin_sh[mode] = (rms < 1e-18);
    o->force_sh[mode] = isfinite(F) && nface > 0 && fabs(F) > 0.0;
    (void)Llen;
}

static void probe_EI_y(StageBOut *o)
{
    int i, nface = 0;
    double xmin = g_x0[0], xmax = g_x0[0], My = 0.0, band = face_band();
    double rms = 0.0;
    restore_x0();
    for (i = 1; i < sphere_num; ++i) {
        if (g_x0[i] < xmin) xmin = g_x0[i];
        if (g_x0[i] > xmax) xmax = g_x0[i];
    }
    for (i = 0; i < sphere_num; ++i) {
        double x = g_x0[i] - xmin;
        double z0 = g_z0[i];
        double ux = KAPPA_BD * x * z0;
        double uz = -0.5 * KAPPA_BD * x * x;
        sphere_x[i] = g_x0[i] + ux;
        sphere_y[i] = g_y0[i];
        sphere_z[i] = g_z0[i] + uz;
        g_thy[i] = KAPPA_BD * x;
        {
            double ex = sphere_x[i] - (g_x0[i] + ux);
            double ez = sphere_z[i] - (g_z0[i] + uz);
            rms += ex * ex + ez * ez;
        }
    }
    rms = sqrt(rms / (double)sphere_num);
    force_eval();
    for (i = 0; i < sphere_num; ++i) {
        if (xmax - g_x0[i] > band) continue;
        nface++;
        My += -g_z0[i] * sphere_fx[i] + (g_x0[i] - xmax) * sphere_fz[i];
        if (sphere_ty) My += sphere_ty[i];
    }
    o->My = My;
    o->EI_c_y = E_MAT * I_y();
    o->EI_y = fabs(My) / (KAPPA_BD + 1e-30);
    o->EI_r_y = o->EI_y / (o->EI_c_y + 1e-30);
    o->kin_bd[0] = (rms < 1e-18);
    o->force_bd[0] = isfinite(My) && nface > 0 && fabs(My) > 0.0;
    printf("[BPM_B] EI_y My=%.3e EI/EI_c=%.4f nface=%d\n", My, o->EI_r_y,
           nface);
}

static void probe_EI_z(StageBOut *o)
{
    int i, nface = 0;
    double xmin = g_x0[0], xmax = g_x0[0], Mz = 0.0, band = face_band();
    double rms = 0.0;
    restore_x0();
    for (i = 1; i < sphere_num; ++i) {
        if (g_x0[i] < xmin) xmin = g_x0[i];
        if (g_x0[i] > xmax) xmax = g_x0[i];
    }
    /* Consistent Kirchhoff about z: ux=-k*x*y, uy=+k*x^2/2, thz=+k*x */
    for (i = 0; i < sphere_num; ++i) {
        double x = g_x0[i] - xmin;
        double y0 = g_y0[i];
        double ux = -KAPPA_BD * x * y0;
        double uy = 0.5 * KAPPA_BD * x * x;
        sphere_x[i] = g_x0[i] + ux;
        sphere_y[i] = g_y0[i] + uy;
        sphere_z[i] = g_z0[i];
        g_thz[i] = KAPPA_BD * x;
        {
            double ex = sphere_x[i] - (g_x0[i] + ux);
            double ey = sphere_y[i] - (g_y0[i] + uy);
            rms += ex * ex + ey * ey;
        }
    }
    rms = sqrt(rms / (double)sphere_num);
    force_eval();
    for (i = 0; i < sphere_num; ++i) {
        if (xmax - g_x0[i] > band) continue;
        nface++;
        /* mirror My (-z*Fx+(x-xmax)*Fz) -> (-y*Fx+(x-xmax)*Fy) */
        Mz += -g_y0[i] * sphere_fx[i] + (g_x0[i] - xmax) * sphere_fy[i];
        if (sphere_tz) Mz += sphere_tz[i];
    }
    o->Mz = Mz;
    o->EI_c_z = E_MAT * I_z();
    o->EI_z = fabs(Mz) / (KAPPA_BD + 1e-30);
    o->EI_r_z = o->EI_z / (o->EI_c_z + 1e-30);
    o->kin_bd[1] = (rms < 1e-18);
    o->force_bd[1] = isfinite(Mz) && nface > 0 && fabs(Mz) > 0.0;
    printf("[BPM_B] EI_z Mz=%.3e EI/EI_c=%.4f nface=%d\n", Mz, o->EI_r_z,
           nface);
}

static void write_report(const StageBOut *o)
{
    char path[512];
    FILE *fp;
    snprintf(path, sizeof(path), "%s/report/stageB_elastic.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "BPM_PACKED Stage B — kinematic macro elastic probes\n");
    fprintf(fp, "Frozen: Stage A packing+CONTACT+PARALLEL_MIN v0.1\n");
    fprintf(fp, "No cantilever QS; no Bond Law / packing change\n\n");
    fprintf(fp, "Continuum: E=%.3e nu=%.2f G=%.3e\n", E_MAT, NU_MAT, G_mat());
    fprintf(fp, "\n=== EA / EA_c ===\n");
    fprintf(fp, "  x: EA=%.6e  EA_c=%.6e  ratio=%.6f  kin=%d force=%d\n",
            o->EA[0], o->EA_c[0], o->EA_r[0], o->kin_ax[0], o->force_ax[0]);
    fprintf(fp, "  y: EA=%.6e  EA_c=%.6e  ratio=%.6f  kin=%d force=%d\n",
            o->EA[1], o->EA_c[1], o->EA_r[1], o->kin_ax[1], o->force_ax[1]);
    fprintf(fp, "  z: EA=%.6e  EA_c=%.6e  ratio=%.6f  kin=%d force=%d\n",
            o->EA[2], o->EA_c[2], o->EA_r[2], o->kin_ax[2], o->force_ax[2]);
    fprintf(fp, "  aniso_EA = |max|/|min| = %.6f\n", o->aniso_EA);
    fprintf(fp, "  sym_EA_yz (min/max |r|) = %.6f\n", o->sym_EA_yz);
    fprintf(fp, "\n=== GA / GA_c ===\n");
    fprintf(fp, "  xy: GA=%.6e  ratio=%.6f  kin=%d force=%d\n",
            o->GA_xy, o->GA_r_xy, o->kin_sh[0], o->force_sh[0]);
    fprintf(fp, "  xz: GA=%.6e  ratio=%.6f  kin=%d force=%d\n",
            o->GA_xz, o->GA_r_xz, o->kin_sh[1], o->force_sh[1]);
    fprintf(fp, "  yz: GA=%.6e  ratio=%.6f  kin=%d force=%d\n",
            o->GA_yz, o->GA_r_yz, o->kin_sh[2], o->force_sh[2]);
    fprintf(fp, "  aniso_GA = |max|/|min| = %.6f\n", o->aniso_GA);
    fprintf(fp, "  sym_GA_xyxz (min/max |r|) = %.6f\n", o->sym_GA_xyxz);
    fprintf(fp, "\n=== EI / EI_c ===\n");
    fprintf(fp, "  about y: EI=%.6e  EI_c=%.6e  ratio=%.6f  kin=%d force=%d\n",
            o->EI_y, o->EI_c_y, o->EI_r_y, o->kin_bd[0], o->force_bd[0]);
    fprintf(fp, "  about z: EI=%.6e  EI_c=%.6e  ratio=%.6f  kin=%d force=%d\n",
            o->EI_z, o->EI_c_z, o->EI_r_z, o->kin_bd[1], o->force_bd[1]);
    fprintf(fp, "  aniso_EI = |max|/|min| = %.6f\n", o->aniso_EI);
    fprintf(fp, "  sym_EI_yz (min/max |r|) = %.6f\n", o->sym_EI_yz);
    fprintf(fp, "\nStage B gates:\n");
    fprintf(fp, "  kinematics (field applied exactly): %s\n",
            o->gate_kin ? "PASS" : "FAIL");
    fprintf(fp, "  force finite nonzero: %s\n",
            o->gate_force ? "PASS" : "FAIL");
    fprintf(fp, "  ratios in [%.2f,%.2f]: %s\n", RATIO_LO, RATIO_HI,
            o->gate_ratio ? "PASS" : "FAIL");
    fprintf(fp, "  anisotropy max/min <= %.2f: %s\n", ANISO_MAX,
            o->gate_aniso ? "PASS" : "FAIL");
    fprintf(fp, "\nStage B overall: %s\n",
            o->stage_B_pass ? "PASS" : "FAIL");
    fprintf(fp, "If FAIL: discuss packing / micro-calib separately; "
                "do not change PARALLEL_MIN formula.\n");
    fclose(fp);

    snprintf(path, sizeof(path), "%s/report/stageB_elastic.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "metric,value\n");
    fprintf(fp, "EA_r_x,%.16e\n", o->EA_r[0]);
    fprintf(fp, "EA_r_y,%.16e\n", o->EA_r[1]);
    fprintf(fp, "EA_r_z,%.16e\n", o->EA_r[2]);
    fprintf(fp, "aniso_EA,%.16e\n", o->aniso_EA);
    fprintf(fp, "sym_EA_yz,%.16e\n", o->sym_EA_yz);
    fprintf(fp, "GA_r_xy,%.16e\n", o->GA_r_xy);
    fprintf(fp, "GA_r_xz,%.16e\n", o->GA_r_xz);
    fprintf(fp, "GA_r_yz,%.16e\n", o->GA_r_yz);
    fprintf(fp, "aniso_GA,%.16e\n", o->aniso_GA);
    fprintf(fp, "sym_GA_xyxz,%.16e\n", o->sym_GA_xyxz);
    fprintf(fp, "EI_r_y,%.16e\n", o->EI_r_y);
    fprintf(fp, "EI_r_z,%.16e\n", o->EI_r_z);
    fprintf(fp, "aniso_EI,%.16e\n", o->aniso_EI);
    fprintf(fp, "sym_EI_yz,%.16e\n", o->sym_EI_yz);
    fprintf(fp, "gate_kin,%d\n", o->gate_kin);
    fprintf(fp, "gate_force,%d\n", o->gate_force);
    fprintf(fp, "gate_ratio,%d\n", o->gate_ratio);
    fprintf(fp, "gate_aniso,%d\n", o->gate_aniso);
    fprintf(fp, "stage_B_pass,%d\n", o->stage_B_pass);
    fclose(fp);
}

static int build_frozen_material(void)
{
    BoxDensePackConfig cfg;
    BoxDensePackReport prep;
    CandidateList cands;
    int need_s, need_b, i, b;
    double mass;

    memset(&cfg, 0, sizeof(cfg));
    cfg.xmin = 0.0;
    cfg.xmax = L_BEAM;
    cfg.ymin = -0.5 * W_BEAM;
    cfg.ymax = 0.5 * W_BEAM;
    cfg.zmin = -0.5 * H_BEAM;
    cfg.zmax = 0.5 * H_BEAM;
    cfg.R = R_SPH;
    cfg.rho = RHO_MAT;
    cfg.phi_target = PHI_TARGET;
    cfg.seed = PACK_SEED;
    cfg.sep_eps = 0.0;
    cfg.R_start_frac = PACK_R0;
    cfg.dR_frac = PACK_DR;
    cfg.max_stage = PACK_STAGES;
    cfg.iter_per_stage = PACK_ITER;
    cfg.push_frac = PACK_PUSH;

    need_s = (int)floor(PHI_TARGET * L_BEAM * W_BEAM * H_BEAM /
                        ((4.0 / 3.0) * M_PI * R_SPH * R_SPH * R_SPH) + 0.5) +
             128;
    if (need_s < 4096) need_s = 4096;
    need_b = need_s * 16;
    if (need_b < 65536) need_b = 65536;
    if (prototype_initialize(16, 16, need_s, need_b) != 0) return -1;
    if (sphere_generate_box_random_dense(&cfg, &prep) != 0 ||
        prep.overlap_pairs != 0)
        return -2;
    g_R = prep.R;
    mass = RHO_MAT * (4.0 / 3.0) * M_PI * g_R * g_R * g_R;
    for (i = 0; i < sphere_num; ++i) {
        sphere_mass[i] = mass;
        if (sphere_wx) {
            sphere_wx[i] = sphere_wy[i] = sphere_wz[i] = 0.0;
            sphere_inertia[i] = 0.4 * mass * g_R * g_R;
        }
    }
    if (capture_x0() != 0) return -3;

    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = GAP_TOL;
    proto_bond_rcut = RCUT_FAC * g_R;
    proto_sphere_radius = g_R;
    proto_bond_mech_law = BOND_MECH_PARALLEL_MIN;
    proto_pp_interaction_law = PP_LAW_BOND_LED;
    proto_pb_enable_fn = proto_pb_enable_fs = 1;
    proto_pb_enable_mb = proto_pb_enable_mt = 1;
    proto_pb_bending_scale = 1.0;
    bond_num = 0;
    if (candidate_list_init(&cands, proto_cap_bond) != 0) return -4;
    if (neighbor_search_all_pairs(&cands) != 0) {
        candidate_list_free(&cands);
        return -5;
    }
    if (interaction_build_bonds_from_candidates(
            &cands, BUILD_POLICY_LEGACY_BOND_1TO1) != 0) {
        candidate_list_free(&cands);
        return -6;
    }
    candidate_list_free(&cands);
    if (bond_create() != 0) return -7;
    if (bond_pb_calibrate_all(E_MAT, NU_MAT) != 0) return -8;
    for (b = 0; b < bond_num; ++b) {
        bond_sig_c[b] = 0.0;
        bond_tau_c[b] = 0.0;
    }
    printf("[BPM_B] frozen material N=%d n_bond=%d R=%.6g phi=%.4f\n",
           sphere_num, bond_num, g_R, prep.phi_solid);
    return 0;
}

int main(void)
{
    StageBOut o;
    int rc;

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    memset(&o, 0, sizeof(o));

    printf("[BPM_B] Stage B kinematic probes (no QS)\n");
    rc = build_frozen_material();
    if (rc != 0) {
        printf("[BPM_B] build failed rc=%d\n", rc);
        prototype_finalize();
        free_x0();
        return 2;
    }

    probe_EA(&o, 0);
    probe_EA(&o, 1);
    probe_EA(&o, 2);
    probe_GA(&o, 0);
    probe_GA(&o, 1);
    probe_GA(&o, 2);
    probe_EI_y(&o);
    probe_EI_z(&o);

    o.aniso_EA = absmax3(o.EA_r[0], o.EA_r[1], o.EA_r[2]) /
                 (absmin3(o.EA_r[0], o.EA_r[1], o.EA_r[2]) + 1e-30);
    o.aniso_GA = absmax3(o.GA_r_xy, o.GA_r_xz, o.GA_r_yz) /
                 (absmin3(o.GA_r_xy, o.GA_r_xz, o.GA_r_yz) + 1e-30);
    o.aniso_EI = (fabs(o.EI_r_y) > fabs(o.EI_r_z) ? fabs(o.EI_r_y)
                                                   : fabs(o.EI_r_z)) /
                 ((fabs(o.EI_r_y) < fabs(o.EI_r_z) ? fabs(o.EI_r_y)
                                                   : fabs(o.EI_r_z)) +
                  1e-30);
    o.sym_EA_yz = sym2(o.EA_r[1], o.EA_r[2]);
    o.sym_GA_xyxz = sym2(o.GA_r_xy, o.GA_r_xz);
    o.sym_EI_yz = sym2(o.EI_r_y, o.EI_r_z);

    o.gate_kin = o.kin_ax[0] && o.kin_ax[1] && o.kin_ax[2] && o.kin_sh[0] &&
                 o.kin_sh[1] && o.kin_sh[2] && o.kin_bd[0] && o.kin_bd[1];
    o.gate_force = o.force_ax[0] && o.force_ax[1] && o.force_ax[2] &&
                   o.force_sh[0] && o.force_sh[1] && o.force_sh[2] &&
                   o.force_bd[0] && o.force_bd[1];
    o.gate_ratio = ratio_ok(o.EA_r[0]) && ratio_ok(o.EA_r[1]) &&
                   ratio_ok(o.EA_r[2]) && ratio_ok(o.GA_r_xy) &&
                   ratio_ok(o.GA_r_xz) && ratio_ok(o.GA_r_yz) &&
                   ratio_ok(o.EI_r_y) && ratio_ok(o.EI_r_z);
    o.gate_aniso = isfinite(o.aniso_EA) && isfinite(o.aniso_GA) &&
                   isfinite(o.aniso_EI) && o.aniso_EA <= ANISO_MAX &&
                   o.aniso_GA <= ANISO_MAX && o.aniso_EI <= ANISO_MAX;
    o.stage_B_pass =
        o.gate_kin && o.gate_force && o.gate_ratio && o.gate_aniso;

    write_report(&o);
    printf("[BPM_B] aniso EA=%.3f GA=%.3f EI=%.3f sym(yz/xyxz/EI)=%.3f/%.3f/%.3f "
           "=> StageB %s\n",
           o.aniso_EA, o.aniso_GA, o.aniso_EI, o.sym_EA_yz, o.sym_GA_xyxz,
           o.sym_EI_yz, o.stage_B_pass ? "PASS" : "FAIL");
    printf("[BPM_B] wrote %s/report/stageB_elastic.txt\n", OUT_DIR);

    free_x0();
    prototype_finalize();
    return o.stage_B_pass ? 0 : 3;
}
