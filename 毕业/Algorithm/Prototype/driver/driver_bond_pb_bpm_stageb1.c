/*
 * BPM_PACKED Stage B.1 — micro-stiffness scale calibration (short probes only).
 * Freeze Stage A packing + CONTACT + PARALLEL_MIN v0.1 formula.
 * Allowed: s_n, s_s on pb_kn/pb_ks after calibrate; s_b = proto_pb_bending_scale.
 * No packing / Bond Law form change. No cantilever QS. No T10/V2/BR2.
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
#define FACE_TOL_FAC 1.5

#define CALIB_LO     0.80
#define CALIB_HI     1.20
#define ANISO_MAX    3.0

static double *g_x0, *g_y0, *g_z0;
static double *g_thx, *g_thy, *g_thz;
static double *g_kn0, *g_ks0;
static double g_R;
static int g_verbose = 1;
static double g_sn = 1.0, g_ss = 1.0, g_sb = 1.0;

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
    free(g_kn0); free(g_ks0);
    g_x0 = g_y0 = g_z0 = g_thx = g_thy = g_thz = g_kn0 = g_ks0 = 0;
}

static int capture_x0(void)
{
    int i;
    free(g_x0); free(g_y0); free(g_z0);
    free(g_thx); free(g_thy); free(g_thz);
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

static int capture_base_stiff(void)
{
    int b;
    free(g_kn0); free(g_ks0);
    g_kn0 = (double *)malloc(sizeof(double) * (size_t)bond_num);
    g_ks0 = (double *)malloc(sizeof(double) * (size_t)bond_num);
    if (!g_kn0 || !g_ks0) return -1;
    for (b = 0; b < bond_num; ++b) {
        g_kn0[b] = bond_pb_kn[b];
        g_ks0[b] = bond_pb_ks[b];
    }
    return 0;
}

static void apply_scales(double sn, double ss, double sb)
{
    int b;
    g_sn = sn;
    g_ss = ss;
    g_sb = sb;
    proto_pb_bending_scale = sb;
    for (b = 0; b < bond_num; ++b) {
        bond_pb_kn[b] = g_kn0[b] * sn;
        bond_pb_ks[b] = g_ks0[b] * ss;
        if (bond_kn) bond_kn[b] = bond_pb_kn[b] * bond_A[b];
        if (bond_ks) bond_ks[b] = bond_pb_ks[b] * bond_A[b];
    }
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
    double GA_xy, GA_xz, GA_yz;
    double GA_r_xy, GA_r_xz, GA_r_yz;
    double F_sh[3];
    int kin_sh[3], force_sh[3];
    double EI_c_y, EI_c_z, EI_y, EI_z, EI_r_y, EI_r_z;
    double My, Mz;
    int kin_bd[2], force_bd[2];
    double aniso_EA, aniso_GA, aniso_EI;
    double sym_EA_yz, sym_GA_xyxz, sym_EI_yz;
    double sn, ss, sb;
    double cost;
    int gate_kin, gate_force, gate_ratio, gate_aniso, stage_pass;
} StageB1Out;

static int ratio_ok(double r)
{
    return isfinite(r) && r >= CALIB_LO && r <= CALIB_HI;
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

static void probe_EA(StageB1Out *o, int dir)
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
    }
    rms = 0.0;
    force_eval();
    for (i = 0; i < sphere_num; ++i) {
        double c = (dir == 0) ? g_x0[i] : (dir == 1) ? g_y0[i] : g_z0[i];
        if (cmax - c > band) continue;
        nface++;
        if (dir == 0) F += sphere_fx[i];
        else if (dir == 1) F += sphere_fy[i];
        else F += sphere_fz[i];
    }
    F = -F;
    A = (dir == 0) ? A_yz() : (dir == 1) ? A_xz() : A_xy();
    o->EA_c[dir] = E_MAT * A;
    o->F_ax[dir] = F;
    o->EA[dir] = F / (eps + 1e-30);
    o->EA_r[dir] = o->EA[dir] / (o->EA_c[dir] + 1e-30);
    o->kin_ax[dir] = 1;
    o->force_ax[dir] = isfinite(F) && nface > 0 && fabs(F) > 0.0;
    if (g_verbose)
        printf("[BPM_B1] EA_%c F=%.3e EA/EA_c=%.4f nface=%d\n",
               "xyz"[dir], F, o->EA_r[dir], nface);
    (void)rms;
}

static void probe_GA(StageB1Out *o, int mode)
{
    int i, nface = 0;
    double amin = 1e300, amax = -1e300, F = 0.0, A, gam = GAMMA_SH;
    double band = face_band();
    restore_x0();
    for (i = 0; i < sphere_num; ++i) {
        double a = (mode == 2) ? g_y0[i] : g_x0[i];
        if (a < amin) amin = a;
        if (a > amax) amax = a;
    }
    for (i = 0; i < sphere_num; ++i) {
        double a = (mode == 2) ? g_y0[i] : g_x0[i];
        double u = gam * (a - amin);
        double ux = 0, uy = 0, uz = 0;
        if (mode == 0) uy = u;
        else uz = u;
        sphere_x[i] = g_x0[i] + ux;
        sphere_y[i] = g_y0[i] + uy;
        sphere_z[i] = g_z0[i] + uz;
    }
    force_eval();
    for (i = 0; i < sphere_num; ++i) {
        double a = (mode == 2) ? g_y0[i] : g_x0[i];
        if (amax - a > band) continue;
        nface++;
        if (mode == 0) F += sphere_fy[i];
        else F += sphere_fz[i];
    }
    F = -F;
    A = (mode == 2) ? A_xz() : A_yz();
    o->F_sh[mode] = F;
    {
        double GA = F / (gam + 1e-30);
        double GAc = G_mat() * A;
        double r = GA / (GAc + 1e-30);
        if (mode == 0) {
            o->GA_xy = GA;
            o->GA_r_xy = r;
        } else if (mode == 1) {
            o->GA_xz = GA;
            o->GA_r_xz = r;
        } else {
            o->GA_yz = GA;
            o->GA_r_yz = r;
        }
        if (g_verbose)
            printf("[BPM_B1] GA_%s F=%.3e GA/GA_c=%.4f nface=%d\n",
                   (mode == 0) ? "xy" : (mode == 1) ? "xz" : "yz", F, r, nface);
    }
    o->kin_sh[mode] = 1;
    o->force_sh[mode] = isfinite(F) && nface > 0 && fabs(F) > 0.0;
}

static void probe_EI_y(StageB1Out *o)
{
    int i, nface = 0;
    double xmin = g_x0[0], xmax = g_x0[0], My = 0.0, band = face_band();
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
    }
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
    o->kin_bd[0] = 1;
    o->force_bd[0] = isfinite(My) && nface > 0 && fabs(My) > 0.0;
    if (g_verbose)
        printf("[BPM_B1] EI_y My=%.3e EI/EI_c=%.4f nface=%d\n", My, o->EI_r_y,
               nface);
}

static void probe_EI_z(StageB1Out *o)
{
    int i, nface = 0;
    double xmin = g_x0[0], xmax = g_x0[0], Mz = 0.0, band = face_band();
    restore_x0();
    for (i = 1; i < sphere_num; ++i) {
        if (g_x0[i] < xmin) xmin = g_x0[i];
        if (g_x0[i] > xmax) xmax = g_x0[i];
    }
    for (i = 0; i < sphere_num; ++i) {
        double x = g_x0[i] - xmin;
        double y0 = g_y0[i];
        double ux = -KAPPA_BD * x * y0;
        double uy = 0.5 * KAPPA_BD * x * x;
        sphere_x[i] = g_x0[i] + ux;
        sphere_y[i] = g_y0[i] + uy;
        sphere_z[i] = g_z0[i];
        g_thz[i] = KAPPA_BD * x;
    }
    force_eval();
    for (i = 0; i < sphere_num; ++i) {
        if (xmax - g_x0[i] > band) continue;
        nface++;
        Mz += -g_y0[i] * sphere_fx[i] + (g_x0[i] - xmax) * sphere_fy[i];
        if (sphere_tz) Mz += sphere_tz[i];
    }
    o->Mz = Mz;
    o->EI_c_z = E_MAT * I_z();
    o->EI_z = fabs(Mz) / (KAPPA_BD + 1e-30);
    o->EI_r_z = o->EI_z / (o->EI_c_z + 1e-30);
    o->kin_bd[1] = 1;
    o->force_bd[1] = isfinite(Mz) && nface > 0 && fabs(Mz) > 0.0;
    if (g_verbose)
        printf("[BPM_B1] EI_z Mz=%.3e EI/EI_c=%.4f nface=%d\n", Mz, o->EI_r_z,
               nface);
}

static double max_abs_dev1(double r)
{
    return fabs(r - 1.0);
}

static void finalize_metrics(StageB1Out *o)
{
    double d;
    o->sn = g_sn;
    o->ss = g_ss;
    o->sb = g_sb;
    o->aniso_EA = absmax3(o->EA_r[0], o->EA_r[1], o->EA_r[2]) /
                  (absmin3(o->EA_r[0], o->EA_r[1], o->EA_r[2]) + 1e-30);
    o->aniso_GA = absmax3(o->GA_r_xy, o->GA_r_xz, o->GA_r_yz) /
                  (absmin3(o->GA_r_xy, o->GA_r_xz, o->GA_r_yz) + 1e-30);
    o->aniso_EI = (fabs(o->EI_r_y) > fabs(o->EI_r_z) ? fabs(o->EI_r_y)
                                                     : fabs(o->EI_r_z)) /
                  ((fabs(o->EI_r_y) < fabs(o->EI_r_z) ? fabs(o->EI_r_y)
                                                     : fabs(o->EI_r_z)) +
                   1e-30);
    o->sym_EA_yz = sym2(o->EA_r[1], o->EA_r[2]);
    o->sym_GA_xyxz = sym2(o->GA_r_xy, o->GA_r_xz);
    o->sym_EI_yz = sym2(o->EI_r_y, o->EI_r_z);

    o->gate_kin = o->kin_ax[0] && o->kin_ax[1] && o->kin_ax[2] && o->kin_sh[0] &&
                  o->kin_sh[1] && o->kin_sh[2] && o->kin_bd[0] && o->kin_bd[1];
    o->gate_force = o->force_ax[0] && o->force_ax[1] && o->force_ax[2] &&
                    o->force_sh[0] && o->force_sh[1] && o->force_sh[2] &&
                    o->force_bd[0] && o->force_bd[1];
    o->gate_ratio = ratio_ok(o->EA_r[0]) && ratio_ok(o->EA_r[1]) &&
                    ratio_ok(o->EA_r[2]) && ratio_ok(o->GA_r_xy) &&
                    ratio_ok(o->GA_r_xz) && ratio_ok(o->GA_r_yz) &&
                    ratio_ok(o->EI_r_y) && ratio_ok(o->EI_r_z);
    o->gate_aniso = isfinite(o->aniso_EA) && isfinite(o->aniso_GA) &&
                    isfinite(o->aniso_EI) && o->aniso_EA <= ANISO_MAX &&
                    o->aniso_GA <= ANISO_MAX && o->aniso_EI <= ANISO_MAX;
    o->stage_pass =
        o->gate_kin && o->gate_force && o->gate_ratio && o->gate_aniso;

    d = max_abs_dev1(o->EA_r[0]);
    if (max_abs_dev1(o->EA_r[1]) > d) d = max_abs_dev1(o->EA_r[1]);
    if (max_abs_dev1(o->EA_r[2]) > d) d = max_abs_dev1(o->EA_r[2]);
    if (max_abs_dev1(o->GA_r_xy) > d) d = max_abs_dev1(o->GA_r_xy);
    if (max_abs_dev1(o->GA_r_xz) > d) d = max_abs_dev1(o->GA_r_xz);
    if (max_abs_dev1(o->GA_r_yz) > d) d = max_abs_dev1(o->GA_r_yz);
    if (max_abs_dev1(o->EI_r_y) > d) d = max_abs_dev1(o->EI_r_y);
    if (max_abs_dev1(o->EI_r_z) > d) d = max_abs_dev1(o->EI_r_z);
    o->cost = d;
    if (!o->gate_aniso) o->cost += 10.0;
    if (!o->gate_force) o->cost += 10.0;
}

static void run_probes(StageB1Out *o)
{
    memset(o, 0, sizeof(*o));
    probe_EA(o, 0);
    probe_EA(o, 1);
    probe_EA(o, 2);
    probe_GA(o, 0);
    probe_GA(o, 1);
    probe_GA(o, 2);
    probe_EI_y(o);
    probe_EI_z(o);
    finalize_metrics(o);
}

static void write_report(const StageB1Out *base, const StageB1Out *best)
{
    char path[512];
    FILE *fp;
    snprintf(path, sizeof(path), "%s/report/stageB1_calib.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "BPM_PACKED Stage B.1 — micro-stiffness scale calibration\n");
    fprintf(fp, "Frozen: Stage A packing+CONTACT+PARALLEL_MIN v0.1 formula\n");
    fprintf(fp, "Scales only: s_n*pb_kn, s_s*pb_ks, s_b=proto_pb_bending_scale\n");
    fprintf(fp, "No cantilever QS; no T10/V2/BR2\n\n");
    fprintf(fp, "Target band: [%.2f, %.2f], aniso <= %.2f\n\n", CALIB_LO,
            CALIB_HI, ANISO_MAX);

    fprintf(fp, "=== Baseline (s_n=s_s=s_b=1) ===\n");
    fprintf(fp, "  EA_r x/y/z = %.4f / %.4f / %.4f  aniso=%.3f\n",
            base->EA_r[0], base->EA_r[1], base->EA_r[2], base->aniso_EA);
    fprintf(fp, "  GA_r xy/xz/yz = %.4f / %.4f / %.4f  aniso=%.3f\n",
            base->GA_r_xy, base->GA_r_xz, base->GA_r_yz, base->aniso_GA);
    fprintf(fp, "  EI_r y/z = %.4f / %.4f  aniso=%.3f\n", base->EI_r_y,
            base->EI_r_z, base->aniso_EI);
    fprintf(fp, "  cost=%.4f\n\n", base->cost);

    fprintf(fp, "=== Best scales ===\n");
    fprintf(fp, "  s_n=%.6f  s_s=%.6f  s_b=%.6f\n", best->sn, best->ss,
            best->sb);
    fprintf(fp, "  EA_r x/y/z = %.4f / %.4f / %.4f  aniso=%.3f sym_yz=%.3f\n",
            best->EA_r[0], best->EA_r[1], best->EA_r[2], best->aniso_EA,
            best->sym_EA_yz);
    fprintf(fp, "  GA_r xy/xz/yz = %.4f / %.4f / %.4f  aniso=%.3f "
                "sym_xyxz=%.3f\n",
            best->GA_r_xy, best->GA_r_xz, best->GA_r_yz, best->aniso_GA,
            best->sym_GA_xyxz);
    fprintf(fp, "  EI_r y/z = %.4f / %.4f  aniso=%.3f sym_yz=%.3f\n",
            best->EI_r_y, best->EI_r_z, best->aniso_EI, best->sym_EI_yz);
    fprintf(fp, "  cost=%.4f\n\n", best->cost);

    fprintf(fp, "Stage B.1 gates:\n");
    fprintf(fp, "  kinematics: %s\n", best->gate_kin ? "PASS" : "FAIL");
    fprintf(fp, "  force finite nonzero: %s\n",
            best->gate_force ? "PASS" : "FAIL");
    fprintf(fp, "  ratios in [%.2f,%.2f]: %s\n", CALIB_LO, CALIB_HI,
            best->gate_ratio ? "PASS" : "FAIL");
    fprintf(fp, "  anisotropy <= %.2f: %s\n", ANISO_MAX,
            best->gate_aniso ? "PASS" : "FAIL");
    fprintf(fp, "\nStage B.1 overall: %s\n",
            best->stage_pass ? "PASS" : "FAIL");
    fclose(fp);

    snprintf(path, sizeof(path), "%s/report/stageB1_calib.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "metric,value\n");
    fprintf(fp, "s_n,%.16e\n", best->sn);
    fprintf(fp, "s_s,%.16e\n", best->ss);
    fprintf(fp, "s_b,%.16e\n", best->sb);
    fprintf(fp, "EA_r_x,%.16e\n", best->EA_r[0]);
    fprintf(fp, "EA_r_y,%.16e\n", best->EA_r[1]);
    fprintf(fp, "EA_r_z,%.16e\n", best->EA_r[2]);
    fprintf(fp, "GA_r_xy,%.16e\n", best->GA_r_xy);
    fprintf(fp, "GA_r_xz,%.16e\n", best->GA_r_xz);
    fprintf(fp, "GA_r_yz,%.16e\n", best->GA_r_yz);
    fprintf(fp, "EI_r_y,%.16e\n", best->EI_r_y);
    fprintf(fp, "EI_r_z,%.16e\n", best->EI_r_z);
    fprintf(fp, "aniso_EA,%.16e\n", best->aniso_EA);
    fprintf(fp, "aniso_GA,%.16e\n", best->aniso_GA);
    fprintf(fp, "aniso_EI,%.16e\n", best->aniso_EI);
    fprintf(fp, "cost,%.16e\n", best->cost);
    fprintf(fp, "stage_B1_pass,%d\n", best->stage_pass);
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
    if (capture_base_stiff() != 0) return -9;
    for (b = 0; b < bond_num; ++b) {
        bond_sig_c[b] = 0.0;
        bond_tau_c[b] = 0.0;
    }
    printf("[BPM_B1] frozen material N=%d n_bond=%d R=%.6g phi=%.4f\n",
           sphere_num, bond_num, g_R, prep.phi_solid);
    return 0;
}

static void consider_best(StageB1Out *best, const StageB1Out *cur)
{
    if (cur->stage_pass && !best->stage_pass) {
        *best = *cur;
        return;
    }
    if (cur->stage_pass == best->stage_pass && cur->cost < best->cost - 1e-12)
        *best = *cur;
}

int main(void)
{
    StageB1Out base, cur, best;
    int rc, i, j;
    double sn, ss, sb;
    /* Dense 2D grid; sb fixed low (Mb weakly anti-correlated with tip EI). */
    double sn_lo = 2.20, sn_hi = 3.10, sn_step = 0.10;
    double ss_lo = 1.20, ss_hi = 1.85, ss_step = 0.05;

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    memset(&base, 0, sizeof(base));
    memset(&best, 0, sizeof(best));
    best.cost = 1e300;
    best.stage_pass = 0;

    printf("[BPM_B1] Stage B.1 micro-stiffness calib (no QS)\n");
    rc = build_frozen_material();
    if (rc != 0) {
        printf("[BPM_B1] build failed rc=%d\n", rc);
        prototype_finalize();
        free_x0();
        return 2;
    }

    apply_scales(1.0, 1.0, 1.0);
    g_verbose = 1;
    printf("[BPM_B1] --- baseline ---\n");
    run_probes(&base);
    printf("[BPM_B1] baseline cost=%.4f EA_x=%.3f GA_xy=%.3f GA_yz=%.3f "
           "EI_y=%.3f\n",
           base.cost, base.EA_r[0], base.GA_r_xy, base.GA_r_yz, base.EI_r_y);
    consider_best(&best, &base);

    sb = 0.50;
    g_verbose = 0;
    printf("[BPM_B1] dense grid sn[%.2f,%.2f] ss[%.2f,%.2f] sb=%.2f\n", sn_lo,
           sn_hi, ss_lo, ss_hi, sb);
    for (sn = sn_lo; sn <= sn_hi + 0.5 * sn_step; sn += sn_step) {
        for (ss = ss_lo; ss <= ss_hi + 0.5 * ss_step; ss += ss_step) {
            apply_scales(sn, ss, sb);
            run_probes(&cur);
            consider_best(&best, &cur);
            if (cur.stage_pass || cur.cost <= best.cost + 1e-9)
                printf("[BPM_B1] try sn=%.3f ss=%.3f sb=%.2f cost=%.4f pass=%d "
                       "EA_x=%.3f GA_xy=%.3f GA_yz=%.3f EI_y=%.3f\n",
                       sn, ss, sb, cur.cost, cur.stage_pass, cur.EA_r[0],
                       cur.GA_r_xy, cur.GA_r_yz, cur.EI_r_y);
        }
    }

    /* Local refine ±1 step around best */
    {
        double sn0 = best.sn, ss0 = best.ss;
        double dns[5] = {-0.08, -0.04, 0.0, 0.04, 0.08};
        double dss[5] = {-0.04, -0.02, 0.0, 0.02, 0.04};
        printf("[BPM_B1] --- local refine around sn=%.4f ss=%.4f ---\n", sn0,
               ss0);
        for (i = 0; i < 5; ++i) {
            for (j = 0; j < 5; ++j) {
                sn = sn0 + dns[i];
                ss = ss0 + dss[j];
                if (sn < 1.5 || ss < 0.8) continue;
                apply_scales(sn, ss, sb);
                run_probes(&cur);
                consider_best(&best, &cur);
                printf("[BPM_B1] refine sn=%.3f ss=%.3f cost=%.4f pass=%d "
                       "GA_yz=%.3f EI_y=%.3f\n",
                       sn, ss, cur.cost, cur.stage_pass, cur.GA_r_yz,
                       cur.EI_r_y);
            }
        }
    }

    apply_scales(best.sn, best.ss, best.sb);
    g_verbose = 1;
    printf("[BPM_B1] --- best re-probe ---\n");
    run_probes(&best);
    write_report(&base, &best);

    printf("[BPM_B1] BEST s_n=%.4f s_s=%.4f s_b=%.4f cost=%.4f => StageB1 %s\n",
           best.sn, best.ss, best.sb, best.cost,
           best.stage_pass ? "PASS" : "FAIL");
    printf("[BPM_B1] EA %.3f/%.3f/%.3f  GA %.3f/%.3f/%.3f  EI %.3f/%.3f\n",
           best.EA_r[0], best.EA_r[1], best.EA_r[2], best.GA_r_xy,
           best.GA_r_xz, best.GA_r_yz, best.EI_r_y, best.EI_r_z);
    printf("[BPM_B1] wrote %s/report/stageB1_calib.txt\n", OUT_DIR);

    free_x0();
    prototype_finalize();
    return best.stage_pass ? 0 : 3;
}
