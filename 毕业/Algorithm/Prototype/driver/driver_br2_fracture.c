/*
 * BR2 Fracture — Phase 2 Observation Pipeline
 * Definition: docs/BR2_Fracture_Definition.md (Accepted Frozen)
 *
 * Minimum delta vs BR2 Elastic:
 *   Bond Break = ON  (+ Result/BR2_F/)
 * ADR016 Motion / Contact / Reaction untouched.
 *
 * Phase-2 goal: Bond Break → bond_history → bond_break events → Result/BR2_F/
 * Not: crack path / peak load / strength calibration (Non-goal).
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include "proto_api.h"
#include "mesh_import.h"
#include "dem_boundary_completion.h"
#include "body_types.h"
#include "contact_plate.h"
#include "coupling_step.h"
#include "fem_setup.h"
#include "vtk_detail.h"
#include "rigid_display.h"
#include "br2_fracture_simulate.h"

/* Phase1 NoBC对照：默认关 BC；M4f 编译可 -DENABLE_BOUNDARY_COMPLETION=1 对齐 BR2_F */
#ifndef ENABLE_BOUNDARY_COMPLETION
#define ENABLE_BOUNDARY_COMPLETION 0
#endif
#if ENABLE_BOUNDARY_COMPLETION
#define OUT_DIR  "Result/BR2_F"
#else
#define OUT_DIR  "Result/BR2_F_NoBC"
#endif

static char g_out_dir[512];
static int g_skip_vtk = 0;

static void br2_set_out_dir(const char *dir)
{
#if ENABLE_BOUNDARY_COMPLETION
    const char *fallback = "Result/BR2_F";
#else
    const char *fallback = "Result/BR2_F_NoBC";
#endif
    const char *d = (dir && dir[0]) ? dir : fallback;
    strncpy(g_out_dir, d, sizeof(g_out_dir) - 1);
    g_out_dir[sizeof(g_out_dir) - 1] = '\0';
}

static void br2_path(char *buf, size_t n, const char *suffix)
{
    snprintf(buf, n, "%s%s", g_out_dir, suffix);
}

static FILE *br2_fopen(const char *suffix, const char *mode)
{
    char path[512];
    br2_path(path, sizeof(path), suffix);
    return fopen(path, mode);
}

#define RD          0.050
#define DIAMETER    (2.0 * RD)
#define THICKNESS   0.005
#define SPACING     0.005
#define BAND_HALF   0.0125
#define Y_CUT       (0.5 * SPACING)
#define THETA_C_DEG 25.0
#define PLATE_GAP   1.0e-4

#define DT           1.0e-8
#define MAX_STEPS    600000
#define T_RAMP       4.0e-3
#define REL_KE_TOL   1.0e-5
#define SETTLE_NEED  300
#define PRINT_EVERY  10000
#define REACT_CHECK_EVERY 5000
#define REACT_TOL          1.0e-2
#define REACT_STREAK_NEED  10
#define SAMPLE_EVERY       2000
#define VTK_EVERY          50000

/* Fracture case amp (ADR016 API unchanged): larger u so Fn can exceed Ft.
 * Pipeline-enabling only — NOT material strength calibration. */
#define U_MAX            5.0e-4
#define FT_BREAK         5.0e1   /* N; FF/PF breakable */
#define FT_STRONG        1.0e12  /* PP / immortal */

#define RESIDUAL_TOL     0.02
#define TOL_IFACE        0.25
#define PF_FORCE_TOL     1.0e-3
#define PF_ACTIVE_FLOOR  1.0e-12
#define PF_ACTIVE_RATIO_MIN 0.80
#define TX_CONT_RATIO_MIN   0.80

#define MSH_PATH "gmsh/brazilian/disk_br15.msh"

static const int FEM_SPECIMEN_IDS[2] = {1, 3};

static int *g_tet_phys = NULL;
static double *g_x0 = NULL, *g_y0 = NULL, *g_z0 = NULL;
static double *s_x0 = NULL, *s_y0 = NULL, *s_z0 = NULL;
static PlateContact *g_top = NULL, *g_bot = NULL;
static double g_E = 60.0e9, g_nu = 0.20;
static RigidDisplayMesh g_plates;
static const int PLATE_PHYS_IDS[2] = {4, 5};

static double plate_offset_by_phys(int phys_id, void *ctx)
{
    (void)ctx;
    if (phys_id == 5 && g_top) return g_top->cur_offset;
    if (phys_id == 4 && g_bot) return g_bot->cur_offset;
    return 0.0;
}

static int gen_global_spheres(double Rd, double R, double sp, double mass)
{
    int N = (int)(Rd / sp) + 2;
    int ix, iy, count = 0;
    double margin2 = (Rd - R) * (Rd - R);
    sphere_num = 0;
    for (ix = -N; ix <= N; ++ix) {
        double x = (double)ix * sp;
        for (iy = -N; iy <= N; ++iy) {
            double y = (double)iy * sp;
            if (x * x + y * y > margin2 + 1.0e-18) continue;
            if (count >= proto_cap_sphere) { sphere_num = count; return -1; }
            sphere_x[count] = x; sphere_y[count] = y; sphere_z[count] = 0.0;
            sphere_vx[count] = sphere_vy[count] = sphere_vz[count] = 0.0;
            sphere_fx[count] = sphere_fy[count] = sphere_fz[count] = 0.0;
            sphere_radius[count] = R; sphere_mass[count] = mass;
            sphere_motion_mode[count] = MOTION_UNSET;
            sphere_hostTet[count] = HOST_INVALID;
            count++;
        }
    }
    sphere_num = count;
    return 0;
}

static double disc_profile(double x, double z, void *ctx)
{
    double sign = *(double *)ctx;
    double val = RD * RD - x * x;
    (void)z;
    if (val < 0.0) val = 0.0;
    return sign * sqrt(val);
}

static void ensure_dirs(void)
{
    char cmd[2048];
    snprintf(cmd, sizeof(cmd),
             "mkdir -p \"%s/curve\" \"%s/monitor\" \"%s/vtk\" "
             "\"%s/events\" \"%s/report\" \"%s/debug\"",
             g_out_dir, g_out_dir, g_out_dir,
             g_out_dir, g_out_dir, g_out_dir);
    system(cmd);
}

void br2_fracture_stats_free(Br2FractureStats *s)
{
    if (!s) return;
    free(s->break_step);
    free(s->break_force);
    free(s->bond_active);
    memset(s, 0, sizeof(*s));
}

static void capture_fracture_stats(Br2FractureStats *st,
                                   int steps_end,
                                   int first_id,
                                   int first_step,
                                   int broken_end,
                                   int event_count)
{
    int b;
    if (!st) return;
    st->steps_end = steps_end;
    st->first_break_id = first_id;
    st->first_break_step = first_step;
    st->broken_end = broken_end;
    st->event_count = event_count;
    st->bond_num = bond_num;
    st->break_step = (int *)calloc((size_t)bond_num, sizeof(int));
    st->break_force = (double *)calloc((size_t)bond_num, sizeof(double));
    st->bond_active = (int *)calloc((size_t)bond_num, sizeof(int));
    if (!st->break_step || !st->break_force || !st->bond_active) {
        br2_fracture_stats_free(st);
        return;
    }
    for (b = 0; b < bond_num; ++b) {
        st->break_step[b] = bond_break_step[b];
        st->break_force[b] = bond_break_force[b];
        st->bond_active[b] = bond_active[b];
    }
}

static void clear_node_force(void)
{
    int i;
    for (i = 0; i < node_num; ++i)
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
}

static void set_bond_kn_all(double kn)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        bond_kn[b] = kn;
        bond_ks[b] = 0.0;
    }
}

/* Bond Break = ON: finite Ft on FF/PF; PP immortal (B4 spirit). */
static void set_bond_ft_fracture(void)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        int ma = sphere_motion_mode[a], mb = sphere_motion_mode[c];
        int is_ff = (ma == MOTION_FREE && mb == MOTION_FREE);
        int is_pf = (ma == MOTION_PROXY && mb == MOTION_FREE) ||
                    (ma == MOTION_FREE && mb == MOTION_PROXY);
        if (is_ff || is_pf)
            bond_ft[b] = FT_BREAK;
        else
            bond_ft[b] = FT_STRONG;
    }
}

static int bond_type_code(int a, int c)
{
    int ma = sphere_motion_mode[a], mb = sphere_motion_mode[c];
    if (ma == MOTION_PROXY && mb == MOTION_PROXY) return 0;
    if (ma == MOTION_FREE && mb == MOTION_FREE) return 2;
    if ((ma == MOTION_PROXY && mb == MOTION_FREE) ||
        (ma == MOTION_FREE && mb == MOTION_PROXY)) return 1;
    return -1;
}

static int count_broken_total(void)
{
    int b, n = 0;
    for (b = 0; b < bond_num; ++b)
        if (bond_active[b] == BOND_BROKEN) n++;
    return n;
}

/* Log bonds that broke at this step. Returns number of new event rows. */
static int log_new_breaks(FILE *ev, int step, double t)
{
    int b, n = 0;
    if (!ev) return 0;
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        if (bond_break_step[b] != step) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        fprintf(ev, "%d,%.8e,%d,%d\n",
                step, t, b, bond_type_code(a, c));
        n++;
    }
    if (n > 0) fflush(ev);
    return n;
}

/* --- Phase 3 Layer3 observations (observe only; no numeric gates) --- */

static int uf_find(int *p, int x)
{
    while (p[x] != x) { p[x] = p[p[x]]; x = p[x]; }
    return x;
}

static void uf_union(int *p, int *sz, int a, int b)
{
    a = uf_find(p, a); b = uf_find(p, b);
    if (a == b) return;
    if (sz[a] < sz[b]) { int t = a; a = b; b = t; }
    p[b] = a;
    sz[a] += sz[b];
}

static int largest_broken_cluster(void)
{
    int *parent = NULL, *sz = NULL, *touch = NULL;
    int s, b, maxsz = 0;
    if (sphere_num <= 0) return 0;
    parent = (int *)malloc((size_t)sphere_num * sizeof(int));
    sz = (int *)malloc((size_t)sphere_num * sizeof(int));
    touch = (int *)calloc((size_t)sphere_num, sizeof(int));
    if (!parent || !sz || !touch) {
        free(parent); free(sz); free(touch);
        return 0;
    }
    for (s = 0; s < sphere_num; ++s) { parent[s] = s; sz[s] = 1; }
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        if (bond_active[b] != BOND_BROKEN) continue;
        a = bond_sphereA[b]; c = bond_sphereB[b];
        touch[a] = touch[c] = 1;
        uf_union(parent, sz, a, c);
    }
    for (s = 0; s < sphere_num; ++s) {
        int r;
        if (!touch[s]) continue;
        r = uf_find(parent, s);
        if (sz[r] > maxsz) maxsz = sz[r];
    }
    free(parent); free(sz); free(touch);
    return maxsz;
}

static void observe_first_break(int *bid, int *bstep, double *bt,
                                double *mx, double *my, double *mz, int *btype)
{
    int b, best = -1, best_step = 0x7fffffff;
    *bid = -1; *bstep = -1; *bt = -1.0;
    *mx = *my = *mz = 0.0; *btype = -1;
    for (b = 0; b < bond_num; ++b) {
        int st;
        if (bond_active[b] != BOND_BROKEN) continue;
        st = bond_break_step[b];
        if (st < 0) continue;
        if (st < best_step) { best_step = st; best = b; }
    }
    if (best < 0) return;
    {
        int a = bond_sphereA[best], c = bond_sphereB[best];
        *bid = best;
        *bstep = best_step;
        *bt = (double)best_step * proto_dt;
        *mx = 0.5 * (sphere_x[a] + sphere_x[c]);
        *my = 0.5 * (sphere_y[a] + sphere_y[c]);
        *mz = 0.5 * (sphere_z[a] + sphere_z[c]);
        *btype = bond_type_code(a, c);
    }
}

/* Observed propagation hint: unit vector first-break mid → centroid of broken mids. */
static void observe_prop_dir(double fx, double fy, double fz,
                             double *dx, double *dy, double *dz)
{
    int b, n = 0;
    double cx = 0.0, cy = 0.0, cz = 0.0, L;
    *dx = *dy = *dz = 0.0;
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        if (bond_active[b] != BOND_BROKEN) continue;
        a = bond_sphereA[b]; c = bond_sphereB[b];
        cx += 0.5 * (sphere_x[a] + sphere_x[c]);
        cy += 0.5 * (sphere_y[a] + sphere_y[c]);
        cz += 0.5 * (sphere_z[a] + sphere_z[c]);
        n++;
    }
    if (n < 2) return;
    cx /= (double)n; cy /= (double)n; cz /= (double)n;
    *dx = cx - fx; *dy = cy - fy; *dz = cz - fz;
    L = sqrt((*dx)*(*dx) + (*dy)*(*dy) + (*dz)*(*dz));
    if (L < 1.0e-30) { *dx = *dy = *dz = 0.0; return; }
    *dx /= L; *dy /= L; *dz /= L;
}

static void damp_free_spheres(double alpha)
{
    int s;
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        sphere_fx[s] -= alpha * sphere_mass[s] * sphere_vx[s];
        sphere_fy[s] -= alpha * sphere_mass[s] * sphere_vy[s];
        sphere_fz[s] -= alpha * sphere_mass[s] * sphere_vz[s];
    }
}

static void zero_all_velocities(void)
{
    int i, s;
    for (i = 0; i < node_num; ++i)
        node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        sphere_vx[s] = sphere_vy[s] = sphere_vz[s] = 0.0;
    }
}

static double bond_pe(void)
{
    int b, a, c;
    double dx, dy, dz, L, st, pe = 0.0;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b]; c = bond_sphereB[b];
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        st = L - bond_L0[b];
        pe += 0.5 * bond_kn[b] * st * st;
    }
    return pe;
}

static double dem_ke(void)
{
    int s;
    double ke = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        ke += 0.5 * sphere_mass[s] *
              (sphere_vx[s]*sphere_vx[s] + sphere_vy[s]*sphere_vy[s] +
               sphere_vz[s]*sphere_vz[s]);
    }
    return ke;
}

static int any_nan(void)
{
    int i;
    for (i = 0; i < node_num; ++i)
        if (!isfinite(node_x[i]) || !isfinite(node_vx[i])) return 1;
    for (i = 0; i < sphere_num; ++i)
        if (!isfinite(sphere_x[i]) || !isfinite(sphere_vx[i])) return 1;
    return 0;
}

static void plates_advance(void)
{
    plate_contact_advance(g_top, proto_time);
    plate_contact_advance(g_bot, proto_time);
}

static void plates_apply_fem(void)
{
    plate_contact_apply_to_fem(g_top, NULL);
    plate_contact_apply_to_fem(g_bot, NULL);
}

static void plates_apply_dem(void)
{
    plate_contact_apply_to_dem(g_top, NULL);
    plate_contact_apply_to_dem(g_bot, NULL);
}

static void measure_gap_u(double *gap_max, double *gap_mean, int *n_pf)
{
    int b, n = 0;
    double sum = 0.0, mx = 0.0;
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        int ma = sphere_motion_mode[a], mb = sphere_motion_mode[c];
        int ip, ifr;
        double uax, uay, uaz, ubx, uby, ubz, dux, duy, duz, g;
        if (!((ma == MOTION_PROXY && mb == MOTION_FREE) ||
              (ma == MOTION_FREE && mb == MOTION_PROXY))) continue;
        ip = (ma == MOTION_PROXY) ? a : c;
        ifr = (ma == MOTION_FREE) ? a : c;
        uax = sphere_x[ip] - s_x0[ip];
        uay = sphere_y[ip] - s_y0[ip];
        uaz = sphere_z[ip] - s_z0[ip];
        ubx = sphere_x[ifr] - s_x0[ifr];
        uby = sphere_y[ifr] - s_y0[ifr];
        ubz = sphere_z[ifr] - s_z0[ifr];
        dux = uax - ubx; duy = uay - uby; duz = uaz - ubz;
        g = sqrt(dux*dux + duy*duy + duz*duz);
        if (g > mx) mx = g;
        sum += g;
        n++;
    }
    *n_pf = n;
    *gap_max = mx;
    *gap_mean = n ? sum / (double)n : 0.0;
}

/* Appendix A metrics */
static void measure_tx(double *pf_f, double *ff_f, int *n_pf_active)
{
    int b;
    *pf_f = *ff_f = 0.0;
    *n_pf_active = 0;
    for (b = 0; b < bond_num; ++b) {
        int a, c, ma, mb;
        double afn;
        int is_pf, is_ff;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b]; c = bond_sphereB[b];
        ma = sphere_motion_mode[a]; mb = sphere_motion_mode[c];
        afn = fabs(bond_fn[b]);
        is_pf = (ma == MOTION_PROXY && mb == MOTION_FREE) ||
                (ma == MOTION_FREE && mb == MOTION_PROXY);
        is_ff = (ma == MOTION_FREE && mb == MOTION_FREE);
        if (is_pf) {
            *pf_f += afn;
            if (afn > PF_ACTIVE_FLOOR) (*n_pf_active)++;
        } else if (is_ff) {
            *ff_f += afn;
        }
    }
}

/* PP/PF/FF census for bond_history.csv (elastic: broken=0). */
static void measure_bond_census(int *pp_t, int *pp_a, int *pp_b,
                                int *pf_t, int *pf_a, int *pf_b,
                                int *ff_t, int *ff_a, int *ff_b)
{
    int b;
    *pp_t = *pp_a = *pp_b = 0;
    *pf_t = *pf_a = *pf_b = 0;
    *ff_t = *ff_a = *ff_b = 0;
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        int ma = sphere_motion_mode[a], mb = sphere_motion_mode[c];
        int alive = (bond_active[b] != BOND_BROKEN); /* includes ACTIVE + INACTIVE(PP) */
        int broken = (bond_active[b] == BOND_BROKEN);
        int is_pp = (ma == MOTION_PROXY && mb == MOTION_PROXY);
        int is_ff = (ma == MOTION_FREE && mb == MOTION_FREE);
        int is_pf = (ma == MOTION_PROXY && mb == MOTION_FREE) ||
                    (ma == MOTION_FREE && mb == MOTION_PROXY);
        if (is_pp) {
            (*pp_t)++;
            if (alive) (*pp_a)++;
            if (broken) (*pp_b)++;
        } else if (is_pf) {
            (*pf_t)++;
            if (alive) (*pf_a)++;
            if (broken) (*pf_b)++;
        } else if (is_ff) {
            (*ff_t)++;
            if (alive) (*ff_a)++;
            if (broken) (*ff_b)++;
        }
    }
}

/* Local copy of BR3-B Voigt stress pattern (reference coords g_x0). */
static int build_B_tet(double x1, double y1, double z1,
                       double x2, double y2, double z2,
                       double x3, double y3, double z3,
                       double x4, double y4, double z4,
                       double B[6][12], double *Vol)
{
    double J[3][3], invJ[3][3], det;
    double bx[4], by[4], bz[4];
    int i, c0;

    J[0][0] = x2 - x1; J[0][1] = x3 - x1; J[0][2] = x4 - x1;
    J[1][0] = y2 - y1; J[1][1] = y3 - y1; J[1][2] = y4 - y1;
    J[2][0] = z2 - z1; J[2][1] = z3 - z1; J[2][2] = z4 - z1;

    det = J[0][0] * (J[1][1]*J[2][2] - J[1][2]*J[2][1])
        - J[0][1] * (J[1][0]*J[2][2] - J[1][2]*J[2][0])
        + J[0][2] * (J[1][0]*J[2][1] - J[1][1]*J[2][0]);
    if (fabs(det) < 1.0e-30) return -1;
    *Vol = fabs(det) / 6.0;

    invJ[0][0] = (J[1][1]*J[2][2] - J[1][2]*J[2][1]) / det;
    invJ[0][1] = (J[0][2]*J[2][1] - J[0][1]*J[2][2]) / det;
    invJ[0][2] = (J[0][1]*J[1][2] - J[0][2]*J[1][1]) / det;
    invJ[1][0] = (J[1][2]*J[2][0] - J[1][0]*J[2][2]) / det;
    invJ[1][1] = (J[0][0]*J[2][2] - J[0][2]*J[2][0]) / det;
    invJ[1][2] = (J[0][2]*J[1][0] - J[0][0]*J[1][2]) / det;
    invJ[2][0] = (J[1][0]*J[2][1] - J[1][1]*J[2][0]) / det;
    invJ[2][1] = (J[0][1]*J[2][0] - J[0][0]*J[2][1]) / det;
    invJ[2][2] = (J[0][0]*J[1][1] - J[0][1]*J[1][0]) / det;

    bx[0] = -(invJ[0][0]+invJ[1][0]+invJ[2][0]);
    by[0] = -(invJ[0][1]+invJ[1][1]+invJ[2][1]);
    bz[0] = -(invJ[0][2]+invJ[1][2]+invJ[2][2]);
    bx[1] = invJ[0][0]; by[1] = invJ[0][1]; bz[1] = invJ[0][2];
    bx[2] = invJ[1][0]; by[2] = invJ[1][1]; bz[2] = invJ[1][2];
    bx[3] = invJ[2][0]; by[3] = invJ[2][1]; bz[3] = invJ[2][2];

    for (i = 0; i < 6; ++i)
        for (c0 = 0; c0 < 12; ++c0) B[i][c0] = 0.0;
    for (i = 0; i < 4; ++i) {
        c0 = 3 * i;
        B[0][c0+0] = bx[i]; B[1][c0+1] = by[i]; B[2][c0+2] = bz[i];
        B[3][c0+0] = by[i]; B[3][c0+1] = bx[i];
        B[4][c0+0] = bz[i]; B[4][c0+2] = bx[i];
        B[5][c0+1] = bz[i]; B[5][c0+2] = by[i];
    }
    return 0;
}

static int tet_stress_voigt(int t, double stress[6])
{
    double B[6][12], Vol, C[6][6], ue[12], strain[6];
    int nid[4], i, j;
    double lam, mu;

    if (t < 0 || t >= tet_num) return -1;
    nid[0] = tet_node1[t]; nid[1] = tet_node2[t];
    nid[2] = tet_node3[t]; nid[3] = tet_node4[t];

    if (build_B_tet(g_x0[nid[0]], g_y0[nid[0]], g_z0[nid[0]],
                    g_x0[nid[1]], g_y0[nid[1]], g_z0[nid[1]],
                    g_x0[nid[2]], g_y0[nid[2]], g_z0[nid[2]],
                    g_x0[nid[3]], g_y0[nid[3]], g_z0[nid[3]], B, &Vol) != 0)
        return -1;

    lam = g_E * g_nu / ((1.0 + g_nu) * (1.0 - 2.0 * g_nu));
    mu = g_E / (2.0 * (1.0 + g_nu));
    for (i = 0; i < 6; ++i)
        for (j = 0; j < 6; ++j) C[i][j] = 0.0;
    C[0][0]=lam+2*mu; C[0][1]=lam; C[0][2]=lam;
    C[1][0]=lam; C[1][1]=lam+2*mu; C[1][2]=lam;
    C[2][0]=lam; C[2][1]=lam; C[2][2]=lam+2*mu;
    C[3][3]=mu; C[4][4]=mu; C[5][5]=mu;

    for (i = 0; i < 4; ++i) {
        ue[3*i+0] = node_x[nid[i]] - g_x0[nid[i]];
        ue[3*i+1] = node_y[nid[i]] - g_y0[nid[i]];
        ue[3*i+2] = node_z[nid[i]] - g_z0[nid[i]];
    }
    for (i = 0; i < 6; ++i) {
        strain[i] = 0.0;
        for (j = 0; j < 12; ++j) strain[i] += B[i][j] * ue[j];
    }
    for (i = 0; i < 6; ++i) {
        stress[i] = 0.0;
        for (j = 0; j < 6; ++j) stress[i] += C[i][j] * strain[j];
    }
    return 0;
}

/*
 * Near-center FEM band (geometric center is DEM void):
 *   |y| < Y_CUT and BAND_HALF < |x| < BAND_HALF + 2*SPACING
 */
static void sample_near_center_fem(double *sxx_mean, double *syy_mean, int *n_tet)
{
    int t, n = 0;
    double sum_xx = 0.0, sum_yy = 0.0;
    double x_lo = BAND_HALF;
    double x_hi = BAND_HALF + 2.0 * SPACING;
    for (t = 0; t < tet_num; ++t) {
        int n1 = tet_node1[t], n2 = tet_node2[t];
        int n3 = tet_node3[t], n4 = tet_node4[t];
        double cx, cy, stress[6];
        cx = 0.25 * (g_x0[n1] + g_x0[n2] + g_x0[n3] + g_x0[n4]);
        cy = 0.25 * (g_y0[n1] + g_y0[n2] + g_y0[n3] + g_y0[n4]);
        if (fabs(cy) >= Y_CUT) continue;
        if (!(fabs(cx) > x_lo && fabs(cx) < x_hi)) continue;
        if (tet_stress_voigt(t, stress) != 0) continue;
        sum_xx += stress[0];
        sum_yy += stress[1];
        n++;
    }
    *n_tet = n;
    *sxx_mean = n ? sum_xx / (double)n : 0.0;
    *syy_mean = n ? sum_yy / (double)n : 0.0;
}

/* Hondros stresses on loading diameter (x=0), finite arc half-angle alpha [rad].
 * Pref = P/(π R t α). Small-α center limit: σxx→P/(πRt), σyy→-3P/(πRt). */
static void hondros_on_diameter(double P, double y, double alpha,
                                double *sxx_a, double *syy_a)
{
    double R = RD, tck = THICKNESS;
    double eta, eta2, eta4, s2a, c2a, denom, term, at, pref;
    double lim_xx = P / (M_PI * R * tck);
    double lim_yy = -3.0 * P / (M_PI * R * tck);

    if (alpha < 1.0e-8) {
        *sxx_a = lim_xx;
        *syy_a = lim_yy;
        return;
    }
    eta = y / R;
    eta2 = eta * eta;
    eta4 = eta2 * eta2;
    if (fabs(1.0 - eta2) < 1.0e-10 || fabs(eta) > 0.999) {
        *sxx_a = lim_xx;
        *syy_a = lim_yy;
        return;
    }
    s2a = sin(2.0 * alpha);
    c2a = cos(2.0 * alpha);
    denom = 1.0 - 2.0 * eta2 * c2a + eta4;
    if (fabs(denom) < 1.0e-30) {
        *sxx_a = lim_xx;
        *syy_a = lim_yy;
        return;
    }
    term = (1.0 - eta2) * s2a / denom;
    at = atan(((1.0 + eta2) / (1.0 - eta2)) * tan(alpha));
    pref = P / (M_PI * R * tck * alpha);
    *sxx_a = pref * (term + at);
    *syy_a = -pref * (term - at);
}

/*
 * Line probe along loading axis (vary y).
 * Box-average FEM tet stress near (xq, y, zq).
 * BR2: xq sits on FEM side of DEM strip (centerline x=0 is DEM void).
 */
static void write_line_probe_csv(const char *path, double P, double alpha,
                                 double xq, double zq,
                                 double x_tol, double y_tol, double z_tol)
{
    FILE *fp;
    int i, t;
    const int n_pts = 41;
    if (!path) return;
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp,
            "distance,y_over_R,sigma_xx,sigma_yy,"
            "sigma_xx_hondros,sigma_yy_hondros,n_tet,x_probe,z_probe\n");
    for (i = 0; i < n_pts; ++i) {
        double y = -0.95 * RD + (1.90 * RD) * ((double)i / (double)(n_pts - 1));
        double sum_xx = 0.0, sum_yy = 0.0;
        double sxx_f = 0.0, syy_f = 0.0, sxx_a = 0.0, syy_a = 0.0;
        int n = 0;
        for (t = 0; t < tet_num; ++t) {
            int n1 = tet_node1[t], n2 = tet_node2[t];
            int n3 = tet_node3[t], n4 = tet_node4[t];
            double cx, cy, cz, stress[6];
            cx = 0.25 * (g_x0[n1] + g_x0[n2] + g_x0[n3] + g_x0[n4]);
            cy = 0.25 * (g_y0[n1] + g_y0[n2] + g_y0[n3] + g_y0[n4]);
            cz = 0.25 * (g_z0[n1] + g_z0[n2] + g_z0[n3] + g_z0[n4]);
            if (fabs(cx - xq) > x_tol) continue;
            if (fabs(cy - y) > y_tol) continue;
            if (fabs(cz - zq) > z_tol) continue;
            if (tet_stress_voigt(t, stress) != 0) continue;
            sum_xx += stress[0];
            sum_yy += stress[1];
            n++;
        }
        if (n > 0) {
            sxx_f = sum_xx / (double)n;
            syy_f = sum_yy / (double)n;
        }
        hondros_on_diameter(P, y, alpha, &sxx_a, &syy_a);
        fprintf(fp, "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%d,%.8e,%.8e\n",
                y, y / RD, sxx_f, syy_f, sxx_a, syy_a, n, xq, zq);
    }
    fclose(fp);
    printf("[BR2] wrote %s (line probe)\n", path);
}

static void write_stress_vtk(int step)
{
    char path[256];
    double *sxx = NULL, *syy = NULL, *sxy = NULL;
    int t;
    if (tet_num <= 0) return;
    sxx = (double *)malloc((size_t)tet_num * sizeof(double));
    syy = (double *)malloc((size_t)tet_num * sizeof(double));
    sxy = (double *)malloc((size_t)tet_num * sizeof(double));
    if (!sxx || !syy || !sxy) {
        free(sxx); free(syy); free(sxy);
        return;
    }
    for (t = 0; t < tet_num; ++t) {
        double st[6];
        if (tet_stress_voigt(t, st) != 0) {
            sxx[t] = syy[t] = sxy[t] = 0.0;
        } else {
            sxx[t] = st[0];
            syy[t] = st[1];
            sxy[t] = st[3];
        }
    }
    sprintf(path, "%s/vtk/stress_step_%06d.vtk", g_out_dir, step);
    vtk_write_fem_stress(path, sxx, syy, sxy, g_tet_phys, g_x0, g_y0, g_z0);
    free(sxx); free(syy); free(sxy);
}

static void write_vtk_snapshot(int step)
{
    char path[256];
    if (g_skip_vtk) return;
    snprintf(path, sizeof(path), "%s/vtk/Solid_step_%06d.vtk", g_out_dir, step);
    vtk_write_mesh_region(path, g_tet_phys, g_x0, g_y0, g_z0);
    write_stress_vtk(step);
    snprintf(path, sizeof(path), "%s/vtk/Particle_step_%06d.vtk", g_out_dir, step);
    vtk_write_spheres(path);
    snprintf(path, sizeof(path), "%s/vtk/Bond_step_%06d.vtk", g_out_dir, step);
    vtk_write_bonds(path);
    snprintf(path, sizeof(path), "%s/vtk/InterfaceBond_step_%06d.vtk", g_out_dir, step);
    vtk_write_bonds(path);
    snprintf(path, sizeof(path), "%s/vtk/Crack_step_%06d.vtk", g_out_dir, step);
    vtk_write_broken_bonds(path);
    if (g_plates.tet_num > 0) {
        snprintf(path, sizeof(path), "%s/vtk/Plate_step_%06d.vtk", g_out_dir, step);
        vtk_write_rigid_plates(path, &g_plates, plate_offset_by_phys, NULL);
    }
}

static void write_history_row(FILE *csv, FILE *dat, int step, double t,
                              double load, double disp,
                              double R_top, double R_bot, double residual,
                              double ke, double se, double etot,
                              double pf_f, double ff_f, int n_pf_active,
                              int bond_break, double gap_u_max,
                              int tx_ok, int pfa_ok, int bal_ok)
{
    fprintf(csv,
            "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
            "%.8e,%.8e,%.8e,%.8e,%.8e,%d,%d,%.8e,%d,%d,%d\n",
            step, t, load, disp, R_top, R_bot, residual,
            ke, se, etot, pf_f, ff_f, n_pf_active, bond_break,
            gap_u_max, tx_ok, pfa_ok, bal_ok);
    fflush(csv);
    if (dat) {
        fprintf(dat,
                "%d %.8e %.8e %.8e %.8e %.8e %.8e "
                "%.8e %.8e %.8e %.8e %.8e %d %d %.8e %d %d %d\n",
                step, t, load, disp, R_top, R_bot, residual,
                ke, se, etot, pf_f, ff_f, n_pf_active, bond_break,
                gap_u_max, tx_ok, pfa_ok, bal_ok);
        fflush(dat);
    }
}

static void write_center_stress_row(FILE *fp, int step, double t, double P,
                                    double sxx_f, double syy_f,
                                    double sxx_a, double syy_a,
                                    double err_t, double err_c,
                                    double ratio_fem, double ratio_h,
                                    double err_ratio, int n_tet)
{
    if (!fp) return;
    fprintf(fp,
            "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
            "%.8e,%.8e,%.8e,%.8e,%.8e,%d\n",
            step, t, P, sxx_f, syy_f, sxx_a, syy_a,
            err_t, err_c, ratio_fem, ratio_h, err_ratio, n_tet);
    fflush(fp);
}

static void compute_hondros_compare(double P, double sxx_f, double syy_f,
                                    double *sxx_a, double *syy_a,
                                    double *err_t, double *err_c,
                                    double *ratio_fem, double *ratio_h,
                                    double *err_ratio)
{
    const double eps = 1.0e-30;
    *sxx_a = 2.0 * P / (M_PI * DIAMETER * THICKNESS);
    *syy_a = -6.0 * P / (M_PI * DIAMETER * THICKNESS);
    *err_t = fabs(sxx_f - *sxx_a) / (fabs(*sxx_a) + eps);
    *err_c = fabs(syy_f - *syy_a) / (fabs(*syy_a) + eps);
    *ratio_h = -1.0 / 3.0;
    if (fabs(syy_f) > eps) {
        *ratio_fem = sxx_f / syy_f;
        *err_ratio = fabs(*ratio_fem - (*ratio_h)) / (1.0 / 3.0);
    } else {
        *ratio_fem = 0.0;
        *err_ratio = 0.0;
    }
}

int br2_fracture_simulate(const char *out_dir,
                          int emit_via_result,
                          int skip_vtk,
                          Br2FractureStats *stats_out)
{
    const double R = 0.5 * SPACING;
    const double rho = 2000.0;
    const double mass = rho * SPACING * SPACING * SPACING;
    const double E = 60.0e9;
    const double nu = 0.20;
    const double fem_damp = 200.0;
    const double dem_damp = 150.0;
    const double kn_bond = E * SPACING;
    const double kn_plate = E * SPACING;
    const double sign_pos = 1.0, sign_neg = -1.0;
    const double x_half = RD * sin(THETA_C_DEG * M_PI / 180.0);
    const double disp_close = U_MAX;
    const double u_span = disp_close;

    ProtoBody bodies[PROTO_MAX_BODY];
    int n_body = 0;
    PlateContact top, bottom;
    CouplingWallOps plate_ops;
    FILE *csv, *dat, *stress_fp, *ev, *rep, *fd_pu, *fd_bond, *fd_bratio;
    int i, step, steps_end = 0;
    int n_proxy = 0, n_free = 0, n_pf = 0, n_ff = 0, n_pp = 0;
    int converged = 0;
    int fail_nan = 0, fail_birth = 0, fail_conv = 0, fail_e = 0;
    int settle_streak = 0, react_streak = 0, have_prev_check = 0;
    int layer1 = 0;
    int event_count = 0, broken0 = 0, broken_end = 0;
    int fail_break = 0, fail_event = 0, fail_consist = 0, fail_census = 0;
    int pipe_ok = 0, driver_ok = 0, phase2_pass = 0;
    int layer3_complete = 0, phase3_pass = 0;
    int n_new_break = 0;
    int have_bratio = 0, have_crack = 0;
    int first_id = -1, first_step = -1, first_type = -1;
    double first_t = -1.0, first_x = 0, first_y = 0, first_z = 0;
    int cluster_max = 0;
    double pdx = 0, pdy = 0, pdz = 0;
    double broken_ratio = 0.0;
    int n_post = 0, n_tx_ok = 0, n_pfa_ok = 0, n_bal_ok = 0;
    int have_hist = 0, have_dat = 0, have_stress = 0, have_ev = 0, have_vtk = 0;
    int have_pu = 0, have_bondh = 0;
    int pp_t = 0, pp_a = 0, pp_b = 0, pf_t = 0, pf_a = 0, pf_b = 0;
    int ff_t = 0, ff_a = 0, ff_b = 0;
    double ke_fem = 0, se_fem = 0, ke_dem = 0, pe = 0, ke_tot, pe_tot, relres;
    double ke_prev = 1.0e300, max_ke_tot = 0.0;
    double R_top = 0, R_bot = 0, R_bot_prev = 0;
    double residual = 0, load = 0, disp = 0, P_load = 0;
    double gap_max = 0, gap_mean = 0;
    double pf_f = 0, ff_f = 0;
    double tx_ratio = 0, pfa_ratio = 0, bal_ratio = 0;
    int gap_n = 0, n_pf_active = 0;
    double sxx_f = 0, syy_f = 0, sxx_a = 0, syy_a = 0;
    double err_t = 0, err_c = 0, ratio_fem = 0, ratio_h = -1.0/3.0, err_ratio = 0;
    int n_stress = 0;

    g_E = E; g_nu = nu;
    br2_set_out_dir(out_dir);
    g_skip_vtk = skip_vtk;
    proto_bond_emit_via_result = emit_via_result;
    body_registry_br15(bodies, &n_body);
    ensure_dirs();

    printf("[BR2_F] Phase-2 Observation Pipeline | Bond Break=ON\n");
    printf("[BR2_F] Definition: docs/BR2_Fracture_Definition.md\n");
    printf("[BR2_F] Geometry Loaded: YES (%s)\n", MSH_PATH);
    printf("[BR2_F] Delta vs Elastic: Bond Break ON + OUT=%s + U_MAX=%.3e Ft=%.3e emit=%d\n",
           g_out_dir, U_MAX, (double)FT_BREAK, emit_via_result);
    printf("[BR2_F] Postprocess -> %s/{curve,events,vtk,report,debug}\n", g_out_dir);
    fflush(stdout);

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0) return 1;
    g_tet_phys = (int *)malloc(sizeof(int) * 32768);
    if (!g_tet_phys) { prototype_finalize(); return 1; }
    if (mesh_import_gmsh(MSH_PATH, FEM_SPECIMEN_IDS, 2, g_tet_phys) != 0) {
        prototype_finalize(); return 1;
    }
    g_x0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    if (!g_x0 || !g_y0 || !g_z0) { prototype_finalize(); return 1; }
    for (i = 0; i < node_num; ++i) {
        g_x0[i] = node_x[i]; g_y0[i] = node_y[i]; g_z0[i] = node_z[i];
    }

    proto_sphere_radius = R;
    proto_pack_spacing = SPACING;
    proto_bond_rcut = SPACING * 1.42;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * R;
    proto_sphere_mass = mass;

    if (gen_global_spheres(RD, R, SPACING, mass) != 0) { prototype_finalize(); return 1; }
    {
        int nt = 0, nb = 0;
#if ENABLE_BOUNDARY_COMPLETION
        const double skip = 1.0e-6 * R;
        if (dem_boundary_complete(disc_profile, (void *)&sign_pos, -1, -x_half, x_half,
                                  0.5 * SPACING, R, mass, skip, &nt) != 0
            || dem_boundary_complete(disc_profile, (void *)&sign_neg, +1, -x_half, x_half,
                                     0.5 * SPACING, R, mass, skip, &nb) != 0) {
            prototype_finalize(); return 1;
        }
        printf("[BR2] spheres=%d BC top+%d bot+%d\n", sphere_num, nt, nb);
#else
        (void)x_half; (void)sign_pos; (void)sign_neg;
        printf("[BR2_F_NoBC] spheres=%d Boundary Completion OFF "
               "(module retained; ENABLE_BOUNDARY_COMPLETION=0)\n",
               sphere_num);
#endif
    }
    if (sphere_find_host_tet() != 0) { prototype_finalize(); return 1; }
    sphere_classify();
    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) { prototype_finalize(); return 1; }
    set_bond_kn_all(kn_bond);
    set_bond_ft_fracture();
    broken0 = count_broken_total();
    printf("[BR2_F] Bond Break ON: Ft_FF/PF=%.3e Ft_PP=STRONG broken0=%d\n",
           (double)FT_BREAK, broken0);

    s_x0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    s_y0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    s_z0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!s_x0 || !s_y0 || !s_z0) { prototype_finalize(); return 1; }
    for (i = 0; i < sphere_num; ++i) {
        s_x0[i] = sphere_x[i]; s_y0[i] = sphere_y[i]; s_z0[i] = sphere_z[i];
        if (sphere_motion_mode[i] == MOTION_PROXY) n_proxy++;
        else if (sphere_motion_mode[i] == MOTION_FREE) n_free++;
    }
    for (i = 0; i < bond_num; ++i) {
        int a = bond_sphereA[i], c = bond_sphereB[i];
        int ma = sphere_motion_mode[a], mb = sphere_motion_mode[c];
        if (ma == MOTION_PROXY && mb == MOTION_PROXY) n_pp++;
        else if (ma == MOTION_FREE && mb == MOTION_FREE) n_ff++;
        else if ((ma == MOTION_PROXY && mb == MOTION_FREE) ||
                 (ma == MOTION_FREE && mb == MOTION_PROXY)) n_pf++;
    }
    printf("[BR2] proxy=%d free=%d bonds=%d PP=%d PF=%d FF=%d\n",
           n_proxy, n_free, bond_num, n_pp, n_pf, n_ff);

    memset(&top, 0, sizeof(top));
    top.name = bodies[1].name; top.body_id = bodies[1].id;
    top.normal_sign = -1; top.face_y0 = RD + PLATE_GAP;
    top.kn = kn_plate; top.x_lo = -RD; top.x_hi = RD; top.gap_tol = 0.0;
    plate_contact_set_ramp(&top, -disp_close, T_RAMP);

    memset(&bottom, 0, sizeof(bottom));
    bottom.name = bodies[2].name; bottom.body_id = bodies[2].id;
    bottom.normal_sign = 1; bottom.face_y0 = -(RD + PLATE_GAP);
    bottom.kn = kn_plate; bottom.x_lo = -RD; bottom.x_hi = RD; bottom.gap_tol = 0.0;
    plate_contact_set_ramp(&bottom, +disp_close, T_RAMP);

    plate_contact_reset(&top);
    plate_contact_reset(&bottom);
    /* reset clears offsets only; re-install motion law */
    plate_contact_set_ramp(&top, -disp_close, T_RAMP);
    plate_contact_set_ramp(&bottom, +disp_close, T_RAMP);
    g_top = &top; g_bot = &bottom;

    rigid_display_clear(&g_plates);
    if (mesh_import_rigid_display(MSH_PATH, PLATE_PHYS_IDS, 2, &g_plates) != 0) {
        printf("[BR2] WARN: plate display mesh not loaded (VTK Plate_* skipped)\n");
        rigid_display_clear(&g_plates);
    }

    top.gap_tol = bottom.gap_tol = 2.0 * SPACING;
    plate_contact_advance(&top, 0.0);
    plate_contact_advance(&bottom, 0.0);
    plate_contact_apply_to_fem(&top, NULL);
    plate_contact_apply_to_dem(&top, NULL);
    plate_contact_apply_to_fem(&bottom, NULL);
    plate_contact_apply_to_dem(&bottom, NULL);
    printf("[BR2] GeomProbe Top FEM=%d DEM=%d | Bot FEM=%d DEM=%d\n",
           top.contacts_fem, top.contacts_dem, bottom.contacts_fem, bottom.contacts_dem);
    clear_node_force();
    for (i = 0; i < sphere_num; ++i)
        sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;
    top.gap_tol = bottom.gap_tol = 0.0;

    fem_set_material(E, nu, rho);
    fem_set_damping(fem_damp);
    if (fem_setup_from_current_mesh() != 0) { prototype_finalize(); return 1; }

    proto_dt = DT;
    proto_time = 0.0;
    coupling_set_time_mode(COUPLING_TIME_LAG);
    plate_ops.advance = plates_advance;
    plate_ops.apply_fem = plates_apply_fem;
    plate_ops.apply_dem = plates_apply_dem;

    csv = br2_fopen("/curve/history.csv", "w");
    dat = br2_fopen("/curve/prototype_history.dat", "w");
    fd_pu = br2_fopen("/curve/force_displacement.csv", "w");
    fd_bond = br2_fopen("/curve/bond_history.csv", "w");
    fd_bratio = br2_fopen("/curve/broken_ratio.csv", "w");
    stress_fp = br2_fopen("/monitor/CenterStress.csv", "w");
    ev = br2_fopen("/events/bond_break.csv", "w");
    if (!csv) { prototype_finalize(); return 1; }
    have_hist = 1;
    if (dat) {
        have_dat = 1;
        fprintf(dat, "# step time load disp reaction_top reaction_bottom residual "
                "KE SE TotalEnergy PF_force FF_force PF_active bond_break "
                "gap_u_max tx_ok pfa_ok bal_ok\n");
    }
    fprintf(csv,
            "step,time,load,disp,reaction_top,reaction_bottom,residual,"
            "KE,SE,TotalEnergy,PF_force,FF_force,PF_active,bond_break,"
            "gap_u_max,tx_ok,pfa_ok,bal_ok\n");
    if (fd_pu) {
        have_pu = 1;
        fprintf(fd_pu,
                "step,time,disp,load,reaction_top,reaction_bottom,residual\n");
    }
    if (fd_bond) {
        have_bondh = 1;
        fprintf(fd_bond,
                "step,time,"
                "PP_total,PP_alive,PP_broken,"
                "PF_total,PF_alive,PF_broken,"
                "FF_total,FF_alive,FF_broken\n");
    }
    if (fd_bratio) {
        have_bratio = 1;
        fprintf(fd_bratio,
                "step,time,broken_total,bond_total,broken_ratio,"
                "PP_broken,PF_broken,FF_broken\n");
    }
    if (stress_fp) {
        have_stress = 1;
        fprintf(stress_fp,
                "step,time,P,sxx_fem,syy_fem,sxx_hondros,syy_hondros,"
                "err_t,err_c,ratio_fem,ratio_hondros,err_ratio,n_tet\n");
    }
    if (ev) {
        have_ev = 1;
        fprintf(ev, "step,time,bond_id,bond_type\n");
        /* keep open for Phase-2 event logging */
    }

    write_vtk_snapshot(0);
    have_vtk = 1;

    for (step = 0; step <= MAX_STEPS; ++step) {
        int tx_ok = 0, pfa_ok = 0, bal_ok = 0;
        steps_end = step;
        coupling_step(&plate_ops, damp_free_spheres, dem_damp);
        n_new_break = bond_check_break(step);
        if (n_new_break < 0) n_new_break = 0;
        event_count += log_new_breaks(ev, step, proto_time);

        R_top = plate_contact_reaction_total(&top);
        R_bot = plate_contact_reaction_total(&bottom);
        {
            double den = R_top > R_bot ? R_top : R_bot;
            residual = (den < 1.0e-12) ? 0.0 : fabs(R_top - R_bot) / den;
        }
        load = plate_contact_load_avg(&top, &bottom);
        disp = fabs(top.cur_offset) + fabs(bottom.cur_offset);
        P_load = load;

        if (any_nan()) { fail_nan = 1; break; }

        fem_compute_energies(&ke_fem, &se_fem);
        ke_dem = dem_ke();
        pe = bond_pe();
        ke_tot = ke_fem + ke_dem;
        pe_tot = se_fem + pe;
        relres = ke_tot / (pe_tot + 1.0e-30);
        if (ke_tot > max_ke_tot) max_ke_tot = ke_tot;

        if (ke_tot > 1.0e2 && ke_tot > 1.0e3 * (pe_tot + 1.0e-30)) {
            fail_birth = 1;
            printf("[BR2_F] ENERGY_BIRTH step=%d\n", step);
            break;
        }

        if (proto_time >= T_RAMP) {
            if (ke_tot < ke_prev) zero_all_velocities();
            if (relres < REL_KE_TOL) settle_streak++;
            else settle_streak = 0;
        }
        ke_prev = ke_tot;

        if (step % SAMPLE_EVERY == 0 || step == 0) {
            measure_gap_u(&gap_max, &gap_mean, &gap_n);
            measure_tx(&pf_f, &ff_f, &n_pf_active);
            tx_ok = (pf_f > PF_FORCE_TOL && ff_f > 0.0) ? 1 : 0;
            pfa_ok = (n_pf_active > 0) ? 1 : 0;
            bal_ok = (residual < RESIDUAL_TOL) ? 1 : 0;

            if (proto_time >= T_RAMP) {
                n_post++;
                if (tx_ok) n_tx_ok++;
                if (pfa_ok) n_pfa_ok++;
                if (bal_ok) n_bal_ok++;
            }

            write_history_row(csv, dat, step, proto_time, load, disp,
                              R_top, R_bot, residual, ke_tot, pe_tot,
                              ke_tot + pe_tot, pf_f, ff_f, n_pf_active,
                              count_broken_total(), gap_max, tx_ok, pfa_ok, bal_ok);

            if (fd_pu) {
                fprintf(fd_pu, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                        step, proto_time, disp, load, R_top, R_bot, residual);
                fflush(fd_pu);
            }
            measure_bond_census(&pp_t, &pp_a, &pp_b, &pf_t, &pf_a, &pf_b,
                                &ff_t, &ff_a, &ff_b);
            if (fd_bond) {
                fprintf(fd_bond,
                        "%d,%.8e,%d,%d,%d,%d,%d,%d,%d,%d,%d\n",
                        step, proto_time,
                        pp_t, pp_a, pp_b, pf_t, pf_a, pf_b, ff_t, ff_a, ff_b);
                fflush(fd_bond);
            }
            if (fd_bratio) {
                int bt = pp_t + pf_t + ff_t;
                int bb = pp_b + pf_b + ff_b;
                double br = bt > 0 ? (double)bb / (double)bt : 0.0;
                fprintf(fd_bratio, "%d,%.8e,%d,%d,%.8e,%d,%d,%d\n",
                        step, proto_time, bb, bt, br, pp_b, pf_b, ff_b);
                fflush(fd_bratio);
            }

            sample_near_center_fem(&sxx_f, &syy_f, &n_stress);
            compute_hondros_compare(P_load, sxx_f, syy_f,
                                    &sxx_a, &syy_a, &err_t, &err_c,
                                    &ratio_fem, &ratio_h, &err_ratio);
            write_center_stress_row(stress_fp, step, proto_time, P_load,
                                    sxx_f, syy_f, sxx_a, syy_a,
                                    err_t, err_c, ratio_fem, ratio_h,
                                    err_ratio, n_stress);
        }

        if (step > 0 && step % VTK_EVERY == 0) {
            write_vtk_snapshot(step);
            have_vtk = 1;
        }

        if (step % PRINT_EVERY == 0) {
            printf("[BR2_F] step=%d t=%.3e R=%.3e/%.3e broken=%d events=%d\n",
                   step, proto_time, R_top, R_bot, count_broken_total(), event_count);
            fflush(stdout);
        }

        if (proto_time >= T_RAMP && step % REACT_CHECK_EVERY == 0) {
            if (have_prev_check) {
                double denom = fabs(R_bot_prev) + 1.0e-12;
                if (fabs(R_bot - R_bot_prev) / denom < REACT_TOL) react_streak++;
                else react_streak = 0;
            }
            R_bot_prev = R_bot;
            have_prev_check = 1;
        }

        if (proto_time >= T_RAMP && settle_streak >= SETTLE_NEED &&
            react_streak >= REACT_STREAK_NEED) {
            converged = 1;
            printf("[BR2_F] converged step=%d t=%.4e\n", step, proto_time);
            break;
        }
        proto_time += proto_dt;
    }
    fclose(csv);
    if (dat) fclose(dat);
    if (fd_pu) fclose(fd_pu);
    if (fd_bond) fclose(fd_bond);
    if (fd_bratio) fclose(fd_bratio);
    if (stress_fp) fclose(stress_fp);
    if (ev) fclose(ev);

    /* Final snapshot */
    measure_gap_u(&gap_max, &gap_mean, &gap_n);
    measure_tx(&pf_f, &ff_f, &n_pf_active);
    R_top = plate_contact_reaction_total(&top);
    R_bot = plate_contact_reaction_total(&bottom);
    load = plate_contact_load_avg(&top, &bottom);
    disp = fabs(top.cur_offset) + fabs(bottom.cur_offset);
    P_load = load;
    {
        double den = R_top > R_bot ? R_top : R_bot;
        residual = (den < 1.0e-12) ? 0.0 : fabs(R_top - R_bot) / den;
    }
    measure_bond_census(&pp_t, &pp_a, &pp_b, &pf_t, &pf_a, &pf_b,
                        &ff_t, &ff_a, &ff_b);
    broken_end = count_broken_total();

    write_vtk_snapshot(steps_end);
    have_crack = 1;

    if (!converged && !fail_nan && !fail_birth) fail_conv = 1;
    if (!isfinite(ke_fem) || !isfinite(se_fem) || !isfinite(pe) ||
        ke_fem < 0.0 || se_fem < 0.0 || pe < 0.0) fail_e = 1;

    /* Phase-2 Observation Pipeline gates (Frozen; retain) */
    if (broken_end <= broken0) fail_break = 1;
    if (event_count <= 0) fail_event = 1;
    if (event_count != (broken_end - broken0)) fail_consist = 1;
    if (pp_a + pp_b != pp_t || pf_a + pf_b != pf_t || ff_a + ff_b != ff_t)
        fail_census = 1;

    driver_ok = (!fail_nan && !fail_birth && !fail_e && have_bondh && have_ev) ? 1 : 0;
    pipe_ok = (!fail_break && !fail_event && !fail_consist && !fail_census) ? 1 : 0;
    phase2_pass = (driver_ok && pipe_ok) ? 1 : 0;
    layer1 = (!fail_nan && !fail_birth && !fail_e) ? 1 : 0;

    /* Phase-3 Layer3 observations (no numeric gates) */
    observe_first_break(&first_id, &first_step, &first_t,
                        &first_x, &first_y, &first_z, &first_type);
    cluster_max = largest_broken_cluster();
    if (first_id >= 0)
        observe_prop_dir(first_x, first_y, first_z, &pdx, &pdy, &pdz);
    {
        int bt = pp_t + pf_t + ff_t;
        int bb = pp_b + pf_b + ff_b;
        broken_ratio = bt > 0 ? (double)bb / (double)bt : 0.0;
    }
    {
        FILE *lo = br2_fopen("/monitor/layer3_observations.csv", "w");
        if (lo) {
            fprintf(lo,
                    "first_break_id,first_break_step,first_break_time,"
                    "first_break_x,first_break_y,first_break_z,first_break_type,"
                    "broken_end,broken_ratio,largest_broken_cluster,"
                    "prop_dx,prop_dy,prop_dz\n");
            fprintf(lo,
                    "%d,%d,%.8e,%.8e,%.8e,%.8e,%d,%d,%.8e,%d,%.8e,%.8e,%.8e\n",
                    first_id, first_step, first_t,
                    first_x, first_y, first_z, first_type,
                    broken_end, broken_ratio, cluster_max, pdx, pdy, pdz);
            fclose(lo);
        }
    }

    /* Layer3 Observation Complete: viz + trackable evolution + narrative support */
    layer3_complete = (phase2_pass && have_crack && have_bratio &&
                       have_pu && first_id >= 0 && broken_end > 0) ? 1 : 0;
    phase3_pass = layer3_complete;

    rep = br2_fopen("/report/BR2_F_Report.md", "w");
    if (rep) {
        fprintf(rep, "# BR2 Fracture Report — Phase 3 Physical Observation\n\n");
        fprintf(rep, "**Definition:** `docs/BR2_Fracture_Definition.md`\n");
        fprintf(rep, "**Verdict class:** Layer3 Observation Complete "
                "(not Fracture Validation PASS)\n\n");

        fprintf(rep, "## Phase status\n\n");
        fprintf(rep, "| Phase | Role | Status |\n|-------|------|--------|\n");
        fprintf(rep, "| 1 | Definition | Frozen |\n");
        fprintf(rep, "| 2 | Observation Pipeline | %s (Frozen) |\n",
                phase2_pass ? "PASS" : "FAIL");
        fprintf(rep, "| 3 | Physical Observation & Visualization | %s |\n\n",
                phase3_pass ? "COMPLETE" : "INCOMPLETE");

        fprintf(rep, "```text\n");
        fprintf(rep, "U_MAX=%.3e Ft=%.3e  (temporary verification; not calibration)\n",
                U_MAX, (double)FT_BREAK);
        fprintf(rep, "ADR016 untouched | event_count==Δbroken retained\n");
        fprintf(rep, "```\n\n");

        fprintf(rep, "## Phase-2 Gates (Frozen)\n\n");
        fprintf(rep, "| Gate | Value | Result |\n|------|------:|--------|\n");
        fprintf(rep, "| Driver OK | — | %s |\n", driver_ok ? "PASS" : "FAIL");
        fprintf(rep, "| Break activity | %d → %d | %s |\n",
                broken0, broken_end, fail_break ? "FAIL" : "PASS");
        fprintf(rep, "| Event exists | %d | %s |\n",
                event_count, fail_event ? "FAIL" : "PASS");
        fprintf(rep, "| event_count == Δbroken | %d vs %d | %s |\n",
                event_count, broken_end - broken0, fail_consist ? "FAIL" : "PASS");
        fprintf(rep, "| Census | PP %d+%d=%d; PF %d+%d=%d; FF %d+%d=%d | %s |\n\n",
                pp_a, pp_b, pp_t, pf_a, pf_b, pf_t, ff_a, ff_b, ff_t,
                fail_census ? "FAIL" : "PASS");

        fprintf(rep, "## Expected Physical Narrative（Informative — Observed）\n\n");
        fprintf(rep, "```text\n");
        fprintf(rep, "Elastic loading\n");
        fprintf(rep, "        |  Observe: P–u rises; Broken Ratio flat\n");
        fprintf(rep, "        v\n");
        fprintf(rep, "First bond break observed");
        if (first_id >= 0)
            fprintf(rep, "  (id=%d step=%d t=%.3e at (%.3e,%.3e,%.3e))\n",
                    first_id, first_step, first_t, first_x, first_y, first_z);
        else
            fprintf(rep, "  (not observed)\n");
        fprintf(rep, "        |\n");
        fprintf(rep, "        v\n");
        fprintf(rep, "Broken Ratio begins to increase  (final=%.4f)\n", broken_ratio);
        fprintf(rep, "        |\n");
        fprintf(rep, "        v\n");
        fprintf(rep, "Discrete crack becomes visually identifiable\n");
        fprintf(rep, "        |  Observe: Crack_step_*.vtk broken-bond PolyData\n");
        fprintf(rep, "        v\n");
        fprintf(rep, "Crack propagates through additional bond failures\n");
        fprintf(rep, "        |  Observe: cluster_max=%d  prop≈(%.3f,%.3f,%.3f)\n",
                cluster_max, pdx, pdy, pdz);
        fprintf(rep, "        v\n");
        fprintf(rep, "Post-peak response (if observed in force_displacement.csv)\n");
        fprintf(rep, "```\n\n");
        fprintf(rep, "All steps are **Observed / May**; none are Must / PASS gates.\n\n");

        fprintf(rep, "## Layer3 Observations（no numeric gates）\n\n");
        fprintf(rep, "| Observation | Value |\n|-------------|------:|\n");
        fprintf(rep, "| First Break Time | %.8e |\n", first_t);
        fprintf(rep, "| First Break Step | %d |\n", first_step);
        fprintf(rep, "| First Break Location (x,y,z) | %.6e, %.6e, %.6e |\n",
                first_x, first_y, first_z);
        fprintf(rep, "| First Break BondType | %d |\n", first_type);
        fprintf(rep, "| Broken Ratio (final) | %.6e |\n", broken_ratio);
        fprintf(rep, "| Largest Connected Broken Cluster | %d |\n", cluster_max);
        fprintf(rep, "| Crack Propagation Direction (unit) | %.4f, %.4f, %.4f |\n",
                pdx, pdy, pdz);
        fprintf(rep, "| Crack VTK | YES (broken-bond PolyData) |\n\n");
        fprintf(rep, "CSV: `monitor/layer3_observations.csv`\n\n");

        fprintf(rep, "## Planned Figures（ObservationSpec closure）\n\n");
        fprintf(rep, "| Figure | Source |\n|--------|--------|\n");
        fprintf(rep, "| Fig. A Force–Displacement | `curve/force_displacement.csv` |\n");
        fprintf(rep, "| Fig. B Broken Ratio | `curve/broken_ratio.csv` |\n");
        fprintf(rep, "| Fig. C Crack VTK | `vtk/Crack_step_*.vtk` |\n");
        fprintf(rep, "| Fig. D First Break Timeline (optional) | `events/bond_break.csv` |\n\n");

        fprintf(rep, "## Exports\n\n");
        fprintf(rep, "| Channel | Present |\n|---------|:-------:|\n");
        fprintf(rep, "| bond_history.csv | %s |\n", have_bondh ? "YES" : "NO");
        fprintf(rep, "| broken_ratio.csv | %s |\n", have_bratio ? "YES" : "NO");
        fprintf(rep, "| events/bond_break.csv | %s |\n", have_ev ? "YES" : "NO");
        fprintf(rep, "| force_displacement.csv | %s |\n", have_pu ? "YES" : "NO");
        fprintf(rep, "| Crack_step_*.vtk (broken PolyData) | %s |\n",
                have_crack ? "YES" : "NO");
        fprintf(rep, "| layer3_observations.csv | YES |\n\n");

        fprintf(rep, "## Case amplitude note\n\n");
        fprintf(rep, "**Temporary verification parameters. Not used for material calibration.**\n\n");

        fprintf(rep, "**Layer3 Observation Complete: %s**\n",
                phase3_pass ? "YES" : "NO");
        fprintf(rep, "\nPeak load / crack angle / experiment match remain "
                "out of Phase-3 hard gates.\n");
        fclose(rep);
    }

    {
        FILE *t = br2_fopen("/report/report.txt", "w");
        if (t) {
            fprintf(t, "BR2_F Phase2=%s Phase3_Layer3=%s\n",
                    phase2_pass ? "PASS" : "FAIL",
                    phase3_pass ? "COMPLETE" : "INCOMPLETE");
            fprintf(t, "broken=%d→%d events=%d delta=%d cluster=%d\n",
                    broken0, broken_end, event_count, broken_end - broken0,
                    cluster_max);
            fprintf(t, "first_break id=%d step=%d t=%.6e\n",
                    first_id, first_step, first_t);
            fclose(t);
        }
    }

    printf("[BR2_F] Phase2=%s Layer3=%s | broken=%d→%d events=%d "
           "cluster=%d first=%d@%d\n",
           phase2_pass ? "PASS" : "FAIL",
           phase3_pass ? "COMPLETE" : "INCOMPLETE",
           broken0, broken_end, event_count, cluster_max,
           first_id, first_step);

    capture_fracture_stats(stats_out, steps_end, first_id, first_step,
                           broken_end, event_count);

    free(g_tet_phys); free(g_x0); free(g_y0); free(g_z0);
    free(s_x0); free(s_y0); free(s_z0);
    rigid_display_clear(&g_plates);
    prototype_finalize();
    return (phase2_pass && phase3_pass) ? 0 : 1;
}

#ifndef BR2_F_NO_MAIN
int main(void)
{
    return br2_fracture_simulate(NULL, 0, 0, NULL);
}
#endif
