/*
 * BR2 Target — Architecture Freeze v1.1 Vertical Slice (VS-1)
 * Parallel to driver_br2_elastic.c; uses Target Contact Path:
 *   Boundary -> Interaction Result -> Assembly -> sphere_f
 * Legacy contact_plate.c is NOT modified; plate motion still via PlateContact.
 * Output: Result/BR2_Target/ (does not overwrite Result/BR2)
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
#include "boundary_representation.h"
#include "boundary_builder.h"
#include "interaction_result.h"
#include "interaction_generate.h"
#include "interaction_assembly.h"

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

#define RESIDUAL_TOL     0.02
#define TOL_IFACE        0.25
#define PF_FORCE_TOL     1.0e-3
#define PF_ACTIVE_FLOOR  1.0e-12
#define PF_ACTIVE_RATIO_MIN 0.80
#define TX_CONT_RATIO_MIN   0.80

#define MSH_PATH "gmsh/brazilian/disk_br15.msh"
/* VS-1.1 compare switches: exactly one path enabled. */
#ifndef TARGET_CONTACT_ENABLE
#define TARGET_CONTACT_ENABLE 1
#endif
#ifndef LEGACY_REFERENCE_ENABLE
#define LEGACY_REFERENCE_ENABLE 0
#endif
#if ((TARGET_CONTACT_ENABLE + LEGACY_REFERENCE_ENABLE) != 1)
#error "Exactly one of TARGET_CONTACT_ENABLE or LEGACY_REFERENCE_ENABLE must be 1."
#endif
#if TARGET_CONTACT_ENABLE
#if defined(ROUND22_MA_MITIGATION)
#define ROUND21_CANDIDATE_B 1
#define ROUND21_CANDIDATE_B_PHYSICAL 1
#define RUN_MODE_NAME "CAND_B_MA"
#define OUT_DIR  "Result/BR2_Candidate_B_Mitigation_MA"
#define CAND_B_REP_RADIUS (0.25 * SPACING) /* α=0.5 * R0; First Probe */
#elif defined(ROUND22_MB_MITIGATION)
#define ROUND21_CANDIDATE_B 1
#define ROUND21_CANDIDATE_B_PHYSICAL 1
#define RUN_MODE_NAME "CAND_B_MB"
#define OUT_DIR  "Result/BR2_Candidate_B_Mitigation_MB"
#define CAND_B_REP_RADIUS (0.5 * SPACING)
#elif defined(ROUND21_CANDIDATE_B_PHYSICAL)
#define ROUND21_CANDIDATE_B 1
#define RUN_MODE_NAME "CAND_B_PHYS"
#define OUT_DIR  "Result/BR2_Candidate_B_Physical"
#define CAND_B_REP_RADIUS (0.5 * SPACING)
#elif defined(ROUND21_CANDIDATE_B_PROBE)
#define ROUND21_CANDIDATE_B 1
#define RUN_MODE_NAME "CAND_B"
#define OUT_DIR  "Result/BR2_Candidate_B_Probe"
#define CAND_B_REP_RADIUS (0.5 * SPACING)
#else
#define RUN_MODE_NAME "TARGET"
#define OUT_DIR  "Result/BR2_Target_Compare/Target"
#endif
#else
#define RUN_MODE_NAME "LEGACY"
#define OUT_DIR  "Result/BR2_Target_Compare/Legacy"
#endif

#ifndef CAND_B_REP_RADIUS
#define CAND_B_REP_RADIUS (0.5 * SPACING)
#endif

/* Keep NoBC in VS-1.1: diagnose chain without BC assist. */
#undef ENABLE_BOUNDARY_COMPLETION
#define ENABLE_BOUNDARY_COMPLETION 0

static const int FEM_SPECIMEN_IDS[2] = {1, 3};

static int *g_tet_phys = NULL;
static double *g_x0 = NULL, *g_y0 = NULL, *g_z0 = NULL;
static double *s_x0 = NULL, *s_y0 = NULL, *s_z0 = NULL;
static PlateContact *g_top = NULL, *g_bot = NULL;
static BoundaryRepresentation g_bnd_rep;
static InteractionResult g_ir;
static InteractionGenerateStats g_gen_stats;
static InteractionAssemblyStats g_asm_stats;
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
#ifdef _WIN32
    system("if not exist Result mkdir Result");
#ifdef ROUND22_MA_MITIGATION
    system("if not exist Result\\BR2_Candidate_B_Mitigation_MA mkdir Result\\BR2_Candidate_B_Mitigation_MA");
    system("if not exist Result\\BR2_Candidate_B_Mitigation_MA\\curve mkdir Result\\BR2_Candidate_B_Mitigation_MA\\curve");
    system("if not exist Result\\BR2_Candidate_B_Mitigation_MA\\monitor mkdir Result\\BR2_Candidate_B_Mitigation_MA\\monitor");
    system("if not exist Result\\BR2_Candidate_B_Mitigation_MA\\vtk mkdir Result\\BR2_Candidate_B_Mitigation_MA\\vtk");
    system("if not exist Result\\BR2_Candidate_B_Mitigation_MA\\events mkdir Result\\BR2_Candidate_B_Mitigation_MA\\events");
    system("if not exist Result\\BR2_Candidate_B_Mitigation_MA\\report mkdir Result\\BR2_Candidate_B_Mitigation_MA\\report");
    system("if not exist Result\\BR2_Candidate_B_Mitigation_MA\\debug mkdir Result\\BR2_Candidate_B_Mitigation_MA\\debug");
#elif defined(ROUND22_MB_MITIGATION)
    system("if not exist Result\\BR2_Candidate_B_Mitigation_MB mkdir Result\\BR2_Candidate_B_Mitigation_MB");
    system("if not exist Result\\BR2_Candidate_B_Mitigation_MB\\curve mkdir Result\\BR2_Candidate_B_Mitigation_MB\\curve");
    system("if not exist Result\\BR2_Candidate_B_Mitigation_MB\\monitor mkdir Result\\BR2_Candidate_B_Mitigation_MB\\monitor");
    system("if not exist Result\\BR2_Candidate_B_Mitigation_MB\\vtk mkdir Result\\BR2_Candidate_B_Mitigation_MB\\vtk");
    system("if not exist Result\\BR2_Candidate_B_Mitigation_MB\\events mkdir Result\\BR2_Candidate_B_Mitigation_MB\\events");
    system("if not exist Result\\BR2_Candidate_B_Mitigation_MB\\report mkdir Result\\BR2_Candidate_B_Mitigation_MB\\report");
    system("if not exist Result\\BR2_Candidate_B_Mitigation_MB\\debug mkdir Result\\BR2_Candidate_B_Mitigation_MB\\debug");
#elif defined(ROUND21_CANDIDATE_B_PHYSICAL)
    system("if not exist Result\\BR2_Candidate_B_Physical mkdir Result\\BR2_Candidate_B_Physical");
    system("if not exist Result\\BR2_Candidate_B_Physical\\curve mkdir Result\\BR2_Candidate_B_Physical\\curve");
    system("if not exist Result\\BR2_Candidate_B_Physical\\monitor mkdir Result\\BR2_Candidate_B_Physical\\monitor");
    system("if not exist Result\\BR2_Candidate_B_Physical\\vtk mkdir Result\\BR2_Candidate_B_Physical\\vtk");
    system("if not exist Result\\BR2_Candidate_B_Physical\\events mkdir Result\\BR2_Candidate_B_Physical\\events");
    system("if not exist Result\\BR2_Candidate_B_Physical\\report mkdir Result\\BR2_Candidate_B_Physical\\report");
    system("if not exist Result\\BR2_Candidate_B_Physical\\debug mkdir Result\\BR2_Candidate_B_Physical\\debug");
#elif defined(ROUND21_CANDIDATE_B_PROBE)
    system("if not exist Result\\BR2_Candidate_B_Probe mkdir Result\\BR2_Candidate_B_Probe");
    system("if not exist Result\\BR2_Candidate_B_Probe\\curve mkdir Result\\BR2_Candidate_B_Probe\\curve");
    system("if not exist Result\\BR2_Candidate_B_Probe\\monitor mkdir Result\\BR2_Candidate_B_Probe\\monitor");
    system("if not exist Result\\BR2_Candidate_B_Probe\\vtk mkdir Result\\BR2_Candidate_B_Probe\\vtk");
    system("if not exist Result\\BR2_Candidate_B_Probe\\events mkdir Result\\BR2_Candidate_B_Probe\\events");
    system("if not exist Result\\BR2_Candidate_B_Probe\\report mkdir Result\\BR2_Candidate_B_Probe\\report");
    system("if not exist Result\\BR2_Candidate_B_Probe\\debug mkdir Result\\BR2_Candidate_B_Probe\\debug");
#else
    system("if not exist Result\\BR2_Target_Compare mkdir Result\\BR2_Target_Compare");
#if TARGET_CONTACT_ENABLE
    system("if not exist Result\\BR2_Target_Compare\\Target mkdir Result\\BR2_Target_Compare\\Target");
    system("if not exist Result\\BR2_Target_Compare\\Target\\curve mkdir Result\\BR2_Target_Compare\\Target\\curve");
    system("if not exist Result\\BR2_Target_Compare\\Target\\monitor mkdir Result\\BR2_Target_Compare\\Target\\monitor");
    system("if not exist Result\\BR2_Target_Compare\\Target\\vtk mkdir Result\\BR2_Target_Compare\\Target\\vtk");
    system("if not exist Result\\BR2_Target_Compare\\Target\\events mkdir Result\\BR2_Target_Compare\\Target\\events");
    system("if not exist Result\\BR2_Target_Compare\\Target\\report mkdir Result\\BR2_Target_Compare\\Target\\report");
    system("if not exist Result\\BR2_Target_Compare\\Target\\debug mkdir Result\\BR2_Target_Compare\\Target\\debug");
#else
    system("if not exist Result\\BR2_Target_Compare\\Legacy mkdir Result\\BR2_Target_Compare\\Legacy");
    system("if not exist Result\\BR2_Target_Compare\\Legacy\\curve mkdir Result\\BR2_Target_Compare\\Legacy\\curve");
    system("if not exist Result\\BR2_Target_Compare\\Legacy\\monitor mkdir Result\\BR2_Target_Compare\\Legacy\\monitor");
    system("if not exist Result\\BR2_Target_Compare\\Legacy\\vtk mkdir Result\\BR2_Target_Compare\\Legacy\\vtk");
    system("if not exist Result\\BR2_Target_Compare\\Legacy\\events mkdir Result\\BR2_Target_Compare\\Legacy\\events");
    system("if not exist Result\\BR2_Target_Compare\\Legacy\\report mkdir Result\\BR2_Target_Compare\\Legacy\\report");
    system("if not exist Result\\BR2_Target_Compare\\Legacy\\debug mkdir Result\\BR2_Target_Compare\\Legacy\\debug");
#endif
#endif
#else
#ifdef ROUND22_MA_MITIGATION
    system("mkdir -p Result/BR2_Candidate_B_Mitigation_MA/curve "
           "Result/BR2_Candidate_B_Mitigation_MA/monitor Result/BR2_Candidate_B_Mitigation_MA/vtk "
           "Result/BR2_Candidate_B_Mitigation_MA/events Result/BR2_Candidate_B_Mitigation_MA/report "
           "Result/BR2_Candidate_B_Mitigation_MA/debug");
#elif defined(ROUND22_MB_MITIGATION)
    system("mkdir -p Result/BR2_Candidate_B_Mitigation_MB/curve "
           "Result/BR2_Candidate_B_Mitigation_MB/monitor Result/BR2_Candidate_B_Mitigation_MB/vtk "
           "Result/BR2_Candidate_B_Mitigation_MB/events Result/BR2_Candidate_B_Mitigation_MB/report "
           "Result/BR2_Candidate_B_Mitigation_MB/debug");
#elif defined(ROUND21_CANDIDATE_B_PHYSICAL)
    system("mkdir -p Result/BR2_Candidate_B_Physical/curve "
           "Result/BR2_Candidate_B_Physical/monitor Result/BR2_Candidate_B_Physical/vtk "
           "Result/BR2_Candidate_B_Physical/events Result/BR2_Candidate_B_Physical/report "
           "Result/BR2_Candidate_B_Physical/debug");
#elif defined(ROUND21_CANDIDATE_B_PROBE)
    system("mkdir -p Result/BR2_Candidate_B_Probe/curve "
           "Result/BR2_Candidate_B_Probe/monitor Result/BR2_Candidate_B_Probe/vtk "
           "Result/BR2_Candidate_B_Probe/events Result/BR2_Candidate_B_Probe/report "
           "Result/BR2_Candidate_B_Probe/debug");
#else
    system("mkdir -p Result/BR2_Target_Compare");
#if TARGET_CONTACT_ENABLE
    system("mkdir -p Result/BR2_Target_Compare/Target/curve "
           "Result/BR2_Target_Compare/Target/monitor Result/BR2_Target_Compare/Target/vtk "
           "Result/BR2_Target_Compare/Target/events Result/BR2_Target_Compare/Target/report "
           "Result/BR2_Target_Compare/Target/debug");
#else
    system("mkdir -p Result/BR2_Target_Compare/Legacy/curve "
           "Result/BR2_Target_Compare/Legacy/monitor Result/BR2_Target_Compare/Legacy/vtk "
           "Result/BR2_Target_Compare/Legacy/events Result/BR2_Target_Compare/Legacy/report "
           "Result/BR2_Target_Compare/Legacy/debug");
#endif
#endif
#endif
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

static void target_sync_boundaries(void)
{
    int i;

    if (!g_top || !g_bot) return;
    boundary_builder_sync_face_y(&g_bnd_rep, g_top->body_id,
                                 plate_contact_face_y(g_top));
    boundary_builder_sync_face_y(&g_bnd_rep, g_bot->body_id,
                                 plate_contact_face_y(g_bot));
    for (i = 0; i < g_bnd_rep.n; ++i) {
        if (g_bnd_rep.plane[i].boundary_id == g_top->body_id)
            g_bnd_rep.plane[i].gap_tol = g_top->gap_tol;
        if (g_bnd_rep.plane[i].boundary_id == g_bot->body_id)
            g_bnd_rep.plane[i].gap_tol = g_bot->gap_tol;
    }
    boundary_builder_sync_sphere_kinematics(&g_bnd_rep);
}

static void target_apply_contact(void)
{
    target_sync_boundaries();
    if (interaction_generate_sphere_boundary(&g_bnd_rep, &g_ir, &g_gen_stats) != 0)
        return;
    interaction_assembly_apply(&g_ir, &g_asm_stats);
}

static void target_publish_plate_stats(PlateContact *top, PlateContact *bot)
{
    top->contacts_dem = g_gen_stats.contacts_dem_top;
    top->contacts_fem = 0;
    top->max_pen_dem = g_gen_stats.max_pen_dem_top;
    top->max_pen_fem = 0.0;
    top->reaction_dem = g_gen_stats.reaction_top;
    top->reaction_fem = 0.0;

    bot->contacts_dem = g_gen_stats.contacts_dem_bot;
    bot->contacts_fem = 0;
    bot->max_pen_dem = g_gen_stats.max_pen_dem_bot;
    bot->max_pen_fem = 0.0;
    bot->reaction_dem = g_gen_stats.reaction_bot;
    bot->reaction_fem = 0.0;
}

static void plates_advance(void)
{
    plate_contact_advance(g_top, proto_time);
    plate_contact_advance(g_bot, proto_time);
}

static void plates_apply_fem(void)
{
#if TARGET_CONTACT_ENABLE
    /* VS-1.1 Target path: FEM plate contact not used (legacy runtime FEM contacts were 0). */
#else
    plate_contact_apply_to_fem(g_top, NULL);
    plate_contact_apply_to_fem(g_bot, NULL);
#endif
}

static void plates_apply_dem(void)
{
#if TARGET_CONTACT_ENABLE
    target_apply_contact();
    if (g_top && g_bot)
        target_publish_plate_stats(g_top, g_bot);
#else
    plate_contact_apply_to_dem(g_top, NULL);
    plate_contact_apply_to_dem(g_bot, NULL);
#endif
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
    sprintf(path, OUT_DIR "/vtk/stress_step_%06d.vtk", step);
    vtk_write_fem_stress(path, sxx, syy, sxy, g_tet_phys, g_x0, g_y0, g_z0);
    free(sxx); free(syy); free(sxy);
}

static void write_vtk_snapshot(int step)
{
    char path[256];
    sprintf(path, OUT_DIR "/vtk/Solid_step_%06d.vtk", step);
    vtk_write_mesh_region(path, g_tet_phys, g_x0, g_y0, g_z0);
    write_stress_vtk(step);
    sprintf(path, OUT_DIR "/vtk/Particle_step_%06d.vtk", step);
    vtk_write_spheres(path);
    sprintf(path, OUT_DIR "/vtk/Bond_step_%06d.vtk", step);
    vtk_write_bonds(path);
    sprintf(path, OUT_DIR "/vtk/InterfaceBond_step_%06d.vtk", step);
    vtk_write_bonds(path);
    sprintf(path, OUT_DIR "/vtk/Crack_step_%06d.vtk", step);
    vtk_write_bonds(path);
    if (g_plates.tet_num > 0) {
        sprintf(path, OUT_DIR "/vtk/Plate_step_%06d.vtk", step);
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

static void write_contact_diag_row(FILE *fp, int step, double t,
                                   const PlateContact *top, const PlateContact *bot,
                                   double R_top, double R_bot, double load)
{
    if (!fp) return;
    fprintf(fp,
            "%d,%.8e,%d,%d,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
            step, t,
            top->contacts_dem, bot->contacts_dem,
            top->contacts_fem, bot->contacts_fem,
            top->max_pen_dem, bot->max_pen_dem,
            top->max_pen_fem, bot->max_pen_fem,
            R_top, R_bot, load);
    fflush(fp);
}

static int count_boundary_candidates(const BoundaryRepresentation *rep)
{
    int b, s, c = 0;
    if (!rep) return 0;
    if (rep->n_sphere > 0) {
        for (b = 0; b < rep->n; ++b) {
            const BoundaryPlaneRep *p = &rep->plane[b];
            for (s = 0; s < rep->n_sphere; ++s) {
                if (rep->sphere[s].cx < p->x_lo || rep->sphere[s].cx > p->x_hi)
                    continue;
                c++;
            }
        }
        return c;
    }
    for (b = 0; b < rep->n; ++b) {
        const BoundaryPlaneRep *p = &rep->plane[b];
        for (s = 0; s < sphere_num; ++s) {
            if (sphere_motion_mode[s] != MOTION_FREE) continue;
            if (sphere_x[s] < p->x_lo || sphere_x[s] > p->x_hi) continue;
            c++;
        }
    }
    return c;
}

static int count_boundary_entities(const BoundaryRepresentation *rep)
{
    if (!rep) return 0;
    return rep->n + rep->n_sphere;
}

static int count_result_active(const InteractionResult *ir)
{
    int i, n = 0;
    if (!ir) return 0;
    for (i = 0; i < ir->n; ++i) if (ir->active[i]) n++;
    return n;
}

/* Active-only penetration stats (gap field stores pen for active contacts). */
static void active_pen_stats(const InteractionResult *ir,
                             double *max_pen, double *mean_pen, int *n_active)
{
    int i, n = 0;
    double mx = 0.0, sum = 0.0;
    if (max_pen) *max_pen = 0.0;
    if (mean_pen) *mean_pen = 0.0;
    if (n_active) *n_active = 0;
    if (!ir) return;
    for (i = 0; i < ir->n; ++i) {
        if (!ir->active[i]) continue;
        if (ir->gap[i] > mx) mx = ir->gap[i];
        sum += ir->gap[i];
        n++;
    }
    if (max_pen) *max_pen = mx;
    if (mean_pen) *mean_pen = (n > 0) ? (sum / (double)n) : 0.0;
    if (n_active) *n_active = n;
}

#ifdef ROUND22_MA_MITIGATION
/*
 * Per-Rep geometry + active-contact identity (M-A required observables).
 * Before baseline IDs are written as MB reference constants (count=12).
 */
static void write_ma_geometry_before_after(const char *path,
                                           const BoundaryRepresentation *rep,
                                           const InteractionResult *ir,
                                           double max_pen, double mean_pen,
                                           double initial_reaction)
{
    FILE *fp;
    int i, j;
    if (!path || !rep) return;
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp,
            "Rep_ID,Node_ID,Radius,Active_Contact,Contact_ID,"
            "Penetration,Max_Penetration,Mean_Penetration,Initial_Reaction,"
            "phase\n");
    for (i = 0; i < rep->n_sphere; ++i) {
        const BoundarySphereRep *s = &rep->sphere[i];
        int active = 0;
        int contact_id = -1;
        double pen = 0.0;
        if (ir) {
            for (j = 0; j < ir->n; ++j) {
                if (!ir->active[j]) continue;
                if (ir->entity_b_type[j] != ENTITY_NODE &&
                    ir->entity_b_type[j] != ENTITY_SPHERE) continue;
                if (ir->entity_b_id[j] != s->sphere_id) continue;
                active = 1;
                contact_id = ir->interaction_id[j];
                pen = ir->gap[j];
                break;
            }
        }
        fprintf(fp, "%d,%d,%.16e,%s,%d,%.16e,%.16e,%.16e,%.16e,after_MA\n",
                s->boundary_id, s->sphere_id, s->radius,
                active ? "Yes" : "No", contact_id, pen,
                max_pen, mean_pen, initial_reaction);
    }
    fclose(fp);
}

static void write_ma_active_contact_ids(const char *path,
                                        const InteractionResult *ir)
{
    FILE *fp;
    int i;
    if (!path || !ir) return;
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp,
            "Contact_ID,boundary_id,entity_b_type,Node_ID,Penetration,fy\n");
    for (i = 0; i < ir->n; ++i) {
        if (!ir->active[i]) continue;
        fprintf(fp, "%d,%d,%d,%d,%.16e,%.16e\n",
                ir->interaction_id[i],
                ir->entity_a_id[i],
                ir->entity_b_type[i],
                ir->entity_b_id[i],
                ir->gap[i],
                ir->fy[i]);
    }
    fclose(fp);
}
#endif

static double sum_result_force_y(const InteractionResult *ir)
{
    int i;
    double s = 0.0;
    if (!ir) return 0.0;
    for (i = 0; i < ir->n; ++i) {
        if (!ir->active[i]) continue;
        s += ir->fy[i];
    }
    return s;
}

static double sum_solver_sphere_force_y(void)
{
    int i;
    double s = 0.0;
    for (i = 0; i < sphere_num; ++i) s += sphere_fy[i];
    return s;
}

static double chain_min_gap(const InteractionGenerateStats *gs)
{
    double g;
    if (!gs) return 0.0;
    g = gs->top_diag.min_gap;
    if (gs->bot_diag.min_gap < g) g = gs->bot_diag.min_gap;
    return g;
}

static void write_reaction_validation_row(FILE *fp, int step, double t,
                                          double min_gap, int active,
                                          int result_n, int assembly_n,
                                          double reaction)
{
    if (!fp) return;
    fprintf(fp, "%d,%.8e,%.8e,%d,%d,%d,%.8e\n",
            step, t, min_gap, active, result_n, assembly_n, reaction);
    fflush(fp);
}

static void write_boundary_snapshot(FILE *fp, int step, double t,
                                    const BoundaryRepresentation *rep)
{
    int i;
    if (!fp || !rep) return;
    for (i = 0; i < rep->n; ++i) {
        const BoundaryPlaneRep *p = &rep->plane[i];
        fprintf(fp, "%d,%.8e,%d,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                step, t,
                p->boundary_id, p->body_id, p->normal_sign,
                p->face_y, p->x_lo, p->x_hi, p->kn, p->gap_tol);
    }
    fflush(fp);
}

static void write_chain_diag_row(FILE *fp, int step, double t,
                                 int boundary_count,
                                 int boundary_candidates,
                                 int boundary_pairs,
                                 int active_contacts,
                                 int result_count,
                                 double result_force_sum_y,
                                 double assembly_sphere_force_sum_y,
                                 double solver_force_sum_y,
                                 double R_top, double R_bot)
{
    if (!fp) return;
    fprintf(fp,
            "%d,%.8e,%s,%d,%d,%d,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e\n",
            step, t, RUN_MODE_NAME,
            boundary_count, boundary_candidates, boundary_pairs,
            active_contacts, result_count,
            result_force_sum_y, assembly_sphere_force_sum_y,
            solver_force_sum_y, R_top, R_bot);
    fflush(fp);
}

static void write_activation_row(FILE *fp, int step, double t, int boundary_id,
                                 const InteractionContactStats *d)
{
    if (!fp || !d) return;
    fprintf(fp, "%d,%.8e,%d,%d,%d,%.8e,%.8e,%.8e\n",
            step, t, boundary_id,
            d->candidate_count, d->contacts,
            d->min_gap, d->max_pen, d->threshold);
    fflush(fp);
}

static void write_gap_row(FILE *fp, int step, double t, int boundary_id,
                          const InteractionContactStats *d)
{
    if (!fp || !d) return;
    fprintf(fp, "%d,%.8e,%d,%.8e,%.8e,%.8e,%.8e\n",
            step, t, boundary_id,
            d->min_gap, d->p10_gap, d->mean_gap, d->max_gap);
    fflush(fp);
}

static void write_pair_samples(FILE *fp, int step, double t, int boundary_id,
                               const InteractionContactStats *d)
{
    int i;
    if (!fp || !d) return;
    for (i = 0; i < d->sample_n; ++i) {
        fprintf(fp, "%d,%.8e,%d,%d,%.8e,%.8e,%.8e,%.8e,%d\n",
                step, t, boundary_id,
                d->sample_sphere_id[i],
                d->sample_distance[i],
                d->sample_radius[i],
                d->sample_gap[i],
                d->sample_normal_dot[i],
                d->sample_active[i]);
    }
    fflush(fp);
}

/* VS-1.3 Geometry Closure: face_y ↔ sphere_surface ↔ gap */
static void write_geometry_closure_row(FILE *fp, int step, double t,
                                       int boundary_id,
                                       double plate_face_y,
                                       const InteractionContactStats *d)
{
    double face_delta;
    if (!fp || !d) return;
    face_delta = d->face_y - plate_face_y;
    fprintf(fp,
            "%d,%.8e,%d,"
            "%.8e,%.8e,%.8e,"
            "%d,%.8e,%.8e,%.8e,"
            "%.8e,%.8e,%.8e,%d\n",
            step, t, boundary_id,
            plate_face_y, d->face_y, face_delta,
            d->nearest_sphere_id,
            d->sphere_center_y, d->sphere_radius_near, d->sphere_surface_y,
            d->computed_gap, d->reconstructed_gap, d->global_min_gap,
            d->gap_match);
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

int main(void)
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
    const double disp_close = PLATE_GAP + 1.0e-5;
    const double u_span = disp_close;

    ProtoBody bodies[PROTO_MAX_BODY];
    int n_body = 0;
    PlateContact top, bottom;
    CouplingWallOps plate_ops;
    FILE *csv, *dat, *stress_fp, *ev, *rep, *fd_pu, *fd_bond, *fd_contact;
    FILE *fd_activation, *fd_gap, *fd_pair, *fd_closure;
    FILE *fd_chain, *fd_brep, *fd_reaction;
#ifdef ROUND21_CANDIDATE_B_PROBE
    FILE *fd_contact_val = NULL;
    int rq_m1_streak = 0;
#endif
#ifdef ROUND21_CANDIDATE_B_PHYSICAL
    FILE *fd_b4 = NULL;
    int b4_pass = 0;
    int b4_streak = 0;
#endif
#ifdef ROUND22_MA_MITIGATION
    int ma_diag_written = 0;
    double ma_t0_max_pen = 0.0;
    double ma_t0_mean_pen = 0.0;
    int ma_t0_active = 0;
    double ma_t0_reaction = 0.0;
#endif
    int i, step, steps_end = 0;
    int n_proxy = 0, n_free = 0, n_pf = 0, n_ff = 0, n_pp = 0;
    int converged = 0;
    int fail_nan = 0, fail_birth = 0, fail_conv = 0;
    int fail_balance = 0, fail_iface = 0, fail_e = 0;
    int fail_l2_balance = 0, fail_l2_tx = 0, fail_l2_pfa = 0;
    int settle_streak = 0, react_streak = 0, have_prev_check = 0;
    int layer1 = 0, layer2 = 0, br2_pass = 0;
    int n_post = 0, n_tx_ok = 0, n_pfa_ok = 0, n_bal_ok = 0;
    int have_hist = 0, have_dat = 0, have_stress = 0, have_ev = 0, have_vtk = 0;
    int have_pu = 0, have_bondh = 0, have_contact = 0;
    int probe_top_cdem = 0, probe_top_cfem = 0, probe_bot_cdem = 0, probe_bot_cfem = 0;
    double probe_top_mpdm = 0.0, probe_top_mpfm = 0.0;
    double probe_bot_mpdm = 0.0, probe_bot_mpfm = 0.0;
    double probe_R_top = 0.0, probe_R_bot = 0.0;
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
    int boundary_candidates = 0, boundary_pairs = 0, active_contacts = 0;
    int result_count = 0;
    double sxx_f = 0, syy_f = 0, sxx_a = 0, syy_a = 0;
    double err_t = 0, err_c = 0, ratio_fem = 0, ratio_h = -1.0/3.0, err_ratio = 0;
    double result_force_sum_y = 0.0, assembly_sphere_force_sum_y = 0.0;
    double solver_force_sum_y = 0.0;
    double rv_min_gap_track = 1.0e100;
    double rv_max_reaction = 0.0;
    int rv_max_active = 0, rv_max_result = 0, rv_max_assembly = 0;
    int n_stress = 0;

    g_E = E; g_nu = nu;
    body_registry_br15(bodies, &n_body);
    ensure_dirs();
    fd_chain = NULL;
    fd_brep = NULL;
    fd_activation = NULL;
    fd_gap = NULL;
    fd_pair = NULL;
    fd_closure = NULL;
    fd_reaction = NULL;

    printf("[BR2_%s] Elastic physical consistency | ADR015 Plate | Definition Frozen\n", RUN_MODE_NAME);
    printf("[BR2] Geometry Loaded: YES (%s)\n", MSH_PATH);
    printf("[BR2] Benchmark Loaded: YES (Layer1+Layer2)\n");
    printf("[BR2_%s] Postprocess: Standard v1.0 -> %s/{curve,monitor,vtk,events,report,debug}\n",
           RUN_MODE_NAME,
           OUT_DIR);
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
#if ENABLE_BOUNDARY_COMPLETION
        int nt = 0, nb = 0;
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
        printf("[BR2_NoBC] spheres=%d Boundary Completion OFF "
               "(module retained; ENABLE_BOUNDARY_COMPLETION=0)\n",
               sphere_num);
#endif
    }
    if (sphere_find_host_tet() != 0) { prototype_finalize(); return 1; }
    sphere_classify();
    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) { prototype_finalize(); return 1; }
    set_bond_kn_all(kn_bond);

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

    boundary_representation_init(&g_bnd_rep);
    if (boundary_builder_add_plane(&g_bnd_rep, top.body_id, top.body_id,
                                   top.normal_sign, plate_contact_face_y(&top),
                                   top.x_lo, top.x_hi, top.kn, top.gap_tol) != 0
        || boundary_builder_add_plane(&g_bnd_rep, bottom.body_id, bottom.body_id,
                                      bottom.normal_sign, plate_contact_face_y(&bottom),
                                      bottom.x_lo, bottom.x_hi, bottom.kn,
                                      bottom.gap_tol) != 0
#ifdef ROUND21_CANDIDATE_B
        || boundary_builder_add_candidate_b_fem_exterior(&g_bnd_rep, bodies[0].id,
                                                         -RD, RD,
                                                         RD - 1.0 * SPACING,
                                                         CAND_B_REP_RADIUS) != 0
#else
        || boundary_builder_add_candidate_a_free_spheres(&g_bnd_rep, bodies[0].id,
                                                         -RD, RD) != 0
#endif
        || interaction_result_init(&g_ir, 0) != 0) {
        prototype_finalize();
        return 1;
    }
#ifdef ROUND22_MA_MITIGATION
    printf("[BR2_%s] Round 2.2 M-A1 Mitigation Physical "
           "(α=0.5 First Probe; R'=0.25*SPACING; M-B filter kept; gap_tol=0)\n",
           RUN_MODE_NAME);
    printf("[BR2_%s] n_sphere(Rep)=%d geom=FEM_NODE filter=MB radius=MA1\n",
           RUN_MODE_NAME, g_bnd_rep.n_sphere);
    boundary_representation_write_csv(OUT_DIR "/boundary_representation.csv",
                                      &g_bnd_rep);
    boundary_builder_write_statistics_csv(OUT_DIR "/builder_statistics.csv",
                                          &g_bnd_rep, bodies[0].id);
    {
        FILE *fg = fopen(OUT_DIR "/geometry_ma_summary.csv", "w");
        if (fg) {
            fprintf(fg, "metric,before_MA_MB_baseline,after_MA,note\n");
            fprintf(fg, "alpha,,0.5,Frozen_for_First_Probe\n");
            fprintf(fg, "R0,,%.16e,0.5*SPACING\n", 0.5 * SPACING);
            fprintf(fg, "R_prime,,%.16e,alpha*R0\n", CAND_B_REP_RADIUS);
            fprintf(fg, "rep_sphere_count,36,%d,MB_filter_kept\n",
                    g_bnd_rep.n_sphere);
            fprintf(fg, "active_contact_count,12,TBD,identity_after_step0\n");
            fprintf(fg, "max_penetration,TBD,TBD,active_only\n");
            fprintf(fg, "mean_penetration,TBD,TBD,active_only\n");
            fprintf(fg, "t0_initial_reaction,1.07702799e+06,TBD,\n");
            fprintf(fg, "B4,PASS,TBD,must_remain_PASS\n");
            fprintf(fg, "B5,FAIL,TBD,\n");
            fprintf(fg, "B6,FAIL,TBD,\n");
            fclose(fg);
        }
    }
#elif defined(ROUND22_MB_MITIGATION)
    printf("[BR2_%s] Round 2.2 M-B Mitigation Physical "
           "(Y_plate_near=RD-k*SPACING, k=1; gap_tol=0)\n",
           RUN_MODE_NAME);
    printf("[BR2_%s] n_sphere(Rep)=%d geom=FEM_NODE filter=MB\n",
           RUN_MODE_NAME, g_bnd_rep.n_sphere);
    boundary_representation_write_csv(OUT_DIR "/boundary_representation.csv",
                                      &g_bnd_rep);
    boundary_builder_write_statistics_csv(OUT_DIR "/builder_statistics.csv",
                                          &g_bnd_rep, bodies[0].id);
    {
        FILE *fg = fopen(OUT_DIR "/geometry_before_after.csv", "w");
        if (fg) {
            fprintf(fg, "metric,before_MB,after_MB,note\n");
            fprintf(fg, "rep_sphere_count,768,%d,Phase4_baseline_vs_MB\n",
                    g_bnd_rep.n_sphere);
            fprintf(fg, "fem_node_rep_count,768,%d,geom_source=FEM_NODE\n",
                    g_bnd_rep.n_sphere);
            fprintf(fg, "Y_plate_near,,%.16e,RD-k*SPACING k=1\n",
                    RD - 1.0 * SPACING);
            fprintf(fg, "k,,1,frozen\n");
            fprintf(fg,
                    "t0_overlap_active,12,TBD,filled_after_step0_sample\n");
            fprintf(fg,
                    "t0_initial_reaction,1.07702799e+06,TBD,"
                    "filled_after_step0_sample\n");
            fprintf(fg, "B4,PASS,TBD,must_remain_PASS\n");
            fprintf(fg, "B5,FAIL,TBD,\n");
            fprintf(fg, "B6,FAIL,TBD,\n");
            fclose(fg);
        }
    }
#elif defined(ROUND21_CANDIDATE_B_PHYSICAL)
    printf("[BR2_%s] Phase 4 B4-B6 Physical Validation "
           "(FEM exterior Rep; gap_tol=0; full BR2)\n",
           RUN_MODE_NAME);
    printf("[BR2_%s] n_sphere(Rep)=%d geom=FEM_NODE\n",
           RUN_MODE_NAME, g_bnd_rep.n_sphere);
    boundary_representation_write_csv(OUT_DIR "/boundary_representation.csv",
                                      &g_bnd_rep);
    boundary_builder_write_statistics_csv(OUT_DIR "/builder_statistics.csv",
                                          &g_bnd_rep, bodies[0].id);
#elif defined(ROUND21_CANDIDATE_B_PROBE)
    printf("[BR2_%s] Round 2.1 Candidate B Minimal Probe "
           "(FEM exterior Rep; gap_tol=0; RQ-M1)\n",
           RUN_MODE_NAME);
    printf("[BR2_%s] n_sphere(Rep)=%d geom=FEM_NODE\n",
           RUN_MODE_NAME, g_bnd_rep.n_sphere);
    boundary_representation_write_csv(OUT_DIR "/boundary_representation.csv",
                                      &g_bnd_rep);
    boundary_builder_write_statistics_csv(OUT_DIR "/builder_statistics.csv",
                                          &g_bnd_rep, bodies[0].id);
#else
    printf("[BR2_%s] VS-1.6 Candidate A Builder + Rep-input Contact (gap_tol=0 runtime)\n",
           RUN_MODE_NAME);
#endif

    rigid_display_clear(&g_plates);
    if (mesh_import_rigid_display(MSH_PATH, PLATE_PHYS_IDS, 2, &g_plates) != 0) {
        printf("[BR2] WARN: plate display mesh not loaded (VTK Plate_* skipped)\n");
        rigid_display_clear(&g_plates);
    }

    top.gap_tol = bottom.gap_tol = 2.0 * SPACING;
    plate_contact_advance(&top, 0.0);
    plate_contact_advance(&bottom, 0.0);
    target_apply_contact();
    target_publish_plate_stats(&top, &bottom);
    printf("[BR2_Target] GeomProbe Top FEM=%d DEM=%d | Bot FEM=%d DEM=%d\n",
           top.contacts_fem, top.contacts_dem, bottom.contacts_fem, bottom.contacts_dem);
    probe_top_cfem = top.contacts_fem;
    probe_top_cdem = top.contacts_dem;
    probe_bot_cfem = bottom.contacts_fem;
    probe_bot_cdem = bottom.contacts_dem;
    probe_top_mpfm = top.max_pen_fem;
    probe_top_mpdm = top.max_pen_dem;
    probe_bot_mpfm = bottom.max_pen_fem;
    probe_bot_mpdm = bottom.max_pen_dem;
    probe_R_top = plate_contact_reaction_total(&top);
    probe_R_bot = plate_contact_reaction_total(&bottom);
    clear_node_force();
    for (i = 0; i < sphere_num; ++i)
        sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;
    top.gap_tol = bottom.gap_tol = 0.0;
    target_sync_boundaries();

    fem_set_material(E, nu, rho);
    fem_set_damping(fem_damp);
    if (fem_setup_from_current_mesh() != 0) { prototype_finalize(); return 1; }

    proto_dt = DT;
    proto_time = 0.0;
    coupling_set_time_mode(COUPLING_TIME_LAG);
    plate_ops.advance = plates_advance;
    plate_ops.apply_fem = plates_apply_fem;
    plate_ops.apply_dem = plates_apply_dem;

    csv = fopen(OUT_DIR "/curve/history.csv", "w");
    dat = fopen(OUT_DIR "/curve/prototype_history.dat", "w");
    fd_pu = fopen(OUT_DIR "/curve/force_displacement.csv", "w");
    fd_bond = fopen(OUT_DIR "/curve/bond_history.csv", "w");
    stress_fp = fopen(OUT_DIR "/monitor/CenterStress.csv", "w");
    ev = fopen(OUT_DIR "/events/bond_break.csv", "w");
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
    if (stress_fp) {
        have_stress = 1;
        fprintf(stress_fp,
                "step,time,P,sxx_fem,syy_fem,sxx_hondros,syy_hondros,"
                "err_t,err_c,ratio_fem,ratio_hondros,err_ratio,n_tet\n");
    }
    if (ev) {
        have_ev = 1;
        fprintf(ev, "step,time,bond_id,mode,bond_type,Fn,Ft,x,y,z\n");
        fclose(ev);
        ev = NULL;
    }
    fd_contact = fopen(OUT_DIR "/curve/contact_diagnostics.csv", "w");
    if (fd_contact) {
        have_contact = 1;
        fprintf(fd_contact,
                "# GeomProbe row: step=-1, gap_tol=2*SPACING (proximity only, not mechanical contact)\n"
                "# Runtime rows: gap_tol=0, sampled after coupling_step every %d steps\n",
                SAMPLE_EVERY);
        fprintf(fd_contact,
                "step,time,top_contacts_dem,bottom_contacts_dem,"
                "top_contacts_fem,bottom_contacts_fem,"
                "top_max_pen_dem,bottom_max_pen_dem,"
                "top_max_pen_fem,bottom_max_pen_fem,"
                "reaction_top,reaction_bottom,load\n");
        fprintf(fd_contact,
                "-1,0.00000000e+00,%d,%d,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                probe_top_cdem, probe_bot_cdem, probe_top_cfem, probe_bot_cfem,
                probe_top_mpdm, probe_bot_mpdm, probe_top_mpfm, probe_bot_mpfm,
                probe_R_top, probe_R_bot,
                0.5 * (fabs(probe_R_top) + fabs(probe_R_bot)));
        fflush(fd_contact);
    }

    fd_brep = fopen(OUT_DIR "/curve/boundary_representation.csv", "w");
    if (fd_brep) {
        fprintf(fd_brep,
                "step,time,boundary_id,body_id,normal_sign,face_y,x_lo,x_hi,kn,gap_tol\n");
        write_boundary_snapshot(fd_brep, -1, 0.0, &g_bnd_rep);
    }

    fd_chain = fopen(OUT_DIR "/curve/target_chain_diagnostics.csv", "w");
    if (fd_chain) {
        fprintf(fd_chain,
                "step,time,mode,boundary_count,boundary_candidates,boundary_pairs,"
                "active_contacts,interaction_result_count,interaction_force_sum_y,"
                "assembly_sphere_force_sum_y,solver_force_sum_y,reaction_top,reaction_bottom\n");
        boundary_candidates = count_boundary_candidates(&g_bnd_rep);
#if TARGET_CONTACT_ENABLE
        boundary_pairs = boundary_candidates;
        active_contacts = count_result_active(&g_ir);
        result_count = g_ir.n;
        result_force_sum_y = sum_result_force_y(&g_ir);
        assembly_sphere_force_sum_y = result_force_sum_y;
#else
        boundary_pairs = 0;
        active_contacts = 0;
        result_count = 0;
        result_force_sum_y = 0.0;
        assembly_sphere_force_sum_y = 0.0;
#endif
        solver_force_sum_y = sum_solver_sphere_force_y();
        write_chain_diag_row(fd_chain, -1, 0.0,
                             count_boundary_entities(&g_bnd_rep),
                             boundary_candidates, boundary_pairs,
                             active_contacts, result_count,
                             result_force_sum_y, assembly_sphere_force_sum_y,
                             solver_force_sum_y, probe_R_top, probe_R_bot);
    }

    fd_activation = fopen(OUT_DIR "/curve/contact_activation.csv", "w");
    if (fd_activation) {
        fprintf(fd_activation,
                "step,time,boundary_id,candidate_count,active_count,min_gap,max_penetration,threshold\n");
        write_activation_row(fd_activation, -1, 0.0, top.body_id, &g_gen_stats.top_diag);
        write_activation_row(fd_activation, -1, 0.0, bottom.body_id, &g_gen_stats.bot_diag);
    }
    fd_gap = fopen(OUT_DIR "/curve/gap_histogram.csv", "w");
    if (fd_gap) {
        fprintf(fd_gap, "step,time,boundary_id,gap_min,gap_p10,gap_mean,gap_max\n");
        write_gap_row(fd_gap, -1, 0.0, top.body_id, &g_gen_stats.top_diag);
        write_gap_row(fd_gap, -1, 0.0, bottom.body_id, &g_gen_stats.bot_diag);
    }
    fd_pair = fopen(OUT_DIR "/curve/candidate_pair_samples.csv", "w");
    if (fd_pair) {
        fprintf(fd_pair,
                "step,time,boundary_id,sphere_id,distance,radius,gap,normal_dot,active\n");
        write_pair_samples(fd_pair, -1, 0.0, top.body_id, &g_gen_stats.top_diag);
        write_pair_samples(fd_pair, -1, 0.0, bottom.body_id, &g_gen_stats.bot_diag);
    }
    fd_closure = fopen(OUT_DIR "/curve/geometry_closure.csv", "w");
    fd_reaction = fopen(OUT_DIR "/curve/reaction_validation.csv", "w");
    if (fd_reaction) {
#ifdef ROUND21_CANDIDATE_B_PHYSICAL
        fprintf(fd_reaction,
                "# Phase4 B4-B6 Candidate B Physical | gap_tol=0 | "
                "eps_R=1e-3 | N=1\n");
#elif defined(ROUND21_CANDIDATE_B_PROBE)
        fprintf(fd_reaction,
                "# Round 2.1 Candidate B Minimal Probe | gap_tol=0 | "
                "eps_R=1e-3 | N=1\n");
#else
        fprintf(fd_reaction,
                "# VS-1.6 Physical Validation | gap_tol=0 | Candidate A Coverage\n"
                "# Expected (evidence-based): R2-R5 may FAIL if ~2.5mm positive gap persists (VS-1.3)\n");
#endif
        fprintf(fd_reaction,
                "step,time,min_gap,active,result,assembly,reaction\n");
    }
#ifdef ROUND21_CANDIDATE_B_PROBE
    fd_contact_val = fopen(OUT_DIR "/curve/contact_validation.csv", "w");
    if (fd_contact_val) {
        fprintf(fd_contact_val,
                "step,time,candidate_count,active_contact,result_count,"
                "assembly_count,reaction\n");
    }
#endif
#ifdef ROUND21_CANDIDATE_B_PHYSICAL
    fd_b4 = fopen(OUT_DIR "/curve/reaction_validation_b4.csv", "w");
    if (fd_b4) {
        fprintf(fd_b4,
                "step,active_contact,result_count,assembly_count,"
                "reaction_top,reaction_bottom,reaction_total\n");
    }
#endif
    if (fd_closure) {
        fprintf(fd_closure,
                "step,time,boundary_id,"
                "plate_face_y,boundary_face_y,face_delta,"
                "nearest_sphere_id,sphere_center_y,sphere_radius,sphere_surface_y,"
                "computed_gap,reconstructed_gap,global_min_gap,gap_match\n");
        write_geometry_closure_row(fd_closure, -1, 0.0, top.body_id,
                                   plate_contact_face_y(&top),
                                   &g_gen_stats.top_diag);
        write_geometry_closure_row(fd_closure, -1, 0.0, bottom.body_id,
                                   plate_contact_face_y(&bottom),
                                   &g_gen_stats.bot_diag);
    }

    write_vtk_snapshot(0);
    have_vtk = 1;

    for (step = 0; step <= MAX_STEPS; ++step) {
        int tx_ok = 0, pfa_ok = 0, bal_ok = 0;
        steps_end = step;
        coupling_step(&plate_ops, damp_free_spheres, dem_damp);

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
            printf("[BR2] ENERGY_BIRTH step=%d\n", step);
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
                              0, gap_max, tx_ok, pfa_ok, bal_ok);

            if (fd_pu) {
                fprintf(fd_pu, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                        step, proto_time, disp, load, R_top, R_bot, residual);
                fflush(fd_pu);
            }
            if (fd_contact) {
                write_contact_diag_row(fd_contact, step, proto_time,
                                       &top, &bottom, R_top, R_bot, load);
            }
            if (fd_brep) {
                write_boundary_snapshot(fd_brep, step, proto_time, &g_bnd_rep);
            }
            if (fd_chain) {
                boundary_candidates = count_boundary_candidates(&g_bnd_rep);
#if TARGET_CONTACT_ENABLE
                boundary_pairs = boundary_candidates;
                active_contacts = count_result_active(&g_ir);
                result_count = g_ir.n;
                result_force_sum_y = sum_result_force_y(&g_ir);
                assembly_sphere_force_sum_y = result_force_sum_y;
#else
                boundary_pairs = 0;
                active_contacts = 0;
                result_count = 0;
                result_force_sum_y = 0.0;
                assembly_sphere_force_sum_y = 0.0;
#endif
                solver_force_sum_y = sum_solver_sphere_force_y();
                write_chain_diag_row(fd_chain, step, proto_time,
                                     count_boundary_entities(&g_bnd_rep),
                                     boundary_candidates, boundary_pairs,
                                     active_contacts, result_count,
                                     result_force_sum_y, assembly_sphere_force_sum_y,
                                     solver_force_sum_y, R_top, R_bot);
            }
            if (fd_activation) {
                write_activation_row(fd_activation, step, proto_time,
                                     top.body_id, &g_gen_stats.top_diag);
                write_activation_row(fd_activation, step, proto_time,
                                     bottom.body_id, &g_gen_stats.bot_diag);
            }
            if (fd_gap) {
                write_gap_row(fd_gap, step, proto_time, top.body_id, &g_gen_stats.top_diag);
                write_gap_row(fd_gap, step, proto_time, bottom.body_id, &g_gen_stats.bot_diag);
            }
            if (fd_pair) {
                write_pair_samples(fd_pair, step, proto_time,
                                   top.body_id, &g_gen_stats.top_diag);
                write_pair_samples(fd_pair, step, proto_time,
                                   bottom.body_id, &g_gen_stats.bot_diag);
            }
            if (fd_closure) {
                write_geometry_closure_row(fd_closure, step, proto_time,
                                           top.body_id,
                                           plate_contact_face_y(&top),
                                           &g_gen_stats.top_diag);
                write_geometry_closure_row(fd_closure, step, proto_time,
                                           bottom.body_id,
                                           plate_contact_face_y(&bottom),
                                           &g_gen_stats.bot_diag);
            }
#if TARGET_CONTACT_ENABLE
            if (fd_reaction) {
                double mg = chain_min_gap(&g_gen_stats);
                double react = 0.5 * (fabs(R_top) + fabs(R_bot));
                if (mg < rv_min_gap_track) rv_min_gap_track = mg;
                if (active_contacts > rv_max_active) rv_max_active = active_contacts;
                if (result_count > rv_max_result) rv_max_result = result_count;
                if (g_asm_stats.contacts_sphere + g_asm_stats.contacts_node > rv_max_assembly)
                    rv_max_assembly = g_asm_stats.contacts_sphere + g_asm_stats.contacts_node;
                if (react > rv_max_reaction) rv_max_reaction = react;
                write_reaction_validation_row(fd_reaction, step, proto_time,
                                              mg, active_contacts, result_count,
                                              g_asm_stats.contacts_sphere
                                              + g_asm_stats.contacts_node, react);
#ifdef ROUND21_CANDIDATE_B_PROBE
                if (fd_contact_val) {
                    int cand = g_gen_stats.top_diag.candidate_count
                             + g_gen_stats.bot_diag.candidate_count;
                    fprintf(fd_contact_val,
                            "%d,%.8e,%d,%d,%d,%d,%.8e\n",
                            step, proto_time, cand, active_contacts, result_count,
                            g_asm_stats.contacts_sphere + g_asm_stats.contacts_node,
                            react);
                }
                /* Evidence-sufficient early stop (RQ-M1 AND; N=1) */
                if (active_contacts > 0 && react > 1.0e-3)
                    rq_m1_streak++;
                else
                    rq_m1_streak = 0;
#endif
#ifdef ROUND21_CANDIDATE_B_PHYSICAL
                if (fd_b4) {
                    fprintf(fd_b4, "%d,%d,%d,%d,%.8e,%.8e,%.8e\n",
                            step, active_contacts, result_count,
                            g_asm_stats.contacts_sphere + g_asm_stats.contacts_node,
                            R_top, R_bot, 0.5 * (fabs(R_top) + fabs(R_bot)));
                    fflush(fd_b4);
                }
                if (active_contacts > 0 && react > 1.0e-3)
                    b4_streak++;
                else
                    b4_streak = 0;
                if (b4_streak >= 1)
                    b4_pass = 1;
#endif
#ifdef ROUND22_MA_MITIGATION
                if (step == 0) {
                    double zmax = 0.0, zmean = 0.0;
                    int zn = 0;
                    active_pen_stats(&g_ir, &zmax, &zmean, &zn);
                    {
                        FILE *zt = fopen(OUT_DIR "/geometry_t0_snapshot.csv", "w");
                        if (zt) {
                            fprintf(zt,
                                    "metric,value,note\n");
                            fprintf(zt, "active_contact_count,%d,gap_tol=0_step0\n",
                                    zn);
                            fprintf(zt, "max_penetration,%.16e,active_only\n",
                                    zmax);
                            fprintf(zt, "mean_penetration,%.16e,active_only\n",
                                    zmean);
                            fprintf(zt, "reaction,%.16e,\n", react);
                            fprintf(zt,
                                    "R_prime,%.16e,alpha*R0\n",
                                    CAND_B_REP_RADIUS);
                            fclose(zt);
                        }
                    }
                    printf("[M-A1] t0_snapshot active=%d max_pen=%.6e "
                           "reaction=%.6e\n",
                           zn, zmax, react);
                    fflush(stdout);
                }
                if (!ma_diag_written && active_contacts > 0) {
                    active_pen_stats(&g_ir, &ma_t0_max_pen, &ma_t0_mean_pen,
                                     &ma_t0_active);
                    ma_t0_reaction = react;
                    write_ma_geometry_before_after(
                        OUT_DIR "/geometry_before_after.csv",
                        &g_bnd_rep, &g_ir,
                        ma_t0_max_pen, ma_t0_mean_pen, ma_t0_reaction);
                    write_ma_active_contact_ids(
                        OUT_DIR "/active_contact_identity.csv", &g_ir);
                    ma_diag_written = 1;
                    printf("[M-A1] first_active step=%d active=%d max_pen=%.6e "
                           "mean_pen=%.6e reaction=%.6e\n",
                           step, ma_t0_active, ma_t0_max_pen, ma_t0_mean_pen,
                           ma_t0_reaction);
                    fflush(stdout);
                }
#endif
            }
#endif
            measure_bond_census(&pp_t, &pp_a, &pp_b, &pf_t, &pf_a, &pf_b,
                                &ff_t, &ff_a, &ff_b);
            if (fd_bond) {
                fprintf(fd_bond,
                        "%d,%.8e,%d,%d,%d,%d,%d,%d,%d,%d,%d\n",
                        step, proto_time,
                        pp_t, pp_a, pp_b, pf_t, pf_a, pf_b, ff_t, ff_a, ff_b);
                fflush(fd_bond);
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
            printf("[BR2] step=%d t=%.3e R=%.3e/%.3e res=%.4f pf=%.3e n_pfa=%d\n",
                   step, proto_time, R_top, R_bot, residual, pf_f, n_pf_active);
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
            printf("[BR2] converged step=%d t=%.4e\n", step, proto_time);
            break;
        }
#ifdef ROUND21_CANDIDATE_B_PROBE
        if (rq_m1_streak >= 1) {
            printf("[BR2_%s] RQ-M1 evidence sufficient (early stop) step=%d\n",
                   RUN_MODE_NAME, step);
            fflush(stdout);
            break;
        }
#endif
        proto_time += proto_dt;
    }
    fclose(csv);
    if (dat) fclose(dat);
    if (fd_pu) fclose(fd_pu);
    if (fd_bond) fclose(fd_bond);
    if (fd_contact) fclose(fd_contact);
    if (fd_activation) fclose(fd_activation);
    if (fd_gap) fclose(fd_gap);
    if (fd_pair) fclose(fd_pair);
    if (fd_closure) fclose(fd_closure);
    if (fd_chain) fclose(fd_chain);
    if (fd_brep) fclose(fd_brep);
    if (fd_reaction) {
#if TARGET_CONTACT_ENABLE
        int r2 = (rv_max_active > 0) ? 1 : 0;
        int r3 = (rv_max_result > 0) ? 1 : 0;
        int r4 = (rv_max_assembly > 0) ? 1 : 0;
        int r5 = (rv_max_reaction > 1.0e-12) ? 1 : 0;
        fprintf(fd_reaction,
                "# summary min_gap_track=%.8e max_active=%d max_result=%d "
                "max_assembly=%d max_reaction=%.8e\n",
                rv_min_gap_track, rv_max_active, rv_max_result,
                rv_max_assembly, rv_max_reaction);
        fprintf(fd_reaction,
                "# gate,R2_active,R3_result,R4_assembly,R5_reaction\n");
        fprintf(fd_reaction, "# status,%s,%s,%s,%s\n",
                r2 ? "PASS" : "FAIL",
                r3 ? "PASS" : "FAIL",
                r4 ? "PASS" : "FAIL",
                r5 ? "PASS" : "FAIL");
#ifdef ROUND21_CANDIDATE_B_PROBE
        {
            int r1 = (rv_max_active > 0 && rv_max_reaction > 1.0e-3) ? 1 : 0;
            fprintf(fd_reaction, "# RQ-M1,%s (eps_R=1e-3,N=1)\n",
                    r1 ? "PASS" : "FAIL");
            printf("[Round2.1-B] RQ-M1=%s | min_gap=%.4e max_active=%d max_R=%.4e\n",
                   r1 ? "PASS" : "FAIL",
                   rv_min_gap_track, rv_max_active, rv_max_reaction);
        }
#elif defined(ROUND21_CANDIDATE_B_PHYSICAL)
        fprintf(fd_reaction, "# B4_RQ-M1,%s (eps_R=1e-3,N=1)\n",
                b4_pass ? "PASS" : "FAIL");
#else
        printf("[VS-1.6] R2=%s R3=%s R4=%s R5=%s | min_gap=%.4e max_active=%d\n",
               r2 ? "PASS" : "FAIL", r3 ? "PASS" : "FAIL",
               r4 ? "PASS" : "FAIL", r5 ? "PASS" : "FAIL",
               rv_min_gap_track, rv_max_active);
#endif
#endif
        fclose(fd_reaction);
    }
#ifdef ROUND21_CANDIDATE_B_PROBE
    if (fd_contact_val) fclose(fd_contact_val);
#endif
#ifdef ROUND21_CANDIDATE_B_PHYSICAL
    if (fd_b4) fclose(fd_b4);
#endif
    if (stress_fp) fclose(stress_fp);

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
    sample_near_center_fem(&sxx_f, &syy_f, &n_stress);
    compute_hondros_compare(P_load, sxx_f, syy_f,
                            &sxx_a, &syy_a, &err_t, &err_c,
                            &ratio_fem, &ratio_h, &err_ratio);

    write_vtk_snapshot(steps_end);

    /* P1 Line Probe — mid / surface along loading axis (FEM corridor for BR2) */
    {
        const double alpha = THETA_C_DEG * M_PI / 180.0;
        const double x_line = BAND_HALF + 0.5 * SPACING; /* DEM void at x=0 */
        const double x_tol = 0.75 * SPACING;
        const double y_tol = 0.55 * SPACING;
        const double z_tol = 0.55 * SPACING;
        write_line_probe_csv(OUT_DIR "/monitor/probe_mid.csv", P_load, alpha,
                             x_line, 0.5 * THICKNESS, x_tol, y_tol, z_tol);
        write_line_probe_csv(OUT_DIR "/monitor/probe_surface.csv", P_load, alpha,
                             x_line, 0.0, x_tol, y_tol, z_tol);
    }

    if (!converged && !fail_nan && !fail_birth) fail_conv = 1;
    if (residual > RESIDUAL_TOL) fail_balance = 1;
    if (u_span > 1.0e-15 && gap_max / u_span > TOL_IFACE) fail_iface = 1;
    if (!isfinite(ke_fem) || !isfinite(se_fem) || !isfinite(pe) ||
        ke_fem < 0.0 || se_fem < 0.0 || pe < 0.0) fail_e = 1;

    tx_ratio = n_post ? (double)n_tx_ok / (double)n_post : 0.0;
    pfa_ratio = n_post ? (double)n_pfa_ok / (double)n_post : 0.0;
    bal_ratio = n_post ? (double)n_bal_ok / (double)n_post : 0.0;

    if (bal_ratio < TX_CONT_RATIO_MIN || residual > RESIDUAL_TOL)
        fail_l2_balance = 1;
    if (tx_ratio < TX_CONT_RATIO_MIN)
        fail_l2_tx = 1;
    if (pfa_ratio < PF_ACTIVE_RATIO_MIN)
        fail_l2_pfa = 1;

    layer1 = (!fail_conv && !fail_balance && !fail_iface && !fail_e &&
              !fail_nan && !fail_birth) ? 1 : 0;
    layer2 = (!fail_l2_balance && !fail_l2_tx && !fail_l2_pfa) ? 1 : 0;
    br2_pass = (layer1 && layer2) ? 1 : 0;

    rep = fopen(OUT_DIR "/report/BR2_Report.md", "w");
    if (rep) {
        fprintf(rep, "# BR2 Report — Physical Consistency (Elastic Stage)\n\n");
        fprintf(rep, "**Definition:** `docs/BR2_Definition.md` (Accepted Frozen)\n");
        fprintf(rep, "**Case package:** `docs/BR2_CasePackage.md`\n");
        fprintf(rep, "**Postprocess:** `docs/Prototype_Postprocess_Standard.md` v1.0\n\n");
        fprintf(rep, "```text\n");
        fprintf(rep, "BR2 Geometry Loaded:     YES  (%s)\n", MSH_PATH);
        fprintf(rep, "BR2 Benchmark Loaded:    YES\n");
        fprintf(rep, "Loading:                 ADR015 Rigid Plate Contact\n");
        fprintf(rep, "ADR015 modules untouched: YES\n");
        fprintf(rep, "```\n\n");

        fprintf(rep, "## Topology\n\n");
        fprintf(rep, "```text\n");
        fprintf(rep, "Mesh\n");
        fprintf(rep, "  source = %s\n\n", MSH_PATH);
        fprintf(rep, "Particles\n");
        fprintf(rep, "  total = %d\n", sphere_num);
        fprintf(rep, "  proxy = %d\n", n_proxy);
        fprintf(rep, "  free  = %d\n\n", n_free);
        fprintf(rep, "Bonds\n");
        fprintf(rep, "  total = %d\n", bond_num);
        fprintf(rep, "  PP = %d\n", n_pp);
        fprintf(rep, "  PF = %d\n", n_pf);
        fprintf(rep, "  FF = %d\n", n_ff);
        fprintf(rep, "```\n\n");

        fprintf(rep, "## Layer 1 — Numerical (Inherited ADR014 Phase 3)\n\n");
        fprintf(rep, "| Gate | Value | Result |\n|------|------:|--------|\n");
        fprintf(rep, "| Converged | %d | %s |\n", converged, fail_conv ? "FAIL" : "PASS");
        fprintf(rep, "| Residual | %.6f | %s |\n", residual, fail_balance ? "FAIL" : "PASS");
        fprintf(rep, "| gap_u/u_span | %.6f | %s |\n",
                u_span > 0 ? gap_max / u_span : 0.0, fail_iface ? "FAIL" : "PASS");
        fprintf(rep, "| Energy / No birth | — | %s |\n",
                (fail_e || fail_birth) ? "FAIL" : "PASS");
        fprintf(rep, "| No NaN | — | %s |\n\n", fail_nan ? "FAIL" : "PASS");
        fprintf(rep, "**Layer 1: %s**\n\n", layer1 ? "PASS" : "FAIL");

        fprintf(rep, "## Layer 2 — Physical (BR2)\n\n");
        fprintf(rep, "| Gate | Metric | Result |\n|------|--------|--------|\n");
        fprintf(rep, "| Macroscopic equilibrium (Reaction balance) | "
                "post-ramp bal_ok ratio=%.3f (n=%d/%d), final residual=%.6f | %s |\n",
                bal_ratio, n_bal_ok, n_post, residual,
                fail_l2_balance ? "FAIL" : "PASS");
        fprintf(rep, "| Transmission continuity | "
                "PF>tol & FF>0 ratio=%.3f (n=%d/%d); final PF=%.3e FF=%.3e | %s |\n",
                tx_ratio, n_tx_ok, n_post, pf_f, ff_f,
                fail_l2_tx ? "FAIL" : "PASS");
        fprintf(rep, "| PF active ratio | "
                "n_pf_active>0 ratio=%.3f (n=%d/%d); final n_pf_active=%d | %s |\n\n",
                pfa_ratio, n_pfa_ok, n_post, n_pf_active,
                fail_l2_pfa ? "FAIL" : "PASS");
        fprintf(rep, "**Layer 2: %s**\n\n", layer2 ? "PASS" : "FAIL");

        fprintf(rep, "## Center stress vs Hondros (report only)\n\n");
        fprintf(rep, "Geometric center is DEM void — FEM probe = near-band interface tets "
                "(|y|<%g, %g<|x|<%g).\n\n",
                Y_CUT, BAND_HALF, BAND_HALF + 2.0 * SPACING);
        fprintf(rep, "Absolute P from plate penalty may not match continuum scale; "
                "ratio `sxx/syy` is the P-independent anchor "
                "(Hondros center ratio = -1/3).\n");
        fprintf(rep, "**Hondros absolute error is NOT a PASS gate.**\n\n");
        fprintf(rep, "| Quantity | Value |\n|----------|------:|\n");
        fprintf(rep, "| P | %.6e |\n", P_load);
        fprintf(rep, "| sxx_fem (near-center) | %.6e |\n", sxx_f);
        fprintf(rep, "| syy_fem (near-center) | %.6e |\n", syy_f);
        fprintf(rep, "| sxx_hondros (center analytic) | %.6e |\n", sxx_a);
        fprintf(rep, "| syy_hondros (center analytic) | %.6e |\n", syy_a);
        fprintf(rep, "| err_t | %.4f |\n", err_t);
        fprintf(rep, "| err_c | %.4f |\n", err_c);
        fprintf(rep, "| ratio_fem | %.6f |\n", ratio_fem);
        fprintf(rep, "| ratio_hondros | %.6f |\n", ratio_h);
        fprintf(rep, "| err_ratio | %.4f |\n", err_ratio);
        fprintf(rep, "| n_tet | %d |\n\n", n_stress);
        fprintf(rep, "CSV: `monitor/CenterStress.csv`\n\n");

        fprintf(rep, "## Postprocess export\n\n");
        fprintf(rep, "| Channel | Present |\n|---------|:-------:|\n");
        fprintf(rep, "| history.csv | %s |\n", have_hist ? "YES" : "NO");
        fprintf(rep, "| force_displacement.csv | %s |\n", have_pu ? "YES" : "NO");
        fprintf(rep, "| contact_diagnostics.csv | %s |\n", have_contact ? "YES" : "NO");
        fprintf(rep, "| bond_history.csv | %s |\n", have_bondh ? "YES" : "NO");
        fprintf(rep, "| prototype_history.dat | %s |\n", have_dat ? "YES" : "NO");
        fprintf(rep, "| CenterStress.csv | %s |\n", have_stress ? "YES" : "NO");
        fprintf(rep, "| probe_mid.csv / probe_surface.csv | YES |\n");
        fprintf(rep, "| events/bond_break.csv (header) | %s |\n", have_ev ? "YES" : "NO");
        fprintf(rep, "| VTK Solid/.../Plate + stress_step | %s |\n\n",
                have_vtk ? "YES" : "NO");
        fprintf(rep, "Field dictionary: `Result/BR2/README.md`  \n");
        fprintf(rep, "Observation Spec: `docs/BR2_ObservationSpec.md`\n");
        fprintf(rep, "\nLoading: displacement-controlled rigid platen "
                "(plate_motion ramp); reaction measured.\n");
        fprintf(rep, "\nLine Probe (P1): mid/surface along loading axis at "
                "x=BAND+0.5h (DEM void on x=0). CSV vs Hondros columns included.\n");

        fprintf(rep, "## Success Criterion\n\n");
        fprintf(rep, "> BR2 passes if Layer 1 numerical gates remain satisfied while "
                "Layer 2 confirms physically continuous force transmission and "
                "macroscopic reaction balance under ADR015.\n\n");
        fprintf(rep, "**BR2 VERDICT: %s**\n\n", br2_pass ? "PASS" : "FAIL");
        fprintf(rep, "steps_end=%d  max_ke_tot=%.3e\n", steps_end, max_ke_tot);
        fclose(rep);
    }

    {
        FILE *t = fopen(OUT_DIR "/report/report.txt", "w");
        if (t) {
            fprintf(t, "BR2 Elastic Physical Consistency\n");
            fprintf(t, "Geometry Loaded: YES\nBenchmark Loaded: YES\n");
            fprintf(t, "Layer1=%s Layer2=%s VERDICT=%s\n",
                    layer1 ? "PASS" : "FAIL",
                    layer2 ? "PASS" : "FAIL",
                    br2_pass ? "PASS" : "FAIL");
            fprintf(t, "residual=%.6f gap/u=%.6f tx_ratio=%.3f pfa_ratio=%.3f "
                    "ratio_fem=%.4f err_ratio=%.4f steps=%d\n",
                    residual, u_span > 0 ? gap_max / u_span : 0.0,
                    tx_ratio, pfa_ratio, ratio_fem, err_ratio, steps_end);
            fclose(t);
        }
    }

    printf("[BR2_%s] Layer1=%s Layer2=%s | tx_ratio=%.3f pfa_ratio=%.3f | "
           "ratio_fem=%.3f err_ratio=%.3f | VERDICT %s\n",
           RUN_MODE_NAME, layer1 ? "PASS" : "FAIL", layer2 ? "PASS" : "FAIL",
           tx_ratio, pfa_ratio, ratio_fem, err_ratio,
           br2_pass ? "PASS" : "FAIL");
    fflush(stdout);

#ifdef ROUND21_CANDIDATE_B_PHYSICAL
    {
        int b5 = layer1;
        int b6 = layer2;
        int all = (b4_pass && b5 && b6) ? 1 : 0;
        FILE *fg = fopen(OUT_DIR "/report/physical_gates_b456.csv", "w");
        if (fg) {
            fprintf(fg, "gate,status,detail\n");
            fprintf(fg, "B4_RQ_M1,%s,eps_R=1e-3 N=1 max_active=%d max_reaction=%.8e\n",
                    b4_pass ? "PASS" : "FAIL", rv_max_active, rv_max_reaction);
            fprintf(fg, "B5_Layer1,%s,converged=%d residual=%.6f\n",
                    b5 ? "PASS" : "FAIL", converged, residual);
            fprintf(fg, "B6_Layer2,%s,tx_ratio=%.3f pfa_ratio=%.3f bal_ratio=%.3f\n",
                    b6 ? "PASS" : "FAIL", tx_ratio, pfa_ratio, bal_ratio);
            fprintf(fg, "B4_B5_B6_ALL,%s,\n", all ? "PASS" : "FAIL");
            fclose(fg);
        }
#ifdef ROUND22_MB_MITIGATION
        {
            FILE *gba = fopen(OUT_DIR "/geometry_before_after.csv", "w");
            if (gba) {
                fprintf(gba, "metric,before_MB,after_MB,note\n");
                fprintf(gba, "rep_sphere_count,768,%d,Phase4_baseline_vs_MB\n",
                        g_bnd_rep.n_sphere);
                fprintf(gba, "fem_node_rep_count,768,%d,geom_source=FEM_NODE\n",
                        g_bnd_rep.n_sphere);
                fprintf(gba, "Y_plate_near,,%.16e,RD-k*SPACING k=1\n",
                        RD - 1.0 * SPACING);
                fprintf(gba, "k,,1,frozen\n");
                fprintf(gba, "t0_overlap_active_max,12,%d,from_reaction_track\n",
                        rv_max_active);
                fprintf(gba, "t0_or_max_reaction,1.07702799e+06,%.8e,\n",
                        rv_max_reaction);
                fprintf(gba, "B4,PASS,%s,must_remain_PASS\n",
                        b4_pass ? "PASS" : "FAIL");
                fprintf(gba, "B5,FAIL,%s,\n", b5 ? "PASS" : "FAIL");
                fprintf(gba, "B6,FAIL,%s,\n", b6 ? "PASS" : "FAIL");
                fclose(gba);
            }
            /* user-requested alias */
            {
                FILE *src = fopen(OUT_DIR "/curve/reaction_validation_b4.csv", "r");
                FILE *dst = fopen(OUT_DIR "/curve/contact_validation_b4.csv", "w");
                if (src && dst) {
                    char buf[512];
                    while (fgets(buf, sizeof(buf), src))
                        fputs(buf, dst);
                }
                if (src) fclose(src);
                if (dst) fclose(dst);
            }
        }
#endif
#ifdef ROUND22_MA_MITIGATION
        {
            FILE *gs = fopen(OUT_DIR "/geometry_ma_summary.csv", "w");
            if (gs) {
                fprintf(gs, "metric,before_MA_MB_baseline,after_MA,note\n");
                fprintf(gs, "alpha,,0.5,Frozen_for_First_Probe_not_optimal\n");
                fprintf(gs, "R0,%.16e,%.16e,baseline_vs_MA1\n",
                        0.5 * SPACING, CAND_B_REP_RADIUS);
                fprintf(gs, "rep_sphere_count,36,%d,MB_filter_kept\n",
                        g_bnd_rep.n_sphere);
                fprintf(gs, "active_contact_count,12,%d,see_active_contact_identity\n",
                        ma_t0_active > 0 ? ma_t0_active : rv_max_active);
                fprintf(gs, "max_penetration,8.12291828e-04,%.8e,MB_t0_vs_MA_t0\n",
                        ma_t0_max_pen);
                fprintf(gs, "mean_penetration,,%.8e,active_only_MA_t0\n",
                        ma_t0_mean_pen);
                fprintf(gs, "t0_initial_reaction,1.07702799e+06,%.8e,\n",
                        ma_t0_reaction > 0.0 ? ma_t0_reaction : rv_max_reaction);
                fprintf(gs, "B4,PASS,%s,must_remain_PASS\n",
                        b4_pass ? "PASS" : "FAIL");
                fprintf(gs, "B5,FAIL,%s,\n", b5 ? "PASS" : "FAIL");
                fprintf(gs, "B6,FAIL,%s,\n", b6 ? "PASS" : "FAIL");
                fclose(gs);
            }
            /* Refresh per-Rep identity table with final reaction if t0 missed */
            if (!ma_diag_written) {
                active_pen_stats(&g_ir, &ma_t0_max_pen, &ma_t0_mean_pen,
                                 &ma_t0_active);
                ma_t0_reaction = rv_max_reaction;
                write_ma_geometry_before_after(
                    OUT_DIR "/geometry_before_after.csv",
                    &g_bnd_rep, &g_ir,
                    ma_t0_max_pen, ma_t0_mean_pen, ma_t0_reaction);
                write_ma_active_contact_ids(
                    OUT_DIR "/active_contact_identity.csv", &g_ir);
            }
            {
                FILE *src = fopen(OUT_DIR "/curve/reaction_validation_b4.csv", "r");
                FILE *dst = fopen(OUT_DIR "/curve/contact_validation_b4.csv", "w");
                if (src && dst) {
                    char buf[512];
                    while (fgets(buf, sizeof(buf), src))
                        fputs(buf, dst);
                }
                if (src) fclose(src);
                if (dst) fclose(dst);
            }
        }
#endif
        printf("[Phase4-B456] B4=%s B5=%s B6=%s | ALL=%s\n",
               b4_pass ? "PASS" : "FAIL",
               b5 ? "PASS" : "FAIL",
               b6 ? "PASS" : "FAIL",
               all ? "PASS" : "FAIL");
        fflush(stdout);
        free(g_tet_phys); free(g_x0); free(g_y0); free(g_z0);
        free(s_x0); free(s_y0); free(s_z0);
        boundary_representation_free(&g_bnd_rep);
        interaction_result_free(&g_ir);
        rigid_display_clear(&g_plates);
        prototype_finalize();
        return all ? 0 : 1;
    }
#endif

    free(g_tet_phys); free(g_x0); free(g_y0); free(g_z0);
    free(s_x0); free(s_y0); free(s_z0);
    boundary_representation_free(&g_bnd_rep);
    interaction_result_free(&g_ir);
    rigid_display_clear(&g_plates);
    prototype_finalize();
    return br2_pass ? 0 : 1;
}
