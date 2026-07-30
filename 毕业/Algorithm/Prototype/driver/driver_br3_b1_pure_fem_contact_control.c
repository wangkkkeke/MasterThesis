/*
 * BR3-B.1 — Pure FEM Contact Control
 *
 * Causal question: Is P_pure << P_cpl mainly due to penalty wall contact loss?
 *
 * Case A: Penalty baseline (top+bottom walls) — same Pure FEM as BR3-B Phase A
 * Case B: Dirichlet top (prescribed uy on top patch) + bottom penalty wall only
 *
 * Result/BR3_B1/
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifndef NAN
#define NAN (0.0 / 0.0)
#endif

#include "proto_api.h"
#include "fem_setup.h"
#include "mesh_import.h"
#include "contact_wall.h"

#define RD          0.050
#define SPACING     0.005
#define THETA_C_DEG 25.0

#define DT           1.0e-8
#define MAX_STEPS    600000
#define T_RAMP       4.0e-3
#define PRINT_EVERY  50000
#define DISP_MAX     (-1.0e-5)

/* From BR3-B report (Result/BR3_B/report.txt / load_mismatch.txt). */
static const double P_CPL_REF = 5.28e4;

static const int FEM_IDS_PURE[3] = {1, 2, 3};

static double *g_x0, *g_y0, *g_z0;
static int *g_tet_phys;
static double g_E, g_nu;
static WallContact *g_top, *g_bot;

typedef struct {
    double sxx_sum, sxx_max;
    double s1_sum, s1_max;
    int n;
} CenterStats;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\BR3_B1 mkdir Result\\BR3_B1");
    system("if not exist Result\\BR3_B1\\CaseA_penalty mkdir Result\\BR3_B1\\CaseA_penalty");
    system("if not exist Result\\BR3_B1\\CaseB_dirichlet mkdir Result\\BR3_B1\\CaseB_dirichlet");
    system("if not exist Result\\BR3_B1\\compare mkdir Result\\BR3_B1\\compare");
#else
    system("mkdir -p Result/BR3_B1/CaseA_penalty Result/BR3_B1/CaseB_dirichlet Result/BR3_B1/compare");
#endif
}

static void clear_node_force(void)
{
    int i;
    for (i = 0; i < node_num; ++i) node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
}

static double disc_profile(double x, double z, void *ctx)
{
    double sign = *(double *)ctx;
    double val = RD * RD - x * x;
    (void)z;
    if (val < 0.0) val = 0.0;
    return sign * sqrt(val);
}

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

static void principals_2d(double sxx, double syy, double sxy,
                          double *p1, double *p3)
{
    double mid = 0.5 * (sxx + syy);
    double rad = sqrt(0.25 * (sxx - syy) * (sxx - syy) + sxy * sxy);
    *p1 = mid + rad;
    *p3 = mid - rad;
}

static void center_stats_init(CenterStats *c)
{
    c->sxx_sum = 0.0;
    c->sxx_max = -1.0e300;
    c->s1_sum = 0.0;
    c->s1_max = -1.0e300;
    c->n = 0;
}

static void center_stats_add(CenterStats *c, double sxx, double s1)
{
    c->sxx_sum += sxx;
    c->s1_sum += s1;
    if (sxx > c->sxx_max) c->sxx_max = sxx;
    if (s1 > c->s1_max) c->s1_max = s1;
    c->n++;
}

static void free_ref_geo(void)
{
    free(g_tet_phys); g_tet_phys = NULL;
    free(g_x0); g_x0 = NULL;
    free(g_y0); g_y0 = NULL;
    free(g_z0); g_z0 = NULL;
}

static int alloc_ref_geo(void)
{
    int i;
    g_x0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    if (!g_x0 || !g_y0 || !g_z0) return -1;
    for (i = 0; i < node_num; ++i) {
        g_x0[i] = node_x[i]; g_y0[i] = node_y[i]; g_z0[i] = node_z[i];
    }
    return 0;
}

static void setup_walls(WallContact *top, WallContact *bottom,
                        double kn_wall, double x_half,
                        const double *sign_pos, const double *sign_neg)
{
    memset(top, 0, sizeof(*top));
    top->id = "Top"; top->normal_sign = -1;
    top->profile = disc_profile; top->profile_ctx = (void *)sign_pos;
    top->kn = kn_wall; top->disp_max = DISP_MAX; top->t_ramp = T_RAMP;
    top->x_lo = -x_half; top->x_hi = x_half;

    memset(bottom, 0, sizeof(*bottom));
    bottom->id = "Bottom"; bottom->normal_sign = 1;
    bottom->profile = disc_profile; bottom->profile_ctx = (void *)sign_neg;
    bottom->kn = kn_wall; bottom->disp_max = 0.0; bottom->t_ramp = T_RAMP;
    bottom->x_lo = -x_half; bottom->x_hi = x_half;

    wall_contact_reset(top);
    wall_contact_reset(bottom);
}

static double seat_wall_to_fem(WallContact *w)
{
    int i, found = 0;
    double seat = (w->normal_sign < 0) ? -1.0e300 : 1.0e300;
    for (i = 0; i < node_num; ++i) {
        double x = node_x[i], y = node_y[i], z = node_z[i];
        double wall0, cand;
        if (x < w->x_lo || x > w->x_hi) continue;
        wall0 = (w->profile ? w->profile(x, z, w->profile_ctx) : 0.0) + w->y_ref;
        cand = y - wall0;
        if (w->normal_sign < 0) {
            if (cand > seat) { seat = cand; found = 1; }
        } else {
            if (cand < seat) { seat = cand; found = 1; }
        }
    }
    if (!found) return 0.0;
    w->y_ref += seat;
    if (w->normal_sign < 0)
        w->y_ref -= 1.0e-6;
    else
        w->y_ref += 1.0e-6;
    return seat;
}

static double wall_P(const WallContact *w)
{
    return w->reaction_fem + w->reaction_dem;
}

static void run_pure_fem_penalty_step(void)
{
    wall_contact_advance(g_top, proto_time);
    wall_contact_advance(g_bot, proto_time);
    clear_node_force();
    wall_contact_apply_to_fem(g_top);
    wall_contact_apply_to_fem(g_bot);
    fem_step();
}

static void collect_center(CenterStats *st)
{
    int t;
    double stress[6], p1, p3, cx_tet, cy_tet;
    const double cx = 0.1 * RD, cy = 0.1 * RD;
    center_stats_init(st);
    for (t = 0; t < tet_num; ++t) {
        if (tet_stress_voigt(t, stress) != 0) continue;
        principals_2d(stress[0], stress[1], stress[3], &p1, &p3);
        cx_tet = 0.25 * (g_x0[tet_node1[t]] + g_x0[tet_node2[t]]
                       + g_x0[tet_node3[t]] + g_x0[tet_node4[t]]);
        cy_tet = 0.25 * (g_y0[tet_node1[t]] + g_y0[tet_node2[t]]
                       + g_y0[tet_node3[t]] + g_y0[tet_node4[t]]);
        if (fabs(cx_tet) < cx && fabs(cy_tet) < cy)
            center_stats_add(st, stress[0], p1);
    }
}

static void write_stress_center(const char *path, const CenterStats *st)
{
    FILE *fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "mean_sxx,max_sxx,mean_s1,max_s1,n\n");
    fprintf(fp, "%.8e,%.8e,%.8e,%.8e,%d\n",
            st->n ? st->sxx_sum / st->n : NAN,
            st->n ? st->sxx_max : NAN,
            st->n ? st->s1_sum / st->n : NAN,
            st->n ? st->s1_max : NAN,
            st->n);
    fclose(fp);
}

static int mark_top_patch(char *is_top, double x_half, const double *sign_pos)
{
    int i, n = 0;
    for (i = 0; i < node_num; ++i) {
        double y0 = g_y0[i];
        double prof = disc_profile(g_x0[i], g_z0[i], (void *)sign_pos);
        is_top[i] = 0;
        if (fabs(g_x0[i]) > x_half) continue;
        if (y0 <= 0.0) continue;
        if ((prof - y0) >= 1.5 * SPACING) continue;
        is_top[i] = 1;
        n++;
    }
    return n;
}

static double ramp_uy(double t)
{
    double r = (t < T_RAMP) ? (t / T_RAMP) : 1.0;
    return DISP_MAX * r;
}

static double sum_top_reaction(const char *is_top)
{
    int i;
    double P = 0.0;
    for (i = 0; i < node_num; ++i) {
        if (!is_top[i]) continue;
        P += fabs(node_fy[i]);
    }
    return P;
}

static int run_case_a(double x_half, const double *sign_pos, const double *sign_neg,
                      double kn_wall, double E, double nu, double rho, double fem_damp,
                      double *P_t0, double *P_plat, CenterStats *st)
{
    WallContact top, bottom;
    FILE *fl, *fc;
    int step;
    double seat_t, seat_b;

    printf("[BR3-B1] Case A: Penalty baseline (top+bottom walls)\n");
    if (prototype_initialize(16384, 32768, 0, 0) != 0) return 1;
    g_tet_phys = (int *)malloc(sizeof(int) * 32768);
    if (!g_tet_phys) { prototype_finalize(); return 1; }
    if (mesh_import_gmsh("gmsh/brazilian/disk_br1.msh", FEM_IDS_PURE, 3, g_tet_phys) != 0) {
        prototype_finalize(); return 1;
    }
    sphere_num = 0;
    bond_num = 0;
    if (alloc_ref_geo() != 0) { free_ref_geo(); prototype_finalize(); return 1; }

    setup_walls(&top, &bottom, kn_wall, x_half, sign_pos, sign_neg);
    seat_t = seat_wall_to_fem(&top);
    seat_b = seat_wall_to_fem(&bottom);
    printf("[BR3-B1][A] wall seat FEM: top=%.3e bottom=%.3e\n", seat_t, seat_b);
    top.gap_tol = bottom.gap_tol = 0.0;

    wall_contact_advance(&top, 0.0);
    wall_contact_advance(&bottom, 0.0);
    wall_contact_apply_to_fem(&top);
    wall_contact_apply_to_fem(&bottom);
    clear_node_force();
    printf("[BR3-B1][A] contacts after seat: top=%d bot=%d max_pen=%.3e\n",
           top.contacts_fem, bottom.contacts_fem, top.max_pen_fem);

    fem_set_material(E, nu, rho);
    fem_set_damping(fem_damp);
    if (fem_setup_from_current_mesh() != 0) {
        free_ref_geo(); prototype_finalize(); return 1;
    }
    proto_dt = DT;
    proto_time = 0.0;
    g_top = &top;
    g_bot = &bottom;

    fl = fopen("Result/BR3_B1/CaseA_penalty/load_curve.csv", "w");
    fc = fopen("Result/BR3_B1/CaseA_penalty/contact.csv", "w");
    if (!fl || !fc) {
        if (fl) fclose(fl);
        if (fc) fclose(fc);
        free_ref_geo(); prototype_finalize(); return 1;
    }
    fprintf(fl, "step,t,P,reaction_fem\n");
    fprintf(fc, "step,t,contacts_top,contacts_bot,max_pen_top,max_pen_bot\n");

    *P_t0 = 0.0;
    for (step = 0; step <= MAX_STEPS; ++step) {
        run_pure_fem_penalty_step();
        if (step % PRINT_EVERY == 0) {
            double P = wall_P(&top);
            fprintf(fl, "%d,%.8e,%.8e,%.8e\n",
                    step, proto_time, P, top.reaction_fem);
            fprintf(fc, "%d,%.8e,%d,%d,%.8e,%.8e\n",
                    step, proto_time,
                    top.contacts_fem, bottom.contacts_fem,
                    top.max_pen_fem, bottom.max_pen_fem);
            fflush(fl); fflush(fc);
            printf("[BR3-B1][A] step=%d t=%.3e P=%.3e contacts=%d\n",
                   step, proto_time, P, top.contacts_fem);
            if (step == 0) *P_t0 = P;
        }
        proto_time += proto_dt;
    }
    *P_plat = wall_P(&top);
    fclose(fl);
    fclose(fc);

    collect_center(st);
    write_stress_center("Result/BR3_B1/CaseA_penalty/stress_center.csv", st);
    printf("[BR3-B1] Case A done: P_t0=%.6e P_plat=%.6e n_center=%d\n",
           *P_t0, *P_plat, st->n);

    free_ref_geo();
    prototype_finalize();
    return 0;
}

static int run_case_b(double x_half, const double *sign_pos, const double *sign_neg,
                      double kn_wall, double E, double nu, double rho, double fem_damp,
                      double *P_t0, double *P_plat, CenterStats *st, int *n_top_out)
{
    WallContact top_unused, bottom;
    char *is_top;
    FILE *fl, *fr;
    int step, n_top;
    double seat_b, uy;

    printf("[BR3-B1] Case B: Dirichlet top + bottom penalty wall\n");
    if (prototype_initialize(16384, 32768, 0, 0) != 0) return 1;
    g_tet_phys = (int *)malloc(sizeof(int) * 32768);
    if (!g_tet_phys) { prototype_finalize(); return 1; }
    if (mesh_import_gmsh("gmsh/brazilian/disk_br1.msh", FEM_IDS_PURE, 3, g_tet_phys) != 0) {
        prototype_finalize(); return 1;
    }
    sphere_num = 0;
    bond_num = 0;
    if (alloc_ref_geo() != 0) { free_ref_geo(); prototype_finalize(); return 1; }

    is_top = (char *)calloc((size_t)node_num, sizeof(char));
    if (!is_top) { free_ref_geo(); prototype_finalize(); return 1; }
    n_top = mark_top_patch(is_top, x_half, sign_pos);
    *n_top_out = n_top;
    printf("[BR3-B1][B] top patch nodes=%d\n", n_top);

    /* Top wall object unused for contact; keep bottom only. */
    setup_walls(&top_unused, &bottom, kn_wall, x_half, sign_pos, sign_neg);
    (void)top_unused;
    seat_b = seat_wall_to_fem(&bottom);
    printf("[BR3-B1][B] wall seat FEM: bottom=%.3e (top=Dirichlet)\n", seat_b);
    bottom.gap_tol = 0.0;

    wall_contact_advance(&bottom, 0.0);
    wall_contact_apply_to_fem(&bottom);
    clear_node_force();
    printf("[BR3-B1][B] contacts after seat: bot=%d max_pen=%.3e\n",
           bottom.contacts_fem, bottom.max_pen_fem);

    fem_set_material(E, nu, rho);
    fem_set_damping(fem_damp);
    if (fem_setup_from_current_mesh() != 0) {
        free(is_top); free_ref_geo(); prototype_finalize(); return 1;
    }
    proto_dt = DT;
    proto_time = 0.0;
    g_bot = &bottom;

    fl = fopen("Result/BR3_B1/CaseB_dirichlet/load_curve.csv", "w");
    fr = fopen("Result/BR3_B1/CaseB_dirichlet/reaction.csv", "w");
    if (!fl || !fr) {
        if (fl) fclose(fl);
        if (fr) fclose(fr);
        free(is_top); free_ref_geo(); prototype_finalize(); return 1;
    }
    fprintf(fl, "step,t,uy,P\n");
    fprintf(fr, "step,t,uy,P,n_top_nodes\n");

    *P_t0 = 0.0;
    for (step = 0; step <= MAX_STEPS; ++step) {
        int i;
        double P;

        uy = ramp_uy(proto_time);
        fem_clear_bc();
        for (i = 0; i < node_num; ++i) {
            if (!is_top[i]) continue;
            fem_set_ref_position(i, g_x0[i], g_y0[i] + uy, g_z0[i]);
            fem_fix_node(i);
        }

        clear_node_force();
        wall_contact_advance(&bottom, proto_time);
        wall_contact_apply_to_fem(&bottom);
        fem_step();
        P = sum_top_reaction(is_top);

        if (step % PRINT_EVERY == 0) {
            fprintf(fl, "%d,%.8e,%.8e,%.8e\n", step, proto_time, uy, P);
            fprintf(fr, "%d,%.8e,%.8e,%.8e,%d\n",
                    step, proto_time, uy, P, n_top);
            fflush(fl); fflush(fr);
            printf("[BR3-B1][B] step=%d t=%.3e uy=%.3e P=%.3e\n",
                   step, proto_time, uy, P);
            if (step == 0) *P_t0 = P;
        }
        proto_time += proto_dt;
    }
    *P_plat = sum_top_reaction(is_top);
    fclose(fl);
    fclose(fr);

    collect_center(st);
    write_stress_center("Result/BR3_B1/CaseB_dirichlet/stress_center.csv", st);
    printf("[BR3-B1] Case B done: P_t0=%.6e P_plat=%.6e n_center=%d\n",
           *P_t0, *P_plat, st->n);

    free(is_top);
    free_ref_geo();
    prototype_finalize();
    return 0;
}

static void write_compare(double Pa_t0, double Pa_plat, const CenterStats *sta,
                          double Pb_t0, double Pb_plat, const CenterStats *stb,
                          int n_top)
{
    FILE *fp, *rep;
    const char *situation;
    const char *notes_a;
    const char *notes_b;
    int sit_A;

    (void)n_top;

    /* Situation A: Dirichlet recovers ~P_cpl and penalty stays low. */
    sit_A = (Pb_plat > 0.3 * P_CPL_REF) && (Pa_plat < 0.3 * Pb_plat);
    if (sit_A) {
        situation = "Situation A";
        notes_a = "P_penalty << P_dirichlet; contact artifact candidate";
        notes_b = "P_dirichlet near P_cpl_ref; penalty wall loss likely";
    } else if (Pb_plat < 0.3 * P_CPL_REF) {
        situation = "Situation B";
        notes_a = "penalty still low";
        notes_b = "P_dirichlet still low; not wall alone — load-path audit";
    } else {
        situation = "Ambiguous";
        notes_a = "see report";
        notes_b = "see report";
    }

    fp = fopen("Result/BR3_B1/compare/P_compare.csv", "w");
    if (fp) {
        fprintf(fp, "case,P_plateau,P_t0,notes\n");
        fprintf(fp, "penalty,%.8e,%.8e,%s\n", Pa_plat, Pa_t0, notes_a);
        fprintf(fp, "dirichlet,%.8e,%.8e,%s\n", Pb_plat, Pb_t0, notes_b);
        fprintf(fp, "P_cpl_ref,%.8e,,from BR3-B report (load_mismatch.txt)\n",
                P_CPL_REF);
        fclose(fp);
    }

    fp = fopen("Result/BR3_B1/compare/sigma_compare.csv", "w");
    if (fp) {
        fprintf(fp, "case,mean_sxx,max_sxx,mean_s1,max_s1,n\n");
        fprintf(fp, "penalty,%.8e,%.8e,%.8e,%.8e,%d\n",
                sta->n ? sta->sxx_sum / sta->n : NAN,
                sta->n ? sta->sxx_max : NAN,
                sta->n ? sta->s1_sum / sta->n : NAN,
                sta->n ? sta->s1_max : NAN,
                sta->n);
        fprintf(fp, "dirichlet,%.8e,%.8e,%.8e,%.8e,%d\n",
                stb->n ? stb->sxx_sum / stb->n : NAN,
                stb->n ? stb->sxx_max : NAN,
                stb->n ? stb->s1_sum / stb->n : NAN,
                stb->n ? stb->s1_max : NAN,
                stb->n);
        fclose(fp);
    }

    rep = fopen("Result/BR3_B1/compare/report.txt", "w");
    if (!rep) return;
    fprintf(rep, "BR3-B.1 Pure FEM Contact Control\n");
    fprintf(rep, "================================\n\n");
    fprintf(rep, "Causal question: Is P_pure << P_cpl mainly due to penalty wall contact loss?\n\n");
    fprintf(rep, "Reference: P_cpl_ref = %.6e  (source: BR3-B report / load_mismatch.txt)\n\n",
            P_CPL_REF);
    fprintf(rep, "Loads:\n");
    fprintf(rep, "  Case A penalty:   P_t0=%.6e  P_plateau=%.6e\n", Pa_t0, Pa_plat);
    fprintf(rep, "  Case B Dirichlet: P_t0=%.6e  P_plateau=%.6e\n", Pb_t0, Pb_plat);
    fprintf(rep, "  P_penalty/P_dirichlet = %.4f\n",
            (fabs(Pb_plat) > 1.0e-30) ? Pa_plat / Pb_plat : 0.0);
    fprintf(rep, "  P_dirichlet/P_cpl_ref = %.4f\n\n",
            (fabs(P_CPL_REF) > 1.0e-30) ? Pb_plat / P_CPL_REF : 0.0);
    fprintf(rep, "Classification: %s\n", situation);
    if (sit_A) {
        fprintf(rep,
                "  Situation A: P_dirichlet ~ P_cpl and P_penalty << P_dirichlet\n"
                "  => Pure FEM low load is primarily a penalty-wall contact artifact.\n");
    } else if (Pb_plat < 0.3 * P_CPL_REF) {
        fprintf(rep,
                "  Situation B: P_dirichlet still low vs P_cpl_ref\n"
                "  => Not explained by top wall penalty alone; need load-path audit.\n");
    } else {
        fprintf(rep, "  Ambiguous: ratios do not cleanly match A or B thresholds.\n");
    }
    fprintf(rep, "\nCenter stress (|x|,|y|<0.1 Rd):\n");
    fprintf(rep, "  penalty:   n=%d mean_sxx=%.3e max_sxx=%.3e mean_s1=%.3e max_s1=%.3e\n",
            sta->n,
            sta->n ? sta->sxx_sum / sta->n : 0.0,
            sta->n ? sta->sxx_max : 0.0,
            sta->n ? sta->s1_sum / sta->n : 0.0,
            sta->n ? sta->s1_max : 0.0);
    fprintf(rep, "  dirichlet: n=%d mean_sxx=%.3e max_sxx=%.3e mean_s1=%.3e max_s1=%.3e\n",
            stb->n,
            stb->n ? stb->sxx_sum / stb->n : 0.0,
            stb->n ? stb->sxx_max : 0.0,
            stb->n ? stb->s1_sum / stb->n : 0.0,
            stb->n ? stb->s1_max : 0.0);
    fprintf(rep, "\nOutputs: Result/BR3_B1/\n");
    fprintf(rep, "Frozen: kn, packing, SYNC, dt, mesh, wall angle (unchanged).\n");
    fclose(rep);
}

int main(void)
{
    const double rho = 2000.0;
    const double E = 60.0e9, nu = 0.20;
    const double fem_damp = 200.0;
    const double kn_wall = E * SPACING;
    const double sign_pos = 1.0, sign_neg = -1.0;
    const double x_half = RD * sin(THETA_C_DEG * M_PI / 180.0);

    double Pa_t0 = 0.0, Pa_plat = 0.0;
    double Pb_t0 = 0.0, Pb_plat = 0.0;
    CenterStats sta, stb;
    int n_top = 0;

    printf("[BR3-B1] Pure FEM Contact Control\n");
    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    g_E = E; g_nu = nu;
    center_stats_init(&sta);
    center_stats_init(&stb);

    if (run_case_a(x_half, &sign_pos, &sign_neg, kn_wall, E, nu, rho, fem_damp,
                   &Pa_t0, &Pa_plat, &sta) != 0) {
        fprintf(stderr, "[BR3-B1] Case A failed\n");
        return 1;
    }
    if (run_case_b(x_half, &sign_pos, &sign_neg, kn_wall, E, nu, rho, fem_damp,
                   &Pb_t0, &Pb_plat, &stb, &n_top) != 0) {
        fprintf(stderr, "[BR3-B1] Case B failed\n");
        return 1;
    }

    write_compare(Pa_t0, Pa_plat, &sta, Pb_t0, Pb_plat, &stb, n_top);
    printf("[BR3-B1] done. P_pen=%.3e P_dir=%.3e P_cpl_ref=%.3e -> Result/BR3_B1/\n",
           Pa_plat, Pb_plat, P_CPL_REF);
    return 0;
}
