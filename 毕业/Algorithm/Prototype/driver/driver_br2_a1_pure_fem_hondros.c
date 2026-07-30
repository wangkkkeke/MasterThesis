/*
 * BR2-A1 — Pure FEM Brazilian disc vs Hondros (ADR015 Rigid Plate)
 * See docs/BR2_A1_PureFEM_Case.md
 *
 * Full-disk FEM (IDs 1,2,3) so geometric center exists.
 * NO spheres / bonds / dem_boundary_completion / coupling_step.
 * Does NOT modify contact_plate.c.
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
#include "body_types.h"
#include "contact_plate.h"
#include "fem_setup.h"
#include "vtk_detail.h"

#define RD          0.050
#define DIAMETER    (2.0 * RD)
#define THICKNESS   0.005
#define SPACING     0.005
#define PLATE_GAP   1.0e-4
#define THETA_C_DEG 25.0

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
#define RESIDUAL_TOL       0.02

#define MSH_PATH "gmsh/brazilian/disk_br15.msh"
#define OUT_DIR  "Result/BR2_A1"

static const int FEM_IDS[3] = {1, 2, 3};

static int *g_tet_phys = NULL;
static double *g_x0 = NULL, *g_y0 = NULL, *g_z0 = NULL;
static PlateContact *g_top = NULL, *g_bot = NULL;
static double g_E = 60.0e9, g_nu = 0.20;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\BR2_A1 mkdir Result\\BR2_A1");
    system("if not exist Result\\BR2_A1\\curve mkdir Result\\BR2_A1\\curve");
    system("if not exist Result\\BR2_A1\\monitor mkdir Result\\BR2_A1\\monitor");
    system("if not exist Result\\BR2_A1\\vtk mkdir Result\\BR2_A1\\vtk");
    system("if not exist Result\\BR2_A1\\report mkdir Result\\BR2_A1\\report");
    system("if not exist Result\\BR2_A1\\debug mkdir Result\\BR2_A1\\debug");
#else
    system("mkdir -p Result/BR2_A1/curve Result/BR2_A1/monitor Result/BR2_A1/vtk "
           "Result/BR2_A1/report Result/BR2_A1/debug");
#endif
}

static void clear_node_force(void)
{
    int i;
    for (i = 0; i < node_num; ++i)
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
}

static void zero_node_velocities(void)
{
    int i;
    for (i = 0; i < node_num; ++i)
        node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
}

static int any_nan(void)
{
    int i;
    for (i = 0; i < node_num; ++i)
        if (!isfinite(node_x[i]) || !isfinite(node_vx[i])) return 1;
    return 0;
}

/* Dedicated pure-FEM LAG-style step (no DEM / coupling_step). */
static void pure_fem_plate_step(void)
{
    plate_contact_advance(g_top, proto_time);
    plate_contact_advance(g_bot, proto_time);
    clear_node_force();
    plate_contact_apply_to_fem(g_top, NULL);
    plate_contact_apply_to_fem(g_bot, NULL);
    fem_step();
}

/* Local copy of BR3-B / BR2 Voigt stress (reference coords g_x0). */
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

/* Geometric center window: |cx|<0.1*RD, |cy|<0.1*RD */
static void sample_center_fem(double *sxx_mean, double *syy_mean, int *n_tet)
{
    int t, n = 0;
    double sum_xx = 0.0, sum_yy = 0.0;
    double lim = 0.1 * RD;
    for (t = 0; t < tet_num; ++t) {
        int n1 = tet_node1[t], n2 = tet_node2[t];
        int n3 = tet_node3[t], n4 = tet_node4[t];
        double cx, cy, stress[6];
        cx = 0.25 * (g_x0[n1] + g_x0[n2] + g_x0[n3] + g_x0[n4]);
        cy = 0.25 * (g_y0[n1] + g_y0[n2] + g_y0[n3] + g_y0[n4]);
        if (fabs(cx) >= lim || fabs(cy) >= lim) continue;
        if (tet_stress_voigt(t, stress) != 0) continue;
        sum_xx += stress[0];
        sum_yy += stress[1];
        n++;
    }
    *n_tet = n;
    *sxx_mean = n ? sum_xx / (double)n : 0.0;
    *syy_mean = n ? sum_yy / (double)n : 0.0;
}

static void hondros_on_diameter(double P, double y, double alpha,
                                double *sxx_a, double *syy_a)
{
    double R = RD, tck = THICKNESS;
    double eta, eta2, eta4, s2a, c2a, denom, term, at, pref;
    double lim_xx = P / (M_PI * R * tck);
    double lim_yy = -3.0 * P / (M_PI * R * tck);
    if (alpha < 1.0e-8) { *sxx_a = lim_xx; *syy_a = lim_yy; return; }
    eta = y / R; eta2 = eta * eta; eta4 = eta2 * eta2;
    if (fabs(1.0 - eta2) < 1.0e-10 || fabs(eta) > 0.999) {
        *sxx_a = lim_xx; *syy_a = lim_yy; return;
    }
    s2a = sin(2.0 * alpha); c2a = cos(2.0 * alpha);
    denom = 1.0 - 2.0 * eta2 * c2a + eta4;
    if (fabs(denom) < 1.0e-30) { *sxx_a = lim_xx; *syy_a = lim_yy; return; }
    term = (1.0 - eta2) * s2a / denom;
    at = atan(((1.0 + eta2) / (1.0 - eta2)) * tan(alpha));
    pref = P / (M_PI * R * tck * alpha);
    *sxx_a = pref * (term + at);
    *syy_a = -pref * (term - at);
}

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
        double sum_xx = 0.0, sum_yy = 0.0, sxx_f = 0.0, syy_f = 0.0;
        double sxx_a = 0.0, syy_a = 0.0;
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
            sum_xx += stress[0]; sum_yy += stress[1]; n++;
        }
        if (n > 0) { sxx_f = sum_xx / (double)n; syy_f = sum_yy / (double)n; }
        hondros_on_diameter(P, y, alpha, &sxx_a, &syy_a);
        fprintf(fp, "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%d,%.8e,%.8e\n",
                y, y / RD, sxx_f, syy_f, sxx_a, syy_a, n, xq, zq);
    }
    fclose(fp);
    printf("[BR2-A1] wrote %s (line probe)\n", path);
}

/* Classic diametral line-load approx along y=0:
 *   σx(x,0) = (2P/(π D t)) * (D^2 - 4 x^2) / (D^2 + 4 x^2)
 * reduces to center σ_t at x=0. */
static double hondros_sxx_y0(double P, double x)
{
    double D2 = DIAMETER * DIAMETER;
    double x2 = 4.0 * x * x;
    double den = D2 + x2;
    if (den < 1.0e-30) return 0.0;
    return (2.0 * P / (M_PI * DIAMETER * THICKNESS)) * (D2 - x2) / den;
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

static void write_vtk_solid(int step)
{
    char path[256];
    double *sxx = NULL, *syy = NULL, *sxy = NULL;
    int t;
    sprintf(path, OUT_DIR "/vtk/Solid_step_%06d.vtk", step);
    vtk_write_mesh_region(path, g_tet_phys, g_x0, g_y0, g_z0);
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

static void write_profile_y0(const char *path, double P)
{
    FILE *fp;
    int t;
    double y_cut = 0.5 * SPACING;
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "x,y,sxx_fem,sxx_hondros_line\n");
    for (t = 0; t < tet_num; ++t) {
        int n1 = tet_node1[t], n2 = tet_node2[t];
        int n3 = tet_node3[t], n4 = tet_node4[t];
        double cx, cy, stress[6], sxx_a;
        cx = 0.25 * (g_x0[n1] + g_x0[n2] + g_x0[n3] + g_x0[n4]);
        cy = 0.25 * (g_y0[n1] + g_y0[n2] + g_y0[n3] + g_y0[n4]);
        if (fabs(cy) >= y_cut) continue;
        if (tet_stress_voigt(t, stress) != 0) continue;
        sxx_a = hondros_sxx_y0(P, cx);
        fprintf(fp, "%.8e,%.8e,%.8e,%.8e\n", cx, cy, stress[0], sxx_a);
    }
    fclose(fp);
}

int main(void)
{
    const double rho = 2000.0;
    const double E = 60.0e9;
    const double nu = 0.20;
    const double fem_damp = 200.0;
    const double kn_plate = E * SPACING;
    const double disp_close = PLATE_GAP + 1.0e-5;

    ProtoBody bodies[PROTO_MAX_BODY];
    int n_body = 0;
    PlateContact top, bottom;
    FILE *csv, *stress_fp, *rep;
    int i, step, steps_end = 0;
    int converged = 0;
    int fail_nan = 0, fail_birth = 0, fail_conv = 0, fail_balance = 0;
    int settle_streak = 0, react_streak = 0, have_prev_check = 0;
    int have_hist = 0, have_stress = 0, have_vtk = 0, have_profile = 0;
    double ke_fem = 0, se_fem = 0, relres;
    double ke_prev = 1.0e300, max_ke_tot = 0.0;
    double R_top = 0, R_bot = 0, R_bot_prev = 0;
    double residual = 0, load = 0, disp = 0, P_load = 0;
    double sxx_f = 0, syy_f = 0, sxx_a = 0, syy_a = 0;
    double err_t = 0, err_c = 0, ratio_fem = 0, ratio_h = -1.0 / 3.0, err_ratio = 0;
    int n_stress = 0;
    int a1_ok = 0;

    g_E = E; g_nu = nu;
    body_registry_br15(bodies, &n_body);
    ensure_dirs();

    printf("[BR2-A1] Pure FEM Brazilian vs Hondros | ADR015 Rigid Plate\n");
    printf("[BR2-A1] Mesh: %s | FEM IDs={1,2,3} | spheres=0 bonds=0\n", MSH_PATH);
    printf("[BR2-A1] Out: %s/{curve,monitor,vtk,report,debug}\n", OUT_DIR);
    fflush(stdout);

    if (prototype_initialize(16384, 32768, 0, 0) != 0) return 1;
    sphere_num = 0;
    bond_num = 0;

    g_tet_phys = (int *)malloc(sizeof(int) * 32768);
    if (!g_tet_phys) { prototype_finalize(); return 1; }
    if (mesh_import_gmsh(MSH_PATH, FEM_IDS, 3, g_tet_phys) != 0) {
        prototype_finalize(); return 1;
    }
    g_x0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    if (!g_x0 || !g_y0 || !g_z0) { prototype_finalize(); return 1; }
    for (i = 0; i < node_num; ++i) {
        g_x0[i] = node_x[i]; g_y0[i] = node_y[i]; g_z0[i] = node_z[i];
    }
    printf("[BR2-A1] nodes=%d tets=%d\n", node_num, tet_num);

    memset(&top, 0, sizeof(top));
    top.name = bodies[1].name; top.body_id = bodies[1].id;
    top.normal_sign = -1; top.face_y0 = RD + PLATE_GAP;
    top.kn = kn_plate; top.disp_max = -disp_close; top.t_ramp = T_RAMP;
    top.x_lo = -RD; top.x_hi = RD; top.gap_tol = 0.0;

    memset(&bottom, 0, sizeof(bottom));
    bottom.name = bodies[2].name; bottom.body_id = bodies[2].id;
    bottom.normal_sign = 1; bottom.face_y0 = -(RD + PLATE_GAP);
    bottom.kn = kn_plate; bottom.disp_max = +disp_close; bottom.t_ramp = T_RAMP;
    bottom.x_lo = -RD; bottom.x_hi = RD; bottom.gap_tol = 0.0;

    plate_contact_reset(&top);
    plate_contact_reset(&bottom);
    g_top = &top; g_bot = &bottom;

    /* GeomProbe with temporary gap (FEM only) */
    top.gap_tol = bottom.gap_tol = 2.0 * SPACING;
    plate_contact_advance(&top, 0.0);
    plate_contact_advance(&bottom, 0.0);
    plate_contact_apply_to_fem(&top, NULL);
    plate_contact_apply_to_fem(&bottom, NULL);
    printf("[BR2-A1] GeomProbe Top FEM=%d | Bot FEM=%d\n",
           top.contacts_fem, bottom.contacts_fem);
    clear_node_force();
    top.gap_tol = bottom.gap_tol = 0.0;

    fem_set_material(E, nu, rho);
    fem_set_damping(fem_damp);
    if (fem_setup_from_current_mesh() != 0) { prototype_finalize(); return 1; }

    proto_dt = DT;
    proto_time = 0.0;

    csv = fopen(OUT_DIR "/curve/history.csv", "w");
    stress_fp = fopen(OUT_DIR "/monitor/CenterStress.csv", "w");
    if (!csv) { prototype_finalize(); return 1; }
    have_hist = 1;
    fprintf(csv,
            "step,time,load,disp,reaction_top,reaction_bottom,residual,"
            "KE,SE,TotalEnergy\n");
    if (stress_fp) {
        have_stress = 1;
        fprintf(stress_fp,
                "step,time,P,sxx_fem,syy_fem,sxx_hondros,syy_hondros,"
                "err_t,err_c,ratio_fem,ratio_hondros,err_ratio,n_tet\n");
    }

    write_vtk_solid(0);
    have_vtk = 1;

    for (step = 0; step <= MAX_STEPS; ++step) {
        steps_end = step;
        pure_fem_plate_step();

        R_top = top.reaction_fem;
        R_bot = bottom.reaction_fem;
        {
            double den = R_top > R_bot ? R_top : R_bot;
            residual = (den < 1.0e-12) ? 0.0 : fabs(R_top - R_bot) / den;
        }
        load = 0.5 * (fabs(R_top) + fabs(R_bot));
        disp = fabs(top.cur_offset) + fabs(bottom.cur_offset);
        P_load = load;

        if (any_nan()) { fail_nan = 1; break; }

        fem_compute_energies(&ke_fem, &se_fem);
        relres = ke_fem / (se_fem + 1.0e-30);
        if (ke_fem > max_ke_tot) max_ke_tot = ke_fem;

        if (ke_fem > 1.0e2 && ke_fem > 1.0e3 * (se_fem + 1.0e-30)) {
            fail_birth = 1;
            printf("[BR2-A1] ENERGY_BIRTH step=%d\n", step);
            break;
        }

        if (proto_time >= T_RAMP) {
            /* Do not "settle" on empty deformation (orphan-contact bug symptom). */
            if (se_fem > 1.0e-12) {
                if (ke_fem < ke_prev) zero_node_velocities();
                if (relres < REL_KE_TOL) settle_streak++;
                else settle_streak = 0;
            } else {
                settle_streak = 0;
            }
        }
        ke_prev = ke_fem;

        if (step % SAMPLE_EVERY == 0 || step == 0) {
            fprintf(csv,
                    "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                    step, proto_time, load, disp, R_top, R_bot, residual,
                    ke_fem, se_fem, ke_fem + se_fem);
            fflush(csv);

            sample_center_fem(&sxx_f, &syy_f, &n_stress);
            compute_hondros_compare(P_load, sxx_f, syy_f,
                                    &sxx_a, &syy_a, &err_t, &err_c,
                                    &ratio_fem, &ratio_h, &err_ratio);
            if (stress_fp) {
                fprintf(stress_fp,
                        "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                        "%.8e,%.8e,%.8e,%.8e,%.8e,%d\n",
                        step, proto_time, P_load, sxx_f, syy_f, sxx_a, syy_a,
                        err_t, err_c, ratio_fem, ratio_h, err_ratio, n_stress);
                fflush(stress_fp);
            }
        }

        if (step > 0 && step % VTK_EVERY == 0) {
            write_vtk_solid(step);
            have_vtk = 1;
        }

        if (step % PRINT_EVERY == 0) {
            printf("[BR2-A1] step=%d t=%.3e R=%.3e/%.3e res=%.4f "
                   "KE=%.3e SE=%.3e n_tet=%d\n",
                   step, proto_time, R_top, R_bot, residual,
                   ke_fem, se_fem, n_stress);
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
            printf("[BR2-A1] converged step=%d t=%.4e\n", step, proto_time);
            break;
        }
        proto_time += proto_dt;
    }
    fclose(csv);
    if (stress_fp) fclose(stress_fp);

    /* Final sample */
    R_top = top.reaction_fem;
    R_bot = bottom.reaction_fem;
    load = 0.5 * (fabs(R_top) + fabs(R_bot));
    disp = fabs(top.cur_offset) + fabs(bottom.cur_offset);
    P_load = load;
    {
        double den = R_top > R_bot ? R_top : R_bot;
        residual = (den < 1.0e-12) ? 0.0 : fabs(R_top - R_bot) / den;
    }
    fem_compute_energies(&ke_fem, &se_fem);
    sample_center_fem(&sxx_f, &syy_f, &n_stress);
    compute_hondros_compare(P_load, sxx_f, syy_f,
                            &sxx_a, &syy_a, &err_t, &err_c,
                            &ratio_fem, &ratio_h, &err_ratio);

    write_vtk_solid(steps_end);
    have_vtk = 1;

    write_profile_y0(OUT_DIR "/monitor/SigmaXx_profile_y0.csv", P_load);
    have_profile = 1;

    /* P1 Line Probe — geometric centerline x=0 (full-disk FEM) */
    {
        const double alpha = THETA_C_DEG * M_PI / 180.0;
        const double x_tol = 0.75 * SPACING;
        const double y_tol = 0.55 * SPACING;
        const double z_tol = 0.55 * SPACING;
        write_line_probe_csv(OUT_DIR "/monitor/probe_mid.csv", P_load, alpha,
                             0.0, 0.5 * THICKNESS, x_tol, y_tol, z_tol);
        write_line_probe_csv(OUT_DIR "/monitor/probe_surface.csv", P_load, alpha,
                             0.0, 0.0, x_tol, y_tol, z_tol);
    }

    if (!converged && !fail_nan && !fail_birth) fail_conv = 1;
    if (residual > RESIDUAL_TOL) fail_balance = 1;

    /* A1 soft success: converged + residual OK + opposite-sign center stresses */
    a1_ok = (converged && !fail_balance && !fail_nan && !fail_birth &&
             n_stress > 0 && (sxx_f * syy_f) < 0.0) ? 1 : 0;

    rep = fopen(OUT_DIR "/report/BR2_A1_Report.md", "w");
    if (rep) {
        fprintf(rep, "# BR2-A1 Report — Pure FEM vs Hondros\n\n");
        fprintf(rep, "**Case:** `docs/BR2_A1_PureFEM_Case.md`\n");
        fprintf(rep, "**Loading:** ADR015 Rigid Plate Contact (same recipe as BR2)\n\n");
        fprintf(rep, "```text\n");
        fprintf(rep, "Mesh:     %s\n", MSH_PATH);
        fprintf(rep, "FEM IDs:  1,2,3 (full disk incl. former DEM strip)\n");
        fprintf(rep, "Spheres:  0\n");
        fprintf(rep, "Bonds:    0\n");
        fprintf(rep, "nodes=%d  tets=%d\n", node_num, tet_num);
        fprintf(rep, "```\n\n");

        fprintf(rep, "## Settlement\n\n");
        fprintf(rep, "| Item | Value |\n|------|------:|\n");
        fprintf(rep, "| Converged | %d |\n", converged);
        fprintf(rep, "| steps_end | %d |\n", steps_end);
        fprintf(rep, "| residual | %.6f |\n", residual);
        fprintf(rep, "| R_top | %.6e |\n", R_top);
        fprintf(rep, "| R_bot | %.6e |\n", R_bot);
        fprintf(rep, "| P | %.6e |\n", P_load);
        fprintf(rep, "| KE | %.6e |\n", ke_fem);
        fprintf(rep, "| SE | %.6e |\n\n", se_fem);

        fprintf(rep, "## Center stress vs Hondros\n\n");
        fprintf(rep, "Probe: mean over FEM tets with |cx|<0.1 Rd, |cy|<0.1 Rd.\n\n");
        fprintf(rep, "Absolute P from plate penalty may not match continuum scale; "
                "ratio `sxx/syy` is the P-independent anchor "
                "(Hondros center ratio = -1/3).\n");
        fprintf(rep, "**Absolute Hondros error is observational, not a BR2 gate.**\n\n");
        fprintf(rep, "| Quantity | Value |\n|----------|------:|\n");
        fprintf(rep, "| sxx_fem | %.6e |\n", sxx_f);
        fprintf(rep, "| syy_fem | %.6e |\n", syy_f);
        fprintf(rep, "| sxx_hondros | %.6e |\n", sxx_a);
        fprintf(rep, "| syy_hondros | %.6e |\n", syy_a);
        fprintf(rep, "| err_t | %.4f |\n", err_t);
        fprintf(rep, "| err_c | %.4f |\n", err_c);
        fprintf(rep, "| ratio_fem | %.6f |\n", ratio_fem);
        fprintf(rep, "| ratio_hondros | %.6f |\n", ratio_h);
        fprintf(rep, "| err_ratio | %.4f |\n", err_ratio);
        fprintf(rep, "| n_tet | %d |\n\n", n_stress);

        fprintf(rep, "## Exports\n\n");
        fprintf(rep, "| Channel | Present |\n|---------|:-------:|\n");
        fprintf(rep, "| history.csv | %s |\n", have_hist ? "YES" : "NO");
        fprintf(rep, "| CenterStress.csv | %s |\n", have_stress ? "YES" : "NO");
        fprintf(rep, "| SigmaXx_profile_y0.csv | %s |\n", have_profile ? "YES" : "NO");
        fprintf(rep, "| probe_mid.csv / probe_surface.csv | YES |\n");
        fprintf(rep, "| VTK Solid | %s |\n\n", have_vtk ? "YES" : "NO");

        fprintf(rep, "## A1 Success\n\n");
        fprintf(rep, "> Converged + residual OK + center FEM sxx opposite sign to syy.\n\n");
        fprintf(rep, "**BR2-A1 VERDICT: %s**\n\n", a1_ok ? "PASS" : "OBSERVE");
        fprintf(rep, "fail_conv=%d fail_balance=%d fail_nan=%d fail_birth=%d "
                "max_ke=%.3e\n",
                fail_conv, fail_balance, fail_nan, fail_birth, max_ke_tot);
        fclose(rep);
    }

    {
        FILE *t = fopen(OUT_DIR "/report/report.txt", "w");
        if (t) {
            fprintf(t, "BR2-A1 Pure FEM vs Hondros\n");
            fprintf(t, "converged=%d residual=%.6f P=%.6e\n",
                    converged, residual, P_load);
            fprintf(t, "sxx_fem=%.6e syy_fem=%.6e ratio_fem=%.6f err_ratio=%.4f n_tet=%d\n",
                    sxx_f, syy_f, ratio_fem, err_ratio, n_stress);
            fprintf(t, "VERDICT=%s steps=%d\n",
                    a1_ok ? "PASS" : "OBSERVE", steps_end);
            fclose(t);
        }
    }

    printf("[BR2-A1] done converged=%d residual=%.4f P=%.3e "
           "ratio_fem=%.3f err_ratio=%.3f n_tet=%d | VERDICT %s\n",
           converged, residual, P_load, ratio_fem, err_ratio, n_stress,
           a1_ok ? "PASS" : "OBSERVE");
    fflush(stdout);

    free(g_tet_phys); free(g_x0); free(g_y0); free(g_z0);
    prototype_finalize();
    return a1_ok ? 0 : 1;
}
