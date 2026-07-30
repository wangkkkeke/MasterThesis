/*
 * BR1.5 Phase 3 — BR1-class verification under Plate Contact (ADR014)
 *
 * Single variable vs BR1-Wall baseline: Analytical Wall → Rigid Plate Contact.
 * Frozen: Generator=Global, Identity/Interaction/Solver (LAG default; sync opt).
 *
 * Formal gates (Phase 3):
 *   residual balance < 2%
 *   PF interface gap_u continuity (report + soft/hard vs u_span)
 *   energy settle + reaction stability (BR1-style)
 *   FEM-map statistic review (fx/fy/fz, not fy-only)
 *
 * Hypothesis: Wall baseline FAIL (balance/jump/conv) improves under Contact.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "mesh_import.h"
#include "dem_boundary_completion.h"
#include "body_types.h"
#include "contact_plate.h"
#include "coupling_step.h"
#include "fem_setup.h"
#include "vtk_detail.h"

#define RD          0.050
#define SPACING_BASE 0.005
#define BAND_HALF   0.0125
#define THETA_C_DEG 25.0
#define PLATE_GAP   1.0e-4
#define PLATE_H     0.010
#define PLATE_T     0.005

#define DT_BASE      1.0e-8
#define MAX_STEPS_BASE 600000
#define T_RAMP       4.0e-3
#define REL_KE_TOL   1.0e-5
#define SETTLE_NEED  300
#define PRINT_EVERY_BASE  10000
#define REACT_CHECK_EVERY_BASE 5000
#define REACT_TOL          1.0e-2
#define REACT_STREAK_NEED  10
#define VTK_EVERY_BASE     50000
#define SAMPLE_EVERY_BASE  2000

#define RESIDUAL_TOL_P3 0.02
#define TOL_IFACE       0.25
#define TOL_BALANCE_LEGACY 0.10
#define PF_FORCE_TOL    1.0e-3

#define MSH_PATH "gmsh/brazilian/disk_br15.msh"

static char g_out_dir[256] = "Result/BR1_5";
static char g_case_id[64] = "P3";
static int g_scan_mode = 0; /* 1: no VTK series, write under scan/<case> */

static const int FEM_SPECIMEN_IDS[2] = {1, 3};

static int *g_tet_phys = NULL;
static double *g_x0 = NULL, *g_y0 = NULL, *g_z0 = NULL;
static double *s_x0 = NULL, *s_y0 = NULL, *s_z0 = NULL;
static PlateContact *g_top = NULL, *g_bot = NULL;
static PlateContactPairs g_pairs;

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
    char cmd[512];
    system("if not exist Result mkdir Result");
    system("if not exist Result\\BR1_5 mkdir Result\\BR1_5");
    system("if not exist Result\\BR1_5\\scan mkdir Result\\BR1_5\\scan");
    system("if not exist Result\\BR1_5\\curve mkdir Result\\BR1_5\\curve");
    system("if not exist Result\\BR1_5\\log mkdir Result\\BR1_5\\log");
    system("if not exist Result\\BR1_5\\vtk mkdir Result\\BR1_5\\vtk");
    if (!g_scan_mode) {
        system("if not exist Result\\BR1_5\\vtk\\series_p3 mkdir Result\\BR1_5\\vtk\\series_p3");
    } else {
        snprintf(cmd, sizeof(cmd),
                 "if not exist Result\\BR1_5\\scan\\%s mkdir Result\\BR1_5\\scan\\%s",
                 g_case_id, g_case_id);
        system(cmd);
    }
#else
    char cmd[512];
    if (g_scan_mode) {
        snprintf(cmd, sizeof(cmd), "mkdir -p Result/BR1_5/scan/%s", g_case_id);
        system(cmd);
    } else {
        system("mkdir -p Result/BR1_5/vtk/series_p3 Result/BR1_5/curve Result/BR1_5/log");
    }
#endif
}

static int step_interval(int base, double dt_scale)
{
    int v = (int)((double)base / dt_scale + 0.5);
    return v < 1 ? 1 : v;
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

static double ux_mean_fem_face(double x_face, double tol)
{
    int i, n = 0;
    double s = 0.0;
    for (i = 0; i < node_num; ++i) {
        if (fabs(g_x0[i] - x_face) > tol) continue;
        s += (node_x[i] - g_x0[i]);
        n++;
    }
    return n ? s / (double)n : 0.0;
}

static double ux_mean_x_band(double x_lo, double x_hi)
{
    int s, n = 0;
    double sum = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        if (s_x0[s] < x_lo || s_x0[s] > x_hi) continue;
        sum += (sphere_x[s] - s_x0[s]);
        n++;
    }
    return n ? sum / (double)n : 0.0;
}

/* PF gap_u = |u_proxy - u_free| on each PF bond. */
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

static void measure_fem_map(double *sx, double *sy, double *sz, double *smag,
                            double *peak_y)
{
    int i;
    *sx = *sy = *sz = *smag = *peak_y = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        double ax, ay, az, m;
        if (sphere_motion_mode[i] != MOTION_PROXY) continue;
        ax = fabs(sphere_fx[i]);
        ay = fabs(sphere_fy[i]);
        az = fabs(sphere_fz[i]);
        m = sqrt(sphere_fx[i]*sphere_fx[i] + sphere_fy[i]*sphere_fy[i] +
                 sphere_fz[i]*sphere_fz[i]);
        *sx += ax; *sy += ay; *sz += az; *smag += m;
        if (ay > *peak_y) *peak_y = ay;
    }
}

static void measure_pf_ff(double *pf, double *ff)
{
    int b;
    *pf = *ff = 0.0;
    for (b = 0; b < bond_num; ++b) {
        int a, c, ma, mb;
        double afn;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b]; c = bond_sphereB[b];
        ma = sphere_motion_mode[a]; mb = sphere_motion_mode[c];
        afn = fabs(bond_fn[b]);
        if ((ma == MOTION_PROXY && mb == MOTION_FREE) ||
            (ma == MOTION_FREE && mb == MOTION_PROXY))
            *pf += afn;
        else if (ma == MOTION_FREE && mb == MOTION_FREE)
            *ff += afn;
    }
}

static int write_plates_vtk(const char *path, const PlateContact *top,
                            const PlateContact *bot)
{
    FILE *fp;
    double yt0 = plate_contact_face_y(top), yt1 = yt0 + PLATE_H;
    double yb1 = plate_contact_face_y(bot), yb0 = yb1 - PLATE_H;
    double x0 = -RD, x1 = RD, z0 = 0.0, z1 = PLATE_T;
    fp = fopen(path, "w");
    if (!fp) return -1;
    fprintf(fp, "# vtk DataFile Version 3.0\nplates p3\nASCII\nDATASET UNSTRUCTURED_GRID\n");
    fprintf(fp, "POINTS 16 double\n");
    fprintf(fp, "%.8e %.8e %.8e\n%.8e %.8e %.8e\n%.8e %.8e %.8e\n%.8e %.8e %.8e\n",
            x0,yt0,z0, x1,yt0,z0, x1,yt0,z1, x0,yt0,z1);
    fprintf(fp, "%.8e %.8e %.8e\n%.8e %.8e %.8e\n%.8e %.8e %.8e\n%.8e %.8e %.8e\n",
            x0,yt1,z0, x1,yt1,z0, x1,yt1,z1, x0,yt1,z1);
    fprintf(fp, "%.8e %.8e %.8e\n%.8e %.8e %.8e\n%.8e %.8e %.8e\n%.8e %.8e %.8e\n",
            x0,yb0,z0, x1,yb0,z0, x1,yb0,z1, x0,yb0,z1);
    fprintf(fp, "%.8e %.8e %.8e\n%.8e %.8e %.8e\n%.8e %.8e %.8e\n%.8e %.8e %.8e\n",
            x0,yb1,z0, x1,yb1,z0, x1,yb1,z1, x0,yb1,z1);
    fprintf(fp, "CELLS 2 18\n8 0 1 2 3 4 5 6 7\n8 8 9 10 11 12 13 14 15\n");
    fprintf(fp, "CELL_TYPES 2\n12\n12\nCELL_DATA 2\nSCALARS body_id int 1\nLOOKUP_TABLE default\n%d\n%d\n",
            top->body_id, bot->body_id);
    fclose(fp);
    return 0;
}

static int write_frame(int frame)
{
    char pm[256], ps[256], pp[256];
    int rc = 0;
    if (g_scan_mode) return 0;
    snprintf(pm, sizeof(pm), "%s/vtk/series_p3/mesh_%06d.vtk", g_out_dir, frame);
    snprintf(ps, sizeof(ps), "%s/vtk/series_p3/spheres_%06d.vtk", g_out_dir, frame);
    snprintf(pp, sizeof(pp), "%s/vtk/series_p3/plates_%06d.vtk", g_out_dir, frame);
    rc |= vtk_write_mesh_region(pm, g_tet_phys, g_x0, g_y0, g_z0);
    rc |= vtk_write_spheres(ps);
    rc |= write_plates_vtk(pp, g_top, g_bot);
    return rc;
}

int main(int argc, char **argv)
{
    double spacing = SPACING_BASE;
    double dt_scale = 1.0;
    double dt, R, mass, kn_bond, kn_plate, disp_close, u_span;
    const double rho = 2000.0;
    const double E = 60.0e9;
    const double nu = 0.20;
    const double fem_damp = 200.0;
    const double dem_damp = 150.0;
    const double sign_pos = 1.0, sign_neg = -1.0;
    double x_half;
    int max_steps, print_every, react_check_every, sample_every, vtk_every;
    int steps_end = 0;

    ProtoBody bodies[PROTO_MAX_BODY];
    int n_body = 0, use_sync = 0, ai;
    PlateContact top, bottom;
    CouplingWallOps plate_ops;
    FILE *csv, *rep, *row;
    char path_csv[320], path_rep[320], path_row[320];
    int i, step, frame = 0, n_frames = 0;
    int n_proxy = 0, n_free = 0, n_pf = 0, n_ff = 0, n_pp = 0;
    int converged = 0, ok = 1;
    int fail_nan = 0, fail_birth = 0, fail_conv = 0;
    int fail_reaction = 0, fail_balance = 0, fail_balance_p3 = 0;
    int fail_iface = 0, fail_e = 0, fail_geom = 0;
    int fail_pf = 0, fail_ff = 0;
    int settle_streak = 0, react_streak = 0, have_prev_check = 0;
    double ke_fem = 0, se_fem = 0, ke_dem = 0, pe = 0, ke_tot, pe_tot, relres;
    double ke_prev = 1.0e300, max_ke_tot = 0.0;
    double R_top = 0, R_bot = 0, R_bot_prev = 0;
    double residual = 0, residual_min = 1e300;
    double gap_max = 0, gap_mean = 0;
    double map_sx = 0, map_sy = 0, map_sz = 0, map_sm = 0, map_py = 0;
    double pf_f = 0, ff_f = 0;
    double ux_rf = 0, ux_rd = 0, ux_lf = 0, ux_ld = 0, jump_max = 0;
    int gap_n = 0;

    for (ai = 1; ai < argc; ++ai) {
        if (!strcmp(argv[ai], "sync") || !strcmp(argv[ai], "SYNC") ||
            !strcmp(argv[ai], "--sync"))
            use_sync = 1;
        else if (!strncmp(argv[ai], "--dt-scale=", 11))
            dt_scale = atof(argv[ai] + 11);
        else if (!strncmp(argv[ai], "--spacing=", 10))
            spacing = atof(argv[ai] + 10);
        else if (!strncmp(argv[ai], "--case=", 7)) {
            strncpy(g_case_id, argv[ai] + 7, sizeof(g_case_id) - 1);
            g_case_id[sizeof(g_case_id) - 1] = '\0';
            g_scan_mode = 1;
            snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR1_5/scan/%s", g_case_id);
        }
    }

    if (dt_scale <= 0.0) dt_scale = 1.0;
    if (spacing <= 0.0) spacing = SPACING_BASE;
    dt = DT_BASE * dt_scale;
    /* Same physical-time budget as baseline MAX_STEPS_BASE * DT_BASE. */
    max_steps = (int)((double)MAX_STEPS_BASE * (DT_BASE / dt) + 0.5);
    print_every = step_interval(PRINT_EVERY_BASE, dt_scale);
    react_check_every = step_interval(REACT_CHECK_EVERY_BASE, dt_scale);
    sample_every = step_interval(SAMPLE_EVERY_BASE, dt_scale);
    vtk_every = step_interval(VTK_EVERY_BASE, dt_scale);

    R = 0.5 * spacing;
    mass = rho * spacing * spacing * spacing;
    kn_bond = E * spacing;
    kn_plate = E * spacing;
    x_half = RD * sin(THETA_C_DEG * 3.14159265358979323846 / 180.0);
    disp_close = PLATE_GAP + 1.0e-5;
    u_span = disp_close;

    body_registry_br15(bodies, &n_body);
    ensure_dirs();
    printf("[BR1.5][P3] case=%s dt_scale=%.3f dt=%.3e spacing=%.4e max_steps=%d mode=%s\n",
           g_case_id, dt_scale, dt, spacing, max_steps, use_sync ? "SYNC" : "LAG");
    printf("[BR1.5][P3] scan=%d out=%s\n", g_scan_mode, g_out_dir);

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
    proto_pack_spacing = spacing;
    proto_bond_rcut = spacing * 1.42;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * R;
    proto_sphere_mass = mass;

    if (gen_global_spheres(RD, R, spacing, mass) != 0) { prototype_finalize(); return 1; }
    {
        int nt = 0, nb = 0;
        const double skip = 1.0e-6 * R;
        if (dem_boundary_complete(disc_profile, (void *)&sign_pos, -1, -x_half, x_half,
                                  0.5 * spacing, R, mass, skip, &nt) != 0
            || dem_boundary_complete(disc_profile, (void *)&sign_neg, +1, -x_half, x_half,
                                     0.5 * spacing, R, mass, skip, &nb) != 0) {
            prototype_finalize(); return 1;
        }
        printf("[BR1.5][P3] spheres=%d BC top+%d bot+%d\n", sphere_num, nt, nb);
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
    printf("[BR1.5][P3] proxy=%d free=%d bonds=%d PP=%d PF=%d FF=%d\n",
           n_proxy, n_free, bond_num, n_pp, n_pf, n_ff);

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

    /* Geometry probe (auxiliary) */
    top.gap_tol = bottom.gap_tol = 2.0 * spacing;
    plate_contact_advance(&top, 0.0);
    plate_contact_advance(&bottom, 0.0);
    plate_contact_apply_to_fem(&top, NULL);
    plate_contact_apply_to_dem(&top, NULL);
    plate_contact_apply_to_fem(&bottom, NULL);
    plate_contact_apply_to_dem(&bottom, NULL);
    printf("[BR1.5][P3] GeomProbe Top FEM=%d DEM=%d | Bot FEM=%d DEM=%d\n",
           top.contacts_fem, top.contacts_dem, bottom.contacts_fem, bottom.contacts_dem);
    if (top.contacts_fem < 1 || top.contacts_dem < 1 ||
        bottom.contacts_fem < 1 || bottom.contacts_dem < 1)
        fail_geom = 1;
    clear_node_force();
    for (i = 0; i < sphere_num; ++i)
        sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;
    top.gap_tol = bottom.gap_tol = 0.0;

    fem_set_material(E, nu, rho);
    fem_set_damping(fem_damp);
    if (fem_setup_from_current_mesh() != 0) { prototype_finalize(); return 1; }

    proto_dt = dt;
    proto_time = 0.0;
    coupling_set_time_mode(use_sync ? COUPLING_TIME_SYNC : COUPLING_TIME_LAG);
    plate_ops.advance = plates_advance;
    plate_ops.apply_fem = plates_apply_fem;
    plate_ops.apply_dem = plates_apply_dem;

    snprintf(path_csv, sizeof(path_csv), "%s/history.csv", g_out_dir);
    if (!g_scan_mode)
        snprintf(path_csv, sizeof(path_csv), "%s/curve/phase3_history.csv", g_out_dir);
    csv = fopen(path_csv, "w");
    if (!csv) { prototype_finalize(); return 1; }
    fprintf(csv, "step,time,R_top,R_bot,residual,ke_tot,relres,pf_F,ff_F,"
                 "gap_u_max,gap_u_mean,map_fy,map_mag,contacts_top,contacts_bot\n");

    if (!g_scan_mode) {
        write_frame(frame++);
        n_frames = frame;
    }

    for (step = 0; step <= max_steps; ++step) {
        steps_end = step;
        g_pairs.n = 0;
        coupling_step(&plate_ops, damp_free_spheres, dem_damp);

        R_top = top.reaction_fem + top.reaction_dem;
        R_bot = bottom.reaction_fem + bottom.reaction_dem;
        {
            double den = R_top > R_bot ? R_top : R_bot;
            residual = (den < 1.0e-12) ? 0.0 : fabs(R_top - R_bot) / den;
        }
        if (proto_time >= T_RAMP && residual < residual_min)
            residual_min = residual;

        if (any_nan()) { fail_nan = 1; ok = 0; break; }

        fem_compute_energies(&ke_fem, &se_fem);
        ke_dem = dem_ke();
        pe = bond_pe();
        ke_tot = ke_fem + ke_dem;
        pe_tot = se_fem + pe;
        relres = ke_tot / (pe_tot + 1.0e-30);
        if (ke_tot > max_ke_tot) max_ke_tot = ke_tot;

        if (ke_tot > 1.0e2 && ke_tot > 1.0e3 * (pe_tot + 1.0e-30)) {
            fail_birth = 1; ok = 0;
            printf("[BR1.5][P3] ENERGY_BIRTH step=%d\n", step);
            break;
        }

        if (proto_time >= T_RAMP) {
            if (ke_tot < ke_prev) zero_all_velocities();
            if (relres < REL_KE_TOL) settle_streak++;
            else settle_streak = 0;
        }
        ke_prev = ke_tot;

        if (step % sample_every == 0 || step == 0) {
            measure_gap_u(&gap_max, &gap_mean, &gap_n);
            measure_fem_map(&map_sx, &map_sy, &map_sz, &map_sm, &map_py);
            measure_pf_ff(&pf_f, &ff_f);
            fprintf(csv, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                         "%.8e,%.8e,%.8e,%.8e,%d,%d\n",
                    step, proto_time, R_top, R_bot, residual, ke_tot, relres,
                    pf_f, ff_f, gap_max, gap_mean, map_sy, map_sm,
                    top.contacts_fem + top.contacts_dem,
                    bottom.contacts_fem + bottom.contacts_dem);
            fflush(csv);
        }

        if (step % print_every == 0) {
            printf("[BR1.5][P3] step=%d t=%.3e R=%.3e/%.3e res=%.4f relres=%.3e "
                   "streak=%d/%d\n",
                   step, proto_time, R_top, R_bot, residual, relres,
                   settle_streak, react_streak);
            fflush(stdout);
        }

        if (proto_time >= T_RAMP && step % react_check_every == 0) {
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
            printf("[BR1.5][P3] converged step=%d t=%.4e\n", step, proto_time);
            break;
        }

        if (!g_scan_mode && step > 0 && step % vtk_every == 0) {
            write_frame(frame++);
            n_frames = frame;
        }

        proto_time += proto_dt;
    }
    fclose(csv);

    if (!g_scan_mode) {
        write_frame(frame++);
        n_frames = frame;
        {
            char pm[256], ps[256], pb[256], pp[256];
            snprintf(pm, sizeof(pm), "%s/vtk/phase3_mesh.vtk", g_out_dir);
            snprintf(ps, sizeof(ps), "%s/vtk/phase3_spheres.vtk", g_out_dir);
            snprintf(pb, sizeof(pb), "%s/vtk/phase3_bonds.vtk", g_out_dir);
            snprintf(pp, sizeof(pp), "%s/vtk/phase3_plates.vtk", g_out_dir);
            vtk_write_mesh_region(pm, g_tet_phys, g_x0, g_y0, g_z0);
            vtk_write_spheres(ps);
            vtk_write_bonds(pb);
            write_plates_vtk(pp, &top, &bottom);
        }
    }

    measure_gap_u(&gap_max, &gap_mean, &gap_n);
    measure_fem_map(&map_sx, &map_sy, &map_sz, &map_sm, &map_py);
    measure_pf_ff(&pf_f, &ff_f);
    R_top = top.reaction_fem + top.reaction_dem;
    R_bot = bottom.reaction_fem + bottom.reaction_dem;
    {
        double den = R_top > R_bot ? R_top : R_bot;
        residual = (den < 1.0e-12) ? 0.0 : fabs(R_top - R_bot) / den;
    }

    ux_rf = ux_mean_fem_face(BAND_HALF, 1.0e-9);
    ux_rd = ux_mean_x_band(BAND_HALF - 2.0 * spacing, BAND_HALF);
    ux_lf = ux_mean_fem_face(-BAND_HALF, 1.0e-9);
    ux_ld = ux_mean_x_band(-BAND_HALF, -BAND_HALF + 2.0 * spacing);
    {
        double jr = fabs(ux_rf - ux_rd), jl = fabs(ux_lf - ux_ld);
        jump_max = jr > jl ? jr : jl;
    }

    if (!converged && !fail_nan && !fail_birth) { fail_conv = 1; ok = 0; }
    if (fabs(R_bot) < 1.0e-6 && fabs(R_top) < 1.0e-6) { fail_reaction = 1; ok = 0; }
    if (residual > TOL_BALANCE_LEGACY) { fail_balance = 1; ok = 0; }
    if (residual > RESIDUAL_TOL_P3) { fail_balance_p3 = 1; ok = 0; }
    if (u_span > 1.0e-15 && gap_max / u_span > TOL_IFACE) { fail_iface = 1; ok = 0; }
    if (!isfinite(ke_fem) || !isfinite(se_fem) || !isfinite(pe) ||
        ke_fem < 0.0 || se_fem < 0.0 || pe < 0.0) { fail_e = 1; ok = 0; }
    if (pf_f < PF_FORCE_TOL) { fail_pf = 1; ok = 0; }
    if (ff_f <= 0.0) { fail_ff = 1; ok = 0; }

    if (g_scan_mode)
        snprintf(path_rep, sizeof(path_rep), "%s/check.txt", g_out_dir);
    else
        snprintf(path_rep, sizeof(path_rep), "%s/phase3_br1_check.txt", g_out_dir);
    rep = fopen(path_rep, "w");
    if (rep) {
        fprintf(rep, "BR1.5 Phase 3 / Scan — Plate Contact\n");
        fprintf(rep, "case=%s dt_scale=%.3f dt=%.3e spacing=%.6e max_steps=%d\n",
                g_case_id, dt_scale, dt, spacing, max_steps);
        fprintf(rep, "Mesh: %s | Generator=Global | time_mode=%s\n",
                MSH_PATH, use_sync ? "SYNC" : "LAG");
        fprintf(rep, "Topology: spheres=%d proxy=%d free=%d bonds=%d PP=%d PF=%d FF=%d\n",
                sphere_num, n_proxy, n_free, bond_num, n_pp, n_pf, n_ff);
        fprintf(rep, "Geometry probe warn=%d\n\n", fail_geom);

        fprintf(rep, "=== Gates ===\n");
        fprintf(rep, "  converged=%d  steps_end=%d\n", converged, steps_end);
        fprintf(rep, "  R_top=%.6e  R_bot=%.6e  residual=%.6f (min=%.6f)\n",
                R_top, R_bot, residual,
                residual_min > 1e200 ? -1.0 : residual_min);
        fprintf(rep, "  gap_u max=%.6e mean=%.6e  gap/u_span=%.6f\n",
                gap_max, gap_mean, u_span > 0 ? gap_max / u_span : 0.0);
        fprintf(rep, "  PF=%.6e FF=%.6e  max_ke_tot=%.3e\n", pf_f, ff_f, max_ke_tot);
        fprintf(rep, "  FEM map |Fx|=%.3e |Fy|=%.3e |Fz|=%.3e |F|=%.3e\n\n",
                map_sx, map_sy, map_sz, map_sm);

        fprintf(rep, "Checks:\n");
        fprintf(rep, "  Converged     %s\n", fail_conv ? "FAIL" : "PASS");
        fprintf(rep, "  Residual<2%%   %s  (%.6f)\n", fail_balance_p3 ? "FAIL" : "PASS", residual);
        fprintf(rep, "  gap/u<0.25    %s  (%.6f)\n", fail_iface ? "FAIL" : "PASS",
                u_span > 0 ? gap_max / u_span : 0.0);
        fprintf(rep, "  PF>tol        %s  (%.6e)\n", fail_pf ? "FAIL" : "PASS", pf_f);
        fprintf(rep, "  FF>0          %s  (%.6e)\n", fail_ff ? "FAIL" : "PASS", ff_f);
        fprintf(rep, "  Energy        %s\n", fail_e ? "FAIL" : "PASS");
        fprintf(rep, "  No NaN        %s\n", fail_nan ? "FAIL" : "PASS");
        fprintf(rep, "  No birth      %s\n", fail_birth ? "FAIL" : "PASS");
        fprintf(rep, "  Balance<10%%   %s\n", fail_balance ? "FAIL" : "PASS");
        fprintf(rep, "VERDICT: %s\n", ok ? "PASS" : "FAIL");
        fclose(rep);
    }

    /* One-line row for scan aggregation. */
    snprintf(path_row, sizeof(path_row), "%s/row.csv", g_out_dir);
    if (!g_scan_mode)
        snprintf(path_row, sizeof(path_row), "%s/log/phase3_row.csv", g_out_dir);
    row = fopen(path_row, "w");
    if (row) {
        fprintf(row, "case,dt_scale,spacing,spheres,proxy,free,n_pf,n_ff,"
                     "converged,residual,gap_u_span,pf,ff,max_ke_tot,steps_end,verdict\n");
        fprintf(row, "%s,%.3f,%.6e,%d,%d,%d,%d,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e,%d,%s\n",
                g_case_id, dt_scale, spacing, sphere_num, n_proxy, n_free, n_pf, n_ff,
                converged, residual, u_span > 0 ? gap_max / u_span : 0.0,
                pf_f, ff_f, max_ke_tot, steps_end, ok ? "PASS" : "FAIL");
        fclose(row);
    }

    printf("[BR1.5][P3] case=%s residual=%.4f gap/u=%.4f conv=%d steps=%d | %s\n",
           g_case_id, residual, u_span > 0 ? gap_max / u_span : 0.0,
           converged, steps_end, ok ? "PASS" : "FAIL");

    free(g_tet_phys); free(g_x0); free(g_y0); free(g_z0);
    free(s_x0); free(s_y0); free(s_z0);
    prototype_finalize();
    return ok ? 0 : 1;
}
