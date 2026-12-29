/*
 * B6-E E2-R3D — true 3D SYM disc rolling (exploratory display model)
 *
 * Gmsh FAR-only tet mesh (DEM pocket = void) + box_pocket mask
 * + box_random_dense mono (R_p=R_d/8) + Proxy shell
 * + scheme A disc (V=ω·R_d), DEM-only cutter (apply_fem=NULL).
 *
 * NOT formal PASS. Does NOT overwrite Result/B6E_E2_sym_roll/.
 * Output: Result/B6E_E2_R3D_sym_roll/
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

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include "proto_api.h"
#include "geometry_extractor.h"
#include "geometry_mask.h"
#include "sphere_pack_clip.h"
#include "sphere_proxy_layer.h"
#include "sphere_pack_box_dense.h"
#include "contact_disc.h"
#include "coupling_step.h"
#include "fem_setup.h"
#include "mesh_import.h"
#include "vtk_detail.h"

#define R_D         0.010
#define W_C         0.004
#define R_PART      (R_D / 8.0)
#define PHI_TARGET  0.50
#define PACK_SEED   20260827u

#define L_POCKET    0.048
#define H_POCKET    0.028
#define W_POCKET    0.024

#define L_FEM       0.064
#define H_FEM       0.036
#define W_FEM       0.028

#define IFACE_SHELL (2.0 * R_PART)
#define SHELL_W     (2.0 * R_PART)

#define P_PEN       0.003
#define V_ROLL      5.0
#define T_PEN       2.0e-4
#define T_ROLL      2.0e-3
#define DT          1.0e-7
#define VTK_EVERY   500
#define SAMPLE_EVERY 100
#define PRINT_EVERY 2000

#define KN_DEMO     2.4e8
#define KS_DEMO     0.0
#define FT_DEMO     50.0
#define FT_STRONG   1.0e12
#define RHO         2000.0
#define KN_CONTACT  1.0e8
#define GAP_TOL_C   1.0e-12
#define E_FEM       20.0e9
#define NU_FEM      0.20
#define FEM_DAMP    200.0

#define MSH_PATH    "gmsh/cutter/block_b6_r3d.msh"
#define PHY_FAR     1
#define PHY_BOTTOM  10
#define MAX_BC      8192

#define OUT_ROOT    "Result/B6E_E2_R3D_sym_roll"

typedef struct {
    double x, y, z, theta, V, omega, R_roll;
} DiscState;

static DiscState g_disc;
static DiscContact g_cutter;
static int g_fixed[MAX_BC];
static int g_n_fixed;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\B6E_E2_R3D_sym_roll mkdir Result\\B6E_E2_R3D_sym_roll");
    system("if not exist Result\\B6E_E2_R3D_sym_roll\\curve mkdir Result\\B6E_E2_R3D_sym_roll\\curve");
    system("if not exist Result\\B6E_E2_R3D_sym_roll\\log mkdir Result\\B6E_E2_R3D_sym_roll\\log");
    system("if not exist Result\\B6E_E2_R3D_sym_roll\\events mkdir Result\\B6E_E2_R3D_sym_roll\\events");
    system("if not exist Result\\B6E_E2_R3D_sym_roll\\vtk mkdir Result\\B6E_E2_R3D_sym_roll\\vtk");
#else
    system("mkdir -p " OUT_ROOT "/curve " OUT_ROOT "/log "
           OUT_ROOT "/events " OUT_ROOT "/vtk");
#endif
}

static int load_r3d_mesh(int *tet_phys)
{
    static const int fem_ids[] = { PHY_FAR };
    int tip_dummy[1];
    int n_tip = 0;
    g_n_fixed = 0;
    if (mesh_import_gmsh_with_bc(MSH_PATH, fem_ids, 1, tet_phys,
                                 PHY_BOTTOM, g_fixed, MAX_BC, &g_n_fixed,
                                 0, tip_dummy, 1, &n_tip) != 0)
        return -1;
    printf("[B6-E2-R3D] mesh '%s' nodes=%d tets=%d fixed=%d\n",
           MSH_PATH, node_num, tet_num, g_n_fixed);
    return 0;
}

static void fix_bottom_fem(void)
{
    int i;
    fem_clear_bc();
    if (g_n_fixed > 0) {
        for (i = 0; i < g_n_fixed; ++i)
            fem_fix_node(g_fixed[i]);
    } else {
        double ymin = -H_FEM;
        for (i = 0; i < node_num; ++i)
            if (node_y[i] <= ymin + 1.0e-9)
                fem_fix_node(i);
    }
}

static void disc_sync_from_time(void)
{
    double t = proto_time;
    double pen;
    if (t <= T_PEN) {
        pen = P_PEN * (t / T_PEN);
        g_disc.V = 0.0;
        g_disc.omega = 0.0;
        g_disc.y = R_D - pen;
    } else {
        pen = P_PEN;
        g_disc.y = R_D - pen;
        g_disc.V = V_ROLL;
        g_disc.omega = V_ROLL / R_D;
        g_disc.R_roll = R_D;
    }
    g_cutter.cx = g_disc.x;
    g_cutter.cy = g_disc.y;
    g_cutter.cz = g_disc.z;
    g_cutter.theta = g_disc.theta;
}

static void cutter_advance(void)
{
    double dt = proto_dt;
    disc_sync_from_time();
    if (proto_time > T_PEN && g_disc.V > 0.0) {
        g_disc.x += g_disc.V * dt;
        g_disc.theta += g_disc.omega * dt;
    }
    g_cutter.cx = g_disc.x;
    g_cutter.cy = g_disc.y;
    g_cutter.cz = g_disc.z;
    g_cutter.theta = g_disc.theta;
}

static void cutter_apply_dem(void)
{
    disc_contact_apply_to_dem(&g_cutter);
}

static void dem_damp(double a)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        sphere_vx[i] *= a;
        sphere_vy[i] *= a;
        sphere_vz[i] *= a;
    }
}

static void set_bond_demo_fracture(void)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        int ma = sphere_motion_mode[a], mb = sphere_motion_mode[c];
        int ff = (ma == MOTION_FREE && mb == MOTION_FREE);
        int pf = (ma == MOTION_PROXY && mb == MOTION_FREE) ||
                 (ma == MOTION_FREE && mb == MOTION_PROXY);
        bond_kn[b] = KN_DEMO;
        bond_ks[b] = KS_DEMO;
        bond_ft[b] = (ff || pf) ? FT_DEMO : FT_STRONG;
    }
}

static int count_broken(void)
{
    int b, n = 0;
    for (b = 0; b < bond_num; ++b)
        if (bond_active[b] == BOND_BROKEN) n++;
    return n;
}

static int any_nan(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        if (!isfinite(sphere_x[i]) || !isfinite(sphere_y[i]) ||
            !isfinite(sphere_z[i]))
            return 1;
    }
    for (i = 0; i < node_num; ++i) {
        if (!isfinite(node_x[i]) || !isfinite(node_y[i]))
            return 1;
    }
    return 0;
}

static double mean_radius(void)
{
    int i;
    double s = 0.0;
    if (sphere_num <= 0) return R_PART;
    for (i = 0; i < sphere_num; ++i) s += sphere_radius[i];
    return s / (double)sphere_num;
}

static double max_radius(void)
{
    int i;
    double m = 0.0;
    for (i = 0; i < sphere_num; ++i)
        if (sphere_radius[i] > m) m = sphere_radius[i];
    return m;
}

static int write_disc_vtk(const char *path)
{
    FILE *fp;
    int i, n = 36;
    double z0 = -0.5 * W_C, z1 = 0.5 * W_C;
    double c = cos(g_disc.theta), s = sin(g_disc.theta);
    fp = fopen(path, "w");
    if (!fp) return -1;
    fprintf(fp, "# vtk DataFile Version 3.0\nB6-E2-R3D disc\nASCII\nDATASET POLYDATA\n");
    fprintf(fp, "POINTS %d double\n", 2 * n + 1);
    for (i = 0; i < n; ++i) {
        double a = 2.0 * M_PI * (double)i / (double)n;
        double xb = R_D * cos(a), yb = R_D * sin(a);
        double xr = c * xb - s * yb, yr = s * xb + c * yb;
        fprintf(fp, "%.8e %.8e %.8e\n", g_disc.x + xr, g_disc.y + yr, g_disc.z + z0);
    }
    for (i = 0; i < n; ++i) {
        double a = 2.0 * M_PI * (double)i / (double)n;
        double xb = R_D * cos(a), yb = R_D * sin(a);
        double xr = c * xb - s * yb, yr = s * xb + c * yb;
        fprintf(fp, "%.8e %.8e %.8e\n", g_disc.x + xr, g_disc.y + yr, g_disc.z + z1);
    }
    fprintf(fp, "%.8e %.8e %.8e\n", g_disc.x, g_disc.y, g_disc.z);
    fprintf(fp, "POLYGONS %d %d\n", n, n * 5);
    for (i = 0; i < n; ++i) {
        int j = (i + 1) % n;
        fprintf(fp, "4 %d %d %d %d\n", i, j, n + j, n + i);
    }
    fclose(fp);
    return 0;
}

static double *g_nx0, *g_ny0, *g_nz0;
static double *g_sx0, *g_sy0, *g_sz0;
static int *g_tet_phys;

static void r3d_vtk_dump(int step)
{
    char path[512];
    vtk_set_tip_ref(g_disc.x, g_disc.y - R_D, g_disc.z);
    if (g_sx0 && g_sy0 && g_sz0)
        vtk_set_sphere_ref(g_sx0, g_sy0, g_sz0, NULL);
    vtk_set_detach_u_frac(0.5);
    snprintf(path, sizeof(path), "%s/vtk/Mesh_step_%06d.vtk", OUT_ROOT, step);
    vtk_write_mesh_region(path, g_tet_phys, g_nx0, g_ny0, g_nz0);
    snprintf(path, sizeof(path), "%s/vtk/Particle_step_%06d.vtk", OUT_ROOT, step);
    vtk_write_spheres(path);
    snprintf(path, sizeof(path), "%s/vtk/Bond_step_%06d.vtk", OUT_ROOT, step);
    vtk_write_bonds(path);
    snprintf(path, sizeof(path), "%s/vtk/Crack_step_%06d.vtk", OUT_ROOT, step);
    vtk_write_broken_bonds(path);
    snprintf(path, sizeof(path), "%s/vtk/Disc_step_%06d.vtk", OUT_ROOT, step);
    write_disc_vtk(path);
    snprintf(path, sizeof(path), "%s/vtk/Interface_step_%06d.vtk", OUT_ROOT, step);
    vtk_write_spheres_mode(path, MOTION_PROXY);
}

int main(void)
{
    GeometryExtractConfig gcfg;
    ProtoGeometryContext gctx;
    GeometryMask mask;
    BoxDensePackConfig pcfg;
    BoxDensePackReport prep;
    ParticlePackReport prep_ov;
    CouplingWallOps wall;
    FILE *fc, *fb, *fe, *fl;
    char path[512];
    int counts[4];
    int n_proxy = 0, n_free = 0, n_orphan = 0;
    int n_steps, step, i;
    int need_s, need_b;
    int broken0, broken_end;
    int first_id = -1, first_step = -1;
    double Fpeak = 0.0, Rmean, Rmax_act, V_sphere, slip, vmax;
    int fail = 0;
    int gate_mesh = 0, gate_pack = 0, gate_mask = 0, gate_proxy = 0;
    int gate_bond = 0, gate_engage = 0, gate_break = 0, gate_nan = 1;
    int gate_slip = 1, gate_roll_cut = 0, gate_cavity = 0;
    int n_roll_contact = 0, n_fixed_fem = 0;
    double dem_xmin, dem_xmax, dem_ymin, dem_ymax, dem_zmin, dem_zmax;

    ensure_dirs();
    printf("[B6-E2-R3D] true 3D pocket SYM roll | OUT=%s\n", OUT_ROOT);
    printf("[B6-E2-R3D] identity: exploratory, not MultiFracS calibrated\n");

    V_sphere = (4.0 / 3.0) * M_PI * R_PART * R_PART * R_PART;
    {
        double Lx = L_POCKET + 2.0 * IFACE_SHELL;
        double Ly = H_POCKET + IFACE_SHELL;
        double Lz = W_POCKET + 2.0 * IFACE_SHELL;
        need_s = (int)floor(PHI_TARGET * Lx * Ly * Lz / V_sphere + 0.5) + 256;
    }
    if (need_s < 4096) need_s = 4096;
    need_b = need_s * 16;
    if (prototype_initialize(8192, 16384, need_s, need_b) != 0)
        return 1;
    bond_num = 0;
    sphere_num = 0;

    g_tet_phys = (int *)calloc((size_t)proto_cap_tet, sizeof(int));
    if (!g_tet_phys) {
        prototype_finalize();
        return 1;
    }
    if (load_r3d_mesh(g_tet_phys) != 0) {
        fprintf(stderr, "[B6-E2-R3D] Gmsh import failed (%s)\n", MSH_PATH);
        prototype_finalize();
        return 1;
    }
    gate_mesh = 1;

    memset(&gcfg, 0, sizeof(gcfg));
    gcfg.shape = GEOM_SHAPE_BOX;
    gcfg.plate_source = GEOM_PLATE_FROM_SPECIMEN_EXTENT;
    if (geometry_extract_from_mesh(&gcfg, &gctx) != 0) {
        prototype_finalize();
        return 1;
    }
    /* Specimen AABB must cover outer rock + pocket (mesh only has FAR). */
    gctx.pack_xmin = -0.5 * L_FEM;
    gctx.pack_xmax = 0.5 * L_FEM;
    gctx.pack_ymin = -H_FEM;
    gctx.pack_ymax = 0.0;
    gctx.pack_zmin = -0.5 * W_FEM;
    gctx.pack_zmax = 0.5 * W_FEM;
    gctx.center[0] = 0.0;
    gctx.center[1] = -0.5 * H_FEM;
    gctx.center[2] = 0.0;

    dem_xmin = -0.5 * L_POCKET;
    dem_xmax = 0.5 * L_POCKET;
    dem_ymin = -H_POCKET;
    dem_ymax = 0.0;
    dem_zmin = -0.5 * W_POCKET;
    dem_zmax = 0.5 * W_POCKET;

    memset(&pcfg, 0, sizeof(pcfg));
    /* Pack DEM pocket + INTERFACE shell (shell sits in FEM wall volume). */
    pcfg.xmin = dem_xmin - IFACE_SHELL;
    pcfg.xmax = dem_xmax + IFACE_SHELL;
    pcfg.ymin = dem_ymin - IFACE_SHELL;
    pcfg.ymax = dem_ymax; /* open top stays at y=0 */
    pcfg.zmin = dem_zmin - IFACE_SHELL;
    pcfg.zmax = dem_zmax + IFACE_SHELL;
    pcfg.R = R_PART;
    pcfg.rho = RHO;
    pcfg.phi_target = PHI_TARGET;
    pcfg.seed = PACK_SEED;
    pcfg.R_start_frac = 0.35;
    pcfg.dR_frac = 0.02;
    pcfg.max_stage = 80;
    pcfg.iter_per_stage = 80;
    pcfg.push_frac = 0.52;

    if (sphere_generate_box_random_dense(&pcfg, &prep) != 0) {
        fprintf(stderr, "[B6-E2-R3D] pack failed\n");
        prototype_finalize();
        return 2;
    }
    for (i = 0; i < sphere_num; ++i) {
        double m = RHO * (4.0 / 3.0) * M_PI *
                   sphere_radius[i] * sphere_radius[i] * sphere_radius[i];
        sphere_mass[i] = m;
    }

    if (geometry_mask_box_pocket(&gctx,
                                 dem_xmin, dem_xmax,
                                 dem_ymin, dem_ymax,
                                 dem_zmin, dem_zmax,
                                 IFACE_SHELL, &mask) != 0 ||
        sphere_clip_to_mask(&mask,
                            (1 << GEOM_ZONE_DEM) | (1 << GEOM_ZONE_INTERFACE)) != 0) {
        prototype_finalize();
        return 2;
    }
    particle_pack_verify(&prep_ov, 1.0e-12);
    sphere_mask_zone_census(&mask, counts);
    if (sphere_num > 0 && counts[GEOM_ZONE_DEM] > 0 &&
        counts[GEOM_ZONE_FAR_FEM] == 0 && prep.overlap_pairs == 0)
        gate_pack = 1;
    else
        fail = 1;
    if (prep_ov.overlap_pairs == 0) gate_mask = 1;
    else fail = 1;

    /* Cavity gate: no FEM tet centroid inside DEM AABB. */
    {
        int t, n_in = 0;
        for (t = 0; t < tet_num; ++t) {
            int n1 = tet_node1[t], n2 = tet_node2[t];
            int n3 = tet_node3[t], n4 = tet_node4[t];
            double cx = 0.25 * (node_x[n1] + node_x[n2] + node_x[n3] + node_x[n4]);
            double cy = 0.25 * (node_y[n1] + node_y[n2] + node_y[n3] + node_y[n4]);
            double cz = 0.25 * (node_z[n1] + node_z[n2] + node_z[n3] + node_z[n4]);
            if (cx >= dem_xmin && cx <= dem_xmax &&
                cy >= dem_ymin && cy <= dem_ymax &&
                cz >= dem_zmin && cz <= dem_zmax)
                n_in++;
        }
        gate_cavity = (n_in == 0) ? 1 : 0;
        if (!gate_cavity) fail = 1;
        printf("[B6-E2-R3D] cavity_check tet_centroids_in_DEM=%d gate=%d\n",
               n_in, gate_cavity);
    }

    if (sphere_find_host_tet() != 0) {
        prototype_finalize();
        return 1;
    }
    if (sphere_apply_proxy_layer_from_mask(&mask, SHELL_W,
                                           &n_proxy, &n_free, &n_orphan) != 0) {
        prototype_finalize();
        return 1;
    }
    if (n_proxy > 0 && n_free > 0) gate_proxy = 1;
    else fail = 1;

    Rmean = mean_radius();
    Rmax_act = max_radius();
    proto_sphere_radius = Rmean;
    proto_pack_spacing = 2.0 * Rmean;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 0.10 * Rmean;
    proto_bond_rcut = 2.0 * Rmax_act + proto_bond_gap_tol + 1.0e-4;
    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) {
        prototype_finalize();
        return 1;
    }
    set_bond_demo_fracture();
    broken0 = count_broken();
    if (bond_num > 0) gate_bond = 1;
    else fail = 1;

    memset(&g_disc, 0, sizeof(g_disc));
    g_disc.x = -0.5 * L_POCKET + R_D;
    g_disc.y = R_D;
    g_disc.z = 0.0;
    g_disc.R_roll = R_D;
    memset(&g_cutter, 0, sizeof(g_cutter));
    g_cutter.R_d = R_D;
    g_cutter.W_c = W_C;
    g_cutter.kn = KN_CONTACT;
    g_cutter.gap_tol = GAP_TOL_C;

    memset(&wall, 0, sizeof(wall));
    wall.advance = cutter_advance;
    wall.apply_fem = NULL;
    wall.apply_dem = cutter_apply_dem;

    fem_set_material(E_FEM, NU_FEM, RHO);
    fem_set_damping(FEM_DAMP);
    if (fem_setup_from_current_mesh() != 0) {
        prototype_finalize();
        return 1;
    }
    fix_bottom_fem();
    for (i = 0; i < node_num; ++i)
        if (fem_node_is_fixed(i)) n_fixed_fem++;

    g_nx0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_ny0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_nz0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    if (!g_nx0 || !g_ny0 || !g_nz0) {
        prototype_finalize();
        return 1;
    }
    for (i = 0; i < node_num; ++i) {
        g_nx0[i] = node_x[i];
        g_ny0[i] = node_y[i];
        g_nz0[i] = node_z[i];
    }

    g_sx0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_sy0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_sz0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!g_sx0 || !g_sy0 || !g_sz0) {
        prototype_finalize();
        return 1;
    }
    for (i = 0; i < sphere_num; ++i) {
        g_sx0[i] = sphere_x[i];
        g_sy0[i] = sphere_y[i];
        g_sz0[i] = sphere_z[i];
    }

    proto_dt = DT;
    proto_time = 0.0;
    coupling_set_time_mode(COUPLING_TIME_SYNC);
    proto_pp_interaction_law = PP_LAW_CONTACT_PLUS_BOND;
    proto_pp_contact_kn = KN_DEMO;
    proto_pp_skip_active_bond = 1;
    n_steps = (int)((T_PEN + T_ROLL) / DT + 0.5);

    snprintf(path, sizeof(path), "%s/curve/force_path.csv", OUT_ROOT);
    fc = fopen(path, "w");
    snprintf(path, sizeof(path), "%s/curve/broken_ratio.csv", OUT_ROOT);
    fb = fopen(path, "w");
    snprintf(path, sizeof(path), "%s/events/bond_break.csv", OUT_ROOT);
    fe = fopen(path, "w");
    if (!fc || !fb || !fe) {
        prototype_finalize();
        return 1;
    }
    fprintf(fc, "step,t,x,theta,V,omega,slip,Fn,Fr,Fs,F,n_cd,n_broken\n");
    fprintf(fb, "step,t,x,n_broken,broken_ratio\n");
    fprintf(fe, "step,bond_id,x_mid,y_mid,z_mid,Fn\n");

    printf("[B6-E2-R3D] n=%d free=%d proxy=%d orphan=%d bonds=%d "
           "DEM/IF/FAR=%d/%d/%d fixed_fem=%d\n",
           sphere_num, n_free, n_proxy, n_orphan, bond_num,
           counts[GEOM_ZONE_DEM], counts[GEOM_ZONE_INTERFACE],
           counts[GEOM_ZONE_FAR_FEM], n_fixed_fem);

    r3d_vtk_dump(0);

    for (step = 0; step <= n_steps; ++step) {
        double F, bratio;
        int n_new, b;

        coupling_step(&wall, dem_damp, 0.98);
        n_new = bond_check_break(step);
        if (n_new < 0) n_new = 0;

        if (any_nan()) {
            gate_nan = 0;
            fail = 1;
            break;
        }

        vmax = fabs(g_disc.V) > 1e-30 ? fabs(g_disc.V) : 1.0;
        slip = fabs(g_disc.V - g_disc.omega * g_disc.R_roll) / vmax;
        if (proto_time > T_PEN && slip > 1e-12) gate_slip = 0;
        if (proto_time > T_PEN && g_cutter.contacts > 0) n_roll_contact++;

        F = g_cutter.reaction;
        if (F > Fpeak) Fpeak = F;
        if (g_cutter.contacts > 0 || F > 1e-3) gate_engage = 1;

        for (b = 0; b < bond_num; ++b) {
            int a, c;
            if (bond_break_step[b] != step) continue;
            a = bond_sphereA[b];
            c = bond_sphereB[b];
            fprintf(fe, "%d,%d,%.8e,%.8e,%.8e,%.8e\n",
                    step, b,
                    0.5 * (sphere_x[a] + sphere_x[c]),
                    0.5 * (sphere_y[a] + sphere_y[c]),
                    0.5 * (sphere_z[a] + sphere_z[c]),
                    bond_fn[b]);
            if (first_id < 0) {
                first_id = b;
                first_step = step;
            }
        }

        proto_time += proto_dt;

        if (step % SAMPLE_EVERY == 0 || step == n_steps) {
            bratio = (bond_num > 0)
                ? (double)count_broken() / (double)bond_num : 0.0;
            fprintf(fc, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                    "%.8e,%.8e,%.8e,%.8e,%d,%d\n",
                    step, proto_time, g_disc.x, g_disc.theta,
                    g_disc.V, g_disc.omega, slip,
                    g_cutter.Fn, g_cutter.Fr, g_cutter.Fs, F,
                    g_cutter.contacts, count_broken());
            fprintf(fb, "%d,%.8e,%.8e,%d,%.8e\n",
                    step, proto_time, g_disc.x, count_broken(), bratio);
        }

        if (step > 0 && step % VTK_EVERY == 0)
            r3d_vtk_dump(step);
        if (step % PRINT_EVERY == 0)
            printf("[B6-E2-R3D] step=%d x=%.3e F=%.3e broken=%d cd=%d\n",
                   step, g_disc.x, F, count_broken(), g_cutter.contacts);
    }

    broken_end = count_broken();
    if (broken_end > broken0) gate_break = 1;
    else fail = 1;
    if (!gate_engage) fail = 1;
    if (n_roll_contact > 0) gate_roll_cut = 1;
    else fail = 1;
    if (!gate_mesh || !gate_pack || !gate_mask || !gate_proxy ||
        !gate_bond || !gate_nan || !gate_slip || !gate_cavity)
        fail = 1;

    r3d_vtk_dump(n_steps);
    fclose(fc);
    fclose(fb);
    fclose(fe);

    snprintf(path, sizeof(path), "%s/log/report.txt", OUT_ROOT);
    fl = fopen(path, "w");
    if (fl) {
        fprintf(fl, "identity,exploratory, not MultiFracS calibrated\n");
        fprintf(fl, "stage,B6E_E2_R3D_sym_roll\n");
        fprintf(fl, "morphology,true_3D_pocket_FAR_void (Gmsh BooleanDifference)\n");
        fprintf(fl, "dem_only_cutter_gate,1\n");
        fprintf(fl, "packing,box_random_dense_mono\n");
        fprintf(fl, "mesh_file,%s\n", MSH_PATH);
        fprintf(fl, "R_d,%.6e\n", R_D);
        fprintf(fl, "R_p,%.6e\n", Rmean);
        fprintf(fl, "Rd_over_Rp,%.6e\n", R_D / Rmean);
        fprintf(fl, "W_pocket,%.6e\n", W_POCKET);
        fprintf(fl, "W_fem,%.6e\n", W_FEM);
        fprintf(fl, "phi_solid,%.6e\n", prep.phi_solid);
        fprintf(fl, "n_spheres,%d\n", sphere_num);
        fprintf(fl, "n_free,%d\n", n_free);
        fprintf(fl, "n_proxy,%d\n", n_proxy);
        fprintf(fl, "n_orphan,%d\n", n_orphan);
        fprintf(fl, "mesh_nodes,%d\n", node_num);
        fprintf(fl, "mesh_tets,%d\n", tet_num);
        fprintf(fl, "bond_num,%d\n", bond_num);
        fprintf(fl, "broken0,%d\n", broken0);
        fprintf(fl, "broken_end,%d\n", broken_end);
        fprintf(fl, "F_peak,%.6e\n", Fpeak);
        fprintf(fl, "first_break_step,%d\n", first_step);
        fprintf(fl, "n_roll_contact_steps,%d\n", n_roll_contact);
        fprintf(fl, "gate_mesh,%d\n", gate_mesh);
        fprintf(fl, "gate_cavity,%d\n", gate_cavity);
        fprintf(fl, "gate_pack,%d\n", gate_pack);
        fprintf(fl, "gate_mask,%d\n", gate_mask);
        fprintf(fl, "gate_proxy,%d\n", gate_proxy);
        fprintf(fl, "gate_bond,%d\n", gate_bond);
        fprintf(fl, "gate_engage,%d\n", gate_engage);
        fprintf(fl, "gate_break,%d\n", gate_break);
        fprintf(fl, "gate_roll_cut,%d\n", gate_roll_cut);
        fprintf(fl, "gate_slip,%d\n", gate_slip);
        fprintf(fl, "gate_nan,%d\n", gate_nan);
        fprintf(fl, "verdict,%s\n",
                fail ? "exploratory_fail" : "exploratory_ok");
        fclose(fl);
    }

    snprintf(path, sizeof(path), "%s/log/vtk_paraview.txt", OUT_ROOT);
    fl = fopen(path, "w");
    if (fl) {
        fprintf(fl, "B6-E2-R3D ParaView checklist\n");
        fprintf(fl, "View A whole: Mesh(opacity) + Particle + Disc + Crack\n");
        fprintf(fl, "View B under cutter: Threshold Particle near tip; Crack DistToTip\n");
        fprintf(fl, "View C Detached==1 + ClusterID on Particle/Crack\n");
        fprintf(fl, "Particle fields: Detached, ClusterID, Damage, BondBrokenCount, Displacement, Velocity\n");
        fprintf(fl, "Crack fields: Broken, BreakStep, ClusterID, DistToTip\n");
        fprintf(fl, "morphology: true 3D DEM pocket; FEM FAR only (void cavity)\n");
        fclose(fl);
    }

    snprintf(path, sizeof(path), "%s/log/verdict.txt", OUT_ROOT);
    fl = fopen(path, "w");
    if (fl) {
        fprintf(fl, "%s\n", fail ? "exploratory_fail" : "exploratory_ok");
        fclose(fl);
    }

    printf("[B6-E2-R3D] done verdict=%s broken=%d→%d Fpeak=%.3e OUT=%s\n",
           fail ? "exploratory_fail" : "exploratory_ok",
           broken0, broken_end, Fpeak, OUT_ROOT);

    free(g_nx0); free(g_ny0); free(g_nz0);
    free(g_sx0); free(g_sy0); free(g_sz0);
    free(g_tet_phys);
    prototype_finalize();
    return fail ? 1 : 0;
}
