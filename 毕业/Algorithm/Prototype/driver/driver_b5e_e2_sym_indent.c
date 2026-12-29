/*
 * B5-E E2 — FEM–DEM symbiotic single-cutter indentation (exploratory)
 *
 * DEM packing: same rect_random_dense as E1-PACK (SEED/R/phi).
 * Morphology: in-driver rect FEM + vertical DEM strip + Proxy + FF/PF bonds
 *            + convex cutter on top (DEM-only contact; apply_fem OFF);
 *            bottom FEM fixed.
 *
 * Material kn/ks/Ft and continuum E are DEMO / literature-scale only.
 * Report: exploratory, not MultiFracS calibrated.
 * Output: Result/B5E_E2_sym_indent/  — NOT formal PASS.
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
#include "geometry_extractor.h"
#include "geometry_mask.h"
#include "sphere_pack_clip.h"
#include "sphere_pack_rect_dense.h"
#include "sphere_proxy_layer.h"
#include "contact_plate.h"
#include "coupling_step.h"
#include "fem_setup.h"
#include "vtk_detail.h"

#define RC          0.010
#define W_BLOCK     (8.0 * RC)   /* 0.08 */
#define H_BLOCK     (8.0 * RC)
#define CX          0.0
#define CY          (-0.5 * H_BLOCK)

#define R_MIN       0.0016
#define R_MAX       0.0024
#define RHO         2000.0
#define THICKNESS   0.004
#define PHI_TARGET  0.84
#define SEED        20260827u

#define BAND_HALF   (3.0 * RC)   /* 0.03 — exploratory pocket width */
#define IFACE_HALF  0.001
#define SHELL_W     (2.0 * R_MAX)

#define MESH_NX     16
#define MESH_NY     16
#define MESH_NZ     1
#define MESH_ZHALF  0.010

#define DELTA_MAX   0.003
#define T_RAMP      5.0e-4
#define N_HOLD      500
#define DT          1.0e-7
#define VTK_EVERY   100
#define SAMPLE_EVERY 50
#define PRINT_EVERY 500

/* Demo / exploratory — NOT MultiFracS kn/ks/Ft lock */
#define KN_DEMO     2.4e8
#define KS_DEMO     0.0
#define FT_DEMO     50.0
#define FT_STRONG   1.0e12
#define E_FEM       20.0e9
#define NU_FEM      0.20
#define KN_CONTACT  1.0e8
#define GAP_TOL_C   1.0e-12
#define ALPHA_RAD   (0.55 * 3.14159265358979323846)
#define FEM_DAMP    200.0

#define OUT_ROOT    "Result/B5E_E2_sym_indent"

static PlateContact *g_cutter;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\B5E_E2_sym_indent mkdir Result\\B5E_E2_sym_indent");
    system("if not exist Result\\B5E_E2_sym_indent\\curve mkdir Result\\B5E_E2_sym_indent\\curve");
    system("if not exist Result\\B5E_E2_sym_indent\\log mkdir Result\\B5E_E2_sym_indent\\log");
    system("if not exist Result\\B5E_E2_sym_indent\\events mkdir Result\\B5E_E2_sym_indent\\events");
    system("if not exist Result\\B5E_E2_sym_indent\\vtk mkdir Result\\B5E_E2_sym_indent\\vtk");
    system("if not exist Result\\B5E_E2_sym_indent\\report mkdir Result\\B5E_E2_sym_indent\\report");
#else
    system("mkdir -p " OUT_ROOT "/curve " OUT_ROOT "/log "
           OUT_ROOT "/events " OUT_ROOT "/vtk " OUT_ROOT "/report");
#endif
}

static void fill_pack_cfg(RectDensePackConfig *cfg)
{
    memset(cfg, 0, sizeof(*cfg));
    cfg->cx = CX;
    cfg->cy = CY;
    cfg->half_w = 0.5 * W_BLOCK;
    cfg->half_h = 0.5 * H_BLOCK;
    cfg->R_min = R_MIN;
    cfg->R_max = R_MAX;
    cfg->rho = RHO;
    cfg->thickness = THICKNESS;
    cfg->phi_target = PHI_TARGET;
    cfg->seed = SEED;
    cfg->sep_eps = 1.0e-9;
    cfg->s_start = 0.85;
    cfg->ds_init = 0.02;
    cfg->ds_tol = 1.0e-4;
    cfg->max_stage = 200;
    cfg->max_recov = 600;
    cfg->iter_per_stage = 2000;
    cfg->shake_frac = 0.08;
    cfg->shake_per_level = 4;
    cfg->max_insert = 400;
    cfg->void_step_div = 4;
    cfg->drift_frac = 0.25;
}

/* Specimen: x in [-W/2,W/2], y in [-H,0], z in [-MESH_ZHALF, MESH_ZHALF] */
static int build_rect_mesh(void)
{
    int ix, iy, iz;
    int nxp = MESH_NX + 1, nyp = MESH_NY + 1, nzp = MESH_NZ + 1;
    int n_nodes = nxp * nyp * nzp;
    double xmin = -0.5 * W_BLOCK, xmax = 0.5 * W_BLOCK;
    double ymin = -H_BLOCK, ymax = 0.0;
    double zmin = -MESH_ZHALF, zmax = MESH_ZHALF;
    double dx = (xmax - xmin) / (double)MESH_NX;
    double dy = (ymax - ymin) / (double)MESH_NY;
    double dz = (zmax - zmin) / (double)MESH_NZ;

    if (n_nodes > proto_cap_node || MESH_NX * MESH_NY * MESH_NZ * 5 > proto_cap_tet)
        return -1;

    node_num = n_nodes;
    for (iz = 0; iz < nzp; ++iz) {
        for (iy = 0; iy < nyp; ++iy) {
            for (ix = 0; ix < nxp; ++ix) {
                int id = ix + nxp * (iy + nyp * iz);
                node_x[id] = xmin + dx * (double)ix;
                node_y[id] = ymin + dy * (double)iy;
                node_z[id] = zmin + dz * (double)iz;
                node_vx[id] = node_vy[id] = node_vz[id] = 0.0;
                node_fx[id] = node_fy[id] = node_fz[id] = 0.0;
                node_mass[id] = 0.0;
            }
        }
    }

    tet_num = 0;
    for (iz = 0; iz < MESH_NZ; ++iz) {
        for (iy = 0; iy < MESH_NY; ++iy) {
            for (ix = 0; ix < MESH_NX; ++ix) {
                int n000 = ix + nxp * (iy + nyp * iz);
                int n100 = (ix + 1) + nxp * (iy + nyp * iz);
                int n010 = ix + nxp * ((iy + 1) + nyp * iz);
                int n110 = (ix + 1) + nxp * ((iy + 1) + nyp * iz);
                int n001 = ix + nxp * (iy + nyp * (iz + 1));
                int n101 = (ix + 1) + nxp * (iy + nyp * (iz + 1));
                int n011 = ix + nxp * ((iy + 1) + nyp * (iz + 1));
                int n111 = (ix + 1) + nxp * ((iy + 1) + nyp * (iz + 1));
                int loc[8];
                int t = tet_num;

                loc[0] = n000; loc[1] = n100; loc[2] = n110; loc[3] = n010;
                loc[4] = n001; loc[5] = n101; loc[6] = n111; loc[7] = n011;

                tet_node1[t] = loc[0]; tet_node2[t] = loc[1];
                tet_node3[t] = loc[3]; tet_node4[t] = loc[4];
                tet_region[t] = REGION_FEM; t++;

                tet_node1[t] = loc[1]; tet_node2[t] = loc[2];
                tet_node3[t] = loc[3]; tet_node4[t] = loc[6];
                tet_region[t] = REGION_FEM; t++;

                tet_node1[t] = loc[1]; tet_node2[t] = loc[4];
                tet_node3[t] = loc[5]; tet_node4[t] = loc[6];
                tet_region[t] = REGION_FEM; t++;

                tet_node1[t] = loc[3]; tet_node2[t] = loc[4];
                tet_node3[t] = loc[6]; tet_node4[t] = loc[7];
                tet_region[t] = REGION_FEM; t++;

                tet_node1[t] = loc[1]; tet_node2[t] = loc[3];
                tet_node3[t] = loc[4]; tet_node4[t] = loc[6];
                tet_region[t] = REGION_FEM; t++;

                tet_num = t;
            }
        }
    }
    printf("[E2] mesh nodes=%d tets=%d\n", node_num, tet_num);
    return 0;
}

static void fix_bottom_fem(void)
{
    int i;
    double ymin = -H_BLOCK;
    fem_clear_bc();
    for (i = 0; i < node_num; ++i) {
        if (node_y[i] <= ymin + 1.0e-9)
            fem_fix_node(i);
    }
}

static void cutter_advance(void)
{
    plate_contact_advance(g_cutter, proto_time);
}

/* B5-E E3-FIX: DEM-only cutter gate — do NOT call apply_to_fem.
 * Design: cutter may contact DEM pocket only; FEM top must not see the knife. */

static void cutter_apply_dem(void)
{
    plate_contact_apply_to_dem(g_cutter, NULL);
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

static int bond_type_of(int b)
{
    int a = bond_sphereA[b], c = bond_sphereB[b];
    int ma = sphere_motion_mode[a], mb = sphere_motion_mode[c];
    if (ma == MOTION_FREE && mb == MOTION_FREE) return 0;
    if ((ma == MOTION_PROXY && mb == MOTION_FREE) ||
        (ma == MOTION_FREE && mb == MOTION_PROXY)) return 1;
    return 2;
}

static int count_broken(void)
{
    int b, n = 0;
    for (b = 0; b < bond_num; ++b)
        if (bond_active[b] == BOND_BROKEN) n++;
    return n;
}

static void census_broken(int *ff_b, int *pf_b, int *pp_b)
{
    int b;
    *ff_b = *pf_b = *pp_b = 0;
    for (b = 0; b < bond_num; ++b) {
        int ty, br;
        if (bond_active[b] != BOND_BROKEN) continue;
        ty = bond_type_of(b);
        br = 1;
        (void)br;
        if (ty == 0) (*ff_b)++;
        else if (ty == 1) (*pf_b)++;
        else (*pp_b)++;
    }
}

static int any_nan(void)
{
    int i, b;
    for (i = 0; i < sphere_num; ++i) {
        if (!isfinite(sphere_x[i]) || !isfinite(sphere_y[i]) ||
            !isfinite(sphere_vx[i]) || !isfinite(sphere_vy[i]))
            return 1;
    }
    for (i = 0; i < node_num; ++i) {
        if (!isfinite(node_x[i]) || !isfinite(node_y[i]))
            return 1;
    }
    for (b = 0; b < bond_num; ++b) {
        if (!isfinite(bond_fn[b])) return 1;
    }
    return 0;
}

static double mean_radius(void)
{
    int i;
    double s = 0.0;
    if (sphere_num <= 0) return 0.5 * (R_MIN + R_MAX);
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

static double *g_nx0, *g_ny0, *g_nz0;
static double *g_sx0, *g_sy0, *g_sz0;

static void e2_vtk_dump(int step)
{
    double Cy = plate_contact_arc_cy(g_cutter);
    vtk_timeline_write_b5e(OUT_ROOT, step, 1,
                           g_nx0, g_ny0, g_nz0,
                           0.0, Cy, g_cutter->arc_R, g_cutter->arc_alpha);
}

int main(void)
{
    GeometryExtractConfig gcfg;
    ProtoGeometryContext gctx;
    GeometryMask mask;
    RectDensePackConfig pcfg;
    RectDensePackReport prep_pack;
    ParticlePackReport prep;
    PlateContact cutter;
    CouplingWallOps wall;
    FILE *fc, *fb, *fe, *fl;
    char path[512];
    int counts[4];
    int n_proxy = 0, n_free = 0, n_orphan = 0;
    int n_steps, step;
    int broken0, broken_end, event_count = 0;
    int first_id = -1, first_step = -1;
    int tip_first_id = -1, tip_first_step = -1;
    double tip_first_x = 0.0, tip_first_y = 0.0;
    double Fpeak = 0.0, Rmean, Rmax_act;
    int fail = 0;
    int gate_mesh = 0, gate_pack = 0, gate_mask = 0, gate_proxy = 0;
    int gate_bond = 0, gate_engage = 0, gate_break = 0, gate_nan = 1;
    int ff_b = 0, pf_b = 0, pp_b = 0;
    int n_fixed_fem = 0;

    ensure_dirs();
    printf("[E2] B5-E symbiotic indent | rdense + convex cutter | OUT=%s\n",
           OUT_ROOT);
    printf("[E2] identity: exploratory, not MultiFracS calibrated\n");

    /* spheres after clip ~ half of 406; bonds scale with N */
    if (prototype_initialize(8192, 16384, 2500, 16384) != 0)
        return 1;
    bond_num = 0;
    sphere_num = 0;

    if (build_rect_mesh() != 0) {
        prototype_finalize();
        return 1;
    }
    gate_mesh = 1;

    memset(&gcfg, 0, sizeof(gcfg));
    gcfg.shape = GEOM_SHAPE_BOX;
    gcfg.plate_source = GEOM_PLATE_FROM_SPECIMEN_EXTENT;
    gcfg.tet_physical_id = NULL;
    gcfg.n_specimen_phys = 0;
    if (geometry_extract_from_mesh(&gcfg, &gctx) != 0) {
        prototype_finalize();
        return 1;
    }

    fill_pack_cfg(&pcfg);
    if (sphere_generate_rect_random_dense(&pcfg, &prep_pack) != 0) {
        fprintf(stderr, "[E2] rdense pack failed\n");
        prototype_finalize();
        return 2;
    }
    /* Skip clip_to_geometry: pack is already inset in xy; z=0 midplane
     * would false-reject under BOX inset-by-R z test. */
    if (geometry_mask_box_strip(&gctx, BAND_HALF, IFACE_HALF, 1.0, 0.0, &mask) != 0 ||
        sphere_clip_to_mask(&mask,
                            (1 << GEOM_ZONE_DEM) | (1 << GEOM_ZONE_INTERFACE)) != 0) {
        prototype_finalize();
        return 2;
    }
    particle_pack_verify(&prep, 1.0e-12);
    sphere_mask_zone_census(&mask, counts);
    if (sphere_num > 0 && counts[GEOM_ZONE_DEM] > 0 &&
        counts[GEOM_ZONE_FAR_FEM] == 0)
        gate_pack = 1;
    else
        fail = 1;
    if (prep.overlap_pairs == 0) gate_mask = 1;
    else fail = 1;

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
    /* rdense has positive surface gaps (no soft overlap); CONTACT needs
     * gap_tol large enough for near-neighbors (E1-PACK min gap ~1.5e-5). */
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

    memset(&cutter, 0, sizeof(cutter));
    cutter.name = "ConvexCutter";
    cutter.body_id = 6;
    cutter.normal_sign = -1;
    cutter.kn = KN_CONTACT;
    cutter.gap_tol = GAP_TOL_C;
    cutter.x_lo = -1.5 * RC;
    cutter.x_hi = 1.5 * RC;
    cutter.arc_cy0 = RC;
    plate_contact_set_convex_arc(&cutter, RC, ALPHA_RAD);
    plate_contact_set_ramp(&cutter, -DELTA_MAX, T_RAMP);
    plate_contact_reset(&cutter);
    g_cutter = &cutter;

    memset(&wall, 0, sizeof(wall));
    wall.advance = cutter_advance;
    wall.apply_fem = NULL; /* E3-FIX: DEM-only cutter gate */
    wall.apply_dem = cutter_apply_dem;

    fem_set_material(E_FEM, NU_FEM, RHO);
    fem_set_damping(FEM_DAMP);
    if (fem_setup_from_current_mesh() != 0) {
        prototype_finalize();
        return 1;
    }
    fix_bottom_fem();
    {
        int i;
        for (i = 0; i < node_num; ++i)
            if (fem_node_is_fixed(i)) n_fixed_fem++;
    }

    g_nx0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_ny0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_nz0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_sx0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_sy0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_sz0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!g_nx0 || !g_ny0 || !g_nz0 || !g_sx0 || !g_sy0 || !g_sz0) {
        prototype_finalize();
        return 1;
    }
    {
        int i;
        for (i = 0; i < node_num; ++i) {
            g_nx0[i] = node_x[i];
            g_ny0[i] = node_y[i];
            g_nz0[i] = node_z[i];
        }
        for (i = 0; i < sphere_num; ++i) {
            g_sx0[i] = sphere_x[i];
            g_sy0[i] = sphere_y[i];
            g_sz0[i] = sphere_z[i];
        }
    }
    vtk_set_sphere_ref(g_sx0, g_sy0, g_sz0, NULL);

    proto_dt = DT;
    proto_time = 0.0;
    coupling_set_time_mode(COUPLING_TIME_SYNC);
    /* Soft PP contact after bond break — not a change to bond kn/ks/Ft */
    proto_pp_interaction_law = PP_LAW_CONTACT_PLUS_BOND;
    proto_pp_contact_kn = KN_DEMO;
    proto_pp_skip_active_bond = 1;
    n_steps = (int)(T_RAMP / DT + 0.5) + N_HOLD;

    snprintf(path, sizeof(path), "%s/curve/force_penetration.csv", OUT_ROOT);
    fc = fopen(path, "w");
    snprintf(path, sizeof(path), "%s/curve/broken_ratio.csv", OUT_ROOT);
    fb = fopen(path, "w");
    snprintf(path, sizeof(path), "%s/events/bond_break.csv", OUT_ROOT);
    fe = fopen(path, "w");
    if (!fc || !fb || !fe) {
        prototype_finalize();
        return 1;
    }
    fprintf(fc, "step,t,delta,tip_y,F,F_dem,F_fem,n_cd,n_cf,max_pen,n_broken\n");
    fprintf(fb, "step,t,delta,n_broken,broken_ratio,ff_b,pf_b,pp_b\n");
    fprintf(fe, "step,bond_id,type,x_mid,y_mid,Fn\n");

    printf("[E2] setup n=%d free=%d proxy=%d orphan=%d bonds=%d "
           "DEM/IF/FAR=%d/%d/%d fixed_fem=%d\n",
           sphere_num, n_free, n_proxy, n_orphan, bond_num,
           counts[GEOM_ZONE_DEM], counts[GEOM_ZONE_INTERFACE],
           counts[GEOM_ZONE_FAR_FEM], n_fixed_fem);

    e2_vtk_dump(0);

    for (step = 0; step <= n_steps; ++step) {
        double F, tip_y, bratio;
        int n_new, b;

        coupling_step(&wall, dem_damp, 0.98);
        n_new = bond_check_break(step);
        if (n_new < 0) n_new = 0;

        if (any_nan()) {
            gate_nan = 0;
            fail = 1;
            fprintf(stderr, "[E2] NaN at step %d\n", step);
            break;
        }

        F = plate_contact_reaction_total(&cutter);
        tip_y = plate_contact_arc_cy(&cutter) - RC;
        if (F > Fpeak) Fpeak = F;
        if (cutter.contacts_dem > 0 || F > 1.0e-3)
            gate_engage = 1;

        for (b = 0; b < bond_num; ++b) {
            int a, c;
            double xm, ym;
            if (bond_break_step[b] != step) continue;
            a = bond_sphereA[b];
            c = bond_sphereB[b];
            xm = 0.5 * (sphere_x[a] + sphere_x[c]);
            ym = 0.5 * (sphere_y[a] + sphere_y[c]);
            fprintf(fe, "%d,%d,%d,%.8e,%.8e,%.8e\n",
                    step, b, bond_type_of(b), xm, ym, bond_fn[b]);
            event_count++;
            if (first_id < 0) {
                first_id = b;
                first_step = step;
            }
            if (tip_first_id < 0 && fabs(xm) <= 1.5 * RC && ym > -2.0 * RC) {
                tip_first_id = b;
                tip_first_step = step;
                tip_first_x = xm;
                tip_first_y = ym;
            }
        }

        proto_time += proto_dt;

        if (step % SAMPLE_EVERY == 0 || step == n_steps) {
            census_broken(&ff_b, &pf_b, &pp_b);
            bratio = (bond_num > 0)
                ? (double)count_broken() / (double)bond_num : 0.0;
            fprintf(fc, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%d,%d,%.8e,%d\n",
                    step, proto_time, fabs(cutter.cur_offset), tip_y,
                    F, fabs(cutter.reaction_dem), fabs(cutter.reaction_fem),
                    cutter.contacts_dem, cutter.contacts_fem,
                    cutter.max_pen_dem > cutter.max_pen_fem
                        ? cutter.max_pen_dem : cutter.max_pen_fem,
                    count_broken());
            fprintf(fb, "%d,%.8e,%.8e,%d,%.8e,%d,%d,%d\n",
                    step, proto_time, fabs(cutter.cur_offset),
                    count_broken(), bratio, ff_b, pf_b, pp_b);
        }

        if (step > 0 && step % VTK_EVERY == 0)
            e2_vtk_dump(step);

        if (step % PRINT_EVERY == 0)
            printf("[E2] step=%d delta=%.3e F=%.3e broken=%d cd=%d\n",
                   step, fabs(cutter.cur_offset), F, count_broken(),
                   cutter.contacts_dem);
    }

    broken_end = count_broken();
    census_broken(&ff_b, &pf_b, &pp_b);
    if (broken_end > broken0) gate_break = 1;
    else fail = 1;
    if (!gate_engage) fail = 1;
    if (!gate_nan) fail = 1;

    e2_vtk_dump(n_steps);

    fclose(fc);
    fclose(fb);
    fclose(fe);

    snprintf(path, sizeof(path), "%s/log/vtk_paraview.txt", OUT_ROOT);
    fl = fopen(path, "w");
    if (fl) {
        fprintf(fl, "B5-E E2 ParaView note (glyph particles)\n");
        fprintf(fl, "identity: exploratory, not MultiFracS calibrated\n");
        fprintf(fl,
                "scope: 3D-sphere representation of 2D indentation "
                "(NOT 3D roller)\n");
        fprintf(fl, "files: Mesh Particle Bond Crack Cutter Interface\n");
        fprintf(fl, "Particle: center points + radius — Glyph > Sphere\n");
        fprintf(fl, "  Scale By: radius, Scale Factor: 1, Theta/Phi Res: 32+\n");
        fprintf(fl, "  Threshold RegionType/is_free=1 to hide Proxy\n");
        fprintf(fl, "Interface: PROXY only (weak/toggle)\n");
        fprintf(fl, "Mesh: FEM far field (Opacity ~0.2)\n");
        fprintf(fl, "Cutter: follows delta(t)\n");
        fprintf(fl, "ViewB: Cutter+Particle(FREE)+Crack\n");
        fprintf(fl, "vtk_every: %d\n", VTK_EVERY);
        fprintf(fl, "\n=== E2 ParaView gate (LOCKED 2026-08-27, PASSED) ===\n");
        fprintf(fl, "process checklist:\n");
        fprintf(fl, "  1 cutter full indentation\n");
        fprintf(fl, "  2 tip engages DEM\n");
        fprintf(fl, "  3 first_break nearby first broken bonds\n");
        fprintf(fl, "  4 Crack / BondBroken zone keeps growing\n");
        fprintf(fl, "  5 local crush zone under tip\n");
        fprintf(fl, "  6 visible particle displacement / rearrange\n");
        fprintf(fl, "  7 max penetration reached\n");
        fprintf(fl, "MUST: no obvious FREE-FREE pen; cutter visible; "
                "crack grows; motion visible; dense VTK\n");
        fprintf(fl, "NOT required: flying debris; chip ejection; impact; "
                "temperature; rolling cutter\n");
        fprintf(fl, "next: 3D Cutter/Roller = penetration + rotation "
                "(out of E2)\n");
        fclose(fl);
    }

    snprintf(path, sizeof(path), "%s/log/report.txt", OUT_ROOT);
    fl = fopen(path, "w");
    if (fl) {
        fprintf(fl, "identity,exploratory, not MultiFracS calibrated\n");
        fprintf(fl, "stage,E2_SYM_indent\n");
        fprintf(fl, "dem_only_cutter_gate,1\n");
        fprintf(fl, "wall_apply_fem,OFF\n");
        fprintf(fl, "vtk_presentation,glyph_points+Mesh+Cutter+Interface\n");
        fprintf(fl, "vtk_coarse_mesh,OFF (use Glyph Sphere)\n");
        fprintf(fl, "packing,rect_random_dense (same as E1-PACK)\n");
        fprintf(fl, "seed,%u\n", SEED);
        fprintf(fl, "mesh_nodes,%d\n", node_num);
        fprintf(fl, "mesh_tets,%d\n", tet_num);
        fprintf(fl, "band_half,%.6e\n", BAND_HALF);
        fprintf(fl, "iface_half,%.6e\n", IFACE_HALF);
        fprintf(fl, "n_spheres,%d\n", sphere_num);
        fprintf(fl, "n_free,%d\n", n_free);
        fprintf(fl, "n_proxy,%d\n", n_proxy);
        fprintf(fl, "n_orphan,%d\n", n_orphan);
        fprintf(fl, "zone_DEM,%d\n", counts[GEOM_ZONE_DEM]);
        fprintf(fl, "zone_IFACE,%d\n", counts[GEOM_ZONE_INTERFACE]);
        fprintf(fl, "zone_FAR,%d\n", counts[GEOM_ZONE_FAR_FEM]);
        fprintf(fl, "overlap_pairs,%d\n", prep.overlap_pairs);
        fprintf(fl, "bond_num,%d\n", bond_num);
        fprintf(fl, "broken0,%d\n", broken0);
        fprintf(fl, "broken_end,%d\n", broken_end);
        fprintf(fl, "events,%d\n", event_count);
        fprintf(fl, "ff_broken,%d\n", ff_b);
        fprintf(fl, "pf_broken,%d\n", pf_b);
        fprintf(fl, "pp_broken,%d\n", pp_b);
        fprintf(fl, "F_peak,%.6e\n", Fpeak);
        fprintf(fl, "kn_demo,%.6e\n", KN_DEMO);
        fprintf(fl, "Ft_demo,%.6e\n", FT_DEMO);
        fprintf(fl, "pp_law,CONTACT_PLUS_BOND\n");
        fprintf(fl, "pp_contact_kn,%.6e\n", proto_pp_contact_kn);
        fprintf(fl, "pp_skip_active_bond,%d\n", proto_pp_skip_active_bond);
        fprintf(fl, "vtk_every,%d\n", VTK_EVERY);
        fprintf(fl, "E_fem,%.6e\n", E_FEM);
        fprintf(fl, "first_break_id,%d\n", first_id);
        fprintf(fl, "first_break_step,%d\n", first_step);
        fprintf(fl, "tip_first_id,%d\n", tip_first_id);
        fprintf(fl, "tip_first_step,%d\n", tip_first_step);
        fprintf(fl, "tip_first_xy,%.6e,%.6e\n", tip_first_x, tip_first_y);
        fprintf(fl, "gate_mesh,%d\n", gate_mesh);
        fprintf(fl, "gate_pack,%d\n", gate_pack);
        fprintf(fl, "gate_mask,%d\n", gate_mask);
        fprintf(fl, "gate_proxy,%d\n", gate_proxy);
        fprintf(fl, "gate_bond,%d\n", gate_bond);
        fprintf(fl, "gate_engage,%d\n", gate_engage);
        fprintf(fl, "gate_break,%d\n", gate_break);
        fprintf(fl, "gate_nan,%d\n", gate_nan);
        fprintf(fl, "verdict,%s\n",
                fail ? "exploratory_fail" : "exploratory_ok");
        fclose(fl);
    }

    snprintf(path, sizeof(path), "%s/log/verdict.txt", OUT_ROOT);
    fl = fopen(path, "w");
    if (fl) {
        fprintf(fl, "%s\n", fail ? "exploratory_fail" : "exploratory_ok");
        fclose(fl);
    }

    snprintf(path, sizeof(path), "%s/report/setup.csv", OUT_ROOT);
    fl = fopen(path, "w");
    if (fl) {
        fprintf(fl, "metric,value\n");
        fprintf(fl, "pack_n_pre_clip,%d\n", prep_pack.n_spheres);
        fprintf(fl, "pack_phi,%.8e\n", prep_pack.phi_achieved);
        fprintf(fl, "n_after_clip,%d\n", sphere_num);
        fprintf(fl, "n_proxy,%d\n", n_proxy);
        fprintf(fl, "n_free,%d\n", n_free);
        fprintf(fl, "bonds,%d\n", bond_num);
        fclose(fl);
    }

    printf("[E2] done verdict=%s Fpeak=%.3e broken=%d→%d OUT=%s\n",
           fail ? "exploratory_fail" : "exploratory_ok",
           Fpeak, broken0, broken_end, OUT_ROOT);

    free(g_nx0); free(g_ny0); free(g_nz0);
    free(g_sx0); free(g_sy0); free(g_sz0);
    prototype_finalize();
    return fail ? 3 : 0;
}
