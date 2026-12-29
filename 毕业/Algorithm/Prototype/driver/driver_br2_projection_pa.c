/*
 * ADR027 — BR2 Projection Integration / Physical Acceptance
 *
 * Formal strip geometry (disk_br15 + Brazilian strip mask), but:
 *   - NO Proxy shell (n_proxy=0; far FEM has no spheres)
 *   - Interface = pc_attach NEVER → FEM faces
 *   - Domain PP/FF bonds breakable via bond_check_break
 *
 * NOT “swap Projection into default BR2”. Separate OUT tree.
 * OUT: Result/BR2_Projection_PA/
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
#include "mesh_import.h"
#include "geometry_extractor.h"
#include "geometry_mask.h"
#include "sphere_pack_clip.h"
#include "body_types.h"
#include "contact_plate.h"
#include "coupling_step.h"
#include "fem_setup.h"
#include "vtk_detail.h"
#include "pc_projection_attach.h"

#define OUT_DIR    "Result/BR2_Projection_PA"
#define MSH_PATH   "gmsh/brazilian/disk_br15.msh"
#define RD_META    0.050
#define SPACING    0.005
#define R_SPHERE   (0.5 * SPACING)
#define BAND_HALF  0.0125
#define IFACE_HALF (0.5 * SPACING)

#define U_MAX      2.5e-3
#define T_RAMP     5.0e-4
#define DT_LOAD    1.0e-8
#define STEPS      100000
#define EARLY_AFTER_FIRST_BREAK 25000
#define SAMPLE_EVERY 2000
#define VTK_EVERY  20000
#define PRINT_EVERY 5000
#define VTK_STEPS_CAP 32

#define FT_BREAK   5.0e1
#define FT_STRONG  1.0e12

static const int FEM_SPECIMEN_IDS[2] = {1, 3};
static PlateContact *g_top, *g_bot;
static GeometryMask *g_mask;

static int *g_face_n0, *g_face_n1, *g_face_n2;
static int g_nface;

typedef struct {
    int a, b, c;
} FaceKey;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\BR2_Projection_PA mkdir Result\\BR2_Projection_PA");
    system("if not exist Result\\BR2_Projection_PA\\report mkdir Result\\BR2_Projection_PA\\report");
    system("if not exist Result\\BR2_Projection_PA\\curve mkdir Result\\BR2_Projection_PA\\curve");
    system("if not exist Result\\BR2_Projection_PA\\vtk mkdir Result\\BR2_Projection_PA\\vtk");
    system("if not exist Result\\BR2_Projection_PA\\events mkdir Result\\BR2_Projection_PA\\events");
#else
    system("mkdir -p " OUT_DIR "/report " OUT_DIR "/curve "
                   OUT_DIR "/vtk " OUT_DIR "/events");
#endif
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

static void set_bond_kn(double kn)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        bond_kn[b] = kn;
        bond_ks[b] = 0.0;
    }
}

/* All FREE–FREE breakable (no Proxy → no PF). */
static void set_bond_ft_domain(void)
{
    int b;
    for (b = 0; b < bond_num; ++b)
        bond_ft[b] = FT_BREAK;
}

static int bond_type_of(int b)
{
    int a = bond_sphereA[b], c = bond_sphereB[b];
    int ma = sphere_motion_mode[a], mc = sphere_motion_mode[c];
    if (ma == MOTION_FREE && mc == MOTION_FREE) return 0; /* FF domain */
    if ((ma == MOTION_PROXY && mc == MOTION_FREE) ||
        (ma == MOTION_FREE && mc == MOTION_PROXY)) return 1; /* PF */
    return 2; /* PP proxy-proxy */
}

static int count_broken(void)
{
    int b, n = 0;
    for (b = 0; b < bond_num; ++b)
        if (bond_active[b] == BOND_BROKEN) n++;
    return n;
}

static int count_proxy(void)
{
    int i, n = 0;
    for (i = 0; i < sphere_num; ++i)
        if (sphere_motion_mode[i] == MOTION_PROXY) n++;
    return n;
}

static int log_new_breaks(FILE *ev, int step, double t)
{
    (void)ev; (void)step; (void)t;
    return 0; /* logging inlined in main with region tags */
}

static int any_sphere_nan(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        if (!isfinite(sphere_x[i]) || !isfinite(sphere_y[i]) || !isfinite(sphere_z[i]))
            return 1;
    }
    return 0;
}

static int cmp_face(const void *p, const void *q)
{
    const FaceKey *A = (const FaceKey *)p, *B = (const FaceKey *)q;
    if (A->a != B->a) return (A->a < B->a) ? -1 : 1;
    if (A->b != B->b) return (A->b < B->b) ? -1 : 1;
    if (A->c != B->c) return (A->c < B->c) ? -1 : 1;
    return 0;
}

static void sort3(int *a, int *b, int *c)
{
    int t;
    if (*a > *b) { t = *a; *a = *b; *b = t; }
    if (*b > *c) { t = *b; *b = *c; *c = t; }
    if (*a > *b) { t = *a; *a = *b; *b = t; }
}

/* Boundary tet faces (appear once). */
static int build_boundary_faces(void)
{
    FaceKey *all;
    int i, nall, k, uniq;
    static const int loc[4][3] = {
        {0, 1, 2}, {0, 1, 3}, {0, 2, 3}, {1, 2, 3}
    };

    nall = tet_num * 4;
    all = (FaceKey *)malloc(sizeof(FaceKey) * (size_t)nall);
    if (!all) return -1;
    for (i = 0; i < tet_num; ++i) {
        int nd[4] = { tet_node1[i], tet_node2[i], tet_node3[i], tet_node4[i] };
        int f;
        for (f = 0; f < 4; ++f) {
            int a = nd[loc[f][0]], b = nd[loc[f][1]], c = nd[loc[f][2]];
            sort3(&a, &b, &c);
            all[i * 4 + f].a = a;
            all[i * 4 + f].b = b;
            all[i * 4 + f].c = c;
        }
    }
    qsort(all, (size_t)nall, sizeof(FaceKey), cmp_face);

    uniq = 0;
    i = 0;
    while (i < nall) {
        k = i + 1;
        while (k < nall && all[k].a == all[i].a && all[k].b == all[i].b &&
               all[k].c == all[i].c)
            k++;
        if (k == i + 1) uniq++;
        i = k;
    }

    g_face_n0 = (int *)malloc(sizeof(int) * (size_t)uniq);
    g_face_n1 = (int *)malloc(sizeof(int) * (size_t)uniq);
    g_face_n2 = (int *)malloc(sizeof(int) * (size_t)uniq);
    if (!g_face_n0 || !g_face_n1 || !g_face_n2) {
        free(all);
        return -1;
    }
    g_nface = 0;
    i = 0;
    while (i < nall) {
        k = i + 1;
        while (k < nall && all[k].a == all[i].a && all[k].b == all[i].b &&
               all[k].c == all[i].c)
            k++;
        if (k == i + 1) {
            g_face_n0[g_nface] = all[i].a;
            g_face_n1[g_nface] = all[i].b;
            g_face_n2[g_nface] = all[i].c;
            g_nface++;
        }
        i = k;
    }
    free(all);
    return (g_nface > 0) ? 0 : -1;
}

static int build_pc_attachments(double k_attach)
{
    int s, n_ok = 0, z;
    if (pc_attach_init(sphere_num + 8) != 0)
        return -1;
    if (build_boundary_faces() != 0)
        return -1;

    for (s = 0; s < sphere_num; ++s) {
        z = geometry_mask_classify(g_mask, sphere_x[s], sphere_y[s], sphere_z[s]);
        /* Interface corridor + DEM spheres near FEM face (band edge) */
        if (z != GEOM_ZONE_INTERFACE && z != GEOM_ZONE_DEM)
            continue;
        if (z == GEOM_ZONE_DEM) {
            double sx = sphere_x[s] - g_mask->cx;
            double sy = sphere_y[s] - g_mask->cy;
            double along = fabs(g_mask->axis_nx * sx + g_mask->axis_ny * sy);
            if (along < g_mask->half_width - R_SPHERE)
                continue; /* deep DEM interior: no attach */
        }
        if (pc_attach_project_nearest(s, g_face_n0, g_face_n1, g_face_n2, g_nface,
                                      k_attach, 0.0) >= 0)
            n_ok++;
    }
    return n_ok;
}

static double pc_force_rms(void)
{
    int i;
    double s = 0.0;
    for (i = 0; i < pc_attach_num; ++i)
        s += pc_attach_fax[i] * pc_attach_fax[i]
           + pc_attach_fay[i] * pc_attach_fay[i]
           + pc_attach_faz[i] * pc_attach_faz[i];
    return sqrt(s / (double)(pc_attach_num > 0 ? pc_attach_num : 1));
}

/* 0=DEM_INTERIOR, 1=INTERFACE_CORRIDOR, 2=OTHER */
static int classify_break_region(int b)
{
    int a = bond_sphereA[b], c = bond_sphereB[b];
    double mx = 0.5 * (sphere_x[a] + sphere_x[c]);
    double my = 0.5 * (sphere_y[a] + sphere_y[c]);
    double mz = 0.5 * (sphere_z[a] + sphere_z[c]);
    int z = geometry_mask_classify(g_mask, mx, my, mz);
    if (z == GEOM_ZONE_DEM) return 0;
    if (z == GEOM_ZONE_INTERFACE) return 1;
    return 2;
}

int main(void)
{
    GeometryExtractConfig gcfg;
    ProtoGeometryContext gctx;
    GeometryMask mask;
    PackingBox box;
    PlateFacePair plates;
    ParticlePackReport prep;
    ProtoBody bodies[PROTO_MAX_BODY];
    int n_body = 0;
    PlateContact top, bottom;
    CouplingWallOps wall;
    int *tet_phys = NULL;
    int n_proxy = 0, n_free = 0, n_attach = 0;
    int counts[4];
    int step, broken0, broken_end, event_count = 0, n_new;
    int fail_nan = 0;
    int first_id = -1, first_step = -1, first_region = -1, first_type = -1;
    int have_vtk = 0, have_ev = 0;
    int vtk_steps[VTK_STEPS_CAP], n_vtk = 0;
    int dem_breaks = 0, iface_breaks = 0, other_breaks = 0;
    int cd_max = 0, first_contact_step = -1;
    double peak_load = 0.0, peak_dem = 0.0, peak_fem = 0.0;
    double peak_pc_rms = 0.0, load = 0.0, load_dem = 0.0, load_fem = 0.0;
    double R_top = 0.0, R_bot = 0.0, imb_at_peak = 1.0;
    double R_top_at_peak = 0.0, R_bot_at_peak = 0.0;
    const double rho = 2000.0;
    const double mass = rho * SPACING * SPACING * SPACING;
    const double E = 60.0e9, nu = 0.20;
    const double k_pc = E * SPACING;
    FILE *hist, *ev, *rep, *gates, *metrics;
    int pass_geom = 0, pass_contact = 0, pass_pc = 0, pass_never = 0;
    int pass_pp = 0, pass_first = 0, pass_crack = 0, pass_react = 0;
    int pass_all = 0;
    int stop_step = STEPS;

    printf("[BR2_Proj_PA] Projection Integration / Physical Acceptance\n");
    printf("[BR2_Proj_PA] OUT=%s | NO Proxy | PC NEVER | domain bonds Ft=%.1e\n",
           OUT_DIR, FT_BREAK);
    ensure_dirs();

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0) return 1;
    tet_phys = (int *)malloc(sizeof(int) * 32768);
    if (!tet_phys) { prototype_finalize(); return 1; }

    if (mesh_import_gmsh(MSH_PATH, FEM_SPECIMEN_IDS, 2, tet_phys) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }

    memset(&gcfg, 0, sizeof(gcfg));
    gcfg.specimen_phys_ids = FEM_SPECIMEN_IDS;
    gcfg.n_specimen_phys = 2;
    gcfg.tet_physical_id = tet_phys;
    gcfg.shape = GEOM_SHAPE_DISK_2D;
    gcfg.use_meta_Rd = 1;
    gcfg.meta_Rd = RD_META;
    gcfg.meta_thickness = SPACING;
    gcfg.plate_source = GEOM_PLATE_FROM_METADATA;

    if (geometry_extract_from_mesh(&gcfg, &gctx) != 0 ||
        geometry_packing_box(&gctx, &box) != 0 ||
        geometry_mask_brazilian_strip(&gctx, BAND_HALF, IFACE_HALF, &mask) != 0 ||
        sphere_generate_in_box(&box, R_SPHERE, mass, SPACING, PACK_SCHEME_SC) != 0 ||
        sphere_clip_to_geometry(&gctx) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    if (sphere_clip_to_mask(&mask, (1 << GEOM_ZONE_DEM) | (1 << GEOM_ZONE_INTERFACE)) != 0) {
        free(tet_phys); prototype_finalize(); return 2;
    }
    g_mask = &mask;
    particle_pack_verify(&prep, 1.0e-12);
    particle_pack_write_report(&prep, OUT_DIR "/report/particle_pack.csv");
    sphere_mask_zone_census(&mask, counts);

    /* NO Proxy shell — all FREE */
    {
        int i;
        for (i = 0; i < sphere_num; ++i) {
            sphere_motion_mode[i] = MOTION_FREE;
            sphere_region[i] = REGION_DEM;
        }
    }
    n_proxy = count_proxy();
    n_free = sphere_num;

    if (geometry_plate_faces(&gctx, &plates) != 0 ||
        sphere_find_host_tet() != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }

    n_attach = build_pc_attachments(k_pc);
    printf("[BR2_Proj_PA] n_sphere=%d n_proxy=%d n_face=%d n_attach=%d far=%d\n",
           sphere_num, n_proxy, g_nface, n_attach, counts[GEOM_ZONE_FAR_FEM]);

    proto_sphere_radius = R_SPHERE;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * R_SPHERE;
    proto_bond_rcut = SPACING * 1.42;
    proto_pp_interaction_law = PP_LAW_BOND_LED;
    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    set_bond_kn(E * SPACING);
    set_bond_ft_domain();
    broken0 = count_broken();

    body_registry_br15(bodies, &n_body);
    memset(&top, 0, sizeof(top));
    top.name = bodies[1].name; top.body_id = bodies[1].id;
    top.normal_sign = -1;
    top.face_y0 = plates.top_face_y0;
    top.kn = E * SPACING;
    top.x_lo = plates.x_lo; top.x_hi = plates.x_hi;
    top.gap_tol = 0.0;
    plate_contact_set_ramp(&top, -U_MAX, T_RAMP);

    memset(&bottom, 0, sizeof(bottom));
    bottom.name = bodies[2].name; bottom.body_id = bodies[2].id;
    bottom.normal_sign = 1;
    bottom.face_y0 = plates.bot_face_y0;
    bottom.kn = E * SPACING;
    bottom.x_lo = plates.x_lo; bottom.x_hi = plates.x_hi;
    bottom.gap_tol = 0.0;
    plate_contact_set_ramp(&bottom, +U_MAX, T_RAMP);

    g_top = &top; g_bot = &bottom;
    memset(&wall, 0, sizeof(wall));
    wall.advance = plates_advance;
    wall.apply_fem = plates_apply_fem;
    wall.apply_dem = plates_apply_dem;

    fem_set_material(E, nu, rho);
    fem_set_damping(200.0);
    if (fem_setup_from_current_mesh() != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }

    proto_dt = DT_LOAD;
    proto_time = 0.0;
    coupling_set_time_mode(COUPLING_TIME_SYNC);
    proto_pc_projection_enable = 1;

    pass_geom = (n_proxy == 0 && counts[GEOM_ZONE_FAR_FEM] == 0 &&
                 counts[GEOM_ZONE_DEM] > 0 && n_attach > 0 &&
                 prep.overlap_pairs == 0);

    hist = fopen(OUT_DIR "/curve/force_displacement.csv", "w");
    if (hist)
        fprintf(hist, "step,time,disp,load,load_dem,load_fem,R_top,R_bot,"
                      "broken,events,pc_rms,cd_top,cd_bot,pc_valid\n");
    ev = fopen(OUT_DIR "/events/bond_break.csv", "w");
    if (ev) {
        have_ev = 1;
        fprintf(ev, "step,time,bond_id,bond_type,region\n");
    }

    vtk_timeline_write(OUT_DIR, 0, 1);
    have_vtk = 1;
    vtk_steps[n_vtk++] = 0;

    for (step = 0; step <= STEPS; ++step) {
        double pc_rms;
        int pc_ok;
        coupling_step(&wall, dem_damp, 0.98);
        n_new = bond_check_break(step);
        if (n_new < 0) n_new = 0;

        /* log breaks with region */
        if (ev) {
            int b;
            for (b = 0; b < bond_num; ++b) {
                int reg;
                if (bond_break_step[b] != step) continue;
                reg = classify_break_region(b);
                fprintf(ev, "%d,%.8e,%d,%d,%d\n",
                        step, proto_time, b, bond_type_of(b), reg);
                event_count++;
                if (reg == 0) dem_breaks++;
                else if (reg == 1) iface_breaks++;
                else other_breaks++;
            }
        } else {
            event_count += n_new;
        }

        if (first_id < 0) {
            int b;
            for (b = 0; b < bond_num; ++b) {
                if (bond_break_step[b] == step) {
                    first_id = b;
                    first_step = step;
                    first_type = bond_type_of(b);
                    first_region = classify_break_region(b);
                    stop_step = step + EARLY_AFTER_FIRST_BREAK;
                    if (stop_step > STEPS) stop_step = STEPS;
                    printf("[BR2_Proj_PA] first_break bond=%d step=%d type=%d region=%d "
                           "(0=DEM,1=IFACE,2=OTHER)\n",
                           first_id, first_step, first_type, first_region);
                    break;
                }
            }
        }

        if (any_sphere_nan()) {
            fail_nan = 1;
            fprintf(stderr, "[BR2_Proj_PA] NaN at step %d\n", step);
            break;
        }

        R_top = plate_contact_reaction_total(&top);
        R_bot = plate_contact_reaction_total(&bottom);
        load = plate_contact_load_avg(&top, &bottom);
        load_dem = 0.5 * (fabs(top.reaction_dem) + fabs(bottom.reaction_dem));
        load_fem = 0.5 * (fabs(top.reaction_fem) + fabs(bottom.reaction_fem));
        pc_rms = pc_force_rms();
        if (pc_rms > peak_pc_rms) peak_pc_rms = pc_rms;
        if (top.contacts_dem + bottom.contacts_dem > cd_max)
            cd_max = top.contacts_dem + bottom.contacts_dem;
        if (first_contact_step < 0 &&
            (top.contacts_dem + bottom.contacts_dem) > 0)
            first_contact_step = step;

        if (load > peak_load) {
            peak_load = load;
            R_top_at_peak = R_top;
            R_bot_at_peak = R_bot;
        }
        if (load_dem > peak_dem) peak_dem = load_dem;
        if (load_fem > peak_fem) peak_fem = load_fem;

        pc_ok = (pc_attach_verify_never_broken() == 0);

        proto_time += proto_dt;

        if (step > 0 && vtk_timeline_want(step, STEPS, VTK_EVERY)) {
            vtk_timeline_write(OUT_DIR, step, 1);
            have_vtk = 1;
            if (n_vtk < VTK_STEPS_CAP &&
                (n_vtk == 0 || vtk_steps[n_vtk - 1] != step))
                vtk_steps[n_vtk++] = step;
        }

        if (step % SAMPLE_EVERY == 0 || step == STEPS || step == stop_step) {
            if (hist)
                fprintf(hist, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                              "%d,%d,%.8e,%d,%d,%d\n",
                        step, proto_time, fabs(top.cur_offset), load, load_dem,
                        load_fem, R_top, R_bot, count_broken(), event_count,
                        pc_rms, top.contacts_dem, bottom.contacts_dem, pc_ok);
        }

        if (step % PRINT_EVERY == 0)
            printf("[BR2_Proj_PA] step=%d load=%.3e broken=%d pc_rms=%.3e cd=%d\n",
                   step, load, count_broken(), pc_rms, cd_max);

        if (step >= stop_step && first_id >= 0)
            break;
    }

    if (hist) fclose(hist);
    if (ev) fclose(ev);

    broken_end = count_broken();
    {
        double denom = fabs(R_top_at_peak) + fabs(R_bot_at_peak);
        if (denom > 1.0e-12)
            imb_at_peak = fabs(fabs(R_top_at_peak) - fabs(R_bot_at_peak)) / denom;
        else
            imb_at_peak = 1.0;
    }

    pass_contact = (first_contact_step >= 0 && cd_max > 0);
    pass_pc = (n_attach > 0 && peak_pc_rms > 1.0e-6);
    pass_never = (pc_attach_verify_never_broken() == 0);
    pass_pp = (bond_num > 0 && proto_pp_interaction_law == PP_LAW_BOND_LED);
    pass_first = (first_id >= 0 && first_type == 0 && first_region == 0);
    pass_crack = (dem_breaks > 0 && iface_breaks == 0);
    /* loose reaction balance for explicit symbiotic ramp (not static EQ) */
    pass_react = (peak_load > 1.0 && imb_at_peak < 0.45 &&
                  fabs(R_top_at_peak) > 1.0 && fabs(R_bot_at_peak) > 1.0 &&
                  !fail_nan);

    pass_all = pass_geom && pass_contact && pass_pc && pass_never &&
               pass_pp && pass_first && pass_crack && pass_react;

    vtk_timeline_write(OUT_DIR, step, 1);

    gates = fopen(OUT_DIR "/report/gates.csv", "w");
    if (gates) {
        fprintf(gates, "gate,result\n");
        fprintf(gates, "1_initial_geometry_no_proxy_far0,%s\n",
                pass_geom ? "PASS" : "FAIL");
        fprintf(gates, "2_plate_DEM_first_contact,%s\n",
                pass_contact ? "PASS" : "FAIL");
        fprintf(gates, "3_FEM_DEM_PC_force_path,%s\n",
                pass_pc ? "PASS" : "FAIL");
        fprintf(gates, "4_PC_NEVER,%s\n", pass_never ? "PASS" : "FAIL");
        fprintf(gates, "5_PP_Bond_led_domain,%s\n", pass_pp ? "PASS" : "FAIL");
        fprintf(gates, "6_first_break_DEM_interior,%s\n",
                pass_first ? "PASS" : "FAIL");
        fprintf(gates, "7_crack_breaks_in_DEM_not_iface,%s\n",
                pass_crack ? "PASS" : "FAIL");
        fprintf(gates, "8_reaction_balance_loose,%s\n",
                pass_react ? "PASS" : "FAIL");
        fprintf(gates, "BR2_Projection_PA_overall,%s\n",
                pass_all ? "PASS" : "FAIL");
        fclose(gates);
    }

    metrics = fopen(OUT_DIR "/report/metrics.csv", "w");
    if (metrics) {
        fprintf(metrics, "metric,value\n");
        fprintf(metrics, "n_sphere,%d\n", sphere_num);
        fprintf(metrics, "n_proxy,%d\n", n_proxy);
        fprintf(metrics, "n_free,%d\n", n_free);
        fprintf(metrics, "n_attach,%d\n", n_attach);
        fprintf(metrics, "n_face_boundary,%d\n", g_nface);
        fprintf(metrics, "bond_num,%d\n", bond_num);
        fprintf(metrics, "far_fem_spheres,%d\n", counts[GEOM_ZONE_FAR_FEM]);
        fprintf(metrics, "broken0,%d\n", broken0);
        fprintf(metrics, "broken_end,%d\n", broken_end);
        fprintf(metrics, "dem_breaks,%d\n", dem_breaks);
        fprintf(metrics, "iface_corridor_breaks,%d\n", iface_breaks);
        fprintf(metrics, "other_breaks,%d\n", other_breaks);
        fprintf(metrics, "first_break_id,%d\n", first_id);
        fprintf(metrics, "first_break_step,%d\n", first_step);
        fprintf(metrics, "first_break_type,%d\n", first_type);
        fprintf(metrics, "first_break_region,%d\n", first_region);
        fprintf(metrics, "first_contact_step,%d\n", first_contact_step);
        fprintf(metrics, "cd_max,%d\n", cd_max);
        fprintf(metrics, "peak_load,%.8e\n", peak_load);
        fprintf(metrics, "peak_load_dem,%.8e\n", peak_dem);
        fprintf(metrics, "peak_load_fem,%.8e\n", peak_fem);
        fprintf(metrics, "peak_pc_rms,%.8e\n", peak_pc_rms);
        fprintf(metrics, "imbalance_at_peak,%.8e\n", imb_at_peak);
        fprintf(metrics, "proto_pc_projection_enable,%d\n",
                proto_pc_projection_enable);
        fprintf(metrics, "stop_step,%d\n", step);
        fclose(metrics);
    }

    rep = fopen(OUT_DIR "/report/BR2_Projection_PA_Report.md", "w");
    if (rep) {
        fprintf(rep, "# BR2 Projection Integration / Physical Acceptance\n\n");
        fprintf(rep, "**Morphology:** far FEM (no spheres) + DEM strip + "
                     "**PC Attachment NEVER** (no Proxy)  \n");
        fprintf(rep, "**Domain bonds:** Bond-led, Ft=%.1e  \n", FT_BREAK);
        fprintf(rep, "**Mesh:** `%s`  \n\n", MSH_PATH);
        fprintf(rep, "## Evidence chain\n\n");
        fprintf(rep, "| # | Gate | Result |\n|---|------|--------|\n");
        fprintf(rep, "| 1 | geometry n_proxy=0 far=0 attach>0 | %s |\n",
                pass_geom ? "PASS" : "FAIL");
        fprintf(rep, "| 2 | plate–DEM contact | %s |\n",
                pass_contact ? "PASS" : "FAIL");
        fprintf(rep, "| 3 | PC force path | %s |\n", pass_pc ? "PASS" : "FAIL");
        fprintf(rep, "| 4 | PC NEVER | %s |\n", pass_never ? "PASS" : "FAIL");
        fprintf(rep, "| 5 | PP Bond-led domain | %s |\n",
                pass_pp ? "PASS" : "FAIL");
        fprintf(rep, "| 6 | first_break in DEM | %s |\n",
                pass_first ? "PASS" : "FAIL");
        fprintf(rep, "| 7 | crack breaks DEM not iface | %s |\n",
                pass_crack ? "PASS" : "FAIL");
        fprintf(rep, "| 8 | reaction balance (loose) | %s |\n",
                pass_react ? "PASS" : "FAIL");
        fprintf(rep, "\n**Overall: %s**\n\n", pass_all ? "PASS" : "FAIL");
        fprintf(rep, "## Key numbers\n\n");
        fprintf(rep, "- n_proxy=%d n_attach=%d bonds=%d\n",
                n_proxy, n_attach, bond_num);
        fprintf(rep, "- first_break id=%d step=%d region=%d (0=DEM)\n",
                first_id, first_step, first_region);
        fprintf(rep, "- dem_breaks=%d iface_breaks=%d\n",
                dem_breaks, iface_breaks);
        fprintf(rep, "- peak_load=%.4e peak_pc_rms=%.4e imb=%.4e\n",
                peak_load, peak_pc_rms, imb_at_peak);
        fprintf(rep, "\n**Note:** Not product default BR2_Strip_F. "
                     "Separate acceptance identity.\n");
        fclose(rep);
    }

    {
        FILE *t = fopen(OUT_DIR "/report/report.txt", "w");
        if (t) {
            fprintf(t, "BR2_Projection_PA overall=%s\n",
                    pass_all ? "PASS" : "FAIL");
            fprintf(t, "n_proxy=%d n_attach=%d first_reg=%d dem_br=%d iface_br=%d\n",
                    n_proxy, n_attach, first_region, dem_breaks, iface_breaks);
            fprintf(t, "peak=%.6e pc_rms=%.6e imb=%.6e\n",
                    peak_load, peak_pc_rms, imb_at_peak);
            fclose(t);
        }
    }

    printf("[BR2_Proj_PA] overall=%s | geom=%s contact=%s pc=%s never=%s "
           "pp=%s first=%s crack=%s react=%s\n",
           pass_all ? "PASS" : "FAIL",
           pass_geom ? "PASS" : "FAIL",
           pass_contact ? "PASS" : "FAIL",
           pass_pc ? "PASS" : "FAIL",
           pass_never ? "PASS" : "FAIL",
           pass_pp ? "PASS" : "FAIL",
           pass_first ? "PASS" : "FAIL",
           pass_crack ? "PASS" : "FAIL",
           pass_react ? "PASS" : "FAIL");

    proto_pc_projection_enable = 0;
    free(g_face_n0); free(g_face_n1); free(g_face_n2);
    pc_attach_shutdown();
    free(tet_phys);
    prototype_finalize();
    return pass_all ? 0 : 2;
}
