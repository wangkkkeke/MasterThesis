/*
 * ADR027 — Phase C″: Region-aware Packing Density / Connectivity
 *
 * GEOM hard gate: overlap=0, min_lambda>=1
 * Variable: RSA min_center_lambda, n_target, optional R scale
 * OUT: Result/BR2_Projection_PhaseC_Density_*/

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
#include "packing.h"
#include "body_types.h"
#include "contact_plate.h"
#include "coupling_step.h"
#include "fem_setup.h"
#include "vtk_detail.h"
#include "pc_projection_attach.h"

static char g_out_dir[512] = "Result/BR2_Projection_PhaseC_Density_tmp";
static char g_path_buf[640];
#define OUT_DIR g_out_dir

static const char *out_subpath(const char *rel)
{
    snprintf(g_path_buf, sizeof(g_path_buf), "%s%s", g_out_dir, rel);
    return g_path_buf;
}

#define MSH_PATH   "gmsh/brazilian/disk_br15.msh"
#define RD_META    0.050
#define SPACING    0.005
#define R_SPHERE   (0.5 * SPACING)
#define BAND_HALF  0.0125
#define IFACE_HALF (0.5 * SPACING)
/* Vertical-diameter corridor in DEM strip (loading along y). */
#define CRACK_X_CORRIDOR BAND_HALF
#define M2_R_OVER_RD_MAX 0.40

#define U_MAX      2.5e-3
/* T_RAMP set at runtime */
#define DT_LOAD    1.0e-8
#define STEPS      100000
#define EARLY_AFTER_FIRST_BREAK 25000
#define SAMPLE_EVERY 2000
#define VTK_EVERY  999999
#define PRINT_EVERY 5000
#define VTK_STEPS_CAP 48

#define FT_BREAK   5.0e1
#define FT_STRONG  1.0e12
#define PI_CONST   3.14159265358979323846

static double g_spacing;
static double g_r_sphere;

static const int FEM_SPECIMEN_IDS[2] = {1, 3};
static PlateContact *g_top, *g_bot;
static GeometryMask *g_mask;

static int *g_face_n0, *g_face_n1, *g_face_n2;
static int g_nface;

typedef struct {
    int a, b, c;
} FaceKey;


typedef struct {
    double xmin, ymin, zmin, xmax, ymax, zmax;
} BoxCtx;

static int inside_box_aabb(double x, double y, double z, void *ctx)
{
    const BoxCtx *b = (const BoxCtx *)ctx;
    return (x >= b->xmin && x <= b->xmax &&
            y >= b->ymin && y <= b->ymax &&
            z >= b->zmin && z <= b->zmax);
}

typedef struct {
    const GeometryMask *mask;
    double R;
} StripPackCtx;

static int inside_strip_dem_iface(double x, double y, double z, void *ctx)
{
    const StripPackCtx *c = (const StripPackCtx *)ctx;
    int zone;
    double dx, dy, r2, rlim2;

    (void)z;
    if (!c || !c->mask || !c->mask->valid) return 0;
    zone = geometry_mask_classify(c->mask, x, y, 0.0);
    if (zone != GEOM_ZONE_DEM && zone != GEOM_ZONE_INTERFACE)
        return 0;
    dx = x - c->mask->cx;
    dy = y - c->mask->cy;
    rlim2 = (c->mask->Rd - c->R) * (c->mask->Rd - c->R);
    r2 = dx * dx + dy * dy;
    return r2 <= rlim2 + 1.0e-18;
}

static int geom_gate_pass(const ParticlePackReport *prep)
{
    if (!prep) return 0;
    return (prep->overlap_pairs == 0 &&
            prep->n_spheres > 0 &&
            prep->min_lambda >= 1.0 - 1.0e-9);
}

static void write_geom_gate_report(const ParticlePackReport *prep, const char *path)
{
    FILE *fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "metric,value\n");
    fprintf(fp, "overlap_pairs,%d\n", prep->overlap_pairs);
    fprintf(fp, "min_lambda,%.16e\n", prep->min_lambda);
    fprintf(fp, "min_dist,%.16e\n", prep->min_dist);
    fprintf(fp, "n_spheres,%d\n", prep->n_spheres);
    fprintf(fp, "gate_overlap_zero,%s\n",
            (prep->overlap_pairs == 0) ? "PASS" : "FAIL");
    fprintf(fp, "gate_min_lambda_ge_one,%s\n",
            (prep->min_lambda >= 1.0 - 1.0e-9) ? "PASS" : "FAIL");
    fprintf(fp, "GEOM_GATE,%s\n", geom_gate_pass(prep) ? "PASS" : "FAIL");
    fclose(fp);
}

typedef struct {
    double r_scale;
    double min_center_lambda;
    int n_target;
    unsigned seed_add;
} RsaDensityProfile;

static int rsa_density_profile(const char *pack_mode, RsaDensityProfile *p)
{
    memset(p, 0, sizeof(*p));
    p->r_scale = 1.0;
    p->min_center_lambda = 1.0;
    p->n_target = 100;
    p->seed_add = 0u;

    if (!strcmp(pack_mode, "SC") || !strcmp(pack_mode, "C0"))
        return 0;
    if (!strcmp(pack_mode, "RSA_LOOSE") || !strcmp(pack_mode, "RSA_RA")) {
        p->min_center_lambda = 1.0 + 1.0e-9;
        p->n_target = 80;
        return 1;
    }
    if (!strcmp(pack_mode, "RSA_TOUCH")) {
        p->min_center_lambda = 1.0;
        p->n_target = 120;
        return 1;
    }
    if (!strcmp(pack_mode, "RSA_TOUCH_R09") || !strcmp(pack_mode, "RSA_SMALL")) {
        p->r_scale = 0.9;
        p->min_center_lambda = 1.0;
        p->n_target = 140;
        p->seed_add = 2u;
        return 1;
    }
    if (!strcmp(pack_mode, "DENSE_TOUCH") || !strcmp(pack_mode, "DENSE_RA")) {
        p->min_center_lambda = 1.0;
        p->n_target = 150;
        p->seed_add = 1u;
        return 1;
    }
    return -1;
}

static int is_region_aware_pack(const char *pack_mode)
{
    RsaDensityProfile prof;
    if (rsa_density_profile(pack_mode, &prof) == 1)
        return 1;
    return (!strcmp(pack_mode, "RSA") || !strcmp(pack_mode, "DENSE"));
}

static void parse_phase_c_density_args(int argc, char **argv, char *pack_mode, char *label)
{
    int i;
    pack_mode[0] = label[0] = '\0';
    strncpy(pack_mode, "SC", 15);
    strncpy(label, "C0", 63);
    for (i = 1; i < argc; ++i) {
        if (!strcmp(argv[i], "--out") && i + 1 < argc) {
            strncpy(g_out_dir, argv[++i], sizeof(g_out_dir) - 1);
            g_out_dir[sizeof(g_out_dir) - 1] = '\0';
        } else if (!strcmp(argv[i], "--pack") && i + 1 < argc)
            strncpy(pack_mode, argv[++i], 15);
        else if (!strcmp(argv[i], "--label") && i + 1 < argc)
            strncpy(label, argv[++i], 63);
    }
}

static void setup_pack_geometry(const char *pack_mode)
{
    RsaDensityProfile prof;
    g_spacing = SPACING;
    g_r_sphere = R_SPHERE;
    if (rsa_density_profile(pack_mode, &prof) == 1 && prof.r_scale > 0.0) {
        g_spacing = SPACING * prof.r_scale;
        g_r_sphere = 0.5 * g_spacing;
    }
}

static int generate_particles_sc(const PackingBox *box, double rho)
{
    double mass = rho * g_spacing * g_spacing * g_spacing;
    return sphere_generate_in_box(box, g_r_sphere, mass, g_spacing, PACK_SCHEME_SC);
}

static int generate_particles_rsa_density(const PackingBox *box, double rho,
                                          const GeometryMask *mask,
                                          const char *pack_mode)
{
    RsaDensityProfile prof;
    StripPackCtx sctx;
    PackingBox slab;
    double mass;
    long n_gen = 0, n_rej = 0;
    unsigned seed;
    int rc, i;

    if (rsa_density_profile(pack_mode, &prof) != 1)
        return -1;

    mass = rho * g_spacing * g_spacing * g_spacing;
    sctx.mask = mask;
    sctx.R = g_r_sphere;
    slab = *box;
    slab.zmin = -1.0e-6;
    slab.zmax =  1.0e-6;
    seed = PACKING_SEED_THESIS + prof.seed_add;

    rc = packing_generate_rsa_region_minlambda(
        slab.xmin, slab.ymin, slab.zmin,
        slab.xmax, slab.ymax, slab.zmax,
        prof.n_target, g_r_sphere, mass,
        seed, 0, prof.min_center_lambda,
        inside_strip_dem_iface, (void *)&sctx,
        &n_gen, &n_rej);
    for (i = 0; i < sphere_num; ++i)
        sphere_z[i] = 0.0;
    printf("[BR2_Proj_PhCD] RSA-Density pack=%s n=%d target=%d min_lam=%.6f "
           "R=%.4e trials=%ld rc=%d\n",
           pack_mode, sphere_num, prof.n_target, prof.min_center_lambda,
           g_r_sphere, n_gen, rc);
    if (sphere_num <= 0)
        return -1;
    if (rc != 0)
        printf("[BR2_Proj_PhCD] WARN: incomplete target n=%d\n", sphere_num);
    return 0;
}

static double max_sphere_speed(void)
{
    int i;
    double vm = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        double v;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        v = sqrt(sphere_vx[i] * sphere_vx[i] + sphere_vy[i] * sphere_vy[i]
               + sphere_vz[i] * sphere_vz[i]);
        if (v > vm) vm = v;
    }
    return vm;
}

/* Sphere-sphere geometric overlap: delta_ij = R_i + R_j - d_ij (delta>0 => overlap). */
static void sphere_ss_penetration_stats(double *max_delta, double *mean_delta,
                                      int *n_overlap, double *min_lam)
{
    int i, j, n_pos = 0;
    double max_d = 0.0, sum_d = 0.0, min_l = 1.0e300;
    int n_ov = 0;
    const double eps = 1.0e-12;

    *max_delta = 0.0;
    *mean_delta = 0.0;
    *n_overlap = 0;
    *min_lam = 0.0;
    if (sphere_num < 2) return;

    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        for (j = i + 1; j < sphere_num; ++j) {
            double dx, dy, dz, d, sumR, lam, delta;
            if (sphere_motion_mode[j] != MOTION_FREE) continue;
            dx = sphere_x[i] - sphere_x[j];
            dy = sphere_y[i] - sphere_y[j];
            dz = sphere_z[i] - sphere_z[j];
            d = sqrt(dx * dx + dy * dy + dz * dz);
            sumR = sphere_radius[i] + sphere_radius[j];
            if (sumR <= 0.0) continue;
            lam = d / sumR;
            if (lam < min_l) min_l = lam;
            delta = sumR - d;
            if (delta > eps) {
                n_ov++;
                sum_d += delta;
                n_pos++;
                if (delta > max_d) max_d = delta;
            }
        }
    }
    *max_delta = max_d;
    *mean_delta = n_pos > 0 ? sum_d / (double)n_pos : 0.0;
    *n_overlap = n_ov;
    *min_lam = min_l;
}

static void ensure_dirs(void)
{
#ifdef _WIN32
    {
        char cmd[640];
        system("if not exist Result mkdir Result");
        snprintf(cmd, sizeof(cmd), "mkdir \"%s\" 2>nul", g_out_dir);
        system(cmd);
        snprintf(cmd, sizeof(cmd), "mkdir \"%s\\report\" 2>nul", g_out_dir);
        system(cmd);
        snprintf(cmd, sizeof(cmd), "mkdir \"%s\\curve\" 2>nul", g_out_dir);
        system(cmd);
        snprintf(cmd, sizeof(cmd), "mkdir \"%s\\vtk\" 2>nul", g_out_dir);
        system(cmd);
        snprintf(cmd, sizeof(cmd), "mkdir \"%s\\events\" 2>nul", g_out_dir);
        system(cmd);
    }
#else
    {
        char cmd[640];
        snprintf(cmd, sizeof(cmd),
                 "mkdir -p %s/report %s/curve %s/vtk %s/events",
                 g_out_dir, g_out_dir, g_out_dir, g_out_dir);
        system(cmd);
    }
#endif
}

static void bond_midpoint(int b, double *mx, double *my, double *mz, double *r)
{
    int a = bond_sphereA[b], c = bond_sphereB[b];
    *mx = 0.5 * (sphere_x[a] + sphere_x[c]);
    *my = 0.5 * (sphere_y[a] + sphere_y[c]);
    *mz = 0.5 * (sphere_z[a] + sphere_z[c]);
    *r = sqrt((*mx) * (*mx) + (*my) * (*my));
}

/* Classic Brazilian equivalent tensile stress from plate load P. */
static double sigma_t_eq(double P)
{
    double D = 2.0 * RD_META;
    double t = g_spacing;
    return 2.0 * P / (PI_CONST * D * t);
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
            if (along < g_mask->half_width - g_r_sphere)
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

int main(int argc, char **argv)
{
    char pack_mode[16] = "SC";
    char case_label[64] = "C0";
    const double cfg_t_ramp = 5.0e-4;
    const double cfg_kn_scale = 1.0;
    double max_v_sphere = 0.0;
    double max_pen_plate = 0.0;
    double max_ss_delta_run = 0.0;
    double ss_at_first = 0.0, plate_at_first = 0.0;
    double ss_at_peak = 0.0, plate_at_peak = 0.0;
    int peak_load_step = 0;
    FILE *pen_hist = NULL;
    parse_phase_c_density_args(argc, argv, pack_mode, case_label);
    setup_pack_geometry(pack_mode);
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
    double fb_mx = 0.0, fb_my = 0.0, fb_mz = 0.0, fb_r = 0.0;
    double sum_abs_x = 0.0, max_abs_x = 0.0;
    int n_break_geo = 0, n_in_corridor = 0;
    double frac_corridor = 0.0;
    const double rho = 2000.0;
    const double E = 60.0e9, nu = 0.20;
    const double k_pc = E * g_spacing;
    const double kn_bond = E * g_spacing * cfg_kn_scale;
    const double t_ramp = cfg_t_ramp;
    FILE *hist, *ev, *rep, *gates, *metrics, *fb;
    int pass_geom = 0, pass_contact = 0, pass_pc = 0, pass_never = 0;
    int pass_pp = 0, pass_first = 0, pass_crack = 0, pass_react = 0;
    int m1 = 0, m2 = 0, m3 = 0; /* 1=PASS 0=FAIL; m3 may stay 0=INCOMPLETE */
    int m3_status = 0; /* 0=INCOMPLETE 1=PASS 2=FAIL */
    int geom_ok = 0;
    int stop_step = STEPS;

    printf("[BR2_Proj_PhCD] Phase C-density pack=%s label=%s region_aware=%d\n",
           pack_mode, case_label, is_region_aware_pack(pack_mode));
    printf("[BR2_Proj_PhCD] OUT=%s | spacing=%.4e R=%.4e kn_bond=%.3e T_RAMP=%.3e\n",
           OUT_DIR, g_spacing, g_r_sphere, kn_bond, t_ramp);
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
    gcfg.meta_thickness = g_spacing;
    gcfg.plate_source = GEOM_PLATE_FROM_METADATA;

    if (geometry_extract_from_mesh(&gcfg, &gctx) != 0 ||
        geometry_packing_box(&gctx, &box) != 0 ||
        geometry_mask_brazilian_strip(&gctx, BAND_HALF, IFACE_HALF, &mask) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    g_mask = &mask;
    if (is_region_aware_pack(pack_mode)) {
        if (generate_particles_rsa_density(&box, rho, &mask, pack_mode) != 0) {
            free(tet_phys); prototype_finalize(); return 1;
        }
    } else {
        if (generate_particles_sc(&box, rho) != 0 ||
            sphere_clip_to_geometry(&gctx) != 0) {
            free(tet_phys); prototype_finalize(); return 1;
        }
        if (sphere_clip_to_mask(&mask,
                                (1 << GEOM_ZONE_DEM) | (1 << GEOM_ZONE_INTERFACE)) != 0) {
            free(tet_phys); prototype_finalize(); return 2;
        }
    }
    particle_pack_verify(&prep, 1.0e-12);
    geom_ok = geom_gate_pass(&prep);
    particle_pack_write_report(&prep, out_subpath("/report/particle_pack.csv"));
    write_geom_gate_report(&prep, out_subpath("/report/geometry_gate.csv"));
    sphere_mask_zone_census(&mask, counts);
    printf("[BR2_Proj_PhCD] GEOM_GATE=%s overlap=%d min_lambda=%.8f n=%d\n",
           geom_ok ? "PASS" : "FAIL", prep.overlap_pairs, prep.min_lambda,
           prep.n_spheres);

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
    printf("[BR2_Proj_PhCD] n_sphere=%d n_proxy=%d n_face=%d n_attach=%d far=%d\n",
           sphere_num, n_proxy, g_nface, n_attach, counts[GEOM_ZONE_FAR_FEM]);

    proto_sphere_radius = g_r_sphere;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * g_r_sphere;
    proto_bond_rcut = g_spacing * 1.42;
    proto_pp_interaction_law = PP_LAW_BOND_LED;
    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    {
        FILE *conn = fopen(out_subpath("/report/connectivity.csv"), "w");
        double Z = (sphere_num > 0) ? (2.0 * (double)bond_num / (double)sphere_num) : 0.0;
        if (conn) {
            fprintf(conn, "metric,value\n");
            fprintf(conn, "n_sphere,%d\n", sphere_num);
            fprintf(conn, "n_bond,%d\n", bond_num);
            fprintf(conn, "coordination_Z,%.8e\n", Z);
            fprintf(conn, "GEOM_GATE,%s\n", geom_ok ? "PASS" : "FAIL");
            fclose(conn);
        }
        printf("[BR2_Proj_PhCD] connectivity n_sphere=%d n_bond=%d Z=%.3f GEOM_GATE=%s\n",
               sphere_num, bond_num, Z, geom_ok ? "PASS" : "FAIL");
    }
    set_bond_kn(kn_bond);
    set_bond_ft_domain();
    broken0 = count_broken();

    body_registry_br15(bodies, &n_body);
    memset(&top, 0, sizeof(top));
    top.name = bodies[1].name; top.body_id = bodies[1].id;
    top.normal_sign = -1;
    top.face_y0 = plates.top_face_y0;
    top.kn = kn_bond;
    top.x_lo = plates.x_lo; top.x_hi = plates.x_hi;
    top.gap_tol = 0.0;
    plate_contact_set_ramp(&top, -U_MAX, t_ramp);

    memset(&bottom, 0, sizeof(bottom));
    bottom.name = bodies[2].name; bottom.body_id = bodies[2].id;
    bottom.normal_sign = 1;
    bottom.face_y0 = plates.bot_face_y0;
    bottom.kn = kn_bond;
    bottom.x_lo = plates.x_lo; bottom.x_hi = plates.x_hi;
    bottom.gap_tol = 0.0;
    plate_contact_set_ramp(&bottom, +U_MAX, t_ramp);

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

    hist = fopen(out_subpath("/curve/force_displacement.csv"), "w");
    if (hist)
        fprintf(hist, "step,time,disp,load,load_dem,load_fem,R_top,R_bot,"
                      "broken,events,pc_rms,cd_top,cd_bot,pc_valid,"
                      "sigma_t_eq\n");
    ev = fopen(out_subpath("/events/bond_break.csv"), "w");
    if (ev) {
        have_ev = 1;
        fprintf(ev, "step,time,bond_id,bond_type,region,mx,my,mz,r,abs_x\n");
    }

    pen_hist = fopen(out_subpath("/curve/penetration_time.csv"), "w");
    if (pen_hist) {
        fprintf(pen_hist, "step,time,max_delta_ss,mean_delta_ss,overlap_pairs,"
                          "min_lambda,pen_plate_dem,max_v_sphere,broken\n");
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
                double mx, my, mz, r, ax;
                if (bond_break_step[b] != step) continue;
                reg = classify_break_region(b);
                bond_midpoint(b, &mx, &my, &mz, &r);
                ax = fabs(mx);
                fprintf(ev, "%d,%.8e,%d,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                        step, proto_time, b, bond_type_of(b), reg,
                        mx, my, mz, r, ax);
                event_count++;
                if (reg == 0) dem_breaks++;
                else if (reg == 1) iface_breaks++;
                else other_breaks++;
                sum_abs_x += ax;
                if (ax > max_abs_x) max_abs_x = ax;
                n_break_geo++;
                if (ax <= CRACK_X_CORRIDOR) n_in_corridor++;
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
                    bond_midpoint(b, &fb_mx, &fb_my, &fb_mz, &fb_r);
                    stop_step = step + EARLY_AFTER_FIRST_BREAK;
                    if (stop_step > STEPS) stop_step = STEPS;
                    printf("[BR2_Proj_PhCD] first_break bond=%d step=%d type=%d "
                           "region=%d r=%.4e r/Rd=%.3f (x,y)=(%.4e,%.4e)\n",
                           first_id, first_step, first_type, first_region,
                           fb_r, fb_r / RD_META, fb_mx, fb_my);
                    vtk_timeline_write(OUT_DIR, step, 1);
                    if (n_vtk < VTK_STEPS_CAP &&
                        (n_vtk == 0 || vtk_steps[n_vtk - 1] != step))
                        vtk_steps[n_vtk++] = step;
                    break;
                }
            }
        }

        if (any_sphere_nan()) {
            fail_nan = 1;
            fprintf(stderr, "[BR2_Proj_PhCD] NaN at step %d\n", step);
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
            peak_load_step = step;
            {
                double max_d = 0.0, mean_d = 0.0, min_lam = 0.0;
                int n_ov = 0;
                sphere_ss_penetration_stats(&max_d, &mean_d, &n_ov, &min_lam);
                ss_at_peak = max_d;
                plate_at_peak = g_top->max_pen_dem + g_bot->max_pen_dem;
            }
        }
        if (load_dem > peak_dem) peak_dem = load_dem;
        if (load_fem > peak_fem) peak_fem = load_fem;

        {
            double vnow = max_sphere_speed();
            double pen_now = g_top->max_pen_dem + g_bot->max_pen_dem;
            double max_d = 0.0, mean_d = 0.0, min_lam = 0.0;
            int n_ov = 0;
            if (vnow > max_v_sphere) max_v_sphere = vnow;
            if (pen_now > max_pen_plate) max_pen_plate = pen_now;
            sphere_ss_penetration_stats(&max_d, &mean_d, &n_ov, &min_lam);
            if (max_d > max_ss_delta_run) max_ss_delta_run = max_d;
            if (first_id >= 0 && first_step == step) {
                ss_at_first = max_d;
                plate_at_first = pen_now;
            }
        }

        pc_ok = (pc_attach_verify_never_broken() == 0);

        proto_time += proto_dt;

        if (step % SAMPLE_EVERY == 0 || step == STEPS || step == stop_step) {
            double max_d = 0.0, mean_d = 0.0, min_lam = 0.0;
            int n_ov = 0;
            double pen_now = g_top->max_pen_dem + g_bot->max_pen_dem;
            sphere_ss_penetration_stats(&max_d, &mean_d, &n_ov, &min_lam);
            if (pen_hist)
                fprintf(pen_hist, "%d,%.8e,%.8e,%.8e,%d,%.8e,%.8e,%.8e,%d\n",
                        step, proto_time, max_d, mean_d, n_ov, min_lam,
                        pen_now, max_v_sphere, count_broken());
        }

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
                              "%d,%d,%.8e,%d,%d,%d,%.8e\n",
                        step, proto_time, fabs(top.cur_offset), load, load_dem,
                        load_fem, R_top, R_bot, count_broken(), event_count,
                        pc_rms, top.contacts_dem, bottom.contacts_dem, pc_ok,
                        sigma_t_eq(load));
        }

        if (step % PRINT_EVERY == 0)
            printf("[BR2_Proj_PhCD] step=%d load=%.3e broken=%d pc_rms=%.3e cd=%d\n",
                   step, load, count_broken(), pc_rms, cd_max);

        if (step >= stop_step && first_id >= 0)
            break;
    }

    if (hist) fclose(hist);
    if (ev) fclose(ev);
    if (pen_hist) fclose(pen_hist);

    broken_end = count_broken();
    {
        double denom = fabs(R_top_at_peak) + fabs(R_bot_at_peak);
        if (denom > 1.0e-12)
            imb_at_peak = fabs(fabs(R_top_at_peak) - fabs(R_bot_at_peak)) / denom;
        else
            imb_at_peak = 1.0;
    }
    if (n_break_geo > 0)
        frac_corridor = (double)n_in_corridor / (double)n_break_geo;

    pass_contact = (first_contact_step >= 0 && cd_max > 0);
    pass_pc = (n_attach > 0 && peak_pc_rms > 1.0e-6);
    pass_never = (pc_attach_verify_never_broken() == 0);
    pass_pp = (bond_num > 0 && proto_pp_interaction_law == PP_LAW_BOND_LED);
    pass_first = (first_id >= 0 && first_type == 0 && first_region == 0);
    pass_crack = (dem_breaks > 0 && iface_breaks == 0);
    pass_react = (peak_load > 1.0 && imb_at_peak < 0.45 &&
                  fabs(R_top_at_peak) > 1.0 && fabs(R_bot_at_peak) > 1.0 &&
                  !fail_nan);

    m1 = (pass_first && pass_crack && pass_never && iface_breaks == 0) ? 1 : 0;
    m2 = (m1 &&
          (fb_r / RD_META) <= M2_R_OVER_RD_MAX &&
          fabs(fb_mx) <= CRACK_X_CORRIDOR &&
          frac_corridor >= 0.70) ? 1 : 0;
    m3_status = 0;
    (void)m3;
    (void)have_vtk;
    (void)pass_pp;
    (void)n_free;

    vtk_timeline_write(OUT_DIR, step, 1);

    fb = fopen(out_subpath("/report/first_break.csv"), "w");
    if (fb) {
        fprintf(fb, "metric,value\n");
        fprintf(fb, "bond_id,%d\n", first_id);
        fprintf(fb, "step,%d\n", first_step);
        fprintf(fb, "bond_type,%d\n", first_type);
        fprintf(fb, "region,%d\n", first_region);
        fprintf(fb, "mx,%.8e\n", fb_mx);
        fprintf(fb, "my,%.8e\n", fb_my);
        fprintf(fb, "mz,%.8e\n", fb_mz);
        fprintf(fb, "r,%.8e\n", fb_r);
        fprintf(fb, "r_over_Rd,%.8e\n", fb_r / RD_META);
        fprintf(fb, "abs_x,%.8e\n", fabs(fb_mx));
        fprintf(fb, "sigma_t_eq_at_peak,%.8e\n", sigma_t_eq(peak_load));
        fclose(fb);
    }

    {
        FILE *sens = fopen(out_subpath("/report/sensitivity.csv"), "w");
        if (sens) {
            double Z = (sphere_num > 0) ? (2.0 * (double)bond_num / (double)sphere_num) : 0.0;
            fprintf(sens, "metric,value\n");
            fprintf(sens, "case_label,%s\n", case_label);
            fprintf(sens, "pack_mode,%s\n", pack_mode);
            fprintf(sens, "spacing,%.8e\n", g_spacing);
            fprintf(sens, "R_sphere,%.8e\n", g_r_sphere);
            fprintf(sens, "n_sphere,%d\n", sphere_num);
            fprintf(sens, "bond_num,%d\n", bond_num);
            fprintf(sens, "coordination_Z,%.8e\n", Z);
            fprintf(sens, "init_overlap_pairs,%d\n", prep.overlap_pairs);
            fprintf(sens, "GEOM_GATE,%s\n", geom_ok ? "PASS" : "FAIL");
            fprintf(sens, "region_aware,%d\n", is_region_aware_pack(pack_mode) ? 1 : 0);
            fprintf(sens, "init_min_lambda,%.8e\n", prep.min_lambda);
            fprintf(sens, "T_RAMP,%.8e\n", t_ramp);
            fprintf(sens, "kn_scale,%.8e\n", cfg_kn_scale);
            fprintf(sens, "kn_bond,%.8e\n", kn_bond);
            fprintf(sens, "first_break_r_over_Rd,%.8e\n", fb_r / RD_META);
            fprintf(sens, "first_break_x,%.8e\n", fb_mx);
            fprintf(sens, "first_break_y,%.8e\n", fb_my);
            fprintf(sens, "iface_breaks,%d\n", iface_breaks);
            fprintf(sens, "max_sphere_speed,%.8e\n", max_v_sphere);
            fprintf(sens, "max_pen_plate_dem,%.8e\n", max_pen_plate);
            fprintf(sens, "max_delta_ss_run,%.8e\n", max_ss_delta_run);
            fprintf(sens, "max_delta_ss_at_first_break,%.8e\n", ss_at_first);
            fprintf(sens, "pen_plate_at_first_break,%.8e\n", plate_at_first);
            fprintf(sens, "max_delta_ss_at_peak_load,%.8e\n", ss_at_peak);
            fprintf(sens, "pen_plate_at_peak_load,%.8e\n", plate_at_peak);
            fprintf(sens, "peak_load_step,%d\n", peak_load_step);
            fprintf(sens, "peak_load,%.8e\n", peak_load);
            fprintf(sens, "peak_sigma_t_eq,%.8e\n", sigma_t_eq(peak_load));
            fprintf(sens, "M1,%s\n", m1 ? "PASS" : "FAIL");
            fprintf(sens, "M2,%s\n", m2 ? "PASS" : "FAIL");
            fclose(sens);
        }
    }

        gates = fopen(out_subpath("/report/gates.csv"), "w");
    if (gates) {
        fprintf(gates, "gate,result\n");
        fprintf(gates, "setup_geometry_no_proxy,%s\n",
                pass_geom ? "PASS" : "FAIL");
        fprintf(gates, "setup_plate_DEM_contact,%s\n",
                pass_contact ? "PASS" : "FAIL");
        fprintf(gates, "setup_PC_NEVER,%s\n", pass_never ? "PASS" : "FAIL");
        fprintf(gates, "hard_iface_breaks_eq_0,%s\n",
                (iface_breaks == 0) ? "PASS" : "FAIL");
        fprintf(gates, "hard_first_break_DEM,%s\n",
                pass_first ? "PASS" : "FAIL");
        fprintf(gates, "M1_architecture_DEM_interior,%s\n",
                m1 ? "PASS" : "FAIL");
        fprintf(gates, "M2_crack_center_vertical_corridor,%s\n",
                m2 ? "PASS" : "FAIL");
        fprintf(gates, "M3_mechanics_Hondros_Pd,%s\n", "INCOMPLETE");
        fprintf(gates, "reaction_balance_loose,%s\n",
                pass_react ? "PASS" : "FAIL");
        fclose(gates);
    }

    metrics = fopen(out_subpath("/report/metrics.csv"), "w");
    if (metrics) {
        fprintf(metrics, "metric,value\n");
        fprintf(metrics, "case,BR2_Projection_PhaseC\n");
        fprintf(metrics, "case_label,%s\n", case_label);
        fprintf(metrics, "pack_mode,%s\n", pack_mode);
        fprintf(metrics, "spacing,%.8e\n", g_spacing);
        fprintf(metrics, "R_sphere,%.8e\n", g_r_sphere);
        fprintf(metrics, "init_overlap_pairs,%d\n", prep.overlap_pairs);
        fprintf(metrics, "init_min_lambda,%.8e\n", prep.min_lambda);
        fprintf(metrics, "coordination_Z,%.8e\n",
                (sphere_num > 0) ? (2.0 * (double)bond_num / (double)sphere_num) : 0.0);
        fprintf(metrics, "kn_scale,%.8e\n", cfg_kn_scale);
        fprintf(metrics, "kn_bond,%.8e\n", kn_bond);
        fprintf(metrics, "ks_bond,0\n");
        fprintf(metrics, "Ft,%.8e\n", FT_BREAK);
        fprintf(metrics, "U_MAX,%.8e\n", U_MAX);
        fprintf(metrics, "T_RAMP,%.8e\n", t_ramp);
        fprintf(metrics, "max_sphere_speed,%.8e\n", max_v_sphere);
        fprintf(metrics, "max_pen_plate_dem,%.8e\n", max_pen_plate);
        fprintf(metrics, "n_sphere,%d\n", sphere_num);
        fprintf(metrics, "n_proxy,%d\n", n_proxy);
        fprintf(metrics, "n_attach,%d\n", n_attach);
        fprintf(metrics, "bond_num,%d\n", bond_num);
        fprintf(metrics, "broken_end,%d\n", broken_end);
        fprintf(metrics, "dem_breaks,%d\n", dem_breaks);
        fprintf(metrics, "iface_corridor_breaks,%d\n", iface_breaks);
        fprintf(metrics, "first_break_id,%d\n", first_id);
        fprintf(metrics, "first_break_step,%d\n", first_step);
        fprintf(metrics, "first_break_region,%d\n", first_region);
        fprintf(metrics, "first_break_r,%.8e\n", fb_r);
        fprintf(metrics, "first_break_r_over_Rd,%.8e\n", fb_r / RD_META);
        fprintf(metrics, "first_break_x,%.8e\n", fb_mx);
        fprintf(metrics, "first_break_y,%.8e\n", fb_my);
        fprintf(metrics, "crack_mean_abs_x,%.8e\n",
                n_break_geo > 0 ? sum_abs_x / (double)n_break_geo : 0.0);
        fprintf(metrics, "crack_max_abs_x,%.8e\n", max_abs_x);
        fprintf(metrics, "crack_frac_in_vertical_corridor,%.8e\n",
                frac_corridor);
        fprintf(metrics, "peak_load,%.8e\n", peak_load);
        fprintf(metrics, "peak_load_dem,%.8e\n", peak_dem);
        fprintf(metrics, "peak_load_fem,%.8e\n", peak_fem);
        fprintf(metrics, "peak_sigma_t_eq,%.8e\n", sigma_t_eq(peak_load));
        fprintf(metrics, "M1,%s\n", m1 ? "PASS" : "FAIL");
        fprintf(metrics, "M2,%s\n", m2 ? "PASS" : "FAIL");
        fprintf(metrics, "M3,INCOMPLETE\n");
        fprintf(metrics, "stop_step,%d\n", step);
        fclose(metrics);
    }

    rep = fopen(out_subpath("/report/BR2_Projection_PhaseC_Density_Report.md"), "w");
    if (rep) {
        fprintf(rep, "# Projection BR2 Phase C″ — Density / Connectivity\n\n");
        fprintf(rep, "**Pack:** %s (%s) · GEOM_GATE=%s\n",
                pack_mode, case_label, geom_ok ? "PASS" : "FAIL");
        fprintf(rep, "**Status:** M1=%s · M2=%s · M3=INCOMPLETE  \n",
                m1 ? "PASS" : "FAIL", m2 ? "PASS" : "FAIL");
        fprintf(rep, "**Path:** Projection + NEVER · Bond-led · baseline T_RAMP/kn\n\n");
        fprintf(rep, "| metric | value |\n|--------|-------|\n");
        fprintf(rep, "| n_sphere | %d |\n", sphere_num);
        fprintf(rep, "| bond_num | %d |\n", bond_num);
        fprintf(rep, "| init_overlap | %d |\n", prep.overlap_pairs);
        fprintf(rep, "| max_delta_ss_run | %.4e |\n", max_ss_delta_run);
        fprintf(rep, "| first_break r/Rd | %.3f |\n", fb_r / RD_META);
        fprintf(rep, "| peak_load | %.4e |\n", peak_load);
        fprintf(rep, "| iface_breaks | %d |\n", iface_breaks);
        fclose(rep);
    }

    {
        FILE *t = fopen(out_subpath("/report/report.txt"), "w");
        if (t) {
            fprintf(t, "BR2_Projection_PhaseC_Density pack=%s GEOM_GATE=%s M1=%s\n",
                    pack_mode, geom_ok ? "PASS" : "FAIL", m1 ? "PASS" : "FAIL");
            fprintf(t, "iface=%d dem=%d r/Rd=%.4f corridor=%.3f\n",
                    iface_breaks, dem_breaks, fb_r / RD_META, frac_corridor);
            fprintf(t, "peak=%.6e sigma_t_eq=%.6e\n",
                    peak_load, sigma_t_eq(peak_load));
            fclose(t);
        }
    }

    printf("[BR2_Proj_PhCD] GEOM_GATE=%s M1=%s M2=%s | iface=%d dem=%d "
           "r/Rd=%.3f corridor=%.2f peak=%.3e\n",
           geom_ok ? "PASS" : "FAIL",
           m1 ? "PASS" : "FAIL", m2 ? "PASS" : "FAIL",
           iface_breaks, dem_breaks, fb_r / RD_META, frac_corridor, peak_load);

    proto_pc_projection_enable = 0;
    free(g_face_n0); free(g_face_n1); free(g_face_n2);
    pc_attach_shutdown();
    free(tet_phys);
    prototype_finalize();
    return (geom_ok && m1 && pass_geom && pass_react && !fail_nan) ? 0 : 1;
}
