/*
 * ADR027 — PP Neighbor Contact-Gap criterion diagnostic
 *
 * Fixed: Phase C″ five pack geometries + CONTACT policy + rcut (no force change).
 * Variable: diagnostic gap / lambda acceptance for Candidate generation ONLY.
 * No packing / Projection / loading / kn-ks / bond-force changes.
 * OUT: Result/BR2_PP_Neighbor_Gap_Diag/
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "mesh_import.h"
#include "geometry_extractor.h"
#include "geometry_mask.h"
#include "sphere_pack_clip.h"
#include "packing.h"
#include "interaction_build.h"
#include "candidate_pair.h"

static char g_out_dir[512] = "Result/BR2_PP_Neighbor_Gap_Diag_tmp";
static char g_path_buf[768];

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

static double g_spacing;
static double g_r_sphere;
static const int FEM_SPECIMEN_IDS[2] = {1, 3};

typedef struct {
    const GeometryMask *mask;
    double R;
} StripPackCtx;

typedef struct {
    double r_scale;
    double min_center_lambda;
    int n_target;
    unsigned seed_add;
} RsaDensityProfile;

typedef enum {
    CRIT_GAP_ABS_R = 0,
    CRIT_GAP_BASELINE = 1,
    CRIT_LAMBDA_MAX = 2,
    CRIT_RCUT_ONLY = 3,
    CRIT_API_BASELINE = 4
} CritMode;

typedef struct {
    const char *name;
    CritMode mode;
    double param;
} GapCriterion;

static const GapCriterion g_criteria[] = {
    {"API_BASELINE_neighbor", CRIT_API_BASELINE, 0.0},
    {"STRICT_gap_le_0",       CRIT_GAP_ABS_R,    0.0},
    {"BASELINE_gap_1e-6R",    CRIT_GAP_BASELINE, 0.0},
    {"GAP_le_1e-5R",          CRIT_GAP_ABS_R,    1.0e-5},
    {"GAP_le_1e-4R",          CRIT_GAP_ABS_R,    1.0e-4},
    {"GAP_le_1e-3R",          CRIT_GAP_ABS_R,    1.0e-3},
    {"GAP_le_5e-3R",          CRIT_GAP_ABS_R,    5.0e-3},
    {"LAM_le_1.001",          CRIT_LAMBDA_MAX,   1.001},
    {"LAM_le_1.003",          CRIT_LAMBDA_MAX,   1.003},
    {"LAM_le_1.005",          CRIT_LAMBDA_MAX,   1.005},
    {"LAM_le_1.010",          CRIT_LAMBDA_MAX,   1.010},
    {"RCUT_search_only",      CRIT_RCUT_ONLY,    0.0},
};

static int inside_strip_dem_iface(double x, double y, double z, void *ctx)
{
    const StripPackCtx *c = (const StripPackCtx *)ctx;
    int zone;
    double dx, dy, r2, rlim2;
    (void)z;
    if (!c || !c->mask || !c->mask->valid) return 0;
    zone = geometry_mask_classify(c->mask, x, y, 0.0);
    if (zone != GEOM_ZONE_DEM && zone != GEOM_ZONE_INTERFACE) return 0;
    dx = x - c->mask->cx;
    dy = y - c->mask->cy;
    rlim2 = (c->mask->Rd - c->R) * (c->mask->Rd - c->R);
    r2 = dx * dx + dy * dy;
    return r2 <= rlim2 + 1.0e-18;
}

static int rsa_density_profile(const char *pack_mode, RsaDensityProfile *p)
{
    memset(p, 0, sizeof(*p));
    p->r_scale = 1.0;
    p->min_center_lambda = 1.0;
    p->n_target = 100;
    if (!strcmp(pack_mode, "SC") || !strcmp(pack_mode, "C0")) return 0;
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
    if (!strcmp(pack_mode, "RSA_TOUCH_R09")) {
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
    return rsa_density_profile(pack_mode, &prof) == 1;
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

static int generate_particles_rsa(const PackingBox *box, double rho,
                                  const GeometryMask *mask, const char *pack_mode)
{
    RsaDensityProfile prof;
    StripPackCtx sctx;
    PackingBox slab;
    double mass;
    long n_gen = 0, n_rej = 0;
    unsigned seed;
    int rc, i;

    if (rsa_density_profile(pack_mode, &prof) != 1) return -1;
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
    for (i = 0; i < sphere_num; ++i) sphere_z[i] = 0.0;
    return (sphere_num > 0) ? 0 : -1;
}

static void ensure_dirs(void)
{
#ifdef _WIN32
    {
        char cmd[640];
        snprintf(cmd, sizeof(cmd), "mkdir \"%s\" 2>nul", g_out_dir);
        system(cmd);
        snprintf(cmd, sizeof(cmd), "mkdir \"%s\\report\" 2>nul", g_out_dir);
        system(cmd);
        snprintf(cmd, sizeof(cmd), "mkdir \"%s\\pairs\" 2>nul", g_out_dir);
        system(cmd);
    }
#else
    {
        char cmd[640];
        snprintf(cmd, sizeof(cmd), "mkdir -p %s/report %s/pairs", g_out_dir, g_out_dir);
        system(cmd);
    }
#endif
}

static int pair_accepts(double dist, double gap, double lam,
                        const GapCriterion *c, double R, double rcut,
                        double baseline_gap_tol)
{
    if (rcut > 0.0 && dist > rcut + 1.0e-15)
        return 0;
    switch (c->mode) {
    case CRIT_GAP_ABS_R:
        return gap <= c->param * R + 1.0e-15;
    case CRIT_GAP_BASELINE:
        return gap <= baseline_gap_tol + 1.0e-15;
    case CRIT_LAMBDA_MAX:
        return lam <= c->param + 1.0e-15;
    case CRIT_RCUT_ONLY:
        return 1;
    default:
        return 0;
    }
}

static int fill_candidates_diag(CandidateList *out, const GapCriterion *c,
                                double rcut, double baseline_gap_tol)
{
    int i, j;
    candidate_list_clear(out);
    for (i = 0; i < sphere_num; ++i) {
        for (j = i + 1; j < sphere_num; ++j) {
            double dx, dy, dz, dist, gap, lam, Ri, Rj;
            dx = sphere_x[i] - sphere_x[j];
            dy = sphere_y[i] - sphere_y[j];
            dz = sphere_z[i] - sphere_z[j];
            dist = sqrt(dx * dx + dy * dy + dz * dz);
            Ri = sphere_radius[i];
            Rj = sphere_radius[j];
            gap = dist - (Ri + Rj);
            lam = (Ri + Rj > 0.0) ? dist / (Ri + Rj) : 0.0;
            if (!pair_accepts(dist, gap, lam, c, g_r_sphere, rcut, baseline_gap_tol))
                continue;
            if (candidate_list_push(out, i, j, dist, gap, CAND_SRC_CONTACT) != 0)
                return -1;
        }
    }
    return 0;
}

static void write_pair_stats(const ParticlePackReport *prep)
{
    FILE *fp;
    int i, j, n_pairs = 0;
    double min_gap = 1.0e300, min_lam = 1.0e300;
    int n_lam_1001 = 0, n_lam_1003 = 0, n_lam_1005 = 0, n_lam_1010 = 0;
    int n_gap_base = 0, n_gap_1e4R = 0;

    fp = fopen(out_subpath("/report/pair_gap_stats.csv"), "w");
    if (!fp) return;

    for (i = 0; i < sphere_num; ++i) {
        for (j = i + 1; j < sphere_num; ++j) {
            double dx, dy, dz, dist, gap, lam, Ri, Rj;
            double base_tol = 1.0e-6 * g_r_sphere;
            dx = sphere_x[i] - sphere_x[j];
            dy = sphere_y[i] - sphere_y[j];
            dz = sphere_z[i] - sphere_z[j];
            dist = sqrt(dx * dx + dy * dy + dz * dz);
            Ri = sphere_radius[i];
            Rj = sphere_radius[j];
            gap = dist - (Ri + Rj);
            lam = dist / (Ri + Rj);
            n_pairs++;
            if (gap < min_gap) min_gap = gap;
            if (lam < min_lam) min_lam = lam;
            if (lam <= 1.001) n_lam_1001++;
            if (lam <= 1.003) n_lam_1003++;
            if (lam <= 1.005) n_lam_1005++;
            if (lam <= 1.010) n_lam_1010++;
            if (gap <= base_tol) n_gap_base++;
            if (gap <= 1.0e-4 * g_r_sphere) n_gap_1e4R++;
        }
    }

    fprintf(fp, "metric,value\n");
    fprintf(fp, "n_sphere,%d\n", sphere_num);
    fprintf(fp, "n_pairs_total,%d\n", n_pairs);
    fprintf(fp, "geom_min_lambda,%.16e\n", prep->min_lambda);
    fprintf(fp, "pair_min_gap,%.16e\n", n_pairs > 0 ? min_gap : 0.0);
    fprintf(fp, "pair_min_lambda,%.16e\n", n_pairs > 0 ? min_lam : 0.0);
    fprintf(fp, "pairs_lam_le_1.001,%d\n", n_lam_1001);
    fprintf(fp, "pairs_lam_le_1.003,%d\n", n_lam_1003);
    fprintf(fp, "pairs_lam_le_1.005,%d\n", n_lam_1005);
    fprintf(fp, "pairs_lam_le_1.010,%d\n", n_lam_1010);
    fprintf(fp, "pairs_gap_le_baseline,%d\n", n_gap_base);
    fprintf(fp, "pairs_gap_le_1e-4R,%d\n", n_gap_1e4R);
    fprintf(fp, "R_sphere,%.16e\n", g_r_sphere);
    fprintf(fp, "spacing,%.16e\n", g_spacing);
  fprintf(fp, "baseline_gap_tol,%.16e\n", 1.0e-6 * g_r_sphere);
    fprintf(fp, "rcut_search,%.16e\n", g_spacing * 1.42);
    fclose(fp);
}

static void write_pairs_csv(const CandidateList *c, const char *crit_name)
{
    FILE *fp;
    char path[768];
    int i;
    snprintf(path, sizeof(path), "%s/pairs/%s.csv", g_out_dir, crit_name);
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "id_a,id_b,dist,gap,lambda,flags\n");
    for (i = 0; i < c->n; ++i) {
        double lam = (sphere_radius[c->pairs[i].id_a] + sphere_radius[c->pairs[i].id_b] > 0.0)
            ? c->pairs[i].dist / (sphere_radius[c->pairs[i].id_a] + sphere_radius[c->pairs[i].id_b])
            : 0.0;
        fprintf(fp, "%d,%d,%.16e,%.16e,%.16e,%d\n",
                c->pairs[i].id_a, c->pairs[i].id_b,
                c->pairs[i].dist, c->pairs[i].gap, lam, c->pairs[i].flags);
    }
    fclose(fp);
}

static int run_one_criterion(const GapCriterion *c, CandidateList *cands,
                             double rcut, double baseline_gap_tol,
                             int *n_cand, int *n_bond)
{
    int rc;

    *n_cand = 0;
    *n_bond = 0;

    if (c->mode == CRIT_API_BASELINE) {
        proto_bond_gap_tol = baseline_gap_tol;
        proto_bond_rcut = rcut;
        rc = neighbor_search_all_pairs(cands);
        if (rc != 0) return rc;
        *n_cand = cands->n;
    } else {
        rc = fill_candidates_diag(cands, c, rcut, baseline_gap_tol);
        if (rc != 0) return rc;
        *n_cand = cands->n;
    }

    bond_num = 0;
    rc = interaction_build_bonds_from_candidates(cands, BUILD_POLICY_LEGACY_BOND_1TO1);
    if (rc != 0) return rc;
    *n_bond = bond_num;
    return 0;
}

static int setup_geometry(const char *pack_mode)
{
    GeometryExtractConfig gcfg;
    ProtoGeometryContext gctx;
    GeometryMask mask;
    PackingBox box;
    ParticlePackReport prep;
    int *tet_phys = NULL;
    const double rho = 2000.0;
    int i;

    setup_pack_geometry(pack_mode);
    tet_phys = (int *)malloc(sizeof(int) * 32768);
    if (!tet_phys) return -1;
    if (mesh_import_gmsh(MSH_PATH, FEM_SPECIMEN_IDS, 2, tet_phys) != 0) {
        free(tet_phys);
        return -1;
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
        free(tet_phys);
        return -1;
    }
    if (is_region_aware_pack(pack_mode)) {
        if (generate_particles_rsa(&box, rho, &mask, pack_mode) != 0) {
            free(tet_phys);
            return -1;
        }
    } else {
        if (generate_particles_sc(&box, rho) != 0 ||
            sphere_clip_to_geometry(&gctx) != 0 ||
            sphere_clip_to_mask(&mask, (1 << GEOM_ZONE_DEM) | (1 << GEOM_ZONE_INTERFACE)) != 0) {
            free(tet_phys);
            return -1;
        }
    }
    for (i = 0; i < sphere_num; ++i) {
        sphere_motion_mode[i] = MOTION_FREE;
        sphere_region[i] = REGION_DEM;
    }
    particle_pack_verify(&prep, 1.0e-12);
    particle_pack_write_report(&prep, out_subpath("/report/particle_pack.csv"));
    write_pair_stats(&prep);

    proto_sphere_radius = g_r_sphere;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * g_r_sphere;
    proto_bond_rcut = g_spacing * 1.42;

    free(tet_phys);
    return 0;
}

int main(int argc, char **argv)
{
    char pack_mode[32] = "SC";
    char label[32] = "C0";
    CandidateList cands;
    FILE *sum;
    double rcut, baseline_gap_tol;
    int ic, n_crit = (int)(sizeof(g_criteria) / sizeof(g_criteria[0]));
    int i;

    for (i = 1; i < argc; ++i) {
        if (!strcmp(argv[i], "--out") && i + 1 < argc)
            strncpy(g_out_dir, argv[++i], sizeof(g_out_dir) - 1);
        else if (!strcmp(argv[i], "--pack") && i + 1 < argc)
            strncpy(pack_mode, argv[++i], sizeof(pack_mode) - 1);
        else if (!strcmp(argv[i], "--label") && i + 1 < argc)
            strncpy(label, argv[++i], sizeof(label) - 1);
    }

    ensure_dirs();
    printf("[PP_GapDiag] pack=%s label=%s OUT=%s\n", pack_mode, label, g_out_dir);

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0) return 1;
    if (setup_geometry(pack_mode) != 0) {
        prototype_finalize();
        return 1;
    }

    rcut = proto_bond_rcut;
    baseline_gap_tol = proto_bond_gap_tol;
    if (candidate_list_init(&cands, proto_cap_bond) != 0) {
        prototype_finalize();
        return 1;
    }

    sum = fopen(out_subpath("/report/criterion_summary.csv"), "w");
    if (sum) {
        fprintf(sum, "pack,label,criterion,mode,param,n_cand,n_bond,"
                      "rcut,baseline_gap_tol,R_sphere\n");
    }

    for (ic = 0; ic < n_crit; ++ic) {
        int n_cand = 0, n_bond = 0;
        const GapCriterion *c = &g_criteria[ic];
        if (run_one_criterion(c, &cands, rcut, baseline_gap_tol, &n_cand, &n_bond) != 0) {
            fprintf(stderr, "[PP_GapDiag] criterion %s failed\n", c->name);
            continue;
        }
        write_pairs_csv(&cands, c->name);
        printf("[PP_GapDiag] %s n_cand=%d n_bond=%d\n", c->name, n_cand, n_bond);
        if (sum) {
            fprintf(sum, "%s,%s,%s,%d,%.8e,%d,%d,%.8e,%.8e,%.8e\n",
                    pack_mode, label, c->name, (int)c->mode, c->param,
                    n_cand, n_bond, rcut, baseline_gap_tol, g_r_sphere);
        }
    }

    if (sum) fclose(sum);
    candidate_list_free(&cands);
    prototype_finalize();
    return 0;
}
