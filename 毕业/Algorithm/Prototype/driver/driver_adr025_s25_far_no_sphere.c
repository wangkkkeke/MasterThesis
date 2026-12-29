/*
 * ADR025 Stage 2.5 — Far-field no-sphere enforcement
 *
 * Pipeline: Extractor → SC → Clip disk → Clip mask (keep DEM|INTERFACE)
 * Gates: n_FAR_FEM==0, n_OUTSIDE==0, overlap==0, n_DEM>0
 * Output: Result/ADR025_S25/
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

#define OUT_DIR    "Result/ADR025_S25"
#define MSH_PATH   "gmsh/brazilian/disk_br15.msh"
#define RD_META    0.050
#define SPACING    0.005
#define R_SPHERE   (0.5 * SPACING)
#define BAND_HALF  0.0125
#define IFACE_HALF (0.5 * SPACING)

static const int FEM_SPECIMEN_IDS[2] = {1, 3};

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\ADR025_S25 mkdir Result\\ADR025_S25");
    system("if not exist Result\\ADR025_S25\\report mkdir Result\\ADR025_S25\\report");
    system("if not exist Result\\ADR025_S25\\curve mkdir Result\\ADR025_S25\\curve");
#else
    system("mkdir -p " OUT_DIR "/report " OUT_DIR "/curve");
#endif
}

static int write_sphere_list(const GeometryMask *m, const char *path)
{
    FILE *fp = fopen(path, "w");
    int i;
    if (!fp) return -1;
    fprintf(fp, "id,x,y,z,R,zone,zone_name\n");
    for (i = 0; i < sphere_num; ++i) {
        int z = geometry_mask_classify(m, sphere_x[i], sphere_y[i], sphere_z[i]);
        fprintf(fp, "%d,%.8e,%.8e,%.8e,%.8e,%d,%s\n",
                i, sphere_x[i], sphere_y[i], sphere_z[i], sphere_radius[i],
                z, geometry_mask_zone_name(z));
    }
    fclose(fp);
    return 0;
}

int main(void)
{
    GeometryExtractConfig gcfg;
    ProtoGeometryContext gctx;
    GeometryMask mask;
    PackingBox box;
    ParticlePackReport prep;
    int *tet_phys = NULL;
    int counts[4];
    int counts_pre[4];
    int n_after_disk;
    int keep_bits;
    int pass = 1;
    const double rho = 2000.0;
    const double mass = rho * SPACING * SPACING * SPACING;

    printf("[ADR025-S25] Far-field no-sphere | Mask keep=DEM|INTERFACE\n");
    ensure_dirs();

    if (prototype_initialize(16384, 32768, 32768, 8) != 0) return 1;
    tet_phys = (int *)malloc(sizeof(int) * 32768);
    if (!tet_phys) {
        prototype_finalize();
        return 1;
    }

    if (mesh_import_gmsh(MSH_PATH, FEM_SPECIMEN_IDS, 2, tet_phys) != 0) {
        free(tet_phys);
        prototype_finalize();
        return 1;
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
        geometry_mask_brazilian_strip(&gctx, BAND_HALF, IFACE_HALF, &mask) != 0) {
        free(tet_phys);
        prototype_finalize();
        return 1;
    }

    if (sphere_generate_in_box(&box, R_SPHERE, mass, SPACING, PACK_SCHEME_SC) != 0 ||
        sphere_clip_to_geometry(&gctx) != 0) {
        free(tet_phys);
        prototype_finalize();
        return 1;
    }
    n_after_disk = sphere_num;
    sphere_mask_zone_census(&mask, counts_pre);

    keep_bits = (1 << GEOM_ZONE_DEM) | (1 << GEOM_ZONE_INTERFACE);
    if (sphere_clip_to_mask(&mask, keep_bits) != 0) {
        fprintf(stderr, "[ADR025-S25] mask clip left zero spheres\n");
        free(tet_phys);
        prototype_finalize();
        return 2;
    }
    sphere_mask_zone_census(&mask, counts);
    particle_pack_verify(&prep, 1.0e-12);
    particle_pack_write_report(&prep, OUT_DIR "/report/particle_pack.csv");
    write_sphere_list(&mask, OUT_DIR "/curve/spheres_after_mask.csv");
    geometry_mask_write_report(&mask,
                               OUT_DIR "/report/mask_ref.md",
                               OUT_DIR "/report/mask_params.csv",
                               NULL, 41, 41);

    if (counts[GEOM_ZONE_FAR_FEM] != 0) pass = 0;
    if (counts[GEOM_ZONE_OUTSIDE] != 0) pass = 0;
    if (counts[GEOM_ZONE_DEM] <= 0) pass = 0;
    if (prep.overlap_pairs != 0) pass = 0;

    {
        FILE *rep = fopen(OUT_DIR "/report/S25_Report.md", "w");
        if (rep) {
            fprintf(rep, "# ADR025 Stage 2.5 — Far-field no-sphere\n\n");
            fprintf(rep, "**keep zones:** DEM | INTERFACE  \n");
            fprintf(rep, "**deleted:** FAR_FEM | OUTSIDE  \n");
            fprintf(rep, "**BC:** OFF  |  Clip: DELETE-only\n\n");

            fprintf(rep, "## Counts\n\n");
            fprintf(rep, "| Stage | n_spheres |\n|-------|----------:|\n");
            fprintf(rep, "| after disk clip | %d |\n", n_after_disk);
            fprintf(rep, "| after mask clip | %d |\n\n", sphere_num);

            fprintf(rep, "### Pre-mask zone census (disk pack)\n\n");
            fprintf(rep, "| Zone | Count |\n|------|------:|\n");
            fprintf(rep, "| OUTSIDE | %d |\n", counts_pre[0]);
            fprintf(rep, "| FAR_FEM | %d |\n", counts_pre[1]);
            fprintf(rep, "| DEM | %d |\n", counts_pre[2]);
            fprintf(rep, "| INTERFACE | %d |\n\n", counts_pre[3]);

            fprintf(rep, "### Post-mask zone census\n\n");
            fprintf(rep, "| Zone | Count | Gate |\n|------|------:|------|\n");
            fprintf(rep, "| OUTSIDE | %d | must 0 |\n", counts[0]);
            fprintf(rep, "| FAR_FEM | %d | must 0 |\n", counts[1]);
            fprintf(rep, "| DEM | %d | must >0 |\n", counts[2]);
            fprintf(rep, "| INTERFACE | %d | optional |\n\n", counts[3]);

            fprintf(rep, "## Particle hygiene\n\n");
            fprintf(rep, "| Metric | Value |\n|--------|------:|\n");
            fprintf(rep, "| overlap_pairs | %d |\n", prep.overlap_pairs);
            fprintf(rep, "| min_lambda | %.8f |\n\n", prep.min_lambda);

            fprintf(rep, "## Gates\n\n");
            fprintf(rep, "| Gate | Result |\n|------|--------|\n");
            fprintf(rep, "| FAR_FEM spheres == 0 | %s |\n",
                    counts[1] == 0 ? "PASS" : "FAIL");
            fprintf(rep, "| OUTSIDE spheres == 0 | %s |\n",
                    counts[0] == 0 ? "PASS" : "FAIL");
            fprintf(rep, "| DEM spheres > 0 | %s |\n",
                    counts[2] > 0 ? "PASS" : "FAIL");
            fprintf(rep, "| overlap_pairs == 0 | %s |\n",
                    prep.overlap_pairs == 0 ? "PASS" : "FAIL");
            fprintf(rep, "\n**Stage 2.5: %s**\n", pass ? "PASS" : "FAIL");
            fprintf(rep, "\nNext: Stage 3 Proxy Layer + Mapping (S1 / S2.5).\n");
            fclose(rep);
        }
    }

    {
        FILE *t = fopen(OUT_DIR "/report/report.txt", "w");
        if (t) {
            fprintf(t, "ADR025-S25 far_field_no_sphere=%s\n",
                    pass ? "PASS" : "FAIL");
            fprintf(t, "n_disk=%d n_mask=%d DEM=%d IFACE=%d FAR=%d OUT=%d\n",
                    n_after_disk, sphere_num,
                    counts[2], counts[3], counts[1], counts[0]);
            fprintf(t, "overlap=%d min_lambda=%.6f\n",
                    prep.overlap_pairs, prep.min_lambda);
            fclose(t);
        }
    }

    printf("[ADR025-S25] disk=%d → mask=%d DEM=%d IFACE=%d FAR=%d OUT=%d "
           "overlap=%d → %s\n",
           n_after_disk, sphere_num, counts[2], counts[3], counts[1], counts[0],
           prep.overlap_pairs, pass ? "PASS" : "FAIL");

    free(tet_phys);
    prototype_finalize();
    return pass ? 0 : 1;
}
