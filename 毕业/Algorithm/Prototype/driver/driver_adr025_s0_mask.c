/*
 * ADR025 Stage-2 S0 — Geometry Mask smoke
 * Brazilian strip instance on BR disk mesh. Does NOT delete spheres.
 * Output: Result/ADR025_S0/
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "mesh_import.h"
#include "geometry_extractor.h"
#include "geometry_mask.h"

#define OUT_DIR   "Result/ADR025_S0"
#define MSH_PATH  "gmsh/brazilian/disk_br15.msh"
#define RD_META   0.050
/* Brazilian default local DEM width (historical BAND_HALF) */
#define BAND_HALF 0.0125
/* Proxy Layer corridor (min thickness for S0 demo; can be 0) */
#define IFACE_HALF (0.5 * 0.005)

static const int FEM_SPECIMEN_IDS[2] = {1, 3};

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\ADR025_S0 mkdir Result\\ADR025_S0");
    system("if not exist Result\\ADR025_S0\\report mkdir Result\\ADR025_S0\\report");
    system("if not exist Result\\ADR025_S0\\curve mkdir Result\\ADR025_S0\\curve");
#else
    system("mkdir -p " OUT_DIR "/report " OUT_DIR "/curve");
#endif
}

int main(void)
{
    GeometryExtractConfig gcfg;
    ProtoGeometryContext gctx;
    GeometryMask mask;
    int *tet_phys = NULL;
    int rc;

    printf("[ADR025-S0] Geometry Mask | Brazilian strip instance\n");
    printf("[ADR025-S0] band_half=%.4f iface_half=%.4f (no sphere delete)\n",
           BAND_HALF, IFACE_HALF);
    ensure_dirs();

    if (prototype_initialize(16384, 32768, 8, 8) != 0) return 1;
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
    gcfg.meta_thickness = 0.005;
    gcfg.plate_source = GEOM_PLATE_FROM_METADATA;

    if (geometry_extract_from_mesh(&gcfg, &gctx) != 0) {
        free(tet_phys);
        prototype_finalize();
        return 1;
    }
    geometry_context_write_report(&gctx, OUT_DIR "/report/geometry_context.csv");

    if (geometry_mask_brazilian_strip(&gctx, BAND_HALF, IFACE_HALF, &mask) != 0) {
        free(tet_phys);
        prototype_finalize();
        return 1;
    }

    rc = geometry_mask_write_report(
        &mask,
        OUT_DIR "/report/S0_Report.md",
        OUT_DIR "/report/mask_params.csv",
        OUT_DIR "/curve/mask_sample_grid.csv",
        81, 81);

    {
        FILE *t = fopen(OUT_DIR "/report/report.txt", "w");
        if (t) {
            fprintf(t, "ADR025-S0 GeometryMask=%s\n", rc == 0 ? "PASS" : "FAIL");
            fprintf(t, "kind=DISK_STRIP band_half=%.6e iface_half=%.6e Rd=%.6e\n",
                    mask.half_width, mask.iface_half, mask.Rd);
            fprintf(t, "far_field_no_sphere_enforced=0 (Stage2.5 next)\n");
            fclose(t);
        }
    }

    printf("[ADR025-S0] %s -> %s\n", rc == 0 ? "PASS" : "FAIL", OUT_DIR);
    free(tet_phys);
    prototype_finalize();
    return rc == 0 ? 0 : 1;
}
