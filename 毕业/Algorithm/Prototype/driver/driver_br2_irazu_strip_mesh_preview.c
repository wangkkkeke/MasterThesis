/*
 * One-frame preview: strip-cut FEM + full-disk pack (Strategy A roles).
 * No load loop. OUT: Result/BR2_IRAZU_STRIP_MESH_PREVIEW/
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "mesh_import.h"
#include "geometry_extractor.h"
#include "geometry_mask.h"
#include "sphere_pack_cyl_gsettle.h"
#include "sphere_proxy_layer.h"
#include "vtk_detail.h"
#include "br2_3d_irazu_spec.h"

#define OUT_DIR   "Result/BR2_IRAZU_STRIP_MESH_PREVIEW"
#define MSH_PATH  BR2_IRAZU_MSH_STRIP_PATH
#define BAND_FRAC 0.25

static const int FEM_IDS[2] = {1, 3};

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\BR2_IRAZU_STRIP_MESH_PREVIEW mkdir Result\\BR2_IRAZU_STRIP_MESH_PREVIEW");
    system("if not exist Result\\BR2_IRAZU_STRIP_MESH_PREVIEW\\vtk mkdir Result\\BR2_IRAZU_STRIP_MESH_PREVIEW\\vtk");
#else
    system("mkdir -p " OUT_DIR "/vtk");
#endif
}

int main(void)
{
    int *tet_phys = NULL;
    GeometryExtractConfig gcfg;
    ProtoGeometryContext gctx;
    GeometryMask mask;
    CylGSettleConfig scfg;
    CylGSettleReport srep;
    double *x0 = NULL, *y0 = NULL, *z0 = NULL;
    double Rd = BR2_IRAZU_R_M, t = BR2_IRAZU_T_M, R = BR2_IRAZU_SPHERE_R;
    int n_proxy = 0, n_free = 0, n_orphan = 0, i;
    int max_sph = 131072, max_tet = 262144, max_bond = 1024;
    char path[512];

    ensure_dirs();
    setvbuf(stdout, NULL, _IONBF, 0);
    printf("[STRIP_PREVIEW] FEM strip-cut + pack (one Mesh + one Particle)\n");

    if (prototype_initialize(65536, max_tet, max_sph, max_bond) != 0) return 1;
    tet_phys = (int *)malloc(sizeof(int) * (size_t)max_tet);
    if (!tet_phys) { prototype_finalize(); return 1; }
    if (mesh_import_gmsh(MSH_PATH, FEM_IDS, 2, tet_phys) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }

    memset(&gcfg, 0, sizeof(gcfg));
    gcfg.specimen_phys_ids = FEM_IDS;
    gcfg.n_specimen_phys = 2;
    gcfg.tet_physical_id = tet_phys;
    gcfg.shape = GEOM_SHAPE_DISK_2D;
    gcfg.plate_source = GEOM_PLATE_FROM_METADATA;
    gcfg.meta_Rd = Rd; gcfg.use_meta_Rd = 1; gcfg.meta_thickness = t;
    if (geometry_extract_from_mesh(&gcfg, &gctx) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }

    memset(&scfg, 0, sizeof(scfg));
    scfg.cx = 0; scfg.cy = 0; scfg.Rd = Rd; scfg.zmin = 0; scfg.zmax = t;
    scfg.R = R; scfg.rho = BR2_MAT_RHO; scfg.phi_target = 0.58;
    scfg.seed = BR2_IRAZU_PACK_SEED + 17u;
    scfg.g = 9.81; scfg.damp = 0.985; scfg.max_steps = 10000; scfg.ke_tol = 5e-4;
    if (sphere_generate_disk_gravity_settle(&scfg, &srep) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    if (geometry_mask_brazilian_strip(&gctx, BAND_FRAC * Rd, 2.0 * R, &mask) != 0 ||
        sphere_find_host_tet() != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    sphere_classify();
    if (sphere_apply_strategy_a_from_mask(&mask, 2.0 * R,
                                          &n_proxy, &n_free, &n_orphan) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    /* No centroid excavate: DEMVoid already absent from import. */

    x0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    y0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    z0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    if (!x0 || !y0 || !z0) {
        free(x0); free(y0); free(z0); free(tet_phys);
        prototype_finalize(); return 1;
    }
    for (i = 0; i < node_num; ++i) {
        x0[i] = node_x[i]; y0[i] = node_y[i]; z0[i] = node_z[i];
    }

    snprintf(path, sizeof(path), "%s/vtk/Mesh_strip_preview.vtk", OUT_DIR);
    vtk_write_mesh_region(path, tet_phys, x0, y0, z0);
    snprintf(path, sizeof(path), "%s/vtk/Particle_strip_preview.vtk", OUT_DIR);
    vtk_write_spheres(path);

    printf("[STRIP_PREVIEW] nodes=%d tets=%d spheres=%d proxy=%d free=%d\n",
           node_num, tet_num, sphere_num, n_proxy, n_free);
    printf("[STRIP_PREVIEW] vtk: Mesh_strip_preview.vtk + Particle_strip_preview.vtk\n");

    free(x0); free(y0); free(z0); free(tet_phys);
    prototype_finalize();
    return 0;
}
