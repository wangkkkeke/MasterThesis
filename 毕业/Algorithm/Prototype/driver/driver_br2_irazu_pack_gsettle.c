/*
 * Irazu 3D Brazilian — gravity-settle packing probe (generation only).
 * Output: Result/BR2_IRAZU_PACK_GSETTLE/
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "mesh_import.h"
#include "geometry_extractor.h"
#include "sphere_pack_clip.h"
#include "sphere_pack_cyl_gsettle.h"
#include "vtk_detail.h"
#include "br2_3d_irazu_spec.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define OUT_DIR "Result/BR2_IRAZU_PACK_GSETTLE"
#define GAP_TOL_REL 0.01
#define Z_HIST_MAX  16

static const int FEM_SPECIMEN_IDS[1] = {1};

int fem_tet_stress(int t, double s[6])
{
    (void)t;
    if (s) s[0] = s[1] = s[2] = s[3] = s[4] = s[5] = 0.0;
    return -1;
}

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\BR2_IRAZU_PACK_GSETTLE mkdir Result\\BR2_IRAZU_PACK_GSETTLE");
    system("if not exist Result\\BR2_IRAZU_PACK_GSETTLE\\report mkdir Result\\BR2_IRAZU_PACK_GSETTLE\\report");
    system("if not exist Result\\BR2_IRAZU_PACK_GSETTLE\\vtk mkdir Result\\BR2_IRAZU_PACK_GSETTLE\\vtk");
#else
    system("mkdir -p " OUT_DIR "/report " OUT_DIR "/vtk");
#endif
}

static void count_contacts(int *Z, double tol_rel)
{
    int i, j;
    for (i = 0; i < sphere_num; ++i) Z[i] = 0;
    for (i = 0; i < sphere_num; ++i) {
        for (j = i + 1; j < sphere_num; ++j) {
            double dx = sphere_x[i] - sphere_x[j];
            double dy = sphere_y[i] - sphere_y[j];
            double dz = sphere_z[i] - sphere_z[j];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            double sumR = sphere_radius[i] + sphere_radius[j];
            if (d <= sumR * (1.0 + tol_rel)) {
                Z[i]++;
                Z[j]++;
            }
        }
    }
}

int main(void)
{
    int *tet_phys = NULL;
    GeometryExtractConfig gcfg;
    ProtoGeometryContext gctx;
    CylGSettleConfig scfg;
    CylGSettleReport srep;
    ParticlePackReport pvr;
    double Rd = BR2_IRAZU_R_M;
    double t = BR2_IRAZU_T_M;
    double R = BR2_IRAZU_SPHERE_R;
    double z_sum = 0.0, z_mean, Dd, td;
    int *Z = NULL;
    int hist[Z_HIST_MAX + 1];
    int i, z_min = 1 << 30, z_max = 0, vtk_ok = 0, pack_ok;
    int max_sph = 131072, max_tet = 262144;
    FILE *fp;
    char path[512];

    ensure_dirs();
    setvbuf(stdout, NULL, _IONBF, 0);
    setvbuf(stderr, NULL, _IONBF, 0);
    printf("[IRAZU_GSETTLE] mat=%s Rd=%.4g t=%.4g R=%.4g\n",
           BR2_MAT_NAME, Rd, t, R);
    printf("[IRAZU_GSETTLE] OUT=%s (gravity settle generation)\n", OUT_DIR);

    if (prototype_initialize(65536, max_tet, max_sph, 262144) != 0) return 1;
    tet_phys = (int *)malloc(sizeof(int) * (size_t)max_tet);
    if (!tet_phys) { prototype_finalize(); return 1; }

    if (mesh_import_gmsh(BR2_IRAZU_MSH_PATH, FEM_SPECIMEN_IDS, 1, tet_phys) != 0) {
        fprintf(stderr, "[IRAZU_GSETTLE] mesh import failed\n");
        free(tet_phys); prototype_finalize(); return 1;
    }

    memset(&gcfg, 0, sizeof(gcfg));
    gcfg.specimen_phys_ids = FEM_SPECIMEN_IDS;
    gcfg.n_specimen_phys = 1;
    gcfg.tet_physical_id = tet_phys;
    gcfg.shape = GEOM_SHAPE_DISK_2D;
    gcfg.plate_source = GEOM_PLATE_FROM_METADATA;
    gcfg.meta_Rd = Rd;
    gcfg.use_meta_Rd = 1;
    gcfg.meta_thickness = t;
    gcfg.meta_cx = 0.0;
    gcfg.meta_cy = 0.0;
    if (geometry_extract_from_mesh(&gcfg, &gctx) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    geometry_context_write_report(&gctx, OUT_DIR "/report/geometry_context.csv");

    memset(&scfg, 0, sizeof(scfg));
    scfg.cx = 0.0;
    scfg.cy = 0.0;
    scfg.Rd = Rd;
    scfg.zmin = 0.0;
    scfg.zmax = t;
    scfg.R = R;
    scfg.rho = BR2_MAT_RHO;
    scfg.phi_target = 0.58; /* settle-friendly; below RCP */
    scfg.seed = BR2_IRAZU_PACK_SEED + 17u;
    scfg.g = 9.81;
    scfg.kn = 0.0;
    scfg.damp = 0.985;
    scfg.dt = 0.0;
    scfg.max_steps = 10000;
    scfg.ke_tol = 5.0e-4;
    scfg.sep_eps = 1.0e-9;

    if (sphere_generate_disk_gravity_settle(&scfg, &srep) != 0) {
        fprintf(stderr, "[IRAZU_GSETTLE] settle pack failed\n");
        free(tet_phys); prototype_finalize(); return 1;
    }

    particle_pack_verify(&pvr, 1.0e-12);
    particle_pack_write_report(&pvr, OUT_DIR "/report/particle_pack.csv");
    pack_ok = (pvr.overlap_pairs == 0) && (sphere_num > 0);

    Z = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    if (!Z) { free(tet_phys); prototype_finalize(); return 1; }
    count_contacts(Z, GAP_TOL_REL);
    for (i = 0; i <= Z_HIST_MAX; ++i) hist[i] = 0;
    for (i = 0; i < sphere_num; ++i) {
        int zi = Z[i];
        z_sum += zi;
        if (zi < z_min) z_min = zi;
        if (zi > z_max) z_max = zi;
        hist[(zi > Z_HIST_MAX) ? Z_HIST_MAX : zi]++;
    }
    z_mean = (sphere_num > 0) ? (z_sum / (double)sphere_num) : 0.0;
    Dd = BR2_IRAZU_D_M / (2.0 * R);
    td = t / (2.0 * R);

    if (sphere_find_host_tet() == 0) sphere_classify();

    snprintf(path, sizeof(path), "%s/vtk/Particle_step_000000.vtk", OUT_DIR);
    /* True sphere mesh (not glyph-points) so ParaView shows contact without Glyph. */
    vtk_ok = (vtk_write_spheres_mesh(path, 6, 8) == 0);
    snprintf(path, sizeof(path), "%s/vtk/Particle_points_000000.vtk", OUT_DIR);
    vtk_write_spheres(path); /* optional: centers + radius scalar for Glyph */
    snprintf(path, sizeof(path), "%s/vtk/Mesh_step_000000.vtk", OUT_DIR);
    vtk_write_mesh_region(path, tet_phys, NULL, NULL, NULL);

    fp = fopen(OUT_DIR "/report/pack_metrics.csv", "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "mat,%s\n", BR2_MAT_NAME);
        fprintf(fp, "geometry,Irazu_D51_t26\n");
        fprintf(fp, "packing,cylinder_gravity_settle\n");
        fprintf(fp, "gravity_axis,-z_thickness\n");
        fprintf(fp, "Rd,%.16e\n", Rd);
        fprintf(fp, "thickness,%.16e\n", t);
        fprintf(fp, "sphere_R,%.16e\n", R);
        fprintf(fp, "D_over_d,%.8e\n", Dd);
        fprintf(fp, "t_over_d,%.8e\n", td);
        fprintf(fp, "n_spheres,%d\n", sphere_num);
        fprintf(fp, "phi_target,%.8e\n", scfg.phi_target);
        fprintf(fp, "phi_solid,%.8e\n", srep.phi_solid);
        fprintf(fp, "porosity,%.8e\n", srep.porosity);
        fprintf(fp, "settled,%d\n", srep.settled);
        fprintf(fp, "steps_used,%d\n", srep.steps_used);
        fprintf(fp, "ke_final,%.8e\n", srep.ke_final);
        fprintf(fp, "overlap_pairs,%d\n", pvr.overlap_pairs);
        fprintf(fp, "settle_overlap_pairs,%d\n", srep.overlap_pairs);
        fprintf(fp, "min_gap_rel,%.8e\n", srep.min_gap_rel);
        fprintf(fp, "Z_mean,%.8e\n", z_mean);
        fprintf(fp, "Z_min,%d\n", (sphere_num > 0) ? z_min : -1);
        fprintf(fp, "Z_max,%d\n", (sphere_num > 0) ? z_max : -1);
        fprintf(fp, "density_judge,VTK_visual\n");
        fprintf(fp, "vtk_particle,%s\n", vtk_ok ? "PASS" : "FAIL");
        fprintf(fp, "pack_overlap_ok,%s\n", pack_ok ? "PASS" : "FAIL");
        fclose(fp);
    }

    fp = fopen(OUT_DIR "/report/Z_hist.csv", "w");
    if (fp) {
        fprintf(fp, "Z,count\n");
        for (i = 0; i <= Z_HIST_MAX; ++i)
            fprintf(fp, "%d,%d\n", i, hist[i]);
        fclose(fp);
    }

    printf("[IRAZU_GSETTLE] n=%d phi=%.4f Z_mean=%.2f settled=%d\n",
           sphere_num, srep.phi_solid, z_mean, srep.settled);
    printf("[IRAZU_GSETTLE] VTK: %s/vtk/Particle_step_000000.vtk\n", OUT_DIR);

    free(Z);
    free(tet_phys);
    prototype_finalize();
    return (pack_ok && vtk_ok) ? 0 : 1;
}
