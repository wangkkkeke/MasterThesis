/*
 * BR2 D3 DEM-strip gravity-settle — Irazu specimen size (pack only).
 * Geometry: D=51mm, t=26mm; grain d=1.5mm (R=0.75mm).
 * OUT: Result/BR2_D3_PACK_GSETTLE_IRAZU51/
 * Isolated from full-disk Irazu pack drivers.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "mesh_import.h"
#include "geometry_extractor.h"
#include "sphere_pack_clip.h"
#include "sphere_pack_strip_gsettle.h"
#include "vtk_detail.h"
#include "br2_3d_irazu_spec.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define OUT_DIR "Result/BR2_D3_PACK_GSETTLE_IRAZU51"
#define BAND_FRAC 0.25
/* Diameter 1.5 mm (explicit; matches Irazu h_nom / BR2_IRAZU_SPHERE_R). */
#define SPHERE_R 0.00075
#define GAP_TOL_REL 0.01
#define Z_HIST_MAX 16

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
    system("if not exist Result\\BR2_D3_PACK_GSETTLE_IRAZU51 mkdir Result\\BR2_D3_PACK_GSETTLE_IRAZU51");
    system("if not exist Result\\BR2_D3_PACK_GSETTLE_IRAZU51\\report mkdir Result\\BR2_D3_PACK_GSETTLE_IRAZU51\\report");
    system("if not exist Result\\BR2_D3_PACK_GSETTLE_IRAZU51\\vtk mkdir Result\\BR2_D3_PACK_GSETTLE_IRAZU51\\vtk");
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

static int count_center_r(double Rd, double r_frac)
{
    int i, n = 0;
    double lim = r_frac * Rd;
    for (i = 0; i < sphere_num; ++i) {
        double r = sqrt(sphere_x[i] * sphere_x[i] + sphere_y[i] * sphere_y[i]);
        if (r < lim) n++;
    }
    return n;
}

int main(void)
{
    int *tet_phys = NULL;
    GeometryExtractConfig gcfg;
    ProtoGeometryContext gctx;
    StripGSettleConfig scfg;
    StripGSettleReport srep;
    ParticlePackReport pvr;
    double Rd = BR2_IRAZU_R_M;
    double t = BR2_IRAZU_T_M;
    double R = SPHERE_R;
    double band_half = BAND_FRAC * Rd;
    double z_sum = 0.0, z_mean, Dd, td;
    int *Z = NULL;
    int hist[Z_HIST_MAX + 1];
    int i, z_min = 1 << 30, z_max = 0, vtk_ok = 0, pack_ok;
    int max_sph = 131072, max_tet = 262144;
    int n_center;
    int mesh_ok = 0;
    FILE *fp;
    char path[512];

    ensure_dirs();
    setvbuf(stdout, NULL, _IONBF, 0);
    setvbuf(stderr, NULL, _IONBF, 0);
    printf("[D3_STRIP_GSETTLE] Irazu D=%.4g Rd=%.4g t=%.4g band_half=%.4g "
           "R=%.4g (d=%.4g)\n",
           BR2_IRAZU_D_M, Rd, t, band_half, R, 2.0 * R);
    printf("[D3_STRIP_GSETTLE] OUT=%s (pack only; await ParaView confirm)\n",
           OUT_DIR);

    if (prototype_initialize(65536, max_tet, max_sph, 262144) != 0) return 1;
    tet_phys = (int *)malloc(sizeof(int) * (size_t)max_tet);
    if (!tet_phys) {
        prototype_finalize();
        return 1;
    }

    if (mesh_import_gmsh(BR2_IRAZU_MSH_PATH, FEM_SPECIMEN_IDS, 1, tet_phys) ==
        0) {
        mesh_ok = 1;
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
        if (geometry_extract_from_mesh(&gcfg, &gctx) == 0)
            geometry_context_write_report(
                &gctx, OUT_DIR "/report/geometry_context.csv");
    } else {
        fprintf(stderr,
                "[D3_STRIP_GSETTLE] mesh import failed (pack continues)\n");
    }

    memset(&scfg, 0, sizeof(scfg));
    scfg.cx = 0.0;
    scfg.cy = 0.0;
    scfg.Rd = Rd;
    scfg.band_half = band_half;
    scfg.zmin = 0.0;
    scfg.zmax = t;
    scfg.R = R;
    scfg.rho = BR2_MAT_RHO;
    /* Thick slab: phi_area used as 3D solid fraction when t>4R (see packer). */
    scfg.phi_area = 0.58;
    scfg.seed = BR2_IRAZU_PACK_SEED;
    scfg.g = 9.81;
    scfg.kn = 0.0;
    scfg.damp = 0.985;
    scfg.dt = 0.0;
    scfg.max_steps = 12000;
    scfg.ke_tol = 5.0e-4;
    scfg.sep_eps = 1.0e-9;

    if (sphere_generate_strip_gravity_settle(&scfg, &srep) != 0) {
        fprintf(stderr, "[D3_STRIP_GSETTLE] settle pack failed\n");
        free(tet_phys);
        prototype_finalize();
        return 1;
    }

    particle_pack_verify(&pvr, 1.0e-12);
    particle_pack_write_report(&pvr, OUT_DIR "/report/particle_pack.csv");
    pack_ok = (pvr.overlap_pairs == 0) && (sphere_num > 0);
    n_center = count_center_r(Rd, 0.05);

    Z = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    if (!Z) {
        free(tet_phys);
        prototype_finalize();
        return 1;
    }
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
    Dd = BR2_IRAZU_D_M / (2.0 * srep.R_used);
    td = t / (2.0 * srep.R_used);

    if (mesh_ok) {
        if (sphere_find_host_tet() == 0) sphere_classify();
    }

    snprintf(path, sizeof(path), "%s/vtk/Particle_step_000000.vtk", OUT_DIR);
    vtk_ok = (vtk_write_spheres_mesh(path, 6, 8) == 0);
    snprintf(path, sizeof(path), "%s/vtk/Particle_points_000000.vtk", OUT_DIR);
    vtk_write_spheres(path);
    if (mesh_ok) {
        snprintf(path, sizeof(path), "%s/vtk/Mesh_step_000000.vtk", OUT_DIR);
        vtk_write_mesh_region(path, tet_phys, NULL, NULL, NULL);
    }

    fp = fopen(OUT_DIR "/report/pack_metrics.csv", "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "case,BR2_D3_DEM_strip_Irazu51\n");
        fprintf(fp, "packing,strip_gravity_settle\n");
        fprintf(fp, "gravity_axis,-z_thickness\n");
        fprintf(fp, "geometry,Irazu_D51_t26\n");
        fprintf(fp, "Rd,%.16e\n", Rd);
        fprintf(fp, "thickness,%.16e\n", t);
        fprintf(fp, "band_half,%.16e\n", band_half);
        fprintf(fp, "band_frac,%.8e\n", BAND_FRAC);
        fprintf(fp, "sphere_R_target,%.16e\n", R);
        fprintf(fp, "sphere_d_target,%.16e\n", 2.0 * R);
        fprintf(fp, "sphere_R_used,%.16e\n", srep.R_used);
        fprintf(fp, "D_over_d,%.8e\n", Dd);
        fprintf(fp, "t_over_d,%.8e\n", td);
        fprintf(fp, "band_width_over_d,%.8e\n",
                (2.0 * band_half) / (2.0 * srep.R_used));
        fprintf(fp, "n_spheres,%d\n", sphere_num);
        fprintf(fp, "n_center_r_lt_0.05Rd,%d\n", n_center);
        fprintf(fp, "phi_target_input,%.8e\n", scfg.phi_area);
        fprintf(fp, "phi_area,%.8e\n", srep.phi_area);
        fprintf(fp, "phi_solid_3d,%.8e\n", srep.phi_solid_3d);
        fprintf(fp, "porosity_3d,%.8e\n", srep.porosity_3d);
        fprintf(fp, "A_strip,%.8e\n", srep.A_strip);
        fprintf(fp, "settled,%d\n", srep.settled);
        fprintf(fp, "steps_used,%d\n", srep.steps_used);
        fprintf(fp, "ke_final,%.8e\n", srep.ke_final);
        fprintf(fp, "overlap_pairs,%d\n", pvr.overlap_pairs);
        fprintf(fp, "settle_overlap_pairs,%d\n", srep.overlap_pairs);
        fprintf(fp, "min_gap_rel,%.8e\n", srep.min_gap_rel);
        fprintf(fp, "Z_mean,%.8e\n", z_mean);
        fprintf(fp, "Z_min,%d\n", (sphere_num > 0) ? z_min : -1);
        fprintf(fp, "Z_max,%d\n", (sphere_num > 0) ? z_max : -1);
        fprintf(fp, "pack_seed,%u\n", BR2_IRAZU_PACK_SEED);
        fprintf(fp, "mat,%s\n", BR2_MAT_NAME);
        fprintf(fp, "density_judge,VTK_visual_USER_CONFIRM\n");
        fprintf(fp, "vtk_particle,%s\n", vtk_ok ? "WRITTEN" : "FAIL");
        fprintf(fp, "pack_overlap_ok,%s\n", pack_ok ? "PASS" : "FAIL");
        fprintf(fp, "geometry_pass,PENDING_PARAVIEW\n");
        fclose(fp);
    }

    fp = fopen(OUT_DIR "/report/Z_hist.csv", "w");
    if (fp) {
        fprintf(fp, "Z,count\n");
        for (i = 0; i <= Z_HIST_MAX; ++i)
            fprintf(fp, "%d,%d\n", i, hist[i]);
        fclose(fp);
    }

    fp = fopen(OUT_DIR "/report/await_paraview.txt", "w");
    if (fp) {
        fprintf(fp, "STATUS=PENDING_USER_PARAVIEW_CONFIRM\n");
        fprintf(fp, "vtk=%s/vtk/Particle_step_000000.vtk\n", OUT_DIR);
        fprintf(fp, "Do NOT install bonds until user confirms geometry.\n");
        fclose(fp);
    }

    printf("[D3_STRIP_GSETTLE] n=%d overlap=%d Z_mean=%.3f center(r<0.05Rd)=%d\n",
           sphere_num, pvr.overlap_pairs, z_mean, n_center);
    printf("[D3_STRIP_GSETTLE] VTK: %s/vtk/Particle_step_000000.vtk\n", OUT_DIR);
    printf("[D3_STRIP_GSETTLE] geometry PASS requires your ParaView confirm\n");

    free(Z);
    free(tet_phys);
    prototype_finalize();
    return pack_ok ? 0 : 2;
}
