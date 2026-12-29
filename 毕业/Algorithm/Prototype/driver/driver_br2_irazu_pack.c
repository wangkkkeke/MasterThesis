/*
 * Irazu 3D Brazilian — packing probe (random dense, no load, no bonds).
 *
 * Geometry / materials: include/br2_3d_irazu_spec.h
 *   default MAT_IRAZU; build with -DBR2_MAT_GRANITE for granite track
 *   optional -DBR2_IRAZU_SPHERE_R=... to try finer / coarser grains
 *
 * Output: Result/BR2_IRAZU_PACK[_GRANITE]/
 *   vtk/Particle_step_000000.vtk (+ Mesh if FEM setup ok)
 *   report/pack_metrics.csv  (phi, porosity, Z, D/d — soft diagnostics)
 *
 * Density verdict is VTK visual; soft phi floor is reported only.
 * Does not touch Result/BR2_G0_* or BR15 baselines.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "mesh_import.h"
#include "geometry_extractor.h"
#include "sphere_pack_clip.h"
#include "sphere_pack_box_dense.h"
#include "vtk_detail.h"
#include "br2_3d_irazu_spec.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* vtk_write_mesh* pulls fem_tet_stress; packing probe has no FEM stress field. */
int fem_tet_stress(int t, double s[6])
{
    (void)t;
    if (s) {
        s[0] = s[1] = s[2] = s[3] = s[4] = s[5] = 0.0;
    }
    return -1;
}

#if defined(BR2_MAT_GRANITE)
#define OUT_DIR "Result/BR2_IRAZU_PACK_GRANITE"
#else
#define OUT_DIR "Result/BR2_IRAZU_PACK"
#endif

#define GAP_TOL_REL 0.01
#define Z_HIST_MAX  16

static const int FEM_SPECIMEN_IDS[1] = {1};

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
#if defined(BR2_MAT_GRANITE)
    system("if not exist Result\\BR2_IRAZU_PACK_GRANITE mkdir Result\\BR2_IRAZU_PACK_GRANITE");
    system("if not exist Result\\BR2_IRAZU_PACK_GRANITE\\report mkdir Result\\BR2_IRAZU_PACK_GRANITE\\report");
    system("if not exist Result\\BR2_IRAZU_PACK_GRANITE\\vtk mkdir Result\\BR2_IRAZU_PACK_GRANITE\\vtk");
#else
    system("if not exist Result\\BR2_IRAZU_PACK mkdir Result\\BR2_IRAZU_PACK");
    system("if not exist Result\\BR2_IRAZU_PACK\\report mkdir Result\\BR2_IRAZU_PACK\\report");
    system("if not exist Result\\BR2_IRAZU_PACK\\vtk mkdir Result\\BR2_IRAZU_PACK\\vtk");
#endif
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
    BoxDensePackConfig pcfg;
    BoxDensePackReport prep;
    ParticlePackReport pvr;
    double Rd = BR2_IRAZU_R_M;
    double t = BR2_IRAZU_T_M;
    double R = BR2_IRAZU_SPHERE_R;
    double V_disk, V_solid, phi_disk, porosity;
    double z_sum = 0.0, z_mean, d_mean, Dd, td;
    double zs_min = 1e300, zs_max = -1e300;
    double ys_min = 1e300, ys_max = -1e300;
    int *Z = NULL;
    int hist[Z_HIST_MAX + 1];
    int i, z_min = 1 << 30, z_max = 0, n_layers_est;
    int vtk_ok = 0, pack_ok, soft_phi;
    int max_sph, max_tet;
    FILE *fp;
    char path[512];

    ensure_dirs();
    setvbuf(stdout, NULL, _IONBF, 0);
    setvbuf(stderr, NULL, _IONBF, 0);
    printf("[IRAZU_PACK] mat=%s  Rd=%.4g t=%.4g R=%.4g phi_tgt=%.3f\n",
           BR2_MAT_NAME, Rd, t, R, BR2_IRAZU_PHI_TARGET);
    printf("[IRAZU_PACK] OUT=%s\n", OUT_DIR);
    printf("[IRAZU_PACK] P_ana=%.6g N (line-load)\n", (double)BR2_IRAZU_P_ANA);
    printf("[IRAZU_PACK] density judge = VTK; phi soft_min=%.2f (report only)\n",
           BR2_IRAZU_PHI_SOFT_MIN);

    max_sph = 131072;
    max_tet = 262144;
    if (prototype_initialize(65536, max_tet, max_sph, 262144) != 0) return 1;
    tet_phys = (int *)malloc(sizeof(int) * (size_t)max_tet);
    if (!tet_phys) { prototype_finalize(); return 1; }

    if (mesh_import_gmsh(BR2_IRAZU_MSH_PATH, FEM_SPECIMEN_IDS, 1, tet_phys) != 0) {
        fprintf(stderr, "[IRAZU_PACK] mesh import failed: %s\n", BR2_IRAZU_MSH_PATH);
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

    /* 3D box pack over disk AABB, then DELETE clip to cylinder */
    memset(&pcfg, 0, sizeof(pcfg));
    pcfg.xmin = -Rd;
    pcfg.xmax = Rd;
    pcfg.ymin = -Rd;
    pcfg.ymax = Rd;
    pcfg.zmin = 0.0;
    pcfg.zmax = t;
    pcfg.R = R;
    pcfg.rho = BR2_MAT_RHO;
    pcfg.phi_target = BR2_IRAZU_PHI_TARGET;
    pcfg.seed = BR2_IRAZU_PACK_SEED;
    pcfg.sep_eps = 1.0e-9;
    pcfg.R_start_frac = 0.35;
    pcfg.dR_frac = 0.02;
    pcfg.max_stage = 120;
    pcfg.iter_per_stage = 100;
    pcfg.push_frac = 0.52;

    if (sphere_generate_box_random_dense(&pcfg, &prep) != 0) {
        fprintf(stderr, "[IRAZU_PACK] box dense pack failed\n");
        free(tet_phys); prototype_finalize(); return 1;
    }
    printf("[IRAZU_PACK] box: n=%d phi_solid=%.4f porosity=%.4f converged=%d\n",
           prep.n_spheres, prep.phi_solid, prep.porosity, prep.converged);

    if (sphere_clip_to_geometry(&gctx) != 0) {
        fprintf(stderr, "[IRAZU_PACK] disk clip emptied pack\n");
        free(tet_phys); prototype_finalize(); return 1;
    }

    /* also keep centers inside z slab inset by R */
    {
        int w = 0;
        for (i = 0; i < sphere_num; ++i) {
            double z = sphere_z[i];
            if (z < R - 1e-12 || z > t - R + 1e-12) continue;
            if (w != i) {
                sphere_x[w] = sphere_x[i];
                sphere_y[w] = sphere_y[i];
                sphere_z[w] = sphere_z[i];
                sphere_vx[w] = sphere_vx[i];
                sphere_vy[w] = sphere_vy[i];
                sphere_vz[w] = sphere_vz[i];
                sphere_ax[w] = sphere_ax[i];
                sphere_ay[w] = sphere_ay[i];
                sphere_az[w] = sphere_az[i];
                sphere_fx[w] = sphere_fx[i];
                sphere_fy[w] = sphere_fy[i];
                sphere_fz[w] = sphere_fz[i];
                sphere_radius[w] = sphere_radius[i];
                sphere_mass[w] = sphere_mass[i];
                sphere_motion_mode[w] = sphere_motion_mode[i];
                sphere_region[w] = sphere_region[i];
                sphere_hostTet[w] = sphere_hostTet[i];
                sphere_N1[w] = sphere_N1[i];
                sphere_N2[w] = sphere_N2[i];
                sphere_N3[w] = sphere_N3[i];
                sphere_N4[w] = sphere_N4[i];
            }
            w++;
        }
        printf("[IRAZU_PACK] z-slab clip: n %d → %d\n", sphere_num, w);
        sphere_num = w;
    }

    particle_pack_verify(&pvr, 1.0e-12);
    particle_pack_write_report(&pvr, OUT_DIR "/report/particle_pack.csv");

    V_disk = M_PI * Rd * Rd * t;
    V_solid = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        double ri = sphere_radius[i];
        V_solid += (4.0 / 3.0) * M_PI * ri * ri * ri;
        if (sphere_y[i] - ri < ys_min) ys_min = sphere_y[i] - ri;
        if (sphere_y[i] + ri > ys_max) ys_max = sphere_y[i] + ri;
        if (sphere_z[i] - ri < zs_min) zs_min = sphere_z[i] - ri;
        if (sphere_z[i] + ri > zs_max) zs_max = sphere_z[i] + ri;
    }
    phi_disk = (V_disk > 0.0) ? (V_solid / V_disk) : 0.0;
    porosity = 1.0 - phi_disk;
    soft_phi = (phi_disk >= BR2_IRAZU_PHI_SOFT_MIN);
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
    d_mean = 2.0 * R;
    Dd = BR2_IRAZU_D_M / d_mean;
    td = t / d_mean;
    n_layers_est = (int)floor(t / d_mean);

    if (sphere_find_host_tet() == 0)
        sphere_classify();

    snprintf(path, sizeof(path), "%s/vtk/Particle_step_000000.vtk", OUT_DIR);
    vtk_ok = (vtk_write_spheres_mesh(path, 6, 8) == 0);
    snprintf(path, sizeof(path), "%s/vtk/Particle_points_000000.vtk", OUT_DIR);
    vtk_write_spheres(path);
    snprintf(path, sizeof(path), "%s/vtk/Mesh_step_000000.vtk", OUT_DIR);
    if (vtk_write_mesh_region(path, tet_phys, NULL, NULL, NULL) == 0)
        printf("[IRAZU_PACK] wrote Mesh VTK\n");
    else
        printf("[IRAZU_PACK] Mesh VTK skip/fail (Particle still written)\n");

    fp = fopen(OUT_DIR "/report/pack_metrics.csv", "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "mat,%s\n", BR2_MAT_NAME);
        fprintf(fp, "geometry,Irazu_D51_t26\n");
        fprintf(fp, "packing,box_random_dense_then_disk_clip\n");
        fprintf(fp, "Rd,%.16e\n", Rd);
        fprintf(fp, "thickness,%.16e\n", t);
        fprintf(fp, "sphere_R,%.16e\n", R);
        fprintf(fp, "sphere_d,%.16e\n", d_mean);
        fprintf(fp, "D_over_d,%.8e\n", Dd);
        fprintf(fp, "t_over_d,%.8e\n", td);
        fprintf(fp, "n_z_layers_est,%d\n", n_layers_est);
        fprintf(fp, "n_spheres,%d\n", sphere_num);
        fprintf(fp, "n_cap,%d\n", max_sph);
        fprintf(fp, "N_upper_cap,none_soft_only\n");
        fprintf(fp, "phi_target,%.8e\n", BR2_IRAZU_PHI_TARGET);
        fprintf(fp, "phi_box_solid,%.8e\n", prep.phi_solid);
        fprintf(fp, "phi_disk_solid,%.8e\n", phi_disk);
        fprintf(fp, "porosity_disk,%.8e\n", porosity);
        fprintf(fp, "phi_soft_min,%.8e\n", BR2_IRAZU_PHI_SOFT_MIN);
        fprintf(fp, "phi_soft_ok,%d\n", soft_phi ? 1 : 0);
        fprintf(fp, "overlap_pairs,%d\n", pvr.overlap_pairs);
        fprintf(fp, "box_converged,%d\n", prep.converged);
        fprintf(fp, "Z_mean,%.8e\n", z_mean);
        fprintf(fp, "Z_min,%d\n", (sphere_num > 0) ? z_min : -1);
        fprintf(fp, "Z_max,%d\n", (sphere_num > 0) ? z_max : -1);
        fprintf(fp, "ys_min,%.16e\n", ys_min);
        fprintf(fp, "ys_max,%.16e\n", ys_max);
        fprintf(fp, "zs_min,%.16e\n", zs_min);
        fprintf(fp, "zs_max,%.16e\n", zs_max);
        fprintf(fp, "E,%.8e\n", BR2_MAT_E);
        fprintf(fp, "nu,%.8e\n", BR2_MAT_NU);
        fprintf(fp, "rho,%.8e\n", BR2_MAT_RHO);
        fprintf(fp, "ft,%.8e\n", BR2_MAT_FT);
        fprintf(fp, "P_ana,%.8e\n", (double)BR2_IRAZU_P_ANA);
        fprintf(fp, "v_platen,%.8e\n", BR2_IRAZU_V_PLATEN_MPS);
        fprintf(fp, "platen_flat,%.8e\n", BR2_IRAZU_PLATEN_FLAT_M);
        fprintf(fp, "PP_material_bonds,disabled\n");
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

    printf("[IRAZU_PACK] n=%d  phi_disk=%.4f  porosity=%.4f  Z_mean=%.2f\n",
           sphere_num, phi_disk, porosity, z_mean);
    printf("[IRAZU_PACK] D/d=%.1f  t/d=%.1f  layers~%d  soft_phi=%s\n",
           Dd, td, n_layers_est, soft_phi ? "OK" : "LOW");
    printf("[IRAZU_PACK] VTK Particle: %s/%s\n",
           vtk_ok ? "PASS" : "FAIL", "vtk/Particle_step_000000.vtk");
    printf("[IRAZU_PACK] Open VTK in ParaView to judge density; then retune R.\n");

    free(Z);
    free(tet_phys);
    prototype_finalize();
    return (pack_ok && vtk_ok) ? 0 : 1;
}
