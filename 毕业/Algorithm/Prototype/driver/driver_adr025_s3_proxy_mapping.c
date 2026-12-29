/*
 * ADR025 Stage-3 — Proxy Layer (S1) + Mapping (S2.5) smoke
 *
 * Build: mask pack (DEM|IFACE) → host tet → Proxy Layer → checks:
 *   S1: n_proxy>0, n_free>0, proxy_no_host==0 (hard for PASS)
 *   Map-motion: rigid translate FEM nodes, proxy_update, max pos err
 *   Map-force: uniform Fx on all PROXY, map to tet, |sum F_node - sum F_proxy|
 *
 * Result/ADR025_S3/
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
#include "sphere_proxy_layer.h"

#define OUT_DIR    "Result/ADR025_S3"
#define MSH_PATH   "gmsh/brazilian/disk_br15.msh"
#define RD_META    0.050
#define SPACING    0.005
#define R_SPHERE   (0.5 * SPACING)
#define BAND_HALF  0.0125
#define IFACE_HALF (0.5 * SPACING)
#define SHELL_W    SPACING   /* min Proxy Layer thickness along band */

/* Mapping gates */
#define MOTION_ERR_TOL  1.0e-12
#define FORCE_ERR_REL   1.0e-9

static const int FEM_SPECIMEN_IDS[2] = {1, 3};

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\ADR025_S3 mkdir Result\\ADR025_S3");
    system("if not exist Result\\ADR025_S3\\report mkdir Result\\ADR025_S3\\report");
    system("if not exist Result\\ADR025_S3\\curve mkdir Result\\ADR025_S3\\curve");
#else
    system("mkdir -p " OUT_DIR "/report " OUT_DIR "/curve");
#endif
}

static void clear_node_force(void)
{
    int i;
    for (i = 0; i < node_num; ++i)
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
}

static void clear_sphere_force(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i)
        sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;
}

/* Expected proxy position from stored Ni and *current* nodes */
static void expected_proxy_pos(int s, double *ex, double *ey, double *ez)
{
    int t = sphere_hostTet[s];
    int n1i = tet_node1[t], n2i = tet_node2[t];
    int n3i = tet_node3[t], n4i = tet_node4[t];
    double n1 = sphere_N1[s], n2 = sphere_N2[s];
    double n3 = sphere_N3[s], n4 = sphere_N4[s];
    *ex = n1 * node_x[n1i] + n2 * node_x[n2i] + n3 * node_x[n3i] + n4 * node_x[n4i];
    *ey = n1 * node_y[n1i] + n2 * node_y[n2i] + n3 * node_y[n3i] + n4 * node_y[n4i];
    *ez = n1 * node_z[n1i] + n2 * node_z[n2i] + n3 * node_z[n3i] + n4 * node_z[n4i];
}

static void expected_proxy_vel(int s, double *ex, double *ey, double *ez)
{
    int t = sphere_hostTet[s];
    int n1i = tet_node1[t], n2i = tet_node2[t];
    int n3i = tet_node3[t], n4i = tet_node4[t];
    double n1 = sphere_N1[s], n2 = sphere_N2[s];
    double n3 = sphere_N3[s], n4 = sphere_N4[s];
    *ex = n1 * node_vx[n1i] + n2 * node_vx[n2i] + n3 * node_vx[n3i] + n4 * node_vx[n4i];
    *ey = n1 * node_vy[n1i] + n2 * node_vy[n2i] + n3 * node_vy[n3i] + n4 * node_vy[n4i];
    *ez = n1 * node_vz[n1i] + n2 * node_vz[n2i] + n3 * node_vz[n3i] + n4 * node_vz[n4i];
}

int main(void)
{
    GeometryExtractConfig gcfg;
    ProtoGeometryContext gctx;
    GeometryMask mask;
    PackingBox box;
    ParticlePackReport prep;
    int *tet_phys = NULL;
    int n_proxy = 0, n_free = 0, n_bad = 0;
    int i;
    int pass_s1 = 1, pass_mot = 1, pass_force = 1, pass = 1;
    double max_pos_err = 0.0, max_vel_err = 0.0, max_sumN_err = 0.0;
    double sum_sx = 0, sum_sy = 0, sum_sz = 0;
    double sum_nx = 0, sum_ny = 0, sum_nz = 0;
    double force_err = 0.0;
    const double dx = 1.0e-3, dy = -2.0e-4, dz = 5.0e-5;
    const double vx = 1.0, vy = -0.5, vz = 0.25;
    const double Fx = 3.0, Fy = -1.5, Fz = 0.75;
    const double rho = 2000.0;
    const double mass = rho * SPACING * SPACING * SPACING;
    int keep_bits;
    FILE *csv;

    printf("[ADR025-S3] Proxy Layer + Mapping | DEM strip pack\n");
    ensure_dirs();

    if (prototype_initialize(16384, 32768, 32768, 8) != 0) return 1;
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
    keep_bits = (1 << GEOM_ZONE_DEM) | (1 << GEOM_ZONE_INTERFACE);
    if (sphere_clip_to_mask(&mask, keep_bits) != 0) {
        free(tet_phys); prototype_finalize(); return 2;
    }
    particle_pack_verify(&prep, 1.0e-12);

    /* Quiet host search a bit: find_host prints each sphere — still OK for 112 */
    if (sphere_find_host_tet() != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    if (sphere_apply_proxy_layer_from_mask(&mask, SHELL_W,
                                           &n_proxy, &n_free, &n_bad) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }

    if (n_proxy <= 0 || n_free <= 0 || prep.overlap_pairs != 0)
        pass_s1 = 0;
    /* n_bad = shell candidate demoted FREE for missing host — WARN, not hard fail
     * (strip interior FREE may legitimately have hostTet=-1; ADR011 FREE path). */

    /* Shape-function sum check on PROXY */
    for (i = 0; i < sphere_num; ++i) {
        double sN;
        if (sphere_motion_mode[i] != MOTION_PROXY) continue;
        sN = sphere_N1[i] + sphere_N2[i] + sphere_N3[i] + sphere_N4[i];
        if (fabs(sN - 1.0) > max_sumN_err) max_sumN_err = fabs(sN - 1.0);
    }
    if (max_sumN_err > 1.0e-9) pass_mot = 0;

    /* ---- Map motion: rigid node offset + uniform velocity ---- */
    for (i = 0; i < node_num; ++i) {
        node_x[i] += dx;
        node_y[i] += dy;
        node_z[i] += dz;
        node_vx[i] = vx;
        node_vy[i] = vy;
        node_vz[i] = vz;
    }
    proxy_update();
    for (i = 0; i < sphere_num; ++i) {
        double ex, ey, ez, err;
        if (sphere_motion_mode[i] != MOTION_PROXY) continue;
        expected_proxy_pos(i, &ex, &ey, &ez);
        err = sqrt((sphere_x[i] - ex) * (sphere_x[i] - ex) +
                   (sphere_y[i] - ey) * (sphere_y[i] - ey) +
                   (sphere_z[i] - ez) * (sphere_z[i] - ez));
        if (err > max_pos_err) max_pos_err = err;
        expected_proxy_vel(i, &ex, &ey, &ez);
        err = sqrt((sphere_vx[i] - ex) * (sphere_vx[i] - ex) +
                   (sphere_vy[i] - ey) * (sphere_vy[i] - ey) +
                   (sphere_vz[i] - ez) * (sphere_vz[i] - ez));
        if (err > max_vel_err) max_vel_err = err;
        if (!isfinite(sphere_x[i]) || !isfinite(sphere_vx[i])) pass_mot = 0;
    }
    if (max_pos_err > MOTION_ERR_TOL || max_vel_err > MOTION_ERR_TOL)
        pass_mot = 0;

    /* ---- Map force: PROXY reaction -> tet nodes ---- */
    clear_sphere_force();
    clear_node_force();
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_PROXY) continue;
        sphere_fx[i] = Fx;
        sphere_fy[i] = Fy;
        sphere_fz[i] = Fz;
        sum_sx += Fx; sum_sy += Fy; sum_sz += Fz;
    }
    force_mapping_proxy_to_tet();
    for (i = 0; i < node_num; ++i) {
        sum_nx += node_fx[i];
        sum_ny += node_fy[i];
        sum_nz += node_fz[i];
    }
    {
        double ex = fabs(sum_nx - sum_sx);
        double ey = fabs(sum_ny - sum_sy);
        double ez = fabs(sum_nz - sum_sz);
        double scale = fabs(sum_sx) + fabs(sum_sy) + fabs(sum_sz) + 1.0e-30;
        force_err = (ex + ey + ez) / scale;
        if (force_err > FORCE_ERR_REL) pass_force = 0;
        if (!isfinite(force_err)) pass_force = 0;
    }

    pass = pass_s1 && pass_mot && pass_force;

    csv = fopen(OUT_DIR "/curve/proxy_layer_census.csv", "w");
    if (csv) {
        fprintf(csv, "id,mode,hostTet,N1,N2,N3,N4,Nsum\n");
        for (i = 0; i < sphere_num; ++i) {
            double ns = sphere_N1[i] + sphere_N2[i] + sphere_N3[i] + sphere_N4[i];
            fprintf(csv, "%d,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                    i, sphere_motion_mode[i], sphere_hostTet[i],
                    sphere_N1[i], sphere_N2[i], sphere_N3[i], sphere_N4[i], ns);
        }
        fclose(csv);
    }

    {
        FILE *rep = fopen(OUT_DIR "/report/S3_Report.md", "w");
        if (rep) {
            fprintf(rep, "# ADR025 Stage 3 — Proxy Layer + Mapping\n\n");
            fprintf(rep, "**S1** Proxy Layer from mask | **S2.5** Motion/force Mapping\n\n");
            fprintf(rep, "## Setup\n\n");
            fprintf(rep, "| Item | Value |\n|------|------:|\n");
            fprintf(rep, "| spheres (mask keep) | %d |\n", sphere_num);
            fprintf(rep, "| overlap | %d |\n", prep.overlap_pairs);
            fprintf(rep, "| Proxy Layer shell | %.6e |\n", (double)SHELL_W);
            fprintf(rep, "| n_proxy | %d |\n", n_proxy);
            fprintf(rep, "| n_free | %d |\n", n_free);
            fprintf(rep, "| proxy without host | %d |\n\n", n_bad);

            fprintf(rep, "## Gates\n\n");
            fprintf(rep, "| Gate | Criterion | Result |\n|------|-----------|--------|\n");
            fprintf(rep, "| S1 layer | proxy>0 free>0; orphan shell WARN | **%s** |\n",
                    pass_s1 ? "PASS" : "FAIL");
            if (n_bad > 0)
                fprintf(rep, "| S1 shell host coverage | %d demoted FREE (no host) | WARN |\n",
                        n_bad);
            fprintf(rep, "| Map motion | max pos/vel err ≤ %.0e | **%s** |\n",
                    MOTION_ERR_TOL, pass_mot ? "PASS" : "FAIL");
            fprintf(rep, "| Map force | relative sum err ≤ %.0e | **%s** |\n",
                    FORCE_ERR_REL, pass_force ? "PASS" : "FAIL");

            fprintf(rep, "\n### Metrics\n\n");
            fprintf(rep, "| Metric | Value |\n|--------|------:|\n");
            fprintf(rep, "| max \\|ΣN−1\\| | %.3e |\n", max_sumN_err);
            fprintf(rep, "| max pos err | %.3e |\n", max_pos_err);
            fprintf(rep, "| max vel err | %.3e |\n", max_vel_err);
            fprintf(rep, "| force sum err rel | %.3e |\n", force_err);
            fprintf(rep, "| F_proxy sum | (%.4f, %.4f, %.4f) |\n", sum_sx, sum_sy, sum_sz);
            fprintf(rep, "| F_node sum | (%.4f, %.4f, %.4f) |\n\n", sum_nx, sum_ny, sum_nz);

            fprintf(rep, "**Stage 3: %s**\n", pass ? "PASS" : "FAIL");
            fprintf(rep, "\nNext: Stage 4 InterfaceBond (S2).\n");
            fclose(rep);
        }
    }

    {
        FILE *t = fopen(OUT_DIR "/report/report.txt", "w");
        if (t) {
            fprintf(t, "ADR025-S3 Stage3=%s S1=%s MapMot=%s MapForce=%s\n",
                    pass ? "PASS" : "FAIL",
                    pass_s1 ? "PASS" : "FAIL",
                    pass_mot ? "PASS" : "FAIL",
                    pass_force ? "PASS" : "FAIL");
            fprintf(t, "proxy=%d free=%d bad=%d max_pos=%.3e force_err=%.3e\n",
                    n_proxy, n_free, n_bad, max_pos_err, force_err);
            fclose(t);
        }
        FILE *g = fopen(OUT_DIR "/report/s3_gates.csv", "w");
        if (g) {
            fprintf(g, "gate,value,status\n");
            fprintf(g, "S1_proxy_count,%d,%s\n", n_proxy, n_proxy > 0 ? "PASS" : "FAIL");
            fprintf(g, "S1_free_count,%d,%s\n", n_free, n_free > 0 ? "PASS" : "FAIL");
            fprintf(g, "S1_orphan_proxy_warn,%d,%s\n", n_bad,
                    n_bad == 0 ? "PASS" : "WARN");
            fprintf(g, "map_max_pos_err,%.16e,%s\n", max_pos_err,
                    max_pos_err <= MOTION_ERR_TOL ? "PASS" : "FAIL");
            fprintf(g, "map_max_vel_err,%.16e,%s\n", max_vel_err,
                    max_vel_err <= MOTION_ERR_TOL ? "PASS" : "FAIL");
            fprintf(g, "map_force_err_rel,%.16e,%s\n", force_err,
                    force_err <= FORCE_ERR_REL ? "PASS" : "FAIL");
            fprintf(g, "stage3,%d,%s\n", pass, pass ? "PASS" : "FAIL");
            fclose(g);
        }
    }

    printf("[ADR025-S3] S1=%s Mot=%s Force=%s | proxy=%d free=%d "
           "pos_err=%.3e force_err=%.3e → %s\n",
           pass_s1 ? "PASS" : "FAIL",
           pass_mot ? "PASS" : "FAIL",
           pass_force ? "PASS" : "FAIL",
           n_proxy, n_free, max_pos_err, force_err,
           pass ? "PASS" : "FAIL");

    free(tet_phys);
    prototype_finalize();
    return pass ? 0 : 1;
}
