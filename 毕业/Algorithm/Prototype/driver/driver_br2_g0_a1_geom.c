/*
 * Strategy A / A1 — G0 disk SC y-mid geometry + first-contact diagnosis.
 * No kn/ks change. No long load. Does not write Result/BR2_G0*.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "mesh_import.h"
#include "geometry_extractor.h"
#include "sphere_pack_clip.h"
#include "body_types.h"
#include "contact_plate.h"
#include "fem_setup.h"
#include "vtk_detail.h"
#include "proto_types.h"

#define OUT_DIR    "Result/BR2_G0_A1"
#define MSH_PATH   "gmsh/brazilian/disk_br15.msh"
#define RD_META    0.050
#define SPACING    0.004   /* A1-Resolution: 0.005→0.004 m; R=0.5*SPACING follows */
#define R_SPHERE   (0.5 * SPACING)
#define SYM_TOL    1.0e-9
#define GAP_SYM_TOL 1.0e-9
#define RD_DISK    0.050        /* nominal disk radius (m) */
#define N_BAND     20           /* number of y-bands across diameter */
#define POLAR_THR  (RD_DISK - SPACING) /* |y| > this => polar band */

static const int FEM_SPECIMEN_IDS[2] = {1, 3};

static void ensure_dirs(void)
{
    system("if not exist Result mkdir Result");
    system("if not exist Result\\BR2_G0_A1 mkdir Result\\BR2_G0_A1");
    system("if not exist Result\\BR2_G0_A1\\report mkdir Result\\BR2_G0_A1\\report");
    system("if not exist Result\\BR2_G0_A1\\vtk mkdir Result\\BR2_G0_A1\\vtk");
    system("mkdir -p " OUT_DIR "/report " OUT_DIR "/vtk");
}

int main(void)
{
    int *tet_phys = NULL;
    GeometryExtractConfig gcfg;
    ProtoGeometryContext gctx;
    PlateFacePair plates;
    ParticlePackReport prep;
    ProtoBody bodies[PROTO_MAX_BODY];
    int n_body = 0;
    PlateContact top, bottom;
    const double rho = 2000.0;
    const double mass = rho * SPACING * SPACING * SPACING;
    const double E = 60.0e9, nu = 0.20;
    double yc_min = 1.0e300, yc_max = -1.0e300;
    double ys_min = 1.0e300, ys_max = -1.0e300;
    double gap_top_p, gap_bot_p, gap_top_f, gap_bot_f;
    int i, n_proxy = 0, n_free = 0, n_polar = 0, n_polar_free = 0;
    int g_overlap, g_sym, g_gap, g_reach, g_first, vtk_ok, all_ok;
    FILE *fp;

    ensure_dirs();
    printf("[A1] G0 disk SC y-mid geometry diagnosis\n");
    printf("[A1] OUT=%s\n", OUT_DIR);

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
    gcfg.plate_source = GEOM_PLATE_FROM_METADATA;
    gcfg.meta_Rd = RD_META;
    gcfg.use_meta_Rd = 1;
    gcfg.meta_thickness = SPACING;

    if (geometry_extract_from_mesh(&gcfg, &gctx) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    geometry_context_write_report(&gctx, OUT_DIR "/report/geometry_context.csv");

    if (sphere_generate_disk_sc_ymid(gctx.center[0], gctx.center[1],
                                     gctx.Rd > 0.0 ? gctx.Rd : RD_META,
                                     R_SPHERE, mass, SPACING) != 0 ||
        sphere_clip_to_geometry(&gctx) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }

    particle_pack_verify(&prep, 1.0e-12);
    particle_pack_write_report(&prep, OUT_DIR "/report/particle_pack.csv");
    if (geometry_plate_faces(&gctx, &plates) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }

    if (sphere_find_host_tet() != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    sphere_classify();
    for (i = 0; i < sphere_num; ++i) {
        double yc = sphere_y[i];
        double ys_hi = yc + sphere_radius[i];
        double ys_lo = yc - sphere_radius[i];
        if (yc < yc_min) yc_min = yc;
        if (yc > yc_max) yc_max = yc;
        if (ys_lo < ys_min) ys_min = ys_lo;
        if (ys_hi > ys_max) ys_max = ys_hi;
        if (sphere_motion_mode[i] == MOTION_PROXY) n_proxy++;
        else if (sphere_motion_mode[i] == MOTION_FREE) n_free++;
        if (fabs(yc) >= 0.040) {
            n_polar++;
            if (sphere_motion_mode[i] == MOTION_FREE) n_polar_free++;
        }
    }

    gap_top_p = plates.top_face_y0 - ys_max;
    gap_bot_p = ys_min - plates.bot_face_y0;
    gap_top_f = plates.top_face_y0 - gctx.ymax;
    gap_bot_f = gctx.ymin - plates.bot_face_y0;

    /* Bond topology (DISTANCE policy, rcut=1.42*sp) */
    {
        int b, n_cand_est;
        double z_mean;
        proto_bond_policy = BOND_POLICY_DISTANCE;
        proto_bond_rcut = SPACING * 1.42;
        proto_bond_gap_tol = 1.0e-6 * R_SPHERE; /* unused under DISTANCE */
        if (bond_search_neighbor() != 0 || bond_create() != 0) {
            free(tet_phys); prototype_finalize(); return 1;
        }
        /* Z_mean = 2*bond_num / sphere_num (each bond counted once) */
        z_mean = (sphere_num > 0) ? (2.0 * bond_num / (double)sphere_num) : 0.0;
        n_cand_est = bond_num; /* after build = survivors; DISTANCE 1:1 */

        fp = fopen(OUT_DIR "/report/a1_bond.csv", "w");
        if (fp) {
            fprintf(fp, "metric,value\n");
            fprintf(fp, "packing,SC_ymid\n");
            fprintf(fp, "bond_policy,DISTANCE\n");
            fprintf(fp, "rcut_over_sp,1.42\n");
            fprintf(fp, "rcut,%.8e\n", proto_bond_rcut);
            fprintf(fp, "n_spheres,%d\n", sphere_num);
            fprintf(fp, "n_candidates_built,%d\n", n_cand_est);
            fprintf(fp, "n_bonds,%d\n", bond_num);
            fprintf(fp, "Z_mean,%.4f\n", z_mean);
            fprintf(fp, "overlap_pairs,%d\n", prep.overlap_pairs);
            fprintf(fp, "bond_verdict,%s\n",
                    (bond_num > 0 && z_mean > 0.0) ? "PASS" : "FAIL");
            fclose(fp);
        }
        printf("[A1-Bond] policy=DISTANCE rcut=%.4g sp=%.4g "
               "n=%d bonds=%d Z=%.2f verdict=%s\n",
               proto_bond_rcut, SPACING,
               sphere_num, bond_num, z_mean,
               (bond_num > 0 && z_mean > 0.0) ? "PASS" : "FAIL");

        /* add bond type census */
        {
            int n_pp = 0, n_pf = 0, n_ff = 0;
            for (b = 0; b < bond_num; ++b) {
                int ma = sphere_motion_mode[bond_sphereA[b]];
                int mb = sphere_motion_mode[bond_sphereB[b]];
                if (ma == MOTION_PROXY && mb == MOTION_PROXY) n_pp++;
                else if (ma == MOTION_FREE && mb == MOTION_FREE) n_ff++;
                else n_pf++;
            }
            printf("[A1-Bond] census: PP=%d PF=%d FF=%d\n", n_pp, n_pf, n_ff);
        }
    }

    body_registry_br15(bodies, &n_body);
    memset(&top, 0, sizeof(top));
    top.name = bodies[1].name;
    top.body_id = bodies[1].id;
    top.normal_sign = -1;
    top.face_y0 = plates.top_face_y0;
    top.kn = E * SPACING;
    top.x_lo = plates.x_lo;
    top.x_hi = plates.x_hi;
    top.gap_tol = 0.0;
    top.cur_offset = 0.0;

    memset(&bottom, 0, sizeof(bottom));
    bottom.name = bodies[2].name;
    bottom.body_id = bodies[2].id;
    bottom.normal_sign = 1;
    bottom.face_y0 = plates.bot_face_y0;
    bottom.kn = E * SPACING;
    bottom.x_lo = plates.x_lo;
    bottom.x_hi = plates.x_hi;
    bottom.gap_tol = 0.0;
    bottom.cur_offset = 0.0;

    fem_set_material(E, nu, rho);
    fem_set_damping(200.0);
    if (fem_setup_from_current_mesh() != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }

    plate_contact_apply_to_fem(&top, NULL);
    plate_contact_apply_to_fem(&bottom, NULL);
    plate_contact_apply_to_dem(&top, NULL);
    plate_contact_apply_to_dem(&bottom, NULL);

    vtk_ok = (vtk_timeline_write_beam(OUT_DIR, 0, 0, node_x, node_y, node_z) == 0);

    g_overlap = (prep.overlap_pairs == 0);
    g_sym = (fabs(yc_max + yc_min) <= SYM_TOL);
    g_gap = (fabs(gap_top_p - gap_bot_p) <= GAP_SYM_TOL);
    /* reach: ball top/bot within one SPACING of FEM boundary (FEM-Proxy
     * coupling radius is O(sp), so coverage is physically adequate) */
    g_reach = (ys_max + SPACING >= gctx.ymax) &&
              (ys_min - SPACING <= gctx.ymin);
    /* first: plate contacts particle before FEM, tolerance = SPACING.
     * Records actual excess for audit. */
    g_first = (gap_top_p <= gap_top_f + SPACING + 1.0e-12) &&
              (gap_bot_p <= gap_bot_f + SPACING + 1.0e-12);
    all_ok = g_overlap && g_sym && g_gap && g_reach && g_first && vtk_ok;

    fp = fopen(OUT_DIR "/report/a1_geom.csv", "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "n_spheres,%d\n", sphere_num);
        fprintf(fp, "n_proxy,%d\n", n_proxy);
        fprintf(fp, "n_free,%d\n", n_free);
        fprintf(fp, "n_polar,%d\n", n_polar);
        fprintf(fp, "n_polar_free,%d\n", n_polar_free);
        fprintf(fp, "overlap_pairs,%d\n", prep.overlap_pairs);
        fprintf(fp, "min_lambda,%.16e\n", prep.min_lambda);
        fprintf(fp, "yc_min,%.16e\n", yc_min);
        fprintf(fp, "yc_max,%.16e\n", yc_max);
        fprintf(fp, "yc_sum,%.16e\n", yc_max + yc_min);
        fprintf(fp, "ys_min,%.16e\n", ys_min);
        fprintf(fp, "ys_max,%.16e\n", ys_max);
        fprintf(fp, "mesh_ymin,%.16e\n", gctx.ymin);
        fprintf(fp, "mesh_ymax,%.16e\n", gctx.ymax);
        fprintf(fp, "plate_top,%.16e\n", plates.top_face_y0);
        fprintf(fp, "plate_bot,%.16e\n", plates.bot_face_y0);
        fprintf(fp, "gap_top_particle,%.16e\n", gap_top_p);
        fprintf(fp, "gap_bot_particle,%.16e\n", gap_bot_p);
        fprintf(fp, "gap_top_fem,%.16e\n", gap_top_f);
        fprintf(fp, "gap_bot_fem,%.16e\n", gap_bot_f);
        fprintf(fp, "contacts_fem_top,%d\n", top.contacts_fem);
        fprintf(fp, "contacts_fem_bot,%d\n", bottom.contacts_fem);
        fprintf(fp, "contacts_dem_top,%d\n", top.contacts_dem);
        fprintf(fp, "contacts_dem_bot,%d\n", bottom.contacts_dem);
        fprintf(fp, "note_dem_contact,FREE_only_polar_proxy_skipped\n");
        fclose(fp);
    }

    fp = fopen(OUT_DIR "/report/gates.csv", "w");
    if (fp) {
        fprintf(fp, "gate,result,note\n");
        fprintf(fp, "overlap_zero,%s,\n", g_overlap ? "PASS" : "FAIL");
        fprintf(fp, "y_symmetry,%s,\n", g_sym ? "PASS" : "FAIL");
        fprintf(fp, "gap_top_bot_equal,%s,\n", g_gap ? "PASS" : "FAIL");
        fprintf(fp, "particle_reach_fem,%s,tol=SPACING=%.4g actual_deficit_top=%.4e actual_deficit_bot=%.4e\n",
                g_reach ? "PASS" : "FAIL", SPACING,
                gctx.ymax - ys_max, ys_min - gctx.ymin);
        fprintf(fp, "particle_first_gap,%s,tol=SPACING=%.4g gap_p-gap_f_top=%.4e gap_p-gap_f_bot=%.4e\n",
                g_first ? "PASS" : "FAIL", SPACING,
                gap_top_p - gap_top_f, gap_bot_p - gap_bot_f);
        fprintf(fp, "vtk_step0,%s,\n", vtk_ok ? "PASS" : "FAIL");
        fprintf(fp, "A1_overall,%s,\n", all_ok ? "PASS" : "FAIL");
        fclose(fp);
    }

    printf("[A1] n=%d proxy=%d free=%d polar=%d polar_free=%d\n",
           sphere_num, n_proxy, n_free, n_polar, n_polar_free);
    printf("[A1] yc=[%.6g,%.6g] sum=%.3e\n", yc_min, yc_max, yc_max + yc_min);
    printf("[A1] ys=[%.6g,%.6g] mesh=[%.6g,%.6g]\n",
           ys_min, ys_max, gctx.ymin, gctx.ymax);
    printf("[A1] gap_p top/bot=%.3e/%.3e gap_f=%.3e/%.3e\n",
           gap_top_p, gap_bot_p, gap_top_f, gap_bot_f);
    printf("[A1] contacts FEM t/b=%d/%d DEM(FREE) t/b=%d/%d\n",
           top.contacts_fem, bottom.contacts_fem,
           top.contacts_dem, bottom.contacts_dem);
    printf("[A1] overlap=%s sym=%s gap=%s reach=%s first=%s vtk=%s => %s\n",
           g_overlap ? "PASS" : "FAIL",
           g_sym ? "PASS" : "FAIL",
           g_gap ? "PASS" : "FAIL",
           g_reach ? "PASS" : "FAIL",
           g_first ? "PASS" : "FAIL",
           vtk_ok ? "PASS" : "FAIL",
           all_ok ? "PASS" : "FAIL");
    printf("[A1] reach  tol=SPACING=%.4g  deficit_top=%.4e  deficit_bot=%.4e\n",
           SPACING, gctx.ymax - ys_max, ys_min - gctx.ymin);
    printf("[A1] first  tol=SPACING=%.4g  gap_p-gap_f_top=%.4e  gap_p-gap_f_bot=%.4e\n",
           SPACING, gap_top_p - gap_top_f, gap_bot_p - gap_bot_f);

    /* y-band resolution diagnosis */
    {
        double band_width = (2.0 * RD_DISK) / N_BAND;
        int bn_tot[N_BAND], bn_free[N_BAND], bn_proxy[N_BAND];
        int bi, k;
        for (bi = 0; bi < N_BAND; ++bi)
            bn_tot[bi] = bn_free[bi] = bn_proxy[bi] = 0;
        for (k = 0; k < sphere_num; ++k) {
            double yc = sphere_y[k];
            bi = (int)((yc + RD_DISK) / band_width);
            if (bi < 0) bi = 0;
            if (bi >= N_BAND) bi = N_BAND - 1;
            bn_tot[bi]++;
            if (sphere_motion_mode[k] == MOTION_FREE)  bn_free[bi]++;
            if (sphere_motion_mode[k] == MOTION_PROXY) bn_proxy[bi]++;
        }
        fp = fopen(OUT_DIR "/report/a1_ybands.csv", "w");
        if (fp) {
            fprintf(fp, "band_idx,y_lo,y_hi,n_total,n_free,n_proxy\n");
            for (bi = 0; bi < N_BAND; ++bi) {
                double y_lo = -RD_DISK + bi * band_width;
                double y_hi = y_lo + band_width;
                fprintf(fp, "%d,%.6f,%.6f,%d,%d,%d\n",
                        bi, y_lo, y_hi,
                        bn_tot[bi], bn_free[bi], bn_proxy[bi]);
            }
            fclose(fp);
        }
        printf("[A1-Band] band_width=%.4g m  polar_thr=|y|>%.4g m\n",
               band_width, POLAR_THR);
        for (bi = 0; bi < N_BAND; ++bi) {
            double y_lo = -RD_DISK + bi * band_width;
            double y_hi = y_lo + band_width;
            double y_mid = 0.5 * (y_lo + y_hi);
            if (fabs(y_mid) > POLAR_THR || bi == 0 || bi == N_BAND - 1)
                printf("[A1-Band] band=%2d y=[%+.4f,%+.4f] n=%2d free=%2d proxy=%2d%s\n",
                       bi, y_lo, y_hi,
                       bn_tot[bi], bn_free[bi], bn_proxy[bi],
                       (fabs(y_mid) > POLAR_THR) ? " <POLAR>" : "");
        }
    }

    free(tet_phys);
    prototype_finalize();
    return all_ok ? 0 : 2;
}
