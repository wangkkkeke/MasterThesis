/*
 * Irazu 3D Brazilian — Strategy A identity + A2 InterfaceBond/Mapping smoke.
 *
 * Pack: gravity settle (d from br2_3d_irazu_spec.h, default 1.5 mm)
 * Mask: vertical DEM strip half_width = 0.25*Rd, iface = 2*R
 * Identity: FAR+iface+DEM-rim = PROXY; DEM core = FREE; PP material bonds off
 * Gates: identity census, Map-motion, Map-force, IB1–IB4 (IB5 skipped)
 *
 * OUT: Result/BR2_IRAZU_A2_STRIP/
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

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define OUT_DIR "Result/BR2_IRAZU_A2_STRIP"
#define BAND_FRAC 0.25
#define MOTION_ERR_TOL 1.0e-9
#define FORCE_ERR_REL  1.0e-6
#define STRETCH_U      1.0e-5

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
    system("if not exist Result\\BR2_IRAZU_A2_STRIP mkdir Result\\BR2_IRAZU_A2_STRIP");
    system("if not exist Result\\BR2_IRAZU_A2_STRIP\\report mkdir Result\\BR2_IRAZU_A2_STRIP\\report");
    system("if not exist Result\\BR2_IRAZU_A2_STRIP\\vtk mkdir Result\\BR2_IRAZU_A2_STRIP\\vtk");
#else
    system("mkdir -p " OUT_DIR "/report " OUT_DIR "/vtk");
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

static int verify_iface_topology(int *n_bad)
{
    int b, bad = 0;
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        if (sphere_motion_mode[a] != MOTION_PROXY ||
            sphere_motion_mode[c] != MOTION_FREE)
            bad++;
    }
    if (n_bad) *n_bad = bad;
    return bad == 0;
}

static void set_all_bond_kn(double kn)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        bond_kn[b] = kn;
        bond_ks[b] = 0.0;
        bond_ft[b] = 0.0;
    }
}

static void shift_free(double duy)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] == MOTION_FREE)
            sphere_y[i] += duy;
    }
}

static double max_abs_fn(void)
{
    int b;
    double m = 0.0;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        if (fabs(bond_fn[b]) > m) m = fabs(bond_fn[b]);
    }
    return m;
}

int main(void)
{
    int *tet_phys = NULL;
    GeometryExtractConfig gcfg;
    ProtoGeometryContext gctx;
    GeometryMask mask;
    CylGSettleConfig scfg;
    CylGSettleReport srep;
    double Rd = BR2_IRAZU_R_M, t = BR2_IRAZU_T_M, R = BR2_IRAZU_SPHERE_R;
    double band_half, iface_half, shell_w, kn;
    double max_pos_err = 0.0, force_err = 0.0;
    double sum_sx = 0, sum_sy = 0, sum_sz = 0;
    double sum_nx = 0, sum_ny = 0, sum_nz = 0;
    double spx, spy, spz, sfx, sfy, sfz, react;
    double max_fn0 = 0.0;
    int n_proxy = 0, n_free = 0, n_orphan = 0, n_topo_bad = 0;
    int n_pp = 0, n_pf = 0, n_ff = 0, i, b;
    int pass_id = 1, pass_mot = 1, pass_mapf = 1;
    int pass_ib1 = 1, pass_ib2 = 1, pass_ib3 = 1, pass_ib4 = 1, pass_all;
    int max_sph = 131072, max_tet = 262144, max_bond = 1048576;
    FILE *fp;
    char path[512];

    ensure_dirs();
    setvbuf(stdout, NULL, _IONBF, 0);
    printf("[IRAZU_A2] Strategy A strip + InterfaceBond/Mapping\n");
    printf("[IRAZU_A2] mat=%s R=%.4g band=%.2f*Rd\n", BR2_MAT_NAME, R, BAND_FRAC);

    if (prototype_initialize(65536, max_tet, max_sph, max_bond) != 0) return 1;
    tet_phys = (int *)malloc(sizeof(int) * (size_t)max_tet);
    if (!tet_phys) { prototype_finalize(); return 1; }

    if (mesh_import_gmsh(BR2_IRAZU_MSH_PATH, FEM_SPECIMEN_IDS, 1, tet_phys) != 0) {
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

    memset(&scfg, 0, sizeof(scfg));
    scfg.cx = 0.0; scfg.cy = 0.0;
    scfg.Rd = Rd; scfg.zmin = 0.0; scfg.zmax = t;
    scfg.R = R; scfg.rho = BR2_MAT_RHO;
    scfg.phi_target = 0.58;
    scfg.seed = BR2_IRAZU_PACK_SEED + 17u;
    scfg.g = 9.81; scfg.damp = 0.985;
    scfg.max_steps = 10000; scfg.ke_tol = 5.0e-4;
    if (sphere_generate_disk_gravity_settle(&scfg, &srep) != 0) {
        fprintf(stderr, "[IRAZU_A2] settle failed\n");
        free(tet_phys); prototype_finalize(); return 1;
    }

    band_half = BAND_FRAC * Rd;
    iface_half = 2.0 * R;
    shell_w = 2.0 * R;
    if (geometry_mask_brazilian_strip(&gctx, band_half, iface_half, &mask) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    geometry_mask_write_report(&mask,
                               NULL,
                               OUT_DIR "/report/mask_params.csv",
                               OUT_DIR "/report/mask_sample.csv",
                               41, 41);

    if (sphere_find_host_tet() != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    sphere_classify();
    if (sphere_apply_strategy_a_from_mask(&mask, shell_w,
                                          &n_proxy, &n_free, &n_orphan) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    if (n_proxy <= 0 || n_free <= 0 || n_orphan > 0) pass_id = 0;

    /* --- Mapping smoke (rigid FEM translate) --- */
    {
        const double dx = 1.0e-4, dy = -5.0e-5, dz = 2.0e-5;
        for (i = 0; i < node_num; ++i) {
            node_x[i] += dx; node_y[i] += dy; node_z[i] += dz;
        }
        proxy_update();
        for (i = 0; i < sphere_num; ++i) {
            double ex, ey, ez, err;
            if (sphere_motion_mode[i] != MOTION_PROXY) continue;
            if (sphere_hostTet[i] < 0) continue;
            expected_proxy_pos(i, &ex, &ey, &ez);
            err = fabs(sphere_x[i] - ex) + fabs(sphere_y[i] - ey) +
                  fabs(sphere_z[i] - ez);
            if (err > max_pos_err) max_pos_err = err;
        }
        if (max_pos_err > MOTION_ERR_TOL) pass_mot = 0;
        /* restore nodes */
        for (i = 0; i < node_num; ++i) {
            node_x[i] -= dx; node_y[i] -= dy; node_z[i] -= dz;
        }
        proxy_update();
    }

    /* --- Force map smoke --- */
    clear_sphere_force();
    clear_node_force();
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_PROXY) continue;
        sphere_fx[i] = 1.0;
        sphere_fy[i] = -0.5;
        sphere_fz[i] = 0.25;
        sum_sx += sphere_fx[i];
        sum_sy += sphere_fy[i];
        sum_sz += sphere_fz[i];
    }
    force_mapping_proxy_to_tet();
    for (i = 0; i < node_num; ++i) {
        sum_nx += node_fx[i];
        sum_ny += node_fy[i];
        sum_nz += node_fz[i];
    }
    {
        double denom = fabs(sum_sx) + fabs(sum_sy) + fabs(sum_sz) + 1e-30;
        force_err = (fabs(sum_nx - sum_sx) + fabs(sum_ny - sum_sy) +
                     fabs(sum_nz - sum_sz)) / denom;
    }
    if (force_err > FORCE_ERR_REL) pass_mapf = 0;

    /* --- InterfaceBond only (no PP material bonds) --- */
    proto_sphere_radius = R;
    proto_bond_rcut = 2.2 * R;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 0.05 * R;
    bond_num = 0;
    if (bond_search_interface() != 0 || bond_create() != 0) {
        fprintf(stderr, "[IRAZU_A2] InterfaceBond build failed\n");
        free(tet_phys); prototype_finalize(); return 1;
    }
    kn = BR2_MAT_E * (2.0 * R);
    set_all_bond_kn(kn);

    if (bond_num <= 0 || !verify_iface_topology(&n_topo_bad))
        pass_ib1 = 0;

    clear_sphere_force();
    bond_compute_force();
    max_fn0 = max_abs_fn();
    if (max_fn0 > 1.0e-5 * (kn * R + 1e-30))
        pass_ib2 = 0;

    shift_free(STRETCH_U);
    clear_sphere_force();
    bond_compute_force();
    spx = spy = spz = sfx = sfy = sfz = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] == MOTION_PROXY) {
            spx += sphere_fx[i]; spy += sphere_fy[i]; spz += sphere_fz[i];
        } else if (sphere_motion_mode[i] == MOTION_FREE) {
            sfx += sphere_fx[i]; sfy += sphere_fy[i]; sfz += sphere_fz[i];
        }
    }
    react = fabs(spx + sfx) + fabs(spy + sfy) + fabs(spz + sfz);
    {
        double scale = fabs(spx) + fabs(spy) + fabs(spz) + 1e-30;
        if (react / scale > 1.0e-6) pass_ib3 = 0;
    }

    clear_node_force();
    force_mapping_proxy_to_tet();
    sum_nx = sum_ny = sum_nz = 0.0;
    for (i = 0; i < node_num; ++i) {
        sum_nx += node_fx[i]; sum_ny += node_fy[i]; sum_nz += node_fz[i];
    }
    {
        double scale = fabs(spx) + fabs(spy) + fabs(spz) + 1e-30;
        double err = (fabs(sum_nx - spx) + fabs(sum_ny - spy) +
                      fabs(sum_nz - spz)) / scale;
        if (err > FORCE_ERR_REL) pass_ib4 = 0;
    }

    for (b = 0; b < bond_num; ++b) {
        int ma = sphere_motion_mode[bond_sphereA[b]];
        int mb = sphere_motion_mode[bond_sphereB[b]];
        if (ma == MOTION_PROXY && mb == MOTION_PROXY) n_pp++;
        else if (ma == MOTION_FREE && mb == MOTION_FREE) n_ff++;
        else n_pf++;
    }

    /* VTK: points + mode (Glyph); mesh spheres optional heavy — use points */
    snprintf(path, sizeof(path), "%s/vtk/Particle_step_000000.vtk", OUT_DIR);
    vtk_write_spheres(path);
    snprintf(path, sizeof(path), "%s/vtk/Mesh_step_000000.vtk", OUT_DIR);
    vtk_write_mesh_region(path, tet_phys, NULL, NULL, NULL);

    pass_all = pass_id && pass_mot && pass_mapf &&
               pass_ib1 && pass_ib2 && pass_ib3 && pass_ib4;

    fp = fopen(OUT_DIR "/report/a2_gates.csv", "w");
    if (fp) {
        fprintf(fp, "gate,result,note\n");
        fprintf(fp, "identity_proxy_free,%s,proxy=%d free=%d orphan=%d\n",
                pass_id ? "PASS" : "FAIL", n_proxy, n_free, n_orphan);
        fprintf(fp, "map_motion,%s,max_pos_err=%.3e\n",
                pass_mot ? "PASS" : "FAIL", max_pos_err);
        fprintf(fp, "map_force,%s,rel_err=%.3e\n",
                pass_mapf ? "PASS" : "FAIL", force_err);
        fprintf(fp, "IB1_topology,%s,n_iface=%d bad=%d\n",
                pass_ib1 ? "PASS" : "FAIL", bond_num, n_topo_bad);
        fprintf(fp, "IB2_rest,%s,max|Fn|=%.3e\n",
                pass_ib2 ? "PASS" : "FAIL", max_fn0);
        fprintf(fp, "IB3_action_reaction,%s,react=%.3e\n",
                pass_ib3 ? "PASS" : "FAIL", react);
        fprintf(fp, "IB4_force_to_FEM,%s,\n",
                pass_ib4 ? "PASS" : "FAIL");
        fprintf(fp, "PP_material_bonds,%s,count=%d (must be 0)\n",
                (n_pp == 0) ? "PASS" : "FAIL", n_pp);
        fprintf(fp, "OVERALL,%s,\n", pass_all ? "PASS" : "FAIL");
        fclose(fp);
    }

    fp = fopen(OUT_DIR "/report/a2_census.csv", "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "mat,%s\n", BR2_MAT_NAME);
        fprintf(fp, "packing,gravity_settle\n");
        fprintf(fp, "sphere_R,%.8e\n", R);
        fprintf(fp, "n_spheres,%d\n", sphere_num);
        fprintf(fp, "n_proxy,%d\n", n_proxy);
        fprintf(fp, "n_free,%d\n", n_free);
        fprintf(fp, "band_half,%.8e\n", band_half);
        fprintf(fp, "iface_half,%.8e\n", iface_half);
        fprintf(fp, "shell_w,%.8e\n", shell_w);
        fprintf(fp, "n_iface_bonds,%d\n", bond_num);
        fprintf(fp, "census_PP,%d\n", n_pp);
        fprintf(fp, "census_PF,%d\n", n_pf);
        fprintf(fp, "census_FF,%d\n", n_ff);
        fprintf(fp, "phi_pack,%.8e\n", srep.phi_solid);
        fclose(fp);
    }

    printf("[IRAZU_A2] proxy=%d free=%d iface_bonds=%d PP=%d PF=%d FF=%d\n",
           n_proxy, n_free, bond_num, n_pp, n_pf, n_ff);
    printf("[IRAZU_A2] OVERALL %s  (see %s/report/a2_gates.csv)\n",
           pass_all ? "PASS" : "FAIL", OUT_DIR);
    printf("[IRAZU_A2] VTK: %s/vtk/Particle_step_000000.vtk  "
           "(Glyph radius; color by motion_mode)\n", OUT_DIR);

    free(tet_phys);
    prototype_finalize();
    return pass_all ? 0 : 1;
}
