/*
 * Irazu Strategy A — A3 dual constitutive smoke (teacher: spring + parallel bond)
 *
 * Same pack/identity as A2 (gravity settle, strip FREE 0.25*Rd, far Proxy).
 * CONTACT InterfaceBond topology only (PP material bonds remain off).
 *
 * Track S: BOND_MECH_SPRING_CENTER, kn=E*A/L0, ks=kn/(2(1+nu))  [ks opened]
 * Track P: BOND_MECH_PARALLEL_MIN, bond_pb_calibrate_all(E,nu)
 *
 * Gates per track: rest Fn, stretch shear/force response, action-reaction.
 * OUT: Result/BR2_IRAZU_A3_DUAL/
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
#include "bond_pb.h"
#include "vtk_detail.h"
#include "br2_3d_irazu_spec.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define OUT_DIR "Result/BR2_IRAZU_A3_DUAL"
#define BAND_FRAC 0.25
#define STRETCH_U 1.0e-5
#define SHEAR_U   5.0e-6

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
    system("if not exist Result\\BR2_IRAZU_A3_DUAL mkdir Result\\BR2_IRAZU_A3_DUAL");
    system("if not exist Result\\BR2_IRAZU_A3_DUAL\\report mkdir Result\\BR2_IRAZU_A3_DUAL\\report");
    system("if not exist Result\\BR2_IRAZU_A3_DUAL\\vtk mkdir Result\\BR2_IRAZU_A3_DUAL\\vtk");
#else
    system("mkdir -p " OUT_DIR "/report " OUT_DIR "/vtk");
#endif
}

static void clear_sphere_force(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i)
        sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;
}

static void shift_free(double dx, double dy)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        sphere_x[i] += dx;
        sphere_y[i] += dy;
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

static double max_abs_fs(void)
{
    int b;
    double m = 0.0;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        if (fabs(bond_fs[b]) > m) m = fabs(bond_fs[b]);
    }
    return m;
}

static double mean_kn_ks(double *out_kn, double *out_ks, int *n_act)
{
    int b, n = 0;
    double skn = 0.0, sks = 0.0;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        skn += bond_kn[b];
        sks += bond_ks[b];
        n++;
    }
    if (out_kn) *out_kn = (n > 0) ? skn / n : 0.0;
    if (out_ks) *out_ks = (n > 0) ? sks / n : 0.0;
    if (n_act) *n_act = n;
    return (n > 0) ? ((*out_ks) / (*out_kn + 1e-30)) : 0.0;
}

static int verify_pf_only(int *n_pp)
{
    int b, pp = 0;
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        int ma = sphere_motion_mode[a], mb = sphere_motion_mode[c];
        if (ma == MOTION_PROXY && mb == MOTION_PROXY) pp++;
        if (!((ma == MOTION_PROXY && mb == MOTION_FREE) ||
              (ma == MOTION_FREE && mb == MOTION_PROXY))) {
            /* interface search should only make PF; count others as fail */
            if (!(ma == MOTION_PROXY && mb == MOTION_FREE))
                return 0;
        }
    }
    if (n_pp) *n_pp = pp;
    return 1;
}

static void calibrate_spring_all(double E, double nu)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        double Ri = sphere_radius[a], Rj = sphere_radius[c];
        double Rb = (Ri < Rj) ? Ri : Rj;
        double L0 = bond_L0[b];
        double A, kn, ks;
        if (L0 <= 0.0 || Rb <= 0.0) continue;
        A = M_PI * Rb * Rb;
        kn = E * A / L0;
        ks = kn / (2.0 * (1.0 + nu));
        bond_kn[b] = kn;
        bond_ks[b] = ks;
        bond_ft[b] = 0.0;
    }
}

static void sum_modes(double *px, double *py, double *pz,
                      double *fx, double *fy, double *fz)
{
    int i;
    *px = *py = *pz = *fx = *fy = *fz = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] == MOTION_PROXY) {
            *px += sphere_fx[i]; *py += sphere_fy[i]; *pz += sphere_fz[i];
        } else if (sphere_motion_mode[i] == MOTION_FREE) {
            *fx += sphere_fx[i]; *fy += sphere_fy[i]; *fz += sphere_fz[i];
        }
    }
}

typedef struct {
    const char *name;
    int pass_rest;
    int pass_ks;
    int pass_react;
    int n_bonds;
    double mean_kn;
    double mean_ks;
    double ks_over_kn;
    double max_fn0;
    double max_fs_shear;
    double react;
} TrackReport;

static int run_track_spring(TrackReport *tr)
{
    double px, py, pz, fx, fy, fz, react, scale;
    double mkn, mks;

    proto_bond_mech_law = BOND_MECH_SPRING_CENTER;
    calibrate_spring_all(BR2_MAT_E, BR2_MAT_NU);
    mean_kn_ks(&mkn, &mks, &tr->n_bonds);
    tr->mean_kn = mkn;
    tr->mean_ks = mks;
    tr->ks_over_kn = mks / (mkn + 1e-30);
    tr->name = "SPRING_CENTER";

    clear_sphere_force();
    bond_compute_force();
    tr->max_fn0 = max_abs_fn();
    tr->pass_rest = (tr->max_fn0 <= 1.0e-5 * (mkn * BR2_IRAZU_SPHERE_R + 1e-30));

    /* lateral stretch activates shear when ks>0 */
    shift_free(SHEAR_U, 0.0);
    clear_sphere_force();
    bond_compute_force();
    tr->max_fs_shear = max_abs_fs();
    tr->pass_ks = (mks > 0.0 && tr->max_fs_shear > 0.0);
    shift_free(-SHEAR_U, 0.0);

    shift_free(0.0, STRETCH_U);
    clear_sphere_force();
    bond_compute_force();
    sum_modes(&px, &py, &pz, &fx, &fy, &fz);
    react = fabs(px + fx) + fabs(py + fy) + fabs(pz + fz);
    scale = fabs(px) + fabs(py) + fabs(pz) + 1e-30;
    tr->react = react;
    tr->pass_react = (react / scale <= 1.0e-5);
    shift_free(0.0, -STRETCH_U);
    return (tr->pass_rest && tr->pass_ks && tr->pass_react) ? 1 : 0;
}

static int run_track_parallel(TrackReport *tr)
{
    double px, py, pz, fx, fy, fz, react, scale;
    double mkn, mks;
    int i, b;
    double dt_save = proto_dt;

    proto_bond_mech_law = BOND_MECH_PARALLEL_MIN;
    if (bond_pb_calibrate_all(BR2_MAT_E, BR2_MAT_NU) != 0)
        return 0;
    mean_kn_ks(&mkn, &mks, &tr->n_bonds);
    tr->mean_kn = mkn;
    tr->mean_ks = mks;
    tr->ks_over_kn = mks / (mkn + 1e-30);
    tr->name = "PARALLEL_MIN";

    /* clear shear history */
    for (b = 0; b < bond_num; ++b) {
        if (bond_usx) bond_usx[b] = bond_usy[b] = bond_usz[b] = 0.0;
    }

    clear_sphere_force();
    proto_dt = 0.0; /* rest: no us integrate */
    bond_compute_force_parallel();
    tr->max_fn0 = max_abs_fn();
    tr->pass_rest = (tr->max_fn0 <= 1.0e-4 * (mkn * BR2_IRAZU_SPHERE_R + 1e-30));

    /* PARALLEL shear is velocity-integrated; drive FREE vx for one step */
    proto_dt = 1.0e-5;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        sphere_vx[i] = SHEAR_U / proto_dt;
        sphere_vy[i] = sphere_vz[i] = 0.0;
    }
    clear_sphere_force();
    bond_compute_force_parallel();
    tr->max_fs_shear = max_abs_fs();
    tr->pass_ks = (mks > 0.0 && tr->max_fs_shear > 0.0);
    for (i = 0; i < sphere_num; ++i)
        sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
    for (b = 0; b < bond_num; ++b) {
        if (bond_usx) bond_usx[b] = bond_usy[b] = bond_usz[b] = 0.0;
    }

    shift_free(0.0, STRETCH_U);
    clear_sphere_force();
    proto_dt = 0.0;
    bond_compute_force_parallel();
    sum_modes(&px, &py, &pz, &fx, &fy, &fz);
    react = fabs(px + fx) + fabs(py + fy) + fabs(pz + fz);
    scale = fabs(px) + fabs(py) + fabs(pz) + 1e-30;
    tr->react = react;
    tr->pass_react = (react / scale <= 1.0e-4);
    shift_free(0.0, -STRETCH_U);
    proto_dt = dt_save;
    return (tr->pass_rest && tr->pass_ks && tr->pass_react) ? 1 : 0;
}

int main(void)
{
    int *tet_phys = NULL;
    GeometryExtractConfig gcfg;
    ProtoGeometryContext gctx;
    GeometryMask mask;
    CylGSettleConfig scfg;
    CylGSettleReport srep;
    TrackReport spring_tr, pb_tr;
    double Rd = BR2_IRAZU_R_M, t = BR2_IRAZU_T_M, R = BR2_IRAZU_SPHERE_R;
    double band_half, iface_half, shell_w;
    int n_proxy = 0, n_free = 0, n_orphan = 0, n_pp = 0;
    int pass_s, pass_p, pass_topo, pass_all;
    int max_sph = 131072, max_tet = 262144, max_bond = 1048576;
    FILE *fp;
    char path[512];

    ensure_dirs();
    setvbuf(stdout, NULL, _IONBF, 0);
    memset(&spring_tr, 0, sizeof(spring_tr));
    memset(&pb_tr, 0, sizeof(pb_tr));
    printf("[IRAZU_A3] dual constitutive: SPRING + PARALLEL_MIN\n");
    printf("[IRAZU_A3] mat=%s E=%.3e nu=%.3f R=%.4g\n",
           BR2_MAT_NAME, BR2_MAT_E, BR2_MAT_NU, R);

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
        free(tet_phys); prototype_finalize(); return 1;
    }

    band_half = BAND_FRAC * Rd;
    iface_half = 2.0 * R;
    shell_w = 2.0 * R;
    if (geometry_mask_brazilian_strip(&gctx, band_half, iface_half, &mask) != 0 ||
        sphere_find_host_tet() != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    sphere_classify();
    if (sphere_apply_strategy_a_from_mask(&mask, shell_w,
                                          &n_proxy, &n_free, &n_orphan) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }

    proto_sphere_radius = R;
    proto_bond_rcut = 2.2 * R;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 0.05 * R;
    bond_num = 0;
    if (bond_search_interface() != 0 || bond_create() != 0) {
        fprintf(stderr, "[IRAZU_A3] InterfaceBond build failed\n");
        free(tet_phys); prototype_finalize(); return 1;
    }
    pass_topo = verify_pf_only(&n_pp) && (bond_num > 0) && (n_pp == 0);

    pass_s = run_track_spring(&spring_tr);
    pass_p = run_track_parallel(&pb_tr);
    pass_all = pass_topo && pass_s && pass_p && (n_proxy > 0) && (n_free > 0);

    snprintf(path, sizeof(path), "%s/vtk/Particle_step_000000.vtk", OUT_DIR);
    vtk_write_spheres(path);

    fp = fopen(OUT_DIR "/report/a3_dual_compare.csv", "w");
    if (fp) {
        fprintf(fp, "track,law,n_bonds,mean_kn,mean_ks,ks_over_kn,"
                    "pass_rest,pass_ks_open,pass_react,max_fn0,max_fs_shear,react\n");
        fprintf(fp, "S,%s,%d,%.8e,%.8e,%.8e,%d,%d,%d,%.8e,%.8e,%.8e\n",
                spring_tr.name, spring_tr.n_bonds, spring_tr.mean_kn,
                spring_tr.mean_ks, spring_tr.ks_over_kn,
                spring_tr.pass_rest, spring_tr.pass_ks, spring_tr.pass_react,
                spring_tr.max_fn0, spring_tr.max_fs_shear, spring_tr.react);
        fprintf(fp, "P,%s,%d,%.8e,%.8e,%.8e,%d,%d,%d,%.8e,%.8e,%.8e\n",
                pb_tr.name, pb_tr.n_bonds, pb_tr.mean_kn, pb_tr.mean_ks,
                pb_tr.ks_over_kn, pb_tr.pass_rest, pb_tr.pass_ks,
                pb_tr.pass_react, pb_tr.max_fn0, pb_tr.max_fs_shear, pb_tr.react);
        fclose(fp);
    }

    fp = fopen(OUT_DIR "/report/a3_gates.csv", "w");
    if (fp) {
        fprintf(fp, "gate,result,note\n");
        fprintf(fp, "topology_PF_only,%s,n_iface=%d PP=%d\n",
                pass_topo ? "PASS" : "FAIL", bond_num, n_pp);
        fprintf(fp, "identity,%s,proxy=%d free=%d orphan=%d\n",
                (n_proxy > 0 && n_free > 0 && n_orphan == 0) ? "PASS" : "FAIL",
                n_proxy, n_free, n_orphan);
        fprintf(fp, "SPRING_rest,%s,\n", spring_tr.pass_rest ? "PASS" : "FAIL");
        fprintf(fp, "SPRING_ks_open,%s,ks/kn=%.4f\n",
                spring_tr.pass_ks ? "PASS" : "FAIL", spring_tr.ks_over_kn);
        fprintf(fp, "SPRING_react,%s,\n", spring_tr.pass_react ? "PASS" : "FAIL");
        fprintf(fp, "PARALLEL_rest,%s,\n", pb_tr.pass_rest ? "PASS" : "FAIL");
        fprintf(fp, "PARALLEL_ks_open,%s,ks/kn=%.4f\n",
                pb_tr.pass_ks ? "PASS" : "FAIL", pb_tr.ks_over_kn);
        fprintf(fp, "PARALLEL_react,%s,\n", pb_tr.pass_react ? "PASS" : "FAIL");
        fprintf(fp, "OVERALL,%s,\n", pass_all ? "PASS" : "FAIL");
        fprintf(fp, "calib_spring,kn=E*A/L0; ks=kn/(2(1+nu))\n");
        fprintf(fp, "calib_parallel,%s\n", bond_pb_calibration_statement());
        fclose(fp);
    }

    printf("[IRAZU_A3] SPRING: kn=%.3e ks=%.3e ks/kn=%.3f rest=%s ks=%s react=%s\n",
           spring_tr.mean_kn, spring_tr.mean_ks, spring_tr.ks_over_kn,
           spring_tr.pass_rest ? "PASS" : "FAIL",
           spring_tr.pass_ks ? "PASS" : "FAIL",
           spring_tr.pass_react ? "PASS" : "FAIL");
    printf("[IRAZU_A3] PARALLEL: kn=%.3e ks=%.3e ks/kn=%.3f rest=%s ks=%s react=%s\n",
           pb_tr.mean_kn, pb_tr.mean_ks, pb_tr.ks_over_kn,
           pb_tr.pass_rest ? "PASS" : "FAIL",
           pb_tr.pass_ks ? "PASS" : "FAIL",
           pb_tr.pass_react ? "PASS" : "FAIL");
    printf("[IRAZU_A3] OVERALL %s  report=%s/report/\n",
           pass_all ? "PASS" : "FAIL", OUT_DIR);

    free(tet_phys);
    prototype_finalize();
    return pass_all ? 0 : 1;
}
