/*
 * BR2 D3 strip (Irazu51) — freeze confirmed pack → CONTACT FF bonds →
 * dual constitutive smoke: SPRING_CENTER (L) + PARALLEL_MIN (P).
 * No P7/P8. No Brazilian load yet.
 * OUT: Result/BR2_D3_STRIP_BOND_IRAZU51/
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
#include "candidate_pair.h"
#include "interaction_build.h"
#include "bond_pb.h"
#include "vtk_detail.h"
#include "br2_3d_irazu_spec.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define OUT_DIR "Result/BR2_D3_STRIP_BOND_IRAZU51"
#define BAND_FRAC 0.25
#define SPHERE_R 0.00075
#define GAP_TOL_REL 0.05
#define STRETCH_U 1.0e-5
#define SHEAR_U 5.0e-6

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
    system("if not exist Result\\BR2_D3_STRIP_BOND_IRAZU51 mkdir Result\\BR2_D3_STRIP_BOND_IRAZU51");
    system("if not exist Result\\BR2_D3_STRIP_BOND_IRAZU51\\report mkdir Result\\BR2_D3_STRIP_BOND_IRAZU51\\report");
    system("if not exist Result\\BR2_D3_STRIP_BOND_IRAZU51\\vtk mkdir Result\\BR2_D3_STRIP_BOND_IRAZU51\\vtk");
#else
    system("mkdir -p " OUT_DIR "/report " OUT_DIR "/vtk");
#endif
}

static int install_ff_contact_bonds(void)
{
    CandidateList cands;
    int i, j, n_ff = 0;

    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 0.0;
    bond_num = 0;
    if (candidate_list_init(&cands, proto_cap_bond) != 0) return -1;

    for (i = 0; i < sphere_num; ++i) {
        for (j = i + 1; j < sphere_num; ++j) {
            double dx = sphere_x[i] - sphere_x[j];
            double dy = sphere_y[i] - sphere_y[j];
            double dz = sphere_z[i] - sphere_z[j];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            double sumR = sphere_radius[i] + sphere_radius[j];
            double gap;
            if (sumR <= 0.0) continue;
            if (d > sumR * (1.0 + GAP_TOL_REL)) continue;
            gap = d - sumR;
            if (candidate_list_push(&cands, i, j, d, gap, CAND_SRC_CONTACT) !=
                0) {
                candidate_list_free(&cands);
                return -1;
            }
            n_ff++;
        }
    }
    if (interaction_build_bonds_from_candidates(
            &cands, BUILD_POLICY_LEGACY_BOND_1TO1) != 0) {
        candidate_list_free(&cands);
        return -1;
    }
    candidate_list_free(&cands);
    if (bond_create() != 0) return -1;
    printf("[D3_STRIP_BOND] FF_cand=%d n_bond=%d gap_tol_rel=%.3f\n", n_ff,
           bond_num, GAP_TOL_REL);
    return (bond_num > 0) ? 0 : -1;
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

static void clear_sphere_force(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i)
        sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;
}

static void shift_all(double dx, double dy)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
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

static void mean_kn_ks(double *out_kn, double *out_ks, int *n_act)
{
    int b, n = 0;
    double skn = 0.0, sks = 0.0;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        skn += bond_kn[b];
        sks += bond_ks[b];
        n++;
    }
    if (out_kn) *out_kn = (n > 0) ? skn / (double)n : 0.0;
    if (out_ks) *out_ks = (n > 0) ? sks / (double)n : 0.0;
    if (n_act) *n_act = n;
}

static double total_force_norm(void)
{
    int i;
    double sx = 0.0, sy = 0.0, sz = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        sx += sphere_fx[i];
        sy += sphere_fy[i];
        sz += sphere_fz[i];
    }
    return sqrt(sx * sx + sy * sy + sz * sz);
}

typedef struct {
    const char *name;
    int pass_rest;
    int pass_ks;
    int pass_balance;
    int n_bonds;
    double mean_kn;
    double mean_ks;
    double ks_over_kn;
    double max_fn0;
    double max_fs_shear;
    double fsum;
} TrackReport;

static int run_track_spring(TrackReport *tr, double Rref)
{
    double mkn, mks, fsum, scale;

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
    tr->pass_rest = (tr->max_fn0 <= 1.0e-4 * (mkn * Rref + 1e-30));

    shift_all(SHEAR_U, 0.0);
    clear_sphere_force();
    bond_compute_force();
    tr->max_fs_shear = max_abs_fs();
    tr->pass_ks = (mks > 0.0 && tr->max_fs_shear > 0.0);
    shift_all(-SHEAR_U, 0.0);

    shift_all(0.0, STRETCH_U);
    clear_sphere_force();
    bond_compute_force();
    fsum = total_force_norm();
    scale = 0.0;
    {
        int i;
        for (i = 0; i < sphere_num; ++i)
            scale += fabs(sphere_fx[i]) + fabs(sphere_fy[i]) + fabs(sphere_fz[i]);
    }
    tr->fsum = fsum;
    tr->pass_balance = (scale > 0.0) ? (fsum / (scale + 1e-30) <= 1.0e-6) : 0;
    shift_all(0.0, -STRETCH_U);
    return (tr->pass_rest && tr->pass_ks && tr->pass_balance) ? 1 : 0;
}

static int run_track_parallel(TrackReport *tr, double Rref)
{
    double mkn, mks, fsum, scale;
    int i, b;
    double dt_save = proto_dt;

    proto_bond_mech_law = BOND_MECH_PARALLEL_MIN;
    if (bond_pb_calibrate_all(BR2_MAT_E, BR2_MAT_NU) != 0) return 0;
    mean_kn_ks(&mkn, &mks, &tr->n_bonds);
    tr->mean_kn = mkn;
    tr->mean_ks = mks;
    tr->ks_over_kn = mks / (mkn + 1e-30);
    tr->name = "PARALLEL_MIN";

    for (b = 0; b < bond_num; ++b) {
        if (bond_usx) bond_usx[b] = bond_usy[b] = bond_usz[b] = 0.0;
    }

    clear_sphere_force();
    proto_dt = 0.0;
    bond_compute_force_parallel();
    tr->max_fn0 = max_abs_fn();
    tr->pass_rest = (tr->max_fn0 <= 1.0e-4 * (mkn * Rref + 1e-30));

    proto_dt = 1.0e-5;
    for (i = 0; i < sphere_num; ++i) {
        /* differential motion needed for relative shear (all FREE pack) */
        if (sphere_y[i] >= 0.0) {
            sphere_vx[i] = SHEAR_U / proto_dt;
        } else {
            sphere_vx[i] = 0.0;
        }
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

    shift_all(0.0, STRETCH_U);
    clear_sphere_force();
    proto_dt = 0.0;
    bond_compute_force_parallel();
    fsum = total_force_norm();
    scale = 0.0;
    for (i = 0; i < sphere_num; ++i)
        scale += fabs(sphere_fx[i]) + fabs(sphere_fy[i]) + fabs(sphere_fz[i]);
    tr->fsum = fsum;
    tr->pass_balance = (scale > 0.0) ? (fsum / (scale + 1e-30) <= 1.0e-4) : 0;
    shift_all(0.0, -STRETCH_U);
    proto_dt = dt_save;
    return (tr->pass_rest && tr->pass_ks && tr->pass_balance) ? 1 : 0;
}

int main(void)
{
    int *tet_phys = NULL;
    GeometryExtractConfig gcfg;
    ProtoGeometryContext gctx;
    StripGSettleConfig scfg;
    StripGSettleReport srep;
    ParticlePackReport pvr;
    TrackReport spring_tr, pb_tr;
    double Rd = BR2_IRAZU_R_M, t = BR2_IRAZU_T_M, R = SPHERE_R;
    double band_half = BAND_FRAC * Rd;
    int pass_s, pass_p, pass_all, pack_ok;
    int max_sph = 131072, max_tet = 262144, max_bond = 1048576;
    FILE *fp;
    char path[512];

    ensure_dirs();
    setvbuf(stdout, NULL, _IONBF, 0);
    printf("[D3_STRIP_BOND] Irazu strip pack → CONTACT FF → L/P smoke\n");
    printf("[D3_STRIP_BOND] OUT=%s\n", OUT_DIR);

    /* mark pack geometry user-confirmed */
    fp = fopen("Result/BR2_D3_PACK_GSETTLE_IRAZU51/report/await_paraview.txt",
               "w");
    if (fp) {
        fprintf(fp, "STATUS=USER_CONFIRMED\n");
        fprintf(fp, "note,user allowed bond stage\n");
        fclose(fp);
    }

    if (prototype_initialize(65536, max_tet, max_sph, max_bond) != 0) return 1;
    tet_phys = (int *)malloc(sizeof(int) * (size_t)max_tet);
    if (!tet_phys) {
        prototype_finalize();
        return 1;
    }

    if (mesh_import_gmsh(BR2_IRAZU_MSH_PATH, FEM_SPECIMEN_IDS, 1, tet_phys) ==
        0) {
        memset(&gcfg, 0, sizeof(gcfg));
        gcfg.specimen_phys_ids = FEM_SPECIMEN_IDS;
        gcfg.n_specimen_phys = 1;
        gcfg.tet_physical_id = tet_phys;
        gcfg.shape = GEOM_SHAPE_DISK_2D;
        gcfg.plate_source = GEOM_PLATE_FROM_METADATA;
        gcfg.meta_Rd = Rd;
        gcfg.use_meta_Rd = 1;
        gcfg.meta_thickness = t;
        geometry_extract_from_mesh(&gcfg, &gctx);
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
    scfg.phi_area = 0.58;
    scfg.seed = BR2_IRAZU_PACK_SEED;
    scfg.g = 9.81;
    scfg.damp = 0.985;
    scfg.max_steps = 12000;
    scfg.ke_tol = 5.0e-4;
    scfg.sep_eps = 1.0e-9;
    if (sphere_generate_strip_gravity_settle(&scfg, &srep) != 0) {
        fprintf(stderr, "[D3_STRIP_BOND] pack failed\n");
        free(tet_phys);
        prototype_finalize();
        return 1;
    }
    particle_pack_verify(&pvr, 1.0e-12);
    pack_ok = (pvr.overlap_pairs == 0);

    if (install_ff_contact_bonds() != 0) {
        fprintf(stderr, "[D3_STRIP_BOND] bond install failed\n");
        free(tet_phys);
        prototype_finalize();
        return 1;
    }

    memset(&spring_tr, 0, sizeof(spring_tr));
    memset(&pb_tr, 0, sizeof(pb_tr));
    pass_s = run_track_spring(&spring_tr, srep.R_used);
    pass_p = run_track_parallel(&pb_tr, srep.R_used);
    pass_all = pack_ok && pass_s && pass_p && (bond_num > 0);

    snprintf(path, sizeof(path), "%s/vtk/Particle_step_000000.vtk", OUT_DIR);
    vtk_write_spheres_mesh(path, 6, 8);
    snprintf(path, sizeof(path), "%s/vtk/Bond_step_000000.vtk", OUT_DIR);
    vtk_write_bonds(path);

    fp = fopen(OUT_DIR "/report/bond_dual_compare.csv", "w");
    if (fp) {
        fprintf(fp,
                "track,law,n_bonds,mean_kn,mean_ks,ks_over_kn,"
                "pass_rest,pass_ks_open,pass_balance,max_fn0,max_fs_shear,"
                "fsum\n");
        fprintf(fp, "L,%s,%d,%.8e,%.8e,%.8e,%d,%d,%d,%.8e,%.8e,%.8e\n",
                spring_tr.name, spring_tr.n_bonds, spring_tr.mean_kn,
                spring_tr.mean_ks, spring_tr.ks_over_kn, spring_tr.pass_rest,
                spring_tr.pass_ks, spring_tr.pass_balance, spring_tr.max_fn0,
                spring_tr.max_fs_shear, spring_tr.fsum);
        fprintf(fp, "P,%s,%d,%.8e,%.8e,%.8e,%d,%d,%d,%.8e,%.8e,%.8e\n",
                pb_tr.name, pb_tr.n_bonds, pb_tr.mean_kn, pb_tr.mean_ks,
                pb_tr.ks_over_kn, pb_tr.pass_rest, pb_tr.pass_ks,
                pb_tr.pass_balance, pb_tr.max_fn0, pb_tr.max_fs_shear,
                pb_tr.fsum);
        fclose(fp);
    }

    fp = fopen(OUT_DIR "/report/bond_gates.csv", "w");
    if (fp) {
        fprintf(fp, "gate,result,note\n");
        fprintf(fp, "geometry_user_confirm,PASS,Irazu51 strip pack\n");
        fprintf(fp, "pack_overlap_ok,%s,n=%d\n", pack_ok ? "PASS" : "FAIL",
                sphere_num);
        fprintf(fp, "n_bond,%d,\n", bond_num);
        fprintf(fp, "L_SPRING_rest,%s,\n",
                spring_tr.pass_rest ? "PASS" : "FAIL");
        fprintf(fp, "L_SPRING_ks_open,%s,ks/kn=%.4f\n",
                spring_tr.pass_ks ? "PASS" : "FAIL", spring_tr.ks_over_kn);
        fprintf(fp, "L_SPRING_balance,%s,\n",
                spring_tr.pass_balance ? "PASS" : "FAIL");
        fprintf(fp, "P_PBMIN_rest,%s,\n", pb_tr.pass_rest ? "PASS" : "FAIL");
        fprintf(fp, "P_PBMIN_ks_open,%s,ks/kn=%.4f\n",
                pb_tr.pass_ks ? "PASS" : "FAIL", pb_tr.ks_over_kn);
        fprintf(fp, "P_PBMIN_balance,%s,\n",
                pb_tr.pass_balance ? "PASS" : "FAIL");
        fprintf(fp, "OVERALL,%s,\n", pass_all ? "PASS" : "FAIL");
        fprintf(fp, "calib_L,kn=E*A/L0; ks=kn/(2(1+nu)); SPRING_CENTER\n");
        fprintf(fp, "calib_P,%s\n", bond_pb_calibration_statement());
        fprintf(fp, "P7,OFF,\n");
        fprintf(fp, "P8,OFF,\n");
        fclose(fp);
    }

    printf("[D3_STRIP_BOND] L SPRING: kn=%.3e ks=%.3e rest=%s ks=%s bal=%s\n",
           spring_tr.mean_kn, spring_tr.mean_ks,
           spring_tr.pass_rest ? "PASS" : "FAIL",
           spring_tr.pass_ks ? "PASS" : "FAIL",
           spring_tr.pass_balance ? "PASS" : "FAIL");
    printf("[D3_STRIP_BOND] P PBMIN: kn=%.3e ks=%.3e rest=%s ks=%s bal=%s\n",
           pb_tr.mean_kn, pb_tr.mean_ks, pb_tr.pass_rest ? "PASS" : "FAIL",
           pb_tr.pass_ks ? "PASS" : "FAIL",
           pb_tr.pass_balance ? "PASS" : "FAIL");
    printf("[D3_STRIP_BOND] OVERALL %s  report=%s/report/\n",
           pass_all ? "PASS" : "FAIL", OUT_DIR);

    free(tet_phys);
    prototype_finalize();
    return pass_all ? 0 : 1;
}
