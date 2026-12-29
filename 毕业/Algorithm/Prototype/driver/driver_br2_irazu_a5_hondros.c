/*
 * Irazu Strategy A — A5 Hondros field smoke
 *
 * Load like A4 Vslow, then FEM tet stress vs Hondros:
 *   center E_center, E_ratio (σxx/σyy vs -1/3), diameter-line RMSE
 * Mid-plane probe (Irazu: midplane matches Hondros; surface may not).
 *
 * OUT: Result/BR2_IRAZU_A5_HONDROS/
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
#include "sphere_pack_cyl_gsettle.h"
#include "sphere_proxy_layer.h"
#include "body_types.h"
#include "contact_plate.h"
#include "coupling_step.h"
#include "fem_setup.h"
#include "vtk_detail.h"
#include "br2_3d_irazu_spec.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define OUT_DIR   "Result/BR2_IRAZU_A5_HONDROS"
#define BAND_FRAC 0.25
#define U_LOAD    5.0e-5
#define T_RAMP    2.0e-3
#define DT_LOAD   2.0e-8
#define STEPS     15000
#define VTK_EVERY 500
#define VTK_MAX_FRAMES 64
#define E_RATIO_TOL 0.50
#define RMSE_REL_TOL 0.50
/* fem_tet_stress uses the same B as the solver; B→-B leaves K SPD but
 * negates recovered stress vs A1 tet_stress_voigt / Hondros (tension +). */
#define FEM_STRESS_SIGN (-1.0)

static const int FEM_SPECIMEN_IDS[1] = {1};
static PlateContact *g_top, *g_bot;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\BR2_IRAZU_A5_HONDROS mkdir Result\\BR2_IRAZU_A5_HONDROS");
    system("if not exist Result\\BR2_IRAZU_A5_HONDROS\\report mkdir Result\\BR2_IRAZU_A5_HONDROS\\report");
    system("if not exist Result\\BR2_IRAZU_A5_HONDROS\\monitor mkdir Result\\BR2_IRAZU_A5_HONDROS\\monitor");
    system("if not exist Result\\BR2_IRAZU_A5_HONDROS\\vtk mkdir Result\\BR2_IRAZU_A5_HONDROS\\vtk");
#else
    system("mkdir -p " OUT_DIR "/report " OUT_DIR "/monitor " OUT_DIR "/vtk");
#endif
}

static void body_registry_irazu(ProtoBody *out, int *n_out)
{
    ProtoBody *b;
    *n_out = 3;
    b = &out[0];
    b->id = 0; b->type = BODY_SPECIMEN; b->name = "Specimen";
    b->n_phys = 1; b->phys_ids[0] = 1;
    b->tet_count = 0; b->allow_sphere = 1; b->allow_bond = 1;
    b = &out[1];
    b->id = 1; b->type = BODY_RIGID; b->name = "TopPlate";
    b->n_phys = 1; b->phys_ids[0] = 5;
    b->tet_count = 0; b->allow_sphere = 0; b->allow_bond = 0;
    b = &out[2];
    b->id = 2; b->type = BODY_RIGID; b->name = "BottomPlate";
    b->n_phys = 1; b->phys_ids[0] = 4;
    b->tet_count = 0; b->allow_sphere = 0; b->allow_bond = 0;
}

static void plates_advance(void)
{
    plate_contact_advance(g_top, proto_time);
    plate_contact_advance(g_bot, proto_time);
}
static void plates_apply_fem(void)
{
    plate_contact_apply_to_fem(g_top, NULL);
    plate_contact_apply_to_fem(g_bot, NULL);
}
static void plates_apply_dem(void)
{
    plate_contact_apply_to_dem(g_top, NULL);
    plate_contact_apply_to_dem(g_bot, NULL);
}
static void dem_damp(double a)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        sphere_vx[i] *= a; sphere_vy[i] *= a; sphere_vz[i] *= a;
    }
}

static void calibrate_spring_all(double E, double nu)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        double Ri = sphere_radius[a], Rj = sphere_radius[c];
        double Rb = (Ri < Rj) ? Ri : Rj;
        double L0 = bond_L0[b], A, kn, ks;
        if (L0 <= 0.0 || Rb <= 0.0) continue;
        A = M_PI * Rb * Rb;
        kn = E * A / L0;
        ks = kn / (2.0 * (1.0 + nu));
        bond_kn[b] = kn; bond_ks[b] = ks; bond_ft[b] = 0.0;
    }
}

static void hondros_on_diameter(double P, double y, double alpha,
                                double *sxx_a, double *syy_a)
{
    double R = BR2_IRAZU_R_M, tck = BR2_IRAZU_T_M;
    double eta, eta2, eta4, s2a, c2a, denom, term, at, pref;
    double lim_xx = P / (M_PI * R * tck);
    double lim_yy = -3.0 * P / (M_PI * R * tck);
    if (alpha < 1.0e-8) { *sxx_a = lim_xx; *syy_a = lim_yy; return; }
    eta = y / R; eta2 = eta * eta; eta4 = eta2 * eta2;
    if (fabs(1.0 - eta2) < 1.0e-10 || fabs(eta) > 0.999) {
        *sxx_a = lim_xx; *syy_a = lim_yy; return;
    }
    s2a = sin(2.0 * alpha); c2a = cos(2.0 * alpha);
    denom = 1.0 - 2.0 * eta2 * c2a + eta4;
    if (fabs(denom) < 1.0e-30) { *sxx_a = lim_xx; *syy_a = lim_yy; return; }
    term = (1.0 - eta2) * s2a / denom;
    at = atan(((1.0 + eta2) / (1.0 - eta2)) * tan(alpha));
    pref = P / (M_PI * R * tck * alpha);
    /* Hondros/Vutukuri along loaded diameter:
     *   σθ=sxx = pref*(term - at)  → +P/(πRt) at center
     *   σr=syy = -pref*(term + at) → -3P/(πRt) at center */
    *sxx_a = pref * (term - at);
    *syy_a = -pref * (term + at);
}

static int box_mean_stress(const double *x0, const double *y0, const double *z0,
                           double xq, double yq, double zq,
                           double xt, double yt, double zt,
                           double *sxx, double *syy, int *n_out)
{
    int t, n = 0;
    double sx = 0.0, sy = 0.0;
    const double *px = x0 ? x0 : node_x;
    const double *py = y0 ? y0 : node_y;
    const double *pz = z0 ? z0 : node_z;
    for (t = 0; t < tet_num; ++t) {
        int n1 = tet_node1[t], n2 = tet_node2[t];
        int n3 = tet_node3[t], n4 = tet_node4[t];
        double cx, cy, cz, st[6];
        cx = 0.25 * (px[n1] + px[n2] + px[n3] + px[n4]);
        cy = 0.25 * (py[n1] + py[n2] + py[n3] + py[n4]);
        cz = 0.25 * (pz[n1] + pz[n2] + pz[n3] + pz[n4]);
        if (fabs(cx - xq) > xt || fabs(cy - yq) > yt || fabs(cz - zq) > zt)
            continue;
        if (fem_tet_stress(t, st) != 0) continue;
        sx += st[0]; sy += st[1]; n++;
    }
    *sxx = (n > 0) ? sx / n : 0.0;
    *syy = (n > 0) ? sy / n : 0.0;
    if (n_out) *n_out = n;
    return n;
}

int main(void)
{
    int *tet_phys = NULL;
    GeometryExtractConfig gcfg;
    ProtoGeometryContext gctx;
    GeometryMask mask;
    PlateFacePair plates;
    CylGSettleConfig scfg;
    CylGSettleReport srep;
    ProtoBody bodies[PROTO_MAX_BODY];
    PlateContact top, bottom;
    CouplingWallOps wall;
    double *x0 = NULL, *y0 = NULL, *z0 = NULL;
    double *sx0 = NULL, *sy0 = NULL, *sz0 = NULL;
    double Rd = BR2_IRAZU_R_M, t = BR2_IRAZU_T_M, R = BR2_IRAZU_SPHERE_R;
    double zmid, alpha, P, sxx_c, syy_c, sxx_h, syy_h;
    double E_center, E_ratio, ratio_fem, rmse, rmse_rel, scale;
    int n_proxy = 0, n_free = 0, n_orphan = 0, n_body = 0, n_c = 0;
    int n_line = 0, step, i, pass_sign, pass_ratio, pass_rmse, pass_all;
    int vtk_steps[VTK_MAX_FRAMES], n_vtk = 0;
    int max_sph = 131072, max_tet = 262144, max_bond = 1048576;
    FILE *fp, *probe;
    char path[512];

    ensure_dirs();
    setvbuf(stdout, NULL, _IONBF, 0);
    printf("[IRAZU_A5] Hondros midplane field smoke\n");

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
        geometry_plate_faces(&gctx, &plates) != 0 ||
        sphere_find_host_tet() != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    sphere_classify();
    if (sphere_apply_strategy_a_from_mask(&mask, 2.0 * R,
                                          &n_proxy, &n_free, &n_orphan) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    sx0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    sy0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    sz0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!sx0 || !sy0 || !sz0) {
        free(sx0); free(sy0); free(sz0); free(tet_phys);
        prototype_finalize(); return 1;
    }
    for (i = 0; i < sphere_num; ++i) {
        sx0[i] = sphere_x[i]; sy0[i] = sphere_y[i]; sz0[i] = sphere_z[i];
    }
    vtk_set_sphere_ref(sx0, sy0, sz0, NULL);
    vtk_set_fem_stress_sign(FEM_STRESS_SIGN);

    proto_sphere_radius = R;
    proto_bond_rcut = 2.2 * R;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 0.05 * R;
    proto_bond_mech_law = BOND_MECH_SPRING_CENTER;
    bond_num = 0;
    if (bond_search_interface() != 0 || bond_create() != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    calibrate_spring_all(BR2_MAT_E, BR2_MAT_NU);

    body_registry_irazu(bodies, &n_body);
    memset(&top, 0, sizeof(top));
    top.name = bodies[1].name; top.body_id = bodies[1].id;
    top.normal_sign = -1; top.face_y0 = plates.top_face_y0;
    top.kn = BR2_MAT_E * (2.0 * R);
    top.x_lo = plates.x_lo; top.x_hi = plates.x_hi;
    memset(&bottom, 0, sizeof(bottom));
    bottom.name = bodies[2].name; bottom.body_id = bodies[2].id;
    bottom.normal_sign = 1; bottom.face_y0 = plates.bot_face_y0;
    bottom.kn = BR2_MAT_E * (2.0 * R);
    bottom.x_lo = plates.x_lo; bottom.x_hi = plates.x_hi;
    g_top = &top; g_bot = &bottom;
    plate_contact_set_ramp(&top, -U_LOAD, T_RAMP);
    plate_contact_set_ramp(&bottom, +U_LOAD, T_RAMP);

    fem_set_material(BR2_MAT_E, BR2_MAT_NU, BR2_MAT_RHO);
    fem_set_damping(200.0);
    if (fem_setup_from_current_mesh() != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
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

    proto_dt = DT_LOAD; proto_time = 0.0;
    coupling_set_time_mode(COUPLING_TIME_SYNC);
    memset(&wall, 0, sizeof(wall));
    wall.advance = plates_advance;
    wall.apply_fem = plates_apply_fem;
    wall.apply_dem = plates_apply_dem;

    for (step = 0; step <= STEPS; ++step) {
        coupling_step(&wall, dem_damp, 0.98);
        proto_time += proto_dt;
        if (vtk_timeline_want(step, STEPS, VTK_EVERY) && n_vtk < VTK_MAX_FRAMES) {
            vtk_timeline_write_irazu(OUT_DIR, step, 0, x0, y0, z0);
            vtk_steps[n_vtk++] = step;
        }
        if (step % 2500 == 0)
            printf("[A5] step=%d P=%.3e\n", step,
                   plate_contact_load_avg(&top, &bottom));
    }

    P = plate_contact_load_avg(&top, &bottom);
    zmid = 0.5 * t;
    alpha = (0.5 * BR2_IRAZU_PLATEN_FLAT_M) / Rd; /* ~3 mm / (2R) half-angle */
    box_mean_stress(x0, y0, z0, 0.0, 0.0, zmid, 0.10 * Rd, 0.10 * Rd, 0.15 * t,
                    &sxx_c, &syy_c, &n_c);
    sxx_c *= FEM_STRESS_SIGN;
    syy_c *= FEM_STRESS_SIGN;
    hondros_on_diameter(P, 0.0, alpha, &sxx_h, &syy_h);
    scale = fabs(sxx_h) + 1e-30;
    E_center = fabs(sxx_c - sxx_h) / scale;
    ratio_fem = (fabs(syy_c) > 1e-30) ? (sxx_c / syy_c) : 0.0;
    E_ratio = fabs(ratio_fem - (-1.0 / 3.0)) / (1.0 / 3.0);

    snprintf(path, sizeof(path), "%s/monitor/probe_mid.csv", OUT_DIR);
    probe = fopen(path, "w");
    if (probe)
        fprintf(probe, "y,y_over_R,sxx,syy,sxx_h,syy_h,n_tet\n");
    rmse = 0.0; n_line = 0;
    for (i = 0; i < 21; ++i) {
        double y = -0.60 * Rd + (1.20 * Rd) * ((double)i / 20.0);
        double sxx, syy, hx, hy;
        int n = 0;
        box_mean_stress(x0, y0, z0, 0.0, y, zmid, 0.08 * Rd, 0.04 * Rd, 0.15 * t,
                        &sxx, &syy, &n);
        sxx *= FEM_STRESS_SIGN;
        syy *= FEM_STRESS_SIGN;
        hondros_on_diameter(P, y, alpha, &hx, &hy);
        if (n > 0) {
            double d = sxx - hx;
            rmse += d * d;
            n_line++;
        }
        if (probe)
            fprintf(probe, "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%d\n",
                    y, y / Rd, sxx, syy, hx, hy, n);
    }
    if (probe) fclose(probe);
    rmse = (n_line > 0) ? sqrt(rmse / n_line) : 0.0;
    rmse_rel = rmse / scale;

    pass_sign = (n_c > 0 && sxx_c * syy_c < 0.0);
    pass_ratio = (E_ratio < E_RATIO_TOL);
    pass_rmse = (n_line >= 8 && rmse_rel < RMSE_REL_TOL);
    pass_all = pass_sign && pass_ratio && pass_rmse && (P > 0.0);

    fp = fopen(OUT_DIR "/report/a5_hondros.csv", "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "P,%.8e\n", P);
        fprintf(fp, "n_center_tet,%d\n", n_c);
        fprintf(fp, "sxx_center,%.8e\n", sxx_c);
        fprintf(fp, "syy_center,%.8e\n", syy_c);
        fprintf(fp, "sxx_hondros,%.8e\n", sxx_h);
        fprintf(fp, "syy_hondros,%.8e\n", syy_h);
        fprintf(fp, "E_center,%.8e\n", E_center);
        fprintf(fp, "ratio_fem,%.8e\n", ratio_fem);
        fprintf(fp, "ratio_hondros,%.8e\n", -1.0 / 3.0);
        fprintf(fp, "E_ratio,%.8e\n", E_ratio);
        fprintf(fp, "RMSE_sxx,%.8e\n", rmse);
        fprintf(fp, "RMSE_rel,%.8e\n", rmse_rel);
        fprintf(fp, "n_line,%d\n", n_line);
        fprintf(fp, "alpha_rad,%.8e\n", alpha);
        fprintf(fp, "FEM_STRESS_SIGN,%.8e\n", FEM_STRESS_SIGN);
        fclose(fp);
    }
    fp = fopen(OUT_DIR "/report/a5_gates.csv", "w");
    if (fp) {
        fprintf(fp, "gate,result,note\n");
        fprintf(fp, "center_sign,%s,sxx=%.3e syy=%.3e n=%d\n",
                pass_sign ? "PASS" : "FAIL", sxx_c, syy_c, n_c);
        fprintf(fp, "E_ratio,%s,E_ratio=%.3e tol=%.2f (vs -1/3)\n",
                pass_ratio ? "PASS" : "FAIL", E_ratio, E_RATIO_TOL);
        fprintf(fp, "RMSE_rel,%s,RMSE_rel=%.3e tol=%.2f\n",
                pass_rmse ? "PASS" : "FAIL", rmse_rel, RMSE_REL_TOL);
        fprintf(fp, "E_center_obs,INFO,E_center=%.3e (observational, after FEM_STRESS_SIGN)\n",
                E_center);
        fprintf(fp, "FEM_STRESS_SIGN,INFO,%.0f vs A1/Hondros tension-positive\n",
                FEM_STRESS_SIGN);
        fprintf(fp, "OVERALL,%s,smoke_A5_midplane\n", pass_all ? "PASS" : "FAIL");
        fclose(fp);
    }

    if (n_vtk > 0)
        printf("[IRAZU_A5] VTK frames=%d (Particle+Mesh *.vtk only; no pvd)\n",
               n_vtk);

    printf("[IRAZU_A5] P=%.3e n_c=%d sxx=%.3e syy=%.3e\n", P, n_c, sxx_c, syy_c);
    printf("[IRAZU_A5] E_center=%.3f E_ratio=%.3f RMSE_rel=%.3f\n",
           E_center, E_ratio, rmse_rel);
    printf("[IRAZU_A5] OVERALL %s\n", pass_all ? "PASS" : "FAIL");

    free(sx0); free(sy0); free(sz0);
    free(x0); free(y0); free(z0);
    free(tet_phys);
    prototype_finalize();
    return pass_all ? 0 : 1;
}
