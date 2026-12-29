/*
 * Irazu Strategy A — A4 quasi-static smoke (Vslow/Vmid/Vfast + KE/IE)
 *
 * Same pack/identity as A2/A3; InterfaceBond spring with ks open.
 * Three rates share one restored IC; report KE/IE and end-load sensitivity.
 *
 * Gates (smoke):
 *   QS_slow: late-window mean KE/IE < 0.10
 *   rate: |P_mid-P_slow|/max(P_slow,eps) < 0.30 at same U
 *   load: P_slow > 0, no NaN
 *
 * OUT: Result/BR2_IRAZU_A4_QS/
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

#define OUT_DIR "Result/BR2_IRAZU_A4_QS"
#define BAND_FRAC 0.25
#define U_LOAD    5.0e-5
#define DT_LOAD   2.0e-8
#define STEPS     15000
#define SAMPLE_EVERY 500
#define KE_IE_TOL 0.10
#define RATE_TOL  0.30

static const int FEM_SPECIMEN_IDS[1] = {1};
static PlateContact *g_top, *g_bot;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\BR2_IRAZU_A4_QS mkdir Result\\BR2_IRAZU_A4_QS");
    system("if not exist Result\\BR2_IRAZU_A4_QS\\report mkdir Result\\BR2_IRAZU_A4_QS\\report");
    system("if not exist Result\\BR2_IRAZU_A4_QS\\curve mkdir Result\\BR2_IRAZU_A4_QS\\curve");
    system("if not exist Result\\BR2_IRAZU_A4_QS\\vtk mkdir Result\\BR2_IRAZU_A4_QS\\vtk");
#else
    system("mkdir -p " OUT_DIR "/report " OUT_DIR "/curve " OUT_DIR "/vtk");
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
        bond_kn[b] = kn;
        bond_ks[b] = ks;
        bond_ft[b] = 0.0;
    }
}

static double compute_ke_free(void)
{
    int i;
    double ke = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        double m, v2;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        m = sphere_mass[i];
        v2 = sphere_vx[i] * sphere_vx[i] + sphere_vy[i] * sphere_vy[i] +
             sphere_vz[i] * sphere_vz[i];
        ke += 0.5 * m * v2;
    }
    for (i = 0; i < node_num; ++i) {
        double m = (node_mass) ? node_mass[i] : 0.0;
        double v2;
        if (m <= 0.0) continue;
        v2 = node_vx[i] * node_vx[i] + node_vy[i] * node_vy[i] +
             node_vz[i] * node_vz[i];
        ke += 0.5 * m * v2;
    }
    return ke;
}

static double compute_ie_bond(void)
{
    int b;
    double ie = 0.0;
    for (b = 0; b < bond_num; ++b) {
        double dx, dy, dz, L, un;
        int a, c;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b]; c = bond_sphereB[b];
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        un = L - bond_L0[b];
        ie += 0.5 * bond_kn[b] * un * un;
        /* shear energy approx from stored fs if available */
        if (bond_ks[b] > 0.0 && bond_fs[b] > 0.0)
            ie += 0.5 * (bond_fs[b] * bond_fs[b]) / (bond_ks[b] + 1e-30);
    }
    return ie;
}

typedef struct {
    const char *name;
    double t_ramp;
    double v_eff;
    double P_end;
    double P_at_ref;
    double ke_ie_late;
    double ke_late;
    double ie_late;
    int nan;
} RateResult;

#define DISP_REF 7.0e-6

static int run_rate(const char *name, double t_ramp,
                    double *sx0, double *sy0, double *sz0,
                    double *nx0, double *ny0, double *nz0,
                    PlateContact *top, PlateContact *bot,
                    RateResult *rr)
{
    int i, step, n_late = 0;
    double ke_sum = 0.0, ie_sum = 0.0, ke_ie_sum = 0.0;
    double P_lo = 0.0, d_lo = -1.0;
    FILE *hist;
    char path[512];
    CouplingWallOps wall;

    rr->name = name;
    rr->t_ramp = t_ramp;
    rr->v_eff = U_LOAD / t_ramp;
    rr->nan = 0;
    rr->P_at_ref = 0.0;

    for (i = 0; i < sphere_num; ++i) {
        sphere_x[i] = sx0[i]; sphere_y[i] = sy0[i]; sphere_z[i] = sz0[i];
        sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
        sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;
    }
    for (i = 0; i < node_num; ++i) {
        node_x[i] = nx0[i]; node_y[i] = ny0[i]; node_z[i] = nz0[i];
        node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
    }
    proxy_update();

    plate_contact_reset(top);
    plate_contact_reset(bot);
    plate_contact_set_ramp(top, -U_LOAD, t_ramp);
    plate_contact_set_ramp(bot, +U_LOAD, t_ramp);

    proto_dt = DT_LOAD;
    proto_time = 0.0;
    coupling_set_time_mode(COUPLING_TIME_SYNC);

    snprintf(path, sizeof(path), "%s/curve/%s_hist.csv", OUT_DIR, name);
    hist = fopen(path, "w");
    if (hist)
        fprintf(hist, "step,time,disp,load,KE,IE,KE_IE\n");

    memset(&wall, 0, sizeof(wall));
    wall.advance = plates_advance;
    wall.apply_fem = plates_apply_fem;
    wall.apply_dem = plates_apply_dem;

    for (step = 0; step <= STEPS; ++step) {
        double ke, ie, ratio, load, disp;
        coupling_step(&wall, dem_damp, 0.98);
        proto_time += proto_dt;

        for (i = 0; i < sphere_num; ++i) {
            if (!isfinite(sphere_vx[i]) || !isfinite(sphere_x[i])) {
                rr->nan = 1;
                break;
            }
        }
        if (rr->nan) break;

        if (step % SAMPLE_EVERY == 0 || step == STEPS) {
            ke = compute_ke_free();
            ie = compute_ie_bond();
            if (ie < 1e-30) ie = 1e-30;
            ratio = ke / ie;
            load = plate_contact_load_avg(top, bot);
            disp = fabs(top->cur_offset);
            if (hist)
                fprintf(hist, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                        step, proto_time, disp, load, ke, ie, ratio);
            if (d_lo >= 0.0 && d_lo <= DISP_REF && disp >= DISP_REF &&
                rr->P_at_ref == 0.0) {
                double a = (DISP_REF - d_lo) / (disp - d_lo + 1e-30);
                rr->P_at_ref = P_lo + a * (load - P_lo);
            }
            d_lo = disp; P_lo = load;
            if (step >= (int)(0.75 * STEPS)) {
                ke_sum += ke; ie_sum += ie; ke_ie_sum += ratio; n_late++;
            }
            if (step % (SAMPLE_EVERY * 5) == 0)
                printf("[A4:%s] step=%d disp=%.3e P=%.3e KE/IE=%.3e\n",
                       name, step, disp, load, ratio);
        }
    }
    if (hist) fclose(hist);

    rr->P_end = plate_contact_load_avg(top, bot);
    rr->ke_late = (n_late > 0) ? ke_sum / n_late : 0.0;
    rr->ie_late = (n_late > 0) ? ie_sum / n_late : 0.0;
    rr->ke_ie_late = (n_late > 0) ? ke_ie_sum / n_late : 1e9;
    return rr->nan ? -1 : 0;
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
    RateResult slow, mid, fast;
    double *sx0 = NULL, *sy0 = NULL, *sz0 = NULL;
    double *nx0 = NULL, *ny0 = NULL, *nz0 = NULL;
    double Rd = BR2_IRAZU_R_M, t = BR2_IRAZU_T_M, R = BR2_IRAZU_SPHERE_R;
    double band_half, iface_half, shell_w, rate_err;
    int n_proxy = 0, n_free = 0, n_orphan = 0, n_body = 0, i;
    int pass_qs = 0, pass_rate = 0, pass_load = 0, pass_all;
    int max_sph = 131072, max_tet = 262144, max_bond = 1048576;
    FILE *fp;

    ensure_dirs();
    setvbuf(stdout, NULL, _IONBF, 0);
    printf("[IRAZU_A4] QS smoke Vslow/Vmid/Vfast + KE/IE\n");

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

    band_half = BAND_FRAC * Rd;
    iface_half = 2.0 * R; shell_w = 2.0 * R;
    if (geometry_mask_brazilian_strip(&gctx, band_half, iface_half, &mask) != 0 ||
        geometry_plate_faces(&gctx, &plates) != 0 ||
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

    fem_set_material(BR2_MAT_E, BR2_MAT_NU, BR2_MAT_RHO);
    fem_set_damping(200.0);
    if (fem_setup_from_current_mesh() != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }

    sx0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    sy0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    sz0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    nx0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    ny0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    nz0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    if (!sx0 || !sy0 || !sz0 || !nx0 || !ny0 || !nz0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    for (i = 0; i < sphere_num; ++i) {
        sx0[i] = sphere_x[i]; sy0[i] = sphere_y[i]; sz0[i] = sphere_z[i];
    }
    for (i = 0; i < node_num; ++i) {
        nx0[i] = node_x[i]; ny0[i] = node_y[i]; nz0[i] = node_z[i];
    }

    memset(&slow, 0, sizeof(slow));
    memset(&mid, 0, sizeof(mid));
    memset(&fast, 0, sizeof(fast));
    run_rate("Vslow", 2.0e-3, sx0, sy0, sz0, nx0, ny0, nz0, &top, &bottom, &slow);
    run_rate("Vmid",  5.0e-4, sx0, sy0, sz0, nx0, ny0, nz0, &top, &bottom, &mid);
    run_rate("Vfast", 1.0e-4, sx0, sy0, sz0, nx0, ny0, nz0, &top, &bottom, &fast);

    pass_qs = (!slow.nan && slow.ke_ie_late < KE_IE_TOL);
    pass_load = (slow.P_end > 0.0 && mid.P_end > 0.0 && fast.P_end > 0.0);
    rate_err = fabs(mid.P_at_ref - slow.P_at_ref) /
               (fabs(slow.P_at_ref) + 1e-30);
    pass_rate = (slow.P_at_ref > 0.0 && mid.P_at_ref > 0.0 && rate_err < RATE_TOL);
    pass_all = pass_qs && pass_load && pass_rate;

    fp = fopen(OUT_DIR "/report/a4_rates.csv", "w");
    if (fp) {
        fprintf(fp, "name,t_ramp,v_eff,P_end,P_at_disp_ref,KE_late,IE_late,KE_IE_late,nan\n");
        fprintf(fp, "%s,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%d\n",
                slow.name, slow.t_ramp, slow.v_eff, slow.P_end, slow.P_at_ref,
                slow.ke_late, slow.ie_late, slow.ke_ie_late, slow.nan);
        fprintf(fp, "%s,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%d\n",
                mid.name, mid.t_ramp, mid.v_eff, mid.P_end, mid.P_at_ref,
                mid.ke_late, mid.ie_late, mid.ke_ie_late, mid.nan);
        fprintf(fp, "%s,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%d\n",
                fast.name, fast.t_ramp, fast.v_eff, fast.P_end, fast.P_at_ref,
                fast.ke_late, fast.ie_late, fast.ke_ie_late, fast.nan);
        fclose(fp);
    }
    fp = fopen(OUT_DIR "/report/a4_gates.csv", "w");
    if (fp) {
        fprintf(fp, "gate,result,note\n");
        fprintf(fp, "QS_slow_KE_IE,%s,KE/IE=%.3e tol=%.2f\n",
                pass_qs ? "PASS" : "FAIL", slow.ke_ie_late, KE_IE_TOL);
        fprintf(fp, "rate_Pmid_vs_Pslow,%s,rel=%.3e at_disp=%.2e (not P_end)\n",
                pass_rate ? "PASS" : "FAIL", rate_err, DISP_REF);
        fprintf(fp, "load_positive,%s,Pslow=%.3e\n",
                pass_load ? "PASS" : "FAIL", slow.P_end);
        fprintf(fp, "OVERALL,%s,smoke_A4\n", pass_all ? "PASS" : "FAIL");
        fclose(fp);
    }

    printf("[IRAZU_A4] Vslow KE/IE=%.3e P=%.3e\n", slow.ke_ie_late, slow.P_end);
    printf("[IRAZU_A4] Vmid  KE/IE=%.3e P=%.3e\n", mid.ke_ie_late, mid.P_end);
    printf("[IRAZU_A4] Vfast KE/IE=%.3e P=%.3e\n", fast.ke_ie_late, fast.P_end);
    printf("[IRAZU_A4] rate_err=%.3e  OVERALL %s\n",
           rate_err, pass_all ? "PASS" : "FAIL");

    free(sx0); free(sy0); free(sz0); free(nx0); free(ny0); free(nz0);
    free(tet_phys);
    prototype_finalize();
    return pass_all ? 0 : 1;
}
