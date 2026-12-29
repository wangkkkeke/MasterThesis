/*
 * Irazu Strategy A — A6 fracture smoke
 *
 * Same pack/identity as A2–A5. Bonds: FF material (breakable) + PF InterfaceBond
 * (immortal); no PP material bonds.
 * Load past A5; call bond_check_break each step.
 *
 * Gates (smoke):
 *   first_break exists
 *   |y_fb|/Rd < 0.40 (near center on load diameter)
 *   crack expands: later max |y|/Rd > |y_fb|/Rd (or n_broken grows after first)
 *   P–δ + σt=2P/(πDt) recorded
 *
 * OUT: Result/BR2_IRAZU_A6_FRACTURE/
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
#include "candidate_pair.h"
#include "interaction_build.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define OUT_DIR   "Result/BR2_IRAZU_A6_FRACTURE"
#define BAND_FRAC 0.25
#define U_LOAD    1.0e-4
#define T_RAMP    3.0e-3
#define DT_LOAD   2.0e-8
#define STEPS     60000
#define SAMPLE_EVERY 200
/* Sparse pre-break dumps (load VTK slow); dense only after first_break */
#define VTK_EVERY 20000
#define VTK_EVERY_POST 200
#define VTK_MAX_FRAMES 120
#define Y_FB_TOL  0.40
#define POST_BREAK_STEPS 15000
#define FEM_STRESS_SIGN (-1.0)
#define PLATE_H_DISP 0.002

static const int FEM_SPECIMEN_IDS[1] = {1};
static PlateContact *g_top, *g_bot;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\BR2_IRAZU_A6_FRACTURE mkdir Result\\BR2_IRAZU_A6_FRACTURE");
    system("if not exist Result\\BR2_IRAZU_A6_FRACTURE\\report mkdir Result\\BR2_IRAZU_A6_FRACTURE\\report");
    system("if not exist Result\\BR2_IRAZU_A6_FRACTURE\\curve mkdir Result\\BR2_IRAZU_A6_FRACTURE\\curve");
    system("if not exist Result\\BR2_IRAZU_A6_FRACTURE\\vtk mkdir Result\\BR2_IRAZU_A6_FRACTURE\\vtk");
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

static int bond_is_ff(int b)
{
    int a = bond_sphereA[b], c = bond_sphereB[b];
    return sphere_motion_mode[a] == MOTION_FREE &&
           sphere_motion_mode[c] == MOTION_FREE;
}

/* FF contact + PF interface; reject PP. */
static int install_ff_pf_bonds(double R)
{
    CandidateList cands;
    int i, j, n_ff = 0, n_pf = 0;
    double gap_tol = 0.05 * R;
    double rcut_pf = 2.2 * R;

    proto_sphere_radius = R;
    proto_bond_rcut = rcut_pf;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = gap_tol;
    bond_num = 0;

    if (candidate_list_init(&cands, proto_cap_bond) != 0) return -1;
    for (i = 0; i < sphere_num; ++i) {
        int mi = sphere_motion_mode[i];
        for (j = i + 1; j < sphere_num; ++j) {
            int mj = sphere_motion_mode[j];
            double dx, dy, dz, d, sumR, gap;
            int ff, pf;
            ff = (mi == MOTION_FREE && mj == MOTION_FREE);
            pf = ((mi == MOTION_PROXY && mj == MOTION_FREE) ||
                  (mi == MOTION_FREE && mj == MOTION_PROXY));
            if (!ff && !pf) continue;
            dx = sphere_x[i] - sphere_x[j];
            dy = sphere_y[i] - sphere_y[j];
            dz = sphere_z[i] - sphere_z[j];
            d = sqrt(dx * dx + dy * dy + dz * dz);
            sumR = sphere_radius[i] + sphere_radius[j];
            gap = d - sumR;
            if (ff) {
                if (gap > gap_tol) continue;
                if (candidate_list_push(&cands, i, j, d, gap,
                                        CAND_SRC_CONTACT) != 0) {
                    candidate_list_free(&cands);
                    return -1;
                }
                n_ff++;
            } else {
                if (d > rcut_pf) continue;
                if (candidate_list_push(&cands, i, j, d, gap,
                                        CAND_SRC_INTERFACE) != 0) {
                    candidate_list_free(&cands);
                    return -1;
                }
                n_pf++;
            }
        }
    }
    if (interaction_build_bonds_from_candidates(
            &cands, BUILD_POLICY_LEGACY_BOND_1TO1) != 0) {
        candidate_list_free(&cands);
        return -1;
    }
    candidate_list_free(&cands);
    printf("[A6] install FF=%d PF=%d PP=0 bond_num=%d\n", n_ff, n_pf, bond_num);
    return 0;
}

static void calibrate_and_ft(double E, double nu, double ft, double Rd)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        double Ri = sphere_radius[a], Rj = sphere_radius[c];
        double Rb = (Ri < Rj) ? Ri : Rj;
        double L0 = bond_L0[b], A, kn, ks, yf, ft_use;
        if (L0 <= 0.0 || Rb <= 0.0) continue;
        A = M_PI * Rb * Rb;
        kn = E * A / L0;
        ks = kn / (2.0 * (1.0 + nu));
        bond_kn[b] = kn;
        bond_ks[b] = ks;
        if (!bond_is_ff(b)) {
            bond_ft[b] = 0.0; /* PF immortal */
            continue;
        }
        /* Brazilian BPM: strengthen polar FF so nucleation prefers midspan */
        yf = fabs(0.5 * (sphere_y[a] + sphere_y[c])) / (Rd > 0.0 ? Rd : 1.0);
        if (yf >= 0.70)
            ft_use = 20.0 * ft; /* polar */
        else if (yf >= 0.40)
            ft_use = 3.0 * ft;  /* mid */
        else
            ft_use = ft;        /* core */
        bond_ft[b] = ft_use * A;
    }
}

static int count_broken_ff(void)
{
    int b, n = 0;
    for (b = 0; b < bond_num; ++b) {
        if (!bond_is_ff(b)) continue;
        if (bond_active[b] == BOND_BROKEN) n++;
    }
    return n;
}

static void broken_ff_y_extent(double *ymin, double *ymax, int *n_out)
{
    int b, n = 0;
    double ylo = 1e300, yhi = -1e300;
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        double y;
        if (!bond_is_ff(b) || bond_active[b] != BOND_BROKEN) continue;
        a = bond_sphereA[b]; c = bond_sphereB[b];
        y = 0.5 * (sphere_y[a] + sphere_y[c]);
        if (y < ylo) ylo = y;
        if (y > yhi) yhi = y;
        n++;
    }
    *ymin = (n > 0) ? ylo : 0.0;
    *ymax = (n > 0) ? yhi : 0.0;
    if (n_out) *n_out = n;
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
    double P, disp, P_peak = 0.0, disp_peak = 0.0, sigma_t_peak = 0.0;
    double y_fb = 0.0, x_fb = 0.0, y_ext_max = 0.0;
    int n_proxy = 0, n_free = 0, n_orphan = 0, n_body = 0, n_excavate = 0;
    int step, i, n_brk = 0, n_new, fb_id = -1, fb_step = -1;
    int stop_step = STEPS, last_step = 0;
    int pass_fb, pass_center, pass_expand, pass_all;
    int vtk_steps[VTK_MAX_FRAMES], n_vtk = 0, vtk_every;
    int max_sph = 131072, max_tet = 262144, max_bond = 1048576;
    FILE *fp, *curve;
    char path[512];

    ensure_dirs();
    setvbuf(stdout, NULL, _IONBF, 0);
    printf("[IRAZU_A6] fracture smoke FF breakable + PF immortal\n");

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
    /* Strategy A fracture: dig FEM stiffness out of FREE/DEM strip (not B). */
    n_excavate = geometry_mask_excavate_dem_tets(&mask);
    if (n_excavate < 0) {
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

    proto_bond_mech_law = BOND_MECH_SPRING_CENTER;
    if (install_ff_pf_bonds(R) != 0 || bond_create() != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    calibrate_and_ft(BR2_MAT_E, BR2_MAT_NU, BR2_MAT_FT, Rd);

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
        free(sx0); free(sy0); free(sz0); free(tet_phys);
        prototype_finalize(); return 1;
    }
    x0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    y0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    z0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    if (!x0 || !y0 || !z0) {
        free(x0); free(y0); free(z0);
        free(sx0); free(sy0); free(sz0); free(tet_phys);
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

    snprintf(path, sizeof(path), "%s/curve/pd_hist.csv", OUT_DIR);
    curve = fopen(path, "w");
    if (curve)
        fprintf(curve, "step,time,disp,load,n_broken_ff,sigma_t\n");

    for (step = 0; step <= STEPS; ++step) {
        double sigma_t;
        coupling_step(&wall, dem_damp, 0.98);
        n_new = bond_check_break(step);
        proto_time += proto_dt;
        last_step = step;

        P = plate_contact_load_avg(&top, &bottom);
        disp = fabs(top.cur_offset);
        n_brk = count_broken_ff();
        sigma_t = 2.0 * P / (M_PI * (2.0 * Rd) * t);

        if (P > P_peak) {
            P_peak = P;
            disp_peak = disp;
            sigma_t_peak = sigma_t;
        }

        if (fb_id < 0 && n_new > 0) {
            for (i = 0; i < bond_num; ++i) {
                if (!bond_is_ff(i) || bond_active[i] != BOND_BROKEN) continue;
                if (bond_break_step[i] != step) continue;
                fb_id = i;
                fb_step = step;
                x_fb = 0.5 * (sphere_x[bond_sphereA[i]] + sphere_x[bond_sphereB[i]]);
                y_fb = 0.5 * (sphere_y[bond_sphereA[i]] + sphere_y[bond_sphereB[i]]);
                stop_step = step + POST_BREAK_STEPS;
                if (stop_step > STEPS) stop_step = STEPS;
                printf("[A6] first_break id=%d step=%d y/Rd=%.3f P=%.3e\n",
                       fb_id, fb_step, y_fb / Rd, P);
                break;
            }
        }

        vtk_every = (fb_id >= 0) ? VTK_EVERY_POST : VTK_EVERY;
        if (vtk_timeline_want(step, stop_step, vtk_every) && n_vtk < VTK_MAX_FRAMES &&
            (n_vtk == 0 || vtk_steps[n_vtk - 1] != step)) {
            vtk_timeline_write_irazu(OUT_DIR, step, 1, x0, y0, z0);
            snprintf(path, sizeof(path), "%s/vtk/Plates_step_%06d.vtk",
                     OUT_DIR, step);
            vtk_write_plates_flat(path,
                                  plate_contact_face_y(&top),
                                  plate_contact_face_y(&bottom),
                                  top.x_lo, top.x_hi, 0.0, t, PLATE_H_DISP,
                                  top.cur_offset, bottom.cur_offset);
            vtk_steps[n_vtk++] = step;
        }

        if (step % SAMPLE_EVERY == 0 || step == STEPS || n_new > 0) {
            if (curve)
                fprintf(curve, "%d,%.8e,%.8e,%.8e,%d,%.8e\n",
                        step, proto_time, disp, P, n_brk, sigma_t);
            if (step % 5000 == 0)
                printf("[A6] step=%d disp=%.3e P=%.3e broken_ff=%d\n",
                       step, disp, P, n_brk);
        }

        if (fb_id >= 0 && step >= stop_step)
            break;
    }
    if (curve) fclose(curve);
    /* Ensure end frame if last dump missed stop_step */
    if (n_vtk > 0 && vtk_steps[n_vtk - 1] != last_step && n_vtk < VTK_MAX_FRAMES) {
        if (vtk_timeline_write_irazu(OUT_DIR, last_step, 1, x0, y0, z0) == 0) {
            snprintf(path, sizeof(path), "%s/vtk/Plates_step_%06d.vtk",
                     OUT_DIR, last_step);
            vtk_write_plates_flat(path,
                                  plate_contact_face_y(&top),
                                  plate_contact_face_y(&bottom),
                                  top.x_lo, top.x_hi, 0.0, t, PLATE_H_DISP,
                                  top.cur_offset, bottom.cur_offset);
            vtk_steps[n_vtk++] = last_step;
        }
    }

    {
        double ylo, yhi;
        int n_end = 0;
        broken_ff_y_extent(&ylo, &yhi, &n_end);
        y_ext_max = (n_end > 0)
            ? ((fabs(ylo) > fabs(yhi)) ? fabs(ylo) : fabs(yhi))
            : 0.0;
        n_brk = n_end;
    }

    pass_fb = (fb_id >= 0 && n_brk >= 1);
    pass_center = pass_fb && (fabs(y_fb) / Rd < Y_FB_TOL);
    pass_expand = pass_fb && (y_ext_max / Rd > fabs(y_fb) / Rd + 0.02 ||
                              n_brk >= 3);
    pass_all = pass_fb && pass_center && pass_expand && (P_peak > 0.0);

    fp = fopen(OUT_DIR "/report/a6_fracture.csv", "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "P_peak,%.8e\n", P_peak);
        fprintf(fp, "disp_peak,%.8e\n", disp_peak);
        fprintf(fp, "sigma_t_peak,%.8e\n", sigma_t_peak);
        fprintf(fp, "P_ana,%.8e\n", BR2_IRAZU_P_ANA);
        fprintf(fp, "first_break_id,%d\n", fb_id);
        fprintf(fp, "first_break_step,%d\n", fb_step);
        fprintf(fp, "first_break_x,%.8e\n", x_fb);
        fprintf(fp, "first_break_y,%.8e\n", y_fb);
        fprintf(fp, "first_break_y_over_R,%.8e\n", y_fb / Rd);
        fprintf(fp, "n_broken_ff_end,%d\n", n_brk);
        fprintf(fp, "y_extent_max_over_R,%.8e\n", y_ext_max / Rd);
        fprintf(fp, "n_proxy,%d\n", n_proxy);
        fprintf(fp, "n_free,%d\n", n_free);
        fprintf(fp, "n_tet_excavated,%d\n", n_excavate);
        fclose(fp);
    }
    fp = fopen(OUT_DIR "/report/first_break.csv", "w");
    if (fp) {
        fprintf(fp, "bond_id,step,x,y,y_over_R,P\n");
        if (fb_id >= 0)
            fprintf(fp, "%d,%d,%.8e,%.8e,%.8e,%.8e\n",
                    fb_id, fb_step, x_fb, y_fb, y_fb / Rd,
                    plate_contact_load_avg(&top, &bottom));
        fclose(fp);
    }
    fp = fopen(OUT_DIR "/report/a6_gates.csv", "w");
    if (fp) {
        fprintf(fp, "gate,result,note\n");
        fprintf(fp, "first_break,%s,id=%d n_broken=%d\n",
                pass_fb ? "PASS" : "FAIL", fb_id, n_brk);
        fprintf(fp, "center_origin,%s,|y|/Rd=%.3f tol=%.2f\n",
                pass_center ? "PASS" : "FAIL", fabs(y_fb) / Rd, Y_FB_TOL);
        fprintf(fp, "crack_expand,%s,y_ext/Rd=%.3f n_broken=%d\n",
                pass_expand ? "PASS" : "FAIL", y_ext_max / Rd, n_brk);
        fprintf(fp, "P_delta_obs,INFO,P_peak=%.3e sigma_t=%.3e P_ana=%.3e\n",
                P_peak, sigma_t_peak, BR2_IRAZU_P_ANA);
        fprintf(fp, "OVERALL,%s,smoke_A6_fracture\n",
                pass_all ? "PASS" : "FAIL");
        fclose(fp);
    }

    if (n_vtk > 0)
        printf("[IRAZU_A6] VTK frames=%d "
               "(Particle+Mesh+Crack+CrackParticle+Plates; no pvd)\n",
               n_vtk);

    printf("[IRAZU_A6] P_peak=%.3e sigma_t=%.3e broken=%d y_fb/Rd=%.3f\n",
           P_peak, sigma_t_peak, n_brk, y_fb / Rd);
    printf("[IRAZU_A6] OVERALL %s\n", pass_all ? "PASS" : "FAIL");

    free(x0); free(y0); free(z0);
    free(sx0); free(sy0); free(sz0);
    free(tet_phys);
    prototype_finalize();
    return pass_all ? 0 : 1;
}
