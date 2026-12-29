/*
 * Irazu Strategy A — A8 post-peak via far-field FEM damage softening
 *
 * Literature basis (Irazu/FDEM BTS, e.g. Oliveira et al. 2020; Mahabadi;
 * Tatone & Grasselli): post-peak comes from continuum→discontinuum via
 * cohesive/crack-process softening, not from holding intact elastic FEM.
 * Strategy A has no CZM in far-field FEM; A8 uses a surrogate:
 *   damage d from strip FF breakage / y-extent
 *   scale FEM E, plate kn, and PF kn with d (Oliveira: contact softens too)
 *
 * Same pack/FF+PF as A6/A7. Through gate matches A7 (connected ±0.85 Rd;
 * pole ft ramp after y_ext/Rd≥0.50). Gates: through + post_peak soft.
 * OUT: Result/BR2_IRAZU_A8_FEM_DAMAGE/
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

#define OUT_DIR   "Result/BR2_IRAZU_A8_FEM_DAMAGE"
#define BAND_FRAC 0.25
#define U_LOAD    2.5e-4
#define T_RAMP    3.0e-3
#define DT_LOAD   2.0e-8
#define STEPS     250000
#define SAMPLE_EVERY 200
#define VTK_EVERY_EARLY 500
#define VTK_EVERY_POLE  10
#define VTK_MAX_FRAMES  800
#define POLE_SOFT_STEPS 2000
#define Y_FB_TOL  0.40
#define Y_THROUGH 0.85
#define POSTPEAK_FRAC 0.80
#define PEAK_HOLD_STEPS 500
/*
 * Literature: FDEM post-peak = capacity release; Irazu BTS also softens
 * near rock–platen (mode II). Surrogate: scale FEM E + plate kn + PF kn.
 */
#define DAMAGE_ALPHA  0.98
#define E_FLOOR_FRAC  0.02
#define KN_FLOOR_FRAC 0.02
#define FEM_STRESS_SIGN (-1.0)
#define PLATE_H_DISP 0.002

static const int FEM_SPECIMEN_IDS[2] = {1, 3};
static PlateContact *g_top, *g_bot;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\BR2_IRAZU_A8_FEM_DAMAGE mkdir Result\\BR2_IRAZU_A8_FEM_DAMAGE");
    system("if not exist Result\\BR2_IRAZU_A8_FEM_DAMAGE\\report mkdir Result\\BR2_IRAZU_A8_FEM_DAMAGE\\report");
    system("if not exist Result\\BR2_IRAZU_A8_FEM_DAMAGE\\curve mkdir Result\\BR2_IRAZU_A8_FEM_DAMAGE\\curve");
    system("if not exist Result\\BR2_IRAZU_A8_FEM_DAMAGE\\vtk mkdir Result\\BR2_IRAZU_A8_FEM_DAMAGE\\vtk");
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

static int count_ff_bonds(void)
{
    int b, n = 0;
    for (b = 0; b < bond_num; ++b)
        if (bond_is_ff(b)) n++;
    return n;
}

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
    printf("[A8] install FF=%d PF=%d PP=0 bond_num=%d\n", n_ff, n_pf, bond_num);
    return 0;
}

/* pole_blend: 0=hard poles, 1=soft (same schedule as A7). */
static void calibrate_and_ft(double E, double nu, double ft, double Rd,
                             double pole_blend)
{
    int b;
    if (pole_blend < 0.0) pole_blend = 0.0;
    if (pole_blend > 1.0) pole_blend = 1.0;
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        double Ri = sphere_radius[a], Rj = sphere_radius[c];
        double Rb = (Ri < Rj) ? Ri : Rj;
        double L0 = bond_L0[b], A, kn, ks, yf, hard, soft, ft_use;
        if (L0 <= 0.0 || Rb <= 0.0) continue;
        A = M_PI * Rb * Rb;
        kn = E * A / L0;
        ks = kn / (2.0 * (1.0 + nu));
        bond_kn[b] = kn;
        bond_ks[b] = ks;
        if (!bond_is_ff(b)) {
            bond_ft[b] = 0.0;
            continue;
        }
        yf = fabs(0.5 * (sphere_y[a] + sphere_y[c])) / (Rd > 0.0 ? Rd : 1.0);
        if (yf >= 0.85) {
            hard = 20.0; soft = 3.0;
        } else if (yf >= 0.70) {
            hard = 20.0; soft = 1.5;
        } else if (yf >= 0.40) {
            hard = 3.0; soft = 1.0;
        } else {
            hard = 1.0; soft = 1.0;
        }
        ft_use = ((1.0 - pole_blend) * hard + pole_blend * soft) * ft;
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

static int uf_find(int *parent, int x)
{
    while (parent[x] != x) {
        parent[x] = parent[parent[x]];
        x = parent[x];
    }
    return x;
}

static void uf_unite(int *parent, int a, int b)
{
    a = uf_find(parent, a);
    b = uf_find(parent, b);
    if (a != b) parent[b] = a;
}

/* Same through definition as A7. */
static int broken_ff_connected_through(double Rd, double thr,
                                       double *comp_ymin, double *comp_ymax,
                                       int *n_broken_out)
{
    int *parent = NULL;
    double *ylo = NULL, *yhi = NULL;
    int *blist = NULL;
    int b, i, j, n = 0, through = 0;
    double best_ylo = 0.0, best_yhi = 0.0, best_span = -1.0;
    double y_need = thr * (Rd > 0.0 ? Rd : 1.0);
    double Rlink, Rlink2;

    if (sphere_num <= 0) {
        if (n_broken_out) *n_broken_out = 0;
        if (comp_ymin) *comp_ymin = 0.0;
        if (comp_ymax) *comp_ymax = 0.0;
        return 0;
    }
    parent = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    ylo = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    yhi = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!parent || !ylo || !yhi) {
        free(parent); free(ylo); free(yhi);
        if (n_broken_out) *n_broken_out = 0;
        if (comp_ymin) *comp_ymin = 0.0;
        if (comp_ymax) *comp_ymax = 0.0;
        return 0;
    }
    for (i = 0; i < sphere_num; ++i) {
        parent[i] = -1;
        ylo[i] = 1e300;
        yhi[i] = -1e300;
    }
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        if (!bond_is_ff(b) || bond_active[b] != BOND_BROKEN) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (parent[a] < 0) parent[a] = a;
        if (parent[c] < 0) parent[c] = c;
        uf_unite(parent, a, c);
        n++;
    }
    Rlink = 4.0 * ((proto_sphere_radius > 0.0) ? proto_sphere_radius
                                               : BR2_IRAZU_SPHERE_R);
    Rlink2 = Rlink * Rlink;
    if (n > 1) {
        blist = (int *)malloc(sizeof(int) * (size_t)n);
        if (blist) {
            int nb = 0;
            for (b = 0; b < bond_num; ++b) {
                if (!bond_is_ff(b) || bond_active[b] != BOND_BROKEN) continue;
                blist[nb++] = b;
            }
            for (i = 0; i < nb; ++i) {
                int ai = bond_sphereA[blist[i]], bi = bond_sphereB[blist[i]];
                double mxi = 0.5 * (sphere_x[ai] + sphere_x[bi]);
                double myi = 0.5 * (sphere_y[ai] + sphere_y[bi]);
                double mzi = 0.5 * (sphere_z[ai] + sphere_z[bi]);
                for (j = i + 1; j < nb; ++j) {
                    int aj = bond_sphereA[blist[j]], bj = bond_sphereB[blist[j]];
                    double dx, dy, dz, d2;
                    double mxj = 0.5 * (sphere_x[aj] + sphere_x[bj]);
                    double myj = 0.5 * (sphere_y[aj] + sphere_y[bj]);
                    double mzj = 0.5 * (sphere_z[aj] + sphere_z[bj]);
                    dy = myi - myj;
                    if (dy > Rlink || dy < -Rlink) continue;
                    dx = mxi - mxj;
                    dz = mzi - mzj;
                    d2 = dx * dx + dy * dy + dz * dz;
                    if (d2 <= Rlink2)
                        uf_unite(parent, ai, aj);
                }
            }
            free(blist);
        }
    }
    for (b = 0; b < bond_num; ++b) {
        int a, r;
        double y;
        if (!bond_is_ff(b) || bond_active[b] != BOND_BROKEN) continue;
        a = bond_sphereA[b];
        y = 0.5 * (sphere_y[a] + sphere_y[bond_sphereB[b]]);
        r = uf_find(parent, a);
        if (y < ylo[r]) ylo[r] = y;
        if (y > yhi[r]) yhi[r] = y;
    }
    for (i = 0; i < sphere_num; ++i) {
        double span;
        if (parent[i] < 0 || parent[i] != i) continue;
        if (ylo[i] > yhi[i]) continue;
        span = yhi[i] - ylo[i];
        if (span > best_span) {
            best_span = span;
            best_ylo = ylo[i];
            best_yhi = yhi[i];
        }
        if (yhi[i] >= y_need && ylo[i] <= -y_need)
            through = 1;
    }
    if (through) {
        for (i = 0; i < sphere_num; ++i) {
            if (parent[i] < 0 || parent[i] != i) continue;
            if (yhi[i] >= y_need && ylo[i] <= -y_need) {
                best_ylo = ylo[i];
                best_yhi = yhi[i];
                break;
            }
        }
    }
    free(parent);
    free(ylo);
    free(yhi);
    if (n_broken_out) *n_broken_out = n;
    if (comp_ymin) *comp_ymin = (n > 0) ? best_ylo : 0.0;
    if (comp_ymax) *comp_ymax = (n > 0) ? best_yhi : 0.0;
    return through;
}

/* Surrogate FPZ/CZM damage: strip bond fraction and y-extent. */
static double crack_damage(int n_brk, int n_ff_tot, double y_ext_over_R)
{
    double db = 0.0, dy;
    if (n_ff_tot > 0) db = (double)n_brk / (double)n_ff_tot;
    dy = y_ext_over_R;
    if (dy < 0.0) dy = 0.0;
    if (dy > 1.0) dy = 1.0;
    if (db < 0.0) db = 0.0;
    if (db > 1.0) db = 1.0;
    return (db > dy) ? db : dy;
}

static double damage_scale(double d, double floor_frac)
{
    double s = 1.0 - DAMAGE_ALPHA * d;
    if (s < floor_frac) s = floor_frac;
    return s;
}

static double apply_fem_damage(double E0, double d)
{
    double Eeff = E0 * damage_scale(d, E_FLOOR_FRAC);
    fem_set_material(Eeff, BR2_MAT_NU, BR2_MAT_RHO);
    return Eeff;
}

/* Soften rock–platen penalty with damage (Oliveira: contact-zone softening). */
static void apply_plate_kn_damage(PlateContact *top, PlateContact *bot,
                                  double kn0, double d)
{
    double kn = kn0 * damage_scale(d, KN_FLOOR_FRAC);
    top->kn = kn;
    bot->kn = kn;
}

/* Soften immortal PF interface stiffness with continuum E_eff. */
static void apply_pf_stiffness_damage(double E_eff, double nu)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        double Ri, Rj, Rb, L0, A, kn, ks;
        if (bond_is_ff(b)) continue;
        a = bond_sphereA[b]; c = bond_sphereB[b];
        Ri = sphere_radius[a]; Rj = sphere_radius[c];
        Rb = (Ri < Rj) ? Ri : Rj;
        L0 = bond_L0[b];
        if (L0 <= 0.0 || Rb <= 0.0) continue;
        A = M_PI * Rb * Rb;
        kn = E_eff * A / L0;
        ks = kn / (2.0 * (1.0 + nu));
        bond_kn[b] = kn;
        bond_ks[b] = ks;
    }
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
    double P_end = 0.0, disp_end = 0.0, soft_ratio = 1.0;
    double y_fb = 0.0, x_fb = 0.0, y_ext_max = 0.0;
    double thru_ylo = 0.0, thru_yhi = 0.0;
    double dmg = 0.0, E_eff = BR2_MAT_E, kn0 = 0.0, kn_eff = 0.0;
    int n_proxy = 0, n_free = 0, n_orphan = 0, n_body = 0, n_excavate = 0;
    int n_ff_tot = 0;
    int step, i, n_brk = 0, n_new, fb_id = -1, fb_step = -1;
    int peak_step = -1, soft_step = -1, last_step = 0, got_soft = 0;
    int got_through = 0, through_step = -1;
    int pole_soft_start = -1, pole_blend_applied = -1;
    int pass_fb, pass_center, pass_expand, pass_through, pass_soft, pass_all;
    int vtk_steps[VTK_MAX_FRAMES], n_vtk = 0;
    int max_sph = 131072, max_tet = 262144, max_bond = 1048576;
    FILE *fp, *curve;
    char path[512];

    ensure_dirs();
    setvbuf(stdout, NULL, _IONBF, 0);
    printf("[IRAZU_A8] FEM damage softening (CZM surrogate) + post-peak\n");

    if (prototype_initialize(65536, max_tet, max_sph, max_bond) != 0) return 1;
    tet_phys = (int *)malloc(sizeof(int) * (size_t)max_tet);
    if (!tet_phys) { prototype_finalize(); return 1; }
    if (mesh_import_gmsh(BR2_IRAZU_MSH_STRIP_PATH, FEM_SPECIMEN_IDS, 2,
                         tet_phys) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    memset(&gcfg, 0, sizeof(gcfg));
    gcfg.specimen_phys_ids = FEM_SPECIMEN_IDS;
    gcfg.n_specimen_phys = 2;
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
    /* DEM strip = Gmsh DEMVoid (phys 2), skipped at import — planar FEM walls. */
    n_excavate = 0;
    printf("[A8] strip mesh: DEMVoid skipped at import (no centroid excavate)\n");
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
    calibrate_and_ft(BR2_MAT_E, BR2_MAT_NU, BR2_MAT_FT, Rd, 0.0);
    n_ff_tot = count_ff_bonds();
    printf("[A8] n_ff_tot=%d α=%.2f E_floor=%.2f kn_floor=%.2f\n",
           n_ff_tot, DAMAGE_ALPHA, E_FLOOR_FRAC, KN_FLOOR_FRAC);

    body_registry_irazu(bodies, &n_body);
    memset(&top, 0, sizeof(top));
    top.name = bodies[1].name; top.body_id = bodies[1].id;
    top.normal_sign = -1; top.face_y0 = plates.top_face_y0;
    kn0 = BR2_MAT_E * (2.0 * R);
    top.kn = kn0;
    top.x_lo = plates.x_lo; top.x_hi = plates.x_hi;
    memset(&bottom, 0, sizeof(bottom));
    bottom.name = bodies[2].name; bottom.body_id = bodies[2].id;
    bottom.normal_sign = 1; bottom.face_y0 = plates.bot_face_y0;
    bottom.kn = kn0;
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
        fprintf(curve, "step,time,disp,load,n_broken_ff,sigma_t,damage,E_eff,kn_eff\n");

    for (step = 0; step <= STEPS; ++step) {
        double sigma_t, ylo, yhi, yext;
        int n_end = 0;

        /* Damage only after connected through — early damage stalled the crack. */
        {
            double d_use = got_through ? dmg : 0.0;
            E_eff = apply_fem_damage(BR2_MAT_E, d_use);
            apply_plate_kn_damage(&top, &bottom, kn0, d_use);
            kn_eff = top.kn;
            apply_pf_stiffness_damage(E_eff, BR2_MAT_NU);
        }

        coupling_step(&wall, dem_damp, 0.98);
        n_new = bond_check_break(step);
        proto_time += proto_dt;
        last_step = step;

        P = plate_contact_load_avg(&top, &bottom);
        disp = fabs(top.cur_offset);
        n_brk = count_broken_ff();
        sigma_t = 2.0 * P / (M_PI * (2.0 * Rd) * t);
        P_end = P;
        disp_end = disp;

        broken_ff_y_extent(&ylo, &yhi, &n_end);
        yext = (n_end > 0)
            ? ((fabs(ylo) > fabs(yhi)) ? fabs(ylo) : fabs(yhi))
            : 0.0;
        if (yext > y_ext_max) y_ext_max = yext;

        dmg = crack_damage(n_brk, n_ff_tot, y_ext_max / Rd);

        if (P > P_peak) {
            P_peak = P;
            disp_peak = disp;
            sigma_t_peak = sigma_t;
            peak_step = step;
        }

        if (fb_id < 0 && n_new > 0) {
            for (i = 0; i < bond_num; ++i) {
                if (!bond_is_ff(i) || bond_active[i] != BOND_BROKEN) continue;
                if (bond_break_step[i] != step) continue;
                fb_id = i;
                fb_step = step;
                x_fb = 0.5 * (sphere_x[bond_sphereA[i]] + sphere_x[bond_sphereB[i]]);
                y_fb = 0.5 * (sphere_y[bond_sphereA[i]] + sphere_y[bond_sphereB[i]]);
                printf("[A8] first_break id=%d step=%d y/Rd=%.3f P=%.3e\n",
                       fb_id, fb_step, y_fb / Rd, P);
                break;
            }
        }

        if (fb_id >= 0 && (step % 1000 == 0 || n_new > 0 || step == STEPS)) {
            double cylo = 0.0, cyhi = 0.0;
            int n_conn = 0, conn = 0;
            if (pole_soft_start < 0 && y_ext_max / Rd >= 0.50) {
                pole_soft_start = step;
                printf("[A8] pole ft ramp start step=%d y_ext/Rd=%.3f "
                       "over %d steps\n",
                       step, y_ext_max / Rd, POLE_SOFT_STEPS);
            }
            conn = broken_ff_connected_through(Rd, Y_THROUGH, &cylo, &cyhi,
                                               &n_conn);
            thru_ylo = cylo;
            thru_yhi = cyhi;
            if (!got_through && conn) {
                got_through = 1;
                through_step = step;
                printf("[A8] through(connected) step=%d "
                       "comp_y/Rd=[%.3f,%.3f] y_ext/Rd=%.3f n_broken=%d\n",
                       through_step, thru_ylo / Rd, thru_yhi / Rd,
                       y_ext_max / Rd, n_brk);
            }
        }

        if (pole_soft_start >= 0) {
            double blend = (double)(step - pole_soft_start) /
                           (double)POLE_SOFT_STEPS;
            int blend_i;
            if (blend > 1.0) blend = 1.0;
            blend_i = (int)(blend * 100.0 + 0.5);
            if (blend_i != pole_blend_applied &&
                (step % 20 == 0 || blend >= 1.0 || step == pole_soft_start)) {
                calibrate_and_ft(BR2_MAT_E, BR2_MAT_NU, BR2_MAT_FT, Rd, blend);
                pole_blend_applied = blend_i;
            }
        }

        if (!got_soft && fb_id >= 0 && peak_step >= 0 &&
            step >= peak_step + PEAK_HOLD_STEPS &&
            P_peak > 0.0 && P <= POSTPEAK_FRAC * P_peak) {
            got_soft = 1;
            soft_step = step;
            printf("[A8] postpeak soft step=%d P=%.3e P_peak=%.3e ratio=%.3f "
                   "d=%.3f E=%.3e kn=%.3e\n",
                   soft_step, P, P_peak, P / P_peak, dmg, E_eff, kn_eff);
        }

        {
            int want = 0, every;
            if (step == 0) want = 1;
            if (fb_id >= 0) {
                if (step == fb_step) want = 1;
                if (pole_soft_start >= 0 && step >= pole_soft_start) {
                    every = VTK_EVERY_POLE;
                    if (step == pole_soft_start ||
                        (every > 0 &&
                         (step - pole_soft_start) % every == 0))
                        want = 1;
                } else {
                    every = VTK_EVERY_EARLY;
                    if (every > 0 && (step - fb_step) % every == 0)
                        want = 1;
                }
            }
            if (got_through && through_step == step) want = 1;
            if (got_soft && soft_step == step) want = 1;
            if (want && n_vtk < VTK_MAX_FRAMES &&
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
        }

        if (step % SAMPLE_EVERY == 0 || step == STEPS || n_new > 0 || got_soft) {
            if (curve)
                fprintf(curve, "%d,%.8e,%.8e,%.8e,%d,%.8e,%.8e,%.8e,%.8e\n",
                        step, proto_time, disp, P, n_brk, sigma_t, dmg, E_eff,
                        kn_eff);
            if (step % 10000 == 0)
                printf("[A8] step=%d disp=%.3e P=%.3e brk=%d d=%.3f kn=%.2e\n",
                       step, disp, P, n_brk, dmg, kn_eff);
        }

        if (got_soft && got_through)
            break;
    }
    if (curve) fclose(curve);

    if (n_vtk > 0 && vtk_steps[n_vtk - 1] != last_step && n_vtk < VTK_MAX_FRAMES) {
        vtk_timeline_write_irazu(OUT_DIR, last_step, 1, x0, y0, z0);
        snprintf(path, sizeof(path), "%s/vtk/Plates_step_%06d.vtk",
                 OUT_DIR, last_step);
        vtk_write_plates_flat(path,
                              plate_contact_face_y(&top),
                              plate_contact_face_y(&bottom),
                              top.x_lo, top.x_hi, 0.0, t, PLATE_H_DISP,
                              top.cur_offset, bottom.cur_offset);
        vtk_steps[n_vtk++] = last_step;
    }

    {
        double ylo, yhi, cylo = 0.0, cyhi = 0.0;
        int n_end = 0;
        broken_ff_y_extent(&ylo, &yhi, &n_end);
        y_ext_max = (n_end > 0)
            ? ((fabs(ylo) > fabs(yhi)) ? fabs(ylo) : fabs(yhi))
            : y_ext_max;
        n_brk = n_end;
        got_through = broken_ff_connected_through(Rd, Y_THROUGH, &cylo, &cyhi,
                                                  &n_end) ? 1 : got_through;
        thru_ylo = cylo;
        thru_yhi = cyhi;
        if (got_through && through_step < 0)
            through_step = last_step;
    }
    soft_ratio = (P_peak > 0.0) ? (P_end / P_peak) : 1.0;
    dmg = crack_damage(n_brk, n_ff_tot, y_ext_max / Rd);

    pass_fb = (fb_id >= 0 && n_brk >= 1);
    pass_center = pass_fb && (fabs(y_fb) / Rd < Y_FB_TOL);
    pass_expand = pass_fb && (y_ext_max / Rd > fabs(y_fb) / Rd + 0.02 ||
                              n_brk >= 3);
    pass_through = pass_fb && got_through &&
                   (thru_yhi / Rd >= Y_THROUGH) &&
                   (thru_ylo / Rd <= -Y_THROUGH);
    pass_soft = got_soft && (soft_ratio <= POSTPEAK_FRAC + 1.0e-9) &&
                (disp_end >= disp_peak - 1.0e-18);
    pass_all = pass_fb && pass_center && pass_expand && pass_through && pass_soft;

    fp = fopen(OUT_DIR "/report/a8_postpeak.csv", "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "P_peak,%.8e\n", P_peak);
        fprintf(fp, "disp_peak,%.8e\n", disp_peak);
        fprintf(fp, "sigma_t_peak,%.8e\n", sigma_t_peak);
        fprintf(fp, "peak_step,%d\n", peak_step);
        fprintf(fp, "P_end,%.8e\n", P_end);
        fprintf(fp, "disp_end,%.8e\n", disp_end);
        fprintf(fp, "soft_ratio,%.8e\n", soft_ratio);
        fprintf(fp, "soft_step,%d\n", soft_step);
        fprintf(fp, "damage_end,%.8e\n", dmg);
        fprintf(fp, "E_eff_end,%.8e\n", E_eff);
        fprintf(fp, "kn_eff_end,%.8e\n", kn_eff);
        fprintf(fp, "n_ff_tot,%d\n", n_ff_tot);
        fprintf(fp, "first_break_id,%d\n", fb_id);
        fprintf(fp, "first_break_step,%d\n", fb_step);
        fprintf(fp, "first_break_y_over_R,%.8e\n", y_fb / Rd);
        fprintf(fp, "n_broken_ff_end,%d\n", n_brk);
        fprintf(fp, "y_extent_max_over_R,%.8e\n", y_ext_max / Rd);
        fprintf(fp, "through_comp_ymin_over_R,%.8e\n", thru_ylo / Rd);
        fprintf(fp, "through_comp_ymax_over_R,%.8e\n", thru_yhi / Rd);
        fprintf(fp, "through_step,%d\n", through_step);
        fprintf(fp, "n_tet_excavated,%d\n", n_excavate);
        fprintf(fp, "last_step,%d\n", last_step);
        fprintf(fp, "vtk_frames,%d\n", n_vtk);
        fprintf(fp, "DAMAGE_ALPHA,%.8e\n", DAMAGE_ALPHA);
        fprintf(fp, "E_FLOOR_FRAC,%.8e\n", E_FLOOR_FRAC);
        fprintf(fp, "KN_FLOOR_FRAC,%.8e\n", KN_FLOOR_FRAC);
        fclose(fp);
    }
    fp = fopen(OUT_DIR "/report/a8_gates.csv", "w");
    if (fp) {
        fprintf(fp, "gate,result,note\n");
        fprintf(fp, "first_break,%s,id=%d n_broken=%d\n",
                pass_fb ? "PASS" : "FAIL", fb_id, n_brk);
        fprintf(fp, "center_origin,%s,|y|/Rd=%.3f\n",
                pass_center ? "PASS" : "FAIL", fabs(y_fb) / Rd);
        fprintf(fp, "crack_expand,%s,y_ext/Rd=%.3f\n",
                pass_expand ? "PASS" : "FAIL", y_ext_max / Rd);
        fprintf(fp, "through,%s,connected y/Rd=[%.3f,%.3f] thr=±%.2f\n",
                pass_through ? "PASS" : "FAIL",
                thru_ylo / Rd, thru_yhi / Rd, Y_THROUGH);
        fprintf(fp, "post_peak,%s,ratio=%.3f thr=%.2f soft_step=%d\n",
                pass_soft ? "PASS" : "FAIL", soft_ratio, POSTPEAK_FRAC, soft_step);
        fprintf(fp, "P_delta_obs,INFO,P_peak=%.3e P_end=%.3e d=%.3f E_eff=%.3e\n",
                P_peak, P_end, dmg, E_eff);
        fprintf(fp, "OVERALL,%s,A8_fem_damage\n",
                pass_all ? "PASS" : "FAIL");
        fclose(fp);
    }

    if (n_vtk > 0)
        printf("[IRAZU_A8] VTK frames=%d (early %d / pole %d; no pvd)\n",
               n_vtk, VTK_EVERY_EARLY, VTK_EVERY_POLE);
    printf("[IRAZU_A8] through connected y/Rd=[%.3f,%.3f] y_ext/Rd=%.3f\n",
           thru_ylo / Rd, thru_yhi / Rd, y_ext_max / Rd);
    printf("[IRAZU_A8] P_peak=%.3e P_end=%.3e soft=%.3f d=%.3f last=%d\n",
           P_peak, P_end, soft_ratio, dmg, last_step);
    printf("[IRAZU_A8] OVERALL %s\n", pass_all ? "PASS" : "FAIL");

    free(x0); free(y0); free(z0);
    free(sx0); free(sy0); free(sz0);
    free(tet_phys);
    prototype_finalize();
    return pass_all ? 0 : 1;
}
