/*
 * BR2 D3 Irazu strip — Brazilian fracture (L spring / P parallel).
 * Pack: strip gsettle. Mesh: disk_irazu51_strip (planar x=+-band FEM).
 * Bonds: FF only. No P7/P8.
 * A8 surrogate: damage from bond break + y-extent softens FEM E, plate kn,
 * and remaining FF stiffness (PF analogue on strip).
 * (far-field elastic bypass otherwise blocks post-peak).
 * OUT: Result/BR2_D3_STRIP_FRAC_IRAZU51_{L|P}/
 * Env: BR2_BOND_TRACK=L|P ; BR2_STRIP_GEOM_ONLY=1 → mesh/pack VTK then exit
 *      BR2_NO_VTK=1 → curve/report only (do not write/overwrite vtk/)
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
#include "sphere_pack_clip.h"
#include "sphere_pack_strip_gsettle.h"
#include "body_types.h"
#include "contact_plate.h"
#include "coupling_step.h"
#include "fem_setup.h"
#include "vtk_detail.h"
#include "br2_3d_irazu_spec.h"
#include "candidate_pair.h"
#include "interaction_build.h"
#include "bond_pb.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define BAND_FRAC 0.25
#define SPHERE_R  0.00075
#define GAP_TOL_REL 0.05
#define U_LOAD    2.5e-4 /* align A8: more diametral drive for through-crack */
#define T_RAMP    3.0e-3
#define DT_LOAD   2.0e-8
#define STEPS     250000
#define SAMPLE_EVERY 200
#define Y_FB_TOL  0.40
#define X_FB_TOL  0.15
#define POSTPEAK_FRAC 0.80
#define PEAK_HOLD_STEPS 500 /* align A8 */
/* Soft only after meaningful crack (avoid first-break load wiggle). */
#define SOFT_MIN_YEXT 0.35
#define SOFT_MIN_BRK  20
/* After soft: run until through, then POST_THROUGH for full crack film. */
#define POST_SOFT_STEPS 100000
#define POST_THROUGH_STEPS 5000 /* settle under held disp after through */
/*
 * VTK by crack progress (not wall-clock): dump when +VTK_BRK_EVERY bonds break,
 * with step floor/ceiling so film neither floods nor stalls.
 * Before first break: sparse pre-crack frames (large spacing).
 */
#define VTK_PRE_EVERY 5000  /* pre-crack: step 0, 5000, 10000, ... */
#define VTK_BRK_EVERY 40
#define VTK_STEP_MIN  25
#define VTK_STEP_MAX  600
#define PLATE_H_DISP   0.002
#define Y_THROUGH_TOL  0.85   /* span/D and pole reach */
#define Y_COVER_ABS    0.90   /* cover bins inside |y|/Rd <= this */
#define Y_COVER_FRAC   1.00   /* all bins nonempty — L/P same gate */
#define Y_COVER_BINS   20
/* A8 CZM surrogate — scale far-field FEM + platen with crack damage */
#define DAMAGE_ALPHA  0.98
#define E_FLOOR_FRAC  0.02
#define KN_FLOOR_FRAC 0.02
#define FT_FLOOR_FRAC 0.02

static char g_out_dir[256];
static PlateContact *g_top, *g_bot;
static int g_track_p; /* 0=L spring, 1=P parallel */
static int g_no_vtk;  /* BR2_NO_VTK=1: skip all vtk writes */
static double *g_nx0, *g_ny0, *g_nz0;
static int *g_tet_phys = NULL;
static double g_plate_z0, g_plate_z1;

/* VERIF_S5: P_dem = 0.5*(|R_top.reaction_dem|+|R_bot.reaction_dem|) */
static double plate_p_dem(const PlateContact *a, const PlateContact *b)
{
    return 0.5 * (fabs(a->reaction_dem) + fabs(b->reaction_dem));
}
static double plate_p_fem(const PlateContact *a, const PlateContact *b)
{
    return 0.5 * (fabs(a->reaction_fem) + fabs(b->reaction_fem));
}
static double *g_ft0 = NULL; /* bond Ft0 after calibrate (capacity damage) */
static double *g_sig0 = NULL;
static double *g_tau0 = NULL;
static double *g_kn0 = NULL;
static double *g_ks0 = NULL;
static double *g_pb_kn0 = NULL;
static double *g_pb_ks0 = NULL;

static const int FEM_SPECIMEN_IDS[2] = {1, 3}; /* RightFEM + LeftFEM (strip msh) */

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    {
        char cmd[384];
        snprintf(cmd, sizeof(cmd), "if not exist %s mkdir %s", g_out_dir,
                 g_out_dir);
        system(cmd);
        snprintf(cmd, sizeof(cmd), "if not exist %s\\report mkdir %s\\report",
                 g_out_dir, g_out_dir);
        system(cmd);
        snprintf(cmd, sizeof(cmd), "if not exist %s\\curve mkdir %s\\curve",
                 g_out_dir, g_out_dir);
        system(cmd);
        snprintf(cmd, sizeof(cmd), "if not exist %s\\vtk mkdir %s\\vtk",
                 g_out_dir, g_out_dir);
        system(cmd);
    }
#else
    {
        char cmd[384];
        snprintf(cmd, sizeof(cmd), "mkdir -p %s/report %s/curve %s/vtk",
                 g_out_dir, g_out_dir, g_out_dir);
        system(cmd);
    }
#endif
}

static void body_registry_irazu(ProtoBody *out, int *n_out)
{
    ProtoBody *b;
    *n_out = 3;
    b = &out[0];
    b->id = 0;
    b->type = BODY_SPECIMEN;
    b->name = "Specimen";
    b->n_phys = 2;
    b->phys_ids[0] = 1;
    b->phys_ids[1] = 3;
    b->tet_count = 0;
    b->allow_sphere = 1;
    b->allow_bond = 1;
    b = &out[1];
    b->id = 1;
    b->type = BODY_RIGID;
    b->name = "TopPlate";
    b->n_phys = 1;
    b->phys_ids[0] = 5;
    b->tet_count = 0;
    b->allow_sphere = 0;
    b->allow_bond = 0;
    b = &out[2];
    b->id = 2;
    b->type = BODY_RIGID;
    b->name = "BottomPlate";
    b->n_phys = 1;
    b->phys_ids[0] = 4;
    b->tet_count = 0;
    b->allow_sphere = 0;
    b->allow_bond = 0;
}

static void plates_advance(void)
{
    plate_contact_advance(g_top, proto_time);
    plate_contact_advance(g_bot, proto_time);
}

/* Option A: freeze platen offsets at current values (no further u advance). */
static void plates_hold_current_disp(void)
{
    if (!g_top || !g_bot) return;
    plate_contact_set_ramp(g_top, g_top->cur_offset, 0.0);
    plate_contact_set_ramp(g_bot, g_bot->cur_offset, 0.0);
    /* Keep displayed offsets exactly at freeze values. */
    g_top->cur_offset = g_top->disp_max;
    g_bot->cur_offset = g_bot->disp_max;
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

/* Wrapper around shared vtk_write_plates_flat (no .pvd). */
static int write_plates_now(const char *path)
{
    if (!path || !g_top || !g_bot) return -1;
    return vtk_write_plates_flat(path,
                                 plate_contact_face_y(g_top),
                                 plate_contact_face_y(g_bot),
                                 g_top->x_lo, g_top->x_hi,
                                 g_plate_z0, g_plate_z1, PLATE_H_DISP,
                                 g_top->cur_offset, g_bot->cur_offset);
}

/* Pre-crack: sparse time samples. Post-crack: ~equal bond advance per frame. */
static int vtk_want_progress(int step, int fb_step, int soft_step, int stop_step,
                             int through_step, int n_brk, int last_vtk_step,
                             int last_vtk_brk)
{
    int dstep, dbrk;
    /* Before first break: large spacing only. */
    if (fb_step < 0) {
        if (step == 0) return 1;
        if (VTK_PRE_EVERY > 0 && (step % VTK_PRE_EVERY) == 0) return 1;
        return 0;
    }
    if (step < fb_step) return 0;
    if (step == fb_step || step == soft_step || step == stop_step) return 1;
    if (through_step >= 0 && step == through_step) return 1;
    if (last_vtk_step < 0) return 1;
    dstep = step - last_vtk_step;
    dbrk = n_brk - last_vtk_brk;
    if (dstep < VTK_STEP_MIN) return 0;
    if (dbrk >= VTK_BRK_EVERY) return 1;
    if (dstep >= VTK_STEP_MAX) return 1;
    return 0;
}

static void vtk_dump_frame(int step)
{
    char path[512];
    /* Mesh + all particles + crack + plates (full scene each frame). */
    if (g_tet_phys && g_nx0 && g_ny0 && g_nz0) {
        snprintf(path, sizeof(path), "%s/vtk/Mesh_step_%06d.vtk", g_out_dir,
                 step);
        vtk_write_mesh_region(path, g_tet_phys, g_nx0, g_ny0, g_nz0);
    }
    snprintf(path, sizeof(path), "%s/vtk/Particle_step_%06d.vtk", g_out_dir,
             step);
    vtk_write_spheres(path);
    snprintf(path, sizeof(path), "%s/vtk/Crack_step_%06d.vtk", g_out_dir, step);
    vtk_write_broken_bonds(path);
    snprintf(path, sizeof(path), "%s/vtk/CrackParticle_step_%06d.vtk", g_out_dir,
             step);
    vtk_write_spheres_broken(path);
    snprintf(path, sizeof(path), "%s/vtk/Plates_step_%06d.vtk", g_out_dir, step);
    write_plates_now(path);
}
static void dem_damp(double a)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        sphere_vx[i] *= a;
        sphere_vy[i] *= a;
        sphere_vz[i] *= a;
    }
}

static int install_ff_bonds(void)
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
    printf("[STRIP_FRAC] FF_cand=%d n_bond=%d\n", n_ff, bond_num);
    return (bond_num > 0) ? 0 : -1;
}

static void calibrate_L_and_ft(double E, double nu, double ft, double Rd)
{
    int b;
    proto_bond_mech_law = BOND_MECH_SPRING_CENTER;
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
        /* Same polar strengthening as IRAZU A6: prefer midspan nucleation. */
        yf = fabs(0.5 * (sphere_y[a] + sphere_y[c])) / (Rd > 0.0 ? Rd : 1.0);
        if (yf >= 0.70)
            ft_use = 20.0 * ft;
        else if (yf >= 0.40)
            ft_use = 3.0 * ft;
        else
            ft_use = ft;
        bond_ft[b] = ft_use * A;
    }
}

static int calibrate_P_and_ft(double E, double nu, double ft, double Rd)
{
    int b;
    proto_bond_mech_law = BOND_MECH_PARALLEL_MIN;
    if (bond_pb_calibrate_all(E, nu) != 0) return -1;
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        double Rb = bond_Rb ? bond_Rb[b] : 0.0;
        double A = bond_A ? bond_A[b] : 0.0;
        double yf, ft_use, sig_use;
        if (Rb <= 0.0 || A <= 0.0) continue;
        yf = fabs(0.5 * (sphere_y[a] + sphere_y[c])) / (Rd > 0.0 ? Rd : 1.0);
        if (yf >= 0.70)
            ft_use = 20.0 * ft;
        else if (yf >= 0.42 && yf <= 0.58)
            /* No pre-weaken (0.7 pulled first_break off-center); fill via post-peak floor. */
            ft_use = 1.0 * ft;
        else if (yf >= 0.40)
            ft_use = 3.0 * ft;
        else
            ft_use = ft;
        sig_use = ft_use; /* σt scaled same as A6 force capacity */
        if (bond_sig_c) bond_sig_c[b] = sig_use;
        if (bond_tau_c) bond_tau_c[b] = 2.0 * sig_use;
        bond_ft[b] = ft_use * A;
    }
    printf("[STRIP_FRAC] P Ft: polar20 mid3 gap1.0x(|y|/Rd 0.42-0.58) core1\n");
    return 0;
}

static int count_broken(void)
{
    int b, n = 0;
    for (b = 0; b < bond_num; ++b)
        if (bond_active[b] == BOND_BROKEN) n++;
    return n;
}

static void broken_y_extent(double *ymin, double *ymax, int *n_out)
{
    int b, n = 0;
    double ylo = 1e300, yhi = -1e300;
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        double y;
        if (bond_active[b] != BOND_BROKEN) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        y = 0.5 * (sphere_y[a] + sphere_y[c]);
        if (y < ylo) ylo = y;
        if (y > yhi) yhi = y;
        n++;
    }
    *ymin = (n > 0) ? ylo : 0.0;
    *ymax = (n > 0) ? yhi : 0.0;
    if (n_out) *n_out = n;
}

/* Fraction of y-bins in [-Y_COVER_ABS*Rd, +Y_COVER_ABS*Rd] that contain ≥1 break. */
static double broken_y_cover_frac(double Rd)
{
    int bins[Y_COVER_BINS];
    int b, k, filled = 0, nb = Y_COVER_BINS;
    double y_lim, width;
    if (Rd <= 0.0 || nb <= 0) return 0.0;
    y_lim = Y_COVER_ABS * Rd;
    width = 2.0 * y_lim;
    for (k = 0; k < nb; ++k) bins[k] = 0;
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        double y, t;
        if (bond_active[b] != BOND_BROKEN) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        y = 0.5 * (sphere_y[a] + sphere_y[c]);
        if (y < -y_lim || y > y_lim) continue;
        t = (y + y_lim) / width;
        k = (int)(t * (double)nb);
        if (k < 0) k = 0;
        if (k >= nb) k = nb - 1;
        bins[k] = 1;
    }
    for (k = 0; k < nb; ++k)
        if (bins[k]) filled++;
    return (double)filled / (double)nb;
}

/* Surrogate FPZ/CZM damage: strip bond fraction and y-extent (A8). */
static double crack_damage(int n_brk, int n_bond_tot, double y_ext_over_R)
{
    double db = 0.0, dy;
    if (n_bond_tot > 0) db = (double)n_brk / (double)n_bond_tot;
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

static void apply_plate_kn_damage(PlateContact *top, PlateContact *bot,
                                  double kn0, double d)
{
    double kn = kn0 * damage_scale(d, KN_FLOOR_FRAC);
    top->kn = kn;
    bot->kn = kn;
}

/* Soften remaining FF stiffness with damage.
 * L: rebuild from E_eff (A8 PF analogue).
 * P: scale calibrated pb kn/ks (do not replace with spring formula). */
static void apply_ff_stiffness_damage(double E_eff, double nu, double d)
{
    int b;
    double s = damage_scale(d, KN_FLOOR_FRAC);
    if (g_track_p) {
        if (!g_kn0) return;
        for (b = 0; b < bond_num; ++b) {
            if (bond_active[b] != BOND_ACTIVE) continue;
            bond_kn[b] = g_kn0[b] * s;
            bond_ks[b] = g_ks0[b] * s;
            if (g_pb_kn0 && bond_pb_kn) bond_pb_kn[b] = g_pb_kn0[b] * s;
            if (g_pb_ks0 && bond_pb_ks) bond_pb_ks[b] = g_pb_ks0[b] * s;
        }
        return;
    }
    (void)d;
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        double Ri, Rj, Rb, L0, A, kn, ks;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        Ri = sphere_radius[a];
        Rj = sphere_radius[c];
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

/* Soften remaining FF tensile/shear capacity with damage (displacement softening).
 * After nucleation, L may extra-release mid/polar capacity (A6 wall).
 * P (diag): after soft, do NOT dump polar/gap Ft to floor — only uniform s(d). */
static void apply_ff_capacity_damage(double d, double Rd, int favor_through)
{
    double s = damage_scale(d, FT_FLOOR_FRAC);
    int b;
    if (!g_ft0) return;
    for (b = 0; b < bond_num; ++b) {
        double s_use = s, yf;
        int a, c;
        if (bond_active[b] != BOND_ACTIVE) continue;
        if (favor_through && Rd > 0.0) {
            a = bond_sphereA[b];
            c = bond_sphereB[b];
            yf = fabs(0.5 * (sphere_y[a] + sphere_y[c])) / Rd;
            if (g_track_p) {
                /* P diag: no polar/gap FT_FLOOR dump (was cascade source). */
                (void)yf;
            } else if (yf >= 0.70) {
                s_use = s * s * s;
                if (s_use < FT_FLOOR_FRAC) s_use = FT_FLOOR_FRAC;
            } else if (yf >= 0.40) {
                s_use = s * s;
                if (s_use < FT_FLOOR_FRAC) s_use = FT_FLOOR_FRAC;
            }
        }
        bond_ft[b] = g_ft0[b] * s_use;
        if (g_sig0 && bond_sig_c) bond_sig_c[b] = g_sig0[b] * s_use;
        if (g_tau0 && bond_tau_c) bond_tau_c[b] = g_tau0[b] * s_use;
    }
}

static int snapshot_bond_capacity0(void)
{
    int b;
    free(g_ft0);
    free(g_sig0);
    free(g_tau0);
    free(g_kn0);
    free(g_ks0);
    free(g_pb_kn0);
    free(g_pb_ks0);
    g_ft0 = (double *)malloc(sizeof(double) * (size_t)bond_num);
    g_sig0 = (double *)malloc(sizeof(double) * (size_t)bond_num);
    g_tau0 = (double *)malloc(sizeof(double) * (size_t)bond_num);
    g_kn0 = (double *)malloc(sizeof(double) * (size_t)bond_num);
    g_ks0 = (double *)malloc(sizeof(double) * (size_t)bond_num);
    g_pb_kn0 = (double *)malloc(sizeof(double) * (size_t)bond_num);
    g_pb_ks0 = (double *)malloc(sizeof(double) * (size_t)bond_num);
    if (!g_ft0 || !g_sig0 || !g_tau0 || !g_kn0 || !g_ks0 || !g_pb_kn0 ||
        !g_pb_ks0) {
        free(g_ft0); free(g_sig0); free(g_tau0);
        free(g_kn0); free(g_ks0); free(g_pb_kn0); free(g_pb_ks0);
        g_ft0 = g_sig0 = g_tau0 = NULL;
        g_kn0 = g_ks0 = g_pb_kn0 = g_pb_ks0 = NULL;
        return -1;
    }
    for (b = 0; b < bond_num; ++b) {
        g_ft0[b] = bond_ft[b];
        g_sig0[b] = bond_sig_c ? bond_sig_c[b] : 0.0;
        g_tau0[b] = bond_tau_c ? bond_tau_c[b] : 0.0;
        g_kn0[b] = bond_kn[b];
        g_ks0[b] = bond_ks[b];
        g_pb_kn0[b] = bond_pb_kn ? bond_pb_kn[b] : 0.0;
        g_pb_ks0[b] = bond_pb_ks ? bond_pb_ks[b] : 0.0;
    }
    return 0;
}

int main(void)
{
    int *tet_phys = NULL;
    GeometryExtractConfig gcfg;
    ProtoGeometryContext gctx;
    PlateFacePair plates;
    StripGSettleConfig scfg;
    StripGSettleReport srep;
    ParticlePackReport pvr;
    ProtoBody bodies[PROTO_MAX_BODY];
    PlateContact top, bottom;
    CouplingWallOps wall;
    const char *tr;
    const char *geom_only;
    double Rd = BR2_IRAZU_R_M, t = BR2_IRAZU_T_M, R = SPHERE_R;
    double band_half = BAND_FRAC * Rd;
    double P, disp, P_peak = 0.0, disp_peak = 0.0, sigma_t_peak = 0.0;
    double P_dem = 0.0, P_fem = 0.0, P_dem_peak = 0.0, P_fem_at_dem_peak = 0.0;
    double P_end = 0.0, disp_end = 0.0, soft_ratio = 1.0, soft_ratio_at_soft = 1.0;
    double y_fb = 0.0, x_fb = 0.0, r_fb = 0.0, y_ext_max = 0.0;
    double y_span_max = 0.0, y_cover_max = 0.0;
    double dmg = 0.0, E_eff = BR2_MAT_E, kn0 = 0.0, kn_eff = 0.0;
    int n_body = 0, step, i, n_brk = 0, n_new, fb_id = -1, fb_step = -1;
    int n_bond_tot = 0;
    int peak_step = -1, soft_step = -1, last_step = 0, got_soft = 0;
    int peak_step_dem = -1;
    int through_step = -1, got_through = 0;
    int stop_step = STEPS;
    int last_vtk_step = -1, last_vtk_brk = 0, n_vtk_frames = 0;
    int pass_fb, pass_center, pass_axis, pass_expand, pass_soft, pass_through;
    int pass_all, pack_ok;
    int s5_export_only = 0, diag_overlap = 0;
    int max_sph = 131072, max_tet = 262144, max_bond = 1048576;
    FILE *fp, *curve, *ds = NULL, *pdem = NULL, *olap = NULL;
    char path[512];
    const char *s5env, *olenv, *novtk;

    tr = getenv("BR2_BOND_TRACK");
    g_track_p = (tr && (tr[0] == 'P' || tr[0] == 'p')) ? 1 : 0;
    geom_only = getenv("BR2_STRIP_GEOM_ONLY");
    s5env = getenv("BR2_S5_EXPORT_ONLY");
    s5_export_only = (s5env && s5env[0] == '1') ? 1 : 0;
    olenv = getenv("BR2_DIAG_OVERLAP");
    diag_overlap = (olenv && olenv[0] == '1') ? 1 : 0;
    novtk = getenv("BR2_NO_VTK");
    g_no_vtk = (novtk && novtk[0] == '1') ? 1 : 0;
    snprintf(g_out_dir, sizeof(g_out_dir),
#ifdef _WIN32
             "Result\\BR2_D3_STRIP_FRAC_IRAZU51_%s",
#else
             "Result/BR2_D3_STRIP_FRAC_IRAZU51_%s",
#endif
             g_track_p ? "P" : "L");
    if (geom_only && geom_only[0] == '1') {
#ifdef _WIN32
        snprintf(g_out_dir, sizeof(g_out_dir),
                 "Result\\BR2_D3_STRIP_GEOM_PLANAR");
#else
        snprintf(g_out_dir, sizeof(g_out_dir),
                 "Result/BR2_D3_STRIP_GEOM_PLANAR");
#endif
    }

    ensure_dirs();
    setvbuf(stdout, NULL, _IONBF, 0);
    printf("[STRIP_FRAC] track=%s OUT=%s mesh=%s planar_cut P7=OFF P8=OFF "
           "A8_damage ON U_LOAD=%.2e\n",
           g_track_p ? "PARALLEL_MIN" : "SPRING_CENTER", g_out_dir,
           BR2_IRAZU_MSH_STRIP_PATH, U_LOAD);
    if (g_no_vtk)
        printf("[STRIP_FRAC] BR2_NO_VTK=1 — curve/report only; skip vtk writes\n");
    if (diag_overlap) {
        printf("[STRIP_FRAC] BR2_DIAG_OVERLAP=1 — overlap hist; stop after "
               "13%%U & FB+2k; skip soft early stop\n");
#ifdef _WIN32
        system("if not exist Result\\S5_DIAG_2B mkdir Result\\S5_DIAG_2B");
#else
        system("mkdir -p Result/S5_DIAG_2B");
#endif
    }

    if (prototype_initialize(65536, max_tet, max_sph, max_bond) != 0) return 1;
    tet_phys = (int *)malloc(sizeof(int) * (size_t)max_tet);
    if (!tet_phys) {
        prototype_finalize();
        return 1;
    }
    g_tet_phys = tet_phys;
    /* Import Left+Right FEM only; DEMVoid (phys 2) never enters tet list. */
    if (mesh_import_gmsh(BR2_IRAZU_MSH_STRIP_PATH, FEM_SPECIMEN_IDS, 2,
                         tet_phys) != 0) {
        free(tet_phys);
        prototype_finalize();
        return 1;
    }
    memset(&gcfg, 0, sizeof(gcfg));
    gcfg.specimen_phys_ids = FEM_SPECIMEN_IDS;
    gcfg.n_specimen_phys = 2;
    gcfg.tet_physical_id = tet_phys;
    gcfg.shape = GEOM_SHAPE_DISK_2D;
    gcfg.plate_source = GEOM_PLATE_FROM_METADATA;
    gcfg.meta_Rd = Rd;
    gcfg.use_meta_Rd = 1;
    gcfg.meta_thickness = t;
    if (geometry_extract_from_mesh(&gcfg, &gctx) != 0 ||
        geometry_plate_faces(&gctx, &plates) != 0) {
        free(tet_phys);
        prototype_finalize();
        return 1;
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
        free(tet_phys);
        prototype_finalize();
        return 1;
    }
    particle_pack_verify(&pvr, 1.0e-12);
    pack_ok = (pvr.overlap_pairs == 0);
    printf("[STRIP_FRAC] planar FEM tets=%d spheres=%d pack_ok=%d "
           "band_half=%.4e\n",
           tet_num, sphere_num, pack_ok, band_half);

    g_plate_z0 = 0.0;
    g_plate_z1 = t;
    g_nx0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_ny0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_nz0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    if (!g_nx0 || !g_ny0 || !g_nz0) {
        free(g_nx0);
        free(g_ny0);
        free(g_nz0);
        free(tet_phys);
        prototype_finalize();
        return 1;
    }
    for (i = 0; i < node_num; ++i) {
        g_nx0[i] = node_x[i];
        g_ny0[i] = node_y[i];
        g_nz0[i] = node_z[i];
    }

    if (geom_only && geom_only[0] == '1') {
        snprintf(path, sizeof(path), "%s/vtk/Mesh_start.vtk", g_out_dir);
        vtk_write_mesh_region(path, tet_phys, g_nx0, g_ny0, g_nz0);
        snprintf(path, sizeof(path), "%s/vtk/Particle_step_end.vtk", g_out_dir);
        vtk_write_spheres(path);
        /* plates need g_top set */
        memset(&top, 0, sizeof(top));
        top.face_y0 = plates.top_face_y0;
        top.x_lo = plates.x_lo;
        top.x_hi = plates.x_hi;
        top.cur_offset = 0.0;
        memset(&bottom, 0, sizeof(bottom));
        bottom.face_y0 = plates.bot_face_y0;
        bottom.x_lo = plates.x_lo;
        bottom.x_hi = plates.x_hi;
        bottom.cur_offset = 0.0;
        g_top = &top;
        g_bot = &bottom;
        snprintf(path, sizeof(path), "%s/vtk/Plates_start.vtk", g_out_dir);
        write_plates_now(path);
        printf("[STRIP_FRAC] GEOM_ONLY done: Mesh_start + Particle + Plates "
               "(ParaView confirm planar interface)\n");
        free(g_nx0);
        free(g_ny0);
        free(g_nz0);
        free(tet_phys);
        prototype_finalize();
        return pack_ok ? 0 : 1;
    }

    if (install_ff_bonds() != 0) {
        free(g_nx0);
        free(g_ny0);
        free(g_nz0);
        free(tet_phys);
        prototype_finalize();
        return 1;
    }
    if (g_track_p) {
        if (calibrate_P_and_ft(BR2_MAT_E, BR2_MAT_NU, BR2_MAT_FT, Rd) != 0) {
            free(g_nx0);
            free(g_ny0);
            free(g_nz0);
            free(tet_phys);
            prototype_finalize();
            return 1;
        }
    } else {
        calibrate_L_and_ft(BR2_MAT_E, BR2_MAT_NU, BR2_MAT_FT, Rd);
    }
    printf("[STRIP_FRAC] polar Ft scale ON (A6): core=1x mid=3x polar=20x "
           "(|y|/Rd 0.40/0.70)\n");
    n_bond_tot = bond_num;
    if (snapshot_bond_capacity0() != 0) {
        free(g_nx0);
        free(g_ny0);
        free(g_nz0);
        free(tet_phys);
        prototype_finalize();
        return 1;
    }
    printf("[STRIP_FRAC] n_bond_tot=%d α=%.2f E_floor=%.2f kn_floor=%.2f "
           "ft_floor=%.2f\n",
           n_bond_tot, DAMAGE_ALPHA, E_FLOOR_FRAC, KN_FLOOR_FRAC,
           FT_FLOOR_FRAC);

    body_registry_irazu(bodies, &n_body);
    memset(&top, 0, sizeof(top));
    top.name = bodies[1].name;
    top.body_id = bodies[1].id;
    top.normal_sign = -1;
    top.face_y0 = plates.top_face_y0;
    kn0 = BR2_MAT_E * (2.0 * R);
    top.kn = kn0;
    top.x_lo = plates.x_lo;
    top.x_hi = plates.x_hi;
    memset(&bottom, 0, sizeof(bottom));
    bottom.name = bodies[2].name;
    bottom.body_id = bodies[2].id;
    bottom.normal_sign = 1;
    bottom.face_y0 = plates.bot_face_y0;
    bottom.kn = kn0;
    bottom.x_lo = plates.x_lo;
    bottom.x_hi = plates.x_hi;
    g_top = &top;
    g_bot = &bottom;
    plate_contact_set_ramp(&top, -U_LOAD, T_RAMP);
    plate_contact_set_ramp(&bottom, +U_LOAD, T_RAMP);

    fem_set_material(BR2_MAT_E, BR2_MAT_NU, BR2_MAT_RHO);
    fem_set_damping(200.0);
    if (fem_setup_from_current_mesh() != 0) {
        free(g_nx0);
        free(g_ny0);
        free(g_nz0);
        free(tet_phys);
        prototype_finalize();
        return 1;
    }

    if (!g_no_vtk) {
        snprintf(path, sizeof(path), "%s/vtk/Mesh_start.vtk", g_out_dir);
        vtk_write_mesh_region(path, tet_phys, g_nx0, g_ny0, g_nz0);
        snprintf(path, sizeof(path), "%s/vtk/Plates_start.vtk", g_out_dir);
        write_plates_now(path);
    }

    proto_dt = DT_LOAD;
    proto_time = 0.0;
    coupling_set_time_mode(COUPLING_TIME_SYNC);
    memset(&wall, 0, sizeof(wall));
    wall.advance = plates_advance;
    wall.apply_fem = plates_apply_fem;
    wall.apply_dem = plates_apply_dem;

    snprintf(path, sizeof(path), "%s/curve/pd_hist.csv", g_out_dir);
    curve = fopen(path, "w");
    if (curve)
        fprintf(curve,
                "step,time,disp,load,n_broken,sigma_t,damage,E_eff,kn_eff\n");
    snprintf(path, sizeof(path), "%s/curve/disp_stress.csv", g_out_dir);
    ds = fopen(path, "w");
    if (ds)
        fprintf(ds,
                "step,time,disp_m,sigma_t_Pa,P_N,n_broken,damage,E_eff,kn_eff\n");
    snprintf(path, sizeof(path), "%s/curve/p_dem_hist.csv", g_out_dir);
    pdem = fopen(path, "w");
    if (pdem)
        fprintf(pdem,
                "step,time,disp,P_dem,P_fem,P_total,"
                "R_top_dem,R_bot_dem,R_top_fem,R_bot_fem,n_broken\n");
    if (s5_export_only)
        printf("[STRIP_FRAC] BR2_S5_EXPORT_ONLY=1 — stop after P_dem peak hold; "
               "do not overwrite gates\n");
    if (diag_overlap) {
        olap = fopen("Result/S5_DIAG_2B/strip_L_overlap_hist.csv", "w");
        if (olap)
            fprintf(olap,
                    "step,time,disp,P_dem,contact_count,sum_overlap,mean_overlap,"
                    "max_overlap,mean_contact_force,max_contact_force,"
                    "P_over_N,P_over_sum_delta,n_broken\n");
    }

    for (step = 0; step <= STEPS; ++step) {
        double sigma_t, ylo, yhi, yext;
        int n_end = 0;

        /* Damage from previous step before forces (A8). */
        E_eff = apply_fem_damage(BR2_MAT_E, dmg);
        apply_plate_kn_damage(&top, &bottom, kn0, dmg);
        kn_eff = top.kn;
        apply_ff_stiffness_damage(E_eff, BR2_MAT_NU, dmg);
        {
            /* After soft / nucleation: capacity release.
             * P diag: after soft, favor_through OFF (no polar/gap Ft floor).
             * Uniform A8 s(d)+d_cap still applies. L unchanged. */
            double d_cap = dmg;
            int favor = 0;
            if (got_soft && soft_step >= 0) {
                double rate = g_track_p ? 0.55 : 0.35;
                double extramax = g_track_p ? 0.90 : 0.70;
                double denom = g_track_p ? 12000.0 : 20000.0;
                double extra = rate * (double)(step - soft_step) / denom;
                if (extra > extramax) extra = extramax;
                d_cap = dmg + extra;
                if (d_cap > 1.0) d_cap = 1.0;
                favor = g_track_p ? 0 : 1;
            } else if (fb_id >= 0 && n_brk >= SOFT_MIN_BRK &&
                       y_ext_max / Rd >= SOFT_MIN_YEXT) {
                /* Pre-soft nucleation favor: L only spatial; P also skip dump. */
                favor = g_track_p ? 0 : 1;
            }
            /* P cover-lag favor OFF for this diag (was re-arming polar dump). */
            apply_ff_capacity_damage(d_cap, Rd, favor);
        }

        coupling_step(&wall, dem_damp, 0.98);
        n_new = bond_check_break(step);
        proto_time += proto_dt;
        last_step = step;

        P = plate_contact_load_avg(&top, &bottom);
        P_dem = plate_p_dem(&top, &bottom);
        P_fem = plate_p_fem(&top, &bottom);
        disp = fabs(top.cur_offset);
        n_brk = count_broken();
        sigma_t = 2.0 * P / (M_PI * (2.0 * Rd) * t);
        P_end = P;
        disp_end = disp;

        if (P_dem > P_dem_peak) {
            P_dem_peak = P_dem;
            peak_step_dem = step;
            P_fem_at_dem_peak = P_fem;
        }

        broken_y_extent(&ylo, &yhi, &n_end);
        yext = (n_end > 0)
                   ? ((fabs(ylo) > fabs(yhi)) ? fabs(ylo) : fabs(yhi))
                   : 0.0;
        if (yext > y_ext_max) y_ext_max = yext;
        {
            double span = (n_end > 0 && Rd > 0.0) ? ((yhi - ylo) / (2.0 * Rd))
                                                  : 0.0;
            double cover = broken_y_cover_frac(Rd);
            if (span > y_span_max) y_span_max = span;
            if (cover > y_cover_max) y_cover_max = cover;
        }
        dmg = crack_damage(n_brk, n_bond_tot, y_ext_max / Rd);

        if (P > P_peak) {
            /* After soft, still track end load but freeze peak for soft gate. */
            if (!got_soft) {
                P_peak = P;
                disp_peak = disp;
                sigma_t_peak = sigma_t;
                peak_step = step;
            }
        }

        if (fb_id < 0 && n_new > 0) {
            for (i = 0; i < bond_num; ++i) {
                if (bond_active[i] != BOND_BROKEN) continue;
                if (bond_break_step[i] != step) continue;
                fb_id = i;
                fb_step = step;
                x_fb = 0.5 * (sphere_x[bond_sphereA[i]] +
                              sphere_x[bond_sphereB[i]]);
                y_fb = 0.5 * (sphere_y[bond_sphereA[i]] +
                              sphere_y[bond_sphereB[i]]);
                r_fb = sqrt(x_fb * x_fb + y_fb * y_fb);
                printf("[STRIP_FRAC] first_break id=%d step=%d y/Rd=%.3f "
                       "x/Rd=%.3f r/Rd=%.3f P=%.3e\n",
                       fb_id, fb_step, y_fb / Rd, x_fb / Rd, r_fb / Rd, P);
                break;
            }
        }

        if (!got_soft && fb_id >= 0 && peak_step >= 0 &&
            n_brk >= SOFT_MIN_BRK && y_ext_max / Rd >= SOFT_MIN_YEXT &&
            step >= peak_step + PEAK_HOLD_STEPS && P_peak > 0.0 &&
            P <= POSTPEAK_FRAC * P_peak) {
            got_soft = 1;
            soft_step = step;
            soft_ratio_at_soft = P / P_peak;
            stop_step = soft_step + POST_SOFT_STEPS;
            if (stop_step > STEPS) stop_step = STEPS;
            /* Soft-hold is L-only; P keeps loading for favor-through diag. */
            if (!g_track_p) {
                plates_hold_current_disp();
                printf("[STRIP_FRAC] postpeak soft step=%d P=%.3e P_peak=%.3e "
                       "ratio=%.3f d=%.3f → HOLD disp=%.3e, continue to %d "
                       "(or through earlier)\n",
                       soft_step, P, P_peak, soft_ratio_at_soft, dmg,
                       fabs(top.cur_offset), stop_step);
            } else {
                printf("[STRIP_FRAC] postpeak soft step=%d P=%.3e P_peak=%.3e "
                       "ratio=%.3f d=%.3f → P diag: no polar/gap Ft favor, "
                       "continue load to %d\n",
                       soft_step, P, P_peak, soft_ratio_at_soft, dmg,
                       stop_step);
            }
        }

        if (step % SAMPLE_EVERY == 0 || step == STEPS || n_new > 0 ||
            (got_soft && step == soft_step) ||
            (diag_overlap && (step % 50 == 0))) {
            if (curve)
                fprintf(curve, "%d,%.8e,%.8e,%.8e,%d,%.8e,%.8e,%.8e,%.8e\n",
                        step, proto_time, disp, P, n_brk, sigma_t, dmg, E_eff,
                        kn_eff);
            if (ds)
                fprintf(ds, "%d,%.8e,%.8e,%.8e,%.8e,%d,%.8e,%.8e,%.8e\n", step,
                        proto_time, disp, sigma_t, P, n_brk, dmg, E_eff,
                        kn_eff);
            if (pdem)
                fprintf(pdem,
                        "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%d\n",
                        step, proto_time, disp, P_dem, P_fem, P,
                        top.reaction_dem, bottom.reaction_dem,
                        top.reaction_fem, bottom.reaction_fem, n_brk);
            if (olap) {
                PlateDemContactStats st;
                double mean_ov = 0.0, mean_fn = 0.0, p_n = 0.0, p_sum = 0.0;
                plate_contact_dem_stats_pair(&top, &bottom, &st);
                if (st.contact_count > 0) {
                    mean_ov = st.sum_overlap / (double)st.contact_count;
                    mean_fn = st.sum_force / (double)st.contact_count;
                    p_n = P_dem / (double)st.contact_count;
                }
                if (st.sum_overlap > 0.0)
                    p_sum = P_dem / st.sum_overlap;
                fprintf(olap,
                        "%d,%.8e,%.8e,%.8e,%d,%.8e,%.8e,%.8e,%.8e,%.8e,"
                        "%.8e,%.8e,%d\n",
                        step, proto_time, disp, P_dem, st.contact_count,
                        st.sum_overlap, mean_ov, st.max_overlap, mean_fn,
                        st.max_force, p_n, p_sum, n_brk);
            }
            if (step % 10000 == 0)
                printf("[STRIP_FRAC] step=%d disp=%.3e P=%.3e P_dem=%.3e "
                       "brk=%d d=%.3f yext/Rd=%.3f yspan/D=%.3f ycover=%.3f\n",
                       step, disp, P, P_dem, n_brk, dmg, y_ext_max / Rd,
                       y_span_max, y_cover_max);
        }

        /* Progress-based VTK: ~equal crack advance per frame. */
        if (!g_no_vtk && !s5_export_only && !diag_overlap &&
            vtk_want_progress(step, fb_step, soft_step, stop_step, through_step,
                              n_brk, last_vtk_step, last_vtk_brk)) {
            vtk_dump_frame(step);
            last_vtk_step = step;
            last_vtk_brk = n_brk;
            n_vtk_frames++;
        }

        /* S5-only: stop after P_dem peak held; leave old gates untouched. */
        if (s5_export_only && peak_step_dem >= 0 &&
            step >= peak_step_dem + PEAK_HOLD_STEPS &&
            disp >= 0.999 * U_LOAD) {
            printf("[STRIP_FRAC] S5 export stop step=%d P_dem_peak=%.3e "
                   "peak_step_dem=%d\n",
                   step, P_dem_peak, peak_step_dem);
            break;
        }
        if (diag_overlap && fb_id >= 0 &&
            step >= fb_step + 2000 && disp >= 0.13 * U_LOAD) {
            printf("[STRIP_FRAC] DIAG_OVERLAP stop step=%d disp=%.3e "
                   "fb=%d P_dem=%.3e\n",
                   step, disp, fb_step, P_dem);
            break;
        }

        /* Through = span + pole reach + y-bin cover (no polar gaps). */
        if (!diag_overlap && !got_through && got_soft &&
            y_span_max >= Y_THROUGH_TOL &&
            y_ext_max / Rd >= Y_THROUGH_TOL &&
            y_cover_max >= Y_COVER_FRAC) {
            got_through = 1;
            through_step = step;
            stop_step = through_step + POST_THROUGH_STEPS;
            if (stop_step > STEPS) stop_step = STEPS;
            /* Disp hold only on L (already held at soft). P keeps loading. */
            if (!g_track_p)
                plates_hold_current_disp();
            printf("[STRIP_FRAC] through step=%d yspan/D=%.3f yext/Rd=%.3f "
                   "ycover=%.3f settle to %d\n",
                   through_step, y_span_max, y_ext_max / Rd, y_cover_max,
                   stop_step);
            /* Keyframe through even if progress gate just missed it. */
            if (!g_no_vtk && last_vtk_step != step) {
                vtk_dump_frame(step);
                last_vtk_step = step;
                last_vtk_brk = n_brk;
                n_vtk_frames++;
            }
        }
        if (!diag_overlap && fb_id >= 0 && step >= stop_step) {
            /* P: do not stop on soft timeout while y-cover still incomplete. */
            if (g_track_p && got_soft && !got_through &&
                y_cover_max < Y_COVER_FRAC && stop_step < STEPS) {
                stop_step = STEPS;
                printf("[STRIP_FRAC] extend to %d for ycover "
                       "(now=%.3f need=%.2f)\n",
                       stop_step, y_cover_max, Y_COVER_FRAC);
            } else {
                break;
            }
        }
    }
    if (curve) fclose(curve);
    if (ds) fclose(ds);
    if (pdem) fclose(pdem);
    if (olap) fclose(olap);

    snprintf(path, sizeof(path), "%s/report/p_dem_peak.csv", g_out_dir);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "S5_primary_metric,P_dem_plate_FREE\n");
        fprintf(fp, "definition,0.5*(|R_top.reaction_dem|+|R_bot.reaction_dem|)\n");
        fprintf(fp, "morphology,strip_symbiotic\n");
        fprintf(fp, "track,%s\n", g_track_p ? "PARALLEL_MIN" : "SPRING_CENTER");
        fprintf(fp, "peak_load_dem,%.8e\n", P_dem_peak);
        fprintf(fp, "peak_step_dem,%d\n", peak_step_dem);
        fprintf(fp, "P_fem_at_dem_peak,%.8e\n", P_fem_at_dem_peak);
        fprintf(fp, "peak_load_total,%.8e\n", P_peak);
        fprintf(fp, "peak_step_total,%d\n", peak_step);
        fprintf(fp, "U_LOAD,%.8e\n", U_LOAD);
        fprintf(fp, "n_spheres,%d\n", sphere_num);
        fprintf(fp, "n_bond,%d\n", bond_num);
        fprintf(fp, "first_break_step,%d\n", fb_step);
        fprintf(fp, "n_broken_end,%d\n", n_brk);
        fprintf(fp, "s5_export_only,%d\n", s5_export_only);
        fprintf(fp, "last_step,%d\n", last_step);
        fclose(fp);
    }
    printf("[STRIP_FRAC] P_dem_peak=%.6e step_dem=%d (P_total_peak=%.6e INFO)\n",
           P_dem_peak, peak_step_dem, P_peak);

    if (s5_export_only || diag_overlap) {
        printf("[STRIP_FRAC] export/diag done — skip gates overwrite "
               "(s5=%d olap=%d P_dem_peak=%.6e)\n",
               s5_export_only, diag_overlap, P_dem_peak);
        free(g_nx0);
        free(g_ny0);
        free(g_nz0);
        free(tet_phys);
        g_nx0 = g_ny0 = g_nz0 = NULL;
        g_tet_phys = NULL;
        prototype_finalize();
        return (P_dem_peak > 0.0) ? 0 : 1;
    }

    {
        double ylo, yhi;
        int n_end = 0;
        broken_y_extent(&ylo, &yhi, &n_end);
        y_ext_max = (n_end > 0)
                        ? ((fabs(ylo) > fabs(yhi)) ? fabs(ylo) : fabs(yhi))
                        : 0.0;
        y_span_max = (n_end > 0 && Rd > 0.0) ? ((yhi - ylo) / (2.0 * Rd))
                                             : y_span_max;
        {
            double cover = broken_y_cover_frac(Rd);
            if (cover > y_cover_max) y_cover_max = cover;
        }
        n_brk = n_end;
    }
    soft_ratio = (P_peak > 0.0) ? (P_end / P_peak) : 1.0;
    if (got_soft) soft_ratio = soft_ratio_at_soft;
    dmg = crack_damage(n_brk, n_bond_tot, y_ext_max / Rd);

    pass_fb = (fb_id >= 0 && n_brk >= 1);
    pass_center = pass_fb && (fabs(y_fb) / Rd < Y_FB_TOL);
    pass_axis = pass_fb && (fabs(x_fb) / Rd < X_FB_TOL);
    pass_expand = pass_fb && (y_ext_max / Rd > fabs(y_fb) / Rd + 0.02 ||
                              n_brk >= 3);
    /* Soft gate: verified drop at soft_step (peak frozen after soft). */
    pass_soft = got_soft && (soft_ratio_at_soft <= POSTPEAK_FRAC + 1.0e-9) &&
                (disp_end > disp_peak);
    /* Through: almost full diametral coverage (center→poles). */
    pass_through = pass_fb && got_through &&
                   (y_span_max >= Y_THROUGH_TOL) &&
                   (y_ext_max / Rd >= Y_THROUGH_TOL) &&
                   (y_cover_max >= Y_COVER_FRAC);
    /* Deliverable: soft curve + through-crack extent (VTK series covers path). */
    pass_all = pack_ok && pass_fb && pass_center && pass_expand && pass_soft &&
               pass_through && (P_peak > 0.0);

    snprintf(path, sizeof(path), "%s/report/fracture_metrics.csv", g_out_dir);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "track,%s\n", g_track_p ? "PARALLEL_MIN" : "SPRING_CENTER");
        fprintf(fp, "P_peak,%.8e\n", P_peak);
        fprintf(fp, "disp_peak,%.8e\n", disp_peak);
        fprintf(fp, "sigma_t_peak,%.8e\n", sigma_t_peak);
        fprintf(fp, "P_end,%.8e\n", P_end);
        fprintf(fp, "disp_end,%.8e\n", disp_end);
        fprintf(fp, "soft_ratio,%.8e\n", soft_ratio);
        fprintf(fp, "soft_ratio_at_soft,%.8e\n", soft_ratio_at_soft);
        fprintf(fp, "P_end_over_P_peak,%.8e\n",
                (P_peak > 0.0) ? (P_end / P_peak) : 0.0);
        fprintf(fp, "peak_step,%d\n", peak_step);
        fprintf(fp, "soft_step,%d\n", soft_step);
        fprintf(fp, "through_step,%d\n", through_step);
        fprintf(fp, "last_step,%d\n", last_step);
        fprintf(fp, "damage_end,%.8e\n", dmg);
        fprintf(fp, "E_eff_end,%.8e\n", E_eff);
        fprintf(fp, "kn_eff_end,%.8e\n", kn_eff);
        fprintf(fp, "n_bond_tot,%d\n", n_bond_tot);
        fprintf(fp, "DAMAGE_ALPHA,%.8e\n", DAMAGE_ALPHA);
        fprintf(fp, "U_LOAD,%.8e\n", U_LOAD);
        fprintf(fp, "P_ana,%.8e\n", BR2_IRAZU_P_ANA);
        fprintf(fp, "first_break_id,%d\n", fb_id);
        fprintf(fp, "first_break_step,%d\n", fb_step);
        fprintf(fp, "first_break_x_over_Rd,%.8e\n", x_fb / Rd);
        fprintf(fp, "first_break_y_over_Rd,%.8e\n", y_fb / Rd);
        fprintf(fp, "first_break_r_over_Rd,%.8e\n", r_fb / Rd);
        fprintf(fp, "n_broken_end,%d\n", n_brk);
        fprintf(fp, "y_extent_max_over_Rd,%.8e\n", y_ext_max / Rd);
        fprintf(fp, "y_span_over_D,%.8e\n", y_span_max);
        fprintf(fp, "y_cover_frac,%.8e\n", y_cover_max);
        fprintf(fp, "Y_THROUGH_TOL,%.8e\n", Y_THROUGH_TOL);
        fprintf(fp, "Y_COVER_FRAC,%.8e\n", Y_COVER_FRAC);
        fprintf(fp, "POST_THROUGH_STEPS,%d\n", POST_THROUGH_STEPS);
        fprintf(fp, "VTK_PRE_EVERY,%d\n", VTK_PRE_EVERY);
        fprintf(fp, "VTK_BRK_EVERY,%d\n", VTK_BRK_EVERY);
        fprintf(fp, "VTK_STEP_MIN,%d\n", VTK_STEP_MIN);
        fprintf(fp, "VTK_STEP_MAX,%d\n", VTK_STEP_MAX);
        fprintf(fp, "n_vtk_frames,%d\n", n_vtk_frames);
        fprintf(fp, "n_tet_excavated,0\n");
        fprintf(fp, "mesh_cut,planar_strip_phys_1_3\n");
        fprintf(fp, "n_spheres,%d\n", sphere_num);
        fprintf(fp, "n_bond,%d\n", bond_num);
        fprintf(fp, "P7,OFF\n");
        fprintf(fp, "P8,OFF\n");
        fprintf(fp, "polar_ft_scale,A6_core1_mid3_polar20\n");
        fprintf(fp, "fem_damage,A8_surrogate\n");
        fprintf(fp, "P_dem_peak,%.8e\n", P_dem_peak);
        fprintf(fp, "peak_step_dem,%d\n", peak_step_dem);
        fclose(fp);
    }
    snprintf(path, sizeof(path), "%s/report/first_break.csv", g_out_dir);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "bond_id,step,x_over_Rd,y_over_Rd,r_over_Rd\n");
        if (fb_id >= 0)
            fprintf(fp, "%d,%d,%.8e,%.8e,%.8e\n", fb_id, fb_step, x_fb / Rd,
                    y_fb / Rd, r_fb / Rd);
        fclose(fp);
    }
    snprintf(path, sizeof(path), "%s/report/gates.csv", g_out_dir);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "gate,result,note\n");
        fprintf(fp, "pack_overlap,%s,\n", pack_ok ? "PASS" : "FAIL");
        fprintf(fp, "first_break,%s,id=%d n_broken=%d\n",
                pass_fb ? "PASS" : "FAIL", fb_id, n_brk);
        fprintf(fp, "near_center_y,%s,|y|/Rd=%.3f tol=%.2f\n",
                pass_center ? "PASS" : "FAIL", fabs(y_fb) / Rd, Y_FB_TOL);
        fprintf(fp, "near_axis_x,%s,|x|/Rd=%.3f tol=%.2f\n",
                pass_axis ? "PASS" : "FAIL", fabs(x_fb) / Rd, X_FB_TOL);
        fprintf(fp, "crack_expand,%s,y_ext/Rd=%.3f n_broken=%d\n",
                pass_expand ? "PASS" : "FAIL", y_ext_max / Rd, n_brk);
        fprintf(fp, "post_peak,%s,ratio=%.3f thr=%.2f soft_step=%d\n",
                pass_soft ? "PASS" : "FAIL", soft_ratio, POSTPEAK_FRAC,
                soft_step);
        fprintf(fp, "crack_through,%s,yspan/D=%.3f yext/Rd=%.3f ycover=%.3f "
                "tol=%.2f cover_tol=%.2f through_step=%d\n",
                pass_through ? "PASS" : "FAIL", y_span_max, y_ext_max / Rd,
                y_cover_max, Y_THROUGH_TOL, Y_COVER_FRAC, through_step);
        fprintf(fp, "P_delta_obs,INFO,P_peak=%.3e P_end=%.3e sigma_t=%.3e "
                "d=%.3f E_eff=%.3e\n",
                P_peak, P_end, sigma_t_peak, dmg, E_eff);
        fprintf(fp, "OVERALL,%s,strip_frac_%s_A8dmg\n",
                pass_all ? "PASS" : "FAIL", g_track_p ? "P" : "L");
        fclose(fp);
    }

    if (!g_no_vtk) {
        snprintf(path, sizeof(path), "%s/vtk/Mesh_end.vtk", g_out_dir);
        vtk_write_mesh_region(path, tet_phys, g_nx0, g_ny0, g_nz0);
        snprintf(path, sizeof(path), "%s/vtk/Particle_step_end.vtk", g_out_dir);
        vtk_write_spheres(path);
        snprintf(path, sizeof(path), "%s/vtk/Crack_step_end.vtk", g_out_dir);
        vtk_write_broken_bonds(path);
        snprintf(path, sizeof(path), "%s/vtk/CrackParticle_step_end.vtk",
                 g_out_dir);
        vtk_write_spheres_broken(path);
        snprintf(path, sizeof(path), "%s/vtk/Plates_step_end.vtk", g_out_dir);
        write_plates_now(path);
    }

    printf("[STRIP_FRAC] P_peak=%.3e P_end=%.3e soft=%.3f d=%.3f broken=%d "
           "y_ext/Rd=%.3f yspan/D=%.3f ycover=%.3f y_fb/Rd=%.3f last=%d "
           "vtk_frames=%d\n",
           P_peak, P_end, soft_ratio, dmg, n_brk, y_ext_max / Rd, y_span_max,
           y_cover_max, y_fb / Rd, last_step, n_vtk_frames);
    printf("[STRIP_FRAC] OVERALL %s\n", pass_all ? "PASS" : "FAIL");

    free(g_ft0);
    free(g_sig0);
    free(g_tau0);
    free(g_kn0);
    free(g_ks0);
    free(g_pb_kn0);
    free(g_pb_ks0);
    g_ft0 = g_sig0 = g_tau0 = NULL;
    g_kn0 = g_ks0 = g_pb_kn0 = g_pb_ks0 = NULL;
    g_tet_phys = NULL;
    free(g_nx0);
    free(g_ny0);
    free(g_nz0);
    free(tet_phys);
    prototype_finalize();
    return pass_all ? 0 : 1;
}
