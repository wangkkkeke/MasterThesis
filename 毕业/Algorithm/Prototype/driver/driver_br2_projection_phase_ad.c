/*
 * ADR027 — BR2 Projection Phase AD: joint Boundary State (C2 + ATTACH spring)
 *
 * Same CAP-N' oblique min topology as Z1/AB0. Only joint BOUNDARY_STATE changes:
 *   AD0 = baseline T0, joint_mode=0 (AC/AB0)
 *   AD1 = joint clamp: (C2+spring) local inward -> 0
 *   AD2 = AD1 then equal-redistribute joint outward
 *
 * FREEZE: packing, Bond topology, kn/ks, gap_tol, strip, loading, Proxy.
 * Not judged: M2. First gate: c01_net > 0; then hop1/hop2/center ux chain.
 *
 * Usage: proto_br2_proj_phase_ad AD0|AD1|AD2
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
#include "body_types.h"
#include "contact_plate.h"
#include "coupling_step.h"
#include "fem_setup.h"
#include "vtk_detail.h"
#include "rigid_display.h"
#include "pc_projection_attach.h"
#include "pc_force_channel.h"
#include "candidate_pair.h"
#include "interaction_build.h"
#include "pp_neighbor_geom.h"
#include "pp_contact_table.h"
#include "pp_state_policy.h"
#include "interaction_pp_law.h"

static char g_out_dir[512] = "Result/BR2_Projection_PhaseAD";
static char g_path_buf[640];
static char g_case_label[16] = "S0";
static int g_y_center = 1;           /* frozen G1 / O1 */
static int g_force_channel = 1;      /* fixed O1 ON for BR2 mode */
static double g_y_shift = 0.0;
static char *g_is_attach = NULL;
static double *g_sx0 = NULL, *g_sy0 = NULL, *g_sz0 = NULL;
static int *g_hop = NULL;
static int g_max_hop = 0;
#define HOP_MAX_TRACK 16
#define CENTER_R_FRAC 0.20
#define HORIZ_ANG_DEG 30.0
#define CHAIN_SAMPLE_EVERY 1000
#define AG1_CD_SAMPLE_EVERY 5 /* AG1 C→D pre-break timeline only */

#define OUT_DIR g_out_dir

static const char *out_subpath(const char *rel)
{
    snprintf(g_path_buf, sizeof(g_path_buf), "%s%s", g_out_dir, rel);
    return g_path_buf;
}

#define MSH_PATH   "gmsh/brazilian/disk_br15.msh"
#define RD_META    0.050
#define SPACING    0.005
#define R_SPHERE   (0.5 * SPACING)
#define SPACING_G2 (0.5 * SPACING)   /* AG2 denser SC only */
#define R_SPHERE_G2 (0.5 * SPACING_G2)
#define BAND_HALF  0.0125
#define IFACE_HALF (0.5 * SPACING)   /* strip frozen at AG1 */
/* AS1: AS0 showed A-H-M-M-H-A at BAND_HALF=2.5*sp; target A-H-H-A → 1.5*sp */
#define BAND_HALF_AS1 (1.5 * SPACING)
#define CRACK_X_CORRIDOR BAND_HALF
#define M2_R_OVER_RD_MAX 0.40

#define U_MAX      2.5e-3
#define T_RAMP     5.0e-4
#define DT_LOAD    1.0e-8
#define STEPS      100000
#define EARLY_AFTER_FIRST_BREAK 25000
#define SAMPLE_EVERY 2000
#define VTK_EVERY  100
#define VTK_AFTER_BREAK 2000
#define PRINT_EVERY 5000
#define VTK_STEPS_CAP 512

#define FT_BREAK   5.0e1
#define FT_STRONG  1.0e12
#define PI_CONST   3.14159265358979323846

static const int FEM_SPECIMEN_IDS[2] = {1, 3};
static const int PLATE_PHYS_IDS[2] = {4, 5};
static PlateContact *g_top, *g_bot;
static GeometryMask *g_mask;
static RigidDisplayMesh g_plates;

static int *g_face_n0, *g_face_n1, *g_face_n2;
static int g_nface;
static int *g_tet_phys = NULL;
static double *g_x0, *g_y0, *g_z0;

typedef struct {
    int a, b, c;
} FaceKey;

static int g_load_form = 0; /* 0=T0,1=T1,2=T2 */
static int g_aj1 = 0;
static int g_ak1 = 0;
static int g_akm1 = 0; /* AKM1: FEM Mode-I (ux,uy) map hop>=1; no uy=0 */
static int g_akm2 = 0; /* AKM2: read-only FEM equator Mode-I probe */
static int g_af1 = 0; /* AF1: read-only FEM DOF / A1 vs Projection ux */
static int g_af2 = 0; /* AF2: read-only Projection cut / ID1-ID3 path */
static int g_af3 = 0; /* AF3: elastic smoke FEM-DEM-FEM continuity */
static int g_af4 = 0; /* AF4: INTERFACE early-break du/fn diagnosis */
static int g_af5 = 0; /* AF5: C01 INTERFACE NEVER (ft=0); DEM Ft freeze */
static int g_af6 = 0; /* AF6: min(hop)==0 NEVER; DEM Ft freeze */
static int g_af7 = 0; /* AF7: end vs center fn race (AF6 physics, read-only) */
static int g_af8 = 0; /* AF8: plate-FEM-ATTACH y-bin load path (read-only) */
static int g_af9 = 0; /* AF9: elastic no-break DEM-FEM load share (read-only) */
static int g_af10 = 0; /* AF10: end-DEM vs DEM-FEM share race (read-only) */
static int g_af11 = 0; /* AF11: plate-DEM coverage census (read-only) */
static int g_af12 = 0; /* AF12-G: clip polar DEM cap; step-0 Plate-ATTACH gate */
static int g_af13 = 0; /* AF13-G: ATTACH y-bulge scan; step-0 only */
static int g_af14 = 0; /* AF14: dy=0.001 ATTACH-first dynamics vs AF10 */
static int g_af15 = 0; /* AF15: ATTACH→FEM force path (AF14 geom, read-only) */
static int g_af16 = 0; /* AF16-G: loading-end ATTACH x-cover scan; step-0 */
static int g_af17 = 0; /* AF17-0: plate-end FEM projection-face census */
static int g_af18 = 0; /* AF18-0: loading-surface coupling bind map; step-0 */
static int g_af181 = 0; /* AF18-1: virtual loading-surface elastic split smoke */
static int g_af182 = 0; /* AF18-2: freeze kernel; long elastic Mode-I window */
static int g_af19g = 0; /* AF19-G: loading-end first-row disk-arc scan; step-0 */
static int g_af20 = 0; /* AF20: AF19-G s=0.4 dynamics; no virtual split */
static int g_af21 = 0; /* AF21: center-contact DEM→ATTACH path; AF22 geom */
static int g_af22 = 0; /* AF22: keep polar DEM in central band; step-0 */
static int g_al1 = 0;
static int g_ag1 = 0;
static int g_ag2 = 0;
static int g_at1 = 0; /* topology path audit; AG1 physics clone; no repair */
static int g_at2 = 0; /* Y2 drop_radial reason audit; step0 only; no repair */
static int g_ar1 = 0; /* CAP-N' repair: keep ATTACH RADIAL even if ALT exists */
static int g_ar2 = 0; /* hop1→hop2 path audit on AR1 topology; no further repair */
static int g_ar3 = 0; /* within_1 horiz path repair on AR1; single variable */
static int g_ar3b = 0; /* explicit min within_1 horiz bonds on AR1 */
static int g_as0 = 0; /* AS0: hop1 lattice-role diagnostic on AR1; step0 only */
static int g_as1 = 0; /* AS1: band_half→1.5*sp geom repair; step0 L0/L1 only */
static int g_ar4 = 0; /* AR4: AS1 band + load; force-transfer vs AR1; not M2 */
static int g_ar5 = 0; /* AR5: AS1 band hop1 FBD; read-only; not M2 */
static int g_ar5_unexpected_c12 = 0;
static int g_ar6g0 = 0; /* AR6-G0 denser pack, BAND=AG1; step0 scan */
static int g_ar6m = 0; /* AR6-M: G0-A geom + load transfer; not M2 */
static int g_ar7 = 0; /* AR7: AR6M layer FBD+ux decay; diag only */
static int g_ar8 = 0; /* AR8: hop1 self-lock mechanism; diag only; no topo */
static int g_ar9g = 0; /* AR9-G: hop1-hop2 inward C12 candidate census; step0 */
static int g_ar10g = 0; /* AR10-G: min layer stagger scan; step0 */
static double g_ar10g_dx_frac = 0.0; /* stagger / pack_sp */
static int g_ar11 = 0; /* AR11: natural inward≤45° C12 load diag */
static int g_ar12 = 0; /* AR12: hop1-hop2 relative kinematics; diag only */
static int g_ar13 = 0; /* AR13: layer net-Fx flow FBD; diag only */
static int g_ar14g = 0; /* AR14-G: dx+dy signed-Fx feasibility; step0 */
static double g_ar14g_dx_frac = 0.0;
static double g_ar14g_dy_frac = 0.0;
static int g_ar15 = 0; /* AR15: loaded C12 du_n→fn→Fx; diag only */
static int g_ar16a = 0; /* AR16-A: hop2 ux = alpha * hop1 strain; diag */
static double g_ar16a_alpha = 1.0;
static double g_ar16a_eps1 = 0.0;
static int g_ar17 = 0; /* AR17: C12-O du_x/du_y split; natural load */
static int g_ar18a = 0; /* AR18-A: hop1 uy=0 control; natural ux */
static int g_ar18b = 0; /* AR18-B: hop1+hop2 uy=0; hop3 free */
static int g_ar18c = 0; /* AR18-C: hop1+hop2+hop3 uy=0; center free */
static char g_ar6g0_tag = 'X';
static int g_pack_overlap_pairs = 0;
static double g_pack_min_lambda = 0.0;
static double g_band_half = BAND_HALF;
static double g_iface_half = IFACE_HALF;
static int g_ar3_n_w1h_wide = 0;
static int g_ar3_n_w1h_forced = 0;
static int g_ar3_need_geom = 0;
static int g_ar3b_n_added = 0;
static double g_pack_sp = SPACING;
static double g_pack_R = R_SPHERE;
static int g_n_aj_mark = 0;
static int *g_ak_near = NULL;
static int g_n_ak_hop1 = 0;

static int g_y_stage = 0; /* 0=Y0 1=Y1 2=Y2 3=Y3 */
static int g_n_touch = 0, g_n_lam005 = 0, g_n_lam142 = 0;
static int g_n_att_h1_rad = 0, g_n_att_h1_alt = 0;
static int g_n_att_h2_rad = 0, g_n_att_h2_alt = 0;
static int g_n_hop1 = 0, g_n_hop_unreach = 0, g_n_hop2 = 0;
static int g_n_spoke_cut = 0, g_n_spoke_keep = 0, g_n_L_keep = 0;
static int g_n_bond_active = 0;
static int g_ledger_ok = 1;
static int g_fail_no_alt = 0;
static int g_topo_only = 1;
static int g_n_radial = 0, g_n_alt = 0;
static CandidateList g_wide;
static char *g_keep = NULL;
static int g_wide_ready = 0;

#define LAMBDA_CAP  1.005
#define LAMBDA_WIDE 1.42

static int parse_phase_ad_args(int argc, char **argv)
{
    g_force_channel = 1;
    g_y_center = 1;
    g_load_form = 0; /* always T0; joint_mode varies */
    g_y_stage = 3;
    g_topo_only = 0;
    strncpy(g_case_label, "AD0", sizeof(g_case_label) - 1);
    snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAD_AD0");
    if (argc < 2) {
        fprintf(stderr,
                "Usage: %s ...|AKM1|AKM2|AF1|AF2|AF3|AF4|AF5|AF6|AF7|AF8|AF9\n",
                argv[0]);
        return -1;
    }
    g_aj1 = 0;
    g_ak1 = 0;
    g_akm1 = 0;
    g_akm2 = 0;
    g_af1 = 0;
    g_af2 = 0;
    g_af3 = 0;
    g_af4 = 0;
    g_af5 = 0;
    g_af6 = 0;
    g_af7 = 0;
    g_af8 = 0;
    g_af9 = 0;
    g_af10 = 0;
    g_af11 = 0;
    g_af12 = 0;
    g_af13 = 0;
    g_af14 = 0;
    g_af15 = 0;
    g_af16 = 0;
    g_af17 = 0;
    g_af18 = 0;
    g_af181 = 0;
    g_af182 = 0;
    g_af19g = 0;
    g_af20 = 0;
    g_af21 = 0;
    g_af22 = 0;
    g_al1 = 0;
    g_ag1 = 0;
    g_ag2 = 0;
    g_at1 = 0;
    g_at2 = 0;
    g_ar1 = 0;
    g_ar2 = 0;
    g_ar3 = 0;
    g_ar3b = 0;
    g_as0 = 0;
    g_as1 = 0;
    g_ar4 = 0;
    g_ar5 = 0;
    g_ar5_unexpected_c12 = 0;
    g_ar6g0 = 0;
    g_ar6m = 0;
    g_ar7 = 0;
    g_ar8 = 0;
    g_ar9g = 0;
    g_ar10g = 0;
    g_ar10g_dx_frac = 0.0;
    g_ar11 = 0;
    g_ar12 = 0;
    g_ar13 = 0;
    g_ar14g = 0;
    g_ar14g_dx_frac = 0.0;
    g_ar14g_dy_frac = 0.0;
    g_ar15 = 0;
    g_ar16a = 0;
    g_ar16a_alpha = 1.0;
    g_ar16a_eps1 = 0.0;
    g_ar17 = 0;
    g_ar18a = 0;
    g_ar18b = 0;
    g_ar18c = 0;
    g_ar6g0_tag = 'X';
    g_pack_overlap_pairs = 0;
    g_pack_min_lambda = 0.0;
    g_ar3_n_w1h_wide = 0;
    g_ar3_n_w1h_forced = 0;
    g_ar3_need_geom = 0;
    g_ar3b_n_added = 0;
    g_pack_sp = SPACING;
    g_pack_R = R_SPHERE;
    g_band_half = BAND_HALF;
    g_iface_half = IFACE_HALF;
    if (!strcmp(argv[1], "AD0")) {
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
    } else if (!strcmp(argv[1], "AD1")) {
        proto_pc_joint_boundary_mode = 1;
        g_load_form = 0;
    } else if (!strcmp(argv[1], "AD2")) {
        proto_pc_joint_boundary_mode = 2;
        g_load_form = 0;
    } else if (!strcmp(argv[1], "AJ1")) {
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_aj1 = 1;
    } else if (!strcmp(argv[1], "AK1")) {
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ak1 = 1;
    } else if (!strcmp(argv[1], "AL1")) {
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_al1 = 1;
    } else if (!strcmp(argv[1], "AG1")) {
        /* G1: max disk AABB pack + R-tol clip; AD0 physics freeze */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ag1 = 1;
    } else if (!strcmp(argv[1], "AG2")) {
        /* G2: AG1 geometry + denser SC (half spacing); kn/gap/strip freeze */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ag2 = 1;
        g_pack_sp = SPACING_G2;
        g_pack_R = R_SPHERE_G2;
    } else if (!strcmp(argv[1], "AT1")) {
        /* Topology/path audit: AG1 physics clone; wide is shadow-only */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_at1 = 1;
    } else if (!strcmp(argv[1], "AT2")) {
        /* Y2 drop_radial reason audit; AG1 geom; step0 stop; no repair */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_at2 = 1;
    } else if (!strcmp(argv[1], "AR1")) {
        /* CAP-N' repair verify: keep ATTACH RADIAL; not M2 acceptance */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
    } else if (!strcmp(argv[1], "AR2")) {
        /* hop1→hop2 internal path audit; keep AR1 RADIAL; no new repair */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_ar2 = 1;
    } else if (!strcmp(argv[1], "AR3")) {
        /* within_1 horiz keep-only (AR3-A); may NEED_GEOM */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_ar3 = 1;
    } else if (!strcmp(argv[1], "AR3B")) {
        /* explicit min within_1 horiz bonds on AR1; not M2 */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_ar3b = 1;
    } else if (!strcmp(argv[1], "AS0")) {
        /* hop1 lattice-role diagnostic on AR1; step0 only; no geom change */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_as0 = 1;
    } else if (!strcmp(argv[1], "AS1")) {
        /* band_half=1.5*sp from AS0; AR1 keep; step0 L0/L1; no lambda widen */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_as1 = 1;
        g_band_half = BAND_HALF_AS1;
        /* iface kept at AG1 unless attach breaks; secondary only if needed */
        g_iface_half = IFACE_HALF;
    } else if (!strcmp(argv[1], "AR4")) {
        /* AS1 band + AR1 keep; force-transfer L1/L2/L3 vs AR1; not M2 */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_ar4 = 1;
        g_band_half = BAND_HALF_AS1;
        g_iface_half = IFACE_HALF;
    } else if (!strcmp(argv[1], "AR5")) {
        /* AS1 band hop1 FBD vs AR4; confirm C12=0; not M2 */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_ar5 = 1;
        g_band_half = BAND_HALF_AS1;
        g_iface_half = IFACE_HALF;
    } else if (!strcmp(argv[1], "AR6G0A") || !strcmp(argv[1], "AR6G0B") ||
               !strcmp(argv[1], "AR6G0C")) {
        /* denser pack_sp, BAND=AG1 absolute; AR1 keep; step0 only */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_ar6g0 = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        if (!strcmp(argv[1], "AR6G0A")) {
            g_ar6g0_tag = 'A';
            g_pack_sp = 0.5 * SPACING;
        } else if (!strcmp(argv[1], "AR6G0B")) {
            g_ar6g0_tag = 'B';
            g_pack_sp = SPACING / 3.0;
        } else {
            g_ar6g0_tag = 'C';
            g_pack_sp = 0.4 * SPACING;
        }
        g_pack_R = 0.5 * g_pack_sp;
    } else if (!strcmp(argv[1], "AR6M")) {
        /* G0-A pack + AG1 BAND + AR1 keep; mechanism load; not M2 */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_ar6m = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
    } else if (!strcmp(argv[1], "AR7")) {
        /* AR6M clone; layer FBD + ux decay; no retune; not M2 */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_ar7 = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
    } else if (!strcmp(argv[1], "AR8")) {
        /* AR6M clone; hop1 self-lock diag; no retune/topo; not M2 */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_ar8 = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
    } else if (!strcmp(argv[1], "AR9G")) {
        /* G0-A geom; hop1-hop2 inward candidate census; step0; no load */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_ar9g = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
    } else if (!strcmp(argv[1], "AR10GA") || !strcmp(argv[1], "AR10GB") ||
               !strcmp(argv[1], "AR10GC")) {
        /* G0-A + row stagger dx; step0 scan for inward≤30° C12; no load */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_ar10g = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
        if (!strcmp(argv[1], "AR10GA"))
            g_ar10g_dx_frac = 0.25;
        else if (!strcmp(argv[1], "AR10GB"))
            g_ar10g_dx_frac = 0.50;
        else
            g_ar10g_dx_frac = 0.75;
    } else if (!strcmp(argv[1], "AR11")) {
        /* G0-A clone; load; natural inward≤45 C12 diag; no topo/lambda */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_ar11 = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
    } else if (!strcmp(argv[1], "AR12")) {
        /* G0-A clone; hop1-hop2 relative kinematics; no topo/lambda */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_ar12 = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
    } else if (!strcmp(argv[1], "AR13")) {
        /* G0-A clone; layer net-Fx FBD; no topo/lambda */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_ar13 = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
    } else if (!strncmp(argv[1], "AR14G", 5) && argv[1][5] >= 'A' &&
               argv[1][5] <= 'D' && argv[1][6] == '\0') {
        /* dx+dy layer geom; step0 signed-Fx proxy; no load */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_ar14g = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
        switch (argv[1][5]) {
        case 'A': g_ar14g_dx_frac = 0.25; g_ar14g_dy_frac = 0.25; break;
        case 'B': g_ar14g_dx_frac = 0.50; g_ar14g_dy_frac = 0.25; break;
        case 'C': g_ar14g_dx_frac = 0.25; g_ar14g_dy_frac = 0.35; break;
        default:  g_ar14g_dx_frac = 0.50; g_ar14g_dy_frac = 0.35; break;
        }
    } else if (!strcmp(argv[1], "AR15")) {
        /* G0-A clone; loaded C12 Δu→fn→Fx; no topo/lambda */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_ar15 = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
    } else if (!strcmp(argv[1], "AR16A")) {
        /* G0-A clone; hop2 ux follows hop1 strain; no topo/lambda/AK1 */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_ar16a = 1;
        g_ar16a_alpha = 1.0;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
    } else if (!strcmp(argv[1], "AR17")) {
        /* G0-A clone; natural load; C12-O du_x/du_y split; no map */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_ar17 = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
    } else if (!strcmp(argv[1], "AR18A")) {
        /* G0-A clone; hop1 uy=0; keep natural ux; no topo/map hop2 */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_ar18a = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
    } else if (!strcmp(argv[1], "AR18B")) {
        /* AR18-A + hop2 uy=0; hop3 free; no topo */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_ar18a = 1;
        g_ar18b = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
    } else if (!strcmp(argv[1], "AR18C")) {
        /* AR18-B + hop3 uy=0; center free; no topo */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_ar18a = 1;
        g_ar18b = 1;
        g_ar18c = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
    } else if (!strcmp(argv[1], "AKM1")) {
        /* G0-A; FEM Mode-I (ux,uy) on hop>=1; no uy=0; no topo */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_akm1 = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
    } else if (!strcmp(argv[1], "AKM2")) {
        /* G0-A natural; read-only FEM equator Mode-I probe; no DEM map */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_akm2 = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
    } else if (!strcmp(argv[1], "AF1")) {
        /* G0-A natural; read-only FEM DOF vs A1 ux; no repair */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_af1 = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
    } else if (!strcmp(argv[1], "AF2")) {
        /* G0-A natural; read-only Projection cut / ID1-ID3 path; no repair */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_af2 = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
    } else if (!strcmp(argv[1], "AF3")) {
        /* Elastic smoke: G0-A geom; no bond break; FEM-DEM-FEM ux check */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_af3 = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
    } else if (!strcmp(argv[1], "AF4")) {
        /* INTERFACE early-break du/fn; G0-A; allow break; no repair */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_af4 = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
    } else if (!strcmp(argv[1], "AF5")) {
        /* C01 INTERFACE NEVER; DEM Ft freeze; G0-A */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_af5 = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
    } else if (!strcmp(argv[1], "AF6")) {
        /* ATTACH-connected INTERFACE NEVER (min hop==0); DEM Ft freeze */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_af6 = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
    } else if (!strcmp(argv[1], "AF7")) {
        /* AF6 physics; read-only end vs center fn race until first_break */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_af7 = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
    } else if (!strcmp(argv[1], "AF8")) {
        /* AF6 physics; read-only plate-FEM-ATTACH y-bin load path */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_af8 = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
    } else if (!strcmp(argv[1], "AF9")) {
        /* AF6 physics; no DEM break; DEM-FEM share to smoke 5000 */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_af9 = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
    } else if (!strcmp(argv[1], "AF10")) {
        /* AF6 physics; read-only end-DEM vs DEM-FEM share until first_break */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_af10 = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
    } else if (!strcmp(argv[1], "AF11")) {
        /* AF6 physics; read-only plate-DEM coverage until first_break */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_af11 = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
    } else if (!strcmp(argv[1], "AF12")) {
        /* AF12-G: clip |y|>y_int polar DEM; step-0 Plate-ATTACH gate */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_af12 = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
    } else if (!strcmp(argv[1], "AF13")) {
        /* AF13-G: AF12 clip + ATTACH y-bulge scan; step-0 only */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_af13 = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
    } else if (!strcmp(argv[1], "AF14")) {
        /* AF14: AF13 dy=0.001 frozen; AF6 physics to first_break */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_af14 = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
    } else if (!strcmp(argv[1], "AF15")) {
        /* AF15: AF14 geom/physics; ATTACH→FEM ledger; no geom change */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_af15 = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
    } else if (!strcmp(argv[1], "AF16")) {
        /* AF16-G: restore polar x-cols + attach; step-0 cover scan */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_af16 = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
    } else if (!strcmp(argv[1], "AF17")) {
        /* AF17-0: AF14 geom; plate-end FEM face census; step-0 */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_af17 = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
    } else if (!strcmp(argv[1], "AF18")) {
        /* AF18-0: AF14 geom; virtual loading-surface bind map; step-0 */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_af18 = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
    } else if (!strcmp(argv[1], "AF181")) {
        /* AF18-1: AF18 bind + virtual plate split; elastic smoke */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_af181 = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
    } else if (!strcmp(argv[1], "AF182")) {
        /* AF18-2: freeze AF18-1 kernel; long no-break elastic window */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_af182 = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
    } else if (!strcmp(argv[1], "AF19G")) {
        /* AF19-G: first-row disk-arc height scan; step-0; no AF14 bulge */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_af19g = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
    } else if (!strcmp(argv[1], "AF20")) {
        /* AF20: AF19-G s=0.4 geom; original coupling; dynamics to first_break */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_af20 = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
    } else if (!strcmp(argv[1], "AF21")) {
        /* AF21: AF22 polar-fill geom; center DEM→ATTACH path to first_break */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_af21 = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
    } else if (!strcmp(argv[1], "AF22")) {
        /* AF22: keep polar DEM inside central band; step-0 VTK */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_af22 = 1;
        g_band_half = BAND_HALF;
        g_iface_half = IFACE_HALF;
        g_pack_sp = 0.5 * SPACING;
        g_pack_R = 0.5 * g_pack_sp;
    } else {
        fprintf(stderr,
                "Unknown '%s' (want ...|AF21|AF22)\n",
                argv[1]);
        return -1;
    }
    strncpy(g_case_label, argv[1], sizeof(g_case_label) - 1);
    if (g_aj1)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAJ_AJ1");
    else if (g_af21)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAF_AF21");
    else if (g_af22)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAF_AF22");
    else if (g_af20)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAF_AF20");
    else if (g_af19g)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAF_AF19G");
    else if (g_af182)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAF_AF182");
    else if (g_af181)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAF_AF181");
    else if (g_af18)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAF_AF18");
    else if (g_af17)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAF_AF17");
    else if (g_af16)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAF_AF16");
    else if (g_af15)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAF_AF15");
    else if (g_af14)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAF_AF14");
    else if (g_af13)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAF_AF13");
    else if (g_af12)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAF_AF12");
    else if (g_af11)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAF_AF11");
    else if (g_af10)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAF_AF10");
    else if (g_af9)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAF_AF9");
    else if (g_af8)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAF_AF8");
    else if (g_af7)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAF_AF7");
    else if (g_af6)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAF_AF6");
    else if (g_af5)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAF_AF5");
    else if (g_af4)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAF_AF4");
    else if (g_af3)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAF_AF3");
    else if (g_af2)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAF_AF2");
    else if (g_af1)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAF_AF1");
    else if (g_akm2)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAKM_AKM2");
    else if (g_akm1)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAKM_AKM1");
    else if (g_ak1)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAK_AK1");
    else if (g_al1)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAL_AL1");
    else if (g_ag1)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAG_AG1");
    else if (g_ag2)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAG_AG2");
    else if (g_at1)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAT_AT1");
    else if (g_at2)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAT_AT2");
    else if (g_as1)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAS_AS1");
    else if (g_as0)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAS_AS0");
    else if (g_ar18c)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAR_AR18C");
    else if (g_ar18b)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAR_AR18B");
    else if (g_ar18a)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAR_AR18A");
    else if (g_ar17)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAR_AR17");
    else if (g_ar16a)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAR_AR16A");
    else if (g_ar15)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAR_AR15");
    else if (g_ar14g)
        snprintf(g_out_dir, sizeof(g_out_dir),
                 "Result/BR2_Projection_PhaseAR_AR14G_%c", argv[1][5]);
    else if (g_ar13)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAR_AR13");
    else if (g_ar12)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAR_AR12");
    else if (g_ar11)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAR_AR11");
    else if (g_ar10g)
        snprintf(g_out_dir, sizeof(g_out_dir),
                 "Result/BR2_Projection_PhaseAR_AR10G_%.0f",
                 g_ar10g_dx_frac * 100.0);
    else if (g_ar9g)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAR_AR9G");
    else if (g_ar8)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAR_AR8");
    else if (g_ar7)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAR_AR7");
    else if (g_ar6m)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAR_AR6M");
    else if (g_ar6g0)
        snprintf(g_out_dir, sizeof(g_out_dir),
                 "Result/BR2_Projection_PhaseAR_AR6G0_%c", g_ar6g0_tag);
    else if (g_ar5)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAR_AR5");
    else if (g_ar4)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAR_AR4");
    else if (g_ar3b)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAR_AR3B");
    else if (g_ar3)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAR_AR3");
    else if (g_ar2)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAR_AR2");
    else if (g_ar1)
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAR_AR1");
    else
        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAD_%s",
                 g_case_label);
    g_y_stage = 3;
    g_topo_only = 0;
    return 0;
}

static void mark_aj_c01_down(void)
{
    int b, n = 0;
    free(proto_aj_c01_down_mark);
    proto_aj_c01_down_mark = NULL;
    g_n_aj_mark = 0;
    if (!g_aj1 || !g_hop || !g_sx0 || bond_num <= 0)
        return;
    proto_aj_c01_down_mark = (int *)calloc((size_t)bond_num, sizeof(int));
    if (!proto_aj_c01_down_mark)
        return;
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        int ha, hb, att, h1;
        double ny0;
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num)
            continue;
        ha = g_hop[a];
        hb = g_hop[c];
        if (!((ha == 0 && hb == 1) || (ha == 1 && hb == 0)))
            continue;
        att = (ha == 0) ? a : c;
        h1 = (ha == 0) ? c : a;
        ny0 = g_sy0[h1] - g_sy0[att];
        if (ny0 < 0.0) {
            proto_aj_c01_down_mark[b] = 1;
            n++;
        }
    }
    g_n_aj_mark = n;
    proto_aj_c01_down_comp_zero = 1;
    printf("[PhaseAJ] AJ1 mark C01 down-oblique n=%d / bond_num=%d (force skip if fn<0)\n",
           n, bond_num);
}

static void ak1_bind_nearest_nodes(void)
{
    int i, j, n = 0;
    free(g_ak_near);
    g_ak_near = NULL;
    g_n_ak_hop1 = 0;
    if (!(g_ak1 || g_akm1) || !g_hop || !g_sx0 || !g_x0)
        return;
    g_ak_near = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    if (!g_ak_near)
        return;
    for (i = 0; i < sphere_num; ++i) {
        double best = 1.0e300;
        int bestj = 0;
        int hop_ok;
        g_ak_near[i] = -1;
        if (g_akm1)
            hop_ok = (g_hop[i] >= 1);
        else
            hop_ok = (g_hop[i] == 1);
        if (!hop_ok)
            continue;
        for (j = 0; j < node_num; ++j) {
            double dx = g_x0[j] - g_sx0[i];
            double dy = g_y0[j] - g_sy0[i];
            double d2 = dx * dx + dy * dy;
            if (d2 < best) {
                best = d2;
                bestj = j;
            }
        }
        g_ak_near[i] = bestj;
        n++;
    }
    g_n_ak_hop1 = n;
    if (g_akm1)
        printf("[PhaseAKM1] FEM Mode-I bind hop>=1 n=%d (BR extension ux,uy; not uy=0)\n", n);
    else
        printf("[PhaseAK] AK1 hop1 FEM-ux bind n=%d (linear BR extension, not Proxy)\n", n);
}

static void ak1_apply_hop1_fem_ux(void)
{
    int i;
    if (!g_ak1 || !g_ak_near || !g_hop || !g_sx0 || !g_x0)
        return;
    for (i = 0; i < sphere_num; ++i) {
        int j;
        double x0, xn, ux_fem, eps, x_tgt, dt;
        if (g_hop[i] != 1)
            continue;
        j = g_ak_near[i];
        if (j < 0 || j >= node_num)
            continue;
        x0 = g_sx0[i];
        xn = g_x0[j];
        if (fabs(x0) < 1.0e-15 || fabs(xn) < 1.0e-15)
            continue;
        ux_fem = node_x[j] - g_x0[j];
        /* FEM has no nodes inside the DEM strip; nearest is interface.
         * Extrapolate as Brazilian extension u=eps*x, eps from interface,
         * sign forced outward (positive eps). */
        eps = ux_fem / xn;
        if (eps < 0.0)
            eps = -eps;
        x_tgt = x0 + eps * x0;
        dt = (proto_dt > 1.0e-20) ? proto_dt : 1.0e-8;
        sphere_vx[i] = (x_tgt - sphere_x[i]) / dt;
        sphere_x[i] = x_tgt;
    }
}

static void apply_akm1_mode_i_field(void)
{
    int i;
    double dt;

    if (!g_akm1 || !g_ak_near || !g_hop || !g_sx0 || !g_sy0 || !g_x0 || !g_y0)
        return;
    dt = (proto_dt > 1.0e-20) ? proto_dt : 1.0e-8;
    for (i = 0; i < sphere_num; ++i) {
        int j;
        double x0, y0, xn, yn, ux_fem, uy_fem, x_tgt, y_tgt;
        if (g_hop[i] < 1)
            continue;
        if (sphere_motion_mode[i] != MOTION_FREE)
            continue;
        j = g_ak_near[i];
        if (j < 0 || j >= node_num)
            continue;
        x0 = g_sx0[i];
        y0 = g_sy0[i];
        xn = g_x0[j];
        yn = g_y0[j];
        ux_fem = node_x[j] - g_x0[j];
        uy_fem = node_y[j] - g_y0[j];
        /* Strip has no FEM nodes: Mode-I linear field u=eps*X from nearest
         * interface node. Use signed FEM strain; do not pin uy=0. */
        x_tgt = sphere_x[i];
        y_tgt = sphere_y[i];
        if (fabs(xn) > 1.0e-12)
            x_tgt = x0 + (ux_fem / xn) * x0;
        if (fabs(yn) > 1.0e-12)
            y_tgt = y0 + (uy_fem / yn) * y0;
        sphere_vx[i] = (x_tgt - sphere_x[i]) / dt;
        sphere_vy[i] = (y_tgt - sphere_y[i]) / dt;
        sphere_x[i] = x_tgt;
        sphere_y[i] = y_tgt;
    }
}

static void apply_ar16a_hop2_follow(void)
{
    int i, n1 = 0;
    double sum_eps = 0.0, eps, dt, x0, x_tgt;

    if (!g_ar16a || !g_sx0 || !g_hop)
        return;
    for (i = 0; i < sphere_num; ++i) {
        if (g_hop[i] != 1)
            continue;
        x0 = g_sx0[i];
        if (fabs(x0) < 1.0e-15)
            continue;
        sum_eps += (sphere_x[i] - x0) / x0;
        n1++;
    }
    eps = (n1 > 0) ? (sum_eps / (double)n1) : 0.0;
    g_ar16a_eps1 = eps;
    dt = (proto_dt > 1.0e-20) ? proto_dt : 1.0e-8;
    for (i = 0; i < sphere_num; ++i) {
        if (g_hop[i] != 2)
            continue;
        x0 = g_sx0[i];
        if (fabs(x0) < 1.0e-15)
            continue;
        x_tgt = x0 + g_ar16a_alpha * eps * x0;
        sphere_vx[i] = (x_tgt - sphere_x[i]) / dt;
        sphere_x[i] = x_tgt;
    }
}

static void apply_ar18a_hop1_uy0(void)
{
    int i;
    if (!g_ar18a || !g_sy0 || !g_hop)
        return;
    for (i = 0; i < sphere_num; ++i) {
        if (g_hop[i] != 1)
            continue;
        sphere_y[i] = g_sy0[i];
        sphere_vy[i] = 0.0;
    }
}

static void apply_ar18b_hop2_uy0(void)
{
    int i;
    if (!g_ar18b || !g_sy0 || !g_hop)
        return;
    for (i = 0; i < sphere_num; ++i) {
        if (g_hop[i] != 2)
            continue;
        sphere_y[i] = g_sy0[i];
        sphere_vy[i] = 0.0;
    }
}

static void apply_ar18c_hop3_uy0(void)
{
    int i;
    if (!g_ar18c || !g_sy0 || !g_hop)
        return;
    for (i = 0; i < sphere_num; ++i) {
        if (g_hop[i] != 3)
            continue;
        sphere_y[i] = g_sy0[i];
        sphere_vy[i] = 0.0;
    }
}

static int bond_ang_class(int a, int c, double *ang_deg)
{
    double dx, dy, L, absn, ang;
    dx = sphere_x[c] - sphere_x[a];
    dy = sphere_y[c] - sphere_y[a];
    L = sqrt(dx * dx + dy * dy);
    if (L < 1.0e-30) {
        if (ang_deg) *ang_deg = 0.0;
        return 0;
    }
    absn = fabs(dx / L);
    ang = acos(absn > 1.0 ? 1.0 : absn) * 180.0 / PI_CONST;
    if (ang_deg) *ang_deg = ang;
    if (absn >= cos(HORIZ_ANG_DEG * PI_CONST / 180.0)) return 0;
    if (fabs(dy / L) >= cos(HORIZ_ANG_DEG * PI_CONST / 180.0)) return 1;
    return 2;
}

static int geom_search(CandidateList *out, NeighborGeomKind kind, double lam)
{
    NeighborGeomConfig cfg;
    memset(&cfg, 0, sizeof(cfg));
    cfg.kind = kind;
    cfg.geom_lambda_max = lam;
    cfg.geom_touch_eps = 1.0e-6 * g_pack_R;
    cfg.geom_rcut = g_pack_sp * 1.42;
    cfg.R_ref = g_pack_R;
    cfg.free_free_only = 1;
    return neighbor_search_geom_pairs(out, &cfg);
}

static void dump_cand_csv(const CandidateList *c, const char *path, const char *tag)
{
    FILE *fp;
    int i;
    char *is_att;
    is_att = (char *)calloc((size_t)sphere_num, 1);
    if (!is_att) return;
    for (i = 0; i < pc_attach_num; ++i) {
        int s = pc_attach_sphere_id[i];
        if (s >= 0 && s < sphere_num && pc_attach_valid[i]) is_att[s] = 1;
    }
    fp = fopen(path, "w");
    if (!fp) { free(is_att); return; }
    fprintf(fp, "tag,ia,ib,dist,gap,lambda,ang_x_deg,class,aa,ab,role\n");
    for (i = 0; i < c->n; ++i) {
        int a = c->pairs[i].id_a, b = c->pairs[i].id_b;
        double Ri = sphere_radius[a], Rj = sphere_radius[b];
        double lam = (Ri + Rj > 0) ? c->pairs[i].dist / (Ri + Rj) : 0.0;
        double ang;
        int cls = bond_ang_class(a, b, &ang);
        int aa = is_att[a], ab = is_att[b];
        const char *role = (aa != ab) ? "ATTACH_nonATTACH" :
                           (aa ? "ATTACH_ATTACH" : "DEEP_DEEP");
        const char *cn = (cls == 0) ? "horiz" : ((cls == 1) ? "vert" : "oblique");
        fprintf(fp, "%s,%d,%d,%.8e,%.8e,%.8e,%.4f,%s,%d,%d,%s\n",
                tag, a, b, c->pairs[i].dist, c->pairs[i].gap, lam, ang, cn,
                aa, ab, role);
    }
    fclose(fp);
    free(is_att);
}

/* Temporary hop BFS on candidate edges (before bonds). */
static void hop_on_cands(const CandidateList *c)
{
    int i, e, qh, qt, n_edge;
    int *ea, *eb, *queue;
    free(g_hop);
    g_hop = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    ea = (int *)malloc(sizeof(int) * (size_t)(c->n > 0 ? c->n : 1));
    eb = (int *)malloc(sizeof(int) * (size_t)(c->n > 0 ? c->n : 1));
    queue = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    if (!g_hop || !ea || !eb || !queue) {
        free(ea); free(eb); free(queue);
        return;
    }
    for (i = 0; i < sphere_num; ++i) g_hop[i] = -1;
    n_edge = 0;
    for (e = 0; e < c->n; ++e) {
        int a = c->pairs[e].id_a, b = c->pairs[e].id_b;
        if (a < 0 || b < 0 || a >= sphere_num || b >= sphere_num) continue;
        if (sphere_motion_mode[a] != MOTION_FREE ||
            sphere_motion_mode[b] != MOTION_FREE) continue;
        ea[n_edge] = a; eb[n_edge] = b; n_edge++;
    }
    qh = qt = 0;
    for (i = 0; i < sphere_num; ++i) {
        if (!g_is_attach || !g_is_attach[i]) continue;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        g_hop[i] = 0;
        queue[qt++] = i;
    }
    while (qh < qt) {
        int u = queue[qh++];
        int hu = g_hop[u];
        for (e = 0; e < n_edge; ++e) {
            int v = -1;
            if (ea[e] == u) v = eb[e];
            else if (eb[e] == u) v = ea[e];
            else continue;
            if (g_hop[v] >= 0) continue;
            g_hop[v] = hu + 1;
            queue[qt++] = v;
        }
    }
    g_max_hop = 0;
    g_n_hop1 = g_n_hop2 = g_n_hop_unreach = 0;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        if (g_hop[i] > g_max_hop) g_max_hop = g_hop[i];
        if (g_hop[i] == 1) g_n_hop1++;
        if (g_hop[i] == 2) g_n_hop2++;
        if (g_hop[i] < 0) g_n_hop_unreach++;
    }
    if (g_max_hop > HOP_MAX_TRACK - 1) g_max_hop = HOP_MAX_TRACK - 1;
    free(ea); free(eb); free(queue);
    printf("[PhaseAD] cand-hop: hop1=%d hop2=%d max=%d unreach=%d edges=%d\n",
           g_n_hop1, g_n_hop2, g_max_hop, g_n_hop_unreach, n_edge);
}

static void audit_wide(const CandidateList *c)
{
    FILE *fp;
    int i;
    char *is_att;
    g_n_att_h1_rad = g_n_att_h1_alt = 0;
    g_n_att_h2_rad = g_n_att_h2_alt = 0;
    g_n_radial = g_n_alt = 0;
    is_att = (char *)calloc((size_t)sphere_num, 1);
    if (!is_att) return;
    for (i = 0; i < pc_attach_num; ++i) {
        int s = pc_attach_sphere_id[i];
        if (s >= 0 && s < sphere_num && pc_attach_valid[i]) is_att[s] = 1;
    }
    fp = fopen(out_subpath("/report/z1_attach_cross.csv"), "w");
    if (fp)
        fprintf(fp, "ia,ib,ha,hb,ang,class,lambda,role\n");
    for (i = 0; i < c->n; ++i) {
        int a = c->pairs[i].id_a, b = c->pairs[i].id_b;
        int aa = is_att[a], ab = is_att[b];
        int ha = g_hop ? g_hop[a] : -1, hb = g_hop ? g_hop[b] : -1;
        double ang, Ri = sphere_radius[a], Rj = sphere_radius[b];
        double lam = (Ri + Rj > 0) ? c->pairs[i].dist / (Ri + Rj) : 0.0;
        int cls = bond_ang_class(a, b, &ang);
        const char *cn = (cls == 0) ? "horiz" : ((cls == 1) ? "vert" : "oblique");
        const char *role = "other";
        int hmin, hmax;
        if (aa == ab) {
            if (fp)
                fprintf(fp, "%d,%d,%d,%d,%.4f,%s,%.8e,%s\n",
                        a, b, ha, hb, ang, cn, lam,
                        aa ? "within_attach" : "within_deep");
            continue;
        }
        hmin = (ha < hb) ? ha : hb;
        hmax = (ha > hb) ? ha : hb;
        if (cls == 0) g_n_radial++; else g_n_alt++;
        if (hmin == 0 && hmax == 1) {
            role = "cross_0_1";
            if (cls == 0) g_n_att_h1_rad++; else g_n_att_h1_alt++;
        } else if (hmin == 0 && hmax >= 2) {
            role = "cross_0_deep";
            if (cls == 0) g_n_att_h2_rad++; else g_n_att_h2_alt++;
        } else {
            role = "attach_misc";
        }
        if (fp)
            fprintf(fp, "%d,%d,%d,%d,%.4f,%s,%.8e,%s\n",
                    a, b, ha, hb, ang, cn, lam, role);
    }
    if (fp) fclose(fp);
    free(is_att);
    g_fail_no_alt = ((g_n_att_h1_alt + g_n_att_h2_alt) == 0) ? 1 : 0;
    printf("[PhaseAD] ATTACH cross: h1 rad/alt=%d/%d deep rad/alt=%d/%d fail_no_alt=%d\n",
           g_n_att_h1_rad, g_n_att_h1_alt, g_n_att_h2_rad, g_n_att_h2_alt,
           g_fail_no_alt);
}

static int select_min_keep(const CandidateList *c, char *keep)
{
    int i, nkeep = 0, ndrop = 0;
    char *is_att, *att_alt;
    is_att = (char *)calloc((size_t)sphere_num, 1);
    att_alt = (char *)calloc((size_t)sphere_num, 1);
    if (!is_att || !att_alt) { free(is_att); free(att_alt); return -1; }
    for (i = 0; i < pc_attach_num; ++i) {
        int s = pc_attach_sphere_id[i];
        if (s >= 0 && s < sphere_num && pc_attach_valid[i]) is_att[s] = 1;
    }
    for (i = 0; i < c->n; ++i) {
        int a = c->pairs[i].id_a, b = c->pairs[i].id_b;
        int aa = is_att[a], ab = is_att[b], att, cls;
        if (aa == ab) continue;
        att = aa ? a : b;
        cls = bond_ang_class(a, b, NULL);
        if (cls != 0) att_alt[att] = 1;
    }
    for (i = 0; i < c->n; ++i) {
        int a = c->pairs[i].id_a, b = c->pairs[i].id_b;
        int aa = is_att[a], ab = is_att[b], att, cls;
        keep[i] = 1;
        if (aa == ab) { nkeep++; continue; }
        att = aa ? a : b;
        cls = bond_ang_class(a, b, NULL);
        /* Baseline: RADIAL + att_has_alt → drop.
         * AR1 repair: keep ATTACH RADIAL even if ALT exists (only change). */
        if (cls == 0 && att_alt[att] && !g_ar1) {
            keep[i] = 0;
            ndrop++;
        } else
            nkeep++;
    }
    free(is_att); free(att_alt);
    g_n_spoke_cut = ndrop;
    g_n_bond_active = nkeep;
    g_n_spoke_keep = nkeep;
    printf("[PhaseAD] Y2 minimal subset keep=%d drop_radial=%d of %d%s\n",
           nkeep, ndrop, c->n, g_ar1 ? " (AR1 keep_RADIAL)" : "");
    return 0;
}

/*
 * Y discovery: always census. Store wide list for Y2/Y3.
 * Does NOT write all bonds; product chain replaced later.
 */
static int run_phase_ad_discovery(void)
{
    CandidateList touch, lam005, wide;
    int cap = proto_cap_bond > 0 ? proto_cap_bond : 262144;
    FILE *fp;

    if (candidate_list_init(&touch, cap) != 0) return -1;
    if (candidate_list_init(&lam005, cap) != 0) { candidate_list_free(&touch); return -1; }
    if (candidate_list_init(&wide, cap) != 0) {
        candidate_list_free(&touch); candidate_list_free(&lam005); return -1;
    }

    if (geom_search(&touch, NEIGHBOR_GEOM_TOUCH, 0.0) != 0) return -1;
    if (geom_search(&lam005, NEIGHBOR_GEOM_LAMBDA, LAMBDA_CAP) != 0) return -1;
    if (geom_search(&wide, NEIGHBOR_GEOM_LAMBDA, LAMBDA_WIDE) != 0) return -1;
    g_n_touch = touch.n;
    g_n_lam005 = lam005.n;
    g_n_lam142 = wide.n;
    printf("[PhaseAD] Y0 census: TOUCH=%d λ%.3f=%d λ%.2f=%d (gap_tol untouched)\n",
           g_n_touch, LAMBDA_CAP, g_n_lam005, LAMBDA_WIDE, g_n_lam142);

    dump_cand_csv(&touch, out_subpath("/report/z0_cand_touch.csv"), "TOUCH");
    dump_cand_csv(&lam005, out_subpath("/report/z0_cand_lam005.csv"), "LAM005");
    dump_cand_csv(&wide, out_subpath("/report/z0_cand_lam142.csv"), "LAM142");

    fp = fopen(out_subpath("/report/z0_census.csv"), "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "n_touch,%d\n", g_n_touch);
        fprintf(fp, "n_lambda_1_005,%d\n", g_n_lam005);
        fprintf(fp, "n_lambda_1_42,%d\n", g_n_lam142);
        fprintf(fp, "delta_005_vs_touch,%d\n", g_n_lam005 - g_n_touch);
        fprintf(fp, "delta_142_vs_touch,%d\n", g_n_lam142 - g_n_touch);
        fclose(fp);
    }

    /* need g_is_attach for hop — filled later in capture; here use pc_attach */
    {
        int i;
        free(g_is_attach);
        g_is_attach = (char *)calloc((size_t)sphere_num, 1);
        for (i = 0; i < pc_attach_num; ++i) {
            int s = pc_attach_sphere_id[i];
            if (s >= 0 && s < sphere_num && pc_attach_valid[i])
                g_is_attach[s] = 1;
        }
    }
    hop_on_cands(&wide);
    audit_wide(&wide);

    /* stash wide for Y2 */
    if (g_wide_ready) {
        candidate_list_free(&g_wide);
        free(g_keep);
        g_keep = NULL;
        g_wide_ready = 0;
    }
    if (candidate_list_init(&g_wide, wide.n > 0 ? wide.n : 1) != 0) return -1;
    {
        int i;
        for (i = 0; i < wide.n; ++i)
            candidate_list_push(&g_wide, wide.pairs[i].id_a, wide.pairs[i].id_b,
                                wide.pairs[i].dist, wide.pairs[i].gap, CAND_SRC_GEOM);
    }
    g_keep = (char *)calloc((size_t)(wide.n > 0 ? wide.n : 1), 1);
    if (!g_keep) return -1;
    if (select_min_keep(&wide, g_keep) != 0) return -1;
    g_wide_ready = 1;

    /* AR3-A: force-keep near-horiz hop1–hop1 in wide (single variable). */
    if (g_ar3 && g_keep && g_hop) {
        int i, nkeep2 = 0;
        g_ar3_n_w1h_wide = 0;
        g_ar3_n_w1h_forced = 0;
        for (i = 0; i < wide.n; ++i) {
            int a = wide.pairs[i].id_a, c = wide.pairs[i].id_b;
            int ha, hc, cls;
            if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num)
                continue;
            ha = g_hop[a];
            hc = g_hop[c];
            if (!(ha == 1 && hc == 1))
                continue;
            cls = bond_ang_class(a, c, NULL);
            if (cls != 0)
                continue;
            g_ar3_n_w1h_wide++;
            if (!g_keep[i]) {
                g_keep[i] = 1;
                g_ar3_n_w1h_forced++;
            }
        }
        for (i = 0; i < wide.n; ++i)
            if (g_keep[i]) nkeep2++;
        g_n_bond_active = nkeep2;
        g_n_spoke_keep = nkeep2;
        g_ar3_need_geom = (g_ar3_n_w1h_wide == 0) ? 1 : 0;
        printf("[PhaseAR3] wide hop1-hop1 near-horiz n=%d forced_keep=%d%s\n",
               g_ar3_n_w1h_wide, g_ar3_n_w1h_forced,
               g_ar3_need_geom ? " => AR3_NEED_GEOM_HORIZ_W1" : "");
    }

    /* ledger of keep/drop on wide */
    {
        FILE *fl = fopen(out_subpath("/report/ad_edge_ledger.csv"), "w");
        int i;
        char *is_att = (char *)calloc((size_t)sphere_num, 1);
        for (i = 0; i < pc_attach_num; ++i) {
            int s = pc_attach_sphere_id[i];
            if (s >= 0 && s < sphere_num && pc_attach_valid[i]) is_att[s] = 1;
        }
        if (fl)
            fprintf(fl, "ia,ib,kind,action,ang,lambda\n");
        for (i = 0; i < wide.n; ++i) {
            int a = wide.pairs[i].id_a, b = wide.pairs[i].id_b;
            int aa = is_att[a], ab = is_att[b], cls;
            double ang, Ri = sphere_radius[a], Rj = sphere_radius[b];
            double lam = (Ri + Rj > 0) ? wide.pairs[i].dist / (Ri + Rj) : 0.0;
            const char *kind, *act;
            cls = bond_ang_class(a, b, &ang);
            if (aa == ab) kind = "L";
            else kind = (cls == 0) ? "RADIAL" : ((cls == 1) ? "ALT_VERT" : "ALT_OBL");
            act = g_keep[i] ? "KEEP" : "DROP";
            if (fl)
                fprintf(fl, "%d,%d,%s,%s,%.4f,%.8e\n", a, b, kind, act, ang, lam);
        }
        if (fl) fclose(fl);
        free(is_att);
    }

    candidate_list_free(&touch);
    candidate_list_free(&lam005);
    candidate_list_free(&wide);

    /* Z always loads; Z0 keeps TOUCH builder, Z1 uses minimal subset */
    g_topo_only = 0;
    if (g_y_stage >= 2 && g_fail_no_alt) {
        fprintf(stderr, "[PhaseAD] Z1 needs ALT but fail_no_alt=1\n");
        return -2;
    }
    printf("[PhaseAD] case=%s builder=%s fail_no_alt=%d\n",
           g_case_label, (g_y_stage >= 2) ? "CAPN_MIN" : "TOUCH", g_fail_no_alt);
    g_ledger_ok = 1;
    return 0;
}

static void build_hop_bfs(void)
{
    int i, b, qh, qt;
    int *adj_a = NULL, *adj_b = NULL, n_edge = 0;
    int *queue = NULL;
    int n_free = 0;

    free(g_hop);
    g_hop = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    if (!g_hop)
        return;
    for (i = 0; i < sphere_num; ++i)
        g_hop[i] = -1;

    adj_a = (int *)malloc(sizeof(int) * (size_t)(bond_num > 0 ? bond_num : 1));
    adj_b = (int *)malloc(sizeof(int) * (size_t)(bond_num > 0 ? bond_num : 1));
    queue = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    if (!adj_a || !adj_b || !queue) {
        free(adj_a); free(adj_b); free(queue);
        return;
    }

    for (b = 0; b < bond_num; ++b) {
        int ia = bond_sphereA[b], ib = bond_sphereB[b];
        if (ia < 0 || ib < 0 || ia >= sphere_num || ib >= sphere_num)
            continue;
        if (bond_active[b] != BOND_ACTIVE)
            continue;
        if (sphere_motion_mode[ia] != MOTION_FREE ||
            sphere_motion_mode[ib] != MOTION_FREE)
            continue;
        adj_a[n_edge] = ia;
        adj_b[n_edge] = ib;
        n_edge++;
    }

    qh = qt = 0;
    for (i = 0; i < sphere_num; ++i) {
        if (!g_is_attach[i])
            continue;
        if (sphere_motion_mode[i] != MOTION_FREE)
            continue;
        g_hop[i] = 0;
        queue[qt++] = i;
        n_free++;
    }

    while (qh < qt) {
        int u = queue[qh++];
        int hu = g_hop[u];
        for (b = 0; b < n_edge; ++b) {
            int v = -1;
            if (adj_a[b] == u) v = adj_b[b];
            else if (adj_b[b] == u) v = adj_a[b];
            else continue;
            if (g_hop[v] >= 0)
                continue;
            g_hop[v] = hu + 1;
            queue[qt++] = v;
        }
    }

    g_max_hop = 0;
    for (i = 0; i < sphere_num; ++i) {
        if (g_hop[i] > g_max_hop)
            g_max_hop = g_hop[i];
    }
    if (g_max_hop > HOP_MAX_TRACK - 1)
        g_max_hop = HOP_MAX_TRACK - 1;

    g_n_hop1 = 0;
    g_n_hop_unreach = 0;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE)
            continue;
        if (g_hop[i] == 1)
            g_n_hop1++;
        if (g_hop[i] < 0)
            g_n_hop_unreach++;
    }

    free(adj_a); free(adj_b); free(queue);
    printf("[PhaseAD] hop BFS: n_attach_seed=%d max_hop=%d edges=%d hop1=%d unreach=%d\n",
           n_free, g_max_hop, n_edge, g_n_hop1, g_n_hop_unreach);
}

static void capture_sphere_x0_and_attach(void)
{
    int i, a;
    free(g_is_attach); free(g_sx0); free(g_sy0); free(g_sz0);
    g_is_attach = (char *)calloc((size_t)sphere_num, 1);
    g_sx0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_sy0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_sz0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!g_is_attach || !g_sx0 || !g_sy0 || !g_sz0)
        return;
    for (i = 0; i < sphere_num; ++i) {
        g_sx0[i] = sphere_x[i];
        g_sy0[i] = sphere_y[i];
        g_sz0[i] = sphere_z[i];
    }
    for (a = 0; a < pc_attach_num; ++a) {
        int s = pc_attach_sphere_id[a];
        if (s >= 0 && s < sphere_num && pc_attach_valid[a])
            g_is_attach[s] = 1;
    }
    build_hop_bfs();
}


/* Phase R: one-shot detailed ATTACH/hop1 + cross_0_1 audit. */
static void dump_attach_hop1_audit(int step, double load)
{
    FILE *fp, *fb, *fd;
    int i, b;
    double cos_lim = cos(HORIZ_ANG_DEG * PI_CONST / 180.0);
    double *bond_fx_on = NULL;
    double *bond_fy_on = NULL;

    if (!g_sx0 || !g_hop)
        return;

    bond_fx_on = (double *)calloc((size_t)sphere_num, sizeof(double));
    bond_fy_on = (double *)calloc((size_t)sphere_num, sizeof(double));
    if (!bond_fx_on || !bond_fy_on) {
        free(bond_fx_on); free(bond_fy_on);
        return;
    }

    /* Recompute axial bond force contributions (ks=0 path) onto spheres. */
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        double dx, dy, dz, L, nx, ny, nz, fn, fx, fy;
        if (bond_active[b] != BOND_ACTIVE)
            continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num)
            continue;
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        if (L < 1.0e-30)
            continue;
        nx = dx / L; ny = dy / L; nz = dz / L;
        (void)nz;
        fn = bond_fn[b];
        fx = -fn * nx;
        fy = -fn * ny;
        bond_fx_on[a] += fx;
        bond_fy_on[a] += fy;
        bond_fx_on[c] -= fx;
        bond_fy_on[c] -= fy;
    }

    fp = fopen(out_subpath("/report/hop01_particles.csv"), "w");
    if (fp) {
        fprintf(fp,
                "step,load,sphere,hop,x0,y0,r0,sx,"
                "fx_total,fy_total,fx_bond,fy_bond,"
                "fx_bond_pos,fx_bond_neg,"
                "ax,ay,vx_out,ux_out,abs_ux,is_center\n");
        for (i = 0; i < sphere_num; ++i) {
            int h;
            double r0, sx, ux, u_out, fbp, fbn;
            int j;
            if (sphere_motion_mode[i] != MOTION_FREE)
                continue;
            h = g_hop[i];
            if (h != 0 && h != 1)
                continue;
            r0 = sqrt(g_sx0[i] * g_sx0[i] + g_sy0[i] * g_sy0[i]);
            sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
            if (fabs(g_sx0[i]) < 1.0e-15)
                sx = (sphere_x[i] >= 0.0) ? 1.0 : -1.0;
            ux = sphere_x[i] - g_sx0[i];
            u_out = ux * sx;

            /* signed bond Fx decomposed by contribution signs from each bond */
            fbp = 0.0;
            fbn = 0.0;
            for (b = 0; b < bond_num; ++b) {
                int a, c, other;
                double dx, dy, L, nx, fn, fxi;
                if (bond_active[b] != BOND_ACTIVE)
                    continue;
                a = bond_sphereA[b];
                c = bond_sphereB[b];
                if (a != i && c != i)
                    continue;
                other = (a == i) ? c : a;
                (void)other;
                dx = sphere_x[a] - sphere_x[c];
                dy = sphere_y[a] - sphere_y[c];
                L = sqrt(dx * dx + dy * dy);
                if (L < 1.0e-30)
                    continue;
                nx = dx / L;
                fn = bond_fn[b];
                /* force on i along +x */
                if (a == i)
                    fxi = -fn * nx;
                else
                    fxi = fn * nx;
                if (fxi > 0.0) fbp += fxi;
                else fbn += fxi;
            }

            fprintf(fp,
                    "%d,%.8e,%d,%d,%.8e,%.8e,%.8e,%.3f,"
                    "%.8e,%.8e,%.8e,%.8e,"
                    "%.8e,%.8e,"
                    "%.8e,%.8e,%.8e,%.8e,%.8e,%d\n",
                    step, load, i, h, g_sx0[i], g_sy0[i], r0, sx,
                    sphere_fx[i], sphere_fy[i], bond_fx_on[i], bond_fy_on[i],
                    fbp, fbn,
                    sphere_ax[i], sphere_ay[i],
                    sphere_vx[i] * sx, u_out,
                    (u_out >= 0.0) ? u_out : -u_out,
                    (r0 < CENTER_R_FRAC * RD_META) ? 1 : 0);
            (void)j;
        }
        fclose(fp);
    }

    fb = fopen(out_subpath("/report/cross_0_1_bonds.csv"), "w");
    fd = fopen(out_subpath("/report/hop1_incident_bonds.csv"), "w");
    if (fb)
        fprintf(fb,
                "step,bond,a,b,ha,hb,"
                "x0a,y0a,x0b,y0b,nx0,ny0,ang_x_deg,class,"
                "du_axial,fn,eng,L,L0,"
                "ux_a_out,ux_b_out,vx_a_out,vx_b_out,"
                "kin_a,kin_b,pair_oppose,sep_app\n");
    if (fd)
        fprintf(fd,
                "step,bond,a,b,ha,hb,role,"
                "nx0,ny0,ang_x_deg,class,"
                "du_axial,fn,eng,ux_a_out,ux_b_out,sep_app\n");

    for (b = 0; b < bond_num; ++b) {
        int a, c, ha, hb, hmin, hmax;
        double x0a, y0a, x0b, y0b, dx0, dy0, L0g, nx, ny, absn, ang;
        double dux, duy, du, L, eng;
        double uxa, uxb, vxa, vxb, sxa, sxb;
        int kin_a, kin_b, oppose;
        const char *cls;
        int is_cross01, is_hop1_inc;
        char role[32];

        if (bond_active[b] != BOND_ACTIVE)
            continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num)
            continue;
        ha = g_hop[a];
        hb = g_hop[c];
        if (ha < 0 || hb < 0)
            continue;
        hmin = (ha < hb) ? ha : hb;
        hmax = (ha > hb) ? ha : hb;
        is_cross01 = (hmin == 0 && hmax == 1);
        is_hop1_inc = (ha == 1 || hb == 1);
        if (!is_cross01 && !is_hop1_inc)
            continue;

        x0a = g_sx0[a]; y0a = g_sy0[a];
        x0b = g_sx0[c]; y0b = g_sy0[c];
        dx0 = x0b - x0a;
        dy0 = y0b - y0a;
        L0g = sqrt(dx0 * dx0 + dy0 * dy0);
        if (L0g < 1.0e-30)
            continue;
        nx = dx0 / L0g;
        ny = dy0 / L0g;
        absn = (nx >= 0.0) ? nx : -nx;
        ang = acos(absn > 1.0 ? 1.0 : absn) * 180.0 / PI_CONST;
        if (absn >= cos_lim) cls = "horiz";
        else if (fabs(ny) >= cos_lim) cls = "vert";
        else cls = "oblique";

        sxa = (x0a >= 0.0) ? 1.0 : -1.0;
        sxb = (x0b >= 0.0) ? 1.0 : -1.0;
        if (fabs(x0a) < 1.0e-15) sxa = 1.0;
        if (fabs(x0b) < 1.0e-15) sxb = 1.0;
        uxa = (sphere_x[a] - x0a) * sxa;
        uxb = (sphere_x[c] - x0b) * sxb;
        vxa = sphere_vx[a] * sxa;
        vxb = sphere_vx[c] * sxb;
        dux = (sphere_x[c] - x0b) - (sphere_x[a] - x0a);
        duy = (sphere_y[c] - y0b) - (sphere_y[a] - y0a);
        du = dux * nx + duy * ny;
        L = sqrt((sphere_x[c] - sphere_x[a]) * (sphere_x[c] - sphere_x[a]) +
                 (sphere_y[c] - sphere_y[a]) * (sphere_y[c] - sphere_y[a]));
        eng = (bond_L0[b] > 1.0e-30) ? ((L - bond_L0[b]) / bond_L0[b]) : 0.0;
        kin_a = (uxa > 1.0e-16) ? 1 : ((uxa < -1.0e-16) ? -1 : 0);
        kin_b = (uxb > 1.0e-16) ? 1 : ((uxb < -1.0e-16) ? -1 : 0);
        oppose = (kin_a != 0 && kin_b != 0 && kin_a != kin_b) ? 1 : 0;

        if (is_cross01 && fb) {
            fprintf(fb,
                    "%d,%d,%d,%d,%d,%d,"
                    "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.4f,%s,"
                    "%.8e,%.8e,%.8e,%.8e,%.8e,"
                    "%.8e,%.8e,%.8e,%.8e,"
                    "%d,%d,%d,%s\n",
                    step, b, a, c, ha, hb,
                    x0a, y0a, x0b, y0b, nx, ny, ang, cls,
                    du, bond_fn[b], eng, L, bond_L0[b],
                    uxa, uxb, vxa, vxb,
                    kin_a, kin_b, oppose,
                    (du > 1.0e-16) ? "sep" : ((du < -1.0e-16) ? "app" : "zero"));
        }

        if (is_hop1_inc && fd) {
            if (ha == 1 && hb == 1) snprintf(role, sizeof(role), "within_1");
            else if (hmin == 0 && hmax == 1) snprintf(role, sizeof(role), "cross_0_1");
            else if (hmin == 1 && hmax == 2) snprintf(role, sizeof(role), "cross_1_2");
            else snprintf(role, sizeof(role), "other_%d_%d", hmin, hmax);
            fprintf(fd,
                    "%d,%d,%d,%d,%d,%d,%s,"
                    "%.8e,%.8e,%.4f,%s,"
                    "%.8e,%.8e,%.8e,%.8e,%.8e,%s\n",
                    step, b, a, c, ha, hb, role,
                    nx, ny, ang, cls,
                    du, bond_fn[b], eng, uxa, uxb,
                    (du > 1.0e-16) ? "sep" : ((du < -1.0e-16) ? "app" : "zero"));
        }
    }
    if (fb) fclose(fb);
    if (fd) fclose(fd);
    free(bond_fx_on);
    free(bond_fy_on);
    printf("[PhaseAD] wrote hop01/cross_0_1/hop1_incident audit at step=%d\n", step);
}


static void dump_bond_topology(void)
{
    FILE *fp, *fl;
    int b, i, h;
    int n_lat_loop = 0;
    int cross_lr = 0, within1_lr = 0, within1_horiz = 0, within1_vert = 0, within1_obl = 0;
    double cos_lim = cos(HORIZ_ANG_DEG * PI_CONST / 180.0);

    fp = fopen(out_subpath("/report/bond_topology.csv"), "w");
    if (!fp) return;
    fprintf(fp, "bond,a,b,ha,hb,role,x0a,y0a,x0b,y0b,nx,ny,ang_x_deg,class,lr_opp,center_a,center_b\n");
    for (b = 0; b < bond_num; ++b) {
        int a, c, ha, hb, hmin, hmax;
        double x0a, y0a, x0b, y0b, dx0, dy0, L0g, nx, ny, absn, ang;
        const char *cls, *role;
        int lr, ca, cb;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b]; c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
        ha = g_hop[a]; hb = g_hop[c];
        if (ha < 0 || hb < 0) continue;
        hmin = (ha < hb) ? ha : hb; hmax = (ha > hb) ? ha : hb;
        if (hmin == 0 && hmax == 1) role = "cross_0_1";
        else if (ha == 1 && hb == 1) role = "within_1";
        else if (hmin == 1 && hmax == 2) role = "cross_1_2";
        else if (ha == hb) { static char buf[32]; snprintf(buf, sizeof(buf), "within_%d", ha); role = buf; }
        else { static char buf2[32]; snprintf(buf2, sizeof(buf2), "cross_%d_%d", hmin, hmax); role = buf2; }

        x0a = g_sx0[a]; y0a = g_sy0[a]; x0b = g_sx0[c]; y0b = g_sy0[c];
        dx0 = x0b - x0a; dy0 = y0b - y0a;
        L0g = sqrt(dx0 * dx0 + dy0 * dy0);
        if (L0g < 1.0e-30) continue;
        nx = dx0 / L0g; ny = dy0 / L0g;
        absn = (nx >= 0.0) ? nx : -nx;
        ang = acos(absn > 1.0 ? 1.0 : absn) * 180.0 / PI_CONST;
        if (absn >= cos_lim) cls = "horiz";
        else if (fabs(ny) >= cos_lim) cls = "vert";
        else cls = "oblique";
        lr = (x0a * x0b < 0.0) ? 1 : 0;
        ca = (sqrt(x0a * x0a + y0a * y0a) < CENTER_R_FRAC * RD_META) ? 1 : 0;
        cb = (sqrt(x0b * x0b + y0b * y0b) < CENTER_R_FRAC * RD_META) ? 1 : 0;
        fprintf(fp, "%d,%d,%d,%d,%d,%s,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.4f,%s,%d,%d,%d\n",
                b, a, c, ha, hb, role, x0a, y0a, x0b, y0b, nx, ny, ang, cls, lr, ca, cb);
        if (!strcmp(role, "cross_0_1") && lr) cross_lr++;
        if (!strcmp(role, "within_1")) {
            if (lr) within1_lr++;
            if (!strcmp(cls, "horiz")) within1_horiz++;
            else if (!strcmp(cls, "vert")) within1_vert++;
            else within1_obl++;
        }
    }
    fclose(fp);

    /* crude lateral loop proxy: hop1 pairs sharing two attach neighbors (count triangles attach-h1-h1) */
    fl = fopen(out_subpath("/report/path_loop_summary.csv"), "w");
    if (fl) {
        int n_tri = 0;
        for (b = 0; b < bond_num; ++b) {
            int a, c, ha, hb;
            if (bond_active[b] != BOND_ACTIVE) continue;
            a = bond_sphereA[b]; c = bond_sphereB[b];
            if (a < 0 || c < 0) continue;
            ha = g_hop[a]; hb = g_hop[c];
            if (!(ha == 1 && hb == 1)) continue;
            /* if both endpoints connect to some common attach */
            {
                int e1, e2, found = 0;
                for (e1 = 0; e1 < bond_num && !found; ++e1) {
                    int p, q;
                    if (bond_active[e1] != BOND_ACTIVE) continue;
                    p = bond_sphereA[e1]; q = bond_sphereB[e1];
                    if (!((p == a && g_hop[q] == 0) || (q == a && g_hop[p] == 0))) continue;
                    for (e2 = 0; e2 < bond_num; ++e2) {
                        int r, s, att;
                        if (bond_active[e2] != BOND_ACTIVE) continue;
                        r = bond_sphereA[e2]; s = bond_sphereB[e2];
                        if (!((r == c && g_hop[s] == 0) || (s == c && g_hop[r] == 0))) continue;
                        att = (g_hop[r] == 0) ? r : s;
                        if ((p == a && q == att) || (q == a && p == att) ||
                            (r == c && s == att) || (s == c && r == att)) {
                            /* same attach closes triangle */
                            if (((p == a || q == a) && (p == att || q == att)) &&
                                ((r == c || s == c) && (r == att || s == att))) {
                                n_tri++;
                                found = 1;
                                break;
                            }
                        }
                    }
                }
            }
        }
        n_lat_loop = n_tri;
        fprintf(fl, "metric,value\n");
        fprintf(fl, "max_hop,%d\n", g_max_hop);
        fprintf(fl, "cross_0_1_lr_opp,%d\n", cross_lr);
        fprintf(fl, "within_1_lr_opp,%d\n", within1_lr);
        fprintf(fl, "within_1_horiz,%d\n", within1_horiz);
        fprintf(fl, "within_1_vert,%d\n", within1_vert);
        fprintf(fl, "within_1_oblique,%d\n", within1_obl);
        fprintf(fl, "attach_h1_h1_triangles,%d\n", n_lat_loop);
        for (h = 0; h <= g_max_hop; ++h) {
            int n = 0, nc = 0;
            for (i = 0; i < sphere_num; ++i) {
                double r0;
                if (g_hop[i] != h) continue;
                n++;
                r0 = sqrt(g_sx0[i] * g_sx0[i] + g_sy0[i] * g_sy0[i]);
                if (r0 < CENTER_R_FRAC * RD_META) nc++;
            }
            fprintf(fl, "hop%d_n,%d\n", h, n);
            fprintf(fl, "hop%d_n_center,%d\n", h, nc);
        }
        fclose(fl);
    }
    printf("[PhaseAD] topology dumped (within1 H/V/O=%d/%d/%d tri=%d)\n",
           within1_horiz, within1_vert, within1_obl, n_lat_loop);
}


/* Phase Z: per-bond mech ledger for cross_0_1. */
static void dump_ad_mech_ledger(int step, double load)
{
    FILE *fp, *fs;
    int b;
    double net_fout = 0, sum_comp = 0, sum_ten = 0, sum_frad = 0, sum_ftan = 0;
    int n = 0, n_comp = 0, n_ten = 0, n_in = 0, n_out = 0;

    if (!g_sx0 || !g_hop)
        return;
    fp = fopen(out_subpath("/report/ad_bond_mech.csv"), "w");
    if (!fp)
        return;
    fprintf(fp,
            "step,bond,attach,hop1,class,ang_x_deg,"
            "fn,L,L0,eng,mode,"
            "fx_att,fy_att,fx_h1,fy_h1,"
            "fout_att,fout_h1,frad_h1,ftan_h1,"
            "erx_h,ery_h,etx_h,ety_h,"
            "nx0,ny0,lambda0,contrib_to_c01_net\n");

    for (b = 0; b < bond_num; ++b) {
        int a, c, ha, hb, sa, sh;
        double dx0, dy0, L0g, nx0, ny0, absn, ang;
        double dx, dy, L, nx, ny, fn, eng;
        double fxa, fya, fxh, fyh;
        double rh, erxh, eryh, etxh, etyh;
        double sxa, sxh, fout_a, fout_h, fr_h, ft_h;
        double Ri, Rj, lam0;
        const char *cls, *mode;
        if (bond_active[b] != BOND_ACTIVE && bond_break_step[b] != step)
            continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num)
            continue;
        ha = g_hop[a];
        hb = g_hop[c];
        if (!((ha == 0 && hb == 1) || (ha == 1 && hb == 0)))
            continue;
        if (ha == 0) { sa = a; sh = c; }
        else { sa = c; sh = a; }

        dx0 = g_sx0[sh] - g_sx0[sa];
        dy0 = g_sy0[sh] - g_sy0[sa];
        L0g = sqrt(dx0 * dx0 + dy0 * dy0);
        if (L0g < 1.0e-30)
            continue;
        nx0 = dx0 / L0g;
        ny0 = dy0 / L0g;
        absn = fabs(nx0);
        ang = acos(absn > 1.0 ? 1.0 : absn) * 180.0 / PI_CONST;
        if (absn >= cos(HORIZ_ANG_DEG * PI_CONST / 180.0)) cls = "horiz";
        else if (fabs(ny0) >= cos(HORIZ_ANG_DEG * PI_CONST / 180.0)) cls = "vert";
        else cls = "oblique";

        dx = sphere_x[sa] - sphere_x[sh];
        dy = sphere_y[sa] - sphere_y[sh];
        L = sqrt(dx * dx + dy * dy);
        if (L < 1.0e-30)
            continue;
        nx = dx / L;
        ny = dy / L;
        fn = bond_fn[b];
        eng = (bond_L0[b] > 1.0e-30) ? ((L - bond_L0[b]) / bond_L0[b]) : 0.0;
        /* convention: fn>0 tension (extension) in this codebase? check: usually fn = kn*(L-L0) */
        mode = (fn > 1.0e-12) ? "tension" : ((fn < -1.0e-12) ? "compression" : "zero");

        fxa = -fn * nx;
        fya = -fn * ny;
        fxh = -fxa;
        fyh = -fya;

        rh = sqrt(g_sx0[sh] * g_sx0[sh] + g_sy0[sh] * g_sy0[sh]);
        if (rh < 1.0e-15) {
            erxh = (g_sx0[sh] >= 0.0) ? 1.0 : -1.0;
            eryh = 0.0;
        } else {
            erxh = g_sx0[sh] / rh;
            eryh = g_sy0[sh] / rh;
        }
        etxh = -eryh;
        etyh = erxh;

        sxa = (g_sx0[sa] >= 0.0) ? 1.0 : -1.0;
        sxh = (g_sx0[sh] >= 0.0) ? 1.0 : -1.0;
        if (fabs(g_sx0[sa]) < 1.0e-15) sxa = 1.0;
        if (fabs(g_sx0[sh]) < 1.0e-15) sxh = 1.0;
        fout_a = fxa * sxa;
        fout_h = fxh * sxh;
        fr_h = fxh * erxh + fyh * eryh;
        ft_h = fxh * etxh + fyh * etyh;

        Ri = sphere_radius[sa];
        Rj = sphere_radius[sh];
        lam0 = (Ri + Rj > 0.0) ? L0g / (Ri + Rj) : 0.0;

        net_fout += fout_h;
        sum_frad += fr_h;
        sum_ftan += ft_h;
        if (fn < 0.0) { sum_comp += fn; n_comp++; }
        else if (fn > 0.0) { sum_ten += fn; n_ten++; }
        if (fout_h < 0.0) n_in++;
        else if (fout_h > 0.0) n_out++;
        n++;

        fprintf(fp,
                "%d,%d,%d,%d,%s,%.4f,"
                "%.8e,%.8e,%.8e,%.8e,%s,"
                "%.8e,%.8e,%.8e,%.8e,"
                "%.8e,%.8e,%.8e,%.8e,"
                "%.8e,%.8e,%.8e,%.8e,"
                "%.8e,%.8e,%.8e,%.8e\n",
                step, b, sa, sh, cls, ang,
                fn, L, bond_L0[b], eng, mode,
                fxa, fya, fxh, fyh,
                fout_a, fout_h, fr_h, ft_h,
                erxh, eryh, etxh, etyh,
                nx0, ny0, lam0, fout_h);
    }
    fclose(fp);

    fs = fopen(out_subpath("/report/ad_mech_summary.csv"), "w");
    if (fs) {
        fprintf(fs, "metric,value\n");
        fprintf(fs, "step,%d\n", step);
        fprintf(fs, "load,%.8e\n", load);
        fprintf(fs, "case,%s\n", g_case_label);
        fprintf(fs, "n_cross_0_1,%d\n", n);
        fprintf(fs, "c01_fout_net,%.8e\n", net_fout);
        fprintf(fs, "n_compression,%d\n", n_comp);
        fprintf(fs, "n_tension,%d\n", n_ten);
        fprintf(fs, "sum_fn_compression,%.8e\n", sum_comp);
        fprintf(fs, "sum_fn_tension,%.8e\n", sum_ten);
        fprintf(fs, "n_fout_inward,%d\n", n_in);
        fprintf(fs, "n_fout_outward,%d\n", n_out);
        fprintf(fs, "sum_frad_h1,%.8e\n", sum_frad);
        fprintf(fs, "sum_ftan_h1,%.8e\n", sum_ftan);
        fclose(fs);
    }
    printf("[PhaseAD] mech ledger n=%d c01_fout_net=%.3e comp/ten=%d/%d in/out=%d/%d\n",
           n, net_fout, n_comp, n_ten, n_in, n_out);
}

/*
 * AG1: ATTACH–hop1 relative displacement on C01 rest axis.
 * du = u_h1 - u_att; n = (x_h1 - x_att)_0 / L0; du_n = du·n ≈ L-L0.
 * Dump only — no kn / packing / topology / C4.
 */
static void dump_c01_du_projection(int step, double load)
{
    FILE *fp, *fs;
    int b, i, n_all = 0, n_load = 0;
    typedef struct {
        int bond, att, h1, side;
        double du_x, du_y, du_n, eng, fn;
        double nx, ny, ux_a, uy_a, ux_h, uy_h;
        double ya0, yh0;
    } Row;
    Row *rows;
    double sum_tx = 0, sum_ty = 0, sum_tn = 0;
    double sum_bx = 0, sum_by = 0, sum_bn = 0;
    int nt = 0, nb = 0, n_rows = 0;

    if (!g_sx0 || !g_sy0 || !g_hop)
        return;
    rows = (Row *)malloc((size_t)bond_num * sizeof(Row));
    if (!rows)
        return;

    for (b = 0; b < bond_num; ++b) {
        int a, c, att, h1, ha, hc;
        double xa0, ya0, xh0, yh0, L0, L;
        double ux_a, uy_a, ux_h, uy_h, du_x, du_y, nx, ny, nn, du_n;
        Row *r;
        if (bond_active[b] != BOND_ACTIVE && bond_break_step[b] != step)
            continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num)
            continue;
        ha = g_hop[a];
        hc = g_hop[c];
        if (!((ha == 0 && hc == 1) || (ha == 1 && hc == 0)))
            continue;
        att = (ha == 0) ? a : c;
        h1 = (ha == 1) ? a : c;
        xa0 = g_sx0[att];
        ya0 = g_sy0[att];
        xh0 = g_sx0[h1];
        yh0 = g_sy0[h1];
        L0 = bond_L0[b];
        if (L0 < 1e-18)
            continue;
        nx = (xh0 - xa0) / L0;
        ny = (yh0 - ya0) / L0;
        nn = sqrt(nx * nx + ny * ny);
        if (nn > 1e-12) {
            nx /= nn;
            ny /= nn;
        }
        ux_a = sphere_x[att] - xa0;
        uy_a = sphere_y[att] - ya0;
        ux_h = sphere_x[h1] - xh0;
        uy_h = sphere_y[h1] - yh0;
        du_x = ux_h - ux_a;
        du_y = uy_h - uy_a;
        du_n = du_x * nx + du_y * ny;
        {
            double dx = sphere_x[h1] - sphere_x[att];
            double dy = sphere_y[h1] - sphere_y[att];
            L = sqrt(dx * dx + dy * dy);
        }
        r = &rows[n_rows++];
        r->bond = b;
        r->att = att;
        r->h1 = h1;
        r->side = (ya0 >= 0.0) ? 1 : -1;
        r->du_x = du_x;
        r->du_y = du_y;
        r->du_n = du_n;
        r->eng = L - L0;
        r->fn = bond_fn[b];
        r->nx = nx;
        r->ny = ny;
        r->ux_a = ux_a;
        r->uy_a = uy_a;
        r->ux_h = ux_h;
        r->uy_h = uy_h;
        r->ya0 = ya0;
        r->yh0 = yh0;
        n_all++;
    }

    /* loading-end first, then eng ascending (strongest compression) */
    {
        int j, k;
        for (j = 0; j < n_rows; ++j) {
            for (k = j + 1; k < n_rows; ++k) {
                int lj = (fabs(rows[j].ya0) >= 0.04 || fabs(rows[j].yh0) >= 0.04);
                int lk = (fabs(rows[k].ya0) >= 0.04 || fabs(rows[k].yh0) >= 0.04);
                if ((lk && !lj) || (lk == lj && rows[k].eng < rows[j].eng)) {
                    Row tmp = rows[j];
                    rows[j] = rows[k];
                    rows[k] = tmp;
                }
            }
        }
    }

    fp = fopen(out_subpath("/report/c01_du_projection.csv"), "w");
    if (!fp) {
        free(rows);
        return;
    }
    fprintf(fp,
            "step,load,rank_load,bond,attach,hop1,side,loading_end,"
            "nx,ny,du_x,du_y,du_n,L_minus_L0,eng,fn,"
            "ux_att,uy_att,ux_h1,uy_h1,ya0,yh0,"
            "contrib_x,contrib_y\n");
    for (i = 0; i < n_rows; ++i) {
        Row *r = &rows[i];
        int lend = (fabs(r->ya0) >= 0.04 || fabs(r->yh0) >= 0.04);
        int rank = -1;
        double cx = r->du_x * r->nx;
        double cy = r->du_y * r->ny;
        if (lend)
            rank = n_load++;
        fprintf(fp,
                "%d,%.8e,%d,%d,%d,%d,%d,%d,"
                "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                "%.8e,%.8e\n",
                step, load, rank, r->bond, r->att, r->h1, r->side, lend,
                r->nx, r->ny, r->du_x, r->du_y, r->du_n, r->eng, r->eng, r->fn,
                r->ux_a, r->uy_a, r->ux_h, r->uy_h, r->ya0, r->yh0, cx, cy);
        if (lend && rank >= 0 && rank < 18) {
            if (r->side > 0) {
                sum_tx += r->du_x;
                sum_ty += r->du_y;
                sum_tn += r->du_n;
                nt++;
            } else {
                sum_bx += r->du_x;
                sum_by += r->du_y;
                sum_bn += r->du_n;
                nb++;
            }
        }
    }
    fclose(fp);

    fs = fopen(out_subpath("/report/c01_du_projection_summary.csv"), "w");
    if (fs) {
        fprintf(fs, "metric,value\n");
        fprintf(fs, "step,%d\n", step);
        fprintf(fs, "n_c01_all,%d\n", n_all);
        fprintf(fs, "n_c01_loading_end,%d\n", n_load);
        fprintf(fs, "n_top18_used,%d\n", nt + nb);
        fprintf(fs, "top_n,%d\n", nt);
        fprintf(fs, "bot_n,%d\n", nb);
        fprintf(fs, "top_mean_du_x,%.8e\n", nt ? sum_tx / nt : 0.0);
        fprintf(fs, "top_mean_du_y,%.8e\n", nt ? sum_ty / nt : 0.0);
        fprintf(fs, "top_mean_du_n,%.8e\n", nt ? sum_tn / nt : 0.0);
        fprintf(fs, "bot_mean_du_x,%.8e\n", nb ? sum_bx / nb : 0.0);
        fprintf(fs, "bot_mean_du_y,%.8e\n", nb ? sum_by / nb : 0.0);
        fprintf(fs, "bot_mean_du_n,%.8e\n", nb ? sum_bn / nb : 0.0);
        fprintf(fs, "all18_mean_du_x,%.8e\n",
                (nt + nb) ? (sum_tx + sum_bx) / (nt + nb) : 0.0);
        fprintf(fs, "all18_mean_du_y,%.8e\n",
                (nt + nb) ? (sum_ty + sum_by) / (nt + nb) : 0.0);
        fprintf(fs, "all18_mean_du_n,%.8e\n",
                (nt + nb) ? (sum_tn + sum_bn) / (nt + nb) : 0.0);
        fclose(fs);
    }
    printf("[PhaseAD] c01_du_projection n_all=%d loading_end=%d top18=%d/%d\n",
           n_all, n_load, nt, nb);
    printf("[PhaseAD] c01_du means top du_x/du_y/du_n=%.3e/%.3e/%.3e | "
           "bot=%.3e/%.3e/%.3e\n",
           nt ? sum_tx / nt : 0.0, nt ? sum_ty / nt : 0.0,
           nt ? sum_tn / nt : 0.0, nb ? sum_bx / nb : 0.0,
           nb ? sum_by / nb : 0.0, nb ? sum_bn / nb : 0.0);
    free(rows);
}

/* ---- AT1: topology / tension-path audit (diagnostic only; no repair) ---- */
static int g_at_c01_h = 0, g_at_c01_v = 0, g_at_c01_o = 0;
static int g_at_w1_h = 0, g_at_w1_v = 0, g_at_w1_o = 0;
static int g_at_c12_h = 0, g_at_c12_v = 0, g_at_c12_o = 0;
static int g_at_wide_c01_h = 0, g_at_wide_c01_h_keep = 0, g_at_wide_c01_h_drop = 0;
static int g_at_lr_all = 0, g_at_lr_horiz = 0, g_at_lr_c01 = 0;
static int g_at_lr_all_minh = -1, g_at_lr_horiz_minh = -1, g_at_lr_c01_minh = -1;
static int g_at_n18 = 0, g_at_n18_dux_pos = 0, g_at_n18_dun_neg = 0;
static double g_at_mean_dux = 0, g_at_mean_dun = 0;

static const char *at_hop_role(int ha, int hb)
{
    int hmin, hmax;
    if (ha < 0 || hb < 0) return "other";
    hmin = (ha < hb) ? ha : hb;
    hmax = (ha > hb) ? ha : hb;
    if (hmin == 0 && hmax == 1) return "cross_0_1";
    if (hmin == 1 && hmax == 1) return "within_1";
    if (hmin == 1 && hmax == 2) return "cross_1_2";
    if (hmin == 0 && hmax == 0) return "within_0";
    if (hmin == 2 && hmax == 2) return "within_2";
    return "other";
}

static int at_edge_class_xy(double x0a, double y0a, double x0b, double y0b,
                            double *ang_deg)
{
    double dx = x0b - x0a, dy = y0b - y0a, L, absn, ang;
    L = sqrt(dx * dx + dy * dy);
    if (L < 1.0e-30) {
        if (ang_deg) *ang_deg = 0.0;
        return 0;
    }
    absn = fabs(dx / L);
    ang = acos(absn > 1.0 ? 1.0 : absn) * 180.0 / PI_CONST;
    if (ang_deg) *ang_deg = ang;
    if (absn >= cos(HORIZ_ANG_DEG * PI_CONST / 180.0)) return 0;
    if (fabs(dy / L) >= cos(HORIZ_ANG_DEG * PI_CONST / 180.0)) return 1;
    return 2;
}

/* mode: 0=all active, 1=horiz-only, 2=C01-only. Returns 1 if L reaches R. */
static int at_lr_reachable(int mode, int *min_hops_out, int *n_edge_out)
{
    int *dist, *queue, *ea, *eb;
    int b, n_edge = 0, qh, qt, i, reached = 0, minh = -1;
    double cos_lim = cos(HORIZ_ANG_DEG * PI_CONST / 180.0);

    if (min_hops_out) *min_hops_out = -1;
    if (n_edge_out) *n_edge_out = 0;
    if (!g_sx0 || !g_hop || bond_num <= 0)
        return 0;
    dist = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    queue = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    ea = (int *)malloc(sizeof(int) * (size_t)bond_num);
    eb = (int *)malloc(sizeof(int) * (size_t)bond_num);
    if (!dist || !queue || !ea || !eb) {
        free(dist); free(queue); free(ea); free(eb);
        return 0;
    }
    for (b = 0; b < bond_num; ++b) {
        int a, c, ha, hc, hmin, hmax;
        double dx0, dy0, L0, absn;
        if (bond_active[b] != BOND_ACTIVE)
            continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num)
            continue;
        if (mode == 2) {
            ha = g_hop[a];
            hc = g_hop[c];
            if (ha < 0 || hc < 0) continue;
            hmin = (ha < hc) ? ha : hc;
            hmax = (ha > hc) ? ha : hc;
            if (!(hmin == 0 && hmax == 1)) continue;
        }
        if (mode == 1) {
            dx0 = g_sx0[c] - g_sx0[a];
            dy0 = g_sy0[c] - g_sy0[a];
            L0 = sqrt(dx0 * dx0 + dy0 * dy0);
            if (L0 < 1.0e-30) continue;
            absn = fabs(dx0 / L0);
            if (absn < cos_lim) continue;
        }
        ea[n_edge] = a;
        eb[n_edge] = c;
        n_edge++;
    }
    if (n_edge_out) *n_edge_out = n_edge;
    for (i = 0; i < sphere_num; ++i) dist[i] = -1;
    qh = qt = 0;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        if (g_sx0[i] >= 0.0) continue;
        dist[i] = 0;
        queue[qt++] = i;
    }
    while (qh < qt) {
        int u = queue[qh++];
        for (b = 0; b < n_edge; ++b) {
            int v = -1;
            if (ea[b] == u) v = eb[b];
            else if (eb[b] == u) v = ea[b];
            else continue;
            if (dist[v] >= 0) continue;
            dist[v] = dist[u] + 1;
            queue[qt++] = v;
        }
    }
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        if (g_sx0[i] <= 0.0) continue;
        if (dist[i] < 0) continue;
        reached = 1;
        if (minh < 0 || dist[i] < minh) minh = dist[i];
    }
    if (min_hops_out) *min_hops_out = minh;
    free(dist); free(queue); free(ea); free(eb);
    return reached;
}

static void dump_at_step0_census(void)
{
    FILE *fp, *fd, *fs;
    int b, i;

    g_at_c01_h = g_at_c01_v = g_at_c01_o = 0;
    g_at_w1_h = g_at_w1_v = g_at_w1_o = 0;
    g_at_c12_h = g_at_c12_v = g_at_c12_o = 0;
    g_at_wide_c01_h = g_at_wide_c01_h_keep = g_at_wide_c01_h_drop = 0;

    if (!g_at1 || !g_sx0 || !g_sy0 || !g_hop)
        return;

    fp = fopen(out_subpath("/report/at_bond_class_census.csv"), "w");
    if (fp) {
        fprintf(fp, "bond,ia,ib,ha,hb,role,class,ang_x_deg,active\n");
        for (b = 0; b < bond_num; ++b) {
            int a = bond_sphereA[b], c = bond_sphereB[b];
            int ha, hb, cls, act;
            double ang;
            const char *role, *cn;
            if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num)
                continue;
            ha = g_hop[a];
            hb = g_hop[c];
            role = at_hop_role(ha, hb);
            cls = at_edge_class_xy(g_sx0[a], g_sy0[a], g_sx0[c], g_sy0[c], &ang);
            cn = (cls == 0) ? "horiz" : ((cls == 1) ? "vert" : "oblique");
            act = (bond_active[b] == BOND_ACTIVE) ? 1 : 0;
            fprintf(fp, "%d,%d,%d,%d,%d,%s,%s,%.4f,%d\n",
                    b, a, c, ha, hb, role, cn, ang, act);
            if (!act) continue;
            if (!strcmp(role, "cross_0_1")) {
                if (cls == 0) g_at_c01_h++;
                else if (cls == 1) g_at_c01_v++;
                else g_at_c01_o++;
            } else if (!strcmp(role, "within_1")) {
                if (cls == 0) g_at_w1_h++;
                else if (cls == 1) g_at_w1_v++;
                else g_at_w1_o++;
            } else if (!strcmp(role, "cross_1_2")) {
                if (cls == 0) g_at_c12_h++;
                else if (cls == 1) g_at_c12_v++;
                else g_at_c12_o++;
            }
        }
        fclose(fp);
    }

    /* wide is SHADOW only — never push into bond table */
    fd = fopen(out_subpath("/report/at_c01_drop_audit.csv"), "w");
    if (fd && g_wide_ready && g_keep) {
        fprintf(fd,
                "wide_i,ia,ib,ha,hb,role,class,ang_x_deg,keep,dropped,"
                "is_attach_cross,is_c01_hop,near_horiz\n");
        for (i = 0; i < g_wide.n; ++i) {
            int a = g_wide.pairs[i].id_a, c = g_wide.pairs[i].id_b;
            int ha, hb, cls, keep, dropped, att_cross, c01h, near_h;
            double ang;
            const char *role, *cn;
            int aa, ab;
            if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num)
                continue;
            ha = g_hop[a];
            hb = g_hop[c];
            role = at_hop_role(ha, hb);
            cls = at_edge_class_xy(g_sx0[a], g_sy0[a], g_sx0[c], g_sy0[c], &ang);
            cn = (cls == 0) ? "horiz" : ((cls == 1) ? "vert" : "oblique");
            keep = g_keep[i] ? 1 : 0;
            dropped = keep ? 0 : 1;
            aa = (g_is_attach && g_is_attach[a]) ? 1 : 0;
            ab = (g_is_attach && g_is_attach[c]) ? 1 : 0;
            att_cross = (aa != ab) ? 1 : 0;
            c01h = (!strcmp(role, "cross_0_1")) ? 1 : 0;
            near_h = (cls == 0) ? 1 : 0;
            fprintf(fd, "%d,%d,%d,%d,%d,%s,%s,%.4f,%d,%d,%d,%d,%d\n",
                    i, a, c, ha, hb, role, cn, ang, keep, dropped,
                    att_cross, c01h, near_h);
            if (c01h && near_h) {
                g_at_wide_c01_h++;
                if (keep) g_at_wide_c01_h_keep++;
                else g_at_wide_c01_h_drop++;
            }
        }
        fclose(fd);
    } else if (fd) {
        fprintf(fd, "note,wide_shadow_unavailable\n");
        fclose(fd);
    }

    {
        int ne_all = 0, ne_h = 0, ne_c = 0;
        g_at_lr_all = at_lr_reachable(0, &g_at_lr_all_minh, &ne_all);
        g_at_lr_horiz = at_lr_reachable(1, &g_at_lr_horiz_minh, &ne_h);
        g_at_lr_c01 = at_lr_reachable(2, &g_at_lr_c01_minh, &ne_c);
        fs = fopen(out_subpath("/report/at_tension_path.csv"), "w");
        if (fs) {
            fprintf(fs, "filter,reachable_LR,min_hops,n_edges,note\n");
            fprintf(fs, "all_active,%d,%d,%d,topology_connectivity_only\n",
                    g_at_lr_all, g_at_lr_all_minh, ne_all);
            fprintf(fs, "horiz_only,%d,%d,%d,direct_horizontal_tension_path\n",
                    g_at_lr_horiz, g_at_lr_horiz_minh, ne_h);
            fprintf(fs, "c01_only,%d,%d,%d,C01_subgraph_not_brazil_proof\n",
                    g_at_lr_c01, g_at_lr_c01_minh, ne_c);
            fprintf(fs, "metric,c01_horiz_active,%d\n", g_at_c01_h);
            fprintf(fs, "metric,c01_vert_active,%d\n", g_at_c01_v);
            fprintf(fs, "metric,c01_oblique_active,%d\n", g_at_c01_o);
            fprintf(fs, "metric,within1_horiz_active,%d\n", g_at_w1_h);
            fprintf(fs, "metric,wide_c01_near_horiz,%d\n", g_at_wide_c01_h);
            fprintf(fs, "metric,wide_c01_near_horiz_keep,%d\n",
                    g_at_wide_c01_h_keep);
            fprintf(fs, "metric,wide_c01_near_horiz_drop,%d\n",
                    g_at_wide_c01_h_drop);
            fclose(fs);
        }
        printf("[PhaseAT] step0 census C01 H/V/O=%d/%d/%d within1 H/V/O=%d/%d/%d "
               "cross12 H/V/O=%d/%d/%d\n",
               g_at_c01_h, g_at_c01_v, g_at_c01_o,
               g_at_w1_h, g_at_w1_v, g_at_w1_o,
               g_at_c12_h, g_at_c12_v, g_at_c12_o);
        printf("[PhaseAT] wide-shadow C01-near-horiz n=%d keep=%d drop=%d "
               "(NOT written to bonds)\n",
               g_at_wide_c01_h, g_at_wide_c01_h_keep, g_at_wide_c01_h_drop);
        printf("[PhaseAT] LR path all/horiz/c01 = %d/%d/%d (minh %d/%d/%d)\n",
               g_at_lr_all, g_at_lr_horiz, g_at_lr_c01,
               g_at_lr_all_minh, g_at_lr_horiz_minh, g_at_lr_c01_minh);
    }
}

static void dump_at_du_counterfactual(int step, double load)
{
    FILE *fp, *fs;
    typedef struct {
        int bond, side;
        double du_x, du_y, du_n, eng, fn, ya0, yh0;
    } Row;
    Row *rows;
    int b, n_rows = 0, i, n_load = 0;
    double sum_dux = 0, sum_dun = 0;

    g_at_n18 = 0;
    g_at_n18_dux_pos = 0;
    g_at_n18_dun_neg = 0;
    g_at_mean_dux = 0;
    g_at_mean_dun = 0;
    if (!g_at1 || !g_sx0 || !g_sy0 || !g_hop)
        return;
    rows = (Row *)malloc((size_t)bond_num * sizeof(Row));
    if (!rows)
        return;
    for (b = 0; b < bond_num; ++b) {
        int a, c, att, h1, ha, hc;
        double xa0, ya0, xh0, yh0, L0, L, nx, ny, nn;
        double ux_a, uy_a, ux_h, uy_h, du_x, du_y, du_n;
        Row *r;
        if (bond_active[b] != BOND_ACTIVE && bond_break_step[b] != step)
            continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num)
            continue;
        ha = g_hop[a];
        hc = g_hop[c];
        if (!((ha == 0 && hc == 1) || (ha == 1 && hc == 0)))
            continue;
        att = (ha == 0) ? a : c;
        h1 = (ha == 1) ? a : c;
        xa0 = g_sx0[att];
        ya0 = g_sy0[att];
        xh0 = g_sx0[h1];
        yh0 = g_sy0[h1];
        L0 = bond_L0[b];
        if (L0 < 1e-18) continue;
        nx = (xh0 - xa0) / L0;
        ny = (yh0 - ya0) / L0;
        nn = sqrt(nx * nx + ny * ny);
        if (nn > 1e-12) { nx /= nn; ny /= nn; }
        ux_a = sphere_x[att] - xa0;
        uy_a = sphere_y[att] - ya0;
        ux_h = sphere_x[h1] - xh0;
        uy_h = sphere_y[h1] - yh0;
        du_x = ux_h - ux_a;
        du_y = uy_h - uy_a;
        du_n = du_x * nx + du_y * ny;
        {
            double dx = sphere_x[h1] - sphere_x[att];
            double dy = sphere_y[h1] - sphere_y[att];
            L = sqrt(dx * dx + dy * dy);
        }
        r = &rows[n_rows++];
        r->bond = b;
        r->side = (ya0 >= 0.0) ? 1 : -1;
        r->du_x = du_x;
        r->du_y = du_y;
        r->du_n = du_n;
        r->eng = L - L0;
        r->fn = bond_fn[b];
        r->ya0 = ya0;
        r->yh0 = yh0;
    }
    {
        int j, k;
        for (j = 0; j < n_rows; ++j) {
            for (k = j + 1; k < n_rows; ++k) {
                int lj = (fabs(rows[j].ya0) >= 0.04 || fabs(rows[j].yh0) >= 0.04);
                int lk = (fabs(rows[k].ya0) >= 0.04 || fabs(rows[k].yh0) >= 0.04);
                if ((lk && !lj) || (lk == lj && rows[k].eng < rows[j].eng)) {
                    Row tmp = rows[j];
                    rows[j] = rows[k];
                    rows[k] = tmp;
                }
            }
        }
    }
    fp = fopen(out_subpath("/report/at_du_horiz_counterfactual.csv"), "w");
    if (!fp) {
        free(rows);
        return;
    }
    fprintf(fp,
            "step,load,rank_load,bond,side,du_h_equals_du_x,du_n,eng,fn,"
            "du_x_pos,du_n_neg\n");
    for (i = 0; i < n_rows; ++i) {
        Row *r = &rows[i];
        int lend = (fabs(r->ya0) >= 0.04 || fabs(r->yh0) >= 0.04);
        int rank = -1;
        if (!lend) continue;
        rank = n_load++;
        if (rank >= 18) break;
        fprintf(fp, "%d,%.8e,%d,%d,%d,%.8e,%.8e,%.8e,%.8e,%d,%d\n",
                step, load, rank, r->bond, r->side, r->du_x, r->du_n, r->eng,
                r->fn, (r->du_x > 0.0) ? 1 : 0, (r->du_n < 0.0) ? 1 : 0);
        sum_dux += r->du_x;
        sum_dun += r->du_n;
        g_at_n18++;
        if (r->du_x > 0.0) g_at_n18_dux_pos++;
        if (r->du_n < 0.0) g_at_n18_dun_neg++;
    }
    fclose(fp);
    if (g_at_n18 > 0) {
        g_at_mean_dux = sum_dux / g_at_n18;
        g_at_mean_dun = sum_dun / g_at_n18;
    }
    fs = fopen(out_subpath("/report/at_closing.csv"), "w");
    if (fs) {
        const char *layer = "INCONCLUSIVE_NEED_MORE";
        /* Prefer joint reading: no horiz entry + projection compression */
        if (g_at_c01_h == 0 && g_at_wide_c01_h == 0 &&
            g_at_lr_horiz == 0 && g_at_n18_dun_neg == g_at_n18 && g_at_n18 > 0 &&
            g_at_mean_dux > 0.0 && g_at_mean_dun < 0.0)
            layer = "GEOM+AXIS_PROJECT";
        else if (g_at_wide_c01_h > 0 && g_at_wide_c01_h_drop == g_at_wide_c01_h &&
                 g_at_c01_h == 0)
            layer = "CAPN_FILTER";
        else if (g_at_c01_h == 0 && g_at_wide_c01_h == 0)
            layer = "GEOM";
        else if (g_at_n18 > 0 && g_at_mean_dux > 0.0 && g_at_mean_dun < 0.0 &&
                 g_at_c01_h == 0)
            layer = "AXIS_KINEMATIC";
        fprintf(fs, "metric,value\n");
        fprintf(fs, "step,%d\n", step);
        fprintf(fs, "c01_horiz,%d\n", g_at_c01_h);
        fprintf(fs, "c01_vert,%d\n", g_at_c01_v);
        fprintf(fs, "c01_oblique,%d\n", g_at_c01_o);
        fprintf(fs, "within1_horiz,%d\n", g_at_w1_h);
        fprintf(fs, "cross12_horiz,%d\n", g_at_c12_h);
        fprintf(fs, "wide_c01_near_horiz,%d\n", g_at_wide_c01_h);
        fprintf(fs, "wide_c01_near_horiz_keep,%d\n", g_at_wide_c01_h_keep);
        fprintf(fs, "wide_c01_near_horiz_drop,%d\n", g_at_wide_c01_h_drop);
        fprintf(fs, "lr_all,%d\n", g_at_lr_all);
        fprintf(fs, "lr_horiz_only,%d\n", g_at_lr_horiz);
        fprintf(fs, "lr_c01_only,%d\n", g_at_lr_c01);
        fprintf(fs, "n18,%d\n", g_at_n18);
        fprintf(fs, "n18_dux_pos,%d\n", g_at_n18_dux_pos);
        fprintf(fs, "n18_dun_neg,%d\n", g_at_n18_dun_neg);
        fprintf(fs, "mean_du_h,%.8e\n", g_at_mean_dux);
        fprintf(fs, "mean_du_n,%.8e\n", g_at_mean_dun);
        fprintf(fs, "closing_layer,%s\n", layer);
        fprintf(fs,
                "closing_sentence,"
                "LR_all_path_is_not_Brazil_tension_proof;"
                "need_horiz_entry_and_dux_vs_dun_joint_read\n");
        fclose(fs);
        printf("[PhaseAT] closing_layer=%s | C01 H=%d wide_H keep/drop=%d/%d | "
               "LR all/horiz=%d/%d | n18 dux>0 & dun<0 mean %.3e / %.3e\n",
               layer, g_at_c01_h, g_at_wide_c01_h_keep, g_at_wide_c01_h_drop,
               g_at_lr_all, g_at_lr_horiz, g_at_mean_dux, g_at_mean_dun);
    }
    free(rows);
}

/*
 * AT2: read-only Y2 drop_radial reason audit.
 * Does NOT modify g_keep / bond table. Shadow wide only.
 */
static void dump_at2_y2_audit(void)
{
    FILE *fr, *fs, *fc;
    char *att_alt, *is_att;
    int *n_alt_obl, *n_alt_vert, *n_rad;
    int i, b;
    int n_near = 0, n_drop_alt = 0, n_drop_other = 0, n_keep = 0;
    int n_att_only_rad = 0, n_att_with_alt = 0;
    double ang_sum = 0.0;
    const char *layer = "INCONCLUSIVE";

    if (!g_at2 || !g_wide_ready || !g_keep || !g_hop || !g_sx0 || !g_sy0)
        return;

    is_att = (char *)calloc((size_t)sphere_num, 1);
    att_alt = (char *)calloc((size_t)sphere_num, 1);
    n_alt_obl = (int *)calloc((size_t)sphere_num, sizeof(int));
    n_alt_vert = (int *)calloc((size_t)sphere_num, sizeof(int));
    n_rad = (int *)calloc((size_t)sphere_num, sizeof(int));
    if (!is_att || !att_alt || !n_alt_obl || !n_alt_vert || !n_rad) {
        free(is_att); free(att_alt); free(n_alt_obl); free(n_alt_vert); free(n_rad);
        return;
    }
    for (i = 0; i < pc_attach_num; ++i) {
        int s = pc_attach_sphere_id[i];
        if (s >= 0 && s < sphere_num && pc_attach_valid[i])
            is_att[s] = 1;
    }
    /* same att_alt construction as select_min_keep — read-only mirror */
    for (i = 0; i < g_wide.n; ++i) {
        int a = g_wide.pairs[i].id_a, c = g_wide.pairs[i].id_b;
        int aa, ab, att, cls;
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num)
            continue;
        aa = is_att[a];
        ab = is_att[c];
        if (aa == ab) continue;
        att = aa ? a : c;
        cls = at_edge_class_xy(g_sx0[a], g_sy0[a], g_sx0[c], g_sy0[c], NULL);
        if (cls != 0) {
            att_alt[att] = 1;
            if (cls == 1) n_alt_vert[att]++;
            else n_alt_obl[att]++;
        } else {
            n_rad[att]++;
        }
    }
    for (i = 0; i < sphere_num; ++i) {
        if (!is_att[i]) continue;
        if (n_rad[i] > 0 && !att_alt[i]) n_att_only_rad++;
        if (att_alt[i]) n_att_with_alt++;
    }

    fr = fopen(out_subpath("/report/at2_y2_drop_reason.csv"), "w");
    if (fr) {
        fprintf(fr,
                "wide_i,attach,hop1,ang_x_deg,lambda,keep,dropped,"
                "att_has_alt,n_att_alt_obl,n_att_alt_vert,n_att_rad,"
                "drop_reason\n");
        for (i = 0; i < g_wide.n; ++i) {
            int a = g_wide.pairs[i].id_a, c = g_wide.pairs[i].id_b;
            int aa, ab, att, h1, ha, hb, cls, keep, dropped;
            double ang, Ri, Rj, lam;
            const char *reason;
            if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num)
                continue;
            aa = is_att[a];
            ab = is_att[c];
            if (aa == ab) continue;
            ha = g_hop[a];
            hb = g_hop[c];
            if (!((ha == 0 && hb == 1) || (ha == 1 && hb == 0)))
                continue;
            cls = at_edge_class_xy(g_sx0[a], g_sy0[a], g_sx0[c], g_sy0[c], &ang);
            if (cls != 0) continue; /* near-horiz / RADIAL only */
            att = aa ? a : c;
            h1 = aa ? c : a;
            Ri = sphere_radius[a];
            Rj = sphere_radius[c];
            lam = (Ri + Rj > 0) ? g_wide.pairs[i].dist / (Ri + Rj) : 0.0;
            keep = g_keep[i] ? 1 : 0;
            dropped = keep ? 0 : 1;
            if (dropped && att_alt[att])
                reason = "HORIZ_AND_ATT_HAS_ALT";
            else if (dropped)
                reason = "OTHER";
            else
                reason = "KEEP";
            fprintf(fr,
                    "%d,%d,%d,%.4f,%.8e,%d,%d,%d,%d,%d,%d,%s\n",
                    i, att, h1, ang, lam, keep, dropped,
                    att_alt[att] ? 1 : 0, n_alt_obl[att], n_alt_vert[att],
                    n_rad[att], reason);
            n_near++;
            ang_sum += ang;
            if (keep) n_keep++;
            else if (!strcmp(reason, "HORIZ_AND_ATT_HAS_ALT")) n_drop_alt++;
            else n_drop_other++;
        }
        fclose(fr);
    }

    fc = fopen(out_subpath("/report/at2_kept_c01_contrast.csv"), "w");
    if (fc) {
        fprintf(fc,
                "bond,attach,hop1,class,ang_x_deg,att_has_alt,"
                "n_att_alt_obl,n_att_alt_vert,n_att_rad,why_not_dropped\n");
        for (b = 0; b < bond_num; ++b) {
            int a, c, att, h1, ha, hc, cls;
            double ang;
            const char *cn, *why;
            if (bond_active[b] != BOND_ACTIVE) continue;
            a = bond_sphereA[b];
            c = bond_sphereB[b];
            if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num)
                continue;
            ha = g_hop[a];
            hc = g_hop[c];
            if (!((ha == 0 && hc == 1) || (ha == 1 && hc == 0)))
                continue;
            att = (ha == 0) ? a : c;
            h1 = (ha == 1) ? a : c;
            cls = at_edge_class_xy(g_sx0[a], g_sy0[a], g_sx0[c], g_sy0[c], &ang);
            cn = (cls == 0) ? "horiz" : ((cls == 1) ? "vert" : "oblique");
            /* Y2 drop only applies to cls==0; kept C01 are non-horiz */
            why = (cls != 0) ? "CLS_NE_RADIAL_RULE_INAPPLICABLE"
                             : "UNEXPECTED_HORIZ_ACTIVE";
            fprintf(fc, "%d,%d,%d,%s,%.4f,%d,%d,%d,%d,%s\n",
                    b, att, h1, cn, ang, att_alt[att] ? 1 : 0,
                    n_alt_obl[att], n_alt_vert[att], n_rad[att], why);
        }
        fclose(fc);
    }

    if (n_near > 0 && n_drop_other == 0 && n_keep == 0 &&
        n_drop_alt == n_near && n_drop_alt >= (int)(0.95 * n_near))
        layer = "A_INTENTIONAL_FRAME";
    else if (n_drop_other > 0 || (n_near > 0 && n_drop_alt < (int)(0.95 * n_near)))
        layer = "B_GEOM_MISFIRE";
    else
        layer = "INCONCLUSIVE";

    fs = fopen(out_subpath("/report/at2_y2_drop_summary.csv"), "w");
    if (fs) {
        fprintf(fs, "metric,value\n");
        fprintf(fs, "n_near_horiz_c01,%d\n", n_near);
        fprintf(fs, "n_drop_HORIZ_AND_ATT_HAS_ALT,%d\n", n_drop_alt);
        fprintf(fs, "n_drop_OTHER,%d\n", n_drop_other);
        fprintf(fs, "n_keep,%d\n", n_keep);
        fprintf(fs, "n_attach_with_alt,%d\n", n_att_with_alt);
        fprintf(fs, "n_attach_only_rad_no_alt,%d\n", n_att_only_rad);
        fprintf(fs, "mean_ang_x_deg,%.6f\n", n_near ? ang_sum / n_near : 0.0);
        fprintf(fs, "y2_drop_condition,"
                    "cls_eq_RADIAL_horiz_AND_att_has_nonhoriz_cross\n");
        fprintf(fs, "closing_layer,%s\n", layer);
        fprintf(fs,
                "closing_sentence,"
                "%d/%d_near_horiz_C01_dropped_by_HORIZ_AND_ATT_HAS_ALT\n",
                n_drop_alt, n_near);
        fclose(fs);
    }
    printf("[PhaseAT2] near_horiz_C01=%d drop_ALT=%d drop_OTHER=%d keep=%d "
           "att_only_rad=%d => %s\n",
           n_near, n_drop_alt, n_drop_other, n_keep, n_att_only_rad, layer);
    free(is_att); free(att_alt); free(n_alt_obl); free(n_alt_vert); free(n_rad);
}

/* ---- AR1: CAP-N' topology repair verification (not M2) ---- */
static int g_ar_c01_h = 0, g_ar_c01_v = 0, g_ar_c01_o = 0;
static int g_ar_from_at2 = 0, g_ar_n_bond = 0;
static int g_ar_l1 = 0, g_ar_l2 = 0, g_ar_l3 = 0;

static void dump_ar_topo_step0(void)
{
    FILE *fp;
    int b, i;
    int n_from = 0;

    g_ar_c01_h = g_ar_c01_v = g_ar_c01_o = 0;
    g_ar_from_at2 = 0;
    g_ar_n_bond = 0;
    if (!g_ar1 || !g_sx0 || !g_hop)
        return;

    for (b = 0; b < bond_num; ++b) {
        int a, c, ha, hc, cls;
        if (bond_active[b] != BOND_ACTIVE) continue;
        g_ar_n_bond++;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
        ha = g_hop[a];
        hc = g_hop[c];
        if (!((ha == 0 && hc == 1) || (ha == 1 && hc == 0))) continue;
        cls = at_edge_class_xy(g_sx0[a], g_sy0[a], g_sx0[c], g_sy0[c], NULL);
        if (cls == 0) g_ar_c01_h++;
        else if (cls == 1) g_ar_c01_v++;
        else g_ar_c01_o++;
    }

    /* intersect active horiz C01 with AT2 shadow near-horiz set (wide keep) */
    if (g_wide_ready && g_keep) {
        for (i = 0; i < g_wide.n; ++i) {
            int a = g_wide.pairs[i].id_a, c = g_wide.pairs[i].id_b;
            int aa, ab, ha, hb, cls, found = 0;
            if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
            aa = (g_is_attach && g_is_attach[a]) ? 1 : 0;
            ab = (g_is_attach && g_is_attach[c]) ? 1 : 0;
            if (aa == ab) continue;
            ha = g_hop[a];
            hb = g_hop[c];
            if (!((ha == 0 && hb == 1) || (ha == 1 && hb == 0))) continue;
            cls = at_edge_class_xy(g_sx0[a], g_sy0[a], g_sx0[c], g_sy0[c], NULL);
            if (cls != 0) continue;
            for (b = 0; b < bond_num && !found; ++b) {
                int p, q;
                if (bond_active[b] != BOND_ACTIVE) continue;
                p = bond_sphereA[b];
                q = bond_sphereB[b];
                if ((p == a && q == c) || (p == c && q == a)) found = 1;
            }
            if (found) n_from++;
        }
    }
    g_ar_from_at2 = n_from;
    g_ar_l1 = (g_ar_c01_h > 0) ? 1 : 0;

    fp = fopen(out_subpath("/report/ar_topo.csv"), "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "baseline_ref,AG1_n_bond_421_c01_h_0\n");
        fprintf(fp, "n_bond_active,%d\n", g_ar_n_bond);
        fprintf(fp, "delta_n_bond_vs_ag1,%d\n", g_ar_n_bond - 421);
        fprintf(fp, "n_c01_horiz,%d\n", g_ar_c01_h);
        fprintf(fp, "n_c01_vert,%d\n", g_ar_c01_v);
        fprintf(fp, "n_c01_oblique,%d\n", g_ar_c01_o);
        fprintf(fp, "n_c01_horiz_from_at2_shadow,%d\n", g_ar_from_at2);
        fprintf(fp, "L1_pass,%d\n", g_ar_l1);
        fprintf(fp, "note,not_M2_acceptance\n");
        fclose(fp);
    }
    printf("[PhaseAR] L1 topo n_bond=%d (d=%d) C01 H/V/O=%d/%d/%d "
           "from_AT2_shadow=%d L1=%s\n",
           g_ar_n_bond, g_ar_n_bond - 421, g_ar_c01_h, g_ar_c01_v, g_ar_c01_o,
           g_ar_from_at2, g_ar_l1 ? "PASS" : "FAIL");
}

static void dump_ar_fb_verdict(int step, double load, int fb_bond, double fb_r_over_rd)
{
    FILE *fm, *fc, *fv;
    int b, i;
    int n_c01 = 0, n_c01_ten = 0, n_c01_comp = 0;
    int n_h = 0, n_h_ten = 0, n_h_comp = 0;
    int n_h_load = 0;
    double sum_h_dun = 0, sum_h_fn = 0;
    double ux1 = 0, ux2 = 0, uxc = 0, n1 = 0, n2 = 0, nc = 0;
    double cos_lim = cos(HORIZ_ANG_DEG * PI_CONST / 180.0);
    int n_ch = 0, n_ch_ten = 0;
    double max_fn_ch = 0;
    /* AG1 FB fingerprint (observation baseline, not M2) */
    const double bl_ux1 = 1.363e-7, bl_ux2 = 7.089e-9, bl_uxc = 1.270e-11;
    int s1 = 0, s2 = 0, s3 = 0;
    const char *mech;

    if (!g_ar1 || !g_sx0 || !g_hop)
        return;

    fm = fopen(out_subpath("/report/ar_mech_c01.csv"), "w");
    if (fm)
        fprintf(fm,
                "step,load,bond,class,du_n,eng,fn,mode,loading_end\n");

    for (b = 0; b < bond_num; ++b) {
        int a, c, att, h1, ha, hc, cls, lend;
        double xa0, ya0, xh0, yh0, L0, L, nx, ny, nn, du_n, eng, fn;
        double ux_a, uy_a, ux_h, uy_h;
        const char *cn, *mode;
        if (bond_active[b] != BOND_ACTIVE && bond_break_step[b] != step)
            continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
        ha = g_hop[a];
        hc = g_hop[c];
        if (!((ha == 0 && hc == 1) || (ha == 1 && hc == 0))) continue;
        att = (ha == 0) ? a : c;
        h1 = (ha == 1) ? a : c;
        xa0 = g_sx0[att];
        ya0 = g_sy0[att];
        xh0 = g_sx0[h1];
        yh0 = g_sy0[h1];
        L0 = bond_L0[b];
        if (L0 < 1e-18) continue;
        nx = (xh0 - xa0) / L0;
        ny = (yh0 - ya0) / L0;
        nn = sqrt(nx * nx + ny * ny);
        if (nn > 1e-12) { nx /= nn; ny /= nn; }
        ux_a = sphere_x[att] - xa0;
        uy_a = sphere_y[att] - ya0;
        ux_h = sphere_x[h1] - xh0;
        uy_h = sphere_y[h1] - yh0;
        du_n = (ux_h - ux_a) * nx + (uy_h - uy_a) * ny;
        {
            double dx = sphere_x[h1] - sphere_x[att];
            double dy = sphere_y[h1] - sphere_y[att];
            L = sqrt(dx * dx + dy * dy);
        }
        eng = L - L0;
        fn = bond_fn[b];
        cls = at_edge_class_xy(xa0, ya0, xh0, yh0, NULL);
        cn = (cls == 0) ? "horiz" : ((cls == 1) ? "vert" : "oblique");
        mode = (fn > 1e-12) ? "tension" : ((fn < -1e-12) ? "compression" : "zero");
        lend = (fabs(ya0) >= 0.04 || fabs(yh0) >= 0.04) ? 1 : 0;
        n_c01++;
        if (fn > 1e-12) n_c01_ten++;
        else if (fn < -1e-12) n_c01_comp++;
        if (cls == 0) {
            n_h++;
            if (fn > 1e-12) n_h_ten++;
            else if (fn < -1e-12) n_h_comp++;
            if (lend) {
                n_h_load++;
                sum_h_dun += du_n;
                sum_h_fn += fn;
            }
        }
        if (fm)
            fprintf(fm, "%d,%.8e,%d,%s,%.8e,%.8e,%.8e,%s,%d\n",
                    step, load, b, cn, du_n, eng, fn, mode, lend);
    }
    if (fm) fclose(fm);

    for (i = 0; i < sphere_num; ++i) {
        double sx, ux, r0;
        if (g_hop[i] == 1) {
            sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
            if (fabs(g_sx0[i]) < 1e-15) sx = 1.0;
            ux1 += (sphere_x[i] - g_sx0[i]) * sx;
            n1 += 1.0;
        } else if (g_hop[i] == 2) {
            sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
            if (fabs(g_sx0[i]) < 1e-15) sx = 1.0;
            ux2 += (sphere_x[i] - g_sx0[i]) * sx;
            n2 += 1.0;
        }
        r0 = sqrt(g_sx0[i] * g_sx0[i] + g_sy0[i] * g_sy0[i]);
        if (r0 < 0.015 && fabs(g_sx0[i]) < 0.0075) {
            sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
            if (fabs(g_sx0[i]) < 1e-15) sx = 1.0;
            uxc += (sphere_x[i] - g_sx0[i]) * sx;
            nc += 1.0;
        }
    }
    if (n1 > 0) ux1 /= n1;
    if (n2 > 0) ux2 /= n2;
    if (nc > 0) uxc /= nc;

    for (b = 0; b < bond_num; ++b) {
        int a, c;
        double dx0, dy0, L0g, absn, fn, r0a, r0c;
        if (bond_active[b] != BOND_ACTIVE && bond_break_step[b] != step)
            continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0) continue;
        dx0 = g_sx0[c] - g_sx0[a];
        dy0 = g_sy0[c] - g_sy0[a];
        L0g = sqrt(dx0 * dx0 + dy0 * dy0);
        if (L0g < 1e-30) continue;
        absn = fabs(dx0 / L0g);
        if (absn < cos_lim) continue;
        r0a = sqrt(g_sx0[a] * g_sx0[a] + g_sy0[a] * g_sy0[a]);
        r0c = sqrt(g_sx0[c] * g_sx0[c] + g_sy0[c] * g_sy0[c]);
        if (r0a >= CENTER_R_FRAC * RD_META && r0c >= CENTER_R_FRAC * RD_META)
            continue;
        fn = bond_fn[b];
        n_ch++;
        if (fn > 1e-12) n_ch_ten++;
        if (fn > max_fn_ch) max_fn_ch = fn;
    }

    g_ar_l2 = (g_ar_l1 && n_h > 0 && n_h_ten > 0 &&
               (n_h_load == 0 || sum_h_fn / n_h_load > 0.0 ||
                sum_h_dun / (n_h_load > 0 ? n_h_load : 1) > 0.0))
                  ? 1
                  : 0;
    /* refine L2: need horiz tension present vs baseline 0 horiz */
    if (g_ar_l1 && n_h_ten > 0)
        g_ar_l2 = 1;
    else if (!g_ar_l1)
        g_ar_l2 = 0;
    else
        g_ar_l2 = 0;

    s1 = (ux1 > bl_ux1 * 2.0 && ux1 > 0.0) ? 1 : 0;
    s2 = ((ux2 > bl_ux2 * 2.0 && ux2 > 1e-10) ||
          (uxc > bl_uxc * 2.0 && uxc > 1e-12))
             ? 1
             : 0;
    s3 = (n_ch_ten > 0 && max_fn_ch > 1.0) ? 1 : 0;
    g_ar_l3 = ((s1 + s2 + s3) >= 2) ? 1 : 0;

    if (!g_ar_l1)
        mech = "REPAIR_NOT_EFFECTIVE";
    else if (g_ar_l2 && g_ar_l3)
        mech = "TRANSFER_ESTABLISHED";
    else if (g_ar_l2 && !g_ar_l3)
        mech = "ENTRY_OK_NO_INTERNAL_TRANSFER";
    else
        mech = "ENTRY_OK_BUT_NO_HORIZ_TENSION";

    fc = fopen(out_subpath("/report/ar_chain_ux.csv"), "w");
    if (fc) {
        fprintf(fc, "metric,value\n");
        fprintf(fc, "step,%d\n", step);
        fprintf(fc, "hop1_ux_out,%.8e\n", ux1);
        fprintf(fc, "hop2_ux_out,%.8e\n", ux2);
        fprintf(fc, "center_ux_out,%.8e\n", uxc);
        fprintf(fc, "baseline_hop1_ux_out,%.8e\n", bl_ux1);
        fprintf(fc, "baseline_hop2_ux_out,%.8e\n", bl_ux2);
        fprintf(fc, "baseline_center_ux_out,%.8e\n", bl_uxc);
        fprintf(fc, "center_horiz_n,%d\n", n_ch);
        fprintf(fc, "center_horiz_n_ten,%d\n", n_ch_ten);
        fprintf(fc, "center_horiz_max_fn,%.8e\n", max_fn_ch);
        fprintf(fc, "L3_signal_hop1,%d\n", s1);
        fprintf(fc, "L3_signal_hop2_or_center,%d\n", s2);
        fprintf(fc, "L3_signal_center_horiz_fn,%d\n", s3);
        fprintf(fc, "L3_pass,%d\n", g_ar_l3);
        fclose(fc);
    }

    fv = fopen(out_subpath("/report/ar_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "step,%d\n", step);
        fprintf(fv, "load,%.8e\n", load);
        fprintf(fv, "n_c01,%d\n", n_c01);
        fprintf(fv, "n_c01_ten,%d\n", n_c01_ten);
        fprintf(fv, "n_c01_comp,%d\n", n_c01_comp);
        fprintf(fv, "n_c01_horiz,%d\n", n_h);
        fprintf(fv, "n_c01_horiz_ten,%d\n", n_h_ten);
        fprintf(fv, "n_c01_horiz_comp,%d\n", n_h_comp);
        fprintf(fv, "n_c01_horiz_loading,%d\n", n_h_load);
        fprintf(fv, "mean_horiz_load_du_n,%.8e\n",
                n_h_load ? sum_h_dun / n_h_load : 0.0);
        fprintf(fv, "mean_horiz_load_fn,%.8e\n",
                n_h_load ? sum_h_fn / n_h_load : 0.0);
        fprintf(fv, "L1_pass,%d\n", g_ar_l1);
        fprintf(fv, "L2_pass,%d\n", g_ar_l2);
        fprintf(fv, "L3_pass,%d\n", g_ar_l3);
        fprintf(fv, "mechanism_verdict,%s\n", mech);
        fprintf(fv, "M2_judged,NO\n");
        fprintf(fv, "first_break_observe_only,YES\n");
        fprintf(fv, "first_break_bond,%d\n", fb_bond);
        fprintf(fv, "first_break_r_over_Rd,%.6f\n", fb_r_over_rd);
        fclose(fv);
    }

    /* also append horiz summary lines into ar_mech as metrics footer file */
    {
        FILE *fs = fopen(out_subpath("/report/ar_mech_c01_summary.csv"), "w");
        if (fs) {
            fprintf(fs, "metric,value\n");
            fprintf(fs, "n_c01,%d\n", n_c01);
            fprintf(fs, "n_c01_ten,%d\n", n_c01_ten);
            fprintf(fs, "n_c01_comp,%d\n", n_c01_comp);
            fprintf(fs, "n_horiz,%d\n", n_h);
            fprintf(fs, "n_horiz_ten,%d\n", n_h_ten);
            fprintf(fs, "n_horiz_comp,%d\n", n_h_comp);
            fprintf(fs, "mean_horiz_load_du_n,%.8e\n",
                    n_h_load ? sum_h_dun / n_h_load : 0.0);
            fprintf(fs, "mean_horiz_load_fn,%.8e\n",
                    n_h_load ? sum_h_fn / n_h_load : 0.0);
            fprintf(fs, "L2_pass,%d\n", g_ar_l2);
            fclose(fs);
        }
    }

    printf("[PhaseAR] L2 horiz C01 n=%d ten/comp=%d/%d load_mean du_n/fn=%.3e/%.3e "
           "L2=%s\n",
           n_h, n_h_ten, n_h_comp,
           n_h_load ? sum_h_dun / n_h_load : 0.0,
           n_h_load ? sum_h_fn / n_h_load : 0.0,
           g_ar_l2 ? "PASS" : "FAIL");
    printf("[PhaseAR] L3 ux1/2/c=%.3e/%.3e/%.3e sig %d/%d/%d L3=%s | mech=%s\n",
           ux1, ux2, uxc, s1, s2, s3, g_ar_l3 ? "PASS" : "FAIL", mech);
}

/*
 * AR2: hop1→hop2 internal path diagnosis on AR1 topology.
 * Read-only — no Y2 / packing / kn change beyond AR1 keep_RADIAL.
 */
static void dump_ar2_hop12(int step, double load)
{
    FILE *ft, *fb, *fs;
    int b, i;
    int w1_h = 0, w1_v = 0, w1_o = 0;
    int c12_h = 0, c12_v = 0, c12_o = 0;
    int c12_h_ten = 0, c12_h_comp = 0, c12_o_ten = 0, c12_o_comp = 0;
    int w1_ten = 0, w1_comp = 0;
    double sum_c12h_fn = 0, sum_c12h_dun = 0;
    double sum_c12o_fn = 0, sum_c12o_dun = 0;
    double sum_w1_fn = 0, sum_w1_dun = 0;
    int n_c12h = 0, n_c12o = 0, n_w1 = 0;
    double ux1 = 0, ux2 = 0, n1 = 0, n2 = 0;
    int lr_w1 = 0, lr_c12h = 0, lr_c12all = 0;
    const char *bottleneck;

    if (!g_ar2 || !g_sx0 || !g_hop)
        return;

    ft = fopen(out_subpath("/report/ar2_hop12_topo.csv"), "w");
    if (ft)
        fprintf(ft, "bond,role,class,ang_x_deg,ia,ib,ha,hb\n");
    fb = fopen(out_subpath("/report/ar2_hop12_mech.csv"), "w");
    if (fb)
        fprintf(fb,
                "step,load,bond,role,class,du_n,eng,fn,mode,"
                "du_x,du_y,nx,ny\n");

    for (b = 0; b < bond_num; ++b) {
        int a, c, ha, hc, hmin, hmax, cls;
        double ang, xa0, ya0, xb0, yb0, L0, L, nx, ny, nn;
        double uxa, uya, uxb, uyb, du_x, du_y, du_n, eng, fn;
        const char *role, *cn, *mode;
        int is_w1 = 0, is_c12 = 0;
        if (bond_active[b] != BOND_ACTIVE && bond_break_step[b] != step)
            continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
        ha = g_hop[a];
        hc = g_hop[c];
        if (ha < 0 || hc < 0) continue;
        hmin = (ha < hc) ? ha : hc;
        hmax = (ha > hc) ? ha : hc;
        if (hmin == 1 && hmax == 1) {
            role = "within_1";
            is_w1 = 1;
        } else if (hmin == 1 && hmax == 2) {
            role = "cross_1_2";
            is_c12 = 1;
        } else
            continue;
        xa0 = g_sx0[a];
        ya0 = g_sy0[a];
        xb0 = g_sx0[c];
        yb0 = g_sy0[c];
        cls = at_edge_class_xy(xa0, ya0, xb0, yb0, &ang);
        cn = (cls == 0) ? "horiz" : ((cls == 1) ? "vert" : "oblique");
        if (ft)
            fprintf(ft, "%d,%s,%s,%.4f,%d,%d,%d,%d\n",
                    b, role, cn, ang, a, c, ha, hc);
        L0 = bond_L0[b];
        if (L0 < 1e-18) continue;
        nx = (xb0 - xa0) / L0;
        ny = (yb0 - ya0) / L0;
        nn = sqrt(nx * nx + ny * ny);
        if (nn > 1e-12) { nx /= nn; ny /= nn; }
        uxa = sphere_x[a] - xa0;
        uya = sphere_y[a] - ya0;
        uxb = sphere_x[c] - xb0;
        uyb = sphere_y[c] - yb0;
        /* Δu = u_higher_hop - u_lower_hop for C12; for W1 either order */
        if (is_c12) {
            int lo = (ha == 1) ? a : c;
            int hi = (ha == 2) ? a : c;
            double ux_lo = sphere_x[lo] - g_sx0[lo];
            double uy_lo = sphere_y[lo] - g_sy0[lo];
            double ux_hi = sphere_x[hi] - g_sx0[hi];
            double uy_hi = sphere_y[hi] - g_sy0[hi];
            du_x = ux_hi - ux_lo;
            du_y = uy_hi - uy_lo;
            nx = (g_sx0[hi] - g_sx0[lo]) / L0;
            ny = (g_sy0[hi] - g_sy0[lo]) / L0;
            nn = sqrt(nx * nx + ny * ny);
            if (nn > 1e-12) { nx /= nn; ny /= nn; }
        } else {
            du_x = uxb - uxa;
            du_y = uyb - uya;
        }
        du_n = du_x * nx + du_y * ny;
        {
            double dx = sphere_x[c] - sphere_x[a];
            double dy = sphere_y[c] - sphere_y[a];
            L = sqrt(dx * dx + dy * dy);
        }
        eng = L - L0;
        fn = bond_fn[b];
        mode = (fn > 1e-12) ? "tension" : ((fn < -1e-12) ? "compression" : "zero");
        if (fb)
            fprintf(fb,
                    "%d,%.8e,%d,%s,%s,%.8e,%.8e,%.8e,%s,%.8e,%.8e,%.8e,%.8e\n",
                    step, load, b, role, cn, du_n, eng, fn, mode, du_x, du_y,
                    nx, ny);

        if (is_w1) {
            if (cls == 0) w1_h++;
            else if (cls == 1) w1_v++;
            else w1_o++;
            n_w1++;
            sum_w1_fn += fn;
            sum_w1_dun += du_n;
            if (fn > 1e-12) w1_ten++;
            else if (fn < -1e-12) w1_comp++;
        }
        if (is_c12) {
            if (cls == 0) {
                c12_h++;
                n_c12h++;
                sum_c12h_fn += fn;
                sum_c12h_dun += du_n;
                if (fn > 1e-12) c12_h_ten++;
                else if (fn < -1e-12) c12_h_comp++;
            } else if (cls == 1) {
                c12_v++;
            } else {
                c12_o++;
                n_c12o++;
                sum_c12o_fn += fn;
                sum_c12o_dun += du_n;
                if (fn > 1e-12) c12_o_ten++;
                else if (fn < -1e-12) c12_o_comp++;
            }
        }
    }
    if (ft) fclose(ft);
    if (fb) fclose(fb);

    for (i = 0; i < sphere_num; ++i) {
        double sx;
        if (g_hop[i] == 1) {
            sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
            if (fabs(g_sx0[i]) < 1e-15) sx = 1.0;
            ux1 += (sphere_x[i] - g_sx0[i]) * sx;
            n1 += 1.0;
        } else if (g_hop[i] == 2) {
            sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
            if (fabs(g_sx0[i]) < 1e-15) sx = 1.0;
            ux2 += (sphere_x[i] - g_sx0[i]) * sx;
            n2 += 1.0;
        }
    }
    if (n1 > 0) ux1 /= n1;
    if (n2 > 0) ux2 /= n2;

    /* LR reachability on hop1 nodes via within_1 only / via c12 horiz / via all c12 */
    {
        int *dist, *queue, *ea, *eb, n_edge, qh, qt, reached;
        dist = (int *)malloc(sizeof(int) * (size_t)sphere_num);
        queue = (int *)malloc(sizeof(int) * (size_t)sphere_num);
        ea = (int *)malloc(sizeof(int) * (size_t)(bond_num > 0 ? bond_num : 1));
        eb = (int *)malloc(sizeof(int) * (size_t)(bond_num > 0 ? bond_num : 1));
        if (dist && queue && ea && eb) {
            int pass;
            for (pass = 0; pass < 3; ++pass) {
                n_edge = 0;
                for (b = 0; b < bond_num; ++b) {
                    int a, c, ha, hc, hmin, hmax, cls;
                    if (bond_active[b] != BOND_ACTIVE) continue;
                    a = bond_sphereA[b];
                    c = bond_sphereB[b];
                    ha = g_hop[a];
                    hc = g_hop[c];
                    if (ha < 0 || hc < 0) continue;
                    hmin = (ha < hc) ? ha : hc;
                    hmax = (ha > hc) ? ha : hc;
                    if (pass == 0) {
                        if (!(hmin == 1 && hmax == 1)) continue;
                    } else {
                        if (!(hmin == 1 && hmax == 2)) continue;
                        if (pass == 1) {
                            cls = at_edge_class_xy(g_sx0[a], g_sy0[a],
                                                   g_sx0[c], g_sy0[c], NULL);
                            if (cls != 0) continue;
                        }
                    }
                    ea[n_edge] = a;
                    eb[n_edge] = c;
                    n_edge++;
                }
                for (i = 0; i < sphere_num; ++i) dist[i] = -1;
                qh = qt = 0;
                for (i = 0; i < sphere_num; ++i) {
                    if (g_hop[i] != 1) continue;
                    if (g_sx0[i] >= 0.0) continue;
                    dist[i] = 0;
                    queue[qt++] = i;
                }
                while (qh < qt) {
                    int u = queue[qh++];
                    for (b = 0; b < n_edge; ++b) {
                        int v = -1;
                        if (ea[b] == u) v = eb[b];
                        else if (eb[b] == u) v = ea[b];
                        else continue;
                        if (dist[v] >= 0) continue;
                        dist[v] = dist[u] + 1;
                        queue[qt++] = v;
                    }
                }
                reached = 0;
                for (i = 0; i < sphere_num; ++i) {
                    if (pass == 0) {
                        if (g_hop[i] != 1) continue;
                    } else {
                        if (g_hop[i] != 2) continue;
                    }
                    if (g_sx0[i] <= 0.0) continue;
                    if (dist[i] >= 0) { reached = 1; break; }
                }
                if (pass == 0) lr_w1 = reached;
                else if (pass == 1) lr_c12h = reached;
                else lr_c12all = reached;
            }
        }
        free(dist); free(queue); free(ea); free(eb);
    }

    /*
     * Closing: prefer structural hop1-layer missing horiz, else weak/comp c12,
     * else kinematics only, else inconclusive.
     */
    if (w1_h == 0 && c12_h > 0 &&
        (n_c12h == 0 || sum_c12h_fn / (n_c12h > 0 ? n_c12h : 1) < 1.0) &&
        (n_c12h == 0 || c12_h_ten <= c12_h_comp))
        bottleneck = "WITHIN1_NO_HORIZ_AND_C12_NOT_EFFECTIVE_TENSION";
    else if (w1_h == 0)
        bottleneck = "WITHIN1_NO_HORIZONTAL";
    else if (c12_h == 0)
        bottleneck = "CROSS12_NO_HORIZONTAL";
    else if (n_c12h > 0 && sum_c12h_fn / n_c12h < 0.0)
        bottleneck = "CROSS12_HORIZ_COMPRESSION";
    else if (n_c12h > 0 && fabs(sum_c12h_fn / n_c12h) < 1.0 &&
             fabs(ux2) < 1e-10)
        bottleneck = "CROSS12_HORIZ_WEAK_NO_HOP2_UX";
    else
        bottleneck = "INCONCLUSIVE_NEED_MORE";

    fs = fopen(out_subpath("/report/ar2_hop12_summary.csv"), "w");
    if (fs) {
        fprintf(fs, "metric,value\n");
        fprintf(fs, "step,%d\n", step);
        fprintf(fs, "within1_H,%d\n", w1_h);
        fprintf(fs, "within1_V,%d\n", w1_v);
        fprintf(fs, "within1_O,%d\n", w1_o);
        fprintf(fs, "within1_ten,%d\n", w1_ten);
        fprintf(fs, "within1_comp,%d\n", w1_comp);
        fprintf(fs, "within1_mean_fn,%.8e\n", n_w1 ? sum_w1_fn / n_w1 : 0.0);
        fprintf(fs, "within1_mean_du_n,%.8e\n", n_w1 ? sum_w1_dun / n_w1 : 0.0);
        fprintf(fs, "cross12_H,%d\n", c12_h);
        fprintf(fs, "cross12_V,%d\n", c12_v);
        fprintf(fs, "cross12_O,%d\n", c12_o);
        fprintf(fs, "cross12_H_ten,%d\n", c12_h_ten);
        fprintf(fs, "cross12_H_comp,%d\n", c12_h_comp);
        fprintf(fs, "cross12_H_mean_fn,%.8e\n",
                n_c12h ? sum_c12h_fn / n_c12h : 0.0);
        fprintf(fs, "cross12_H_mean_du_n,%.8e\n",
                n_c12h ? sum_c12h_dun / n_c12h : 0.0);
        fprintf(fs, "cross12_O_ten,%d\n", c12_o_ten);
        fprintf(fs, "cross12_O_comp,%d\n", c12_o_comp);
        fprintf(fs, "cross12_O_mean_fn,%.8e\n",
                n_c12o ? sum_c12o_fn / n_c12o : 0.0);
        fprintf(fs, "hop1_ux_out,%.8e\n", ux1);
        fprintf(fs, "hop2_ux_out,%.8e\n", ux2);
        fprintf(fs, "lr_within1_hop1,%d\n", lr_w1);
        fprintf(fs, "lr_cross12_horiz_to_hop2,%d\n", lr_c12h);
        fprintf(fs, "lr_cross12_all_to_hop2,%d\n", lr_c12all);
        fprintf(fs, "ak1_ref_hop2_ux_out,3.53696719e-09\n");
        fprintf(fs, "ak1_ref_center_fn_mean,2.08947019e+00\n");
        fprintf(fs, "bottleneck,%s\n", bottleneck);
        fprintf(fs, "note,AR1_keep_RADIAL_frozen_no_new_repair\n");
        fclose(fs);
    }
    printf("[PhaseAR2] within1 H/V/O=%d/%d/%d ten/comp=%d/%d | "
           "cross12 H/V/O=%d/%d/%d H_ten/comp=%d/%d mean_fnH=%.3e\n",
           w1_h, w1_v, w1_o, w1_ten, w1_comp, c12_h, c12_v, c12_o,
           c12_h_ten, c12_h_comp, n_c12h ? sum_c12h_fn / n_c12h : 0.0);
    printf("[PhaseAR2] ux1/ux2=%.3e/%.3e LR w1/c12h/c12all=%d/%d/%d | %s\n",
           ux1, ux2, lr_w1, lr_c12h, lr_c12all, bottleneck);
}

/* AR3: within_1 horiz repair verification dumps (not M2). */
static void dump_ar3_topo_step0(void)
{
    FILE *fp;
    int b, w1_h = 0, w1_v = 0, w1_o = 0, c01_h = 0;

    if (!g_ar3 || !g_sx0 || !g_hop)
        return;
    for (b = 0; b < bond_num; ++b) {
        int a, c, ha, hc, cls;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0) continue;
        ha = g_hop[a];
        hc = g_hop[c];
        cls = at_edge_class_xy(g_sx0[a], g_sy0[a], g_sx0[c], g_sy0[c], NULL);
        if ((ha == 0 && hc == 1) || (ha == 1 && hc == 0)) {
            if (cls == 0) c01_h++;
        }
        if (ha == 1 && hc == 1) {
            if (cls == 0) w1_h++;
            else if (cls == 1) w1_v++;
            else w1_o++;
        }
    }
    fp = fopen(out_subpath("/report/ar3_topo.csv"), "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "baseline_ref,AR2_within1_H_0\n");
        fprintf(fp, "wide_w1_near_horiz,%d\n", g_ar3_n_w1h_wide);
        fprintf(fp, "wide_w1_forced_keep,%d\n", g_ar3_n_w1h_forced);
        fprintf(fp, "need_geom_horiz_w1,%d\n", g_ar3_need_geom);
        fprintf(fp, "n_bond_active,%d\n", bond_num);
        fprintf(fp, "n_c01_horiz,%d\n", c01_h);
        fprintf(fp, "within1_H,%d\n", w1_h);
        fprintf(fp, "within1_V,%d\n", w1_v);
        fprintf(fp, "within1_O,%d\n", w1_o);
        fprintf(fp, "L1_pass,%d\n", (w1_h > 0 && c01_h > 0) ? 1 : 0);
        fprintf(fp, "note,not_M2_single_var_within1_horiz\n");
        fclose(fp);
    }
    printf("[PhaseAR3] L1 topo C01_H=%d within1 H/V/O=%d/%d/%d wide_w1h=%d "
           "need_geom=%d L1=%s\n",
           c01_h, w1_h, w1_v, w1_o, g_ar3_n_w1h_wide, g_ar3_need_geom,
           (w1_h > 0 && c01_h > 0) ? "PASS" : "FAIL");
}

static void dump_ar3_fb_verdict(int step, double load, int fb_bond,
                               double fb_r_over_rd)
{
    FILE *fw, *fc, *fv;
    int b, i;
    int w1_h = 0, w1_h_ten = 0, w1_h_comp = 0, w1_v_comp = 0;
    double sum_h_fn = 0, sum_h_dun = 0;
    int n_h = 0;
    double ux1 = 0, ux2 = 0, n1 = 0, n2 = 0;
    double cos_lim = cos(HORIZ_ANG_DEG * PI_CONST / 180.0);
    int c12_h = 0, c12_h_ten = 0;
    double sum_c12h_fn = 0;
    /* AR2 FB fingerprint */
    const double bl_ux1 = 1.473e-8, bl_ux2 = 3.105e-10, bl_c12h_fn = 8.154e-1;
    int s1 = 0, s2 = 0, s3 = 0, l1 = 0, l2 = 0, l3 = 0;
    const char *mech;

    if (!g_ar3 || !g_sx0 || !g_hop)
        return;

    fw = fopen(out_subpath("/report/ar3_w1_mech.csv"), "w");
    if (fw)
        fprintf(fw, "step,load,bond,class,du_n,eng,fn,mode\n");

    for (b = 0; b < bond_num; ++b) {
        int a, c, ha, hc, cls;
        double L0, L, nx, ny, nn, du_n, eng, fn;
        const char *cn, *mode;
        if (bond_active[b] != BOND_ACTIVE && bond_break_step[b] != step)
            continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0) continue;
        ha = g_hop[a];
        hc = g_hop[c];
        if (!(ha == 1 && hc == 1) &&
            !((ha == 1 && hc == 2) || (ha == 2 && hc == 1)))
            continue;
        cls = at_edge_class_xy(g_sx0[a], g_sy0[a], g_sx0[c], g_sy0[c], NULL);
        L0 = bond_L0[b];
        if (L0 < 1e-18) continue;
        nx = (g_sx0[c] - g_sx0[a]) / L0;
        ny = (g_sy0[c] - g_sy0[a]) / L0;
        nn = sqrt(nx * nx + ny * ny);
        if (nn > 1e-12) { nx /= nn; ny /= nn; }
        {
            double uxa = sphere_x[a] - g_sx0[a];
            double uya = sphere_y[a] - g_sy0[a];
            double uxb = sphere_x[c] - g_sx0[c];
            double uyb = sphere_y[c] - g_sy0[c];
            du_n = (uxb - uxa) * nx + (uyb - uya) * ny;
        }
        {
            double dx = sphere_x[c] - sphere_x[a];
            double dy = sphere_y[c] - sphere_y[a];
            L = sqrt(dx * dx + dy * dy);
        }
        eng = L - L0;
        fn = bond_fn[b];
        cn = (cls == 0) ? "horiz" : ((cls == 1) ? "vert" : "oblique");
        mode = (fn > 1e-12) ? "tension" : ((fn < -1e-12) ? "compression" : "zero");

        if (ha == 1 && hc == 1) {
            if (fw)
                fprintf(fw, "%d,%.8e,%d,%s,%.8e,%.8e,%.8e,%s\n",
                        step, load, b, cn, du_n, eng, fn, mode);
            if (cls == 0) {
                w1_h++;
                n_h++;
                sum_h_fn += fn;
                sum_h_dun += du_n;
                if (fn > 1e-12) w1_h_ten++;
                else if (fn < -1e-12) w1_h_comp++;
            } else if (cls == 1 && fn < -1e-12) {
                w1_v_comp++;
            }
        }
        if (((ha == 1 && hc == 2) || (ha == 2 && hc == 1)) && cls == 0) {
            c12_h++;
            sum_c12h_fn += fn;
            if (fn > 1e-12) c12_h_ten++;
        }
        (void)cos_lim;
    }
    if (fw) fclose(fw);

    for (i = 0; i < sphere_num; ++i) {
        double sx;
        if (g_hop[i] == 1) {
            sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
            if (fabs(g_sx0[i]) < 1e-15) sx = 1.0;
            ux1 += (sphere_x[i] - g_sx0[i]) * sx;
            n1 += 1.0;
        } else if (g_hop[i] == 2) {
            sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
            if (fabs(g_sx0[i]) < 1e-15) sx = 1.0;
            ux2 += (sphere_x[i] - g_sx0[i]) * sx;
            n2 += 1.0;
        }
    }
    if (n1 > 0) ux1 /= n1;
    if (n2 > 0) ux2 /= n2;

    l1 = (w1_h > 0 && !g_ar3_need_geom) ? 1 : 0;
    l2 = (l1 && w1_h_ten > 0 &&
          (n_h == 0 || sum_h_fn / n_h > 0.0 || sum_h_dun / n_h > 0.0))
             ? 1
             : 0;
    s1 = (ux1 > bl_ux1 * 2.0 && ux1 > 0.0) ? 1 : 0;
    s2 = (ux2 > bl_ux2 * 2.0 && ux2 > 1e-10) ? 1 : 0;
    s3 = (c12_h > 0 && (sum_c12h_fn / c12_h) > bl_c12h_fn * 2.0) ? 1 : 0;
    l3 = ((s1 + s2 + s3) >= 2) ? 1 : 0;

    if (g_ar3_need_geom || !l1)
        mech = "AR3_NEED_GEOM_HORIZ_W1";
    else if (l2 && l3)
        mech = "HOP12_TRANSFER_ESTABLISHED";
    else if (l2 && !l3)
        mech = "W1_HORIZ_OK_NO_TRANSFER";
    else
        mech = "REPAIR_NOT_EFFECTIVE";

    fc = fopen(out_subpath("/report/ar3_chain.csv"), "w");
    if (fc) {
        fprintf(fc, "metric,value\n");
        fprintf(fc, "step,%d\n", step);
        fprintf(fc, "hop1_ux_out,%.8e\n", ux1);
        fprintf(fc, "hop2_ux_out,%.8e\n", ux2);
        fprintf(fc, "ar2_hop1_ux_out,%.8e\n", bl_ux1);
        fprintf(fc, "ar2_hop2_ux_out,%.8e\n", bl_ux2);
        fprintf(fc, "cross12_H,%d\n", c12_h);
        fprintf(fc, "cross12_H_ten,%d\n", c12_h_ten);
        fprintf(fc, "cross12_H_mean_fn,%.8e\n",
                c12_h ? sum_c12h_fn / c12_h : 0.0);
        fprintf(fc, "L3_sig_hop1,%d\n", s1);
        fprintf(fc, "L3_sig_hop2,%d\n", s2);
        fprintf(fc, "L3_sig_c12h_fn,%d\n", s3);
        fprintf(fc, "L3_pass,%d\n", l3);
        fclose(fc);
    }
    fv = fopen(out_subpath("/report/ar3_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "step,%d\n", step);
        fprintf(fv, "load,%.8e\n", load);
        fprintf(fv, "within1_horiz,%d\n", w1_h);
        fprintf(fv, "within1_horiz_ten,%d\n", w1_h_ten);
        fprintf(fv, "within1_horiz_comp,%d\n", w1_h_comp);
        fprintf(fv, "within1_vert_comp,%d\n", w1_v_comp);
        fprintf(fv, "mean_w1_horiz_fn,%.8e\n", n_h ? sum_h_fn / n_h : 0.0);
        fprintf(fv, "mean_w1_horiz_du_n,%.8e\n", n_h ? sum_h_dun / n_h : 0.0);
        fprintf(fv, "L1_pass,%d\n", l1);
        fprintf(fv, "L2_pass,%d\n", l2);
        fprintf(fv, "L3_pass,%d\n", l3);
        fprintf(fv, "mechanism_verdict,%s\n", mech);
        fprintf(fv, "M2_judged,NO\n");
        fprintf(fv, "first_break_bond,%d\n", fb_bond);
        fprintf(fv, "first_break_r_over_Rd,%.6f\n", fb_r_over_rd);
        fclose(fv);
    }
    printf("[PhaseAR3] L2 w1H n=%d ten/comp=%d/%d mean_fn/du_n=%.3e/%.3e L2=%s\n",
           w1_h, w1_h_ten, w1_h_comp, n_h ? sum_h_fn / n_h : 0.0,
           n_h ? sum_h_dun / n_h : 0.0, l2 ? "PASS" : "FAIL");
    printf("[PhaseAR3] L3 ux1/2=%.3e/%.3e sig %d/%d/%d L3=%s | %s\n",
           ux1, ux2, s1, s2, s3, l3 ? "PASS" : "FAIL", mech);
}

/*
 * AR3-B: append nearest same-row hop1–hop1 horizontal bonds.
 * Does not move spheres / change Y2 / C01 / C12.
 */
static int ar3b_bond_exists(int a, int c)
{
    int b, lo = (a < c) ? a : c, hi = (a < c) ? c : a;
    for (b = 0; b < bond_num; ++b) {
        int p = bond_sphereA[b], q = bond_sphereB[b];
        int plo = (p < q) ? p : q, phi = (p < q) ? q : p;
        if (plo == lo && phi == hi) return 1;
    }
    return 0;
}

static int ar3b_add_within1_horiz(void)
{
    int i, j, n_hop1 = 0, *h1;
    double eps_y = 0.25 * g_pack_sp;
    double lam_dx = 1.05 * g_pack_sp;
    double cos_lim = cos(HORIZ_ANG_DEG * PI_CONST / 180.0);
    double kn = 60.0e9 * SPACING; /* E*SPACING same as set_bond_kn */
    double sum_dx_sp = 0.0;

    g_ar3b_n_added = 0;
    if (!g_ar3b || !g_hop || !g_sx0 || !g_sy0)
        return -1;
    h1 = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    if (!h1) return -1;
    for (i = 0; i < sphere_num; ++i) {
        if (g_hop[i] != 1) continue;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        h1[n_hop1++] = i;
    }
    for (i = 0; i < n_hop1; ++i) {
        int ia = h1[i], best = -1;
        double best_dx = 1.0e300;
        for (j = 0; j < n_hop1; ++j) {
            int ib = h1[j];
            double dx, dy, L, absn;
            if (ib == ia) continue;
            dy = fabs(g_sy0[ib] - g_sy0[ia]);
            if (dy > eps_y) continue;
            dx = fabs(g_sx0[ib] - g_sx0[ia]);
            if (dx <= 1.0e-15 || dx > lam_dx) continue;
            L = sqrt(dx * dx + dy * dy);
            if (L < 1.0e-30) continue;
            absn = dx / L;
            if (absn < cos_lim) continue;
            if (dx < best_dx) {
                best_dx = dx;
                best = ib;
            }
        }
        if (best < 0) continue;
        {
            int a = (ia < best) ? ia : best;
            int c = (ia < best) ? best : ia;
            double dx, dy, dz, dist;
            int b;
            if (ar3b_bond_exists(a, c)) continue;
            if (bond_num >= proto_cap_bond) {
                fprintf(stderr, "[PhaseAR3B] bond overflow\n");
                free(h1);
                return -1;
            }
            b = bond_num;
            bond_sphereA[b] = a;
            bond_sphereB[b] = c;
            dx = sphere_x[a] - sphere_x[c];
            dy = sphere_y[a] - sphere_y[c];
            dz = sphere_z[a] - sphere_z[c];
            dist = sqrt(dx * dx + dy * dy + dz * dz);
            bond_L0[b] = dist;
            bond_rx0[b] = dx;
            bond_ry0[b] = dy;
            bond_rz0[b] = dz;
            bond_kn[b] = kn;
            bond_ks[b] = 0.0;
            bond_fn[b] = 0.0;
            bond_fs[b] = 0.0;
            bond_ft[b] = FT_BREAK;
            bond_active[b] = BOND_ACTIVE;
            bond_break_step[b] = -1;
            bond_num++;
            g_ar3b_n_added++;
            sum_dx_sp += best_dx / g_pack_sp;
        }
    }
    printf("[PhaseAR3B] added within1 horiz bonds n=%d (eps_y=%.3g lam_dx=%.3g) "
           "mean_|dx|/sp=%.3f\n",
           g_ar3b_n_added, eps_y, lam_dx,
           g_ar3b_n_added ? sum_dx_sp / g_ar3b_n_added : 0.0);
    free(h1);
    return 0;
}

static void dump_ar3b_topo_step0(void)
{
    FILE *fp;
    int b, w1_h = 0, w1_v = 0, w1_o = 0, c01_h = 0;

    if (!g_ar3b || !g_sx0 || !g_hop) return;
    for (b = 0; b < bond_num; ++b) {
        int a, c, ha, hc, cls;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        ha = g_hop[a];
        hc = g_hop[c];
        cls = at_edge_class_xy(g_sx0[a], g_sy0[a], g_sx0[c], g_sy0[c], NULL);
        if ((ha == 0 && hc == 1) || (ha == 1 && hc == 0)) {
            if (cls == 0) c01_h++;
        }
        if (ha == 1 && hc == 1) {
            if (cls == 0) w1_h++;
            else if (cls == 1) w1_v++;
            else w1_o++;
        }
    }
    fp = fopen(out_subpath("/report/ar3b_topo.csv"), "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "n_added,%d\n", g_ar3b_n_added);
        fprintf(fp, "eps_y_over_sp,0.25\n");
        fprintf(fp, "lambda_link,1.05\n");
        fprintf(fp, "n_bond_active,%d\n", bond_num);
        fprintf(fp, "n_c01_horiz,%d\n", c01_h);
        fprintf(fp, "within1_H,%d\n", w1_h);
        fprintf(fp, "within1_V,%d\n", w1_v);
        fprintf(fp, "within1_O,%d\n", w1_o);
        fprintf(fp, "L1_pass,%d\n", (w1_h > 0 && c01_h == 60) ? 1 : 0);
        fprintf(fp, "note,not_M2_explicit_min_w1_horiz\n");
        fclose(fp);
    }
    printf("[PhaseAR3B] L1 C01_H=%d within1 H/V/O=%d/%d/%d added=%d L1=%s\n",
           c01_h, w1_h, w1_v, w1_o, g_ar3b_n_added,
           (w1_h > 0 && c01_h == 60) ? "PASS" : "FAIL");
}

static void dump_ar3b_fb_verdict(int step, double load, int fb_bond,
                                double fb_r_over_rd)
{
    FILE *fw, *fc, *fv;
    int b, i;
    int w1_h = 0, w1_h_ten = 0, w1_h_comp = 0;
    double sum_h_fn = 0, sum_h_dun = 0;
    int n_h = 0;
    double ux1 = 0, ux2 = 0, uxc = 0, n1 = 0, n2 = 0, nc = 0;
    int c12_h = 0, c12_h_ten = 0;
    double sum_c12h_fn = 0;
    int n_ch = 0, n_ch_ten = 0;
    double max_fn_ch = 0;
    double cos_lim = cos(HORIZ_ANG_DEG * PI_CONST / 180.0);
    const double bl_ux1 = 1.473e-8, bl_ux2 = 3.105e-10, bl_c12h = 8.154e-1;
    int s1, s2, s3, l1, l2, l3;
    const char *mech;

    if (!g_ar3b || !g_sx0 || !g_hop) return;

    fw = fopen(out_subpath("/report/ar3b_w1_mech.csv"), "w");
    if (fw)
        fprintf(fw, "step,load,bond,class,du_n,eng,fn,mode\n");
    for (b = 0; b < bond_num; ++b) {
        int a, c, ha, hc, cls;
        double L0, L, nx, ny, nn, du_n, eng, fn;
        const char *cn, *mode;
        if (bond_active[b] != BOND_ACTIVE && bond_break_step[b] != step)
            continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        ha = g_hop[a];
        hc = g_hop[c];
        cls = at_edge_class_xy(g_sx0[a], g_sy0[a], g_sx0[c], g_sy0[c], NULL);
        L0 = bond_L0[b];
        if (L0 < 1e-18) continue;
        nx = (g_sx0[c] - g_sx0[a]) / L0;
        ny = (g_sy0[c] - g_sy0[a]) / L0;
        nn = sqrt(nx * nx + ny * ny);
        if (nn > 1e-12) { nx /= nn; ny /= nn; }
        {
            double uxa = sphere_x[a] - g_sx0[a], uya = sphere_y[a] - g_sy0[a];
            double uxb = sphere_x[c] - g_sx0[c], uyb = sphere_y[c] - g_sy0[c];
            du_n = (uxb - uxa) * nx + (uyb - uya) * ny;
        }
        {
            double dx = sphere_x[c] - sphere_x[a], dy = sphere_y[c] - sphere_y[a];
            L = sqrt(dx * dx + dy * dy);
        }
        eng = L - L0;
        fn = bond_fn[b];
        cn = (cls == 0) ? "horiz" : ((cls == 1) ? "vert" : "oblique");
        mode = (fn > 1e-12) ? "tension" : ((fn < -1e-12) ? "compression" : "zero");
        if (ha == 1 && hc == 1) {
            if (fw)
                fprintf(fw, "%d,%.8e,%d,%s,%.8e,%.8e,%.8e,%s\n",
                        step, load, b, cn, du_n, eng, fn, mode);
            if (cls == 0) {
                w1_h++;
                n_h++;
                sum_h_fn += fn;
                sum_h_dun += du_n;
                if (fn > 1e-12) w1_h_ten++;
                else if (fn < -1e-12) w1_h_comp++;
            }
        }
        if (((ha == 1 && hc == 2) || (ha == 2 && hc == 1)) && cls == 0) {
            c12_h++;
            sum_c12h_fn += fn;
            if (fn > 1e-12) c12_h_ten++;
        }
    }
    if (fw) fclose(fw);

    for (i = 0; i < sphere_num; ++i) {
        double sx, r0;
        if (g_hop[i] == 1) {
            sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
            if (fabs(g_sx0[i]) < 1e-15) sx = 1.0;
            ux1 += (sphere_x[i] - g_sx0[i]) * sx;
            n1 += 1.0;
        } else if (g_hop[i] == 2) {
            sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
            if (fabs(g_sx0[i]) < 1e-15) sx = 1.0;
            ux2 += (sphere_x[i] - g_sx0[i]) * sx;
            n2 += 1.0;
        }
        r0 = sqrt(g_sx0[i] * g_sx0[i] + g_sy0[i] * g_sy0[i]);
        if (r0 < 0.015 && fabs(g_sx0[i]) < 0.0075) {
            sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
            if (fabs(g_sx0[i]) < 1e-15) sx = 1.0;
            uxc += (sphere_x[i] - g_sx0[i]) * sx;
            nc += 1.0;
        }
    }
    if (n1 > 0) ux1 /= n1;
    if (n2 > 0) ux2 /= n2;
    if (nc > 0) uxc /= nc;

    for (b = 0; b < bond_num; ++b) {
        int a, c;
        double dx0, dy0, L0g, absn, fn, r0a, r0c;
        if (bond_active[b] != BOND_ACTIVE && bond_break_step[b] != step)
            continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        dx0 = g_sx0[c] - g_sx0[a];
        dy0 = g_sy0[c] - g_sy0[a];
        L0g = sqrt(dx0 * dx0 + dy0 * dy0);
        if (L0g < 1e-30) continue;
        absn = fabs(dx0 / L0g);
        if (absn < cos_lim) continue;
        r0a = sqrt(g_sx0[a] * g_sx0[a] + g_sy0[a] * g_sy0[a]);
        r0c = sqrt(g_sx0[c] * g_sx0[c] + g_sy0[c] * g_sy0[c]);
        if (r0a >= CENTER_R_FRAC * RD_META && r0c >= CENTER_R_FRAC * RD_META)
            continue;
        fn = bond_fn[b];
        n_ch++;
        if (fn > 1e-12) n_ch_ten++;
        if (fn > max_fn_ch) max_fn_ch = fn;
    }

    l1 = (w1_h > 0 && g_ar3b_n_added > 0) ? 1 : 0;
    l2 = (l1 && w1_h_ten > 0) ? 1 : 0;
    s1 = (ux1 > bl_ux1 * 2.0 && ux1 > 0.0) ? 1 : 0;
    s2 = (ux2 > bl_ux2 * 2.0 && ux2 > 1e-10) ? 1 : 0;
    s3 = ((c12_h > 0 && sum_c12h_fn / c12_h > bl_c12h * 2.0) ||
          (n_ch_ten > 0 && max_fn_ch > 1.0))
             ? 1
             : 0;
    l3 = ((s1 + s2 + s3) >= 2) ? 1 : 0;

    if (g_ar3b_n_added == 0)
        mech = "AR3B_NO_PAIR_FOUND";
    else if (!l1)
        mech = "REPAIR_NOT_EFFECTIVE";
    else if (l2 && l3)
        mech = "HOP12_TRANSFER_ESTABLISHED";
    else if (l2 && !l3)
        mech = "W1_HORIZ_OK_NO_TRANSFER";
    else
        mech = "REPAIR_NOT_EFFECTIVE";

    fc = fopen(out_subpath("/report/ar3b_chain.csv"), "w");
    if (fc) {
        fprintf(fc, "metric,value\n");
        fprintf(fc, "step,%d\n", step);
        fprintf(fc, "hop1_ux_out,%.8e\n", ux1);
        fprintf(fc, "hop2_ux_out,%.8e\n", ux2);
        fprintf(fc, "center_ux_out,%.8e\n", uxc);
        fprintf(fc, "ar2_hop1_ux_out,%.8e\n", bl_ux1);
        fprintf(fc, "ar2_hop2_ux_out,%.8e\n", bl_ux2);
        fprintf(fc, "cross12_H_mean_fn,%.8e\n",
                c12_h ? sum_c12h_fn / c12_h : 0.0);
        fprintf(fc, "center_horiz_max_fn,%.8e\n", max_fn_ch);
        fprintf(fc, "L3_sig_hop1,%d\n", s1);
        fprintf(fc, "L3_sig_hop2,%d\n", s2);
        fprintf(fc, "L3_sig_c12_or_center,%d\n", s3);
        fprintf(fc, "L3_pass,%d\n", l3);
        fclose(fc);
    }
    fv = fopen(out_subpath("/report/ar3b_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "step,%d\n", step);
        fprintf(fv, "load,%.8e\n", load);
        fprintf(fv, "n_added,%d\n", g_ar3b_n_added);
        fprintf(fv, "within1_horiz,%d\n", w1_h);
        fprintf(fv, "within1_horiz_ten,%d\n", w1_h_ten);
        fprintf(fv, "within1_horiz_comp,%d\n", w1_h_comp);
        fprintf(fv, "mean_w1_horiz_fn,%.8e\n", n_h ? sum_h_fn / n_h : 0.0);
        fprintf(fv, "mean_w1_horiz_du_n,%.8e\n", n_h ? sum_h_dun / n_h : 0.0);
        fprintf(fv, "L1_pass,%d\n", l1);
        fprintf(fv, "L2_pass,%d\n", l2);
        fprintf(fv, "L3_pass,%d\n", l3);
        fprintf(fv, "mechanism_verdict,%s\n", mech);
        fprintf(fv, "M2_judged,NO\n");
        fprintf(fv, "first_break_bond,%d\n", fb_bond);
        fprintf(fv, "first_break_r_over_Rd,%.6f\n", fb_r_over_rd);
        fclose(fv);
    }
    printf("[PhaseAR3B] L2 w1H n=%d ten/comp=%d/%d mean_fn=%.3e L2=%s\n",
           w1_h, w1_h_ten, w1_h_comp, n_h ? sum_h_fn / n_h : 0.0,
           l2 ? "PASS" : "FAIL");
    printf("[PhaseAR3B] L3 ux1/2/c=%.3e/%.3e/%.3e sig %d/%d/%d L3=%s | %s\n",
           ux1, ux2, uxc, s1, s2, s3, l3 ? "PASS" : "FAIL", mech);
}



/* ---- AS0: hop1 lattice-role diagnostic on AR1 (step0, no geom change) ---- */
static int as0_ybin(double y)
{
    return (int)floor(y / g_pack_sp + 0.5);
}

static int as0_cmp_x(const void *pa, const void *pb)
{
    int a = *(const int *)pa, b = *(const int *)pb;
    double xa = g_sx0[a], xb = g_sx0[b];
    if (xa < xb) return -1;
    if (xa > xb) return 1;
    return a - b;
}

static void dump_as0_lattice(void)
{
    FILE *fr, *fs, *fn, *fm, *fv;
    int i, n_free = 0, n_hop1 = 0, n_att = 0;
    int *ids = NULL;
    int *ybin = NULL;
    int n_nn = 0;
    double *nn_dxsp = NULL;
    int n_rows = 0, n_rows_h1pair = 0, n_rows_gap = 0, n_rows_adj = 0;
    int n_rows_clipish = 0;
    double sum_min_dxsp = 0.0, med_min_dxsp = 0.0;
    double *row_mins = NULL;
    int n_row_mins = 0;
    const char *verdict = "AS0_INCONCLUSIVE";
    const char *pattern = "UNKNOWN";
    char pref[8];
    char rel[96];
    int w1_h = 0, w1_v = 0, w1_o = 0;
    int l0 = 0, l1 = 0;

    if (!(g_as0 || g_as1) || !g_sx0 || !g_sy0 || !g_hop || !g_mask)
        return;
    snprintf(pref, sizeof(pref), "%s", g_as1 ? "as1" : "as0");

    ids = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    ybin = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    if (!ids || !ybin) {
        free(ids); free(ybin);
        return;
    }

    snprintf(rel, sizeof(rel), "/report/%s_lattice_roles.csv", pref);
    fr = fopen(out_subpath(rel), "w");
    if (fr)
        fprintf(fr, "id,x,y,z,hop,zone,zone_name,is_attach,motion_free\n");

    for (i = 0; i < sphere_num; ++i) {
        int hop, zone, att, free_m;
        if (sphere_motion_mode[i] != MOTION_FREE)
            continue;
        hop = g_hop[i];
        zone = geometry_mask_classify(g_mask, g_sx0[i], g_sy0[i], g_sz0[i]);
        att = (g_is_attach && g_is_attach[i]) ? 1 : 0;
        free_m = 1;
        if (fr)
            fprintf(fr, "%d,%.8e,%.8e,%.8e,%d,%d,%s,%d,%d\n",
                    i, g_sx0[i], g_sy0[i], g_sz0[i], hop, zone,
                    geometry_mask_zone_name(zone), att, free_m);
        ids[n_free] = i;
        ybin[i] = as0_ybin(g_sy0[i]);
        n_free++;
        if (hop == 1) n_hop1++;
        if (att) n_att++;
    }
    if (fr) fclose(fr);

    snprintf(rel, sizeof(rel), "/report/%s_row_x_slots.csv", pref);
    fs = fopen(out_subpath(rel), "w");
    if (fs)
        fprintf(fs, "ybin,y_mean,n_free,slot,id,x,hop,is_attach,dx_prev_over_sp\n");

    snprintf(rel, sizeof(rel), "/report/%s_hop1_nn.csv", pref);
    fn = fopen(out_subpath(rel), "w");
    if (fn)
        fprintf(fn, "id,ybin,x,nn_id,nn_x,dx,dy,dx_over_sp,has_hop2_between\n");

    nn_dxsp = (double *)malloc(sizeof(double) * (size_t)(n_hop1 > 0 ? n_hop1 : 1));
    row_mins = (double *)malloc(sizeof(double) * (size_t)(n_free > 0 ? n_free : 1));
    if (!nn_dxsp || !row_mins) {
        free(ids); free(ybin); free(nn_dxsp); free(row_mins);
        if (fs) fclose(fs);
        if (fn) fclose(fn);
        return;
    }

    {
        int *order = (int *)malloc(sizeof(int) * (size_t)(n_free > 0 ? n_free : 1));
        char *used = (char *)calloc((size_t)sphere_num, 1);
        int gi;
        if (!order || !used) {
            free(order); free(used);
            free(ids); free(ybin); free(nn_dxsp); free(row_mins);
            if (fs) fclose(fs);
            if (fn) fclose(fn);
            return;
        }
        for (gi = 0; gi < n_free; ++gi) order[gi] = ids[gi];

        for (gi = 0; gi < n_free; ++gi) {
            int seed = order[gi], yb, nr = 0, j, k;
            int row[256];
            double ysum = 0.0;
            int n_h1 = 0, h1[64];
            int gap_here = 0, adj_here = 0;
            double min_dxsp = 1.0e300;
            if (used[seed]) continue;
            yb = ybin[seed];
            for (j = 0; j < n_free; ++j) {
                int id = order[j];
                if (ybin[id] != yb) continue;
                if (nr < 256) row[nr++] = id;
                used[id] = 1;
                ysum += g_sy0[id];
            }
            if (nr < 1) continue;
            n_rows++;
            qsort(row, (size_t)nr, sizeof(int), as0_cmp_x);

            for (j = 0; j < nr; ++j) {
                int id = row[j];
                double dxprev = 0.0;
                if (j > 0)
                    dxprev = (g_sx0[id] - g_sx0[row[j - 1]]) / g_pack_sp;
                if (fs)
                    fprintf(fs, "%d,%.8e,%d,%d,%d,%.8e,%d,%d,%.6f\n",
                            yb, ysum / (double)nr, nr, j, id, g_sx0[id],
                            g_hop[id],
                            (g_is_attach && g_is_attach[id]) ? 1 : 0, dxprev);
                if (g_hop[id] == 1 && n_h1 < 64)
                    h1[n_h1++] = id;
            }

            {
                int wide = 0;
                for (j = 1; j < nr; ++j) {
                    double dxsp = (g_sx0[row[j]] - g_sx0[row[j - 1]]) / g_pack_sp;
                    if (dxsp > 1.5) wide++;
                }
                if (nr >= 2 && wide >= nr - 1)
                    n_rows_clipish++;
            }

            for (j = 0; j < n_h1; ++j) {
                int a = h1[j], best = -1;
                double best_abs = 1.0e300, bdx = 0, bdy = 0;
                int between2 = 0;
                for (k = 0; k < n_h1; ++k) {
                    int c = h1[k];
                    double dx, dy, adx;
                    if (c == a) continue;
                    dx = g_sx0[c] - g_sx0[a];
                    dy = g_sy0[c] - g_sy0[a];
                    adx = fabs(dx);
                    if (adx < best_abs) {
                        best_abs = adx;
                        best = c;
                        bdx = dx;
                        bdy = dy;
                    }
                }
                if (best < 0) continue;
                {
                    double xa = g_sx0[a], xb = g_sx0[best];
                    double lo = (xa < xb) ? xa : xb, hi = (xa > xb) ? xa : xb;
                    for (k = 0; k < nr; ++k) {
                        int id = row[k];
                        if (g_hop[id] == 2 && g_sx0[id] > lo && g_sx0[id] < hi)
                            between2 = 1;
                    }
                }
                if (fn)
                    fprintf(fn, "%d,%d,%.8e,%d,%.8e,%.8e,%.8e,%.6f,%d\n",
                            a, yb, g_sx0[a], best, g_sx0[best], bdx, bdy,
                            best_abs / g_pack_sp, between2);
                if (n_nn < n_hop1)
                    nn_dxsp[n_nn++] = best_abs / g_pack_sp;
                if (best_abs / g_pack_sp < min_dxsp)
                    min_dxsp = best_abs / g_pack_sp;
                if (between2) gap_here = 1;
                if (best_abs / g_pack_sp >= 0.95 && best_abs / g_pack_sp <= 1.05)
                    adj_here = 1;
            }

            if (n_h1 >= 2) {
                n_rows_h1pair++;
                if (gap_here) n_rows_gap++;
                if (adj_here) n_rows_adj++;
                if (min_dxsp < 1.0e299) {
                    row_mins[n_row_mins++] = min_dxsp;
                    sum_min_dxsp += min_dxsp;
                }
            }
        }
        free(order);
        free(used);
    }
    if (fs) fclose(fs);
    if (fn) fclose(fn);

    if (n_row_mins > 0) {
        int a, b;
        for (a = 1; a < n_row_mins; ++a) {
            double key = row_mins[a];
            b = a - 1;
            while (b >= 0 && row_mins[b] > key) {
                row_mins[b + 1] = row_mins[b];
                b--;
            }
            row_mins[b + 1] = key;
        }
        med_min_dxsp = row_mins[n_row_mins / 2];
    }

    /* natural within_1 angle census (active bonds only; no lambda widen) */
    for (i = 0; i < bond_num; ++i) {
        int a, c, ha, hc, cls;
        if (bond_active[i] != BOND_ACTIVE) continue;
        a = bond_sphereA[i];
        c = bond_sphereB[i];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
        ha = g_hop[a];
        hc = g_hop[c];
        if (!(ha == 1 && hc == 1)) continue;
        cls = bond_ang_class(a, c, NULL);
        if (cls == 0) w1_h++;
        else if (cls == 1) w1_v++;
        else w1_o++;
    }

    if (g_as1) {
        if (n_rows_h1pair > 0 && n_rows_adj * 2 >= n_rows_h1pair &&
            med_min_dxsp >= 0.95 && med_min_dxsp <= 1.05 &&
            n_rows_gap * 2 < n_rows_h1pair) {
            pattern = "A_H_H_A";
            l0 = 1;
        } else if (n_rows_h1pair > 0 && n_rows_gap * 2 >= n_rows_h1pair &&
                   med_min_dxsp >= 1.8) {
            pattern = "A_H_M_H_A";
            l0 = 0;
        } else {
            pattern = "MIXED_OR_OTHER";
            l0 = 0;
        }
        l1 = (w1_h > 0) ? 1 : 0;
        if (l0 && l1) verdict = "AS1_L0_L1_PASS";
        else if (l0 && !l1) verdict = "AS1_L0_PASS_L1_FAIL";
        else if (!l0 && med_min_dxsp >= 1.8) verdict = "AS1_STILL_LAYER_GAP";
        else verdict = "AS1_INCONCLUSIVE";
    } else {
        if (n_rows_h1pair > 0 && n_rows_gap * 2 >= n_rows_h1pair &&
            med_min_dxsp >= 1.8 && med_min_dxsp <= 3.5) {
            verdict = "AS0_CONFIRM_LAYER_GAP";
            pattern = "A_H_M_H_A";
        } else if (n_rows_h1pair > 0 && n_rows_adj * 2 >= n_rows_h1pair &&
                   med_min_dxsp >= 0.95 && med_min_dxsp <= 1.05) {
            verdict = "AS0_INCONCLUSIVE";
            pattern = "A_H_H_A_OR_ADJ";
        } else if (n_rows > 0 && n_rows_clipish * 2 >= n_rows) {
            verdict = "AS0_CLIP_ARTIFACT";
            pattern = "CLIP_DOMINATED";
        } else {
            verdict = "AS0_INCONCLUSIVE";
            pattern = "MIXED_OR_SPARSE";
        }
    }

    snprintf(rel, sizeof(rel), "/report/%s_summary.csv", pref);
    fm = fopen(out_subpath(rel), "w");
    if (fm) {
        fprintf(fm, "metric,value\n");
        fprintf(fm, "baseline,%s\n", g_as1 ? "AR1_plus_BAND_HALF_AS1" : "AR1");
        fprintf(fm, "pack_sp,%.8e\n", g_pack_sp);
        fprintf(fm, "band_half,%.8e\n", g_band_half);
        fprintf(fm, "iface_half,%.8e\n", g_iface_half);
        fprintf(fm, "band_half_over_sp,%.6f\n", g_band_half / g_pack_sp);
        fprintf(fm, "n_free,%d\n", n_free);
        fprintf(fm, "n_attach,%d\n", n_att);
        fprintf(fm, "n_hop1,%d\n", n_hop1);
        fprintf(fm, "n_rows,%d\n", n_rows);
        fprintf(fm, "n_rows_with_hop1_pair,%d\n", n_rows_h1pair);
        fprintf(fm, "n_rows_hop2_between_hop1,%d\n", n_rows_gap);
        fprintf(fm, "n_rows_hop1_adj_1sp,%d\n", n_rows_adj);
        fprintf(fm, "n_rows_clipish,%d\n", n_rows_clipish);
        fprintf(fm, "mean_row_min_dx_over_sp,%.6f\n",
                n_row_mins ? sum_min_dxsp / (double)n_row_mins : 0.0);
        fprintf(fm, "median_row_min_dx_over_sp,%.6f\n", med_min_dxsp);
        fprintf(fm, "within1_horiz,%d\n", w1_h);
        fprintf(fm, "within1_vert,%d\n", w1_v);
        fprintf(fm, "within1_oblique,%d\n", w1_o);
        fprintf(fm, "dominant_pattern,%s\n", pattern);
        fprintf(fm, "note,step0_diag_no_lambda_widen\n");
        fclose(fm);
    }

    snprintf(rel, sizeof(rel), "/report/%s_verdict.csv", pref);
    fv = fopen(out_subpath(rel), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "mechanism_verdict,%s\n", verdict);
        fprintf(fv, "dominant_pattern,%s\n", pattern);
        fprintf(fv, "median_row_min_dx_over_sp,%.6f\n", med_min_dxsp);
        fprintf(fv, "n_rows_hop2_between_hop1,%d\n", n_rows_gap);
        fprintf(fv, "n_rows_with_hop1_pair,%d\n", n_rows_h1pair);
        fprintf(fv, "n_rows_hop1_adj_1sp,%d\n", n_rows_adj);
        fprintf(fv, "within1_horiz,%d\n", w1_h);
        fprintf(fv, "L0_geom_pass,%d\n", g_as1 ? l0 : 0);
        fprintf(fv, "L1_topo_pass,%d\n", g_as1 ? l1 : 0);
        fprintf(fv, "M2_judged,NO\n");
        fprintf(fv, "lambda_widened,NO\n");
        if (g_as0)
            fprintf(fv, "AS1_ready,%d\n",
                    !strcmp(verdict, "AS0_CONFIRM_LAYER_GAP") ? 1 : 0);
        fclose(fv);
    }

    printf("[PhaseAS] %s hop1=%d rows=%d h1pair=%d gap=%d adj=%d "
           "med_min_dx/sp=%.3f w1H/V/O=%d/%d/%d pattern=%s | %s\n",
           pref, n_hop1, n_rows, n_rows_h1pair, n_rows_gap, n_rows_adj,
           med_min_dxsp, w1_h, w1_v, w1_o, pattern, verdict);

    free(ids); free(ybin); free(nn_dxsp); free(row_mins);
    (void)n_nn;
}



/* ---- AR4: AS1-band force transfer vs AR1 baseline (not M2) ---- */
static void dump_ar4_topo_step0(void)
{
    FILE *fp;
    int b, w1_h = 0, w1_v = 0, w1_o = 0, c01_h = 0;

    if (!g_ar4 || !g_sx0 || !g_hop)
        return;
    for (b = 0; b < bond_num; ++b) {
        int a, c, ha, hc, cls;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
        ha = g_hop[a];
        hc = g_hop[c];
        cls = bond_ang_class(a, c, NULL);
        if (ha == 1 && hc == 1) {
            if (cls == 0) w1_h++;
            else if (cls == 1) w1_v++;
            else w1_o++;
        }
        if (((ha == 0 && hc == 1) || (ha == 1 && hc == 0)) && cls == 0)
            c01_h++;
    }
    fp = fopen(out_subpath("/report/ar4_topo.csv"), "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "baseline_ref,AR1\n");
        fprintf(fp, "band_half,%.8e\n", g_band_half);
        fprintf(fp, "band_half_ar1,%.8e\n", BAND_HALF);
        fprintf(fp, "band_half_over_sp,%.6f\n", g_band_half / g_pack_sp);
        fprintf(fp, "n_c01_horiz,%d\n", c01_h);
        fprintf(fp, "within1_horiz,%d\n", w1_h);
        fprintf(fp, "within1_vert,%d\n", w1_v);
        fprintf(fp, "within1_oblique,%d\n", w1_o);
        fprintf(fp, "ar1_within1_horiz_ref,0\n");
        fprintf(fp, "max_hop,%d\n", g_max_hop);
        fprintf(fp, "note,step0_AS1_band_AR1_keep\n");
        fclose(fp);
    }
    printf("[PhaseAR4] step0 C01_H=%d within1 H/V/O=%d/%d/%d max_hop=%d "
           "band/sp=%.2f\n",
           c01_h, w1_h, w1_v, w1_o, g_max_hop, g_band_half / g_pack_sp);
}

static void dump_ar4_fb_verdict(int step, double load, int fb_bond,
                               double fb_r_over_rd)
{
    FILE *fm, *fc, *fv, *fs;
    int b, i;
    int w1_h = 0, w1_h_ten = 0, w1_h_comp = 0, w1_h_live = 0;
    double sum_w1_fn = 0.0, sum_w1_dun = 0.0;
    int n_w1_mech = 0;
    double ux1 = 0, ux2 = 0, uxc = 0, n1 = 0, n2 = 0, nc = 0;
    double cos_lim = cos(HORIZ_ANG_DEG * PI_CONST / 180.0);
    int n_ch = 0, n_ch_ten = 0;
    double max_fn_ch = 0.0, sum_fn_ch = 0.0;
    /* AR1 first_break fingerprints (Result/.../AR1) */
    const double ar1_ux1 = 1.47304450e-08;
    const double ar1_ux2 = 3.10468711e-10;
    const double ar1_uxc = 1.35342162e-15;
    const double ar1_cmax_fn = 9.02923569e-08;
    const int ar1_w1_h = 0;
    int l1 = 0, l2 = 0, l3 = 0;
    int s_hop1 = 0, s_hop2 = 0, s_cen = 0, s_cfn = 0;
    const char *mech;

    if (!g_ar4 || !g_sx0 || !g_hop)
        return;

    fm = fopen(out_subpath("/report/ar4_w1_mech.csv"), "w");
    if (fm)
        fprintf(fm,
                "step,load,bond,class,du_n,eng,fn,mode\n");

    for (b = 0; b < bond_num; ++b) {
        int a, c, ha, hc, cls;
        double xa0, ya0, xb0, yb0, L0, L, nx, ny, nn, du_n, eng, fn;
        double uxa, uya, uxb, uyb;
        const char *cn, *mode;
        if (bond_active[b] != BOND_ACTIVE && bond_break_step[b] != step)
            continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
        ha = g_hop[a];
        hc = g_hop[c];
        if (!(ha == 1 && hc == 1)) continue;
        xa0 = g_sx0[a];
        ya0 = g_sy0[a];
        xb0 = g_sx0[c];
        yb0 = g_sy0[c];
        cls = at_edge_class_xy(xa0, ya0, xb0, yb0, NULL);
        if (cls != 0) continue;
        w1_h++;
        L0 = bond_L0[b];
        if (L0 < 1e-18) continue;
        nx = (xb0 - xa0) / L0;
        ny = (yb0 - ya0) / L0;
        nn = sqrt(nx * nx + ny * ny);
        if (nn > 1e-12) { nx /= nn; ny /= nn; }
        uxa = sphere_x[a] - xa0;
        uya = sphere_y[a] - ya0;
        uxb = sphere_x[c] - xb0;
        uyb = sphere_y[c] - yb0;
        du_n = (uxb - uxa) * nx + (uyb - uya) * ny;
        {
            double dx = sphere_x[c] - sphere_x[a];
            double dy = sphere_y[c] - sphere_y[a];
            L = sqrt(dx * dx + dy * dy);
        }
        eng = L - L0;
        fn = bond_fn[b];
        cn = "horiz";
        mode = (fn > 1e-12) ? "tension" : ((fn < -1e-12) ? "compression" : "zero");
        if (fabs(fn) > 1e-12) w1_h_live++;
        if (fn > 1e-12) w1_h_ten++;
        else if (fn < -1e-12) w1_h_comp++;
        sum_w1_fn += fn;
        sum_w1_dun += du_n;
        n_w1_mech++;
        if (fm)
            fprintf(fm, "%d,%.8e,%d,%s,%.8e,%.8e,%.8e,%s\n",
                    step, load, b, cn, du_n, eng, fn, mode);
    }
    if (fm) fclose(fm);

    for (i = 0; i < sphere_num; ++i) {
        double sx, r0;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        if (g_hop[i] == 1) {
            sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
            if (fabs(g_sx0[i]) < 1e-15) sx = 1.0;
            ux1 += (sphere_x[i] - g_sx0[i]) * sx;
            n1 += 1.0;
        } else if (g_hop[i] == 2) {
            sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
            if (fabs(g_sx0[i]) < 1e-15) sx = 1.0;
            ux2 += (sphere_x[i] - g_sx0[i]) * sx;
            n2 += 1.0;
        }
        r0 = sqrt(g_sx0[i] * g_sx0[i] + g_sy0[i] * g_sy0[i]);
        if (r0 < 0.015 && fabs(g_sx0[i]) < 0.0075) {
            sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
            if (fabs(g_sx0[i]) < 1e-15) sx = 1.0;
            uxc += (sphere_x[i] - g_sx0[i]) * sx;
            nc += 1.0;
        }
    }
    if (n1 > 0) ux1 /= n1;
    if (n2 > 0) ux2 /= n2;
    if (nc > 0) uxc /= nc;

    for (b = 0; b < bond_num; ++b) {
        int a, c;
        double dx0, dy0, L0g, absn, fn, r0a, r0c;
        if (bond_active[b] != BOND_ACTIVE && bond_break_step[b] != step)
            continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0) continue;
        dx0 = g_sx0[c] - g_sx0[a];
        dy0 = g_sy0[c] - g_sy0[a];
        L0g = sqrt(dx0 * dx0 + dy0 * dy0);
        if (L0g < 1e-30) continue;
        absn = fabs(dx0 / L0g);
        if (absn < cos_lim) continue;
        r0a = sqrt(g_sx0[a] * g_sx0[a] + g_sy0[a] * g_sy0[a]);
        r0c = sqrt(g_sx0[c] * g_sx0[c] + g_sy0[c] * g_sy0[c]);
        if (r0a >= CENTER_R_FRAC * RD_META && r0c >= CENTER_R_FRAC * RD_META)
            continue;
        fn = bond_fn[b];
        n_ch++;
        if (fn > 1e-12) n_ch_ten++;
        sum_fn_ch += fn;
        if (fn > max_fn_ch) max_fn_ch = fn;
    }

    /* L1: natural horiz within_1 exist and carry force */
    l1 = (w1_h > ar1_w1_h && w1_h_live > 0) ? 1 : 0;
    /* L2: net tension on w1H OR hop1 ux clearly above AR1 */
    l2 = 0;
    if (l1) {
        if (w1_h_ten > w1_h_comp) l2 = 1;
        if (n_w1_mech > 0 && sum_w1_fn / n_w1_mech > 0.0) l2 = 1;
        if (ux1 > ar1_ux1 * 2.0 && ux1 > 0.0) l2 = 1;
    }
    s_hop1 = (ux1 > ar1_ux1 * 2.0 && ux1 > 0.0) ? 1 : 0;
    s_hop2 = (g_max_hop >= 2 && ux2 > ar1_ux2 * 2.0 && ux2 > 1e-12) ? 1 : 0;
    s_cen = (uxc > ar1_uxc * 10.0 && uxc > 1e-14) ? 1 : 0;
    s_cfn = (n_ch_ten > 0 && max_fn_ch > ar1_cmax_fn * 10.0 &&
             max_fn_ch > 1.0e-3) ? 1 : 0;
    /* L3: internal chain — hop2 if present, else center ux/fn vs AR1 */
    l3 = 0;
    if (g_max_hop >= 2)
        l3 = ((s_hop1 + s_hop2 + s_cen + s_cfn) >= 2) ? 1 : 0;
    else
        l3 = ((s_hop1 + s_cen + s_cfn) >= 2) ? 1 : 0;

    if (!l1)
        mech = "AR4_NO_W1H_FORCE";
    else if (l1 && l2 && l3)
        mech = "AR4_TRANSFER_ESTABLISHED";
    else if (l1 && l2 && !l3)
        mech = "AR4_W1H_OK_NO_INTERNAL_CHAIN";
    else if (l1 && !l2)
        mech = "AR4_W1H_PRESENT_BUT_WEAK";
    else
        mech = "AR4_INCONCLUSIVE";

    fc = fopen(out_subpath("/report/ar4_chain.csv"), "w");
    if (fc) {
        fprintf(fc, "metric,value\n");
        fprintf(fc, "step,%d\n", step);
        fprintf(fc, "load,%.8e\n", load);
        fprintf(fc, "hop1_ux_out,%.8e\n", ux1);
        fprintf(fc, "hop2_ux_out,%.8e\n", ux2);
        fprintf(fc, "center_ux_out,%.8e\n", uxc);
        fprintf(fc, "ar1_hop1_ux_out,%.8e\n", ar1_ux1);
        fprintf(fc, "ar1_hop2_ux_out,%.8e\n", ar1_ux2);
        fprintf(fc, "ar1_center_ux_out,%.8e\n", ar1_uxc);
        fprintf(fc, "center_horiz_n,%d\n", n_ch);
        fprintf(fc, "center_horiz_n_ten,%d\n", n_ch_ten);
        fprintf(fc, "center_horiz_max_fn,%.8e\n", max_fn_ch);
        fprintf(fc, "ar1_center_horiz_max_fn,%.8e\n", ar1_cmax_fn);
        fprintf(fc, "max_hop,%d\n", g_max_hop);
        fprintf(fc, "L3_signal_hop1,%d\n", s_hop1);
        fprintf(fc, "L3_signal_hop2,%d\n", s_hop2);
        fprintf(fc, "L3_signal_center_ux,%d\n", s_cen);
        fprintf(fc, "L3_signal_center_horiz_fn,%d\n", s_cfn);
        fprintf(fc, "L3_pass,%d\n", l3);
        fprintf(fc, "note,AS1_band_may_collapse_hop2\n");
        fclose(fc);
    }

    fs = fopen(out_subpath("/report/ar4_compare.csv"), "w");
    if (fs) {
        fprintf(fs, "metric,AR1,AR4\n");
        fprintf(fs, "band_half,%.8e,%.8e\n", BAND_HALF, g_band_half);
        fprintf(fs, "within1_horiz,%d,%d\n", ar1_w1_h, w1_h);
        fprintf(fs, "within1_horiz_ten,0,%d\n", w1_h_ten);
        fprintf(fs, "within1_horiz_comp,0,%d\n", w1_h_comp);
        fprintf(fs, "within1_horiz_live,0,%d\n", w1_h_live);
        fprintf(fs, "mean_w1_horiz_fn,0,%.8e\n",
                n_w1_mech ? sum_w1_fn / n_w1_mech : 0.0);
        fprintf(fs, "hop1_ux_out,%.8e,%.8e\n", ar1_ux1, ux1);
        fprintf(fs, "hop2_ux_out,%.8e,%.8e\n", ar1_ux2, ux2);
        fprintf(fs, "center_ux_out,%.8e,%.8e\n", ar1_uxc, uxc);
        fprintf(fs, "center_horiz_max_fn,%.8e,%.8e\n", ar1_cmax_fn, max_fn_ch);
        fclose(fs);
    }

    fv = fopen(out_subpath("/report/ar4_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "step,%d\n", step);
        fprintf(fv, "load,%.8e\n", load);
        fprintf(fv, "within1_horiz,%d\n", w1_h);
        fprintf(fv, "within1_horiz_live,%d\n", w1_h_live);
        fprintf(fv, "within1_horiz_ten,%d\n", w1_h_ten);
        fprintf(fv, "within1_horiz_comp,%d\n", w1_h_comp);
        fprintf(fv, "mean_w1_horiz_fn,%.8e\n",
                n_w1_mech ? sum_w1_fn / n_w1_mech : 0.0);
        fprintf(fv, "mean_w1_horiz_du_n,%.8e\n",
                n_w1_mech ? sum_w1_dun / n_w1_mech : 0.0);
        fprintf(fv, "L1_pass,%d\n", l1);
        fprintf(fv, "L2_pass,%d\n", l2);
        fprintf(fv, "L3_pass,%d\n", l3);
        fprintf(fv, "mechanism_verdict,%s\n", mech);
        fprintf(fv, "M2_judged,NO\n");
        fprintf(fv, "lambda_widened,NO\n");
        fprintf(fv, "first_break_observe_only,YES\n");
        fprintf(fv, "first_break_bond,%d\n", fb_bond);
        fprintf(fv, "first_break_r_over_Rd,%.6f\n", fb_r_over_rd);
        fclose(fv);
    }

    printf("[PhaseAR4] L1 w1H=%d live/ten/comp=%d/%d/%d mean_fn=%.3e L1=%s\n",
           w1_h, w1_h_live, w1_h_ten, w1_h_comp,
           n_w1_mech ? sum_w1_fn / n_w1_mech : 0.0,
           l1 ? "PASS" : "FAIL");
    printf("[PhaseAR4] L2 ux1=%.3e (AR1=%.3e) L2=%s\n",
           ux1, ar1_ux1, l2 ? "PASS" : "FAIL");
    printf("[PhaseAR4] L3 ux1/2/c=%.3e/%.3e/%.3e cmax_fn=%.3e "
           "sig h1/h2/c/fn=%d/%d/%d/%d L3=%s | %s\n",
           ux1, ux2, uxc, max_fn_ch, s_hop1, s_hop2, s_cen, s_cfn,
           l3 ? "PASS" : "FAIL", mech);
}


/* ---- AR5: AS1-band hop1 FBD (read-only; not M2) ---- */
static int ar5_count_c12(int *nh, int *nv, int *no)
{
    int b, h = 0, v = 0, o = 0;
    for (b = 0; b < bond_num; ++b) {
        int a, c, ha, hc, hmin, hmax, cls;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
        ha = g_hop[a];
        hc = g_hop[c];
        if (ha < 0 || hc < 0) continue;
        hmin = (ha < hc) ? ha : hc;
        hmax = (ha > hc) ? ha : hc;
        if (!(hmin == 1 && hmax == 2)) continue;
        cls = bond_ang_class(a, c, NULL);
        if (cls == 0) h++;
        else if (cls == 1) v++;
        else o++;
    }
    if (nh) *nh = h;
    if (nv) *nv = v;
    if (no) *no = o;
    return h + v + o;
}

static void dump_ar5_topo_step0(void)
{
    FILE *fp;
    int c12h = 0, c12v = 0, c12o = 0, n_c12;
    int w1_h = 0, b;

    if (!g_ar5 || !g_sx0 || !g_hop)
        return;
    n_c12 = ar5_count_c12(&c12h, &c12v, &c12o);
    for (b = 0; b < bond_num; ++b) {
        int a, c, ha, hc;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0) continue;
        ha = g_hop[a];
        hc = g_hop[c];
        if (ha == 1 && hc == 1 && bond_ang_class(a, c, NULL) == 0)
            w1_h++;
    }
    g_ar5_unexpected_c12 = 0;
    if (g_max_hop > 1 || n_c12 > 0)
        g_ar5_unexpected_c12 = 1;

    fp = fopen(out_subpath("/report/ar5_topo.csv"), "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "band_half,%.8e\n", g_band_half);
        fprintf(fp, "band_half_over_sp,%.6f\n", g_band_half / g_pack_sp);
        fprintf(fp, "max_hop,%d\n", g_max_hop);
        fprintf(fp, "n_hop1,%d\n", g_n_hop1);
        {
            int nh2 = 0, ii;
            for (ii = 0; ii < sphere_num; ++ii) {
                if (sphere_motion_mode[ii] == MOTION_FREE && g_hop[ii] == 2)
                    nh2++;
            }
            fprintf(fp, "n_hop2,%d\n", nh2);
        }
        fprintf(fp, "within1_horiz,%d\n", w1_h);
        fprintf(fp, "cross12_horiz,%d\n", c12h);
        fprintf(fp, "cross12_vert,%d\n", c12v);
        fprintf(fp, "cross12_oblique,%d\n", c12o);
        fprintf(fp, "n_cross_1_2,%d\n", n_c12);
        fprintf(fp, "G0_max_hop_le1,%d\n", g_max_hop <= 1 ? 1 : 0);
        fprintf(fp, "G0_c12_zero,%d\n", n_c12 == 0 ? 1 : 0);
        fprintf(fp, "AR5_UNEXPECTED_C12,%d\n", g_ar5_unexpected_c12);
        fprintf(fp, "note,AS1_band_AR1_keep_readonly\n");
        fclose(fp);
    }
    printf("[PhaseAR5] step0 max_hop=%d n_c12=%d (H/V/O=%d/%d/%d) w1H=%d%s\n",
           g_max_hop, n_c12, c12h, c12v, c12o, w1_h,
           g_ar5_unexpected_c12 ? " | AR5_UNEXPECTED_C12" : "");
}

static void dump_ar5_fb_fbd(int step, double load, int fb_bond, double fb_r_over_rd)
{
    FILE *fnode, *fs, *fw, *fc, *fv;
    double *fx_c01, *fx_w1h, *fx_w1v, *fx_w1o;
    double *fx_c12, *fx_both, *fx_att, *fx_bond_tot;
    int i, b, a;
    double sum_abs_w1h = 0, sum_abs_c01 = 0, sum_abs_w1v = 0;
    double sum_abs_w1o = 0, sum_abs_c12 = 0, sum_abs_both = 0;
    double sum_abs_att = 0, sum_abs_resid = 0;
    double sum_w1h = 0, sum_c01 = 0, sum_w1v = 0, sum_w1o = 0;
    double sum_sphere = 0, sum_bond = 0;
    int n_h1 = 0, n_closure_ok = 0;
    double ux1 = 0, n1 = 0;
    /* AR4 FB fingerprints */
    const double ar4_ux1 = 1.48336452e-08;
    const int ar4_w1h = 20;
    const char *dom = "NONE";
    const char *mech;
    double best = -1.0;
    int l_fbd = 0;

    if (!g_ar5 || !g_sx0 || !g_hop)
        return;

    fx_c01 = (double *)calloc((size_t)sphere_num, sizeof(double));
    fx_w1h = (double *)calloc((size_t)sphere_num, sizeof(double));
    fx_w1v = (double *)calloc((size_t)sphere_num, sizeof(double));
    fx_w1o = (double *)calloc((size_t)sphere_num, sizeof(double));
    fx_c12 = (double *)calloc((size_t)sphere_num, sizeof(double));
    fx_both = (double *)calloc((size_t)sphere_num, sizeof(double));
    fx_att = (double *)calloc((size_t)sphere_num, sizeof(double));
    fx_bond_tot = (double *)calloc((size_t)sphere_num, sizeof(double));
    if (!fx_c01 || !fx_w1h || !fx_w1v || !fx_w1o || !fx_c12 || !fx_both ||
        !fx_att || !fx_bond_tot) {
        free(fx_c01); free(fx_w1h); free(fx_w1v); free(fx_w1o);
        free(fx_c12); free(fx_both); free(fx_att); free(fx_bond_tot);
        return;
    }

    for (b = 0; b < bond_num; ++b) {
        int c, ha, hc, hmin, hmax, cls;
        double dx, dy, dz, L, nx, fn, fxa, fxc;
        double *bucket;
        if (bond_active[b] != BOND_ACTIVE && bond_break_step[b] != step)
            continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
        ha = g_hop[a];
        hc = g_hop[c];
        if (ha != 1 && hc != 1) continue;
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        if (L < 1e-30) continue;
        nx = dx / L;
        fn = bond_fn[b];
        fxa = -fn * nx;
        fxc = fn * nx;
        hmin = (ha < hc) ? ha : hc;
        hmax = (ha > hc) ? ha : hc;
        cls = at_edge_class_xy(g_sx0[a], g_sy0[a], g_sx0[c], g_sy0[c], NULL);
        bucket = fx_both;
        if (hmin == 0 && hmax == 1)
            bucket = fx_c01;
        else if (hmin == 1 && hmax == 1) {
            if (cls == 0) bucket = fx_w1h;
            else if (cls == 1) bucket = fx_w1v;
            else bucket = fx_w1o;
        } else if (hmin == 1 && hmax == 2)
            bucket = fx_c12;
        if (ha == 1) {
            bucket[a] += fxa;
            fx_bond_tot[a] += fxa;
        }
        if (hc == 1) {
            bucket[c] += fxc;
            fx_bond_tot[c] += fxc;
        }
    }

    for (a = 0; a < pc_attach_num; ++a) {
        int s = pc_attach_sphere_id[a];
        if (s < 0 || s >= sphere_num || !pc_attach_valid[a]) continue;
        if (g_hop[s] != 1) continue;
        fx_att[s] += pc_attach_fax[a];
    }

    fnode = fopen(out_subpath("/report/ar5_hop1_fbd_nodes.csv"), "w");
    if (fnode)
        fprintf(fnode,
                "step,load,id,x0,y0,sx,lend,"
                "fx_c01,fx_w1h,fx_w1v,fx_w1o,fx_c12,fx_bond_other,fx_attach,"
                "fx_bond_sum,fx_sphere,fx_resid,ux_out\n");

    for (i = 0; i < sphere_num; ++i) {
        double sx, ux, resid, bond_sum;
        int lend;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        if (g_hop[i] != 1) continue;
        n_h1++;
        sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
        if (fabs(g_sx0[i]) < 1e-15) sx = 1.0;
        ux = (sphere_x[i] - g_sx0[i]) * sx;
        ux1 += ux;
        n1 += 1.0;
        lend = (fabs(g_sy0[i]) >= 0.04) ? 1 : 0;
        bond_sum = fx_bond_tot[i];
        resid = sphere_fx[i] - bond_sum - fx_att[i];
        if (fabs(resid) < 1.0e-3 * (1.0 + fabs(sphere_fx[i])))
            n_closure_ok++;
        sum_abs_w1h += fabs(fx_w1h[i]);
        sum_abs_c01 += fabs(fx_c01[i]);
        sum_abs_w1v += fabs(fx_w1v[i]);
        sum_abs_w1o += fabs(fx_w1o[i]);
        sum_abs_c12 += fabs(fx_c12[i]);
        sum_abs_both += fabs(fx_both[i]);
        sum_abs_att += fabs(fx_att[i]);
        sum_abs_resid += fabs(resid);
        sum_w1h += fx_w1h[i];
        sum_c01 += fx_c01[i];
        sum_w1v += fx_w1v[i];
        sum_w1o += fx_w1o[i];
        sum_sphere += sphere_fx[i];
        sum_bond += bond_sum;
        if (fnode)
            fprintf(fnode,
                    "%d,%.8e,%d,%.8e,%.8e,%.3f,%d,"
                    "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                    "%.8e,%.8e,%.8e,%.8e\n",
                    step, load, i, g_sx0[i], g_sy0[i], sx, lend,
                    fx_c01[i], fx_w1h[i], fx_w1v[i], fx_w1o[i], fx_c12[i],
                    fx_both[i], fx_att[i],
                    bond_sum, sphere_fx[i], resid, ux);
    }
    if (fnode) fclose(fnode);
    if (n1 > 0) ux1 /= n1;

    /* dominance among reaction buckets (not w1h source) */
    {
        struct { const char *name; double v; } cand[5];
        int k;
        cand[0].name = "C01"; cand[0].v = sum_abs_c01;
        cand[1].name = "W1_VERT"; cand[1].v = sum_abs_w1v;
        cand[2].name = "W1_OBLIQUE"; cand[2].v = sum_abs_w1o;
        cand[3].name = "OTHER_BOND"; cand[3].v = sum_abs_both;
        cand[4].name = "RESIDUAL_NONBOND"; cand[4].v = sum_abs_resid + sum_abs_att;
        for (k = 0; k < 5; ++k) {
            if (cand[k].v > best) {
                best = cand[k].v;
                dom = cand[k].name;
            }
        }
    }

    l_fbd = (n_h1 > 0 && sum_abs_w1h > 0.0 &&
             n_closure_ok * 2 >= n_h1) ? 1 : 0;

    if (g_ar5_unexpected_c12)
        mech = "AR5_UNEXPECTED_C12";
    else if (!l_fbd)
        mech = "AR5_INCONCLUSIVE";
    else if (!strcmp(dom, "C01"))
        mech = "AR5_W1H_BALANCED_BY_C01";
    else if (!strcmp(dom, "W1_VERT") || !strcmp(dom, "W1_OBLIQUE"))
        mech = "AR5_W1H_BALANCED_BY_W1_VERT_OBL";
    else if (!strcmp(dom, "OTHER_BOND") || !strcmp(dom, "RESIDUAL_NONBOND"))
        mech = "AR5_W1H_BALANCED_BY_OTHER";
    else
        mech = "AR5_INCONCLUSIVE";

    if (l_fbd && fabs(ux1 - ar4_ux1) / (fabs(ar4_ux1) + 1e-30) < 0.25)
        /* ux stuck near AR4/AR1 scale — annotate via compare file */;

    fs = fopen(out_subpath("/report/ar5_hop1_fbd_sum.csv"), "w");
    if (fs) {
        fprintf(fs, "metric,value\n");
        fprintf(fs, "step,%d\n", step);
        fprintf(fs, "n_hop1,%d\n", n_h1);
        fprintf(fs, "n_closure_ok,%d\n", n_closure_ok);
        fprintf(fs, "sum_abs_fx_w1h,%.8e\n", sum_abs_w1h);
        fprintf(fs, "sum_abs_fx_c01,%.8e\n", sum_abs_c01);
        fprintf(fs, "sum_abs_fx_w1v,%.8e\n", sum_abs_w1v);
        fprintf(fs, "sum_abs_fx_w1o,%.8e\n", sum_abs_w1o);
        fprintf(fs, "sum_abs_fx_c12,%.8e\n", sum_abs_c12);
        fprintf(fs, "sum_abs_fx_bond_other,%.8e\n", sum_abs_both);
        fprintf(fs, "sum_abs_fx_attach,%.8e\n", sum_abs_att);
        fprintf(fs, "sum_abs_fx_resid,%.8e\n", sum_abs_resid);
        fprintf(fs, "sum_fx_w1h,%.8e\n", sum_w1h);
        fprintf(fs, "sum_fx_c01,%.8e\n", sum_c01);
        fprintf(fs, "sum_fx_w1v,%.8e\n", sum_w1v);
        fprintf(fs, "sum_fx_w1o,%.8e\n", sum_w1o);
        fprintf(fs, "sum_fx_sphere,%.8e\n", sum_sphere);
        fprintf(fs, "sum_fx_bond,%.8e\n", sum_bond);
        fprintf(fs, "dominant_reaction,%s\n", dom);
        fprintf(fs, "hop1_ux_out,%.8e\n", ux1);
        fclose(fs);
    }

    fw = fopen(out_subpath("/report/ar5_w1h_vs_reaction.csv"), "w");
    if (fw) {
        fprintf(fw, "bucket,sum_abs_fx,ratio_to_w1h\n");
        fprintf(fw, "W1H,%.8e,1.0\n", sum_abs_w1h);
        fprintf(fw, "C01,%.8e,%.6f\n", sum_abs_c01,
                sum_abs_w1h > 0 ? sum_abs_c01 / sum_abs_w1h : 0.0);
        fprintf(fw, "W1_VERT,%.8e,%.6f\n", sum_abs_w1v,
                sum_abs_w1h > 0 ? sum_abs_w1v / sum_abs_w1h : 0.0);
        fprintf(fw, "W1_OBLIQUE,%.8e,%.6f\n", sum_abs_w1o,
                sum_abs_w1h > 0 ? sum_abs_w1o / sum_abs_w1h : 0.0);
        fprintf(fw, "C12,%.8e,%.6f\n", sum_abs_c12,
                sum_abs_w1h > 0 ? sum_abs_c12 / sum_abs_w1h : 0.0);
        fprintf(fw, "OTHER_BOND,%.8e,%.6f\n", sum_abs_both,
                sum_abs_w1h > 0 ? sum_abs_both / sum_abs_w1h : 0.0);
        fprintf(fw, "RESIDUAL_NONBOND,%.8e,%.6f\n",
                sum_abs_resid + sum_abs_att,
                sum_abs_w1h > 0 ? (sum_abs_resid + sum_abs_att) / sum_abs_w1h : 0.0);
        fclose(fw);
    }

    fc = fopen(out_subpath("/report/ar5_compare_ar4.csv"), "w");
    if (fc) {
        fprintf(fc, "metric,AR4,AR5\n");
        fprintf(fc, "within1_horiz,%d,%d\n", ar4_w1h, ar4_w1h);
        fprintf(fc, "hop1_ux_out,%.8e,%.8e\n", ar4_ux1, ux1);
        fprintf(fc, "band_half,%.8e,%.8e\n", BAND_HALF_AS1, g_band_half);
        fprintf(fc, "max_hop,1,%d\n", g_max_hop);
        fclose(fc);
    }

    fv = fopen(out_subpath("/report/ar5_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "step,%d\n", step);
        fprintf(fv, "load,%.8e\n", load);
        fprintf(fv, "FBD_closed,%d\n", l_fbd);
        fprintf(fv, "dominant_reaction,%s\n", dom);
        fprintf(fv, "mechanism_verdict,%s\n", mech);
        fprintf(fv, "sum_abs_fx_w1h,%.8e\n", sum_abs_w1h);
        fprintf(fv, "sum_abs_fx_c01,%.8e\n", sum_abs_c01);
        fprintf(fv, "sum_abs_fx_w1v,%.8e\n", sum_abs_w1v);
        fprintf(fv, "sum_abs_fx_w1o,%.8e\n", sum_abs_w1o);
        fprintf(fv, "sum_abs_fx_other,%.8e\n",
                sum_abs_both + sum_abs_resid + sum_abs_att);
        fprintf(fv, "hop1_ux_out,%.8e\n", ux1);
        fprintf(fv, "M2_judged,NO\n");
        fprintf(fv, "first_break_observe_only,YES\n");
        fprintf(fv, "first_break_bond,%d\n", fb_bond);
        fprintf(fv, "first_break_r_over_Rd,%.6f\n", fb_r_over_rd);
        fprintf(fv, "AR5B_run,NO\n");
        fclose(fv);
    }

    printf("[PhaseAR5] FBD n_h1=%d closure_ok=%d |abs_w1h|=%.3e "
           "|c01|=%.3e |w1v|=%.3e |w1o|=%.3e |other|=%.3e dom=%s | %s\n",
           n_h1, n_closure_ok, sum_abs_w1h, sum_abs_c01, sum_abs_w1v, sum_abs_w1o,
           sum_abs_both + sum_abs_resid + sum_abs_att, dom, mech);
    printf("[PhaseAR5] ux1=%.3e (AR4=%.3e) FBD=%s\n",
           ux1, ar4_ux1, l_fbd ? "CLOSED" : "OPEN");

    free(fx_c01); free(fx_w1h); free(fx_w1v); free(fx_w1o);
    free(fx_c12); free(fx_both); free(fx_att); free(fx_bond_tot);
}


/* ---- AR6-G0: denser pack, BAND=AG1; step0 topology scan ---- */
static void dump_ar6g0_step0(void)
{
    FILE *fp, *fr, *fv;
    int b, i, c01_h = 0, w1_h = 0, w1_v = 0, w1_o = 0;
    int c12_h = 0, c12_v = 0, c12_o = 0, n_c12;
    int n_h1 = 0, n_h2 = 0, n_free = 0;
    int hard_ok, gate_ok;
    const char *verdict;
    double n_col_est;
    int *ybin = NULL;
    char *used = NULL;

    if (!g_ar6g0 || !g_sx0 || !g_hop)
        return;

    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        n_free++;
        if (g_hop[i] == 1) n_h1++;
        if (g_hop[i] == 2) n_h2++;
    }
    for (b = 0; b < bond_num; ++b) {
        int a, c, ha, hc, hmin, hmax, cls;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
        ha = g_hop[a];
        hc = g_hop[c];
        if (ha < 0 || hc < 0) continue;
        hmin = (ha < hc) ? ha : hc;
        hmax = (ha > hc) ? ha : hc;
        cls = bond_ang_class(a, c, NULL);
        if (hmin == 0 && hmax == 1 && cls == 0) c01_h++;
        if (hmin == 1 && hmax == 1) {
            if (cls == 0) w1_h++;
            else if (cls == 1) w1_v++;
            else w1_o++;
        }
        if (hmin == 1 && hmax == 2) {
            if (cls == 0) c12_h++;
            else if (cls == 1) c12_v++;
            else c12_o++;
        }
    }
    n_c12 = c12_h + c12_v + c12_o;
    n_col_est = floor(2.0 * g_band_half / g_pack_sp) + 1.0;

    hard_ok = (g_pack_overlap_pairs == 0 && g_pack_min_lambda >= 1.0 - 1.0e-9) ? 1 : 0;
    gate_ok = (c01_h > 0 && w1_h > 0 && g_max_hop >= 2 && n_c12 > 0 && hard_ok) ? 1 : 0;

    if (!hard_ok)
        verdict = "AR6G0_OVERLAP_OR_LAMBDA_FAIL";
    else if (gate_ok)
        verdict = "AR6G0_PASS_CANDIDATE";
    else if (c01_h <= 0)
        verdict = "AR6G0_ENTRY_FAIL";
    else if (w1_h > 0 && g_max_hop < 2)
        verdict = "AR6G0_FLAT_LIKE_AS1";
    else if (g_max_hop >= 2 && n_c12 > 0 && w1_h == 0)
        verdict = "AR6G0_DEPTH_ONLY";
    else
        verdict = "AR6G0_INCONCLUSIVE";

    fp = fopen(out_subpath("/report/ar6g0_topo.csv"), "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "tag,%c\n", g_ar6g0_tag);
        fprintf(fp, "pack_sp,%.8e\n", g_pack_sp);
        fprintf(fp, "pack_R,%.8e\n", g_pack_R);
        fprintf(fp, "band_half,%.8e\n", g_band_half);
        fprintf(fp, "iface_half,%.8e\n", g_iface_half);
        fprintf(fp, "n_col_est,%.0f\n", n_col_est);
        fprintf(fp, "n_free,%d\n", n_free);
        fprintf(fp, "max_hop,%d\n", g_max_hop);
        fprintf(fp, "n_hop1,%d\n", n_h1);
        fprintf(fp, "n_hop2,%d\n", n_h2);
        fprintf(fp, "C01_H,%d\n", c01_h);
        fprintf(fp, "within1_H,%d\n", w1_h);
        fprintf(fp, "within1_V,%d\n", w1_v);
        fprintf(fp, "within1_O,%d\n", w1_o);
        fprintf(fp, "C12_H,%d\n", c12_h);
        fprintf(fp, "C12_V,%d\n", c12_v);
        fprintf(fp, "C12_O,%d\n", c12_o);
        fprintf(fp, "n_cross_1_2,%d\n", n_c12);
        fprintf(fp, "overlap_pairs,%d\n", g_pack_overlap_pairs);
        fprintf(fp, "min_lambda,%.16e\n", g_pack_min_lambda);
        fprintf(fp, "hard_ok,%d\n", hard_ok);
        fprintf(fp, "gate_ok,%d\n", gate_ok);
        fclose(fp);
    }

    /* sample a few rows hop sequences */
    ybin = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    used = (char *)calloc((size_t)sphere_num, 1);
    fr = fopen(out_subpath("/report/ar6g0_row_sample.csv"), "w");
    if (fr)
        fprintf(fr, "ybin,y_mean,n,slot,id,x,hop,is_attach,dx_prev_over_sp\n");
    if (ybin && used && fr) {
        int n_rows_out = 0;
        for (i = 0; i < sphere_num; ++i) {
            if (sphere_motion_mode[i] != MOTION_FREE) continue;
            ybin[i] = (int)floor(g_sy0[i] / g_pack_sp + 0.5);
        }
        for (i = 0; i < sphere_num && n_rows_out < 8; ++i) {
            int seed = i, yb, nr = 0, j, row[256];
            double ysum = 0.0;
            if (sphere_motion_mode[i] != MOTION_FREE || used[i]) continue;
            yb = ybin[i];
            for (j = 0; j < sphere_num; ++j) {
                if (sphere_motion_mode[j] != MOTION_FREE) continue;
                if (ybin[j] != yb) continue;
                if (nr < 256) row[nr++] = j;
                used[j] = 1;
                ysum += g_sy0[j];
            }
            if (nr < 2) continue;
            /* sort by x */
            for (j = 0; j < nr; ++j) {
                int k;
                for (k = j + 1; k < nr; ++k) {
                    if (g_sx0[row[k]] < g_sx0[row[j]]) {
                        int tmp = row[j];
                        row[j] = row[k];
                        row[k] = tmp;
                    }
                }
            }
            for (j = 0; j < nr; ++j) {
                int id = row[j];
                double dxp = 0.0;
                if (j > 0)
                    dxp = (g_sx0[id] - g_sx0[row[j - 1]]) / g_pack_sp;
                fprintf(fr, "%d,%.8e,%d,%d,%d,%.8e,%d,%d,%.6f\n",
                        yb, ysum / (double)nr, nr, j, id, g_sx0[id],
                        g_hop[id],
                        (g_is_attach && g_is_attach[id]) ? 1 : 0, dxp);
            }
            n_rows_out++;
        }
    }
    if (fr) fclose(fr);
    free(ybin);
    free(used);

    fv = fopen(out_subpath("/report/ar6g0_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "tag,%c\n", g_ar6g0_tag);
        fprintf(fv, "mechanism_verdict,%s\n", verdict);
        fprintf(fv, "C01_H,%d\n", c01_h);
        fprintf(fv, "within1_H,%d\n", w1_h);
        fprintf(fv, "max_hop,%d\n", g_max_hop);
        fprintf(fv, "n_cross_1_2,%d\n", n_c12);
        fprintf(fv, "overlap_pairs,%d\n", g_pack_overlap_pairs);
        fprintf(fv, "min_lambda,%.16e\n", g_pack_min_lambda);
        fprintf(fv, "gate_ok,%d\n", gate_ok);
        fprintf(fv, "M2_judged,NO\n");
        fprintf(fv, "load_run,NO\n");
        fprintf(fv, "note,BAND_AG1_absolute_pack_sp_only\n");
        fclose(fv);
    }

    printf("[PhaseAR6G0] %c pack_sp=%.4g n_col_est=%.0f max_hop=%d "
           "C01H=%d w1H=%d C12=%d ov=%d min_lam=%.4f | %s\n",
           g_ar6g0_tag, g_pack_sp, n_col_est, g_max_hop, c01_h, w1_h, n_c12,
           g_pack_overlap_pairs, g_pack_min_lambda, verdict);
}


/* ---- AR6-M: G0-A geometry force-transfer (not M2) ---- */
static void dump_ar6m_topo_step0(void)
{
    FILE *fp;
    int b, c01_h = 0, w1_h = 0, c12 = 0;

    if (!g_ar6m || !g_sx0 || !g_hop)
        return;
    for (b = 0; b < bond_num; ++b) {
        int a, c, ha, hc, hmin, hmax, cls;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0) continue;
        ha = g_hop[a];
        hc = g_hop[c];
        if (ha < 0 || hc < 0) continue;
        hmin = (ha < hc) ? ha : hc;
        hmax = (ha > hc) ? ha : hc;
        cls = bond_ang_class(a, c, NULL);
        if (hmin == 0 && hmax == 1 && cls == 0) c01_h++;
        if (hmin == 1 && hmax == 1 && cls == 0) w1_h++;
        if (hmin == 1 && hmax == 2) c12++;
    }
    fp = fopen(out_subpath("/report/ar6m_topo.csv"), "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "baseline,AR6G0A\n");
        fprintf(fp, "pack_sp,%.8e\n", g_pack_sp);
        fprintf(fp, "band_half,%.8e\n", g_band_half);
        fprintf(fp, "max_hop,%d\n", g_max_hop);
        fprintf(fp, "C01_H,%d\n", c01_h);
        fprintf(fp, "within1_H,%d\n", w1_h);
        fprintf(fp, "n_cross_1_2,%d\n", c12);
        fprintf(fp, "note,G0A_geom_AR1_keep_load_on\n");
        fclose(fp);
    }
    printf("[PhaseAR6M] step0 C01H=%d w1H=%d C12=%d max_hop=%d pack_sp=%.4g\n",
           c01_h, w1_h, c12, g_max_hop, g_pack_sp);
}

static void dump_ar6m_fb_verdict(int step, double load, int fb_bond,
                                double fb_r_over_rd)
{
    FILE *fm, *fc, *fl, *fv;
    int b, i, h;
    int n_c01h = 0, n_c01h_ten = 0, n_c01h_comp = 0;
    double sum_c01h_fn = 0, sum_c01h_dun = 0;
    int n_w1h = 0, n_w1h_ten = 0, n_w1h_comp = 0;
    double sum_w1h_fn = 0;
    /* hop-cross horiz: hop k -> k+1 */
    int nh_cross[HOP_MAX_TRACK];
    int nh_cross_ten[HOP_MAX_TRACK];
    double sum_cross_fn[HOP_MAX_TRACK];
    double ux_hop[HOP_MAX_TRACK];
    double n_hopu[HOP_MAX_TRACK];
    double uxc = 0, nc = 0;
    double cos_lim = cos(HORIZ_ANG_DEG * PI_CONST / 180.0);
    int n_ch = 0, n_ch_ten = 0;
    double max_fn_ch = 0, sum_fn_ch = 0;
    /* AR1 FB baselines */
    const double ar1_ux1 = 1.47304450e-08;
    const double ar1_ux2 = 3.10468711e-10;
    const double ar1_uxc = 1.35342162e-15;
    const double ar1_cmax = 9.02923569e-08;
    const double ar1_mean_c01h_fn = 2.24418656e+01; /* loading-end mean from AR1 */
    int l1 = 0, l2 = 0, l3 = 0;
    int chain_ok = 0, n_layers = 0;
    const char *mech;

    if (!g_ar6m || !g_sx0 || !g_hop)
        return;

    for (h = 0; h < HOP_MAX_TRACK; ++h) {
        nh_cross[h] = nh_cross_ten[h] = 0;
        sum_cross_fn[h] = 0.0;
        ux_hop[h] = 0.0;
        n_hopu[h] = 0.0;
    }

    fm = fopen(out_subpath("/report/ar6m_c01_mech.csv"), "w");
    if (fm)
        fprintf(fm, "step,load,bond,du_n,fn,mode\n");

    for (b = 0; b < bond_num; ++b) {
        int a, c, ha, hc, hmin, hmax, cls, att, h1;
        double xa0, ya0, xh0, yh0, L0, nx, ny, nn, du_n, fn;
        double ux_a, uy_a, ux_h, uy_h;
        const char *mode;
        if (bond_active[b] != BOND_ACTIVE && bond_break_step[b] != step)
            continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
        ha = g_hop[a];
        hc = g_hop[c];
        if (ha < 0 || hc < 0) continue;
        hmin = (ha < hc) ? ha : hc;
        hmax = (ha > hc) ? ha : hc;
        cls = at_edge_class_xy(g_sx0[a], g_sy0[a], g_sx0[c], g_sy0[c], NULL);
        fn = bond_fn[b];

        if (hmin == 0 && hmax == 1 && cls == 0) {
            att = (ha == 0) ? a : c;
            h1 = (ha == 1) ? a : c;
            xa0 = g_sx0[att];
            ya0 = g_sy0[att];
            xh0 = g_sx0[h1];
            yh0 = g_sy0[h1];
            L0 = bond_L0[b];
            if (L0 < 1e-18) continue;
            nx = (xh0 - xa0) / L0;
            ny = (yh0 - ya0) / L0;
            nn = sqrt(nx * nx + ny * ny);
            if (nn > 1e-12) { nx /= nn; ny /= nn; }
            ux_a = sphere_x[att] - xa0;
            uy_a = sphere_y[att] - ya0;
            ux_h = sphere_x[h1] - xh0;
            uy_h = sphere_y[h1] - yh0;
            du_n = (ux_h - ux_a) * nx + (uy_h - uy_a) * ny;
            mode = (fn > 1e-12) ? "tension" : ((fn < -1e-12) ? "compression" : "zero");
            n_c01h++;
            sum_c01h_fn += fn;
            sum_c01h_dun += du_n;
            if (fn > 1e-12) n_c01h_ten++;
            else if (fn < -1e-12) n_c01h_comp++;
            if (fm)
                fprintf(fm, "%d,%.8e,%d,%.8e,%.8e,%s\n",
                        step, load, b, du_n, fn, mode);
        }
        if (hmin == 1 && hmax == 1 && cls == 0) {
            n_w1h++;
            sum_w1h_fn += fn;
            if (fn > 1e-12) n_w1h_ten++;
            else if (fn < -1e-12) n_w1h_comp++;
        }
        if (hmax == hmin + 1 && hmin >= 1 && hmin < HOP_MAX_TRACK - 1 &&
            cls == 0) {
            nh_cross[hmin]++;
            sum_cross_fn[hmin] += fn;
            if (fn > 1e-12) nh_cross_ten[hmin]++;
        }
    }
    if (fm) fclose(fm);

    for (i = 0; i < sphere_num; ++i) {
        double sx, r0;
        int hh;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        hh = g_hop[i];
        if (hh >= 0 && hh < HOP_MAX_TRACK) {
            sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
            if (fabs(g_sx0[i]) < 1e-15) sx = 1.0;
            ux_hop[hh] += (sphere_x[i] - g_sx0[i]) * sx;
            n_hopu[hh] += 1.0;
        }
        r0 = sqrt(g_sx0[i] * g_sx0[i] + g_sy0[i] * g_sy0[i]);
        if (r0 < 0.015 && fabs(g_sx0[i]) < 0.0075) {
            sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
            if (fabs(g_sx0[i]) < 1e-15) sx = 1.0;
            uxc += (sphere_x[i] - g_sx0[i]) * sx;
            nc += 1.0;
        }
    }
    for (h = 0; h < HOP_MAX_TRACK; ++h)
        if (n_hopu[h] > 0) ux_hop[h] /= n_hopu[h];
    if (nc > 0) uxc /= nc;

    for (b = 0; b < bond_num; ++b) {
        int a, c;
        double dx0, dy0, L0g, absn, fn, r0a, r0c;
        if (bond_active[b] != BOND_ACTIVE && bond_break_step[b] != step)
            continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0) continue;
        dx0 = g_sx0[c] - g_sx0[a];
        dy0 = g_sy0[c] - g_sy0[a];
        L0g = sqrt(dx0 * dx0 + dy0 * dy0);
        if (L0g < 1e-30) continue;
        absn = fabs(dx0 / L0g);
        if (absn < cos_lim) continue;
        r0a = sqrt(g_sx0[a] * g_sx0[a] + g_sy0[a] * g_sy0[a]);
        r0c = sqrt(g_sx0[c] * g_sx0[c] + g_sy0[c] * g_sy0[c]);
        if (r0a >= CENTER_R_FRAC * RD_META && r0c >= CENTER_R_FRAC * RD_META)
            continue;
        fn = bond_fn[b];
        n_ch++;
        sum_fn_ch += fn;
        if (fn > 1e-12) n_ch_ten++;
        if (fn > max_fn_ch) max_fn_ch = fn;
    }

    /* L1: C01-H natural tension (count + mean fn > 0) */
    l1 = (n_c01h > 0 && n_c01h_ten > 0 &&
          (n_c01h_ten >= n_c01h_comp ||
           (n_c01h > 0 && sum_c01h_fn / n_c01h > 0.0))) ? 1 : 0;

    /* L2: multi-hop ux decay + at least one deeper horiz cross in tension */
    n_layers = 0;
    for (h = 1; h <= g_max_hop && h < HOP_MAX_TRACK; ++h)
        if (n_hopu[h] > 0) n_layers++;
    chain_ok = 0;
    if (n_hopu[1] > 0 && n_hopu[2] > 0) {
        if (ux_hop[1] > ar1_ux1 * 1.5 && ux_hop[1] > 0.0 &&
            ux_hop[2] > ar1_ux2 * 1.5)
            chain_ok = 1;
        if (ux_hop[1] > ux_hop[2] && ux_hop[2] > uxc &&
            ux_hop[1] > ar1_ux1)
            chain_ok = 1;
    }
    {
        int any_deep_ten = 0;
        for (h = 1; h < HOP_MAX_TRACK - 1; ++h)
            if (nh_cross_ten[h] > 0) any_deep_ten = 1;
        if (n_w1h_ten > 0 && any_deep_ten && n_layers >= 2)
            chain_ok = 1;
        l2 = (l1 && chain_ok) ? 1 : 0;
        /* also allow: ux1 clearly up and hop2 responds */
        if (l1 && ux_hop[1] > ar1_ux1 * 2.0 && ux_hop[2] > ar1_ux2 * 2.0)
            l2 = 1;
    }

    /* L3: center response vs AR1 */
    l3 = 0;
    if ((uxc > ar1_uxc * 100.0 && uxc > 1e-13) ||
        (n_ch_ten > 0 && max_fn_ch > ar1_cmax * 100.0 && max_fn_ch > 0.1))
        l3 = 1;
    if (l2 && uxc > ar1_uxc * 10.0 && max_fn_ch > ar1_cmax * 10.0)
        l3 = 1;

    if (!l1)
        mech = "AR6M_ENTRY_FAIL";
    else if (l1 && l2 && l3)
        mech = "AR6M_TRANSFER_ESTABLISHED";
    else if (l1 && l2 && !l3)
        mech = "AR6M_CHAIN_OK_CENTER_WEAK";
    else if (l1 && !l2)
        mech = "AR6M_ENTRY_OK_NO_INTERNAL_CHAIN";
    else
        mech = "AR6M_INCONCLUSIVE";

    fc = fopen(out_subpath("/report/ar6m_chain.csv"), "w");
    if (fc) {
        fprintf(fc, "metric,value\n");
        fprintf(fc, "step,%d\n", step);
        fprintf(fc, "max_hop,%d\n", g_max_hop);
        for (h = 0; h <= g_max_hop && h < HOP_MAX_TRACK; ++h) {
            fprintf(fc, "ux_hop%d,%.8e\n", h, ux_hop[h]);
            fprintf(fc, "n_hop%d,%.0f\n", h, n_hopu[h]);
        }
        fprintf(fc, "center_ux_out,%.8e\n", uxc);
        fprintf(fc, "ar1_hop1_ux,%.8e\n", ar1_ux1);
        fprintf(fc, "ar1_hop2_ux,%.8e\n", ar1_ux2);
        fprintf(fc, "ar1_center_ux,%.8e\n", ar1_uxc);
        for (h = 1; h < HOP_MAX_TRACK - 1; ++h) {
            if (nh_cross[h] == 0 && nh_cross_ten[h] == 0) continue;
            fprintf(fc, "cross_%d_%d_H_n,%d\n", h, h + 1, nh_cross[h]);
            fprintf(fc, "cross_%d_%d_H_ten,%d\n", h, h + 1, nh_cross_ten[h]);
            fprintf(fc, "cross_%d_%d_H_mean_fn,%.8e\n", h, h + 1,
                    nh_cross[h] ? sum_cross_fn[h] / nh_cross[h] : 0.0);
        }
        fprintf(fc, "within1_H_n,%d\n", n_w1h);
        fprintf(fc, "within1_H_ten,%d\n", n_w1h_ten);
        fprintf(fc, "within1_H_mean_fn,%.8e\n",
                n_w1h ? sum_w1h_fn / n_w1h : 0.0);
        fprintf(fc, "center_horiz_n,%d\n", n_ch);
        fprintf(fc, "center_horiz_n_ten,%d\n", n_ch_ten);
        fprintf(fc, "center_horiz_max_fn,%.8e\n", max_fn_ch);
        fprintf(fc, "center_horiz_mean_fn,%.8e\n",
                n_ch ? sum_fn_ch / n_ch : 0.0);
        fprintf(fc, "L2_pass,%d\n", l2);
        fprintf(fc, "L3_pass,%d\n", l3);
        fclose(fc);
    }

    fl = fopen(out_subpath("/report/ar6m_c01_norm.csv"), "w");
    if (fl) {
        fprintf(fl, "metric,AR1,AR6M\n");
        fprintf(fl, "n_c01_horiz,60,%d\n", n_c01h);
        fprintf(fl, "n_c01_horiz_ten,44,%d\n", n_c01h_ten);
        fprintf(fl, "n_c01_horiz_comp,12,%d\n", n_c01h_comp);
        fprintf(fl, "mean_c01_horiz_fn,%.8e,%.8e\n", ar1_mean_c01h_fn,
                n_c01h ? sum_c01h_fn / n_c01h : 0.0);
        fprintf(fl, "mean_c01_horiz_du_n,1.04288659e-07,%.8e\n",
                n_c01h ? sum_c01h_dun / n_c01h : 0.0);
        fprintf(fl, "sum_c01_horiz_fn,%.8e,%.8e\n",
                ar1_mean_c01h_fn * 60.0,
                sum_c01h_fn);
        fprintf(fl, "note,compare_mean_fn_not_raw_sum\n");
        fclose(fl);
    }

    fv = fopen(out_subpath("/report/ar6m_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "step,%d\n", step);
        fprintf(fv, "load,%.8e\n", load);
        fprintf(fv, "pack_sp,%.8e\n", g_pack_sp);
        fprintf(fv, "L1_pass,%d\n", l1);
        fprintf(fv, "L2_pass,%d\n", l2);
        fprintf(fv, "L3_pass,%d\n", l3);
        fprintf(fv, "mechanism_verdict,%s\n", mech);
        fprintf(fv, "C01_H_n,%d\n", n_c01h);
        fprintf(fv, "C01_H_ten,%d\n", n_c01h_ten);
        fprintf(fv, "C01_H_comp,%d\n", n_c01h_comp);
        fprintf(fv, "C01_H_mean_fn,%.8e\n",
                n_c01h ? sum_c01h_fn / n_c01h : 0.0);
        fprintf(fv, "hop1_ux,%.8e\n", ux_hop[1]);
        fprintf(fv, "hop2_ux,%.8e\n", ux_hop[2]);
        fprintf(fv, "center_ux,%.8e\n", uxc);
        fprintf(fv, "center_horiz_max_fn,%.8e\n", max_fn_ch);
        fprintf(fv, "M2_judged,NO\n");
        fprintf(fv, "first_break_observe_only,YES\n");
        fprintf(fv, "first_break_bond,%d\n", fb_bond);
        fprintf(fv, "first_break_r_over_Rd,%.6f\n", fb_r_over_rd);
        fclose(fv);
    }

    printf("[PhaseAR6M] L1 C01H n=%d ten/comp=%d/%d mean_fn=%.3e L1=%s\n",
           n_c01h, n_c01h_ten, n_c01h_comp,
           n_c01h ? sum_c01h_fn / n_c01h : 0.0, l1 ? "PASS" : "FAIL");
    printf("[PhaseAR6M] L2 ux1/2/c=%.3e/%.3e/%.3e w1H_ten=%d L2=%s\n",
           ux_hop[1], ux_hop[2], uxc, n_w1h_ten, l2 ? "PASS" : "FAIL");
    printf("[PhaseAR6M] L3 cmax_fn=%.3e c_ten=%d L3=%s | %s\n",
           max_fn_ch, n_ch_ten, l3 ? "PASS" : "FAIL", mech);
}


/* ---- AR7: AR6M layer force–displacement closure (diag only) ---- */
static void dump_ar7_topo_step0(void)
{
    FILE *fp;
    int b, c01_h = 0, w1_h = 0, c12 = 0;
    int gate;

    if (!g_ar7 || !g_sx0 || !g_hop)
        return;
    for (b = 0; b < bond_num; ++b) {
        int a, c, ha, hc, hmin, hmax, cls;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0) continue;
        ha = g_hop[a];
        hc = g_hop[c];
        if (ha < 0 || hc < 0) continue;
        hmin = (ha < hc) ? ha : hc;
        hmax = (ha > hc) ? ha : hc;
        cls = bond_ang_class(a, c, NULL);
        if (hmin == 0 && hmax == 1 && cls == 0) c01_h++;
        if (hmin == 1 && hmax == 1 && cls == 0) w1_h++;
        if (hmin == 1 && hmax == 2) c12++;
    }
    gate = (c01_h > 0 && w1_h > 0 && g_max_hop >= 2 && c12 > 0 &&
            fabs(g_pack_sp - 0.5 * SPACING) < 1e-15 &&
            fabs(g_band_half - BAND_HALF) < 1e-15) ? 1 : 0;
    fp = fopen(out_subpath("/report/ar7_topo.csv"), "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "pack_sp,%.8e\n", g_pack_sp);
        fprintf(fp, "band_half,%.8e\n", g_band_half);
        fprintf(fp, "max_hop,%d\n", g_max_hop);
        fprintf(fp, "C01_H,%d\n", c01_h);
        fprintf(fp, "within1_H,%d\n", w1_h);
        fprintf(fp, "n_cross_1_2,%d\n", c12);
        fprintf(fp, "G0A_regress_ok,%d\n", gate);
        fprintf(fp, "note,AR6M_clone_diag\n");
        fclose(fp);
    }
    printf("[PhaseAR7] step0 C01H=%d w1H=%d C12=%d max_hop=%d G0A_ok=%d\n",
           c01_h, w1_h, c12, g_max_hop, gate);
}

static void dump_ar7_fb_diag(int step, double load, int fb_bond, double fb_r_over_rd)
{
    FILE *fs, *ff, *fu, *fc, *fv, *fsc;
    double sum_fx_c01[HOP_MAX_TRACK];
    double sum_fx_wh[HOP_MAX_TRACK];
    double sum_fx_cross_in[HOP_MAX_TRACK];
    double sum_fx_cross_out[HOP_MAX_TRACK];
    double sum_fx_obl[HOP_MAX_TRACK];
    double sum_fx_other[HOP_MAX_TRACK];
    double sum_abs_wh[HOP_MAX_TRACK];
    double sum_abs_c01[HOP_MAX_TRACK];
    double sum_fn_c01[HOP_MAX_TRACK], sum_fn_wh[HOP_MAX_TRACK];
    double sum_fn_cross[HOP_MAX_TRACK];
    int n_c01[HOP_MAX_TRACK], n_wh[HOP_MAX_TRACK], n_cross[HOP_MAX_TRACK];
    double sum_sph_fx[HOP_MAX_TRACK];
    double ux[HOP_MAX_TRACK], uy[HOP_MAX_TRACK], umag[HOP_MAX_TRACK], nu[HOP_MAX_TRACK];
    double uxc = 0, uyc = 0, umc = 0, nc = 0;
    int i, b, h, drop_layer = -1;
    double worst_eta = 1.0e300;
    const double ar6m_ux1 = 3.32396901e-09;
    const double ar6m_ux2 = 5.10021605e-11;
    const double ar1_ux1 = 1.47304450e-08;
    const char *mech;
    int geom_ok = 1;
    int self_lock = 0;

    if (!g_ar7 || !g_sx0 || !g_hop)
        return;

    for (h = 0; h < HOP_MAX_TRACK; ++h) {
        sum_fx_c01[h] = sum_fx_wh[h] = 0.0;
        sum_fx_cross_in[h] = sum_fx_cross_out[h] = 0.0;
        sum_fx_obl[h] = sum_fx_other[h] = 0.0;
        sum_abs_wh[h] = sum_abs_c01[h] = 0.0;
        sum_fn_c01[h] = sum_fn_wh[h] = sum_fn_cross[h] = 0.0;
        n_c01[h] = n_wh[h] = n_cross[h] = 0;
        sum_sph_fx[h] = 0.0;
        ux[h] = uy[h] = umag[h] = nu[h] = 0.0;
    }

    for (i = 0; i < sphere_num; ++i) {
        int hh;
        double sx, dx, dy, du;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        hh = g_hop[i];
        if (hh < 0 || hh >= HOP_MAX_TRACK) continue;
        sum_sph_fx[hh] += sphere_fx[i];
        sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
        if (fabs(g_sx0[i]) < 1e-15) sx = 1.0;
        dx = sphere_x[i] - g_sx0[i];
        dy = sphere_y[i] - g_sy0[i];
        du = sqrt(dx * dx + dy * dy);
        ux[hh] += dx * sx;
        uy[hh] += dy;
        umag[hh] += du;
        nu[hh] += 1.0;
        {
            double r0 = sqrt(g_sx0[i] * g_sx0[i] + g_sy0[i] * g_sy0[i]);
            if (r0 < 0.015 && fabs(g_sx0[i]) < 0.0075) {
                uxc += dx * sx;
                uyc += dy;
                umc += du;
                nc += 1.0;
            }
        }
    }
    for (h = 0; h < HOP_MAX_TRACK; ++h) {
        if (nu[h] > 0) {
            ux[h] /= nu[h];
            uy[h] /= nu[h];
            umag[h] /= nu[h];
        }
    }
    if (nc > 0) {
        uxc /= nc;
        uyc /= nc;
        umc /= nc;
    }

    for (b = 0; b < bond_num; ++b) {
        int a, c, ha, hc, hmin, hmax, cls;
        double dx, dy, dz, L, nx, fn, fxa, fxc;
        if (bond_active[b] != BOND_ACTIVE && bond_break_step[b] != step)
            continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
        ha = g_hop[a];
        hc = g_hop[c];
        if (ha < 0 || hc < 0) continue;
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        if (L < 1e-30) continue;
        nx = dx / L;
        fn = bond_fn[b];
        fxa = -fn * nx;
        fxc = fn * nx;
        hmin = (ha < hc) ? ha : hc;
        hmax = (ha > hc) ? ha : hc;
        cls = at_edge_class_xy(g_sx0[a], g_sy0[a], g_sx0[c], g_sy0[c], NULL);

        if (hmin == 0 && hmax == 1 && cls == 0) {
            /* C01: credit hop1 endpoint */
            if (ha == 1) {
                sum_fx_c01[1] += fxa;
                sum_abs_c01[1] += fabs(fxa);
                sum_fn_c01[1] += fn;
                n_c01[1]++;
            }
            if (hc == 1) {
                sum_fx_c01[1] += fxc;
                sum_abs_c01[1] += fabs(fxc);
                sum_fn_c01[1] += fn;
                n_c01[1]++;
            }
            continue;
        }
        if (hmin == hmax && hmin >= 1 && hmin < HOP_MAX_TRACK) {
            if (cls == 0) {
                sum_fx_wh[hmin] += fxa + fxc; /* ~0 signed */
                sum_abs_wh[hmin] += fabs(fxa) + fabs(fxc);
                sum_fn_wh[hmin] += fn;
                n_wh[hmin]++;
            } else {
                sum_fx_obl[hmin] += fxa + fxc;
            }
            continue;
        }
        if (hmax == hmin + 1 && hmin >= 0 && hmax < HOP_MAX_TRACK) {
            if (cls == 0) {
                /* lower hop gets out, higher gets in */
                if (ha == hmin) {
                    sum_fx_cross_out[hmin] += fxa;
                    sum_fx_cross_in[hmax] += fxc;
                } else {
                    sum_fx_cross_out[hmin] += fxc;
                    sum_fx_cross_in[hmax] += fxa;
                }
                sum_fn_cross[hmin] += fn;
                n_cross[hmin]++;
            } else {
                if (ha >= 0 && ha < HOP_MAX_TRACK)
                    sum_fx_obl[ha] += fxa;
                if (hc >= 0 && hc < HOP_MAX_TRACK)
                    sum_fx_obl[hc] += fxc;
            }
            continue;
        }
        if (ha >= 1 && ha < HOP_MAX_TRACK)
            sum_fx_other[ha] += fxa;
        if (hc >= 1 && hc < HOP_MAX_TRACK)
            sum_fx_other[hc] += fxc;
    }

    /* decay + drop layer */
    for (h = 0; h < g_max_hop && h + 1 < HOP_MAX_TRACK; ++h) {
        double eta;
        if (!(nu[h] > 0 && nu[h + 1] > 0)) continue;
        if (fabs(ux[h]) < 1e-30) continue;
        eta = ux[h + 1] / ux[h];
        if (eta < worst_eta) {
            worst_eta = eta;
            drop_layer = h;
        }
    }

    /* self-lock heuristic: for hop1, |C01 Fx| large and |wh| large vs sph motion */
    if (nu[1] > 0 && sum_abs_c01[1] > 0.0 &&
        sum_abs_wh[1] > 0.5 * sum_abs_c01[1] &&
        fabs(ux[1]) < 0.5 * ar1_ux1)
        self_lock = 1;
    for (h = 2; h <= g_max_hop && h < HOP_MAX_TRACK; ++h) {
        if (nu[h] > 0 && n_cross[h - 1] > 0 &&
            sum_abs_wh[h] > 0.5 * (fabs(sum_fx_cross_in[h]) + 1e-30) &&
            fabs(ux[h]) < fabs(ux[1]) * 0.05)
            self_lock = 1;
    }

    if (fabs(g_pack_sp - 0.5 * SPACING) > 1e-15)
        geom_ok = 0;

    if (!geom_ok)
        mech = "AR7_GEOM_REGRESS";
    else if (drop_layer == 0)
        mech = "AR7_DROP_AT_C01";
    else if (drop_layer > 0)
        mech = "AR7_DROP_AT_LAYER_k";
    else if (self_lock)
        mech = "AR7_LAYER_SELF_LOCK";
    else if (fabs(ux[1] - ar6m_ux1) / (fabs(ar6m_ux1) + 1e-30) < 0.3)
        mech = "AR7_UX_MATCH_AR6M_FORCE_MAPPED";
    else
        mech = "AR7_INCONCLUSIVE";
    /* refine: if drop at 0.. and also self_lock, prefer drop label; append via note */
    if (drop_layer == 0)
        mech = "AR7_DROP_AT_C01";
    else if (drop_layer >= 1) {
        /* keep DROP_AT_LAYER_k; k stored separately */
        mech = "AR7_DROP_AT_LAYER_k";
    } else if (self_lock)
        mech = "AR7_LAYER_SELF_LOCK";

    fs = fopen(out_subpath("/report/ar7_layer_fx_sum.csv"), "w");
    if (fs) {
        fprintf(fs,
                "hop,n,sum_Fx_sphere,sum_Fx_c01,sum_abs_Fx_c01,n_c01,mean_fn_c01,"
                "sum_Fx_withinH_signed,sum_abs_Fx_withinH,n_withinH,mean_fn_withinH,"
                "sum_Fx_cross_in,sum_Fx_cross_out,n_cross_from,mean_fn_cross_from,"
                "sum_Fx_obl,sum_Fx_other,sum_Fx_classified,Fx_resid\n");
        for (h = 0; h <= g_max_hop && h < HOP_MAX_TRACK; ++h) {
            double clas, resid;
            if (nu[h] <= 0 && h > 0) continue;
            clas = sum_fx_c01[h] + sum_fx_wh[h] + sum_fx_cross_in[h] +
                   sum_fx_cross_out[h] + sum_fx_obl[h] + sum_fx_other[h];
            /* within signed ~0; cross_in/out are for this hop's endpoints */
            resid = sum_sph_fx[h] - (sum_fx_c01[h] + sum_fx_cross_in[h] +
                    sum_fx_cross_out[h] + sum_fx_obl[h] + sum_fx_other[h]);
            /* withinH action-reaction cancels in sphere_fx already paired */
            fprintf(fs,
                    "%d,%.0f,%.8e,%.8e,%.8e,%d,%.8e,"
                    "%.8e,%.8e,%d,%.8e,"
                    "%.8e,%.8e,%d,%.8e,"
                    "%.8e,%.8e,%.8e,%.8e\n",
                    h, nu[h], sum_sph_fx[h],
                    sum_fx_c01[h], sum_abs_c01[h], n_c01[h],
                    n_c01[h] ? sum_fn_c01[h] / n_c01[h] : 0.0,
                    sum_fx_wh[h], sum_abs_wh[h], n_wh[h],
                    n_wh[h] ? sum_fn_wh[h] / n_wh[h] : 0.0,
                    sum_fx_cross_in[h], sum_fx_cross_out[h], n_cross[h],
                    n_cross[h] ? sum_fn_cross[h] / n_cross[h] : 0.0,
                    sum_fx_obl[h], sum_fx_other[h], clas, resid);
        }
        fclose(fs);
    }

    ff = fopen(out_subpath("/report/ar7_layer_fbd.csv"), "w");
    if (ff) {
        fprintf(ff,
                "hop,Fx_in,Fx_within_abs,Fx_out,Fx_c01,Fx_resid,ux_out,"
                "ratio_within_to_in,flag_self_lockish\n");
        for (h = 1; h <= g_max_hop && h < HOP_MAX_TRACK; ++h) {
            double fin, fout, ratio;
            int lockish;
            if (nu[h] <= 0) continue;
            fin = (h == 1) ? sum_fx_c01[1] : sum_fx_cross_in[h];
            fout = sum_fx_cross_out[h];
            ratio = (fabs(fin) > 1e-30) ? sum_abs_wh[h] / fabs(fin) : 0.0;
            lockish = (ratio > 0.5 && fabs(ux[h]) < fabs(ux[1]) * 0.2 + 1e-30) ? 1 : 0;
            fprintf(ff, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.6f,%d\n",
                    h, fin, sum_abs_wh[h], fout, sum_fx_c01[h],
                    sum_sph_fx[h] - fin - fout - sum_fx_obl[h] - sum_fx_other[h],
                    ux[h], ratio, lockish);
        }
        fclose(ff);
    }

    fu = fopen(out_subpath("/report/ar7_ux_decay.csv"), "w");
    if (fu) {
        fprintf(fu, "layer,n,ux_out,uy_mean,u_mag_mean,eta_to_next\n");
        for (h = 0; h <= g_max_hop && h < HOP_MAX_TRACK; ++h) {
            double eta = 0.0;
            if (nu[h] <= 0) continue;
            if (h < g_max_hop && nu[h + 1] > 0 && fabs(ux[h]) > 1e-30)
                eta = ux[h + 1] / ux[h];
            fprintf(fu, "hop%d,%.0f,%.8e,%.8e,%.8e,%.8e\n",
                    h, nu[h], ux[h], uy[h], umag[h], eta);
        }
        fprintf(fu, "center,%.0f,%.8e,%.8e,%.8e,0\n", nc, uxc, uyc, umc);
        fprintf(fu, "drop_layer,%d\n", drop_layer);
        fprintf(fu, "worst_eta,%.8e\n", (worst_eta < 1e299) ? worst_eta : 0.0);
        fprintf(fu, "ar6m_ux1,%.8e\n", ar6m_ux1);
        fprintf(fu, "ar6m_ux2,%.8e\n", ar6m_ux2);
        fprintf(fu, "ar1_ux1,%.8e\n", ar1_ux1);
        fclose(fu);
    }

    fc = fopen(out_subpath("/report/ar7_flux_compare.csv"), "w");
    if (fc) {
        fprintf(fc, "metric,AR1_ref,AR6M_ref,AR7\n");
        fprintf(fc, "ux_hop1,%.8e,%.8e,%.8e\n", ar1_ux1, ar6m_ux1, ux[1]);
        fprintf(fc, "ux_hop2,%.8e,%.8e,%.8e\n", 3.10468711e-10, ar6m_ux2, ux[2]);
        fprintf(fc, "sum_abs_Fx_c01_on_hop1,NA,NA,%.8e\n", sum_abs_c01[1]);
        fprintf(fc, "sum_Fx_c01_on_hop1_signed,NA,NA,%.8e\n", sum_fx_c01[1]);
        fprintf(fc, "mean_fn_c01_on_hop1,2.24e1,1.446,%.8e\n",
                n_c01[1] ? sum_fn_c01[1] / n_c01[1] : 0.0);
        fprintf(fc, "n_c01_endpoint_hits,60,486,%d\n", n_c01[1]);
        fprintf(fc, "sum_abs_Fx_within1H,NA,NA,%.8e\n", sum_abs_wh[1]);
        fprintf(fc, "note,compare_sumFx_and_mean_fn_separately\n");
        fclose(fc);
    }

    fsc = fopen(out_subpath("/report/ar7_scale_snapshot.csv"), "w");
    if (fsc) {
        fprintf(fsc, "metric,value\n");
        fprintf(fsc, "n_sphere,%d\n", sphere_num);
        fprintf(fsc, "n_bond,%d\n", bond_num);
        fprintf(fsc, "pack_sp,%.8e\n", g_pack_sp);
        fprintf(fsc, "pack_R,%.8e\n", g_pack_R);
        fprintf(fsc, "mass_formula,rho*pack_sp^3\n");
        fprintf(fsc, "kn_bond_set,E*SPACING_AG1\n");
        fprintf(fsc, "SPACING_macro,%.8e\n", SPACING);
        fprintf(fsc, "DT_LOAD,%.8e\n", DT_LOAD);
        fprintf(fsc, "gap_tol,%.8e\n", 1.0e-6 * R_SPHERE);
        fprintf(fsc, "rcut,%.8e\n", g_pack_sp * 1.42);
        fprintf(fsc, "note,readonly_no_retune\n");
        fclose(fsc);
    }

    fv = fopen(out_subpath("/report/ar7_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "step,%d\n", step);
        fprintf(fv, "load,%.8e\n", load);
        fprintf(fv, "mechanism_verdict,%s\n", mech);
        fprintf(fv, "drop_layer,%d\n", drop_layer);
        fprintf(fv, "worst_eta,%.8e\n", (worst_eta < 1e299) ? worst_eta : 0.0);
        fprintf(fv, "self_lock_flag,%d\n", self_lock);
        fprintf(fv, "ux_hop1,%.8e\n", ux[1]);
        fprintf(fv, "ux_hop2,%.8e\n", ux[2]);
        fprintf(fv, "sum_abs_Fx_c01_hop1,%.8e\n", sum_abs_c01[1]);
        fprintf(fv, "sum_abs_Fx_w1h,%.8e\n", sum_abs_wh[1]);
        fprintf(fv, "M2_judged,NO\n");
        fprintf(fv, "first_break_observe_only,YES\n");
        fprintf(fv, "first_break_bond,%d\n", fb_bond);
        fprintf(fv, "first_break_r_over_Rd,%.6f\n", fb_r_over_rd);
        fprintf(fv, "note,diag_only_no_retune\n");
        fclose(fv);
    }

    printf("[PhaseAR7] ux1/2/c=%.3e/%.3e/%.3e drop_layer=%d worst_eta=%.3e "
           "|c01|=%.3e |w1h|=%.3e lock=%d | %s\n",
           ux[1], ux[2], uxc, drop_layer,
           (worst_eta < 1e299) ? worst_eta : 0.0,
           sum_abs_c01[1], sum_abs_wh[1], self_lock, mech);
}

/* ---- AR8: hop1 self-lock mechanism (diag only; no topo/kn/C4) ---- */
static void dump_ar8_topo_step0(void)
{
    FILE *fp;
    int b, c01_h = 0, w1_h = 0, c12 = 0;
    int gate;

    if (!g_ar8 || !g_sx0 || !g_hop)
        return;
    for (b = 0; b < bond_num; ++b) {
        int a, c, ha, hc, hmin, hmax, cls;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0) continue;
        ha = g_hop[a];
        hc = g_hop[c];
        if (ha < 0 || hc < 0) continue;
        hmin = (ha < hc) ? ha : hc;
        hmax = (ha > hc) ? ha : hc;
        cls = bond_ang_class(a, c, NULL);
        if (hmin == 0 && hmax == 1 && cls == 0) c01_h++;
        if (hmin == 1 && hmax == 1 && cls == 0) w1_h++;
        if (hmin == 1 && hmax == 2) c12++;
    }
    gate = (c01_h > 0 && w1_h > 0 && g_max_hop >= 2 && c12 > 0 &&
            fabs(g_pack_sp - 0.5 * SPACING) < 1e-15 &&
            fabs(g_band_half - BAND_HALF) < 1e-15) ? 1 : 0;
    fp = fopen(out_subpath("/report/ar8_topo.csv"), "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "pack_sp,%.8e\n", g_pack_sp);
        fprintf(fp, "band_half,%.8e\n", g_band_half);
        fprintf(fp, "max_hop,%d\n", g_max_hop);
        fprintf(fp, "C01_H,%d\n", c01_h);
        fprintf(fp, "within1_H,%d\n", w1_h);
        fprintf(fp, "n_cross_1_2,%d\n", c12);
        fprintf(fp, "G0A_regress_ok,%d\n", gate);
        fprintf(fp, "ar7_frozen,multilayer_horiz_topo_ok_but_ux_self_locks_at_hop1\n");
        fprintf(fp, "note,AR8_diag_no_topo_change\n");
        fclose(fp);
    }
    printf("[PhaseAR8] step0 C01H=%d w1H=%d C12=%d max_hop=%d G0A_ok=%d\n",
           c01_h, w1_h, c12, g_max_hop, gate);
}

/* ---- AR9-G: hop1-hop2 inward C12 candidate census (step0, no load) ---- */
static void dump_ar9g_step0(void)
{
    FILE *fw, *fa, *fv;
    int i, b;
    int n_wide_c12 = 0, n_wide_h = 0, n_wide_v = 0, n_wide_o = 0;
    int n_wide_in = 0, n_wide_in_h = 0, n_wide_in_45 = 0, n_wide_lat_h = 0;
    int n_keep_c12 = 0, n_keep_in_h = 0, n_keep_in_45 = 0;
    int n_act_c12 = 0, n_act_h = 0, n_act_v = 0, n_act_o = 0;
    int n_act_in = 0, n_act_in_h = 0, n_act_in_45 = 0, n_act_lat_h = 0;
    const char *mech;
    const double ang45 = 45.0;

    if (!g_ar9g || !g_sx0 || !g_sy0 || !g_hop)
        return;

    fw = fopen(out_subpath("/report/ar9g_c12_wide.csv"), "w");
    if (fw)
        fprintf(fw,
                "src,idx,a,c,h1,h2,class,ang,inward,lateral,keep,active,"
                "dx_over_sp,dy_over_sp,lambda,xa,ya,xb,yb\n");

    if (g_wide_ready) {
        for (i = 0; i < g_wide.n; ++i) {
            int a = g_wide.pairs[i].id_a, c = g_wide.pairs[i].id_b;
            int ha, hc, h1, h2, hmin, hmax, cls, inward, lat, keep;
            double ang, dx, dy, L, Ri, Rj, lam;
            if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
            ha = g_hop[a];
            hc = g_hop[c];
            if (ha < 0 || hc < 0) continue;
            hmin = (ha < hc) ? ha : hc;
            hmax = (ha > hc) ? ha : hc;
            if (!(hmin == 1 && hmax == 2)) continue;
            h1 = (ha == 1) ? a : c;
            h2 = (ha == 2) ? a : c;
            cls = at_edge_class_xy(g_sx0[a], g_sy0[a], g_sx0[c], g_sy0[c], &ang);
            inward = (fabs(g_sy0[h2]) + 1e-30 < fabs(g_sy0[h1])) ? 1 : 0;
            lat = (fabs(g_sy0[h2] - g_sy0[h1]) < 0.25 * g_pack_sp) ? 1 : 0;
            keep = (g_keep && g_keep[i]) ? 1 : 0;
            dx = g_sx0[c] - g_sx0[a];
            dy = g_sy0[c] - g_sy0[a];
            L = sqrt(dx * dx + dy * dy);
            Ri = sphere_radius[a];
            Rj = sphere_radius[c];
            lam = (Ri + Rj > 0.0) ? g_wide.pairs[i].dist / (Ri + Rj) : 0.0;
            n_wide_c12++;
            if (cls == 0) n_wide_h++;
            else if (cls == 1) n_wide_v++;
            else n_wide_o++;
            if (inward) n_wide_in++;
            if (inward && cls == 0) n_wide_in_h++;
            if (inward && ang <= ang45) n_wide_in_45++;
            if (lat && cls == 0) n_wide_lat_h++;
            if (keep) {
                n_keep_c12++;
                if (inward && cls == 0) n_keep_in_h++;
                if (inward && ang <= ang45) n_keep_in_45++;
            }
            if (fw)
                fprintf(fw,
                        "wide,%d,%d,%d,%d,%d,%s,%.4f,%d,%d,%d,0,"
                        "%.6f,%.6f,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                        i, a, c, h1, h2,
                        (cls == 0) ? "H" : ((cls == 1) ? "V" : "O"),
                        ang, inward, lat, keep,
                        (g_pack_sp > 0.0) ? dx / g_pack_sp : 0.0,
                        (g_pack_sp > 0.0) ? dy / g_pack_sp : 0.0,
                        lam, g_sx0[a], g_sy0[a], g_sx0[c], g_sy0[c]);
            (void)L;
        }
    }

    fa = fopen(out_subpath("/report/ar9g_c12_active.csv"), "w");
    if (fa)
        fprintf(fa,
                "src,bond,a,c,h1,h2,class,ang,inward,lateral,"
                "dx_over_sp,dy_over_sp,xa,ya,xb,yb\n");
    for (b = 0; b < bond_num; ++b) {
        int a, c, ha, hc, h1, h2, hmin, hmax, cls, inward, lat;
        double ang, dx, dy;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
        ha = g_hop[a];
        hc = g_hop[c];
        if (ha < 0 || hc < 0) continue;
        hmin = (ha < hc) ? ha : hc;
        hmax = (ha > hc) ? ha : hc;
        if (!(hmin == 1 && hmax == 2)) continue;
        h1 = (ha == 1) ? a : c;
        h2 = (ha == 2) ? a : c;
        cls = at_edge_class_xy(g_sx0[a], g_sy0[a], g_sx0[c], g_sy0[c], &ang);
        inward = (fabs(g_sy0[h2]) + 1e-30 < fabs(g_sy0[h1])) ? 1 : 0;
        lat = (fabs(g_sy0[h2] - g_sy0[h1]) < 0.25 * g_pack_sp) ? 1 : 0;
        dx = g_sx0[c] - g_sx0[a];
        dy = g_sy0[c] - g_sy0[a];
        n_act_c12++;
        if (cls == 0) n_act_h++;
        else if (cls == 1) n_act_v++;
        else n_act_o++;
        if (inward) n_act_in++;
        if (inward && cls == 0) n_act_in_h++;
        if (inward && ang <= ang45) n_act_in_45++;
        if (lat && cls == 0) n_act_lat_h++;
        if (fa)
            fprintf(fa,
                    "active,%d,%d,%d,%d,%d,%s,%.4f,%d,%d,"
                    "%.6f,%.6f,%.8e,%.8e,%.8e,%.8e\n",
                    b, a, c, h1, h2,
                    (cls == 0) ? "H" : ((cls == 1) ? "V" : "O"),
                    ang, inward, lat,
                    (g_pack_sp > 0.0) ? dx / g_pack_sp : 0.0,
                    (g_pack_sp > 0.0) ? dy / g_pack_sp : 0.0,
                    g_sx0[a], g_sy0[a], g_sx0[c], g_sy0[c]);
    }
    if (fw) fclose(fw);
    if (fa) fclose(fa);

    if (n_wide_in_h > 0 && n_act_in_h == 0)
        mech = "AR9G_HAS_INWARD_CAND_NOT_SELECTED";
    else if (n_act_in_h > 0)
        mech = "AR9G_HAS_INWARD_ACTIVE";
    else if (n_wide_in_45 > 0 && n_wide_in_h == 0)
        mech = "AR9G_NO_NEARH_INWARD_HAS_TILT45";
    else if (n_wide_in > 0 && n_wide_in_h == 0)
        mech = "AR9G_NO_NEARH_INWARD_HAS_INWARD_VO";
    else
        mech = "AR9G_NO_INWARD_CAND";

    fv = fopen(out_subpath("/report/ar9g_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "pack_sp,%.8e\n", g_pack_sp);
        fprintf(fv, "band_half,%.8e\n", g_band_half);
        fprintf(fv, "max_hop,%d\n", g_max_hop);
        fprintf(fv, "wide_ready,%d\n", g_wide_ready ? 1 : 0);
        fprintf(fv, "n_wide_c12,%d\n", n_wide_c12);
        fprintf(fv, "n_wide_c12_H,%d\n", n_wide_h);
        fprintf(fv, "n_wide_c12_V,%d\n", n_wide_v);
        fprintf(fv, "n_wide_c12_O,%d\n", n_wide_o);
        fprintf(fv, "n_wide_inward,%d\n", n_wide_in);
        fprintf(fv, "n_wide_inward_H,%d\n", n_wide_in_h);
        fprintf(fv, "n_wide_inward_ang45,%d\n", n_wide_in_45);
        fprintf(fv, "n_wide_lateral_H,%d\n", n_wide_lat_h);
        fprintf(fv, "n_keep_c12,%d\n", n_keep_c12);
        fprintf(fv, "n_keep_inward_H,%d\n", n_keep_in_h);
        fprintf(fv, "n_keep_inward_ang45,%d\n", n_keep_in_45);
        fprintf(fv, "n_active_c12,%d\n", n_act_c12);
        fprintf(fv, "n_active_c12_H,%d\n", n_act_h);
        fprintf(fv, "n_active_c12_V,%d\n", n_act_v);
        fprintf(fv, "n_active_c12_O,%d\n", n_act_o);
        fprintf(fv, "n_active_inward,%d\n", n_act_in);
        fprintf(fv, "n_active_inward_H,%d\n", n_act_in_h);
        fprintf(fv, "n_active_inward_ang45,%d\n", n_act_in_45);
        fprintf(fv, "n_active_lateral_H,%d\n", n_act_lat_h);
        fprintf(fv, "fork,%s\n",
                (n_wide_in_h > 0) ? "A_selection" : "B_geometry");
        fprintf(fv, "mechanism_verdict,%s\n", mech);
        fprintf(fv, "M2_judged,NO\n");
        fprintf(fv, "load_run,NO\n");
        fprintf(fv, "note,readonly_no_topo_no_lambda\n");
        fclose(fv);
    }

    printf("[PhaseAR9G] wide C12=%d inH=%d in45=%d latH=%d | "
           "keep inH=%d | act C12H=%d inH=%d latH=%d | fork=%s | %s\n",
           n_wide_c12, n_wide_in_h, n_wide_in_45, n_wide_lat_h,
           n_keep_in_h, n_act_h, n_act_in_h, n_act_lat_h,
           (n_wide_in_h > 0) ? "A" : "B", mech);
}

/* ---- AR10-G: min row stagger for inward≤30° C12 (step0, no load) ---- */
static int apply_ar10g_row_stagger(void)
{
    int i, n_shift = 0;
    double dx;

    if (!g_ar10g || g_ar10g_dx_frac <= 0.0)
        return 0;
    dx = g_ar10g_dx_frac * g_pack_sp;
    for (i = 0; i < sphere_num; ++i) {
        int yb = (int)floor(sphere_y[i] / g_pack_sp + 0.5);
        if ((yb & 1) == 0)
            continue;
        sphere_x[i] += dx;
        n_shift++;
    }
    printf("[PhaseAR10G] row stagger dx=%.4g (=%.2f*sp) n_shift=%d "
           "(odd y-bin only)\n",
           dx, g_ar10g_dx_frac, n_shift);
    return 0;
}

static int apply_ar14g_dx_dy(void)
{
    int i, n_x = 0, n_y = 0;
    double dx, dy_add;

    if (!g_ar14g)
        return 0;
    dx = g_ar14g_dx_frac * g_pack_sp;
    dy_add = g_ar14g_dy_frac * g_pack_sp;
    for (i = 0; i < sphere_num; ++i) {
        int yb = (int)floor(sphere_y[i] / g_pack_sp + 0.5);
        if ((yb & 1) != 0 && dx != 0.0) {
            sphere_x[i] += dx;
            n_x++;
        }
        if (yb != 0 && dy_add != 0.0) {
            sphere_y[i] += (double)yb * dy_add;
            n_y++;
        }
    }
    printf("[PhaseAR14G] dx=%.2f*sp dy_add=%.2f*sp n_x=%d n_y=%d "
           "(odd-x, row-gap += yb*dy)\n",
           g_ar14g_dx_frac, g_ar14g_dy_frac, n_x, n_y);
    return 0;
}

static void dump_ar10g_step0(void)
{
    FILE *fw, *fv;
    int i, b;
    int c01_h = 0, w1_h = 0, n_c12 = 0;
    int n_wide_in_h = 0, n_wide_in_45 = 0, n_wide_lat_h = 0;
    int n_act_in_h = 0, n_act_in_45 = 0, n_act_lat_h = 0;
    int n_act_h = 0, n_act_v = 0, n_act_o = 0;
    int hard_ok, gate_ok;
    const char *mech;
    const double ang30 = HORIZ_ANG_DEG;
    const double ang45 = 45.0;

    if (!g_ar10g || !g_sx0 || !g_sy0 || !g_hop)
        return;

    for (b = 0; b < bond_num; ++b) {
        int a, c, ha, hc, hmin, hmax, cls;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0) continue;
        ha = g_hop[a];
        hc = g_hop[c];
        if (ha < 0 || hc < 0) continue;
        hmin = (ha < hc) ? ha : hc;
        hmax = (ha > hc) ? ha : hc;
        cls = bond_ang_class(a, c, NULL);
        if (hmin == 0 && hmax == 1 && cls == 0) c01_h++;
        if (hmin == 1 && hmax == 1 && cls == 0) w1_h++;
        if (hmin == 1 && hmax == 2) n_c12++;
    }

    fw = fopen(out_subpath("/report/ar10g_c12_inward.csv"), "w");
    if (fw)
        fprintf(fw,
                "src,idx,a,c,h1,h2,class,ang,inward,lateral,keep,"
                "dx_over_sp,dy_over_sp\n");

    if (g_wide_ready) {
        for (i = 0; i < g_wide.n; ++i) {
            int a = g_wide.pairs[i].id_a, c = g_wide.pairs[i].id_b;
            int ha, hc, h1, h2, hmin, hmax, cls, inward, lat, keep;
            double ang, dx, dy;
            if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
            ha = g_hop[a];
            hc = g_hop[c];
            if (ha < 0 || hc < 0) continue;
            hmin = (ha < hc) ? ha : hc;
            hmax = (ha > hc) ? ha : hc;
            if (!(hmin == 1 && hmax == 2)) continue;
            h1 = (ha == 1) ? a : c;
            h2 = (ha == 2) ? a : c;
            cls = at_edge_class_xy(g_sx0[a], g_sy0[a], g_sx0[c], g_sy0[c], &ang);
            inward = (fabs(g_sy0[h2]) + 1e-30 < fabs(g_sy0[h1])) ? 1 : 0;
            lat = (fabs(g_sy0[h2] - g_sy0[h1]) < 0.25 * g_pack_sp) ? 1 : 0;
            keep = (g_keep && g_keep[i]) ? 1 : 0;
            dx = g_sx0[c] - g_sx0[a];
            dy = g_sy0[c] - g_sy0[a];
            if (inward && cls == 0) n_wide_in_h++;
            if (inward && ang <= ang45) n_wide_in_45++;
            if (lat && cls == 0) n_wide_lat_h++;
            if (fw && (inward || (lat && cls == 0)))
                fprintf(fw,
                        "wide,%d,%d,%d,%d,%d,%s,%.4f,%d,%d,%d,%.6f,%.6f\n",
                        i, a, c, h1, h2,
                        (cls == 0) ? "H" : ((cls == 1) ? "V" : "O"),
                        ang, inward, lat, keep,
                        (g_pack_sp > 0.0) ? dx / g_pack_sp : 0.0,
                        (g_pack_sp > 0.0) ? dy / g_pack_sp : 0.0);
            (void)ang30;
        }
    }

    for (b = 0; b < bond_num; ++b) {
        int a, c, ha, hc, h1, h2, hmin, hmax, cls, inward, lat;
        double ang, dx, dy;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
        ha = g_hop[a];
        hc = g_hop[c];
        if (ha < 0 || hc < 0) continue;
        hmin = (ha < hc) ? ha : hc;
        hmax = (ha > hc) ? ha : hc;
        if (!(hmin == 1 && hmax == 2)) continue;
        h1 = (ha == 1) ? a : c;
        h2 = (ha == 2) ? a : c;
        cls = at_edge_class_xy(g_sx0[a], g_sy0[a], g_sx0[c], g_sy0[c], &ang);
        inward = (fabs(g_sy0[h2]) + 1e-30 < fabs(g_sy0[h1])) ? 1 : 0;
        lat = (fabs(g_sy0[h2] - g_sy0[h1]) < 0.25 * g_pack_sp) ? 1 : 0;
        dx = g_sx0[c] - g_sx0[a];
        dy = g_sy0[c] - g_sy0[a];
        if (cls == 0) n_act_h++;
        else if (cls == 1) n_act_v++;
        else n_act_o++;
        if (inward && cls == 0) n_act_in_h++;
        if (inward && ang <= ang45) n_act_in_45++;
        if (lat && cls == 0) n_act_lat_h++;
        if (fw && (inward || (lat && cls == 0)))
            fprintf(fw,
                    "active,%d,%d,%d,%d,%d,%s,%.4f,%d,%d,1,%.6f,%.6f\n",
                    b, a, c, h1, h2,
                    (cls == 0) ? "H" : ((cls == 1) ? "V" : "O"),
                    ang, inward, lat,
                    (g_pack_sp > 0.0) ? dx / g_pack_sp : 0.0,
                    (g_pack_sp > 0.0) ? dy / g_pack_sp : 0.0);
    }
    if (fw) fclose(fw);

    hard_ok = (g_pack_overlap_pairs == 0 &&
               g_pack_min_lambda >= 1.0 - 1.0e-9) ? 1 : 0;
    gate_ok = (hard_ok && c01_h > 0 && w1_h > 0 && g_max_hop >= 2 &&
               n_c12 > 0 && n_act_in_h > 0) ? 1 : 0;

    if (!hard_ok)
        mech = "AR10G_OVERLAP_FAIL";
    else if (gate_ok)
        mech = "AR10G_PASS_INWARD30";
    else if (n_act_in_h == 0 && n_act_in_45 > 0)
        mech = "AR10G_STILL_NO_INWARD30_HAS45";
    else if (n_act_in_h == 0)
        mech = "AR10G_STILL_NO_INWARD30";
    else if (c01_h <= 0)
        mech = "AR10G_ENTRY_FAIL";
    else if (w1_h <= 0)
        mech = "AR10G_NO_W1H";
    else
        mech = "AR10G_INCONCLUSIVE";

    fv = fopen(out_subpath("/report/ar10g_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "dx_frac,%.6f\n", g_ar10g_dx_frac);
        fprintf(fv, "dx,%.8e\n", g_ar10g_dx_frac * g_pack_sp);
        fprintf(fv, "pack_sp,%.8e\n", g_pack_sp);
        fprintf(fv, "band_half,%.8e\n", g_band_half);
        fprintf(fv, "max_hop,%d\n", g_max_hop);
        fprintf(fv, "C01_H,%d\n", c01_h);
        fprintf(fv, "within1_H,%d\n", w1_h);
        fprintf(fv, "n_cross_1_2,%d\n", n_c12);
        fprintf(fv, "n_active_c12_H,%d\n", n_act_h);
        fprintf(fv, "n_active_c12_V,%d\n", n_act_v);
        fprintf(fv, "n_active_c12_O,%d\n", n_act_o);
        fprintf(fv, "n_wide_inward_H,%d\n", n_wide_in_h);
        fprintf(fv, "n_wide_inward_ang45,%d\n", n_wide_in_45);
        fprintf(fv, "n_wide_lateral_H,%d\n", n_wide_lat_h);
        fprintf(fv, "n_active_inward_H,%d\n", n_act_in_h);
        fprintf(fv, "n_active_inward_ang45,%d\n", n_act_in_45);
        fprintf(fv, "n_active_lateral_H,%d\n", n_act_lat_h);
        fprintf(fv, "overlap_pairs,%d\n", g_pack_overlap_pairs);
        fprintf(fv, "min_lambda,%.16e\n", g_pack_min_lambda);
        fprintf(fv, "hard_ok,%d\n", hard_ok);
        fprintf(fv, "gate_ok,%d\n", gate_ok);
        fprintf(fv, "mechanism_verdict,%s\n", mech);
        fprintf(fv, "M2_judged,NO\n");
        fprintf(fv, "load_run,NO\n");
        fprintf(fv, "note,odd_ybin_stagger_only_var\n");
        fclose(fv);
    }

    printf("[PhaseAR10G] dx=%.2f*sp C01H=%d w1H=%d C12=%d max_hop=%d "
           "inH=%d in45=%d latH=%d ov=%d | %s\n",
           g_ar10g_dx_frac, c01_h, w1_h, n_c12, g_max_hop,
           n_act_in_h, n_act_in_45, n_act_lat_h,
           g_pack_overlap_pairs, mech);
}

/* ---- AR14-G: dx+dy signed-Fx feasibility (step0, unit-tension proxy) ---- */
static void dump_ar14g_step0(void)
{
    FILE *fp, *fv;
    int b, c01_h = 0, w1_h = 0, n_c12 = 0, n_h = 0, n_o = 0, n_v = 0;
    int n_in = 0;
    double sum_pos = 0, sum_neg = 0, net, den, align;
    double sum_pos_o = 0, sum_neg_o = 0, net_o, align_o;
    int hard_ok, gate_ok;
    const char *mech;

    if (!g_ar14g || !g_sx0 || !g_hop)
        return;

    fp = fopen(out_subpath("/report/ar14g_c12_dir.csv"), "w");
    if (fp)
        fprintf(fp, "bond,h1,h2,class,ang,inward,nx,ny,f_out_unit,xa,ya,xb,yb\n");

    for (b = 0; b < bond_num; ++b) {
        int a, c, ha, hc, h1, h2, hmin, hmax, cls, inward;
        double dx0, dy0, L0, nx, ny, ang, fout, sx2;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0) continue;
        ha = g_hop[a];
        hc = g_hop[c];
        if (ha < 0 || hc < 0) continue;
        hmin = (ha < hc) ? ha : hc;
        hmax = (ha > hc) ? ha : hc;
        cls = at_edge_class_xy(g_sx0[a], g_sy0[a], g_sx0[c], g_sy0[c], &ang);
        if (hmin == 0 && hmax == 1 && cls == 0) c01_h++;
        if (hmin == 1 && hmax == 1 && cls == 0) w1_h++;
        if (!(hmin == 1 && hmax == 2)) continue;
        n_c12++;
        if (cls == 0) n_h++;
        else if (cls == 1) n_v++;
        else n_o++;
        h1 = (ha == 1) ? a : c;
        h2 = (ha == 2) ? a : c;
        inward = (fabs(g_sy0[h2]) + 1e-30 < fabs(g_sy0[h1])) ? 1 : 0;
        if (inward) n_in++;
        dx0 = g_sx0[h1] - g_sx0[h2];
        dy0 = g_sy0[h1] - g_sy0[h2];
        L0 = sqrt(dx0 * dx0 + dy0 * dy0);
        nx = (L0 > 1e-30) ? dx0 / L0 : 0.0;
        ny = (L0 > 1e-30) ? dy0 / L0 : 0.0;
        /* unit tension: Fx on hop2 = (x_h1-x_h2)/L = nx */
        sx2 = (g_sx0[h2] >= 0.0) ? 1.0 : -1.0;
        if (fabs(g_sx0[h2]) < 1e-15) sx2 = 1.0;
        fout = nx * sx2;
        if (fout > 0.0) sum_pos += fout;
        else sum_neg += fout;
        if (cls == 2) {
            if (fout > 0.0) sum_pos_o += fout;
            else sum_neg_o += fout;
        }
        if (fp)
            fprintf(fp, "%d,%d,%d,%s,%.4f,%d,%.6f,%.6f,%.6f,%.8e,%.8e,%.8e,%.8e\n",
                    b, h1, h2,
                    (cls == 0) ? "H" : ((cls == 1) ? "V" : "O"),
                    ang, inward, nx, ny, fout,
                    g_sx0[h1], g_sy0[h1], g_sx0[h2], g_sy0[h2]);
    }
    if (fp) fclose(fp);

    net = sum_pos + sum_neg;
    den = fabs(sum_pos) + fabs(sum_neg);
    align = (den > 1e-30) ? fabs(net) / den : 0.0;
    net_o = sum_pos_o + sum_neg_o;
    align_o = (fabs(sum_pos_o) + fabs(sum_neg_o) > 1e-30) ?
              fabs(net_o) / (fabs(sum_pos_o) + fabs(sum_neg_o)) : 0.0;

    hard_ok = (g_pack_overlap_pairs == 0 &&
               g_pack_min_lambda >= 1.0 - 1.0e-9) ? 1 : 0;
    gate_ok = (hard_ok && w1_h > 0 && g_max_hop >= 2 && n_c12 > 0 &&
               align > 0.25) ? 1 : 0;

    if (!hard_ok)
        mech = "AR14G_OVERLAP_FAIL";
    else if (gate_ok)
        mech = "AR14G_PASS_SIGNED";
    else if (n_c12 <= 0 || g_max_hop < 2)
        mech = "AR14G_TOPO_LOST";
    else if (w1_h <= 0)
        mech = "AR14G_NO_W1H";
    else
        mech = "AR14G_STILL_CANCELED";

    fv = fopen(out_subpath("/report/ar14g_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "dx_frac,%.6f\n", g_ar14g_dx_frac);
        fprintf(fv, "dy_frac,%.6f\n", g_ar14g_dy_frac);
        fprintf(fv, "pack_sp,%.8e\n", g_pack_sp);
        fprintf(fv, "max_hop,%d\n", g_max_hop);
        fprintf(fv, "C01_H,%d\n", c01_h);
        fprintf(fv, "within1_H,%d\n", w1_h);
        fprintf(fv, "n_c12,%d\n", n_c12);
        fprintf(fv, "n_c12_H,%d\n", n_h);
        fprintf(fv, "n_c12_O,%d\n", n_o);
        fprintf(fv, "n_c12_V,%d\n", n_v);
        fprintf(fv, "n_c12_inward,%d\n", n_in);
        fprintf(fv, "sum_f_out_pos,%.8e\n", sum_pos);
        fprintf(fv, "sum_f_out_neg,%.8e\n", sum_neg);
        fprintf(fv, "sum_f_out_net,%.8e\n", net);
        fprintf(fv, "align_all,%.6f\n", align);
        fprintf(fv, "align_C12O,%.6f\n", align_o);
        fprintf(fv, "overlap_pairs,%d\n", g_pack_overlap_pairs);
        fprintf(fv, "min_lambda,%.16e\n", g_pack_min_lambda);
        fprintf(fv, "hard_ok,%d\n", hard_ok);
        fprintf(fv, "gate_ok,%d\n", gate_ok);
        fprintf(fv, "mechanism_verdict,%s\n", mech);
        fprintf(fv, "M2_judged,NO\n");
        fprintf(fv, "load_run,NO\n");
        fprintf(fv, "note,unit_tension_proxy_step0\n");
        fclose(fv);
    }

    printf("[PhaseAR14G] dx=%.2f dy=%.2f C01H=%d w1H=%d C12=%d/%d/%d "
           "in=%d hop=%d align=%.3f alignO=%.3f ov=%d | %s\n",
           g_ar14g_dx_frac, g_ar14g_dy_frac, c01_h, w1_h, n_h, n_o, n_v,
           n_in, g_max_hop, align, align_o, g_pack_overlap_pairs, mech);
}

/* ---- AR11: natural inward≤45° C12 load diagnostic (no topo/lambda) ---- */
static void dump_ar11_topo_step0(void)
{
    FILE *fp;
    int b, n_in45 = 0, n_lat_h = 0, n_c12 = 0, c01_h = 0, w1_h = 0;

    if (!g_ar11 || !g_sx0 || !g_hop)
        return;
    for (b = 0; b < bond_num; ++b) {
        int a, c, ha, hc, h1, h2, hmin, hmax, cls, inward, lat;
        double ang;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0) continue;
        ha = g_hop[a];
        hc = g_hop[c];
        if (ha < 0 || hc < 0) continue;
        hmin = (ha < hc) ? ha : hc;
        hmax = (ha > hc) ? ha : hc;
        cls = at_edge_class_xy(g_sx0[a], g_sy0[a], g_sx0[c], g_sy0[c], &ang);
        if (hmin == 0 && hmax == 1 && cls == 0) c01_h++;
        if (hmin == 1 && hmax == 1 && cls == 0) w1_h++;
        if (!(hmin == 1 && hmax == 2)) continue;
        n_c12++;
        h1 = (ha == 1) ? a : c;
        h2 = (ha == 2) ? a : c;
        inward = (fabs(g_sy0[h2]) + 1e-30 < fabs(g_sy0[h1])) ? 1 : 0;
        lat = (fabs(g_sy0[h2] - g_sy0[h1]) < 0.25 * g_pack_sp) ? 1 : 0;
        if (inward && ang <= 45.0) n_in45++;
        if (lat && cls == 0) n_lat_h++;
    }
    fp = fopen(out_subpath("/report/ar11_topo.csv"), "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "pack_sp,%.8e\n", g_pack_sp);
        fprintf(fp, "max_hop,%d\n", g_max_hop);
        fprintf(fp, "C01_H,%d\n", c01_h);
        fprintf(fp, "within1_H,%d\n", w1_h);
        fprintf(fp, "n_cross_1_2,%d\n", n_c12);
        fprintf(fp, "n_inward_ang45,%d\n", n_in45);
        fprintf(fp, "n_lateral_H,%d\n", n_lat_h);
        fprintf(fp, "ar9g_in45_ref,68\n");
        fprintf(fp, "note,G0A_clone_no_topo_change\n");
        fclose(fp);
    }
    printf("[PhaseAR11] step0 C01H=%d w1H=%d C12=%d in45=%d latH=%d max_hop=%d\n",
           c01_h, w1_h, n_c12, n_in45, n_lat_h, g_max_hop);
}

static void dump_ar11_fb_diag(int step, double load, int fb_bond, double fb_r_over_rd)
{
    FILE *fb, *fv;
    int b, i;
    int n_in45 = 0, n_in45_ten = 0, n_in45_comp = 0, n_in45_zero = 0;
    int n_w1h = 0, n_lat = 0;
    double sum_fn_in = 0, sum_adun_in = 0, sum_abs_fx_in = 0, sum_abs_fy_in = 0;
    double sum_fn_w1h = 0, sum_adun_w1h = 0, sum_abs_fx_w1h = 0;
    double sum_fn_lat = 0, sum_adun_lat = 0, sum_abs_fx_lat = 0;
    double ux1 = 0, ux2 = 0, uxc = 0, n1 = 0, n2 = 0, nc = 0;
    double eta12 = 0.0, mean_dun_in = 0, mean_dun_w1h = 0, mean_fn_in = 0;
    double ratio_dun = 0.0;
    const double ar6m_ux1 = 3.32396901e-09;
    const double ar6m_ux2 = 5.10021605e-11;
    const char *mech;

    if (!g_ar11 || !g_sx0 || !g_hop)
        return;

    fb = fopen(out_subpath("/report/ar11_c12_in45.csv"), "w");
    if (fb)
        fprintf(fb,
                "bond,a,c,h1,h2,ang,class,fn,du_n,fx_h1,fy_h1,ten,"
                "dx_over_sp,dy_over_sp\n");

    for (b = 0; b < bond_num; ++b) {
        int a, c, ha, hc, h1, h2, hmin, hmax, cls, inward, lat;
        double ang, dx, dy, dz, L, nx, ny, dx0, dy0, L0, nx0, ny0, dun;
        double fn, fxa, fya, fxh1, fyh1;
        if (bond_active[b] != BOND_ACTIVE && bond_break_step[b] != step)
            continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
        ha = g_hop[a];
        hc = g_hop[c];
        if (ha < 0 || hc < 0) continue;
        hmin = (ha < hc) ? ha : hc;
        hmax = (ha > hc) ? ha : hc;
        cls = at_edge_class_xy(g_sx0[a], g_sy0[a], g_sx0[c], g_sy0[c], &ang);
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        if (L < 1e-30) continue;
        nx = dx / L;
        ny = dy / L;
        fn = bond_fn[b];
        fxa = -fn * nx;
        fya = -fn * ny;
        dx0 = g_sx0[c] - g_sx0[a];
        dy0 = g_sy0[c] - g_sy0[a];
        L0 = sqrt(dx0 * dx0 + dy0 * dy0);
        nx0 = (L0 > 1e-30) ? dx0 / L0 : 0.0;
        ny0 = (L0 > 1e-30) ? dy0 / L0 : 0.0;
        dun = ((sphere_x[c] - g_sx0[c]) - (sphere_x[a] - g_sx0[a])) * nx0 +
              ((sphere_y[c] - g_sy0[c]) - (sphere_y[a] - g_sy0[a])) * ny0;

        if (hmin == 1 && hmax == 1 && cls == 0) {
            n_w1h++;
            sum_fn_w1h += fn;
            sum_adun_w1h += fabs(dun);
            sum_abs_fx_w1h += fabs(fxa);
            continue;
        }
        if (!(hmin == 1 && hmax == 2))
            continue;
        h1 = (ha == 1) ? a : c;
        h2 = (ha == 2) ? a : c;
        inward = (fabs(g_sy0[h2]) + 1e-30 < fabs(g_sy0[h1])) ? 1 : 0;
        lat = (fabs(g_sy0[h2] - g_sy0[h1]) < 0.25 * g_pack_sp) ? 1 : 0;
        fxh1 = (ha == 1) ? fxa : -fxa;
        fyh1 = (ha == 1) ? fya : -fya;
        if (lat && cls == 0) {
            n_lat++;
            sum_fn_lat += fn;
            sum_adun_lat += fabs(dun);
            sum_abs_fx_lat += fabs(fxh1);
        }
        if (!(inward && ang <= 45.0))
            continue;
        n_in45++;
        sum_fn_in += fn;
        sum_adun_in += fabs(dun);
        sum_abs_fx_in += fabs(fxh1);
        sum_abs_fy_in += fabs(fyh1);
        if (fn > 0.0) n_in45_ten++;
        else if (fn < 0.0) n_in45_comp++;
        else n_in45_zero++;
        if (fb)
            fprintf(fb,
                    "%d,%d,%d,%d,%d,%.4f,%s,%.8e,%.8e,%.8e,%.8e,%d,%.6f,%.6f\n",
                    b, a, c, h1, h2, ang,
                    (cls == 0) ? "H" : ((cls == 1) ? "V" : "O"),
                    fn, dun, fxh1, fyh1, (fn > 0.0) ? 1 : 0,
                    (g_pack_sp > 0.0) ? dx0 / g_pack_sp : 0.0,
                    (g_pack_sp > 0.0) ? dy0 / g_pack_sp : 0.0);
    }
    if (fb) fclose(fb);

    for (i = 0; i < sphere_num; ++i) {
        double sx, ux;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        if (g_hop[i] < 0) continue;
        sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
        if (fabs(g_sx0[i]) < 1e-15) sx = 1.0;
        ux = (sphere_x[i] - g_sx0[i]) * sx;
        if (g_hop[i] == 1) { ux1 += ux; n1 += 1.0; }
        else if (g_hop[i] == 2) { ux2 += ux; n2 += 1.0; }
        {
            double r0 = sqrt(g_sx0[i] * g_sx0[i] + g_sy0[i] * g_sy0[i]);
            if (r0 < 0.015 && fabs(g_sx0[i]) < 0.0075) {
                uxc += ux;
                nc += 1.0;
            }
        }
    }
    if (n1 > 0) ux1 /= n1;
    if (n2 > 0) ux2 /= n2;
    if (nc > 0) uxc /= nc;
    if (fabs(ux1) > 1e-30) eta12 = ux2 / ux1;
    mean_dun_in = n_in45 ? sum_adun_in / n_in45 : 0.0;
    mean_dun_w1h = n_w1h ? sum_adun_w1h / n_w1h : 0.0;
    mean_fn_in = n_in45 ? sum_fn_in / n_in45 : 0.0;
    ratio_dun = (mean_dun_w1h > 1e-30) ? mean_dun_in / mean_dun_w1h : 0.0;

    if (n_in45 <= 0)
        mech = "AR11_NO_IN45";
    else if (ratio_dun < 0.10)
        mech = "AR11_IN45_KINEMATIC_DEAD";
    else if (fabs(ux2) < 3.0 * ar6m_ux2)
        mech = "AR11_IN45_LOADED_HOP2_WEAK";
    else
        mech = "AR11_IN45_TRANSFERS";

    fv = fopen(out_subpath("/report/ar11_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "step,%d\n", step);
        fprintf(fv, "load,%.8e\n", load);
        fprintf(fv, "n_in45,%d\n", n_in45);
        fprintf(fv, "n_in45_ten,%d\n", n_in45_ten);
        fprintf(fv, "n_in45_comp,%d\n", n_in45_comp);
        fprintf(fv, "n_in45_zero,%d\n", n_in45_zero);
        fprintf(fv, "mean_fn_in45,%.8e\n", mean_fn_in);
        fprintf(fv, "mean_abs_dun_in45,%.8e\n", mean_dun_in);
        fprintf(fv, "sum_abs_Fx_in45,%.8e\n", sum_abs_fx_in);
        fprintf(fv, "sum_abs_Fy_in45,%.8e\n", sum_abs_fy_in);
        fprintf(fv, "n_w1h,%d\n", n_w1h);
        fprintf(fv, "mean_abs_dun_w1h,%.8e\n", mean_dun_w1h);
        fprintf(fv, "sum_abs_Fx_w1h,%.8e\n", sum_abs_fx_w1h);
        fprintf(fv, "n_c12_latH,%d\n", n_lat);
        fprintf(fv, "mean_abs_dun_latH,%.8e\n", n_lat ? sum_adun_lat / n_lat : 0.0);
        fprintf(fv, "sum_abs_Fx_latH,%.8e\n", sum_abs_fx_lat);
        fprintf(fv, "ratio_dun_in45_over_w1h,%.6f\n", ratio_dun);
        fprintf(fv, "ux_hop1,%.8e\n", ux1);
        fprintf(fv, "ux_hop2,%.8e\n", ux2);
        fprintf(fv, "ux_center,%.8e\n", uxc);
        fprintf(fv, "eta12,%.8e\n", eta12);
        fprintf(fv, "ar6m_ux1,%.8e\n", ar6m_ux1);
        fprintf(fv, "ar6m_ux2,%.8e\n", ar6m_ux2);
        fprintf(fv, "mechanism_verdict,%s\n", mech);
        fprintf(fv, "M2_judged,NO\n");
        fprintf(fv, "first_break_observe_only,YES\n");
        fprintf(fv, "first_break_bond,%d\n", fb_bond);
        fprintf(fv, "first_break_r_over_Rd,%.6f\n", fb_r_over_rd);
        fprintf(fv, "note,diag_only_no_lambda_no_topo\n");
        fclose(fv);
    }

    printf("[PhaseAR11] in45=%d ten/comp=%d/%d mean_dun=%.3e (w1H=%.3e r=%.3f) "
           "|Fx|=%.3e |Fy|=%.3e ux1/2/c=%.3e/%.3e/%.3e | %s\n",
           n_in45, n_in45_ten, n_in45_comp, mean_dun_in, mean_dun_w1h, ratio_dun,
           sum_abs_fx_in, sum_abs_fy_in, ux1, ux2, uxc, mech);
}

/* ---- AR12: hop1-hop2 relative kinematics + hop2 FBD (diag only) ---- */
static void dump_ar12_fb_diag(int step, double load, int fb_bond, double fb_r_over_rd)
{
    FILE *fu, *ff, *fp, *fv;
    double *fx_c12h, *fx_in45, *fx_c12v, *fx_c12o, *fx_w2, *fx_c23, *fx_oth;
    int i, b;
    double ux1 = 0, uy1 = 0, um1 = 0, n1 = 0;
    double ux2 = 0, uy2 = 0, um2 = 0, n2 = 0;
    double sum_fx1 = 0, sum_fx2 = 0, abs_fx1 = 0, abs_fx2 = 0;
    double abs_c12h = 0, abs_in45 = 0, abs_c12v = 0, abs_c12o = 0;
    double abs_w2 = 0, abs_c23 = 0, abs_oth = 0;
    double dux, duy, dun_layer, dut_layer, eta_ux, fx_ratio;
    const char *mode, *mech;

    if (!g_ar12 || !g_sx0 || !g_hop)
        return;

    fx_c12h = (double *)calloc((size_t)sphere_num, sizeof(double));
    fx_in45 = (double *)calloc((size_t)sphere_num, sizeof(double));
    fx_c12v = (double *)calloc((size_t)sphere_num, sizeof(double));
    fx_c12o = (double *)calloc((size_t)sphere_num, sizeof(double));
    fx_w2 = (double *)calloc((size_t)sphere_num, sizeof(double));
    fx_c23 = (double *)calloc((size_t)sphere_num, sizeof(double));
    fx_oth = (double *)calloc((size_t)sphere_num, sizeof(double));
    if (!fx_c12h || !fx_in45 || !fx_c12v || !fx_c12o || !fx_w2 || !fx_c23 ||
        !fx_oth) {
        free(fx_c12h); free(fx_in45); free(fx_c12v); free(fx_c12o);
        free(fx_w2); free(fx_c23); free(fx_oth);
        return;
    }

    for (b = 0; b < bond_num; ++b) {
        int a, c, ha, hc, hmin, hmax, cls, h1, h2, inward;
        double dx, dy, dz, L, nx, fn, fxa, fxc, ang;
        double *bx;
        if (bond_active[b] != BOND_ACTIVE && bond_break_step[b] != step)
            continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
        ha = g_hop[a];
        hc = g_hop[c];
        if (ha != 2 && hc != 2) continue;
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        if (L < 1e-30) continue;
        nx = dx / L;
        fn = bond_fn[b];
        fxa = -fn * nx;
        fxc = fn * nx;
        hmin = (ha < hc) ? ha : hc;
        hmax = (ha > hc) ? ha : hc;
        cls = at_edge_class_xy(g_sx0[a], g_sy0[a], g_sx0[c], g_sy0[c], &ang);
        bx = fx_oth;
        if (hmin == 1 && hmax == 2) {
            h1 = (ha == 1) ? a : c;
            h2 = (ha == 2) ? a : c;
            inward = (fabs(g_sy0[h2]) + 1e-30 < fabs(g_sy0[h1])) ? 1 : 0;
            if (cls == 0) bx = fx_c12h;
            else if (cls == 1) bx = fx_c12v;
            else if (inward && ang <= 45.0) bx = fx_in45;
            else bx = fx_c12o;
        } else if (hmin == 2 && hmax == 2) {
            bx = fx_w2;
        } else if (hmin == 2 && hmax == 3) {
            bx = fx_c23;
        }
        if (ha == 2) bx[a] += fxa;
        if (hc == 2) bx[c] += fxc;
    }

    fu = fopen(out_subpath("/report/ar12_uy_profile.csv"), "w");
    if (fu)
        fprintf(fu, "id,hop,x0,y0,ux_out,uy,u_mag\n");
    for (i = 0; i < sphere_num; ++i) {
        double sx, ux, uy, um;
        int hh;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        hh = g_hop[i];
        if (hh != 1 && hh != 2) continue;
        sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
        if (fabs(g_sx0[i]) < 1e-15) sx = 1.0;
        ux = (sphere_x[i] - g_sx0[i]) * sx;
        uy = sphere_y[i] - g_sy0[i];
        um = sqrt((sphere_x[i] - g_sx0[i]) * (sphere_x[i] - g_sx0[i]) +
                  uy * uy);
        if (fu)
            fprintf(fu, "%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                    i, hh, g_sx0[i], g_sy0[i], ux, uy, um);
        if (hh == 1) {
            ux1 += ux; uy1 += uy; um1 += um; n1 += 1.0;
            sum_fx1 += sphere_fx[i];
            abs_fx1 += fabs(sphere_fx[i]);
        } else {
            ux2 += ux; uy2 += uy; um2 += um; n2 += 1.0;
            sum_fx2 += sphere_fx[i];
            abs_fx2 += fabs(sphere_fx[i]);
            abs_c12h += fabs(fx_c12h[i]);
            abs_in45 += fabs(fx_in45[i]);
            abs_c12v += fabs(fx_c12v[i]);
            abs_c12o += fabs(fx_c12o[i]);
            abs_w2 += fabs(fx_w2[i]);
            abs_c23 += fabs(fx_c23[i]);
            abs_oth += fabs(fx_oth[i]);
        }
    }
    if (fu) fclose(fu);
    if (n1 > 0) { ux1 /= n1; uy1 /= n1; um1 /= n1; }
    if (n2 > 0) { ux2 /= n2; uy2 /= n2; um2 /= n2; }
    dux = ux2 - ux1;
    duy = uy2 - uy1;
    /* interlayer normal ~ toward equator: hop2 more inward; layer mean uy */
    dun_layer = duy;
    dut_layer = dux;
    eta_ux = (fabs(ux1) > 1e-30) ? ux2 / ux1 : 0.0;
    fx_ratio = (abs_fx1 > 1e-30) ? abs_fx2 / abs_fx1 : 0.0;

    if (fabs(eta_ux) > 0.30)
        mode = "COMOVE";
    else if (fabs(eta_ux) < 0.05)
        mode = "HOP1_MOVES_HOP2_STILL";
    else
        mode = "PARTIAL_FOLLOW";

    if (fabs(eta_ux) > 0.30)
        mech = "AR12_COMOVE";
    else if (abs_c12h + abs_in45 + abs_c12o + abs_c12v < 0.05 * (abs_fx1 + 1e-30) &&
             abs_fx2 < 0.15 * (abs_fx1 + 1e-30))
        mech = "AR12_HOP2_NO_NET_LOAD";
    else if (abs_fx2 > 0.30 * (abs_fx1 + 1e-30) && fabs(eta_ux) < 0.05)
        mech = "AR12_HOP2_FX_BUT_NO_UX";
    else
        mech = "AR12_HOP1_MOVES_HOP2_STILL";

    ff = fopen(out_subpath("/report/ar12_hop2_fbd.csv"), "w");
    if (ff) {
        fprintf(ff, "channel,sum_abs_Fx_on_hop2\n");
        fprintf(ff, "C12_H,%.8e\n", abs_c12h);
        fprintf(ff, "C12_in45,%.8e\n", abs_in45);
        fprintf(ff, "C12_V,%.8e\n", abs_c12v);
        fprintf(ff, "C12_O,%.8e\n", abs_c12o);
        fprintf(ff, "within2,%.8e\n", abs_w2);
        fprintf(ff, "C23,%.8e\n", abs_c23);
        fprintf(ff, "other,%.8e\n", abs_oth);
        fprintf(ff, "sphere_Fx_signed,%.8e\n", sum_fx2);
        fprintf(ff, "sphere_Fx_abs,%.8e\n", abs_fx2);
        fclose(ff);
    }

    fp = fopen(out_subpath("/report/ar12_delta_u.csv"), "w");
    if (fp) {
        fprintf(fp, "metric,hop1,hop2,delta_2_minus_1\n");
        fprintf(fp, "n,%.0f,%.0f,0\n", n1, n2);
        fprintf(fp, "ux_out,%.8e,%.8e,%.8e\n", ux1, ux2, dux);
        fprintf(fp, "uy_mean,%.8e,%.8e,%.8e\n", uy1, uy2, duy);
        fprintf(fp, "u_mag,%.8e,%.8e,%.8e\n", um1, um2, um2 - um1);
        fprintf(fp, "dU_n_layer,NA,NA,%.8e\n", dun_layer);
        fprintf(fp, "dU_t_layer,NA,NA,%.8e\n", dut_layer);
        fprintf(fp, "eta_ux,NA,NA,%.8e\n", eta_ux);
        fclose(fp);
    }

    fv = fopen(out_subpath("/report/ar12_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "step,%d\n", step);
        fprintf(fv, "load,%.8e\n", load);
        fprintf(fv, "ux_hop1,%.8e\n", ux1);
        fprintf(fv, "ux_hop2,%.8e\n", ux2);
        fprintf(fv, "eta_ux,%.8e\n", eta_ux);
        fprintf(fv, "dux,%.8e\n", dux);
        fprintf(fv, "duy,%.8e\n", duy);
        fprintf(fv, "layer_mode,%s\n", mode);
        fprintf(fv, "sum_abs_Fx_hop1,%.8e\n", abs_fx1);
        fprintf(fv, "sum_abs_Fx_hop2,%.8e\n", abs_fx2);
        fprintf(fv, "sum_Fx_hop2_signed,%.8e\n", sum_fx2);
        fprintf(fv, "fx_abs_ratio_2over1,%.6f\n", fx_ratio);
        fprintf(fv, "Fx_C12H_on_hop2,%.8e\n", abs_c12h);
        fprintf(fv, "Fx_C12in45_on_hop2,%.8e\n", abs_in45);
        fprintf(fv, "Fx_C12O_on_hop2,%.8e\n", abs_c12o);
        fprintf(fv, "Fx_C12V_on_hop2,%.8e\n", abs_c12v);
        fprintf(fv, "Fx_w2_on_hop2,%.8e\n", abs_w2);
        fprintf(fv, "Fx_C23_on_hop2,%.8e\n", abs_c23);
        fprintf(fv, "mechanism_verdict,%s\n", mech);
        fprintf(fv, "M2_judged,NO\n");
        fprintf(fv, "first_break_observe_only,YES\n");
        fprintf(fv, "first_break_bond,%d\n", fb_bond);
        fprintf(fv, "first_break_r_over_Rd,%.6f\n", fb_r_over_rd);
        fprintf(fv, "note,diag_only_no_topo_no_lambda\n");
        fclose(fv);
    }

    printf("[PhaseAR12] ux1/2=%.3e/%.3e eta=%.3e dux=%.3e duy=%.3e mode=%s "
           "|Fx|1/2=%.3e/%.3e C12H/in45/O=%.3e/%.3e/%.3e | %s\n",
           ux1, ux2, eta_ux, dux, duy, mode,
           abs_fx1, abs_fx2, abs_c12h, abs_in45, abs_c12o, mech);

    free(fx_c12h); free(fx_in45); free(fx_c12v); free(fx_c12o);
    free(fx_w2); free(fx_c23); free(fx_oth);
}

/* ---- AR13: per-hop net Fx flow FBD (diag only) ---- */
static void dump_ar13_fb_diag(int step, double load, int fb_bond, double fb_r_over_rd)
{
    FILE *fl, *fc, *fv;
    double sph_s[HOP_MAX_TRACK], sph_a[HOP_MAX_TRACK];
    double prevH_s[HOP_MAX_TRACK], prevH_a[HOP_MAX_TRACK];
    double prevO_s[HOP_MAX_TRACK], prevO_a[HOP_MAX_TRACK];
    double prevV_s[HOP_MAX_TRACK], prevV_a[HOP_MAX_TRACK];
    double nextH_s[HOP_MAX_TRACK], nextH_a[HOP_MAX_TRACK];
    double nextO_s[HOP_MAX_TRACK], nextO_a[HOP_MAX_TRACK];
    double nextV_s[HOP_MAX_TRACK], nextV_a[HOP_MAX_TRACK];
    double wH_s[HOP_MAX_TRACK], wH_a[HOP_MAX_TRACK];
    double wO_s[HOP_MAX_TRACK], wO_a[HOP_MAX_TRACK];
    double wV_s[HOP_MAX_TRACK], wV_a[HOP_MAX_TRACK];
    double oth_s[HOP_MAX_TRACK], oth_a[HOP_MAX_TRACK];
    int nH[HOP_MAX_TRACK];
    int i, b, h, drop = -1;
    const char *cancel = "NONE";
    const char *mech;
    double in1, outH, outO, outV, out_net, best;

    if (!g_ar13 || !g_sx0 || !g_hop)
        return;
    for (h = 0; h < HOP_MAX_TRACK; ++h) {
        sph_s[h] = sph_a[h] = 0.0;
        prevH_s[h] = prevH_a[h] = prevO_s[h] = prevO_a[h] = 0.0;
        prevV_s[h] = prevV_a[h] = 0.0;
        nextH_s[h] = nextH_a[h] = nextO_s[h] = nextO_a[h] = 0.0;
        nextV_s[h] = nextV_a[h] = 0.0;
        wH_s[h] = wH_a[h] = wO_s[h] = wO_a[h] = wV_s[h] = wV_a[h] = 0.0;
        oth_s[h] = oth_a[h] = 0.0;
        nH[h] = 0;
    }
    for (i = 0; i < sphere_num; ++i) {
        int hh;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        hh = g_hop[i];
        if (hh < 0 || hh >= HOP_MAX_TRACK) continue;
        sph_s[hh] += sphere_fx[i];
        sph_a[hh] += fabs(sphere_fx[i]);
        nH[hh]++;
    }
    for (b = 0; b < bond_num; ++b) {
        int a, c, ha, hc, hmin, hmax, cls;
        double dx, dy, dz, L, nx, fn, fxa, fxc;
        if (bond_active[b] != BOND_ACTIVE && bond_break_step[b] != step)
            continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
        ha = g_hop[a];
        hc = g_hop[c];
        if (ha < 0 || hc < 0) continue;
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        if (L < 1e-30) continue;
        nx = dx / L;
        fn = bond_fn[b];
        fxa = -fn * nx;
        fxc = fn * nx;
        hmin = (ha < hc) ? ha : hc;
        hmax = (ha > hc) ? ha : hc;
        cls = at_edge_class_xy(g_sx0[a], g_sy0[a], g_sx0[c], g_sy0[c], NULL);

        if (hmin == hmax && hmin < HOP_MAX_TRACK) {
            if (cls == 0) {
                wH_s[hmin] += fxa + fxc;
                wH_a[hmin] += fabs(fxa) + fabs(fxc);
            } else if (cls == 1) {
                wV_s[hmin] += fxa + fxc;
                wV_a[hmin] += fabs(fxa) + fabs(fxc);
            } else {
                wO_s[hmin] += fxa + fxc;
                wO_a[hmin] += fabs(fxa) + fabs(fxc);
            }
            continue;
        }
        if (hmax == hmin + 1 && hmax < HOP_MAX_TRACK) {
            /* lower=hmin next, higher=hmax prev */
            if (cls == 0) {
                if (ha == hmin) {
                    nextH_s[hmin] += fxa; nextH_a[hmin] += fabs(fxa);
                    prevH_s[hmax] += fxc; prevH_a[hmax] += fabs(fxc);
                } else {
                    nextH_s[hmin] += fxc; nextH_a[hmin] += fabs(fxc);
                    prevH_s[hmax] += fxa; prevH_a[hmax] += fabs(fxa);
                }
            } else if (cls == 1) {
                if (ha == hmin) {
                    nextV_s[hmin] += fxa; nextV_a[hmin] += fabs(fxa);
                    prevV_s[hmax] += fxc; prevV_a[hmax] += fabs(fxc);
                } else {
                    nextV_s[hmin] += fxc; nextV_a[hmin] += fabs(fxc);
                    prevV_s[hmax] += fxa; prevV_a[hmax] += fabs(fxa);
                }
            } else {
                if (ha == hmin) {
                    nextO_s[hmin] += fxa; nextO_a[hmin] += fabs(fxa);
                    prevO_s[hmax] += fxc; prevO_a[hmax] += fabs(fxc);
                } else {
                    nextO_s[hmin] += fxc; nextO_a[hmin] += fabs(fxc);
                    prevO_s[hmax] += fxa; prevO_a[hmax] += fabs(fxa);
                }
            }
            continue;
        }
        if (ha >= 0 && ha < HOP_MAX_TRACK) {
            oth_s[ha] += fxa; oth_a[ha] += fabs(fxa);
        }
        if (hc >= 0 && hc < HOP_MAX_TRACK) {
            oth_s[hc] += fxc; oth_a[hc] += fabs(fxc);
        }
    }

    fl = fopen(out_subpath("/report/ar13_layer_flow.csv"), "w");
    if (fl) {
        fprintf(fl,
                "hop,n,Fx_sphere_s,Fx_sphere_a,"
                "prevH_s,prevH_a,prevO_s,prevO_a,prevV_s,prevV_a,"
                "nextH_s,nextH_a,nextO_s,nextO_a,nextV_s,nextV_a,"
                "wH_s,wH_a,wO_s,wO_a,wV_s,wV_a,oth_s,oth_a,"
                "in_s,out_s,eta_sph_to_next\n");
        for (h = 0; h <= g_max_hop && h < HOP_MAX_TRACK; ++h) {
            double in_s, out_s, eta;
            if (nH[h] <= 0 && h > 0) continue;
            in_s = prevH_s[h] + prevO_s[h] + prevV_s[h];
            out_s = nextH_s[h] + nextO_s[h] + nextV_s[h];
            eta = 0.0;
            if (h + 1 < HOP_MAX_TRACK && sph_a[h] > 1e-30)
                eta = sph_a[h + 1] / sph_a[h];
            fprintf(fl,
                    "%d,%d,%.8e,%.8e,"
                    "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                    "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                    "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                    "%.8e,%.8e,%.8e\n",
                    h, nH[h], sph_s[h], sph_a[h],
                    prevH_s[h], prevH_a[h], prevO_s[h], prevO_a[h],
                    prevV_s[h], prevV_a[h],
                    nextH_s[h], nextH_a[h], nextO_s[h], nextO_a[h],
                    nextV_s[h], nextV_a[h],
                    wH_s[h], wH_a[h], wO_s[h], wO_a[h], wV_s[h], wV_a[h],
                    oth_s[h], oth_a[h], in_s, out_s, eta);
        }
        fclose(fl);
    }

    for (h = 0; h < g_max_hop && h + 1 < HOP_MAX_TRACK; ++h) {
        if (nH[h] <= 0 || nH[h + 1] <= 0) continue;
        if (sph_a[h] > 1e-30 && sph_a[h + 1] < 0.15 * sph_a[h]) {
            drop = h;
            break;
        }
    }
    if (drop < 0) drop = 1;

    in1 = prevH_s[1] + prevO_s[1] + prevV_s[1];
    outH = nextH_s[1];
    outO = nextO_s[1];
    outV = nextV_s[1];
    out_net = outH + outO + outV;
    best = nextO_a[1];
    cancel = "C12_O";
    if (nextH_a[1] > best) { best = nextH_a[1]; cancel = "C12_H"; }
    if (nextV_a[1] > best) { best = nextV_a[1]; cancel = "C12_V"; }
    if (wO_a[1] > best) { best = wO_a[1]; cancel = "W1_O"; }
    if (wH_a[1] > best) { best = wH_a[1]; cancel = "W1_H"; }
    if (oth_a[1] > best) { cancel = "OTHER"; }

    if (drop == 1 && nextO_a[1] >= nextH_a[1] && nextO_a[1] >= wH_a[1] * 0.5)
        mech = "AR13_HOP12_CANCELED_BY_C12O";
    else if (drop == 1 && wH_a[1] > nextO_a[1] && wH_a[1] > nextH_a[1])
        mech = "AR13_HOP12_CANCELED_BY_W1H";
    else if (drop == 1)
        mech = "AR13_HOP12_NET_DROP";
    else
        mech = "AR13_DROP_ELSEWHERE";

    fc = fopen(out_subpath("/report/ar13_hop1_budget.csv"), "w");
    if (fc) {
        fprintf(fc, "term,signed,abs\n");
        fprintf(fc, "in_C01_H,%.8e,%.8e\n", prevH_s[1], prevH_a[1]);
        fprintf(fc, "in_C01_O,%.8e,%.8e\n", prevO_s[1], prevO_a[1]);
        fprintf(fc, "in_C01_V,%.8e,%.8e\n", prevV_s[1], prevV_a[1]);
        fprintf(fc, "in_sum,%.8e,NA\n", in1);
        fprintf(fc, "W1_H,%.8e,%.8e\n", wH_s[1], wH_a[1]);
        fprintf(fc, "W1_O,%.8e,%.8e\n", wO_s[1], wO_a[1]);
        fprintf(fc, "W1_V,%.8e,%.8e\n", wV_s[1], wV_a[1]);
        fprintf(fc, "out_C12_H,%.8e,%.8e\n", outH, nextH_a[1]);
        fprintf(fc, "out_C12_O,%.8e,%.8e\n", outO, nextO_a[1]);
        fprintf(fc, "out_C12_V,%.8e,%.8e\n", outV, nextV_a[1]);
        fprintf(fc, "out_sum,%.8e,NA\n", out_net);
        fprintf(fc, "oth,%.8e,%.8e\n", oth_s[1], oth_a[1]);
        fprintf(fc, "sphere_net,%.8e,%.8e\n", sph_s[1], sph_a[1]);
        fprintf(fc, "hop2_sphere_abs,NA,%.8e\n", sph_a[2]);
        fprintf(fc, "eta_sph_1to2,%.8e,NA\n",
                (sph_a[1] > 1e-30) ? sph_a[2] / sph_a[1] : 0.0);
        fclose(fc);
    }

    fv = fopen(out_subpath("/report/ar13_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "step,%d\n", step);
        fprintf(fv, "load,%.8e\n", load);
        fprintf(fv, "drop_layer,%d\n", drop);
        fprintf(fv, "dominant_abs_on_hop1,%s\n", cancel);
        fprintf(fv, "C12O_abs_hop1,%.8e\n", nextO_a[1]);
        fprintf(fv, "C12H_abs_hop1,%.8e\n", nextH_a[1]);
        fprintf(fv, "W1H_abs,%.8e\n", wH_a[1]);
        fprintf(fv, "W1O_abs,%.8e\n", wO_a[1]);
        fprintf(fv, "in_signed_hop1,%.8e\n", in1);
        fprintf(fv, "out_signed_hop1,%.8e\n", out_net);
        fprintf(fv, "sph_abs_hop1,%.8e\n", sph_a[1]);
        fprintf(fv, "sph_abs_hop2,%.8e\n", sph_a[2]);
        fprintf(fv, "eta_sph_1to2,%.8e\n",
                (sph_a[1] > 1e-30) ? sph_a[2] / sph_a[1] : 0.0);
        fprintf(fv, "mechanism_verdict,%s\n", mech);
        fprintf(fv, "M2_judged,NO\n");
        fprintf(fv, "first_break_observe_only,YES\n");
        fprintf(fv, "first_break_bond,%d\n", fb_bond);
        fprintf(fv, "first_break_r_over_Rd,%.6f\n", fb_r_over_rd);
        fprintf(fv, "note,diag_only_no_topo\n");
        fclose(fv);
    }

    printf("[PhaseAR13] drop=%d hop1 in_s=%.3e out_s=%.3e "
           "|C12O|=%.3e |C12H|=%.3e |W1H|=%.3e |W1O|=%.3e "
           "sph1/2=%.3e/%.3e cancel=%s | %s\n",
           drop, in1, out_net, nextO_a[1], nextH_a[1], wH_a[1], wO_a[1],
           sph_a[1], sph_a[2], cancel, mech);
}

/* ---- AR15: loaded C12 Δu → du_n → fn → Fx (diag only, G0-A clone) ---- */
static void dump_ar15_fb_diag(int step, double load, int fb_bond, double fb_r_over_rd)
{
    FILE *fb, *fg, *fs, *fv;
    int b, i;
    int n_h = 0, n_o = 0, n_v = 0, n_w1h = 0;
    int n_h_ten = 0, n_h_comp = 0, n_o_ten = 0, n_o_comp = 0;
    int n_fn_match_dun_o = 0;
    int n_o_hop1_dom = 0;
    double sum_adun_h = 0, sum_adun_o = 0, sum_adun_v = 0, sum_adun_w1h = 0;
    double sum_fn_h = 0, sum_fn_o = 0;
    double sum_fx_h = 0, sum_afx_h = 0, sum_fx_o = 0, sum_afx_o = 0;
    double sum_fxout_o = 0, sum_afxout_o = 0;
    double L_fn = 0, R_fn = 0;
    double L_fx = 0, R_fx = 0;
    double L_dun = 0, R_dun = 0;
    int L_n = 0, R_n = 0, L_ten = 0, L_comp = 0, R_ten = 0, R_comp = 0;
    int g_n[16], g_ten[16], g_comp[16];
    double g_fn[16], g_dun[16], g_adun[16], g_fx[16], g_afx[16];
    double mean_adun_w1h, mean_adun_o, mean_adun_h, ratio_o, cancel_o;
    const char *mech;
    int L_ten_dom, R_ten_dom;
    const char *tag = g_ar16a ? "ar16a" : "ar15";
    char p_bonds[128], p_grp[128], p_cls[128], p_ver[128];

    if ((!g_ar15 && !g_ar16a) || !g_sx0 || !g_hop)
        return;
    snprintf(p_bonds, sizeof(p_bonds), "/report/%s_c12_bonds.csv", tag);
    snprintf(p_grp, sizeof(p_grp), "/report/%s_c12o_groups.csv", tag);
    snprintf(p_cls, sizeof(p_cls), "/report/%s_class_summary.csv", tag);
    snprintf(p_ver, sizeof(p_ver), "/report/%s_verdict.csv", tag);

    for (i = 0; i < 16; ++i) {
        g_n[i] = g_ten[i] = g_comp[i] = 0;
        g_fn[i] = g_dun[i] = g_adun[i] = g_fx[i] = g_afx[i] = 0.0;
    }

    fb = fopen(out_subpath(p_bonds), "w");
    if (fb)
        fprintf(fb,
                "bond,h1,h2,class,ang,inward,lateral,lr,ud,nx_sign,ny_sign,"
                "ux_h1,uy_h1,ux_h2,uy_h2,ux_out_h1,ux_out_h2,"
                "du_x,du_y,du_n,dun_from_h1,dun_from_h2,eng,fn,fx_h2,fx_out,"
                "fn_matches_dun,hop1_dom\n");

    for (b = 0; b < bond_num; ++b) {
        int a, c, ha, hc, h1, h2, hmin, hmax, cls, inward, lat, lr, ud, gi;
        int nx_s, ny_s, match, hop1_dom;
        double ang, dx, dy, dz, L, L0, nx0, ny0, nn;
        double ux1, uy1, ux2, uy2, sx1, sx2, uxo1, uxo2;
        double du_x, du_y, du_n, d1, d2, eng, fn, fx_h2, fx_out;
        if (bond_active[b] != BOND_ACTIVE && bond_break_step[b] != step)
            continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
        ha = g_hop[a];
        hc = g_hop[c];
        if (ha < 0 || hc < 0) continue;
        hmin = (ha < hc) ? ha : hc;
        hmax = (ha > hc) ? ha : hc;
        cls = at_edge_class_xy(g_sx0[a], g_sy0[a], g_sx0[c], g_sy0[c], &ang);
        if (hmin == 1 && hmax == 1 && cls == 0) {
            L0 = bond_L0[b];
            if (L0 < 1e-18) continue;
            nx0 = (g_sx0[c] - g_sx0[a]) / L0;
            ny0 = (g_sy0[c] - g_sy0[a]) / L0;
            du_n = ((sphere_x[c] - g_sx0[c]) - (sphere_x[a] - g_sx0[a])) * nx0 +
                   ((sphere_y[c] - g_sy0[c]) - (sphere_y[a] - g_sy0[a])) * ny0;
            n_w1h++;
            sum_adun_w1h += fabs(du_n);
            continue;
        }
        if (!(hmin == 1 && hmax == 2))
            continue;
        h1 = (ha == 1) ? a : c;
        h2 = (ha == 2) ? a : c;
        L0 = bond_L0[b];
        if (L0 < 1e-18) continue;
        nx0 = (g_sx0[h2] - g_sx0[h1]) / L0;
        ny0 = (g_sy0[h2] - g_sy0[h1]) / L0;
        nn = sqrt(nx0 * nx0 + ny0 * ny0);
        if (nn > 1e-12) { nx0 /= nn; ny0 /= nn; }
        ux1 = sphere_x[h1] - g_sx0[h1];
        uy1 = sphere_y[h1] - g_sy0[h1];
        ux2 = sphere_x[h2] - g_sx0[h2];
        uy2 = sphere_y[h2] - g_sy0[h2];
        sx1 = (g_sx0[h1] >= 0.0) ? 1.0 : -1.0;
        sx2 = (g_sx0[h2] >= 0.0) ? 1.0 : -1.0;
        if (fabs(g_sx0[h1]) < 1e-15) sx1 = 1.0;
        if (fabs(g_sx0[h2]) < 1e-15) sx2 = 1.0;
        uxo1 = ux1 * sx1;
        uxo2 = ux2 * sx2;
        du_x = ux2 - ux1;
        du_y = uy2 - uy1;
        du_n = du_x * nx0 + du_y * ny0;
        d1 = -(ux1 * nx0 + uy1 * ny0);
        d2 = ux2 * nx0 + uy2 * ny0;
        dx = sphere_x[h2] - sphere_x[h1];
        dy = sphere_y[h2] - sphere_y[h1];
        L = sqrt(dx * dx + dy * dy);
        eng = L - L0;
        fn = bond_fn[b];
        {
            double Lcur, nxa, fxa, fxc;
            dx = sphere_x[a] - sphere_x[c];
            dy = sphere_y[a] - sphere_y[c];
            dz = sphere_z[a] - sphere_z[c];
            Lcur = sqrt(dx * dx + dy * dy + dz * dz);
            nxa = (Lcur > 1e-30) ? dx / Lcur : 0.0;
            fxa = -fn * nxa;
            fxc = fn * nxa;
            fx_h2 = (ha == 2) ? fxa : fxc;
        }
        fx_out = fx_h2 * sx2;
        inward = (fabs(g_sy0[h2]) + 1e-30 < fabs(g_sy0[h1])) ? 1 : 0;
        lat = (fabs(g_sy0[h2] - g_sy0[h1]) < 0.25 * g_pack_sp) ? 1 : 0;
        lr = (0.5 * (g_sx0[h1] + g_sx0[h2]) >= 0.0) ? 1 : 0;
        ud = (0.5 * (g_sy0[h1] + g_sy0[h2]) >= 0.0) ? 1 : 0;
        nx_s = (nx0 >= 0.0) ? 1 : 0;
        ny_s = (ny0 >= 0.0) ? 1 : 0;
        match = ((fn > 0.0 && du_n > 0.0) || (fn < 0.0 && du_n < 0.0) ||
                 (fabs(fn) < 1e-20 && fabs(du_n) < 1e-20)) ? 1 : 0;
        hop1_dom = (fabs(d1) >= fabs(d2)) ? 1 : 0;
        if (fb)
            fprintf(fb,
                    "%d,%d,%d,%s,%.4f,%d,%d,%s,%s,%d,%d,"
                    "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                    "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                    "%d,%d\n",
                    b, h1, h2,
                    (cls == 0) ? "H" : ((cls == 1) ? "V" : "O"),
                    ang, inward, lat,
                    lr ? "R" : "L", ud ? "U" : "D", nx_s, ny_s,
                    ux1, uy1, ux2, uy2, uxo1, uxo2,
                    du_x, du_y, du_n, d1, d2, eng, fn, fx_h2, fx_out,
                    match, hop1_dom);

        if (cls == 0) {
            n_h++;
            sum_adun_h += fabs(du_n);
            sum_fn_h += fn;
            sum_fx_h += fx_h2;
            sum_afx_h += fabs(fx_h2);
            if (fn > 0.0) n_h_ten++;
            else if (fn < 0.0) n_h_comp++;
        } else if (cls == 1) {
            n_v++;
            sum_adun_v += fabs(du_n);
        } else {
            n_o++;
            sum_adun_o += fabs(du_n);
            sum_fn_o += fn;
            sum_fx_o += fx_h2;
            sum_afx_o += fabs(fx_h2);
            sum_fxout_o += fx_out;
            sum_afxout_o += fabs(fx_out);
            if (fn > 0.0) n_o_ten++;
            else if (fn < 0.0) n_o_comp++;
            if (match) n_fn_match_dun_o++;
            if (hop1_dom) n_o_hop1_dom++;
            if (lr) {
                R_n++; R_fn += fn;
                R_fx += fx_h2;
                R_dun += du_n;
                if (fn > 0.0) R_ten++;
                else if (fn < 0.0) R_comp++;
            } else {
                L_n++; L_fn += fn;
                L_fx += fx_h2;
                L_dun += du_n;
                if (fn > 0.0) L_ten++;
                else if (fn < 0.0) L_comp++;
            }
            gi = (lr << 3) | (ud << 2) | (nx_s << 1) | ny_s;
            g_n[gi]++;
            g_fn[gi] += fn;
            g_dun[gi] += du_n;
            g_adun[gi] += fabs(du_n);
            g_fx[gi] += fx_h2;
            g_afx[gi] += fabs(fx_h2);
            if (fn > 0.0) g_ten[gi]++;
            else if (fn < 0.0) g_comp[gi]++;
        }
    }
    if (fb) fclose(fb);

    fg = fopen(out_subpath(p_grp), "w");
    if (fg) {
        fprintf(fg, "lr,ud,nx_sign,ny_sign,n,n_ten,n_comp,sum_fn,sum_du_n,"
                    "mean_abs_du_n,sum_Fx,sum_abs_Fx\n");
        for (i = 0; i < 16; ++i) {
            if (g_n[i] <= 0) continue;
            fprintf(fg, "%s,%s,%d,%d,%d,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                    (i & 8) ? "R" : "L", (i & 4) ? "U" : "D",
                    (i & 2) ? 1 : 0, (i & 1) ? 1 : 0,
                    g_n[i], g_ten[i], g_comp[i], g_fn[i], g_dun[i],
                    g_adun[i] / (double)g_n[i], g_fx[i], g_afx[i]);
        }
        fclose(fg);
    }

    mean_adun_w1h = n_w1h ? sum_adun_w1h / (double)n_w1h : 0.0;
    mean_adun_o = n_o ? sum_adun_o / (double)n_o : 0.0;
    mean_adun_h = n_h ? sum_adun_h / (double)n_h : 0.0;
    ratio_o = (mean_adun_w1h > 1e-30) ? mean_adun_o / mean_adun_w1h : 0.0;
    cancel_o = (sum_afx_o > 1e-30) ? fabs(sum_fx_o) / sum_afx_o : 0.0;
    L_ten_dom = (L_n > 0 && L_ten > L_comp) ? 1 : 0;
    R_ten_dom = (R_n > 0 && R_ten > R_comp) ? 1 : 0;

    if (g_ar16a) {
        if (n_o <= 0)
            mech = "AR16A_NO_C12O";
        else if (n_o_ten > n_o_comp && sum_fn_o > 0.0 && sum_fxout_o > 0.0)
            mech = "AR16A_C12O_FLIP_TO_TENSION";
        else if (n_o_ten > n_o_comp)
            mech = "AR16A_PARTIAL_FLIP";
        else
            mech = "AR16A_STILL_COMPRESSION";
    } else if (n_o <= 0)
        mech = "AR15_NO_C12O";
    else if (ratio_o < 0.05)
        mech = "AR15_NO_INTERLAYER_DU";
    else if (L_n > 0 && R_n > 0 && L_ten_dom == R_ten_dom && cancel_o < 0.15)
        mech = "AR15_GEOM_DIR_CANCEL";
    else if (L_n > 0 && R_n > 0 && L_ten_dom != R_ten_dom)
        mech = "AR15_KINEMATIC_SIGN_FLIP";
    else
        mech = "AR15_MIXED_CANCEL";

    fs = fopen(out_subpath(p_cls), "w");
    if (fs) {
        fprintf(fs, "class,n,n_ten,n_comp,mean_abs_du_n,sum_fn,sum_Fx,sum_abs_Fx\n");
        fprintf(fs, "C12_H,%d,%d,%d,%.8e,%.8e,%.8e,%.8e\n",
                n_h, n_h_ten, n_h_comp, mean_adun_h, sum_fn_h, sum_fx_h, sum_afx_h);
        fprintf(fs, "C12_O,%d,%d,%d,%.8e,%.8e,%.8e,%.8e\n",
                n_o, n_o_ten, n_o_comp, mean_adun_o, sum_fn_o, sum_fx_o, sum_afx_o);
        fprintf(fs, "C12_V,%d,0,0,%.8e,0,0,0\n",
                n_v, n_v ? sum_adun_v / (double)n_v : 0.0);
        fprintf(fs, "W1_H,%d,0,0,%.8e,0,0,0\n", n_w1h, mean_adun_w1h);
        fclose(fs);
    }

    {
        double ux1 = 0, ux2 = 0, ux3 = 0, uxc = 0;
        double n1 = 0, n2 = 0, n3 = 0, nc = 0;
        double sum_fn_ch = 0, sum_afn_ch = 0;
        int n_ch = 0, n_ch_ten = 0, n_ch_comp = 0;
        if (g_ar16a) {
            for (i = 0; i < sphere_num; ++i) {
                double sx, r0, uxo;
                int hh;
                if (sphere_motion_mode[i] != MOTION_FREE) continue;
                hh = g_hop[i];
                sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
                if (fabs(g_sx0[i]) < 1e-15) sx = 1.0;
                uxo = (sphere_x[i] - g_sx0[i]) * sx;
                if (hh == 1) { ux1 += uxo; n1 += 1.0; }
                else if (hh == 2) { ux2 += uxo; n2 += 1.0; }
                else if (hh == 3) { ux3 += uxo; n3 += 1.0; }
                r0 = sqrt(g_sx0[i] * g_sx0[i] + g_sy0[i] * g_sy0[i]);
                if (r0 < 0.015 && fabs(g_sx0[i]) < 0.0075) {
                    uxc += uxo;
                    nc += 1.0;
                }
            }
            if (n1 > 0) ux1 /= n1;
            if (n2 > 0) ux2 /= n2;
            if (n3 > 0) ux3 /= n3;
            if (nc > 0) uxc /= nc;
            for (b = 0; b < bond_num; ++b) {
                int a, c, cls;
                double r0a, r0c, fn;
                if (bond_active[b] != BOND_ACTIVE && bond_break_step[b] != step)
                    continue;
                a = bond_sphereA[b];
                c = bond_sphereB[b];
                if (a < 0 || c < 0) continue;
                r0a = sqrt(g_sx0[a] * g_sx0[a] + g_sy0[a] * g_sy0[a]);
                r0c = sqrt(g_sx0[c] * g_sx0[c] + g_sy0[c] * g_sy0[c]);
                if (!(r0a < 0.015 && fabs(g_sx0[a]) < 0.0075 &&
                      r0c < 0.015 && fabs(g_sx0[c]) < 0.0075))
                    continue;
                cls = at_edge_class_xy(g_sx0[a], g_sy0[a], g_sx0[c], g_sy0[c], NULL);
                if (cls != 0) continue;
                fn = bond_fn[b];
                n_ch++;
                sum_fn_ch += fn;
                sum_afn_ch += fabs(fn);
                if (fn > 0.0) n_ch_ten++;
                else if (fn < 0.0) n_ch_comp++;
            }
        }

    fv = fopen(out_subpath(p_ver), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "step,%d\n", step);
        fprintf(fv, "load,%.8e\n", load);
        fprintf(fv, "n_c12_H,%d\n", n_h);
        fprintf(fv, "n_c12_O,%d\n", n_o);
        fprintf(fv, "n_c12_V,%d\n", n_v);
        fprintf(fv, "n_w1h,%d\n", n_w1h);
        fprintf(fv, "C12H_ten_comp,%d/%d\n", n_h_ten, n_h_comp);
        fprintf(fv, "C12O_ten_comp,%d/%d\n", n_o_ten, n_o_comp);
        fprintf(fv, "mean_abs_du_n_C12H,%.8e\n", mean_adun_h);
        fprintf(fv, "mean_abs_du_n_C12O,%.8e\n", mean_adun_o);
        fprintf(fv, "mean_abs_du_n_W1H,%.8e\n", mean_adun_w1h);
        fprintf(fv, "du_n_ratio_C12O_over_W1H,%.6f\n", ratio_o);
        fprintf(fv, "C12O_sum_Fx,%.8e\n", sum_fx_o);
        fprintf(fv, "C12O_sum_abs_Fx,%.8e\n", sum_afx_o);
        fprintf(fv, "C12O_cancel_ratio,%.6f\n", cancel_o);
        fprintf(fv, "C12O_sum_fx_out,%.8e\n", sum_fxout_o);
        fprintf(fv, "C12O_sum_abs_fx_out,%.8e\n", sum_afxout_o);
        fprintf(fv, "C12O_fn_matches_dun,%d/%d\n", n_fn_match_dun_o, n_o);
        fprintf(fv, "C12O_hop1_dom,%d/%d\n", n_o_hop1_dom, n_o);
        fprintf(fv, "C12O_L_n_ten_comp,%d/%d/%d\n", L_n, L_ten, L_comp);
        fprintf(fv, "C12O_R_n_ten_comp,%d/%d/%d\n", R_n, R_ten, R_comp);
        fprintf(fv, "C12O_L_sum_fn,%.8e\n", L_fn);
        fprintf(fv, "C12O_R_sum_fn,%.8e\n", R_fn);
        fprintf(fv, "C12O_L_sum_Fx,%.8e\n", L_fx);
        fprintf(fv, "C12O_R_sum_Fx,%.8e\n", R_fx);
        fprintf(fv, "C12O_L_mean_du_n,%.8e\n", L_n ? L_dun / (double)L_n : 0.0);
        fprintf(fv, "C12O_R_mean_du_n,%.8e\n", R_n ? R_dun / (double)R_n : 0.0);
        fprintf(fv, "C12H_sum_Fx,%.8e\n", sum_fx_h);
        fprintf(fv, "C12H_sum_abs_Fx,%.8e\n", sum_afx_h);
        if (g_ar16a) {
            fprintf(fv, "alpha,%.6f\n", g_ar16a_alpha);
            fprintf(fv, "eps_hop1,%.8e\n", g_ar16a_eps1);
            fprintf(fv, "ux_hop1,%.8e\n", ux1);
            fprintf(fv, "ux_hop2,%.8e\n", ux2);
            fprintf(fv, "ux_hop3,%.8e\n", ux3);
            fprintf(fv, "ux_center,%.8e\n", uxc);
            fprintf(fv, "ar15_ux_hop2_ref,5.10021605e-11\n");
            fprintf(fv, "ar15_C12O_fx_out_ref,-3.85750323e+03\n");
            fprintf(fv, "center_H_n,%d\n", n_ch);
            fprintf(fv, "center_H_ten_comp,%d/%d\n", n_ch_ten, n_ch_comp);
            fprintf(fv, "center_H_sum_fn,%.8e\n", sum_fn_ch);
            fprintf(fv, "center_H_sum_abs_fn,%.8e\n", sum_afn_ch);
            fprintf(fv, "note,kinematic_map_hop2_only_no_topo\n");
        } else {
            fprintf(fv, "note,diag_only_no_topo_no_lambda\n");
        }
        fprintf(fv, "mechanism_verdict,%s\n", mech);
        fprintf(fv, "M2_judged,NO\n");
        fprintf(fv, "first_break_observe_only,YES\n");
        fprintf(fv, "first_break_bond,%d\n", fb_bond);
        fprintf(fv, "first_break_r_over_Rd,%.6f\n", fb_r_over_rd);
        fclose(fv);
    }

    if (g_ar16a)
        printf("[PhaseAR16A] alpha=%.2f eps1=%.3e ux1/2/3/c=%.3e/%.3e/%.3e/%.3e "
               "C12O ten/comp=%d/%d fx_out=%.3e | %s\n",
               g_ar16a_alpha, g_ar16a_eps1, ux1, ux2, ux3, uxc,
               n_o_ten, n_o_comp, sum_fxout_o, mech);
    else
        printf("[PhaseAR15] C12 H/O/V=%d/%d/%d tenO=%d/%d dunH/O/w1H=%.3e/%.3e/%.3e "
               "ratio=%.3f |Fx|O s/a=%.3e/%.3e L %d t/c=%d/%d R %d t/c=%d/%d | %s\n",
               n_h, n_o, n_v, n_o_ten, n_o_comp,
               mean_adun_h, mean_adun_o, mean_adun_w1h, ratio_o,
               sum_fx_o, sum_afx_o,
               L_n, L_ten, L_comp, R_n, R_ten, R_comp, mech);
    }
}

/* ---- AR17: C12-O du_x / du_y split (natural load, no hop2 map) ---- */
static void dump_ar17_fb_diag(int step, double load, int fb_bond, double fb_r_over_rd)
{
    FILE *fb, *fs, *fv;
    int b, i, n_o = 0, n_y_dom = 0, n_cx_pos = 0, n_cy_neg = 0, n_dun_neg = 0;
    int L_n = 0, R_n = 0;
    double sum_dx = 0, sum_dy = 0, sum_cx = 0, sum_cy = 0, sum_dn = 0;
    double sum_acx = 0, sum_acy = 0, sum_adn = 0;
    double L_cx = 0, L_cy = 0, L_dn = 0, R_cx = 0, R_cy = 0, R_dn = 0;
    double ux1 = 0, ux2 = 0, uy1 = 0, uy2 = 0, uy1c = 0, uy2c = 0;
    double n1 = 0, n2 = 0, fx2 = 0, afx2 = 0;
    double mean_cx, mean_cy, mean_dn, mean_acx, mean_acy;
    const char *mech;

    if (!g_ar17 || !g_sx0 || !g_hop)
        return;

    fb = fopen(out_subpath("/report/ar17_c12o_du_split.csv"), "w");
    if (fb)
        fprintf(fb,
                "bond,h1,h2,lr,nx,ny,du_x,du_y,contrib_x,contrib_y,du_n,fn,"
                "ux_h1,uy_h1,ux_h2,uy_h2,y_dom,cx_pos,cy_neg\n");

    for (b = 0; b < bond_num; ++b) {
        int a, c, ha, hc, h1, h2, hmin, hmax, cls, lr, y_dom, cx_pos, cy_neg;
        double ang, L0, nx0, ny0, nn, ux1b, uy1b, ux2b, uy2b;
        double du_x, du_y, cx, cy, du_n, fn;
        if (bond_active[b] != BOND_ACTIVE && bond_break_step[b] != step)
            continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
        ha = g_hop[a];
        hc = g_hop[c];
        if (ha < 0 || hc < 0) continue;
        hmin = (ha < hc) ? ha : hc;
        hmax = (ha > hc) ? ha : hc;
        if (!(hmin == 1 && hmax == 2)) continue;
        cls = at_edge_class_xy(g_sx0[a], g_sy0[a], g_sx0[c], g_sy0[c], &ang);
        if (cls != 2) continue;
        h1 = (ha == 1) ? a : c;
        h2 = (ha == 2) ? a : c;
        L0 = bond_L0[b];
        if (L0 < 1e-18) continue;
        nx0 = (g_sx0[h2] - g_sx0[h1]) / L0;
        ny0 = (g_sy0[h2] - g_sy0[h1]) / L0;
        nn = sqrt(nx0 * nx0 + ny0 * ny0);
        if (nn > 1e-12) { nx0 /= nn; ny0 /= nn; }
        ux1b = sphere_x[h1] - g_sx0[h1];
        uy1b = sphere_y[h1] - g_sy0[h1];
        ux2b = sphere_x[h2] - g_sx0[h2];
        uy2b = sphere_y[h2] - g_sy0[h2];
        du_x = ux2b - ux1b;
        du_y = uy2b - uy1b;
        cx = du_x * nx0;
        cy = du_y * ny0;
        du_n = cx + cy;
        fn = bond_fn[b];
        lr = (0.5 * (g_sx0[h1] + g_sx0[h2]) >= 0.0) ? 1 : 0;
        y_dom = (fabs(cy) > fabs(cx) && du_n < 0.0) ? 1 : 0;
        cx_pos = (cx > 0.0) ? 1 : 0;
        cy_neg = (cy < 0.0) ? 1 : 0;
        if (fb)
            fprintf(fb,
                    "%d,%d,%d,%s,%.6f,%.6f,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                    "%.8e,%.8e,%.8e,%.8e,%d,%d,%d\n",
                    b, h1, h2, lr ? "R" : "L", nx0, ny0,
                    du_x, du_y, cx, cy, du_n, fn,
                    ux1b, uy1b, ux2b, uy2b, y_dom, cx_pos, cy_neg);
        n_o++;
        sum_dx += du_x; sum_dy += du_y;
        sum_cx += cx; sum_cy += cy; sum_dn += du_n;
        sum_acx += fabs(cx); sum_acy += fabs(cy); sum_adn += fabs(du_n);
        if (y_dom) n_y_dom++;
        if (cx_pos) n_cx_pos++;
        if (cy_neg) n_cy_neg++;
        if (du_n < 0.0) n_dun_neg++;
        if (lr) {
            R_n++; R_cx += cx; R_cy += cy; R_dn += du_n;
        } else {
            L_n++; L_cx += cx; L_cy += cy; L_dn += du_n;
        }
    }
    if (fb) fclose(fb);

    for (i = 0; i < sphere_num; ++i) {
        double sx, sy, uxo, uyo, uyc;
        int hh;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        hh = g_hop[i];
        if (hh != 1 && hh != 2) continue;
        sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
        if (fabs(g_sx0[i]) < 1e-15) sx = 1.0;
        sy = (g_sy0[i] >= 0.0) ? 1.0 : -1.0;
        if (fabs(g_sy0[i]) < 1e-15) sy = 1.0;
        uxo = (sphere_x[i] - g_sx0[i]) * sx;
        uyo = sphere_y[i] - g_sy0[i];
        uyc = -uyo * sy; /* >0 toward equator */
        if (hh == 1) {
            ux1 += uxo; uy1 += uyo; uy1c += uyc; n1 += 1.0;
        } else {
            ux2 += uxo; uy2 += uyo; uy2c += uyc; n2 += 1.0;
            fx2 += sphere_fx[i];
            afx2 += fabs(sphere_fx[i]);
        }
    }
    if (n1 > 0) { ux1 /= n1; uy1 /= n1; uy1c /= n1; }
    if (n2 > 0) { ux2 /= n2; uy2 /= n2; uy2c /= n2; }

    mean_cx = n_o ? sum_cx / (double)n_o : 0.0;
    mean_cy = n_o ? sum_cy / (double)n_o : 0.0;
    mean_dn = n_o ? sum_dn / (double)n_o : 0.0;
    mean_acx = n_o ? sum_acx / (double)n_o : 0.0;
    mean_acy = n_o ? sum_acy / (double)n_o : 0.0;

    if (n_o <= 0)
        mech = "AR17_NO_C12O";
    else if (mean_cx <= 0.0 && mean_acx < 0.20 * (mean_acy + 1e-30))
        mech = "AR17_HORIZ_NOT_ESTABLISHED";
    else if (mean_cx > 0.0 && mean_cy < 0.0 && mean_dn < 0.0)
        mech = "AR17_HORIZ_OPEN_BURIED_BY_Y";
    else if (mean_acy > mean_acx && mean_dn < 0.0)
        mech = "AR17_Y_DOMINATES";
    else if (mean_cx <= 0.0)
        mech = "AR17_HORIZ_NOT_ESTABLISHED";
    else
        mech = "AR17_Y_DOMINATES";

    fs = fopen(out_subpath("/report/ar17_side_summary.csv"), "w");
    if (fs) {
        fprintf(fs, "side,n,mean_du_x,mean_du_y,mean_contrib_x,mean_contrib_y,"
                    "mean_du_n\n");
        fprintf(fs, "ALL,%d,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                n_o,
                n_o ? sum_dx / (double)n_o : 0.0,
                n_o ? sum_dy / (double)n_o : 0.0,
                mean_cx, mean_cy, mean_dn);
        fprintf(fs, "L,%d,NA,NA,%.8e,%.8e,%.8e\n",
                L_n,
                L_n ? L_cx / (double)L_n : 0.0,
                L_n ? L_cy / (double)L_n : 0.0,
                L_n ? L_dn / (double)L_n : 0.0);
        fprintf(fs, "R,%d,NA,NA,%.8e,%.8e,%.8e\n",
                R_n,
                R_n ? R_cx / (double)R_n : 0.0,
                R_n ? R_cy / (double)R_n : 0.0,
                R_n ? R_dn / (double)R_n : 0.0);
        fclose(fs);
    }

    fv = fopen(out_subpath("/report/ar17_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "step,%d\n", step);
        fprintf(fv, "load,%.8e\n", load);
        fprintf(fv, "n_c12_O,%d\n", n_o);
        fprintf(fv, "n_y_dom,%d\n", n_y_dom);
        fprintf(fv, "n_contrib_x_pos,%d\n", n_cx_pos);
        fprintf(fv, "n_contrib_y_neg,%d\n", n_cy_neg);
        fprintf(fv, "n_du_n_neg,%d\n", n_dun_neg);
        fprintf(fv, "mean_du_x,%.8e\n", n_o ? sum_dx / (double)n_o : 0.0);
        fprintf(fv, "mean_du_y,%.8e\n", n_o ? sum_dy / (double)n_o : 0.0);
        fprintf(fv, "mean_contrib_x,%.8e\n", mean_cx);
        fprintf(fv, "mean_contrib_y,%.8e\n", mean_cy);
        fprintf(fv, "mean_du_n,%.8e\n", mean_dn);
        fprintf(fv, "mean_abs_contrib_x,%.8e\n", mean_acx);
        fprintf(fv, "mean_abs_contrib_y,%.8e\n", mean_acy);
        fprintf(fv, "L_n,%d\n", L_n);
        fprintf(fv, "L_mean_contrib_x,%.8e\n", L_n ? L_cx / (double)L_n : 0.0);
        fprintf(fv, "L_mean_contrib_y,%.8e\n", L_n ? L_cy / (double)L_n : 0.0);
        fprintf(fv, "L_mean_du_n,%.8e\n", L_n ? L_dn / (double)L_n : 0.0);
        fprintf(fv, "R_n,%d\n", R_n);
        fprintf(fv, "R_mean_contrib_x,%.8e\n", R_n ? R_cx / (double)R_n : 0.0);
        fprintf(fv, "R_mean_contrib_y,%.8e\n", R_n ? R_cy / (double)R_n : 0.0);
        fprintf(fv, "R_mean_du_n,%.8e\n", R_n ? R_dn / (double)R_n : 0.0);
        fprintf(fv, "hop1_ux_out,%.8e\n", ux1);
        fprintf(fv, "hop1_uy,%.8e\n", uy1);
        fprintf(fv, "hop1_uy_close,%.8e\n", uy1c);
        fprintf(fv, "hop2_ux_out,%.8e\n", ux2);
        fprintf(fv, "hop2_uy,%.8e\n", uy2);
        fprintf(fv, "hop2_uy_close,%.8e\n", uy2c);
        fprintf(fv, "hop2_Fx_signed,%.8e\n", fx2);
        fprintf(fv, "hop2_Fx_abs,%.8e\n", afx2);
        fprintf(fv, "eta_ux_2over1,%.6f\n",
                (fabs(ux1) > 1e-30) ? ux2 / ux1 : 0.0);
        fprintf(fv, "mechanism_verdict,%s\n", mech);
        fprintf(fv, "M2_judged,NO\n");
        fprintf(fv, "first_break_observe_only,YES\n");
        fprintf(fv, "first_break_bond,%d\n", fb_bond);
        fprintf(fv, "first_break_r_over_Rd,%.6f\n", fb_r_over_rd);
        fprintf(fv, "note,natural_load_no_map_no_topo\n");
        fclose(fv);
    }

    printf("[PhaseAR17] C12O n=%d y_dom=%d cx+ =%d cy-=%d "
           "mean cx/cy/dn=%.3e/%.3e/%.3e ux1/2=%.3e/%.3e uy_c1/2=%.3e/%.3e "
           "Fx2 s/a=%.3e/%.3e | %s\n",
           n_o, n_y_dom, n_cx_pos, n_cy_neg,
           mean_cx, mean_cy, mean_dn, ux1, ux2, uy1c, uy2c,
           fx2, afx2, mech);
}

/* ---- AR18-A: hop1 uy=0 control (natural ux, no hop2 map) ---- */
static void dump_ar18a_fb_diag(int step, double load, int fb_bond, double fb_r_over_rd)
{
    FILE *fb, *fv;
    int b, i;
    int n_c01 = 0, n_c01_ten = 0, n_c01_comp = 0;
    int n_o = 0, n_o_ten = 0, n_o_comp = 0;
    double sum_c01_dn = 0, sum_cx = 0, sum_cy = 0, sum_dn = 0;
    double ux1 = 0, ux2 = 0, uxc = 0, uy1c = 0, uy2c = 0;
    double n1 = 0, n2 = 0, nc = 0;
    double sum_fn_ch = 0;
    int n_ch = 0, n_ch_ten = 0, n_ch_comp = 0;
    double mean_c01, mean_cx, mean_cy, mean_dn, eta;
    const char *mech;
    const double ar17_ux2 = 5.10021605e-11;
    const double ar17_dn = -5.89621030e-08;

    if (!g_ar18a || !g_sx0 || !g_hop)
        return;

    fb = fopen(out_subpath("/report/ar18a_c12o_du_split.csv"), "w");
    if (fb)
        fprintf(fb, "bond,h1,h2,lr,nx,ny,du_x,du_y,contrib_x,contrib_y,du_n,fn\n");

    for (b = 0; b < bond_num; ++b) {
        int a, c, ha, hc, hmin, hmax, cls, att, h1, h2, lr;
        double ang, L0, nx0, ny0, nn, du_n, cx, cy, du_x, du_y, fn;
        if (bond_active[b] != BOND_ACTIVE && bond_break_step[b] != step)
            continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0) continue;
        ha = g_hop[a];
        hc = g_hop[c];
        if (ha < 0 || hc < 0) continue;
        hmin = (ha < hc) ? ha : hc;
        hmax = (ha > hc) ? ha : hc;
        cls = at_edge_class_xy(g_sx0[a], g_sy0[a], g_sx0[c], g_sy0[c], &ang);
        L0 = bond_L0[b];
        if (L0 < 1e-18) continue;
        if (hmin == 0 && hmax == 1) {
            att = (ha == 0) ? a : c;
            h1 = (ha == 1) ? a : c;
            nx0 = (g_sx0[h1] - g_sx0[att]) / L0;
            ny0 = (g_sy0[h1] - g_sy0[att]) / L0;
            nn = sqrt(nx0 * nx0 + ny0 * ny0);
            if (nn > 1e-12) { nx0 /= nn; ny0 /= nn; }
            du_n = ((sphere_x[h1] - g_sx0[h1]) - (sphere_x[att] - g_sx0[att])) * nx0 +
                   ((sphere_y[h1] - g_sy0[h1]) - (sphere_y[att] - g_sy0[att])) * ny0;
            n_c01++;
            sum_c01_dn += du_n;
            fn = bond_fn[b];
            if (fn > 0.0) n_c01_ten++;
            else if (fn < 0.0) n_c01_comp++;
            continue;
        }
        if (!(hmin == 1 && hmax == 2) || cls != 2)
            continue;
        h1 = (ha == 1) ? a : c;
        h2 = (ha == 2) ? a : c;
        nx0 = (g_sx0[h2] - g_sx0[h1]) / L0;
        ny0 = (g_sy0[h2] - g_sy0[h1]) / L0;
        nn = sqrt(nx0 * nx0 + ny0 * ny0);
        if (nn > 1e-12) { nx0 /= nn; ny0 /= nn; }
        du_x = (sphere_x[h2] - g_sx0[h2]) - (sphere_x[h1] - g_sx0[h1]);
        du_y = (sphere_y[h2] - g_sy0[h2]) - (sphere_y[h1] - g_sy0[h1]);
        cx = du_x * nx0;
        cy = du_y * ny0;
        du_n = cx + cy;
        fn = bond_fn[b];
        lr = (0.5 * (g_sx0[h1] + g_sx0[h2]) >= 0.0) ? 1 : 0;
        if (fb)
            fprintf(fb, "%d,%d,%d,%s,%.6f,%.6f,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                    b, h1, h2, lr ? "R" : "L", nx0, ny0,
                    du_x, du_y, cx, cy, du_n, fn);
        n_o++;
        sum_cx += cx; sum_cy += cy; sum_dn += du_n;
        if (fn > 0.0) n_o_ten++;
        else if (fn < 0.0) n_o_comp++;
    }
    if (fb) fclose(fb);

    for (i = 0; i < sphere_num; ++i) {
        double sx, sy, uxo, uyc, r0;
        int hh;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        hh = g_hop[i];
        sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
        if (fabs(g_sx0[i]) < 1e-15) sx = 1.0;
        sy = (g_sy0[i] >= 0.0) ? 1.0 : -1.0;
        if (fabs(g_sy0[i]) < 1e-15) sy = 1.0;
        uxo = (sphere_x[i] - g_sx0[i]) * sx;
        uyc = -(sphere_y[i] - g_sy0[i]) * sy;
        if (hh == 1) { ux1 += uxo; uy1c += uyc; n1 += 1.0; }
        else if (hh == 2) { ux2 += uxo; uy2c += uyc; n2 += 1.0; }
        r0 = sqrt(g_sx0[i] * g_sx0[i] + g_sy0[i] * g_sy0[i]);
        if (r0 < 0.015 && fabs(g_sx0[i]) < 0.0075) {
            uxc += uxo;
            nc += 1.0;
        }
    }
    if (n1 > 0) { ux1 /= n1; uy1c /= n1; }
    if (n2 > 0) { ux2 /= n2; uy2c /= n2; }
    if (nc > 0) uxc /= nc;

    for (b = 0; b < bond_num; ++b) {
        int a, c, cls;
        double r0a, r0c, fn;
        if (bond_active[b] != BOND_ACTIVE && bond_break_step[b] != step)
            continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0) continue;
        r0a = sqrt(g_sx0[a] * g_sx0[a] + g_sy0[a] * g_sy0[a]);
        r0c = sqrt(g_sx0[c] * g_sx0[c] + g_sy0[c] * g_sy0[c]);
        if (!(r0a < 0.015 && fabs(g_sx0[a]) < 0.0075 &&
              r0c < 0.015 && fabs(g_sx0[c]) < 0.0075))
            continue;
        cls = at_edge_class_xy(g_sx0[a], g_sy0[a], g_sx0[c], g_sy0[c], NULL);
        if (cls != 0) continue;
        fn = bond_fn[b];
        n_ch++;
        sum_fn_ch += fn;
        if (fn > 0.0) n_ch_ten++;
        else if (fn < 0.0) n_ch_comp++;
    }

    mean_c01 = n_c01 ? sum_c01_dn / (double)n_c01 : 0.0;
    mean_cx = n_o ? sum_cx / (double)n_o : 0.0;
    mean_cy = n_o ? sum_cy / (double)n_o : 0.0;
    mean_dn = n_o ? sum_dn / (double)n_o : 0.0;
    eta = (fabs(ux1) > 1e-30) ? ux2 / ux1 : 0.0;

    if (n_o <= 0)
        mech = "AR18A_NO_C12O";
    else if ((mean_dn > 0.0 || n_o_ten > n_o_comp) &&
             ux2 > 10.0 * ar17_ux2 && uxc > 1.0e-11)
        mech = "AR18A_C12O_FLIP_AND_CHAIN";
    else if (mean_dn > 0.0 || n_o_ten > n_o_comp)
        mech = "AR18A_C12O_FLIP_HOP2_STILL";
    else if (ux2 > 10.0 * ar17_ux2)
        mech = "AR18A_HOP2_UX_C12O_STILL_COMP";
    else
        mech = "AR18A_STILL_COMPRESSION";

    fv = fopen(out_subpath("/report/ar18a_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "step,%d\n", step);
        fprintf(fv, "load,%.8e\n", load);
        fprintf(fv, "C01_n,%d\n", n_c01);
        fprintf(fv, "C01_ten_comp,%d/%d\n", n_c01_ten, n_c01_comp);
        fprintf(fv, "C01_mean_du_n,%.8e\n", mean_c01);
        fprintf(fv, "C12O_n,%d\n", n_o);
        fprintf(fv, "C12O_ten_comp,%d/%d\n", n_o_ten, n_o_comp);
        fprintf(fv, "C12O_mean_contrib_x,%.8e\n", mean_cx);
        fprintf(fv, "C12O_mean_contrib_y,%.8e\n", mean_cy);
        fprintf(fv, "C12O_mean_du_n,%.8e\n", mean_dn);
        fprintf(fv, "ar17_C12O_mean_du_n_ref,%.8e\n", ar17_dn);
        fprintf(fv, "hop1_ux_out,%.8e\n", ux1);
        fprintf(fv, "hop1_uy_close,%.8e\n", uy1c);
        fprintf(fv, "hop2_ux_out,%.8e\n", ux2);
        fprintf(fv, "hop2_uy_close,%.8e\n", uy2c);
        fprintf(fv, "eta_ux_2over1,%.6f\n", eta);
        fprintf(fv, "ar17_hop2_ux_ref,%.8e\n", ar17_ux2);
        fprintf(fv, "center_ux,%.8e\n", uxc);
        fprintf(fv, "center_H_n,%d\n", n_ch);
        fprintf(fv, "center_H_ten_comp,%d/%d\n", n_ch_ten, n_ch_comp);
        fprintf(fv, "center_H_sum_fn,%.8e\n", sum_fn_ch);
        fprintf(fv, "mechanism_verdict,%s\n", mech);
        fprintf(fv, "M2_judged,NO\n");
        fprintf(fv, "first_break_observe_only,YES\n");
        fprintf(fv, "first_break_bond,%d\n", fb_bond);
        fprintf(fv, "first_break_r_over_Rd,%.6f\n", fb_r_over_rd);
        fprintf(fv, "note,hop1_uy0_natural_ux_no_topo\n");
        fclose(fv);
    }

    printf("[PhaseAR18A] C01 dn=%.3e C12O ten/comp=%d/%d dn=%.3e cx/cy=%.3e/%.3e "
           "ux1/2/c=%.3e/%.3e/%.3e uy_c1=%.3e | %s\n",
           mean_c01, n_o_ten, n_o_comp, mean_dn, mean_cx, mean_cy,
           ux1, ux2, uxc, uy1c, mech);
}

/* ---- AR18-B: hop1+hop2 uy=0; hop3 free (center chain test) ---- */
static void dump_ar18b_fb_diag(int step, double load, int fb_bond, double fb_r_over_rd)
{
    FILE *fv;
    int i, b;
    double ux1 = 0, ux2 = 0, ux3 = 0, uxc = 0;
    double n1 = 0, n2 = 0, n3 = 0, nc = 0;
    double uy1c = 0, uy2c = 0, uy3c = 0;
    double sum_fn_ch = 0;
    int n_ch = 0, n_ch_ten = 0, n_ch_comp = 0;
    const char *mech;
    const double ar18a_ux2 = 3.55199801e-09;
    const double ar18a_uxc = 0.0;

    if (!g_ar18b || !g_sx0 || !g_hop)
        return;

    for (i = 0; i < sphere_num; ++i) {
        double sx, sy, uxo, uyc, r0;
        int hh;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        hh = g_hop[i];
        sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
        if (fabs(g_sx0[i]) < 1e-15) sx = 1.0;
        sy = (g_sy0[i] >= 0.0) ? 1.0 : -1.0;
        if (fabs(g_sy0[i]) < 1e-15) sy = 1.0;
        uxo = (sphere_x[i] - g_sx0[i]) * sx;
        uyc = -(sphere_y[i] - g_sy0[i]) * sy;
        if (hh == 1) { ux1 += uxo; uy1c += uyc; n1 += 1.0; }
        else if (hh == 2) { ux2 += uxo; uy2c += uyc; n2 += 1.0; }
        else if (hh == 3) { ux3 += uxo; uy3c += uyc; n3 += 1.0; }
        r0 = sqrt(g_sx0[i] * g_sx0[i] + g_sy0[i] * g_sy0[i]);
        if (r0 < 0.015 && fabs(g_sx0[i]) < 0.0075) {
            uxc += uxo;
            nc += 1.0;
        }
    }
    if (n1 > 0) { ux1 /= n1; uy1c /= n1; }
    if (n2 > 0) { ux2 /= n2; uy2c /= n2; }
    if (n3 > 0) { ux3 /= n3; uy3c /= n3; }
    if (nc > 0) uxc /= nc;

    for (b = 0; b < bond_num; ++b) {
        int a, c, cls;
        double r0a, r0c, fn;
        if (bond_active[b] != BOND_ACTIVE && bond_break_step[b] != step)
            continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0) continue;
        r0a = sqrt(g_sx0[a] * g_sx0[a] + g_sy0[a] * g_sy0[a]);
        r0c = sqrt(g_sx0[c] * g_sx0[c] + g_sy0[c] * g_sy0[c]);
        if (!(r0a < 0.015 && fabs(g_sx0[a]) < 0.0075 &&
              r0c < 0.015 && fabs(g_sx0[c]) < 0.0075))
            continue;
        cls = at_edge_class_xy(g_sx0[a], g_sy0[a], g_sx0[c], g_sy0[c], NULL);
        if (cls != 0) continue;
        fn = bond_fn[b];
        n_ch++;
        sum_fn_ch += fn;
        if (fn > 0.0) n_ch_ten++;
        else if (fn < 0.0) n_ch_comp++;
    }

    if (uxc > 1.0e-11)
        mech = "AR18B_CENTER_UX_RECOVERED";
    else if (fabs(ux3) > 1.0e-11)
        mech = "AR18B_HOP3_ONLY";
    else
        mech = "AR18B_CENTER_STILL_DEAD";

    fv = fopen(out_subpath("/report/ar18b_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "step,%d\n", step);
        fprintf(fv, "load,%.8e\n", load);
        fprintf(fv, "hop1_ux_out,%.8e\n", ux1);
        fprintf(fv, "hop1_uy_close,%.8e\n", uy1c);
        fprintf(fv, "hop2_ux_out,%.8e\n", ux2);
        fprintf(fv, "hop2_uy_close,%.8e\n", uy2c);
        fprintf(fv, "hop3_ux_out,%.8e\n", ux3);
        fprintf(fv, "hop3_uy_close,%.8e\n", uy3c);
        fprintf(fv, "center_ux,%.8e\n", uxc);
        fprintf(fv, "ar18a_hop2_ux_ref,%.8e\n", ar18a_ux2);
        fprintf(fv, "ar18a_center_ux_ref,%.8e\n", ar18a_uxc);
        fprintf(fv, "center_H_n,%d\n", n_ch);
        fprintf(fv, "center_H_ten_comp,%d/%d\n", n_ch_ten, n_ch_comp);
        fprintf(fv, "center_H_sum_fn,%.8e\n", sum_fn_ch);
        fprintf(fv, "mechanism_verdict,%s\n", mech);
        fprintf(fv, "M2_judged,NO\n");
        fprintf(fv, "first_break_observe_only,YES\n");
        fprintf(fv, "first_break_bond,%d\n", fb_bond);
        fprintf(fv, "first_break_r_over_Rd,%.6f\n", fb_r_over_rd);
        fprintf(fv, "note,hop1_hop2_uy0_hop3_free\n");
        fclose(fv);
    }

    printf("[PhaseAR18B] ux1/2/3/c=%.3e/%.3e/%.3e/%.3e uy_c1/2=%.3e/%.3e "
           "centerH ten/comp=%d/%d sum_fn=%.3e | %s\n",
           ux1, ux2, ux3, uxc, uy1c, uy2c,
           n_ch_ten, n_ch_comp, sum_fn_ch, mech);
}

/* ---- AR18-C: hop1+hop2+hop3 uy=0; center free (last-layer gate) ---- */
static void dump_ar18c_fb_diag(int step, double load, int fb_bond, double fb_r_over_rd)
{
    FILE *fv;
    int i, b;
    double ux1 = 0, ux2 = 0, ux3 = 0, uxc = 0;
    double n1 = 0, n2 = 0, n3 = 0, nc = 0;
    double uy1c = 0, uy2c = 0, uy3c = 0;
    double sum_fn_ch = 0;
    int n_ch = 0, n_ch_ten = 0, n_ch_comp = 0;
    const char *mech;
    const double ar18b_ux3 = 4.87024767e-09;
    const double ar18b_uxc = 0.0;

    if (!g_ar18c || !g_sx0 || !g_hop)
        return;

    for (i = 0; i < sphere_num; ++i) {
        double sx, sy, uxo, uyc, r0;
        int hh;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        hh = g_hop[i];
        sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
        if (fabs(g_sx0[i]) < 1e-15) sx = 1.0;
        sy = (g_sy0[i] >= 0.0) ? 1.0 : -1.0;
        if (fabs(g_sy0[i]) < 1e-15) sy = 1.0;
        uxo = (sphere_x[i] - g_sx0[i]) * sx;
        uyc = -(sphere_y[i] - g_sy0[i]) * sy;
        if (hh == 1) { ux1 += uxo; uy1c += uyc; n1 += 1.0; }
        else if (hh == 2) { ux2 += uxo; uy2c += uyc; n2 += 1.0; }
        else if (hh == 3) { ux3 += uxo; uy3c += uyc; n3 += 1.0; }
        r0 = sqrt(g_sx0[i] * g_sx0[i] + g_sy0[i] * g_sy0[i]);
        if (r0 < 0.015 && fabs(g_sx0[i]) < 0.0075) {
            uxc += uxo;
            nc += 1.0;
        }
    }
    if (n1 > 0) { ux1 /= n1; uy1c /= n1; }
    if (n2 > 0) { ux2 /= n2; uy2c /= n2; }
    if (n3 > 0) { ux3 /= n3; uy3c /= n3; }
    if (nc > 0) uxc /= nc;

    for (b = 0; b < bond_num; ++b) {
        int a, c, cls;
        double r0a, r0c, fn;
        if (bond_active[b] != BOND_ACTIVE && bond_break_step[b] != step)
            continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0) continue;
        r0a = sqrt(g_sx0[a] * g_sx0[a] + g_sy0[a] * g_sy0[a]);
        r0c = sqrt(g_sx0[c] * g_sx0[c] + g_sy0[c] * g_sy0[c]);
        if (!(r0a < 0.015 && fabs(g_sx0[a]) < 0.0075 &&
              r0c < 0.015 && fabs(g_sx0[c]) < 0.0075))
            continue;
        cls = at_edge_class_xy(g_sx0[a], g_sy0[a], g_sx0[c], g_sy0[c], NULL);
        if (cls != 0) continue;
        fn = bond_fn[b];
        n_ch++;
        sum_fn_ch += fn;
        if (fn > 0.0) n_ch_ten++;
        else if (fn < 0.0) n_ch_comp++;
    }

    if (uxc > 1.0e-11)
        mech = "AR18C_CENTER_UX_RECOVERED";
    else
        mech = "AR18C_CENTER_STILL_DEAD";

    fv = fopen(out_subpath("/report/ar18c_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "step,%d\n", step);
        fprintf(fv, "load,%.8e\n", load);
        fprintf(fv, "hop1_ux_out,%.8e\n", ux1);
        fprintf(fv, "hop1_uy_close,%.8e\n", uy1c);
        fprintf(fv, "hop2_ux_out,%.8e\n", ux2);
        fprintf(fv, "hop2_uy_close,%.8e\n", uy2c);
        fprintf(fv, "hop3_ux_out,%.8e\n", ux3);
        fprintf(fv, "hop3_uy_close,%.8e\n", uy3c);
        fprintf(fv, "center_ux,%.8e\n", uxc);
        fprintf(fv, "ar18b_hop3_ux_ref,%.8e\n", ar18b_ux3);
        fprintf(fv, "ar18b_center_ux_ref,%.8e\n", ar18b_uxc);
        fprintf(fv, "center_H_n,%d\n", n_ch);
        fprintf(fv, "center_H_ten_comp,%d/%d\n", n_ch_ten, n_ch_comp);
        fprintf(fv, "center_H_sum_fn,%.8e\n", sum_fn_ch);
        fprintf(fv, "mechanism_verdict,%s\n", mech);
        fprintf(fv, "M2_judged,NO\n");
        fprintf(fv, "first_break_observe_only,YES\n");
        fprintf(fv, "first_break_bond,%d\n", fb_bond);
        fprintf(fv, "first_break_r_over_Rd,%.6f\n", fb_r_over_rd);
        fprintf(fv, "note,hop1_hop2_hop3_uy0_center_free\n");
        fclose(fv);
    }

    printf("[PhaseAR18C] ux1/2/3/c=%.3e/%.3e/%.3e/%.3e uy_c1/2/3=%.3e/%.3e/%.3e "
           "centerH ten/comp=%d/%d sum_fn=%.3e | %s\n",
           ux1, ux2, ux3, uxc, uy1c, uy2c, uy3c,
           n_ch_ten, n_ch_comp, sum_fn_ch, mech);
}

/* ---- AKM1: FEM Mode-I (ux,uy) on hop>=1; center chain test ---- */
static void dump_akm1_fb_diag(int step, double load, int fb_bond, double fb_r_over_rd)
{
    FILE *fv;
    int i, b, h;
    double ux[6], uy[6], nh[6];
    double uxc = 0, nc = 0;
    double sum_fn_ch = 0;
    int n_ch = 0, n_ch_ten = 0, n_ch_comp = 0;
    const char *mech;
    const double ar17_ux2 = 5.10021605e-11;
    const double ar16a_uxc = 3.22e-10;

    if (!g_akm1 || !g_sx0 || !g_hop)
        return;

    for (h = 0; h < 6; ++h) {
        ux[h] = 0.0;
        uy[h] = 0.0;
        nh[h] = 0.0;
    }

    for (i = 0; i < sphere_num; ++i) {
        double sx, sy, uxo, uyc, r0;
        int hh;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        hh = g_hop[i];
        sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
        if (fabs(g_sx0[i]) < 1e-15) sx = 1.0;
        sy = (g_sy0[i] >= 0.0) ? 1.0 : -1.0;
        if (fabs(g_sy0[i]) < 1e-15) sy = 1.0;
        uxo = (sphere_x[i] - g_sx0[i]) * sx;
        uyc = -(sphere_y[i] - g_sy0[i]) * sy;
        if (hh >= 1 && hh <= 5) {
            ux[hh] += uxo;
            uy[hh] += uyc;
            nh[hh] += 1.0;
        }
        r0 = sqrt(g_sx0[i] * g_sx0[i] + g_sy0[i] * g_sy0[i]);
        if (r0 < 0.015 && fabs(g_sx0[i]) < 0.0075) {
            uxc += uxo;
            nc += 1.0;
        }
    }
    for (h = 1; h <= 5; ++h) {
        if (nh[h] > 0) {
            ux[h] /= nh[h];
            uy[h] /= nh[h];
        }
    }
    if (nc > 0) uxc /= nc;

    for (b = 0; b < bond_num; ++b) {
        int a, c, cls;
        double r0a, r0c, fn;
        if (bond_active[b] != BOND_ACTIVE && bond_break_step[b] != step)
            continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0) continue;
        r0a = sqrt(g_sx0[a] * g_sx0[a] + g_sy0[a] * g_sy0[a]);
        r0c = sqrt(g_sx0[c] * g_sx0[c] + g_sy0[c] * g_sy0[c]);
        if (!(r0a < 0.015 && fabs(g_sx0[a]) < 0.0075 &&
              r0c < 0.015 && fabs(g_sx0[c]) < 0.0075))
            continue;
        cls = at_edge_class_xy(g_sx0[a], g_sy0[a], g_sx0[c], g_sy0[c], NULL);
        if (cls != 0) continue;
        fn = bond_fn[b];
        n_ch++;
        sum_fn_ch += fn;
        if (fn > 0.0) n_ch_ten++;
        else if (fn < 0.0) n_ch_comp++;
    }

    if (uxc > 1.0e-11 && n_ch_ten > 0)
        mech = "AKM1_CENTER_OPEN_AND_TENSION";
    else if (uxc > 1.0e-11)
        mech = "AKM1_CENTER_UX_NO_TENSION";
    else
        mech = "AKM1_CENTER_STILL_DEAD";

    fv = fopen(out_subpath("/report/akm1_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "step,%d\n", step);
        fprintf(fv, "load,%.8e\n", load);
        fprintf(fv, "hop1_ux_out,%.8e\n", ux[1]);
        fprintf(fv, "hop2_ux_out,%.8e\n", ux[2]);
        fprintf(fv, "hop3_ux_out,%.8e\n", ux[3]);
        fprintf(fv, "hop4_ux_out,%.8e\n", ux[4]);
        fprintf(fv, "hop5_ux_out,%.8e\n", ux[5]);
        fprintf(fv, "center_ux,%.8e\n", uxc);
        fprintf(fv, "hop1_uy_close,%.8e\n", uy[1]);
        fprintf(fv, "hop2_uy_close,%.8e\n", uy[2]);
        fprintf(fv, "hop3_uy_close,%.8e\n", uy[3]);
        fprintf(fv, "hop4_uy_close,%.8e\n", uy[4]);
        fprintf(fv, "hop5_uy_close,%.8e\n", uy[5]);
        fprintf(fv, "ar17_hop2_ux_ref,%.8e\n", ar17_ux2);
        fprintf(fv, "ar16a_center_ux_ref,%.8e\n", ar16a_uxc);
        fprintf(fv, "center_H_n,%d\n", n_ch);
        fprintf(fv, "center_H_ten_comp,%d/%d\n", n_ch_ten, n_ch_comp);
        fprintf(fv, "center_H_sum_fn,%.8e\n", sum_fn_ch);
        fprintf(fv, "mechanism_verdict,%s\n", mech);
        fprintf(fv, "M2_judged,NO\n");
        fprintf(fv, "first_break_observe_only,YES\n");
        fprintf(fv, "first_break_bond,%d\n", fb_bond);
        fprintf(fv, "first_break_r_over_Rd,%.6f\n", fb_r_over_rd);
        fprintf(fv, "note,fem_mode_i_ux_uy_hop_ge1_no_uy0\n");
        fclose(fv);
    }

    printf("[PhaseAKM1] ux1/2/3/4/5/c=%.3e/%.3e/%.3e/%.3e/%.3e/%.3e "
           "centerH ten/comp=%d/%d sum_fn=%.3e | %s\n",
           ux[1], ux[2], ux[3], ux[4], ux[5], uxc,
           n_ch_ten, n_ch_comp, sum_fn_ch, mech);
}

/* ---- AKM2: read-only FEM equator Mode-I probe (no DEM map) ---- */
static void dump_akm2_fb_diag(int step, double load, int fb_bond, double fb_r_over_rd)
{
    FILE *fl, *fv;
    int i;
    const double yeq = 0.10 * RD_META;
    const double yload = 0.70 * RD_META;
    const double xedge = 2.0 * g_band_half;
    const double uth = 1.0e-12;
    int n_eq_l = 0, n_eq_r = 0, n_eq_in = 0;
    int n_ed_l = 0, n_ed_r = 0;
    int n_ld_t = 0, n_ld_b = 0;
    int n_up = 0, n_dn = 0;
    double ux_eq_l = 0, ux_eq_r = 0, uy_eq_l = 0, uy_eq_r = 0;
    double ux_ed_l = 0, ux_ed_r = 0, uy_ed_l = 0, uy_ed_r = 0;
    double ux_ld_t = 0, uy_ld_t = 0, ux_ld_b = 0, uy_ld_b = 0;
    double uy_up = 0, uy_dn = 0;
    const char *mech;

    if (!g_akm2 || !g_x0 || !g_y0)
        return;

    fl = fopen(out_subpath("/report/akm2_equator_line.csv"), "w");
    if (fl)
        fprintf(fl, "node,x0,y0,ux,uy,side\n");

    for (i = 0; i < node_num; ++i) {
        double x0 = g_x0[i], y0 = g_y0[i];
        double ux = node_x[i] - g_x0[i];
        double uy = node_y[i] - g_y0[i];
        int eq = (fabs(y0) < yeq);
        int loadz = (fabs(y0) > yload);
        const char *side = "mid";

        if (x0 < -1.0e-15) side = "L";
        else if (x0 > 1.0e-15) side = "R";

        if (eq && fl)
            fprintf(fl, "%d,%.8e,%.8e,%.8e,%.8e,%s\n", i, x0, y0, ux, uy, side);

        if (eq && x0 < -g_band_half) {
            ux_eq_l += ux; uy_eq_l += uy; n_eq_l++;
        } else if (eq && x0 > g_band_half) {
            ux_eq_r += ux; uy_eq_r += uy; n_eq_r++;
        } else if (eq && fabs(x0) <= g_band_half) {
            n_eq_in++;
        }

        if (eq && x0 <= -g_band_half && x0 > -xedge) {
            ux_ed_l += ux; uy_ed_l += uy; n_ed_l++;
        } else if (eq && x0 >= g_band_half && x0 < xedge) {
            ux_ed_r += ux; uy_ed_r += uy; n_ed_r++;
        }

        if (loadz && y0 > 0.0) {
            ux_ld_t += ux; uy_ld_t += uy; n_ld_t++;
        } else if (loadz && y0 < 0.0) {
            ux_ld_b += ux; uy_ld_b += uy; n_ld_b++;
        }

        if (fabs(x0) >= g_band_half && fabs(x0) < xedge) {
            if (y0 > yeq) { uy_up += uy; n_up++; }
            else if (y0 < -yeq) { uy_dn += uy; n_dn++; }
        }
    }
    if (fl) fclose(fl);

    if (n_eq_l > 0) { ux_eq_l /= n_eq_l; uy_eq_l /= n_eq_l; }
    if (n_eq_r > 0) { ux_eq_r /= n_eq_r; uy_eq_r /= n_eq_r; }
    if (n_ed_l > 0) { ux_ed_l /= n_ed_l; uy_ed_l /= n_ed_l; }
    if (n_ed_r > 0) { ux_ed_r /= n_ed_r; uy_ed_r /= n_ed_r; }
    if (n_ld_t > 0) { ux_ld_t /= n_ld_t; uy_ld_t /= n_ld_t; }
    if (n_ld_b > 0) { ux_ld_b /= n_ld_b; uy_ld_b /= n_ld_b; }
    if (n_up > 0) uy_up /= n_up;
    if (n_dn > 0) uy_dn /= n_dn;

    /* Prefer strip-edge equator if sampled; else full equator. */
    {
        double uxL = (n_ed_l > 0) ? ux_ed_l : ux_eq_l;
        double uxR = (n_ed_r > 0) ? ux_ed_r : ux_eq_r;
        int nL = (n_ed_l > 0) ? n_ed_l : n_eq_l;
        int nR = (n_ed_r > 0) ? n_ed_r : n_eq_r;
        if (nL <= 0 || nR <= 0)
            mech = "AKM2_NO_EQUATOR_SAMPLE";
        else if (uxL < -uth && uxR > uth)
            mech = "AKM2_EQUATOR_MODE_I_OPEN";
        else if (uxL > uth && uxR < -uth)
            mech = "AKM2_EQUATOR_INWARD";
        else
            mech = "AKM2_EQUATOR_NO_OPEN";
    }

    fv = fopen(out_subpath("/report/akm2_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "step,%d\n", step);
        fprintf(fv, "load,%.8e\n", load);
        fprintf(fv, "yeq_window,%.8e\n", yeq);
        fprintf(fv, "yload_window,%.8e\n", yload);
        fprintf(fv, "band_half,%.8e\n", g_band_half);
        fprintf(fv, "n_eq_inside_strip,%d\n", n_eq_in);
        fprintf(fv, "n_eq_L,%d\n", n_eq_l);
        fprintf(fv, "n_eq_R,%d\n", n_eq_r);
        fprintf(fv, "ux_eq_L,%.8e\n", ux_eq_l);
        fprintf(fv, "ux_eq_R,%.8e\n", ux_eq_r);
        fprintf(fv, "uy_eq_L,%.8e\n", uy_eq_l);
        fprintf(fv, "uy_eq_R,%.8e\n", uy_eq_r);
        fprintf(fv, "n_edge_L,%d\n", n_ed_l);
        fprintf(fv, "n_edge_R,%d\n", n_ed_r);
        fprintf(fv, "ux_edge_L,%.8e\n", ux_ed_l);
        fprintf(fv, "ux_edge_R,%.8e\n", ux_ed_r);
        fprintf(fv, "uy_edge_L,%.8e\n", uy_ed_l);
        fprintf(fv, "uy_edge_R,%.8e\n", uy_ed_r);
        fprintf(fv, "n_load_top,%d\n", n_ld_t);
        fprintf(fv, "n_load_bot,%d\n", n_ld_b);
        fprintf(fv, "ux_load_top,%.8e\n", ux_ld_t);
        fprintf(fv, "uy_load_top,%.8e\n", uy_ld_t);
        fprintf(fv, "ux_load_bot,%.8e\n", ux_ld_b);
        fprintf(fv, "uy_load_bot,%.8e\n", uy_ld_b);
        fprintf(fv, "uy_upper_edgeband,%.8e\n", uy_up);
        fprintf(fv, "uy_lower_edgeband,%.8e\n", uy_dn);
        fprintf(fv, "mechanism_verdict,%s\n", mech);
        fprintf(fv, "M2_judged,NO\n");
        fprintf(fv, "first_break_observe_only,YES\n");
        fprintf(fv, "first_break_bond,%d\n", fb_bond);
        fprintf(fv, "first_break_r_over_Rd,%.6f\n", fb_r_over_rd);
        fprintf(fv, "note,read_only_fem_equator_no_dem_map\n");
        fclose(fv);
    }

    printf("[PhaseAKM2] eq ux L/R=%.3e/%.3e n=%d/%d | edge ux L/R=%.3e/%.3e "
           "n=%d/%d | load uy T/B=%.3e/%.3e | inside_strip=%d | %s\n",
           ux_eq_l, ux_eq_r, n_eq_l, n_eq_r,
           ux_ed_l, ux_ed_r, n_ed_l, n_ed_r,
           uy_ld_t, uy_ld_b, n_eq_in, mech);
}

#define AF1_VTK_MAX 4096

static int af1_load_vtk_points(const char *path, double *x, double *y, double *z,
                               int nmax, int *nout)
{
    FILE *fp;
    char line[512];
    int n = 0, i;
    *nout = 0;
    fp = fopen(path, "r");
    if (!fp)
        return -1;
    while (fgets(line, sizeof(line), fp)) {
        if (sscanf(line, "POINTS %d", &n) == 1)
            break;
        n = 0;
    }
    if (n <= 0 || n > nmax) {
        fclose(fp);
        return -1;
    }
    for (i = 0; i < n; ++i) {
        if (fscanf(fp, "%lf %lf %lf", &x[i], &y[i], &z[i]) != 3) {
            fclose(fp);
            return -1;
        }
    }
    fclose(fp);
    *nout = n;
    return 0;
}

static int af1_match_a1(double x0, double y0, double z0,
                        const double *ax0, const double *ay0, const double *az0,
                        int na, double *dist)
{
    int j, best = -1;
    double best2 = 1.0e300;
    for (j = 0; j < na; ++j) {
        double dx = ax0[j] - x0;
        double dy = ay0[j] - y0;
        double dz = az0[j] - z0;
        double d2 = dx * dx + dy * dy + dz * dz;
        if (d2 < best2) {
            best2 = d2;
            best = j;
        }
    }
    if (dist)
        *dist = sqrt(best2);
    return best;
}

/* ---- AF1: read-only FEM DOF vs A1 ux (no repair) ---- */
static void dump_af1_fb_diag(int step, double load, int fb_bond, double fb_r_over_rd)
{
    FILE *fn, *fv;
    int i, t;
    int *ntet = NULL;
    const double yeq = 0.10 * RD_META;
    const double yplate = 0.0453; /* ~Rd*cos(25deg) */
    const double uth = 1.0e-12;
    int n_fixed = 0, n_dead = 0, n_cut = 0, n_plate = 0;
    int n_eq = 0, n_eq_dead = 0, n_eq_live = 0, n_eq_fixed = 0;
    int n_eq_cut = 0, n_eq_plate = 0, n_eq_strip = 0;
    int n_live_L = 0, n_live_R = 0;
    double ux_live_L = 0, ux_live_R = 0;
    double a1_ux_L = 0, a1_ux_R = 0, a1_ux_L50 = 0, a1_ux_R50 = 0;
    int a1_nL = 0, a1_nR = 0, a1_ok = 0, a1_ok50 = 0;
    int a1_n = 0, a1_n50 = 0, a1_nend = 0;
    double *a1x0 = NULL, *a1y0 = NULL, *a1z0 = NULL;
    double *a1x = NULL, *a1y = NULL, *a1z = NULL;
    double *a1x50 = NULL, *a1y50 = NULL, *a1z50 = NULL;
    double R_top = 0, R_bot = 0;
    const char *mech;
    const double a1_P_ref = 8.993083e+02;

    if (!g_af1 || !g_x0 || !g_y0)
        return;

    ntet = (int *)calloc((size_t)node_num, sizeof(int));
    if (!ntet)
        return;
    for (t = 0; t < tet_num; ++t) {
        int n1 = tet_node1[t], n2 = tet_node2[t], n3 = tet_node3[t], n4 = tet_node4[t];
        if (n1 >= 0 && n1 < node_num) ntet[n1]++;
        if (n2 >= 0 && n2 < node_num) ntet[n2]++;
        if (n3 >= 0 && n3 < node_num) ntet[n3]++;
        if (n4 >= 0 && n4 < node_num) ntet[n4]++;
    }
    for (i = 0; i < node_num; ++i) {
        if (fem_node_is_fixed(i)) n_fixed++;
        if (ntet[i] <= 0) n_dead++;
        if (fabs(fabs(g_x0[i]) - g_band_half) < 1.0e-4) n_cut++;
        if (fabs(g_y0[i]) > yplate) n_plate++;
    }

    a1x0 = (double *)malloc(sizeof(double) * AF1_VTK_MAX);
    a1y0 = (double *)malloc(sizeof(double) * AF1_VTK_MAX);
    a1z0 = (double *)malloc(sizeof(double) * AF1_VTK_MAX);
    a1x = (double *)malloc(sizeof(double) * AF1_VTK_MAX);
    a1y = (double *)malloc(sizeof(double) * AF1_VTK_MAX);
    a1z = (double *)malloc(sizeof(double) * AF1_VTK_MAX);
    a1x50 = (double *)malloc(sizeof(double) * AF1_VTK_MAX);
    a1y50 = (double *)malloc(sizeof(double) * AF1_VTK_MAX);
    a1z50 = (double *)malloc(sizeof(double) * AF1_VTK_MAX);
    if (a1x0 && a1y0 && a1z0 && a1x && a1y && a1z) {
        if (af1_load_vtk_points("Result/BR2_A1/vtk/Solid_step_000000.vtk",
                                a1x0, a1y0, a1z0, AF1_VTK_MAX, &a1_n) == 0 &&
            af1_load_vtk_points("Result/BR2_A1/vtk/Solid_step_455000.vtk",
                                a1x, a1y, a1z, AF1_VTK_MAX, &a1_nend) == 0 &&
            a1_n == a1_nend)
            a1_ok = 1;
    }
    if (a1x50 && a1y50 && a1z50 && a1_ok) {
        if (af1_load_vtk_points("Result/BR2_A1/vtk/Solid_step_050000.vtk",
                                a1x50, a1y50, a1z50, AF1_VTK_MAX, &a1_n50) == 0 &&
            a1_n50 == a1_n)
            a1_ok50 = 1;
    }

    fn = fopen(out_subpath("/report/af1_equator_nodes.csv"), "w");
    if (fn)
        fprintf(fn, "node,x0,y0,z0,ux,uy,n_tet,fem_fixed,in_strip,on_cut,on_plate,"
                    "a1_ux,a1_uy,a1_dist,a1_ux_step50k\n");

    for (i = 0; i < node_num; ++i) {
        double x0 = g_x0[i], y0 = g_y0[i], z0 = g_z0 ? g_z0[i] : 0.0;
        double ux = node_x[i] - g_x0[i];
        double uy = node_y[i] - g_y0[i];
        int eq, dead, fix, strip, cut, plate;
        double a1ux = 0, a1uy = 0, a1d = -1, a1ux50 = 0;
        int ja;
        if (fabs(y0) >= yeq)
            continue;
        eq = 1;
        (void)eq;
        n_eq++;
        dead = (ntet[i] <= 0);
        fix = fem_node_is_fixed(i);
        strip = (fabs(x0) < g_band_half);
        cut = (fabs(fabs(x0) - g_band_half) < 1.0e-4);
        plate = (fabs(y0) > yplate);
        if (dead) n_eq_dead++;
        else n_eq_live++;
        if (fix) n_eq_fixed++;
        if (cut) n_eq_cut++;
        if (plate) n_eq_plate++;
        if (strip) n_eq_strip++;
        if (!dead) {
            if (x0 < -1.0e-15) { ux_live_L += ux; n_live_L++; }
            else if (x0 > 1.0e-15) { ux_live_R += ux; n_live_R++; }
        }
        if (a1_ok) {
            ja = af1_match_a1(x0, y0, z0, a1x0, a1y0, a1z0, a1_n, &a1d);
            if (ja >= 0 && a1d < 1.0e-4) {
                a1ux = a1x[ja] - a1x0[ja];
                a1uy = a1y[ja] - a1y0[ja];
                if (a1_ok50)
                    a1ux50 = a1x50[ja] - a1x0[ja];
                if (x0 < -g_band_half) {
                    a1_ux_L += a1ux; a1_nL++;
                    a1_ux_L50 += a1ux50;
                } else if (x0 > g_band_half) {
                    a1_ux_R += a1ux; a1_nR++;
                    a1_ux_R50 += a1ux50;
                }
            }
        }
        if (fn)
            fprintf(fn, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%d,%d,%d,%d,%d,%.8e,%.8e,%.8e,%.8e\n",
                    i, x0, y0, z0, ux, uy, ntet[i], fix, strip, cut, plate,
                    a1ux, a1uy, a1d, a1ux50);
    }
    if (fn) fclose(fn);
    if (n_live_L > 0) ux_live_L /= n_live_L;
    if (n_live_R > 0) ux_live_R /= n_live_R;
    if (a1_nL > 0) { a1_ux_L /= a1_nL; a1_ux_L50 /= a1_nL; }
    if (a1_nR > 0) { a1_ux_R /= a1_nR; a1_ux_R50 /= a1_nR; }

    if (g_top) R_top = plate_contact_reaction_total(g_top);
    if (g_bot) R_bot = plate_contact_reaction_total(g_bot);

    if (n_eq_live <= 0)
        mech = "AF1_A_DEAD_SAMPLE";
    else if (ux_live_L < -uth && ux_live_R > uth)
        mech = "AF1_A_SAMPLE_MASKED_OPEN";
    else if (a1_ok && a1_nL > 0 && a1_nR > 0 &&
             a1_ux_L < -1.0e-8 && a1_ux_R > 1.0e-8 &&
             !(ux_live_L < -uth && ux_live_R > uth))
        mech = "AF1_B_PROJ_CUT_OR_COUPLING";
    else
        mech = "AF1_B_PROJ_CUT_OR_COUPLING";

    fv = fopen(out_subpath("/report/af1_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "step,%d\n", step);
        fprintf(fv, "load,%.8e\n", load);
        fprintf(fv, "a1_P_ref,%.8e\n", a1_P_ref);
        fprintf(fv, "R_top,%.8e\n", R_top);
        fprintf(fv, "R_bot,%.8e\n", R_bot);
        fprintf(fv, "node_num,%d\n", node_num);
        fprintf(fv, "tet_num,%d\n", tet_num);
        fprintf(fv, "n_fem_fixed,%d\n", n_fixed);
        fprintf(fv, "n_dead_nodes,%d\n", n_dead);
        fprintf(fv, "n_cut_nodes,%d\n", n_cut);
        fprintf(fv, "n_plate_nodes,%d\n", n_plate);
        fprintf(fv, "n_eq,%d\n", n_eq);
        fprintf(fv, "n_eq_live,%d\n", n_eq_live);
        fprintf(fv, "n_eq_dead,%d\n", n_eq_dead);
        fprintf(fv, "n_eq_fixed,%d\n", n_eq_fixed);
        fprintf(fv, "n_eq_cut,%d\n", n_eq_cut);
        fprintf(fv, "n_eq_plate,%d\n", n_eq_plate);
        fprintf(fv, "n_eq_strip,%d\n", n_eq_strip);
        fprintf(fv, "ux_live_L,%.8e\n", ux_live_L);
        fprintf(fv, "ux_live_R,%.8e\n", ux_live_R);
        fprintf(fv, "a1_matched,%d\n", a1_ok);
        fprintf(fv, "a1_ux_eq_L,%.8e\n", a1_ux_L);
        fprintf(fv, "a1_ux_eq_R,%.8e\n", a1_ux_R);
        fprintf(fv, "a1_ux_eq_L_step50k,%.8e\n", a1_ux_L50);
        fprintf(fv, "a1_ux_eq_R_step50k,%.8e\n", a1_ux_R50);
        fprintf(fv, "a1_n_eq_L,%d\n", a1_nL);
        fprintf(fv, "a1_n_eq_R,%d\n", a1_nR);
        fprintf(fv, "a1_early50k_loaded,%d\n", a1_ok50);
        fprintf(fv, "mechanism_verdict,%s\n", mech);
        fprintf(fv, "M2_judged,NO\n");
        fprintf(fv, "repair_done,NO\n");
        fprintf(fv, "first_break_observe_only,YES\n");
        fprintf(fv, "first_break_bond,%d\n", fb_bond);
        fprintf(fv, "first_break_r_over_Rd,%.6f\n", fb_r_over_rd);
        fprintf(fv, "note,read_only_fem_dof_vs_A1_no_repair\n");
        fclose(fv);
    }

    printf("[PhaseAF1] live eq ux L/R=%.3e/%.3e n=%d/%d dead=%d fixed=%d "
           "cut=%d | A1 ux L/R=%.3e/%.3e | Rtb=%.3e/%.3e nfix_all=%d | %s\n",
           ux_live_L, ux_live_R, n_live_L, n_live_R, n_eq_dead, n_eq_fixed,
           n_eq_cut, a1_ux_L, a1_ux_R, R_top, R_bot, n_fixed, mech);

    free(ntet);
    free(a1x0); free(a1y0); free(a1z0);
    free(a1x); free(a1y); free(a1z);
    free(a1x50); free(a1y50); free(a1z50);
}

/* ---- AF2: read-only Projection cut / ID1-ID3 coupling path ---- */
static int classify_break_region(int b);

static void dump_af2_fb_diag(int step, double load, int fb_bond, double fb_r_over_rd)
{
    FILE *fr, *fc, *fv;
    int i, t, a;
    int *node_phys = NULL, *nattach = NULL;
    const double yeq = 0.10 * RD_META;
    const double uth = 1.0e-12;
    int n_tet1 = 0, n_tet3 = 0;
    int n_n1 = 0, n_n3 = 0, n_n0 = 0;
    int n_eq1 = 0, n_eq3 = 0;
    int n_cut = 0, n_cut_att = 0;
    int n_cut_L = 0, n_cut_R = 0;
    double ux1 = 0, ux3 = 0, uy1 = 0, uy3 = 0;
    double ux_cut_L = 0, ux_cut_R = 0;
    double x1min = 1e300, x1max = -1e300, x3min = 1e300, x3max = -1e300;
    double attach_fx_L = 0, attach_fx_R = 0;
    int n_att_L = 0, n_att_R = 0;
    int fb_reg = -1, fb_ha = -1, fb_hb = -1;
    double fb_mx = 0, fb_my = 0;
    const char *mech;
    const char *fb_reg_name = "other";
    const double a1_ux_L = -6.22645238e-07;
    const double a1_ux_R = 6.22616667e-07;

    if (!g_af2 || !g_x0 || !g_y0 || !g_tet_phys)
        return;

    node_phys = (int *)calloc((size_t)node_num, sizeof(int));
    nattach = (int *)calloc((size_t)node_num, sizeof(int));
    if (!node_phys || !nattach)
        goto af2_done;

    for (t = 0; t < tet_num; ++t) {
        int pid = g_tet_phys[t];
        int nd[4] = { tet_node1[t], tet_node2[t], tet_node3[t], tet_node4[t] };
        int k;
        if (pid == 1) n_tet1++;
        else if (pid == 3) n_tet3++;
        for (k = 0; k < 4; ++k) {
            int n = nd[k];
            if (n < 0 || n >= node_num) continue;
            if (node_phys[n] == 0)
                node_phys[n] = pid;
        }
    }

    for (a = 0; a < pc_attach_num; ++a) {
        int n0, n1, n2;
        if (!pc_attach_valid[a]) continue;
        n0 = pc_attach_n0[a]; n1 = pc_attach_n1[a]; n2 = pc_attach_n2[a];
        if (n0 >= 0 && n0 < node_num) nattach[n0]++;
        if (n1 >= 0 && n1 < node_num) nattach[n1]++;
        if (n2 >= 0 && n2 < node_num) nattach[n2]++;
        if (g_sx0) {
            int s = pc_attach_sphere_id[a];
            if (s >= 0 && s < sphere_num) {
                if (g_sx0[s] < 0.0) {
                    attach_fx_L += pc_attach_fax[a]; n_att_L++;
                } else if (g_sx0[s] > 0.0) {
                    attach_fx_R += pc_attach_fax[a]; n_att_R++;
                }
            }
        }
    }

    fr = fopen(out_subpath("/report/af2_region_summary.csv"), "w");
    if (fr)
        fprintf(fr, "phys_id,name,n_tet,n_node,n_eq,ux_eq_mean,uy_eq_mean,"
                    "x_min,x_max,n_attach_nodes\n");

    fc = fopen(out_subpath("/report/af2_cut_nodes.csv"), "w");
    if (fc)
        fprintf(fc, "node,x0,y0,phys_id,side,ux,uy,n_attach,on_cut\n");

    for (i = 0; i < node_num; ++i) {
        double x0 = g_x0[i], y0 = g_y0[i];
        double ux = node_x[i] - g_x0[i];
        double uy = node_y[i] - g_y0[i];
        int pid = node_phys[i];
        int cut = (fabs(fabs(x0) - g_band_half) < 1.0e-4);
        int eq = (fabs(y0) < yeq);
        if (pid == 0) n_n0++;
        else if (pid == 1) {
            n_n1++;
            if (x0 < x1min) x1min = x0;
            if (x0 > x1max) x1max = x0;
            if (eq) { ux1 += ux; uy1 += uy; n_eq1++; }
        } else if (pid == 3) {
            n_n3++;
            if (x0 < x3min) x3min = x0;
            if (x0 > x3max) x3max = x0;
            if (eq) { ux3 += ux; uy3 += uy; n_eq3++; }
        }
        if (cut) {
            n_cut++;
            if (nattach[i] > 0) n_cut_att++;
            if (x0 < 0.0) { ux_cut_L += ux; n_cut_L++; }
            else if (x0 > 0.0) { ux_cut_R += ux; n_cut_R++; }
            if (fc)
                fprintf(fc, "%d,%.8e,%.8e,%d,%s,%.8e,%.8e,%d,1\n",
                        i, x0, y0, pid, (x0 < 0.0) ? "L" : "R",
                        ux, uy, nattach[i]);
        }
    }
    if (n_eq1 > 0) { ux1 /= n_eq1; uy1 /= n_eq1; }
    if (n_eq3 > 0) { ux3 /= n_eq3; uy3 /= n_eq3; }
    if (n_cut_L > 0) ux_cut_L /= n_cut_L;
    if (n_cut_R > 0) ux_cut_R /= n_cut_R;

    if (fr) {
        fprintf(fr, "1,RightFEM,%d,%d,%d,%.8e,%.8e,%.8e,%.8e,%d\n",
                n_tet1, n_n1, n_eq1, ux1, uy1, x1min, x1max, 0);
        fprintf(fr, "3,LeftFEM,%d,%d,%d,%.8e,%.8e,%.8e,%.8e,%d\n",
                n_tet3, n_n3, n_eq3, ux3, uy3, x3min, x3max, 0);
        fprintf(fr, "2,DEMVoid_imported,0,0,0,0,0,0,0,0\n");
        fclose(fr);
    }
    if (fc) fclose(fc);

    if (fb_bond >= 0 && fb_bond < bond_num) {
        int sa = bond_sphereA[fb_bond], sb = bond_sphereB[fb_bond];
        fb_reg = classify_break_region(fb_bond);
        if (sa >= 0 && sb >= 0) {
            fb_ha = g_hop ? g_hop[sa] : -1;
            fb_hb = g_hop ? g_hop[sb] : -1;
            fb_mx = 0.5 * (sphere_x[sa] + sphere_x[sb]);
            fb_my = 0.5 * (sphere_y[sa] + sphere_y[sb]);
        }
        if (fb_reg == 0) fb_reg_name = "DEM";
        else if (fb_reg == 1) fb_reg_name = "INTERFACE";
        else fb_reg_name = "OTHER";
    }

    if (n_eq1 <= 0 || n_eq3 <= 0)
        mech = "AF2_INCOMPLETE_WINGS";
    else if (fb_reg == 1 && step < 1000)
        mech = "AF2_EARLY_IFACE_BREAK";
    else if (fabs(ux1) < uth && fabs(ux3) < uth &&
             a1_ux_L < -1.0e-8 && a1_ux_R > 1.0e-8)
        mech = "AF2_CUT_VOID_SPLITS_MODEI";
    else
        mech = "AF2_CUT_PATH_UNRESOLVED";

    fv = fopen(out_subpath("/report/af2_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "step,%d\n", step);
        fprintf(fv, "load,%.8e\n", load);
        fprintf(fv, "fem_import_ids,1;3\n");
        fprintf(fv, "void_phys_id,2\n");
        fprintf(fv, "void_imported,NO\n");
        fprintf(fv, "band_half,%.8e\n", g_band_half);
        fprintf(fv, "n_tet_id1,%d\n", n_tet1);
        fprintf(fv, "n_tet_id3,%d\n", n_tet3);
        fprintf(fv, "n_node_id1,%d\n", n_n1);
        fprintf(fv, "n_node_id3,%d\n", n_n3);
        fprintf(fv, "x_range_id1,%.8e,%.8e\n", x1min, x1max);
        fprintf(fv, "x_range_id3,%.8e,%.8e\n", x3min, x3max);
        fprintf(fv, "ux_eq_id1,%.8e\n", ux1);
        fprintf(fv, "ux_eq_id3,%.8e\n", ux3);
        fprintf(fv, "uy_eq_id1,%.8e\n", uy1);
        fprintf(fv, "uy_eq_id3,%.8e\n", uy3);
        fprintf(fv, "n_cut_nodes,%d\n", n_cut);
        fprintf(fv, "n_cut_attach_nodes,%d\n", n_cut_att);
        fprintf(fv, "ux_cut_L,%.8e\n", ux_cut_L);
        fprintf(fv, "ux_cut_R,%.8e\n", ux_cut_R);
        fprintf(fv, "n_pc_attach,%d\n", pc_attach_num);
        fprintf(fv, "attach_fx_L,%.8e\n", attach_fx_L);
        fprintf(fv, "attach_fx_R,%.8e\n", attach_fx_R);
        fprintf(fv, "a1_ux_eq_L_ref,%.8e\n", a1_ux_L);
        fprintf(fv, "a1_ux_eq_R_ref,%.8e\n", a1_ux_R);
        fprintf(fv, "first_break_bond,%d\n", fb_bond);
        fprintf(fv, "first_break_region,%s\n", fb_reg_name);
        fprintf(fv, "first_break_hop,%d,%d\n", fb_ha, fb_hb);
        fprintf(fv, "first_break_xy,%.8e,%.8e\n", fb_mx, fb_my);
        fprintf(fv, "first_break_r_over_Rd,%.6f\n", fb_r_over_rd);
        fprintf(fv, "mechanism_verdict,%s\n", mech);
        fprintf(fv, "M2_judged,NO\n");
        fprintf(fv, "repair_done,NO\n");
        fprintf(fv, "note,read_only_id1_id3_cut_path\n");
        fclose(fv);
    }

    printf("[PhaseAF2] tet1/3=%d/%d eq ux1/3=%.3e/%.3e cut=%d att=%d "
           "fb=%d reg=%s hop=%d/%d | %s\n",
           n_tet1, n_tet3, ux1, ux3, n_cut, n_cut_att,
           fb_bond, fb_reg_name, fb_ha, fb_hb, mech);

af2_done:
    free(node_phys);
    free(nattach);
}

#define AF3_SMOKE_STEPS 5000

/* ---- AF3: elastic smoke FEM-DEM-FEM continuity (no bond break) ---- */
static void dump_af3_elastic_diag(int step, double load)
{
    FILE *fv;
    int i, t, a;
    int *node_phys = NULL;
    const double yeq = 0.10 * RD_META;
    const double uth = 1.0e-12;
    int n_eq1 = 0, n_eq3 = 0, n_cut_L = 0, n_cut_R = 0;
    double ux1 = 0, ux3 = 0, ux_cut_L = 0, ux_cut_R = 0;
    double attach_fx_L = 0, attach_fx_R = 0;
    double attach_abs_L = 0, attach_abs_R = 0;
    int n_att_L = 0, n_att_R = 0;
    int n_broken = 0, n_iface_broken = 0;
    double fx_ratio = 0.0;
    const char *mech;
    const double a1_ux_L = -6.22645238e-07;
    const double a1_ux_R = 6.22616667e-07;

    if (!g_af3 || !g_x0 || !g_y0 || !g_tet_phys)
        return;

    node_phys = (int *)calloc((size_t)node_num, sizeof(int));
    if (!node_phys)
        return;
    for (t = 0; t < tet_num; ++t) {
        int pid = g_tet_phys[t];
        int nd[4] = { tet_node1[t], tet_node2[t], tet_node3[t], tet_node4[t] };
        int k;
        for (k = 0; k < 4; ++k) {
            int n = nd[k];
            if (n < 0 || n >= node_num) continue;
            if (node_phys[n] == 0)
                node_phys[n] = pid;
        }
    }

    for (a = 0; a < pc_attach_num; ++a) {
        int s;
        if (!pc_attach_valid[a] || !g_sx0) continue;
        s = pc_attach_sphere_id[a];
        if (s < 0 || s >= sphere_num) continue;
        if (g_sx0[s] < 0.0) {
            attach_fx_L += pc_attach_fax[a];
            attach_abs_L += fabs(pc_attach_fax[a]);
            n_att_L++;
        } else if (g_sx0[s] > 0.0) {
            attach_fx_R += pc_attach_fax[a];
            attach_abs_R += fabs(pc_attach_fax[a]);
            n_att_R++;
        }
    }

    for (i = 0; i < node_num; ++i) {
        double x0 = g_x0[i], y0 = g_y0[i];
        double ux = node_x[i] - g_x0[i];
        int pid = node_phys[i];
        int eq = (fabs(y0) < yeq);
        int cut = (fabs(fabs(x0) - g_band_half) < 1.0e-4);
        if (eq && pid == 1) { ux1 += ux; n_eq1++; }
        if (eq && pid == 3) { ux3 += ux; n_eq3++; }
        if (cut && x0 < 0.0) { ux_cut_L += ux; n_cut_L++; }
        if (cut && x0 > 0.0) { ux_cut_R += ux; n_cut_R++; }
    }
    if (n_eq1 > 0) ux1 /= n_eq1;
    if (n_eq3 > 0) ux3 /= n_eq3;
    if (n_cut_L > 0) ux_cut_L /= n_cut_L;
    if (n_cut_R > 0) ux_cut_R /= n_cut_R;

    for (i = 0; i < bond_num; ++i) {
        if (bond_active[i] != BOND_ACTIVE) {
            n_broken++;
            if (classify_break_region(i) == 1)
                n_iface_broken++;
        }
    }

    {
        double aL = fabs(attach_fx_L), aR = fabs(attach_fx_R);
        double mx = (aL > aR) ? aL : aR;
        double mn = (aL < aR) ? aL : aR;
        fx_ratio = (mx > 1.0e-12) ? (mn / mx) : 0.0;
    }

    if (n_iface_broken > 0)
        mech = "AF3_IFACE_STILL_BREAKS";
    else if (ux3 < -uth && ux1 > uth && fx_ratio >= 0.5)
        mech = "AF3_MODEI_OPEN_BALANCED";
    else if (ux3 < -uth && ux1 > uth)
        mech = "AF3_MODEI_OPEN_UNBALANCED";
    else
        mech = "AF3_STILL_NO_OPEN";

    fv = fopen(out_subpath("/report/af3_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "step,%d\n", step);
        fprintf(fv, "load,%.8e\n", load);
        fprintf(fv, "smoke_steps,%d\n", AF3_SMOKE_STEPS);
        fprintf(fv, "bond_check_break,NO\n");
        fprintf(fv, "ux_eq_id1,%.8e\n", ux1);
        fprintf(fv, "ux_eq_id3,%.8e\n", ux3);
        fprintf(fv, "ux_cut_L,%.8e\n", ux_cut_L);
        fprintf(fv, "ux_cut_R,%.8e\n", ux_cut_R);
        fprintf(fv, "attach_fx_L,%.8e\n", attach_fx_L);
        fprintf(fv, "attach_fx_R,%.8e\n", attach_fx_R);
        fprintf(fv, "attach_abs_L,%.8e\n", attach_abs_L);
        fprintf(fv, "attach_abs_R,%.8e\n", attach_abs_R);
        fprintf(fv, "attach_fx_balance,%.8e\n", fx_ratio);
        fprintf(fv, "n_broken,%d\n", n_broken);
        fprintf(fv, "n_iface_broken,%d\n", n_iface_broken);
        fprintf(fv, "a1_ux_eq_L_ref,%.8e\n", a1_ux_L);
        fprintf(fv, "a1_ux_eq_R_ref,%.8e\n", a1_ux_R);
        fprintf(fv, "mechanism_verdict,%s\n", mech);
        fprintf(fv, "M2_judged,NO\n");
        fprintf(fv, "repair_done,NO\n");
        fprintf(fv, "note,elastic_smoke_no_break_no_topo\n");
        fclose(fv);
    }

    printf("[PhaseAF3] eq ux1/3=%.3e/%.3e cut L/R=%.3e/%.3e "
           "Fx L/R=%.3e/%.3e bal=%.3f iface_brk=%d | %s\n",
           ux1, ux3, ux_cut_L, ux_cut_R,
           attach_fx_L, attach_fx_R, fx_ratio, n_iface_broken, mech);
    free(node_phys);
}

#define AF4_HIST_MAX 200
static FILE *g_af4_hist = NULL;

static int af4_is_c01(int b, int *att_out, int *h1_out)
{
    int a, c, ha, hc;
    if (b < 0 || b >= bond_num || !g_hop)
        return 0;
    a = bond_sphereA[b];
    c = bond_sphereB[b];
    if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num)
        return 0;
    ha = g_hop[a];
    hc = g_hop[c];
    if (!((ha == 0 && hc == 1) || (ha == 1 && hc == 0)))
        return 0;
    if (att_out) *att_out = (ha == 0) ? a : c;
    if (h1_out) *h1_out = (ha == 1) ? a : c;
    return 1;
}

static void af4_c01_kinematics(int b, double *du_x, double *du_y, double *du_n,
                               double *L_over_L0, double *nx, double *ny)
{
    int att, h1;
    double xa0, ya0, xh0, yh0, L0, L, ux_a, uy_a, ux_h, uy_h, nn;
    *du_x = *du_y = *du_n = 0.0;
    *L_over_L0 = 1.0;
    *nx = *ny = 0.0;
    if (!af4_is_c01(b, &att, &h1) || !g_sx0 || !g_sy0)
        return;
    xa0 = g_sx0[att]; ya0 = g_sy0[att];
    xh0 = g_sx0[h1]; yh0 = g_sy0[h1];
    L0 = bond_L0[b];
    if (L0 < 1e-18) return;
    *nx = (xh0 - xa0) / L0;
    *ny = (yh0 - ya0) / L0;
    nn = sqrt((*nx) * (*nx) + (*ny) * (*ny));
    if (nn > 1e-12) { *nx /= nn; *ny /= nn; }
    ux_a = sphere_x[att] - xa0;
    uy_a = sphere_y[att] - ya0;
    ux_h = sphere_x[h1] - xh0;
    uy_h = sphere_y[h1] - yh0;
    *du_x = ux_h - ux_a;
    *du_y = uy_h - uy_a;
    *du_n = (*du_x) * (*nx) + (*du_y) * (*ny);
    {
        double dx = sphere_x[h1] - sphere_x[att];
        double dy = sphere_y[h1] - sphere_y[att];
        L = sqrt(dx * dx + dy * dy);
        *L_over_L0 = L / L0;
    }
}

static void dump_af4_step0(void)
{
    FILE *fp;
    int b, n = 0, n_ten = 0, n_comp = 0;
    double max_fn = 0, max_LL0 = 1.0, max_dun = 0;
    int bmax = -1;

    if (!g_af4 || !g_sx0 || !g_hop)
        return;
    fp = fopen(out_subpath("/report/af4_c01_step0.csv"), "w");
    if (fp)
        fprintf(fp, "bond,att,h1,x_att,y_att,x_h1,y_h1,L0,L_over_L0,nx,ny,"
                    "du_x,du_y,du_n,fn,side\n");
    for (b = 0; b < bond_num; ++b) {
        int att, h1;
        double du_x, du_y, du_n, LL0, nx, ny, fn;
        if (!af4_is_c01(b, &att, &h1))
            continue;
        n++;
        af4_c01_kinematics(b, &du_x, &du_y, &du_n, &LL0, &nx, &ny);
        fn = bond_fn[b];
        if (fn > 0.0) n_ten++;
        else if (fn < 0.0) n_comp++;
        if (fn > max_fn) { max_fn = fn; bmax = b; max_LL0 = LL0; max_dun = du_n; }
        if (fp)
            fprintf(fp, "%d,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                        "%.8e,%.8e,%.8e,%.8e,%s\n",
                    b, att, h1, g_sx0[att], g_sy0[att], g_sx0[h1], g_sy0[h1],
                    bond_L0[b], LL0, nx, ny, du_x, du_y, du_n, fn,
                    (g_sx0[att] < 0.0) ? "L" : "R");
    }
    if (fp) fclose(fp);
    g_af4_hist = fopen(out_subpath("/report/af4_c01_fn_hist.csv"), "w");
    if (g_af4_hist)
        fprintf(g_af4_hist, "step,load,n_c01,max_fn,max_fn_bond,mean_fn_L,mean_fn_R,"
                            "n_over_Ft,max_du_n,max_L_over_L0\n");
    printf("[PhaseAF4] step0 C01 n=%d ten/comp=%d/%d max_fn=%.3e (Ft=%.1e) "
           "bond=%d L/L0=%.6f du_n=%.3e\n",
           n, n_ten, n_comp, max_fn, FT_BREAK, bmax, max_LL0, max_dun);
}

static void sample_af4_hist(int step, double load)
{
    int b, n = 0, n_over = 0, nL = 0, nR = 0;
    double max_fn = 0, sumL = 0, sumR = 0, max_dun = 0, max_LL0 = 1.0;
    int bmax = -1;
    if (!g_af4 || !g_af4_hist || !g_sx0)
        return;
    for (b = 0; b < bond_num; ++b) {
        int att, h1;
        double du_x, du_y, du_n, LL0, nx, ny, fn;
        if (!af4_is_c01(b, &att, &h1))
            continue;
        if (bond_active[b] != BOND_ACTIVE && bond_break_step[b] != step)
            continue;
        n++;
        af4_c01_kinematics(b, &du_x, &du_y, &du_n, &LL0, &nx, &ny);
        fn = (bond_break_step[b] == step) ? bond_break_force[b] : bond_fn[b];
        if (fn > max_fn) { max_fn = fn; bmax = b; }
        if (du_n > max_dun) max_dun = du_n;
        if (LL0 > max_LL0) max_LL0 = LL0;
        if (fn > FT_BREAK) n_over++;
        if (g_sx0[att] < 0.0) { sumL += fn; nL++; }
        else { sumR += fn; nR++; }
    }
    fprintf(g_af4_hist, "%d,%.8e,%d,%.8e,%d,%.8e,%.8e,%d,%.8e,%.8e\n",
            step, load, n, max_fn, bmax,
            nL ? sumL / nL : 0.0, nR ? sumR / nR : 0.0,
            n_over, max_dun, max_LL0);
}

static void dump_af4_fb_diag(int step, double load, int fb_bond, double fb_r_over_rd)
{
    FILE *fv, *fd;
    int att = -1, h1 = -1, is_c01;
    double du_x = 0, du_y = 0, du_n = 0, LL0 = 1, nx = 0, ny = 0;
    double fn_break = 0, L0 = 0;
    int n_c01 = 0, n_c01_over = 0;
    int nL = 0, nR = 0;
    double meanL = 0, meanR = 0;
    const char *mech;
    int b;

    if (!g_af4)
        return;
    is_c01 = af4_is_c01(fb_bond, &att, &h1);
    if (is_c01) {
        af4_c01_kinematics(fb_bond, &du_x, &du_y, &du_n, &LL0, &nx, &ny);
        fn_break = bond_break_force[fb_bond];
        L0 = bond_L0[fb_bond];
    }
    fd = fopen(out_subpath("/report/af4_c01_at_break.csv"), "w");
    if (fd)
        fprintf(fd, "bond,att,h1,side,nx,ny,du_x,du_y,du_n,L_over_L0,fn,broke\n");
    for (b = 0; b < bond_num; ++b) {
        int a2, h2;
        double dx, dy, dn, ll, nnx, nny, fn;
        int broke;
        if (!af4_is_c01(b, &a2, &h2))
            continue;
        n_c01++;
        af4_c01_kinematics(b, &dx, &dy, &dn, &ll, &nnx, &nny);
        broke = (bond_break_step[b] == step);
        fn = broke ? bond_break_force[b] : bond_fn[b];
        if (fn > FT_BREAK) n_c01_over++;
        if (g_sx0[a2] < 0.0) { meanL += fn; nL++; }
        else { meanR += fn; nR++; }
        if (fd)
            fprintf(fd, "%d,%d,%d,%s,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%d\n",
                    b, a2, h2, (g_sx0[a2] < 0.0) ? "L" : "R",
                    nnx, nny, dx, dy, dn, ll, fn, broke);
    }
    if (fd) fclose(fd);
    if (nL) meanL /= nL;
    if (nR) meanR /= nR;

    if (!is_c01)
        mech = "AF4_FIRST_BREAK_NOT_C01";
    else if (fabs(du_y) > 5.0 * (fabs(du_x) + 1e-18) && du_n > 0.0)
        mech = "AF4_Y_STRETCH_DOMINATES";
    else if (LL0 > 1.001 && step <= 5)
        mech = "AF4_GEOM_PRESTRAIN";
    else if (fn_break > FT_BREAK && step < 500)
        mech = "AF4_FT_TOO_LOW_FOR_IFACE";
    else
        mech = "AF4_EARLY_IFACE_UNRESOLVED";

    fv = fopen(out_subpath("/report/af4_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "step,%d\n", step);
        fprintf(fv, "load,%.8e\n", load);
        fprintf(fv, "Ft,%.8e\n", FT_BREAK);
        fprintf(fv, "first_break_bond,%d\n", fb_bond);
        fprintf(fv, "first_break_is_c01,%d\n", is_c01);
        fprintf(fv, "first_break_r_over_Rd,%.6f\n", fb_r_over_rd);
        fprintf(fv, "att,h1,%d,%d\n", att, h1);
        fprintf(fv, "nx,ny,%.8e,%.8e\n", nx, ny);
        fprintf(fv, "du_x,%.8e\n", du_x);
        fprintf(fv, "du_y,%.8e\n", du_y);
        fprintf(fv, "du_n,%.8e\n", du_n);
        fprintf(fv, "L0,%.8e\n", L0);
        fprintf(fv, "L_over_L0,%.8e\n", LL0);
        fprintf(fv, "fn_break,%.8e\n", fn_break);
        fprintf(fv, "fn_over_Ft,%.8e\n", (FT_BREAK > 0) ? fn_break / FT_BREAK : 0);
        fprintf(fv, "n_c01,%d\n", n_c01);
        fprintf(fv, "n_c01_over_Ft,%d\n", n_c01_over);
        fprintf(fv, "mean_fn_L,%.8e\n", meanL);
        fprintf(fv, "mean_fn_R,%.8e\n", meanR);
        fprintf(fv, "mechanism_verdict,%s\n", mech);
        fprintf(fv, "M2_judged,NO\n");
        fprintf(fv, "repair_done,NO\n");
        fprintf(fv, "note,read_only_iface_early_break\n");
        fclose(fv);
    }
    printf("[PhaseAF4] fb=%d c01=%d du_x/y/n=%.3e/%.3e/%.3e L/L0=%.6f "
           "fn=%.3e Ft=%.1e | %s\n",
           fb_bond, is_c01, du_x, du_y, du_n, LL0, fn_break, FT_BREAK, mech);
}

static void dump_af5_fb_diag(int step, double load, int fb_bond, double fb_r_over_rd)
{
    FILE *fv;
    int i, t, b, n_iface = 0, n_dem = 0, n_c01_ft0 = 0, n_c01_ft = 0;
    int *node_phys = NULL;
    const double yeq = 0.10 * RD_META;
    const double uth = 1.0e-12;
    int n_eq1 = 0, n_eq3 = 0;
    double ux1 = 0, ux3 = 0;
    int fb_reg = -1, fb_ha = -1, fb_hb = -1, is_c01 = 0;
    const char *mech;
    const char *regn = "none";
    const double af3_ux1 = 2.63506447e-06;
    const double af3_ux3 = -1.08559869e-06;

    if (!g_af5)
        return;
    node_phys = (int *)calloc((size_t)node_num, sizeof(int));
    if (node_phys && g_tet_phys) {
        for (t = 0; t < tet_num; ++t) {
            int pid = g_tet_phys[t];
            int nd[4] = { tet_node1[t], tet_node2[t], tet_node3[t], tet_node4[t] };
            int k;
            for (k = 0; k < 4; ++k) {
                int n = nd[k];
                if (n >= 0 && n < node_num && node_phys[n] == 0)
                    node_phys[n] = pid;
            }
        }
        for (i = 0; i < node_num; ++i) {
            double ux, y0;
            int pid = node_phys[i];
            if (!g_x0 || !g_y0) continue;
            y0 = g_y0[i];
            if (fabs(y0) >= yeq) continue;
            ux = node_x[i] - g_x0[i];
            if (pid == 1) { ux1 += ux; n_eq1++; }
            if (pid == 3) { ux3 += ux; n_eq3++; }
        }
        if (n_eq1 > 0) ux1 /= n_eq1;
        if (n_eq3 > 0) ux3 /= n_eq3;
    }
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) {
            int r = classify_break_region(b);
            if (r == 1) n_iface++;
            else if (r == 0) n_dem++;
        }
        if (af4_is_c01(b, NULL, NULL)) {
            if (bond_ft[b] <= 0.0) n_c01_ft0++;
            else n_c01_ft++;
        }
    }
    if (fb_bond >= 0 && fb_bond < bond_num) {
        int sa = bond_sphereA[fb_bond], sb = bond_sphereB[fb_bond];
        fb_reg = classify_break_region(fb_bond);
        is_c01 = af4_is_c01(fb_bond, NULL, NULL);
        if (sa >= 0 && sb >= 0 && g_hop) {
            fb_ha = g_hop[sa];
            fb_hb = g_hop[sb];
        }
        if (fb_reg == 0) regn = "DEM";
        else if (fb_reg == 1) regn = "INTERFACE";
        else regn = "OTHER";
    }

    if (n_iface > 0)
        mech = "AF5_IFACE_STILL_BREAKS";
    else if (fb_bond < 0)
        mech = "AF5_NO_BREAK_YET";
    else if (fb_reg == 0 && ux3 < -uth && ux1 > uth)
        mech = "AF5_DEM_BREAK_MODEI_OPEN";
    else if (fb_reg == 0)
        mech = "AF5_DEM_BREAK_NO_OPEN";
    else
        mech = "AF5_BREAK_NOT_DEM";

    {
        char p_verdict[640], p_win[640];
        int k, nwrite = 1;
        snprintf(p_verdict, sizeof(p_verdict), "%s",
                 out_subpath("/report/af5_verdict.csv"));
        if (step == AF3_SMOKE_STEPS) {
            snprintf(p_win, sizeof(p_win), "%s",
                     out_subpath("/report/af5_window5000.csv"));
            nwrite = 2;
        }
        for (k = 0; k < nwrite; ++k) {
            fv = fopen((k == 0) ? p_verdict : p_win, "w");
            if (!fv)
                continue;
            fprintf(fv, "metric,value\n");
            fprintf(fv, "step,%d\n", step);
            fprintf(fv, "load,%.8e\n", load);
            fprintf(fv, "n_c01_never,%d\n", n_c01_ft0);
            fprintf(fv, "n_c01_ft_left,%d\n", n_c01_ft);
            fprintf(fv, "n_iface_broken,%d\n", n_iface);
            fprintf(fv, "n_dem_broken,%d\n", n_dem);
            fprintf(fv, "ux_eq_id1,%.8e\n", ux1);
            fprintf(fv, "ux_eq_id3,%.8e\n", ux3);
            fprintf(fv, "af3_ux_eq_id1_ref,%.8e\n", af3_ux1);
            fprintf(fv, "af3_ux_eq_id3_ref,%.8e\n", af3_ux3);
            fprintf(fv, "first_break_bond,%d\n", fb_bond);
            fprintf(fv, "first_break_region,%s\n", regn);
            fprintf(fv, "first_break_is_c01,%d\n", is_c01);
            fprintf(fv, "first_break_hop,%d,%d\n", fb_ha, fb_hb);
            fprintf(fv, "first_break_r_over_Rd,%.6f\n", fb_r_over_rd);
            fprintf(fv, "mechanism_verdict,%s\n", mech);
            fprintf(fv, "M2_judged,NO\n");
            fprintf(fv, "note,c01_never_dem_ft_freeze\n");
            fclose(fv);
        }
    }
    printf("[PhaseAF5] iface_brk=%d dem_brk=%d eq ux1/3=%.3e/%.3e "
           "fb=%d reg=%s c01=%d hop=%d/%d | %s\n",
           n_iface, n_dem, ux1, ux3, fb_bond, regn, is_c01, fb_ha, fb_hb, mech);
    free(node_phys);
}

static int af6_min_hop(int b, int *ha_out, int *hb_out)
{
    int a, c, ha, hc;
    if (b < 0 || b >= bond_num || !g_hop)
        return -1;
    a = bond_sphereA[b];
    c = bond_sphereB[b];
    if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num)
        return -1;
    ha = g_hop[a];
    hc = g_hop[c];
    if (ha_out) *ha_out = ha;
    if (hb_out) *hb_out = hc;
    if (ha < 0 || hc < 0)
        return -1;
    return (ha < hc) ? ha : hc;
}

static void dump_af6_fb_diag(int step, double load, int fb_bond, double fb_r_over_rd)
{
    FILE *fv;
    int i, t, b, n_iface = 0, n_dem = 0;
    int n_min0_never = 0, n_min0_ft = 0, n_c01 = 0, n_w0 = 0, n_min0_other = 0;
    int *node_phys = NULL;
    const double yeq = 0.10 * RD_META;
    const double uth = 1.0e-12;
    int n_eq1 = 0, n_eq3 = 0;
    double ux1 = 0, ux3 = 0;
    int fb_reg = -1, fb_ha = -1, fb_hb = -1, fb_minh = -1;
    const char *mech;
    const char *regn = "none";
    const double af3_ux1 = 2.63506447e-06;
    const double af3_ux3 = -1.08559869e-06;

    if (!g_af6)
        return;
    node_phys = (int *)calloc((size_t)node_num, sizeof(int));
    if (node_phys && g_tet_phys) {
        for (t = 0; t < tet_num; ++t) {
            int pid = g_tet_phys[t];
            int nd[4] = { tet_node1[t], tet_node2[t], tet_node3[t], tet_node4[t] };
            int k;
            for (k = 0; k < 4; ++k) {
                int n = nd[k];
                if (n >= 0 && n < node_num && node_phys[n] == 0)
                    node_phys[n] = pid;
            }
        }
        for (i = 0; i < node_num; ++i) {
            double ux, y0;
            int pid = node_phys[i];
            if (!g_x0 || !g_y0) continue;
            y0 = g_y0[i];
            if (fabs(y0) >= yeq) continue;
            ux = node_x[i] - g_x0[i];
            if (pid == 1) { ux1 += ux; n_eq1++; }
            if (pid == 3) { ux3 += ux; n_eq3++; }
        }
        if (n_eq1 > 0) ux1 /= n_eq1;
        if (n_eq3 > 0) ux3 /= n_eq3;
    }
    for (b = 0; b < bond_num; ++b) {
        int ha, hb, hmin, hmax;
        if (bond_active[b] != BOND_ACTIVE) {
            int r = classify_break_region(b);
            if (r == 1) n_iface++;
            else if (r == 0) n_dem++;
        }
        hmin = af6_min_hop(b, &ha, &hb);
        if (hmin != 0)
            continue;
        hmax = (ha > hb) ? ha : hb;
        if (bond_ft[b] <= 0.0) n_min0_never++;
        else n_min0_ft++;
        if (hmax == 0) n_w0++;
        else if (hmax == 1) n_c01++;
        else n_min0_other++;
    }
    if (fb_bond >= 0 && fb_bond < bond_num) {
        fb_reg = classify_break_region(fb_bond);
        fb_minh = af6_min_hop(fb_bond, &fb_ha, &fb_hb);
        if (fb_reg == 0) regn = "DEM";
        else if (fb_reg == 1) regn = "INTERFACE";
        else regn = "OTHER";
    }

    if (n_min0_ft > 0)
        mech = "AF6_MIN0_FT_LEFT";
    else if (n_iface > 0)
        mech = "AF6_IFACE_STILL_BREAKS";
    else if (fb_bond < 0)
        mech = "AF6_NO_BREAK_YET";
    else if (fb_minh == 0)
        mech = "AF6_BREAK_STILL_MIN0";
    else if (fb_reg == 0 && ux3 < -uth && ux1 > uth)
        mech = "AF6_DEM_BREAK_MODEI_OPEN";
    else if (fb_reg == 0)
        mech = "AF6_DEM_BREAK_NO_OPEN";
    else
        mech = "AF6_BREAK_NOT_DEM";

    {
        char p_verdict[640], p_win[640];
        int k, nwrite = 1;
        snprintf(p_verdict, sizeof(p_verdict), "%s",
                 out_subpath("/report/af6_verdict.csv"));
        if (step == AF3_SMOKE_STEPS) {
            snprintf(p_win, sizeof(p_win), "%s",
                     out_subpath("/report/af6_window5000.csv"));
            nwrite = 2;
        }
        for (k = 0; k < nwrite; ++k) {
            fv = fopen((k == 0) ? p_verdict : p_win, "w");
            if (!fv)
                continue;
            fprintf(fv, "metric,value\n");
            fprintf(fv, "step,%d\n", step);
            fprintf(fv, "load,%.8e\n", load);
            fprintf(fv, "n_min0_never,%d\n", n_min0_never);
            fprintf(fv, "n_min0_ft_left,%d\n", n_min0_ft);
            fprintf(fv, "n_within0,%d\n", n_w0);
            fprintf(fv, "n_c01,%d\n", n_c01);
            fprintf(fv, "n_min0_other,%d\n", n_min0_other);
            fprintf(fv, "n_iface_broken,%d\n", n_iface);
            fprintf(fv, "n_dem_broken,%d\n", n_dem);
            fprintf(fv, "ux_eq_id1,%.8e\n", ux1);
            fprintf(fv, "ux_eq_id3,%.8e\n", ux3);
            fprintf(fv, "af3_ux_eq_id1_ref,%.8e\n", af3_ux1);
            fprintf(fv, "af3_ux_eq_id3_ref,%.8e\n", af3_ux3);
            fprintf(fv, "first_break_bond,%d\n", fb_bond);
            fprintf(fv, "first_break_region,%s\n", regn);
            fprintf(fv, "first_break_min_hop,%d\n", fb_minh);
            fprintf(fv, "first_break_hop,%d,%d\n", fb_ha, fb_hb);
            fprintf(fv, "first_break_r_over_Rd,%.6f\n", fb_r_over_rd);
            fprintf(fv, "mechanism_verdict,%s\n", mech);
            fprintf(fv, "M2_judged,NO\n");
            fprintf(fv, "note,minhop0_never_dem_ft_freeze\n");
            fclose(fv);
        }
    }
    printf("[PhaseAF6] iface_brk=%d dem_brk=%d min0_never/ft=%d/%d "
           "eq ux1/3=%.3e/%.3e fb=%d reg=%s minh=%d hop=%d/%d | %s\n",
           n_iface, n_dem, n_min0_never, n_min0_ft, ux1, ux3,
           fb_bond, regn, fb_minh, fb_ha, fb_hb, mech);
    free(node_phys);
}

#define AF7_Y_END   (0.80 * RD_META)
#define AF7_R_CTR   (0.20 * RD_META)
#define AF7_TEN_FRAC 0.10

static FILE *g_af7_hist = NULL;

/* 1=loading-end DEM, 2=center horiz DEM, 0=other/skip */
static int af7_cohort(int b, double *xm_out, double *ym_out)
{
    int a, c, ha, hc, hmin, cls;
    double xm, ym;
    if (b < 0 || b >= bond_num || !g_hop || !g_sx0 || !g_sy0)
        return 0;
    a = bond_sphereA[b];
    c = bond_sphereB[b];
    if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num)
        return 0;
    ha = g_hop[a];
    hc = g_hop[c];
    if (ha < 0 || hc < 0)
        return 0;
    hmin = (ha < hc) ? ha : hc;
    if (hmin < 1)
        return 0;
    xm = 0.5 * (g_sx0[a] + g_sx0[c]);
    ym = 0.5 * (g_sy0[a] + g_sy0[c]);
    if (xm_out) *xm_out = xm;
    if (ym_out) *ym_out = ym;
    if (fabs(ym) >= AF7_Y_END)
        return 1;
    cls = bond_ang_class(a, c, NULL);
    if (cls == 0 && fabs(xm) <= AF7_R_CTR && fabs(ym) <= AF7_R_CTR)
        return 2;
    return 0;
}

static double af7_bond_fn(int b, int step)
{
    if (bond_break_step[b] == step)
        return bond_break_force[b];
    return bond_fn[b];
}

static void af7_attach_fx_bands(double *abs_end, double *abs_ctr,
                                int *n_end, int *n_ctr)
{
    int a;
    *abs_end = *abs_ctr = 0.0;
    *n_end = *n_ctr = 0;
    for (a = 0; a < pc_attach_num; ++a) {
        int s = pc_attach_sphere_id[a];
        double y0, fx, c2;
        if (s < 0 || s >= sphere_num || !pc_attach_valid[a])
            continue;
        if (!g_sy0) continue;
        y0 = g_sy0[s];
        c2 = pc_force_channel_last_fx(s);
        fx = pc_attach_fax[a] + c2;
        if (fabs(y0) >= AF7_Y_END) {
            *abs_end += (fx >= 0.0) ? fx : -fx;
            (*n_end)++;
        } else if (fabs(y0) <= AF7_R_CTR) {
            *abs_ctr += (fx >= 0.0) ? fx : -fx;
            (*n_ctr)++;
        }
    }
}

static void dump_af7_open_hist(void)
{
    if (!g_af7)
        return;
    g_af7_hist = fopen(out_subpath("/report/af7_fn_hist.csv"), "w");
    if (g_af7_hist)
        fprintf(g_af7_hist,
                "step,load,"
                "n_end,n_end_ten,n_end_comp,max_fn_end,mean_fn_end,mean_fn_end_ten,"
                "n_end_halfFt,n_end_overFt,"
                "n_end_top,n_end_bot,max_fn_end_top,max_fn_end_bot,"
                "n_ctr,n_ctr_ten,n_ctr_comp,max_fn_ctr,mean_fn_ctr,mean_fn_ctr_ten,"
                "n_ctr_halfFt,ratio_end_over_ctr,"
                "att_abs_fx_end,att_abs_fx_ctr,n_att_end,n_att_ctr\n");
}

static void sample_af7_hist(int step, double load)
{
    int b;
    int n_end = 0, n_end_ten = 0, n_end_comp = 0, n_end_half = 0, n_end_ft = 0;
    int n_end_top = 0, n_end_bot = 0;
    int n_ctr = 0, n_ctr_ten = 0, n_ctr_comp = 0, n_ctr_half = 0;
    double max_end = 0, sum_end = 0, sum_end_ten = 0;
    double max_end_top = 0, max_end_bot = 0;
    double max_ctr = 0, sum_ctr = 0, sum_ctr_ten = 0;
    double att_end = 0, att_ctr = 0, ratio;
    int n_att_end = 0, n_att_ctr = 0;
    if (!g_af7 || !g_af7_hist)
        return;
    for (b = 0; b < bond_num; ++b) {
        int coh;
        double xm, ym, fn;
        if (bond_active[b] != BOND_ACTIVE && bond_break_step[b] != step)
            continue;
        coh = af7_cohort(b, &xm, &ym);
        if (coh == 0)
            continue;
        fn = af7_bond_fn(b, step);
        if (coh == 1) {
            n_end++;
            sum_end += fn;
            if (fn > max_end) max_end = fn;
            if (fn > 0.0) { n_end_ten++; sum_end_ten += fn; }
            else if (fn < 0.0) n_end_comp++;
            if (fn > 0.5 * FT_BREAK) n_end_half++;
            if (fn > FT_BREAK) n_end_ft++;
            if (ym >= 0.0) {
                n_end_top++;
                if (fn > max_end_top) max_end_top = fn;
            } else {
                n_end_bot++;
                if (fn > max_end_bot) max_end_bot = fn;
            }
        } else {
            n_ctr++;
            sum_ctr += fn;
            if (fn > max_ctr) max_ctr = fn;
            if (fn > 0.0) { n_ctr_ten++; sum_ctr_ten += fn; }
            else if (fn < 0.0) n_ctr_comp++;
            if (fn > 0.5 * FT_BREAK) n_ctr_half++;
        }
    }
    af7_attach_fx_bands(&att_end, &att_ctr, &n_att_end, &n_att_ctr);
    ratio = (fabs(max_ctr) > 1.0e-18) ? (max_end / max_ctr) : 0.0;
    fprintf(g_af7_hist,
            "%d,%.8e,"
            "%d,%d,%d,%.8e,%.8e,%.8e,"
            "%d,%d,"
            "%d,%d,%.8e,%.8e,"
            "%d,%d,%d,%.8e,%.8e,%.8e,"
            "%d,%.8e,"
            "%.8e,%.8e,%d,%d\n",
            step, load,
            n_end, n_end_ten, n_end_comp, max_end,
            n_end ? sum_end / n_end : 0.0,
            n_end_ten ? sum_end_ten / n_end_ten : 0.0,
            n_end_half, n_end_ft,
            n_end_top, n_end_bot, max_end_top, max_end_bot,
            n_ctr, n_ctr_ten, n_ctr_comp, max_ctr,
            n_ctr ? sum_ctr / n_ctr : 0.0,
            n_ctr_ten ? sum_ctr_ten / n_ctr_ten : 0.0,
            n_ctr_half, ratio,
            att_end, att_ctr, n_att_end, n_att_ctr);
}

static void dump_af7_fb_diag(int step, double load, int fb_bond, double fb_r_over_rd)
{
    FILE *fv, *fe, *fc;
    int b, n_iface = 0, n_dem = 0;
    int n_end = 0, n_end_ten = 0, n_end_comp = 0, n_end_ft = 0;
    int n_end_top = 0, n_end_bot = 0, n_end_brk_top = 0, n_end_brk_bot = 0;
    int n_ctr = 0, n_ctr_ten = 0, n_ctr_comp = 0;
    double max_end = 0, max_ctr = 0, sum_end = 0, sum_ctr = 0;
    double max_end_top = 0, max_end_bot = 0;
    double att_end = 0, att_ctr = 0, ratio;
    int n_att_end = 0, n_att_ctr = 0;
    int fb_reg = -1, fb_ha = -1, fb_hb = -1, fb_minh = -1, fb_coh = 0;
    const char *mech, *regn = "none", *cohn = "other";

    if (!g_af7)
        return;
    fe = fopen(out_subpath("/report/af7_end_bonds.csv"), "w");
    if (fe)
        fprintf(fe, "bond,a,c,ha,hc,xmid,ymid,fn,broke,side\n");
    fc = fopen(out_subpath("/report/af7_center_bonds.csv"), "w");
    if (fc)
        fprintf(fc, "bond,a,c,ha,hc,xmid,ymid,fn,broke\n");
    for (b = 0; b < bond_num; ++b) {
        int coh, ha, hb;
        double xm, ym, fn;
        int broke = (bond_break_step[b] == step);
        if (bond_active[b] != BOND_ACTIVE) {
            int r = classify_break_region(b);
            if (r == 1) n_iface++;
            else if (r == 0) n_dem++;
        }
        if (bond_active[b] != BOND_ACTIVE && !broke)
            continue;
        coh = af7_cohort(b, &xm, &ym);
        if (coh == 0)
            continue;
        fn = af7_bond_fn(b, step);
        af6_min_hop(b, &ha, &hb);
        if (coh == 1) {
            n_end++;
            sum_end += fn;
            if (fn > max_end) max_end = fn;
            if (fn > 0.0) n_end_ten++;
            else if (fn < 0.0) n_end_comp++;
            if (fn > FT_BREAK) n_end_ft++;
            if (ym >= 0.0) {
                n_end_top++;
                if (fn > max_end_top) max_end_top = fn;
                if (broke) n_end_brk_top++;
            } else {
                n_end_bot++;
                if (fn > max_end_bot) max_end_bot = fn;
                if (broke) n_end_brk_bot++;
            }
            if (fe)
                fprintf(fe, "%d,%d,%d,%d,%d,%.8e,%.8e,%.8e,%d,%s\n",
                        b, bond_sphereA[b], bond_sphereB[b], ha, hb,
                        xm, ym, fn, broke, (ym >= 0.0) ? "top" : "bot");
        } else {
            n_ctr++;
            sum_ctr += fn;
            if (fn > max_ctr) max_ctr = fn;
            if (fn > 0.0) n_ctr_ten++;
            else if (fn < 0.0) n_ctr_comp++;
            if (fc)
                fprintf(fc, "%d,%d,%d,%d,%d,%.8e,%.8e,%.8e,%d\n",
                        b, bond_sphereA[b], bond_sphereB[b], ha, hb,
                        xm, ym, fn, broke);
        }
    }
    if (fe) fclose(fe);
    if (fc) fclose(fc);
    af7_attach_fx_bands(&att_end, &att_ctr, &n_att_end, &n_att_ctr);
    ratio = (fabs(max_ctr) > 1.0e-18) ? (max_end / max_ctr) : 0.0;
    if (fb_bond >= 0 && fb_bond < bond_num) {
        fb_reg = classify_break_region(fb_bond);
        fb_minh = af6_min_hop(fb_bond, &fb_ha, &fb_hb);
        fb_coh = af7_cohort(fb_bond, NULL, NULL);
        if (fb_reg == 0) regn = "DEM";
        else if (fb_reg == 1) regn = "INTERFACE";
        else regn = "OTHER";
        if (fb_coh == 1) cohn = "end";
        else if (fb_coh == 2) cohn = "center";
    }
    if (n_iface > 0)
        mech = "AF7_IFACE_POLLUTED";
    else if (fb_bond < 0)
        mech = "AF7_NO_BREAK_YET";
    else if (max_ctr <= AF7_TEN_FRAC * FT_BREAK)
        mech = "AF7_A_CENTER_NO_TENSION";
    else
        mech = "AF7_B_END_WINS_RACE";

    fv = fopen(out_subpath("/report/af7_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "step,%d\n", step);
        fprintf(fv, "load,%.8e\n", load);
        fprintf(fv, "n_iface_broken,%d\n", n_iface);
        fprintf(fv, "n_dem_broken,%d\n", n_dem);
        fprintf(fv, "n_end,%d\n", n_end);
        fprintf(fv, "n_end_ten,%d\n", n_end_ten);
        fprintf(fv, "n_end_comp,%d\n", n_end_comp);
        fprintf(fv, "n_end_overFt,%d\n", n_end_ft);
        fprintf(fv, "max_fn_end,%.8e\n", max_end);
        fprintf(fv, "mean_fn_end,%.8e\n", n_end ? sum_end / n_end : 0.0);
        fprintf(fv, "max_fn_end_over_Ft,%.8e\n", max_end / FT_BREAK);
        fprintf(fv, "n_end_top,%d\n", n_end_top);
        fprintf(fv, "n_end_bot,%d\n", n_end_bot);
        fprintf(fv, "n_end_broke_top,%d\n", n_end_brk_top);
        fprintf(fv, "n_end_broke_bot,%d\n", n_end_brk_bot);
        fprintf(fv, "max_fn_end_top,%.8e\n", max_end_top);
        fprintf(fv, "max_fn_end_bot,%.8e\n", max_end_bot);
        fprintf(fv, "n_center_h,%d\n", n_ctr);
        fprintf(fv, "n_center_h_ten,%d\n", n_ctr_ten);
        fprintf(fv, "n_center_h_comp,%d\n", n_ctr_comp);
        fprintf(fv, "max_fn_center,%.8e\n", max_ctr);
        fprintf(fv, "mean_fn_center,%.8e\n", n_ctr ? sum_ctr / n_ctr : 0.0);
        fprintf(fv, "max_fn_center_over_Ft,%.8e\n", max_ctr / FT_BREAK);
        fprintf(fv, "ratio_max_end_over_center,%.8e\n", ratio);
        fprintf(fv, "att_abs_fx_end,%.8e\n", att_end);
        fprintf(fv, "att_abs_fx_ctr,%.8e\n", att_ctr);
        fprintf(fv, "n_att_end,%d\n", n_att_end);
        fprintf(fv, "n_att_ctr,%d\n", n_att_ctr);
        fprintf(fv, "first_break_bond,%d\n", fb_bond);
        fprintf(fv, "first_break_region,%s\n", regn);
        fprintf(fv, "first_break_cohort,%s\n", cohn);
        fprintf(fv, "first_break_min_hop,%d\n", fb_minh);
        fprintf(fv, "first_break_hop,%d,%d\n", fb_ha, fb_hb);
        fprintf(fv, "first_break_r_over_Rd,%.6f\n", fb_r_over_rd);
        fprintf(fv, "center_tension_threshold_Ft_frac,%.4f\n", AF7_TEN_FRAC);
        fprintf(fv, "mechanism_verdict,%s\n", mech);
        fprintf(fv, "M2_judged,NO\n");
        fprintf(fv, "note,end_vs_center_fn_race_pre_first_break\n");
        fclose(fv);
    }
    printf("[PhaseAF7] end max_fn/Ft=%.3f ctr max_fn/Ft=%.3f "
           "end ten/comp=%d/%d ctr ten/comp=%d/%d "
           "fb=%d reg=%s coh=%s top/bot_brk=%d/%d | %s\n",
           max_end / FT_BREAK, max_ctr / FT_BREAK,
           n_end_ten, n_end_comp, n_ctr_ten, n_ctr_comp,
           fb_bond, regn, cohn, n_end_brk_top, n_end_brk_bot, mech);
}

#define AF8_NB 5

static FILE *g_af8_hist = NULL;

static int af8_ybin(double y)
{
    int k = (int)(fabs(y) / (0.20 * RD_META));
    if (k < 0) k = 0;
    if (k >= AF8_NB) k = AF8_NB - 1;
    return k;
}

static void af8_collect(int n_fem[2][AF8_NB], int n_cut[2][AF8_NB],
                       double sum_ux[2][AF8_NB], double sum_absux[2][AF8_NB],
                       double sum_absfx[2][AF8_NB],
                       double sum_cut_ux[2][AF8_NB], double sum_cut_absux[2][AF8_NB],
                       int n_att[2][AF8_NB],
                       double sum_att_fx[2][AF8_NB], double sum_att_absfx[2][AF8_NB],
                       double sum_att_absfy[2][AF8_NB])
{
    int i, t, a, s, k, lr;
    int *node_phys;
    memset(n_fem, 0, 2 * AF8_NB * sizeof(int));
    memset(n_cut, 0, 2 * AF8_NB * sizeof(int));
    memset(sum_ux, 0, 2 * AF8_NB * sizeof(double));
    memset(sum_absux, 0, 2 * AF8_NB * sizeof(double));
    memset(sum_absfx, 0, 2 * AF8_NB * sizeof(double));
    memset(sum_cut_ux, 0, 2 * AF8_NB * sizeof(double));
    memset(sum_cut_absux, 0, 2 * AF8_NB * sizeof(double));
    memset(n_att, 0, 2 * AF8_NB * sizeof(int));
    memset(sum_att_fx, 0, 2 * AF8_NB * sizeof(double));
    memset(sum_att_absfx, 0, 2 * AF8_NB * sizeof(double));
    memset(sum_att_absfy, 0, 2 * AF8_NB * sizeof(double));
    if (!g_x0 || !g_y0 || !g_tet_phys)
        return;
    node_phys = (int *)calloc((size_t)node_num, sizeof(int));
    if (!node_phys)
        return;
    for (t = 0; t < tet_num; ++t) {
        int pid = g_tet_phys[t];
        int nd[4] = { tet_node1[t], tet_node2[t], tet_node3[t], tet_node4[t] };
        for (k = 0; k < 4; ++k) {
            int n = nd[k];
            if (n >= 0 && n < node_num && node_phys[n] == 0)
                node_phys[n] = pid;
        }
    }
    for (i = 0; i < node_num; ++i) {
        int pid = node_phys[i];
        double x0, y0, ux, fx;
        int cut;
        if (pid != 1 && pid != 3) continue;
        x0 = g_x0[i];
        y0 = g_y0[i];
        k = af8_ybin(y0);
        lr = (pid == 3) ? 0 : 1;
        ux = node_x[i] - x0;
        fx = node_fx ? node_fx[i] : 0.0;
        n_fem[lr][k]++;
        sum_ux[lr][k] += ux;
        sum_absux[lr][k] += (ux >= 0.0) ? ux : -ux;
        sum_absfx[lr][k] += (fx >= 0.0) ? fx : -fx;
        cut = (fabs(fabs(x0) - g_band_half) < 1.0e-4);
        if (cut) {
            n_cut[lr][k]++;
            sum_cut_ux[lr][k] += ux;
            sum_cut_absux[lr][k] += (ux >= 0.0) ? ux : -ux;
        }
    }
    free(node_phys);
    if (!g_sx0 || !g_sy0)
        return;
    for (a = 0; a < pc_attach_num; ++a) {
        double fx, fy, c2x, c2y;
        if (!pc_attach_valid[a]) continue;
        s = pc_attach_sphere_id[a];
        if (s < 0 || s >= sphere_num) continue;
        k = af8_ybin(g_sy0[s]);
        lr = (g_sx0[s] < 0.0) ? 0 : 1;
        c2x = pc_force_channel_last_fx(s);
        c2y = pc_force_channel_last_fy(s);
        fx = pc_attach_fax[a] + c2x;
        fy = pc_attach_fay[a] + c2y;
        n_att[lr][k]++;
        sum_att_fx[lr][k] += fx;
        sum_att_absfx[lr][k] += (fx >= 0.0) ? fx : -fx;
        sum_att_absfy[lr][k] += (fy >= 0.0) ? fy : -fy;
    }
}

static void dump_af8_open_hist(void)
{
    if (!g_af8)
        return;
    g_af8_hist = fopen(out_subpath("/report/af8_ybin_hist.csv"), "w");
    if (g_af8_hist)
        fprintf(g_af8_hist,
                "step,load,load_fem,load_dem,R_top,R_bot,contacts_fem,contacts_dem,"
                "bin,ylo,yhi,side,"
                "n_fem,ux_mean,absux_mean,absfx_mean,"
                "n_cut,cut_ux_mean,cut_absux_mean,"
                "n_att,att_fx,att_absfx,att_absfy\n");
}

static void sample_af8_hist(int step, double load, double load_fem, double load_dem,
                            double R_top, double R_bot, int cfem, int cdem)
{
    int n_fem[2][AF8_NB], n_cut[2][AF8_NB], n_att[2][AF8_NB];
    double sum_ux[2][AF8_NB], sum_absux[2][AF8_NB], sum_absfx[2][AF8_NB];
    double sum_cut_ux[2][AF8_NB], sum_cut_absux[2][AF8_NB];
    double sum_att_fx[2][AF8_NB], sum_att_absfx[2][AF8_NB], sum_att_absfy[2][AF8_NB];
    int k, lr;
    if (!g_af8 || !g_af8_hist)
        return;
    af8_collect(n_fem, n_cut, sum_ux, sum_absux, sum_absfx,
                sum_cut_ux, sum_cut_absux, n_att, sum_att_fx, sum_att_absfx,
                sum_att_absfy);
    for (k = 0; k < AF8_NB; ++k) {
        double ylo = 0.20 * RD_META * k;
        double yhi = (k == AF8_NB - 1) ? RD_META : 0.20 * RD_META * (k + 1);
        for (lr = 0; lr < 2; ++lr) {
            int nf = n_fem[lr][k], nc = n_cut[lr][k], na = n_att[lr][k];
            fprintf(g_af8_hist,
                    "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%d,%d,"
                    "%d,%.8e,%.8e,%s,"
                    "%d,%.8e,%.8e,%.8e,"
                    "%d,%.8e,%.8e,"
                    "%d,%.8e,%.8e,%.8e\n",
                    step, load, load_fem, load_dem, R_top, R_bot, cfem, cdem,
                    k, ylo, yhi, (lr == 0) ? "L" : "R",
                    nf, nf ? sum_ux[lr][k] / nf : 0.0,
                    nf ? sum_absux[lr][k] / nf : 0.0,
                    nf ? sum_absfx[lr][k] / nf : 0.0,
                    nc, nc ? sum_cut_ux[lr][k] / nc : 0.0,
                    nc ? sum_cut_absux[lr][k] / nc : 0.0,
                    na, sum_att_fx[lr][k], sum_att_absfx[lr][k],
                    sum_att_absfy[lr][k]);
        }
    }
}

static void dump_af8_fb_diag(int step, double load, double load_fem, double load_dem)
{
    FILE *fy, *fa, *fv;
    int n_fem[2][AF8_NB], n_cut[2][AF8_NB], n_att[2][AF8_NB];
    double sum_ux[2][AF8_NB], sum_absux[2][AF8_NB], sum_absfx[2][AF8_NB];
    double sum_cut_ux[2][AF8_NB], sum_cut_absux[2][AF8_NB];
    double sum_att_fx[2][AF8_NB], sum_att_absfx[2][AF8_NB], sum_att_absfy[2][AF8_NB];
    double fem_eq = 0, fem_end = 0, cut_eq = 0, cut_end = 0;
    double att_eq = 0, att_end = 0, att_L = 0, att_R = 0;
    double r_fem = 0, r_cut = 0, r_att = 0;
    int k, lr, a;
    const char *mech;
    const double uth = 1.0e-12;

    if (!g_af8)
        return;
    af8_collect(n_fem, n_cut, sum_ux, sum_absux, sum_absfx,
                sum_cut_ux, sum_cut_absux, n_att, sum_att_fx, sum_att_absfx,
                sum_att_absfy);
    fy = fopen(out_subpath("/report/af8_ybin.csv"), "w");
    if (fy)
        fprintf(fy, "bin,ylo,yhi,side,n_fem,ux_mean,absux_mean,absfx_mean,"
                    "n_cut,cut_ux_mean,cut_absux_mean,"
                    "n_att,att_fx,att_absfx,att_absfy\n");
    for (k = 0; k < AF8_NB; ++k) {
        double ylo = 0.20 * RD_META * k;
        double yhi = (k == AF8_NB - 1) ? RD_META : 0.20 * RD_META * (k + 1);
        for (lr = 0; lr < 2; ++lr) {
            int nf = n_fem[lr][k], nc = n_cut[lr][k], na = n_att[lr][k];
            double absux = nf ? sum_absux[lr][k] / nf : 0.0;
            double cutux = nc ? sum_cut_absux[lr][k] / nc : 0.0;
            if (fy)
                fprintf(fy, "%d,%.8e,%.8e,%s,%d,%.8e,%.8e,%.8e,"
                            "%d,%.8e,%.8e,%d,%.8e,%.8e,%.8e\n",
                        k, ylo, yhi, (lr == 0) ? "L" : "R",
                        nf, nf ? sum_ux[lr][k] / nf : 0.0, absux,
                        nf ? sum_absfx[lr][k] / nf : 0.0,
                        nc, nc ? sum_cut_ux[lr][k] / nc : 0.0, cutux,
                        na, sum_att_fx[lr][k], sum_att_absfx[lr][k],
                        sum_att_absfy[lr][k]);
            if (k == 0) {
                fem_eq += absux;
                cut_eq += cutux;
                att_eq += sum_att_absfx[lr][k];
            }
            if (k == AF8_NB - 1) {
                fem_end += absux;
                cut_end += cutux;
                att_end += sum_att_absfx[lr][k];
            }
            if (lr == 0) att_L += sum_att_absfx[lr][k];
            else att_R += sum_att_absfx[lr][k];
        }
    }
    if (fy) fclose(fy);

    fa = fopen(out_subpath("/report/af8_attach.csv"), "w");
    if (fa)
        fprintf(fa, "attach,sphere,x0,y0,bin,side,fx,fy,fax,c2x\n");
    if (fa && g_sx0 && g_sy0) {
        for (a = 0; a < pc_attach_num; ++a) {
            int s;
            double fx, fy, c2x;
            if (!pc_attach_valid[a]) continue;
            s = pc_attach_sphere_id[a];
            if (s < 0 || s >= sphere_num) continue;
            c2x = pc_force_channel_last_fx(s);
            fx = pc_attach_fax[a] + c2x;
            fy = pc_attach_fay[a] + pc_force_channel_last_fy(s);
            fprintf(fa, "%d,%d,%.8e,%.8e,%d,%s,%.8e,%.8e,%.8e,%.8e\n",
                    a, s, g_sx0[s], g_sy0[s], af8_ybin(g_sy0[s]),
                    (g_sx0[s] < 0.0) ? "L" : "R",
                    fx, fy, pc_attach_fax[a], c2x);
        }
        fclose(fa);
    }

    r_fem = (fem_end > uth) ? (fem_eq / fem_end) : 0.0;
    r_cut = (cut_end > uth) ? (cut_eq / cut_end) : 0.0;
    r_att = (att_end > uth) ? (att_eq / att_end) : 0.0;
    if (att_end <= uth && fem_end <= uth)
        mech = "AF8_NO_SIGNAL";
    else if (r_att < 0.01 && (r_fem >= 0.05 || r_cut >= 0.05))
        mech = "AF8_A_FEM_REACHES_EQ_ATTACH_END_ONLY";
    else if (r_att < 0.01 && r_fem < 0.05 && r_cut < 0.05)
        mech = "AF8_B_FEM_AND_ATTACH_BOTH_END_LOCAL";
    else
        mech = "AF8_ATTACH_NOT_END_ONLY";

    fv = fopen(out_subpath("/report/af8_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "step,%d\n", step);
        fprintf(fv, "load,%.8e\n", load);
        fprintf(fv, "load_fem,%.8e\n", load_fem);
        fprintf(fv, "load_dem,%.8e\n", load_dem);
        fprintf(fv, "fem_absux_eq,%.8e\n", fem_eq);
        fprintf(fv, "fem_absux_end,%.8e\n", fem_end);
        fprintf(fv, "cut_absux_eq,%.8e\n", cut_eq);
        fprintf(fv, "cut_absux_end,%.8e\n", cut_end);
        fprintf(fv, "att_absfx_eq,%.8e\n", att_eq);
        fprintf(fv, "att_absfx_end,%.8e\n", att_end);
        fprintf(fv, "ratio_fem_eq_over_end,%.8e\n", r_fem);
        fprintf(fv, "ratio_cut_eq_over_end,%.8e\n", r_cut);
        fprintf(fv, "ratio_att_eq_over_end,%.8e\n", r_att);
        fprintf(fv, "att_absfx_L,%.8e\n", att_L);
        fprintf(fv, "att_absfx_R,%.8e\n", att_R);
        fprintf(fv, "att_LR_balance,%.8e\n",
                ((att_L > att_R) ? att_R : att_L) /
                (((att_L > att_R) ? att_L : att_R) > uth ?
                 ((att_L > att_R) ? att_L : att_R) : 1.0));
        fprintf(fv, "mechanism_verdict,%s\n", mech);
        fprintf(fv, "M2_judged,NO\n");
        fprintf(fv, "note,ybin_plate_fem_attach_pre_first_break\n");
        fclose(fv);
    }
    printf("[PhaseAF8] fem_eq/end=%.3e/%.3e att_eq/end=%.3e/%.3e "
           "r_fem=%.3f r_cut=%.3f r_att=%.3f | %s\n",
           fem_eq, fem_end, att_eq, att_end, r_fem, r_cut, r_att, mech);
}

#define AF9_SAMPLE 50
#define AF9_FB_REF 169
static FILE *g_af9_hist = NULL;
static FILE *g_af9_share = NULL;
static int g_af9_first_fem_eq = -1;
static int g_af9_first_att_eq = -1;

static void dump_af9_open_hist(void)
{
    if (!g_af9)
        return;
    g_af9_hist = fopen(out_subpath("/report/af9_ybin_hist.csv"), "w");
    if (g_af9_hist)
        fprintf(g_af9_hist,
                "step,load,load_fem,load_dem,R_top,R_bot,contacts_fem,contacts_dem,"
                "bin,ylo,yhi,side,"
                "n_fem,ux_mean,absux_mean,absfx_mean,"
                "n_cut,cut_ux_mean,cut_absux_mean,"
                "n_att,att_fx,att_absfx,att_absfy\n");
    g_af9_share = fopen(out_subpath("/report/af9_share.csv"), "w");
    if (g_af9_share)
        fprintf(g_af9_share,
                "step,load,load_fem,load_dem,"
                "fem_ux_L,fem_ux_R,fem_absux_eq,fem_absux_end,"
                "cut_ux_L,cut_ux_R,att_absfx_eq,att_absfx_end\n");
    g_af9_first_fem_eq = -1;
    g_af9_first_att_eq = -1;
}

static void sample_af9_hist(int step, double load, double load_fem, double load_dem,
                            double R_top, double R_bot, int cfem, int cdem)
{
    int n_fem[2][AF8_NB], n_cut[2][AF8_NB], n_att[2][AF8_NB];
    double sum_ux[2][AF8_NB], sum_absux[2][AF8_NB], sum_absfx[2][AF8_NB];
    double sum_cut_ux[2][AF8_NB], sum_cut_absux[2][AF8_NB];
    double sum_att_fx[2][AF8_NB], sum_att_absfx[2][AF8_NB], sum_att_absfy[2][AF8_NB];
    int k, lr;
    double fem_eq = 0, fem_end = 0, att_eq = 0, att_end = 0;
    double ux_L = 0, ux_R = 0, cut_L = 0, cut_R = 0;
    const double uth = 1.0e-12;
    if (!g_af9)
        return;
    af8_collect(n_fem, n_cut, sum_ux, sum_absux, sum_absfx,
                sum_cut_ux, sum_cut_absux, n_att, sum_att_fx, sum_att_absfx,
                sum_att_absfy);
    if (g_af9_hist) {
        for (k = 0; k < AF8_NB; ++k) {
            double ylo = 0.20 * RD_META * k;
            double yhi = (k == AF8_NB - 1) ? RD_META : 0.20 * RD_META * (k + 1);
            for (lr = 0; lr < 2; ++lr) {
                int nf = n_fem[lr][k], nc = n_cut[lr][k], na = n_att[lr][k];
                fprintf(g_af9_hist,
                        "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%d,%d,"
                        "%d,%.8e,%.8e,%s,"
                        "%d,%.8e,%.8e,%.8e,"
                        "%d,%.8e,%.8e,"
                        "%d,%.8e,%.8e,%.8e\n",
                        step, load, load_fem, load_dem, R_top, R_bot, cfem, cdem,
                        k, ylo, yhi, (lr == 0) ? "L" : "R",
                        nf, nf ? sum_ux[lr][k] / nf : 0.0,
                        nf ? sum_absux[lr][k] / nf : 0.0,
                        nf ? sum_absfx[lr][k] / nf : 0.0,
                        nc, nc ? sum_cut_ux[lr][k] / nc : 0.0,
                        nc ? sum_cut_absux[lr][k] / nc : 0.0,
                        na, sum_att_fx[lr][k], sum_att_absfx[lr][k],
                        sum_att_absfy[lr][k]);
            }
        }
    }
    for (lr = 0; lr < 2; ++lr) {
        int nf0 = n_fem[lr][0], nf4 = n_fem[lr][AF8_NB - 1];
        int nc0 = n_cut[lr][0];
        fem_eq += nf0 ? sum_absux[lr][0] / nf0 : 0.0;
        fem_end += nf4 ? sum_absux[lr][AF8_NB - 1] / nf4 : 0.0;
        att_eq += sum_att_absfx[lr][0];
        att_end += sum_att_absfx[lr][AF8_NB - 1];
        if (lr == 0) {
            ux_L = nf0 ? sum_ux[lr][0] / nf0 : 0.0;
            cut_L = nc0 ? sum_cut_ux[lr][0] / nc0 : 0.0;
        } else {
            ux_R = nf0 ? sum_ux[lr][0] / nf0 : 0.0;
            cut_R = nc0 ? sum_cut_ux[lr][0] / nc0 : 0.0;
        }
    }
    if (g_af9_share)
        fprintf(g_af9_share,
                "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                step, load, load_fem, load_dem,
                ux_L, ux_R, fem_eq, fem_end, cut_L, cut_R, att_eq, att_end);
    if (g_af9_first_fem_eq < 0 && fem_eq > uth)
        g_af9_first_fem_eq = step;
    if (g_af9_first_att_eq < 0 && att_eq > 1.0e-6)
        g_af9_first_att_eq = step;
}

static void dump_af9_end_diag(int step, double load, double load_fem, double load_dem)
{
    FILE *fy, *fv;
    int n_fem[2][AF8_NB], n_cut[2][AF8_NB], n_att[2][AF8_NB];
    double sum_ux[2][AF8_NB], sum_absux[2][AF8_NB], sum_absfx[2][AF8_NB];
    double sum_cut_ux[2][AF8_NB], sum_cut_absux[2][AF8_NB];
    double sum_att_fx[2][AF8_NB], sum_att_absfx[2][AF8_NB], sum_att_absfy[2][AF8_NB];
    double fem_eq = 0, fem_end = 0, cut_eq = 0, att_eq = 0, att_end = 0;
    double ux_L = 0, ux_R = 0;
    int k, lr, n_broken = 0;
    const char *mech;
    const double uth = 1.0e-12;
    const double af8_fem_eq = 7.08050398e-19;
    const double af8_att_eq = 3.74700271e-08;
    const double af3_ux1 = 2.63506447e-06;
    const double af3_ux3 = -1.08559869e-06;

    if (!g_af9)
        return;
    af8_collect(n_fem, n_cut, sum_ux, sum_absux, sum_absfx,
                sum_cut_ux, sum_cut_absux, n_att, sum_att_fx, sum_att_absfx,
                sum_att_absfy);
    fy = fopen(out_subpath("/report/af9_ybin.csv"), "w");
    if (fy)
        fprintf(fy, "bin,ylo,yhi,side,n_fem,ux_mean,absux_mean,"
                    "n_cut,cut_ux_mean,n_att,att_fx,att_absfx\n");
    for (k = 0; k < AF8_NB; ++k) {
        double ylo = 0.20 * RD_META * k;
        double yhi = (k == AF8_NB - 1) ? RD_META : 0.20 * RD_META * (k + 1);
        for (lr = 0; lr < 2; ++lr) {
            int nf = n_fem[lr][k], nc = n_cut[lr][k], na = n_att[lr][k];
            double absux = nf ? sum_absux[lr][k] / nf : 0.0;
            if (fy)
                fprintf(fy, "%d,%.8e,%.8e,%s,%d,%.8e,%.8e,%d,%.8e,%d,%.8e,%.8e\n",
                        k, ylo, yhi, (lr == 0) ? "L" : "R",
                        nf, nf ? sum_ux[lr][k] / nf : 0.0, absux,
                        nc, nc ? sum_cut_ux[lr][k] / nc : 0.0,
                        na, sum_att_fx[lr][k], sum_att_absfx[lr][k]);
            if (k == 0) {
                fem_eq += absux;
                cut_eq += nc ? fabs(sum_cut_ux[lr][k] / nc) : 0.0;
                att_eq += sum_att_absfx[lr][k];
                if (lr == 0) ux_L = nf ? sum_ux[lr][k] / nf : 0.0;
                else ux_R = nf ? sum_ux[lr][k] / nf : 0.0;
            }
            if (k == AF8_NB - 1) {
                fem_end += absux;
                att_end += sum_att_absfx[lr][k];
            }
        }
    }
    if (fy) fclose(fy);
    {
        int b;
        for (b = 0; b < bond_num; ++b)
            if (bond_active[b] != BOND_ACTIVE) n_broken++;
    }
    if (n_broken > 0)
        mech = "AF9_BREAK_NOT_OFF";
    else if (ux_L < -uth && ux_R > uth && fem_eq > 1.0e-12)
        mech = "AF9_A_EQ_MODEI_WITHOUT_BREAK";
    else if (fem_eq <= 1.0e-12 && att_eq < 1.0e-4)
        mech = "AF9_B_EQ_STILL_DEAD";
    else
        mech = "AF9_EQ_PARTIAL";

    fv = fopen(out_subpath("/report/af9_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "step,%d\n", step);
        fprintf(fv, "load,%.8e\n", load);
        fprintf(fv, "load_fem,%.8e\n", load_fem);
        fprintf(fv, "load_dem,%.8e\n", load_dem);
        fprintf(fv, "n_broken,%d\n", n_broken);
        fprintf(fv, "fem_ux_eq_L,%.8e\n", ux_L);
        fprintf(fv, "fem_ux_eq_R,%.8e\n", ux_R);
        fprintf(fv, "fem_absux_eq,%.8e\n", fem_eq);
        fprintf(fv, "fem_absux_end,%.8e\n", fem_end);
        fprintf(fv, "cut_absux_eq,%.8e\n", cut_eq);
        fprintf(fv, "att_absfx_eq,%.8e\n", att_eq);
        fprintf(fv, "att_absfx_end,%.8e\n", att_end);
        fprintf(fv, "ratio_fem_eq_over_end,%.8e\n",
                fem_end > uth ? fem_eq / fem_end : 0.0);
        fprintf(fv, "ratio_att_eq_over_end,%.8e\n",
                att_end > uth ? att_eq / att_end : 0.0);
        fprintf(fv, "first_fem_eq_step,%d\n", g_af9_first_fem_eq);
        fprintf(fv, "first_att_eq_step,%d\n", g_af9_first_att_eq);
        fprintf(fv, "af8_fem_absux_eq_ref,%.8e\n", af8_fem_eq);
        fprintf(fv, "af8_att_absfx_eq_ref,%.8e\n", af8_att_eq);
        fprintf(fv, "af3_ux_eq_id1_ref,%.8e\n", af3_ux1);
        fprintf(fv, "af3_ux_eq_id3_ref,%.8e\n", af3_ux3);
        fprintf(fv, "bond_check_break,NO\n");
        fprintf(fv, "mechanism_verdict,%s\n", mech);
        fprintf(fv, "M2_judged,NO\n");
        fprintf(fv, "note,elastic_share_no_dem_break\n");
        fclose(fv);
    }
    printf("[PhaseAF9] load_fem/dem=%.3e/%.3e eq ux L/R=%.3e/%.3e "
           "fem_eq/end=%.3e/%.3e att_eq/end=%.3e/%.3e "
           "first_fem_eq=%d first_att_eq=%d | %s\n",
           load_fem, load_dem, ux_L, ux_R, fem_eq, fem_end, att_eq, att_end,
           g_af9_first_fem_eq, g_af9_first_att_eq, mech);
}

#define AF10_SHARE_NEAR0 0.01
#define AF10_SHARE_LARGE 0.10
#define AF10_NEAR_FT     0.90
static FILE *g_af10_share = NULL;

static void af10_measure(int step, double load_dem,
                         double *att_F, double *att_end, double *att_eq,
                         double *share, double *max_fn, int *n_end,
                         int *n_near, int *n_over)
{
    int a, b;
    double af = 0.0, ae = 0.0, aq = 0.0, mx = 0.0;
    int ne = 0, nn = 0, no = 0;
    for (a = 0; a < pc_attach_num; ++a) {
        int s = pc_attach_sphere_id[a];
        double y0, fx, c2, absfx;
        if (s < 0 || s >= sphere_num || !pc_attach_valid[a] || !g_sy0)
            continue;
        y0 = g_sy0[s];
        c2 = pc_force_channel_last_fx(s);
        fx = pc_attach_fax[a] + c2;
        absfx = (fx >= 0.0) ? fx : -fx;
        af += absfx;
        if (fabs(y0) >= AF7_Y_END)
            ae += absfx;
        else if (fabs(y0) <= AF7_R_CTR)
            aq += absfx;
    }
    for (b = 0; b < bond_num; ++b) {
        double fn;
        if (af7_cohort(b, NULL, NULL) != 1)
            continue;
        fn = af7_bond_fn(b, step);
        ne++;
        if (fn > mx) mx = fn;
        if (fn > AF10_NEAR_FT * FT_BREAK) nn++;
        if (fn > FT_BREAK) no++;
    }
    *att_F = af;
    *att_end = ae;
    *att_eq = aq;
    *share = (load_dem > 1.0e-12) ? (af / load_dem) : 0.0;
    *max_fn = mx;
    *n_end = ne;
    *n_near = nn;
    *n_over = no;
}

static void dump_af10_open_hist(void)
{
    if (!g_af10)
        return;
    g_af10_share = fopen(out_subpath("/report/af10_share.csv"), "w");
    if (g_af10_share)
        fprintf(g_af10_share,
                "step,load_dem,load_fem,att_F,att_end,att_eq,share,"
                "end_max_fn,end_max_fn_over_Ft,n_end_bond,n_end_near_Ft,n_end_over_Ft\n");
}

static void sample_af10_hist(int step, double load_dem, double load_fem)
{
    double att_F, att_end, att_eq, share, max_fn;
    int n_end, n_near, n_over;
    if (!g_af10 || !g_af10_share)
        return;
    af10_measure(step, load_dem, &att_F, &att_end, &att_eq, &share,
                 &max_fn, &n_end, &n_near, &n_over);
    fprintf(g_af10_share,
            "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%d,%d,%d\n",
            step, load_dem, load_fem, att_F, att_end, att_eq, share,
            max_fn, (FT_BREAK > 0.0) ? max_fn / FT_BREAK : 0.0,
            n_end, n_near, n_over);
}

static void dump_af10_fb_diag(int step, double load, double load_fem, double load_dem,
                             int fb_bond, double fb_r_over_rd)
{
    FILE *fv;
    double att_F, att_end, att_eq, share, max_fn;
    int n_end, n_near, n_over;
    const char *mech;
    if (!g_af10)
        return;
    af10_measure(step, load_dem, &att_F, &att_end, &att_eq, &share,
                 &max_fn, &n_end, &n_near, &n_over);
    if (share < AF10_SHARE_NEAR0)
        mech = "AF10_A_SHARE_NEAR0_ENTRY_LOCAL";
    else if (share >= AF10_SHARE_LARGE)
        mech = "AF10_B_SHARE_LARGE_END_GEOM";
    else
        mech = "AF10_SHARE_PARTIAL";
    fv = fopen(out_subpath("/report/af10_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "step,%d\n", step);
        fprintf(fv, "load,%.8e\n", load);
        fprintf(fv, "load_dem,%.8e\n", load_dem);
        fprintf(fv, "load_fem,%.8e\n", load_fem);
        fprintf(fv, "fb_bond,%d\n", fb_bond);
        fprintf(fv, "fb_r_over_rd,%.8e\n", fb_r_over_rd);
        fprintf(fv, "att_F,%.8e\n", att_F);
        fprintf(fv, "att_end,%.8e\n", att_end);
        fprintf(fv, "att_eq,%.8e\n", att_eq);
        fprintf(fv, "share,%.8e\n", share);
        fprintf(fv, "share_end,%.8e\n",
                (load_dem > 1.0e-12) ? att_end / load_dem : 0.0);
        fprintf(fv, "end_max_fn,%.8e\n", max_fn);
        fprintf(fv, "end_max_fn_over_Ft,%.8e\n",
                (FT_BREAK > 0.0) ? max_fn / FT_BREAK : 0.0);
        fprintf(fv, "n_end_bond,%d\n", n_end);
        fprintf(fv, "n_end_near_Ft,%d\n", n_near);
        fprintf(fv, "n_end_over_Ft,%d\n", n_over);
        fprintf(fv, "share_near0,%.8e\n", AF10_SHARE_NEAR0);
        fprintf(fv, "share_large,%.8e\n", AF10_SHARE_LARGE);
        fprintf(fv, "mechanism_verdict,%s\n", mech);
        fprintf(fv, "M2_judged,NO\n");
        fprintf(fv, "note,end_fn_vs_dem_fem_share_before_first_break\n");
        fclose(fv);
    }
    printf("[PhaseAF10] step=%d load_dem=%.3e att_F=%.3e share=%.3e "
           "end_max_fn/Ft=%.3f n_end=%d n_near=%d | %s\n",
           step, load_dem, att_F, share,
           (FT_BREAK > 0.0) ? max_fn / FT_BREAK : 0.0,
           n_end, n_near, mech);
}

static FILE *g_af11_contact = NULL;
static FILE *g_af11_cover = NULL;

static int af11_is_attach(int s)
{
    int a;
    for (a = 0; a < pc_attach_num; ++a) {
        if (!pc_attach_valid[a]) continue;
        if (pc_attach_sphere_id[a] == s)
            return 1;
    }
    return 0;
}

static int af11_pen_F(const PlateContact *p, int s, double *pen_out, double *F_out)
{
    double x, y, R, pen, F, face_y;
    if (!p || s < 0 || s >= sphere_num)
        return 0;
    if (sphere_motion_mode[s] != MOTION_FREE)
        return 0;
    x = sphere_x[s];
    y = sphere_y[s];
    R = sphere_radius[s];
    if (x < p->x_lo || x > p->x_hi)
        return 0;
    face_y = plate_contact_face_y(p);
    if (p->normal_sign < 0) {
        pen = (y + R) - face_y;
        if (pen <= -p->gap_tol) return 0;
        F = -p->kn * (pen + p->gap_tol);
    } else {
        pen = face_y - (y - R);
        if (pen <= -p->gap_tol) return 0;
        F = p->kn * (pen + p->gap_tol);
    }
    if (pen_out) *pen_out = pen;
    if (F_out) *F_out = F;
    return 1;
}

static void dump_af11_open_hist(void)
{
    if (!g_af11)
        return;
    g_af11_contact = fopen(out_subpath("/report/af11_contact.csv"), "w");
    if (g_af11_contact)
        fprintf(g_af11_contact,
                "step,plate,sphere,x,y,x0,y0,hop,is_attach,pen,Fy,absFy\n");
    g_af11_cover = fopen(out_subpath("/report/af11_cover.csv"), "w");
    if (g_af11_cover)
        fprintf(g_af11_cover,
                "step,plate,n_contact,n_contact_attach,n_under,n_under_attach,"
                "contacts_fem,x_min,x_max,x_span,y_min,y_max,y_span,"
                "plate_width,band_width,coverage_plate,coverage_band,"
                "sumF,maxF,meanF,max_over_mean,load_dem\n");
}

static void sample_af11_hist(int step, double load_dem)
{
    int which, s;
    PlateContact *ps[2];
    const char *names[2];
    if (!g_af11 || !g_top || !g_bot)
        return;
    ps[0] = g_top;
    ps[1] = g_bot;
    names[0] = "top";
    names[1] = "bot";
    for (which = 0; which < 2; ++which) {
        PlateContact *p = ps[which];
        int n_c = 0, n_ca = 0, n_u = 0, n_ua = 0;
        double xmin = 0, xmax = 0, ymin = 0, ymax = 0;
        double sumF = 0, maxF = 0, pw, bw, xspan, yspan;
        int have = 0;
        if (!p) continue;
        pw = p->x_hi - p->x_lo;
        bw = 2.0 * g_band_half;
        for (s = 0; s < sphere_num; ++s) {
            double pen = 0, F = 0, absF, y0, x0;
            int att, hop, hit;
            if (sphere_motion_mode[s] != MOTION_FREE)
                continue;
            x0 = g_sx0 ? g_sx0[s] : sphere_x[s];
            y0 = g_sy0 ? g_sy0[s] : sphere_y[s];
            att = af11_is_attach(s);
            hop = (g_hop && s < sphere_num) ? g_hop[s] : -1;
            if (x0 >= p->x_lo && x0 <= p->x_hi &&
                ((p->normal_sign < 0 && y0 >= AF7_Y_END) ||
                 (p->normal_sign > 0 && y0 <= -AF7_Y_END))) {
                n_u++;
                if (att) n_ua++;
            }
            hit = af11_pen_F(p, s, &pen, &F);
            if (!hit) continue;
            absF = (F >= 0.0) ? F : -F;
            n_c++;
            if (att) n_ca++;
            sumF += absF;
            if (absF > maxF) maxF = absF;
            if (!have || sphere_x[s] < xmin) xmin = sphere_x[s];
            if (!have || sphere_x[s] > xmax) xmax = sphere_x[s];
            if (!have || sphere_y[s] < ymin) ymin = sphere_y[s];
            if (!have || sphere_y[s] > ymax) ymax = sphere_y[s];
            have = 1;
            if (g_af11_contact)
                fprintf(g_af11_contact,
                        "%d,%s,%d,%.8e,%.8e,%.8e,%.8e,%d,%d,%.8e,%.8e,%.8e\n",
                        step, names[which], s, sphere_x[s], sphere_y[s],
                        x0, y0, hop, att, pen, F, absF);
        }
        xspan = have ? (xmax - xmin) : 0.0;
        yspan = have ? (ymax - ymin) : 0.0;
        if (g_af11_cover)
            fprintf(g_af11_cover,
                    "%d,%s,%d,%d,%d,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                    "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                    step, names[which], n_c, n_ca, n_u, n_ua, p->contacts_fem,
                    have ? xmin : 0.0, have ? xmax : 0.0, xspan,
                    have ? ymin : 0.0, have ? ymax : 0.0, yspan,
                    pw, bw,
                    (pw > 1.0e-12) ? xspan / pw : 0.0,
                    (bw > 1.0e-12) ? xspan / bw : 0.0,
                    sumF, maxF, n_c ? sumF / n_c : 0.0,
                    (n_c && sumF > 0.0) ? maxF / (sumF / n_c) : 0.0,
                    load_dem);
    }
}

static void dump_af11_fb_diag(int step, double load, double load_fem, double load_dem,
                             int fb_bond, double fb_r_over_rd)
{
    FILE *fv;
    int which, s;
    PlateContact *ps[2];
    int n_c = 0, n_ca = 0, n_u = 0, n_ua = 0, n_fem = 0;
    double xmin = 0, xmax = 0, ymin = 0, ymax = 0;
    double sumF = 0, maxF = 0, pw, bw, xspan, yspan, cov_p, cov_b, att_frac;
    int have = 0;
    const char *mech;
    if (!g_af11 || !g_top || !g_bot)
        return;
    ps[0] = g_top;
    ps[1] = g_bot;
    pw = g_top->x_hi - g_top->x_lo;
    bw = 2.0 * g_band_half;
    n_fem = g_top->contacts_fem + g_bot->contacts_fem;
    for (which = 0; which < 2; ++which) {
        PlateContact *p = ps[which];
        if (!p) continue;
        for (s = 0; s < sphere_num; ++s) {
            double pen = 0, F = 0, absF, y0, x0;
            int att, hit;
            if (sphere_motion_mode[s] != MOTION_FREE)
                continue;
            x0 = g_sx0 ? g_sx0[s] : sphere_x[s];
            y0 = g_sy0 ? g_sy0[s] : sphere_y[s];
            att = af11_is_attach(s);
            if (x0 >= p->x_lo && x0 <= p->x_hi &&
                ((p->normal_sign < 0 && y0 >= AF7_Y_END) ||
                 (p->normal_sign > 0 && y0 <= -AF7_Y_END))) {
                n_u++;
                if (att) n_ua++;
            }
            hit = af11_pen_F(p, s, &pen, &F);
            if (!hit) continue;
            absF = (F >= 0.0) ? F : -F;
            n_c++;
            if (att) n_ca++;
            sumF += absF;
            if (absF > maxF) maxF = absF;
            if (!have || sphere_x[s] < xmin) xmin = sphere_x[s];
            if (!have || sphere_x[s] > xmax) xmax = sphere_x[s];
            if (!have || sphere_y[s] < ymin) ymin = sphere_y[s];
            if (!have || sphere_y[s] > ymax) ymax = sphere_y[s];
            have = 1;
        }
    }
    xspan = have ? (xmax - xmin) : 0.0;
    yspan = have ? (ymax - ymin) : 0.0;
    cov_p = (pw > 1.0e-12) ? xspan / pw : 0.0;
    cov_b = (bw > 1.0e-12) ? xspan / bw : 0.0;
    att_frac = n_c ? (double)n_ca / (double)n_c : 0.0;
    if (n_c <= 0)
        mech = "AF11_NO_DEM_CONTACT";
    else if (att_frac < 0.20)
        mech = "AF11_A_CONTACT_NOT_ATTACH";
    else if (cov_p < 0.25)
        mech = "AF11_A_FEW_END_DEM";
    else
        mech = "AF11_B_ALREADY_SPREAD";
    fv = fopen(out_subpath("/report/af11_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "step,%d\n", step);
        fprintf(fv, "load,%.8e\n", load);
        fprintf(fv, "load_dem,%.8e\n", load_dem);
        fprintf(fv, "load_fem,%.8e\n", load_fem);
        fprintf(fv, "fb_bond,%d\n", fb_bond);
        fprintf(fv, "fb_r_over_rd,%.8e\n", fb_r_over_rd);
        fprintf(fv, "n_contact,%d\n", n_c);
        fprintf(fv, "n_contact_attach,%d\n", n_ca);
        fprintf(fv, "attach_frac,%.8e\n", att_frac);
        fprintf(fv, "n_under,%d\n", n_u);
        fprintf(fv, "n_under_attach,%d\n", n_ua);
        fprintf(fv, "contacts_fem,%d\n", n_fem);
        fprintf(fv, "x_min,%.8e\n", have ? xmin : 0.0);
        fprintf(fv, "x_max,%.8e\n", have ? xmax : 0.0);
        fprintf(fv, "x_span,%.8e\n", xspan);
        fprintf(fv, "y_span,%.8e\n", yspan);
        fprintf(fv, "plate_width,%.8e\n", pw);
        fprintf(fv, "band_width,%.8e\n", bw);
        fprintf(fv, "coverage_plate,%.8e\n", cov_p);
        fprintf(fv, "coverage_band,%.8e\n", cov_b);
        fprintf(fv, "sumF,%.8e\n", sumF);
        fprintf(fv, "maxF,%.8e\n", maxF);
        fprintf(fv, "meanF,%.8e\n", n_c ? sumF / n_c : 0.0);
        fprintf(fv, "max_over_mean,%.8e\n",
                (n_c && sumF > 0.0) ? maxF / (sumF / n_c) : 0.0);
        fprintf(fv, "mechanism_verdict,%s\n", mech);
        fprintf(fv, "M2_judged,NO\n");
        fprintf(fv, "note,plate_dem_coverage_census_no_geom_change\n");
        fclose(fv);
    }
    printf("[PhaseAF11] step=%d n_contact=%d n_attach=%d frac=%.3f "
           "x_span=%.3e cov_plate=%.3f cov_band=%.3f max/mean=%.2f | %s\n",
           step, n_c, n_ca, att_frac, xspan, cov_p, cov_b,
           (n_c && sumF > 0.0) ? maxF / (sumF / n_c) : 0.0, mech);
}

static FILE *g_af12_contact = NULL;
static FILE *g_af12_cover = NULL;

static double af12_y_int(void)
{
    return sqrt(RD_META * RD_META - g_band_half * g_band_half);
}

static void dump_af12_open_hist(void)
{
    if (!g_af12)
        return;
    g_af12_contact = fopen(out_subpath("/report/af12_contact.csv"), "w");
    if (g_af12_contact)
        fprintf(g_af12_contact,
                "step,plate,layer,sphere,x,y,x0,y0,hop,is_attach,pen,Fy,absFy\n");
    g_af12_cover = fopen(out_subpath("/report/af12_cover.csv"), "w");
    if (g_af12_cover)
        fprintf(g_af12_cover,
                "step,plate,n_penalty,n_penalty_attach,n_first_dem,n_first_dem_attach,"
                "contacts_fem,gap_dem,gap_fem,first_body,ymax_dem,ymax_fem,"
                "load_dem,load_fem\n");
}

static void dump_af12_step0(int step, double load_dem, double load_fem)
{
    FILE *fv;
    int which, s, i;
    PlateContact *ps[2];
    const char *names[2];
    int n_pen = 0, n_pen_att = 0, n_first = 0, n_first_att = 0, n_fem = 0;
    double gap_dem_min = 1.0e300, gap_fem_min = 1.0e300;
    double ymax_dem = -1.0e300, ymax_fem = -1.0e300;
    const char *first_body, *mech;
    int dem_first, att_ok;
    if (!g_af12 || !g_top || !g_bot)
        return;
    ps[0] = g_top;
    ps[1] = g_bot;
    names[0] = "top";
    names[1] = "bot";
    for (which = 0; which < 2; ++which) {
        PlateContact *p = ps[which];
        double face_y, surf_dem, surf_fem, gap_d, gap_f;
        double first_surf, eps = 1.0e-9;
        int n_p = 0, n_pa = 0, n_f = 0, n_fa = 0;
        if (!p) continue;
        face_y = plate_contact_face_y(p);
        n_fem += p->contacts_fem;
        surf_dem = (p->normal_sign < 0) ? -1.0e300 : 1.0e300;
        surf_fem = surf_dem;
        for (s = 0; s < sphere_num; ++s) {
            double yb;
            if (sphere_motion_mode[s] != MOTION_FREE) continue;
            if (sphere_x[s] < p->x_lo || sphere_x[s] > p->x_hi) continue;
            if (p->normal_sign < 0)
                yb = sphere_y[s] + sphere_radius[s];
            else
                yb = sphere_y[s] - sphere_radius[s];
            if (p->normal_sign < 0) {
                if (yb > surf_dem) surf_dem = yb;
            } else {
                if (yb < surf_dem) surf_dem = yb;
            }
        }
        for (i = 0; i < node_num; ++i) {
            double yb = node_y[i];
            if (node_x[i] < p->x_lo || node_x[i] > p->x_hi) continue;
            if (p->normal_sign < 0) {
                if (yb > surf_fem) surf_fem = yb;
            } else {
                if (yb < surf_fem) surf_fem = yb;
            }
        }
        if (p->normal_sign < 0) {
            gap_d = face_y - surf_dem;
            gap_f = face_y - surf_fem;
            first_surf = surf_dem;
            if (surf_dem > ymax_dem) ymax_dem = surf_dem;
            if (surf_fem > ymax_fem) ymax_fem = surf_fem;
        } else {
            gap_d = surf_dem - face_y;
            gap_f = surf_fem - face_y;
            first_surf = surf_dem;
        }
        if (gap_d < gap_dem_min) gap_dem_min = gap_d;
        if (gap_f < gap_fem_min) gap_fem_min = gap_f;
        for (s = 0; s < sphere_num; ++s) {
            double pen = 0, F = 0, yb, x0, y0, absF;
            int att, hop, hit;
            if (sphere_motion_mode[s] != MOTION_FREE) continue;
            if (sphere_x[s] < p->x_lo || sphere_x[s] > p->x_hi) continue;
            x0 = g_sx0 ? g_sx0[s] : sphere_x[s];
            y0 = g_sy0 ? g_sy0[s] : sphere_y[s];
            att = af11_is_attach(s);
            hop = g_hop ? g_hop[s] : -1;
            hit = af11_pen_F(p, s, &pen, &F);
            if (hit) {
                absF = (F >= 0.0) ? F : -F;
                n_p++;
                if (att) n_pa++;
                n_pen++;
                if (att) n_pen_att++;
                if (g_af12_contact)
                    fprintf(g_af12_contact,
                            "%d,%s,penalty,%d,%.8e,%.8e,%.8e,%.8e,%d,%d,%.8e,%.8e,%.8e\n",
                            step, names[which], s, sphere_x[s], sphere_y[s],
                            x0, y0, hop, att, pen, F, absF);
            }
            if (p->normal_sign < 0)
                yb = sphere_y[s] + sphere_radius[s];
            else
                yb = sphere_y[s] - sphere_radius[s];
            if (fabs(yb - first_surf) > eps)
                continue;
            n_f++;
            if (att) n_fa++;
            n_first++;
            if (att) n_first_att++;
            if (g_af12_contact)
                fprintf(g_af12_contact,
                        "%d,%s,first_dem,%d,%.8e,%.8e,%.8e,%.8e,%d,%d,%.8e,0,0\n",
                        step, names[which], s, sphere_x[s], sphere_y[s],
                        x0, y0, hop, att, yb - face_y);
        }
        if (g_af12_cover)
            fprintf(g_af12_cover,
                    "%d,%s,%d,%d,%d,%d,%d,%.8e,%.8e,%s,%.8e,%.8e,%.8e,%.8e\n",
                    step, names[which], n_p, n_pa, n_f, n_fa, p->contacts_fem,
                    gap_d, gap_f,
                    (gap_d + 1.0e-12 < gap_f) ? "DEM" :
                    (gap_f + 1.0e-12 < gap_d) ? "FEM" : "TIE",
                    (p->normal_sign < 0) ? surf_dem : -surf_dem,
                    (p->normal_sign < 0) ? surf_fem : -surf_fem,
                    load_dem, load_fem);
    }
    dem_first = (gap_dem_min + 1.0e-12 < gap_fem_min);
    att_ok = (n_first_att > 0 || n_pen_att > 0);
    if (att_ok && dem_first)
        mech = "AF12_G_PASS_ATTACH_AND_DEM_FIRST";
    else if (att_ok && !dem_first)
        mech = "AF12_G_ATTACH_BUT_FEM_FIRST";
    else if (!att_ok && dem_first)
        mech = "AF12_G_DEM_FIRST_NO_ATTACH";
    else
        mech = "AF12_G_FAIL_FEM_FIRST_NO_ATTACH";
    fv = fopen(out_subpath("/report/af12_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "step,%d\n", step);
        fprintf(fv, "y_int,%.8e\n", af12_y_int());
        fprintf(fv, "n_sphere,%d\n", sphere_num);
        fprintf(fv, "n_penalty,%d\n", n_pen);
        fprintf(fv, "n_penalty_attach,%d\n", n_pen_att);
        fprintf(fv, "n_first_dem,%d\n", n_first);
        fprintf(fv, "n_first_dem_attach,%d\n", n_first_att);
        fprintf(fv, "n_contact_attach,%d\n",
                (n_pen_att > n_first_att) ? n_pen_att : n_first_att);
        fprintf(fv, "contacts_fem,%d\n", n_fem);
        fprintf(fv, "gap_dem,%.8e\n", gap_dem_min);
        fprintf(fv, "gap_fem,%.8e\n", gap_fem_min);
        fprintf(fv, "ymax_dem,%.8e\n", ymax_dem);
        fprintf(fv, "ymax_fem,%.8e\n", ymax_fem);
        fprintf(fv, "load_dem,%.8e\n", load_dem);
        fprintf(fv, "load_fem,%.8e\n", load_fem);
        fprintf(fv, "dem_first,%d\n", dem_first ? 1 : 0);
        fprintf(fv, "run_dynamics,%d\n", (att_ok && dem_first) ? 1 : 0);
        fprintf(fv, "mechanism_verdict,%s\n", mech);
        fprintf(fv, "M2_judged,NO\n");
        fprintf(fv, "note,polar_cap_clip_step0_gate\n");
        fclose(fv);
    }
    first_body = dem_first ? "DEM" : "FEM";
    printf("[PhaseAF12] step=%d n_first_dem=%d n_first_attach=%d "
           "n_pen_attach=%d gap_dem/fem=%.3e/%.3e first=%s | %s\n",
           step, n_first, n_first_att, n_pen_att,
           gap_dem_min, gap_fem_min, first_body, mech);
}

#define AF13_DY_STEP 1.0e-4
#define AF13_DY_MAX  2.5e-3
#define AF13_MOVE_CAP 256

static void af13_measure(double *gap_att, double *gap_fem, double *gap_dem,
                         int *n_first, int *n_first_att, double *xspan)
{
    int s, i, which;
    PlateContact *ps[2];
    double gatt = 1.0e300, gfem = 1.0e300, gdem = 1.0e300;
    int nf = 0, nfa = 0;
    double xmin = 0, xmax = 0;
    int have_x = 0;
    const double eps = 1.0e-9;
    ps[0] = g_top;
    ps[1] = g_bot;
    for (which = 0; which < 2; ++which) {
        PlateContact *p = ps[which];
        double face_y, surf_dem, surf_fem, surf_att, gap_d, gap_f, gap_a;
        int have_att = 0;
        if (!p) continue;
        face_y = p->face_y0 + p->cur_offset;
        surf_dem = (p->normal_sign < 0) ? -1.0e300 : 1.0e300;
        surf_fem = surf_dem;
        surf_att = surf_dem;
        for (s = 0; s < sphere_num; ++s) {
            double yb;
            if (sphere_motion_mode[s] != MOTION_FREE) continue;
            if (sphere_x[s] < p->x_lo || sphere_x[s] > p->x_hi) continue;
            yb = (p->normal_sign < 0)
                 ? (sphere_y[s] + sphere_radius[s])
                 : (sphere_y[s] - sphere_radius[s]);
            if (p->normal_sign < 0) {
                if (yb > surf_dem) surf_dem = yb;
            } else {
                if (yb < surf_dem) surf_dem = yb;
            }
            if (af11_is_attach(s)) {
                if (!have_att || (p->normal_sign < 0 && yb > surf_att) ||
                    (p->normal_sign > 0 && yb < surf_att))
                    surf_att = yb;
                have_att = 1;
            }
        }
        for (i = 0; i < node_num; ++i) {
            double yb = node_y[i];
            if (node_x[i] < p->x_lo || node_x[i] > p->x_hi) continue;
            if (p->normal_sign < 0) {
                if (yb > surf_fem) surf_fem = yb;
            } else {
                if (yb < surf_fem) surf_fem = yb;
            }
        }
        if (p->normal_sign < 0) {
            gap_d = face_y - surf_dem;
            gap_f = face_y - surf_fem;
            gap_a = have_att ? (face_y - surf_att) : 1.0e300;
        } else {
            gap_d = surf_dem - face_y;
            gap_f = surf_fem - face_y;
            gap_a = have_att ? (surf_att - face_y) : 1.0e300;
        }
        if (gap_d < gdem) gdem = gap_d;
        if (gap_f < gfem) gfem = gap_f;
        if (gap_a < gatt) gatt = gap_a;
        for (s = 0; s < sphere_num; ++s) {
            double yb;
            int att;
            if (sphere_motion_mode[s] != MOTION_FREE) continue;
            if (sphere_x[s] < p->x_lo || sphere_x[s] > p->x_hi) continue;
            yb = (p->normal_sign < 0)
                 ? (sphere_y[s] + sphere_radius[s])
                 : (sphere_y[s] - sphere_radius[s]);
            if (fabs(yb - surf_dem) > eps) continue;
            att = af11_is_attach(s);
            nf++;
            if (att) {
                nfa++;
                if (!have_x || sphere_x[s] < xmin) xmin = sphere_x[s];
                if (!have_x || sphere_x[s] > xmax) xmax = sphere_x[s];
                have_x = 1;
            }
        }
    }
    if (gap_att) *gap_att = gatt;
    if (gap_fem) *gap_fem = gfem;
    if (gap_dem) *gap_dem = gdem;
    if (n_first) *n_first = nf;
    if (n_first_att) *n_first_att = nfa;
    if (xspan) *xspan = have_x ? (xmax - xmin) : 0.0;
}

static void run_af13_scan(void)
{
    FILE *fs, *fv;
    int ids[AF13_MOVE_CAP];
    double y0[AF13_MOVE_CAP];
    int n_move = 0, s, k, pass_i = -1;
    double y_row = 0.0, dy, dy_pass = -1.0;
    double gap_att, gap_fem, gap_dem, xspan;
    double gap_att_p = 0, gap_fem_p = 0, xspan_p = 0;
    int n_first, n_first_att, n_ov0, n_first_p = 0, n_att_p = 0;
    ParticlePackReport prep;
    const char *mech;
    if (!g_af13 || !g_top || !g_bot)
        return;
    for (s = 0; s < sphere_num; ++s) {
        if (fabs(sphere_y[s]) > y_row)
            y_row = fabs(sphere_y[s]);
    }
    for (s = 0; s < sphere_num; ++s) {
        if (!af11_is_attach(s)) continue;
        if (fabs(fabs(sphere_y[s]) - y_row) > 1.0e-6) continue;
        if (n_move >= AF13_MOVE_CAP) break;
        ids[n_move] = s;
        y0[n_move] = sphere_y[s];
        n_move++;
    }
    particle_pack_verify(&prep, 1.0e-12);
    n_ov0 = prep.overlap_pairs;
    fs = fopen(out_subpath("/report/af13_scan.csv"), "w");
    if (fs)
        fprintf(fs,
                "dy,n_move,overlap,gap_attach,gap_fem,gap_dem,"
                "n_first_dem,n_first_dem_attach,x_span,L0,L1\n");
    for (k = 0; ; ++k) {
        int L0, L1, ov;
        dy = AF13_DY_STEP * k;
        if (dy > AF13_DY_MAX + 0.5 * AF13_DY_STEP)
            break;
        for (s = 0; s < n_move; ++s)
            sphere_y[ids[s]] = y0[s] + ((y0[s] >= 0.0) ? dy : -dy);
        particle_pack_verify(&prep, 1.0e-12);
        ov = prep.overlap_pairs;
        af13_measure(&gap_att, &gap_fem, &gap_dem, &n_first, &n_first_att, &xspan);
        L0 = (ov == 0 && gap_att >= -1.0e-12 && gap_att + 1.0e-12 < gap_fem);
        L1 = (n_first_att > 0 && gap_att + 1.0e-12 < gap_fem);
        if (fs)
            fprintf(fs, "%.8e,%d,%d,%.8e,%.8e,%.8e,%d,%d,%.8e,%d,%d\n",
                    dy, n_move, ov, gap_att, gap_fem, gap_dem,
                    n_first, n_first_att, xspan, L0, L1);
        if (pass_i < 0 && L0 && L1) {
            pass_i = k;
            dy_pass = dy;
            gap_att_p = gap_att;
            gap_fem_p = gap_fem;
            xspan_p = xspan;
            n_first_p = n_first;
            n_att_p = n_first_att;
        }
    }
    for (s = 0; s < n_move; ++s)
        sphere_y[ids[s]] = y0[s];
    if (fs) fclose(fs);
    if (pass_i >= 0)
        mech = "AF13_G_PASS_ATTACH_FIRST";
    else
        mech = "AF13_G_NO_PASS";
    fv = fopen(out_subpath("/report/af13_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "n_move,%d\n", n_move);
        fprintf(fv, "y_row,%.8e\n", y_row);
        fprintf(fv, "overlap0,%d\n", n_ov0);
        fprintf(fv, "dy_step,%.8e\n", AF13_DY_STEP);
        fprintf(fv, "dy_max,%.8e\n", AF13_DY_MAX);
        fprintf(fv, "dy_pass,%.8e\n", dy_pass);
        fprintf(fv, "pass_index,%d\n", pass_i);
        fprintf(fv, "gap_attach_pass,%.8e\n", gap_att_p);
        fprintf(fv, "gap_fem_pass,%.8e\n", gap_fem_p);
        fprintf(fv, "n_first_dem_pass,%d\n", n_first_p);
        fprintf(fv, "n_first_dem_attach_pass,%d\n", n_att_p);
        fprintf(fv, "x_span_pass,%.8e\n", xspan_p);
        fprintf(fv, "run_dynamics,0\n");
        fprintf(fv, "mechanism_verdict,%s\n", mech);
        fprintf(fv, "M2_judged,NO\n");
        fprintf(fv, "note,attach_y_bulge_scan_step0_no_dynamics\n");
        fclose(fv);
    }
    printf("[PhaseAF13] n_move=%d y_row=%.5f dy_pass=%.4e "
           "gap_att/fem=%.3e/%.3e n_att=%d x_span=%.3e | %s\n",
           n_move, y_row, dy_pass, gap_att_p, gap_fem_p, n_att_p, xspan_p, mech);
}

#define AF16_COL_CAP 64
#define AF16_DY      1.0e-3
#define AF16_XEPS    1.0e-6

static int af16_x_in(double x, const double *xs, int n)
{
    int i;
    for (i = 0; i < n; ++i)
        if (fabs(x - xs[i]) < AF16_XEPS)
            return 1;
    return 0;
}

static int af16_unique_x(double *xs, int cap)
{
    int s, n = 0, i;
    double y_int = af12_y_int();
    for (s = 0; s < sphere_num; ++s) {
        double x;
        if (fabs(sphere_y[s]) <= y_int + 1.0e-9)
            continue;
        x = sphere_x[s];
        if (af16_x_in(x, xs, n))
            continue;
        if (n >= cap)
            break;
        xs[n++] = x;
    }
    for (i = 0; i < n; ++i) {
        int j, best = i;
        for (j = i + 1; j < n; ++j)
            if (fabs(xs[j]) < fabs(xs[best]))
                best = j;
        if (best != i) {
            double t = xs[i];
            xs[i] = xs[best];
            xs[best] = t;
        }
    }
    return n;
}

static double af16_max_hole(void)
{
    double xs[AF16_COL_CAP];
    int s, n = 0, i;
    double y_row = 0.0, hole = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        if (fabs(sphere_y[s]) > y_row)
            y_row = fabs(sphere_y[s]);
    }
    for (s = 0; s < sphere_num; ++s) {
        double x;
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        if (!af11_is_attach(s)) continue;
        if (fabs(fabs(sphere_y[s]) - y_row) > 1.0e-6) continue;
        x = sphere_x[s];
        if (af16_x_in(x, xs, n))
            continue;
        if (n >= AF16_COL_CAP)
            break;
        xs[n++] = x;
    }
    if (n < 2)
        return (n == 1) ? 0.0 : 1.0e300;
    for (i = 0; i < n; ++i) {
        int j, best = i;
        for (j = i + 1; j < n; ++j)
            if (xs[j] < xs[best])
                best = j;
        if (best != i) {
            double t = xs[i];
            xs[i] = xs[best];
            xs[best] = t;
        }
    }
    for (i = 1; i < n; ++i) {
        double d = xs[i] - xs[i - 1];
        if (d > hole) hole = d;
    }
    return hole;
}

static int af16_n_x_cols(void)
{
    double xs[AF16_COL_CAP];
    int s, n = 0;
    double y_row = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        if (fabs(sphere_y[s]) > y_row)
            y_row = fabs(sphere_y[s]);
    }
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        if (!af11_is_attach(s)) continue;
        if (fabs(fabs(sphere_y[s]) - y_row) > 1.0e-6) continue;
        if (af16_x_in(sphere_x[s], xs, n))
            continue;
        if (n >= AF16_COL_CAP)
            break;
        xs[n++] = sphere_x[s];
    }
    return n;
}

static void af16_apply_keep(const double *xkeep, int nkeep)
{
    int s;
    double y_int = af12_y_int();
    for (s = 0; s < sphere_num; ++s) {
        if (fabs(sphere_y[s]) <= y_int + 1.0e-9) {
            sphere_motion_mode[s] = MOTION_FREE;
            continue;
        }
        if (nkeep > 0 && af16_x_in(sphere_x[s], xkeep, nkeep)) {
            sphere_motion_mode[s] = MOTION_FREE;
        } else {
            sphere_motion_mode[s] = MOTION_UNSET;
            sphere_x[s] = 10.0 + 0.01 * (double)s;
            sphere_y[s] = 0.0;
        }
    }
}

static void af16_bulge_first_attach(void)
{
    int s;
    double y_row = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        if (fabs(sphere_y[s]) > y_row)
            y_row = fabs(sphere_y[s]);
    }
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        if (!af11_is_attach(s)) continue;
        if (fabs(fabs(sphere_y[s]) - y_row) > 1.0e-6) continue;
        sphere_y[s] += (sphere_y[s] >= 0.0) ? AF16_DY : -AF16_DY;
    }
}

static int build_pc_attachments(double k_attach);

static void run_af16_scan(void)
{
    FILE *fs, *fv;
    double xcol[AF16_COL_CAP];
    double *xsnap, *ysnap;
    int *msnap;
    int n_col, k, s, pass_k = -1, n_ov0;
    double hole_lim, gap_att_p = 0, gap_fem_p = 0, xspan_p = 0, hole_p = 0;
    int n_first_p = 0, n_att_p = 0, n_cols_p = 0;
    ParticlePackReport prep;
    const char *mech;
    if (!g_af16 || !g_top || !g_bot)
        return;
    xsnap = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    ysnap = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    msnap = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    if (!xsnap || !ysnap || !msnap) {
        free(xsnap); free(ysnap); free(msnap);
        return;
    }
    for (s = 0; s < sphere_num; ++s) {
        xsnap[s] = sphere_x[s];
        ysnap[s] = sphere_y[s];
        msnap[s] = sphere_motion_mode[s];
    }
    n_col = af16_unique_x(xcol, AF16_COL_CAP);
    hole_lim = 2.0 * g_pack_sp;
    particle_pack_verify(&prep, 1.0e-12);
    n_ov0 = prep.overlap_pairs;
    fs = fopen(out_subpath("/report/af16_scan.csv"), "w");
    if (fs)
        fprintf(fs,
                "k,n_col_keep,n_x_cols,x_span,max_hole,n_first_dem,"
                "n_first_dem_attach,overlap,gap_attach,gap_fem,gap_dem,L0,L1,L2\n");
    for (k = 0; k <= n_col; ++k) {
        int L0, L1, L2, ov, n_first, n_first_att, n_xc, n_att;
        double gap_att, gap_fem, gap_dem, xspan, hole;
        af16_apply_keep(xcol, k);
        n_att = build_pc_attachments(proto_pc_force_channel_k);
        (void)n_att;
        af16_bulge_first_attach();
        particle_pack_verify(&prep, 1.0e-12);
        ov = prep.overlap_pairs;
        af13_measure(&gap_att, &gap_fem, &gap_dem, &n_first, &n_first_att, &xspan);
        n_xc = af16_n_x_cols();
        hole = af16_max_hole();
        L0 = (ov == 0 && gap_att >= -1.0e-12 && gap_att + 1.0e-12 < gap_fem);
        L1 = (n_first_att > 0 && n_first_att == n_first &&
              gap_att + 1.0e-12 < gap_fem);
        L2 = (n_xc >= 2 && hole <= hole_lim + 1.0e-12);
        if (fs)
            fprintf(fs, "%d,%d,%d,%.8e,%.8e,%d,%d,%d,%.8e,%.8e,%.8e,%d,%d,%d\n",
                    k, k, n_xc, xspan, hole, n_first, n_first_att, ov,
                    gap_att, gap_fem, gap_dem, L0, L1, L2);
        if (pass_k < 0 && L0 && L1 && L2) {
            pass_k = k;
            gap_att_p = gap_att;
            gap_fem_p = gap_fem;
            xspan_p = xspan;
            hole_p = hole;
            n_first_p = n_first;
            n_att_p = n_first_att;
            n_cols_p = n_xc;
        }
        for (s = 0; s < sphere_num; ++s) {
            sphere_x[s] = xsnap[s];
            sphere_y[s] = ysnap[s];
            sphere_motion_mode[s] = msnap[s];
        }
    }
    if (fs) fclose(fs);
    mech = (pass_k >= 0) ? "AF16_G_PASS_ATTACH_COVER" : "AF16_G_NO_PASS";
    fv = fopen(out_subpath("/report/af16_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "n_polar_cols,%d\n", n_col);
        fprintf(fv, "overlap0,%d\n", n_ov0);
        fprintf(fv, "dy,%.8e\n", AF16_DY);
        fprintf(fv, "hole_lim,%.8e\n", hole_lim);
        fprintf(fv, "pass_k,%d\n", pass_k);
        fprintf(fv, "n_x_cols_pass,%d\n", n_cols_p);
        fprintf(fv, "x_span_pass,%.8e\n", xspan_p);
        fprintf(fv, "max_hole_pass,%.8e\n", hole_p);
        fprintf(fv, "n_first_dem_pass,%d\n", n_first_p);
        fprintf(fv, "n_first_dem_attach_pass,%d\n", n_att_p);
        fprintf(fv, "gap_attach_pass,%.8e\n", gap_att_p);
        fprintf(fv, "gap_fem_pass,%.8e\n", gap_fem_p);
        fprintf(fv, "run_dynamics,0\n");
        fprintf(fv, "mechanism_verdict,%s\n", mech);
        fprintf(fv, "M2_judged,NO\n");
        fprintf(fv, "note,polar_xcol_restore_attach_scan_step0\n");
        fclose(fv);
    }
    printf("[PhaseAF16] n_polar_cols=%d pass_k=%d n_x_cols=%d x_span=%.3e "
           "hole=%.3e n_att=%d gap_att/fem=%.3e/%.3e | %s\n",
           n_col, pass_k, n_cols_p, xspan_p, hole_p, n_att_p,
           gap_att_p, gap_fem_p, mech);
    free(xsnap);
    free(ysnap);
    free(msnap);
}

#define AF17_BIN_CAP 256
#define AF17_Y_END   (0.80 * RD_META)

static int af17_face_is_end(int n0, int n1, int n2)
{
    double y_int = af12_y_int();
    double ymax = fabs(node_y[n0]);
    if (fabs(node_y[n1]) > ymax) ymax = fabs(node_y[n1]);
    if (fabs(node_y[n2]) > ymax) ymax = fabs(node_y[n2]);
    if (ymax >= AF17_Y_END) return 1;
    if (ymax >= y_int - 2.0 * g_pack_sp) return 1;
    return 0;
}

static void dump_af17_step0(void)
{
    FILE *fc, *fv;
    int i, s, f, nbin, n_plate, n_band, n_plate_face, n_band_face;
    int run_miss, max_run, n_first, n_first_att, n_att;
    double dx, x_lo, x_hi, y_int, face_y;
    double plate_w, band_w, plate_cover, band_cover, miss_w;
    double gap_att, gap_fem, gap_dem, xspan;
    double ymax_fem[AF17_BIN_CAP], ymax_dem[AF17_BIN_CAP], ymax_att[AF17_BIN_CAP];
    int n_fem[AF17_BIN_CAP], n_dem[AF17_BIN_CAP], n_attb[AF17_BIN_CAP];
    int n_end_face[AF17_BIN_CAP], n_any_face[AF17_BIN_CAP];
    const char *mech;
    if (!g_af17 || !g_top || !g_bot)
        return;
    dx = g_pack_sp;
    x_lo = g_top->x_lo;
    x_hi = g_top->x_hi;
    if (dx <= 0.0 || x_hi <= x_lo)
        return;
    nbin = (int)ceil((x_hi - x_lo) / dx - 1.0e-12);
    if (nbin < 1) nbin = 1;
    if (nbin > AF17_BIN_CAP) nbin = AF17_BIN_CAP;
    y_int = af12_y_int();
    face_y = g_top->face_y0 + g_top->cur_offset;
    for (i = 0; i < nbin; ++i) {
        ymax_fem[i] = -1.0e300;
        ymax_dem[i] = -1.0e300;
        ymax_att[i] = -1.0e300;
        n_fem[i] = 0;
        n_dem[i] = 0;
        n_attb[i] = 0;
        n_end_face[i] = 0;
        n_any_face[i] = 0;
    }
    for (i = 0; i < node_num; ++i) {
        int b;
        double x = node_x[i];
        if (x < x_lo || x > x_hi) continue;
        b = (int)floor((x - x_lo) / dx);
        if (b < 0) b = 0;
        if (b >= nbin) b = nbin - 1;
        n_fem[b]++;
        if (node_y[i] > ymax_fem[b]) ymax_fem[b] = node_y[i];
    }
    n_att = 0;
    for (s = 0; s < sphere_num; ++s) {
        int b, att;
        double x = sphere_x[s];
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        if (x < x_lo || x > x_hi) continue;
        b = (int)floor((x - x_lo) / dx);
        if (b < 0) b = 0;
        if (b >= nbin) b = nbin - 1;
        n_dem[b]++;
        if (sphere_y[s] > ymax_dem[b]) ymax_dem[b] = sphere_y[s];
        att = af11_is_attach(s);
        if (att) {
            n_att++;
            n_attb[b]++;
            if (sphere_y[s] > ymax_att[b]) ymax_att[b] = sphere_y[s];
        }
    }
    for (f = 0; f < g_nface; ++f) {
        int n0 = g_face_n0[f], n1 = g_face_n1[f], n2 = g_face_n2[f];
        double fx0, fx1, is_end;
        int b0, b1, b;
        if (n0 < 0 || n1 < 0 || n2 < 0) continue;
        fx0 = node_x[n0];
        fx1 = node_x[n0];
        if (node_x[n1] < fx0) fx0 = node_x[n1];
        if (node_x[n2] < fx0) fx0 = node_x[n2];
        if (node_x[n1] > fx1) fx1 = node_x[n1];
        if (node_x[n2] > fx1) fx1 = node_x[n2];
        if (fx1 < x_lo || fx0 > x_hi) continue;
        is_end = af17_face_is_end(n0, n1, n2);
        b0 = (int)floor((fx0 - x_lo) / dx);
        b1 = (int)floor((fx1 - x_lo) / dx);
        if (b0 < 0) b0 = 0;
        if (b1 < 0) b1 = 0;
        if (b0 >= nbin) b0 = nbin - 1;
        if (b1 >= nbin) b1 = nbin - 1;
        if (b1 < b0) { int t = b0; b0 = b1; b1 = t; }
        for (b = b0; b <= b1; ++b) {
            n_any_face[b]++;
            if (is_end) n_end_face[b]++;
        }
    }
    n_plate = nbin;
    n_band = 0;
    n_plate_face = 0;
    n_band_face = 0;
    run_miss = 0;
    max_run = 0;
    for (i = 0; i < nbin; ++i) {
        double xmid = x_lo + (i + 0.5) * dx;
        int in_band = (fabs(xmid) <= g_band_half + 1.0e-12);
        int has_face = (n_end_face[i] > 0);
        if (has_face) n_plate_face++;
        if (in_band) {
            n_band++;
            if (has_face) {
                n_band_face++;
                run_miss = 0;
            } else {
                run_miss++;
                if (run_miss > max_run) max_run = run_miss;
            }
        } else {
            run_miss = 0;
        }
    }
    plate_w = x_hi - x_lo;
    band_w = 2.0 * g_band_half;
    plate_cover = (n_plate > 0) ? ((double)n_plate_face / (double)n_plate) : 0.0;
    band_cover = (n_band > 0) ? ((double)n_band_face / (double)n_band) : 0.0;
    miss_w = (double)max_run * dx;
    af13_measure(&gap_att, &gap_fem, &gap_dem, &n_first, &n_first_att, &xspan);
    if (band_cover < 1.0e-12)
        mech = "AF17_A_NO_FEM_FACE_UNDER_BAND";
    else if (miss_w > 2.0 * g_pack_sp - 1.0e-12)
        mech = "AF17_B_BAND_HOLE";
    else
        mech = "AF17_C_CONTIGUOUS_FEM_FACE_IN_BAND";
    fc = fopen(out_subpath("/report/af17_cover.csv"), "w");
    if (fc) {
        fprintf(fc,
                "bin,x_lo,x_hi,x_mid,in_plate,in_band,n_fem_node,ymax_fem,"
                "n_dem,ymax_dem,n_attach,ymax_att,n_any_face,n_end_face,"
                "has_proj_face,gap_fem,gap_dem,gap_att\n");
        for (i = 0; i < nbin; ++i) {
            double blo = x_lo + i * dx;
            double bhi = blo + dx;
            double xmid = 0.5 * (blo + bhi);
            int in_band = (fabs(xmid) <= g_band_half + 1.0e-12);
            double gf = (n_fem[i] > 0) ? (face_y - ymax_fem[i]) : 1.0e300;
            double gd = (n_dem[i] > 0) ? (face_y - (ymax_dem[i] + g_pack_R)) : 1.0e300;
            double ga = (n_attb[i] > 0) ? (face_y - (ymax_att[i] + g_pack_R)) : 1.0e300;
            if (bhi > x_hi) bhi = x_hi;
            fprintf(fc,
                    "%d,%.8e,%.8e,%.8e,1,%d,%d,%.8e,%d,%.8e,%d,%.8e,%d,%d,%d,%.8e,%.8e,%.8e\n",
                    i, blo, bhi, xmid, in_band,
                    n_fem[i], (n_fem[i] > 0) ? ymax_fem[i] : -1.0,
                    n_dem[i], (n_dem[i] > 0) ? ymax_dem[i] : -1.0,
                    n_attb[i], (n_attb[i] > 0) ? ymax_att[i] : -1.0,
                    n_any_face[i], n_end_face[i], (n_end_face[i] > 0) ? 1 : 0,
                    gf, gd, ga);
        }
        fclose(fc);
    }
    fv = fopen(out_subpath("/report/af17_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "label,%s\n", g_case_label);
        fprintf(fv, "dx,%.8e\n", dx);
        fprintf(fv, "nbin,%d\n", nbin);
        fprintf(fv, "plate_x_lo,%.8e\n", x_lo);
        fprintf(fv, "plate_x_hi,%.8e\n", x_hi);
        fprintf(fv, "plate_width,%.8e\n", plate_w);
        fprintf(fv, "band_half,%.8e\n", g_band_half);
        fprintf(fv, "band_width,%.8e\n", band_w);
        fprintf(fv, "y_int,%.8e\n", y_int);
        fprintf(fv, "n_face,%d\n", g_nface);
        fprintf(fv, "n_attach,%d\n", n_att);
        fprintf(fv, "n_first_dem,%d\n", n_first);
        fprintf(fv, "n_first_dem_attach,%d\n", n_first_att);
        fprintf(fv, "gap_att,%.8e\n", gap_att);
        fprintf(fv, "gap_fem,%.8e\n", gap_fem);
        fprintf(fv, "gap_dem,%.8e\n", gap_dem);
        fprintf(fv, "xspan_first,%.8e\n", xspan);
        fprintf(fv, "n_plate_bin,%d\n", n_plate);
        fprintf(fv, "n_plate_face_bin,%d\n", n_plate_face);
        fprintf(fv, "plate_fem_cover_frac,%.8e\n", plate_cover);
        fprintf(fv, "n_band_bin,%d\n", n_band);
        fprintf(fv, "n_band_face_bin,%d\n", n_band_face);
        fprintf(fv, "band_fem_cover_frac,%.8e\n", band_cover);
        fprintf(fv, "band_missing_width,%.8e\n", miss_w);
        fprintf(fv, "verdict,%s\n", mech);
        fclose(fv);
    }
    printf("[PhaseAF17] plate_cover=%.3f band_cover=%.3f miss_w=%.3e "
           "n_att=%d n_first_att=%d n_face=%d | %s\n",
           plate_cover, band_cover, miss_w, n_att, n_first_att, g_nface, mech);
}

#define AF18_CENTER   0.010
#define AF18_BIND_CAP 4096

static int af18_fem_is_end(int i)
{
    double y_int = af12_y_int();
    double ay = fabs(node_y[i]);
    if (ay >= AF17_Y_END) return 1;
    if (ay >= y_int - 2.0 * g_pack_sp) return 1;
    return 0;
}

static int af18_fem_is_cut(int i)
{
    if (!af18_fem_is_end(i))
        return 0;
    return fabs(fabs(node_x[i]) - g_band_half) <= 2.0 * g_pack_sp + 1.0e-12;
}

static int af18_nearest_fem(double x, double y, const int *ids, int n, double *dist_out)
{
    int k, best = -1, pass;
    double best_d = 1.0e300;
    for (pass = 0; pass < 2 && best < 0; ++pass) {
        best_d = 1.0e300;
        for (k = 0; k < n; ++k) {
            int i = ids[k];
            double dx, dy, d;
            if (i < 0) continue;
            if (pass == 0 && y * node_y[i] < 0.0) continue;
            dx = node_x[i] - x;
            dy = node_y[i] - y;
            d = sqrt(dx * dx + dy * dy);
            if (d < best_d) {
                best_d = d;
                best = i;
            }
        }
    }
    if (dist_out)
        *dist_out = (best >= 0) ? best_d : 1.0e300;
    return best;
}

static void dump_af18_step0(void)
{
    FILE *fc, *fb, *fv;
    int i, s, nbin, n_cut, n_end;
    int n_load, n_load_couple, n_center, n_center_couple, n_center_hole;
    int run_miss, max_run, n_first, n_first_att, n_bind;
    int cut_ids[AF18_BIND_CAP], end_ids[AF18_BIND_CAP];
    int recv_top[AF17_BIN_CAP], recv_bot[AF17_BIN_CAP];
    int fem_top[AF17_BIN_CAP], fem_bot[AF17_BIN_CAP];
    int n_dem[AF17_BIN_CAP], has_couple[AF17_BIN_CAP];
    double dist_top[AF17_BIN_CAP], dist_bot[AF17_BIN_CAP];
    double dx, x_lo, x_hi, y_int, face_y;
    double gap_att, gap_fem, gap_dem, xspan;
    double plate_cover, center_cover, miss_w;
    const char *mech;
    int fem_first, overlap_ok;
    if (!g_af18 || !g_top || !g_bot)
        return;
    dx = g_pack_sp;
    x_lo = g_top->x_lo;
    x_hi = g_top->x_hi;
    if (dx <= 0.0 || x_hi <= x_lo)
        return;
    nbin = (int)ceil((x_hi - x_lo) / dx - 1.0e-12);
    if (nbin < 1) nbin = 1;
    if (nbin > AF17_BIN_CAP) nbin = AF17_BIN_CAP;
    y_int = af12_y_int();
    face_y = g_top->face_y0 + g_top->cur_offset;
    n_cut = 0;
    n_end = 0;
    for (i = 0; i < node_num; ++i) {
        if (!af18_fem_is_end(i)) continue;
        if (n_end < AF18_BIND_CAP)
            end_ids[n_end++] = i;
        if (af18_fem_is_cut(i) && n_cut < AF18_BIND_CAP)
            cut_ids[n_cut++] = i;
    }
    if (n_cut < 1) {
        for (i = 0; i < n_end && n_cut < AF18_BIND_CAP; ++i)
            cut_ids[n_cut++] = end_ids[i];
    }
    for (i = 0; i < nbin; ++i) {
        recv_top[i] = -1;
        recv_bot[i] = -1;
        fem_top[i] = -1;
        fem_bot[i] = -1;
        n_dem[i] = 0;
        has_couple[i] = 0;
        dist_top[i] = 1.0e300;
        dist_bot[i] = 1.0e300;
    }
    for (s = 0; s < sphere_num; ++s) {
        int b;
        double x;
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        x = sphere_x[s];
        if (x < x_lo || x > x_hi) continue;
        b = (int)floor((x - x_lo) / dx);
        if (b < 0) b = 0;
        if (b >= nbin) b = nbin - 1;
        n_dem[b]++;
        if (recv_top[b] < 0 || sphere_y[s] > sphere_y[recv_top[b]])
            recv_top[b] = s;
        if (recv_bot[b] < 0 || sphere_y[s] < sphere_y[recv_bot[b]])
            recv_bot[b] = s;
    }
    n_bind = 0;
    fb = fopen(out_subpath("/report/af18_bind.csv"), "w");
    if (fb)
        fprintf(fb, "side,bin,sphere,sx,sy,is_attach,fem_node,fx,fy,dist,via_cut\n");
    for (i = 0; i < nbin; ++i) {
        int local_ids[AF18_BIND_CAP], n_local = 0, k;
        double blo = x_lo + i * dx;
        double bhi = blo + dx;
        int via_cut_t = 0, via_cut_b = 0;
        if (bhi > x_hi) bhi = x_hi;
        for (k = 0; k < n_end && n_local < AF18_BIND_CAP; ++k) {
            int nd = end_ids[k];
            if (node_x[nd] >= blo && node_x[nd] <= bhi)
                local_ids[n_local++] = nd;
        }
        if (recv_top[i] >= 0) {
            s = recv_top[i];
            if (n_local > 0)
                fem_top[i] = af18_nearest_fem(sphere_x[s], sphere_y[s],
                                              local_ids, n_local, &dist_top[i]);
            if (fem_top[i] < 0) {
                fem_top[i] = af18_nearest_fem(sphere_x[s], sphere_y[s],
                                              cut_ids, n_cut, &dist_top[i]);
                via_cut_t = 1;
            }
            if (fb && fem_top[i] >= 0)
                fprintf(fb, "top,%d,%d,%.8e,%.8e,%d,%d,%.8e,%.8e,%.8e,%d\n",
                        i, s, sphere_x[s], sphere_y[s], af11_is_attach(s),
                        fem_top[i], node_x[fem_top[i]], node_y[fem_top[i]],
                        dist_top[i], via_cut_t);
            if (fem_top[i] >= 0) n_bind++;
        }
        if (recv_bot[i] >= 0 && recv_bot[i] != recv_top[i]) {
            s = recv_bot[i];
            if (n_local > 0)
                fem_bot[i] = af18_nearest_fem(sphere_x[s], sphere_y[s],
                                              local_ids, n_local, &dist_bot[i]);
            if (fem_bot[i] < 0) {
                fem_bot[i] = af18_nearest_fem(sphere_x[s], sphere_y[s],
                                              cut_ids, n_cut, &dist_bot[i]);
                via_cut_b = 1;
            }
            if (fb && fem_bot[i] >= 0)
                fprintf(fb, "bot,%d,%d,%.8e,%.8e,%d,%d,%.8e,%.8e,%.8e,%d\n",
                        i, s, sphere_x[s], sphere_y[s], af11_is_attach(s),
                        fem_bot[i], node_x[fem_bot[i]], node_y[fem_bot[i]],
                        dist_bot[i], via_cut_b);
            if (fem_bot[i] >= 0) n_bind++;
        }
        has_couple[i] = (recv_top[i] >= 0 && fem_top[i] >= 0) ? 1 : 0;
    }
    if (fb) fclose(fb);
    n_load = 0;
    n_load_couple = 0;
    n_center = 0;
    n_center_couple = 0;
    n_center_hole = 0;
    run_miss = 0;
    max_run = 0;
    for (i = 0; i < nbin; ++i) {
        double xmid = x_lo + (i + 0.5) * dx;
        int in_center = (fabs(xmid) < AF18_CENTER - 1.0e-12);
        int in_load = (recv_top[i] >= 0);
        if (in_load) {
            n_load++;
            if (has_couple[i]) n_load_couple++;
        }
        if (in_center) {
            n_center++;
            if (has_couple[i]) {
                n_center_couple++;
                run_miss = 0;
            } else {
                n_center_hole++;
                run_miss++;
                if (run_miss > max_run) max_run = run_miss;
            }
        } else {
            run_miss = 0;
        }
    }
    plate_cover = (n_load > 0) ? ((double)n_load_couple / (double)n_load) : 0.0;
    center_cover = (n_center > 0) ? ((double)n_center_couple / (double)n_center) : 0.0;
    miss_w = (double)max_run * dx;
    af13_measure(&gap_att, &gap_fem, &gap_dem, &n_first, &n_first_att, &xspan);
    fem_first = (gap_fem + 1.0e-12 < gap_dem);
    overlap_ok = (g_pack_overlap_pairs == 0);
    if (!overlap_ok)
        mech = "AF18_G_OVERLAP";
    else if (fem_first)
        mech = "AF18_G_FEM_FIRST";
    else if (n_center_hole > 0)
        mech = "AF18_G_CENTER_HOLE";
    else if (plate_cover < 0.999)
        mech = "AF18_G_LOAD_PARTIAL";
    else
        mech = "AF18_G_PASS";
    fc = fopen(out_subpath("/report/af18_cover.csv"), "w");
    if (fc) {
        fprintf(fc,
                "bin,x_lo,x_hi,x_mid,in_plate,in_band,in_center,n_dem,"
                "recv_top,ymax_dem,n_fem_link,has_dem_recv,has_fem_link,"
                "has_couple,is_hole,dx_to_fem,via_cut\n");
        for (i = 0; i < nbin; ++i) {
            double blo = x_lo + i * dx;
            double bhi = blo + dx;
            double xmid = 0.5 * (blo + bhi);
            int in_band = (fabs(xmid) <= g_band_half + 1.0e-12);
            int in_center = (fabs(xmid) < AF18_CENTER - 1.0e-12);
            int has_dem = (recv_top[i] >= 0);
            int has_fem = (fem_top[i] >= 0);
            int via_cut = 0;
            if (bhi > x_hi) bhi = x_hi;
            if (has_fem && (n_dem[i] > 0)) {
                double fx = node_x[fem_top[i]];
                if (fabs(fx) >= g_band_half - 2.0 * g_pack_sp &&
                    (xmid < -AF18_CENTER || xmid > AF18_CENTER ||
                     fabs(fx) >= g_band_half - 1.0e-12))
                    via_cut = (fabs(xmid) < g_band_half - 1.0e-12) ? 1 : 0;
            }
            fprintf(fc,
                    "%d,%.8e,%.8e,%.8e,1,%d,%d,%d,%d,%.8e,%d,%d,%d,%d,%d,%.8e,%d\n",
                    i, blo, bhi, xmid, in_band, in_center, n_dem[i],
                    recv_top[i],
                    has_dem ? sphere_y[recv_top[i]] : -1.0,
                    has_fem ? 1 : 0, has_dem, has_fem, has_couple[i],
                    (in_center && !has_couple[i]) ? 1 : 0,
                    has_fem ? dist_top[i] : 1.0e300, via_cut);
        }
        fclose(fc);
    }
    fv = fopen(out_subpath("/report/af18_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "label,%s\n", g_case_label);
        fprintf(fv, "dx,%.8e\n", dx);
        fprintf(fv, "nbin,%d\n", nbin);
        fprintf(fv, "center_half,%.8e\n", AF18_CENTER);
        fprintf(fv, "band_half,%.8e\n", g_band_half);
        fprintf(fv, "y_int,%.8e\n", y_int);
        fprintf(fv, "n_cut_fem,%d\n", n_cut);
        fprintf(fv, "n_end_fem,%d\n", n_end);
        fprintf(fv, "n_bind,%d\n", n_bind);
        fprintf(fv, "n_load_bin,%d\n", n_load);
        fprintf(fv, "n_load_couple_bin,%d\n", n_load_couple);
        fprintf(fv, "plate_couple_cover_frac,%.8e\n", plate_cover);
        fprintf(fv, "n_center_bin,%d\n", n_center);
        fprintf(fv, "n_center_couple_bin,%d\n", n_center_couple);
        fprintf(fv, "n_center_hole,%d\n", n_center_hole);
        fprintf(fv, "center_couple_cover_frac,%.8e\n", center_cover);
        fprintf(fv, "center_missing_width,%.8e\n", miss_w);
        fprintf(fv, "n_first_dem,%d\n", n_first);
        fprintf(fv, "n_first_dem_attach,%d\n", n_first_att);
        fprintf(fv, "gap_att,%.8e\n", gap_att);
        fprintf(fv, "gap_fem,%.8e\n", gap_fem);
        fprintf(fv, "gap_dem,%.8e\n", gap_dem);
        fprintf(fv, "xspan_first,%.8e\n", xspan);
        fprintf(fv, "fem_first,%d\n", fem_first);
        fprintf(fv, "overlap_pairs,%d\n", g_pack_overlap_pairs);
        fprintf(fv, "face_y,%.8e\n", face_y);
        fprintf(fv, "verdict,%s\n", mech);
        fclose(fv);
    }
    printf("[PhaseAF18] load_cover=%.3f center_cover=%.3f miss_w=%.3e "
           "n_bind=%d n_cut=%d overlap=%d fem_first=%d | %s\n",
           plate_cover, center_cover, miss_w, n_bind, n_cut,
           g_pack_overlap_pairs, fem_first, mech);
}

#define AF19G_S_STEP 0.1
#define AF19G_S_MAX  1.0
#define AF20_S           0.4
#define AF20_SHARE_NEAR0 1.0e-3
#define AF20_SAMPLE      50
#define AF20_UX_TH       1.0e-12
#define AF20_FEM_TH      1.0

static double af19g_first_row_y(void)
{
    int s;
    double y_row = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        if (fabs(sphere_y[s]) > y_row)
            y_row = fabs(sphere_y[s]);
    }
    return y_row;
}

static void af19g_apply_s(double s, double y_row0)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        double rr, y_t, y_abs;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        if (fabs(fabs(sphere_y[i]) - y_row0) > 1.0e-6) continue;
        rr = RD_META * RD_META - sphere_x[i] * sphere_x[i];
        if (rr <= 0.0) continue;
        y_t = sqrt(rr) - g_pack_R;
        y_abs = s * y_t + (1.0 - s) * y_row0;
        if (y_abs < y_row0)
            y_abs = y_row0;
        sphere_y[i] = (sphere_y[i] >= 0.0) ? y_abs : -y_abs;
    }
}

static void af19g_measure(double *gap_att, double *gap_fem, double *gap_dem,
                          int *n_first, int *n_first_att, int *n_center,
                          double *xspan, double *gap_ctr, double *gap_side)
{
    double gatt, gfem, gdem, xs;
    int nf, nfa, nc = 0;
    int s, which;
    PlateContact *ps[2];
    const double eps = 1.0e-9;
    double gctr = 1.0e300, gside = 1.0e300;
    af13_measure(&gatt, &gfem, &gdem, &nf, &nfa, &xs);
    ps[0] = g_top;
    ps[1] = g_bot;
    for (which = 0; which < 2; ++which) {
        PlateContact *p = ps[which];
        double face_y, surf_dem;
        if (!p) continue;
        face_y = p->face_y0 + p->cur_offset;
        surf_dem = (p->normal_sign < 0) ? -1.0e300 : 1.0e300;
        for (s = 0; s < sphere_num; ++s) {
            double yb;
            if (sphere_motion_mode[s] != MOTION_FREE) continue;
            if (sphere_x[s] < p->x_lo || sphere_x[s] > p->x_hi) continue;
            yb = (p->normal_sign < 0)
                 ? (sphere_y[s] + sphere_radius[s])
                 : (sphere_y[s] - sphere_radius[s]);
            if (p->normal_sign < 0) {
                if (yb > surf_dem) surf_dem = yb;
            } else {
                if (yb < surf_dem) surf_dem = yb;
            }
        }
        for (s = 0; s < sphere_num; ++s) {
            double yb, gap;
            if (sphere_motion_mode[s] != MOTION_FREE) continue;
            if (sphere_x[s] < p->x_lo || sphere_x[s] > p->x_hi) continue;
            yb = (p->normal_sign < 0)
                 ? (sphere_y[s] + sphere_radius[s])
                 : (sphere_y[s] - sphere_radius[s]);
            if (fabs(yb - surf_dem) > eps) continue;
            if (fabs(sphere_x[s]) < AF18_CENTER)
                nc++;
            gap = (p->normal_sign < 0) ? (face_y - yb) : (yb - face_y);
            if (fabs(sphere_x[s]) < AF18_CENTER) {
                if (gap < gctr) gctr = gap;
            } else if (fabs(sphere_x[s]) <= g_band_half + 1.0e-12) {
                if (gap < gside) gside = gap;
            }
        }
    }
    if (gap_att) *gap_att = gatt;
    if (gap_fem) *gap_fem = gfem;
    if (gap_dem) *gap_dem = gdem;
    if (n_first) *n_first = nf;
    if (n_first_att) *n_first_att = nfa;
    if (n_center) *n_center = nc;
    if (xspan) *xspan = xs;
    if (gap_ctr) *gap_ctr = gctr;
    if (gap_side) *gap_side = gside;
}

static void af19g_dump_cover(double s)
{
    FILE *fc;
    int i, nbin, b;
    double dx, x_lo, x_hi, face_y;
    double ymax_dem[AF17_BIN_CAP], ymax_fem[AF17_BIN_CAP];
    int n_dem[AF17_BIN_CAP], n_fem[AF17_BIN_CAP], n_firstb[AF17_BIN_CAP];
    double gdem, gfem, gatt, xs, gctr, gside;
    int nf, nfa, nc;
    if (!g_top) return;
    dx = g_pack_sp;
    x_lo = g_top->x_lo;
    x_hi = g_top->x_hi;
    nbin = (int)ceil((x_hi - x_lo) / dx - 1.0e-12);
    if (nbin < 1) nbin = 1;
    if (nbin > AF17_BIN_CAP) nbin = AF17_BIN_CAP;
    face_y = g_top->face_y0 + g_top->cur_offset;
    for (b = 0; b < nbin; ++b) {
        ymax_dem[b] = -1.0e300;
        ymax_fem[b] = -1.0e300;
        n_dem[b] = 0;
        n_fem[b] = 0;
        n_firstb[b] = 0;
    }
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        if (sphere_x[i] < x_lo || sphere_x[i] > x_hi) continue;
        b = (int)floor((sphere_x[i] - x_lo) / dx);
        if (b < 0) b = 0;
        if (b >= nbin) b = nbin - 1;
        n_dem[b]++;
        if (sphere_y[i] > ymax_dem[b]) ymax_dem[b] = sphere_y[i];
    }
    for (i = 0; i < node_num; ++i) {
        if (node_x[i] < x_lo || node_x[i] > x_hi) continue;
        b = (int)floor((node_x[i] - x_lo) / dx);
        if (b < 0) b = 0;
        if (b >= nbin) b = nbin - 1;
        n_fem[b]++;
        if (node_y[i] > ymax_fem[b]) ymax_fem[b] = node_y[i];
    }
    af19g_measure(&gatt, &gfem, &gdem, &nf, &nfa, &nc, &xs, &gctr, &gside);
    for (i = 0; i < sphere_num; ++i) {
        double yb;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        if (sphere_x[i] < x_lo || sphere_x[i] > x_hi) continue;
        yb = sphere_y[i] + sphere_radius[i];
        if (fabs((face_y - yb) - gdem) > 1.0e-8) continue;
        b = (int)floor((sphere_x[i] - x_lo) / dx);
        if (b < 0) b = 0;
        if (b >= nbin) b = nbin - 1;
        n_firstb[b]++;
    }
    fc = fopen(out_subpath("/report/af19g_cover.csv"), "w");
    if (!fc) return;
    fprintf(fc, "s,bin,x_lo,x_hi,x_mid,in_band,in_center,n_dem,ymax_dem,"
                "n_fem,ymax_fem,gap_dem,gap_fem,n_first,center_lower\n");
    fprintf(fc, "%.4f,,,,,,,,,,,,,\n", s);
    for (b = 0; b < nbin; ++b) {
        double blo = x_lo + b * dx;
        double bhi = blo + dx;
        double xmid = 0.5 * (blo + bhi);
        int in_band = (fabs(xmid) <= g_band_half + 1.0e-12);
        int in_ctr = (fabs(xmid) < AF18_CENTER - 1.0e-12);
        double gd = (n_dem[b] > 0) ? (face_y - (ymax_dem[b] + g_pack_R)) : 1.0e300;
        double gf = (n_fem[b] > 0) ? (face_y - ymax_fem[b]) : 1.0e300;
        int lower = (in_ctr && n_dem[b] > 0 && gd > gdem + 1.0e-6) ? 1 : 0;
        if (bhi > x_hi) bhi = x_hi;
        fprintf(fc,
                ",%d,%.8e,%.8e,%.8e,%d,%d,%d,%.8e,%d,%.8e,%.8e,%.8e,%d,%d\n",
                b, blo, bhi, xmid, in_band, in_ctr, n_dem[b],
                (n_dem[b] > 0) ? ymax_dem[b] : -1.0,
                n_fem[b], (n_fem[b] > 0) ? ymax_fem[b] : -1.0,
                gd, gf, n_firstb[b], lower);
    }
    fclose(fc);
}

static void run_af19g_scan(void)
{
    FILE *fs, *fv;
    double *ysnap;
    int s, k, pass_k = -1, n_ov0;
    double y_row0, s_val, s_pass = -1.0;
    double gap_att, gap_fem, gap_dem, xspan, gctr, gside;
    int n_first, n_first_att, n_center, n_move;
    ParticlePackReport prep;
    const char *mech;
    if (!g_af19g || !g_top || !g_bot)
        return;
    ysnap = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!ysnap) return;
    for (s = 0; s < sphere_num; ++s)
        ysnap[s] = sphere_y[s];
    y_row0 = af19g_first_row_y();
    n_move = 0;
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        if (fabs(fabs(sphere_y[s]) - y_row0) <= 1.0e-6)
            n_move++;
    }
    particle_pack_verify(&prep, 1.0e-12);
    n_ov0 = prep.overlap_pairs;
    fs = fopen(out_subpath("/report/af19g_scan.csv"), "w");
    if (fs)
        fprintf(fs,
                "s,n_move,overlap,min_lambda,gap_attach,gap_fem,gap_dem,"
                "gap_center,gap_side,n_first_dem,n_first_att,n_center,x_span,"
                "L0,L1,L2,L3\n");
    for (k = 0; ; ++k) {
        int L0, L1, L2, L3, ov;
        double lam;
        s_val = AF19G_S_STEP * k;
        if (s_val > AF19G_S_MAX + 0.5 * AF19G_S_STEP)
            break;
        for (s = 0; s < sphere_num; ++s)
            sphere_y[s] = ysnap[s];
        af19g_apply_s(s_val, y_row0);
        particle_pack_verify(&prep, 1.0e-12);
        ov = prep.overlap_pairs;
        lam = prep.min_lambda;
        (void)build_pc_attachments(proto_pc_force_channel_k);
        af19g_measure(&gap_att, &gap_fem, &gap_dem, &n_first, &n_first_att,
                      &n_center, &xspan, &gctr, &gside);
        L0 = (ov == 0 && lam >= 1.0 - 1.0e-9) ? 1 : 0;
        L1 = (n_center > 0 && n_first > 0) ? 1 : 0;
        L2 = (gap_dem + 1.0e-9 < gap_fem) ? 1 : 0;
        L3 = (gctr <= gside + 1.0e-6) ? 1 : 0;
        if (fs)
            fprintf(fs,
                    "%.4f,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%d,%d,%d,%.8e,%d,%d,%d,%d\n",
                    s_val, n_move, ov, lam, gap_att, gap_fem, gap_dem,
                    gctr, gside, n_first, n_first_att, n_center, xspan,
                    L0, L1, L2, L3);
        if (pass_k < 0 && L0 && L1 && L2 && L3) {
            pass_k = k;
            s_pass = s_val;
        }
    }
    if (pass_k >= 0) {
        for (s = 0; s < sphere_num; ++s)
            sphere_y[s] = ysnap[s];
        af19g_apply_s(s_pass, y_row0);
        (void)build_pc_attachments(proto_pc_force_channel_k);
        af19g_dump_cover(s_pass);
        mech = "AF19G_PASS";
    } else {
        for (s = 0; s < sphere_num; ++s)
            sphere_y[s] = ysnap[s];
        af19g_apply_s(AF19G_S_MAX, y_row0);
        (void)build_pc_attachments(proto_pc_force_channel_k);
        af19g_dump_cover(AF19G_S_MAX);
        mech = "AF19G_NO_PASS";
    }
    af19g_measure(&gap_att, &gap_fem, &gap_dem, &n_first, &n_first_att,
                  &n_center, &xspan, &gctr, &gside);
    particle_pack_verify(&prep, 1.0e-12);
    if (fs) fclose(fs);
    fv = fopen(out_subpath("/report/af19g_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "label,%s\n", g_case_label);
        fprintf(fv, "y_row0,%.8e\n", y_row0);
        fprintf(fv, "n_move,%d\n", n_move);
        fprintf(fv, "overlap0,%d\n", n_ov0);
        fprintf(fv, "pass_s,%.4f\n", s_pass);
        fprintf(fv, "s_applied,%.4f\n", (pass_k >= 0) ? s_pass : AF19G_S_MAX);
        fprintf(fv, "overlap,%d\n", prep.overlap_pairs);
        fprintf(fv, "min_lambda,%.8e\n", prep.min_lambda);
        fprintf(fv, "gap_att,%.8e\n", gap_att);
        fprintf(fv, "gap_fem,%.8e\n", gap_fem);
        fprintf(fv, "gap_dem,%.8e\n", gap_dem);
        fprintf(fv, "gap_center,%.8e\n", gctr);
        fprintf(fv, "gap_side,%.8e\n", gside);
        fprintf(fv, "n_first_dem,%d\n", n_first);
        fprintf(fv, "n_first_att,%d\n", n_first_att);
        fprintf(fv, "n_center,%d\n", n_center);
        fprintf(fv, "xspan,%.8e\n", xspan);
        fprintf(fv, "verdict,%s\n", mech);
        fclose(fv);
    }
    printf("[PhaseAF19G] n_move=%d pass_s=%.2f overlap=%d n_center=%d "
           "gap_dem/fem=%.3e/%.3e | %s\n",
           n_move, s_pass, prep.overlap_pairs, n_center, gap_dem, gap_fem, mech);
    free(ysnap);
}

#define AF181_BETA        0.5
#define AF181_SAMPLE      50
#define AF181_SHARE_REF   0.10
#define AF181_ELASTIC_AFTER 500
#define AF182_STOP_STEP   50000
#define AF182_SAMPLE      200
#define AF182_UX_MIN      1.0e-12

static void af10_measure(int step, double load_dem,
                         double *att_F, double *att_end, double *att_eq,
                         double *share, double *max_fn, int *n_end,
                         int *n_near, int *n_over);
static void af14_eq_ux(double *ux_L, double *ux_R, double *fem_eq);

static int g_af181_nbin = 0;
static double g_af181_x_lo = 0.0, g_af181_dx = 0.0;
static int g_af181_sp_fem_top[32768];
static int g_af181_sp_fem_bot[32768];
static int g_af181_fem_top_bin[AF17_BIN_CAP];
static int g_af181_fem_bot_bin[AF17_BIN_CAP];
static double g_af181_last_virt = 0.0, g_af181_last_dem = 0.0, g_af181_last_fem = 0.0;
static double g_af181_peak_share = 0.0, g_af181_peak_fem = 0.0;
static double g_af181_peak_ux_L = 0.0, g_af181_peak_ux_R = 0.0;
static double g_af181_peak_ctr_fx = 0.0, g_af181_peak_ctr_fy = 0.0;
static FILE *g_af181_chain = NULL;
static FILE *g_af181_share = NULL;

static void af181_build_sphere_fem_map(void)
{
    int i, s, nbin, b;
    double dx, x_lo, x_hi;
    int recv_top[AF17_BIN_CAP], fem_top[AF17_BIN_CAP];
    int recv_bot[AF17_BIN_CAP], fem_bot[AF17_BIN_CAP];
    int cut_ids[AF18_BIND_CAP], end_ids[AF18_BIND_CAP];
    int n_cut = 0, n_end = 0;
    if (!g_top)
        return;
    for (s = 0; s < sphere_num; ++s) {
        g_af181_sp_fem_top[s] = -1;
        g_af181_sp_fem_bot[s] = -1;
    }
    for (b = 0; b < AF17_BIN_CAP; ++b) {
        g_af181_fem_top_bin[b] = -1;
        g_af181_fem_bot_bin[b] = -1;
    }
    dx = g_pack_sp;
    x_lo = g_top->x_lo;
    x_hi = g_top->x_hi;
    nbin = (int)ceil((x_hi - x_lo) / dx - 1.0e-12);
    if (nbin < 1) nbin = 1;
    if (nbin > AF17_BIN_CAP) nbin = AF17_BIN_CAP;
    g_af181_nbin = nbin;
    g_af181_x_lo = x_lo;
    g_af181_dx = dx;
    for (i = 0; i < node_num; ++i) {
        if (!af18_fem_is_end(i)) continue;
        if (n_end < AF18_BIND_CAP)
            end_ids[n_end++] = i;
        if (af18_fem_is_cut(i) && n_cut < AF18_BIND_CAP)
            cut_ids[n_cut++] = i;
    }
    if (n_cut < 1) {
        for (i = 0; i < n_end && n_cut < AF18_BIND_CAP; ++i)
            cut_ids[n_cut++] = end_ids[i];
    }
    for (b = 0; b < nbin; ++b) {
        recv_top[b] = -1;
        recv_bot[b] = -1;
        fem_top[b] = -1;
        fem_bot[b] = -1;
    }
    for (s = 0; s < sphere_num; ++s) {
        double x;
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        x = sphere_x[s];
        if (x < x_lo || x > x_hi) continue;
        b = (int)floor((x - x_lo) / dx);
        if (b < 0) b = 0;
        if (b >= nbin) b = nbin - 1;
        if (recv_top[b] < 0 || sphere_y[s] > sphere_y[recv_top[b]])
            recv_top[b] = s;
        if (recv_bot[b] < 0 || sphere_y[s] < sphere_y[recv_bot[b]])
            recv_bot[b] = s;
    }
    for (b = 0; b < nbin; ++b) {
        int local_ids[AF18_BIND_CAP], n_local = 0, k;
        double blo = x_lo + b * dx;
        double bhi = blo + dx;
        if (bhi > x_hi) bhi = x_hi;
        for (k = 0; k < n_end && n_local < AF18_BIND_CAP; ++k) {
            int nd = end_ids[k];
            if (node_x[nd] >= blo && node_x[nd] <= bhi)
                local_ids[n_local++] = nd;
        }
        if (recv_top[b] >= 0) {
            if (n_local > 0)
                fem_top[b] = af18_nearest_fem(sphere_x[recv_top[b]], sphere_y[recv_top[b]],
                                              local_ids, n_local, NULL);
            if (fem_top[b] < 0)
                fem_top[b] = af18_nearest_fem(sphere_x[recv_top[b]], sphere_y[recv_top[b]],
                                              cut_ids, n_cut, NULL);
            if (fem_top[b] >= 0) {
                g_af181_sp_fem_top[recv_top[b]] = fem_top[b];
                g_af181_fem_top_bin[b] = fem_top[b];
            }
        }
        if (recv_bot[b] >= 0 && recv_bot[b] != recv_top[b]) {
            if (n_local > 0)
                fem_bot[b] = af18_nearest_fem(sphere_x[recv_bot[b]], sphere_y[recv_bot[b]],
                                              local_ids, n_local, NULL);
            if (fem_bot[b] < 0)
                fem_bot[b] = af18_nearest_fem(sphere_x[recv_bot[b]], sphere_y[recv_bot[b]],
                                              cut_ids, n_cut, NULL);
            if (fem_bot[b] >= 0) {
                g_af181_sp_fem_bot[recv_bot[b]] = fem_bot[b];
                g_af181_fem_bot_bin[b] = fem_bot[b];
            }
        }
    }
    printf("[PhaseAF181] bind nbin=%d n_cut=%d beta=%.2f\n", nbin, n_cut, AF181_BETA);
}

static void af181_plate_apply_split(PlateContact *p, int is_top,
                                    double *acc_virt, double *acc_dem, double *acc_fem)
{
    int i, fem;
    double face_y, reaction_dem = 0.0, reaction_fem = 0.0;
    int contacts = 0;
    double max_pen = 0.0;
    if (!p) return;
    face_y = plate_contact_face_y(p);
    for (i = 0; i < sphere_num; ++i) {
        double x, y, z, R, pen, F, Fd, Ff;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        x = sphere_x[i];
        y = sphere_y[i];
        z = sphere_z[i];
        R = sphere_radius[i];
        if (x < p->x_lo || x > p->x_hi) continue;
        if (p->normal_sign < 0) {
            pen = (y + R) - face_y;
            if (pen <= -p->gap_tol) continue;
            F = -p->kn * (pen + p->gap_tol);
        } else {
            pen = face_y - (y - R);
            if (pen <= -p->gap_tol) continue;
            F = p->kn * (pen + p->gap_tol);
        }
        fem = is_top ? g_af181_sp_fem_top[i] : g_af181_sp_fem_bot[i];
        if (fem < 0 && g_af181_nbin > 0) {
            int b = (int)floor((x - g_af181_x_lo) / g_af181_dx);
            if (b < 0) b = 0;
            if (b >= g_af181_nbin) b = g_af181_nbin - 1;
            fem = is_top ? g_af181_fem_top_bin[b] : g_af181_fem_bot_bin[b];
        }
        if (fem >= 0 && fem < node_num) {
            Ff = AF181_BETA * F;
            Fd = (1.0 - AF181_BETA) * F;
            node_fy[fem] += Ff;
            sphere_fy[i] += Fd;
            reaction_fem += fabs(Ff);
            reaction_dem += fabs(Fd);
        } else {
            Fd = F;
            Ff = 0.0;
            sphere_fy[i] += Fd;
            reaction_dem += fabs(Fd);
        }
        if (acc_virt) *acc_virt += fabs(F);
        if (acc_dem) *acc_dem += fabs(Fd);
        if (acc_fem) *acc_fem += fabs(Ff);
        contacts++;
        if (pen > max_pen) max_pen = pen;
        (void)z;
    }
    p->reaction_dem = reaction_dem;
    p->reaction_fem = reaction_fem;
    p->contacts_dem = contacts;
    p->contacts_fem = (reaction_fem > 0.0) ? contacts : 0;
    p->max_pen_dem = max_pen;
    p->max_pen_fem = max_pen;
}

static void af181_apply_virtual_load(void)
{
    double Fv = 0.0, Fd = 0.0, Ff = 0.0;
    if (!g_af181 && !g_af182) return;
    af181_plate_apply_split(g_top, 1, &Fv, &Fd, &Ff);
    af181_plate_apply_split(g_bot, 0, &Fv, &Fd, &Ff);
    g_af181_last_virt = Fv;
    g_af181_last_dem = Fd;
    g_af181_last_fem = Ff;
}

static void af181_center_forces(double *fx, double *fy, int *n_ctr)
{
    int s, nc = 0, hit;
    double sx = 0.0, sy = 0.0;
    if (fx) *fx = 0.0;
    if (fy) *fy = 0.0;
    if (n_ctr) *n_ctr = 0;
    for (s = 0; s < sphere_num; ++s) {
        hit = 0;
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        if (fabs(sphere_x[s]) >= AF18_CENTER) continue;
        if (g_top && af11_pen_F(g_top, s, NULL, NULL)) hit = 1;
        if (!hit && g_bot && af11_pen_F(g_bot, s, NULL, NULL)) hit = 1;
        if (!hit) continue;
        nc++;
        sx += sphere_fx[s];
        sy += sphere_fy[s];
    }
    if (fx) *fx = sx;
    if (fy) *fy = sy;
    if (n_ctr) *n_ctr = nc;
}

static void dump_af181_open_hist(void)
{
    const char *chainp, *sharep;
    if (!g_af181 && !g_af182) return;
    chainp = g_af182 ? "/report/af182_chain.csv" : "/report/af181_chain.csv";
    sharep = g_af182 ? "/report/af182_share.csv" : "/report/af181_share.csv";
    g_af181_chain = fopen(out_subpath(chainp), "w");
    if (g_af181_chain)
        fprintf(g_af181_chain,
                "step,load,load_plate,F_virtual,F_dem,F_fem,share,"
                "fem_ux_L,fem_ux_R,fem_absux_eq,center_fx,center_fy,n_center\n");
    g_af181_share = fopen(out_subpath(sharep), "w");
    if (g_af181_share)
        fprintf(g_af181_share,
                "step,load_dem,load_fem,att_F,att_end,att_eq,share,"
                "fem_ux_eq_L,fem_ux_eq_R,fem_absux_eq\n");
}

static void sample_af181_hist(int step, double load, double load_dem, double load_fem)
{
    double att_F, att_end, att_eq, share_af10, max_fn;
    double ux_L, ux_R, fem_eq, share_plate, ctr_fx, ctr_fy;
    int n_end, n_near, n_over, n_ctr;
    if (!g_af181 && !g_af182) return;
    af10_measure(step, load_dem, &att_F, &att_end, &att_eq, &share_af10,
                 &max_fn, &n_end, &n_near, &n_over);
    af14_eq_ux(&ux_L, &ux_R, &fem_eq);
    af181_center_forces(&ctr_fx, &ctr_fy, &n_ctr);
    share_plate = (load > 1.0e-12) ? (load_fem / load) : 0.0;
    if (share_plate > g_af181_peak_share) g_af181_peak_share = share_plate;
    if (load_fem > g_af181_peak_fem) g_af181_peak_fem = load_fem;
    if (fabs(ux_L) > fabs(g_af181_peak_ux_L)) g_af181_peak_ux_L = ux_L;
    if (fabs(ux_R) > fabs(g_af181_peak_ux_R)) g_af181_peak_ux_R = ux_R;
    if (fabs(ctr_fx) > fabs(g_af181_peak_ctr_fx)) g_af181_peak_ctr_fx = ctr_fx;
    if (fabs(ctr_fy) > fabs(g_af181_peak_ctr_fy)) g_af181_peak_ctr_fy = ctr_fy;
    if (g_af181_chain)
        fprintf(g_af181_chain,
                "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%d\n",
                step, load, load, g_af181_last_virt, g_af181_last_dem, g_af181_last_fem,
                share_plate, ux_L, ux_R, fem_eq, ctr_fx, ctr_fy, n_ctr);
    if (g_af181_share)
        fprintf(g_af181_share,
                "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                step, load_dem, load_fem, att_F, att_end, att_eq, share_af10,
                ux_L, ux_R, fem_eq);
}

static void dump_af181_verdict(int step, double load, double load_dem, double load_fem,
                               int broken)
{
    FILE *fv;
    double att_F, att_end, att_eq, share_af10, max_fn;
    double ux_L, ux_R, fem_eq, share_plate, ctr_fx, ctr_fy;
    int n_end, n_near, n_over, n_ctr;
    const char *mech;
    if (!g_af181) return;
    af10_measure(step, load_dem, &att_F, &att_end, &att_eq, &share_af10,
                 &max_fn, &n_end, &n_near, &n_over);
    af14_eq_ux(&ux_L, &ux_R, &fem_eq);
    af181_center_forces(&ctr_fx, &ctr_fy, &n_ctr);
    share_plate = (load > 1.0e-12) ? (load_fem / load) : 0.0;
    if (broken > 0)
        mech = "AF181_H_BROKEN";
    else if (share_plate < AF181_SHARE_REF - 1.0e-12)
        mech = "AF181_H_SHARE_LOW";
    else if (load_fem < 1.0e-12)
        mech = "AF181_H_FEM_DEAD";
    else if (!(ux_L < -1.0e-15 && ux_R > 1.0e-15))
        mech = "AF181_H_MODEI_FAIL";
    else if (fabs(ctr_fy) < 1.0e-6 && n_ctr > 0)
        mech = "AF181_H_CENTER_DEAD";
    else
        mech = "AF181_H_PASS_ELASTIC_SPLIT";
    fv = fopen(out_subpath("/report/af181_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "label,%s\n", g_case_label);
        fprintf(fv, "step,%d\n", step);
        fprintf(fv, "beta,%.8e\n", AF181_BETA);
        fprintf(fv, "load,%.8e\n", load);
        fprintf(fv, "load_dem,%.8e\n", load_dem);
        fprintf(fv, "load_fem,%.8e\n", load_fem);
        fprintf(fv, "F_virtual_last,%.8e\n", g_af181_last_virt);
        fprintf(fv, "F_dem_last,%.8e\n", g_af181_last_dem);
        fprintf(fv, "F_fem_last,%.8e\n", g_af181_last_fem);
        fprintf(fv, "share_plate,%.8e\n", share_plate);
        fprintf(fv, "share_att_over_dem,%.8e\n", share_af10);
        fprintf(fv, "peak_share_plate,%.8e\n", g_af181_peak_share);
        fprintf(fv, "peak_load_fem,%.8e\n", g_af181_peak_fem);
        fprintf(fv, "fem_ux_eq_L,%.8e\n", ux_L);
        fprintf(fv, "fem_ux_eq_R,%.8e\n", ux_R);
        fprintf(fv, "fem_absux_eq,%.8e\n", fem_eq);
        fprintf(fv, "center_fx,%.8e\n", ctr_fx);
        fprintf(fv, "center_fy,%.8e\n", ctr_fy);
        fprintf(fv, "n_center_contact,%d\n", n_ctr);
        fprintf(fv, "broken,%d\n", broken);
        fprintf(fv, "overlap_pairs,%d\n", g_pack_overlap_pairs);
        fprintf(fv, "verdict,%s\n", mech);
        fclose(fv);
    }
    printf("[PhaseAF181] step=%d load=%.3e dem/fem=%.3e/%.3e share=%.3f "
           "uxL/R=%.3e/%.3e ctr_fy=%.3e broken=%d | %s\n",
           step, load, load_dem, load_fem, share_plate, ux_L, ux_R, ctr_fy,
           broken, mech);
}

static void dump_af182_verdict(int step, double load, double load_dem, double load_fem,
                               int broken)
{
    FILE *fv;
    double att_F, att_end, att_eq, share_af10, max_fn;
    double ux_L, ux_R, fem_eq, share_plate, ctr_fx, ctr_fy;
    int n_end, n_near, n_over, n_ctr, mode_i, center_ok;
    const char *mech;
    if (!g_af182) return;
    af10_measure(step, load_dem, &att_F, &att_end, &att_eq, &share_af10,
                 &max_fn, &n_end, &n_near, &n_over);
    af14_eq_ux(&ux_L, &ux_R, &fem_eq);
    af181_center_forces(&ctr_fx, &ctr_fy, &n_ctr);
    share_plate = (load > 1.0e-12) ? (load_fem / load) : 0.0;
    mode_i = (ux_L < -AF182_UX_MIN && ux_R > AF182_UX_MIN);
    center_ok = (n_ctr > 0);
    if (broken > 0)
        mech = "AF182_H_BROKEN";
    else if (!mode_i)
        mech = "AF182_H_MODEI_FAIL";
    else if (!center_ok)
        mech = "AF182_H_CENTER_DEAD";
    else
        mech = "AF182_H_PASS_ELASTIC_FIELD";
    fv = fopen(out_subpath("/report/af182_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "label,%s\n", g_case_label);
        fprintf(fv, "step,%d\n", step);
        fprintf(fv, "beta,%.8e\n", AF181_BETA);
        fprintf(fv, "stop_step,%d\n", AF182_STOP_STEP);
        fprintf(fv, "load,%.8e\n", load);
        fprintf(fv, "load_dem,%.8e\n", load_dem);
        fprintf(fv, "load_fem,%.8e\n", load_fem);
        fprintf(fv, "F_virtual_last,%.8e\n", g_af181_last_virt);
        fprintf(fv, "F_dem_last,%.8e\n", g_af181_last_dem);
        fprintf(fv, "F_fem_last,%.8e\n", g_af181_last_fem);
        fprintf(fv, "share_plate,%.8e\n", share_plate);
        fprintf(fv, "share_att_over_dem,%.8e\n", share_af10);
        fprintf(fv, "peak_share_plate,%.8e\n", g_af181_peak_share);
        fprintf(fv, "peak_load_fem,%.8e\n", g_af181_peak_fem);
        fprintf(fv, "fem_ux_eq_L,%.8e\n", ux_L);
        fprintf(fv, "fem_ux_eq_R,%.8e\n", ux_R);
        fprintf(fv, "fem_absux_eq,%.8e\n", fem_eq);
        fprintf(fv, "center_fx,%.8e\n", ctr_fx);
        fprintf(fv, "center_fy,%.8e\n", ctr_fy);
        fprintf(fv, "n_center_contact,%d\n", n_ctr);
        fprintf(fv, "mode_i,%d\n", mode_i);
        fprintf(fv, "broken,%d\n", broken);
        fprintf(fv, "overlap_pairs,%d\n", g_pack_overlap_pairs);
        fprintf(fv, "note,share_plate_frozen_beta_not_judged\n");
        fprintf(fv, "verdict,%s\n", mech);
        fclose(fv);
    }
    printf("[PhaseAF182] step=%d load=%.3e dem/fem=%.3e/%.3e share=%.3f "
           "uxL/R=%.3e/%.3e n_center=%d broken=%d | %s\n",
           step, load, load_dem, load_fem, share_plate, ux_L, ux_R, n_ctr,
           broken, mech);
}

#define AF14_DY        1.0e-3
#define AF14_FB_REF    169
#define AF14_SHARE_REF 1.15e-3
static FILE *g_af14_share = NULL;
static int g_af14_n_move = 0;
static int g_af14_n_first_att0 = -1;
static int g_af14_first_share_step = -1;
static int g_af14_first_eq_ux_step = -1;

static int apply_af14_attach_bulge(void)
{
    int s, n_move = 0;
    double y_row = 0.0;
    if (!(g_af14 || g_af15 || g_af17 || g_af18 || g_af181 || g_af182))
        return 0;
    for (s = 0; s < sphere_num; ++s) {
        if (fabs(sphere_y[s]) > y_row)
            y_row = fabs(sphere_y[s]);
    }
    for (s = 0; s < sphere_num; ++s) {
        if (!af11_is_attach(s)) continue;
        if (fabs(fabs(sphere_y[s]) - y_row) > 1.0e-6) continue;
        sphere_y[s] += (sphere_y[s] >= 0.0) ? AF14_DY : -AF14_DY;
        n_move++;
    }
    printf("[PhaseAF14] bulge n_move=%d y_row=%.5f dy=%.4e\n",
           n_move, y_row, AF14_DY);
    return n_move;
}

static void af14_eq_ux(double *ux_L, double *ux_R, double *fem_eq)
{
    int n_fem[2][AF8_NB], n_cut[2][AF8_NB], n_att[2][AF8_NB];
    double sum_ux[2][AF8_NB], sum_absux[2][AF8_NB], sum_absfx[2][AF8_NB];
    double sum_cut_ux[2][AF8_NB], sum_cut_absux[2][AF8_NB];
    double sum_att_fx[2][AF8_NB], sum_att_absfx[2][AF8_NB], sum_att_absfy[2][AF8_NB];
    int lr, nf;
    af8_collect(n_fem, n_cut, sum_ux, sum_absux, sum_absfx,
                sum_cut_ux, sum_cut_absux, n_att, sum_att_fx, sum_att_absfx,
                sum_att_absfy);
    *fem_eq = 0.0;
    for (lr = 0; lr < 2; ++lr) {
        nf = n_fem[lr][0];
        if (lr == 0)
            *ux_L = nf ? sum_ux[lr][0] / nf : 0.0;
        else
            *ux_R = nf ? sum_ux[lr][0] / nf : 0.0;
        *fem_eq += nf ? sum_absux[lr][0] / nf : 0.0;
    }
}

static void af14_count_contact(int *n_c, int *n_ca)
{
    int s, which, nc = 0, nca = 0;
    PlateContact *ps[2];
    ps[0] = g_top;
    ps[1] = g_bot;
    for (which = 0; which < 2; ++which) {
        double pen, F;
        if (!ps[which]) continue;
        for (s = 0; s < sphere_num; ++s) {
            if (!af11_pen_F(ps[which], s, &pen, &F)) continue;
            nc++;
            if (af11_is_attach(s)) nca++;
        }
    }
    if (n_c) *n_c = nc;
    if (n_ca) *n_ca = nca;
}

static void dump_af14_open_hist(void)
{
    if (!g_af14)
        return;
    g_af14_share = fopen(out_subpath("/report/af14_share.csv"), "w");
    if (g_af14_share)
        fprintf(g_af14_share,
                "step,load_dem,load_fem,att_F,att_end,att_eq,share,"
                "end_max_fn,end_max_fn_over_Ft,n_end_bond,n_end_near_Ft,"
                "n_end_over_Ft,fem_ux_eq_L,fem_ux_eq_R,fem_absux_eq,"
                "n_first_dem,n_first_dem_attach,n_contact,n_contact_attach\n");
}

static void sample_af14_hist(int step, double load_dem, double load_fem)
{
    double att_F, att_end, att_eq, share, max_fn;
    double ux_L, ux_R, fem_eq, gap_att, gap_fem, gap_dem, xspan;
    int n_end, n_near, n_over, n_first, n_first_att, n_c, n_ca;
    if (!g_af14 || !g_af14_share)
        return;
    af10_measure(step, load_dem, &att_F, &att_end, &att_eq, &share,
                 &max_fn, &n_end, &n_near, &n_over);
    af14_eq_ux(&ux_L, &ux_R, &fem_eq);
    af13_measure(&gap_att, &gap_fem, &gap_dem, &n_first, &n_first_att, &xspan);
    af14_count_contact(&n_c, &n_ca);
    if (step == 0)
        g_af14_n_first_att0 = n_first_att;
    if (g_af14_first_share_step < 0 && share >= AF10_SHARE_NEAR0)
        g_af14_first_share_step = step;
    if (g_af14_first_eq_ux_step < 0 && fem_eq > 1.0e-12)
        g_af14_first_eq_ux_step = step;
    fprintf(g_af14_share,
            "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%d,%d,%d,"
            "%.8e,%.8e,%.8e,%d,%d,%d,%d\n",
            step, load_dem, load_fem, att_F, att_end, att_eq, share,
            max_fn, (FT_BREAK > 0.0) ? max_fn / FT_BREAK : 0.0,
            n_end, n_near, n_over, ux_L, ux_R, fem_eq,
            n_first, n_first_att, n_c, n_ca);
}

static void dump_af14_fb_diag(int step, double load, double load_fem, double load_dem,
                             int fb_bond, double fb_r_over_rd)
{
    FILE *fv;
    double att_F, att_end, att_eq, share, max_fn;
    double ux_L, ux_R, fem_eq, gap_att, gap_fem, gap_dem, xspan;
    int n_end, n_near, n_over, n_first, n_first_att, n_c, n_ca;
    const char *mech;
    if (!g_af14)
        return;
    af10_measure(step, load_dem, &att_F, &att_end, &att_eq, &share,
                 &max_fn, &n_end, &n_near, &n_over);
    af14_eq_ux(&ux_L, &ux_R, &fem_eq);
    af13_measure(&gap_att, &gap_fem, &gap_dem, &n_first, &n_first_att, &xspan);
    af14_count_contact(&n_c, &n_ca);
    if (n_c > 0 && n_ca <= 0)
        mech = "AF14_CONTACT_NOT_ATTACH";
    else if (share < AF10_SHARE_NEAR0 && step > AF14_FB_REF)
        mech = "AF14_STILL_SHARE_NEAR0_BREAK_DELAYED";
    else if (share < AF10_SHARE_NEAR0)
        mech = "AF14_STILL_SHARE_NEAR0";
    else if (share >= AF10_SHARE_LARGE)
        mech = "AF14_SHARE_LARGE";
    else
        mech = "AF14_SHARE_PARTIAL";
    fv = fopen(out_subpath("/report/af14_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "step,%d\n", step);
        fprintf(fv, "load,%.8e\n", load);
        fprintf(fv, "load_dem,%.8e\n", load_dem);
        fprintf(fv, "load_fem,%.8e\n", load_fem);
        fprintf(fv, "fb_bond,%d\n", fb_bond);
        fprintf(fv, "fb_r_over_rd,%.8e\n", fb_r_over_rd);
        fprintf(fv, "dy,%.8e\n", AF14_DY);
        fprintf(fv, "n_move,%d\n", g_af14_n_move);
        fprintf(fv, "n_first_dem_attach_step0,%d\n", g_af14_n_first_att0);
        fprintf(fv, "n_first_dem,%d\n", n_first);
        fprintf(fv, "n_first_dem_attach,%d\n", n_first_att);
        fprintf(fv, "n_contact,%d\n", n_c);
        fprintf(fv, "n_contact_attach,%d\n", n_ca);
        fprintf(fv, "att_F,%.8e\n", att_F);
        fprintf(fv, "att_end,%.8e\n", att_end);
        fprintf(fv, "att_eq,%.8e\n", att_eq);
        fprintf(fv, "share,%.8e\n", share);
        fprintf(fv, "share_end,%.8e\n",
                (load_dem > 1.0e-12) ? att_end / load_dem : 0.0);
        fprintf(fv, "share_af10_ref,%.8e\n", AF14_SHARE_REF);
        fprintf(fv, "fb_step_af10_ref,%d\n", AF14_FB_REF);
        fprintf(fv, "end_max_fn,%.8e\n", max_fn);
        fprintf(fv, "end_max_fn_over_Ft,%.8e\n",
                (FT_BREAK > 0.0) ? max_fn / FT_BREAK : 0.0);
        fprintf(fv, "n_end_bond,%d\n", n_end);
        fprintf(fv, "n_end_near_Ft,%d\n", n_near);
        fprintf(fv, "n_end_over_Ft,%d\n", n_over);
        fprintf(fv, "fem_ux_eq_L,%.8e\n", ux_L);
        fprintf(fv, "fem_ux_eq_R,%.8e\n", ux_R);
        fprintf(fv, "fem_absux_eq,%.8e\n", fem_eq);
        fprintf(fv, "first_share_step,%d\n", g_af14_first_share_step);
        fprintf(fv, "first_eq_ux_step,%d\n", g_af14_first_eq_ux_step);
        fprintf(fv, "share_near0,%.8e\n", AF10_SHARE_NEAR0);
        fprintf(fv, "share_large,%.8e\n", AF10_SHARE_LARGE);
        fprintf(fv, "mechanism_verdict,%s\n", mech);
        fprintf(fv, "M2_judged,NO\n");
        fprintf(fv, "note,attach_first_dynamics_vs_af10_no_M2\n");
        fclose(fv);
    }
    printf("[PhaseAF14] step=%d load_dem/fem=%.3e/%.3e att_F=%.3e share=%.3e "
           "end_fn/Ft=%.3f n_att_c=%d/%d eq ux L/R=%.3e/%.3e | %s\n",
           step, load_dem, load_fem, att_F, share,
           (FT_BREAK > 0.0) ? max_fn / FT_BREAK : 0.0,
           n_ca, n_c, ux_L, ux_R, mech);
}

static FILE *g_af20_hist = NULL;
static int g_af20_first_share_step = -1;
static int g_af20_first_eq_ux_step = -1;
static int g_af20_first_center_step = -1;
static int g_af20_first_fem_step = -1;
static int g_af20_n_center_max = 0;
static int g_af20_n_contact_max = 0;
static int g_af20_n_att_c_max = 0;
static int g_af20_n_first_att_at_c = -1;

static void dump_af20_open_hist(void)
{
    if (!g_af20)
        return;
    g_af20_hist = fopen(out_subpath("/report/af20_share.csv"), "w");
    if (g_af20_hist)
        fprintf(g_af20_hist,
                "step,load_dem,load_fem,att_F,share,n_contact,n_contact_attach,"
                "n_center,center_fx,center_fy,ux_L,ux_R,fem_eq,"
                "n_first_dem,n_first_att\n");
}

static void sample_af20_hist(int step, double load_dem, double load_fem)
{
    double att_F, att_end, att_eq, share, max_fn;
    double ux_L, ux_R, fem_eq, ctr_fx, ctr_fy;
    double gap_att, gap_fem, gap_dem, xspan;
    int n_end, n_near, n_over, n_c, n_ca, n_center, n_first, n_first_att;
    if (!g_af20 || !g_af20_hist)
        return;
    af10_measure(step, load_dem, &att_F, &att_end, &att_eq, &share,
                 &max_fn, &n_end, &n_near, &n_over);
    af14_eq_ux(&ux_L, &ux_R, &fem_eq);
    af14_count_contact(&n_c, &n_ca);
    af181_center_forces(&ctr_fx, &ctr_fy, &n_center);
    af13_measure(&gap_att, &gap_fem, &gap_dem, &n_first, &n_first_att, &xspan);
    if (n_center > g_af20_n_center_max)
        g_af20_n_center_max = n_center;
    if (n_c > g_af20_n_contact_max)
        g_af20_n_contact_max = n_c;
    if (n_ca > g_af20_n_att_c_max)
        g_af20_n_att_c_max = n_ca;
    if (g_af20_first_center_step < 0 && n_center > 0) {
        g_af20_first_center_step = step;
        g_af20_n_first_att_at_c = n_first_att;
    }
    if (g_af20_first_fem_step < 0 && load_fem > AF20_FEM_TH)
        g_af20_first_fem_step = step;
    if (g_af20_first_share_step < 0 && share > AF20_SHARE_NEAR0)
        g_af20_first_share_step = step;
    if (g_af20_first_eq_ux_step < 0 &&
        ((ux_L < -AF20_UX_TH && ux_R > AF20_UX_TH) ||
         (ux_R < -AF20_UX_TH && ux_L > AF20_UX_TH)))
        g_af20_first_eq_ux_step = step;
    fprintf(g_af20_hist,
            "%d,%.8e,%.8e,%.8e,%.8e,%d,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e,%d,%d\n",
            step, load_dem, load_fem, att_F, share, n_c, n_ca, n_center,
            ctr_fx, ctr_fy, ux_L, ux_R, fem_eq, n_first, n_first_att);
}

static void dump_af20_verdict(int step, double load_dem, double load_fem,
                             int fb_bond, int fb_region)
{
    FILE *fv;
    double att_F, att_end, att_eq, share, max_fn;
    double ux_L, ux_R, fem_eq;
    int n_end, n_near, n_over;
    const char *verdict;
    if (!g_af20)
        return;
    af10_measure(step, load_dem, &att_F, &att_end, &att_eq, &share,
                 &max_fn, &n_end, &n_near, &n_over);
    af14_eq_ux(&ux_L, &ux_R, &fem_eq);
    if (g_af20_n_center_max <= 0)
        verdict = "AF20_A_NO_CENTER_CONTACT";
    else if (g_af20_first_fem_step < 0 && load_fem <= AF20_FEM_TH)
        verdict = "AF20_B_CENTER_YES_FEM_STILL_0";
    else if (share <= AF20_SHARE_NEAR0)
        verdict = "AF20_C_FEM_ON_SHARE_STILL_0";
    else
        verdict = "AF20_D_PATH_STARTED";
    fv = fopen(out_subpath("/report/af20_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "s,%.4f\n", AF20_S);
        fprintf(fv, "step,%d\n", step);
        fprintf(fv, "first_break_step,%d\n", step);
        fprintf(fv, "fb_bond,%d\n", fb_bond);
        fprintf(fv, "fb_region,%d\n", fb_region);
        fprintf(fv, "load_dem,%.8e\n", load_dem);
        fprintf(fv, "load_fem,%.8e\n", load_fem);
        fprintf(fv, "att_F,%.8e\n", att_F);
        fprintf(fv, "share,%.8e\n", share);
        fprintf(fv, "n_center_max,%d\n", g_af20_n_center_max);
        fprintf(fv, "n_contact_max,%d\n", g_af20_n_contact_max);
        fprintf(fv, "n_att_c_max,%d\n", g_af20_n_att_c_max);
        fprintf(fv, "n_first_att_at_center,%d\n", g_af20_n_first_att_at_c);
        fprintf(fv, "first_center_step,%d\n", g_af20_first_center_step);
        fprintf(fv, "first_fem_step,%d\n", g_af20_first_fem_step);
        fprintf(fv, "first_share_step,%d\n", g_af20_first_share_step);
        fprintf(fv, "first_eq_ux_step,%d\n", g_af20_first_eq_ux_step);
        fprintf(fv, "fem_ux_eq_L,%.8e\n", ux_L);
        fprintf(fv, "fem_ux_eq_R,%.8e\n", ux_R);
        fprintf(fv, "af10_fb_ref,%d\n", AF14_FB_REF);
        fprintf(fv, "af14_fb_ref,%d\n", 30269);
        fprintf(fv, "verdict,%s\n", verdict);
        fprintf(fv, "M2_judged,NO\n");
        fprintf(fv, "note,arc_first_row_s0.4_no_virtual_split\n");
        fclose(fv);
    }
    printf("[PhaseAF20] step=%d load_dem/fem=%.3e/%.3e share=%.3e "
           "n_c_max=%d n_att_c_max=%d n_center_max=%d "
           "first_c/fem/share=%d/%d/%d fb=%d loc=%d | %s\n",
           step, load_dem, load_fem, share,
           g_af20_n_contact_max, g_af20_n_att_c_max, g_af20_n_center_max,
           g_af20_first_center_step, g_af20_first_fem_step,
           g_af20_first_share_step, step, fb_region, verdict);
}

static void dump_af22_step0(void)
{
    FILE *fv;
    double gap_att, gap_fem, gap_dem, xspan, ymax = 0.0, y_int;
    int n_first, n_first_att, s, n_polar = 0;
    const char *verdict;
    if (!g_af22)
        return;
    y_int = af12_y_int();
    for (s = 0; s < sphere_num; ++s) {
        if (fabs(sphere_y[s]) > ymax)
            ymax = fabs(sphere_y[s]);
        if (fabs(sphere_x[s]) < g_band_half - 1.0e-12 &&
            fabs(sphere_y[s]) > y_int + 1.0e-12)
            n_polar++;
    }
    af13_measure(&gap_att, &gap_fem, &gap_dem, &n_first, &n_first_att, &xspan);
    if (n_polar <= 0)
        verdict = "AF22_A_STILL_NO_POLAR_DEM";
    else if (gap_dem < gap_fem)
        verdict = "AF22_B_POLAR_KEPT_DEM_FIRST";
    else
        verdict = "AF22_C_POLAR_KEPT_FEM_STILL_FIRST";
    fv = fopen(out_subpath("/report/af22_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "y_int,%.8e\n", y_int);
        fprintf(fv, "ymax_dem,%.8e\n", ymax);
        fprintf(fv, "n_polar_band,%d\n", n_polar);
        fprintf(fv, "gap_dem,%.8e\n", gap_dem);
        fprintf(fv, "gap_fem,%.8e\n", gap_fem);
        fprintf(fv, "gap_attach,%.8e\n", gap_att);
        fprintf(fv, "n_first_dem,%d\n", n_first);
        fprintf(fv, "n_first_att,%d\n", n_first_att);
        fprintf(fv, "overlap,%d\n", g_pack_overlap_pairs);
        fprintf(fv, "verdict,%s\n", verdict);
        fprintf(fv, "M2_judged,NO\n");
        fclose(fv);
    }
    printf("[PhaseAF22] ymax=%.5f y_int=%.5f n_polar=%d "
           "gap_dem/fem=%.4e/%.4e n_first=%d n_att=%d | %s\n",
           ymax, y_int, n_polar, gap_dem, gap_fem, n_first, n_first_att,
           verdict);
}

#define AF21_DEG      32
#define AF21_PATH_MAX 16
#define AF21_FN_DROP  0.01
static FILE *g_af21_seeds = NULL;
static FILE *g_af21_paths = NULL;
static int g_af21_dumped_c = 0;
static int g_af21_hop_min = 99;
static int g_af21_hop_max = -1;
static int g_af21_n_seed = 0;
static int g_af21_n_topo = 0;
static int g_af21_drop_hop = -1;
static double g_af21_fn_seed = 0.0;
static double g_af21_fn_c01 = 0.0;

static int af21_in_contact(int s)
{
    double pen, F;
    if (g_top && af11_pen_F(g_top, s, &pen, &F))
        return 1;
    if (g_bot && af11_pen_F(g_bot, s, &pen, &F))
        return 1;
    return 0;
}

static void af21_bond_kin(int b, int from, int to, int step,
                          double *fn, double *fx, double *dun)
{
    double xa, ya, xb, yb, L0, nx, ny, nn, ux_a, uy_a, ux_b, uy_b;
    *fn = af7_bond_fn(b, step);
    xa = g_sx0 ? g_sx0[from] : sphere_x[from];
    ya = g_sy0 ? g_sy0[from] : sphere_y[from];
    xb = g_sx0 ? g_sx0[to] : sphere_x[to];
    yb = g_sy0 ? g_sy0[to] : sphere_y[to];
    L0 = bond_L0[b];
    (void)L0;
    nx = xb - xa;
    ny = yb - ya;
    nn = sqrt(nx * nx + ny * ny);
    if (nn > 1.0e-18) {
        nx /= nn;
        ny /= nn;
    }
    *fx = (*fn) * nx;
    ux_a = sphere_x[from] - xa;
    uy_a = sphere_y[from] - ya;
    ux_b = sphere_x[to] - xb;
    uy_b = sphere_y[to] - yb;
    *dun = (ux_b - ux_a) * nx + (uy_b - uy_a) * ny;
}

static void dump_af21_open_hist(void)
{
    if (!g_af21)
        return;
    g_af21_seeds = fopen(out_subpath("/report/af21_seeds.csv"), "w");
    if (g_af21_seeds)
        fprintf(g_af21_seeds,
                "step,sphere,x,y,hop,n_path,reach_attach,fn_first,fn_c01\n");
    g_af21_paths = fopen(out_subpath("/report/af21_paths.csv"), "w");
    if (g_af21_paths)
        fprintf(g_af21_paths,
                "step,seed,edge,from,to,hop_from,hop_to,bond,fn,Fx,du_n,ten\n");
}

static void dump_af21_chain(int step)
{
    int *deg, *nb, *eb;
    int s, b;
    if (!g_af21 || !g_hop)
        return;
    deg = (int *)calloc((size_t)sphere_num, sizeof(int));
    nb = (int *)malloc(sizeof(int) * (size_t)sphere_num * AF21_DEG);
    eb = (int *)malloc(sizeof(int) * (size_t)sphere_num * AF21_DEG);
    if (!deg || !nb || !eb) {
        free(deg); free(nb); free(eb);
        return;
    }
    for (b = 0; b < bond_num; ++b) {
        int a, c, da, dc;
        if (bond_active[b] != BOND_ACTIVE && bond_break_step[b] != step)
            continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num)
            continue;
        da = deg[a];
        dc = deg[c];
        if (da < AF21_DEG) {
            nb[a * AF21_DEG + da] = c;
            eb[a * AF21_DEG + da] = b;
            deg[a] = da + 1;
        }
        if (dc < AF21_DEG) {
            nb[c * AF21_DEG + dc] = a;
            eb[c * AF21_DEG + dc] = b;
            deg[c] = dc + 1;
        }
    }
    g_af21_n_seed = 0;
    g_af21_n_topo = 0;
    g_af21_hop_min = 99;
    g_af21_hop_max = -1;
    g_af21_drop_hop = -1;
    g_af21_fn_seed = 0.0;
    g_af21_fn_c01 = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        int hop, cur, n_path, reach, e;
        double fn0 = 0.0, fnc = 0.0;
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        if (fabs(sphere_x[s]) >= AF18_CENTER) continue;
        if (!af21_in_contact(s)) continue;
        hop = g_hop[s];
        g_af21_n_seed++;
        if (hop >= 0 && hop < g_af21_hop_min) g_af21_hop_min = hop;
        if (hop > g_af21_hop_max) g_af21_hop_max = hop;
        cur = s;
        n_path = 0;
        reach = (hop == 0) ? 1 : 0;
        for (e = 0; e < AF21_PATH_MAX && hop > 0; ++e) {
            int k, best_v = -1, best_b = -1, hnext = hop - 1;
            double best_abs = -1.0, fn, fx, dun;
            for (k = 0; k < deg[cur]; ++k) {
                int v = nb[cur * AF21_DEG + k];
                int bb = eb[cur * AF21_DEG + k];
                double afn;
                if (g_hop[v] != hnext) continue;
                afn = fabs(af7_bond_fn(bb, step));
                if (afn > best_abs) {
                    best_abs = afn;
                    best_v = v;
                    best_b = bb;
                }
            }
            if (best_v < 0)
                break;
            af21_bond_kin(best_b, cur, best_v, step, &fn, &fx, &dun);
            if (n_path == 0) fn0 = fn;
            if (hnext == 0) {
                fnc = fn;
                reach = 1;
            }
            if (g_af21_paths)
                fprintf(g_af21_paths,
                        "%d,%d,%d,%d,%d,%d,%d,%d,%.8e,%.8e,%.8e,%d\n",
                        step, s, n_path, cur, best_v, hop, hnext, best_b,
                        fn, fx, dun, (fn > 0.0) ? 1 : 0);
            if (g_af21_drop_hop < 0 && n_path > 0 &&
                fabs(fn0) > 1.0e-8 &&
                fabs(fn) < AF21_FN_DROP * fabs(fn0))
                g_af21_drop_hop = hop;
            cur = best_v;
            hop = hnext;
            n_path++;
        }
        if (reach) g_af21_n_topo++;
        if (fabs(fn0) > fabs(g_af21_fn_seed)) g_af21_fn_seed = fn0;
        if (fabs(fnc) > fabs(g_af21_fn_c01)) g_af21_fn_c01 = fnc;
        if (g_af21_seeds)
            fprintf(g_af21_seeds, "%d,%d,%.8e,%.8e,%d,%d,%d,%.8e,%.8e\n",
                    step, s, sphere_x[s], sphere_y[s], g_hop[s],
                    n_path, reach, fn0, fnc);
    }
    if (g_af21_n_seed == 0) {
        g_af21_hop_min = -1;
        g_af21_hop_max = -1;
    }
    free(deg); free(nb); free(eb);
}

static void dump_af21_verdict(int step, double load_dem, double load_fem)
{
    FILE *fv;
    const char *verdict;
    double share, att_F, att_end, att_eq, max_fn;
    int n_end, n_near, n_over;
    if (!g_af21)
        return;
    af10_measure(step, load_dem, &att_F, &att_end, &att_eq, &share,
                 &max_fn, &n_end, &n_near, &n_over);
    if (g_af21_n_seed <= 0)
        verdict = "AF21_A_NO_CENTER_CONTACT";
    else if (g_af21_hop_min < 0)
        verdict = "AF21_B_NO_TOPO_PATH";
    else if (g_af21_hop_min >= 4)
        verdict = "AF21_C_DEEP_HOP";
    else if (fabs(g_af21_fn_seed) > 1.0 &&
             fabs(g_af21_fn_c01) < AF21_FN_DROP * fabs(g_af21_fn_seed))
        verdict = "AF21_D_PATH_YES_FORCE_DEAD";
    else if (fabs(g_af21_fn_seed) > 1.0 &&
             fabs(g_af21_fn_c01) >= AF21_FN_DROP * fabs(g_af21_fn_seed))
        verdict = "AF21_E_FORCE_REACHES_ATTACH";
    else
        verdict = "AF21_F_SHALLOW_OR_WEAK";
    fv = fopen(out_subpath("/report/af21_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "step,%d\n", step);
        fprintf(fv, "n_seed,%d\n", g_af21_n_seed);
        fprintf(fv, "n_topo_reach,%d\n", g_af21_n_topo);
        fprintf(fv, "hop_min,%d\n", g_af21_hop_min);
        fprintf(fv, "hop_max,%d\n", g_af21_hop_max);
        fprintf(fv, "drop_hop,%d\n", g_af21_drop_hop);
        fprintf(fv, "fn_seed,%.8e\n", g_af21_fn_seed);
        fprintf(fv, "fn_c01,%.8e\n", g_af21_fn_c01);
        fprintf(fv, "load_dem,%.8e\n", load_dem);
        fprintf(fv, "load_fem,%.8e\n", load_fem);
        fprintf(fv, "share,%.8e\n", share);
        fprintf(fv, "verdict,%s\n", verdict);
        fprintf(fv, "M2_judged,NO\n");
        fclose(fv);
    }
    printf("[PhaseAF21] step=%d n_seed=%d hop=%d..%d topo=%d drop=%d "
           "fn_seed/c01=%.3e/%.3e load_fem=%.3e share=%.3e | %s\n",
           step, g_af21_n_seed, g_af21_hop_min, g_af21_hop_max,
           g_af21_n_topo, g_af21_drop_hop,
           g_af21_fn_seed, g_af21_fn_c01, load_fem, share, verdict);
}

#define AF15_COUPLE_NEAR0 0.01
#define AF15_C2_NEAR0     0.05
#define AF15_UX_TH        1.0e-12
static FILE *g_af15_chain = NULL;
static FILE *g_af15_attach = NULL;
static int g_af15_n_move = 0;
static const char *g_af15_attach_hdr =
    "step,attach,sphere,x0,y0,hop,side,ybin,in_contact,Fplate,"
    "fax,fay,c2x,c2y,Ftot_x,Ftot_y,abs_Ftot,Ffem_x,Ffem_y,"
    "bx,by,n0,n1,n2,w0,w1,w2,ux0,uy0,ux1,uy1,ux2,uy2,recv_absux\n";

static double af15_plate_F(int s, int *hit)
{
    double pen, Ft = 0.0, Fb = 0.0, F = 0.0;
    int ht, hb;
    ht = af11_pen_F(g_top, s, &pen, &Ft);
    hb = af11_pen_F(g_bot, s, &pen, &Fb);
    if (hit) *hit = (ht || hb);
    if (ht) F += (Ft >= 0.0) ? Ft : -Ft;
    if (hb) F += (Fb >= 0.0) ? Fb : -Fb;
    return F;
}

static void af15_write_attach_row(FILE *fp, int step, int a,
                                 double *sum_plate, double *sum_fax,
                                 double *sum_c2, double *sum_couple,
                                 double *sum_recv_ux, int *n_eq, int *n_end,
                                 int *n_L, int *n_R, int *n_hit,
                                 double *couple_eq, double *couple_end)
{
    int s, hit = 0, hop, ybin, n0, n1, n2;
    double x0, y0, Fplate, fax, fay, c2x, c2y, ftx, fty, absF;
    double ux0, uy0, ux1, uy1, ux2, uy2, recv;
    if (!pc_attach_valid[a])
        return;
    s = pc_attach_sphere_id[a];
    if (s < 0 || s >= sphere_num)
        return;
    x0 = g_sx0 ? g_sx0[s] : sphere_x[s];
    y0 = g_sy0 ? g_sy0[s] : sphere_y[s];
    hop = (g_hop && s < sphere_num) ? g_hop[s] : -1;
    ybin = af8_ybin(y0);
    Fplate = af15_plate_F(s, &hit);
    fax = pc_attach_fax[a];
    fay = pc_attach_fay[a];
    c2x = pc_force_channel_last_fx(s);
    c2y = pc_force_channel_last_fy(s);
    ftx = fax + c2x;
    fty = fay + c2y;
    absF = sqrt(ftx * ftx + fty * fty);
    n0 = pc_attach_n0[a];
    n1 = pc_attach_n1[a];
    n2 = pc_attach_n2[a];
    ux0 = (g_x0 && n0 >= 0 && n0 < node_num) ? (node_x[n0] - g_x0[n0]) : 0.0;
    uy0 = (g_y0 && n0 >= 0 && n0 < node_num) ? (node_y[n0] - g_y0[n0]) : 0.0;
    ux1 = (g_x0 && n1 >= 0 && n1 < node_num) ? (node_x[n1] - g_x0[n1]) : 0.0;
    uy1 = (g_y0 && n1 >= 0 && n1 < node_num) ? (node_y[n1] - g_y0[n1]) : 0.0;
    ux2 = (g_x0 && n2 >= 0 && n2 < node_num) ? (node_x[n2] - g_x0[n2]) : 0.0;
    uy2 = (g_y0 && n2 >= 0 && n2 < node_num) ? (node_y[n2] - g_y0[n2]) : 0.0;
    recv = (fabs(ux0) + fabs(ux1) + fabs(ux2)) / 3.0;
    if (fp)
        fprintf(fp,
                "%d,%d,%d,%.8e,%.8e,%d,%s,%d,%d,%.8e,"
                "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                "%.8e,%.8e,%d,%d,%d,%.8e,%.8e,%.8e,"
                "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                step, a, s, x0, y0, hop, (x0 < 0.0) ? "L" : "R", ybin, hit,
                Fplate, fax, fay, c2x, c2y, ftx, fty, absF, -ftx, -fty,
                pc_attach_bx[a], pc_attach_by[a], n0, n1, n2,
                pc_attach_w0[a], pc_attach_w1[a], pc_attach_w2[a],
                ux0, uy0, ux1, uy1, ux2, uy2, recv);
    if (sum_plate) *sum_plate += Fplate;
    if (sum_fax) *sum_fax += (fax >= 0.0) ? fax : -fax;
    if (sum_c2) *sum_c2 += (c2x >= 0.0) ? c2x : -c2x;
    if (sum_couple) *sum_couple += absF;
    if (sum_recv_ux) *sum_recv_ux += recv;
    if (n_eq && ybin == 0) (*n_eq)++;
    if (n_end && ybin == AF8_NB - 1) (*n_end)++;
    if (n_L && x0 < 0.0) (*n_L)++;
    if (n_R && x0 > 0.0) (*n_R)++;
    if (n_hit && hit) (*n_hit)++;
    if (couple_eq && ybin == 0) *couple_eq += absF;
    if (couple_end && ybin == AF8_NB - 1) *couple_end += absF;
}

static void dump_af3_attach_ledger(int step)
{
    FILE *fp, *fs;
    int a, n_eq = 0, n_end = 0, n_L = 0, n_R = 0, n_hit = 0, n_ok = 0;
    double sum_plate = 0, sum_fax = 0, sum_c2 = 0, sum_couple = 0;
    double sum_recv = 0, couple_eq = 0, couple_end = 0;
    if (!g_af3)
        return;
    fp = fopen(out_subpath("/report/af3_attach_ledger.csv"), "w");
    if (fp)
        fprintf(fp, "%s", g_af15_attach_hdr);
    for (a = 0; a < pc_attach_num; ++a) {
        if (!pc_attach_valid[a]) continue;
        n_ok++;
        af15_write_attach_row(fp, step, a, &sum_plate, &sum_fax, &sum_c2,
                              &sum_couple, &sum_recv, &n_eq, &n_end, &n_L,
                              &n_R, &n_hit, &couple_eq, &couple_end);
    }
    if (fp) fclose(fp);
    fs = fopen(out_subpath("/report/af3_attach_summary.csv"), "w");
    if (fs) {
        fprintf(fs, "metric,value\n");
        fprintf(fs, "step,%d\n", step);
        fprintf(fs, "n_attach,%d\n", n_ok);
        fprintf(fs, "n_att_eq,%d\n", n_eq);
        fprintf(fs, "n_att_end,%d\n", n_end);
        fprintf(fs, "n_att_L,%d\n", n_L);
        fprintf(fs, "n_att_R,%d\n", n_R);
        fprintf(fs, "n_contact_attach,%d\n", n_hit);
        fprintf(fs, "sum_abs_Fplate,%.8e\n", sum_plate);
        fprintf(fs, "sum_abs_fax,%.8e\n", sum_fax);
        fprintf(fs, "sum_abs_c2x,%.8e\n", sum_c2);
        fprintf(fs, "sum_abs_Fcouple,%.8e\n", sum_couple);
        fprintf(fs, "sum_abs_Fcouple_eq,%.8e\n", couple_eq);
        fprintf(fs, "sum_abs_Fcouple_end,%.8e\n", couple_end);
        fprintf(fs, "mean_recv_absux,%.8e\n", n_ok ? sum_recv / n_ok : 0.0);
        fclose(fs);
    }
    printf("[PhaseAF3] attach ledger n=%d eq/end=%d/%d L/R=%d/%d "
           "couple=%.3e eq/endF=%.3e/%.3e c2=%.3e recv_ux=%.3e\n",
           n_ok, n_eq, n_end, n_L, n_R, sum_couple, couple_eq, couple_end,
           sum_c2, n_ok ? sum_recv / n_ok : 0.0);
}

static void dump_af15_open_hist(void)
{
    if (!g_af15)
        return;
    g_af15_chain = fopen(out_subpath("/report/af15_chain.csv"), "w");
    if (g_af15_chain)
        fprintf(g_af15_chain,
                "step,load_dem,n_contact,n_contact_attach,n_attach,"
                "n_att_eq,n_att_end,n_att_L,n_att_R,"
                "sum_abs_Fplate,sum_abs_fax,sum_abs_c2x,sum_abs_Fcouple,"
                "sum_abs_Ffem,couple_over_plate,c2_over_couple,"
                "sum_abs_Fcouple_eq,sum_abs_Fcouple_end,mean_recv_absux,"
                "fem_ux_eq_L,fem_ux_eq_R,fem_absux_eq\n");
    g_af15_attach = fopen(out_subpath("/report/af15_attach.csv"), "w");
    if (g_af15_attach)
        fprintf(g_af15_attach, "%s", g_af15_attach_hdr);
}

static void sample_af15_hist(int step, double load_dem)
{
    int a, n_ok = 0, n_eq = 0, n_end = 0, n_L = 0, n_R = 0, n_hit = 0, n_c, n_ca;
    int write_rows;
    double sum_plate = 0, sum_fax = 0, sum_c2 = 0, sum_couple = 0;
    double sum_recv = 0, couple_eq = 0, couple_end = 0;
    double ux_L, ux_R, fem_eq;
    if (!g_af15 || !g_af15_chain)
        return;
    af14_count_contact(&n_c, &n_ca);
    if (step != 0 && n_c <= 0)
        return;
    write_rows = (n_c > 0);
    for (a = 0; a < pc_attach_num; ++a) {
        if (!pc_attach_valid[a]) continue;
        n_ok++;
        af15_write_attach_row(write_rows ? g_af15_attach : NULL, step, a,
                              &sum_plate, &sum_fax, &sum_c2, &sum_couple,
                              &sum_recv, &n_eq, &n_end, &n_L, &n_R, &n_hit,
                              &couple_eq, &couple_end);
    }
    af14_eq_ux(&ux_L, &ux_R, &fem_eq);
    if (step == 0 || n_c > 0)
        fprintf(g_af15_chain,
                "%d,%.8e,%d,%d,%d,%d,%d,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e,"
                "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                step, load_dem, n_c, n_ca, n_ok, n_eq, n_end, n_L, n_R,
                sum_plate, sum_fax, sum_c2, sum_couple, sum_couple,
                (sum_plate > 1.0e-12) ? sum_couple / sum_plate : 0.0,
                (sum_couple > 1.0e-12) ? sum_c2 / sum_couple : 0.0,
                couple_eq, couple_end,
                n_ok ? sum_recv / n_ok : 0.0,
                ux_L, ux_R, fem_eq);
}

static void dump_af15_fb_diag(int step, double load_dem, int fb_bond,
                             double fb_r_over_rd)
{
    FILE *fv;
    int a, n_ok = 0, n_eq = 0, n_end = 0, n_L = 0, n_R = 0, n_hit = 0, n_c, n_ca;
    double sum_plate = 0, sum_fax = 0, sum_c2 = 0, sum_couple = 0;
    double sum_recv = 0, couple_eq = 0, couple_end = 0;
    double ux_L, ux_R, fem_eq, r_cp, r_c2;
    const char *mech;
    if (!g_af15)
        return;
    af14_count_contact(&n_c, &n_ca);
    for (a = 0; a < pc_attach_num; ++a) {
        if (!pc_attach_valid[a]) continue;
        n_ok++;
        af15_write_attach_row(NULL, step, a, &sum_plate, &sum_fax, &sum_c2,
                              &sum_couple, &sum_recv, &n_eq, &n_end, &n_L,
                              &n_R, &n_hit, &couple_eq, &couple_end);
    }
    af14_eq_ux(&ux_L, &ux_R, &fem_eq);
    r_cp = (sum_plate > 1.0e-12) ? sum_couple / sum_plate : 0.0;
    r_c2 = (sum_couple > 1.0e-12) ? sum_c2 / sum_couple : 0.0;
    if (sum_plate > 1.0 && r_cp < AF15_COUPLE_NEAR0)
        mech = "AF15_A_ATTACH_FORCE_COUPLE_NEAR0";
    else if (sum_couple > 1.0 && r_c2 < AF15_C2_NEAR0 &&
             (n_ok ? sum_recv / n_ok : 0.0) < AF15_UX_TH)
        mech = "AF15_A_C2_FEM_RECV_NEAR0";
    else if (sum_couple > 1.0 && fem_eq < AF15_UX_TH)
        mech = "AF15_B_COUPLE_ON_FEM_EQ_DEAD";
    else
        mech = "AF15_PARTIAL";
    fv = fopen(out_subpath("/report/af15_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "step,%d\n", step);
        fprintf(fv, "load_dem,%.8e\n", load_dem);
        fprintf(fv, "fb_bond,%d\n", fb_bond);
        fprintf(fv, "fb_r_over_rd,%.8e\n", fb_r_over_rd);
        fprintf(fv, "n_move,%d\n", g_af15_n_move);
        fprintf(fv, "n_attach,%d\n", n_ok);
        fprintf(fv, "n_att_eq,%d\n", n_eq);
        fprintf(fv, "n_att_end,%d\n", n_end);
        fprintf(fv, "n_att_L,%d\n", n_L);
        fprintf(fv, "n_att_R,%d\n", n_R);
        fprintf(fv, "n_contact,%d\n", n_c);
        fprintf(fv, "n_contact_attach,%d\n", n_ca);
        fprintf(fv, "sum_abs_Fplate,%.8e\n", sum_plate);
        fprintf(fv, "sum_abs_fax,%.8e\n", sum_fax);
        fprintf(fv, "sum_abs_c2x,%.8e\n", sum_c2);
        fprintf(fv, "sum_abs_Fcouple,%.8e\n", sum_couple);
        fprintf(fv, "sum_abs_Ffem_recon,%.8e\n", sum_couple);
        fprintf(fv, "couple_over_plate,%.8e\n", r_cp);
        fprintf(fv, "c2_over_couple,%.8e\n", r_c2);
        fprintf(fv, "sum_abs_Fcouple_eq,%.8e\n", couple_eq);
        fprintf(fv, "sum_abs_Fcouple_end,%.8e\n", couple_end);
        fprintf(fv, "mean_recv_absux,%.8e\n", n_ok ? sum_recv / n_ok : 0.0);
        fprintf(fv, "fem_ux_eq_L,%.8e\n", ux_L);
        fprintf(fv, "fem_ux_eq_R,%.8e\n", ux_R);
        fprintf(fv, "fem_absux_eq,%.8e\n", fem_eq);
        fprintf(fv, "load_fem_not_used,1\n");
        fprintf(fv, "mechanism_verdict,%s\n", mech);
        fprintf(fv, "M2_judged,NO\n");
        fprintf(fv, "note,attach_to_fem_force_path_vs_af3_no_L2\n");
        fclose(fv);
    }
    printf("[PhaseAF15] step=%d plate=%.3e couple=%.3e fax/c2=%.3e/%.3e "
           "ratio_cp=%.3f ratio_c2=%.3f n_eq/end=%d/%d n_hit=%d "
           "recv_ux=%.3e eq_ux=%.3e | %s\n",
           step, sum_plate, sum_couple, sum_fax, sum_c2, r_cp, r_c2,
           n_eq, n_end, n_hit, n_ok ? sum_recv / n_ok : 0.0, fem_eq, mech);
}

static void dump_ar8_fb_diag(int step, double load, int fb_bond, double fb_r_over_rd)
{
    FILE *fn, *fw, *fc12, *fch, *fv;
    double *fx_c01, *fy_c01, *fx_w1h, *fy_w1h, *fx_w1v, *fy_w1v;
    double *fx_w1o, *fy_w1o, *fx_c12h, *fy_c12h, *fx_c12v, *fy_c12v;
    double *fx_c12o, *fy_c12o, *fx_oth, *fy_oth, *fx_bond;
    int i, b;
    double ux1 = 0, ux2 = 0, uxc = 0, n1 = 0, n2 = 0, nc = 0;
    double abs_c01 = 0, abs_w1h = 0, abs_w1v = 0, abs_w1o = 0;
    double abs_c12h = 0, abs_c12v = 0, abs_c12o = 0;
    double sum_fn_w1h = 0, sum_fn_c12h = 0, sum_fn_c12v = 0, sum_fn_c12o = 0;
    double sum_adun_w1h = 0, sum_adun_c12h = 0, sum_adun_c12v = 0;
    int n_w1h = 0, n_w1v = 0, n_w1o = 0;
    int n_c12h = 0, n_c12v = 0, n_c12o = 0;
    int n_w1h_ten = 0, n_w1h_comp = 0, n_w1h_lr = 0, n_w1h_same = 0;
    int n_c12h_in = 0, n_c12h_lat = 0, n_c12h_ten = 0, n_c12h_comp = 0;
    int n_h1 = 0, l1 = 0, l2 = 0;
    const double ar7_w1h = 8.58518026e+02;
    const double ar7_eta12 = 1.53437533e-02;
    const double ar7_ux1 = 3.32396901e-09;
    const char *q1, *q2, *q3, *q4, *mech, *dom;
    double eta12 = 0.0, best = -1.0;

    if (!g_ar8 || !g_sx0 || !g_hop)
        return;

    fx_c01 = (double *)calloc((size_t)sphere_num, sizeof(double));
    fy_c01 = (double *)calloc((size_t)sphere_num, sizeof(double));
    fx_w1h = (double *)calloc((size_t)sphere_num, sizeof(double));
    fy_w1h = (double *)calloc((size_t)sphere_num, sizeof(double));
    fx_w1v = (double *)calloc((size_t)sphere_num, sizeof(double));
    fy_w1v = (double *)calloc((size_t)sphere_num, sizeof(double));
    fx_w1o = (double *)calloc((size_t)sphere_num, sizeof(double));
    fy_w1o = (double *)calloc((size_t)sphere_num, sizeof(double));
    fx_c12h = (double *)calloc((size_t)sphere_num, sizeof(double));
    fy_c12h = (double *)calloc((size_t)sphere_num, sizeof(double));
    fx_c12v = (double *)calloc((size_t)sphere_num, sizeof(double));
    fy_c12v = (double *)calloc((size_t)sphere_num, sizeof(double));
    fx_c12o = (double *)calloc((size_t)sphere_num, sizeof(double));
    fy_c12o = (double *)calloc((size_t)sphere_num, sizeof(double));
    fx_oth = (double *)calloc((size_t)sphere_num, sizeof(double));
    fy_oth = (double *)calloc((size_t)sphere_num, sizeof(double));
    fx_bond = (double *)calloc((size_t)sphere_num, sizeof(double));
    if (!fx_c01 || !fy_c01 || !fx_w1h || !fy_w1h || !fx_w1v || !fy_w1v ||
        !fx_w1o || !fy_w1o || !fx_c12h || !fy_c12h || !fx_c12v || !fy_c12v ||
        !fx_c12o || !fy_c12o || !fx_oth || !fy_oth || !fx_bond) {
        free(fx_c01); free(fy_c01); free(fx_w1h); free(fy_w1h);
        free(fx_w1v); free(fy_w1v); free(fx_w1o); free(fy_w1o);
        free(fx_c12h); free(fy_c12h); free(fx_c12v); free(fy_c12v);
        free(fx_c12o); free(fy_c12o); free(fx_oth); free(fy_oth); free(fx_bond);
        return;
    }

    fw = fopen(out_subpath("/report/ar8_w1h_bonds.csv"), "w");
    if (fw)
        fprintf(fw, "bond,a,c,xa,xc,ya,yc,lr_span,same_row,fn,du_n,fx_a,ten\n");
    fc12 = fopen(out_subpath("/report/ar8_c12_bonds.csv"), "w");
    if (fc12)
        fprintf(fc12,
                "bond,a,c,ha,hc,class,inward,lateral,fn,du_n,fx_h1,fy_h1,ang\n");

    for (b = 0; b < bond_num; ++b) {
        int a, c, ha, hc, hmin, hmax, cls, h1, h2;
        double dx, dy, dz, L, nx, ny, fn, fxa, fxc, fya, fyc;
        double dx0, dy0, L0, nx0, ny0, dun, ang;
        double *bx, *by;
        if (bond_active[b] != BOND_ACTIVE && bond_break_step[b] != step)
            continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
        ha = g_hop[a];
        hc = g_hop[c];
        if (ha < 0 || hc < 0) continue;
        if (ha != 1 && hc != 1) continue;
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        if (L < 1e-30) continue;
        nx = dx / L;
        ny = dy / L;
        fn = bond_fn[b];
        fxa = -fn * nx;
        fxc = fn * nx;
        fya = -fn * ny;
        fyc = fn * ny;
        hmin = (ha < hc) ? ha : hc;
        hmax = (ha > hc) ? ha : hc;
        cls = at_edge_class_xy(g_sx0[a], g_sy0[a], g_sx0[c], g_sy0[c], &ang);
        dx0 = g_sx0[c] - g_sx0[a];
        dy0 = g_sy0[c] - g_sy0[a];
        L0 = sqrt(dx0 * dx0 + dy0 * dy0);
        nx0 = (L0 > 1e-30) ? dx0 / L0 : 0.0;
        ny0 = (L0 > 1e-30) ? dy0 / L0 : 0.0;
        dun = ((sphere_x[c] - g_sx0[c]) - (sphere_x[a] - g_sx0[a])) * nx0 +
              ((sphere_y[c] - g_sy0[c]) - (sphere_y[a] - g_sy0[a])) * ny0;

        bx = fx_oth;
        by = fy_oth;
        if (hmin == 0 && hmax == 1) {
            bx = fx_c01;
            by = fy_c01;
        } else if (hmin == 1 && hmax == 1) {
            if (cls == 0) {
                int lr, same;
                bx = fx_w1h;
                by = fy_w1h;
                n_w1h++;
                sum_fn_w1h += fn;
                sum_adun_w1h += fabs(dun);
                if (fn > 0.0) n_w1h_ten++;
                else if (fn < 0.0) n_w1h_comp++;
                lr = (g_sx0[a] * g_sx0[c] < 0.0) ? 1 : 0;
                same = (fabs(dy0) < 0.25 * g_pack_sp) ? 1 : 0;
                if (lr) n_w1h_lr++;
                else n_w1h_same++;
                if (fw)
                    fprintf(fw, "%d,%d,%d,%.8e,%.8e,%.8e,%.8e,%d,%d,%.8e,%.8e,%.8e,%d\n",
                            b, a, c, g_sx0[a], g_sx0[c], g_sy0[a], g_sy0[c],
                            lr, same, fn, dun, fxa, (fn > 0.0) ? 1 : 0);
            } else if (cls == 1) {
                bx = fx_w1v;
                by = fy_w1v;
                n_w1v++;
            } else {
                bx = fx_w1o;
                by = fy_w1o;
                n_w1o++;
            }
        } else if (hmin == 1 && hmax == 2) {
            int inward, lat;
            double fxh1, fyh1;
            h1 = (ha == 1) ? a : c;
            h2 = (ha == 2) ? a : c;
            inward = (fabs(g_sy0[h2]) + 1e-30 < fabs(g_sy0[h1])) ? 1 : 0;
            lat = (fabs(g_sy0[h2] - g_sy0[h1]) < 0.25 * g_pack_sp) ? 1 : 0;
            fxh1 = (ha == 1) ? fxa : fxc;
            fyh1 = (ha == 1) ? fya : fyc;
            if (cls == 0) {
                bx = fx_c12h;
                by = fy_c12h;
                n_c12h++;
                sum_fn_c12h += fn;
                sum_adun_c12h += fabs(dun);
                if (inward) n_c12h_in++;
                if (lat) n_c12h_lat++;
                if (fn > 0.0) n_c12h_ten++;
                else if (fn < 0.0) n_c12h_comp++;
            } else if (cls == 1) {
                bx = fx_c12v;
                by = fy_c12v;
                n_c12v++;
                sum_fn_c12v += fn;
                sum_adun_c12v += fabs(dun);
            } else {
                bx = fx_c12o;
                by = fy_c12o;
                n_c12o++;
                sum_fn_c12o += fn;
            }
            if (fc12)
                fprintf(fc12,
                        "%d,%d,%d,%d,%d,%s,%d,%d,%.8e,%.8e,%.8e,%.8e,%.4f\n",
                        b, a, c, ha, hc,
                        (cls == 0) ? "H" : ((cls == 1) ? "V" : "O"),
                        inward, lat, fn, dun, fxh1, fyh1, ang);
        }
        if (ha == 1) {
            bx[a] += fxa;
            by[a] += fya;
            fx_bond[a] += fxa;
        }
        if (hc == 1) {
            bx[c] += fxc;
            by[c] += fyc;
            fx_bond[c] += fxc;
        }
    }
    if (fw) fclose(fw);
    if (fc12) fclose(fc12);

    fn = fopen(out_subpath("/report/ar8_hop1_fbd_nodes.csv"), "w");
    if (fn)
        fprintf(fn,
                "id,x0,y0,ux_out,fx_c01,fx_w1h,fx_w1v,fx_w1o,"
                "fx_c12h,fx_c12v,fx_c12o,fx_oth,fx_sphere,fx_resid,"
                "fy_w1v,fy_w1o,fy_c12h\n");
    for (i = 0; i < sphere_num; ++i) {
        double sx, ux, resid;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        if (g_hop[i] < 0) continue;
        sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
        if (fabs(g_sx0[i]) < 1e-15) sx = 1.0;
        ux = (sphere_x[i] - g_sx0[i]) * sx;
        if (g_hop[i] == 1) {
            n_h1++;
            ux1 += ux;
            n1 += 1.0;
            resid = sphere_fx[i] - fx_bond[i];
            abs_c01 += fabs(fx_c01[i]);
            abs_w1h += fabs(fx_w1h[i]);
            abs_w1v += fabs(fx_w1v[i]);
            abs_w1o += fabs(fx_w1o[i]);
            abs_c12h += fabs(fx_c12h[i]);
            abs_c12v += fabs(fx_c12v[i]);
            abs_c12o += fabs(fx_c12o[i]);
            if (fn)
                fprintf(fn,
                        "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                        "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                        "%.8e,%.8e,%.8e\n",
                        i, g_sx0[i], g_sy0[i], ux,
                        fx_c01[i], fx_w1h[i], fx_w1v[i], fx_w1o[i],
                        fx_c12h[i], fx_c12v[i], fx_c12o[i], fx_oth[i],
                        sphere_fx[i], resid,
                        fy_w1v[i], fy_w1o[i], fy_c12h[i]);
        } else if (g_hop[i] == 2) {
            ux2 += ux;
            n2 += 1.0;
        }
        {
            double r0 = sqrt(g_sx0[i] * g_sx0[i] + g_sy0[i] * g_sy0[i]);
            if (r0 < 0.015 && fabs(g_sx0[i]) < 0.0075) {
                uxc += ux;
                nc += 1.0;
            }
        }
    }
    if (fn) fclose(fn);
    if (n1 > 0) ux1 /= n1;
    if (n2 > 0) ux2 /= n2;
    if (nc > 0) uxc /= nc;
    if (fabs(ux1) > 1e-30) eta12 = ux2 / ux1;

    {
        struct { const char *name; double v; } cand[4];
        int k;
        cand[0].name = "C01"; cand[0].v = abs_c01;
        cand[1].name = "W1_VERT"; cand[1].v = abs_w1v;
        cand[2].name = "W1_OBLIQUE"; cand[2].v = abs_w1o;
        cand[3].name = "C12"; cand[3].v = abs_c12h + abs_c12v + abs_c12o;
        dom = "NONE";
        for (k = 0; k < 4; ++k) {
            if (cand[k].v > best) {
                best = cand[k].v;
                dom = cand[k].name;
            }
        }
    }

    if (n_w1h_lr * 2 >= n_w1h && n_w1h > 0)
        q1 = "W1H_LR_SPAN";
    else if (n_w1h > 0 && sum_adun_w1h / n_w1h > 1e-12)
        q1 = "W1H_FROM_RELATIVE_STRETCH";
    else
        q1 = "W1H_SAME_SIDE_NEIGHBOR";

    if (!strcmp(dom, "C01")) q2 = "SYM_BY_C01";
    else if (!strcmp(dom, "W1_VERT")) q2 = "SYM_BY_W1V";
    else if (!strcmp(dom, "W1_OBLIQUE")) q2 = "SYM_BY_W1O";
    else if (!strcmp(dom, "C12")) q2 = "SYM_BY_C12";
    else q2 = "SYM_MIXED";

    if (n_c12h > 0 && n_c12h_lat * 2 >= n_c12h)
        q3 = "C12H_LATERAL_NOT_INWARD";
    else if (n_c12h > 0 && n_w1h > 0 &&
             (sum_adun_c12h / n_c12h) * 5.0 < (sum_adun_w1h / n_w1h))
        q3 = "C12H_DU_MUCH_SMALLER_THAN_W1H";
    else if (n_c12h * 3 < (n_c12h + n_c12v + n_c12o))
        q3 = "C12_FEW_HORIZ";
    else if (abs_c12h < 0.05 * (abs_w1h + 1e-30))
        q3 = "C12H_FX_WEAK";
    else
        q3 = "C12H_PRESENT";

    if ((abs_w1v + abs_w1o) > 0.5 * (abs_w1h + 1e-30) &&
        abs_c12h < 0.2 * (abs_w1h + 1e-30))
        q4 = "VO_LOCK_YES";
    else
        q4 = "VO_LOCK_NO";

    l1 = ((n_c12h_in > 0 && abs_c12h > 0.15 * (abs_w1h + 1e-30)) ||
          abs_w1h < 0.8 * ar7_w1h) ? 1 : 0;
    l2 = (eta12 > 3.0 * ar7_eta12) ? 1 : 0;

    if (!strcmp(q4, "VO_LOCK_YES"))
        mech = "AR8_VO_LAYER_LOCK";
    else if (!strcmp(q3, "C12H_LATERAL_NOT_INWARD"))
        mech = "AR8_C12_NOT_INWARD";
    else if (!strcmp(q3, "C12H_DU_MUCH_SMALLER_THAN_W1H") ||
             !strcmp(q3, "C12H_FX_WEAK"))
        mech = "AR8_C12H_KINEMATIC_WEAK";
    else if (!strcmp(q2, "SYM_BY_C01"))
        mech = "AR8_W1H_BALANCED_BY_C01";
    else if (!strcmp(q2, "SYM_BY_W1V") || !strcmp(q2, "SYM_BY_W1O"))
        mech = "AR8_W1H_BALANCED_BY_W1_VERT_OBL";
    else
        mech = "AR8_SELF_LOCK_INCONCLUSIVE";

    fch = fopen(out_subpath("/report/ar8_channel_sum.csv"), "w");
    if (fch) {
        fprintf(fch, "channel,n,n_ten,n_comp,sum_fn,mean_abs_du_n,sum_abs_Fx_hop1\n");
        fprintf(fch, "C01_H,-,-,-,-,-,%.8e\n", abs_c01);
        fprintf(fch, "W1H,%d,%d,%d,%.8e,%.8e,%.8e\n",
                n_w1h, n_w1h_ten, n_w1h_comp, sum_fn_w1h,
                n_w1h ? sum_adun_w1h / n_w1h : 0.0, abs_w1h);
        fprintf(fch, "W1V,%d,-,-,-,-,%.8e\n", n_w1v, abs_w1v);
        fprintf(fch, "W1O,%d,-,-,-,-,%.8e\n", n_w1o, abs_w1o);
        fprintf(fch, "C12H,%d,%d,%d,%.8e,%.8e,%.8e\n",
                n_c12h, n_c12h_ten, n_c12h_comp, sum_fn_c12h,
                n_c12h ? sum_adun_c12h / n_c12h : 0.0, abs_c12h);
        fprintf(fch, "C12V,%d,-,-,%.8e,%.8e,%.8e\n",
                n_c12v, sum_fn_c12v,
                n_c12v ? sum_adun_c12v / n_c12v : 0.0, abs_c12v);
        fprintf(fch, "C12O,%d,-,-,%.8e,-,%.8e\n", n_c12o, sum_fn_c12o, abs_c12o);
        fclose(fch);
    }

    fv = fopen(out_subpath("/report/ar8_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "step,%d\n", step);
        fprintf(fv, "load,%.8e\n", load);
        fprintf(fv, "L1_w1h_redistribute,%s\n", l1 ? "PASS" : "FAIL");
        fprintf(fv, "L2_eta12_up,%s\n", l2 ? "PASS" : "FAIL");
        fprintf(fv, "eta12,%.8e\n", eta12);
        fprintf(fv, "ar7_eta12,%.8e\n", ar7_eta12);
        fprintf(fv, "ux_hop1,%.8e\n", ux1);
        fprintf(fv, "ux_hop2,%.8e\n", ux2);
        fprintf(fv, "ux_center,%.8e\n", uxc);
        fprintf(fv, "n_hop1,%d\n", n_h1);
        fprintf(fv, "sum_abs_Fx_c01,%.8e\n", abs_c01);
        fprintf(fv, "sum_abs_Fx_w1h,%.8e\n", abs_w1h);
        fprintf(fv, "sum_abs_Fx_w1v,%.8e\n", abs_w1v);
        fprintf(fv, "sum_abs_Fx_w1o,%.8e\n", abs_w1o);
        fprintf(fv, "sum_abs_Fx_c12h,%.8e\n", abs_c12h);
        fprintf(fv, "sum_abs_Fx_c12v,%.8e\n", abs_c12v);
        fprintf(fv, "sum_abs_Fx_c12o,%.8e\n", abs_c12o);
        fprintf(fv, "n_w1h,%d\n", n_w1h);
        fprintf(fv, "n_w1h_lr_span,%d\n", n_w1h_lr);
        fprintf(fv, "n_w1h_same_side,%d\n", n_w1h_same);
        fprintf(fv, "n_w1h_ten,%d\n", n_w1h_ten);
        fprintf(fv, "n_w1h_comp,%d\n", n_w1h_comp);
        fprintf(fv, "n_c12h,%d\n", n_c12h);
        fprintf(fv, "n_c12v,%d\n", n_c12v);
        fprintf(fv, "n_c12o,%d\n", n_c12o);
        fprintf(fv, "n_c12h_inward,%d\n", n_c12h_in);
        fprintf(fv, "n_c12h_lateral,%d\n", n_c12h_lat);
        fprintf(fv, "mean_abs_dun_w1h,%.8e\n", n_w1h ? sum_adun_w1h / n_w1h : 0.0);
        fprintf(fv, "mean_abs_dun_c12h,%.8e\n", n_c12h ? sum_adun_c12h / n_c12h : 0.0);
        fprintf(fv, "balance_dom,%s\n", dom);
        fprintf(fv, "q1_w1h_driver,%s\n", q1);
        fprintf(fv, "q2_balance,%s\n", q2);
        fprintf(fv, "q3_c12_weak,%s\n", q3);
        fprintf(fv, "q4_vo_lock,%s\n", q4);
        fprintf(fv, "mechanism_verdict,%s\n", mech);
        fprintf(fv, "M2_judged,NO\n");
        fprintf(fv, "first_break_observe_only,YES\n");
        fprintf(fv, "first_break_bond,%d\n", fb_bond);
        fprintf(fv, "first_break_r_over_Rd,%.6f\n", fb_r_over_rd);
        fprintf(fv, "ar7_frozen,multilayer_horiz_topo_ok_ux_self_lock_at_hop1_drop_layer_1\n");
        fprintf(fv, "ar7_ux1,%.8e\n", ar7_ux1);
        fprintf(fv, "note,diag_only_no_retune_no_topo_change\n");
        fclose(fv);
    }

    printf("[PhaseAR8] L1=%s L2=%s eta12=%.3e |w1h|=%.3e |c12h|=%.3e "
           "q1=%s q2=%s q3=%s q4=%s | %s\n",
           l1 ? "PASS" : "FAIL", l2 ? "PASS" : "FAIL", eta12,
           abs_w1h, abs_c12h, q1, q2, q3, q4, mech);

    free(fx_c01); free(fy_c01); free(fx_w1h); free(fy_w1h);
    free(fx_w1v); free(fy_w1v); free(fx_w1o); free(fy_w1o);
    free(fx_c12h); free(fy_c12h); free(fx_c12v); free(fy_c12v);
    free(fx_c12o); free(fy_c12o); free(fx_oth); free(fy_oth); free(fx_bond);
}

/* Phase AB hard gates + kinematics chain at first_break. */
static void dump_ad_gates(int step, double load)
{
    FILE *fp, *fk;
    int b, i;
    double iface = 0, c01 = 0, sum_comp = 0, sum_ten = 0;
    int n_comp = 0, n_ten = 0, n_in = 0, n_out = 0, n_c01 = 0;
    double ux1 = 0, ux2 = 0, uxc = 0, n1 = 0, n2 = 0, nc = 0;
    int g1 = 0, g2 = 0, g3 = 0, g4 = 0, g5 = 0;
    int sep = 0, app = 0, zero = 0;
    double du_mean = 0, fn_c = 0;
    int n_c = 0;

    if (!g_sx0 || !g_hop)
        return;

    /* reuse u_summary-like iface from attach ledger path */
    for (i = 0; i < pc_attach_num; ++i) {
        int s;
        double sx, c2x, sprx;
        if (!pc_attach_valid[i])
            continue;
        s = pc_attach_sphere_id[i];
        if (s < 0 || s >= sphere_num)
            continue;
        sx = (g_sx0[s] >= 0.0) ? 1.0 : -1.0;
        if (fabs(g_sx0[s]) < 1.0e-15) sx = 1.0;
        c2x = pc_force_channel_last_fx(s);
        sprx = pc_attach_fax[i];
        iface += (c2x + sprx) * sx;
    }

    for (b = 0; b < bond_num; ++b) {
        int a, c, ha, hb, sa, sh;
        double dx, dy, L, nx, fn, fxh, sxh, fout;
        if (bond_active[b] != BOND_ACTIVE && bond_break_step[b] != step)
            continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num)
            continue;
        ha = g_hop[a];
        hb = g_hop[c];
        if ((ha == 0 && hb == 1) || (ha == 1 && hb == 0)) {
            if (ha == 0) { sa = a; sh = c; }
            else { sa = c; sh = a; }
            dx = sphere_x[sa] - sphere_x[sh];
            dy = sphere_y[sa] - sphere_y[sh];
            L = sqrt(dx * dx + dy * dy);
            if (L < 1.0e-30) continue;
            nx = dx / L;
            fn = bond_fn[b];
            fxh = fn * nx; /* on hop1 (= -fx_on_attach) */
            sxh = (g_sx0[sh] >= 0.0) ? 1.0 : -1.0;
            if (fabs(g_sx0[sh]) < 1.0e-15) sxh = 1.0;
            fout = fxh * sxh;
            c01 += fout;
            n_c01++;
            if (fn < -1.0e-12) { n_comp++; sum_comp += fout; }
            else if (fn > 1.0e-12) { n_ten++; sum_ten += fout; }
            if (fout < 0.0) n_in++;
            else if (fout > 0.0) n_out++;
        }
        /* center horizontal: both hop deep, nearly horizontal */
        if (ha >= 2 && hb >= 2) {
            double dx0, dy0, L0g, absn, du;
            dx0 = g_sx0[c] - g_sx0[a];
            dy0 = g_sy0[c] - g_sy0[a];
            L0g = sqrt(dx0 * dx0 + dy0 * dy0);
            if (L0g < 1.0e-30) continue;
            absn = fabs(dx0 / L0g);
            if (absn < cos(15.0 * PI_CONST / 180.0)) continue;
            if (fabs(0.5 * (g_sx0[a] + g_sx0[c])) > 0.0075) continue;
            du = (sqrt((sphere_x[c]-sphere_x[a])*(sphere_x[c]-sphere_x[a]) +
                       (sphere_y[c]-sphere_y[a])*(sphere_y[c]-sphere_y[a])) - L0g);
            if (du > 1.0e-14) sep++;
            else if (du < -1.0e-14) app++;
            else zero++;
            du_mean += du;
            fn_c += bond_fn[b];
            n_c++;
        }
    }
    if (n_c > 0) {
        du_mean /= (double)n_c;
        fn_c /= (double)n_c;
    }

    for (i = 0; i < sphere_num; ++i) {
        double sx, ux, r0;
        if (g_hop[i] == 1) {
            sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
            ux = (sphere_x[i] - g_sx0[i]) * sx;
            ux1 += ux; n1 += 1.0;
        } else if (g_hop[i] == 2) {
            sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
            ux = (sphere_x[i] - g_sx0[i]) * sx;
            ux2 += ux; n2 += 1.0;
        }
        r0 = sqrt(g_sx0[i] * g_sx0[i] + g_sy0[i] * g_sy0[i]);
        if (r0 < 0.015 && fabs(g_sx0[i]) < 0.0075) {
            sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
            if (fabs(g_sx0[i]) < 1.0e-15) sx = 1.0;
            uxc += (sphere_x[i] - g_sx0[i]) * sx;
            nc += 1.0;
        }
    }
    if (n1 > 0) ux1 /= n1;
    if (n2 > 0) ux2 /= n2;
    if (nc > 0) uxc /= nc;

    g1 = (iface > 0.0) ? 1 : 0;
    g2 = (c01 > 0.0) ? 1 : 0; /* AD first hard gate */
    g3 = (ux1 > 0.0) ? 1 : 0;
    g4 = (ux2 > 0.0) ? 1 : 0;
    g5 = (uxc > 0.0) ? 1 : 0;

    fp = fopen(out_subpath("/report/ad_gates.csv"), "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "case,%s\n", g_case_label);
        fprintf(fp, "step,%d\n", step);
        fprintf(fp, "load,%.8e\n", load);
        fprintf(fp, "load_form,%d\n", g_load_form);
        fprintf(fp, "F_interface,%.8e\n", iface);
        fprintf(fp, "c01_net,%.8e\n", c01);
        fprintf(fp, "n_cross_0_1,%d\n", n_c01);
        fprintf(fp, "n_comp,%d\n", n_comp);
        fprintf(fp, "n_ten,%d\n", n_ten);
        fprintf(fp, "n_fout_in,%d\n", n_in);
        fprintf(fp, "n_fout_out,%d\n", n_out);
        fprintf(fp, "sum_fout_comp,%.8e\n", sum_comp);
        fprintf(fp, "sum_fout_ten,%.8e\n", sum_ten);
        fprintf(fp, "hop1_ux_out_mean,%.8e\n", ux1);
        fprintf(fp, "hop2_ux_out_mean,%.8e\n", ux2);
        fprintf(fp, "center_ux_out_mean,%.8e\n", uxc);
        fprintf(fp, "center_n,%d\n", n_c);
        fprintf(fp, "center_sep,%d\n", sep);
        fprintf(fp, "center_app,%d\n", app);
        fprintf(fp, "center_zero,%d\n", zero);
        fprintf(fp, "center_du_mean,%.8e\n", du_mean);
        fprintf(fp, "center_fn_mean,%.8e\n", fn_c);
        fprintf(fp, "AD_1_iface_gt0,%d\n", g1);
        fprintf(fp, "AD_2_c01_gt0,%d\n", g2);
        fprintf(fp, "AD_3_hop1_ux_out,%d\n", g3);
        fprintf(fp, "AD_4_hop2_ux_out,%d\n", g4);
        fprintf(fp, "AD_5_center_ux_out,%d\n", g5);
        fprintf(fp, "AD_pass,%d\n", (g1 && g2 && g3 && g4 && g5) ? 1 : 0);
        fclose(fp);
    }
    fk = fopen(out_subpath("/report/ad_kinematics.csv"), "w");
    if (fk) {
        fprintf(fk, "metric,value\n");
        fprintf(fk, "hop1_ux_out_mean,%.8e\n", ux1);
        fprintf(fk, "hop2_ux_out_mean,%.8e\n", ux2);
        fprintf(fk, "center_ux_out_mean,%.8e\n", uxc);
        fprintf(fk, "center_sep,%d\n", sep);
        fprintf(fk, "center_app,%d\n", app);
        fprintf(fk, "center_fn_mean,%.8e\n", fn_c);
        fprintf(fk, "c01_net,%.8e\n", c01);
        fclose(fk);
    }
    printf("[PhaseAD] gates iface=%.3e c01=%.3e ux1=%.3e ux2=%.3e uxc=%.3e "
           "center sep/app=%d/%d AD_pass=%d\n",
           iface, c01, ux1, ux2, uxc, sep, app,
           (g1 && g2 && g3 && g4 && g5) ? 1 : 0);
}

/*
 * AG1-only C→D timeline (metrics only). Dense sample before first_break:
 * c01_net, cross_1_2 horiz max_fn (+bond id), hop1/hop2/center ux_out.
 * No physics change.
 */
static void sample_cd_timeline(FILE *fp, int step, double load)
{
    int b, i;
    double c01 = 0.0;
    int n_c01 = 0, n_c01_comp = 0, n_c01_ten = 0;
    double max_fn12 = -1.0e300;
    int max_fn12_bond = -1, n_c12 = 0, n_c12_ten = 0;
    double ux1 = 0.0, ux2 = 0.0, uxc = 0.0, n1 = 0.0, n2 = 0.0, nc = 0.0;
    double cos_lim = cos(HORIZ_ANG_DEG * PI_CONST / 180.0);

    if (!fp || !g_sx0 || !g_hop)
        return;

    for (b = 0; b < bond_num; ++b) {
        int a, c, ha, hb, hmin, hmax;
        double dx, dy, L, nx, fn, fxh, sxh, fout;
        double dx0, dy0, L0g, absn;
        if (bond_active[b] != BOND_ACTIVE && bond_break_step[b] != step)
            continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num)
            continue;
        ha = g_hop[a];
        hb = g_hop[c];
        if (ha < 0 || hb < 0)
            continue;
        hmin = (ha < hb) ? ha : hb;
        hmax = (ha > hb) ? ha : hb;

        if ((ha == 0 && hb == 1) || (ha == 1 && hb == 0)) {
            int sa, sh;
            if (ha == 0) { sa = a; sh = c; }
            else { sa = c; sh = a; }
            dx = sphere_x[sa] - sphere_x[sh];
            dy = sphere_y[sa] - sphere_y[sh];
            L = sqrt(dx * dx + dy * dy);
            if (L < 1.0e-30) continue;
            nx = dx / L;
            fn = bond_fn[b];
            fxh = fn * nx;
            sxh = (g_sx0[sh] >= 0.0) ? 1.0 : -1.0;
            if (fabs(g_sx0[sh]) < 1.0e-15) sxh = 1.0;
            fout = fxh * sxh;
            c01 += fout;
            n_c01++;
            if (fn < -1.0e-12) n_c01_comp++;
            else if (fn > 1.0e-12) n_c01_ten++;
        }

        if (hmin == 1 && hmax == 2) {
            dx0 = g_sx0[c] - g_sx0[a];
            dy0 = g_sy0[c] - g_sy0[a];
            L0g = sqrt(dx0 * dx0 + dy0 * dy0);
            if (L0g < 1.0e-30) continue;
            absn = fabs(dx0 / L0g);
            if (absn < cos_lim) continue;
            fn = bond_fn[b];
            n_c12++;
            if (fn > 1.0e-12) n_c12_ten++;
            if (fn > max_fn12) {
                max_fn12 = fn;
                max_fn12_bond = b;
            }
        }
    }
    if (max_fn12_bond < 0)
        max_fn12 = 0.0;

    for (i = 0; i < sphere_num; ++i) {
        double sx, ux, r0;
        if (g_hop[i] == 1) {
            sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
            if (fabs(g_sx0[i]) < 1.0e-15) sx = 1.0;
            ux = (sphere_x[i] - g_sx0[i]) * sx;
            ux1 += ux; n1 += 1.0;
        } else if (g_hop[i] == 2) {
            sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
            if (fabs(g_sx0[i]) < 1.0e-15) sx = 1.0;
            ux = (sphere_x[i] - g_sx0[i]) * sx;
            ux2 += ux; n2 += 1.0;
        }
        r0 = sqrt(g_sx0[i] * g_sx0[i] + g_sy0[i] * g_sy0[i]);
        if (r0 < 0.015 && fabs(g_sx0[i]) < 0.0075) {
            sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
            if (fabs(g_sx0[i]) < 1.0e-15) sx = 1.0;
            uxc += (sphere_x[i] - g_sx0[i]) * sx;
            nc += 1.0;
        }
    }
    if (n1 > 0.0) ux1 /= n1;
    if (n2 > 0.0) ux2 /= n2;
    if (nc > 0.0) uxc /= nc;

    fprintf(fp,
            "%d,%.8e,%.8e,%.8e,%d,%d,%d,%.8e,%d,%d,%d,%.8e,%.8e,%.8e\n",
            step, proto_time, load, c01, n_c01, n_c01_comp, n_c01_ten,
            max_fn12, max_fn12_bond, n_c12, n_c12_ten, ux1, ux2, uxc);
}

static void dump_force_matrix(int step, double load)
{
    FILE *fp, *fs;
    int b;
    double c01_pos = 0, c01_neg = 0, c01_net = 0;
    double w1_pos = 0, w1_neg = 0, w1_net = 0;
    int c01_n = 0, w1_n = 0;

    fp = fopen(out_subpath("/report/force_matrix_bonds.csv"), "w");
    if (!fp) return;
    fprintf(fp,
            "step,bond,role,a,b,ha,hb,fn,"
            "fx_on_a,fx_on_b,fx_on_hop1_end,fx_on_attach_end,"
            "contrib_sign_to_hop1_out,sx_hop1\n");

    for (b = 0; b < bond_num; ++b) {
        int a, c, ha, hb, hmin, hmax;
        double dx, dy, L, nx, fn, fxa, fxb;
        double fx_h1 = 0, fx_att = 0, sx_h1 = 1.0;
        int h1 = -1, att = -1;
        const char *role;
        /* include bonds that just broke this step (keep last fn) */
        if (bond_active[b] != BOND_ACTIVE && bond_break_step[b] != step)
            continue;
        a = bond_sphereA[b]; c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
        ha = g_hop[a]; hb = g_hop[c];
        if (ha < 0 || hb < 0) continue;
        hmin = (ha < hb) ? ha : hb; hmax = (ha > hb) ? ha : hb;
        if (hmin == 0 && hmax == 1) role = "cross_0_1";
        else if (ha == 1 && hb == 1) role = "within_1";
        else continue;

        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        L = sqrt(dx * dx + dy * dy);
        if (L < 1.0e-30) continue;
        nx = dx / L;
        fn = bond_fn[b];
        fxa = -fn * nx; /* on A */
        fxb = fn * nx;  /* on C */

        if (!strcmp(role, "cross_0_1")) {
            if (ha == 1) { h1 = a; att = c; fx_h1 = fxa; fx_att = fxb; }
            else { h1 = c; att = a; fx_h1 = fxb; fx_att = fxa; }
            sx_h1 = (g_sx0[h1] >= 0.0) ? 1.0 : -1.0;
            {
                double cout = fx_h1 * sx_h1;
                if (cout > 0) c01_pos += cout; else c01_neg += cout;
                c01_net += cout;
                c01_n++;
                fprintf(fp, "%d,%d,%s,%d,%d,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.3f,%.3f\n",
                        step, b, role, a, c, ha, hb, fn, fxa, fxb, fx_h1, fx_att,
                        (cout > 0) ? 1.0 : ((cout < 0) ? -1.0 : 0.0), sx_h1);
            }
        } else {
            /* within_1: both ends hop1 — attribute each end outward contrib */
            double sxa = (g_sx0[a] >= 0.0) ? 1.0 : -1.0;
            double sxb = (g_sx0[c] >= 0.0) ? 1.0 : -1.0;
            double ca = fxa * sxa, cb = fxb * sxb;
            if (ca > 0) w1_pos += ca; else w1_neg += ca;
            if (cb > 0) w1_pos += cb; else w1_neg += cb;
            w1_net += ca + cb;
            w1_n++;
            fprintf(fp, "%d,%d,%s,%d,%d,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.3f,0\n",
                    step, b, role, a, c, ha, hb, fn, fxa, fxb, 0.0, 0.0,
                    0.0);
            (void)att; (void)fx_att;
        }
    }
    fclose(fp);

    fs = fopen(out_subpath("/report/force_matrix_summary.csv"), "w");
    if (fs) {
        fprintf(fs, "metric,value\n");
        fprintf(fs, "step,%d\n", step);
        fprintf(fs, "load,%.8e\n", load);
        fprintf(fs, "cross_0_1_n,%d\n", c01_n);
        fprintf(fs, "cross_0_1_Fx_out_pos,%.8e\n", c01_pos);
        fprintf(fs, "cross_0_1_Fx_out_neg,%.8e\n", c01_neg);
        fprintf(fs, "cross_0_1_Fx_out_net,%.8e\n", c01_net);
        fprintf(fs, "within_1_n,%d\n", w1_n);
        fprintf(fs, "within_1_Fx_out_pos,%.8e\n", w1_pos);
        fprintf(fs, "within_1_Fx_out_neg,%.8e\n", w1_neg);
        fprintf(fs, "within_1_Fx_out_net,%.8e\n", w1_net);
        fprintf(fs, "hop1_bond_Fx_out_net,%.8e\n", c01_net + w1_net);
        fclose(fs);
    }
    printf("[PhaseAD] force matrix: c01 net=%.3e (pos=%.3e neg=%.3e) w1 net=%.3e\n",
           c01_net, c01_pos, c01_neg, w1_net);
}

/* Phase U: per-ATTACH ledger + every cross_0_1 pair (read-only). */
static void dump_phase_ad_ledger(int step, double load)
{
    FILE *fp, *fa, *fs;
    int i, b, att;
    double *iface_fx, *iface_fy;
    double tot_c2_out = 0, tot_spr_out = 0, tot_h1_out_on_att = 0;
    double tot_h1_out_on_h1 = 0, tot_h1_rad_on_h1 = 0;
    int n_pair = 0, n_inward_on_h1 = 0, n_outward_on_h1 = 0;
    int n_geom_inward_bond = 0; /* bond from attach toward -er of hop1 */

    if (!g_sx0 || !g_hop)
        return;

    iface_fx = (double *)calloc((size_t)sphere_num, sizeof(double));
    iface_fy = (double *)calloc((size_t)sphere_num, sizeof(double));
    if (!iface_fx || !iface_fy) {
        free(iface_fx); free(iface_fy);
        return;
    }
    for (att = 0; att < pc_attach_num; ++att) {
        int s;
        if (!pc_attach_valid[att])
            continue;
        s = pc_attach_sphere_id[att];
        if (s < 0 || s >= sphere_num)
            continue;
        iface_fx[s] += pc_attach_fax[att];
        iface_fy[s] += pc_attach_fay[att];
    }

    fa = fopen(out_subpath("/report/u1_attach_adjacency.csv"), "w");
    if (fa)
        fprintf(fa, "sphere,x0,y0,r0,sx,n_hop1,n_other,mean_ang_x_deg,"
                    "n_horiz,n_oblique,n_vert,bias_left_right\n");

    fp = fopen(out_subpath("/report/u3_cross_0_1_pairs.csv"), "w");
    if (fp)
        fprintf(fp,
                "bond,attach,hop1,x0a,y0a,x0h,y0h,dx0,dy0,nx0,ny0,ang_x_deg,class,"
                "fn,fx_on_attach,fy_on_attach,fx_on_hop1,fy_on_hop1,"
                "fout_on_attach,fout_on_hop1,frad_on_attach,frad_on_hop1,"
                "erx_a,ery_a,erx_h,ery_h,iface_fout,c2_fout,spring_fout\n");

    for (b = 0; b < bond_num; ++b) {
        int a, c, ha, hb, sa, sh;
        double dx0, dy0, L0g, nx0, ny0, absn, ang;
        double dx, dy, L, nx, fn, fxa, fya, fxh, fyh;
        double ra, rh, erxa, erya, erxh, eryh;
        double sxa, sxh, fout_a, fout_h, fr_a, fr_h;
        double c2x, sprx, iface_fout, c2_fout, spr_fout;
        const char *cls;
        if (bond_active[b] != BOND_ACTIVE && bond_break_step[b] != step)
            continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num)
            continue;
        ha = g_hop[a];
        hb = g_hop[c];
        if (!((ha == 0 && hb == 1) || (ha == 1 && hb == 0)))
            continue;
        if (ha == 0) { sa = a; sh = c; }
        else { sa = c; sh = a; }

        dx0 = g_sx0[sh] - g_sx0[sa];
        dy0 = g_sy0[sh] - g_sy0[sa];
        L0g = sqrt(dx0 * dx0 + dy0 * dy0);
        if (L0g < 1.0e-30)
            continue;
        nx0 = dx0 / L0g;
        ny0 = dy0 / L0g;
        absn = (nx0 >= 0.0) ? nx0 : -nx0;
        ang = acos(absn > 1.0 ? 1.0 : absn) * 180.0 / PI_CONST;
        if (absn >= cos(HORIZ_ANG_DEG * PI_CONST / 180.0)) cls = "horiz";
        else if (fabs(ny0) >= cos(HORIZ_ANG_DEG * PI_CONST / 180.0)) cls = "vert";
        else cls = "oblique";

        dx = sphere_x[sa] - sphere_x[sh];
        dy = sphere_y[sa] - sphere_y[sh];
        L = sqrt(dx * dx + dy * dy);
        if (L < 1.0e-30)
            continue;
        nx = dx / L;
        fn = bond_fn[b];
        /* force on attach from this bond: treat attach as 'A' in bond_force
         * fx_on_A = -fn * (xA-xC)/L. Here A=sa, C=sh. */
        fxa = -fn * nx;
        fya = -fn * (dy / L);
        fxh = -fxa;
        fyh = -fya;

        ra = sqrt(g_sx0[sa] * g_sx0[sa] + g_sy0[sa] * g_sy0[sa]);
        rh = sqrt(g_sx0[sh] * g_sx0[sh] + g_sy0[sh] * g_sy0[sh]);
        if (ra < 1.0e-15) { erxa = (g_sx0[sa] >= 0.0) ? 1.0 : -1.0; erya = 0.0; }
        else { erxa = g_sx0[sa] / ra; erya = g_sy0[sa] / ra; }
        if (rh < 1.0e-15) { erxh = (g_sx0[sh] >= 0.0) ? 1.0 : -1.0; eryh = 0.0; }
        else { erxh = g_sx0[sh] / rh; eryh = g_sy0[sh] / rh; }

        sxa = (g_sx0[sa] >= 0.0) ? 1.0 : -1.0;
        sxh = (g_sx0[sh] >= 0.0) ? 1.0 : -1.0;
        if (fabs(g_sx0[sa]) < 1.0e-15) sxa = 1.0;
        if (fabs(g_sx0[sh]) < 1.0e-15) sxh = 1.0;
        fout_a = fxa * sxa;
        fout_h = fxh * sxh;
        fr_a = fxa * erxa + fya * erya;
        fr_h = fxh * erxh + fyh * eryh;

        c2x = pc_force_channel_last_fx(sa);
        sprx = iface_fx[sa];
        c2_fout = c2x * sxa;
        spr_fout = sprx * sxa;
        iface_fout = (sprx + c2x) * sxa;

        /* geometry: hop1 is inward of attach if rh < ra (toward center) */
        if (rh + 1.0e-12 < ra)
            n_geom_inward_bond++;

        n_pair++;
        tot_h1_out_on_att += fout_a;
        tot_h1_out_on_h1 += fout_h;
        tot_h1_rad_on_h1 += fr_h;
        if (fout_h < 0.0) n_inward_on_h1++;
        else if (fout_h > 0.0) n_outward_on_h1++;

        if (fp)
            fprintf(fp,
                    "%d,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.4f,%s,"
                    "%.8e,%.8e,%.8e,%.8e,%.8e,"
                    "%.8e,%.8e,%.8e,%.8e,"
                    "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                    b, sa, sh, g_sx0[sa], g_sy0[sa], g_sx0[sh], g_sy0[sh],
                    dx0, dy0, nx0, ny0, ang, cls,
                    fn, fxa, fya, fxh, fyh,
                    fout_a, fout_h, fr_a, fr_h,
                    erxa, erya, erxh, eryh, iface_fout, c2_fout, spr_fout);
    }
    if (fp) fclose(fp);

    /* U1/U2 per-ATTACH ledger */
    {
        FILE *fl = fopen(out_subpath("/report/u2_attach_ledger.csv"), "w");
        if (fl)
            fprintf(fl,
                    "sphere,x0,y0,r0,sx,n_hop1,"
                    "c2_fx,c2_fy,c2_fout,spring_fx,spring_fy,spring_fout,"
                    "iface_fout,bond_h1_fx,bond_h1_fy,bond_h1_fout,"
                    "bond_other_fout,residual_fout,fx_total_out\n");
        for (i = 0; i < sphere_num; ++i) {
            int n_h1 = 0, n_oth = 0, n_h = 0, n_o = 0, n_v = 0;
            double ang_sum = 0, bhx = 0, bhy = 0, both = 0;
            double r0, sx, c2x, c2y, sprx, spry;
            if (!g_is_attach || !g_is_attach[i])
                continue;
            if (sphere_motion_mode[i] != MOTION_FREE)
                continue;
            r0 = sqrt(g_sx0[i] * g_sx0[i] + g_sy0[i] * g_sy0[i]);
            sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
            if (fabs(g_sx0[i]) < 1.0e-15) sx = 1.0;
            for (b = 0; b < bond_num; ++b) {
                int a, c, oth, ho;
                double dx0, dy0, L0g, nx0, absn, ang;
                double dx, dy, L, nx, fn, fxi;
                if (bond_active[b] != BOND_ACTIVE)
                    continue;
                a = bond_sphereA[b];
                c = bond_sphereB[b];
                if (a != i && c != i)
                    continue;
                oth = (a == i) ? c : a;
                ho = g_hop[oth];
                dx0 = g_sx0[oth] - g_sx0[i];
                dy0 = g_sy0[oth] - g_sy0[i];
                L0g = sqrt(dx0 * dx0 + dy0 * dy0);
                if (L0g < 1.0e-30)
                    continue;
                nx0 = dx0 / L0g;
                absn = (nx0 >= 0.0) ? nx0 : -nx0;
                ang = acos(absn > 1.0 ? 1.0 : absn) * 180.0 / PI_CONST;
                dx = sphere_x[i] - sphere_x[oth];
                dy = sphere_y[i] - sphere_y[oth];
                L = sqrt(dx * dx + dy * dy);
                if (L < 1.0e-30)
                    continue;
                nx = dx / L;
                fn = bond_fn[b];
                fxi = -fn * nx; /* on i */
                if (ho == 1) {
                    n_h1++;
                    bhx += fxi;
                    bhy += -fn * (dy / L);
                    ang_sum += ang;
                    if (absn >= cos(HORIZ_ANG_DEG * PI_CONST / 180.0)) n_h++;
                    else if (fabs(dy0 / L0g) >= cos(HORIZ_ANG_DEG * PI_CONST / 180.0)) n_v++;
                    else n_o++;
                } else {
                    n_oth++;
                    both += fxi * sx;
                }
            }
            c2x = pc_force_channel_last_fx(i);
            c2y = pc_force_channel_last_fy(i);
            sprx = iface_fx[i];
            spry = iface_fy[i];
            tot_c2_out += c2x * sx;
            tot_spr_out += sprx * sx;
            if (fl)
                fprintf(fl,
                        "%d,%.8e,%.8e,%.8e,%.3f,%d,"
                        "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                        "%.8e,%.8e,%.8e,%.8e,"
                        "%.8e,%.8e,%.8e\n",
                        i, g_sx0[i], g_sy0[i], r0, sx, n_h1,
                        c2x, c2y, c2x * sx, sprx, spry, sprx * sx,
                        (c2x + sprx) * sx, bhx, bhy, bhx * sx,
                        both,
                        (c2x + sprx) * sx + bhx * sx,
                        sphere_fx[i] * sx);
            if (fa)
                fprintf(fa, "%d,%.8e,%.8e,%.8e,%.3f,%d,%d,%.4f,%d,%d,%d,%.4f\n",
                        i, g_sx0[i], g_sy0[i], r0, sx, n_h1, n_oth,
                        (n_h1 > 0) ? ang_sum / n_h1 : 0.0,
                        n_h, n_o, n_v,
                        (g_sx0[i] >= 0.0) ? 1.0 : -1.0);
        }
        if (fl) fclose(fl);
    }
    if (fa) fclose(fa);

    fs = fopen(out_subpath("/report/u_summary.csv"), "w");
    if (fs) {
        fprintf(fs, "metric,value\n");
        fprintf(fs, "step,%d\n", step);
        fprintf(fs, "load,%.8e\n", load);
        fprintf(fs, "n_cross_0_1,%d\n", n_pair);
        fprintf(fs, "n_inward_on_hop1,%d\n", n_inward_on_h1);
        fprintf(fs, "n_outward_on_hop1,%d\n", n_outward_on_h1);
        fprintf(fs, "n_geom_inward_bond,%d\n", n_geom_inward_bond);
        fprintf(fs, "sum_c2_fout,%.8e\n", tot_c2_out);
        fprintf(fs, "sum_spring_fout,%.8e\n", tot_spr_out);
        fprintf(fs, "sum_iface_fout,%.8e\n", tot_c2_out + tot_spr_out);
        fprintf(fs, "sum_bond_h1_fout_on_attach,%.8e\n", tot_h1_out_on_att);
        fprintf(fs, "sum_bond_h1_fout_on_hop1,%.8e\n", tot_h1_out_on_h1);
        fprintf(fs, "sum_bond_h1_frad_on_hop1,%.8e\n", tot_h1_rad_on_h1);
        fclose(fs);
    }
    printf("[PhaseAD] ledger pairs=%d hop1_fout_on_h1=%.3e inward/outward=%d/%d\n",
           n_pair, tot_h1_out_on_h1, n_inward_on_h1, n_outward_on_h1);
    free(iface_fx);
    free(iface_fy);
}

/* Center horiz bonds by radius, independent of hop (needed if V1 disconnects). */
static void dump_v_center(int step, double load)
{
    FILE *fp, *fs;
    int b, n = 0, n_sep = 0, n_app = 0, n_zero = 0;
    double du_sum = 0.0;
    double rlim = CENTER_R_FRAC * RD_META;
    double cos_lim = cos(HORIZ_ANG_DEG * PI_CONST / 180.0);

    if (!g_sx0)
        return;
    fp = fopen(out_subpath("/report/v_center_horiz.csv"), "w");
    if (!fp)
        return;
    fprintf(fp, "step,bond,a,b,x0a,y0a,x0b,y0b,du_axial,fn,sep_app\n");
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        double x0a, y0a, x0b, y0b, ra, rc, dx0, dy0, L0g, nx, ny, absn;
        double dux, duy, du;
        const char *tag;
        if (bond_active[b] != BOND_ACTIVE)
            continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num)
            continue;
        x0a = g_sx0[a]; y0a = g_sy0[a];
        x0b = g_sx0[c]; y0b = g_sy0[c];
        ra = sqrt(x0a * x0a + y0a * y0a);
        rc = sqrt(x0b * x0b + y0b * y0b);
        if (ra >= rlim || rc >= rlim)
            continue;
        dx0 = x0b - x0a;
        dy0 = y0b - y0a;
        L0g = sqrt(dx0 * dx0 + dy0 * dy0);
        if (L0g < 1.0e-30)
            continue;
        nx = dx0 / L0g;
        ny = dy0 / L0g;
        absn = (nx >= 0.0) ? nx : -nx;
        if (absn < cos_lim)
            continue;
        dux = (sphere_x[c] - x0b) - (sphere_x[a] - x0a);
        duy = (sphere_y[c] - y0b) - (sphere_y[a] - y0a);
        du = dux * nx + duy * ny;
        if (du > 1.0e-16) tag = "sep";
        else if (du < -1.0e-16) tag = "app";
        else tag = "zero";
        fprintf(fp, "%d,%d,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%s\n",
                step, b, a, c, x0a, y0a, x0b, y0b, du, bond_fn[b], tag);
        n++;
        du_sum += du;
        if (du > 1.0e-16) n_sep++;
        else if (du < -1.0e-16) n_app++;
        else n_zero++;
        (void)ny;
    }
    fclose(fp);
    fs = fopen(out_subpath("/report/v_center_summary.csv"), "w");
    if (fs) {
        fprintf(fs, "metric,value\n");
        fprintf(fs, "step,%d\n", step);
        fprintf(fs, "load,%.8e\n", load);
        fprintf(fs, "n_center_horiz,%d\n", n);
        fprintf(fs, "n_sep,%d\n", n_sep);
        fprintf(fs, "n_app,%d\n", n_app);
        fprintf(fs, "n_zero,%d\n", n_zero);
        fprintf(fs, "du_axial_mean,%.8e\n", (n > 0) ? du_sum / (double)n : 0.0);
        fclose(fs);
    }
    printf("[PhaseAD] center horiz n=%d sep/app/zero=%d/%d/%d du_mean=%.3e\n",
           n, n_sep, n_app, n_zero, (n > 0) ? du_sum / (double)n : 0.0);
}

/* Per-hop particle + cross/within horiz bond sample. */
static void sample_hop_propagation(FILE *flayer, FILE *fcross, int step, double load)
{
    int h, i, b;
    int n[HOP_MAX_TRACK];
    int n_cen[HOP_MAX_TRACK];
    double fx[HOP_MAX_TRACK], ax[HOP_MAX_TRACK], vx[HOP_MAX_TRACK];
    double ux[HOP_MAX_TRACK], abs_ux[HOP_MAX_TRACK], rsum[HOP_MAX_TRACK];
    double cos_lim = cos(HORIZ_ANG_DEG * PI_CONST / 180.0);
    double c2_abs = pc_force_channel_diag_sum_abs_fx();
    double c2_ax = pc_force_channel_diag_mean_ax_c2();

    if (!flayer || !fcross || !g_sx0 || !g_hop)
        return;

    for (h = 0; h < HOP_MAX_TRACK; ++h) {
        n[h] = n_cen[h] = 0;
        fx[h] = ax[h] = vx[h] = ux[h] = abs_ux[h] = rsum[h] = 0.0;
    }

    for (i = 0; i < sphere_num; ++i) {
        double r0, sx, u_out;
        int hi;
        if (sphere_motion_mode[i] != MOTION_FREE)
            continue;
        hi = g_hop[i];
        if (hi < 0 || hi >= HOP_MAX_TRACK)
            continue;
        r0 = sqrt(g_sx0[i] * g_sx0[i] + g_sy0[i] * g_sy0[i]);
        sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
        if (fabs(g_sx0[i]) < 1.0e-15)
            sx = (sphere_x[i] >= 0.0) ? 1.0 : -1.0;
        u_out = (sphere_x[i] - g_sx0[i]) * sx;
        n[hi]++;
        fx[hi] += sphere_fx[i];
        ax[hi] += sphere_ax[i];
        vx[hi] += sphere_vx[i] * sx;
        ux[hi] += u_out;
        abs_ux[hi] += (u_out >= 0.0) ? u_out : -u_out;
        rsum[hi] += r0;
        if (r0 < CENTER_R_FRAC * RD_META)
            n_cen[hi]++;
    }

    for (h = 0; h <= g_max_hop && h < HOP_MAX_TRACK; ++h) {
        int nn = n[h];
        fprintf(flayer,
                "%d,%.8e,%.8e,%.8e,%.8e,%d,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                step, proto_time, load, c2_abs, c2_ax,
                h, nn, n_cen[h],
                (nn > 0) ? fx[h] / nn : 0.0,
                (nn > 0) ? ax[h] / nn : 0.0,
                (nn > 0) ? vx[h] / nn : 0.0,
                (nn > 0) ? ux[h] / nn : 0.0,
                (nn > 0) ? abs_ux[h] / nn : 0.0,
                (nn > 0) ? rsum[h] / nn : 0.0);
    }

    /* within_h and cross h->h+1 horizontal bonds */
    for (h = 0; h <= g_max_hop && h < HOP_MAX_TRACK; ++h) {
        int n_w = 0, sep_w = 0, app_w = 0, zero_w = 0;
        double du_w = 0, fn_w = 0, eng_w = 0;
        int n_c = 0, sep_c = 0, app_c = 0, zero_c = 0;
        double du_c = 0, fn_c = 0, eng_c = 0;

        for (b = 0; b < bond_num; ++b) {
            int ia, ib, ha, hb, hmin, hmax;
            double x0a, y0a, x0b, y0b, dx0, dy0, L0g, nx, ny, absn;
            double dux, duy, du, L, eng;
            int is_cross, is_within;
            if (bond_active[b] != BOND_ACTIVE)
                continue;
            ia = bond_sphereA[b];
            ib = bond_sphereB[b];
            if (ia < 0 || ib < 0 || ia >= sphere_num || ib >= sphere_num)
                continue;
            ha = g_hop[ia];
            hb = g_hop[ib];
            if (ha < 0 || hb < 0)
                continue;
            hmin = (ha < hb) ? ha : hb;
            hmax = (ha > hb) ? ha : hb;
            is_within = (ha == hb && ha == h);
            is_cross = (hmin == h && hmax == h + 1);
            if (!is_within && !is_cross)
                continue;

            x0a = g_sx0[ia]; y0a = g_sy0[ia];
            x0b = g_sx0[ib]; y0b = g_sy0[ib];
            dx0 = x0b - x0a;
            dy0 = y0b - y0a;
            L0g = sqrt(dx0 * dx0 + dy0 * dy0);
            if (L0g < 1.0e-30)
                continue;
            nx = dx0 / L0g;
            ny = dy0 / L0g;
            absn = (nx >= 0.0) ? nx : -nx;
            if (absn < cos_lim)
                continue;

            dux = (sphere_x[ib] - x0b) - (sphere_x[ia] - x0a);
            duy = (sphere_y[ib] - y0b) - (sphere_y[ia] - y0a);
            du = dux * nx + duy * ny;
            L = sqrt((sphere_x[ib] - sphere_x[ia]) * (sphere_x[ib] - sphere_x[ia]) +
                     (sphere_y[ib] - sphere_y[ia]) * (sphere_y[ib] - sphere_y[ia]));
            eng = (bond_L0[b] > 1.0e-30) ? ((L - bond_L0[b]) / bond_L0[b]) : 0.0;

            if (is_within) {
                n_w++;
                du_w += du;
                fn_w += bond_fn[b];
                eng_w += eng;
                if (du > 1.0e-16) sep_w++;
                else if (du < -1.0e-16) app_w++;
                else zero_w++;
            } else {
                n_c++;
                du_c += du;
                fn_c += bond_fn[b];
                eng_c += eng;
                if (du > 1.0e-16) sep_c++;
                else if (du < -1.0e-16) app_c++;
                else zero_c++;
            }
        }

        fprintf(fcross,
                "%d,%.8e,%.8e,within_%d,%d,%.8e,%.8e,%.8e,%d,%d,%d\n",
                step, proto_time, load, h, n_w,
                (n_w > 0) ? du_w / n_w : 0.0,
                (n_w > 0) ? fn_w / n_w : 0.0,
                (n_w > 0) ? eng_w / n_w : 0.0,
                sep_w, app_w, zero_w);
        if (h < g_max_hop)
            fprintf(fcross,
                    "%d,%.8e,%.8e,cross_%d_%d,%d,%.8e,%.8e,%.8e,%d,%d,%d\n",
                    step, proto_time, load, h, h + 1, n_c,
                    (n_c > 0) ? du_c / n_c : 0.0,
                    (n_c > 0) ? fn_c / n_c : 0.0,
                    (n_c > 0) ? eng_c / n_c : 0.0,
                    sep_c, app_c, zero_c);
    }
}

static void ensure_dirs(void)
{
    char cmd[768];
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    snprintf(cmd, sizeof(cmd), "if not exist \"%s\" mkdir \"%s\"", g_out_dir, g_out_dir);
    system(cmd);
    snprintf(cmd, sizeof(cmd), "if not exist \"%s\\report\" mkdir \"%s\\report\"", g_out_dir, g_out_dir);
    system(cmd);
    snprintf(cmd, sizeof(cmd), "if not exist \"%s\\curve\" mkdir \"%s\\curve\"", g_out_dir, g_out_dir);
    system(cmd);
    snprintf(cmd, sizeof(cmd), "if not exist \"%s\\vtk\" mkdir \"%s\\vtk\"", g_out_dir, g_out_dir);
    system(cmd);
    snprintf(cmd, sizeof(cmd), "if not exist \"%s\\events\" mkdir \"%s\\events\"", g_out_dir, g_out_dir);
    system(cmd);
#else
    snprintf(cmd, sizeof(cmd),
             "mkdir -p \"%s/report\" \"%s/curve\" \"%s/vtk\" \"%s/events\"",
             g_out_dir, g_out_dir, g_out_dir, g_out_dir);
    system(cmd);
#endif
}

/* Shift spheres so ymax = -ymin → equal plate gaps at rest. */
static double apply_sphere_y_center(void)
{
    int i;
    double ymin = 1.0e300, ymax = -1.0e300, dy;
    if (sphere_num < 1) return 0.0;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_y[i] < ymin) ymin = sphere_y[i];
        if (sphere_y[i] > ymax) ymax = sphere_y[i];
    }
    dy = -0.5 * (ymin + ymax);
    for (i = 0; i < sphere_num; ++i)
        sphere_y[i] += dy;
    return dy;
}

static void write_plate_gap_report(const char *path)
{
    int i;
    double ymin = 1.0e300, ymax = -1.0e300;
    double gap_top, gap_bot;
    FILE *fp;
    if (sphere_num < 1 || !path) return;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_y[i] < ymin) ymin = sphere_y[i];
        if (sphere_y[i] > ymax) ymax = sphere_y[i];
    }
    gap_top = RD_META - (ymax + g_pack_R);
    gap_bot = (ymin - g_pack_R) - (-RD_META);
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "metric,value\n");
    fprintf(fp, "y_min,%.16e\n", ymin);
    fprintf(fp, "y_max,%.16e\n", ymax);
    fprintf(fp, "y_sum,%.16e\n", ymin + ymax);
    fprintf(fp, "gap_top0,%.16e\n", gap_top);
    fprintf(fp, "gap_bot0,%.16e\n", gap_bot);
    fprintf(fp, "gap_delta,%.16e\n", gap_top - gap_bot);
    fprintf(fp, "U_MAX,%.16e\n", U_MAX);
    fprintf(fp, "top_reachable,%d\n", (gap_top <= U_MAX + 1.0e-15) ? 1 : 0);
    fprintf(fp, "bot_reachable,%d\n", (gap_bot <= U_MAX + 1.0e-15) ? 1 : 0);
    fclose(fp);
}

static void bond_midpoint(int b, double *mx, double *my, double *mz, double *r)
{
    int a = bond_sphereA[b], c = bond_sphereB[b];
    *mx = 0.5 * (sphere_x[a] + sphere_x[c]);
    *my = 0.5 * (sphere_y[a] + sphere_y[c]);
    *mz = 0.5 * (sphere_z[a] + sphere_z[c]);
    *r = sqrt((*mx) * (*mx) + (*my) * (*my));
}

/* Classic Brazilian equivalent tensile stress from plate load P. */
static double sigma_t_eq(double P)
{
    double D = 2.0 * RD_META;
    double t = SPACING;
    return 2.0 * P / (PI_CONST * D * t);
}

static void plates_advance(void)
{
    plate_contact_advance(g_top, proto_time);
    plate_contact_advance(g_bot, proto_time);
}
static void plates_apply_fem(void)
{
    if (g_af181 || g_af182) {
        /* AF18-1/2: reaction_fem set by virtual split in apply_dem; no direct hit */
        return;
    }
    plate_contact_apply_to_fem(g_top, NULL);
    plate_contact_apply_to_fem(g_bot, NULL);
}
static void plates_apply_dem(void)
{
    if (g_af181 || g_af182) {
        af181_apply_virtual_load();
        return;
    }
    plate_contact_apply_to_dem(g_top, NULL);
    plate_contact_apply_to_dem(g_bot, NULL);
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

static void set_bond_kn(double kn)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        bond_kn[b] = kn;
        bond_ks[b] = 0.0;
    }
}

/* All FREE–FREE breakable (no Proxy �?no PF). */
static void set_bond_ft_domain(void)
{
    int b;
    for (b = 0; b < bond_num; ++b)
        bond_ft[b] = FT_BREAK;
}

static void apply_af5_c01_never(void)
{
    int b, n_never = 0;
    if (!g_af5 || !g_hop)
        return;
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        int ha, hc;
        if (a < 0 || c < 0) continue;
        ha = g_hop[a];
        hc = g_hop[c];
        if ((ha == 0 && hc == 1) || (ha == 1 && hc == 0)) {
            bond_ft[b] = 0.0;
            n_never++;
        }
    }
    printf("[PhaseAF5] C01 INTERFACE NEVER n=%d (DEM Ft=%.1e freeze)\n",
           n_never, FT_BREAK);
}

static void apply_af6_attach_never(void)
{
    int b, n_never = 0, n_c01 = 0, n_w0 = 0, n_other = 0;
    if (!(g_af6 || g_af7 || g_af8 || g_af9 || g_af10 || g_af11 || g_af12 || g_af13 || g_af14 || g_af15 || g_af16 || g_af17 || g_af18 || g_af181 || g_af182 || g_af19g || g_af20 || g_af21) || !g_hop)
        return;
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        int ha, hc, hmin, hmax;
        if (a < 0 || c < 0) continue;
        ha = g_hop[a];
        hc = g_hop[c];
        if (ha < 0 || hc < 0) continue;
        hmin = (ha < hc) ? ha : hc;
        hmax = (ha > hc) ? ha : hc;
        if (hmin != 0)
            continue;
        bond_ft[b] = 0.0;
        n_never++;
        if (hmax == 0) n_w0++;
        else if (hmax == 1) n_c01++;
        else n_other++;
    }
    printf("[Phase%s] ATTACH-connected NEVER n=%d "
           "(within0=%d C01=%d other_min0=%d; DEM Ft=%.1e freeze)\n",
           g_af20 ? "AF20" : (g_af19g ? "AF19G" : (g_af182 ? "AF182" : (g_af181 ? "AF181" : (g_af18 ? "AF18" : (g_af17 ? "AF17" : (g_af16 ? "AF16" : (g_af15 ? "AF15" : (g_af14 ? "AF14" : (g_af13 ? "AF13" : (g_af12 ? "AF12" : (g_af11 ? "AF11" : (g_af10 ? "AF10" : (g_af9 ? "AF9" : (g_af8 ? "AF8" : (g_af7 ? "AF7" : "AF6"))))))))))))))),
           n_never, n_w0, n_c01, n_other, FT_BREAK);
}

/*
 * Product Trial topology (CAP-N�?�?C/B Builder �?tables).
 * Touch eps matches legacy gap_tol numerically on SC; does NOT change gap_tol.
 */
static int g_n_cand_geom = 0;
static int g_n_contact_built = 0;

static int build_product_pp_chain(void)
{
    CandidateList sub;
    int i, cap;

    /* Y0/Y1 or FAIL_NO_ALT: build TOUCH baseline only for attach/FEM path */
    if (g_y_stage < 2 || g_fail_no_alt || !g_wide_ready) {
        NeighborGeomConfig cfg;
        CandidateList cands;
        if (pp_contact_table_init(proto_cap_bond > 0 ? proto_cap_bond : 262144) != 0)
            return -1;
        if (candidate_list_init(&cands, proto_cap_bond > 0 ? proto_cap_bond : 262144) != 0)
            return -1;
        memset(&cfg, 0, sizeof(cfg));
        cfg.kind = NEIGHBOR_GEOM_TOUCH;
        cfg.geom_touch_eps = 1.0e-6 * g_pack_R;
        cfg.geom_rcut = g_pack_sp * 1.42;
        cfg.R_ref = g_pack_R;
        cfg.free_free_only = 1;
        if (neighbor_search_geom_pairs(&cands, &cfg) != 0) {
            candidate_list_free(&cands);
            return -1;
        }
        g_n_cand_geom = cands.n;
        if (interaction_build_bonds_with_policy(
                &cands, BUILD_BOND_FROM_CANDIDATE_ALL, 0.0, 0.0) != 0) {
            candidate_list_free(&cands);
            return -1;
        }
        if (interaction_build_contacts_from_candidates(
                &cands, BUILD_CONTACT_FROM_CANDIDATE_ALL, 0.0) != 0) {
            candidate_list_free(&cands);
            return -1;
        }
        pp_contact_finalize(1.0e3);
        g_n_contact_built = pp_contact_num;
        candidate_list_free(&cands);
        return 0;
    }

    /* Y2/Y3: minimal subset from wide CAP-N' list — NOT all λ */
    cap = g_wide.n > 0 ? g_wide.n : 1;
    if (pp_contact_table_init(proto_cap_bond > 0 ? proto_cap_bond : 262144) != 0)
        return -1;
    if (candidate_list_init(&sub, cap) != 0)
        return -1;
    for (i = 0; i < g_wide.n; ++i) {
        if (!g_keep[i]) continue;
        if (candidate_list_push(&sub, g_wide.pairs[i].id_a, g_wide.pairs[i].id_b,
                                g_wide.pairs[i].dist, g_wide.pairs[i].gap,
                                CAND_SRC_GEOM) != 0) {
            candidate_list_free(&sub);
            return -1;
        }
    }
    g_n_cand_geom = sub.n;
    printf("[PhaseAD] Y2 Builder subset n_cand=%d (wide=%d)\n", sub.n, g_wide.n);
    if (interaction_build_bonds_with_policy(
            &sub, BUILD_BOND_FROM_CANDIDATE_ALL, 0.0, 0.0) != 0) {
        candidate_list_free(&sub);
        return -1;
    }
    if (interaction_build_contacts_from_candidates(
            &sub, BUILD_CONTACT_FROM_CANDIDATE_ALL, 0.0) != 0) {
        candidate_list_free(&sub);
        return -1;
    }
    pp_contact_finalize(1.0e3);
    g_n_contact_built = pp_contact_num;
    candidate_list_free(&sub);
    return 0;
}

static int bond_type_of(int b)
{
    int a = bond_sphereA[b], c = bond_sphereB[b];
    int ma = sphere_motion_mode[a], mc = sphere_motion_mode[c];
    if (ma == MOTION_FREE && mc == MOTION_FREE) return 0; /* FF domain */
    if ((ma == MOTION_PROXY && mc == MOTION_FREE) ||
        (ma == MOTION_FREE && mc == MOTION_PROXY)) return 1; /* PF */
    return 2; /* PP proxy-proxy */
}

static int count_broken(void)
{
    int b, n = 0;
    for (b = 0; b < bond_num; ++b)
        if (bond_active[b] == BOND_BROKEN) n++;
    return n;
}

static int count_proxy(void)
{
    int i, n = 0;
    for (i = 0; i < sphere_num; ++i)
        if (sphere_motion_mode[i] == MOTION_PROXY) n++;
    return n;
}

static int log_new_breaks(FILE *ev, int step, double t)
{
    (void)ev; (void)step; (void)t;
    return 0; /* logging inlined in main with region tags */
}

static int any_sphere_nan(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        if (!isfinite(sphere_x[i]) || !isfinite(sphere_y[i]) || !isfinite(sphere_z[i]))
            return 1;
    }
    return 0;
}

static int cmp_face(const void *p, const void *q)
{
    const FaceKey *A = (const FaceKey *)p, *B = (const FaceKey *)q;
    if (A->a != B->a) return (A->a < B->a) ? -1 : 1;
    if (A->b != B->b) return (A->b < B->b) ? -1 : 1;
    if (A->c != B->c) return (A->c < B->c) ? -1 : 1;
    return 0;
}

static void sort3(int *a, int *b, int *c)
{
    int t;
    if (*a > *b) { t = *a; *a = *b; *b = t; }
    if (*b > *c) { t = *b; *b = *c; *c = t; }
    if (*a > *b) { t = *a; *a = *b; *b = t; }
}

/* Boundary tet faces (appear once). */
static int build_boundary_faces(void)
{
    FaceKey *all;
    int i, nall, k, uniq;
    static const int loc[4][3] = {
        {0, 1, 2}, {0, 1, 3}, {0, 2, 3}, {1, 2, 3}
    };

    nall = tet_num * 4;
    all = (FaceKey *)malloc(sizeof(FaceKey) * (size_t)nall);
    if (!all) return -1;
    for (i = 0; i < tet_num; ++i) {
        int nd[4] = { tet_node1[i], tet_node2[i], tet_node3[i], tet_node4[i] };
        int f;
        for (f = 0; f < 4; ++f) {
            int a = nd[loc[f][0]], b = nd[loc[f][1]], c = nd[loc[f][2]];
            sort3(&a, &b, &c);
            all[i * 4 + f].a = a;
            all[i * 4 + f].b = b;
            all[i * 4 + f].c = c;
        }
    }
    qsort(all, (size_t)nall, sizeof(FaceKey), cmp_face);

    uniq = 0;
    i = 0;
    while (i < nall) {
        k = i + 1;
        while (k < nall && all[k].a == all[i].a && all[k].b == all[i].b &&
               all[k].c == all[i].c)
            k++;
        if (k == i + 1) uniq++;
        i = k;
    }

    g_face_n0 = (int *)malloc(sizeof(int) * (size_t)uniq);
    g_face_n1 = (int *)malloc(sizeof(int) * (size_t)uniq);
    g_face_n2 = (int *)malloc(sizeof(int) * (size_t)uniq);
    if (!g_face_n0 || !g_face_n1 || !g_face_n2) {
        free(all);
        return -1;
    }
    g_nface = 0;
    i = 0;
    while (i < nall) {
        k = i + 1;
        while (k < nall && all[k].a == all[i].a && all[k].b == all[i].b &&
               all[k].c == all[i].c)
            k++;
        if (k == i + 1) {
            g_face_n0[g_nface] = all[i].a;
            g_face_n1[g_nface] = all[i].b;
            g_face_n2[g_nface] = all[i].c;
            g_nface++;
        }
        i = k;
    }
    free(all);
    return (g_nface > 0) ? 0 : -1;
}

static int build_pc_attachments(double k_attach)
{
    int s, n_ok = 0, z;
    if (pc_attach_init(sphere_num + 8) != 0)
        return -1;
    if (build_boundary_faces() != 0)
        return -1;

    for (s = 0; s < sphere_num; ++s) {
        z = geometry_mask_classify(g_mask, sphere_x[s], sphere_y[s], sphere_z[s]);
        /* Interface corridor + DEM spheres near FEM face (band edge) */
        if (z != GEOM_ZONE_INTERFACE && z != GEOM_ZONE_DEM)
            continue;
        if (g_af16 && sphere_motion_mode[s] != MOTION_FREE)
            continue;
        if (z == GEOM_ZONE_DEM) {
            double sx = sphere_x[s] - g_mask->cx;
            double sy = sphere_y[s] - g_mask->cy;
            double along = fabs(g_mask->axis_nx * sx + g_mask->axis_ny * sy);
            if (along < g_mask->half_width - g_pack_R) {
                if (!(g_af16 && fabs(sphere_y[s]) > af12_y_int() - 1.0e-9))
                    continue; /* deep DEM interior: no attach */
            }
        }
        if (pc_attach_project_nearest(s, g_face_n0, g_face_n1, g_face_n2, g_nface,
                                      k_attach, 0.0) >= 0)
            n_ok++;
    }
    return n_ok;
}

static double pc_force_rms(void)
{
    int i;
    double s = 0.0;
    for (i = 0; i < pc_attach_num; ++i)
        s += pc_attach_fax[i] * pc_attach_fax[i]
           + pc_attach_fay[i] * pc_attach_fay[i]
           + pc_attach_faz[i] * pc_attach_faz[i];
    return sqrt(s / (double)(pc_attach_num > 0 ? pc_attach_num : 1));
}

/* 0=DEM_INTERIOR, 1=INTERFACE_CORRIDOR, 2=OTHER */
static int classify_break_region(int b)
{
    int a = bond_sphereA[b], c = bond_sphereB[b];
    double mx = 0.5 * (sphere_x[a] + sphere_x[c]);
    double my = 0.5 * (sphere_y[a] + sphere_y[c]);
    double mz = 0.5 * (sphere_z[a] + sphere_z[c]);
    int z = geometry_mask_classify(g_mask, mx, my, mz);
    if (z == GEOM_ZONE_DEM) return 0;
    if (z == GEOM_ZONE_INTERFACE) return 1;
    return 2;
}

static double plate_offset_by_phys(int phys_id, void *ctx)
{
    (void)ctx;
    if (phys_id == 5 && g_top) return g_top->cur_offset;
    if (phys_id == 4 && g_bot) return g_bot->cur_offset;
    return 0.0;
}

static int vtk_write_plate_dem_hits(const char *path)
{
    FILE *fp;
    int i, n = 0, which;
    PlateContact *ps[2];
    if (!path) return -1;
    ps[0] = g_top;
    ps[1] = g_bot;
    for (which = 0; which < 2; ++which) {
        PlateContact *p = ps[which];
        double face_y;
        if (!p) continue;
        face_y = plate_contact_face_y(p);
        for (i = 0; i < sphere_num; ++i) {
            double y = sphere_y[i], R = sphere_radius[i], pen;
            if (sphere_motion_mode[i] != MOTION_FREE) continue;
            if (sphere_x[i] < p->x_lo || sphere_x[i] > p->x_hi) continue;
            if (p->normal_sign < 0)
                pen = (y + R) - face_y;
            else
                pen = face_y - (y - R);
            if (pen > -p->gap_tol) n++;
        }
    }
    fp = fopen(path, "w");
    if (!fp) return -1;
    fprintf(fp, "# vtk DataFile Version 3.0\nPlate-DEM contact hits\nASCII\n");
    fprintf(fp, "DATASET UNSTRUCTURED_GRID\nPOINTS %d double\n", n);
    if (n == 0) {
        fprintf(fp, "CELLS 0 0\nCELL_TYPES 0\n");
        fclose(fp);
        return 0;
    }
    for (which = 0; which < 2; ++which) {
        PlateContact *p = ps[which];
        double face_y;
        if (!p) continue;
        face_y = plate_contact_face_y(p);
        for (i = 0; i < sphere_num; ++i) {
            double y = sphere_y[i], R = sphere_radius[i], pen;
            if (sphere_motion_mode[i] != MOTION_FREE) continue;
            if (sphere_x[i] < p->x_lo || sphere_x[i] > p->x_hi) continue;
            if (p->normal_sign < 0)
                pen = (y + R) - face_y;
            else
                pen = face_y - (y - R);
            if (pen > -p->gap_tol)
                fprintf(fp, "%.8e %.8e %.8e\n",
                        sphere_x[i], sphere_y[i], sphere_z[i]);
        }
    }
    fprintf(fp, "CELLS %d %d\n", n, n * 2);
    for (i = 0; i < n; ++i) fprintf(fp, "1 %d\n", i);
    fprintf(fp, "CELL_TYPES %d\n", n);
    for (i = 0; i < n; ++i) fprintf(fp, "1\n");
    fprintf(fp, "POINT_DATA %d\n", n);
    fprintf(fp, "SCALARS plate_end int 1\nLOOKUP_TABLE default\n");
    for (which = 0; which < 2; ++which) {
        PlateContact *p = ps[which];
        double face_y;
        if (!p) continue;
        face_y = plate_contact_face_y(p);
        for (i = 0; i < sphere_num; ++i) {
            double y = sphere_y[i], R = sphere_radius[i], pen;
            if (sphere_motion_mode[i] != MOTION_FREE) continue;
            if (sphere_x[i] < p->x_lo || sphere_x[i] > p->x_hi) continue;
            if (p->normal_sign < 0)
                pen = (y + R) - face_y;
            else
                pen = face_y - (y - R);
            if (pen > -p->gap_tol)
                fprintf(fp, "%d\n", which);
        }
    }
    fclose(fp);
    return 0;
}

static void vtk_ad_dump(int step)
{
    char path[640];
    vtk_timeline_write_beam(OUT_DIR, step, 1, g_x0, g_y0, g_z0);
    if (g_plates.tet_num > 0) {
        snprintf(path, sizeof(path), "%s/vtk/Plate_step_%06d.vtk", OUT_DIR, step);
        vtk_write_rigid_plates(path, &g_plates, plate_offset_by_phys, NULL);
    }
    snprintf(path, sizeof(path), "%s/vtk/PlateHit_step_%06d.vtk", OUT_DIR, step);
    vtk_write_plate_dem_hits(path);
}

int main(int argc, char **argv)
{
    GeometryExtractConfig gcfg;
    ProtoGeometryContext gctx;
    GeometryMask mask;
    PackingBox box;
    PlateFacePair plates;
    ParticlePackReport prep;
    ProtoBody bodies[PROTO_MAX_BODY];
    int n_body = 0;
    PlateContact top, bottom;
    CouplingWallOps wall;
    int *tet_phys = NULL;
    int n_proxy = 0, n_free = 0, n_attach = 0;
    int counts[4];
    int step, broken0, broken_end, event_count = 0, n_new;
    int fail_nan = 0;
    int first_id = -1, first_step = -1, first_region = -1, first_type = -1;
    int have_vtk = 0, have_ev = 0;
    int vtk_steps[VTK_STEPS_CAP], n_vtk = 0;
    int dem_breaks = 0, iface_breaks = 0, other_breaks = 0;
    int cd_max = 0, first_contact_step = -1;
    int first_cd_dem_step = -1;
    int first_load_dem_step = -1;
    int first_load_fem_step = -1;
    int pass_plate_dem_first = 0;
    double peak_load = 0.0, peak_dem = 0.0, peak_fem = 0.0;
    double peak_pc_rms = 0.0, load = 0.0, load_dem = 0.0, load_fem = 0.0;
    double R_top = 0.0, R_bot = 0.0, imb_at_peak = 1.0;
    double R_top_at_peak = 0.0, R_bot_at_peak = 0.0;
    double fb_mx = 0.0, fb_my = 0.0, fb_mz = 0.0, fb_r = 0.0;
    double sum_abs_x = 0.0, max_abs_x = 0.0;
    int n_break_geo = 0, n_in_corridor = 0;
    double frac_corridor = 0.0;
    const double rho = 2000.0;
    const double mass = rho * g_pack_sp * g_pack_sp * g_pack_sp;
    const double E = 60.0e9, nu = 0.20;
    const double k_pc = E * SPACING;     /* AG1 freeze */
    const double kn_bond = E * SPACING;  /* AG1 freeze */
    int use_ag_geom = 0;
    FILE *hist, *ev, *rep, *gates, *metrics, *fb, *flayer, *fcross, *fcd;
    int pass_geom = 0, pass_contact = 0, pass_pc = 0, pass_never = 0;
    int pass_pp = 0, pass_first = 0, pass_crack = 0, pass_react = 0;
    int m1 = 0, m2 = 0, m3 = 0; /* 1=PASS 0=FAIL; m3 may stay 0=INCOMPLETE */
    int m3_status = 0; /* 0=INCOMPLETE 1=PASS 2=FAIL */
    int stop_step = STEPS;
    int sampled_fb = 0;
    flayer = NULL;
    fcross = NULL;
    fcd = NULL;

    if (parse_phase_ad_args(argc, argv) != 0)
        return 2;
    if (g_af3 || g_af9)
        stop_step = AF3_SMOKE_STEPS;
    if (g_af181 || g_af182)
        stop_step = STEPS;
    use_ag_geom = (g_ag1 || g_ag2 || g_at1 || g_at2 || g_ar1 || g_ar3 || g_ar3b ||
                  g_as0 || g_as1 || g_af1 || g_af2 || g_af3 || g_af4 || g_af5 ||
                  g_af6 || g_af7 || g_af8 || g_af9 || g_af10 || g_af11 || g_af12 || g_af13 || g_af14 || g_af15 || g_af16 || g_af17 || g_af18 || g_af181 || g_af182 || g_af19g || g_af20 || g_af21 || g_af22 || g_akm1 || g_akm2);

    printf("[PhaseAD] case=%s fixed_O1 AD-joint-boundary y_center=%d force_channel=%d\n",
           g_case_label, g_y_center, g_force_channel);
    printf("[PhaseAD] OUT=%s | kn=%.3e Ft=%.1e | joint C2+spring BOUNDARY_STATE (no retune)\n",
           OUT_DIR, kn_bond, FT_BREAK);
    ensure_dirs();

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0) return 1;
    tet_phys = (int *)malloc(sizeof(int) * 32768);
    if (!tet_phys) { prototype_finalize(); return 1; }

    if (mesh_import_gmsh(MSH_PATH, FEM_SPECIMEN_IDS, 2, tet_phys) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    g_tet_phys = tet_phys;
    if (mesh_import_rigid_display(MSH_PATH, PLATE_PHYS_IDS, 2, &g_plates) != 0) {
        printf("[PhaseAD] WARN: plate display mesh not loaded (VTK Plate_* skipped)\n");
        rigid_display_clear(&g_plates);
    }
    {
        int i;
        g_x0 = (double *)malloc(sizeof(double) * (size_t)node_num);
        g_y0 = (double *)malloc(sizeof(double) * (size_t)node_num);
        g_z0 = (double *)malloc(sizeof(double) * (size_t)node_num);
        if (!g_x0 || !g_y0 || !g_z0) {
            free(g_x0); free(g_y0); free(g_z0);
            free(tet_phys); prototype_finalize(); return 1;
        }
        for (i = 0; i < node_num; ++i) {
            g_x0[i] = node_x[i];
            g_y0[i] = node_y[i];
            g_z0[i] = node_z[i];
        }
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

    if (geometry_extract_from_mesh(&gcfg, &gctx) != 0) {
        free(g_x0); free(g_y0); free(g_z0);
        free(tet_phys); prototype_finalize(); return 1;
    }
    /* AG1/AG2: expand pack box to disk max AABB ±Rd (not mesh AABB). */
    if (use_ag_geom) {
        double cx = gctx.center[0], cy = gctx.center[1];
        double Rd = gctx.Rd > 0.0 ? gctx.Rd : RD_META;
        double zt = (gctx.thickness > 0.0) ? gctx.thickness : SPACING;
        gctx.pack_xmin = cx - Rd;
        gctx.pack_xmax = cx + Rd;
        gctx.pack_ymin = cy - Rd;
        gctx.pack_ymax = cy + Rd;
        gctx.pack_zmin = gctx.center[2] - 0.5 * zt;
        gctx.pack_zmax = gctx.center[2] + 0.5 * zt;
        printf("[PhaseAG] %s pack box = disk AABB ±Rd "
               "x=[%.6g,%.6g] y=[%.6g,%.6g] (mesh AABB was y=[%.6g,%.6g]) "
               "pack_sp=%.4g pack_R=%.4g\n",
               g_case_label,
               gctx.pack_xmin, gctx.pack_xmax, gctx.pack_ymin, gctx.pack_ymax,
               gctx.ymin, gctx.ymax, g_pack_sp, g_pack_R);
    }
    if (geometry_packing_box(&gctx, &box) != 0 ||
        geometry_mask_brazilian_strip(&gctx, g_band_half, g_iface_half, &mask) != 0 ||
        sphere_generate_in_box(&box, g_pack_R, mass, g_pack_sp, PACK_SCHEME_SC) != 0) {
        free(g_x0); free(g_y0); free(g_z0);
        free(tet_phys); prototype_finalize(); return 1;
    }
    if (use_ag_geom) {
        if (sphere_clip_to_geometry_r_tol(&gctx) != 0) {
            free(g_x0); free(g_y0); free(g_z0);
            free(tet_phys); prototype_finalize(); return 1;
        }
        if (sphere_clip_to_mask_r_tol(&mask,
                (1 << GEOM_ZONE_DEM) | (1 << GEOM_ZONE_INTERFACE)) != 0) {
            free(g_x0); free(g_y0); free(g_z0);
            free(tet_phys); prototype_finalize(); return 2;
        }
        if (g_af20 || g_af21 || g_af22) {
            if (sphere_clip_polar_except_band(af12_y_int(), g_band_half) != 0) {
                free(g_x0); free(g_y0); free(g_z0);
                free(tet_phys); prototype_finalize(); return 2;
            }
        } else if (g_af12 || g_af13 || g_af14 || g_af15 || g_af17 || g_af18 || g_af181 || g_af182 || g_af19g) {
            if (sphere_clip_abs_y_le(af12_y_int()) != 0) {
                free(g_x0); free(g_y0); free(g_z0);
                free(tet_phys); prototype_finalize(); return 2;
            }
        }
    } else {
        if (sphere_clip_to_geometry(&gctx) != 0) {
            free(g_x0); free(g_y0); free(g_z0);
            free(tet_phys); prototype_finalize(); return 1;
        }
        if (sphere_clip_to_mask(&mask,
                (1 << GEOM_ZONE_DEM) | (1 << GEOM_ZONE_INTERFACE)) != 0) {
            free(g_x0); free(g_y0); free(g_z0);
            free(tet_phys); prototype_finalize(); return 2;
        }
    }
    g_mask = &mask;
    /* Phase O ONLY: optional y-centering to equalize plate gaps (before host/PC). */
    {
        FILE *gapf;
        write_plate_gap_report(out_subpath("/report/plate_gap_before.csv"));
        if (g_y_center) {
            g_y_shift = apply_sphere_y_center();
            printf("[PhaseAD] applied y_shift=%.6e (equalize top/bot plate gaps)\n",
                   g_y_shift);
        } else {
            g_y_shift = 0.0;
            printf("[PhaseAD] y_center OFF (G0 baseline)\n");
        }
        write_plate_gap_report(out_subpath("/report/plate_gap_after.csv"));
        gapf = fopen(out_subpath("/report/y_center.csv"), "w");
        if (gapf) {
            fprintf(gapf, "metric,value\n");
            fprintf(gapf, "label,%s\n", g_case_label);
            fprintf(gapf, "y_center_enable,%d\n", g_y_center);
            fprintf(gapf, "y_shift,%.16e\n", g_y_shift);
            fprintf(gapf, "band_half,%.8e\n", g_band_half);
            fclose(gapf);
        }
    }
    if (g_ar10g)
        apply_ar10g_row_stagger();
    if (g_ar14g)
        apply_ar14g_dx_dy();
    particle_pack_verify(&prep, 1.0e-12);
    g_pack_overlap_pairs = prep.overlap_pairs;
    g_pack_min_lambda = prep.min_lambda;
    particle_pack_write_report(&prep, out_subpath("/report/particle_pack.csv"));
    sphere_mask_zone_census(&mask, counts);

    /* NO Proxy shell �?all FREE */
    {
        int i;
        for (i = 0; i < sphere_num; ++i) {
            sphere_motion_mode[i] = MOTION_FREE;
            sphere_region[i] = REGION_DEM;
        }
    }
    if (g_af20) {
        double y_row0 = af19g_first_row_y();
        printf("[PhaseAF20] keep polar DEM in band; no s-lift y_row0=%.6f\n",
               y_row0);
    }
    n_proxy = count_proxy();
    n_free = sphere_num;

    if (geometry_plate_faces(&gctx, &plates) != 0 ||
        sphere_find_host_tet() != 0) {
        free(g_x0); free(g_y0); free(g_z0);
        free(tet_phys); prototype_finalize(); return 1;
    }

    n_attach = build_pc_attachments(k_pc);
    if (g_af14 || g_af15 || g_af17 || g_af18 || g_af181 || g_af182) {
        int n_move = apply_af14_attach_bulge();
        if (g_af14) g_af14_n_move = n_move;
        if (g_af15) g_af15_n_move = n_move;
        if (sphere_find_host_tet() != 0) {
            free(g_x0); free(g_y0); free(g_z0);
            free(tet_phys); prototype_finalize(); return 1;
        }
        n_attach = build_pc_attachments(k_pc);
    }
    printf("[PhaseAD] n_sphere=%d n_proxy=%d n_face=%d n_attach=%d far=%d\n",
           sphere_num, n_proxy, g_nface, n_attach, counts[GEOM_ZONE_FAR_FEM]);

    proto_sphere_radius = g_pack_R;
    proto_bond_policy = BOND_POLICY_CONTACT;
    /* gap_tol absolute freeze at AG1 (1e-6 * R_SPHERE); rcut scales with pack_sp */
    proto_bond_gap_tol = 1.0e-6 * R_SPHERE;
    proto_bond_rcut = g_pack_sp * 1.42;
    proto_pp_interaction_law = PP_LAW_BOND_LED;
    proto_pp_state_contact_policy = PP_STATE_CONTACT_NEVER;
    proto_pp_contact_consume_table = 1;
    bond_num = 0;

    /* Y0/Y1 discovery BEFORE Builder (needs attach marks) */
    if (run_phase_ad_discovery() != 0) {
        free(g_x0); free(g_y0); free(g_z0);
        free(tet_phys); prototype_finalize();
        return 1;
    }

    if (build_product_pp_chain() != 0 || bond_create() != 0) {
        free(g_x0); free(g_y0); free(g_z0);
        free(tet_phys); prototype_finalize(); return 1;
    }
    printf("[PhaseAD] chain n_cand=%d n_bond=%d n_contact=%d "
           "consume_table=%d state=%d\n",
           g_n_cand_geom, bond_num, g_n_contact_built,
           proto_pp_contact_consume_table, proto_pp_state_contact_policy);
    set_bond_kn(E * SPACING);
    set_bond_ft_domain();
    {
        int b, nact = 0;
        for (b = 0; b < bond_num; ++b)
            if (bond_active[b] == BOND_ACTIVE) nact++;
        g_n_bond_active = nact;
        printf("[PhaseAD] bonds active=%d fail_no_alt=%d topo_only=%d\n",
               nact, g_fail_no_alt, g_topo_only);
    }
broken0 = count_broken();

    body_registry_br15(bodies, &n_body);
    memset(&top, 0, sizeof(top));
    top.name = bodies[1].name; top.body_id = bodies[1].id;
    top.normal_sign = -1;
    top.face_y0 = plates.top_face_y0;
    top.kn = E * SPACING;
    top.x_lo = plates.x_lo; top.x_hi = plates.x_hi;
    top.gap_tol = 0.0;
    plate_contact_set_ramp(&top, -U_MAX, T_RAMP);

    memset(&bottom, 0, sizeof(bottom));
    bottom.name = bodies[2].name; bottom.body_id = bodies[2].id;
    bottom.normal_sign = 1;
    bottom.face_y0 = plates.bot_face_y0;
    bottom.kn = E * SPACING;
    bottom.x_lo = plates.x_lo; bottom.x_hi = plates.x_hi;
    bottom.gap_tol = 0.0;
    plate_contact_set_ramp(&bottom, +U_MAX, T_RAMP);

    g_top = &top; g_bot = &bottom;
    memset(&wall, 0, sizeof(wall));
    wall.advance = plates_advance;
    wall.apply_fem = plates_apply_fem;
    wall.apply_dem = plates_apply_dem;

    fem_set_material(E, nu, rho);
    fem_set_damping(200.0);
    if (fem_setup_from_current_mesh() != 0) {
        free(g_x0); free(g_y0); free(g_z0);
        free(tet_phys); prototype_finalize(); return 1;
    }

    proto_dt = DT_LOAD;
    proto_time = 0.0;
    coupling_set_time_mode(COUPLING_TIME_SYNC);

    proto_pc_projection_enable = 1;
    /* Phase T: fixed O1 C2 with load form T0/T1/T2. */
    proto_pc_force_channel_enable = 1;
    proto_pc_force_channel_k = k_pc;
    proto_pc_force_channel_form = g_load_form;
    if (pc_force_channel_capture_B0() != 0) {
        fprintf(stderr, "[PhaseAD] capture_B0 failed\n");
        free(g_x0); free(g_y0); free(g_z0);
        free(tet_phys); prototype_finalize(); return 1;
    }
    capture_sphere_x0_and_attach();
    apply_af5_c01_never();
    apply_af6_attach_never();
    if (g_wide_ready && (g_topo_only || g_fail_no_alt || g_y_stage < 3)) {
        hop_on_cands(&g_wide);
        audit_wide(&g_wide);
    }
    if (g_ar3b) {
        if (ar3b_add_within1_horiz() != 0) {
            fprintf(stderr, "[PhaseAR3B] add within1 horiz failed\n");
            free(g_x0); free(g_y0); free(g_z0);
            free(tet_phys); prototype_finalize();
            return 1;
        }
    }
    dump_bond_topology();
    if (g_at1)
        dump_at_step0_census();
    if (g_at2)
        dump_at2_y2_audit();
    if (g_ar1)
        dump_ar_topo_step0();
    if (g_ar4)
        dump_ar4_topo_step0();
    if (g_ar5)
        dump_ar5_topo_step0();
    if (g_ar6g0)
        dump_ar6g0_step0();
    if (g_ar6m)
        dump_ar6m_topo_step0();
    if (g_ar7)
        dump_ar7_topo_step0();
    if (g_ar8)
        dump_ar8_topo_step0();
    if (g_ar9g)
        dump_ar9g_step0();
    if (g_ar10g)
        dump_ar10g_step0();
    if (g_ar14g)
        dump_ar14g_step0();
    if (g_ar11)
        dump_ar11_topo_step0();
    if (g_ar3)
        dump_ar3_topo_step0();
    if (g_ar3b)
        dump_ar3b_topo_step0();
    if (g_as0 || g_as1)
        dump_as0_lattice();
    mark_aj_c01_down();
    ak1_bind_nearest_nodes();
    if (g_af4)
        dump_af4_step0();
    dump_af7_open_hist();
    dump_af8_open_hist();
    dump_af9_open_hist();
    dump_af10_open_hist();
    dump_af11_open_hist();
    dump_af12_open_hist();
    dump_af14_open_hist();
    dump_af20_open_hist();
    dump_af21_open_hist();
    dump_af15_open_hist();
    dump_af181_open_hist();
    if (g_af181 || g_af182)
        af181_build_sphere_fem_map();
    if (g_af13)
        run_af13_scan();
    if (g_af16)
        run_af16_scan();
    if (g_af17)
        dump_af17_step0();
    if (g_af18)
        dump_af18_step0();
    if (g_af19g)
        run_af19g_scan();
    if (g_al1) {
        if (pc_c4_hop1_bind(g_hop, g_sx0, g_sy0, sphere_num) != 0) {
            fprintf(stderr, "[PhaseAL] C4 hop1 bind failed\n");
            free(g_x0); free(g_y0); free(g_z0);
            free(tet_phys); prototype_finalize();
            return 1;
        }
    }
    printf("[PhaseAD] C2 ON form=T%d joint_mode=%d k_ch=%.3e n_attach=%d proxy_gate=%d\n",
           g_load_form, proto_pc_joint_boundary_mode, proto_pc_force_channel_k,
           n_attach, pc_force_channel_proxy_gate());
    vtk_set_sphere_ref(g_sx0, g_sy0, g_sz0, g_hop);

    pass_geom = (n_proxy == 0 && counts[GEOM_ZONE_FAR_FEM] == 0 &&
                 counts[GEOM_ZONE_DEM] > 0 && n_attach > 0 &&
                 prep.overlap_pairs == 0);

    hist = fopen(out_subpath("/curve/force_displacement.csv"), "w");
    if (hist)
        fprintf(hist, "step,time,disp,load,load_dem,load_fem,R_top,R_bot,"
                      "broken,events,pc_rms,cd_top,cd_bot,pc_valid,"
                      "sigma_t_eq\n");
    flayer = fopen(out_subpath("/report/hop_layer.csv"), "w");
    if (flayer)
        fprintf(flayer,
                "step,time,load,c2_sum_abs_fx,c2_mean_ax,"
                "hop,n,n_center,fx_mean,ax_mean,vx_out_mean,ux_out_mean,abs_ux_mean,r_mean\n");
    fcross = fopen(out_subpath("/report/hop_cross_bond.csv"), "w");
    if (fcross)
        fprintf(fcross,
                "step,time,load,edge,n,du_axial_mean,fn_mean,eng_mean,n_sep,n_app,n_zero\n");
    fcd = NULL;
    if (g_ag1) {
        fcd = fopen(out_subpath("/report/cd_timeline.csv"), "w");
        if (fcd)
            fprintf(fcd,
                    "step,time,load,c01_net,n_c01,n_c01_comp,n_c01_ten,"
                    "cross12_horiz_max_fn,cross12_horiz_max_bond,"
                    "n_cross12_horiz,n_cross12_horiz_ten,"
                    "hop1_ux_out,hop2_ux_out,center_ux_out\n");
        printf("[PhaseAG] AG1 C→D timeline ON every=%d (cd_timeline.csv)\n",
               AG1_CD_SAMPLE_EVERY);
    }
    ev = fopen(out_subpath("/events/bond_break.csv"), "w");
    if (ev) {
        have_ev = 1;
        fprintf(ev, "step,time,bond_id,bond_type,region,mx,my,mz,r,abs_x\n");
    }

    vtk_ad_dump(0);
    have_vtk = 1;
    vtk_steps[n_vtk++] = 0;

    if (g_at2) {
        printf("[PhaseAT2] step0 Y2 audit done — skip load loop (no repair)\n");
        goto after_load_loop;
    }
    if (g_as0) {
        printf("[PhaseAS0] step0 lattice audit done — skip load (diag only)\n");
        goto after_load_loop;
    }
    if (g_as1) {
        printf("[PhaseAS1] step0 L0/L1 geom/topo done — skip load "
               "(no M2/force)\n");
        goto after_load_loop;
    }
    if (g_ar3 && g_ar3_need_geom) {
        FILE *fv = fopen(out_subpath("/report/ar3_verdict.csv"), "w");
        if (fv) {
            fprintf(fv, "metric,value\n");
            fprintf(fv, "L1_pass,0\n");
            fprintf(fv, "L2_pass,0\n");
            fprintf(fv, "L3_pass,0\n");
            fprintf(fv, "mechanism_verdict,AR3_NEED_GEOM_HORIZ_W1\n");
            fprintf(fv, "wide_w1_near_horiz,%d\n", g_ar3_n_w1h_wide);
            fprintf(fv, "M2_judged,NO\n");
            fprintf(fv, "note,no_AR3B_auto_no_load\n");
            fclose(fv);
        }
        printf("[PhaseAR3] NEED_GEOM_HORIZ_W1 — skip load (no AR3-B)\n");
        goto after_load_loop;
    }
    if (g_ar3b && g_ar3b_n_added == 0) {
        FILE *fv = fopen(out_subpath("/report/ar3b_verdict.csv"), "w");
        if (fv) {
            fprintf(fv, "metric,value\n");
            fprintf(fv, "L1_pass,0\n");
            fprintf(fv, "mechanism_verdict,AR3B_NO_PAIR_FOUND\n");
            fprintf(fv, "n_added,0\n");
            fprintf(fv, "M2_judged,NO\n");
            fclose(fv);
        }
        printf("[PhaseAR3B] NO_PAIR_FOUND — skip load (no lambda widen)\n");
        goto after_load_loop;
    }


    if (g_ar5 && g_ar5_unexpected_c12) {
        FILE *fv = fopen(out_subpath("/report/ar5_verdict.csv"), "w");
        if (fv) {
            fprintf(fv, "metric,value\n");
            fprintf(fv, "mechanism_verdict,AR5_UNEXPECTED_C12\n");
            fprintf(fv, "FBD_closed,0\n");
            fprintf(fv, "M2_judged,NO\n");
            fprintf(fv, "note,stop_no_load\n");
            fclose(fv);
        }
        printf("[PhaseAR5] UNEXPECTED_C12 — skip load (do not interpret)\n");
        goto after_load_loop;
    }


    if (g_ar6g0) {
        printf("[PhaseAR6G0] step0 topology scan done — skip load\n");
        goto after_load_loop;
    }
    if (g_ar9g) {
        printf("[PhaseAR9G] step0 inward-candidate census done — skip load\n");
        goto after_load_loop;
    }
    if (g_ar10g) {
        printf("[PhaseAR10G] step0 stagger scan done — skip load\n");
        goto after_load_loop;
    }
    if (g_ar14g) {
        printf("[PhaseAR14G] step0 signed-Fx scan done — skip load\n");
        goto after_load_loop;
    }
    if (g_af19g) {
        vtk_ad_dump(0);
        printf("[PhaseAF19G] step0 arc scan done — skip load\n");
        goto after_load_loop;
    }
    if (g_af22) {
        dump_af22_step0();
        vtk_ad_dump(0);
        printf("[PhaseAF22] step0 polar-band keep done — skip load\n");
        goto after_load_loop;
    }

    for (step = 0; step <= STEPS; ++step) {
        double pc_rms;
        int pc_ok;
        coupling_step(&wall, dem_damp, 0.98);
        ak1_apply_hop1_fem_ux();
        apply_ar16a_hop2_follow();
        apply_ar18a_hop1_uy0();
        apply_ar18b_hop2_uy0();
        apply_ar18c_hop3_uy0();
        apply_akm1_mode_i_field();
        if (g_af3 || g_af9 || g_af181 || g_af182)
            n_new = 0;
        else
            n_new = bond_check_break(step);
        if (n_new < 0) n_new = 0;

        /* log breaks with region */
        if (ev) {
            int b;
            for (b = 0; b < bond_num; ++b) {
                int reg;
                double mx, my, mz, r, ax;
                if (bond_break_step[b] != step) continue;
                reg = classify_break_region(b);
                bond_midpoint(b, &mx, &my, &mz, &r);
                ax = fabs(mx);
                fprintf(ev, "%d,%.8e,%d,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                        step, proto_time, b, bond_type_of(b), reg,
                        mx, my, mz, r, ax);
                event_count++;
                if (reg == 0) dem_breaks++;
                else if (reg == 1) iface_breaks++;
                else other_breaks++;
                sum_abs_x += ax;
                if (ax > max_abs_x) max_abs_x = ax;
                n_break_geo++;
                if (ax <= CRACK_X_CORRIDOR) n_in_corridor++;
            }
        } else {
            event_count += n_new;
        }

        if (first_id < 0) {
            int b;
            for (b = 0; b < bond_num; ++b) {
                if (bond_break_step[b] == step) {
                    first_id = b;
                    first_step = step;
                    first_type = bond_type_of(b);
                    first_region = classify_break_region(b);
                    bond_midpoint(b, &fb_mx, &fb_my, &fb_mz, &fb_r);
                    stop_step = step + EARLY_AFTER_FIRST_BREAK;
                    if (stop_step > STEPS) stop_step = STEPS;
                    /* AG1/AT1/AR1: stop at first_break */
                    if ((g_ag1 || g_at1 || g_ar1 || g_ar2 || g_ar3 || g_ar3b) &&
                        !g_af3 && !g_af6 && !g_af9)
                        stop_step = step;
                    if (g_af3 || g_af9)
                        stop_step = AF3_SMOKE_STEPS;
                    if (g_af6) {
                        stop_step = step;
                        if (stop_step < AF3_SMOKE_STEPS)
                            stop_step = AF3_SMOKE_STEPS;
                    }
                    printf("[PhaseAD] first_break bond=%d step=%d type=%d "
                           "region=%d r=%.4e r/Rd=%.3f (x,y)=(%.4e,%.4e)\n",
                           first_id, first_step, first_type, first_region,
                           fb_r, fb_r / RD_META, fb_mx, fb_my);
                    sampled_fb = 0; /* sample after load computed below */
                    vtk_ad_dump(step);
                    if (n_vtk < VTK_STEPS_CAP &&
                        (n_vtk == 0 || vtk_steps[n_vtk - 1] != step))
                        vtk_steps[n_vtk++] = step;
                    break;
                }
            }
        }

        if (any_sphere_nan()) {
            fail_nan = 1;
            fprintf(stderr, "[PhaseAD] NaN at step %d\n", step);
            break;
        }

        R_top = plate_contact_reaction_total(&top);
        R_bot = plate_contact_reaction_total(&bottom);
        load = plate_contact_load_avg(&top, &bottom);
        load_dem = 0.5 * (fabs(top.reaction_dem) + fabs(bottom.reaction_dem));
        load_fem = 0.5 * (fabs(top.reaction_fem) + fabs(bottom.reaction_fem));
        if (g_af4 && (step <= AF4_HIST_MAX || (first_id >= 0 && first_step == step)))
            sample_af4_hist(step, load);
        if (g_af7 && (first_id < 0 || first_step == step))
            sample_af7_hist(step, load);
        if (g_af8 && (first_id < 0 || first_step == step))
            sample_af8_hist(step, load, load_fem, load_dem, R_top, R_bot,
                            top.contacts_fem + bottom.contacts_fem,
                            top.contacts_dem + bottom.contacts_dem);
        if (g_af9 && (step % AF9_SAMPLE == 0 || step == AF9_FB_REF ||
                      step == AF3_SMOKE_STEPS || step == 0))
            sample_af9_hist(step, load, load_fem, load_dem, R_top, R_bot,
                            top.contacts_fem + bottom.contacts_fem,
                            top.contacts_dem + bottom.contacts_dem);
        if (g_af10 && (first_id < 0 || first_step == step))
            sample_af10_hist(step, load_dem, load_fem);
        if (g_af14 && (first_id < 0 || first_step == step))
            sample_af14_hist(step, load_dem, load_fem);
        if (g_af20) {
            int n_now = top.contacts_dem + bottom.contacts_dem;
            int first_c = (n_now > 0 && g_af20_n_contact_max == 0);
            if (step == 0 || first_c || (n_now > 0 && step % AF20_SAMPLE == 0) ||
                (first_id >= 0 && first_step == step) || step == stop_step)
                sample_af20_hist(step, load_dem, load_fem);
        }
        if (g_af21) {
            int n_now = top.contacts_dem + bottom.contacts_dem;
            int first_c = (n_now > 0 && !g_af21_dumped_c);
            if (step == 0 || first_c ||
                (first_id >= 0 && first_step == step) || step == stop_step) {
                dump_af21_chain(step);
                if (first_c)
                    g_af21_dumped_c = 1;
            }
        }
        if ((g_af181 || g_af182) && (step % (g_af182 ? AF182_SAMPLE : AF181_SAMPLE) == 0 ||
                        step == 0 ||
                        (g_af181 && first_load_dem_step >= 0 &&
                         step == first_load_dem_step + AF181_ELASTIC_AFTER) ||
                        (g_af182 && step == AF182_STOP_STEP)))
            sample_af181_hist(step, load, load_dem, load_fem);
        if (g_af15 && (first_id < 0 || first_step == step))
            sample_af15_hist(step, load_dem);
        if (g_af11 && (first_id < 0 || first_step == step))
            sample_af11_hist(step, load_dem);
        if (g_af12 && step == 0)
            dump_af12_step0(step, load_dem, load_fem);
        pc_rms = pc_force_rms();
        if (pc_rms > peak_pc_rms) peak_pc_rms = pc_rms;
        if (top.contacts_dem + bottom.contacts_dem > cd_max)
            cd_max = top.contacts_dem + bottom.contacts_dem;
        if (first_contact_step < 0 &&
            (top.contacts_dem + bottom.contacts_dem) > 0)
            first_contact_step = step;
        if (first_cd_dem_step < 0 &&
            (top.contacts_dem + bottom.contacts_dem) > 0)
            first_cd_dem_step = step;
        if (first_load_dem_step < 0 && load_dem > 1.0e-12)
            first_load_dem_step = step;
        if (first_load_fem_step < 0 && load_fem > 1.0e-12)
            first_load_fem_step = step;

        if (load > peak_load) {
            peak_load = load;
            R_top_at_peak = R_top;
            R_bot_at_peak = R_bot;
        }
        if (load_dem > peak_dem) peak_dem = load_dem;
        if (load_fem > peak_fem) peak_fem = load_fem;

        pc_ok = (pc_attach_verify_never_broken() == 0);

        proto_time += proto_dt;

        if (step > 0 && vtk_timeline_want(step, STEPS, VTK_EVERY) &&
            (first_id < 0 || step <= first_step + VTK_AFTER_BREAK)) {
            vtk_ad_dump(step);
            have_vtk = 1;
            if (n_vtk < VTK_STEPS_CAP &&
                (n_vtk == 0 || vtk_steps[n_vtk - 1] != step))
                vtk_steps[n_vtk++] = step;
        }

        if (step % SAMPLE_EVERY == 0 || step == STEPS || step == stop_step) {
            if (hist)
                fprintf(hist, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                              "%d,%d,%.8e,%d,%d,%d,%.8e\n",
                        step, proto_time, fabs(top.cur_offset), load, load_dem,
                        load_fem, R_top, R_bot, count_broken(), event_count,
                        pc_rms, top.contacts_dem, bottom.contacts_dem, pc_ok,
                        sigma_t_eq(load));
        }

        if ((flayer || fcross) &&
            (step % CHAIN_SAMPLE_EVERY == 0 || step == STEPS ||
             step == stop_step ||
             (first_id >= 0 && first_step == step && !sampled_fb))) {
            sample_hop_propagation(flayer, fcross, step, load);
            if (first_id >= 0 && first_step == step && !sampled_fb) {
                dump_attach_hop1_audit(step, load);
                dump_force_matrix(step, load);
                dump_phase_ad_ledger(step, load);
                dump_ad_mech_ledger(step, load);
                dump_c01_du_projection(step, load);
                if (g_at1)
                    dump_at_du_counterfactual(step, load);
                if (g_ar1)
                    dump_ar_fb_verdict(step, load, first_id,
                                      (RD_META > 0.0) ? (fb_r / RD_META) : 0.0);
                if (g_ar4)
                    dump_ar4_fb_verdict(step, load, first_id,
                                       (RD_META > 0.0) ? (fb_r / RD_META) : 0.0);
                if (g_ar5)
                    dump_ar5_fb_fbd(step, load, first_id,
                                   (RD_META > 0.0) ? (fb_r / RD_META) : 0.0);
                if (g_ar6m)
                    dump_ar6m_fb_verdict(step, load, first_id,
                                        (RD_META > 0.0) ? (fb_r / RD_META) : 0.0);
                if (g_ar7)
                    dump_ar7_fb_diag(step, load, first_id,
                                    (RD_META > 0.0) ? (fb_r / RD_META) : 0.0);
                if (g_ar8)
                    dump_ar8_fb_diag(step, load, first_id,
                                    (RD_META > 0.0) ? (fb_r / RD_META) : 0.0);
                if (g_ar11)
                    dump_ar11_fb_diag(step, load, first_id,
                                    (RD_META > 0.0) ? (fb_r / RD_META) : 0.0);
                if (g_ar12)
                    dump_ar12_fb_diag(step, load, first_id,
                                    (RD_META > 0.0) ? (fb_r / RD_META) : 0.0);
                if (g_ar13)
                    dump_ar13_fb_diag(step, load, first_id,
                                    (RD_META > 0.0) ? (fb_r / RD_META) : 0.0);
                if (g_ar15 || g_ar16a)
                    dump_ar15_fb_diag(step, load, first_id,
                                    (RD_META > 0.0) ? (fb_r / RD_META) : 0.0);
                if (g_ar17)
                    dump_ar17_fb_diag(step, load, first_id,
                                    (RD_META > 0.0) ? (fb_r / RD_META) : 0.0);
                if (g_ar18a && !g_ar18b)
                    dump_ar18a_fb_diag(step, load, first_id,
                                    (RD_META > 0.0) ? (fb_r / RD_META) : 0.0);
                if (g_ar18b && !g_ar18c)
                    dump_ar18b_fb_diag(step, load, first_id,
                                    (RD_META > 0.0) ? (fb_r / RD_META) : 0.0);
                if (g_ar18c)
                    dump_ar18c_fb_diag(step, load, first_id,
                                    (RD_META > 0.0) ? (fb_r / RD_META) : 0.0);
                if (g_akm1)
                    dump_akm1_fb_diag(step, load, first_id,
                                    (RD_META > 0.0) ? (fb_r / RD_META) : 0.0);
                if (g_akm2)
                    dump_akm2_fb_diag(step, load, first_id,
                                    (RD_META > 0.0) ? (fb_r / RD_META) : 0.0);
                if (g_af1)
                    dump_af1_fb_diag(step, load, first_id,
                                    (RD_META > 0.0) ? (fb_r / RD_META) : 0.0);
                if (g_af2)
                    dump_af2_fb_diag(step, load, first_id,
                                    (RD_META > 0.0) ? (fb_r / RD_META) : 0.0);
                if (g_af4)
                    dump_af4_fb_diag(step, load, first_id,
                                    (RD_META > 0.0) ? (fb_r / RD_META) : 0.0);
                if (g_af5)
                    dump_af5_fb_diag(step, load, first_id,
                                    (RD_META > 0.0) ? (fb_r / RD_META) : 0.0);
                if (g_af6)
                    dump_af6_fb_diag(step, load, first_id,
                                    (RD_META > 0.0) ? (fb_r / RD_META) : 0.0);
                if (g_af7)
                    dump_af7_fb_diag(step, load, first_id,
                                    (RD_META > 0.0) ? (fb_r / RD_META) : 0.0);
                if (g_af8)
                    dump_af8_fb_diag(step, load, load_fem, load_dem);
                if (g_af10)
                    dump_af10_fb_diag(step, load, load_fem, load_dem, first_id,
                                     (RD_META > 0.0) ? (fb_r / RD_META) : 0.0);
                if (g_af11)
                    dump_af11_fb_diag(step, load, load_fem, load_dem, first_id,
                                     (RD_META > 0.0) ? (fb_r / RD_META) : 0.0);
                if (g_af14)
                    dump_af14_fb_diag(step, load, load_fem, load_dem, first_id,
                                     (RD_META > 0.0) ? (fb_r / RD_META) : 0.0);
                if (g_af20)
                    dump_af20_verdict(step, load_dem, load_fem, first_id,
                                     first_region);
                if (g_af21)
                    dump_af21_verdict(step, load_dem, load_fem);
                if (g_af15)
                    dump_af15_fb_diag(step, load_dem, first_id,
                                     (RD_META > 0.0) ? (fb_r / RD_META) : 0.0);
                if (g_ar2)
                    dump_ar2_hop12(step, load);
                if (g_ar3)
                    dump_ar3_fb_verdict(step, load, first_id,
                                       (RD_META > 0.0) ? (fb_r / RD_META) : 0.0);
                if (g_ar3b)
                    dump_ar3b_fb_verdict(step, load, first_id,
                                        (RD_META > 0.0) ? (fb_r / RD_META) : 0.0);
                dump_ad_gates(step, load);
                dump_v_center(step, load);
                sampled_fb = 1;
            }
        }

        /* AG1: dense C→D timeline until first_break (inclusive) */
        if (fcd && first_id < 0 &&
            (step % AG1_CD_SAMPLE_EVERY == 0 || step == 0))
            sample_cd_timeline(fcd, step, load);
        if (fcd && first_id >= 0 && first_step == step)
            sample_cd_timeline(fcd, step, load);

        if (step % PRINT_EVERY == 0)
            printf("[PhaseAD] step=%d load=%.3e broken=%d pc_rms=%.3e cd=%d\n",
                   step, load, count_broken(), pc_rms, cd_max);

        if (g_af5 && step == AF3_SMOKE_STEPS)
            dump_af5_fb_diag(step, load, first_id,
                             (first_id >= 0 && RD_META > 0.0)
                             ? (fb_r / RD_META) : 0.0);
        if (g_af6 && step == AF3_SMOKE_STEPS)
            dump_af6_fb_diag(step, load, first_id,
                             (first_id >= 0 && RD_META > 0.0)
                             ? (fb_r / RD_META) : 0.0);
        if ((g_af5 || g_af6 || g_af7 || g_af8 || g_af10 || g_af11 || g_af14 || g_af15 || g_af20 || g_af21) && first_id >= 0 && step >= stop_step)
            break;
        if (g_af3 && step >= stop_step) {
            dump_af3_elastic_diag(step, load);
            dump_af3_attach_ledger(step);
            break;
        }
        if (g_af9 && step >= stop_step)
            break;
        if (g_af12 && step >= 0) {
            break;
        }
        if (g_af13 && step >= 0)
            break;
        if (g_af16 && step >= 0)
            break;
        if (g_af17 && step >= 0)
            break;
        if (g_af18 && step >= 0)
            break;
        if (g_af19g && step >= 0)
            break;
        if (g_af181 && first_load_dem_step >= 0 &&
            step >= first_load_dem_step + AF181_ELASTIC_AFTER)
            break;
        if (g_af182 && step >= AF182_STOP_STEP)
            break;
    }

after_load_loop:
    if (g_af5 && !sampled_fb)
        dump_af5_fb_diag(step, load, first_id,
                         (RD_META > 0.0) ? (fb_r / RD_META) : 0.0);
    if (g_af6 && !sampled_fb)
        dump_af6_fb_diag(step, load, first_id,
                         (RD_META > 0.0) ? (fb_r / RD_META) : 0.0);
    if (g_af7 && !sampled_fb)
        dump_af7_fb_diag(step, load, first_id,
                         (RD_META > 0.0) ? (fb_r / RD_META) : 0.0);
    if (g_af8 && !sampled_fb)
        dump_af8_fb_diag(step, load, load_fem, load_dem);
    if (g_af10 && !sampled_fb)
        dump_af10_fb_diag(step, load, load_fem, load_dem, first_id,
                         (RD_META > 0.0) ? (fb_r / RD_META) : 0.0);
    if (g_af11 && !sampled_fb)
        dump_af11_fb_diag(step, load, load_fem, load_dem, first_id,
                         (RD_META > 0.0) ? (fb_r / RD_META) : 0.0);
    if (g_af14 && !sampled_fb)
        dump_af14_fb_diag(step, load, load_fem, load_dem, first_id,
                         (RD_META > 0.0) ? (fb_r / RD_META) : 0.0);
    if (g_af20 && !sampled_fb)
        dump_af20_verdict(step, load_dem, load_fem, first_id, first_region);
    if (g_af21 && !sampled_fb) {
        dump_af21_chain(step);
        dump_af21_verdict(step, load_dem, load_fem);
    }
    if (g_af15 && !sampled_fb)
        dump_af15_fb_diag(step, load_dem, first_id,
                         (RD_META > 0.0) ? (fb_r / RD_META) : 0.0);
    if (g_af9)
        dump_af9_end_diag(step, load, load_fem, load_dem);
    if (hist) fclose(hist);
    if (g_af4_hist) { fclose(g_af4_hist); g_af4_hist = NULL; }
    if (g_af7_hist) { fclose(g_af7_hist); g_af7_hist = NULL; }
    if (g_af8_hist) { fclose(g_af8_hist); g_af8_hist = NULL; }
    if (g_af9_hist) { fclose(g_af9_hist); g_af9_hist = NULL; }
    if (g_af9_share) { fclose(g_af9_share); g_af9_share = NULL; }
    if (g_af10_share) { fclose(g_af10_share); g_af10_share = NULL; }
    if (g_af181)
        dump_af181_verdict(step, load, load_dem, load_fem, broken_end);
    if (g_af182)
        dump_af182_verdict(step, load, load_dem, load_fem, broken_end);
    if (g_af14_share) { fclose(g_af14_share); g_af14_share = NULL; }
    if (g_af20_hist) { fclose(g_af20_hist); g_af20_hist = NULL; }
    if (g_af21_seeds) { fclose(g_af21_seeds); g_af21_seeds = NULL; }
    if (g_af21_paths) { fclose(g_af21_paths); g_af21_paths = NULL; }
    if (g_af181_chain) { fclose(g_af181_chain); g_af181_chain = NULL; }
    if (g_af181_share) { fclose(g_af181_share); g_af181_share = NULL; }
    if (g_af15_chain) { fclose(g_af15_chain); g_af15_chain = NULL; }
    if (g_af15_attach) { fclose(g_af15_attach); g_af15_attach = NULL; }
    if (g_af11_contact) { fclose(g_af11_contact); g_af11_contact = NULL; }
    if (g_af11_cover) { fclose(g_af11_cover); g_af11_cover = NULL; }
    if (g_af12_contact) { fclose(g_af12_contact); g_af12_contact = NULL; }
    if (g_af12_cover) { fclose(g_af12_cover); g_af12_cover = NULL; }
    if (flayer) fclose(flayer);
    if (fcross) fclose(fcross);
    if (fcd) fclose(fcd);
    if (ev) fclose(ev);

    broken_end = count_broken();
    {
        double denom = fabs(R_top_at_peak) + fabs(R_bot_at_peak);
        if (denom > 1.0e-12)
            imb_at_peak = fabs(fabs(R_top_at_peak) - fabs(R_bot_at_peak)) / denom;
        else
            imb_at_peak = 1.0;
    }
    if (n_break_geo > 0)
        frac_corridor = (double)n_in_corridor / (double)n_break_geo;

    pass_contact = (first_contact_step >= 0 && cd_max > 0);
    pass_plate_dem_first =
        (first_cd_dem_step >= 0) &&
        (first_load_dem_step >= 0) &&
        (first_load_fem_step < 0 || first_load_dem_step <= first_load_fem_step);
    if (g_ag1 || g_ag2 || g_at1 || g_ar1 || g_ar3 || g_ar3b) {
        printf("[PhaseAG] plate-DEM gate: cd_dem_first=%d load_dem_first=%d "
               "load_fem_first=%d => %s\n",
               first_cd_dem_step, first_load_dem_step, first_load_fem_step,
               pass_plate_dem_first ? "PASS" : "FAIL");
    }
    pass_pc = (n_attach > 0 && peak_pc_rms > 1.0e-6);
    pass_never = (pc_attach_verify_never_broken() == 0);
    pass_pp = (bond_num > 0 && proto_pp_interaction_law == PP_LAW_BOND_LED);
    pass_first = (first_id >= 0 && first_type == 0 && first_region == 0);
    pass_crack = (dem_breaks > 0 && iface_breaks == 0);
    pass_react = (peak_load > 1.0 && imb_at_peak < 0.45 &&
                  fabs(R_top_at_peak) > 1.0 && fabs(R_bot_at_peak) > 1.0 &&
                  !fail_nan);

    m1 = (pass_first && pass_crack && pass_never && iface_breaks == 0) ? 1 : 0;
    m2 = (m1 &&
          (fb_r / RD_META) <= M2_R_OVER_RD_MAX &&
          fabs(fb_mx) <= CRACK_X_CORRIDOR &&
          frac_corridor >= 0.70) ? 1 : 0;
    m3_status = 0;
    (void)m2;
    (void)m3;
    (void)m3_status;
    (void)have_vtk;
    (void)pass_pp;
    (void)pass_pc;
    (void)pass_react;
    (void)n_free;

    if (first_id < 0 || step <= first_step + VTK_AFTER_BREAK) {
        vtk_ad_dump(step);
        if (n_vtk < VTK_STEPS_CAP &&
            (n_vtk == 0 || vtk_steps[n_vtk - 1] != step))
            vtk_steps[n_vtk++] = step;
    }
    {
        printf("[PhaseAD] VTK frames=%d every=%d "
               "(open vtk/*_step_%%06d.vtk only; no pvd/vtu)\n",
               n_vtk, VTK_EVERY);
    }

    fb = fopen(out_subpath("/report/first_break.csv"), "w");
    if (fb) {
        fprintf(fb, "metric,value\n");
        fprintf(fb, "bond_id,%d\n", first_id);
        fprintf(fb, "step,%d\n", first_step);
        fprintf(fb, "bond_type,%d\n", first_type);
        fprintf(fb, "region,%d\n", first_region);
        fprintf(fb, "mx,%.8e\n", fb_mx);
        fprintf(fb, "my,%.8e\n", fb_my);
        fprintf(fb, "mz,%.8e\n", fb_mz);
        fprintf(fb, "r,%.8e\n", fb_r);
        fprintf(fb, "r_over_Rd,%.8e\n", fb_r / RD_META);
        fprintf(fb, "abs_x,%.8e\n", fabs(fb_mx));
        fprintf(fb, "sigma_t_eq_at_peak,%.8e\n", sigma_t_eq(peak_load));
        fclose(fb);
    }

    gates = fopen(out_subpath("/report/gates.csv"), "w");
    if (gates) {
        int pass_chain = (g_n_cand_geom > 0 && bond_num > 0 &&
                          g_n_contact_built > 0 &&
                          g_n_cand_geom == bond_num &&
                          proto_pp_contact_consume_table == 1 &&
                          proto_pp_state_contact_policy == PP_STATE_CONTACT_NEVER &&
                          proto_pp_interaction_law == PP_LAW_BOND_LED);
        int pass_trial = (pass_chain && pass_geom && pass_first &&
                          pass_crack && pass_never && pass_contact &&
                          !fail_nan) ? 1 : 0;
        fprintf(gates, "gate,result\n");
        fprintf(gates, "T0_product_chain_CAPN_Builder_tables,%s\n",
                pass_chain ? "PASS" : "FAIL");
        fprintf(gates, "T1_Projection_no_Proxy,%s\n",
                pass_geom ? "PASS" : "FAIL");
        fprintf(gates, "T2_plate_DEM_contact,%s\n",
                pass_contact ? "PASS" : "FAIL");
        fprintf(gates, "T3_PC_NEVER,%s\n", pass_never ? "PASS" : "FAIL");
        fprintf(gates, "T4_iface_breaks_eq_0,%s\n",
                (iface_breaks == 0) ? "PASS" : "FAIL");
        fprintf(gates, "T5_first_break_DEM,%s\n",
                pass_first ? "PASS" : "FAIL");
        fprintf(gates, "T6_DEM_interior_breaks,%s\n",
                pass_crack ? "PASS" : "FAIL");
        fprintf(gates, "M2_NOT_JUDGED,%s\n", "NOT_JUDGED");
        fprintf(gates, "M3_NOT_JUDGED,%s\n", "NOT_JUDGED");
        fprintf(gates, "PhaseAD_case_overall,%s\n",
                pass_trial ? "PASS" : "FAIL");
        fclose(gates);
        m1 = pass_trial;
    }

    metrics = fopen(out_subpath("/report/metrics.csv"), "w");
    if (metrics) {
        fprintf(metrics, "metric,value\n");
        fprintf(metrics, "case,BR2_Projection_PhaseAD_%s\n", g_case_label);
        fprintf(metrics, "phase_ad_label,%s\n", g_case_label);
        fprintf(metrics, "y_center_enable,%d\n", g_y_center);
        fprintf(metrics, "y_shift_applied,%.8e\n", g_y_shift);
        fprintf(metrics, "n_cand_geom,%d\n", g_n_cand_geom);
        fprintf(metrics, "n_contact,%d\n", g_n_contact_built);
        fprintf(metrics, "consume_table,%d\n", 1);
        fprintf(metrics, "state_policy,%d\n", PP_STATE_CONTACT_NEVER);
        fprintf(metrics, "kn_bond,%.8e\n", kn_bond);
        fprintf(metrics, "ks_bond,0\n");
        fprintf(metrics, "Ft,%.8e\n", FT_BREAK);
        fprintf(metrics, "n_sphere,%d\n", sphere_num);
        fprintf(metrics, "n_proxy,%d\n", n_proxy);
        fprintf(metrics, "n_attach,%d\n", n_attach);
        fprintf(metrics, "ad_case,%s\n", g_case_label);
        fprintf(metrics, "z_case,%s\n", g_case_label);
        fprintf(metrics, "y_stage,%d\n", g_y_stage);
        fprintf(metrics, "n_touch,%d\n", g_n_touch);
        fprintf(metrics, "n_lambda_1_005,%d\n", g_n_lam005);
        fprintf(metrics, "n_lambda_1_42,%d\n", g_n_lam142);
        fprintf(metrics, "n_att_h1_rad,%d\n", g_n_att_h1_rad);
        fprintf(metrics, "n_att_h1_alt,%d\n", g_n_att_h1_alt);
        fprintf(metrics, "n_att_h2_rad,%d\n", g_n_att_h2_rad);
        fprintf(metrics, "n_att_h2_alt,%d\n", g_n_att_h2_alt);
        fprintf(metrics, "n_radial,%d\n", g_n_radial);
        fprintf(metrics, "n_alt,%d\n", g_n_alt);
        fprintf(metrics, "n_hop2,%d\n", g_n_hop2);
        fprintf(metrics, "fail_no_alt,%d\n", g_fail_no_alt);
        fprintf(metrics, "topo_only,%d\n", g_topo_only);
        fprintf(metrics, "n_spoke_cut,%d\n", g_n_spoke_cut);
        fprintf(metrics, "n_spoke_keep,%d\n", g_n_spoke_keep);
        fprintf(metrics, "n_L_keep,%d\n", g_n_L_keep);
        fprintf(metrics, "n_bond_active,%d\n", g_n_bond_active);
        fprintf(metrics, "ledger_ok,%d\n", g_ledger_ok);
        fprintf(metrics, "n_hop1,%d\n", g_n_hop1);
        fprintf(metrics, "n_hop_unreach,%d\n", g_n_hop_unreach);
        fprintf(metrics, "max_hop,%d\n", g_max_hop);
        fprintf(metrics, "force_channel_enable,%d\n", g_force_channel);
        fprintf(metrics, "force_channel_form,%d\n", g_load_form);
        fprintf(metrics, "joint_boundary_mode,%d\n", proto_pc_joint_boundary_mode);
        fprintf(metrics, "aj1_enable,%d\n", g_aj1);
        fprintf(metrics, "ak1_enable,%d\n", g_ak1);
        fprintf(metrics, "akm1_enable,%d\n", g_akm1);
        fprintf(metrics, "akm2_enable,%d\n", g_akm2);
        fprintf(metrics, "af1_enable,%d\n", g_af1);
        fprintf(metrics, "af2_enable,%d\n", g_af2);
        fprintf(metrics, "af3_enable,%d\n", g_af3);
        fprintf(metrics, "af4_enable,%d\n", g_af4);
        fprintf(metrics, "af5_enable,%d\n", g_af5);
        fprintf(metrics, "af6_enable,%d\n", g_af6);
        fprintf(metrics, "af7_enable,%d\n", g_af7);
        fprintf(metrics, "af8_enable,%d\n", g_af8);
        fprintf(metrics, "af9_enable,%d\n", g_af9);
        fprintf(metrics, "af10_enable,%d\n", g_af10);
        fprintf(metrics, "af11_enable,%d\n", g_af11);
        fprintf(metrics, "af12_enable,%d\n", g_af12);
        fprintf(metrics, "af13_enable,%d\n", g_af13);
        fprintf(metrics, "af14_enable,%d\n", g_af14);
        fprintf(metrics, "af15_enable,%d\n", g_af15);
        fprintf(metrics, "af16_enable,%d\n", g_af16);
        fprintf(metrics, "af17_enable,%d\n", g_af17);
        fprintf(metrics, "af18_enable,%d\n", g_af18);
        fprintf(metrics, "af181_enable,%d\n", g_af181);
        fprintf(metrics, "af182_enable,%d\n", g_af182);
        fprintf(metrics, "af19g_enable,%d\n", g_af19g);
        fprintf(metrics, "af20_enable,%d\n", g_af20);
        fprintf(metrics, "af21_enable,%d\n", g_af21);
        fprintf(metrics, "af22_enable,%d\n", g_af22);
        fprintf(metrics, "al1_enable,%d\n", g_al1);
        fprintf(metrics, "ag1_enable,%d\n", g_ag1);
        fprintf(metrics, "at1_enable,%d\n", g_at1);
        fprintf(metrics, "at2_enable,%d\n", g_at2);
        fprintf(metrics, "ar1_enable,%d\n", g_ar1);
        fprintf(metrics, "ar2_enable,%d\n", g_ar2);
        fprintf(metrics, "ar3_enable,%d\n", g_ar3);
        fprintf(metrics, "ar3b_enable,%d\n", g_ar3b);
        fprintf(metrics, "ar3b_n_added,%d\n", g_ar3b_n_added);
        fprintf(metrics, "as0_enable,%d\n", g_as0);
        fprintf(metrics, "as1_enable,%d\n", g_as1);
        fprintf(metrics, "ar4_enable,%d\n", g_ar4);
        fprintf(metrics, "ar5_enable,%d\n", g_ar5);
        fprintf(metrics, "ar6g0_enable,%d\n", g_ar6g0);
        fprintf(metrics, "ar6m_enable,%d\n", g_ar6m);
        fprintf(metrics, "ar7_enable,%d\n", g_ar7);
        fprintf(metrics, "ar8_enable,%d\n", g_ar8);
        fprintf(metrics, "ar9g_enable,%d\n", g_ar9g);
        fprintf(metrics, "ar10g_enable,%d\n", g_ar10g);
        fprintf(metrics, "ar10g_dx_frac,%.6f\n", g_ar10g_dx_frac);
        fprintf(metrics, "ar11_enable,%d\n", g_ar11);
        fprintf(metrics, "ar12_enable,%d\n", g_ar12);
        fprintf(metrics, "ar13_enable,%d\n", g_ar13);
        fprintf(metrics, "ar14g_enable,%d\n", g_ar14g);
        fprintf(metrics, "ar14g_dx_frac,%.6f\n", g_ar14g_dx_frac);
        fprintf(metrics, "ar14g_dy_frac,%.6f\n", g_ar14g_dy_frac);
        fprintf(metrics, "ar15_enable,%d\n", g_ar15);
        fprintf(metrics, "ar16a_enable,%d\n", g_ar16a);
        fprintf(metrics, "ar16a_alpha,%.6f\n", g_ar16a_alpha);
        fprintf(metrics, "ar17_enable,%d\n", g_ar17);
        fprintf(metrics, "ar18a_enable,%d\n", g_ar18a);
        fprintf(metrics, "ar18b_enable,%d\n", g_ar18b);
        fprintf(metrics, "ar18c_enable,%d\n", g_ar18c);
        fprintf(metrics, "ar6g0_tag,%c\n", g_ar6g0_tag);
        fprintf(metrics, "band_half,%.8e\n", g_band_half);
        fprintf(metrics, "iface_half,%.8e\n", g_iface_half);
        fprintf(metrics, "ar3_need_geom_horiz_w1,%d\n", g_ar3_need_geom);
        fprintf(metrics, "ar3_wide_w1h,%d\n", g_ar3_n_w1h_wide);
        fprintf(metrics, "ag2_enable,%d\n", g_ag2);
        fprintf(metrics, "pack_sp,%.8e\n", g_pack_sp);
        fprintf(metrics, "pack_R,%.8e\n", g_pack_R);
        fprintf(metrics, "pack_clip_mode,%s\n",
                use_ag_geom ? "disk_AABB_R_tol" : "mesh_AABB_full_sphere");
        fprintf(metrics, "first_cd_dem_step,%d\n", first_cd_dem_step);
        fprintf(metrics, "first_load_dem_step,%d\n", first_load_dem_step);
        fprintf(metrics, "first_load_fem_step,%d\n", first_load_fem_step);
        fprintf(metrics, "pass_plate_dem_first,%d\n", pass_plate_dem_first);
        fprintf(metrics, "c4_hop1_n,%d\n", pc_c4_hop1_n());
        fprintf(metrics, "c4_hop1_enable,%d\n", proto_c4_hop1_force_enable);
        fprintf(metrics, "ak1_n_hop1,%d\n", g_n_ak_hop1);
        fprintf(metrics, "aj_c01_down_mark,%d\n", g_n_aj_mark);
        fprintf(metrics, "aj_c01_down_comp_zero,%d\n", proto_aj_c01_down_comp_zero);
        fprintf(metrics, "force_channel_k,%.8e\n", proto_pc_force_channel_k);
        fprintf(metrics, "force_channel_proxy_gate,%d\n", pc_force_channel_proxy_gate());
        fprintf(metrics, "bond_num,%d\n", bond_num);
        fprintf(metrics, "broken_end,%d\n", broken_end);
        fprintf(metrics, "dem_breaks,%d\n", dem_breaks);
        fprintf(metrics, "iface_corridor_breaks,%d\n", iface_breaks);
        fprintf(metrics, "first_break_id,%d\n", first_id);
        fprintf(metrics, "first_break_step,%d\n", first_step);
        fprintf(metrics, "first_break_region,%d\n", first_region);
        fprintf(metrics, "first_break_r_over_Rd,%.8e\n", fb_r / RD_META);
        fprintf(metrics, "peak_load,%.8e\n", peak_load);
        fprintf(metrics, "PhaseAD_overall,%s\n", m1 ? "PASS" : "FAIL");
        fprintf(metrics, "M2,NOT_JUDGED\n");
        fprintf(metrics, "M3,NOT_JUDGED\n");
        fprintf(metrics, "stop_step,%d\n", step);
        fclose(metrics);
    }
    {
        FILE *pg = fopen(out_subpath("/report/plate_dem_gate.csv"), "w");
        if (pg) {
            fprintf(pg, "metric,value\n");
            fprintf(pg, "case,%s\n", g_case_label);
            fprintf(pg, "pack_clip_mode,%s\n",
                    use_ag_geom ? "disk_AABB_R_tol" : "mesh_AABB_full_sphere");
            fprintf(pg, "pack_sp,%.8e\n", g_pack_sp);
            fprintf(pg, "pack_R,%.8e\n", g_pack_R);
            fprintf(pg, "first_cd_dem_step,%d\n", first_cd_dem_step);
            fprintf(pg, "first_load_dem_step,%d\n", first_load_dem_step);
            fprintf(pg, "first_load_fem_step,%d\n", first_load_fem_step);
            fprintf(pg, "cd_max,%d\n", cd_max);
            fprintf(pg, "pass_cd_dem,%d\n", first_cd_dem_step >= 0 ? 1 : 0);
            fprintf(pg, "pass_load_dem_not_later,%d\n",
                    (first_load_dem_step >= 0 &&
                     (first_load_fem_step < 0 ||
                      first_load_dem_step <= first_load_fem_step)) ? 1 : 0);
            fprintf(pg, "pass_plate_dem_first,%d\n", pass_plate_dem_first);
            fprintf(pg, "gate,%s\n", pass_plate_dem_first ? "PASS" : "FAIL");
            fclose(pg);
        }
    }

    rep = fopen(out_subpath("/report/PhaseAD_Report.md"), "w");
    if (rep) {
        fprintf(rep, "# BR2 Projection Product Trial\n\n");
        fprintf(rep, "**Status:** Product Trial = %s  \n",
                m1 ? "PASS" : "FAIL");
        fprintf(rep, "**Scope:** CAP-N�?chain on Projection path + DEM-interior "
                "first break only.  \n");
        fprintf(rep, "**Not claimed:** M2 center crack · M3 Hondros · RSA packing "
                "solved · BR2 default switched.\n\n");
        fprintf(rep, "| Gate | Result |\n|------|--------|\n");
        fprintf(rep, "| Product chain tables | n_cand=%d n_bond=%d n_contact=%d |\n",
                g_n_cand_geom, bond_num, g_n_contact_built);
        fprintf(rep, "| first_break DEM | %s region=%d |\n",
                pass_first ? "YES" : "NO", first_region);
        fprintf(rep, "| iface_breaks | %d |\n", iface_breaks);
        fprintf(rep, "| M2/M3 | NOT_JUDGED |\n");
        fclose(rep);
    }

    {
        FILE *t = fopen(out_subpath("/report/report.txt"), "w");
        if (t) {
            fprintf(t, "BR2_Projection_PhaseAD_%s overall=%s y_center=%d\n",
                    g_case_label, m1 ? "PASS" : "FAIL", g_y_center);
            fprintf(t, "n_cand=%d n_bond=%d n_contact=%d\n",
                    g_n_cand_geom, bond_num, g_n_contact_built);
            fprintf(t, "iface=%d dem=%d first_region=%d r/Rd=%.4f\n",
                    iface_breaks, dem_breaks, first_region, fb_r / RD_META);
            fclose(t);
        }
    }

    printf("[PhaseAD] overall=%s | chain cand/bond/contact=%d/%d/%d | "
           "iface=%d dem=%d r/Rd=%.3f (M2/M3 NOT_JUDGED)\n",
           m1 ? "PASS" : "FAIL", g_n_cand_geom, bond_num, g_n_contact_built,
           iface_breaks, dem_breaks, fb_r / RD_META);

    proto_pp_contact_consume_table = 0;
    proto_pp_state_contact_policy = PP_STATE_CONTACT_NEVER;
    proto_pc_projection_enable = 0;
    proto_pc_force_channel_enable = 0;
    proto_pc_force_channel_k = 0.0;
    proto_pc_force_channel_form = 0;
    proto_pc_joint_boundary_mode = 0;
    proto_aj_c01_down_comp_zero = 0;
    pc_c4_hop1_clear();
    free(proto_aj_c01_down_mark);
    proto_aj_c01_down_mark = NULL;
    g_n_aj_mark = 0;
    free(g_is_attach); g_is_attach = NULL;
    free(g_hop); g_hop = NULL;
    free(g_ak_near); g_ak_near = NULL;
    free(g_sx0); free(g_sy0); free(g_sz0);
    g_sx0 = g_sy0 = g_sz0 = NULL;
    free(g_face_n0); free(g_face_n1); free(g_face_n2);
    free(g_x0); free(g_y0); free(g_z0);
    g_x0 = g_y0 = g_z0 = NULL;
    pc_attach_shutdown();
    pp_contact_table_free();
    free(tet_phys);
    g_tet_phys = NULL;
    rigid_display_clear(&g_plates);
    prototype_finalize();
    return m1 ? 0 : 2;
}

