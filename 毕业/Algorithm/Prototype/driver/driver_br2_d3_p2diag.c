/*
 * BR2 D3 P2/P3 diagnostic (Lock-era, single seed).
 *
 * Default (no -DBR2_D3_P3): P2 — continuous core>polar window before first break.
 * -DBR2_D3_P3: P3 — FF Ft=500 N (archived diag); center-near first break.
 *
 * Morphology: ADR025 far FEM + DEM strip + Proxy + Mapping + IB.
 * SPACING=0.004. ARC indentor. Settle+retether before load.
 *
 * OUT P2: Result/BR2_D3_P2diag_s0/   P3: Result/BR2_D3_P3_s0/
 * (never overwrite BR2_Strip_F)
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
#include "sphere_proxy_layer.h"
#include "body_types.h"
#include "contact_plate.h"
#include "coupling_step.h"
#include "fem_setup.h"
#include "pc_force_channel.h"
#include "vtk_detail.h"
#include "candidate_pair.h"
#include "interaction_build.h"

#define GAP_TOL_REL 0.01  /* same order as BPM CONTACT FF */

#ifdef BR2_D3_P3
#define OUT_DIR_DEFAULT  "Result/BR2_D3_P3_t1b45_t2_p7t2_p8_s0"
#define OUT_LEAF_DEFAULT "BR2_D3_P3_t1b45_t2_p7t2_p8_s0"
static char g_out_dir[512] = OUT_DIR_DEFAULT;
static char g_out_leaf[128] = OUT_LEAF_DEFAULT;
#define OUT_LEAF    g_out_leaf
static unsigned g_pack_seed = 20260819u;
static double g_band_half_scale = 1.0;
static int g_center_seed_n = 0;
static int g_center_connective = 0;
static double g_r_scale = 1.0;

static void p3_init_run_from_env(void)
{
    const char *es = getenv("BR2_PACK_SEED");
    const char *bs = getenv("BR2_BAND_HALF_SCALE");
    const char *cs = getenv("BR2_CENTER_SEED");
    const char *cc = getenv("BR2_CENTER_CONNECTIVE");
    const char *rs = getenv("BR2_R_SCALE");

    g_pack_seed = 20260819u;
    g_band_half_scale = 1.0;
    g_center_seed_n = 0;
    g_center_connective = 0;
    g_r_scale = 1.0;
    if (bs && bs[0]) {
        g_band_half_scale = strtod(bs, NULL);
        if (g_band_half_scale <= 0.0) g_band_half_scale = 1.0;
    }
    if (es && es[0])
        g_pack_seed = (unsigned)strtoul(es, NULL, 10);
    if (cs && cs[0]) {
        g_center_seed_n = atoi(cs);
        if (g_center_seed_n < 0) g_center_seed_n = 0;
    }
    if (cc && cc[0] && cc[0] != '0')
        g_center_connective = 1;
    if (rs && rs[0]) {
        g_r_scale = strtod(rs, NULL);
        if (g_r_scale <= 0.0) g_r_scale = 1.0;
    }

    if (g_center_seed_n > 0 && g_center_connective) {
        snprintf(g_out_dir, sizeof(g_out_dir),
                 "Result/BR2_D3_P3_center_conn_n%d_ms%u",
                 g_center_seed_n, g_pack_seed);
        snprintf(g_out_leaf, sizeof(g_out_leaf),
                 "BR2_D3_P3_center_conn_n%d_ms%u",
                 g_center_seed_n, g_pack_seed);
    } else if (g_center_seed_n > 0) {
        snprintf(g_out_dir, sizeof(g_out_dir),
                 "Result/BR2_D3_P3_center_seed_n%d_ms%u",
                 g_center_seed_n, g_pack_seed);
        snprintf(g_out_leaf, sizeof(g_out_leaf),
                 "BR2_D3_P3_center_seed_n%d_ms%u",
                 g_center_seed_n, g_pack_seed);
    } else if (fabs(g_r_scale - 1.0) > 1.0e-6) {
        snprintf(g_out_dir, sizeof(g_out_dir),
                 "Result/BR2_D3_P3_fabric_ctrl_rscale%03u_ms%u",
                 (unsigned)(g_r_scale * 100.0 + 0.5), g_pack_seed);
        snprintf(g_out_leaf, sizeof(g_out_leaf),
                 "BR2_D3_P3_fabric_ctrl_rscale%03u_ms%u",
                 (unsigned)(g_r_scale * 100.0 + 0.5), g_pack_seed);
    } else if (fabs(g_band_half_scale - 1.0) > 1.0e-6) {
        if (fabs(g_band_half_scale - 1.5) < 0.01) {
            snprintf(g_out_dir, sizeof(g_out_dir),
                     "Result/BR2_D3_P3_fabric_ctrl_band15_ms%u", g_pack_seed);
            snprintf(g_out_leaf, sizeof(g_out_leaf),
                     "BR2_D3_P3_fabric_ctrl_band15_ms%u", g_pack_seed);
        } else {
            snprintf(g_out_dir, sizeof(g_out_dir),
                     "Result/BR2_D3_P3_fabric_ctrl_band%03u_ms%u",
                     (unsigned)(g_band_half_scale * 100.0 + 0.5), g_pack_seed);
            snprintf(g_out_leaf, sizeof(g_out_leaf),
                     "BR2_D3_P3_fabric_ctrl_band%03u_ms%u",
                     (unsigned)(g_band_half_scale * 100.0 + 0.5), g_pack_seed);
        }
    } else if (es && es[0]) {
        const char *fo = getenv("BR2_FABRIC_ONLY");
        if (fo && fo[0] && fabs(g_band_half_scale - 1.0) < 1.0e-6) {
            snprintf(g_out_dir, sizeof(g_out_dir),
                     "Result/BR2_D3_P3_fabric_audit_ms%u", g_pack_seed);
            snprintf(g_out_leaf, sizeof(g_out_leaf),
                     "BR2_D3_P3_fabric_audit_ms%u", g_pack_seed);
        } else {
            snprintf(g_out_dir, sizeof(g_out_dir),
                     "Result/BR2_D3_P3_t1b45_t2_p7t2_p8_ms%u", g_pack_seed);
            snprintf(g_out_leaf, sizeof(g_out_leaf),
                     "BR2_D3_P3_t1b45_t2_p7t2_p8_ms%u", g_pack_seed);
        }
    } else {
        snprintf(g_out_dir, sizeof(g_out_dir), "%s", OUT_DIR_DEFAULT);
        snprintf(g_out_leaf, sizeof(g_out_leaf), "%s", OUT_LEAF_DEFAULT);
    }
}
#define FT_BREAK    500.0   /* archived diag probe; not locked Ft* */
#define CASE_TAG    "P3"
#define P3_Y_CENTER 1       /* Phase-G style: equalize plate gaps */
#define P3_C4_ENABLE 0
#define P3_AJ1_ENABLE 0
#define P3_AJ2_ENABLE 0
#define P3_AJ2C_ENABLE 0
#define P3_TOPO_T1_ENABLE 0 /* omit mid-band horiz FF at bond build */
#define P3_TOPO_T1B_ENABLE 1 /* mid-band: keep near-vertical FF only */
#define P3_TOPO_T1B_VERT_DEG 45.0
#define P3_TOPO_T2_ENABLE 1 /* pack iface_seed at CM/MP cuts */
#define P4_MORPH_ENABLE 1
#define P4_VTK_BURST_ENABLE 1
#define P4_VTK_BURST_MAX  20000
#define P4_VTK_BURST_EVERY 1000
#define P5_PF_DEBOND_ENABLE 1
#define P5_PF_FF_BROKEN_N  3
#define P5_PF_FT_N         200.0
#define P6_FT_GRAD_ENABLE 0
#define P6_FT_CORE         300.0
#define P6_FT_MID          550.0
#define P6_FT_POLAR        650.0
#define P7_ORIENT_FT_ENABLE 1
#define P7_FT_CORE         300.0
#define P7_FT_MID_VERT     520.0
#define P7_FT_MID_DIAG     700.0
#define P7_FT_POLAR        700.0
#define P7_MID_VERT_DEG    45.0
#define P7B_SYMM_ENABLE    0
#define P8_CORE_FIRST_ENABLE 1
#define P8_CORE_MIN_BROKEN   5
/* Slower ramp so center tension can develop before mid snaps. */
#define U_MAX      2.5e-3
#define T_RAMP     2.5e-3
#define DT_LOAD    1.0e-8
#define STEPS      300000
#define SAMPLE_EVERY 1000
#define VTK_EVERY  50000
#define PRINT_EVERY 20000
#else
#define OUT_DIR     "Result/BR2_D3_P2diag_s0"
#define OUT_LEAF    "BR2_D3_P2diag_s0"
#define FT_BREAK    1.0e6   /* P2 delay only — NOT material Ft* */
#define CASE_TAG    "P2"
#define U_MAX      2.5e-3
#define T_RAMP     5.0e-4
#define DT_LOAD    1.0e-8
#define STEPS      80000
#define SAMPLE_EVERY 500
#define VTK_EVERY  20000
#define PRINT_EVERY 10000
#endif

#ifdef BR2_D3_P3
static const char *br2_out_base(void) { return g_out_dir; }
#else
static const char *br2_out_base(void) { return OUT_DIR; }
#endif

static char g_out_path_buf[640];
static const char *out_subpath(const char *rel)
{
    snprintf(g_out_path_buf, sizeof(g_out_path_buf), "%s/%s", br2_out_base(), rel);
    return g_out_path_buf;
}

#define MSH_PATH   "gmsh/brazilian/disk_br15.msh"
#define RD_META    0.050
#define SPACING    0.004   /* Calibration Lock 2026-08-26 (pack/kn scale) */
#define META_THICK 0.005   /* mesh midplane host-tet (same as Strip_F z) */
#define R_MIN      0.0016
#define R_MAX      0.0024
#define BAND_HALF  0.0125
#define IFACE_HALF (0.5 * SPACING)
#define SHELL_W    SPACING
#define PACK_SEED  20260819u
#define PHI_TARGET 0.84
#define VTK_STEPS_CAP 32

#define FT_STRONG  1.0e12

#define CORE_YF    0.30
#define POLAR_YF   0.80
#define P3_LOAD_AXIS_XF 0.05 /* |x|/Rd for strict Brazilian on-axis check */
#define P3_HOP_HORIZ_DEG 30.0
/* Continuous window length (samples). Single peak does NOT pass. */
#define P2_WINDOW_N 5
/* Immortal + retether before plate motion (proxy snap prestress). */
#define SETTLE_STEPS 3000
#define SETTLE_DAMP  0.95
/* Brazilian concave arc indentor (same family as BR2 L3ARC). */
#define ARC_ALPHA_DEG 20
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static const int FEM_SPECIMEN_IDS[2] = {1, 3};
static PlateContact *g_top, *g_bot;

#ifdef BR2_D3_P3
/* Shift spheres so ymax=-ymin → equal plate gaps at rest (Phase G/O). */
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

static void write_y_center_report(double y_shift, double R_pack)
{
    int i;
    double ymin = 1.0e300, ymax = -1.0e300;
    double gap_top, gap_bot;
    FILE *fp;
    if (sphere_num < 1) return;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_y[i] < ymin) ymin = sphere_y[i];
        if (sphere_y[i] > ymax) ymax = sphere_y[i];
    }
    gap_top = RD_META - (ymax + R_pack);
    gap_bot = (ymin - R_pack) - (-RD_META);
    fp = fopen(out_subpath("report/y_center.csv"), "w");
    if (!fp) return;
    fprintf(fp, "metric,value\n");
    fprintf(fp, "y_center_enable,%d\n", P3_Y_CENTER);
    fprintf(fp, "y_shift,%.16e\n", y_shift);
    fprintf(fp, "y_min,%.16e\n", ymin);
    fprintf(fp, "y_max,%.16e\n", ymax);
    fprintf(fp, "y_sum,%.16e\n", ymin + ymax);
    fprintf(fp, "gap_top0,%.16e\n", gap_top);
    fprintf(fp, "gap_bot0,%.16e\n", gap_bot);
    fprintf(fp, "gap_delta,%.16e\n", gap_top - gap_bot);
    fprintf(fp, "R_pack,%.16e\n", R_pack);
    fclose(fp);
}
#endif

static void ensure_dirs(void)
{
#ifdef _WIN32
    char cmd[256];
    system("if not exist Result mkdir Result");
    snprintf(cmd, sizeof(cmd),
             "if not exist Result\\%s mkdir Result\\%s", OUT_LEAF, OUT_LEAF);
    system(cmd);
    snprintf(cmd, sizeof(cmd),
             "if not exist Result\\%s\\report mkdir Result\\%s\\report",
             OUT_LEAF, OUT_LEAF);
    system(cmd);
    snprintf(cmd, sizeof(cmd),
             "if not exist Result\\%s\\curve mkdir Result\\%s\\curve",
             OUT_LEAF, OUT_LEAF);
    system(cmd);
    snprintf(cmd, sizeof(cmd),
             "if not exist Result\\%s\\monitor mkdir Result\\%s\\monitor",
             OUT_LEAF, OUT_LEAF);
    system(cmd);
    snprintf(cmd, sizeof(cmd),
             "if not exist Result\\%s\\vtk mkdir Result\\%s\\vtk",
             OUT_LEAF, OUT_LEAF);
    system(cmd);
    snprintf(cmd, sizeof(cmd),
             "if not exist Result\\%s\\log mkdir Result\\%s\\log",
             OUT_LEAF, OUT_LEAF);
    system(cmd);
    snprintf(cmd, sizeof(cmd),
             "if not exist Result\\%s\\events mkdir Result\\%s\\events",
             OUT_LEAF, OUT_LEAF);
    system(cmd);
#else
    {
        char cmd[768];
        snprintf(cmd, sizeof(cmd),
                 "mkdir -p %s/report %s/curve %s/monitor %s/vtk %s/events %s/log",
                 br2_out_base(), br2_out_base(), br2_out_base(),
                 br2_out_base(), br2_out_base(), br2_out_base());
        system(cmd);
    }
#endif
}

static int g_n_topo_t1_ff_skip = 0;
static int g_n_topo_t1b_ff_skip = 0;

#if defined(BR2_D3_P3) && (P3_TOPO_T1_ENABLE || P3_TOPO_T1B_ENABLE)
static int p3_ff_mid_band_yf(int i, int j, double *yf_out)
{
    double ymid = 0.5 * (sphere_y[i] + sphere_y[j]);
    double yf = fabs(ymid) / RD_META;
    if (yf_out)
        *yf_out = yf;
    return (yf >= CORE_YF && yf < POLAR_YF);
}

static int p3_ff_bond_dir(int i, int j, double *dx_out, double *dy_out,
                          double *dz_out, double *L_out)
{
    double dx = sphere_x[i] - sphere_x[j];
    double dy = sphere_y[i] - sphere_y[j];
    double dz = sphere_z[i] - sphere_z[j];
    double L = sqrt(dx * dx + dy * dy + dz * dz);
    if (dx_out) *dx_out = dx;
    if (dy_out) *dy_out = dy;
    if (dz_out) *dz_out = dz;
    if (L_out) *L_out = L;
    return (L > 1.0e-30);
}
#endif

#if defined(BR2_D3_P3) && P3_TOPO_T1B_ENABLE
static int p3_ff_skip_mid_nonvert(int i, int j)
{
    double dx, dy, dz, L, cos_lim;

    if (!p3_ff_mid_band_yf(i, j, NULL))
        return 0;
    if (!p3_ff_bond_dir(i, j, &dx, &dy, &dz, &L))
        return 0;
    cos_lim = cos(P3_TOPO_T1B_VERT_DEG * M_PI / 180.0);
    if (fabs(dy) / L >= cos_lim)
        return 0;
    return 1;
}
#endif

#if defined(BR2_D3_P3) && P3_TOPO_T1_ENABLE
static int p3_ff_skip_mid_horiz(int i, int j)
{
    double dx, dy, dz, L, cos_lim;

    if (!p3_ff_mid_band_yf(i, j, NULL))
        return 0;
    if (!p3_ff_bond_dir(i, j, &dx, &dy, &dz, &L))
        return 0;
    cos_lim = cos(P3_HOP_HORIZ_DEG * M_PI / 180.0);
    if (fabs(dx) / L >= cos_lim)
        return 1;
    return 0;
}
#endif

/* CONTACT bond install (product/BPM path). NOT DISTANCE+SPACING rcut. */
static int install_contact_bonds(void)
{
    CandidateList cands;
    int i, j, n_ff = 0, n_pf = 0, n_ff_skip = 0;
    double rcut_pf = SPACING * 1.42;

    g_n_topo_t1_ff_skip = 0;
    g_n_topo_t1b_ff_skip = 0;

    proto_bond_rcut = rcut_pf;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 0.0;
    bond_num = 0;

    if (candidate_list_init(&cands, proto_cap_bond) != 0) return -1;

    for (i = 0; i < sphere_num; ++i) {
        int mi = sphere_motion_mode[i];
        for (j = i + 1; j < sphere_num; ++j) {
            int mj = sphere_motion_mode[j];
            double dx = sphere_x[i] - sphere_x[j];
            double dy = sphere_y[i] - sphere_y[j];
            double dz = sphere_z[i] - sphere_z[j];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            double sumR = sphere_radius[i] + sphere_radius[j];
            double gap = d - sumR;
            int ff = (mi == MOTION_FREE && mj == MOTION_FREE);
            int pf = ((mi == MOTION_PROXY && mj == MOTION_FREE) ||
                      (mi == MOTION_FREE && mj == MOTION_PROXY));
            if (ff) {
                if (sumR <= 0.0) continue;
                if (d > sumR * (1.0 + GAP_TOL_REL)) continue;
#if defined(BR2_D3_P3) && P3_TOPO_T1B_ENABLE
                if (p3_ff_skip_mid_nonvert(i, j)) {
                    n_ff_skip++;
                    continue;
                }
#elif defined(BR2_D3_P3) && P3_TOPO_T1_ENABLE
                if (p3_ff_skip_mid_horiz(i, j)) {
                    n_ff_skip++;
                    continue;
                }
#endif
                if (candidate_list_push(&cands, i, j, d, gap,
                                        CAND_SRC_CONTACT) != 0) {
                    candidate_list_free(&cands);
                    return -1;
                }
                n_ff++;
            } else if (pf) {
                if (d > rcut_pf + 1.0e-12) continue;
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
#if defined(BR2_D3_P3) && P3_TOPO_T1B_ENABLE
    g_n_topo_t1b_ff_skip = n_ff_skip;
#else
    g_n_topo_t1_ff_skip = n_ff_skip;
#endif
    printf("[BR2_D3_P2diag] CONTACT bonds FF_cand=%d PF_cand=%d n_bond=%d "
           "gap_tol_rel=%.3f",
           n_ff, n_pf, bond_num, GAP_TOL_REL);
#if defined(BR2_D3_P3) && P3_TOPO_T1B_ENABLE
    printf(" mid_nonvert_ff_skip=%d", n_ff_skip);
#elif defined(BR2_D3_P3) && P3_TOPO_T1_ENABLE
    printf(" mid_horiz_ff_skip=%d", n_ff_skip);
#endif
    printf("\n");
    return 0;
}

static double *g_nx0, *g_ny0, *g_nz0;
static double *g_sx0, *g_sy0, *g_sz0;

/* Thick concave ARC indentors (radial + z thickness; contact face at R). */
static int vtk_write_plates(const char *path)
{
    FILE *fp;
    const int nseg = 48;
    const double h_rad = 0.004; /* display radial thickness (outward) */
    int i, ip, nhex, npts;
    double R, Ro, alpha, z0, z1;

    if (!g_top || !g_bot || !path) return -1;
    if (g_top->geom != PLATE_GEOM_ARC || g_bot->geom != PLATE_GEOM_ARC)
        return -1;

    fp = fopen(path, "w");
    if (!fp) return -1;

    R = (g_top->arc_R > 0.0) ? g_top->arc_R : RD_META;
    Ro = R + h_rad;
    alpha = g_top->arc_alpha;
    z0 = 0.0;
    z1 = META_THICK;
    /* per plate: (nseg+1)*2 radii * 2 z = (nseg+1)*4 points; 2 plates */
    npts = 2 * (nseg + 1) * 4;
    nhex = 2 * nseg;

    fprintf(fp, "# vtk DataFile Version 3.0\n");
    fprintf(fp, "BR2_D3_P2diag thick ARC indentors R=Rd alpha=%d h=%.4g\n",
            ARC_ALPHA_DEG, h_rad);
    fprintf(fp, "ASCII\nDATASET UNSTRUCTURED_GRID\n");
    fprintf(fp, "POINTS %d double\n", npts);

    for (ip = 0; ip < 2; ++ip) {
        const PlateContact *p = (ip == 0) ? g_top : g_bot;
        double Cy = plate_contact_arc_cy(p);
        int sign = (ip == 0) ? +1 : -1; /* top: Cy+r*cos; bot: Cy-r*cos */
        for (i = 0; i <= nseg; ++i) {
            double th = -alpha + (2.0 * alpha) * ((double)i / (double)nseg);
            double sth = sin(th), cth = cos(th);
            double x_i = R * sth, y_i = Cy + (double)sign * R * cth;
            double x_o = Ro * sth, y_o = Cy + (double)sign * Ro * cth;
            fprintf(fp, "%.16e %.16e %.16e\n", x_i, y_i, z0);
            fprintf(fp, "%.16e %.16e %.16e\n", x_o, y_o, z0);
            fprintf(fp, "%.16e %.16e %.16e\n", x_o, y_o, z1);
            fprintf(fp, "%.16e %.16e %.16e\n", x_i, y_i, z1);
        }
    }

    fprintf(fp, "CELLS %d %d\n", nhex, nhex * 9);
    for (ip = 0; ip < 2; ++ip) {
        int base = ip * (nseg + 1) * 4;
        for (i = 0; i < nseg; ++i) {
            int a = base + i * 4;
            int b = base + (i + 1) * 4;
            /* hex: contact ring a,a+3,b+3,b ; outer a+1,a+2,b+2,b+1 */
            fprintf(fp, "8 %d %d %d %d %d %d %d %d\n",
                    a, b, b + 3, a + 3, a + 1, b + 1, b + 2, a + 2);
        }
    }
    fprintf(fp, "CELL_TYPES %d\n", nhex);
    for (i = 0; i < nhex; ++i) fprintf(fp, "12\n");

    fprintf(fp, "CELL_DATA %d\n", nhex);
    fprintf(fp, "SCALARS which_plate int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < nseg; ++i) fprintf(fp, "0\n");
    for (i = 0; i < nseg; ++i) fprintf(fp, "1\n");
    fprintf(fp, "SCALARS arc_cy double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < nseg; ++i)
        fprintf(fp, "%.16e\n", plate_contact_arc_cy(g_top));
    for (i = 0; i < nseg; ++i)
        fprintf(fp, "%.16e\n", plate_contact_arc_cy(g_bot));
    fprintf(fp, "SCALARS cur_offset double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < nseg; ++i) fprintf(fp, "%.16e\n", g_top->cur_offset);
    for (i = 0; i < nseg; ++i) fprintf(fp, "%.16e\n", g_bot->cur_offset);
    fclose(fp);
    printf("[VTK] wrote %s (thick ARC R=%.6g Ro=%.6g alpha=%d)\n",
           path, R, Ro, ARC_ALPHA_DEG);
    return 0;
}

/* Symbiotic BR2 VTK: Mesh + Glyph Particle + Bond + Crack + Interface + Plate.
 * NOT beam spheres_mesh; NO Cutter. */
static int vtk_write_d3_symbiotic(int step, int with_crack)
{
    char path[512];
    int rc = 0;
    if (g_nx0 && g_ny0 && g_nz0 && node_num > 0 && tet_num > 0) {
        snprintf(path, sizeof(path), "%s/vtk/Mesh_step_%06d.vtk", br2_out_base(), step);
        rc |= vtk_write_mesh(path, g_nx0, g_ny0, g_nz0);
    }
    snprintf(path, sizeof(path), "%s/vtk/Particle_step_%06d.vtk", br2_out_base(), step);
    rc |= vtk_write_spheres(path);
    snprintf(path, sizeof(path), "%s/vtk/Bond_step_%06d.vtk", br2_out_base(), step);
    rc |= vtk_write_bonds(path);
    if (with_crack) {
        snprintf(path, sizeof(path), "%s/vtk/Crack_step_%06d.vtk", br2_out_base(), step);
        rc |= vtk_write_broken_bonds(path);
    }
    snprintf(path, sizeof(path), "%s/vtk/Interface_step_%06d.vtk", br2_out_base(), step);
    rc |= vtk_write_spheres_mode(path, MOTION_PROXY);
    snprintf(path, sizeof(path), "%s/vtk/Plate_step_%06d.vtk", br2_out_base(), step);
    rc |= vtk_write_plates(path);
    return rc;
}

static void write_vtk_paraview_note(void)
{
    FILE *fp = fopen(out_subpath("log/vtk_paraview.txt"), "w");
    if (!fp) {
#ifdef _WIN32
    {
        char cmd[256];
        snprintf(cmd, sizeof(cmd),
                 "if not exist Result\\%s\\log mkdir Result\\%s\\log",
                 OUT_LEAF, OUT_LEAF);
        system(cmd);
    }
#else
        snprintf(cmd, sizeof(cmd), "mkdir -p %s/log", br2_out_base());
        system(cmd);
#endif
        fp = fopen(out_subpath("log/vtk_paraview.txt"), "w");
    }
    if (!fp) return;
    fprintf(fp, "BR2_D3_P2diag VTK (symbiotic glyph path)\n");
    fprintf(fp, "files: Mesh Particle Bond Crack Interface Plate\n");
    fprintf(fp, "Particle: center points + radius — Glyph > Sphere\n");
    fprintf(fp, "Interface: PROXY only (toggle)\n");
    fprintf(fp, "Mesh: FEM far field (Opacity ~0.2)\n");
    fprintf(fp, "Plate: thick CONCAVE ARC R=Rd alpha=%ddeg h_rad=0.004 z=META_THICK\n",
            ARC_ALPHA_DEG);
    fprintf(fp, "  contact face at r=R; body outward to R+h; which_plate 0/1\n");
    fprintf(fp, "NO Cutter; NO flat platen; NO beam UV-sphere mesh\n");
    fclose(fp);
}

static void plates_advance(void)
{
    plate_contact_advance(g_top, proto_time);
    plate_contact_advance(g_bot, proto_time);
}

/* Settle: hold plates at u=0 (no ramp). */
static void plates_hold_zero(void)
{
    if (g_top) g_top->cur_offset = 0.0;
    if (g_bot) g_bot->cur_offset = 0.0;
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

#ifdef BR2_D3_P3
#if P7_ORIENT_FT_ENABLE
static void p7_assign_ff_ft(int b);
#endif
#endif

static void set_bond_ft_immortal(void)
{
    int b;
    for (b = 0; b < bond_num; ++b)
        bond_ft[b] = FT_STRONG;
}

/* FF breakable; PF/PP immortal on P3 (IB isolation). P2: FF+PF share FT_BREAK. */
static void set_bond_ft_fracture(void)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        int ma = sphere_motion_mode[a], mb = sphere_motion_mode[c];
        int ff = (ma == MOTION_FREE && mb == MOTION_FREE);
        int pf = (ma == MOTION_PROXY && mb == MOTION_FREE) ||
                 (ma == MOTION_FREE && mb == MOTION_PROXY);
#ifdef BR2_D3_P3
        (void)pf;
        if (ff) {
#if P7_ORIENT_FT_ENABLE
            p7_assign_ff_ft(b);
#elif P6_FT_GRAD_ENABLE
            double mx, my, yf;
            mx = 0.5 * (sphere_x[a] + sphere_x[c]);
            my = 0.5 * (sphere_y[a] + sphere_y[c]);
            (void)mx;
            yf = fabs(my) / RD_META;
            if (yf < CORE_YF)
                bond_ft[b] = P6_FT_CORE;
            else if (yf < POLAR_YF)
                bond_ft[b] = P6_FT_MID;
            else
                bond_ft[b] = P6_FT_POLAR;
#else
            bond_ft[b] = FT_BREAK;
#endif
        } else {
            bond_ft[b] = FT_STRONG; /* PF/PP; P5 may lower PF later */
        }
#else
        bond_ft[b] = (ff || pf) ? FT_BREAK : FT_STRONG;
#endif
    }
}

/* After proxy snap / settle: reset L0 to current centers (kill prestress). */
static void retether_bond_L0(void)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        double dx, dy, dz, dist;
        if (a < 0 || c < 0) continue;
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        dist = sqrt(dx * dx + dy * dy + dz * dz);
        bond_L0[b] = dist;
        bond_rx0[b] = dx;
        bond_ry0[b] = dy;
        bond_rz0[b] = dz;
        bond_fn[b] = 0.0;
        bond_fs[b] = 0.0;
    }
}

static double max_abs_bond_fn(void)
{
    int b;
    double m = 0.0;
    for (b = 0; b < bond_num; ++b) {
        double a = fabs(bond_fn[b]);
        if (a > m) m = a;
    }
    return m;
}

static void zero_sphere_vel(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
    }
}

static int bond_type_of(int b)
{
    int a = bond_sphereA[b], c = bond_sphereB[b];
    int ma = sphere_motion_mode[a], mb = sphere_motion_mode[c];
    if (ma == MOTION_FREE && mb == MOTION_FREE) return 0; /* FF */
    if ((ma == MOTION_PROXY && mb == MOTION_FREE) ||
        (ma == MOTION_FREE && mb == MOTION_PROXY)) return 1; /* PF */
    return 2; /* PP */
}

static int count_broken(void)
{
    int b, n = 0;
    for (b = 0; b < bond_num; ++b)
        if (bond_active[b] == BOND_BROKEN) n++;
    return n;
}

static int log_new_breaks(FILE *ev, int step, double t)
{
    int b, n = 0;
    if (!ev) return 0;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_BROKEN) continue;
        if (bond_break_step[b] != step) continue;
        fprintf(ev, "%d,%.8e,%d,%d\n", step, t, b, bond_type_of(b));
        n++;
    }
    return n;
}

/* Clear false break_step stamps (0 init) without actual BROKEN. */
static void reset_break_ledger(void)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] == BOND_BROKEN) continue;
        bond_break_step[b] = -1;
        bond_break_force[b] = 0.0;
        if (bond_break_mode) bond_break_mode[b] = BOND_BREAK_MODE_NONE;
    }
}

static void census_broken(int *ff_b, int *pf_b, int *pp_b,
                          int *ff_t, int *pf_t, int *pp_t)
{
    int b;
    *ff_b = *pf_b = *pp_b = *ff_t = *pf_t = *pp_t = 0;
    for (b = 0; b < bond_num; ++b) {
        int ty = bond_type_of(b);
        int br = (bond_active[b] == BOND_BROKEN);
        if (ty == 0) { (*ff_t)++; if (br) (*ff_b)++; }
        else if (ty == 1) { (*pf_t)++; if (br) (*pf_b)++; }
        else { (*pp_t)++; if (br) (*pp_b)++; }
    }
}

static void sample_ff_core_polar(double *sig_c, double *sig_p,
                                 double *util_c, double *util_p,
                                 int *n_c, int *n_p)
{
    double sum_fn_c = 0.0, sum_A_c = 0.0, sum_fn_p = 0.0, sum_A_p = 0.0;
    int b, nc = 0, np = 0;
    const double A0 = 3.14159265358979323846 * SPACING * SPACING * 0.25;
    *sig_c = *sig_p = *util_c = *util_p = 0.0;
    *n_c = *n_p = 0;
    for (b = 0; b < bond_num; ++b) {
        int a, c, ma, mb;
        double mx, my, yf, fn, A;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        ma = sphere_motion_mode[a];
        mb = sphere_motion_mode[c];
        if (!(ma == MOTION_FREE && mb == MOTION_FREE)) continue; /* FF only */
        mx = 0.5 * (sphere_x[a] + sphere_x[c]);
        my = 0.5 * (sphere_y[a] + sphere_y[c]);
        (void)mx;
        yf = fabs(my) / RD_META;
        fn = bond_fn[b];
        if (fn <= 0.0) continue; /* tensile only */
        A = (bond_A && bond_A[b] > 1.0e-30) ? bond_A[b] : A0;
        if (yf < CORE_YF) {
            sum_fn_c += fn;
            sum_A_c += A;
            nc++;
        } else if (yf >= POLAR_YF) {
            sum_fn_p += fn;
            sum_A_p += A;
            np++;
        }
    }
    *n_c = nc;
    *n_p = np;
    if (sum_A_c > 1.0e-30) *sig_c = sum_fn_c / sum_A_c;
    if (sum_A_p > 1.0e-30) *sig_p = sum_fn_p / sum_A_p;
    if (FT_BREAK > 0.0) {
        *util_c = (nc > 0) ? (sum_fn_c / ((double)nc * FT_BREAK)) : 0.0;
        *util_p = (np > 0) ? (sum_fn_p / ((double)np * FT_BREAK)) : 0.0;
    }
}

#ifdef BR2_D3_P3
#define RADIAL_BIN_N 8
static const double g_radial_bin_edge[9] = {
    0.0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40
};

static int radial_bin_index(double r_over_Rd)
{
    int i;

    if (r_over_Rd < 0.0) return -1;
    if (r_over_Rd >= g_radial_bin_edge[RADIAL_BIN_N]) return RADIAL_BIN_N - 1;
    for (i = 0; i < RADIAL_BIN_N; ++i) {
        if (r_over_Rd >= g_radial_bin_edge[i] &&
            r_over_Rd < g_radial_bin_edge[i + 1])
            return i;
    }
    return RADIAL_BIN_N - 1;
}

static void write_ff_tensile_radial_bins(int step, const char *relpath)
{
    FILE *fp;
    int b, i;
    int n_ff[RADIAL_BIN_N];
    int n_ten[RADIAL_BIN_N];
    double max_util[RADIAL_BIN_N];
    double sum_fn[RADIAL_BIN_N];

    for (i = 0; i < RADIAL_BIN_N; ++i) {
        n_ff[i] = 0;
        n_ten[i] = 0;
        max_util[i] = 0.0;
        sum_fn[i] = 0.0;
    }
    for (b = 0; b < bond_num; ++b) {
        int a, c, ma, mb, bi, tensile;
        double mx, my, rr, fn, util;

        if (bond_active[b] != BOND_ACTIVE) continue;
        if (bond_type_of(b) != 0) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        ma = sphere_motion_mode[a];
        mb = sphere_motion_mode[c];
        if (!(ma == MOTION_FREE && mb == MOTION_FREE)) continue;
        mx = 0.5 * (sphere_x[a] + sphere_x[c]);
        my = 0.5 * (sphere_y[a] + sphere_y[c]);
        rr = sqrt(mx * mx + my * my) / RD_META;
        bi = radial_bin_index(rr);
        if (bi < 0) continue;
        n_ff[bi]++;
        fn = bond_fn[b];
        if (fn <= 0.0) continue;
        tensile = 1;
        (void)tensile;
        util = (FT_BREAK > 0.0) ? (fn / FT_BREAK) : 0.0;
        n_ten[bi]++;
        sum_fn[bi] += fn;
        if (util > max_util[bi]) max_util[bi] = util;
    }

    fp = fopen(out_subpath(relpath), "w");
    if (!fp) return;
    fprintf(fp, "step,bin_lo,bin_hi,n_ff_active,n_ff_tensile,max_util,"
                "mean_fn_tensile\n");
    for (i = 0; i < RADIAL_BIN_N; ++i) {
        double mean_fn = (n_ten[i] > 0) ? (sum_fn[i] / (double)n_ten[i]) : 0.0;
        fprintf(fp, "%d,%.4f,%.4f,%d,%d,%.8e,%.8e\n",
                step, g_radial_bin_edge[i], g_radial_bin_edge[i + 1],
                n_ff[i], n_ten[i], max_util[i], mean_fn);
    }
    fclose(fp);
}

/* FF bonds near load axis or disk center: Fn sign, util, orientation. */
static void write_center_ff_bond_diag(int step)
{
    FILE *fp;
    int b;

    fp = fopen(out_subpath("report/center_ff_bonds_pre_first_break.csv"), "w");
    if (!fp) return;
    fprintf(fp,
            "step,bond_id,x,y,r_over_Rd,x_over_Rd,y_over_Rd,fn,util,ft_N,"
            "vert_deg,tensile,active\n");
    for (b = 0; b < bond_num; ++b) {
        int a, c, ma, mb, tensile, active;
        double mx, my, xf, yf, rr, fn, util, ft, dx, dy, dz, L, vert_deg;

        if (bond_type_of(b) != 0) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        ma = sphere_motion_mode[a];
        mb = sphere_motion_mode[c];
        if (!(ma == MOTION_FREE && mb == MOTION_FREE)) continue;
        mx = 0.5 * (sphere_x[a] + sphere_x[c]);
        my = 0.5 * (sphere_y[a] + sphere_y[c]);
        xf = fabs(mx) / RD_META;
        yf = fabs(my) / RD_META;
        rr = sqrt(mx * mx + my * my) / RD_META;
        if (rr > 0.15 && xf >= P3_LOAD_AXIS_XF) continue;
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        vert_deg = (L > 1.0e-30) ? (acos(fabs(dy) / L) * 180.0 / M_PI) : 0.0;
        fn = bond_fn[b];
        ft = (bond_ft && bond_ft[b] > 0.0) ? bond_ft[b] : FT_BREAK;
        util = (ft > 0.0) ? (fabs(fn) / ft) : 0.0;
        tensile = (fn > 0.0) ? 1 : 0;
        active = (bond_active[b] == BOND_ACTIVE) ? 1 : 0;
        fprintf(fp,
                "%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%d,%d\n",
                step, b, mx, my, rr, mx / RD_META, yf, fn, util, ft, vert_deg,
                tensile, active);
    }
    fclose(fp);
}

static void write_sphere_fabric_radial_bins_rel(const char *relpath)
{
    FILE *fp;
    int i, s;
    int n_sp[RADIAL_BIN_N];
    double sum_r[RADIAL_BIN_N];

    for (i = 0; i < RADIAL_BIN_N; ++i) {
        n_sp[i] = 0;
        sum_r[i] = 0.0;
    }
    for (s = 0; s < sphere_num; ++s) {
        int bi;
        double rr;

        if (sphere_motion_mode[s] == MOTION_PROXY) continue;
        rr = sqrt(sphere_x[s] * sphere_x[s] + sphere_y[s] * sphere_y[s]) / RD_META;
        bi = radial_bin_index(rr);
        if (bi < 0) continue;
        n_sp[bi]++;
        sum_r[bi] += rr;
    }

    fp = fopen(out_subpath(relpath), "w");
    if (!fp) return;
    fprintf(fp, "bin_lo,bin_hi,n_spheres,mean_r_over_Rd\n");
    for (i = 0; i < RADIAL_BIN_N; ++i) {
        double mean_r = (n_sp[i] > 0) ? (sum_r[i] / (double)n_sp[i]) : 0.0;
        fprintf(fp, "%.4f,%.4f,%d,%.8e\n",
                g_radial_bin_edge[i], g_radial_bin_edge[i + 1], n_sp[i], mean_r);
    }
    fclose(fp);
}

static void write_sphere_fabric_radial_bins(void)
{
    write_sphere_fabric_radial_bins_rel("report/sphere_fabric_radial_bins.csv");
}

/* On load-axis strip (|x|/Rd<P3_LOAD_AXIS_XF): |y|/Rd distribution. */
static void write_strip_axis_y_bins_rel(const char *relpath)
{
    FILE *fp;
    int i, s;
    int n_sp[RADIAL_BIN_N];

    for (i = 0; i < RADIAL_BIN_N; ++i)
        n_sp[i] = 0;
    for (s = 0; s < sphere_num; ++s) {
        int bi;
        double xf, yf;

        if (sphere_motion_mode[s] == MOTION_PROXY) continue;
        xf = fabs(sphere_x[s]) / RD_META;
        yf = fabs(sphere_y[s]) / RD_META;
        if (xf >= P3_LOAD_AXIS_XF) continue;
        bi = radial_bin_index(yf);
        if (bi < 0) continue;
        n_sp[bi]++;
    }

    fp = fopen(out_subpath(relpath), "w");
    if (!fp) return;
    fprintf(fp, "bin_lo,bin_hi,n_spheres_on_axis_strip\n");
    for (i = 0; i < RADIAL_BIN_N; ++i) {
        fprintf(fp, "%.4f,%.4f,%d\n",
                g_radial_bin_edge[i], g_radial_bin_edge[i + 1], n_sp[i]);
    }
    fclose(fp);
}

static void write_fabric_stage_snapshots(const char *stage)
{
    char rel[128];

    snprintf(rel, sizeof(rel), "report/sphere_fabric_radial_%s.csv", stage);
    write_sphere_fabric_radial_bins_rel(rel);
    snprintf(rel, sizeof(rel), "report/strip_axis_y_%s.csv", stage);
    write_strip_axis_y_bins_rel(rel);
}
#endif /* BR2_D3_P3 radial bins */

#ifdef BR2_D3_P3
static int g_p5_pf_armed_end = 0;
static int *g_p5_pf_armed = NULL;

static void bond_mid_geom(int b, double *x, double *y, double *yf,
                          double *xf, double *rf)
{
    int a = bond_sphereA[b], c = bond_sphereB[b];
    *x = 0.5 * (sphere_x[a] + sphere_x[c]);
    *y = 0.5 * (sphere_y[a] + sphere_y[c]);
    *yf = fabs(*y) / RD_META;
    *xf = fabs(*x) / RD_META;
    *rf = sqrt((*x) * (*x) + (*y) * (*y)) / RD_META;
}

static const char *p3_geom_zone_name(int zone)
{
    switch (zone) {
    case GEOM_ZONE_DEM:        return "DEM";
    case GEOM_ZONE_INTERFACE:  return "INTERFACE";
    case GEOM_ZONE_FAR_FEM:    return "FAR";
    default:                   return "OUTSIDE";
    }
}

static void write_first_break_diag(const GeometryMask *mask,
                                   int step, int bond_id,
                                   double x, double y)
{
    FILE *fp;
    double z_mid = 0.5 * META_THICK;
    double x_over_Rd = x / RD_META;
    double y_over_Rd = y / RD_META;
    double r_over_Rd = sqrt(x * x + y * y) / RD_META;
    double dist_axis = fabs(x) / RD_META;
    int on_axis = (dist_axis < P3_LOAD_AXIS_XF) ? 1 : 0;
    int gz = mask ? geometry_mask_classify(mask, x, y, z_mid)
                  : GEOM_ZONE_OUTSIDE;

    fp = fopen(out_subpath("report/first_break_diag.csv"), "w");
    if (!fp)
        return;
    fprintf(fp, "pack_seed,step,bond_id,x,y,r_over_Rd,x_over_Rd,y_over_Rd,"
                "geom_zone,on_load_axis,distance_to_axis_over_Rd\n");
    fprintf(fp, "%u,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e,%s,%d,%.8e\n",
            g_pack_seed, step, bond_id, x, y, r_over_Rd, x_over_Rd, y_over_Rd,
            p3_geom_zone_name(gz), on_axis, dist_axis);
    fclose(fp);
}

#if P7_ORIENT_FT_ENABLE
static void p7_assign_ff_ft(int b)
{
    int a = bond_sphereA[b], c = bond_sphereB[b];
    double mx, my, yf, dx, dy, dz, L, cos_v;

    mx = 0.5 * (sphere_x[a] + sphere_x[c]);
    my = 0.5 * (sphere_y[a] + sphere_y[c]);
    (void)mx;
    yf = fabs(my) / RD_META;
    if (yf < CORE_YF) {
        bond_ft[b] = P7_FT_CORE;
    } else if (yf >= POLAR_YF) {
        bond_ft[b] = P7_FT_POLAR;
    } else {
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        cos_v = cos(P7_MID_VERT_DEG * M_PI / 180.0);
        if (L > 1.0e-30 && fabs(dy) / L >= cos_v)
            bond_ft[b] = P7_FT_MID_VERT;
        else
            bond_ft[b] = P7_FT_MID_DIAG;
    }
#if P7B_SYMM_ENABLE
#if P7B_CORE_ONLY
    if (my < 0.0 && yf < CORE_YF)
        bond_ft[b] *= P7B_BOT_FT_SCALE;
#else
    if (my < 0.0 && yf >= CORE_YF && yf < POLAR_YF)
        bond_ft[b] *= P7B_BOT_FT_SCALE;
#endif
#endif
}
#endif

#if P8_CORE_FIRST_ENABLE
static int g_p8_gate_open_end = 0;

static int p8_count_broken_ff_core(void)
{
    int b, n = 0;
    double xg, yg, yf, xf, rf;

    for (b = 0; b < bond_num; ++b) {
        if (bond_type_of(b) != 0)
            continue;
        if (bond_active[b] != BOND_BROKEN)
            continue;
        bond_mid_geom(b, &xg, &yg, &yf, &xf, &rf);
        if (yf < CORE_YF)
            n++;
    }
    return n;
}

static void p8_update_core_first_gate(void)
{
    int b, n_core, gate_open;
    double xg, yg, yf, xf, rf;

    n_core = p8_count_broken_ff_core();
    gate_open = (n_core >= P8_CORE_MIN_BROKEN);
    g_p8_gate_open_end = gate_open;
    for (b = 0; b < bond_num; ++b) {
        if (bond_type_of(b) != 0)
            continue;
        if (bond_active[b] != BOND_ACTIVE)
            continue;
        if (gate_open) {
#if P7_ORIENT_FT_ENABLE
            p7_assign_ff_ft(b);
#endif
            continue;
        }
        bond_mid_geom(b, &xg, &yg, &yf, &xf, &rf);
        if (yf < CORE_YF) {
#if P7_ORIENT_FT_ENABLE
            p7_assign_ff_ft(b);
#endif
        } else {
            bond_ft[b] = FT_STRONG;
        }
    }
}
#endif

#if P4_VTK_BURST_ENABLE
static int p4_vtk_want(int step, int step_end, int every)
{
    if (step > 0 && step <= P4_VTK_BURST_MAX &&
        (step % P4_VTK_BURST_EVERY) == 0)
        return 1;
    return vtk_timeline_want(step, step_end, every);
}
#else
static int p4_vtk_want(int step, int step_end, int every)
{
    return vtk_timeline_want(step, step_end, every);
}
#endif

#if P5_PF_DEBOND_ENABLE
static void p5_update_pf_arm(void)
{
    int b, s, n_arm = 0;

    for (b = 0; b < bond_num; ++b) {
        int a, c, free_id, cnt;

        if (bond_type_of(b) != 1)
            continue;
        if (g_p5_pf_armed && g_p5_pf_armed[b]) {
            n_arm++;
            continue;
        }
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        free_id = (sphere_motion_mode[a] == MOTION_FREE) ? a : c;
        cnt = 0;
        for (s = 0; s < bond_num; ++s) {
            int sa, sc;
            if (bond_type_of(s) != 0)
                continue;
            if (bond_active[s] != BOND_BROKEN)
                continue;
            sa = bond_sphereA[s];
            sc = bond_sphereB[s];
            if (sa == free_id || sc == free_id)
                cnt++;
        }
        if (cnt >= P5_PF_FF_BROKEN_N) {
            bond_ft[b] = P5_PF_FT_N;
            if (g_p5_pf_armed)
                g_p5_pf_armed[b] = 1;
            n_arm++;
        }
    }
    g_p5_pf_armed_end = n_arm;
}
#endif

#if P4_MORPH_ENABLE
/* Returns 1 if all morphology gates pass. */
static int write_p4_morph_report(void)
{
    char path[512];
    FILE *ev, *mp, *ms;
    int bid[256], n_ev = 0, i, p4_pass = 1;
    double yf[256], xf[256], yv[256], rf;
    double xv;
    int step_ev[256];
    double cloud_yf = 0.0, cloud_xf = 0.0;
    int n_core10 = 0, n_top = 0, n_bot = 0, n_rad_ok = 0, n_rad = 0;
    int pass_yf = 0, pass_xf = 0, pass_core10 = 0, pass_sym = 0, pass_rad = 0;

    snprintf(path, sizeof(path), "%s/events/bond_break.csv", br2_out_base());
    ev = fopen(path, "r");
    if (!ev)
        return 0;
    {
        char line[256];
        if (!fgets(line, sizeof(line), ev)) {
            fclose(ev);
            return 0;
        }
        while (n_ev < 256 && fgets(line, sizeof(line), ev)) {
            double tdummy;
            int ty;
            if (sscanf(line, "%d,%lf,%d,%d",
                       &step_ev[n_ev], &tdummy, &bid[n_ev], &ty) != 4)
                continue;
            if (bid[n_ev] < 0 || bid[n_ev] >= bond_num)
                continue;
            bond_mid_geom(bid[n_ev], &xv, &yv[n_ev], &yf[n_ev], &xf[n_ev], &rf);
            n_ev++;
        }
    }
    fclose(ev);

    snprintf(path, sizeof(path), "%s/report/p4_morph.csv", br2_out_base());
    mp = fopen(path, "w");
    if (mp) {
        fprintf(mp, "ord,step,bond_id,x,y,y_over_Rd,x_over_Rd,r_over_Rd,zone\n");
        for (i = 0; i < n_ev; ++i) {
            const char *zn = (yf[i] < CORE_YF) ? "core" :
                             (yf[i] < POLAR_YF) ? "mid" : "polar";
            double xg, yg, rf;
            bond_mid_geom(bid[i], &xg, &yg, &yf[i], &xf[i], &rf);
            fprintf(mp, "%d,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e,%s\n",
                    i + 1, step_ev[i], bid[i], xg, yg, yf[i], xf[i], rf, zn);
        }
        fclose(mp);
    }

    if (n_ev > 0) {
        for (i = 0; i < n_ev; ++i) {
            cloud_yf += yf[i];
            cloud_xf += xf[i];
        }
        cloud_yf /= (double)n_ev;
        cloud_xf /= (double)n_ev;
    }
    for (i = 0; i < n_ev && i < 10; ++i)
        if (yf[i] < CORE_YF)
            n_core10++;
    for (i = 0; i < n_ev && i < 20; ++i) {
        if (yv[i] > 0.0) n_top++;
        if (yv[i] < 0.0) n_bot++;
    }
    for (i = 1; i < n_ev && i < 20; ++i) {
        n_rad++;
        if (yf[i] + 0.02 >= yf[i - 1])
            n_rad_ok++;
    }

    pass_yf = (n_ev > 0 && cloud_yf < 0.35) ? 1 : 0;
    pass_xf = (n_ev > 0 && cloud_xf < 0.25) ? 1 : 0;
    pass_core10 = (n_ev >= 10 && n_core10 >= 5) ? 1 :
                  (n_ev > 0 && n_ev < 10 && n_core10 * 2 >= n_ev) ? 1 : 0;
    pass_sym = (n_ev >= 20 &&
                fabs((double)n_top - (double)n_bot) / 20.0 < 0.30) ? 1 : 0;
    pass_rad = (n_rad > 0 && (double)n_rad_ok / (double)n_rad >= 0.60) ? 1 : 0;
    p4_pass = pass_yf && pass_xf && pass_core10 && pass_sym && pass_rad;

    ms = fopen(out_subpath("report/p4_morph_summary.csv"), "w");
    if (ms) {
        fprintf(ms, "metric,value\n");
        fprintf(ms, "n_break_events,%d\n", n_ev);
        fprintf(ms, "cloud_yf_mean,%.8e\n", cloud_yf);
        fprintf(ms, "cloud_xf_mean,%.8e\n", cloud_xf);
        fprintf(ms, "first10_core_frac,%.8e\n",
                n_ev > 0 ? (double)n_core10 / (double)(n_ev < 10 ? n_ev : 10)
                         : 0.0);
        fprintf(ms, "first20_n_top,%d\n", n_top);
        fprintf(ms, "first20_n_bot,%d\n", n_bot);
        fprintf(ms, "radial_spread_frac,%.8e\n",
                n_rad > 0 ? (double)n_rad_ok / (double)n_rad : 0.0);
        fprintf(ms, "pass_cloud_yf_lt_0.35,%s\n", pass_yf ? "PASS" : "FAIL");
        fprintf(ms, "pass_cloud_xf_lt_0.25,%s\n", pass_xf ? "PASS" : "FAIL");
        fprintf(ms, "pass_first10_core,%s\n", pass_core10 ? "PASS" : "FAIL");
        fprintf(ms, "pass_first20_symmetry,%s\n", pass_sym ? "PASS" : "FAIL");
        fprintf(ms, "pass_radial_spread,%s\n", pass_rad ? "PASS" : "FAIL");
        fprintf(ms, "P4_morph_overall,%s\n", p4_pass ? "PASS" : "FAIL");
        fclose(ms);
    }
    return p4_pass;
}
#endif

/* BFS hop from PROXY (hop0). Caller frees *out_hop. Returns max_hop. */
static int p3_build_hop(int **out_hop)
{
    int *hop, *queue, i, b, qh = 0, qt = 0, max_h = 0;

    if (!out_hop)
        return -1;
    *out_hop = NULL;
    hop = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    queue = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    if (!hop || !queue) {
        free(hop);
        free(queue);
        return -1;
    }
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] == MOTION_PROXY) {
            hop[i] = 0;
            queue[qt++] = i;
        } else {
            hop[i] = -1;
        }
    }
    while (qh < qt) {
        int u = queue[qh++];
        int hu = hop[u];
        for (b = 0; b < bond_num; ++b) {
            int a, c, v;
            if (bond_active[b] != BOND_ACTIVE) continue;
            a = bond_sphereA[b];
            c = bond_sphereB[b];
            if (a == u) v = c;
            else if (c == u) v = a;
            else continue;
            if (hop[v] >= 0) continue;
            hop[v] = hu + 1;
            queue[qt++] = v;
        }
    }
    for (i = 0; i < sphere_num; ++i)
        if (hop[i] > max_h)
            max_h = hop[i];
    free(queue);
    *out_hop = hop;
    return max_h;
}

/* AJ1b: skip compressive transmit on marked cross_0_1 / cross_1_2 bonds. */
static int g_n_aj_c01 = 0;
static int g_n_aj_c12 = 0;
static int g_n_aj2 = 0;

static void mark_p3_aj_down(int *hop)
{
    int b;

    free(proto_aj_c01_down_mark);
    proto_aj_c01_down_mark = NULL;
    g_n_aj_c01 = 0;
    g_n_aj_c12 = 0;
    proto_aj_c01_down_comp_zero = 0;
#if !P3_AJ1_ENABLE
    return;
#else
    if (!hop || !g_sy0 || bond_num <= 0)
        return;
    proto_aj_c01_down_mark = (int *)calloc((size_t)bond_num, sizeof(int));
    if (!proto_aj_c01_down_mark)
        return;
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        int ha, hb, h1, h2, mark = 0;
        double ny0, yf;
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num)
            continue;
        ha = hop[a];
        hb = hop[c];
        if ((ha == 0 && hb == 1) || (ha == 1 && hb == 0)) {
            h1 = (ha == 1) ? a : c;
            ny0 = g_sy0[h1] - g_sy0[(ha == 0) ? a : c];
            if (ny0 < 0.0) {
                mark = 1;
                g_n_aj_c01++;
            }
        } else if ((ha == 1 && hb == 2) || (ha == 2 && hb == 1)) {
            h1 = (ha == 1) ? a : c;
            h2 = (ha == 1) ? c : a;
            ny0 = g_sy0[h1] - g_sy0[h2];
            yf = fabs(g_sy0[h1]) / RD_META;
            /* hop1 below hop2, or hop1 in mid band (cross_1_2 hotspot). */
            if (ny0 < 0.0 || yf >= CORE_YF)
                mark = 1;
            if (mark)
                g_n_aj_c12++;
        }
        if (mark)
            proto_aj_c01_down_mark[b] = 1;
    }
    proto_aj_c01_down_comp_zero = 1;
    printf("[BR2_D3_P3] AJ1b skip-mark c01=%d c12=%d total=%d / bond_num=%d "
           "(compressive transmit off)\n",
           g_n_aj_c01, g_n_aj_c12, g_n_aj_c01 + g_n_aj_c12, bond_num);
#endif
}

/* AJ2: mark cross_1_2 horiz bonds that pull hop1 inward under tension. */
static void mark_p3_aj2_c12_in(int *hop)
{
    int b;
    const double cos_lim = cos(P3_HOP_HORIZ_DEG * M_PI / 180.0);
    const double eps = 1.0e-30;

    free(proto_aj2_c12_in_mark);
    proto_aj2_c12_in_mark = NULL;
    g_n_aj2 = 0;
    proto_aj2_c12_ten_zero = 0;
    proto_aj2_c12_ten_skip_break = 0;
#if !P3_AJ2_ENABLE
    (void)hop;
    (void)cos_lim;
    return;
#else
    if (!hop || bond_num <= 0)
        return;
    proto_aj2_c12_in_mark = (int *)calloc((size_t)bond_num, sizeof(int));
    if (!proto_aj2_c12_in_mark)
        return;
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        int ha, hb, ih1;
        double dx, dy, dz, L, nx, sx_h, fx_a, fx_h, fout_h1;
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num)
            continue;
        ha = hop[a];
        hb = hop[c];
        if (!((ha == 1 && hb == 2) || (ha == 2 && hb == 1)))
            continue;
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        if (L < eps)
            continue;
        nx = dx / L;
        if (fabs(nx) < cos_lim)
            continue; /* not near-horizontal */
        ih1 = (ha == 1) ? a : c;
        sx_h = (fabs(sphere_x[ih1]) > eps) ?
               ((sphere_x[ih1] > 0.0) ? 1.0 : -1.0) : 1.0;
        /* assume fn=+1: same fout_h1 sign as dump_hop1_cancel */
        fx_a = -1.0 * nx;
        fx_h = (ih1 == a) ? fx_a : -fx_a;
        fout_h1 = fx_h * sx_h;
        if (fout_h1 < 0.0) {
            proto_aj2_c12_in_mark[b] = 1;
            g_n_aj2++;
        }
    }
    proto_aj2_c12_ten_zero = 1;
#if P3_AJ2C_ENABLE
    proto_aj2_c12_ten_skip_break = 1;
    printf("[BR2_D3_P3] AJ2c skip-mark c12_horiz_in=%d / bond_num=%d "
           "(tensile transmit+break off)\n",
           g_n_aj2, bond_num);
#else
    printf("[BR2_D3_P3] AJ2 skip-mark c12_horiz_in=%d / bond_num=%d "
           "(tensile transmit off)\n",
           g_n_aj2, bond_num);
#endif
#endif
}

/* Path-only dump stops at step 58 when BR2_D3_PATH_ONLY is defined. */
#ifdef BR2_D3_PATH_ONLY
#define P3_PATH_DUMP_STEP 58
#endif

static void dump_ff_bond_radial(int step, const char *tag)
{
    FILE *f;
    char path[512];
    int b;

    snprintf(path, sizeof(path),
             "%s/monitor/ff_bond_radial_%s_step%d.csv", br2_out_base(), tag, step);
    f = fopen(path, "w");
    if (!f) return;
    fprintf(f, "bond_id,x,y,y_over_Rd,r_over_Rd,fn,util,tensile,active\n");
    for (b = 0; b < bond_num; ++b) {
        int a, c, ma, mb, tensile, active;
        double mx, my, rr, yf, fn, util;

        if (bond_type_of(b) != 0) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        ma = sphere_motion_mode[a];
        mb = sphere_motion_mode[c];
        if (!(ma == MOTION_FREE && mb == MOTION_FREE)) continue;
        mx = 0.5 * (sphere_x[a] + sphere_x[c]);
        my = 0.5 * (sphere_y[a] + sphere_y[c]);
        rr = sqrt(mx * mx + my * my) / RD_META;
        yf = fabs(my) / RD_META;
        fn = bond_fn[b];
        util = (FT_BREAK > 0.0) ? (fabs(fn) / FT_BREAK) : 0.0;
        tensile = (fn > 0.0) ? 1 : 0;
        active = (bond_active[b] == BOND_ACTIVE) ? 1 : 0;
        fprintf(f, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%d,%d\n",
                b, mx, my, yf, rr, fn, util, tensile, active);
    }
    fclose(f);
    printf("[BR2_D3_P3] ff_bond_radial %s step=%d -> %s\n", tag, step, path);
}

/* PF: Fn sign + axial Fx on FREE (fout>0 = outward = |x| increasing). */
static void dump_pf_bond_path(int step)
{
    FILE *f;
    char path[512];
    int b, n_ten = 0, n_comp = 0, n_fout_pos = 0, n_fout_neg = 0;
    double sum_fout = 0.0;

    snprintf(path, sizeof(path),
             "%s/monitor/pf_bond_path_step%d.csv", br2_out_base(), step);
    f = fopen(path, "w");
    if (!f) return;
    fprintf(f,
            "bond_id,free_id,proxy_id,free_x,free_y,proxy_x,proxy_y,"
            "fn,tensile,fx_free,fout_free,free_ux,proxy_ux,"
            "free_ux_out,proxy_ux_out,active\n");
    for (b = 0; b < bond_num; ++b) {
        int a, c, ifree, iproxy, ma, mb, tensile, active;
        double dx, dy, dz, L, nx, fn, fx_a, fx_free, fout;
        double free_ux, proxy_ux, free_sx, proxy_sx;
        const double eps = 1.0e-30;

        if (bond_type_of(b) != 1) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        ma = sphere_motion_mode[a];
        mb = sphere_motion_mode[c];
        if (!((ma == MOTION_PROXY && mb == MOTION_FREE) ||
              (ma == MOTION_FREE && mb == MOTION_PROXY)))
            continue;
        ifree = (ma == MOTION_FREE) ? a : c;
        iproxy = (ma == MOTION_PROXY) ? a : c;
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        nx = (L > eps) ? (dx / L) : 0.0;
        fn = bond_fn[b];
        fx_a = -fn * nx; /* force on A; C gets -fx_a */
        fx_free = (ifree == a) ? fx_a : -fx_a;
        free_sx = (fabs(sphere_x[ifree]) > eps) ?
                  ((sphere_x[ifree] > 0.0) ? 1.0 : -1.0) : 0.0;
        proxy_sx = (fabs(sphere_x[iproxy]) > eps) ?
                   ((sphere_x[iproxy] > 0.0) ? 1.0 : -1.0) : 0.0;
        fout = fx_free * free_sx;
        free_ux = (g_sx0) ? (sphere_x[ifree] - g_sx0[ifree]) : 0.0;
        proxy_ux = (g_sx0) ? (sphere_x[iproxy] - g_sx0[iproxy]) : 0.0;
        tensile = (fn > 0.0) ? 1 : 0;
        active = (bond_active[b] == BOND_ACTIVE) ? 1 : 0;
        if (active) {
            if (tensile) n_ten++; else n_comp++;
            sum_fout += fout;
            if (fout > 0.0) n_fout_pos++;
            else if (fout < 0.0) n_fout_neg++;
        }
        fprintf(f,
                "%d,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e,%d,%.8e,%.8e,"
                "%.8e,%.8e,%.8e,%.8e,%d\n",
                b, ifree, iproxy,
                sphere_x[ifree], sphere_y[ifree],
                sphere_x[iproxy], sphere_y[iproxy],
                fn, tensile, fx_free, fout,
                free_ux, proxy_ux,
                free_ux * free_sx, proxy_ux * proxy_sx, active);
    }
    fclose(f);
    {
        FILE *s = fopen(out_subpath("monitor/pf_bond_path_summary.csv"), "w");
        if (s) {
            fprintf(s, "metric,value\n");
            fprintf(s, "step,%d\n", step);
            fprintf(s, "n_pf_ten,%d\n", n_ten);
            fprintf(s, "n_pf_comp,%d\n", n_comp);
            fprintf(s, "n_fout_outward,%d\n", n_fout_pos);
            fprintf(s, "n_fout_inward,%d\n", n_fout_neg);
            fprintf(s, "sum_fout_free,%.8e\n", sum_fout);
            fprintf(s, "note,fout>0 means PF axial Fx increases |x| of FREE\n");
            fclose(s);
        }
    }
    printf("[BR2_D3_P3] pf_bond_path step=%d ten=%d comp=%d "
           "fout+/-=%d/%d sum_fout=%.3e -> %s\n",
           step, n_ten, n_comp, n_fout_pos, n_fout_neg, sum_fout, path);
}

/* FREE sphere ux: ux_out>0 = moving away from x=0. */
static void dump_free_ux(int step)
{
    FILE *f;
    char path[512];
    int i;
    double sum_core = 0.0, sum_mid = 0.0, sum_polar = 0.0;
    int n_core = 0, n_mid = 0, n_polar = 0;
    int n_core_out = 0, n_mid_out = 0;

    snprintf(path, sizeof(path),
             "%s/monitor/free_ux_step%d.csv", br2_out_base(), step);
    f = fopen(path, "w");
    if (!f) return;
    fprintf(f, "sphere_id,x,y,y_over_Rd,r_over_Rd,ux,uy,ux_out,zone\n");
    for (i = 0; i < sphere_num; ++i) {
        double ux, uy, sx, ux_out, yf, rr;
        const char *zn;

        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        ux = (g_sx0) ? (sphere_x[i] - g_sx0[i]) : 0.0;
        uy = (g_sy0) ? (sphere_y[i] - g_sy0[i]) : 0.0;
        sx = (fabs(sphere_x[i]) > 1.0e-30) ?
             ((sphere_x[i] > 0.0) ? 1.0 : -1.0) : 0.0;
        ux_out = ux * sx;
        yf = fabs(sphere_y[i]) / RD_META;
        rr = sqrt(sphere_x[i] * sphere_x[i] + sphere_y[i] * sphere_y[i]) /
             RD_META;
        if (yf < CORE_YF) {
            zn = "core";
            sum_core += ux_out;
            n_core++;
            if (ux_out > 0.0) n_core_out++;
        } else if (yf < POLAR_YF) {
            zn = "mid";
            sum_mid += ux_out;
            n_mid++;
            if (ux_out > 0.0) n_mid_out++;
        } else {
            zn = "polar";
            sum_polar += ux_out;
            n_polar++;
        }
        fprintf(f, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%s\n",
                i, sphere_x[i], sphere_y[i], yf, rr, ux, uy, ux_out, zn);
    }
    fclose(f);
    {
        FILE *s = fopen(out_subpath("monitor/free_ux_summary.csv"), "w");
        if (s) {
            fprintf(s, "metric,value\n");
            fprintf(s, "step,%d\n", step);
            fprintf(s, "n_core,%d\n", n_core);
            fprintf(s, "mean_ux_out_core,%.8e\n",
                    n_core ? sum_core / (double)n_core : 0.0);
            fprintf(s, "frac_ux_out_pos_core,%.8e\n",
                    n_core ? (double)n_core_out / (double)n_core : 0.0);
            fprintf(s, "n_mid,%d\n", n_mid);
            fprintf(s, "mean_ux_out_mid,%.8e\n",
                    n_mid ? sum_mid / (double)n_mid : 0.0);
            fprintf(s, "frac_ux_out_pos_mid,%.8e\n",
                    n_mid ? (double)n_mid_out / (double)n_mid : 0.0);
            fprintf(s, "n_polar,%d\n", n_polar);
            fprintf(s, "mean_ux_out_polar,%.8e\n",
                    n_polar ? sum_polar / (double)n_polar : 0.0);
            fprintf(s, "note,ux from post-settle ref; ux_out=ux*sign(x)\n");
            fclose(s);
        }
    }
    printf("[BR2_D3_P3] free_ux step=%d core_mean_out=%.3e mid_mean_out=%.3e "
           "-> %s\n",
           step,
           n_core ? sum_core / (double)n_core : 0.0,
           n_mid ? sum_mid / (double)n_mid : 0.0, path);
}

/* hop BFS dumps use P3_HOP_HORIZ_DEG (defined above AJ markers). */

static void dump_hop1_cancel(int step)
{
    int *hop = NULL, *queue = NULL;
    int i, b, qh = 0, qt = 0, max_hop = 0;
    int n_h0 = 0, n_h1 = 0, n_h2 = 0, n_un = 0;
    int c01_n = 0, c01_h = 0, c01_sep = 0, c01_app = 0;
    int c12_n = 0, c12_h = 0, c12_sep = 0, c12_app = 0;
    int w1_n = 0, w1_h = 0, w1_sep = 0, w1_app = 0, w1_opp = 0;
    double c01_fout = 0.0, c12_fout_h1 = 0.0, w1_fout = 0.0;
    double c01_fn = 0.0, c12_fn = 0.0, w1_fn = 0.0;
    const double cos_lim = cos(P3_HOP_HORIZ_DEG * M_PI / 180.0);
    const double eps = 1.0e-30;
    const double du_eps = 1.0e-16;
    FILE *fb, *fs;
    char path[512];

    hop = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    queue = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    if (!hop || !queue) {
        free(hop); free(queue);
        return;
    }
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] == MOTION_PROXY) {
            hop[i] = 0;
            queue[qt++] = i;
            n_h0++;
        } else {
            hop[i] = -1;
        }
    }
    while (qh < qt) {
        int u = queue[qh++];
        int hu = hop[u];
        for (b = 0; b < bond_num; ++b) {
            int a, c, v;
            if (bond_active[b] != BOND_ACTIVE) continue;
            a = bond_sphereA[b];
            c = bond_sphereB[b];
            if (a == u) v = c;
            else if (c == u) v = a;
            else continue;
            if (hop[v] >= 0) continue;
            hop[v] = hu + 1;
            queue[qt++] = v;
        }
    }
    for (i = 0; i < sphere_num; ++i) {
        if (hop[i] > max_hop) max_hop = hop[i];
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        if (hop[i] == 1) n_h1++;
        else if (hop[i] == 2) n_h2++;
        else if (hop[i] < 0) n_un++;
    }

    snprintf(path, sizeof(path),
             "%s/monitor/hop1_bonds_step%d.csv", br2_out_base(), step);
    fb = fopen(path, "w");
    if (fb)
        fprintf(fb,
                "bond_id,role,class,a,c,ha,hb,fn,du,sep_app,"
                "fout_on_h1,ux_out_a,ux_out_b,pair_oppose\n");

    for (b = 0; b < bond_num; ++b) {
        int a, c, ha, hb, hmin, hmax, horiz, oppose, kin_a, kin_b;
        double dx, dy, dz, L, nx, ny, du, fn, fx_a, sx_a, sx_c;
        double ux_a, ux_c, uxa_out, uxc_out, fout_h1;
        const char *role, *cls, *sa;

        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        ha = hop[a];
        hb = hop[c];
        if (ha < 0 || hb < 0) continue;
        hmin = (ha < hb) ? ha : hb;
        hmax = (ha > hb) ? ha : hb;
        if (!((hmin == 0 && hmax == 1) ||
              (hmin == 1 && hmax == 2) ||
              (ha == 1 && hb == 1)))
            continue;

        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        if (L < eps) continue;
        nx = dx / L;
        ny = dy / L;
        fn = bond_fn[b];
        du = L - bond_L0[b];
        sa = (du > du_eps) ? "sep" : ((du < -du_eps) ? "app" : "zero");
        horiz = (fabs(nx) >= cos_lim);
        if (horiz) cls = "horiz";
        else if (fabs(ny) >= cos_lim) cls = "vert";
        else cls = "oblique";

        sx_a = (fabs(sphere_x[a]) > eps) ?
               ((sphere_x[a] > 0.0) ? 1.0 : -1.0) : 1.0;
        sx_c = (fabs(sphere_x[c]) > eps) ?
               ((sphere_x[c] > 0.0) ? 1.0 : -1.0) : 1.0;
        ux_a = (g_sx0) ? (sphere_x[a] - g_sx0[a]) : 0.0;
        ux_c = (g_sx0) ? (sphere_x[c] - g_sx0[c]) : 0.0;
        uxa_out = ux_a * sx_a;
        uxc_out = ux_c * sx_c;
        kin_a = (uxa_out > du_eps) ? 1 : ((uxa_out < -du_eps) ? -1 : 0);
        kin_b = (uxc_out > du_eps) ? 1 : ((uxc_out < -du_eps) ? -1 : 0);
        oppose = (kin_a != 0 && kin_b != 0 && kin_a != kin_b) ? 1 : 0;
        fx_a = -fn * nx;

        if (hmin == 0 && hmax == 1) {
            int ifree = (ha == 1) ? a : c;
            double sx_f = (fabs(sphere_x[ifree]) > eps) ?
                          ((sphere_x[ifree] > 0.0) ? 1.0 : -1.0) : 1.0;
            double fx_f = (ifree == a) ? fx_a : -fx_a;
            role = "cross_0_1";
            fout_h1 = fx_f * sx_f;
            c01_n++;
            c01_fn += fn;
            c01_fout += fout_h1;
            if (horiz) {
                c01_h++;
                if (du > du_eps) c01_sep++;
                else if (du < -du_eps) c01_app++;
            }
        } else if (hmin == 1 && hmax == 2) {
            int ih1 = (ha == 1) ? a : c;
            double sx_h = (fabs(sphere_x[ih1]) > eps) ?
                          ((sphere_x[ih1] > 0.0) ? 1.0 : -1.0) : 1.0;
            double fx_h = (ih1 == a) ? fx_a : -fx_a;
            role = "cross_1_2";
            fout_h1 = fx_h * sx_h;
            c12_n++;
            c12_fn += fn;
            if (horiz) {
                c12_h++;
                c12_fout_h1 += fout_h1;
                if (du > du_eps) c12_sep++;
                else if (du < -du_eps) c12_app++;
            }
        } else {
            role = "within_1";
            fout_h1 = fx_a * sx_a;
            w1_n++;
            w1_fn += fn;
            w1_fout += fout_h1;
            if (horiz) {
                w1_h++;
                if (du > du_eps) w1_sep++;
                else if (du < -du_eps) w1_app++;
                if (oppose) w1_opp++;
            }
        }

        if (fb)
            fprintf(fb, "%d,%s,%s,%d,%d,%d,%d,%.8e,%.8e,%s,%.8e,%.8e,%.8e,%d\n",
                    b, role, cls, a, c, ha, hb, fn, du, sa,
                    fout_h1, uxa_out, uxc_out, oppose);
    }
    if (fb) fclose(fb);

    fs = fopen(out_subpath("monitor/hop1_cancel_summary.csv"), "w");
    if (fs) {
        fprintf(fs, "metric,value\n");
        fprintf(fs, "step,%d\n", step);
        fprintf(fs, "n_proxy_hop0,%d\n", n_h0);
        fprintf(fs, "n_hop1,%d\n", n_h1);
        fprintf(fs, "n_hop2,%d\n", n_h2);
        fprintf(fs, "n_free_unreach,%d\n", n_un);
        fprintf(fs, "max_hop,%d\n", max_hop);
        fprintf(fs, "c01_n,%d\n", c01_n);
        fprintf(fs, "c01_horiz,%d\n", c01_h);
        fprintf(fs, "c01_horiz_sep,%d\n", c01_sep);
        fprintf(fs, "c01_horiz_app,%d\n", c01_app);
        fprintf(fs, "c01_sum_fout_h1,%.8e\n", c01_fout);
        fprintf(fs, "c01_sum_fn,%.8e\n", c01_fn);
        fprintf(fs, "c12_n,%d\n", c12_n);
        fprintf(fs, "c12_horiz,%d\n", c12_h);
        fprintf(fs, "c12_horiz_sep,%d\n", c12_sep);
        fprintf(fs, "c12_horiz_app,%d\n", c12_app);
        fprintf(fs, "c12_horiz_fout_on_h1,%.8e\n", c12_fout_h1);
        fprintf(fs, "c12_sum_fn,%.8e\n", c12_fn);
        fprintf(fs, "w1_n,%d\n", w1_n);
        fprintf(fs, "w1_horiz,%d\n", w1_h);
        fprintf(fs, "w1_horiz_sep,%d\n", w1_sep);
        fprintf(fs, "w1_horiz_app,%d\n", w1_app);
        fprintf(fs, "w1_horiz_pair_oppose,%d\n", w1_opp);
        fprintf(fs, "w1_sum_fn,%.8e\n", w1_fn);
        fprintf(fs, "w1_sum_fout_on_A,%.8e\n", w1_fout);
        fprintf(fs, "net_fout_h1_c01_plus_c12h,%.8e\n", c01_fout + c12_fout_h1);
        fprintf(fs, "note,fout>0 outward on hop1; c12_fout is horiz only\n");
        fclose(fs);
    }
    printf("[BR2_D3_P3] hop1 step=%d h1=%d h2=%d unreach=%d "
           "c01 horiz sep/app=%d/%d fout=%.3e "
           "c12 horiz sep/app=%d/%d fout_h1=%.3e net=%.3e\n",
           step, n_h1, n_h2, n_un,
           c01_sep, c01_app, c01_fout,
           c12_sep, c12_app, c12_fout_h1,
           c01_fout + c12_fout_h1);
    free(hop);
    free(queue);
}

/* Per-hop FREE ux_out + cross-hop horizontal bond census. */
static void dump_hop_layer_ux(int step)
{
    int *hop = NULL, *queue = NULL;
    int *cnt = NULL, *cnt_pos = NULL, *cnt_center = NULL;
    double *sum_ux = NULL, *sum_abs = NULL, *sum_r = NULL;
    int i, b, h, qh = 0, qt = 0, max_hop = 0;
    const double eps = 1.0e-30;
    const double du_eps = 1.0e-16;
    const double cos_lim = cos(P3_HOP_HORIZ_DEG * M_PI / 180.0);
    FILE *fl, *fc;
    char path[512];

    hop = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    queue = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    if (!hop || !queue) {
        free(hop); free(queue);
        return;
    }
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] == MOTION_PROXY) {
            hop[i] = 0;
            queue[qt++] = i;
        } else {
            hop[i] = -1;
        }
    }
    while (qh < qt) {
        int u = queue[qh++];
        int hu = hop[u];
        for (b = 0; b < bond_num; ++b) {
            int a, c, v;
            if (bond_active[b] != BOND_ACTIVE) continue;
            a = bond_sphereA[b];
            c = bond_sphereB[b];
            if (a == u) v = c;
            else if (c == u) v = a;
            else continue;
            if (hop[v] >= 0) continue;
            hop[v] = hu + 1;
            queue[qt++] = v;
        }
    }
    for (i = 0; i < sphere_num; ++i)
        if (hop[i] > max_hop) max_hop = hop[i];

    cnt = (int *)calloc((size_t)(max_hop + 1), sizeof(int));
    cnt_pos = (int *)calloc((size_t)(max_hop + 1), sizeof(int));
    cnt_center = (int *)calloc((size_t)(max_hop + 1), sizeof(int));
    sum_ux = (double *)calloc((size_t)(max_hop + 1), sizeof(double));
    sum_abs = (double *)calloc((size_t)(max_hop + 1), sizeof(double));
    sum_r = (double *)calloc((size_t)(max_hop + 1), sizeof(double));
    if (!cnt || !cnt_pos || !cnt_center || !sum_ux || !sum_abs || !sum_r)
        goto done;

    for (i = 0; i < sphere_num; ++i) {
        double ux, uy, rr, ux_out, sx;
        int hi;

        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        hi = hop[i];
        if (hi < 1 || hi > max_hop) continue;
        ux = (g_sx0) ? (sphere_x[i] - g_sx0[i]) : 0.0;
        uy = (g_sy0) ? (sphere_y[i] - g_sy0[i]) : 0.0;
        (void)uy;
        sx = (fabs(sphere_x[i]) > eps) ?
             ((sphere_x[i] > 0.0) ? 1.0 : -1.0) : 1.0;
        ux_out = ux * sx;
        rr = sqrt(sphere_x[i] * sphere_x[i] + sphere_y[i] * sphere_y[i]) /
             RD_META;
        cnt[hi]++;
        sum_ux[hi] += ux_out;
        sum_abs[hi] += (ux_out >= 0.0) ? ux_out : -ux_out;
        sum_r[hi] += rr;
        if (ux_out > 0.0) cnt_pos[hi]++;
        if (rr < 0.20) cnt_center[hi]++;
    }

    snprintf(path, sizeof(path),
             "%s/monitor/hop_layer_ux_step%d.csv", br2_out_base(), step);
    fl = fopen(path, "w");
    if (fl) {
        fprintf(fl,
                "hop,n,mean_ux_out,mean_abs_ux_out,frac_ux_out_pos,"
                "mean_r_over_Rd,n_center_r_lt_0.20\n");
        for (h = 1; h <= max_hop; ++h) {
            if (cnt[h] <= 0) continue;
            fprintf(fl, "%d,%d,%.8e,%.8e,%.8e,%.8e,%d\n",
                    h, cnt[h],
                    sum_ux[h] / (double)cnt[h],
                    sum_abs[h] / (double)cnt[h],
                    (double)cnt_pos[h] / (double)cnt[h],
                    sum_r[h] / (double)cnt[h], cnt_center[h]);
        }
        fclose(fl);
    }

    snprintf(path, sizeof(path),
             "%s/monitor/hop_cross_horiz_step%d.csv", br2_out_base(), step);
    fc = fopen(path, "w");
    if (fc) {
        fprintf(fc,
                "hop_lo,hop_hi,n_horiz,n_sep,n_app,sum_fout_lo,sum_fn\n");
        for (h = 0; h < max_hop; ++h) {
            int n_h = 0, n_sep = 0, n_app = 0;
            double sum_fout = 0.0, sum_fn = 0.0;

            for (b = 0; b < bond_num; ++b) {
                int a, c, ha, hb, hmin, hmax, ilo;
                double dx, dy, dz, L, nx, du, fn, fx_a, sx_lo, fout_lo;

                if (bond_active[b] != BOND_ACTIVE) continue;
                a = bond_sphereA[b];
                c = bond_sphereB[b];
                ha = hop[a];
                hb = hop[c];
                if (ha < 0 || hb < 0) continue;
                hmin = (ha < hb) ? ha : hb;
                hmax = (ha > hb) ? ha : hb;
                if (hmin != h || hmax != h + 1) continue;
                dx = sphere_x[a] - sphere_x[c];
                dy = sphere_y[a] - sphere_y[c];
                dz = sphere_z[a] - sphere_z[c];
                L = sqrt(dx * dx + dy * dy + dz * dz);
                if (L < eps || fabs(dx / L) < cos_lim) continue;
                n_h++;
                du = L - bond_L0[b];
                fn = bond_fn[b];
                sum_fn += fn;
                if (du > du_eps) n_sep++;
                else if (du < -du_eps) n_app++;
                ilo = (ha == hmin) ? a : c;
                sx_lo = (fabs(sphere_x[ilo]) > eps) ?
                        ((sphere_x[ilo] > 0.0) ? 1.0 : -1.0) : 1.0;
                fx_a = -fn * (dx / L);
                fout_lo = ((ilo == a) ? fx_a : -fx_a) * sx_lo;
                sum_fout += fout_lo;
            }
            if (n_h > 0)
                fprintf(fc, "%d,%d,%d,%d,%d,%.8e,%.8e\n",
                        h, h + 1, n_h, n_sep, n_app, sum_fout, sum_fn);
        }
        fclose(fc);
    }

    printf("[BR2_D3_P3] hop_layer_ux step=%d max_hop=%d", step, max_hop);
    for (h = 1; h <= max_hop && h <= 5; ++h) {
        if (cnt[h] > 0)
            printf(" h%d_ux_out=%.2e", h, sum_ux[h] / (double)cnt[h]);
    }
    printf(" -> %s/monitor/hop_layer_ux_step%d.csv\n", br2_out_base(), step);

done:
    free(hop);
    free(queue);
    free(cnt);
    free(cnt_pos);
    free(cnt_center);
    free(sum_ux);
    free(sum_abs);
    free(sum_r);
}

static double bond_fx_on_sphere(int b, int i)
{
    int a, c;
    double dx, dy, dz, L, nx, ny, nz, fn, fx, ks;
    double ux, uy, uz, un, usx;
    const double eps = 1.0e-30;

    if (bond_active[b] != BOND_ACTIVE)
        return 0.0;
    a = bond_sphereA[b];
    c = bond_sphereB[b];
    if (i != a && i != c)
        return 0.0;

    dx = sphere_x[a] - sphere_x[c];
    dy = sphere_y[a] - sphere_y[c];
    dz = sphere_z[a] - sphere_z[c];
    L = sqrt(dx * dx + dy * dy + dz * dz);
    if (L < eps)
        return 0.0;
    nx = dx / L;
    ny = dy / L;
    nz = dz / L;
    fn = bond_fn[b];
    fx = -fn * nx;
    ks = bond_ks[b];
    if (ks > 0.0) {
        ux = dx - bond_rx0[b];
        uy = dy - bond_ry0[b];
        uz = dz - bond_rz0[b];
        un = ux * nx + uy * ny + uz * nz;
        usx = ux - un * nx;
        fx += -ks * usx;
    }
    return (i == a) ? fx : -fx;
}

static const char *bond_orient_class(double nx, double ny)
{
    const double cos_lim = cos(P3_HOP_HORIZ_DEG * M_PI / 180.0);
    double ax = fabs(nx), ay = fabs(ny);

    if (ax >= cos_lim) return "horiz";
    if (ay >= cos_lim) return "vert";
    return "oblique";
}

/* hop2 FBD: bond Fx buckets vs total sphere_fx (residual = contact/plate). */
static void dump_hop2_fbd(int step)
{
    int *hop = NULL, *queue = NULL;
    int i, b, qh = 0, qt = 0;
    FILE *fp, *fs;
    char path[512];
    double sum_pf = 0.0, sum_ff_h = 0.0, sum_ff_o = 0.0, sum_ff_v = 0.0;
    double sum_pp = 0.0, sum_bond = 0.0, sum_total = 0.0, sum_res = 0.0;
    int n_h2 = 0;

    hop = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    queue = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    if (!hop || !queue)
        goto done;

    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] == MOTION_PROXY) {
            hop[i] = 0;
            queue[qt++] = i;
        } else {
            hop[i] = -1;
        }
    }
    while (qh < qt) {
        int u = queue[qh++];
        int hu = hop[u];
        for (b = 0; b < bond_num; ++b) {
            int a, c, v;
            if (bond_active[b] != BOND_ACTIVE) continue;
            a = bond_sphereA[b];
            c = bond_sphereB[b];
            if (a == u) v = c;
            else if (c == u) v = a;
            else continue;
            if (hop[v] >= 0) continue;
            hop[v] = hu + 1;
            queue[qt++] = v;
        }
    }

    snprintf(path, sizeof(path),
             "%s/monitor/hop2_fbd_step%d.csv", br2_out_base(), step);
    fp = fopen(path, "w");
    if (!fp)
        goto done;
    fprintf(fp,
            "sphere_id,x,y,y_over_Rd,r_over_Rd,zone,"
            "fx_total,fx_pf,fx_ff_horiz,fx_ff_oblique,fx_ff_vert,fx_pp,"
            "fx_bond_sum,fx_residual\n");

    for (i = 0; i < sphere_num; ++i) {
        double fx_pf = 0.0, fx_ff_h = 0.0, fx_ff_o = 0.0, fx_ff_v = 0.0;
        double fx_pp = 0.0, fx_bond = 0.0, fx_tot, fx_res, yf, rr;
        const char *zn;

        if (sphere_motion_mode[i] != MOTION_FREE || hop[i] != 2)
            continue;

        for (b = 0; b < bond_num; ++b) {
            int a, c, ty;
            double dx, dy, dz, L, nx, ny, fxi;
            const char *cls;
            const double eps = 1.0e-30;

            if (bond_active[b] != BOND_ACTIVE) continue;
            a = bond_sphereA[b];
            c = bond_sphereB[b];
            if (a != i && c != i) continue;
            fxi = bond_fx_on_sphere(b, i);
            ty = bond_type_of(b);
            dx = sphere_x[a] - sphere_x[c];
            dy = sphere_y[a] - sphere_y[c];
            dz = sphere_z[a] - sphere_z[c];
            L = sqrt(dx * dx + dy * dy + dz * dz);
            if (L < eps) continue;
            nx = dx / L;
            ny = dy / L;
            cls = bond_orient_class(nx, ny);
            if (ty == 1)
                fx_pf += fxi;
            else if (ty == 0) {
                if (cls[0] == 'h') fx_ff_h += fxi;
                else if (cls[0] == 'o') fx_ff_o += fxi;
                else fx_ff_v += fxi;
            } else
                fx_pp += fxi;
            fx_bond += fxi;
        }

        fx_tot = sphere_fx[i];
        fx_res = fx_tot - fx_bond;
        yf = fabs(sphere_y[i]) / RD_META;
        rr = sqrt(sphere_x[i] * sphere_x[i] + sphere_y[i] * sphere_y[i]) /
             RD_META;
        if (yf < CORE_YF) zn = "core";
        else if (yf < POLAR_YF) zn = "mid";
        else zn = "polar";

        n_h2++;
        sum_pf += fx_pf;
        sum_ff_h += fx_ff_h;
        sum_ff_o += fx_ff_o;
        sum_ff_v += fx_ff_v;
        sum_pp += fx_pp;
        sum_bond += fx_bond;
        sum_total += fx_tot;
        sum_res += fx_res;

        fprintf(fp,
                "%d,%.8e,%.8e,%.8e,%.8e,%s,"
                "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                i, sphere_x[i], sphere_y[i], yf, rr, zn,
                fx_tot, fx_pf, fx_ff_h, fx_ff_o, fx_ff_v, fx_pp,
                fx_bond, fx_res);
    }
    fclose(fp);

    fs = fopen(out_subpath("monitor/hop2_fbd_summary.csv"), "w");
    if (fs) {
        fprintf(fs, "metric,value\n");
        fprintf(fs, "step,%d\n", step);
        fprintf(fs, "n_hop2,%d\n", n_h2);
        fprintf(fs, "sum_fx_total,%.8e\n", sum_total);
        fprintf(fs, "sum_fx_pf,%.8e\n", sum_pf);
        fprintf(fs, "sum_fx_ff_horiz,%.8e\n", sum_ff_h);
        fprintf(fs, "sum_fx_ff_oblique,%.8e\n", sum_ff_o);
        fprintf(fs, "sum_fx_ff_vert,%.8e\n", sum_ff_v);
        fprintf(fs, "sum_fx_pp,%.8e\n", sum_pp);
        fprintf(fs, "sum_fx_bond,%.8e\n", sum_bond);
        fprintf(fs, "sum_fx_residual,%.8e\n", sum_res);
        fprintf(fs, "note,residual=contact+plate+mapping not in bond buckets\n");
        fclose(fs);
    }

    printf("[BR2_D3_P3] hop2_fbd step=%d n=%d bond=%.3e pf=%.3e ff_h=%.3e "
           "ff_o=%.3e ff_v=%.3e residual=%.3e\n",
           step, n_h2, sum_bond, sum_pf, sum_ff_h, sum_ff_o, sum_ff_v,
           sum_res);

done:
    free(hop);
    free(queue);
}

static void dump_p3_path_diag(int step)
{
    dump_ff_bond_radial(step, "pre_break");
    dump_pf_bond_path(step);
    dump_free_ux(step);
    dump_hop1_cancel(step);
    dump_hop_layer_ux(step);
    dump_hop2_fbd(step);
}
#endif

static int any_sphere_nan(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        if (!isfinite(sphere_x[i]) || !isfinite(sphere_y[i]) || !isfinite(sphere_z[i]))
            return 1;
        if (!isfinite(sphere_vx[i]) || !isfinite(sphere_vy[i]))
            return 1;
    }
    return 0;
}

int main(void)
{
    GeometryExtractConfig gcfg;
    ProtoGeometryContext gctx;
    GeometryMask mask;
    PlateFacePair plates;
    ParticlePackReport prep;
    RandDensePackConfig pcfg;
    RandDensePackReport prep_pack;
    ProtoBody bodies[PROTO_MAX_BODY];
    int n_body = 0;
    PlateContact top, bottom;
    CouplingWallOps wall;
    int *tet_phys = NULL;
    int n_proxy = 0, n_free = 0, n_orphan = 0;
    int counts[4];
    int step, broken0, broken_end, event_count = 0, n_new;
    int fail_geom = 0, fail_break = 0, fail_consist = 0, fail_nan = 0;
    int ff_b = 0, pf_b = 0, pp_b = 0, ff_t = 0, pf_t = 0, pp_t = 0;
    int cf_max = 0, first_id = -1, first_step = -1;
    int have_vtk = 0, have_ev = 0, have_bratio = 0;
    int phase2 = 0, layer3 = 0, vtk_pass = 0;
    int vtk_steps[VTK_STEPS_CAP], n_vtk = 0;
    double peak_load = 0.0, peak_dem = 0.0, peak_fem = 0.0;
    double load = 0.0, load_dem = 0.0, load_fem = 0.0, disp = 0.0;
    double R_top = 0.0, R_bot = 0.0;
    double broken_ratio = 0.0;
    double R_mean = 0.5 * (R_MIN + R_MAX);
    const double rho = 2000.0;
    const double E = 60.0e9, nu = 0.20;
    double band_half, iface_half;
    double r_min, r_max;
    int n_rattler = 0;
    int i;
    FILE *hist, *ev, *bratio, *rep, *gates, *fb, *p2fp;
    int first_type = -1;
    double first_x = 0.0, first_y = 0.0, first_yf = 0.0;
    int streak = 0, max_streak = 0, p2_pass = 0;
    int win_start = -1, best_win_start = -1, best_win_end = -1;
    int n_p2_samples = 0;

    printf("[BR2_D3_%s] Lock-era D3 strip | case=%s\n", CASE_TAG, CASE_TAG);
#ifdef BR2_D3_P3
    p3_init_run_from_env();
#endif
    band_half = BAND_HALF * g_band_half_scale;
    iface_half = IFACE_HALF * g_band_half_scale;
    r_min = R_MIN * g_r_scale;
    r_max = R_MAX * g_r_scale;
    printf("[BR2_D3_%s] OUT=%s SPACING=%.3g META_THICK=%.3g Ft=%.4g "
           "(P2 delay or P3 CS Ft* candidate)\n",
           CASE_TAG, br2_out_base(), SPACING, META_THICK, FT_BREAK);
    ensure_dirs();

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
    gcfg.use_meta_Rd = 1;
    gcfg.meta_Rd = RD_META;
    gcfg.meta_thickness = META_THICK;
    gcfg.plate_source = GEOM_PLATE_FROM_METADATA;

    if (geometry_extract_from_mesh(&gcfg, &gctx) != 0 ||
        geometry_mask_brazilian_strip(&gctx, band_half, iface_half, &mask) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }

    /* NO SC: Lock-style disk random-dense, then clip to DEM strip. */
    memset(&pcfg, 0, sizeof(pcfg));
    pcfg.cx = gctx.center[0];
    pcfg.cy = gctx.center[1];
    pcfg.Rd = (gctx.Rd > 0.0) ? gctx.Rd : RD_META;
    pcfg.R_min = r_min;
    pcfg.R_max = r_max;
    pcfg.rho = rho;
    pcfg.thickness = META_THICK;
    pcfg.phi_target = PHI_TARGET;
    pcfg.seed = g_pack_seed;
    pcfg.relax = 1.0;
    pcfg.sep_eps = 1.0e-6;
    pcfg.s_start = 0.85;
    pcfg.ds_init = 0.02;
    pcfg.ds_tol = 1.0e-4;
    pcfg.max_stage = 200;
    pcfg.max_recov = 600;
    pcfg.iter_per_stage = 4000;
    pcfg.shake_frac = 0.05;
    pcfg.shake_per_level = 3;
    pcfg.void_step_div = 4;
    pcfg.max_insert = 518;
    pcfg.rattler_tol_rel = 0.01;
    pcfg.rattler_z_min = 2;
    pcfg.rattler_max_pass = 5;
    pcfg.drift_frac = 0.0;
    pcfg.prune_stall_gate = 3;
#if P3_TOPO_T2_ENABLE
    pcfg.iface_seed_enable = 1;
    pcfg.iface_band_half = band_half;
    pcfg.iface_cut_cm = CORE_YF;
    pcfg.iface_cut_mp = POLAR_YF;
#endif
    printf("[BR2_D3_P2diag] packing=disk_random_dense (NO SC) seed=%u",
           g_pack_seed);
#if P3_TOPO_T2_ENABLE
    printf(" T2_iface_seed=1 band=%.4g cuts=%.2f/%.2f",
           pcfg.iface_band_half, pcfg.iface_cut_cm, pcfg.iface_cut_mp);
#endif
    printf("\n");
    if (sphere_generate_disk_random_dense(&pcfg, &prep_pack) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    if (sphere_pack_remove_rattlers(0.01, 2, 5, &n_rattler) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
#if defined(BR2_D3_P3)
    write_fabric_stage_snapshots("post_pack");
#endif
    if (sphere_clip_to_geometry(&gctx) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
#if defined(BR2_D3_P3)
    write_fabric_stage_snapshots("post_geom_clip");
#endif
    if (sphere_clip_to_mask(&mask, (1 << GEOM_ZONE_DEM) | (1 << GEOM_ZONE_INTERFACE)) != 0) {
        free(tet_phys); prototype_finalize(); return 2;
    }
    R_mean = (prep_pack.R_mean > 0.0) ? prep_pack.R_mean
                                      : 0.5 * (R_MIN + R_MAX);
#if defined(BR2_D3_P3)
    write_fabric_stage_snapshots("post_mask_clip");
    if (g_center_seed_n > 0) {
        int n_cs_add = 0, n_cs_skip = 0, n_cs_contacts = 0;
        if (g_center_connective) {
            if (sphere_pack_insert_center_connective(
                    &mask,
                    (1 << GEOM_ZONE_DEM) | (1 << GEOM_ZONE_INTERFACE),
                    gctx.center[0], gctx.center[1], gctx.Rd, R_mean, rho,
                    META_THICK, g_center_seed_n, 0.15, &n_cs_add,
                    &n_cs_contacts) != 0) {
                fprintf(stderr,
                        "[BR2_D3_P3] center_conn: no sphere added\n");
            } else {
                printf("[BR2_D3_P3] center_conn added=%d contacts=%d\n",
                       n_cs_add, n_cs_contacts);
            }
        } else if (sphere_pack_insert_center_chain(
                &mask,
                (1 << GEOM_ZONE_DEM) | (1 << GEOM_ZONE_INTERFACE),
                gctx.center[0], gctx.center[1], gctx.Rd, R_mean, rho,
                META_THICK, g_center_seed_n, 1.0, &n_cs_add,
                &n_cs_skip) != 0) {
            fprintf(stderr,
                    "[BR2_D3_P3] center_seed: no sphere added (skip=%d)\n",
                    n_cs_skip);
        } else {
            printf("[BR2_D3_P3] center_seed added=%d skipped=%d\n", n_cs_add,
                   n_cs_skip);
        }
        write_fabric_stage_snapshots("post_center_seed");
    }
#endif
    /* Single midplane for host-tet (ADR025 strip); forbid multi-layer SC z. */
    {
        double z_mid = 0.5 * META_THICK;
        for (i = 0; i < sphere_num; ++i)
            sphere_z[i] = z_mid;
    }
#ifdef BR2_D3_P3
    if (P3_Y_CENTER) {
        double y_shift = apply_sphere_y_center();
        write_y_center_report(y_shift, R_mean);
        printf("[BR2_D3_P3] y_center ON shift=%.6e (equalize plate gaps)\n",
               y_shift);
    } else {
        write_y_center_report(0.0, R_mean);
        printf("[BR2_D3_P3] y_center OFF\n");
    }
#endif
    particle_pack_verify(&prep, 1.0e-12);
    particle_pack_write_report(&prep, out_subpath("report/particle_pack.csv"));
    {
        FILE *pf = fopen(out_subpath("report/pack_generator.csv"), "w");
        if (pf) {
            fprintf(pf, "generator,disk_random_dense\n");
            fprintf(pf, "SC_used,0\n");
            fprintf(pf, "bond_policy,CONTACT\n");
            fprintf(pf, "gap_tol_rel,%.6g\n", GAP_TOL_REL);
            fprintf(pf, "seed,%u\n", g_pack_seed);
            fprintf(pf, "SPACING,%.6g\n", SPACING);
            fprintf(pf, "band_half_nominal,%.8e\n", BAND_HALF);
            fprintf(pf, "band_half_scale,%.8e\n", g_band_half_scale);
            fprintf(pf, "band_half_effective,%.8e\n", band_half);
            fprintf(pf, "iface_half_effective,%.8e\n", iface_half);
            fprintf(pf, "R_min_nominal,%.8e\n", R_MIN);
            fprintf(pf, "R_max_nominal,%.8e\n", R_MAX);
            fprintf(pf, "R_scale,%.8e\n", g_r_scale);
            fprintf(pf, "R_min_effective,%.8e\n", r_min);
            fprintf(pf, "R_max_effective,%.8e\n", r_max);
            fprintf(pf, "R_mean,%.8e\n", R_mean);
            fprintf(pf, "phi_achieved,%.8e\n", prep_pack.phi_achieved);
            fprintf(pf, "n_after_clip,%d\n", sphere_num);
            fprintf(pf, "n_rattler_removed,%d\n", n_rattler);
            fprintf(pf, "center_seed_n,%d\n", g_center_seed_n);
            fprintf(pf, "center_connective,%d\n", g_center_connective);
            fclose(pf);
        }
    }
    sphere_mask_zone_census(&mask, counts);

    if (getenv("BR2_FABRIC_ONLY")) {
        write_sphere_fabric_radial_bins();
        write_strip_axis_y_bins_rel("report/strip_axis_y_post_mask.csv");
        printf("[BR2_D3_P3] FABRIC_ONLY n=%d dem=%d iface=%d band_scale=%.3g\n",
               sphere_num, counts[GEOM_ZONE_DEM], counts[GEOM_ZONE_INTERFACE],
               g_band_half_scale);
        free(tet_phys);
        prototype_finalize();
        return 0;
    }

    if (prep.overlap_pairs != 0 || counts[GEOM_ZONE_FAR_FEM] != 0 ||
        counts[GEOM_ZONE_DEM] <= 0)
        fail_geom = 1;

    proto_sphere_radius = R_mean;
    if (geometry_plate_faces(&gctx, &plates) != 0 ||
        sphere_find_host_tet() != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    if (sphere_apply_proxy_layer_from_mask(&mask, SHELL_W,
                                           &n_proxy, &n_free, &n_orphan) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    if (n_proxy <= 0 || n_free <= 0) fail_geom = 1;

    if (install_contact_bonds() != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
#if P5_PF_DEBOND_ENABLE
    g_p5_pf_armed = (int *)calloc((size_t)bond_num, sizeof(int));
#endif
    set_bond_kn(E * SPACING);
    /* Soft PP overlap: must enable CONTACT_PLUS_BOND (BOND_LED skips contact). */
    proto_pp_interaction_law = PP_LAW_CONTACT_PLUS_BOND;
    proto_pp_contact_kn = E * SPACING;
    proto_pp_skip_active_bond = 1; /* bonded: bond only; broken: contact */
    set_bond_ft_immortal(); /* break only after settle+retether */

    body_registry_br15(bodies, &n_body);
    {
        const double alpha_rad = (double)ARC_ALPHA_DEG * M_PI / 180.0;
        double x_half_arc = RD_META * sin(alpha_rad);
        if (x_half_arc < SPACING) x_half_arc = SPACING;

        memset(&top, 0, sizeof(top));
        top.name = bodies[1].name; top.body_id = bodies[1].id;
        top.normal_sign = -1;
        top.face_y0 = RD_META;
        top.kn = E * SPACING;
        top.x_lo = -x_half_arc; top.x_hi = x_half_arc;
        top.gap_tol = 0.0;
        top.arc_cy0 = 0.0;
        plate_contact_set_arc(&top, RD_META, alpha_rad);
        plate_contact_set_ramp(&top, -U_MAX, T_RAMP);

        memset(&bottom, 0, sizeof(bottom));
        bottom.name = bodies[2].name; bottom.body_id = bodies[2].id;
        bottom.normal_sign = 1;
        bottom.face_y0 = -RD_META;
        bottom.kn = E * SPACING;
        bottom.x_lo = -x_half_arc; bottom.x_hi = x_half_arc;
        bottom.gap_tol = 0.0;
        bottom.arc_cy0 = 0.0;
        plate_contact_set_arc(&bottom, RD_META, alpha_rad);
        plate_contact_set_ramp(&bottom, +U_MAX, T_RAMP);

        printf("[BR2_D3_P2diag] ARC indentor R=%.6g alpha=%ddeg "
               "x=[%.6g,%.6g] Cy0=0\n",
               RD_META, ARC_ALPHA_DEG, -x_half_arc, x_half_arc);
    }

    g_top = &top; g_bot = &bottom;
    memset(&wall, 0, sizeof(wall));
    wall.advance = plates_advance;
    wall.apply_fem = plates_apply_fem;
    wall.apply_dem = plates_apply_dem;

    {
        FILE *pg = fopen(out_subpath("report/plate_geometry.csv"), "w");
        if (pg) {
            fprintf(pg, "plate,geom,arc_R,arc_alpha_deg,arc_cy0,face_y0,"
                        "x_lo,x_hi,normal_sign,kn\n");
            fprintf(pg, "top,%d,%.16e,%d,%.16e,%.16e,%.16e,%.16e,%d,%.8e\n",
                    top.geom, top.arc_R, ARC_ALPHA_DEG, top.arc_cy0,
                    top.face_y0, top.x_lo, top.x_hi, top.normal_sign, top.kn);
            fprintf(pg, "bottom,%d,%.16e,%d,%.16e,%.16e,%.16e,%.16e,%d,%.8e\n",
                    bottom.geom, bottom.arc_R, ARC_ALPHA_DEG, bottom.arc_cy0,
                    bottom.face_y0, bottom.x_lo, bottom.x_hi,
                    bottom.normal_sign, bottom.kn);
            fprintf(pg, "note,PLATE_GEOM_ARC=1; VTK arcs match contact Cy\n");
            fclose(pg);
        }
    }

    fem_set_material(E, nu, rho);
    fem_set_damping(200.0);
    if (fem_setup_from_current_mesh() != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    g_nx0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_ny0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_nz0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_sx0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_sy0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_sz0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!g_nx0 || !g_ny0 || !g_nz0 || !g_sx0 || !g_sy0 || !g_sz0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    {
        int k;
        for (k = 0; k < node_num; ++k) {
            g_nx0[k] = node_x[k];
            g_ny0[k] = node_y[k];
            g_nz0[k] = node_z[k];
        }
        for (k = 0; k < sphere_num; ++k) {
            g_sx0[k] = sphere_x[k];
            g_sy0[k] = sphere_y[k];
            g_sz0[k] = sphere_z[k];
        }
    }
    vtk_set_sphere_ref(g_sx0, g_sy0, g_sz0, NULL);
    write_vtk_paraview_note();

    proto_dt = DT_LOAD;
    proto_time = 0.0;
    coupling_set_time_mode(COUPLING_TIME_SYNC);

    /* --- immortal settle: kill proxy-snap prestress before plate+Ft --- */
    {
        CouplingWallOps wall_hold;
        int s;
        double fn_before, fn_after;
        FILE *sf;

        memset(&wall_hold, 0, sizeof(wall_hold));
        wall_hold.advance = plates_hold_zero;
        wall_hold.apply_fem = plates_apply_fem;
        wall_hold.apply_dem = plates_apply_dem;

        proxy_update();
        /* one step to expose proxy-snap prestress before retether */
        coupling_step(&wall_hold, dem_damp, SETTLE_DAMP);
        fn_before = max_abs_bond_fn();
        retether_bond_L0();
        for (s = 0; s < SETTLE_STEPS; ++s) {
            coupling_step(&wall_hold, dem_damp, SETTLE_DAMP);
            /* no bond_check_break: Ft immortal */
            proto_time += proto_dt;
        }
        retether_bond_L0();
        zero_sphere_vel();
        /* one force eval after retether */
        coupling_step(&wall_hold, dem_damp, SETTLE_DAMP);
        fn_after = max_abs_bond_fn();
        retether_bond_L0();
        zero_sphere_vel();

        /* refresh sphere ref after settle for Particle ux */
        {
            int k;
            for (k = 0; k < sphere_num; ++k) {
                g_sx0[k] = sphere_x[k];
                g_sy0[k] = sphere_y[k];
                g_sz0[k] = sphere_z[k];
            }
        }

        set_bond_ft_fracture();
        reset_break_ledger();
        broken0 = count_broken();
        proto_time = 0.0;
        plates_hold_zero();

        sf = fopen(out_subpath("report/settle.csv"), "w");
        if (sf) {
            fprintf(sf, "metric,value\n");
            fprintf(sf, "settle_steps,%d\n", SETTLE_STEPS);
            fprintf(sf, "fn_max_before_settle,%.8e\n", fn_before);
            fprintf(sf, "fn_max_after_retether,%.8e\n", fn_after);
            fprintf(sf, "broken_after_settle,%d\n", broken0);
            fprintf(sf, "pp_contact_kn,%.8e\n", proto_pp_contact_kn);
            fprintf(sf, "pp_skip_active_bond,%d\n", proto_pp_skip_active_bond);
            fprintf(sf, "note,immortal_settle_then_retether_then_Ft\n");
            fclose(sf);
        }
        printf("[BR2_D3_P2diag] settle done steps=%d fn_max: pre=%.3e "
               "post_retether=%.3e broken0=%d\n",
               SETTLE_STEPS, fn_before, fn_after, broken0);
    }

#ifdef BR2_D3_P3
#if P3_AJ1_ENABLE
    {
        int *hop = NULL;
        (void)p3_build_hop(&hop);
        mark_p3_aj_down(hop);
        free(hop);
    }
#endif
#if P3_AJ2_ENABLE
    {
        int *hop = NULL;
        (void)p3_build_hop(&hop);
        mark_p3_aj2_c12_in(hop);
        free(hop);
    }
#endif
#if P3_C4_ENABLE
    {
        int *hop = NULL;
        (void)p3_build_hop(&hop);
        proto_pc_force_channel_k = E * SPACING;
        if (hop && d3_c4_hop1_bind(hop, g_sx0, g_sy0, sphere_num) != 0)
            fprintf(stderr, "[BR2_D3_P3] D3 C4 hop1 bind failed\n");
        free(hop);
    }
#else
    if (!P3_AJ1_ENABLE && !P3_AJ2_ENABLE)
        printf("[BR2_D3_P3] D3 C4 OFF\n");
#endif
#endif

    hist = fopen(out_subpath("curve/force_displacement.csv"), "w");
    if (hist)
        fprintf(hist, "step,time,disp,load_total,load_dem,load_fem,"
                      "R_top,R_top_dem,R_top_fem,R_bot,R_bot_dem,R_bot_fem,"
                      "broken,events,ff_broken,pf_broken,pp_broken,"
                      "cd_top,cd_bot,cf_top,cf_bot\n");
    bratio = fopen(out_subpath("curve/broken_ratio.csv"), "w");
    if (bratio) {
        have_bratio = 1;
        fprintf(bratio, "step,time,broken_total,bond_total,broken_ratio,"
                        "PP_broken,PF_broken,FF_broken\n");
    }
    ev = fopen(out_subpath("events/bond_break.csv"), "w");
    if (ev) {
        have_ev = 1;
        fprintf(ev, "step,time,bond_id,bond_type\n");
    }

    printf("[BR2_D3_P2diag] setup n=%d proxy=%d free=%d bonds=%d broken0=%d\n",
           sphere_num, n_proxy, n_free, bond_num, broken0);
#if defined(BR2_D3_P3)
    write_sphere_fabric_radial_bins();
#endif

    p2fp = fopen(out_subpath("monitor/p2_core_polar.csv"), "w");
    if (p2fp)
        fprintf(p2fp,
                "step,time,disp,load_dem,load_fem,"
                "sig_core,sig_polar,ratio_c_over_p,util_core,util_polar,"
                "n_ff_ten_core,n_ff_ten_polar,pre_break,core_dominates\n");

    vtk_write_d3_symbiotic(0, 1);
    have_vtk = 1;
    vtk_steps[n_vtk++] = 0;

    for (step = 0; step <= STEPS; ++step) {
        coupling_step(&wall, dem_damp, 0.98);
#if P5_PF_DEBOND_ENABLE
        p5_update_pf_arm();
#endif
#if P8_CORE_FIRST_ENABLE
        p8_update_core_first_gate();
#endif
        n_new = bond_check_break(step);
        if (n_new < 0) n_new = 0;
        event_count += log_new_breaks(ev, step, proto_time);

#ifdef BR2_D3_PATH_ONLY
        if (step == P3_PATH_DUMP_STEP) {
            dump_p3_path_diag(step);
            printf("[BR2_D3_P3] path diag dump done at step=%d; stop early\n",
                   step);
            break;
        }
#endif

        if (first_id < 0) {
            int b;
            for (b = 0; b < bond_num; ++b) {
                if (bond_active[b] != BOND_BROKEN) continue;
                if (bond_break_step[b] != step) continue;
                {
                    int a = bond_sphereA[b], c = bond_sphereB[b];
                    first_id = b;
                    first_step = step;
                    first_type = bond_type_of(b);
                    first_x = 0.5 * (sphere_x[a] + sphere_x[c]);
                    first_y = 0.5 * (sphere_y[a] + sphere_y[c]);
                    first_yf = fabs(first_y) / RD_META;
#if defined(BR2_D3_P3)
                    dump_ff_bond_radial(step, "first_break");
                    write_ff_tensile_radial_bins(step,
                            "report/at_first_break_radial_bins.csv");
#endif
                    break;
                }
            }
        }

        if (any_sphere_nan()) {
            fail_nan = 1;
            fprintf(stderr, "[BR2_D3_P2diag] NaN at step %d\n", step);
            break;
        }

        R_top = plate_contact_reaction_total(&top);
        R_bot = plate_contact_reaction_total(&bottom);
        load = plate_contact_load_avg(&top, &bottom);
        load_dem = 0.5 * (fabs(top.reaction_dem) + fabs(bottom.reaction_dem));
        load_fem = 0.5 * (fabs(top.reaction_fem) + fabs(bottom.reaction_fem));
        disp = fabs(top.cur_offset);
        if (top.contacts_fem + bottom.contacts_fem > cf_max)
            cf_max = top.contacts_fem + bottom.contacts_fem;
        if (load > peak_load) peak_load = load;
        if (load_dem > peak_dem) peak_dem = load_dem;
        if (load_fem > peak_fem) peak_fem = load_fem;

        proto_time += proto_dt;

        if (step > 0 && p4_vtk_want(step, STEPS, VTK_EVERY)) {
            vtk_write_d3_symbiotic(step, 1);
            have_vtk = 1;
            if (n_vtk < VTK_STEPS_CAP &&
                (n_vtk == 0 || vtk_steps[n_vtk - 1] != step))
                vtk_steps[n_vtk++] = step;
        }

        if (step % SAMPLE_EVERY == 0 || step == STEPS) {
            double sig_c = 0.0, sig_p = 0.0, util_c = 0.0, util_p = 0.0, ratio = 0.0;
            int nc = 0, np = 0, pre_break = 1, dominates = 0;
            census_broken(&ff_b, &pf_b, &pp_b, &ff_t, &pf_t, &pp_t);
            if (hist)
                fprintf(hist,
                        "%d,%.8e,%.8e,%.8e,%.8e,%.8e,"
                        "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                        "%d,%d,%d,%d,%d,%d,%d,%d,%d\n",
                        step, proto_time, disp, load, load_dem, load_fem,
                        R_top, top.reaction_dem, top.reaction_fem,
                        R_bot, bottom.reaction_dem, bottom.reaction_fem,
                        count_broken(), event_count, ff_b, pf_b, pp_b,
                        top.contacts_dem, bottom.contacts_dem,
                        top.contacts_fem, bottom.contacts_fem);
            if (bratio) {
                int bt = ff_t + pf_t + pp_t;
                int bb = ff_b + pf_b + pp_b;
                double br = bt > 0 ? (double)bb / (double)bt : 0.0;
                fprintf(bratio, "%d,%.8e,%d,%d,%.8e,%d,%d,%d\n",
                        step, proto_time, bb, bt, br, pp_b, pf_b, ff_b);
            }

            /* P2: only pre-first-break samples; continuous core>polar window */
            if (first_id >= 0 && step >= first_step) pre_break = 0;
            sample_ff_core_polar(&sig_c, &sig_p, &util_c, &util_p, &nc, &np);
            if (sig_p > 1.0e-30) ratio = sig_c / sig_p;
            else if (sig_c > 1.0e-30) ratio = 1.0e30;
            dominates = (pre_break && nc > 0 && np > 0 && sig_c > sig_p &&
                         load_dem > 0.0 && load_fem > 0.0) ? 1 : 0;
            if (p2fp)
                fprintf(p2fp,
                        "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%d,%d,%d,%d\n",
                        step, proto_time, disp, load_dem, load_fem,
                        sig_c, sig_p, ratio, util_c, util_p, nc, np,
                        pre_break, dominates);
            if (pre_break) {
                n_p2_samples++;
                if (dominates) {
                    if (streak == 0) win_start = step;
                    streak++;
                    if (streak > max_streak) {
                        max_streak = streak;
                        best_win_start = win_start;
                        best_win_end = step;
                    }
                } else {
                    streak = 0;
                    win_start = -1;
                }
            }
        }

        if (step % PRINT_EVERY == 0)
            printf("[BR2_D3_P2diag] step=%d disp=%.3e load=%.3e broken=%d "
                   "streak=%d/%d\n",
                   step, disp, load, count_broken(), streak, P2_WINDOW_N);
#if defined(BR2_D3_P3)
        if (first_id < 0) {
            write_ff_tensile_radial_bins(step,
                    "report/pre_first_break_radial_bins.csv");
            write_center_ff_bond_diag(step);
        }
#endif
    }

    if (hist) fclose(hist);
    if (bratio) fclose(bratio);
    if (ev) fclose(ev);
    if (p2fp) fclose(p2fp);

    p2_pass = (max_streak >= P2_WINDOW_N) ? 1 : 0;

    fb = fopen(out_subpath("report/first_break.csv"), "w");
    if (fb) {
        fprintf(fb, "bond_id,step,bond_type,type_name,x,y,y_over_Rd,zone\n");
        if (first_id >= 0) {
            const char *tn = (first_type == 0) ? "FF" :
                             (first_type == 1) ? "PF" : "PP";
            const char *zn = (first_yf < 0.30) ? "core" :
                             (first_yf < 0.80) ? "mid" : "polar";
            fprintf(fb, "%d,%d,%d,%s,%.8e,%.8e,%.8e,%s\n",
                    first_id, first_step, first_type, tn,
                    first_x, first_y, first_yf, zn);
        }
        fclose(fb);
    }
#ifdef BR2_D3_P3
    if (first_id >= 0)
        write_first_break_diag(&mask, first_step, first_id, first_x, first_y);
#endif

    broken_end = count_broken();
    census_broken(&ff_b, &pf_b, &pp_b, &ff_t, &pf_t, &pp_t);
    {
        int bt = ff_t + pf_t + pp_t;
        broken_ratio = bt > 0 ? (double)broken_end / (double)bt : 0.0;
    }
    if (event_count != (broken_end - broken0)) fail_consist = 1;
    (void)fail_break;
    (void)phase2;
    (void)layer3;
    (void)broken_ratio;

    vtk_pass = vtk_timeline_verify_beam(br2_out_base(), vtk_steps, n_vtk, STEPS, 1);

#ifdef BR2_D3_P3
    /* P3: real break + FF + core |y|/Rd < CORE_YF */
    {
        int p3_pass = 0;
        int p4_pass = 0;
        p3_pass = (first_id >= 0 && broken_end > broken0 &&
                   first_type == 0 && first_yf < CORE_YF &&
                   peak_dem > 0.0 && peak_fem > 0.0) ? 1 : 0;
#if P4_MORPH_ENABLE
        p4_pass = write_p4_morph_report();
#endif

        rep = fopen(out_subpath("report/P3_Report.txt"), "w");
        if (rep) {
            fprintf(rep, "BR2_D3_P3 — center-near first break gate\n");
            fprintf(rep, "Ft_FF=%.4g N (CS candidate); PF/IB=immortal; PP=immortal\n",
                    FT_BREAK);
            fprintf(rep, "Ft note: NOT MC Pa; NOT locked material Ft*\n");
            fprintf(rep, "SPACING=%.6g BAND_HALF=%.6g ARC_alpha=%d\n",
                    SPACING, BAND_HALF, ARC_ALPHA_DEG);
            fprintf(rep, "T_RAMP=%.3e STEPS=%d U_MAX=%.3e\n",
                    T_RAMP, STEPS, U_MAX);
            fprintf(rep, "spheres=%d proxy=%d free=%d bonds=%d\n",
                    sphere_num, n_proxy, n_free, bond_num);
            fprintf(rep, "peak_load=%.6e peak_dem=%.6e peak_fem=%.6e\n",
                    peak_load, peak_dem, peak_fem);
            fprintf(rep, "first_break=%d@%d yf=%.4f type=%d (0=FF)\n",
                    first_id, first_step, first_yf, first_type);
            fprintf(rep, "broken=%d->%d events=%d\n",
                    broken0, broken_end, event_count);
            fprintf(rep, "P3_rule: first BROKEN is FF with |y|/Rd<%.2f "
                    "AND broken_end>broken0 AND loads>0\n", CORE_YF);
            fprintf(rep, "P2_info max_streak=%d (informational only)\n",
                    max_streak);
            fprintf(rep, "P3_VERDICT=%s\n", p3_pass ? "PASS" : "FAIL");
            fprintf(rep, "geom_ok=%s nan_ok=%s vtk_ok=%s consist_ok=%s\n",
                    fail_geom ? "NO" : "YES",
                    fail_nan ? "NO" : "YES",
                    vtk_pass ? "YES" : "NO",
                    fail_consist ? "NO" : "YES");
            fclose(rep);
        }

        gates = fopen(out_subpath("report/gates.csv"), "w");
        if (gates) {
            fprintf(gates, "gate,result\n");
            fprintf(gates, "geometry_strip,%s\n", fail_geom ? "FAIL" : "PASS");
            fprintf(gates, "no_nan,%s\n", fail_nan ? "FAIL" : "PASS");
            fprintf(gates, "vtk_timeline,%s\n", vtk_pass ? "PASS" : "FAIL");
            fprintf(gates, "load_dem_fem_nonzero,%s\n",
                    (peak_dem > 0.0 && peak_fem > 0.0) ? "PASS" : "FAIL");
            fprintf(gates, "has_break,%s\n",
                    (broken_end > broken0) ? "PASS" : "FAIL");
            fprintf(gates, "first_break_FF,%s\n",
                    (first_id >= 0 && first_type == 0) ? "PASS" : "FAIL");
            fprintf(gates, "first_break_core_yf_lt_%.2f,%s\n", CORE_YF,
                    (first_id >= 0 && first_yf < CORE_YF) ? "PASS" : "FAIL");
            fprintf(gates, "P3_center_near_first_break,%s\n",
                    p3_pass ? "PASS" : "FAIL");
#if P4_MORPH_ENABLE
            fprintf(gates, "P4_morph_overall,%s\n", p4_pass ? "PASS" : "FAIL");
#endif
            fprintf(gates, "pack_seed,%u\n", g_pack_seed);
            fprintf(gates, "first_yf,%.8e\n", first_yf);
            if (first_id >= 0) {
                double dist_axis = fabs(first_x) / RD_META;
                int on_axis = (dist_axis < P3_LOAD_AXIS_XF) ? 1 : 0;
                int gz = geometry_mask_classify(&mask, first_x, first_y,
                                                0.5 * META_THICK);
                fprintf(gates, "first_break_r_over_Rd,%.8e\n",
                        sqrt(first_x * first_x + first_y * first_y) / RD_META);
                fprintf(gates, "first_break_x_over_Rd,%.8e\n",
                        first_x / RD_META);
                fprintf(gates, "first_break_geom_zone,%s\n",
                        p3_geom_zone_name(gz));
                fprintf(gates, "first_break_on_load_axis,%s\n",
                        on_axis ? "PASS" : "FAIL");
                fprintf(gates, "brazilian_strict_first_break,%s\n",
                        on_axis ? "PASS" : "FAIL");
                fprintf(gates, "br2_verdict,P3 CORE-PASS / BRAZILIAN-STRICT-FAIL\n");
                fprintf(gates, "interface_controlled_first_break,%s\n",
                        (gz == GEOM_ZONE_INTERFACE) ? "YES" : "NO");
                fprintf(gates, "off_axis_first_break,%s\n",
                        on_axis ? "NO" : "YES");
                fprintf(gates, "off_center_first_break,%s\n",
                        (sqrt(first_x * first_x + first_y * first_y) / RD_META >
                         0.15)
                                ? "YES"
                                : "NO");
                fprintf(gates, "off_axis_class,RANDOM PACKING + MILD SYSTEMATIC BIAS\n");
            }
            fprintf(gates, "Ft_FF_N,%.6g\n", FT_BREAK);
            fprintf(gates, "PF_IB_immortal,%s\n",
                    P5_PF_DEBOND_ENABLE ? "CONDITIONAL" : "YES");
            fprintf(gates, "y_center_enable,%d\n", P3_Y_CENTER);
            fprintf(gates, "d3_c4_enable,%d\n", P3_C4_ENABLE);
            fprintf(gates, "aj1_enable,%d\n", P3_AJ1_ENABLE);
            fprintf(gates, "aj_c01_down_mark,%d\n", g_n_aj_c01);
            fprintf(gates, "aj_c12_down_mark,%d\n", g_n_aj_c12);
            fprintf(gates, "aj2_enable,%d\n", P3_AJ2_ENABLE);
            fprintf(gates, "aj2_c12_horiz_in_mark,%d\n", g_n_aj2);
            fprintf(gates, "aj2c_enable,%d\n", P3_AJ2C_ENABLE);
            fprintf(gates, "aj2c_skip_break,%d\n", proto_aj2_c12_ten_skip_break);
            fprintf(gates, "topo_t1_enable,%d\n", P3_TOPO_T1_ENABLE);
            fprintf(gates, "topo_t1_mid_horiz_ff_skip,%d\n", g_n_topo_t1_ff_skip);
            fprintf(gates, "topo_t1b_enable,%d\n", P3_TOPO_T1B_ENABLE);
            fprintf(gates, "topo_t1b_vert_deg,%.6g\n", P3_TOPO_T1B_VERT_DEG);
            fprintf(gates, "topo_t1b_mid_nonvert_ff_skip,%d\n",
                    g_n_topo_t1b_ff_skip);
            fprintf(gates, "topo_t2_iface_seed,%d\n", P3_TOPO_T2_ENABLE);
            fprintf(gates, "p4_morph_enable,%d\n", P4_MORPH_ENABLE);
            fprintf(gates, "p4_vtk_burst_enable,%d\n", P4_VTK_BURST_ENABLE);
            fprintf(gates, "p5_pf_debond_enable,%d\n", P5_PF_DEBOND_ENABLE);
            fprintf(gates, "p5_pf_armed_end,%d\n", g_p5_pf_armed_end);
            fprintf(gates, "p5_pf_broken,%d\n", pf_b);
            fprintf(gates, "p6_ft_grad_enable,%d\n", P6_FT_GRAD_ENABLE);
            fprintf(gates, "p6_ft_core,%.6g\n", P6_FT_CORE);
            fprintf(gates, "p6_ft_mid,%.6g\n", P6_FT_MID);
            fprintf(gates, "p6_ft_polar,%.6g\n", P6_FT_POLAR);
            fprintf(gates, "p7_orient_ft_enable,%d\n", P7_ORIENT_FT_ENABLE);
            fprintf(gates, "p7_ft_core,%.6g\n", P7_FT_CORE);
            fprintf(gates, "p7_ft_mid_vert,%.6g\n", P7_FT_MID_VERT);
            fprintf(gates, "p7_ft_mid_diag,%.6g\n", P7_FT_MID_DIAG);
            fprintf(gates, "p7_ft_polar,%.6g\n", P7_FT_POLAR);
            fprintf(gates, "p7_mid_vert_deg,%.6g\n", P7_MID_VERT_DEG);
            fprintf(gates, "p7b_symm_enable,%d\n", P7B_SYMM_ENABLE);
#if P7B_SYMM_ENABLE
            fprintf(gates, "p7b_core_only,%d\n", P7B_CORE_ONLY);
            fprintf(gates, "p7b_bot_ft_scale,%.6g\n", P7B_BOT_FT_SCALE);
#endif
            fprintf(gates, "p8_core_first_enable,%d\n", P8_CORE_FIRST_ENABLE);
            fprintf(gates, "p8_core_min_broken,%d\n", P8_CORE_MIN_BROKEN);
            fprintf(gates, "p8_gate_open_end,%d\n", g_p8_gate_open_end);
            fprintf(gates, "d3_c4_hop1_n,%d\n", d3_c4_hop1_n());
            fprintf(gates, "d3_c4_k,%.8e\n", proto_pc_force_channel_k);
            fprintf(gates, "Ft_is_locked_material_Ftstar,NO\n");
            fclose(gates);
        }

        {
            FILE *t = fopen(out_subpath("report/report.txt"), "w");
            if (t) {
                fprintf(t, "BR2_D3_P3 P3=%s first_yf=%.4f type=%d "
                        "broken=%d peak_dem=%.3e\n",
                        p3_pass ? "PASS" : "FAIL", first_yf, first_type,
                        broken_end, peak_dem);
                fclose(t);
            }
        }

        free(g_nx0); free(g_ny0); free(g_nz0);
        free(g_sx0); free(g_sy0); free(g_sz0);
        free(tet_phys);
        proto_aj_c01_down_comp_zero = 0;
        free(proto_aj_c01_down_mark);
        proto_aj_c01_down_mark = NULL;
        proto_aj2_c12_ten_zero = 0;
        proto_aj2_c12_ten_skip_break = 0;
        free(proto_aj2_c12_in_mark);
        proto_aj2_c12_in_mark = NULL;
        free(g_p5_pf_armed);
        g_p5_pf_armed = NULL;
        d3_c4_hop1_clear();
        prototype_finalize();
        printf("[BR2_D3_P3] P3=%s first=%d@%d yf=%.4f type=%d broken=%d "
               "peak_dem=%.3e peak_fem=%.3e\n",
               p3_pass ? "PASS" : "FAIL", first_id, first_step, first_yf,
               first_type, broken_end, peak_dem, peak_fem);
        return p3_pass ? 0 : 2;
    }
#else
    rep = fopen(out_subpath("report/P2_Report.txt"), "w");
    if (rep) {
        fprintf(rep, "BR2_D3_P2diag — Lock-era D3 P2 continuous-window gate\n");
        fprintf(rep, "identity: mechanism diagnostic only; Ft_delay NOT material Ft*\n");
        fprintf(rep, "morphology: far FEM + DEM strip + Proxy + Mapping + IB\n");
        fprintf(rep, "SPACING=%.6g BAND_HALF=%.6g Ft=%.3e\n",
                SPACING, BAND_HALF, FT_BREAK);
        fprintf(rep, "spheres=%d proxy=%d free=%d bonds=%d overlap=%d\n",
                sphere_num, n_proxy, n_free, bond_num, prep.overlap_pairs);
        fprintf(rep, "peak_load=%.6e peak_dem=%.6e peak_fem=%.6e\n",
                peak_load, peak_dem, peak_fem);
        fprintf(rep, "first_break=%d@%d yf=%.4f type=%d\n",
                first_id, first_step, first_yf, first_type);
        fprintf(rep, "broken=%d->%d events=%d\n", broken0, broken_end, event_count);
        fprintf(rep, "P2_metric: FF tensile sigma_t=sum(fn+)/sum(A); "
                "core |y|/Rd<%.2f vs polar |y|/Rd>=%.2f\n", CORE_YF, POLAR_YF);
        fprintf(rep, "P2_rule: continuous window >=%d samples with "
                "sig_core>sig_polar AND load_dem>0 AND load_fem>0 "
                "BEFORE first break; single peak != PASS\n", P2_WINDOW_N);
        fprintf(rep, "n_prebreak_samples=%d max_streak=%d best_window=[%d,%d]\n",
                n_p2_samples, max_streak, best_win_start, best_win_end);
        fprintf(rep, "P2_VERDICT=%s\n", p2_pass ? "PASS" : "FAIL");
        if (p2_pass)
            fprintf(rep, "next: authorize P3 (center-near first break) only\n");
        else
            fprintf(rep, "next: stop bond-locus chase; audit FEM->Proxy/Mapping/IB->DEM\n");
        fprintf(rep, "geom_ok=%s nan_ok=%s vtk_ok=%s consist_ok=%s\n",
                fail_geom ? "NO" : "YES",
                fail_nan ? "NO" : "YES",
                vtk_pass ? "YES" : "NO",
                fail_consist ? "NO" : "YES");
        fclose(rep);
    }

    gates = fopen(out_subpath("report/gates.csv"), "w");
    if (gates) {
        fprintf(gates, "gate,result\n");
        fprintf(gates, "geometry_strip,%s\n", fail_geom ? "FAIL" : "PASS");
        fprintf(gates, "no_nan,%s\n", fail_nan ? "FAIL" : "PASS");
        fprintf(gates, "vtk_timeline,%s\n", vtk_pass ? "PASS" : "FAIL");
        fprintf(gates, "load_dem_fem_nonzero,%s\n",
                (peak_dem > 0.0 && peak_fem > 0.0) ? "PASS" : "FAIL");
        fprintf(gates, "P2_continuous_core_over_polar,%s\n",
                p2_pass ? "PASS" : "FAIL");
        fprintf(gates, "P2_max_streak,%d\n", max_streak);
        fprintf(gates, "P2_window_N,%d\n", P2_WINDOW_N);
        fprintf(gates, "Ft_is_material_validation,NO\n");
        fclose(gates);
    }

    {
        FILE *t = fopen(out_subpath("report/report.txt"), "w");
        if (t) {
            fprintf(t, "BR2_D3_P2diag P2=%s max_streak=%d/%d "
                    "peak_dem=%.3e peak_fem=%.3e\n",
                    p2_pass ? "PASS" : "FAIL", max_streak, P2_WINDOW_N,
                    peak_dem, peak_fem);
            fclose(t);
        }
    }

    {
        FILE *d = fopen(out_subpath("report/dem_subdomain_reaction.csv"), "w");
        if (d) {
            fprintf(d, "metric,value\n");
            fprintf(d, "model,br2_d3_p2diag\n");
            fprintf(d, "morphology,strip_symbiotic_lock004\n");
            fprintf(d, "SPACING,%.6g\n", SPACING);
            fprintf(d, "Ft,%.6e\n", FT_BREAK);
            fprintf(d, "Ft_is_material_Ftstar,0\n");
            fprintf(d, "n_sphere,%d\n", sphere_num);
            fprintf(d, "n_proxy,%d\n", n_proxy);
            fprintf(d, "n_free,%d\n", n_free);
            fprintf(d, "peak_load_total,%.8e\n", peak_load);
            fprintf(d, "peak_load_dem,%.8e\n", peak_dem);
            fprintf(d, "peak_load_fem,%.8e\n", peak_fem);
            fprintf(d, "P2_verdict,%s\n", p2_pass ? "PASS" : "FAIL");
            fprintf(d, "P2_max_streak,%d\n", max_streak);
            fclose(d);
        }
    }

    free(g_nx0); free(g_ny0); free(g_nz0);
    free(g_sx0); free(g_sy0); free(g_sz0);
    free(tet_phys);
    prototype_finalize();
    printf("[BR2_D3_P2diag] P2=%s max_streak=%d/%d best_window=[%d,%d] "
           "peak_dem=%.3e peak_fem=%.3e\n",
           p2_pass ? "PASS" : "FAIL", max_streak, P2_WINDOW_N,
           best_win_start, best_win_end, peak_dem, peak_fem);
    return p2_pass ? 0 : 2;
#endif
}
