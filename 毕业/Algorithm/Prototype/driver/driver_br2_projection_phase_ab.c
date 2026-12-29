/*
 * ADR027 — BR2 Projection Phase AB: Boundary Load State minimal correction
 *
 * Same CAP-N' oblique min topology as Phase Z1. Only C2 form changes:
 *   AB0 = T0 baseline (AA/Z1)
 *   AB1 = T3 clamp: zero local inward C2 (fx*sx < 0 -> 0)
 *   AB2 = T1 redistribute: keep total outward, equal outward on ATTACH
 *
 * FREEZE: packing, Bond topology, kn/ks, gap_tol, strip, loading, Proxy.
 * Not judged: M2 / peak. Success = outward kinematics chain, not first-break.
 *
 * Usage: proto_br2_proj_phase_ab AB0|AB1|AB2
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
#include "pc_projection_attach.h"
#include "pc_force_channel.h"
#include "candidate_pair.h"
#include "interaction_build.h"
#include "pp_neighbor_geom.h"
#include "pp_contact_table.h"
#include "pp_state_policy.h"
#include "interaction_pp_law.h"

static char g_out_dir[512] = "Result/BR2_Projection_PhaseAB";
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
#define BAND_HALF  0.0125
#define IFACE_HALF (0.5 * SPACING)
#define CRACK_X_CORRIDOR BAND_HALF
#define M2_R_OVER_RD_MAX 0.40

#define U_MAX      2.5e-3
#define T_RAMP     5.0e-4
#define DT_LOAD    1.0e-8
#define STEPS      100000
#define EARLY_AFTER_FIRST_BREAK 25000
#define SAMPLE_EVERY 2000
#define VTK_EVERY  10000
#define PRINT_EVERY 5000
#define VTK_STEPS_CAP 48

#define FT_BREAK   5.0e1
#define FT_STRONG  1.0e12
#define PI_CONST   3.14159265358979323846

static const int FEM_SPECIMEN_IDS[2] = {1, 3};
static PlateContact *g_top, *g_bot;
static GeometryMask *g_mask;

static int *g_face_n0, *g_face_n1, *g_face_n2;
static int g_nface;
static double *g_x0, *g_y0, *g_z0;

typedef struct {
    int a, b, c;
} FaceKey;

static int g_load_form = 0; /* 0=T0,1=T1,2=T2 */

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

static int parse_phase_ab_args(int argc, char **argv)
{
    g_force_channel = 1;
    g_y_center = 1;
    g_load_form = 0;
    /* Always CAP-N' min topology (same as Z1); only C2 form varies */
    g_y_stage = 3;
    g_topo_only = 0;
    strncpy(g_case_label, "AB0", sizeof(g_case_label) - 1);
    snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAB_AB0");
    if (argc < 2) {
        fprintf(stderr, "Usage: %s AB0|AB1|AB2\n", argv[0]);
        return -1;
    }
    if (!strcmp(argv[1], "AB0")) {
        g_load_form = 0; /* T0 baseline */
    } else if (!strcmp(argv[1], "AB1")) {
        g_load_form = 3; /* T3 clamp inward C2 */
    } else if (!strcmp(argv[1], "AB2")) {
        g_load_form = 1; /* T1 redistribute equal outward */
    } else {
        fprintf(stderr, "Unknown '%s' (want AB0|AB1|AB2)\n", argv[1]);
        return -1;
    }
    strncpy(g_case_label, argv[1], sizeof(g_case_label) - 1);
    snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAB_%s",
             g_case_label);
    g_y_stage = 3;
    g_topo_only = 0;
    return 0;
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
    cfg.geom_touch_eps = 1.0e-6 * R_SPHERE;
    cfg.geom_rcut = SPACING * 1.42;
    cfg.R_ref = R_SPHERE;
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
    printf("[PhaseAB] cand-hop: hop1=%d hop2=%d max=%d unreach=%d edges=%d\n",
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
    printf("[PhaseAB] ATTACH cross: h1 rad/alt=%d/%d deep rad/alt=%d/%d fail_no_alt=%d\n",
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
        if (cls == 0 && att_alt[att]) { keep[i] = 0; ndrop++; }
        else nkeep++;
    }
    free(is_att); free(att_alt);
    g_n_spoke_cut = ndrop;
    g_n_bond_active = nkeep;
    g_n_spoke_keep = nkeep;
    printf("[PhaseAB] Y2 minimal subset keep=%d drop_radial=%d of %d\n",
           nkeep, ndrop, c->n);
    return 0;
}

/*
 * Y discovery: always census. Store wide list for Y2/Y3.
 * Does NOT write all bonds; product chain replaced later.
 */
static int run_phase_ab_discovery(void)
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
    printf("[PhaseAB] Y0 census: TOUCH=%d λ%.3f=%d λ%.2f=%d (gap_tol untouched)\n",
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

    /* ledger of keep/drop on wide */
    {
        FILE *fl = fopen(out_subpath("/report/ab_edge_ledger.csv"), "w");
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
        fprintf(stderr, "[PhaseAB] Z1 needs ALT but fail_no_alt=1\n");
        return -2;
    }
    printf("[PhaseAB] case=%s builder=%s fail_no_alt=%d\n",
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
    printf("[PhaseAB] hop BFS: n_attach_seed=%d max_hop=%d edges=%d hop1=%d unreach=%d\n",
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
    printf("[PhaseAB] wrote hop01/cross_0_1/hop1_incident audit at step=%d\n", step);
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
    printf("[PhaseAB] topology dumped (within1 H/V/O=%d/%d/%d tri=%d)\n",
           within1_horiz, within1_vert, within1_obl, n_lat_loop);
}


/* Phase Z: per-bond mech ledger for cross_0_1. */
static void dump_ab_mech_ledger(int step, double load)
{
    FILE *fp, *fs;
    int b;
    double net_fout = 0, sum_comp = 0, sum_ten = 0, sum_frad = 0, sum_ftan = 0;
    int n = 0, n_comp = 0, n_ten = 0, n_in = 0, n_out = 0;

    if (!g_sx0 || !g_hop)
        return;
    fp = fopen(out_subpath("/report/ab_bond_mech.csv"), "w");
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

    fs = fopen(out_subpath("/report/ab_mech_summary.csv"), "w");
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
    printf("[PhaseAB] mech ledger n=%d c01_fout_net=%.3e comp/ten=%d/%d in/out=%d/%d\n",
           n, net_fout, n_comp, n_ten, n_in, n_out);
}


/* Phase AB hard gates + kinematics chain at first_break. */
static void dump_ab_gates(int step, double load)
{
    FILE *fp, *fk;
    int b, i;
    double iface = 0, c01 = 0, sum_comp = 0, sum_ten = 0;
    int n_comp = 0, n_ten = 0, n_in = 0, n_out = 0, n_c01 = 0;
    double ux1 = 0, ux2 = 0, n1 = 0, n2 = 0;
    int g1 = 0, g2 = 0, g3 = 0, g4 = 0;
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
        double sx, ux;
        if (g_hop[i] == 1) {
            sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
            ux = (sphere_x[i] - g_sx0[i]) * sx;
            ux1 += ux; n1 += 1.0;
        } else if (g_hop[i] == 2) {
            sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
            ux = (sphere_x[i] - g_sx0[i]) * sx;
            ux2 += ux; n2 += 1.0;
        }
    }
    if (n1 > 0) ux1 /= n1;
    if (n2 > 0) ux2 /= n2;

    g1 = (iface >= 0.0) ? 1 : 0;
    g2 = (c01 >= 0.0) ? 1 : 0;
    g3 = (ux1 > 0.0) ? 1 : 0;
    /* not compression-dominated cancellation: tension fout share or n_ten>=n_comp with c01>=0 */
    g4 = ((n_comp == 0) || (fabs(sum_ten) >= 0.5 * fabs(sum_comp) && c01 >= 0.0) ||
          (n_ten >= n_comp && c01 >= 0.0)) ? 1 : 0;

    fp = fopen(out_subpath("/report/ab_gates.csv"), "w");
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
        fprintf(fp, "center_n,%d\n", n_c);
        fprintf(fp, "center_sep,%d\n", sep);
        fprintf(fp, "center_app,%d\n", app);
        fprintf(fp, "center_zero,%d\n", zero);
        fprintf(fp, "center_du_mean,%.8e\n", du_mean);
        fprintf(fp, "center_fn_mean,%.8e\n", fn_c);
        fprintf(fp, "AB1_1_iface_ge0,%d\n", g1);
        fprintf(fp, "AB1_2_c01_ge0,%d\n", g2);
        fprintf(fp, "AB1_3_hop1_ux_out,%d\n", g3);
        fprintf(fp, "AB1_4_not_comp_cancel,%d\n", g4);
        fprintf(fp, "AB1_pass,%d\n", (g1 && g2 && g3 && g4) ? 1 : 0);
        fclose(fp);
    }
    fk = fopen(out_subpath("/report/ab_kinematics.csv"), "w");
    if (fk) {
        fprintf(fk, "metric,value\n");
        fprintf(fk, "hop1_ux_out_mean,%.8e\n", ux1);
        fprintf(fk, "hop2_ux_out_mean,%.8e\n", ux2);
        fprintf(fk, "center_sep,%d\n", sep);
        fprintf(fk, "center_app,%d\n", app);
        fprintf(fk, "center_fn_mean,%.8e\n", fn_c);
        fprintf(fk, "c01_net,%.8e\n", c01);
        fclose(fk);
    }
    printf("[PhaseAB] gates iface=%.3e c01=%.3e ux1=%.3e ux2=%.3e "
           "center sep/app=%d/%d AB1_pass=%d\n",
           iface, c01, ux1, ux2, sep, app, (g1 && g2 && g3 && g4));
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
    printf("[PhaseAB] force matrix: c01 net=%.3e (pos=%.3e neg=%.3e) w1 net=%.3e\n",
           c01_net, c01_pos, c01_neg, w1_net);
}

/* Phase U: per-ATTACH ledger + every cross_0_1 pair (read-only). */
static void dump_phase_ab_ledger(int step, double load)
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
    printf("[PhaseAB] ledger pairs=%d hop1_fout_on_h1=%.3e inward/outward=%d/%d\n",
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
    printf("[PhaseAB] center horiz n=%d sep/app/zero=%d/%d/%d du_mean=%.3e\n",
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
    gap_top = RD_META - (ymax + R_SPHERE);
    gap_bot = (ymin - R_SPHERE) - (-RD_META);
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

/* All FREE–FREE breakable (no Proxy �?no PF). */
static void set_bond_ft_domain(void)
{
    int b;
    for (b = 0; b < bond_num; ++b)
        bond_ft[b] = FT_BREAK;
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
        cfg.geom_touch_eps = 1.0e-6 * R_SPHERE;
        cfg.geom_rcut = SPACING * 1.42;
        cfg.R_ref = R_SPHERE;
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
    printf("[PhaseAB] Y2 Builder subset n_cand=%d (wide=%d)\n", sub.n, g_wide.n);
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
        if (z == GEOM_ZONE_DEM) {
            double sx = sphere_x[s] - g_mask->cx;
            double sy = sphere_y[s] - g_mask->cy;
            double along = fabs(g_mask->axis_nx * sx + g_mask->axis_ny * sy);
            if (along < g_mask->half_width - R_SPHERE)
                continue; /* deep DEM interior: no attach */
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
    double peak_load = 0.0, peak_dem = 0.0, peak_fem = 0.0;
    double peak_pc_rms = 0.0, load = 0.0, load_dem = 0.0, load_fem = 0.0;
    double R_top = 0.0, R_bot = 0.0, imb_at_peak = 1.0;
    double R_top_at_peak = 0.0, R_bot_at_peak = 0.0;
    double fb_mx = 0.0, fb_my = 0.0, fb_mz = 0.0, fb_r = 0.0;
    double sum_abs_x = 0.0, max_abs_x = 0.0;
    int n_break_geo = 0, n_in_corridor = 0;
    double frac_corridor = 0.0;
    const double rho = 2000.0;
    const double mass = rho * SPACING * SPACING * SPACING;
    const double E = 60.0e9, nu = 0.20;
    const double k_pc = E * SPACING;
    const double kn_bond = E * SPACING;
    FILE *hist, *ev, *rep, *gates, *metrics, *fb, *flayer, *fcross;
    int pass_geom = 0, pass_contact = 0, pass_pc = 0, pass_never = 0;
    int pass_pp = 0, pass_first = 0, pass_crack = 0, pass_react = 0;
    int m1 = 0, m2 = 0, m3 = 0; /* 1=PASS 0=FAIL; m3 may stay 0=INCOMPLETE */
    int m3_status = 0; /* 0=INCOMPLETE 1=PASS 2=FAIL */
    int stop_step = STEPS;
    int sampled_fb = 0;
    flayer = NULL;
    fcross = NULL;

    if (parse_phase_ab_args(argc, argv) != 0)
        return 2;

    printf("[PhaseAB] case=%s fixed_O1 AB-boundary y_center=%d force_channel=%d\n",
           g_case_label, g_y_center, g_force_channel);
    printf("[PhaseAB] OUT=%s | kn=%.3e Ft=%.1e | boundary load-state correction (no retune)\n",
           OUT_DIR, kn_bond, FT_BREAK);
    ensure_dirs();

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0) return 1;
    tet_phys = (int *)malloc(sizeof(int) * 32768);
    if (!tet_phys) { prototype_finalize(); return 1; }

    if (mesh_import_gmsh(MSH_PATH, FEM_SPECIMEN_IDS, 2, tet_phys) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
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

    if (geometry_extract_from_mesh(&gcfg, &gctx) != 0 ||
        geometry_packing_box(&gctx, &box) != 0 ||
        geometry_mask_brazilian_strip(&gctx, BAND_HALF, IFACE_HALF, &mask) != 0 ||
        sphere_generate_in_box(&box, R_SPHERE, mass, SPACING, PACK_SCHEME_SC) != 0 ||
        sphere_clip_to_geometry(&gctx) != 0) {
        free(g_x0); free(g_y0); free(g_z0);
        free(tet_phys); prototype_finalize(); return 1;
    }
    if (sphere_clip_to_mask(&mask, (1 << GEOM_ZONE_DEM) | (1 << GEOM_ZONE_INTERFACE)) != 0) {
        free(g_x0); free(g_y0); free(g_z0);
        free(tet_phys); prototype_finalize(); return 2;
    }
    g_mask = &mask;
    /* Phase O ONLY: optional y-centering to equalize plate gaps (before host/PC). */
    {
        FILE *gapf;
        write_plate_gap_report(out_subpath("/report/plate_gap_before.csv"));
        if (g_y_center) {
            g_y_shift = apply_sphere_y_center();
            printf("[PhaseAB] applied y_shift=%.6e (equalize top/bot plate gaps)\n",
                   g_y_shift);
        } else {
            g_y_shift = 0.0;
            printf("[PhaseAB] y_center OFF (G0 baseline)\n");
        }
        write_plate_gap_report(out_subpath("/report/plate_gap_after.csv"));
        gapf = fopen(out_subpath("/report/y_center.csv"), "w");
        if (gapf) {
            fprintf(gapf, "metric,value\n");
            fprintf(gapf, "label,%s\n", g_case_label);
            fprintf(gapf, "y_center_enable,%d\n", g_y_center);
            fprintf(gapf, "y_shift,%.16e\n", g_y_shift);
            fprintf(gapf, "band_half,%.8e\n", BAND_HALF);
            fclose(gapf);
        }
    }
    particle_pack_verify(&prep, 1.0e-12);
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
    n_proxy = count_proxy();
    n_free = sphere_num;

    if (geometry_plate_faces(&gctx, &plates) != 0 ||
        sphere_find_host_tet() != 0) {
        free(g_x0); free(g_y0); free(g_z0);
        free(tet_phys); prototype_finalize(); return 1;
    }

    n_attach = build_pc_attachments(k_pc);
    printf("[PhaseAB] n_sphere=%d n_proxy=%d n_face=%d n_attach=%d far=%d\n",
           sphere_num, n_proxy, g_nface, n_attach, counts[GEOM_ZONE_FAR_FEM]);

    proto_sphere_radius = R_SPHERE;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * R_SPHERE; /* frozen; CAP-N' does not change it */
    proto_bond_rcut = SPACING * 1.42;
    proto_pp_interaction_law = PP_LAW_BOND_LED;
    proto_pp_state_contact_policy = PP_STATE_CONTACT_NEVER;
    proto_pp_contact_consume_table = 1;
    bond_num = 0;

    /* Y0/Y1 discovery BEFORE Builder (needs attach marks) */
    if (run_phase_ab_discovery() != 0) {
        free(g_x0); free(g_y0); free(g_z0);
        free(tet_phys); prototype_finalize();
        return 1;
    }

    if (build_product_pp_chain() != 0 || bond_create() != 0) {
        free(g_x0); free(g_y0); free(g_z0);
        free(tet_phys); prototype_finalize(); return 1;
    }
    printf("[PhaseAB] chain n_cand=%d n_bond=%d n_contact=%d "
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
        printf("[PhaseAB] bonds active=%d fail_no_alt=%d topo_only=%d\n",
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
        fprintf(stderr, "[PhaseAB] capture_B0 failed\n");
        free(g_x0); free(g_y0); free(g_z0);
        free(tet_phys); prototype_finalize(); return 1;
    }
    capture_sphere_x0_and_attach();
    if (g_wide_ready && (g_topo_only || g_fail_no_alt || g_y_stage < 3)) {
        hop_on_cands(&g_wide);
        audit_wide(&g_wide);
    }
    dump_bond_topology();
    printf("[PhaseAB] C2 ON form=T%d k_ch=%.3e n_attach=%d proxy_gate=%d\n",
           g_load_form, proto_pc_force_channel_k, n_attach, pc_force_channel_proxy_gate());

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
    ev = fopen(out_subpath("/events/bond_break.csv"), "w");
    if (ev) {
        have_ev = 1;
        fprintf(ev, "step,time,bond_id,bond_type,region,mx,my,mz,r,abs_x\n");
    }

    vtk_timeline_write_beam(OUT_DIR, 0, 1, g_x0, g_y0, g_z0);
    have_vtk = 1;
    vtk_steps[n_vtk++] = 0;

    if (0) {
        goto after_load_loop;
    }

    for (step = 0; step <= STEPS; ++step) {
        double pc_rms;
        int pc_ok;
        coupling_step(&wall, dem_damp, 0.98);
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
                    printf("[PhaseAB] first_break bond=%d step=%d type=%d "
                           "region=%d r=%.4e r/Rd=%.3f (x,y)=(%.4e,%.4e)\n",
                           first_id, first_step, first_type, first_region,
                           fb_r, fb_r / RD_META, fb_mx, fb_my);
                    sampled_fb = 0; /* sample after load computed below */
                    vtk_timeline_write_beam(OUT_DIR, step, 1, g_x0, g_y0, g_z0);
                    if (n_vtk < VTK_STEPS_CAP &&
                        (n_vtk == 0 || vtk_steps[n_vtk - 1] != step))
                        vtk_steps[n_vtk++] = step;
                    break;
                }
            }
        }

        if (any_sphere_nan()) {
            fail_nan = 1;
            fprintf(stderr, "[PhaseAB] NaN at step %d\n", step);
            break;
        }

        R_top = plate_contact_reaction_total(&top);
        R_bot = plate_contact_reaction_total(&bottom);
        load = plate_contact_load_avg(&top, &bottom);
        load_dem = 0.5 * (fabs(top.reaction_dem) + fabs(bottom.reaction_dem));
        load_fem = 0.5 * (fabs(top.reaction_fem) + fabs(bottom.reaction_fem));
        pc_rms = pc_force_rms();
        if (pc_rms > peak_pc_rms) peak_pc_rms = pc_rms;
        if (top.contacts_dem + bottom.contacts_dem > cd_max)
            cd_max = top.contacts_dem + bottom.contacts_dem;
        if (first_contact_step < 0 &&
            (top.contacts_dem + bottom.contacts_dem) > 0)
            first_contact_step = step;

        if (load > peak_load) {
            peak_load = load;
            R_top_at_peak = R_top;
            R_bot_at_peak = R_bot;
        }
        if (load_dem > peak_dem) peak_dem = load_dem;
        if (load_fem > peak_fem) peak_fem = load_fem;

        pc_ok = (pc_attach_verify_never_broken() == 0);

        proto_time += proto_dt;

        if (step > 0 && vtk_timeline_want(step, STEPS, VTK_EVERY)) {
            vtk_timeline_write_beam(OUT_DIR, step, 1, g_x0, g_y0, g_z0);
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
                dump_phase_ab_ledger(step, load);
                dump_ab_mech_ledger(step, load);
                dump_ab_gates(step, load);
                dump_v_center(step, load);
                sampled_fb = 1;
            }
        }

        if (step % PRINT_EVERY == 0)
            printf("[PhaseAB] step=%d load=%.3e broken=%d pc_rms=%.3e cd=%d\n",
                   step, load, count_broken(), pc_rms, cd_max);

        if (step >= stop_step && first_id >= 0)
            break;
    }

after_load_loop:
    if (hist) fclose(hist);
    if (flayer) fclose(flayer);
    if (fcross) fclose(fcross);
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

    vtk_timeline_write_beam(OUT_DIR, step, 1, g_x0, g_y0, g_z0);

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
        fprintf(gates, "PhaseAB_case_overall,%s\n",
                pass_trial ? "PASS" : "FAIL");
        fclose(gates);
        m1 = pass_trial;
    }

    metrics = fopen(out_subpath("/report/metrics.csv"), "w");
    if (metrics) {
        fprintf(metrics, "metric,value\n");
        fprintf(metrics, "case,BR2_Projection_PhaseAB_%s\n", g_case_label);
        fprintf(metrics, "phase_ab_label,%s\n", g_case_label);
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
        fprintf(metrics, "ab_case,%s\n", g_case_label);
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
        fprintf(metrics, "PhaseAB_overall,%s\n", m1 ? "PASS" : "FAIL");
        fprintf(metrics, "M2,NOT_JUDGED\n");
        fprintf(metrics, "M3,NOT_JUDGED\n");
        fprintf(metrics, "stop_step,%d\n", step);
        fclose(metrics);
    }

    rep = fopen(out_subpath("/report/PhaseAB_Report.md"), "w");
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
            fprintf(t, "BR2_Projection_PhaseAB_%s overall=%s y_center=%d\n",
                    g_case_label, m1 ? "PASS" : "FAIL", g_y_center);
            fprintf(t, "n_cand=%d n_bond=%d n_contact=%d\n",
                    g_n_cand_geom, bond_num, g_n_contact_built);
            fprintf(t, "iface=%d dem=%d first_region=%d r/Rd=%.4f\n",
                    iface_breaks, dem_breaks, first_region, fb_r / RD_META);
            fclose(t);
        }
    }

    printf("[PhaseAB] overall=%s | chain cand/bond/contact=%d/%d/%d | "
           "iface=%d dem=%d r/Rd=%.3f (M2/M3 NOT_JUDGED)\n",
           m1 ? "PASS" : "FAIL", g_n_cand_geom, bond_num, g_n_contact_built,
           iface_breaks, dem_breaks, fb_r / RD_META);

    proto_pp_contact_consume_table = 0;
    proto_pp_state_contact_policy = PP_STATE_CONTACT_NEVER;
    proto_pc_projection_enable = 0;
    proto_pc_force_channel_enable = 0;
    proto_pc_force_channel_k = 0.0;
    proto_pc_force_channel_form = 0;
    free(g_is_attach); g_is_attach = NULL;
    free(g_hop); g_hop = NULL;
    free(g_sx0); free(g_sy0); free(g_sz0);
    g_sx0 = g_sy0 = g_sz0 = NULL;
    free(g_face_n0); free(g_face_n1); free(g_face_n2);
    free(g_x0); free(g_y0); free(g_z0);
    g_x0 = g_y0 = g_z0 = NULL;
    pc_attach_shutdown();
    pp_contact_table_free();
    free(tet_phys);
    prototype_finalize();
    return m1 ? 0 : 2;
}

