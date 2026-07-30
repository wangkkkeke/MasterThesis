/*
 * C2 Step 3 — M3 Consistency Audit (R1 vs Proxy endpoint).
 *
 * Same mesh / material / F_total=1000N (+y), short ramp explicit FEM.
 * R1: top boundary band node_f equal distribution.
 * Proxy: InteractionResult -> Assembly -> mapping -> node_f.
 *
 * Does NOT modify Contact, Discovery, Mapping, Proxy classification.
 * Output: Result/C2_M3_Consistency/
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "mesh_import.h"
#include "entity_ref.h"
#include "interaction_result.h"
#include "interaction_assembly.h"
#include "fem_setup.h"

#define MSH_PATH     "gmsh/brazilian/disk_br15.msh"
#define OUT_DIR      "Result/C2_M3_Consistency"
#define RD           0.050
#define SPACING      0.005
#define R_SPHERE     (0.5 * SPACING)
#define BAND_HALF    0.0125
#define F_BUDGET     1000.0
#define DT           1.0e-8
#define T_RAMP       1.0e-3
#define N_STEPS      150000
#define LOG_EVERY    5000
#define STABLE_LAST  5
#define TOL_REACT    0.05
#define TOL_FIELD    0.10

#define E_MOD        60.0e9
#define NU           0.20
#define RHO          2000.0
#define FEM_DAMP     200.0

static const int FEM_SPECIMEN_IDS[2] = {1, 3};

typedef enum { CASE_R1 = 0, CASE_PROXY = 1 } CaseKind;

typedef struct {
    int *ids;
    int n;
} IdList;

typedef struct {
    int center;
    int top;
    int mid_pos;
    int mid_neg;
} ProbeSet;

typedef struct {
    double time;
    double reaction_top;
    double reaction_bottom;
    double ke;
    double se;
    double uy_center;
    double uy_top;
    double uy_mid_pos;
} StepSample;

typedef struct {
    StepSample last[STABLE_LAST];
    int n_last;
    double react_bot_mean;
    double uy_center_mean;
    double uy_top_mean;
    double uy_mid_pos_mean;
    double se_mean;
    double ke_mean;
} StableWindow;

static double *g_x0, *g_y0, *g_z0;
static IdList g_top_nodes;
static IdList g_bottom_nodes;
static IdList g_top_proxies;
static ProbeSet g_probes;
static InteractionResult g_ir;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\C2_M3_Consistency mkdir Result\\C2_M3_Consistency");
#else
    system("mkdir -p " OUT_DIR);
#endif
}

static void idlist_free(IdList *l)
{
    free(l->ids);
    l->ids = NULL;
    l->n = 0;
}

static int idlist_add(IdList *l, int id)
{
    int *p = (int *)realloc(l->ids, sizeof(int) * (size_t)(l->n + 1));
    if (!p) return -1;
    l->ids = p;
    l->ids[l->n++] = id;
    return 0;
}

static void clear_node_force(void)
{
    int i;
    for (i = 0; i < node_num; ++i)
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
}

static void clear_sphere_force(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i)
        sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;
}

static int gen_global_spheres(double rd, double r, double sp, double mass)
{
    int N = (int)(rd / sp) + 2;
    int ix, iy, count = 0;
    double margin2 = (rd - r) * (rd - r);

    sphere_num = 0;
    for (ix = -N; ix <= N; ++ix) {
        double x = (double)ix * sp;
        for (iy = -N; iy <= N; ++iy) {
            double y = (double)iy * sp;
            if (x * x + y * y > margin2 + 1.0e-18) continue;
            if (count >= proto_cap_sphere) {
                sphere_num = count;
                return -1;
            }
            sphere_x[count] = x;
            sphere_y[count] = y;
            sphere_z[count] = 0.0;
            sphere_vx[count] = sphere_vy[count] = sphere_vz[count] = 0.0;
            sphere_fx[count] = sphere_fy[count] = sphere_fz[count] = 0.0;
            sphere_radius[count] = r;
            sphere_mass[count] = mass;
            sphere_motion_mode[count] = MOTION_UNSET;
            sphere_hostTet[count] = HOST_INVALID;
            count++;
        }
    }
    sphere_num = count;
    return 0;
}

static int in_disc(double x, double y)
{
    return (x * x + y * y <= RD * RD + 1.0e-12);
}

static int build_loading_sets(void)
{
    int i;
    double y_top_min = RD - BAND_HALF;
    double y_bot_max = -(RD - BAND_HALF);

    idlist_free(&g_top_nodes);
    idlist_free(&g_bottom_nodes);
    idlist_free(&g_top_proxies);

    for (i = 0; i < node_num; ++i) {
        double x = g_x0[i], y = g_y0[i];
        if (!in_disc(x, y)) continue;
        if (y >= y_top_min - 1.0e-9) {
            if (idlist_add(&g_top_nodes, i) != 0) return -1;
        }
        if (y <= y_bot_max + 1.0e-9) {
            if (idlist_add(&g_bottom_nodes, i) != 0) return -1;
        }
    }

    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_PROXY) continue;
        if (sphere_y[i] >= y_top_min - 1.0e-9 && in_disc(sphere_x[i], sphere_y[i])) {
            if (idlist_add(&g_top_proxies, i) != 0) return -1;
        }
    }

    if (g_top_nodes.n <= 0 || g_bottom_nodes.n <= 0 || g_top_proxies.n <= 0)
        return -1;
    return 0;
}

static int nearest_node(double tx, double ty)
{
    int i, best = -1;
    double best_d2 = 1.0e300;
    for (i = 0; i < node_num; ++i) {
        double dx = g_x0[i] - tx;
        double dy = g_y0[i] - ty;
        double d2 = dx * dx + dy * dy;
        if (d2 < best_d2) {
            best_d2 = d2;
            best = i;
        }
    }
    return best;
}

static void build_probes(void)
{
    g_probes.center = nearest_node(0.0, 0.0);
    g_probes.top = nearest_node(0.0, RD - 0.5 * BAND_HALF);
    g_probes.mid_pos = nearest_node(0.0, 0.25 * RD);
    g_probes.mid_neg = nearest_node(0.0, -0.25 * RD);
}

static double ramp_factor(double t)
{
    if (t <= 0.0) return 0.0;
    if (t >= T_RAMP) return 1.0;
    return t / T_RAMP;
}

static void apply_bottom_bc(void)
{
    int i;
    fem_clear_bc();
    for (i = 0; i < g_bottom_nodes.n; ++i)
        fem_fix_node(g_bottom_nodes.ids[i]);
}

static void reset_fem_state(void)
{
    int i;
    proto_time = 0.0;
    proto_dt = DT;
    for (i = 0; i < node_num; ++i) {
        node_x[i] = g_x0[i];
        node_y[i] = g_y0[i];
        node_z[i] = g_z0[i];
        node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
    }
    clear_sphere_force();
    fem_set_material(E_MOD, NU, RHO);
    fem_set_damping(FEM_DAMP);
    if (fem_setup_from_current_mesh() != 0) return;
    apply_bottom_bc();
}

static void apply_r1_load(double scale)
{
    int i;
    double part;
    if (g_top_nodes.n <= 0) return;
    part = scale * F_BUDGET / (double)g_top_nodes.n;
    for (i = 0; i < g_top_nodes.n; ++i) {
        int nid = g_top_nodes.ids[i];
        node_fy[nid] += part;
    }
}

static int apply_proxy_load(double scale)
{
    EntityRef ea, eb;
    int i, k;
    double part;

    interaction_result_clear(&g_ir);
    if (g_top_proxies.n <= 0) return -1;
    part = scale * F_BUDGET / (double)g_top_proxies.n;

    ea.type = ENTITY_BOUNDARY;
    ea.id = 0;
    for (k = 0; k < g_top_proxies.n; ++k) {
        i = g_top_proxies.ids[k];
        eb.type = ENTITY_SPHERE;
        eb.id = i;
        if (interaction_result_append(&g_ir, ea, eb,
                                      0.0, 1.0, 0.0, 0.0,
                                      0.0, part, 0.0, 1) != 0)
            return -1;
    }
    clear_sphere_force();
    if (interaction_assembly_apply(&g_ir, NULL) != 0) return -1;
    force_mapping_proxy_to_tet();
    return 0;
}

static double reaction_bottom_sum(void)
{
    int i;
    double s = 0.0;
    for (i = 0; i < g_bottom_nodes.n; ++i) {
        int nid = g_bottom_nodes.ids[i];
        s += node_fy[nid];
    }
    return s;
}

static double node_uy(int nid)
{
    if (nid < 0 || nid >= node_num) return 0.0;
    return node_y[nid] - g_y0[nid];
}

static void push_stable(StableWindow *w, const StepSample *s)
{
    int i;
    if (w->n_last < STABLE_LAST) {
        w->last[w->n_last++] = *s;
    } else {
        for (i = 0; i < STABLE_LAST - 1; ++i)
            w->last[i] = w->last[i + 1];
        w->last[STABLE_LAST - 1] = *s;
    }
}

static void finalize_stable(StableWindow *w)
{
    int i;
    double n;
    w->react_bot_mean = 0.0;
    w->uy_center_mean = 0.0;
    w->uy_top_mean = 0.0;
    w->uy_mid_pos_mean = 0.0;
    w->se_mean = 0.0;
    w->ke_mean = 0.0;
    if (w->n_last <= 0) return;
    n = (double)w->n_last;
    for (i = 0; i < w->n_last; ++i) {
        w->react_bot_mean += w->last[i].reaction_bottom;
        w->uy_center_mean += w->last[i].uy_center;
        w->uy_top_mean += w->last[i].uy_top;
        w->uy_mid_pos_mean += w->last[i].uy_mid_pos;
        w->se_mean += w->last[i].se;
        w->ke_mean += w->last[i].ke;
    }
    w->react_bot_mean /= n;
    w->uy_center_mean /= n;
    w->uy_top_mean /= n;
    w->uy_mid_pos_mean /= n;
    w->se_mean /= n;
    w->ke_mean /= n;
}

static int run_case(CaseKind kind, const char *case_name, FILE *react_fp,
                    StableWindow *stable)
{
    int step;
    double rf;
    StepSample sample;

    (void)case_name;
    memset(stable, 0, sizeof(*stable));
    reset_fem_state();

    for (step = 0; step <= N_STEPS; ++step) {
        rf = ramp_factor(proto_time);
        clear_node_force();

        if (kind == CASE_R1) {
            apply_r1_load(rf);
        } else {
            if (apply_proxy_load(rf) != 0) return -1;
        }

        fem_step();

        sample.time = proto_time;
        sample.reaction_top = rf * F_BUDGET;
        sample.reaction_bottom = reaction_bottom_sum();
        fem_compute_energies(&sample.ke, &sample.se);
        sample.uy_center = node_uy(g_probes.center);
        sample.uy_top = node_uy(g_probes.top);
        sample.uy_mid_pos = node_uy(g_probes.mid_pos);

        if (step % LOG_EVERY == 0 || step == N_STEPS) {
            fprintf(react_fp, "%s,%d,%.8e,%.8e,%.8e,%.8e\n",
                    case_name, step, sample.time,
                    sample.reaction_top, sample.reaction_bottom,
                    sample.reaction_bottom);
        }

        if (proto_time >= T_RAMP)
            push_stable(stable, &sample);

        proto_time += proto_dt;
    }

    finalize_stable(stable);
    return 0;
}

static double rel_err(double a, double b)
{
    double den = fabs(a);
    if (den < 1.0e-12) den = 1.0;
    return fabs(a - b) / den;
}

int main(void)
{
    FILE *fp;
    StableWindow stable_r1, stable_proxy;
    int pass_m3a, pass_m3b, pass_m3c;
    double d_react, d_uy_center, d_uy_top, d_se;
    int i;

    ensure_dirs();

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0)
        return 1;

    g_x0 = (double *)malloc(sizeof(double) * 16384);
    g_y0 = (double *)malloc(sizeof(double) * 16384);
    g_z0 = (double *)malloc(sizeof(double) * 16384);
    if (!g_x0 || !g_y0 || !g_z0) {
        prototype_finalize();
        return 1;
    }

    if (mesh_import_gmsh(MSH_PATH, FEM_SPECIMEN_IDS, 2, NULL) != 0
        || gen_global_spheres(RD, R_SPHERE, SPACING, 1.0) != 0
        || sphere_find_host_tet() != 0) {
        prototype_finalize();
        return 1;
    }
    sphere_classify();

    for (i = 0; i < node_num; ++i) {
        g_x0[i] = node_x[i];
        g_y0[i] = node_y[i];
        g_z0[i] = node_z[i];
    }

    if (build_loading_sets() != 0
        || interaction_result_init(&g_ir, 512) != 0) {
        prototype_finalize();
        return 1;
    }
    build_probes();

    fp = fopen(OUT_DIR "/setup_summary.csv", "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "F_budget,%.1f\n", F_BUDGET);
        fprintf(fp, "T_ramp,%.3e\n", T_RAMP);
        fprintf(fp, "DT,%.3e\n", DT);
        fprintf(fp, "N_steps,%d\n", N_STEPS);
        fprintf(fp, "top_nodes,%d\n", g_top_nodes.n);
        fprintf(fp, "bottom_fixed_nodes,%d\n", g_bottom_nodes.n);
        fprintf(fp, "top_band_proxies,%d\n", g_top_proxies.n);
        fprintf(fp, "probe_center,%d\n", g_probes.center);
        fprintf(fp, "probe_top,%d\n", g_probes.top);
        fprintf(fp, "probe_mid_pos,%d\n", g_probes.mid_pos);
        fprintf(fp, "probe_mid_neg,%d\n", g_probes.mid_neg);
        fclose(fp);
    }

    fp = fopen(OUT_DIR "/reaction_compare.csv", "w");
    if (!fp) {
        interaction_result_free(&g_ir);
        prototype_finalize();
        return 1;
    }
    fprintf(fp, "case,step,time,reaction_top,reaction_bottom,reaction_balance\n");

    if (run_case(CASE_R1, "R1", fp, &stable_r1) != 0
        || run_case(CASE_PROXY, "Proxy", fp, &stable_proxy) != 0) {
        fclose(fp);
        interaction_result_free(&g_ir);
        prototype_finalize();
        return 1;
    }
    fclose(fp);

    fp = fopen(OUT_DIR "/field_compare.csv", "w");
    if (fp) {
        fprintf(fp, "probe_id,node_id,uy_R1,uy_proxy,delta,rel_err\n");
        fprintf(fp, "center,%d,%.16e,%.16e,%.16e,%.16e\n",
                g_probes.center,
                stable_r1.uy_center_mean, stable_proxy.uy_center_mean,
                stable_proxy.uy_center_mean - stable_r1.uy_center_mean,
                rel_err(stable_r1.uy_center_mean, stable_proxy.uy_center_mean));
        fprintf(fp, "top,%d,%.16e,%.16e,%.16e,%.16e\n",
                g_probes.top,
                stable_r1.uy_top_mean, stable_proxy.uy_top_mean,
                stable_proxy.uy_top_mean - stable_r1.uy_top_mean,
                rel_err(stable_r1.uy_top_mean, stable_proxy.uy_top_mean));
        fprintf(fp, "mid_pos,%d,%.16e,%.16e,%.16e,%.16e\n",
                g_probes.mid_pos,
                stable_r1.uy_mid_pos_mean, stable_proxy.uy_mid_pos_mean,
                stable_proxy.uy_mid_pos_mean - stable_r1.uy_mid_pos_mean,
                rel_err(stable_r1.uy_mid_pos_mean, stable_proxy.uy_mid_pos_mean));
        fclose(fp);
    }

    fp = fopen(OUT_DIR "/energy_compare.csv", "w");
    if (fp) {
        fprintf(fp, "metric,R1,Proxy,delta,rel_err\n");
        fprintf(fp, "strain_energy_stable,%.16e,%.16e,%.16e,%.16e\n",
                stable_r1.se_mean, stable_proxy.se_mean,
                stable_proxy.se_mean - stable_r1.se_mean,
                rel_err(stable_r1.se_mean, stable_proxy.se_mean));
        fprintf(fp, "kinetic_energy_stable,%.16e,%.16e,%.16e,%.16e\n",
                stable_r1.ke_mean, stable_proxy.ke_mean,
                stable_proxy.ke_mean - stable_r1.ke_mean,
                rel_err(stable_r1.ke_mean, stable_proxy.ke_mean));
        fclose(fp);
    }

    d_react = rel_err(stable_r1.react_bot_mean, stable_proxy.react_bot_mean);
    d_uy_center = rel_err(stable_r1.uy_center_mean, stable_proxy.uy_center_mean);
    d_uy_top = rel_err(stable_r1.uy_top_mean, stable_proxy.uy_top_mean);
    d_se = rel_err(stable_r1.se_mean, stable_proxy.se_mean);

    pass_m3a = (d_react <= TOL_REACT);
    pass_m3b = (d_uy_center <= TOL_FIELD) && (d_uy_top <= TOL_FIELD);
    pass_m3c = (d_se <= TOL_FIELD);

    fp = fopen(OUT_DIR "/m3_summary.csv", "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "R1_setup,top_node_equal_Fy\n");
        fprintf(fp, "Proxy_setup,top_band_proxy_mapping\n");
        fprintf(fp, "F_budget,%.1f\n", F_BUDGET);
        fprintf(fp, "top_nodes,%d\n", g_top_nodes.n);
        fprintf(fp, "top_proxies,%d\n", g_top_proxies.n);
        fprintf(fp, "R1_reaction_bottom_stable,%.16e\n", stable_r1.react_bot_mean);
        fprintf(fp, "Proxy_reaction_bottom_stable,%.16e\n", stable_proxy.react_bot_mean);
        fprintf(fp, "delta_reaction_rel,%.16e\n", d_react);
        fprintf(fp, "uy_center_R1,%.16e\n", stable_r1.uy_center_mean);
        fprintf(fp, "uy_center_Proxy,%.16e\n", stable_proxy.uy_center_mean);
        fprintf(fp, "delta_uy_center_rel,%.16e\n", d_uy_center);
        fprintf(fp, "uy_top_R1,%.16e\n", stable_r1.uy_top_mean);
        fprintf(fp, "uy_top_Proxy,%.16e\n", stable_proxy.uy_top_mean);
        fprintf(fp, "delta_uy_top_rel,%.16e\n", d_uy_top);
        fprintf(fp, "SE_R1_stable,%.16e\n", stable_r1.se_mean);
        fprintf(fp, "SE_Proxy_stable,%.16e\n", stable_proxy.se_mean);
        fprintf(fp, "delta_SE_rel,%.16e\n", d_se);
        fprintf(fp, "M3a_pass,%d\n", pass_m3a);
        fprintf(fp, "M3b_pass,%d\n", pass_m3b);
        fprintf(fp, "M3c_pass,%d\n", pass_m3c);
        fprintf(fp, "M3_overall_pass,%d\n", pass_m3a && pass_m3b);
        fclose(fp);
    }

    printf("[C2-M3] top_nodes=%d top_proxies=%d\n",
           g_top_nodes.n, g_top_proxies.n);
    printf("[C2-M3] dR=%.4f uy_c=%.4f uy_t=%.4f dSE=%.4f\n",
           d_react, d_uy_center, d_uy_top, d_se);
    printf("[C2-M3] M3a=%s M3b=%s M3c=%s overall=%s\n",
           pass_m3a ? "PASS" : "FAIL",
           pass_m3b ? "PASS" : "FAIL",
           pass_m3c ? "PASS" : "FAIL",
           (pass_m3a && pass_m3b) ? "PASS" : "FAIL");

    idlist_free(&g_top_nodes);
    idlist_free(&g_bottom_nodes);
    idlist_free(&g_top_proxies);
    interaction_result_free(&g_ir);
    free(g_x0); free(g_y0); free(g_z0);
    prototype_finalize();
    printf("[C2-M3] done -> " OUT_DIR "\n");
    return (pass_m3a && pass_m3b) ? 0 : 1;
}
