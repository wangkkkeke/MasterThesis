/*
 * C1 — Field continuity + tip-softening source diagnostics (cantilever strip)
 *
 * Same geometry / BC / pipeline as C0. Primary question:
 *   Where does ~33% tip softening (sym vs same-mesh pure FEM) come from?
 *
 * Products (Result/C1_Cantilever_Field/):
 *   curve/centerline_pure.csv      x, uz, theta_est
 *   curve/centerline_sym.csv
 *   curve/centerline_compare.csv   x, uz_pure, uz_sym, delta, rel
 *   curve/iface_profile.csv        side, s, n, uz_free, uz_proxy, jump
 *   curve/dem_zones.csv            zone, n, mean_uz, rms_uz
 *   curve/pf_force_list.csv        bond_id, fn, L, x_mid
 *   report/C1_Report.md, gates.csv, report.txt
 *
 * Spec: docs/VERIF_Cantilever_Symbiotic_C0_C1_C2.md
 * Build: make c1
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
#include "cantilever_mesh.h"
#include "geometry_extractor.h"
#include "geometry_mask.h"
#include "sphere_pack_clip.h"
#include "sphere_proxy_layer.h"
#include "coupling_step.h"
#include "fem_setup.h"
#include "vtk_detail.h"

#define OUT_DIR "Result/C1_Cantilever_Field"

#define L_BEAM     CANT_L_BEAM
#define W_BEAM     CANT_W_BEAM
#define H_BEAM     CANT_H_BEAM
#define E_MAT      6.0e10
#define NU_MAT     0.20
#define RHO_MAT    2000.0
#define FZ_TIP     (-80.0)
#define T_RAMP     2.0e-3
#define DT_C1      1.0e-7
#define STEPS_PURE 600000
#define STEPS_SYM  600000
#define SAMPLE_EVERY 2000
#define VTK_EVERY  100000
#define VTK_STEPS_CAP 16
#define DAMP_PURE  120.0
#define DAMP_SYM   200.0
#define DEM_DAMP   0.95

#define SPACING    0.005
#define R_SPHERE   (0.5 * SPACING)
/* Align with freeze BAND (gap = 2*BAND_HALF in .geo) */
#define BAND_HALF  CANT_BAND_HALF
#define IFACE_HALF (0.5 * SPACING)
#define SHELL_W    SPACING

#define L1_RESID_TOL 0.20
#define L1_KE_SE_TOL 0.05

#define N_CLINE_MAX 64
#define MAX_BC_NODES  512
/* Centerline binning (match structured geo nx along L) */
#define NX_CLINE     20

static double *g_x0, *g_y0, *g_z0;
static double *g_sx0, *g_sy0, *g_sz0;
static double g_Fz_now;
static int g_fixed[MAX_BC_NODES], g_tip[MAX_BC_NODES];
static int g_n_fixed, g_n_tip;
static unsigned char *g_is_fixed;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\C1_Cantilever_Field mkdir Result\\C1_Cantilever_Field");
    system("if not exist Result\\C1_Cantilever_Field\\report mkdir Result\\C1_Cantilever_Field\\report");
    system("if not exist Result\\C1_Cantilever_Field\\curve mkdir Result\\C1_Cantilever_Field\\curve");
    system("if not exist Result\\C1_Cantilever_Field\\vtk mkdir Result\\C1_Cantilever_Field\\vtk");
#else
    system("mkdir -p " OUT_DIR "/report " OUT_DIR "/curve " OUT_DIR "/vtk");
#endif
}

static int load_cantilever_mesh(const char *path, const int *fem_ids, int n_ids,
                                int *tet_phys)
{
    int rc;
    g_n_fixed = 0;
    g_n_tip = 0;
    rc = mesh_import_gmsh_with_bc(
        path, fem_ids, n_ids, tet_phys,
        CANT_PHY_FIXED_END, g_fixed, MAX_BC_NODES, &g_n_fixed,
        CANT_PHY_TIP_LOAD, g_tip, MAX_BC_NODES, &g_n_tip);
    if (rc != 0) return rc;
    free(g_is_fixed);
    g_is_fixed = (unsigned char *)calloc((size_t)node_num, 1);
    if (!g_is_fixed) return -1;
    {
        int i;
        for (i = 0; i < g_n_fixed; ++i)
            if (g_fixed[i] >= 0 && g_fixed[i] < node_num)
                g_is_fixed[g_fixed[i]] = 1;
    }
    printf("[C1] mesh '%s' nodes=%d tets=%d FIXED=%d TIP=%d\n",
           path, node_num, tet_num, g_n_fixed, g_n_tip);
    return 0;
}

static void apply_bc_fixed(void)
{
    int i;
    fem_clear_bc();
    for (i = 0; i < g_n_fixed; ++i)
        fem_fix_node(g_fixed[i]);
}

static void clear_node_force(void)
{
    int i;
    for (i = 0; i < node_num; ++i)
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
}

static void apply_tip_force(void)
{
    int i;
    if (g_n_tip <= 0) return;
    for (i = 0; i < g_n_tip; ++i)
        node_fz[g_tip[i]] += g_Fz_now / (double)g_n_tip;
}

static void tip_mean_uz(double *uz)
{
    int i;
    double s = 0.0;
    if (g_n_tip <= 0) { *uz = 0.0; return; }
    for (i = 0; i < g_n_tip; ++i)
        s += node_z[g_tip[i]] - g_z0[g_tip[i]];
    *uz = s / (double)g_n_tip;
}

static double max_free_residual(void)
{
    int i;
    double best = 0.0, f;
    for (i = 0; i < node_num; ++i) {
        if (g_is_fixed && g_is_fixed[i]) continue;
        f = sqrt(node_fx[i] * node_fx[i] + node_fy[i] * node_fy[i] +
                 node_fz[i] * node_fz[i]);
        if (f > best) best = f;
    }
    return best;
}

static void restore_mesh_undeformed(void)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        node_x[i] = g_x0[i];
        node_y[i] = g_y0[i];
        node_z[i] = g_z0[i];
        node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
        node_ax[i] = node_ay[i] = node_az[i] = 0.0;
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
    }
}

static void zero_all_velocity(void)
{
    int i;
    for (i = 0; i < node_num; ++i)
        node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
    for (i = 0; i < sphere_num; ++i)
        sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
}

static void dem_damp_fn(double a)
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

static void capture_sphere0(void)
{
    int i;
    free(g_sx0); free(g_sy0); free(g_sz0);
    g_sx0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_sy0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_sz0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!g_sx0) return;
    for (i = 0; i < sphere_num; ++i) {
        g_sx0[i] = sphere_x[i];
        g_sy0[i] = sphere_y[i];
        g_sz0[i] = sphere_z[i];
    }
}

static int any_nan(void)
{
    int i;
    for (i = 0; i < node_num; ++i)
        if (!isfinite(node_x[i]) || !isfinite(node_z[i])) return 1;
    for (i = 0; i < sphere_num; ++i)
        if (!isfinite(sphere_x[i]) || !isfinite(sphere_z[i])) return 1;
    return 0;
}

/* Centerline: per unique x column, mean uz of nodes near Y~0 (full section avg OK) */
static int sample_centerline(double *xs, double *uzs, double *ths, int *n_out)
{
    int nx = NX_CLINE + 1;
    int i, ix, n;
    double sum_uz[N_CLINE_MAX], sum_x[N_CLINE_MAX];
    int cnt[N_CLINE_MAX];
    double dx = L_BEAM / (double)NX_CLINE;

    if (nx > N_CLINE_MAX) nx = N_CLINE_MAX;
    for (ix = 0; ix < nx; ++ix) {
        sum_uz[ix] = sum_x[ix] = 0.0;
        cnt[ix] = 0;
    }
    for (i = 0; i < node_num; ++i) {
        ix = (int)floor(g_x0[i] / dx + 0.5);
        if (ix < 0) ix = 0;
        if (ix >= nx) ix = nx - 1;
        sum_uz[ix] += node_z[i] - g_z0[i];
        sum_x[ix] += g_x0[i];
        cnt[ix]++;
    }
    n = 0;
    for (ix = 0; ix < nx; ++ix) {
        if (cnt[ix] <= 0) continue;
        xs[n] = sum_x[ix] / (double)cnt[ix];
        uzs[n] = sum_uz[ix] / (double)cnt[ix];
        n++;
    }
    for (i = 0; i < n; ++i) {
        if (i == 0 || i == n - 1)
            ths[i] = 0.0;
        else
            ths[i] = (uzs[i + 1] - uzs[i - 1]) / (xs[i + 1] - xs[i - 1] + 1.0e-30);
    }
    if (n >= 2) {
        ths[0] = (uzs[1] - uzs[0]) / (xs[1] - xs[0] + 1.0e-30);
        ths[n - 1] = (uzs[n - 1] - uzs[n - 2]) / (xs[n - 1] - xs[n - 2] + 1.0e-30);
    }
    *n_out = n;
    return n;
}

static void write_centerline(const char *path, const double *xs, const double *uzs,
                             const double *ths, int n)
{
    FILE *fp;
    int i;
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "x,uz,theta_est,du_dx\n");
    for (i = 0; i < n; ++i)
        fprintf(fp, "%.8e,%.8e,%.8e,%.8e\n", xs[i], uzs[i], ths[i], ths[i]);
    fclose(fp);
}

/* Slope in x-ranges for softening localization */
static double mean_slope_in_x(const double *xs, const double *ths, int n,
                              double x0, double x1, int *cnt_out)
{
    int i, c = 0;
    double s = 0.0;
    for (i = 0; i < n; ++i) {
        if (xs[i] < x0 || xs[i] > x1) continue;
        s += ths[i];
        c++;
    }
    if (cnt_out) *cnt_out = c;
    return (c > 0) ? s / (double)c : 0.0;
}

static void write_compare(const char *path,
                          const double *xp, const double *uzp, int np,
                          const double *xs, const double *uzs, int ns,
                          double *max_abs_rel, double *x_at_max,
                          double *rms_rel_far, double *rms_rel_strip)
{
    FILE *fp;
    int i, j, n = (np < ns) ? np : ns;
    double s_far = 0.0, s_st = 0.0;
    int n_far = 0, n_st = 0;
    double cx = 0.5 * L_BEAM;
    *max_abs_rel = 0.0;
    *x_at_max = 0.0;

    fp = fopen(path, "w");
    if (fp)
        fprintf(fp, "x,uz_pure,uz_sym,delta,rel_vs_pure,region\n");

    for (i = 0; i < n; ++i) {
        double x = 0.5 * (xp[i] + xs[i]);
        double up = uzp[i], us = uzs[i];
        double d = us - up;
        double rel = (fabs(up) > 1.0e-14) ? fabs(d) / fabs(up) : 0.0;
        const char *reg =
            (fabs(x - cx) <= BAND_HALF + IFACE_HALF) ? "STRIP" :
            (x < cx) ? "FEM_LEFT" : "FEM_RIGHT";
        if (fp)
            fprintf(fp, "%.8e,%.8e,%.8e,%.8e,%.8e,%s\n",
                    x, up, us, d, rel, reg);
        if (rel > *max_abs_rel) {
            *max_abs_rel = rel;
            *x_at_max = x;
        }
        if (fabs(x - cx) <= BAND_HALF + IFACE_HALF) {
            s_st += rel * rel;
            n_st++;
        } else {
            s_far += rel * rel;
            n_far++;
        }
        (void)j;
    }
    if (fp) fclose(fp);
    *rms_rel_strip = (n_st > 0) ? sqrt(s_st / (double)n_st) : 0.0;
    *rms_rel_far = (n_far > 0) ? sqrt(s_far / (double)n_far) : 0.0;
}

/* DEM zone stats + interface jump profile */
static void write_dem_iface(const GeometryMask *m)
{
    FILE *fz, *fi;
    int i;
    double sum_core = 0, sum_iface_f = 0, sum_iface_p = 0, sum_shell = 0;
    double sum2_core = 0;
    int n_core = 0, n_if_f = 0, n_if_p = 0, n_shell = 0;
    double dem_w = m->half_width;
    double iouter = dem_w + m->iface_half;
    double souter = iouter + SHELL_W;

    fz = fopen(OUT_DIR "/curve/dem_zones.csv", "w");
    fi = fopen(OUT_DIR "/curve/iface_profile.csv", "w");
    if (fi)
        fprintf(fi, "sphere_id,mode,x,y,z,s_band,uz,zone\n");

    for (i = 0; i < sphere_num && g_sz0; ++i) {
        double s = geometry_mask_band_coord(m, g_sx0[i], g_sy0[i]);
        double abs_s = fabs(s);
        double uz = sphere_z[i] - g_sz0[i];
        const char *zone;
        int mode = sphere_motion_mode[i];
        if (abs_s <= dem_w) {
            zone = "DEM_CORE";
            sum_core += uz; sum2_core += uz * uz; n_core++;
        } else if (abs_s <= iouter) {
            zone = "INTERFACE";
            if (mode == MOTION_FREE) {
                sum_iface_f += uz; n_if_f++;
            } else {
                sum_iface_p += uz; n_if_p++;
            }
        } else if (abs_s <= souter) {
            zone = "SHELL";
            sum_shell += uz; n_shell++;
        } else {
            zone = "OTHER";
        }
        if (fi)
            fprintf(fi, "%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e,%s\n",
                    i, mode, sphere_x[i], sphere_y[i], sphere_z[i],
                    s, uz, zone);
    }
    if (fi) fclose(fi);

    if (fz) {
        double jump = 0.0;
        fprintf(fz, "zone,n,mean_uz,rms_uz,note\n");
        fprintf(fz, "DEM_CORE,%d,%.8e,%.8e,FREE_bulk\n", n_core,
                n_core ? sum_core / n_core : 0.0,
                n_core ? sqrt(sum2_core / n_core) : 0.0);
        fprintf(fz, "IFACE_FREE,%d,%.8e,,\n", n_if_f,
                n_if_f ? sum_iface_f / n_if_f : 0.0);
        fprintf(fz, "IFACE_PROXY,%d,%.8e,,\n", n_if_p,
                n_if_p ? sum_iface_p / n_if_p : 0.0);
        if (n_if_f > 0 && n_if_p > 0)
            jump = fabs(sum_iface_f / n_if_f - sum_iface_p / n_if_p);
        fprintf(fz, "IFACE_JUMP,,%.8e,,mean_|uz_free-uz_proxy|\n", jump);
        fprintf(fz, "SHELL,%d,%.8e,,\n", n_shell,
                n_shell ? sum_shell / n_shell : 0.0);
        fclose(fz);
    }
}

static void write_pf_list(void)
{
    FILE *fp;
    int b, n = 0;
    double sum_fn = 0.0, max_fn = 0.0, sum_fn_core = 0.0, sum_fn_edge = 0.0;
    int n_core = 0, n_edge = 0;
    double cx = 0.5 * L_BEAM;

    fp = fopen(OUT_DIR "/curve/pf_force_list.csv", "w");
    if (fp)
        fprintf(fp, "bond_id,fn,L,x_mid,y_mid,abs_s,near_strip_edge\n");

    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        int ma = sphere_motion_mode[a], mb = sphere_motion_mode[c];
        int pf = (ma == MOTION_PROXY && mb == MOTION_FREE) ||
                 (ma == MOTION_FREE && mb == MOTION_PROXY);
        double xm, ym, afn, Lcur, edge;
        if (!pf || bond_active[b] != BOND_ACTIVE) continue;
        xm = 0.5 * (sphere_x[a] + sphere_x[c]);
        ym = 0.5 * (sphere_y[a] + sphere_y[c]);
        Lcur = sqrt((sphere_x[a] - sphere_x[c]) * (sphere_x[a] - sphere_x[c]) +
                    (sphere_y[a] - sphere_y[c]) * (sphere_y[a] - sphere_y[c]) +
                    (sphere_z[a] - sphere_z[c]) * (sphere_z[a] - sphere_z[c]));
        afn = fabs(bond_fn[b]);
        edge = (fabs(fabs(xm - cx) - BAND_HALF) < 2.0 * SPACING) ? 1.0 : 0.0;
        if (fp)
            fprintf(fp, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.0f\n",
                    b, bond_fn[b], Lcur, xm, ym, fabs(xm - cx), edge);
        sum_fn += afn;
        if (afn > max_fn) max_fn = afn;
        if (edge > 0.5) {
            sum_fn_edge += afn; n_edge++;
        } else {
            sum_fn_core += afn; n_core++;
        }
        n++;
    }
    if (fp) fclose(fp);

    {
        FILE *s = fopen(OUT_DIR "/report/pf_summary.csv", "w");
        if (s) {
            fprintf(s, "n_pf,sum_abs_fn,max_abs_fn,mean_edge,mean_interior\n");
            fprintf(s, "%d,%.8e,%.8e,%.8e,%.8e\n", n, sum_fn, max_fn,
                    n_edge ? sum_fn_edge / n_edge : 0.0,
                    n_core ? sum_fn_core / n_core : 0.0);
            fclose(s);
        }
    }
}

static int run_pure_fem(double *tip, int *steps_out)
{
    int step, settle = 0;
    double ke = 0, se = 0, ke_prev = 0, tuz = 0, resid = 1e9;

    fem_set_damping(DAMP_PURE);
    apply_bc_fixed();
    proto_dt = DT_C1;
    proto_time = 0.0;
    g_Fz_now = 0.0;

    for (step = 0; step <= STEPS_PURE; ++step) {
        g_Fz_now = (proto_time < T_RAMP) ? FZ_TIP * (proto_time / T_RAMP) : FZ_TIP;
        clear_node_force();
        apply_tip_force();
        fem_step();
        if (any_nan()) return 0;
        if (proto_time > T_RAMP) {
            fem_compute_energies(&ke, &se);
            if (ke < ke_prev && ke_prev > 1.0e-14)
                zero_all_velocity();
            ke_prev = ke;
        }
        if (step % SAMPLE_EVERY == 0) {
            resid = max_free_residual() / (fabs(FZ_TIP) + 1e-30);
            fem_compute_energies(&ke, &se);
            if (proto_time > T_RAMP && resid < L1_RESID_TOL && se > 0 &&
                ke < se * L1_KE_SE_TOL + 1e-12)
                settle++;
            else
                settle = 0;
            if (settle >= 10) break;
        }
        proto_time += proto_dt;
    }
    tip_mean_uz(&tuz);
    *tip = tuz;
    *steps_out = step;
    printf("[C1] pure-FEM tip=%.6e steps=%d resid=%.4f\n", tuz, step, resid);
    return 1;
}

int main(void)
{
    GeometryExtractConfig gcfg;
    ProtoGeometryContext gctx;
    GeometryMask mask;
    PackingBox box;
    ParticlePackReport prep;
    CouplingWallOps wall;
    const double mass_sp = RHO_MAT * SPACING * SPACING * SPACING;
    const double cx = 0.5 * L_BEAM;
    int *tet_phys = NULL;
    int n_proxy = 0, n_free = 0, n_orphan = 0;
    int counts[4];
    int step, i, pure_steps = 0;
    int pass_run = 1, pass_geom = 1, pass_c1 = 0;
    int vtk_steps[VTK_STEPS_CAP], n_vtk = 0, vtk_pass = 0;

    double xs_p[N_CLINE_MAX], uz_p[N_CLINE_MAX], th_p[N_CLINE_MAX];
    double xs_s[N_CLINE_MAX], uz_s[N_CLINE_MAX], th_s[N_CLINE_MAX];
    int np = 0, ns = 0;
    double tip_pure = 0, tip_sym = 0;
    double max_rel = 0, x_max = 0, rms_far = 0, rms_st = 0;
    double slope_left_p = 0, slope_strip_p = 0, slope_right_p = 0;
    double slope_left_s = 0, slope_strip_s = 0, slope_right_s = 0;
    double ke = 0, se = 0, ke_prev = 0, resid = 1e9;
    double tip_prev = 0;
    int tip_stable = 0, min_steps = 450000;
    int nc;
    FILE *rep, *gates;
    char source_guess[128];

    printf("[C1] Field continuity V2 pre-partition | OUT=%s\n", OUT_DIR);
    ensure_dirs();
    g_sx0 = g_sy0 = g_sz0 = NULL;

    if (prototype_initialize(8192, 16384, 16384, 131072) != 0) return 1;

    /* Pure ruler: solid continuum (disconnected gap not a pure cantilever) */
    {
        static const int FEM_SOLID_IDS[1] = { CANT_PHY_SPECIMEN };
        int *tmp = (int *)malloc(sizeof(int) * 16384);
        if (!tmp) { prototype_finalize(); return 1; }
        if (load_cantilever_mesh(CANTILEVER_MSH_SOLID_PATH, FEM_SOLID_IDS, 1, tmp) != 0) {
            free(tmp); prototype_finalize(); return 1;
        }
        free(tmp);
    }
    g_x0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    if (!g_x0 || !g_y0 || !g_z0) {
        free(g_is_fixed); prototype_finalize(); return 1;
    }
    for (i = 0; i < node_num; ++i) {
        g_x0[i] = node_x[i]; g_y0[i] = node_y[i]; g_z0[i] = node_z[i];
    }

    fem_set_material(E_MAT, NU_MAT, RHO_MAT);
    if (fem_setup_from_current_mesh() != 0) {
        free(g_x0); free(g_y0); free(g_z0); free(g_is_fixed);
        prototype_finalize(); return 1;
    }
    if (!run_pure_fem(&tip_pure, &pure_steps))
        pass_run = 0;
    sample_centerline(xs_p, uz_p, th_p, &np);
    write_centerline(OUT_DIR "/curve/centerline_pure.csv", xs_p, uz_p, th_p, np);
    slope_left_p = mean_slope_in_x(xs_p, th_p, np, 0.0, cx - BAND_HALF - IFACE_HALF, &nc);
    slope_strip_p = mean_slope_in_x(xs_p, th_p, np, cx - BAND_HALF, cx + BAND_HALF, &nc);
    slope_right_p = mean_slope_in_x(xs_p, th_p, np, cx + BAND_HALF + IFACE_HALF, L_BEAM, &nc);

    /* Gap pre-partition mesh for symbiotic */
    free(g_x0); free(g_y0); free(g_z0);
    g_x0 = g_y0 = g_z0 = NULL;
    sphere_num = 0; bond_num = 0;
    {
        static const int FEM_GAP_IDS[2] = {
            CANT_PHY_SPECIMEN_LEFT, CANT_PHY_SPECIMEN_RIGHT
        };
        int *tmp = (int *)malloc(sizeof(int) * 16384);
        if (!tmp) { free(g_is_fixed); prototype_finalize(); return 1; }
        if (load_cantilever_mesh(CANTILEVER_MSH_PATH, FEM_GAP_IDS, 2, tmp) != 0) {
            free(tmp); free(g_is_fixed); prototype_finalize(); return 1;
        }
        tet_phys = (int *)malloc(sizeof(int) * (size_t)tet_num);
        if (!tet_phys) {
            free(tmp); free(g_is_fixed); prototype_finalize(); return 1;
        }
        for (i = 0; i < tet_num; ++i) tet_phys[i] = tmp[i];
        free(tmp);
    }
    g_x0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    if (!g_x0 || !g_y0 || !g_z0) {
        free(tet_phys); free(g_is_fixed); prototype_finalize(); return 1;
    }
    for (i = 0; i < node_num; ++i) {
        g_x0[i] = node_x[i]; g_y0[i] = node_y[i]; g_z0[i] = node_z[i];
    }

    /* Phase B: symbiotic pipeline */
    memset(&gcfg, 0, sizeof(gcfg));
    gcfg.tet_physical_id = tet_phys;
    gcfg.shape = GEOM_SHAPE_BOX;
    gcfg.plate_source = GEOM_PLATE_FROM_SPECIMEN_EXTENT;

    if (geometry_extract_from_mesh(&gcfg, &gctx) != 0 ||
        geometry_packing_box(&gctx, &box) != 0 ||
        geometry_mask_box_strip(&gctx, BAND_HALF, IFACE_HALF, 1.0, 0.0, &mask) != 0 ||
        sphere_generate_in_box(&box, R_SPHERE, mass_sp, SPACING, PACK_SCHEME_SC) != 0 ||
        sphere_clip_to_geometry(&gctx) != 0 ||
        sphere_clip_to_mask(&mask, (1 << GEOM_ZONE_DEM) | (1 << GEOM_ZONE_INTERFACE)) != 0) {
        free(tet_phys); free(g_x0); free(g_y0); free(g_z0);
        free(g_is_fixed);
        prototype_finalize();
        return 1;
    }
    particle_pack_verify(&prep, 1.0e-12);
    sphere_mask_zone_census(&mask, counts);
    if (prep.overlap_pairs != 0 || counts[GEOM_ZONE_DEM] <= 0)
        pass_geom = 0;

    if (sphere_find_host_tet() != 0 ||
        sphere_apply_proxy_layer_from_mask(&mask, SHELL_W,
                                           &n_proxy, &n_free, &n_orphan) != 0) {
        free(tet_phys); free(g_x0); free(g_y0); free(g_z0);
        free(g_is_fixed);
        prototype_finalize();
        return 1;
    }
    if (n_proxy <= 0 || n_free <= 0) pass_geom = 0;
    capture_sphere0();

    proto_sphere_radius = R_SPHERE;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * R_SPHERE;
    proto_bond_rcut = SPACING * 1.42;
    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) {
        free(tet_phys); free(g_x0); free(g_y0); free(g_z0);
        free(g_sx0); free(g_sy0); free(g_sz0);
        free(g_is_fixed);
        prototype_finalize();
        return 1;
    }
    set_bond_kn(E_MAT * SPACING);

    fem_set_material(E_MAT, NU_MAT, RHO_MAT);
    fem_set_damping(DAMP_SYM);
    if (fem_setup_from_current_mesh() != 0) {
        free(tet_phys); free(g_x0); free(g_y0); free(g_z0);
        free(g_sx0); free(g_sy0); free(g_sz0);
        free(g_is_fixed);
        prototype_finalize();
        return 1;
    }
    restore_mesh_undeformed();
    apply_bc_fixed();

    memset(&wall, 0, sizeof(wall));
    wall.apply_fem = apply_tip_force;
    coupling_set_time_mode(COUPLING_TIME_SYNC);
    proto_dt = DT_C1;
    proto_time = 0.0;
    g_Fz_now = 0.0;
    ke_prev = 0.0;
    n_vtk = 0;
    tip_prev = 0.0;
    tip_stable = 0;

    vtk_timeline_write_beam(OUT_DIR, 0, 0, g_x0, g_y0, g_z0);
    vtk_steps[n_vtk++] = 0;

    for (step = 0; step <= STEPS_SYM; ++step) {
        g_Fz_now = (proto_time < T_RAMP) ? FZ_TIP * (proto_time / T_RAMP) : FZ_TIP;
        coupling_step(&wall, dem_damp_fn, DEM_DAMP);
        if (any_nan()) {
            pass_run = 0;
            break;
        }
        resid = max_free_residual() / (fabs(FZ_TIP) + 1e-30);
        if (proto_time > T_RAMP) {
            fem_compute_energies(&ke, &se);
            if (ke < ke_prev && ke_prev > 1e-12)
                zero_all_velocity();
            ke_prev = ke;
        }
        proto_time += proto_dt;

        if (step > 0 && vtk_timeline_want(step, STEPS_SYM, VTK_EVERY)) {
            vtk_timeline_write_beam(OUT_DIR, step, 0, g_x0, g_y0, g_z0);
            if (n_vtk < VTK_STEPS_CAP &&
                (n_vtk == 0 || vtk_steps[n_vtk - 1] != step))
                vtk_steps[n_vtk++] = step;
        }

        if (step % SAMPLE_EVERY == 0) {
            tip_mean_uz(&tip_sym);
            fem_compute_energies(&ke, &se);
            if (step > min_steps && proto_time > 3.0 * T_RAMP &&
                resid < L1_RESID_TOL && se > 0 &&
                ke < se * L1_KE_SE_TOL + 1e-12) {
                double dtip = fabs(tip_sym - tip_prev) /
                              (fabs(tip_sym) > 1e-12 ? fabs(tip_sym) : 1.0);
                if (dtip < 0.005)
                    tip_stable++;
                else
                    tip_stable = 0;
                if (tip_stable >= 8) {
                    printf("[C1] symbiotic QS step=%d tip=%.6e resid=%.4f\n",
                           step, tip_sym, resid);
                    if (n_vtk < VTK_STEPS_CAP && vtk_steps[n_vtk - 1] != step) {
                        vtk_timeline_write_beam(OUT_DIR, step, 0, g_x0, g_y0, g_z0);
                        vtk_steps[n_vtk++] = step;
                    }
                    break;
                }
            } else {
                tip_stable = 0;
            }
            tip_prev = tip_sym;
            if (step % (SAMPLE_EVERY * 25) == 0)
                printf("[C1] sym step=%d tip=%.4e resid=%.3f KE=%.2e SE=%.2e\n",
                       step, tip_sym, resid, ke, se);
        }
    }

    tip_mean_uz(&tip_sym);
    sample_centerline(xs_s, uz_s, th_s, &ns);
    write_centerline(OUT_DIR "/curve/centerline_sym.csv", xs_s, uz_s, th_s, ns);
    slope_left_s = mean_slope_in_x(xs_s, th_s, ns, 0.0, cx - BAND_HALF - IFACE_HALF, &nc);
    slope_strip_s = mean_slope_in_x(xs_s, th_s, ns, cx - BAND_HALF, cx + BAND_HALF, &nc);
    slope_right_s = mean_slope_in_x(xs_s, th_s, ns, cx + BAND_HALF + IFACE_HALF, L_BEAM, &nc);

    write_compare(OUT_DIR "/curve/centerline_compare.csv",
                  xs_p, uz_p, np, xs_s, uz_s, ns,
                  &max_rel, &x_max, &rms_far, &rms_st);
    write_dem_iface(&mask);
    write_pf_list();

    if (n_vtk < VTK_STEPS_CAP) {
        int last = (step > STEPS_SYM) ? STEPS_SYM : step;
        if (n_vtk == 0 || vtk_steps[n_vtk - 1] != last) {
            vtk_timeline_write_beam(OUT_DIR, last, 0, g_x0, g_y0, g_z0);
            vtk_steps[n_vtk++] = last;
        }
    }
    vtk_pass = vtk_timeline_verify_beam(OUT_DIR, vtk_steps, n_vtk,
                                   (n_vtk > 0) ? vtk_steps[n_vtk - 1] : 0, 0);

    /* Softening source heuristic */
    {
        double tip_rel = (fabs(tip_pure) > 1e-18)
                             ? fabs(tip_sym - tip_pure) / fabs(tip_pure) : 0.0;
        double r_slope_strip = (fabs(slope_strip_p) > 1e-18)
                                   ? fabs(slope_strip_s - slope_strip_p) / fabs(slope_strip_p)
                                   : 0.0;
        double r_slope_far = (fabs(slope_left_p) + fabs(slope_right_p) > 1e-18)
                                ? (fabs(slope_left_s - slope_left_p) +
                                   fabs(slope_right_s - slope_right_p)) /
                                      (fabs(slope_left_p) + fabs(slope_right_p))
                                : 0.0;
        if (rms_st > 1.25 * rms_far && rms_st > 0.05)
            snprintf(source_guess, sizeof(source_guess),
                     "STRIP_LOCALIZED (centerline rel higher in strip)");
        else if (r_slope_strip > 1.5 * r_slope_far && r_slope_strip > 0.1)
            snprintf(source_guess, sizeof(source_guess),
                     "STRIP_SLOPE (du/dx anomaly near DEM band)");
        else if (tip_rel > 0.15 && rms_far > 0.15)
            snprintf(source_guess, sizeof(source_guess),
                     "GLOBAL_STIFFNESS (gap distributed along beam)");
        else
            snprintf(source_guess, sizeof(source_guess),
                     "MIXED_or_MILD (inspect PF + dem_zones)");
        (void)tip_rel;
    }

    pass_c1 = pass_geom && pass_run && vtk_pass && np >= 3 && ns >= 3 &&
              isfinite(tip_pure) && isfinite(tip_sym);

    rep = fopen(OUT_DIR "/report/C1_Report.md", "w");
    if (rep) {
        double tip_rel = (fabs(tip_pure) > 1e-18)
                             ? fabs(tip_sym - tip_pure) / fabs(tip_pure) : 0.0;
        FILE *dz;
        char line[256];
        fprintf(rep, "# C1 — Field Continuity & Softening Source\n\n");
        fprintf(rep, "**Question:** Where does tip softening (vs same-mesh Pure FEM) arise?  \n");
        fprintf(rep, "**Primary ref:** Pure FEM centerline. EB not used for ranking.\n\n");
        fprintf(rep, "## Verdict (Prototype field pack)\n\n");
        fprintf(rep, "| Gate | Status |\n|------|--------|\n");
        fprintf(rep, "| C1 package (profiles+diags) | **%s** |\n",
                pass_c1 ? "PASS" : "FAIL");
        fprintf(rep, "| Softening source hypothesis | %s |\n\n", source_guess);

        fprintf(rep, "## Tip (context)\n\n");
        fprintf(rep, "| Method | tip_Uz |\n|--------|------:|\n");
        fprintf(rep, "| Pure FEM | %.6e |\n", tip_pure);
        fprintf(rep, "| Symbiotic | %.6e |\n", tip_sym);
        fprintf(rep, "| rel vs pure | %.4f |\n\n", tip_rel);

        fprintf(rep, "## Centerline du/dx (theta_est) by region\n\n");
        fprintf(rep, "| Region | Pure FEM | Symbiotic |\n|--------|---------:|----------:|\n");
        fprintf(rep, "| FEM left | %.4e | %.4e |\n", slope_left_p, slope_left_s);
        fprintf(rep, "| DEM strip band | %.4e | %.4e |\n", slope_strip_p, slope_strip_s);
        fprintf(rep, "| FEM right | %.4e | %.4e |\n\n", slope_right_p, slope_right_s);

        fprintf(rep, "## Relative centerline mismatch\n\n");
        fprintf(rep, "| Metric | Value |\n|--------|------:|\n");
        fprintf(rep, "| max rel\\|uz\\| | %.4f @ x=%.4f |\n", max_rel, x_max);
        fprintf(rep, "| RMS rel far-FEM | %.4f |\n", rms_far);
        fprintf(rep, "| RMS rel strip-band | %.4f |\n\n", rms_st);

        fprintf(rep, "## DEM / interface (see CSVs)\n\n");
        dz = fopen(OUT_DIR "/curve/dem_zones.csv", "r");
        if (dz) {
            while (fgets(line, sizeof(line), dz))
                fprintf(rep, "    %s", line);
            fclose(dz);
            fprintf(rep, "\n");
        }

        fprintf(rep, "## Files\n\n");
        fprintf(rep, "- `curve/centerline_pure.csv` / `centerline_sym.csv` / `centerline_compare.csv`\n");
        fprintf(rep, "- `curve/iface_profile.csv` (per-sphere uz + band_s)\n");
        fprintf(rep, "- `curve/dem_zones.csv`\n");
        fprintf(rep, "- `curve/pf_force_list.csv` + `report/pf_summary.csv`\n\n");
        fprintf(rep, "## Interpretation notes (thesis-safe)\n\n");
        fprintf(rep, "- If strip RMS ≫ far RMS → flexibility concentrated near DEM strip.  \n");
        fprintf(rep, "- If global RMS high everywhere → bulk DEM strip stiffness / bond kn.  \n");
        fprintf(rep, "- Large IFACE_JUMP vs tip scale → InterfaceBond / PF mapping.  \n");
        fprintf(rep, "- High edge PF forces → focus kn/geometry at interface corridor.  \n");
        fprintf(rep, "- Do **not** claim stiffness match; C1 localizes error for calibration.\n");
        fclose(rep);
    }

    gates = fopen(OUT_DIR "/report/gates.csv", "w");
    if (gates) {
        double tip_rel = (fabs(tip_pure) > 1e-18)
                             ? fabs(tip_sym - tip_pure) / fabs(tip_pure) : 0.0;
        fprintf(gates, "gate,result\n");
        fprintf(gates, "geometry,%s\n", pass_geom ? "PASS" : "FAIL");
        fprintf(gates, "runtime,%s\n", pass_run ? "PASS" : "FAIL");
        fprintf(gates, "vtk_timeline,%s\n", vtk_pass ? "PASS" : "FAIL");
        fprintf(gates, "centerline_profiles,%s\n",
                (np >= 3 && ns >= 3) ? "PASS" : "FAIL");
        fprintf(gates, "c1_package,%s\n", pass_c1 ? "PASS" : "FAIL");
        fprintf(gates, "softening_hypothesis,%s\n", source_guess);
        fprintf(gates, "tip_Uz_pure,%.16e\n", tip_pure);
        fprintf(gates, "tip_Uz_sym,%.16e\n", tip_sym);
        fprintf(gates, "tip_rel_vs_pure,%.16e\n", tip_rel);
        fprintf(gates, "centerline_max_rel,%.16e\n", max_rel);
        fprintf(gates, "centerline_x_at_max,%.16e\n", x_max);
        fprintf(gates, "rms_rel_far,%.16e\n", rms_far);
        fprintf(gates, "rms_rel_strip,%.16e\n", rms_st);
        fprintf(gates, "slope_strip_pure,%.16e\n", slope_strip_p);
        fprintf(gates, "slope_strip_sym,%.16e\n", slope_strip_s);
        fprintf(gates, "note,C1_is_diagnostic_not_stiffness_match_claim\n");
        fclose(gates);
    }

    {
        FILE *t = fopen(OUT_DIR "/report/report.txt", "w");
        double tip_rel = (fabs(tip_pure) > 1e-18)
                             ? fabs(tip_sym - tip_pure) / fabs(tip_pure) : 0.0;
        if (t) {
            fprintf(t, "C1 package=%s tip_rel=%.4f hypothesis=%s\n",
                    pass_c1 ? "PASS" : "FAIL", tip_rel, source_guess);
            fprintf(t, "max_rel=%.4f @x=%.4f rms_far=%.4f rms_strip=%.4f\n",
                    max_rel, x_max, rms_far, rms_st);
            fprintf(t, "tip pure=%.6e sym=%.6e\n", tip_pure, tip_sym);
            fclose(t);
        }
    }

    printf("[C1] package=%s tip_rel=%.3f max_cline_rel=%.3f @x=%.3f "
           "rms_far=%.3f rms_strip=%.3f → %s\n",
           pass_c1 ? "PASS" : "FAIL",
           (fabs(tip_pure) > 1e-18) ? fabs(tip_sym - tip_pure) / fabs(tip_pure) : 0.0,
           max_rel, x_max, rms_far, rms_st, source_guess);

    free(tet_phys);
    free(g_x0); free(g_y0); free(g_z0);
    free(g_sx0); free(g_sy0); free(g_sz0);
    free(g_is_fixed);
    prototype_finalize();
    return pass_c1 ? 0 : 1;
}
