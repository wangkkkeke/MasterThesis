/*
 * BR3-C — Load Equivalence Audit (OBSERVE ONLY)
 *
 * Question: Do Coupling and Pure FEM receive the same kind of boundary loading?
 * Focus: geometry coverage, uy(x), reaction(x)/q(x), w_eff — NOT total P equality.
 *
 * Phase CPL: Coupling SYNC (IDs 1,3) — same setup as BR3-B Phase B
 * Phase PURE: Pure FEM Dirichlet top (IDs 1,2,3) — same as BR3-B.1 Case B
 *
 * Result/BR3_C/
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifndef NAN
#define NAN (0.0 / 0.0)
#endif

#include "proto_api.h"
#include "fem_setup.h"
#include "mesh_import.h"
#include "contact_wall.h"
#include "dem_boundary_completion.h"
#include "coupling_step.h"

#define RD          0.050
#define SPACING     0.005
#define BAND_HALF   0.0125
#define SPH_BUFFER  (2.0 * SPACING)
#define SPH_X_HALF  (BAND_HALF + SPH_BUFFER)
#define THETA_C_DEG 25.0

#define DT           1.0e-8
#define MAX_STEPS    600000
#define T_RAMP       4.0e-3
#define PRINT_EVERY  50000
#define DISP_MAX     (-1.0e-5)

static const int FEM_IDS_PURE[3] = {1, 2, 3};
static const int FEM_IDS_CPL[2]  = {1, 3};

static double *g_x0, *g_y0, *g_z0;
static double *g_sx0, *g_sy0, *g_sz0;
static int *g_tet_phys;
static WallContact *g_top, *g_bot;

/* ---- sample buffers (accumulate both phases) ---- */
typedef struct {
    const char *model;
    double x, uy;
} DispSamp;

typedef struct {
    const char *model;
    const char *kind;
    double x, y, Fy;
} TractSamp;

typedef struct {
    const char *model;
    double x, y;
} GeomSamp;

static DispSamp *g_disp = NULL;
static int g_disp_n = 0, g_disp_cap = 0;
static TractSamp *g_tract = NULL;
static int g_tract_n = 0, g_tract_cap = 0;
static GeomSamp *g_geom = NULL;
static int g_geom_n = 0, g_geom_cap = 0;

/* Phase summary for reports */
typedef struct {
    int n_contacts;
    int n_top_nodes;
    double xmin, xmax;
    double w_eff;
    double P_total;
    double uy_min, uy_max, uy_mean;
    int n_uy;
} PhaseSum;

static PhaseSum g_sum_cpl, g_sum_pure;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\BR3_C mkdir Result\\BR3_C");
    system("if not exist Result\\BR3_C\\curve mkdir Result\\BR3_C\\curve");
    system("if not exist Result\\BR3_C\\geometry mkdir Result\\BR3_C\\geometry");
    system("if not exist Result\\BR3_C\\compare mkdir Result\\BR3_C\\compare");
    system("if not exist Result\\BR3_C\\log mkdir Result\\BR3_C\\log");
#else
    system("mkdir -p Result/BR3_C/curve Result/BR3_C/geometry Result/BR3_C/compare Result/BR3_C/log");
#endif
}

static void clear_node_force(void)
{
    int i;
    for (i = 0; i < node_num; ++i) node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
}

static int uf_find(int *parent, int i)
{
    while (parent[i] != i) { parent[i] = parent[parent[i]]; i = parent[i]; }
    return i;
}

static void uf_union(int *parent, int *size, int a, int b)
{
    int ra = uf_find(parent, a), rb = uf_find(parent, b);
    if (ra == rb) return;
    if (size[ra] < size[rb]) { int t = ra; ra = rb; rb = t; }
    parent[rb] = ra;
    size[ra] += size[rb];
}

static int gen_strip_spheres(double Rd, double R, double sp, double mass)
{
    int N = (int)(Rd / sp);
    int Nx = (int)(SPH_X_HALF / sp) + 1;
    int dimx = 2 * Nx + 1, dimy = 2 * N + 1;
    int total = dimx * dimy;
    double margin2 = (Rd - R) * (Rd - R);
    int *included, *parent, *csize;
    int ix, iy, idx, count = 0;
    int best_root = -1, best_size = 0;

    included = (int *)calloc((size_t)total, sizeof(int));
    parent = (int *)malloc(sizeof(int) * (size_t)total);
    csize = (int *)malloc(sizeof(int) * (size_t)total);
    if (!included || !parent || !csize) {
        free(included); free(parent); free(csize);
        return -1;
    }
    for (ix = 0; ix < dimx; ++ix) {
        double x = (double)(ix - Nx) * sp;
        for (iy = 0; iy < dimy; ++iy) {
            double y = (double)(iy - N) * sp;
            idx = ix * dimy + iy;
            included[idx] = (fabs(x) <= SPH_X_HALF + 1.0e-9 && x * x + y * y <= margin2) ? 1 : 0;
            parent[idx] = idx;
            csize[idx] = 1;
        }
    }
    for (ix = 0; ix < dimx; ++ix) {
        for (iy = 0; iy < dimy; ++iy) {
            idx = ix * dimy + iy;
            if (!included[idx]) continue;
            if (ix + 1 < dimx) {
                int idx2 = (ix + 1) * dimy + iy;
                if (included[idx2]) uf_union(parent, csize, idx, idx2);
            }
            if (iy + 1 < dimy) {
                int idx2 = ix * dimy + (iy + 1);
                if (included[idx2]) uf_union(parent, csize, idx, idx2);
            }
        }
    }
    for (idx = 0; idx < total; ++idx) {
        int r;
        if (!included[idx]) continue;
        r = uf_find(parent, idx);
        if (csize[r] > best_size) { best_size = csize[r]; best_root = r; }
    }
    for (ix = 0; ix < dimx; ++ix) {
        for (iy = 0; iy < dimy; ++iy) {
            idx = ix * dimy + iy;
            if (!included[idx] || uf_find(parent, idx) != best_root) continue;
            if (count >= proto_cap_sphere) {
                sphere_num = count;
                free(included); free(parent); free(csize);
                return -1;
            }
            sphere_x[count] = (double)(ix - Nx) * sp;
            sphere_y[count] = (double)(iy - N) * sp;
            sphere_z[count] = 0.0;
            sphere_vx[count] = sphere_vy[count] = sphere_vz[count] = 0.0;
            sphere_fx[count] = sphere_fy[count] = sphere_fz[count] = 0.0;
            sphere_radius[count] = R;
            sphere_mass[count] = mass;
            sphere_motion_mode[count] = MOTION_UNSET;
            sphere_hostTet[count] = HOST_INVALID;
            count++;
        }
    }
    sphere_num = count;
    free(included); free(parent); free(csize);
    return 0;
}

static void set_bond_kn_all(double kn)
{
    int b;
    for (b = 0; b < bond_num; ++b) { bond_kn[b] = kn; bond_ks[b] = 0.0; }
}

static void damp_free_spheres(double alpha)
{
    int s;
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        sphere_fx[s] -= alpha * sphere_mass[s] * sphere_vx[s];
        sphere_fy[s] -= alpha * sphere_mass[s] * sphere_vy[s];
        sphere_fz[s] -= alpha * sphere_mass[s] * sphere_vz[s];
    }
}

static double disc_profile(double x, double z, void *ctx)
{
    double sign = *(double *)ctx;
    double val = RD * RD - x * x;
    (void)z;
    if (val < 0.0) val = 0.0;
    return sign * sqrt(val);
}

static void run_sync_step(double dem_damp)
{
    wall_contact_advance(g_top, proto_time);
    wall_contact_advance(g_bot, proto_time);
    sphere_clear_force();
    proxy_update();
    bond_compute_force();
    damp_free_spheres(dem_damp);
    wall_contact_apply_to_dem(g_top);
    wall_contact_apply_to_dem(g_bot);
    clear_node_force();
    force_mapping_proxy_to_tet();
    wall_contact_apply_to_fem(g_top);
    wall_contact_apply_to_fem(g_bot);
    fem_step();
    dem_step();
}

static void free_ref_geo(void)
{
    free(g_tet_phys); g_tet_phys = NULL;
    free(g_x0); g_x0 = NULL;
    free(g_y0); g_y0 = NULL;
    free(g_z0); g_z0 = NULL;
    free(g_sx0); g_sx0 = NULL;
    free(g_sy0); g_sy0 = NULL;
    free(g_sz0); g_sz0 = NULL;
}

static int alloc_ref_geo(void)
{
    int i;
    g_x0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    if (!g_x0 || !g_y0 || !g_z0) return -1;
    for (i = 0; i < node_num; ++i) {
        g_x0[i] = node_x[i]; g_y0[i] = node_y[i]; g_z0[i] = node_z[i];
    }
    return 0;
}

static int alloc_sphere_ref(void)
{
    int i;
    g_sx0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_sy0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_sz0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!g_sx0 || !g_sy0 || !g_sz0) return -1;
    for (i = 0; i < sphere_num; ++i) {
        g_sx0[i] = sphere_x[i];
        g_sy0[i] = sphere_y[i];
        g_sz0[i] = sphere_z[i];
    }
    return 0;
}

static void setup_walls(WallContact *top, WallContact *bottom,
                        double kn_wall, double x_half,
                        const double *sign_pos, const double *sign_neg)
{
    memset(top, 0, sizeof(*top));
    top->id = "Top"; top->normal_sign = -1;
    top->profile = disc_profile; top->profile_ctx = (void *)sign_pos;
    top->kn = kn_wall; top->disp_max = DISP_MAX; top->t_ramp = T_RAMP;
    top->x_lo = -x_half; top->x_hi = x_half;

    memset(bottom, 0, sizeof(*bottom));
    bottom->id = "Bottom"; bottom->normal_sign = 1;
    bottom->profile = disc_profile; bottom->profile_ctx = (void *)sign_neg;
    bottom->kn = kn_wall; bottom->disp_max = 0.0; bottom->t_ramp = T_RAMP;
    bottom->x_lo = -x_half; bottom->x_hi = x_half;

    wall_contact_reset(top);
    wall_contact_reset(bottom);
}

static double seat_wall_to_fem(WallContact *w)
{
    int i, found = 0;
    double seat = (w->normal_sign < 0) ? -1.0e300 : 1.0e300;
    for (i = 0; i < node_num; ++i) {
        double x = node_x[i], y = node_y[i], z = node_z[i];
        double wall0, cand;
        if (x < w->x_lo || x > w->x_hi) continue;
        wall0 = (w->profile ? w->profile(x, z, w->profile_ctx) : 0.0) + w->y_ref;
        cand = y - wall0;
        if (w->normal_sign < 0) {
            if (cand > seat) { seat = cand; found = 1; }
        } else {
            if (cand < seat) { seat = cand; found = 1; }
        }
    }
    if (!found) return 0.0;
    w->y_ref += seat;
    if (w->normal_sign < 0)
        w->y_ref -= 1.0e-6;
    else
        w->y_ref += 1.0e-6;
    return seat;
}

static double seat_wall_to_dem(WallContact *w)
{
    int i, found = 0;
    double seat = (w->normal_sign < 0) ? -1.0e300 : 1.0e300;
    for (i = 0; i < sphere_num; ++i) {
        double x, y, z, R, wall0, surf, cand;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        x = sphere_x[i]; y = sphere_y[i]; z = sphere_z[i]; R = sphere_radius[i];
        if (x < w->x_lo || x > w->x_hi) continue;
        wall0 = (w->profile ? w->profile(x, z, w->profile_ctx) : 0.0) + w->y_ref;
        surf = (w->normal_sign < 0) ? (y + R) : (y - R);
        cand = surf - wall0;
        if (w->normal_sign < 0) {
            if (cand > seat) { seat = cand; found = 1; }
        } else {
            if (cand < seat) { seat = cand; found = 1; }
        }
    }
    if (!found) return 0.0;
    w->y_ref += seat;
    if (w->normal_sign < 0)
        w->y_ref -= 1.0e-6;
    else
        w->y_ref += 1.0e-6;
    return seat;
}

static int push_disp(const char *model, double x, double uy)
{
    if (g_disp_n >= g_disp_cap) {
        int nc = g_disp_cap ? g_disp_cap * 2 : 4096;
        DispSamp *p = (DispSamp *)realloc(g_disp, sizeof(DispSamp) * (size_t)nc);
        if (!p) return -1;
        g_disp = p;
        g_disp_cap = nc;
    }
    g_disp[g_disp_n].model = model;
    g_disp[g_disp_n].x = x;
    g_disp[g_disp_n].uy = uy;
    g_disp_n++;
    return 0;
}

static int push_tract(const char *model, const char *kind,
                      double x, double y, double Fy)
{
    if (g_tract_n >= g_tract_cap) {
        int nc = g_tract_cap ? g_tract_cap * 2 : 4096;
        TractSamp *p = (TractSamp *)realloc(g_tract, sizeof(TractSamp) * (size_t)nc);
        if (!p) return -1;
        g_tract = p;
        g_tract_cap = nc;
    }
    g_tract[g_tract_n].model = model;
    g_tract[g_tract_n].kind = kind;
    g_tract[g_tract_n].x = x;
    g_tract[g_tract_n].y = y;
    g_tract[g_tract_n].Fy = Fy;
    g_tract_n++;
    return 0;
}

static int push_geom(const char *model, double x, double y)
{
    if (g_geom_n >= g_geom_cap) {
        int nc = g_geom_cap ? g_geom_cap * 2 : 4096;
        GeomSamp *p = (GeomSamp *)realloc(g_geom, sizeof(GeomSamp) * (size_t)nc);
        if (!p) return -1;
        g_geom = p;
        g_geom_cap = nc;
    }
    g_geom[g_geom_n].model = model;
    g_geom[g_geom_n].x = x;
    g_geom[g_geom_n].y = y;
    g_geom_n++;
    return 0;
}

/* Recompute top-wall contacts like contact_wall.c (do NOT mutate node_fy). */
static void collect_top_contacts_cpl(const WallContact *w, const char *model,
                                     PhaseSum *sum)
{
    int i;
    double wall_y, pen, F;

    sum->n_contacts = 0;
    sum->xmin = 1.0e300;
    sum->xmax = -1.0e300;
    sum->P_total = 0.0;

    for (i = 0; i < node_num; ++i) {
        double x = node_x[i], y = node_y[i], z = node_z[i];
        if (x < w->x_lo || x > w->x_hi) continue;
        wall_y = (w->profile ? w->profile(x, z, w->profile_ctx) : 0.0)
               + w->y_ref + w->cur_offset;
        pen = y - wall_y; /* top: normal_sign < 0 */
        if (pen <= -w->gap_tol) continue;
        F = -w->kn * (pen + w->gap_tol);
        push_tract(model, "FEM_node", x, y, F);
        push_geom(model, x, y);
        sum->n_contacts++;
        sum->P_total += fabs(F);
        if (x < sum->xmin) sum->xmin = x;
        if (x > sum->xmax) sum->xmax = x;
    }
    for (i = 0; i < sphere_num; ++i) {
        double x, y, z, R;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        x = sphere_x[i]; y = sphere_y[i]; z = sphere_z[i]; R = sphere_radius[i];
        if (x < w->x_lo || x > w->x_hi) continue;
        wall_y = (w->profile ? w->profile(x, z, w->profile_ctx) : 0.0)
               + w->y_ref + w->cur_offset;
        pen = (y + R) - wall_y;
        if (pen <= -w->gap_tol) continue;
        F = -w->kn * (pen + w->gap_tol);
        push_tract(model, "DEM_sphere", x, y + R, F);
        push_geom(model, x, y + R);
        sum->n_contacts++;
        sum->P_total += fabs(F);
        if (x < sum->xmin) sum->xmin = x;
        if (x > sum->xmax) sum->xmax = x;
    }
}

static int mark_top_patch(char *is_top, double x_half, const double *sign_pos)
{
    int i, n = 0;
    for (i = 0; i < node_num; ++i) {
        double y0 = g_y0[i];
        double prof = disc_profile(g_x0[i], g_z0[i], (void *)sign_pos);
        is_top[i] = 0;
        if (fabs(g_x0[i]) > x_half) continue;
        if (y0 <= 0.0) continue;
        if ((prof - y0) >= 1.5 * SPACING) continue;
        is_top[i] = 1;
        n++;
    }
    return n;
}

static double ramp_uy(double t)
{
    double r = (t < T_RAMP) ? (t / T_RAMP) : 1.0;
    return DISP_MAX * r;
}

static void collect_uy_top_fem(const char *model, double x_half,
                               const double *sign_pos, PhaseSum *sum)
{
    int i;
    double uy_sum = 0.0;
    sum->n_uy = 0;
    sum->uy_min = 1.0e300;
    sum->uy_max = -1.0e300;
    sum->n_top_nodes = 0;
    for (i = 0; i < node_num; ++i) {
        double y0 = g_y0[i];
        double prof = disc_profile(g_x0[i], g_z0[i], (void *)sign_pos);
        double uy;
        if (fabs(g_x0[i]) > x_half) continue;
        if (y0 <= 0.0) continue;
        if ((prof - y0) >= 1.5 * SPACING) continue;
        sum->n_top_nodes++;
        uy = node_y[i] - g_y0[i];
        push_disp(model, g_x0[i], uy);
        if (uy < sum->uy_min) sum->uy_min = uy;
        if (uy > sum->uy_max) sum->uy_max = uy;
        uy_sum += uy;
        sum->n_uy++;
    }
    sum->uy_mean = sum->n_uy ? uy_sum / (double)sum->n_uy : 0.0;
}

static void collect_uy_dem_contacted(const WallContact *w, const char *model,
                                     PhaseSum *sum)
{
    int i;
    double uy_sum = 0.0;
    int n_add = 0;
    if (!g_sy0) return;
    for (i = 0; i < sphere_num; ++i) {
        double x, y, z, R, wall_y, pen, uy;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        x = sphere_x[i]; y = sphere_y[i]; z = sphere_z[i]; R = sphere_radius[i];
        if (x < w->x_lo || x > w->x_hi) continue;
        wall_y = (w->profile ? w->profile(x, z, w->profile_ctx) : 0.0)
               + w->y_ref + w->cur_offset;
        pen = (y + R) - wall_y;
        if (pen <= -w->gap_tol) continue;
        uy = sphere_y[i] - g_sy0[i];
        push_disp(model, sphere_x[i], uy);
        if (uy < sum->uy_min) sum->uy_min = uy;
        if (uy > sum->uy_max) sum->uy_max = uy;
        uy_sum += uy;
        n_add++;
    }
    if (n_add > 0) {
        double prev = sum->uy_mean * (double)sum->n_uy;
        sum->n_uy += n_add;
        sum->uy_mean = (prev + uy_sum) / (double)sum->n_uy;
    }
}

/* w_eff: sort by x; find x at cum=0.025P and cum=0.975P */
static double compute_w_eff(TractSamp *arr, int n, double P_total)
{
    int i;
    double cum = 0.0, x_lo = 0.0, x_hi = 0.0;
    int got_lo = 0, got_hi = 0;
    double thr_lo, thr_hi;

    if (n < 1 || P_total < 1.0e-30) return 0.0;
    thr_lo = 0.025 * P_total;
    thr_hi = 0.975 * P_total;

    /* insertion sort by x (n is small) */
    for (i = 1; i < n; ++i) {
        TractSamp key = arr[i];
        int j = i - 1;
        while (j >= 0 && arr[j].x > key.x) {
            arr[j + 1] = arr[j];
            j--;
        }
        arr[j + 1] = key;
    }
    for (i = 0; i < n; ++i) {
        cum += fabs(arr[i].Fy);
        if (!got_lo && cum >= thr_lo) {
            x_lo = arr[i].x;
            got_lo = 1;
        }
        if (!got_hi && cum >= thr_hi) {
            x_hi = arr[i].x;
            got_hi = 1;
        }
    }
    if (!got_lo) x_lo = arr[0].x;
    if (!got_hi) x_hi = arr[n - 1].x;
    return x_hi - x_lo;
}

static int cmp_disp(const void *a, const void *b)
{
    const DispSamp *pa = (const DispSamp *)a;
    const DispSamp *pb = (const DispSamp *)b;
    int c = strcmp(pa->model, pb->model);
    if (c != 0) return c;
    if (pa->x < pb->x) return -1;
    if (pa->x > pb->x) return 1;
    return 0;
}

static int cmp_tract(const void *a, const void *b)
{
    const TractSamp *pa = (const TractSamp *)a;
    const TractSamp *pb = (const TractSamp *)b;
    int c = strcmp(pa->model, pb->model);
    if (c != 0) return c;
    if (pa->x < pb->x) return -1;
    if (pa->x > pb->x) return 1;
    return 0;
}

static void write_csvs(void)
{
    FILE *fp;
    int i;

    if (g_disp_n > 1)
        qsort(g_disp, (size_t)g_disp_n, sizeof(DispSamp), cmp_disp);
    if (g_tract_n > 1)
        qsort(g_tract, (size_t)g_tract_n, sizeof(TractSamp), cmp_tract);

    fp = fopen("Result/BR3_C/curve/displacement_profile.csv", "w");
    if (fp) {
        fprintf(fp, "model,x,uy\n");
        for (i = 0; i < g_disp_n; ++i)
            fprintf(fp, "%s,%.8e,%.8e\n",
                    g_disp[i].model, g_disp[i].x, g_disp[i].uy);
        fclose(fp);
    }

    fp = fopen("Result/BR3_C/curve/traction_profile.csv", "w");
    if (fp) {
        fprintf(fp, "model,x,Fy,kind\n");
        for (i = 0; i < g_tract_n; ++i)
            fprintf(fp, "%s,%.8e,%.8e,%s\n",
                    g_tract[i].model, g_tract[i].x, g_tract[i].Fy,
                    g_tract[i].kind);
        fclose(fp);
    }

    /* reaction_profile = traction + cumulative |Fy| within each model */
    fp = fopen("Result/BR3_C/curve/reaction_profile.csv", "w");
    if (fp) {
        const char *cur = NULL;
        double cum = 0.0, Pmod = 0.0;
        fprintf(fp, "model,x,Fy,kind,cum_absFy,frac_cum\n");
        for (i = 0; i < g_tract_n; ++i) {
            if (!cur || strcmp(cur, g_tract[i].model) != 0) {
                int j;
                cur = g_tract[i].model;
                cum = 0.0;
                Pmod = 0.0;
                for (j = i; j < g_tract_n && strcmp(g_tract[j].model, cur) == 0; ++j)
                    Pmod += fabs(g_tract[j].Fy);
            }
            cum += fabs(g_tract[i].Fy);
            fprintf(fp, "%s,%.8e,%.8e,%s,%.8e,%.8e\n",
                    g_tract[i].model, g_tract[i].x, g_tract[i].Fy,
                    g_tract[i].kind, cum,
                    (Pmod > 1.0e-30) ? cum / Pmod : 0.0);
        }
        fclose(fp);
    }
}

static void write_contact_arc_vtk(void)
{
    FILE *fp;
    int i;
    fp = fopen("Result/BR3_C/geometry/contact_arc.vtk", "w");
    if (!fp) return;
    fprintf(fp, "# vtk DataFile Version 3.0\nBR3-C contact arc\nASCII\n");
    fprintf(fp, "DATASET POLYDATA\nPOINTS %d double\n", g_geom_n);
    for (i = 0; i < g_geom_n; ++i)
        fprintf(fp, "%.8e %.8e 0.0\n", g_geom[i].x, g_geom[i].y);
    fprintf(fp, "VERTICES %d %d\n", g_geom_n, g_geom_n * 2);
    for (i = 0; i < g_geom_n; ++i)
        fprintf(fp, "1 %d\n", i);
    fprintf(fp, "POINT_DATA %d\n", g_geom_n);
    fprintf(fp, "SCALARS model_id int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < g_geom_n; ++i) {
        int id = (strcmp(g_geom[i].model, "coupling") == 0) ? 0 : 1;
        fprintf(fp, "%d\n", id);
    }
    fprintf(fp, "SCALARS x double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < g_geom_n; ++i)
        fprintf(fp, "%.8e\n", g_geom[i].x);
    fclose(fp);
}

static double uy_rms_diff_optional(void)
{
    /* Optional: resample FEM top-patch uy of both models onto common x grid.
     * Use nearest-neighbor on sorted lists. Returns RMS or NAN if sparse. */
    DispSamp *cpl = NULL, *pur = NULL;
    int nc = 0, np = 0, i, j, ngrid = 41;
    double x_half, dx, rms = 0.0;
    int ncmp = 0;

    for (i = 0; i < g_disp_n; ++i) {
        if (strcmp(g_disp[i].model, "coupling") == 0) nc++;
        else if (strcmp(g_disp[i].model, "pure_dirichlet") == 0) np++;
    }
    if (nc < 2 || np < 2) return NAN;
    cpl = (DispSamp *)malloc(sizeof(DispSamp) * (size_t)nc);
    pur = (DispSamp *)malloc(sizeof(DispSamp) * (size_t)np);
    if (!cpl || !pur) { free(cpl); free(pur); return NAN; }
    nc = np = 0;
    for (i = 0; i < g_disp_n; ++i) {
        if (strcmp(g_disp[i].model, "coupling") == 0) cpl[nc++] = g_disp[i];
        else if (strcmp(g_disp[i].model, "pure_dirichlet") == 0) pur[np++] = g_disp[i];
    }
    /* keep only FEM-like samples near top: both phases push FEM top-patch;
       coupling also pushes DEM — use all for nearest match */
    x_half = RD * sin(THETA_C_DEG * M_PI / 180.0);
    dx = (2.0 * x_half) / (double)(ngrid - 1);
    for (i = 0; i < ngrid; ++i) {
        double x = -x_half + dx * (double)i;
        double uc = 0.0, up = 0.0, best_c = 1.0e300, best_p = 1.0e300;
        for (j = 0; j < nc; ++j) {
            double d = fabs(cpl[j].x - x);
            if (d < best_c) { best_c = d; uc = cpl[j].uy; }
        }
        for (j = 0; j < np; ++j) {
            double d = fabs(pur[j].x - x);
            if (d < best_p) { best_p = d; up = pur[j].uy; }
        }
        if (best_c < 2.0 * SPACING && best_p < 2.0 * SPACING) {
            double d = uc - up;
            rms += d * d;
            ncmp++;
        }
    }
    free(cpl); free(pur);
    if (ncmp < 2) return NAN;
    return sqrt(rms / (double)ncmp);
}

static void write_reports(void)
{
    FILE *fp;
    double rms;
    const char *klass;
    double uy_span_cpl, uy_span_pure, mean_abs_pure;
    int uy_similar;

    rms = uy_rms_diff_optional();
    uy_span_cpl = g_sum_cpl.uy_max - g_sum_cpl.uy_min;
    uy_span_pure = g_sum_pure.uy_max - g_sum_pure.uy_min;
    mean_abs_pure = fabs(g_sum_pure.uy_mean);

    /* Qualitative: Pure Dirichlet has nearly flat uy=DISP_MAX on patch;
       Coupling penalty contacts have spatially varying uy. Expect Case2. */
    uy_similar = 0;
    if (g_sum_cpl.n_uy > 0 && g_sum_pure.n_uy > 0) {
        double rel_mean = fabs(g_sum_cpl.uy_mean - g_sum_pure.uy_mean)
                        / (mean_abs_pure > 1.0e-30 ? mean_abs_pure : 1.0);
        double span_ratio = (uy_span_pure > 1.0e-30)
                          ? (uy_span_cpl / uy_span_pure) : 1.0e300;
        /* similar if means close AND coupling span not much larger than pure */
        if (rel_mean < 0.25 && span_ratio < 5.0)
            uy_similar = 1;
        if (!isnan(rms) && fabs(g_sum_pure.uy_mean) > 1.0e-30
            && rms / fabs(g_sum_pure.uy_mean) < 0.15)
            uy_similar = 1;
        if (uy_span_cpl > 0.3 * fabs(DISP_MAX) && uy_span_pure < 0.05 * fabs(DISP_MAX))
            uy_similar = 0; /* clearly different shape */
    }
    klass = uy_similar
          ? "Case1: uy similar but reaction(x) different"
          : "Case2: uy(x) clearly different (loading not equivalent)";

    fp = fopen("Result/BR3_C/compare/load_equivalence.txt", "w");
    if (fp) {
        fprintf(fp, "BR3-C Load Equivalence\n");
        fprintf(fp, "======================\n\n");
        fprintf(fp, "Goal: same kind of boundary loading? (geometry / uy / reaction / w_eff)\n");
        fprintf(fp, "NOT focused on total P equality.\n\n");
        fprintf(fp, "Coupling (penalty wall contacts):\n");
        fprintf(fp, "  n_contacts = %d\n", g_sum_cpl.n_contacts);
        fprintf(fp, "  n_top_nodes (FEM profile) = %d\n", g_sum_cpl.n_top_nodes);
        fprintf(fp, "  contact arc [xmin,xmax] = [%.6e, %.6e]\n",
                g_sum_cpl.xmin, g_sum_cpl.xmax);
        fprintf(fp, "  P_total(sum|Fy|) = %.6e\n", g_sum_cpl.P_total);
        fprintf(fp, "  w_eff_cpl = %.6e\n", g_sum_cpl.w_eff);
        fprintf(fp, "  uy: n=%d min=%.6e max=%.6e mean=%.6e\n\n",
                g_sum_cpl.n_uy, g_sum_cpl.uy_min, g_sum_cpl.uy_max, g_sum_cpl.uy_mean);
        fprintf(fp, "Pure Dirichlet:\n");
        fprintf(fp, "  n_contacts (top patch reactions) = %d\n", g_sum_pure.n_contacts);
        fprintf(fp, "  n_top_nodes = %d\n", g_sum_pure.n_top_nodes);
        fprintf(fp, "  patch arc [xmin,xmax] = [%.6e, %.6e]\n",
                g_sum_pure.xmin, g_sum_pure.xmax);
        fprintf(fp, "  P_total(sum|Fy|) = %.6e\n", g_sum_pure.P_total);
        fprintf(fp, "  w_eff_pure = %.6e\n", g_sum_pure.w_eff);
        fprintf(fp, "  uy: n=%d min=%.6e max=%.6e mean=%.6e\n\n",
                g_sum_pure.n_uy, g_sum_pure.uy_min, g_sum_pure.uy_max, g_sum_pure.uy_mean);
        fprintf(fp, "w_eff_cpl / w_eff_pure = %.4f\n",
                (fabs(g_sum_pure.w_eff) > 1.0e-30)
                    ? g_sum_cpl.w_eff / g_sum_pure.w_eff : 0.0);
        fprintf(fp, "uy RMS(diff) on common x-grid (optional) = %.6e\n", rms);
        fprintf(fp, "uy shape qualitative: %s\n\n",
                uy_similar ? "similar" : "different");
        fprintf(fp, "Classification: %s\n\n", klass);
        fprintf(fp, "Do NOT claim Brazilian stress field correct.\n");
        fprintf(fp, "Frozen params: SYNC, kn, kt=0, packing, dt, mesh, wall angle,\n");
        fprintf(fp, "  E=60e9, nu=0.2, DT=1e-8, MAX_STEPS=600000, T_RAMP=4e-3,\n");
        fprintf(fp, "  DISP_MAX=-1e-5, seat+engage 1e-6, gap_tol=0.\n");
        fclose(fp);
    }

    fp = fopen("Result/BR3_C/compare/report.txt", "w");
    if (fp) {
        fprintf(fp, "BR3-C Load Equivalence Audit (OBSERVE ONLY)\n");
        fprintf(fp, "==========================================\n\n");
        fprintf(fp, "Question: Do Coupling and Pure FEM receive the same kind of\n");
        fprintf(fp, "boundary loading? (geometry coverage, uy(x), reaction(x), w_eff)\n\n");
        fprintf(fp, "Phase CPL — Coupling SYNC (IDs 1,3)\n");
        fprintf(fp, "  n_contacts=%d  n_top_nodes=%d\n",
                g_sum_cpl.n_contacts, g_sum_cpl.n_top_nodes);
        fprintf(fp, "  contact arc [%.6e, %.6e]\n", g_sum_cpl.xmin, g_sum_cpl.xmax);
        fprintf(fp, "  w_eff_cpl=%.6e  P=%.6e\n", g_sum_cpl.w_eff, g_sum_cpl.P_total);
        fprintf(fp, "  uy min/max/mean = %.6e / %.6e / %.6e\n\n",
                g_sum_cpl.uy_min, g_sum_cpl.uy_max, g_sum_cpl.uy_mean);
        fprintf(fp, "Phase PURE — Pure FEM Dirichlet (IDs 1,2,3)\n");
        fprintf(fp, "  n_contacts=%d  n_top_nodes=%d\n",
                g_sum_pure.n_contacts, g_sum_pure.n_top_nodes);
        fprintf(fp, "  patch arc [%.6e, %.6e]\n", g_sum_pure.xmin, g_sum_pure.xmax);
        fprintf(fp, "  w_eff_pure=%.6e  P=%.6e\n", g_sum_pure.w_eff, g_sum_pure.P_total);
        fprintf(fp, "  uy min/max/mean = %.6e / %.6e / %.6e\n\n",
                g_sum_pure.uy_min, g_sum_pure.uy_max, g_sum_pure.uy_mean);
        fprintf(fp, "Compare:\n");
        fprintf(fp, "  w_eff_cpl vs w_eff_pure: %.6e vs %.6e\n",
                g_sum_cpl.w_eff, g_sum_pure.w_eff);
        fprintf(fp, "  uy RMS(diff) optional = %.6e\n", rms);
        fprintf(fp, "  Classification: %s\n\n", klass);
        fprintf(fp, "Do NOT claim Brazilian correct.\n");
        fprintf(fp, "Frozen: SYNC / kn / kt=0 / packing / dt / mesh / wall angle.\n");
        fprintf(fp, "Outputs: Result/BR3_C/\n");
        fclose(fp);
    }
}

static int run_phase_cpl(double x_half, const double *sign_pos, const double *sign_neg,
                         double kn_wall, double kn_bond, double E, double nu,
                         double rho, double mass, double fem_damp, double dem_damp,
                         double R)
{
    WallContact top, bottom;
    int i, step;
    double seat_td, seat_bd;
    int tract0;

    printf("[BR3-C] Phase CPL: Coupling SYNC (IDs 1,3)\n");
    memset(&g_sum_cpl, 0, sizeof(g_sum_cpl));
    g_sum_cpl.xmin = 1.0e300;
    g_sum_cpl.xmax = -1.0e300;
    g_sum_cpl.uy_min = 1.0e300;
    g_sum_cpl.uy_max = -1.0e300;

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0) return 1;
    g_tet_phys = (int *)malloc(sizeof(int) * 32768);
    if (!g_tet_phys) { prototype_finalize(); return 1; }
    if (mesh_import_gmsh("gmsh/brazilian/disk_br1.msh", FEM_IDS_CPL, 2, g_tet_phys) != 0) {
        prototype_finalize(); return 1;
    }
    if (alloc_ref_geo() != 0) { free_ref_geo(); prototype_finalize(); return 1; }

    proto_sphere_radius = R;
    proto_pack_spacing = SPACING;
    proto_bond_rcut = SPACING * 1.42;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * R;
    proto_sphere_mass = mass;

    if (gen_strip_spheres(RD, R, SPACING, mass) != 0) {
        free_ref_geo(); prototype_finalize(); return 1;
    }
    {
        int nt = 0, nb = 0;
        const double skip = 1.0e-6 * R;
        if (dem_boundary_complete(disc_profile, (void *)sign_pos, -1, -x_half, x_half,
                0.5 * SPACING, R, mass, skip, &nt) != 0
            || dem_boundary_complete(disc_profile, (void *)sign_neg, +1, -x_half, x_half,
                0.5 * SPACING, R, mass, skip, &nb) != 0) {
            free_ref_geo(); prototype_finalize(); return 1;
        }
    }
    if (sphere_find_host_tet() != 0) { free_ref_geo(); prototype_finalize(); return 1; }
    sphere_classify();
    if (alloc_sphere_ref() != 0) { free_ref_geo(); prototype_finalize(); return 1; }

    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) {
        free_ref_geo(); prototype_finalize(); return 1;
    }
    set_bond_kn_all(kn_bond);

    setup_walls(&top, &bottom, kn_wall, x_half, sign_pos, sign_neg);
    seat_td = seat_wall_to_dem(&top);
    seat_bd = seat_wall_to_dem(&bottom);
    printf("[BR3-C][CPL] wall seat DEM: top=%.3e bot=%.3e\n", seat_td, seat_bd);
    top.gap_tol = bottom.gap_tol = 0.0;
    wall_contact_advance(&top, 0.0);
    wall_contact_advance(&bottom, 0.0);
    wall_contact_apply_to_fem(&top);
    wall_contact_apply_to_dem(&top);
    wall_contact_apply_to_fem(&bottom);
    wall_contact_apply_to_dem(&bottom);
    clear_node_force();
    for (i = 0; i < sphere_num; ++i) sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;
    printf("[BR3-C][CPL] contacts after seat: top_fem=%d top_dem=%d\n",
           top.contacts_fem, top.contacts_dem);

    fem_set_material(E, nu, rho);
    fem_set_damping(fem_damp);
    if (fem_setup_from_current_mesh() != 0) {
        free_ref_geo(); prototype_finalize(); return 1;
    }
    proto_dt = DT;
    proto_time = 0.0;
    coupling_set_time_mode(COUPLING_TIME_SYNC);
    g_top = &top;
    g_bot = &bottom;

    for (step = 0; step <= MAX_STEPS; ++step) {
        run_sync_step(dem_damp);
        if (step % PRINT_EVERY == 0)
            printf("[BR3-C][CPL] step=%d t=%.3e P=%.3e (fem=%.3e dem=%.3e)\n",
                   step, proto_time,
                   top.reaction_fem + top.reaction_dem,
                   top.reaction_fem, top.reaction_dem);
        proto_time += proto_dt;
    }

    /* Plateau dump BEFORE finalize */
    tract0 = g_tract_n;
    collect_top_contacts_cpl(&top, "coupling", &g_sum_cpl);
    collect_uy_top_fem("coupling", x_half, sign_pos, &g_sum_cpl);
    collect_uy_dem_contacted(&top, "coupling", &g_sum_cpl);
    {
        TractSamp *slice;
        int n = g_tract_n - tract0;
        slice = (TractSamp *)malloc(sizeof(TractSamp) * (size_t)(n > 0 ? n : 1));
        if (slice && n > 0) {
            int k;
            for (k = 0; k < n; ++k) slice[k] = g_tract[tract0 + k];
            g_sum_cpl.w_eff = compute_w_eff(slice, n, g_sum_cpl.P_total);
        }
        free(slice);
    }
    printf("[BR3-C][CPL] plateau: n_c=%d arc=[%.3e,%.3e] w_eff=%.3e P=%.3e\n",
           g_sum_cpl.n_contacts, g_sum_cpl.xmin, g_sum_cpl.xmax,
           g_sum_cpl.w_eff, g_sum_cpl.P_total);

    free_ref_geo();
    prototype_finalize();
    return 0;
}

static int run_phase_pure(double x_half, const double *sign_pos, const double *sign_neg,
                          double kn_wall, double E, double nu, double rho, double fem_damp)
{
    WallContact top_unused, bottom;
    char *is_top;
    int step, n_top, i;
    double seat_b, uy;

    printf("[BR3-C] Phase PURE: Pure FEM Dirichlet (IDs 1,2,3)\n");
    memset(&g_sum_pure, 0, sizeof(g_sum_pure));
    g_sum_pure.xmin = 1.0e300;
    g_sum_pure.xmax = -1.0e300;
    g_sum_pure.uy_min = 1.0e300;
    g_sum_pure.uy_max = -1.0e300;

    if (prototype_initialize(16384, 32768, 0, 0) != 0) return 1;
    g_tet_phys = (int *)malloc(sizeof(int) * 32768);
    if (!g_tet_phys) { prototype_finalize(); return 1; }
    if (mesh_import_gmsh("gmsh/brazilian/disk_br1.msh", FEM_IDS_PURE, 3, g_tet_phys) != 0) {
        prototype_finalize(); return 1;
    }
    sphere_num = 0;
    bond_num = 0;
    if (alloc_ref_geo() != 0) { free_ref_geo(); prototype_finalize(); return 1; }

    is_top = (char *)calloc((size_t)node_num, sizeof(char));
    if (!is_top) { free_ref_geo(); prototype_finalize(); return 1; }
    n_top = mark_top_patch(is_top, x_half, sign_pos);
    g_sum_pure.n_top_nodes = n_top;
    printf("[BR3-C][PURE] top patch nodes=%d\n", n_top);

    setup_walls(&top_unused, &bottom, kn_wall, x_half, sign_pos, sign_neg);
    (void)top_unused;
    seat_b = seat_wall_to_fem(&bottom);
    printf("[BR3-C][PURE] wall seat FEM: bottom=%.3e (top=Dirichlet)\n", seat_b);
    bottom.gap_tol = 0.0;
    wall_contact_advance(&bottom, 0.0);
    wall_contact_apply_to_fem(&bottom);
    clear_node_force();

    fem_set_material(E, nu, rho);
    fem_set_damping(fem_damp);
    if (fem_setup_from_current_mesh() != 0) {
        free(is_top); free_ref_geo(); prototype_finalize(); return 1;
    }
    proto_dt = DT;
    proto_time = 0.0;
    g_bot = &bottom;

    for (step = 0; step <= MAX_STEPS; ++step) {
        double P = 0.0;
        uy = ramp_uy(proto_time);
        fem_clear_bc();
        for (i = 0; i < node_num; ++i) {
            if (!is_top[i]) continue;
            fem_set_ref_position(i, g_x0[i], g_y0[i] + uy, g_z0[i]);
            fem_fix_node(i);
        }
        clear_node_force();
        wall_contact_advance(&bottom, proto_time);
        wall_contact_apply_to_fem(&bottom);
        fem_step();
        for (i = 0; i < node_num; ++i)
            if (is_top[i]) P += fabs(node_fy[i]);
        if (step % PRINT_EVERY == 0)
            printf("[BR3-C][PURE] step=%d t=%.3e uy=%.3e P=%.3e\n",
                   step, proto_time, uy, P);
        proto_time += proto_dt;
    }

    /* Plateau dump */
    {
        double uy_sum = 0.0;
        TractSamp *slice;
        int nsl = 0;
        g_sum_pure.n_contacts = 0;
        g_sum_pure.P_total = 0.0;
        for (i = 0; i < node_num; ++i) {
            double Fy;
            if (!is_top[i]) continue;
            Fy = node_fy[i];
            push_tract("pure_dirichlet", "DIRICHLET", g_x0[i], g_y0[i], Fy);
            push_geom("pure_dirichlet", g_x0[i], g_y0[i]);
            push_disp("pure_dirichlet", g_x0[i], node_y[i] - g_y0[i]);
            g_sum_pure.n_contacts++;
            g_sum_pure.P_total += fabs(Fy);
            if (g_x0[i] < g_sum_pure.xmin) g_sum_pure.xmin = g_x0[i];
            if (g_x0[i] > g_sum_pure.xmax) g_sum_pure.xmax = g_x0[i];
            {
                double u = node_y[i] - g_y0[i];
                if (u < g_sum_pure.uy_min) g_sum_pure.uy_min = u;
                if (u > g_sum_pure.uy_max) g_sum_pure.uy_max = u;
                uy_sum += u;
                g_sum_pure.n_uy++;
            }
        }
        g_sum_pure.uy_mean = g_sum_pure.n_uy
                           ? uy_sum / (double)g_sum_pure.n_uy : 0.0;
        nsl = g_sum_pure.n_contacts;
        slice = (TractSamp *)malloc(sizeof(TractSamp) * (size_t)(nsl > 0 ? nsl : 1));
        if (slice && nsl > 0) {
            int k = 0;
            for (i = 0; i < g_tract_n; ++i) {
                if (strcmp(g_tract[i].model, "pure_dirichlet") != 0) continue;
                slice[k++] = g_tract[i];
            }
            g_sum_pure.w_eff = compute_w_eff(slice, k, g_sum_pure.P_total);
        }
        free(slice);
    }
    printf("[BR3-C][PURE] plateau: n_c=%d arc=[%.3e,%.3e] w_eff=%.3e P=%.3e\n",
           g_sum_pure.n_contacts, g_sum_pure.xmin, g_sum_pure.xmax,
           g_sum_pure.w_eff, g_sum_pure.P_total);

    free(is_top);
    free_ref_geo();
    prototype_finalize();
    return 0;
}

int main(void)
{
    const double R = 0.5 * SPACING;
    const double rho = 2000.0;
    const double mass = rho * SPACING * SPACING * SPACING;
    const double E = 60.0e9, nu = 0.20;
    const double fem_damp = 200.0, dem_damp = 150.0;
    const double kn_bond = E * SPACING, kn_wall = E * SPACING;
    const double sign_pos = 1.0, sign_neg = -1.0;
    const double x_half = RD * sin(THETA_C_DEG * M_PI / 180.0);

    printf("[BR3-C] Load Equivalence Audit (OBSERVE ONLY)\n");
    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();

    if (run_phase_cpl(x_half, &sign_pos, &sign_neg, kn_wall, kn_bond,
                      E, nu, rho, mass, fem_damp, dem_damp, R) != 0) {
        fprintf(stderr, "[BR3-C] Phase CPL failed\n");
        return 1;
    }
    if (run_phase_pure(x_half, &sign_pos, &sign_neg, kn_wall,
                       E, nu, rho, fem_damp) != 0) {
        fprintf(stderr, "[BR3-C] Phase PURE failed\n");
        return 1;
    }

    write_csvs();
    write_contact_arc_vtk();
    write_reports();

    printf("[BR3-C] done. w_eff_cpl=%.3e w_eff_pure=%.3e -> Result/BR3_C/\n",
           g_sum_cpl.w_eff, g_sum_pure.w_eff);

    free(g_disp); free(g_tract); free(g_geom);
    return 0;
}
