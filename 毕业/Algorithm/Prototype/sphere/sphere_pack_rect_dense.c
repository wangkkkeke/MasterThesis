/*
 * 2D rectangular O'Hern dense packing (Phase-1 BPM calibration).
 * Mirrors sphere_pack_random_dense reduced units; rectangular walls only.
 *
 * Area fraction (TRUE):
 *   φ = Σ(π R_i²) / Area
 * N0 and phi_jammed use this convention (fix: previously omitted π).
 * Growth: multiplicative s_try = s*(1+ds), matching disk L1 jam loop.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "sphere_pack_rect_dense.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define RD_MD_KN_FAC   1.0e4
#define RD_MD_DT_FAC   0.05
#define RD_MD_DAMP_FAC 1.0
#define RD_MD_OV_SOFT  1.0e-3
#define RD_MAX_CAND    40000
#define RD_MAX_DRIFT   2000
#define RD_VOID_TRIES  8
#define RD_VOID_LOCAL  64

/* Forward — defined below sphere_generate_rect_random_dense. */
int sphere_rect_fixed_radii_hard_quench(double cx, double cy, double half_w,
                                        double half_h, double rho,
                                        double thickness, int max_steps,
                                        double ov_hard_tol, double *ov_hard_out,
                                        int *n_hard_out, int *steps_used);
int sphere_rect_fixed_radii_geom_unstack(double cx, double cy, double half_w,
                                         double half_h, int max_sweeps,
                                         double ov_hard_tol, double *ov_hard_out,
                                         int *n_hard_out, int *sweeps_used);

static int rect_post_ovclean_fixed_s(double cx, double cy, double half_w,
                                     double half_h, double rho,
                                     double thickness, double tol,
                                     double *ov_out, int *nh_out)
{
    int rc_g, rc_m, nh = 0, sw_g = 0, sw_m = 0, sw_g2 = 0;
    double ov = 0.0;

    rc_g = sphere_rect_fixed_radii_geom_unstack(cx, cy, half_w, half_h, 20000,
                                                tol, &ov, &nh, &sw_g);
    if (!(rc_g == 0 && ov <= tol)) {
        rc_m = sphere_rect_fixed_radii_hard_quench(cx, cy, half_w, half_h, rho,
                                                   thickness, 50000, tol, &ov,
                                                   &nh, &sw_m);
        if (!(rc_m == 0 && ov <= tol)) {
            rc_g = sphere_rect_fixed_radii_geom_unstack(cx, cy, half_w, half_h,
                                                        20000, tol, &ov, &nh,
                                                        &sw_g2);
        }
    }
    if (ov_out) *ov_out = ov;
    if (nh_out) *nh_out = nh;
    return (ov <= tol) ? 1 : 0;
}

typedef struct {
    double x, y, r;
} RdCand;

static int rd_cand_cmp(const void *a, const void *b)
{
    const RdCand *ca = (const RdCand *)a;
    const RdCand *cb = (const RdCand *)b;
    if (ca->r < cb->r) return 1;
    if (ca->r > cb->r) return -1;
    return 0;
}

static unsigned int rd_state = 1u;

static void rd_seed(unsigned int s)
{
    rd_state = (s != 0u) ? s : 1u;
}

static double rd_u01(void)
{
    rd_state ^= (rd_state << 13);
    rd_state ^= (rd_state >> 17);
    rd_state ^= (rd_state << 5);
    return (double)(rd_state & 0x00FFFFFFu) / (double)0x01000000u;
}

typedef struct {
    int nx, ny, ncell;
    double xmin, ymin, cell;
    int *head;
    int *next;
    double *ddx, *ddy;
} RdGrid;

static void rd_grid_free(RdGrid *g)
{
    free(g->head);
    free(g->next);
    free(g->ddx);
    free(g->ddy);
    memset(g, 0, sizeof(*g));
}

static int rd_grid_ensure(RdGrid *g, double Rmax, double cx, double cy,
                          double hw, double hh)
{
    double cell = 2.2 * Rmax;
    int nx, ny, ncell;
    if (cell < 1.0e-12) cell = 1.0e-12;
    nx = (int)ceil((2.0 * hw) / cell) + 2;
    ny = (int)ceil((2.0 * hh) / cell) + 2;
    if (nx < 4) nx = 4;
    if (ny < 4) ny = 4;
    ncell = nx * ny;
    if (g->ncell == ncell && g->cell == cell && g->head) {
        g->xmin = cx - hw - cell;
        g->ymin = cy - hh - cell;
        return 0;
    }
    free(g->head);
    g->head = (int *)malloc(sizeof(int) * (size_t)ncell);
    if (!g->head) return -1;
    g->nx = nx;
    g->ny = ny;
    g->ncell = ncell;
    g->cell = cell;
    g->xmin = cx - hw - cell;
    g->ymin = cy - hh - cell;
    return 0;
}

static int rd_grid_cell(const RdGrid *g, double x, double y)
{
    int ix = (int)floor((x - g->xmin) / g->cell);
    int iy = (int)floor((y - g->ymin) / g->cell);
    if (ix < 0) ix = 0;
    if (iy < 0) iy = 0;
    if (ix >= g->nx) ix = g->nx - 1;
    if (iy >= g->ny) iy = g->ny - 1;
    return iy * g->nx + ix;
}

static void rd_grid_build(RdGrid *g, int n)
{
    int i, c;
    for (c = 0; c < g->ncell; ++c) g->head[c] = -1;
    for (i = 0; i < n; ++i) {
        c = rd_grid_cell(g, sphere_x[i], sphere_y[i]);
        g->next[i] = g->head[c];
        g->head[c] = i;
    }
}

static void rd_clamp_rect(int i, double cx, double cy, double hw, double hh)
{
    double R = sphere_radius[i];
    double xl = cx - hw + R;
    double xr = cx + hw - R;
    double yb = cy - hh + R;
    double yt = cy + hh - R;
    if (xl > xr) xl = xr = cx;
    if (yb > yt) yb = yt = cy;
    if (sphere_x[i] < xl) sphere_x[i] = xl;
    if (sphere_x[i] > xr) sphere_x[i] = xr;
    if (sphere_y[i] < yb) sphere_y[i] = yb;
    if (sphere_y[i] > yt) sphere_y[i] = yt;
}

static void rd_md_scales(double s, double Rmin, double rho, double th,
                         double *kn, double *omega, double *dt, double *damp)
{
    double Rref = s * Rmin;
    double mref = rho * M_PI * Rref * Rref * th;
    if (mref < 1.0e-30) mref = 1.0e-30;
    *kn = RD_MD_KN_FAC * mref / (Rref * Rref + 1.0e-30);
    *omega = sqrt((*kn) / mref);
    *dt = RD_MD_DT_FAC / (*omega + 1.0e-30);
    *damp = RD_MD_DAMP_FAC * (*omega);
}

static double rd_md_forces(RdGrid *g, int n, double kn, double seps,
                           double cx, double cy, double hw, double hh)
{
    double max_ov = 0.0;
    int i;
    rd_grid_build(g, n);
    for (i = 0; i < n; ++i) g->ddx[i] = g->ddy[i] = 0.0;

    for (i = 0; i < n; ++i) {
        int ci = rd_grid_cell(g, sphere_x[i], sphere_y[i]);
        int cxi = ci % g->nx;
        int cyi = ci / g->nx;
        int ox, oy;
        double Ri = sphere_radius[i] * (1.0 + seps);
        double xl = cx - hw + Ri;
        double xr = cx + hw - Ri;
        double yb = cy - hh + Ri;
        double yt = cy + hh - Ri;
        double ovw, Fn;

        for (oy = -1; oy <= 1; ++oy) {
            int yy = cyi + oy;
            if (yy < 0 || yy >= g->ny) continue;
            for (ox = -1; ox <= 1; ++ox) {
                int xx = cxi + ox;
                int j;
                if (xx < 0 || xx >= g->nx) continue;
                for (j = g->head[yy * g->nx + xx]; j >= 0; j = g->next[j]) {
                    double dx, dy, d, sumR, ov, ux, uy, F, cap;
                    if (j <= i) continue;
                    dx = sphere_x[j] - sphere_x[i];
                    dy = sphere_y[j] - sphere_y[i];
                    d = sqrt(dx * dx + dy * dy);
                    sumR = (sphere_radius[i] + sphere_radius[j]) * (1.0 + seps);
                    if (d >= sumR) continue;
                    ov = sumR - d;
                    if (ov > max_ov) max_ov = ov;
                    cap = 0.2 * sumR;
                    if (ov > cap) ov = cap;
                    if (d < 1.0e-18) {
                        ux = 1.0;
                        uy = 0.0;
                    } else {
                        ux = dx / d;
                        uy = dy / d;
                    }
                    F = kn * ov;
                    g->ddx[i] -= ux * F;
                    g->ddy[i] -= uy * F;
                    g->ddx[j] += ux * F;
                    g->ddy[j] += uy * F;
                }
            }
        }

        if (sphere_x[i] < xl) {
            ovw = xl - sphere_x[i];
            if (ovw > max_ov) max_ov = ovw;
            if (ovw > 0.2 * sphere_radius[i]) ovw = 0.2 * sphere_radius[i];
            Fn = kn * ovw;
            g->ddx[i] += Fn;
        } else if (sphere_x[i] > xr) {
            ovw = sphere_x[i] - xr;
            if (ovw > max_ov) max_ov = ovw;
            if (ovw > 0.2 * sphere_radius[i]) ovw = 0.2 * sphere_radius[i];
            Fn = kn * ovw;
            g->ddx[i] -= Fn;
        }
        if (sphere_y[i] < yb) {
            ovw = yb - sphere_y[i];
            if (ovw > max_ov) max_ov = ovw;
            if (ovw > 0.2 * sphere_radius[i]) ovw = 0.2 * sphere_radius[i];
            Fn = kn * ovw;
            g->ddy[i] += Fn;
        } else if (sphere_y[i] > yt) {
            ovw = sphere_y[i] - yt;
            if (ovw > max_ov) max_ov = ovw;
            if (ovw > 0.2 * sphere_radius[i]) ovw = 0.2 * sphere_radius[i];
            Fn = kn * ovw;
            g->ddy[i] -= Fn;
        }
    }
    return max_ov;
}

static void rd_apply_radii(int n, const double *unit, double s, double rho,
                           double th)
{
    int i;
    for (i = 0; i < n; ++i) {
        double R = s * unit[i];
        sphere_radius[i] = R;
        sphere_mass[i] = rho * M_PI * R * R * th;
    }
}

static double rd_md_quench(RdGrid *g, int n, const double *unit, double s_from,
                           double s_to, int n_steps, double seps, double rho,
                           double th, double cx, double cy, double hw,
                           double hh, double Rmin, double Rmax, int *iters)
{
    double kn, omega, dt, damp, max_ov = 1.0e300, ov_tol, s_hi;
    int n_grow, step, i;
    if (n <= 0 || n_steps <= 0) return 0.0;
    s_hi = (s_to > s_from) ? s_to : s_from;
    if (rd_grid_ensure(g, s_hi * Rmax, cx, cy, hw, hh) != 0) return 1.0e300;
    rd_md_scales(s_hi, Rmin, rho, th, &kn, &omega, &dt, &damp);
    ov_tol = RD_MD_OV_SOFT * (s_to * Rmin);
    n_grow = 0;
    if (s_to > s_from * (1.0 + 1.0e-15)) {
        n_grow = n_steps / 2;
        if (n_grow < 1) n_grow = 1;
    }
    for (i = 0; i < n; ++i) {
        sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
    }
    for (step = 0; step < n_steps; ++step) {
        double s_now = s_to;
        double damp_use = damp;
        if (step < n_grow) {
            double a = (double)(step + 1) / (double)n_grow;
            s_now = s_from + a * (s_to - s_from);
            damp_use = 0.25 * damp;
        }
        rd_apply_radii(n, unit, s_now, rho, th);
        max_ov = rd_md_forces(g, n, kn, seps, cx, cy, hw, hh);
        for (i = 0; i < n; ++i) {
            double m = sphere_mass[i];
            if (m <= 0.0) continue;
            sphere_vx[i] += (g->ddx[i] / m - damp_use * sphere_vx[i]) * dt;
            sphere_vy[i] += (g->ddy[i] / m - damp_use * sphere_vy[i]) * dt;
            sphere_x[i] += sphere_vx[i] * dt;
            sphere_y[i] += sphere_vy[i] * dt;
            rd_clamp_rect(i, cx, cy, hw, hh);
        }
        if (iters) (*iters)++;
        if (step >= n_grow && max_ov <= ov_tol) break;
    }
    rd_apply_radii(n, unit, s_to, rho, th);
    max_ov = rd_md_forces(g, n, kn, seps, cx, cy, hw, hh);
    return max_ov;
}

static int rd_harden_tol(RdGrid *g, int n, double *s, const double *unit,
                         double seps, double rho, double th, double cx, double cy,
                         double hw, double hh, double Rmin, double Rmax,
                         int *iters, double ov_tol_scale, int use_abs_tol)
{
    int k;
    double ov;
    for (k = 0; k < 40; ++k) {
        double ov_tol;
        ov = rd_md_quench(g, n, unit, *s, *s, 200, seps, rho, th, cx, cy, hw,
                          hh, Rmin, Rmax, iters);
        if (use_abs_tol)
            ov_tol = ov_tol_scale;
        else
            ov_tol = ov_tol_scale * (*s) * Rmin + 1.0e-18;
        if (ov <= ov_tol) return 1;
        *s *= 0.995;
        if (*s < 0.05) return 0;
    }
    return 0;
}

static int rd_harden(RdGrid *g, int n, double *s, const double *unit,
                     double seps, double rho, double th, double cx, double cy,
                     double hw, double hh, double Rmin, double Rmax, int *iters)
{
    return rd_harden_tol(g, n, s, unit, seps, rho, th, cx, cy, hw, hh, Rmin,
                         Rmax, iters, seps, 0);
}

static void rd_overlap_pair_stats(int n, double seps, double *ov_hard_max,
                                  double *ov_soft_max, int *n_hard_pairs)
{
    int ia, ja;
    double hmax = 0.0, smax = 0.0;
    int nh = 0;
    for (ia = 0; ia < n; ++ia) {
        for (ja = ia + 1; ja < n; ++ja) {
            double dx = sphere_x[ia] - sphere_x[ja];
            double dy = sphere_y[ia] - sphere_y[ja];
            double d = sqrt(dx * dx + dy * dy);
            double sumRh = sphere_radius[ia] + sphere_radius[ja];
            double sumRs = sumRh * (1.0 + seps);
            double oh = sumRh - d;
            double os = sumRs - d;
            if (oh > 0.0) {
                nh++;
                if (oh > hmax) hmax = oh;
            }
            if (os > smax) smax = os;
        }
    }
    if (ov_hard_max) *ov_hard_max = hmax;
    if (ov_soft_max) *ov_soft_max = smax;
    if (n_hard_pairs) *n_hard_pairs = nh;
}

static void rd_geom_snapshot(const char *path, int n, const double *unit,
                             double s)
{
    FILE *fp;
    int i;
    if (!path || path[0] == '\0') return;
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "i,x,y,z,R,unit,s_scale,tag\n");
    for (i = 0; i < n; ++i)
        fprintf(fp, "%d,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,pre_harden\n", i,
                sphere_x[i], sphere_y[i], sphere_z[i], sphere_radius[i],
                unit[i], s);
    fclose(fp);
}

/* Signed distance to nearest particle surface; negative means inside a disk. */
static double rd_nearest_surface(const RdGrid *g, double x, double y,
                                 double R_max_cur)
{
    int c = rd_grid_cell(g, x, y);
    int cx = c % g->nx;
    int cy = c / g->nx;
    double best = 1.0e300;
    int k;

    for (k = 0; k < g->nx; ++k) {
        int ix, iy;
        if (k > 0 && best <= (double)(k - 1) * g->cell - R_max_cur)
            break;
        for (iy = cy - k; iy <= cy + k; ++iy) {
            if (iy < 0 || iy >= g->ny) continue;
            for (ix = cx - k; ix <= cx + k; ++ix) {
                int j;
                if (ix < 0 || ix >= g->nx) continue;
                if (k > 0 && abs(ix - cx) != k && abs(iy - cy) != k) continue;
                for (j = g->head[iy * g->nx + ix]; j >= 0; j = g->next[j]) {
                    double dx = x - sphere_x[j];
                    double dy = y - sphere_y[j];
                    double d = sqrt(dx * dx + dy * dy) - sphere_radius[j];
                    if (d < best) best = d;
                }
            }
        }
    }
    return best;
}

static double rd_wall_clear(double x, double y, double cx, double cy,
                            double hw, double hh)
{
    double xl = x - (cx - hw);
    double xr = (cx + hw) - x;
    double yb = y - (cy - hh);
    double yt = (cy + hh) - y;
    double m = xl;
    if (xr < m) m = xr;
    if (yb < m) m = yb;
    if (yt < m) m = yt;
    return m;
}

/*
 * Rectangular void-fill (geometry densification only).
 * New radii sampled from U[R_min_cur, R_max_cur] — same polydisperse family.
 * Does not change bond/rcut semantics.
 */
static int rd_void_fill_rect(RdGrid *g, int *n, double *unit, RdCand *cand,
                             double s, double R_min_cur, double R_max_cur,
                             double seps, double cx, double cy, double hw,
                             double hh, double rho, double th, double Rmin,
                             double Rmax, int step_div, int budget, int cap,
                             int *iters)
{
    double h, r_void_max = 0.0;
    int nside_x, nside_y, ix, iy, n_cand = 0, inserted = 0, ci;

    if (budget <= 0 || *n >= cap) return 0;
    if (step_div < 1) step_div = 1;
    h = R_min_cur / (double)step_div;
    if (h < 1.0e-12) h = 1.0e-12;
    nside_x = (int)ceil((2.0 * hw) / h) + 1;
    nside_y = (int)ceil((2.0 * hh) / h) + 1;

    if (rd_grid_ensure(g, R_max_cur, cx, cy, hw, hh) != 0) return 0;
    rd_grid_build(g, *n);
    rd_apply_radii(*n, unit, s, rho, th);

    for (iy = 0; iy < nside_y; ++iy) {
        double y = cy - hh + (double)iy * h;
        for (ix = 0; ix < nside_x; ++ix) {
            double x = cx - hw + (double)ix * h;
            double d, wall, r_void;
            if (x < cx - hw || x > cx + hw || y < cy - hh || y > cy + hh)
                continue;
            d = rd_nearest_surface(g, x, y, R_max_cur);
            if (d <= 0.0) continue;
            wall = rd_wall_clear(x, y, cx, cy, hw, hh);
            r_void = (wall < d) ? wall : d;
            if (r_void > r_void_max) r_void_max = r_void;
            if (r_void < R_min_cur) continue;
            if (n_cand >= RD_MAX_CAND) continue;
            cand[n_cand].x = x;
            cand[n_cand].y = y;
            cand[n_cand].r = r_void;
            n_cand++;
        }
    }
    if (n_cand == 0) return 0;
    qsort(cand, (size_t)n_cand, sizeof(RdCand), rd_cand_cmp);

    for (ci = 0; ci < n_cand && inserted < budget; ++ci) {
        double x = cand[ci].x, y = cand[ci].y;
        double d, wall, r_void, R_new, u_new;
        int ok = 0, t;
        double u_lo = R_min_cur / s;
        double u_hi = R_max_cur / s;

        if (*n >= cap) break;
        d = rd_nearest_surface(g, x, y, R_max_cur);
        if (d <= 0.0) continue;
        wall = rd_wall_clear(x, y, cx, cy, hw, hh);
        r_void = (wall < d) ? wall : d;

        for (t = 0; t < RD_VOID_TRIES; ++t) {
            u_new = u_lo + (u_hi - u_lo) * rd_u01();
            R_new = s * u_new;
            if (r_void >= R_new * (1.0 + 2.0 * seps)) {
                ok = 1;
                break;
            }
        }
        if (!ok) continue;

        sphere_x[*n] = x;
        sphere_y[*n] = y;
        sphere_z[*n] = 0.0;
        sphere_radius[*n] = R_new;
        sphere_mass[*n] = rho * M_PI * R_new * R_new * th;
        sphere_vx[*n] = sphere_vy[*n] = sphere_vz[*n] = 0.0;
        sphere_fx[*n] = sphere_fy[*n] = sphere_fz[*n] = 0.0;
        sphere_motion_mode[*n] = MOTION_FREE;
        unit[*n] = u_new;
        (*n)++;
        sphere_num = *n;
        inserted++;
        rd_grid_build(g, *n);
        /* Short local quench to clear soft overlaps from insertion. */
        rd_md_quench(g, *n, unit, s, s, RD_VOID_LOCAL, seps, rho, th, cx, cy,
                     hw, hh, Rmin, Rmax, iters);
        rd_grid_build(g, *n);
    }
    (void)r_void_max;
    return inserted;
}

/*
 * Directed pocket merge (L1 idea, rectangular vessel).
 * Particles step toward nearest large void so small cavities coalesce;
 * subsequent void-fill / quench clears soft overlaps.
 */
static int rd_drift_rect(RdGrid *g, int n, RdCand *cand, double R_min_cur,
                         double R_max_cur, double frac, double cx, double cy,
                         double hw, double hh)
{
    double h = R_min_cur, thr = 0.5 * R_min_cur;
    double reach = 3.0 * R_max_cur, amp = frac * R_min_cur;
    int nside_x, nside_y, ix, iy, n_cand = 0, use, i, moved = 0;

    if (frac <= 0.0 || n <= 0) return 0;
    if (h < 1.0e-12) h = 1.0e-12;
    if (rd_grid_ensure(g, R_max_cur, cx, cy, hw, hh) != 0) return 0;
    rd_grid_build(g, n);
    nside_x = (int)ceil((2.0 * hw) / h) + 1;
    nside_y = (int)ceil((2.0 * hh) / h) + 1;

    for (iy = 0; iy < nside_y; ++iy) {
        double y = cy - hh + (double)iy * h;
        for (ix = 0; ix < nside_x; ++ix) {
            double x = cx - hw + (double)ix * h;
            double d, wall, r_void;
            if (x < cx - hw || x > cx + hw || y < cy - hh || y > cy + hh)
                continue;
            d = rd_nearest_surface(g, x, y, R_max_cur);
            if (d <= 0.0) continue;
            wall = rd_wall_clear(x, y, cx, cy, hw, hh);
            r_void = (wall < d) ? wall : d;
            if (r_void < thr) continue;
            if (n_cand >= RD_MAX_CAND) continue;
            cand[n_cand].x = x;
            cand[n_cand].y = y;
            cand[n_cand].r = r_void;
            n_cand++;
        }
    }
    if (n_cand == 0) return 0;
    qsort(cand, (size_t)n_cand, sizeof(RdCand), rd_cand_cmp);
    use = (n_cand < RD_MAX_DRIFT) ? n_cand : RD_MAX_DRIFT;

    for (i = 0; i < n; ++i) {
        double bx = 0.0, by = 0.0, bd = 1.0e300, step;
        int c;
        for (c = 0; c < use; ++c) {
            double dx = cand[c].x - sphere_x[i];
            double dy = cand[c].y - sphere_y[i];
            double d = sqrt(dx * dx + dy * dy);
            if (d < bd) {
                bd = d;
                bx = dx;
                by = dy;
            }
        }
        if (bd > reach || bd < 1.0e-18) continue;
        step = (amp < 0.5 * bd) ? amp : 0.5 * bd;
        sphere_x[i] += bx / bd * step;
        sphere_y[i] += by / bd * step;
        rd_clamp_rect(i, cx, cy, hw, hh);
        moved++;
    }
    return moved;
}

static int rd_void_budget(const RectDensePackConfig *cfg, int n, int cap,
                          int n_ins)
{
    int budget = cap - n;
    int left = (cfg->max_insert > 0) ? (cfg->max_insert - n_ins) : 0;
    if (cfg->lock_composition) return 0;
    if (left < budget) budget = left;
    if (budget < 0) budget = 0;
    return budget;
}

/* Place one fixed unit into a free pocket (composition-preserving). */
static int rd_place_fixed_unit(RdGrid *g, int *n, double *unit, double u_new,
                               RdCand *cand, double s, double seps, double cx,
                               double cy, double hw, double hh, double rho,
                               double th, double Rmin, double Rmax, int vdiv,
                               int cap, int *iters)
{
    double R_new = s * u_new;
    double R_min_cur = s * Rmin, R_max_cur = s * Rmax;
    double h, thr;
    int nside_x, nside_y, ix, iy, n_cand = 0, ci, j, ok;
    if (*n >= cap || R_new <= 0.0 || !cand) return 0;
    if (rd_grid_ensure(g, R_max_cur, cx, cy, hw, hh) != 0) return 0;
    rd_grid_build(g, *n);
    h = R_min_cur / ((vdiv > 0) ? (double)vdiv : 4.0);
    if (h < 1.0e-12) h = 1.0e-12;
    thr = R_new * (1.0 + 2.0 * seps);
    nside_x = (int)ceil((2.0 * hw) / h) + 1;
    nside_y = (int)ceil((2.0 * hh) / h) + 1;
    for (iy = 0; iy < nside_y; ++iy) {
        for (ix = 0; ix < nside_x; ++ix) {
            double x = cx - hw + (ix + 0.5) * h;
            double y = cy - hh + (iy + 0.5) * h;
            double d, wall, r_void;
            if (fabs(x - cx) > hw - R_new || fabs(y - cy) > hh - R_new)
                continue;
            d = rd_nearest_surface(g, x, y, R_max_cur);
            if (d <= 0.0) continue;
            wall = rd_wall_clear(x, y, cx, cy, hw, hh);
            r_void = (wall < d) ? wall : d;
            if (r_void < thr) continue;
            if (n_cand >= RD_MAX_CAND) continue;
            cand[n_cand].x = x;
            cand[n_cand].y = y;
            cand[n_cand].r = r_void;
            n_cand++;
        }
    }
    if (n_cand == 0) return 0;
    qsort(cand, (size_t)n_cand, sizeof(RdCand), rd_cand_cmp);
    for (ci = 0; ci < n_cand; ++ci) {
        double x = cand[ci].x, y = cand[ci].y;
        ok = 1;
        for (j = 0; j < *n; ++j) {
            double dx = x - sphere_x[j];
            double dy = y - sphere_y[j];
            double sum = (R_new + sphere_radius[j]) * (1.0 + seps);
            if (dx * dx + dy * dy < sum * sum) {
                ok = 0;
                break;
            }
        }
        if (!ok) continue;
        sphere_x[*n] = x;
        sphere_y[*n] = y;
        sphere_z[*n] = 0.0;
        sphere_radius[*n] = R_new;
        sphere_mass[*n] = rho * M_PI * R_new * R_new * th;
        sphere_vx[*n] = sphere_vy[*n] = sphere_vz[*n] = 0.0;
        sphere_fx[*n] = sphere_fy[*n] = sphere_fz[*n] = 0.0;
        sphere_motion_mode[*n] = MOTION_FREE;
        unit[*n] = u_new;
        (*n)++;
        sphere_num = *n;
        rd_grid_build(g, *n);
        rd_md_quench(g, *n, unit, s, s, RD_VOID_LOCAL, seps, rho, th, cx, cy,
                     hw, hh, Rmin, Rmax, iters);
        rd_grid_build(g, *n);
        return 1;
    }
    return 0;
}

static int rd_place_leftover_units(RdGrid *g, int *n, double *unit,
                                  const double *unit_all, int *used, int N0,
                                  RdCand *cand, const RectDensePackConfig *cfg,
                                  double s, double seps, double Rmin,
                                  double Rmax, int cap, int *iters)
{
    int i, vdiv = (cfg->void_step_div > 0) ? cfg->void_step_div : 4;
    int placed = 0, pass, progress;
    for (pass = 0; pass < 8; ++pass) {
        progress = 0;
        for (i = 0; i < N0; ++i) {
            if (used[i]) continue;
            if (*n >= N0 || *n >= cap) break;
            if (rd_place_fixed_unit(g, n, unit, unit_all[i], cand, s, seps,
                                    cfg->cx, cfg->cy, cfg->half_w, cfg->half_h,
                                    cfg->rho, cfg->thickness, Rmin, Rmax, vdiv,
                                    cap, iters)) {
                used[i] = 1;
                placed++;
                progress = 1;
            }
        }
        if (!progress) break;
        if (*n >= N0) break;
    }
    return placed;
}

static int rd_do_void_fill(RdGrid *g, int *n, double *unit, RdCand *cand,
                           const RectDensePackConfig *cfg, double s, double seps,
                           double Rmin, double Rmax, int cap, int *n_ins,
                           int *iters)
{
    int budget = rd_void_budget(cfg, *n, cap, *n_ins);
    int vdiv = (cfg->void_step_div > 0) ? cfg->void_step_div : 4;
    int ins;
    if (budget <= 0 || !cand) return 0;
    ins = rd_void_fill_rect(g, n, unit, cand, s, s * Rmin, s * Rmax, seps,
                            cfg->cx, cfg->cy, cfg->half_w, cfg->half_h, cfg->rho,
                            cfg->thickness, Rmin, Rmax, vdiv, budget, cap,
                            iters);
    *n_ins += ins;
    return ins;
}

static double rd_phi_all(int n, double area)
{
    int i;
    double sumR2 = 0.0;
    for (i = 0; i < n; ++i)
        sumR2 += sphere_radius[i] * sphere_radius[i];
    return (M_PI * sumR2) / area;
}

static double rd_phi_interior(int n, double cx, double cy, double hw, double hh,
                              double Rmean)
{
    double band = 2.0 * Rmean;
    double hw_i = hw - band;
    double hh_i = hh - band;
    double sumR2 = 0.0;
    int i, n_in = 0;
    if (hw_i <= 0.0 || hh_i <= 0.0 || Rmean <= 0.0) return 0.0;
    for (i = 0; i < n; ++i) {
        if (fabs(sphere_x[i] - cx) > hw_i) continue;
        if (fabs(sphere_y[i] - cy) > hh_i) continue;
        sumR2 += sphere_radius[i] * sphere_radius[i];
        n_in++;
    }
    (void)n_in;
    return (M_PI * sumR2) / (4.0 * hw_i * hh_i);
}

static void rd_audit_snap(FILE *fp, int ev, int stage, const char *phase,
                          double s, int n, double area, double cx, double cy,
                          double hw, double hh)
{
    double Rmean, phi_a, phi_i;
    if (!fp || !phase) return;
    Rmean = 0.0;
    if (n > 0) {
        int i;
        for (i = 0; i < n; ++i) Rmean += sphere_radius[i];
        Rmean /= (double)n;
    }
    phi_a = rd_phi_all(n, area);
    phi_i = rd_phi_interior(n, cx, cy, hw, hh, Rmean);
    fprintf(fp, "%d,%d,%s,%.8f,%d,%.8f,%.8f\n", ev, stage, phase, s, n, phi_a,
            phi_i);
}

static void rd_jam_traj(FILE *fp, int event, int stage, const char *phase,
                        double s, double s_try, int n, double area, double cx,
                        double cy, double hw, double hh, double ov_soft,
                        double ov_accept_tol, double ov_hard, int n_ov_hard,
                        int accepted)
{
    double Rmean = 0.0, phi_a, phi_i;
    int i;
    if (!fp || !phase) return;
    for (i = 0; i < n; ++i) Rmean += sphere_radius[i];
    if (n > 0) Rmean /= (double)n;
    phi_a = rd_phi_all(n, area);
    phi_i = rd_phi_interior(n, cx, cy, hw, hh, Rmean);
    fprintf(fp,
            "%d,%d,%s,%.10f,%.10f,%d,%.8f,%.8f,%.6e,%.6e,%.6e,%d,%d\n", event,
            stage, phase, s, s_try, n, phi_a, phi_i, ov_soft, ov_accept_tol,
            ov_hard, n_ov_hard, accepted);
}

/* alpha-network Z_all / Z_int and crude orientation anisotropy (3 bins). */
static void rd_topo_alpha(int n, double alpha, double cx, double cy, double hw,
                          double hh, double *Z_all, double *Z_int,
                          double *orient_aniso)
{
    int *deg = (int *)calloc((size_t)n, sizeof(int));
    int bins[3] = {0, 0, 0};
    int i, j, ni = 0, np = 0;
    double Rmean = 0.0, band, sa = 0.0, si = 0.0;
    double bmin, bmax;
    if (!deg) {
        *Z_all = *Z_int = 0.0;
        *orient_aniso = 0.0;
        return;
    }
    for (i = 0; i < n; ++i) Rmean += sphere_radius[i];
    if (n > 0) Rmean /= (double)n;
    band = 2.0 * Rmean;
    for (i = 0; i < n; ++i) {
        for (j = i + 1; j < n; ++j) {
            double dx = sphere_x[i] - sphere_x[j];
            double dy = sphere_y[i] - sphere_y[j];
            double d = sqrt(dx * dx + dy * dy);
            double lim = alpha * (sphere_radius[i] + sphere_radius[j]);
            double ang;
            int b;
            if (d > lim) continue;
            deg[i]++;
            deg[j]++;
            np++;
            ang = fabs(atan2(dy, dx)) * (180.0 / M_PI);
            if (ang > 90.0) ang = 180.0 - ang;
            b = (int)floor(ang / 30.0);
            if (b < 0) b = 0;
            if (b > 2) b = 2;
            bins[b]++;
        }
    }
    for (i = 0; i < n; ++i) {
        int bnd = (fabs(sphere_x[i] - cx) > hw - band) ||
                  (fabs(sphere_y[i] - cy) > hh - band);
        sa += (double)deg[i];
        if (!bnd) {
            si += (double)deg[i];
            ni++;
        }
    }
    *Z_all = (n > 0) ? sa / (double)n : 0.0;
    *Z_int = (ni > 0) ? si / (double)ni : 0.0;
    bmin = (double)bins[0];
    bmax = bmin;
    for (i = 1; i < 3; ++i) {
        if ((double)bins[i] < bmin) bmin = (double)bins[i];
        if ((double)bins[i] > bmax) bmax = (double)bins[i];
    }
    if (bmin < 1.0) bmin = 1.0;
    *orient_aniso = (np > 0) ? (bmax / bmin) : 0.0;
    free(deg);
}

static void rd_accept_metrics(FILE *fp, int idx, int stage, double s, int n,
                              double area, double cx, double cy, double hw,
                              double hh, double seps, double alpha,
                              const double *unit, double Rmin, double Rmax)
{
    double Rmean = 0.0, phi_a, phi_i, ov_h = 0.0, ov_s = 0.0;
    double Za, Zi, aniso;
    int nh = 0, i;
    double ulo = 1e300, uhi = 0.0;
    if (!fp) return;
    for (i = 0; i < n; ++i) {
        Rmean += sphere_radius[i];
        if (unit) {
            if (unit[i] < ulo) ulo = unit[i];
            if (unit[i] > uhi) uhi = unit[i];
        }
    }
    if (n > 0) Rmean /= (double)n;
    phi_a = rd_phi_all(n, area);
    phi_i = rd_phi_interior(n, cx, cy, hw, hh, Rmean);
    rd_overlap_pair_stats(n, seps, &ov_h, &ov_s, &nh);
    rd_topo_alpha(n, alpha, cx, cy, hw, hh, &Za, &Zi, &aniso);
    fprintf(fp,
            "%d,%d,%.10f,%d,%.8f,%.8f,%.6e,%d,%.6f,%.6f,%.4f,%.6e,%.6e,%d\n",
            idx, stage, s, n, phi_a, phi_i, ov_h, nh, Za, Zi, aniso, ulo, uhi,
            (ulo >= Rmin * 0.999 && uhi <= Rmax * 1.001) ? 1 : 0);
}

static void rd_on_accept_log(FILE *jacc, int *accept_idx, int stage, double s,
                             int n, double area, double cx, double cy, double hw,
                             double hh, double seps, double alpha,
                             const double *unit, double Rmin, double Rmax,
                             double phi_gate, char *cand_path, int *cand_done,
                             RectDensePackReport *rep)
{
    double phi_a;
    if (jacc) {
        rd_accept_metrics(jacc, *accept_idx, stage, s, n, area, cx, cy, hw, hh,
                          seps, alpha, unit, Rmin, Rmax);
        (*accept_idx)++;
    }
    phi_a = rd_phi_all(n, area);
    if (phi_gate > 0.0 && cand_path && cand_path[0] && cand_done &&
        !*cand_done && phi_a >= phi_gate) {
        rd_geom_snapshot(cand_path, n, unit, s);
        *cand_done = 1;
        if (rep) {
            rep->phi_cand_captured = 1;
            rep->phi_cand = phi_a;
            rep->s_cand = s;
        }
    }
}

static void rd_sort_desc(double *a, int n)
{
    int i, j;
    for (i = 0; i < n; ++i) {
        for (j = i + 1; j < n; ++j) {
            if (a[j] > a[i]) {
                double t = a[i];
                a[i] = a[j];
                a[j] = t;
            }
        }
    }
}

int sphere_generate_rect_random_dense(const RectDensePackConfig *cfg,
                                      RectDensePackReport *rep)
{
    RdGrid grid;
    RdCand *cand = NULL;
    double ER2, Rmin, Rmax, seps, s, ds, area, sumR2;
    double *unit = NULL, *sunit = NULL, *sx = NULL, *sy = NULL;
    double *unit_all = NULL;
    int *used = NULL;
    int N0, n, sn, cap, i, stage, ok, iters = 0, n_recov = 0, n_ins = 0;
    int n_drift = 0, drift_ev = 0, shake_at = 0, drift_used = 0, just_drifted = 0;
    int qsteps = 0, jam_ev = 0, accept_idx = 0, phi_cand_done = 0;
    FILE *jaud = NULL, *jtraj = NULL, *jacc = NULL;
    double alpha_z, phi_gate;
    double s_pre_harden = 0.0, phi_pre_harden = 0.0, phi_int_pre_harden = 0.0;
    int n_pre_harden = 0;

    if (!cfg || !rep) return -1;
    memset(rep, 0, sizeof(*rep));
    memset(&grid, 0, sizeof(grid));

    Rmin = cfg->R_min;
    Rmax = cfg->R_max;
    if (cfg->half_w <= 0.0 || cfg->half_h <= 0.0 || Rmin <= 0.0 ||
        Rmax < Rmin)
        return -1;
    if (cfg->rho <= 0.0 || cfg->thickness <= 0.0) return -1;
    if (cfg->phi_target <= 0.0 || cfg->phi_target >= 1.0) return -1;
    if (cfg->s_start <= 0.0 || cfg->ds_init <= 0.0 || cfg->ds_tol <= 0.0)
        return -1;
    if (cfg->max_stage <= 0 || cfg->iter_per_stage <= 0) return -1;

    area = 4.0 * cfg->half_w * cfg->half_h;
    if (Rmax - Rmin > 1.0e-18)
        ER2 = (Rmax * Rmax * Rmax - Rmin * Rmin * Rmin) /
              (3.0 * (Rmax - Rmin));
    else
        ER2 = Rmin * Rmin;

    /* True area fraction target: N0 * E[π R²] ≈ φ * Area
     * => N0 ≈ φ * Area / (π E[R²])  (was missing π → oversubscribed N0) */
    if (cfg->unit_preset && cfg->n_preset >= 2) {
        N0 = cfg->n_preset;
    } else {
        N0 = (int)floor(cfg->phi_target * area / (M_PI * ER2) + 0.5);
    }
    if (N0 < 2) return -1;
    {
        int max_ins = cfg->max_insert;
        if (cfg->lock_composition) max_ins = 0;
        cap = N0 + ((max_ins > 0) ? max_ins : 0);
    }
    if (cap > proto_cap_sphere) cap = proto_cap_sphere;
    if (N0 > cap) {
        fprintf(stderr, "[RECT_PACK] N=%d exceeds cap %d\n", N0, cap);
        return -1;
    }

    unit = (double *)malloc(sizeof(double) * (size_t)cap);
    sunit = (double *)malloc(sizeof(double) * (size_t)cap);
    sx = (double *)malloc(sizeof(double) * (size_t)cap);
    sy = (double *)malloc(sizeof(double) * (size_t)cap);
    cand = (RdCand *)malloc(sizeof(RdCand) * (size_t)RD_MAX_CAND);
    grid.next = (int *)malloc(sizeof(int) * (size_t)cap);
    grid.ddx = (double *)malloc(sizeof(double) * (size_t)cap);
    grid.ddy = (double *)malloc(sizeof(double) * (size_t)cap);
    if (!unit || !sunit || !sx || !sy || !cand || !grid.next || !grid.ddx ||
        !grid.ddy) {
        free(unit);
        free(sunit);
        free(sx);
        free(sy);
        free(cand);
        rd_grid_free(&grid);
        return -1;
    }

    if (cfg->unit_preset && cfg->n_preset >= 2) {
        unsigned int arr = cfg->arrangement_seed ? cfg->arrangement_seed
                                                 : cfg->seed;
        for (i = 0; i < N0; ++i) unit[i] = cfg->unit_preset[i];
        rd_sort_desc(unit, N0);
        rd_seed(arr);
    } else {
        rd_seed(cfg->seed);
        for (i = 0; i < N0; ++i)
            unit[i] = Rmin + (Rmax - Rmin) * rd_u01();
        rd_sort_desc(unit, N0);
    }

    if (cfg->lock_composition) {
        unit_all = (double *)malloc(sizeof(double) * (size_t)N0);
        used = (int *)calloc((size_t)N0, sizeof(int));
        if (!unit_all || !used) {
            free(unit); free(sunit); free(sx); free(sy); free(cand);
            free(unit_all); free(used);
            rd_grid_free(&grid);
            return -1;
        }
        memcpy(unit_all, unit, sizeof(double) * (size_t)N0);
    }

    seps = (cfg->sep_eps > 0.0) ? cfg->sep_eps : 1.0e-9;
    s = cfg->s_start;
    ds = cfg->ds_init;
    n = 0;
    {
        int qm = cfg->jam_quench_mult;
        if (qm < 1) qm = 1;
        qsteps = cfg->iter_per_stage * qm;
    }
    alpha_z = (cfg->jam_alpha_z > 0.0) ? cfg->jam_alpha_z : 1.05;
    phi_gate = cfg->jam_phi_cand_gate;

    if (cfg->drift_audit_path[0] != '\0') {
        jaud = fopen(cfg->drift_audit_path, "w");
        if (jaud)
            fprintf(jaud, "event,stage,phase,s,N,phi_all,phi_interior\n");
    }
    if (cfg->jam_traj_path[0] != '\0') {
        jtraj = fopen(cfg->jam_traj_path, "w");
        if (jtraj)
            fprintf(jtraj,
                    "event,stage,phase,s,s_try,N,phi_all,phi_interior,"
                    "ov_soft,ov_accept_tol,ov_hard,n_ov_hard,accepted\n");
    }
    if (cfg->jam_accept_metrics_path[0] != '\0') {
        jacc = fopen(cfg->jam_accept_metrics_path, "w");
        if (jacc)
            fprintf(jacc,
                    "accept_idx,stage,s,N,phi_all,phi_int,ov_hard,n_ov,"
                    "Z_all,Z_int,orient_aniso,unit_lo,unit_hi,R_family_ok\n");
    }

    if (cfg->lock_composition && unit_all) {
        /* Fixed composition: place ALL N0 (overlaps OK), then quench.
         * Guarantees N==N0 without random-radius void-fill. Jam loop unchanged. */
        for (i = 0; i < N0; ++i) {
            double R = s * unit_all[i];
            double xl = cfg->cx - cfg->half_w + R;
            double xr = cfg->cx + cfg->half_w - R;
            double yb = cfg->cy - cfg->half_h + R;
            double yt = cfg->cy + cfg->half_h - R;
            if (xl >= xr || yb >= yt) {
                xl = cfg->cx - 0.5 * cfg->half_w;
                xr = cfg->cx + 0.5 * cfg->half_w;
                yb = cfg->cy - 0.5 * cfg->half_h;
                yt = cfg->cy + 0.5 * cfg->half_h;
            }
            sphere_x[i] = xl + (xr - xl) * rd_u01();
            sphere_y[i] = yb + (yt - yb) * rd_u01();
            sphere_z[i] = 0.0;
            sphere_radius[i] = R;
            sphere_mass[i] = cfg->rho * M_PI * R * R * cfg->thickness;
            sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
            sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;
            sphere_motion_mode[i] = MOTION_FREE;
            unit[i] = unit_all[i];
            used[i] = 1;
        }
        n = N0;
    } else {
        for (i = 0; i < N0; ++i) {
            double u_i = unit[i];
            double R = s * u_i;
            double xl = cfg->cx - cfg->half_w + R;
            double xr = cfg->cx + cfg->half_w - R;
            double yb = cfg->cy - cfg->half_h + R;
            double yt = cfg->cy + cfg->half_h - R;
            int tries;
            if (xl >= xr || yb >= yt) continue;
            for (tries = 0; tries < 8000; ++tries) {
                double x = xl + (xr - xl) * rd_u01();
                double y = yb + (yt - yb) * rd_u01();
                int j, okp = 1;
                for (j = 0; j < n; ++j) {
                    double dx = x - sphere_x[j];
                    double dy = y - sphere_y[j];
                    double sum = (R + sphere_radius[j]) * (1.0 + seps);
                    if (dx * dx + dy * dy < sum * sum) {
                        okp = 0;
                        break;
                    }
                }
                if (!okp) continue;
                sphere_x[n] = x;
                sphere_y[n] = y;
                sphere_z[n] = 0.0;
                sphere_radius[n] = R;
                sphere_mass[n] = cfg->rho * M_PI * R * R * cfg->thickness;
                sphere_vx[n] = sphere_vy[n] = sphere_vz[n] = 0.0;
                sphere_fx[n] = sphere_fy[n] = sphere_fz[n] = 0.0;
                sphere_motion_mode[n] = MOTION_FREE;
                unit[n] = u_i;
                n++;
                break;
            }
        }
    }
    if (n < 2) {
        free(unit);
        free(sunit);
        free(sx);
        free(sy);
        free(cand);
        free(unit_all);
        free(used);
        rd_grid_free(&grid);
        return -1;
    }
    sphere_num = n;

    if (rd_grid_ensure(&grid, s * Rmax, cfg->cx, cfg->cy, cfg->half_w,
                       cfg->half_h) != 0) {
        free(unit);
        free(sunit);
        free(sx);
        free(sy);
        free(cand);
        free(unit_all);
        free(used);
        rd_grid_free(&grid);
        return -1;
    }

    /* Start: quench at s_start, then void-fill (disabled when lock_composition). */
    rd_md_quench(&grid, n, unit, s, s, qsteps, seps, cfg->rho, cfg->thickness,
                 cfg->cx, cfg->cy, cfg->half_w, cfg->half_h, Rmin, Rmax, &iters);
    if (!cfg->lock_composition) {
        rd_do_void_fill(&grid, &n, unit, cand, cfg, s, seps, Rmin, Rmax, cap,
                        &n_ins, &iters);
    } else if (n != N0) {
        fprintf(stderr,
                "[RECT_PACK] lock_composition: N=%d != N0=%d (fail)\n", n, N0);
        free(unit);
        free(sunit);
        free(sx);
        free(sy);
        free(cand);
        free(unit_all);
        free(used);
        rd_grid_free(&grid);
        return -4;
    }
    sphere_num = n;
    {
        double ov_h = 0.0, ov_s = 0.0;
        int nh = 0;
        double tol0 = RD_MD_OV_SOFT * (s * Rmin);
        rd_overlap_pair_stats(n, seps, &ov_h, &ov_s, &nh);
        rd_jam_traj(jtraj, jam_ev++, 0, "start", s, s, n, area, cfg->cx, cfg->cy,
                    cfg->half_w, cfg->half_h, ov_s, tol0, ov_h, nh, 1);
    }

    sn = n;
    for (i = 0; i < n; ++i) {
        sx[i] = sphere_x[i];
        sy[i] = sphere_y[i];
    }
    memcpy(sunit, unit, sizeof(double) * (size_t)n);

    for (stage = 0; stage < cfg->max_stage && ds >= cfg->ds_tol; ++stage) {
        double s_try = s * (1.0 + ds);
        double ov_tol = RD_MD_OV_SOFT * (s_try * Rmin);
        double ov = rd_md_quench(&grid, n, unit, s, s_try, qsteps, seps,
                                 cfg->rho, cfg->thickness, cfg->cx, cfg->cy,
                                 cfg->half_w, cfg->half_h, Rmin, Rmax, &iters);
        double ov_h = 0.0, ov_s = 0.0;
        int nh = 0;
        if (cfg->jam_accept_check_hard)
            rd_overlap_pair_stats(n, seps, &ov_h, &ov_s, &nh);
        else
            ov_s = ov;

        if (ov <= ov_tol) {
            s = s_try;
            shake_at = 0;
            drift_used = 0;
            rd_do_void_fill(&grid, &n, unit, cand, cfg, s, seps, Rmin, Rmax,
                            cap, &n_ins, &iters);
            if (cfg->jam_accept_check_hard)
                rd_overlap_pair_stats(n, seps, &ov_h, &ov_s, &nh);
            rd_jam_traj(jtraj, jam_ev++, stage, "accept", s, s_try, n, area,
                        cfg->cx, cfg->cy, cfg->half_w, cfg->half_h, ov, ov_tol,
                        ov_h, nh, 1);
            rd_on_accept_log(jacc, &accept_idx, stage, s, n, area, cfg->cx,
                             cfg->cy, cfg->half_w, cfg->half_h, seps, alpha_z,
                             unit, Rmin, Rmax, phi_gate, cfg->jam_phi_cand_path,
                             &phi_cand_done, rep);
            sn = n;
            for (i = 0; i < n; ++i) {
                sx[i] = sphere_x[i];
                sy[i] = sphere_y[i];
            }
            memcpy(sunit, unit, sizeof(double) * (size_t)n);
            continue;
        }

        rd_jam_traj(jtraj, jam_ev++, stage, "reject", s, s_try, n, area, cfg->cx,
                    cfg->cy, cfg->half_w, cfg->half_h, ov, ov_tol, ov_h, nh, 0);

        /* Failed expansion: restore last accepted state, then drift/shake. */
        n_recov++;
        n = sn;
        sphere_num = n;
        memcpy(unit, sunit, sizeof(double) * (size_t)n);
        for (i = 0; i < n; ++i) {
            sphere_x[i] = sx[i];
            sphere_y[i] = sy[i];
            sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
        }
        rd_apply_radii(n, unit, s, cfg->rho, cfg->thickness);

        if (!drift_used && cfg->drift_frac > 0.0 && cand) {
            rd_audit_snap(jaud, drift_ev, stage, "pre_drift", s, n, area,
                          cfg->cx, cfg->cy, cfg->half_w, cfg->half_h);
            if (rd_drift_rect(&grid, n, cand, s * Rmin, s * Rmax, cfg->drift_frac,
                              cfg->cx, cfg->cy, cfg->half_w, cfg->half_h) > 0)
                n_drift++;
            rd_audit_snap(jaud, drift_ev, stage, "post_drift", s, n, area,
                          cfg->cx, cfg->cy, cfg->half_w, cfg->half_h);
            drift_ev++;
            drift_used = 1;
            just_drifted = 1;
            stage--;
        } else if (cfg->shake_frac > 0.0 && shake_at < cfg->shake_per_level) {
            for (i = 0; i < n; ++i) {
                double amp = cfg->shake_frac * s * Rmin;
                sphere_x[i] += (2.0 * rd_u01() - 1.0) * amp;
                sphere_y[i] += (2.0 * rd_u01() - 1.0) * amp;
                rd_clamp_rect(i, cfg->cx, cfg->cy, cfg->half_w, cfg->half_h);
            }
            shake_at++;
            stage--;
        } else {
            ds *= 0.5;
            shake_at = 0;
            drift_used = 0;
            rd_jam_traj(jtraj, jam_ev++, stage, "ds_halve", s, s * (1.0 + ds), n,
                        area, cfg->cx, cfg->cy, cfg->half_w, cfg->half_h, 0.0,
                        RD_MD_OV_SOFT * (s * Rmin), 0.0, 0, 0);
            if (n_recov > cfg->max_recov && cfg->max_recov > 0) break;
            continue;
        }

        /* Recover quench (+ optional J3 extra rounds). */
        {
            int rr, nr = cfg->jam_requench_rounds;
            if (nr < 0) nr = 0;
            rd_md_quench(&grid, n, unit, s, s, qsteps, seps, cfg->rho,
                         cfg->thickness, cfg->cx, cfg->cy, cfg->half_w,
                         cfg->half_h, Rmin, Rmax, &iters);
            for (rr = 0; rr < nr; ++rr)
                rd_md_quench(&grid, n, unit, s, s, qsteps, seps, cfg->rho,
                             cfg->thickness, cfg->cx, cfg->cy, cfg->half_w,
                             cfg->half_h, Rmin, Rmax, &iters);
        }
        rd_do_void_fill(&grid, &n, unit, cand, cfg, s, seps, Rmin, Rmax, cap,
                        &n_ins, &iters);
        if (just_drifted)
            rd_audit_snap(jaud, drift_ev - 1, stage, "post_heal", s, n, area,
                          cfg->cx, cfg->cy, cfg->half_w, cfg->half_h);
        just_drifted = 0;

        /* J3: after rearrange+requench, immediately retry same expansion once. */
        if (cfg->jam_requench_rounds > 0) {
            double ov2, ov2_tol = RD_MD_OV_SOFT * (s_try * Rmin);
            double ov2_h = 0.0, ov2_s = 0.0;
            int nh2 = 0;
            ov2 = rd_md_quench(&grid, n, unit, s, s_try, qsteps, seps, cfg->rho,
                               cfg->thickness, cfg->cx, cfg->cy, cfg->half_w,
                               cfg->half_h, Rmin, Rmax, &iters);
            if (cfg->jam_accept_check_hard)
                rd_overlap_pair_stats(n, seps, &ov2_h, &ov2_s, &nh2);
            if (ov2 <= ov2_tol) {
                s = s_try;
                shake_at = 0;
                drift_used = 0;
                rd_do_void_fill(&grid, &n, unit, cand, cfg, s, seps, Rmin, Rmax,
                                cap, &n_ins, &iters);
                if (cfg->jam_accept_check_hard)
                    rd_overlap_pair_stats(n, seps, &ov2_h, &ov2_s, &nh2);
                rd_jam_traj(jtraj, jam_ev++, stage, "accept_after_requench", s,
                            s_try, n, area, cfg->cx, cfg->cy, cfg->half_w,
                            cfg->half_h, ov2, ov2_tol, ov2_h, nh2, 1);
                rd_on_accept_log(jacc, &accept_idx, stage, s, n, area, cfg->cx,
                                 cfg->cy, cfg->half_w, cfg->half_h, seps, alpha_z,
                                 unit, Rmin, Rmax, phi_gate,
                                 cfg->jam_phi_cand_path, &phi_cand_done, rep);
            } else {
                /* expansion still fails: restore accepted, keep rearrange only if soft ok */
                rd_jam_traj(jtraj, jam_ev++, stage, "reject_after_requench", s,
                            s_try, n, area, cfg->cx, cfg->cy, cfg->half_w,
                            cfg->half_h, ov2, ov2_tol, ov2_h, nh2, 0);
                {
                    double ov_base = rd_md_quench(
                        &grid, n, unit, s, s, qsteps, seps, cfg->rho,
                        cfg->thickness, cfg->cx, cfg->cy, cfg->half_w,
                        cfg->half_h, Rmin, Rmax, &iters);
                    double base_tol = RD_MD_OV_SOFT * (s * Rmin);
                    if (ov_base > base_tol) {
                        /* rearrange left residual stress: discard, restore */
                        n = sn;
                        sphere_num = n;
                        memcpy(unit, sunit, sizeof(double) * (size_t)n);
                        for (i = 0; i < n; ++i) {
                            sphere_x[i] = sx[i];
                            sphere_y[i] = sy[i];
                        }
                        rd_apply_radii(n, unit, s, cfg->rho, cfg->thickness);
                        rd_jam_traj(jtraj, jam_ev++, stage, "discard_rearrange",
                                    s, s, n, area, cfg->cx, cfg->cy, cfg->half_w,
                                    cfg->half_h, ov_base, base_tol, 0.0, 0, 0);
                    }
                }
            }
        }

        sn = n;
        for (i = 0; i < n; ++i) {
            sx[i] = sphere_x[i];
            sy[i] = sphere_y[i];
        }
        memcpy(sunit, unit, sizeof(double) * (size_t)n);
        if (n_recov > cfg->max_recov && cfg->max_recov > 0) break;
    }

    /* Final void-fill only (no terminal drift). */
    rd_do_void_fill(&grid, &n, unit, cand, cfg, s, seps, Rmin, Rmax, cap,
                    &n_ins, &iters);

    {
        double Rmean_ph = 0.0;
        for (i = 0; i < n; ++i) Rmean_ph += sphere_radius[i];
        if (n > 0) Rmean_ph /= (double)n;
        s_pre_harden = s;
        n_pre_harden = n;
        phi_pre_harden = rd_phi_all(n, area);
        phi_int_pre_harden = rd_phi_interior(n, cfg->cx, cfg->cy, cfg->half_w,
                                             cfg->half_h, Rmean_ph);
        rd_audit_snap(jaud, -1, stage, "pre_harden", s, n, area, cfg->cx,
                      cfg->cy, cfg->half_w, cfg->half_h);
        {
            double ov_h = 0.0, ov_s = 0.0;
            int nh = 0;
            rd_overlap_pair_stats(n, seps, &ov_h, &ov_s, &nh);
            rd_jam_traj(jtraj, jam_ev++, stage, "jam_exit", s, s, n, area,
                        cfg->cx, cfg->cy, cfg->half_w, cfg->half_h, ov_s,
                        RD_MD_OV_SOFT * (s * Rmin), ov_h, nh, 1);
        }
    }

    {
        double ov_h_pre = 0.0, ov_s_pre = 0.0;
        int nh_pre = 0;
        rd_overlap_pair_stats(n, seps, &ov_h_pre, &ov_s_pre, &nh_pre);
        rep->overlap_hard_pre = ov_h_pre;
        rep->overlap_soft_pre = ov_s_pre;
        rep->n_overlap_hard_pre = nh_pre;
        rd_geom_snapshot(cfg->geom_snapshot_path, n, unit, s);
    }

    rep->harden_policy_used = cfg->harden_policy;
    rep->harden_skipped = 0;
    if (cfg->harden_policy == RECT_HARDEN_SKIP) {
        ok = 1;
        rep->harden_skipped = 1;
    } else if (cfg->harden_policy == RECT_HARDEN_JAM_TOL) {
        ok = rd_harden_tol(&grid, n, &s, unit, seps, cfg->rho, cfg->thickness,
                           cfg->cx, cfg->cy, cfg->half_w, cfg->half_h, Rmin,
                           Rmax, &iters, RD_MD_OV_SOFT, 0);
    } else {
        ok = rd_harden(&grid, n, &s, unit, seps, cfg->rho, cfg->thickness,
                       cfg->cx, cfg->cy, cfg->half_w, cfg->half_h, Rmin, Rmax,
                       &iters);
    }
    rd_apply_radii(n, unit, s, cfg->rho, cfg->thickness);
    sphere_num = n;
    rd_audit_snap(jaud, -1, stage, "post_harden", s, n, area, cfg->cx, cfg->cy,
                  cfg->half_w, cfg->half_h);
    if (jaud) fclose(jaud);
    if (jtraj) fclose(jtraj);
    if (jacc) fclose(jacc);

    rep->post_ovclean_applied = 0;
    rep->post_ovclean_clean = 0;
    rep->overlap_max_post_ovclean = 0.0;
    if (cfg->post_ovclean_enable) {
        double ov_tol = (cfg->post_ovclean_tol > 0.0) ? cfg->post_ovclean_tol
                                                      : 1.0e-10;
        double ov_po = 0.0;
        int nh_po = 0;
        rep->post_ovclean_applied = 1;
        rep->post_ovclean_clean =
            rect_post_ovclean_fixed_s(cfg->cx, cfg->cy, cfg->half_w, cfg->half_h,
                                      cfg->rho, cfg->thickness, ov_tol, &ov_po,
                                      &nh_po);
        rep->overlap_max_post_ovclean = ov_po;
    }

    sumR2 = 0.0;
    {
        double Rmin_a = 1e300, Rmax_a = 0.0, Rsum = 0.0, ming = 1e300;
        double ov_max = 0.0, ov_sum = 0.0, ov_soft_max = 0.0;
        int ia, ja, n_ov = 0;
        for (ia = 0; ia < n; ++ia) {
            double R = sphere_radius[ia];
            sumR2 += R * R;
            Rsum += R;
            if (R < Rmin_a) Rmin_a = R;
            if (R > Rmax_a) Rmax_a = R;
        }
        rd_overlap_pair_stats(n, seps, &ov_max, &ov_soft_max, &n_ov);
        if (rep->post_ovclean_applied)
            ov_max = rep->overlap_max_post_ovclean;
        for (ia = 0; ia < n; ++ia) {
            for (ja = ia + 1; ja < n; ++ja) {
                double dx = sphere_x[ia] - sphere_x[ja];
                double dy = sphere_y[ia] - sphere_y[ja];
                double d = sqrt(dx * dx + dy * dy);
                double sumR = sphere_radius[ia] + sphere_radius[ja];
                double g = d / sumR - 1.0;
                double ov = sumR - d;
                if (g < ming) ming = g;
                if (ov > 0.0) ov_sum += ov;
            }
        }
        rep->n_spheres = n;
        rep->iters_used = iters;
        rep->stages_used = stage;
        rep->recov_used = n_recov;
        rep->n_inserted = n_ins;
        rep->n_drift = n_drift;
        rep->converged = ok ? 1 : 0;
        rep->s_final = s;
        rep->s_pre_harden = s_pre_harden;
        rep->n_pre_harden = n_pre_harden;
        rep->phi_pre_harden = phi_pre_harden;
        rep->phi_interior_pre_harden = phi_int_pre_harden;
        rep->phi_jammed = (M_PI * sumR2) / area;
        rep->phi_achieved = rep->phi_jammed;
        rep->R_min_actual = Rmin_a;
        rep->R_max_actual = Rmax_a;
        rep->R_mean = Rsum / (double)n;
        rep->phi_interior =
            rd_phi_interior(n, cfg->cx, cfg->cy, cfg->half_w, cfg->half_h,
                            rep->R_mean);
        rep->min_gap_rel = (n >= 2) ? ming : 0.0;
        rep->area = area;
        rep->overlap_max = ov_max;
        rep->overlap_sum = ov_sum;
        rep->n_overlap_pairs = n_ov;
        rep->overlap_soft_max = ov_soft_max;
        rd_topo_alpha(n, alpha_z, cfg->cx, cfg->cy, cfg->half_w, cfg->half_h,
                      &rep->Z_all_exit, &rep->Z_int_exit,
                      &rep->orient_aniso_exit);
    }

    free(unit);
    free(sunit);
    free(sx);
    free(sy);
    free(cand);
    free(unit_all);
    free(used);
    rd_grid_free(&grid);
    printf("[RECT_PACK] n=%d (+ins %d drift_calls %d) s=%.4f phi=%.4f "
           "phi_int=%.4f Rmean=%.4e ov_max=%.3e n_ov=%d conv=%d"
           "%s%s\n",
           n, n_ins, n_drift, s, rep->phi_jammed, rep->phi_interior,
           rep->R_mean, rep->overlap_max, rep->n_overlap_pairs, rep->converged,
           rep->post_ovclean_applied ? " ovclean=" : "",
           rep->post_ovclean_applied
               ? (rep->post_ovclean_clean ? "CLEAN" : "PARTIAL")
               : "");
    return 0;
}

/* Fixed-radii hard quench: positions only; radii never rewritten. */
int sphere_rect_fixed_radii_hard_quench(double cx, double cy, double half_w,
                                        double half_h, double rho,
                                        double thickness, int max_steps,
                                        double ov_hard_tol, double *ov_hard_out,
                                        int *n_hard_out, int *steps_used)
{
    RdGrid grid;
    double Rmin, Rmax, kn, omega, dt, damp, ov_h = 0.0, ov_s = 0.0;
    int i, step, n, nh = 0, ok = 0;
    memset(&grid, 0, sizeof(grid));
    n = sphere_num;
    if (steps_used) *steps_used = 0;
    if (n <= 0 || max_steps <= 0) {
        if (ov_hard_out) *ov_hard_out = 0.0;
        if (n_hard_out) *n_hard_out = 0;
        return 1;
    }
    Rmin = Rmax = sphere_radius[0];
    for (i = 1; i < n; ++i) {
        if (sphere_radius[i] < Rmin) Rmin = sphere_radius[i];
        if (sphere_radius[i] > Rmax) Rmax = sphere_radius[i];
    }
    if (Rmin <= 0.0) return -1;
    /* next/ddx/ddy are particle arrays (not allocated by rd_grid_ensure). */
    grid.next = (int *)malloc(sizeof(int) * (size_t)n);
    grid.ddx = (double *)malloc(sizeof(double) * (size_t)n);
    grid.ddy = (double *)malloc(sizeof(double) * (size_t)n);
    if (!grid.next || !grid.ddx || !grid.ddy) {
        rd_grid_free(&grid);
        return -2;
    }
    if (rd_grid_ensure(&grid, Rmax, cx, cy, half_w, half_h) != 0) {
        rd_grid_free(&grid);
        return -2;
    }
    /* Masses from current radii; force uses seps=0 (true hard disk). */
    for (i = 0; i < n; ++i) {
        double R = sphere_radius[i];
        sphere_mass[i] = rho * M_PI * R * R * thickness;
        sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
    }
    rd_md_scales(1.0, Rmin, rho, thickness, &kn, &omega, &dt, &damp);
    kn *= 4.0; /* slightly stiffer for residual micro-overlaps */
    dt *= 0.5; /* keep CFL consistent with kn*4 */
    for (step = 0; step < max_steps; ++step) {
        double max_ov = rd_md_forces(&grid, n, kn, 0.0, cx, cy, half_w, half_h);
        for (i = 0; i < n; ++i) {
            double m = sphere_mass[i];
            if (m <= 0.0) continue;
            sphere_vx[i] += (grid.ddx[i] / m - damp * sphere_vx[i]) * dt;
            sphere_vy[i] += (grid.ddy[i] / m - damp * sphere_vy[i]) * dt;
            sphere_x[i] += sphere_vx[i] * dt;
            sphere_y[i] += sphere_vy[i] * dt;
            rd_clamp_rect(i, cx, cy, half_w, half_h);
        }
        if (steps_used) *steps_used = step + 1;
        /* Pair census every 50 steps (O(N^2)); force max_ov includes walls. */
        if (((step + 1) % 50) == 0 || max_ov <= ov_hard_tol) {
            rd_overlap_pair_stats(n, 0.0, &ov_h, &ov_s, &nh);
            if (ov_h <= ov_hard_tol) {
                ok = 1;
                break;
            }
        }
    }
    rd_overlap_pair_stats(n, 0.0, &ov_h, &ov_s, &nh);
    if (ov_hard_out) *ov_hard_out = ov_h;
    if (n_hard_out) *n_hard_out = nh;
    rd_grid_free(&grid);
    return ok ? 0 : 1;
}

int sphere_rect_fixed_radii_geom_unstack(double cx, double cy, double half_w,
                                         double half_h, int max_sweeps,
                                         double ov_hard_tol, double *ov_hard_out,
                                         int *n_hard_out, int *sweeps_used)
{
    int n = sphere_num, sw, ia, ja, nh = 0, ok = 0;
    double ov_h = 0.0, ov_s = 0.0, prev = 1.0e300;
    int stall = 0;
    if (sweeps_used) *sweeps_used = 0;
    if (n <= 0 || max_sweeps <= 0) {
        if (ov_hard_out) *ov_hard_out = 0.0;
        if (n_hard_out) *n_hard_out = 0;
        return 1;
    }
    for (sw = 0; sw < max_sweeps; ++sw) {
        for (ia = 0; ia < n; ++ia) {
            for (ja = ia + 1; ja < n; ++ja) {
                double dx = sphere_x[ja] - sphere_x[ia];
                double dy = sphere_y[ja] - sphere_y[ia];
                double d2 = dx * dx + dy * dy;
                double sumR = sphere_radius[ia] + sphere_radius[ja];
                double d, ov, ux, uy, push;
                if (d2 >= sumR * sumR) continue;
                d = sqrt(d2);
                ov = sumR - d;
                if (ov <= 0.0) continue;
                if (d < 1.0e-18) {
                    ux = 1.0;
                    uy = 0.0;
                } else {
                    ux = dx / d;
                    uy = dy / d;
                }
                /* slight overshoot to beat FP residuals */
                push = 0.5 * ov * 1.05;
                sphere_x[ia] -= ux * push;
                sphere_y[ia] -= uy * push;
                sphere_x[ja] += ux * push;
                sphere_y[ja] += uy * push;
            }
        }
        for (ia = 0; ia < n; ++ia) rd_clamp_rect(ia, cx, cy, half_w, half_h);
        rd_overlap_pair_stats(n, 0.0, &ov_h, &ov_s, &nh);
        if (sweeps_used) *sweeps_used = sw + 1;
        if (ov_h <= ov_hard_tol) {
            ok = 1;
            break;
        }
        if (ov_h >= prev * (1.0 - 1.0e-6)) {
            if (++stall >= 40) break;
        } else {
            stall = 0;
        }
        prev = ov_h;
    }
    rd_overlap_pair_stats(n, 0.0, &ov_h, &ov_s, &nh);
    /* Count only pairs exceeding the explicit tol (ignore FP fluff). */
    nh = 0;
    for (ia = 0; ia < n; ++ia) {
        for (ja = ia + 1; ja < n; ++ja) {
            double dx = sphere_x[ia] - sphere_x[ja];
            double dy = sphere_y[ia] - sphere_y[ja];
            double d = sqrt(dx * dx + dy * dy);
            double oh = (sphere_radius[ia] + sphere_radius[ja]) - d;
            if (oh > ov_hard_tol) nh++;
        }
    }
    if (ov_hard_out) *ov_hard_out = ov_h;
    if (n_hard_out) *n_hard_out = nh;
    return (ov_h <= ov_hard_tol) ? 0 : 1;
}
