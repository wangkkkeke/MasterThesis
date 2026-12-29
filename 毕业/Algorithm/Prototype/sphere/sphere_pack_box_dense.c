/*
 * 3D box random dense packing for BPM_PACKED (旁路).
 * Grow/push monodisperse spheres; cell-list neighbor for O(N) push.
 * Always fills BoxDensePackReport.phi_solid / porosity.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "sphere_pack_box_dense.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static unsigned g_bd_rng;

static void bd_seed(unsigned s)
{
    g_bd_rng = (s == 0u) ? 1u : s;
}

static double bd_u01(void)
{
    g_bd_rng = g_bd_rng * 1664525u + 1013904223u;
    return (double)((g_bd_rng >> 8) & 0x00ffffffu) / 16777216.0;
}

static void bd_write_particle(int i, double x, double y, double z,
                              double R, double mass)
{
    sphere_x[i] = x;
    sphere_y[i] = y;
    sphere_z[i] = z;
    sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
    sphere_ax[i] = sphere_ay[i] = sphere_az[i] = 0.0;
    sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;
    sphere_radius[i] = R;
    sphere_mass[i] = mass;
    sphere_motion_mode[i] = MOTION_FREE;
    sphere_region[i] = REGION_DEM;
    sphere_hostTet[i] = HOST_INVALID;
    sphere_N1[i] = sphere_N2[i] = 0.0;
    sphere_N3[i] = sphere_N4[i] = 0.0;
}

static void bd_clamp(int i, double xmin, double xmax, double ymin, double ymax,
                     double zmin, double zmax)
{
    if (sphere_x[i] < xmin) sphere_x[i] = xmin;
    if (sphere_x[i] > xmax) sphere_x[i] = xmax;
    if (sphere_y[i] < ymin) sphere_y[i] = ymin;
    if (sphere_y[i] > ymax) sphere_y[i] = ymax;
    if (sphere_z[i] < zmin) sphere_z[i] = zmin;
    if (sphere_z[i] > zmax) sphere_z[i] = zmax;
}

typedef struct {
    int nx, ny, nz, ncell;
    double xmin, ymin, zmin, inv;
    int *head;
    int *next;
} BdGrid;

static void bd_grid_free(BdGrid *g)
{
    free(g->head);
    free(g->next);
    g->head = g->next = 0;
}

static int bd_grid_build(BdGrid *g, int n, double Rcur, double sep_eps,
                         double xmin, double xmax, double ymin, double ymax,
                         double zmin, double zmax)
{
    double cell = (1.0 + sep_eps) * 2.0 * Rcur;
    double Lx, Ly, Lz;
    int i;
    if (cell < 1e-18) cell = 1e-18;
    Lx = xmax - xmin;
    Ly = ymax - ymin;
    Lz = zmax - zmin;
    g->nx = (int)floor(Lx / cell) + 1;
    g->ny = (int)floor(Ly / cell) + 1;
    g->nz = (int)floor(Lz / cell) + 1;
    if (g->nx < 1) g->nx = 1;
    if (g->ny < 1) g->ny = 1;
    if (g->nz < 1) g->nz = 1;
    g->ncell = g->nx * g->ny * g->nz;
    g->xmin = xmin;
    g->ymin = ymin;
    g->zmin = zmin;
    g->inv = 1.0 / cell;
    g->head = (int *)malloc(sizeof(int) * (size_t)g->ncell);
    g->next = (int *)malloc(sizeof(int) * (size_t)n);
    if (!g->head || !g->next) {
        bd_grid_free(g);
        return -1;
    }
    for (i = 0; i < g->ncell; ++i) g->head[i] = -1;
    for (i = 0; i < n; ++i) {
        int ix = (int)floor((sphere_x[i] - xmin) * g->inv);
        int iy = (int)floor((sphere_y[i] - ymin) * g->inv);
        int iz = (int)floor((sphere_z[i] - zmin) * g->inv);
        int c;
        if (ix < 0) ix = 0;
        if (iy < 0) iy = 0;
        if (iz < 0) iz = 0;
        if (ix >= g->nx) ix = g->nx - 1;
        if (iy >= g->ny) iy = g->ny - 1;
        if (iz >= g->nz) iz = g->nz - 1;
        c = ix + g->nx * (iy + g->ny * iz);
        g->next[i] = g->head[c];
        g->head[c] = i;
    }
    return 0;
}

static int bd_count_overlap(int n, double Rcur, double sep_eps,
                            double xmin, double xmax, double ymin, double ymax,
                            double zmin, double zmax)
{
    BdGrid g;
    int i, nov = 0;
    double lim = (1.0 + sep_eps) * 2.0 * Rcur;
    double lim2 = lim * lim * (1.0 - 2.0e-12);
    memset(&g, 0, sizeof(g));
    if (bd_grid_build(&g, n, Rcur, sep_eps, xmin, xmax, ymin, ymax,
                      zmin, zmax) != 0)
        return -1;
    for (i = 0; i < n; ++i) {
        int ix = (int)floor((sphere_x[i] - xmin) * g.inv);
        int iy = (int)floor((sphere_y[i] - ymin) * g.inv);
        int iz = (int)floor((sphere_z[i] - zmin) * g.inv);
        int dx, dy, dz;
        if (ix < 0) ix = 0;
        if (iy < 0) iy = 0;
        if (iz < 0) iz = 0;
        if (ix >= g.nx) ix = g.nx - 1;
        if (iy >= g.ny) iy = g.ny - 1;
        if (iz >= g.nz) iz = g.nz - 1;
        for (dx = -1; dx <= 1; ++dx)
            for (dy = -1; dy <= 1; ++dy)
                for (dz = -1; dz <= 1; ++dz) {
                    int jx = ix + dx, jy = iy + dy, jz = iz + dz, c, j;
                    if (jx < 0 || jy < 0 || jz < 0) continue;
                    if (jx >= g.nx || jy >= g.ny || jz >= g.nz) continue;
                    c = jx + g.nx * (jy + g.ny * jz);
                    for (j = g.head[c]; j >= 0; j = g.next[j]) {
                        double ddx, ddy, ddz, d2;
                        if (j <= i) continue;
                        ddx = sphere_x[i] - sphere_x[j];
                        ddy = sphere_y[i] - sphere_y[j];
                        ddz = sphere_z[i] - sphere_z[j];
                        d2 = ddx * ddx + ddy * ddy + ddz * ddz;
                        if (d2 < lim2) nov++;
                    }
                }
    }
    bd_grid_free(&g);
    return nov;
}

static int bd_push(int n, double Rcur, double sep_eps, double push_frac,
                   double xmin, double xmax, double ymin, double ymax,
                   double zmin, double zmax)
{
    BdGrid g;
    int i, moved = 0;
    double lim = (1.0 + sep_eps) * 2.0 * Rcur;
    memset(&g, 0, sizeof(g));
    if (bd_grid_build(&g, n, Rcur, sep_eps, xmin, xmax, ymin, ymax,
                      zmin, zmax) != 0)
        return -1;
    for (i = 0; i < n; ++i) {
        int ix = (int)floor((sphere_x[i] - xmin) * g.inv);
        int iy = (int)floor((sphere_y[i] - ymin) * g.inv);
        int iz = (int)floor((sphere_z[i] - zmin) * g.inv);
        int dx, dy, dz;
        if (ix < 0) ix = 0;
        if (iy < 0) iy = 0;
        if (iz < 0) iz = 0;
        if (ix >= g.nx) ix = g.nx - 1;
        if (iy >= g.ny) iy = g.ny - 1;
        if (iz >= g.nz) iz = g.nz - 1;
        for (dx = -1; dx <= 1; ++dx)
            for (dy = -1; dy <= 1; ++dy)
                for (dz = -1; dz <= 1; ++dz) {
                    int jx = ix + dx, jy = iy + dy, jz = iz + dz, c, j;
                    if (jx < 0 || jy < 0 || jz < 0) continue;
                    if (jx >= g.nx || jy >= g.ny || jz >= g.nz) continue;
                    c = jx + g.nx * (jy + g.ny * jz);
                    for (j = g.head[c]; j >= 0; j = g.next[j]) {
                        double ddx, ddy, ddz, d, push, nx, ny, nz;
                        if (j <= i) continue;
                        ddx = sphere_x[i] - sphere_x[j];
                        ddy = sphere_y[i] - sphere_y[j];
                        ddz = sphere_z[i] - sphere_z[j];
                        d = sqrt(ddx * ddx + ddy * ddy + ddz * ddz);
                        if (d >= lim) continue;
                        if (d < 1e-16) {
                            nx = bd_u01() - 0.5;
                            ny = bd_u01() - 0.5;
                            nz = bd_u01() - 0.5;
                            d = sqrt(nx * nx + ny * ny + nz * nz);
                            if (d < 1e-16) d = 1.0;
                            nx /= d; ny /= d; nz /= d;
                            d = 1e-16;
                        } else {
                            nx = ddx / d;
                            ny = ddy / d;
                            nz = ddz / d;
                        }
                        push = push_frac * (lim - d);
                        sphere_x[i] += push * nx;
                        sphere_y[i] += push * ny;
                        sphere_z[i] += push * nz;
                        sphere_x[j] -= push * nx;
                        sphere_y[j] -= push * ny;
                        sphere_z[j] -= push * nz;
                        bd_clamp(i, xmin, xmax, ymin, ymax, zmin, zmax);
                        bd_clamp(j, xmin, xmax, ymin, ymax, zmin, zmax);
                        moved = 1;
                    }
                }
    }
    bd_grid_free(&g);
    return moved;
}

static void bd_fill_metrics(BoxDensePackReport *rep, int n, double R,
                            double V_box, double sep_eps,
                            double xmin, double xmax, double ymin, double ymax,
                            double zmin, double zmax)
{
    int i, nov;
    double min_d = 1e300, min_lam = 1e300;
    double V_solid = (double)n * (4.0 / 3.0) * M_PI * R * R * R;
    BdGrid g;
    double lim = (1.0 + sep_eps) * 2.0 * R;

    nov = 0;
    memset(&g, 0, sizeof(g));
    if (bd_grid_build(&g, n, R, sep_eps, xmin, xmax, ymin, ymax,
                      zmin, zmax) == 0) {
        for (i = 0; i < n; ++i) {
            int ix = (int)floor((sphere_x[i] - xmin) * g.inv);
            int iy = (int)floor((sphere_y[i] - ymin) * g.inv);
            int iz = (int)floor((sphere_z[i] - zmin) * g.inv);
            int dx, dy, dz;
            if (ix < 0) ix = 0;
            if (iy < 0) iy = 0;
            if (iz < 0) iz = 0;
            if (ix >= g.nx) ix = g.nx - 1;
            if (iy >= g.ny) iy = g.ny - 1;
            if (iz >= g.nz) iz = g.nz - 1;
            for (dx = -1; dx <= 1; ++dx)
                for (dy = -1; dy <= 1; ++dy)
                    for (dz = -1; dz <= 1; ++dz) {
                        int jx = ix + dx, jy = iy + dy, jz = iz + dz, c, j;
                        if (jx < 0 || jy < 0 || jz < 0) continue;
                        if (jx >= g.nx || jy >= g.ny || jz >= g.nz) continue;
                        c = jx + g.nx * (jy + g.ny * jz);
                        for (j = g.head[c]; j >= 0; j = g.next[j]) {
                            double ddx, ddy, ddz, d, lam;
                            if (j <= i) continue;
                            ddx = sphere_x[i] - sphere_x[j];
                            ddy = sphere_y[i] - sphere_y[j];
                            ddz = sphere_z[i] - sphere_z[j];
                            d = sqrt(ddx * ddx + ddy * ddy + ddz * ddz);
                            lam = d / (2.0 * R + 1e-30);
                            if (d < min_d) min_d = d;
                            if (lam < min_lam) min_lam = lam;
                            if (d + 1e-12 < lim) nov++;
                        }
                    }
        }
        bd_grid_free(&g);
    }

    rep->n_spheres = n;
    rep->R = R;
    rep->V_box = V_box;
    rep->V_solid = V_solid;
    rep->phi_solid = (V_box > 0.0) ? (V_solid / V_box) : 0.0;
    rep->porosity = 1.0 - rep->phi_solid;
    rep->overlap_pairs = nov;
    if (n >= 2) {
        rep->min_dist = min_d;
        rep->min_lambda = min_lam;
        rep->min_gap_rel = min_lam - 1.0;
    } else {
        rep->min_dist = 0.0;
        rep->min_lambda = 0.0;
        rep->min_gap_rel = 0.0;
    }
    (void)xmax; (void)ymax; (void)zmax;
}

/* True if candidate at index i overlaps any of 0..i-1. */
static int bd_overlaps_existing(int i, double R, double sep_eps)
{
    double lim = (1.0 + sep_eps) * 2.0 * R;
    double lim2 = lim * lim;
    int j;
    for (j = 0; j < i; ++j) {
        double ddx = sphere_x[i] - sphere_x[j];
        double ddy = sphere_y[i] - sphere_y[j];
        double ddz = sphere_z[i] - sphere_z[j];
        if (ddx * ddx + ddy * ddy + ddz * ddz < lim2) return 1;
    }
    return 0;
}

int sphere_generate_box_random_dense(const BoxDensePackConfig *cfg,
                                     BoxDensePackReport *rep)
{
    double xmin, xmax, ymin, ymax, zmin, zmax;
    double V_box, Vs, mass, sep_eps, push_frac;
    double R;
    int N_want, N, i, it, tries, max_try, nov, iter_ps;
    int placed;

    if (!cfg || !rep) return -1;
    memset(rep, 0, sizeof(*rep));

    R = cfg->R;
    if (R <= 0.0 || cfg->rho <= 0.0) return -1;
    if (!(cfg->xmax > cfg->xmin && cfg->ymax > cfg->ymin &&
          cfg->zmax > cfg->zmin))
        return -1;
    if (cfg->phi_target <= 0.0 || cfg->phi_target >= 1.0) return -1;

    if (!((cfg->xmax - cfg->xmin) > 2.0 * R &&
          (cfg->ymax - cfg->ymin) > 2.0 * R &&
          (cfg->zmax - cfg->zmin) > 2.0 * R)) {
        fprintf(stderr, "[BoxDense] box too small for R=%.6g\n", R);
        return -1;
    }

    V_box = (cfg->xmax - cfg->xmin) * (cfg->ymax - cfg->ymin) *
            (cfg->zmax - cfg->zmin);
    Vs = (4.0 / 3.0) * M_PI * R * R * R;
    N_want = (int)floor(cfg->phi_target * V_box / Vs + 0.5);
    if (N_want < 2) {
        fprintf(stderr, "[BoxDense] N_want=%d too small\n", N_want);
        return -1;
    }
    if (N_want > proto_cap_sphere) {
        fprintf(stderr, "[BoxDense] N_want=%d > cap=%d\n",
                N_want, proto_cap_sphere);
        return -1;
    }

    sep_eps = (cfg->sep_eps >= 0.0) ? cfg->sep_eps : 1.0e-12;
    push_frac = (cfg->push_frac > 0.0) ? cfg->push_frac : 0.55;
    iter_ps = (cfg->iter_per_stage > 0) ? cfg->iter_per_stage : 80;
    mass = cfg->rho * Vs;
    max_try = 5000;

    {
        double R0, dR, Rcur, R_ok;
        int stage, max_stage, k;

        R0 = ((cfg->R_start_frac > 0.0 && cfg->R_start_frac < 1.0)
                  ? cfg->R_start_frac
                  : 0.45) *
             R;
        dR = ((cfg->dR_frac > 0.0) ? cfg->dR_frac : 0.01) * R;
        max_stage = (cfg->max_stage > 0) ? cfg->max_stage : 200;

#define BD_BOUNDS(Rr)                                                          \
        do {                                                                   \
            xmin = cfg->xmin + (Rr);                                           \
            xmax = cfg->xmax - (Rr);                                           \
            ymin = cfg->ymin + (Rr);                                           \
            ymax = cfg->ymax - (Rr);                                           \
            zmin = cfg->zmin + (Rr);                                           \
            zmax = cfg->zmax - (Rr);                                           \
        } while (0)

        bd_seed(cfg->seed);
        rep->phi_target = cfg->phi_target;
        rep->R_target = R;

        /* 1) RSA at reduced R0 so N_want fits; then LS-grow to R_target. */
        BD_BOUNDS(R0);
        printf("[BoxDense] RSA@R0=%.6g then grow->R=%.6g N_want=%d phi_tgt=%.3f\n",
               R0, R, N_want, cfg->phi_target);

        N = 0;
        placed = 0;
        sphere_num = 0;
        for (i = 0; i < N_want; ++i) {
            int ok = 0;
            for (tries = 0; tries < max_try; ++tries) {
                double x = xmin + bd_u01() * (xmax - xmin);
                double y = ymin + bd_u01() * (ymax - ymin);
                double z = zmin + bd_u01() * (zmax - zmin);
                bd_write_particle(i, x, y, z, R0, mass);
                if (!bd_overlaps_existing(i, R0, sep_eps)) {
                    ok = 1;
                    break;
                }
            }
            if (!ok) {
                printf("[BoxDense] RSA@R0 stop at i=%d/%d\n", i, N_want);
                break;
            }
            N = i + 1;
            placed++;
            sphere_num = N;
            if ((i + 1) % 3000 == 0)
                printf("[BoxDense] RSA@R0 placed %d/%d\n", i + 1, N_want);
        }
        sphere_num = N;
        if (N < 2) {
            fprintf(stderr, "[BoxDense] RSA@R0 placed N=%d\n", N);
            return -1;
        }

        Rcur = R0;
        R_ok = R0;
        rep->iters_used = placed;
        rep->converged = 0;

        for (stage = 0; stage < max_stage; ++stage) {
            int burst;
            BD_BOUNDS(Rcur);
            for (k = 0; k < N; ++k) {
                sphere_radius[k] = Rcur;
                bd_clamp(k, xmin, xmax, ymin, ymax, zmin, zmax);
            }
            for (it = 0; it < iter_ps; ++it) {
                rep->iters_used++;
                if (bd_push(N, Rcur, sep_eps, push_frac, xmin, xmax, ymin,
                            ymax, zmin, zmax) <= 0)
                    break;
            }
            nov = bd_count_overlap(N, Rcur, sep_eps, xmin, xmax, ymin, ymax,
                                   zmin, zmax);
            if (nov < 0) return -1;
            for (burst = 0; nov > 0 && burst < 6; ++burst) {
                for (it = 0; it < iter_ps; ++it) {
                    rep->iters_used++;
                    if (bd_push(N, Rcur, sep_eps, push_frac, xmin, xmax, ymin,
                                ymax, zmin, zmax) <= 0)
                        break;
                }
                nov = bd_count_overlap(N, Rcur, sep_eps, xmin, xmax, ymin,
                                       ymax, zmin, zmax);
                if (nov < 0) return -1;
            }
            if (stage % 15 == 0)
                printf("[BoxDense] grow stage=%d Rcur=%.5g nov=%d\n", stage,
                       Rcur, nov);
            if (nov == 0) {
                R_ok = Rcur;
                if (Rcur >= R - 1e-15) {
                    rep->converged = 1;
                    break;
                }
                Rcur += dR;
                if (Rcur > R) Rcur = R;
            } else {
                Rcur *= 0.99;
                if (Rcur < R0 * 0.8) {
                    printf("[BoxDense] grow stuck nov=%d Rcur=%.6g\n", nov,
                           Rcur);
                    break;
                }
            }
            rep->stages_used = stage + 1;
        }
        if (rep->stages_used < stage + 1)
            rep->stages_used = stage + (rep->converged ? 1 : 0);

        /* Honest radius: never keep overlapping R_target. */
        {
            double R_act = (R_ok > 0.0) ? R_ok : Rcur;
            if (rep->converged) R_act = R;
            else {
                int guard;
                double lo = R0 * 0.5, hi = (R_ok > 0.0) ? R_ok : Rcur;
                if (hi > R) hi = R;
                R_act = lo;
                for (guard = 0; guard < 24; ++guard) {
                    double mid = 0.5 * (lo + hi);
                    BD_BOUNDS(mid);
                    for (k = 0; k < N; ++k) {
                        sphere_radius[k] = mid;
                        bd_clamp(k, xmin, xmax, ymin, ymax, zmin, zmax);
                    }
                    for (it = 0; it < iter_ps * 2; ++it) {
                        if (bd_push(N, mid, sep_eps, push_frac, xmin, xmax,
                                    ymin, ymax, zmin, zmax) <= 0)
                            break;
                    }
                    nov = bd_count_overlap(N, mid, sep_eps, xmin, xmax, ymin,
                                           ymax, zmin, zmax);
                    if (nov == 0) {
                        R_act = mid;
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
            }
            BD_BOUNDS(R_act);
            {
                double mass_act =
                    cfg->rho * (4.0 / 3.0) * M_PI * R_act * R_act * R_act;
                for (k = 0; k < N; ++k) {
                    sphere_radius[k] = R_act;
                    sphere_mass[k] = mass_act;
                    bd_clamp(k, xmin, xmax, ymin, ymax, zmin, zmax);
                }
            }
            for (it = 0; it < iter_ps * 2; ++it) {
                if (bd_push(N, R_act, sep_eps, push_frac, xmin, xmax, ymin,
                            ymax, zmin, zmax) <= 0)
                    break;
            }
            nov = bd_count_overlap(N, R_act, sep_eps, xmin, xmax, ymin, ymax,
                                   zmin, zmax);
            rep->R = R_act;
            rep->R_achieved = R_act;
            rep->converged = (nov == 0 && R_act >= R - 1e-12) ? 1 : 0;
            bd_fill_metrics(rep, N, R_act, V_box, sep_eps, xmin, xmax, ymin,
                            ymax, zmin, zmax);
            rep->phi_nominal =
                (V_box > 0.0) ? ((double)N_want * Vs / V_box) : 0.0;
            if (rep->overlap_pairs != 0) rep->converged = 0;
        }
#undef BD_BOUNDS
    }

    printf("[BoxDense] N=%d (want %d) phi_solid=%.6f phi_nom=%.6f "
           "porosity=%.6f overlap=%d min_lambda=%.6f converged=%d "
           "R=%.6g R_tgt=%.6g\n",
           rep->n_spheres, N_want, rep->phi_solid, rep->phi_nominal,
           rep->porosity, rep->overlap_pairs, rep->min_lambda, rep->converged,
           rep->R, rep->R_target);
    return 0;
}
