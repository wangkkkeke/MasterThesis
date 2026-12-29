/*
 * Cylinder gravity-settle packing (generation only).
 * Place RSA loose cloud, integrate soft contacts + g*(-z), then hard push.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "sphere_pack_cyl_gsettle.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static unsigned g_gs_rng;

static void gs_seed(unsigned s)
{
    g_gs_rng = (s == 0u) ? 1u : s;
}

static double gs_u01(void)
{
    g_gs_rng = g_gs_rng * 1664525u + 1013904223u;
    return (double)((g_gs_rng >> 8) & 0x00ffffffu) / 16777216.0;
}

static void gs_write(int i, double x, double y, double z, double R, double mass)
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

/* Keep center inside cylinder inset by R, and z slab. */
static void gs_wall_project(int i, double cx, double cy, double Rd,
                            double R, double zmin, double zmax)
{
    double dx = sphere_x[i] - cx;
    double dy = sphere_y[i] - cy;
    double r = sqrt(dx * dx + dy * dy);
    double rmax = Rd - R;
    if (rmax < 0.0) rmax = 0.0;
    if (r > rmax && r > 1e-18) {
        double s = rmax / r;
        sphere_x[i] = cx + dx * s;
        sphere_y[i] = cy + dy * s;
        /* kill outward radial velocity */
        {
            double nx = dx / r, ny = dy / r;
            double vn = sphere_vx[i] * nx + sphere_vy[i] * ny;
            if (vn > 0.0) {
                sphere_vx[i] -= vn * nx;
                sphere_vy[i] -= vn * ny;
            }
        }
    }
    if (sphere_z[i] < zmin + R) {
        sphere_z[i] = zmin + R;
        if (sphere_vz[i] < 0.0) sphere_vz[i] *= -0.2;
    }
    if (sphere_z[i] > zmax - R) {
        sphere_z[i] = zmax - R;
        if (sphere_vz[i] > 0.0) sphere_vz[i] *= -0.2;
    }
}

typedef struct {
    int nx, ny, nz, ncell;
    double xmin, ymin, zmin, inv;
    int *head;
    int *next;
} GsGrid;

static void gs_grid_free(GsGrid *g)
{
    free(g->head);
    free(g->next);
    g->head = g->next = 0;
}

static int gs_grid_build(GsGrid *g, int n, double cell,
                         double xmin, double xmax, double ymin, double ymax,
                         double zmin, double zmax)
{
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
        gs_grid_free(g);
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

static void gs_apply_pair_forces(int n, double R, double kn, double xmin,
                                 double xmax, double ymin, double ymax,
                                 double zmin, double zmax)
{
    GsGrid g;
    int i;
    double lim = 2.0 * R;
    memset(&g, 0, sizeof(g));
    if (gs_grid_build(&g, n, lim, xmin, xmax, ymin, ymax, zmin, zmax) != 0)
        return;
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
                        double ddx, ddy, ddz, d, overlap, f;
                        if (j <= i) continue;
                        ddx = sphere_x[i] - sphere_x[j];
                        ddy = sphere_y[i] - sphere_y[j];
                        ddz = sphere_z[i] - sphere_z[j];
                        d = sqrt(ddx * ddx + ddy * ddy + ddz * ddz);
                        if (d >= lim || d < 1e-18) continue;
                        overlap = lim - d;
                        f = kn * overlap;
                        ddx /= d; ddy /= d; ddz /= d;
                        sphere_fx[i] += f * ddx;
                        sphere_fy[i] += f * ddy;
                        sphere_fz[i] += f * ddz;
                        sphere_fx[j] -= f * ddx;
                        sphere_fy[j] -= f * ddy;
                        sphere_fz[j] -= f * ddz;
                    }
                }
    }
    gs_grid_free(&g);
}

static int gs_hard_push(int n, double R, double sep_eps, double push_frac,
                        double cx, double cy, double Rd,
                        double zmin, double zmax,
                        double xmin, double xmax, double ymin, double ymax)
{
    GsGrid g;
    int i, moved = 0;
    double lim = (1.0 + sep_eps) * 2.0 * R;
    memset(&g, 0, sizeof(g));
    if (gs_grid_build(&g, n, lim, xmin, xmax, ymin, ymax, zmin, zmax) != 0)
        return 0;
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
                            nx = gs_u01() - 0.5;
                            ny = gs_u01() - 0.5;
                            nz = gs_u01() - 0.5;
                            d = sqrt(nx * nx + ny * ny + nz * nz);
                            if (d < 1e-16) d = 1.0;
                            nx /= d; ny /= d; nz /= d;
                            d = 1e-16;
                        } else {
                            nx = ddx / d; ny = ddy / d; nz = ddz / d;
                        }
                        push = push_frac * (lim - d);
                        sphere_x[i] += push * nx;
                        sphere_y[i] += push * ny;
                        sphere_z[i] += push * nz;
                        sphere_x[j] -= push * nx;
                        sphere_y[j] -= push * ny;
                        sphere_z[j] -= push * nz;
                        gs_wall_project(i, cx, cy, Rd, R, zmin, zmax);
                        gs_wall_project(j, cx, cy, Rd, R, zmin, zmax);
                        moved = 1;
                    }
                }
    }
    gs_grid_free(&g);
    return moved;
}

static int gs_count_overlap(int n, double R, double sep_eps,
                            double xmin, double xmax, double ymin, double ymax,
                            double zmin, double zmax, double *min_gap_rel)
{
    GsGrid g;
    int i, nov = 0;
    double lim = (1.0 + sep_eps) * 2.0 * R;
    double min_lam = 1e300;
    memset(&g, 0, sizeof(g));
    if (gs_grid_build(&g, n, lim, xmin, xmax, ymin, ymax, zmin, zmax) != 0)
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
                        double ddx, ddy, ddz, d, lam;
                        if (j <= i) continue;
                        ddx = sphere_x[i] - sphere_x[j];
                        ddy = sphere_y[i] - sphere_y[j];
                        ddz = sphere_z[i] - sphere_z[j];
                        d = sqrt(ddx * ddx + ddy * ddy + ddz * ddz);
                        lam = d / (2.0 * R + 1e-30);
                        if (lam < min_lam) min_lam = lam;
                        if (d + 1e-12 < lim) nov++;
                    }
                }
    }
    gs_grid_free(&g);
    if (min_gap_rel)
        *min_gap_rel = (n >= 2) ? (min_lam - 1.0) : 0.0;
    return nov;
}

int sphere_generate_disk_gravity_settle(const CylGSettleConfig *cfg,
                                        CylGSettleReport *rep)
{
    double R, mass, V_sph, V_cyl, kn, dt, damp, g, sep_eps;
    double xmin, xmax, ymin, ymax, zmin, zmax, cx, cy, Rd;
    double ke_tol_abs, ke;
    int n, i, step, max_steps, settled = 0, tries, placed;
    int push_i;

    if (!cfg || !rep) return -1;
    memset(rep, 0, sizeof(*rep));
    R = cfg->R;
    Rd = cfg->Rd;
    cx = cfg->cx;
    cy = cfg->cy;
    zmin = cfg->zmin;
    zmax = cfg->zmax;
    if (R <= 0.0 || Rd <= 2.0 * R || zmax - zmin <= 2.0 * R ||
        cfg->rho <= 0.0 || cfg->phi_target <= 0.0)
        return -1;

    V_sph = (4.0 / 3.0) * M_PI * R * R * R;
    V_cyl = M_PI * Rd * Rd * (zmax - zmin);
    n = (int)floor(cfg->phi_target * V_cyl / V_sph + 0.5);
    if (n < 1) n = 1;
    if (n > proto_cap_sphere) {
        fprintf(stderr, "[GSettle] N=%d exceeds cap=%d\n", n, proto_cap_sphere);
        return -1;
    }

    mass = cfg->rho * V_sph;
    g = (cfg->g > 0.0) ? cfg->g : 9.81;
    kn = (cfg->kn > 0.0) ? cfg->kn : (2000.0 * mass * g / R);
    damp = (cfg->damp > 0.0 && cfg->damp < 1.0) ? cfg->damp : 0.98;
    dt = (cfg->dt > 0.0) ? cfg->dt : (0.15 * sqrt(mass / kn));
    max_steps = (cfg->max_steps > 0) ? cfg->max_steps : 8000;
    sep_eps = (cfg->sep_eps > 0.0) ? cfg->sep_eps : 1.0e-9;
    ke_tol_abs = (cfg->ke_tol > 0.0 ? cfg->ke_tol : 1.0e-4) *
                 (double)n * mass * g * R;

    xmin = cx - Rd;
    xmax = cx + Rd;
    ymin = cy - Rd;
    ymax = cy + Rd;

    gs_seed(cfg->seed);
    placed = 0;
    tries = 0;
    /* Loose RSA; if stuck, allow soft-overlapping drops (settle resolves). */
    while (placed < n && tries < n * 400) {
        double u = gs_u01();
        double th = 2.0 * M_PI * gs_u01();
        double rr = (Rd - R) * sqrt(u);
        double x = cx + rr * cos(th);
        double y = cy + rr * sin(th);
        double z = zmin + R + gs_u01() * ((zmax - zmin) - 2.0 * R);
        int ok = 1;
        double lim2;
        tries++;
        if (tries < n * 80)
            lim2 = (2.15 * R) * (2.15 * R);
        else
            lim2 = (1.6 * R) * (1.6 * R); /* allow soft overlap */
        for (i = 0; i < placed; ++i) {
            double ddx = x - sphere_x[i];
            double ddy = y - sphere_y[i];
            double ddz = z - sphere_z[i];
            if (ddx * ddx + ddy * ddy + ddz * ddz < lim2) {
                ok = 0;
                break;
            }
        }
        if (!ok) continue;
        gs_write(placed, x, y, z, R, mass);
        placed++;
    }
    if (placed < (n * 3) / 4) {
        fprintf(stderr, "[GSettle] RSA only placed %d / %d\n", placed, n);
        return -1;
    }
    n = placed;
    sphere_num = n;
    printf("[GSettle] placed=%d  kn=%.3e dt=%.3e max_steps=%d\n",
           n, kn, dt, max_steps);

    for (step = 0; step < max_steps; ++step) {
        for (i = 0; i < n; ++i) {
            sphere_fx[i] = 0.0;
            sphere_fy[i] = 0.0;
            sphere_fz[i] = -mass * g;
        }
        gs_apply_pair_forces(n, R, kn, xmin, xmax, ymin, ymax, zmin, zmax);

        /* cylindrical wall soft push */
        for (i = 0; i < n; ++i) {
            double dx = sphere_x[i] - cx;
            double dy = sphere_y[i] - cy;
            double r = sqrt(dx * dx + dy * dy);
            double rmax = Rd - R;
            if (r > rmax && r > 1e-18) {
                double overlap = r - rmax;
                double f = kn * overlap;
                sphere_fx[i] -= f * (dx / r);
                sphere_fy[i] -= f * (dy / r);
            }
            if (sphere_z[i] < zmin + R) {
                sphere_fz[i] += kn * ((zmin + R) - sphere_z[i]);
            }
            if (sphere_z[i] > zmax - R) {
                sphere_fz[i] -= kn * (sphere_z[i] - (zmax - R));
            }
        }

        ke = 0.0;
        for (i = 0; i < n; ++i) {
            double ax = sphere_fx[i] / mass;
            double ay = sphere_fy[i] / mass;
            double az = sphere_fz[i] / mass;
            sphere_vx[i] = (sphere_vx[i] + ax * dt) * damp;
            sphere_vy[i] = (sphere_vy[i] + ay * dt) * damp;
            sphere_vz[i] = (sphere_vz[i] + az * dt) * damp;
            sphere_x[i] += sphere_vx[i] * dt;
            sphere_y[i] += sphere_vy[i] * dt;
            sphere_z[i] += sphere_vz[i] * dt;
            gs_wall_project(i, cx, cy, Rd, R, zmin, zmax);
            ke += 0.5 * mass * (sphere_vx[i] * sphere_vx[i] +
                                sphere_vy[i] * sphere_vy[i] +
                                sphere_vz[i] * sphere_vz[i]);
        }

        if ((step + 1) % 500 == 0 || step == 0)
            printf("[GSettle] step=%d KE=%.3e tol=%.3e\n", step + 1, ke,
                   ke_tol_abs);

        if (step > 200 && ke < ke_tol_abs) {
            settled = 1;
            break;
        }
    }

    /* Final hard projection to kill residual soft overlap. */
    for (push_i = 0; push_i < 400; ++push_i) {
        if (!gs_hard_push(n, R, sep_eps, 0.52, cx, cy, Rd, zmin, zmax,
                          xmin, xmax, ymin, ymax))
            break;
        if ((push_i + 1) % 50 == 0) {
            int nov = gs_count_overlap(n, R, sep_eps, xmin, xmax, ymin, ymax,
                                       zmin, zmax, NULL);
            printf("[GSettle] hard_push %d overlap=%d\n", push_i + 1, nov);
            if (nov == 0) break;
        }
    }
    for (i = 0; i < n; ++i) {
        sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
        gs_wall_project(i, cx, cy, Rd, R, zmin, zmax);
    }

    {
        double min_gap = 0.0;
        int nov = gs_count_overlap(n, R, sep_eps, xmin, xmax, ymin, ymax,
                                   zmin, zmax, &min_gap);
        if (cfg->hard_shrink_zero) {
            /* Match StripGSettle: shrink R only + hard push until nov=0. */
            int shrink_round = 0;
            while (nov > 0 && shrink_round < 40) {
                double s = 0.995;
                shrink_round++;
                printf("[GSettle] hard-only cleanup #%d R*=%.3f (nov=%d "
                       "min_gap_rel=%.3e)\n",
                       shrink_round, s, nov, min_gap);
                R *= s;
                mass = cfg->rho * (4.0 / 3.0) * M_PI * R * R * R;
                V_sph = (4.0 / 3.0) * M_PI * R * R * R;
                for (i = 0; i < n; ++i) {
                    sphere_radius[i] = R;
                    sphere_mass[i] = mass;
                    sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
                    gs_wall_project(i, cx, cy, Rd, R, zmin, zmax);
                }
                for (push_i = 0; push_i < 200; ++push_i) {
                    if (!gs_hard_push(n, R, sep_eps, 0.55, cx, cy, Rd, zmin,
                                      zmax, xmin, xmax, ymin, ymax))
                        break;
                }
                nov = gs_count_overlap(n, R, sep_eps, xmin, xmax, ymin, ymax,
                                       zmin, zmax, &min_gap);
                if ((shrink_round % 5) == 0 || nov == 0)
                    printf("[GSettle]   -> nov=%d min_gap_rel=%.3e R=%.6g\n",
                           nov, min_gap, R);
            }
            /* Diag 3F: after zero-overlap, continue hard-shrink to R_target. */
            if (cfg->R_target > 0.0 && R > cfg->R_target) {
                printf("[GSettle] R_target=%.6g — continue hard-shrink "
                       "(keep nov=0)\n",
                       cfg->R_target);
                while (R > cfg->R_target && shrink_round < 80) {
                    double s = 0.995;
                    double R_next = R * s;
                    if (R_next < cfg->R_target)
                        R_next = cfg->R_target;
                    shrink_round++;
                    printf("[GSettle] R_target shrink #%d R:%.6g->%.6g\n",
                           shrink_round, R, R_next);
                    R = R_next;
                    mass = cfg->rho * (4.0 / 3.0) * M_PI * R * R * R;
                    V_sph = (4.0 / 3.0) * M_PI * R * R * R;
                    for (i = 0; i < n; ++i) {
                        sphere_radius[i] = R;
                        sphere_mass[i] = mass;
                        sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
                        gs_wall_project(i, cx, cy, Rd, R, zmin, zmax);
                    }
                    for (push_i = 0; push_i < 200; ++push_i) {
                        if (!gs_hard_push(n, R, sep_eps, 0.55, cx, cy, Rd,
                                          zmin, zmax, xmin, xmax, ymin, ymax))
                            break;
                    }
                    nov = gs_count_overlap(n, R, sep_eps, xmin, xmax, ymin,
                                           ymax, zmin, zmax, &min_gap);
                    /* If shrink reintroduces overlap, keep shrinking. */
                    while (nov > 0 && shrink_round < 80) {
                        s = 0.995;
                        shrink_round++;
                        R *= s;
                        mass = cfg->rho * (4.0 / 3.0) * M_PI * R * R * R;
                        V_sph = (4.0 / 3.0) * M_PI * R * R * R;
                        for (i = 0; i < n; ++i) {
                            sphere_radius[i] = R;
                            sphere_mass[i] = mass;
                            sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
                            gs_wall_project(i, cx, cy, Rd, R, zmin, zmax);
                        }
                        for (push_i = 0; push_i < 200; ++push_i) {
                            if (!gs_hard_push(n, R, sep_eps, 0.55, cx, cy, Rd,
                                              zmin, zmax, xmin, xmax, ymin,
                                              ymax))
                                break;
                        }
                        nov = gs_count_overlap(n, R, sep_eps, xmin, xmax, ymin,
                                               ymax, zmin, zmax, &min_gap);
                    }
                    if (R <= cfg->R_target && nov == 0)
                        break;
                }
                printf("[GSettle] R_target done R=%.6g nov=%d min_gap_rel=%.3e\n",
                       R, nov, min_gap);
            }
        } else if (nov > 0 && min_gap < 0.0) {
            double lam = 1.0 + min_gap;
            double s = lam * 0.999;
            int step2;
            printf("[GSettle] scale R by %.6f then re-settle to restore contacts\n",
                   s);
            R *= s;
            mass = cfg->rho * (4.0 / 3.0) * M_PI * R * R * R;
            V_sph = (4.0 / 3.0) * M_PI * R * R * R;
            kn = 2000.0 * mass * g / R;
            dt = 0.15 * sqrt(mass / kn);
            for (i = 0; i < n; ++i) {
                sphere_radius[i] = R;
                sphere_mass[i] = mass;
                sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
                gs_wall_project(i, cx, cy, Rd, R, zmin, zmax);
            }
            /* Brief re-settle at new R so near-neighbors close again. */
            for (step2 = 0; step2 < 2000; ++step2) {
                for (i = 0; i < n; ++i) {
                    sphere_fx[i] = 0.0;
                    sphere_fy[i] = 0.0;
                    sphere_fz[i] = -mass * g;
                }
                gs_apply_pair_forces(n, R, kn, xmin, xmax, ymin, ymax,
                                     zmin, zmax);
                for (i = 0; i < n; ++i) {
                    double dx = sphere_x[i] - cx;
                    double dy = sphere_y[i] - cy;
                    double r = sqrt(dx * dx + dy * dy);
                    double rmax = Rd - R;
                    double ax, ay, az;
                    if (r > rmax && r > 1e-18) {
                        double overlap = r - rmax;
                        double f = kn * overlap;
                        sphere_fx[i] -= f * (dx / r);
                        sphere_fy[i] -= f * (dy / r);
                    }
                    if (sphere_z[i] < zmin + R)
                        sphere_fz[i] += kn * ((zmin + R) - sphere_z[i]);
                    if (sphere_z[i] > zmax - R)
                        sphere_fz[i] -= kn * (sphere_z[i] - (zmax - R));
                    ax = sphere_fx[i] / mass;
                    ay = sphere_fy[i] / mass;
                    az = sphere_fz[i] / mass;
                    sphere_vx[i] = (sphere_vx[i] + ax * dt) * damp;
                    sphere_vy[i] = (sphere_vy[i] + ay * dt) * damp;
                    sphere_vz[i] = (sphere_vz[i] + az * dt) * damp;
                    sphere_x[i] += sphere_vx[i] * dt;
                    sphere_y[i] += sphere_vy[i] * dt;
                    sphere_z[i] += sphere_vz[i] * dt;
                    gs_wall_project(i, cx, cy, Rd, R, zmin, zmax);
                }
            }
            for (push_i = 0; push_i < 200; ++push_i) {
                if (!gs_hard_push(n, R, sep_eps, 0.45, cx, cy, Rd, zmin, zmax,
                                  xmin, xmax, ymin, ymax))
                    break;
            }
            for (i = 0; i < n; ++i)
                sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
        }
    }

    rep->n_spheres = n;
    rep->steps_used = step + 1;
    rep->settled = settled;
    rep->ke_final = ke;
    rep->V_cyl = V_cyl;
    R = sphere_radius[0];
    rep->R_used = R;
    rep->V_solid = (double)n * (4.0 / 3.0) * M_PI * R * R * R;
    rep->phi_solid = (V_cyl > 0.0) ? (rep->V_solid / V_cyl) : 0.0;
    rep->porosity = 1.0 - rep->phi_solid;
    rep->overlap_pairs = gs_count_overlap(n, R, sep_eps, xmin, xmax, ymin,
                                          ymax, zmin, zmax, &rep->min_gap_rel);

    printf("[GSettle] done n=%d settled=%d steps=%d phi=%.4f overlap=%d "
           "min_gap_rel=%.3e R_used=%.6g\n",
           n, settled, rep->steps_used, rep->phi_solid, rep->overlap_pairs,
           rep->min_gap_rel, rep->R_used);
    return 0;
}
