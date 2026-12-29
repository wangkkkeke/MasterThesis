/*
 * DEM-strip gravity settle — generation only (not Brazilian physics gravity).
 * New file: do not touch sphere_pack_cyl_gsettle.c (full-disk / other chat).
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "sphere_pack_strip_gsettle.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static unsigned sg_rng;

static void sg_seed(unsigned s)
{
    sg_rng = (s == 0u) ? 1u : s;
}

static double sg_u01(void)
{
    sg_rng = sg_rng * 1664525u + 1013904223u;
    return (double)((sg_rng >> 8) & 0x00ffffffu) / 16777216.0;
}

static void sg_write(int i, double x, double y, double z, double R, double mass)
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

/* Strip ∩ disk inset by R, plus z slab. */
static void sg_wall_project(int i, double cx, double cy, double Rd,
                            double band_half, double R, double zmin,
                            double zmax)
{
    double dx, dy, r, rmax, xhalf;

    xhalf = band_half - R;
    if (xhalf < 0.0) xhalf = 0.0;
    if (sphere_x[i] > cx + xhalf) {
        sphere_x[i] = cx + xhalf;
        if (sphere_vx[i] > 0.0) sphere_vx[i] *= -0.2;
    }
    if (sphere_x[i] < cx - xhalf) {
        sphere_x[i] = cx - xhalf;
        if (sphere_vx[i] < 0.0) sphere_vx[i] *= -0.2;
    }

    dx = sphere_x[i] - cx;
    dy = sphere_y[i] - cy;
    r = sqrt(dx * dx + dy * dy);
    rmax = Rd - R;
    if (rmax < 0.0) rmax = 0.0;
    if (r > rmax && r > 1e-18) {
        double s = rmax / r;
        double nx = dx / r, ny = dy / r;
        double vn;
        sphere_x[i] = cx + dx * s;
        sphere_y[i] = cy + dy * s;
        vn = sphere_vx[i] * nx + sphere_vy[i] * ny;
        if (vn > 0.0) {
            sphere_vx[i] -= vn * nx;
            sphere_vy[i] -= vn * ny;
        }
        /* re-clamp strip after radial pull */
        if (sphere_x[i] > cx + xhalf) sphere_x[i] = cx + xhalf;
        if (sphere_x[i] < cx - xhalf) sphere_x[i] = cx - xhalf;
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
} SgGrid;

static void sg_grid_free(SgGrid *g)
{
    free(g->head);
    free(g->next);
    g->head = g->next = 0;
}

static int sg_grid_build(SgGrid *g, int n, double cell, double xmin,
                         double xmax, double ymin, double ymax, double zmin,
                         double zmax)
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
        sg_grid_free(g);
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

static void sg_apply_pair_forces(int n, double R, double kn, double xmin,
                                 double xmax, double ymin, double ymax,
                                 double zmin, double zmax)
{
    SgGrid g;
    int i;
    double lim = 2.0 * R;
    memset(&g, 0, sizeof(g));
    if (sg_grid_build(&g, n, lim, xmin, xmax, ymin, ymax, zmin, zmax) != 0)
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
                        sphere_fx[i] += f * (ddx / d);
                        sphere_fy[i] += f * (ddy / d);
                        sphere_fz[i] += f * (ddz / d);
                        sphere_fx[j] -= f * (ddx / d);
                        sphere_fy[j] -= f * (ddy / d);
                        sphere_fz[j] -= f * (ddz / d);
                    }
                }
    }
    sg_grid_free(&g);
}

static int sg_hard_push(int n, double R, double sep_eps, double alpha,
                        double cx, double cy, double Rd, double band_half,
                        double zmin, double zmax, double xmin, double xmax,
                        double ymin, double ymax)
{
    SgGrid g;
    int i, moved = 0;
    double lim = (1.0 + sep_eps) * 2.0 * R;
    memset(&g, 0, sizeof(g));
    if (sg_grid_build(&g, n, lim, xmin, xmax, ymin, ymax, zmin, zmax) != 0)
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
                        double ddx, ddy, ddz, d, need, push;
                        if (j <= i) continue;
                        ddx = sphere_x[i] - sphere_x[j];
                        ddy = sphere_y[i] - sphere_y[j];
                        ddz = sphere_z[i] - sphere_z[j];
                        d = sqrt(ddx * ddx + ddy * ddy + ddz * ddz);
                        if (d >= lim) continue;
                        if (d < 1e-18) {
                            ddx = 1e-6;
                            d = 1e-6;
                        }
                        need = lim - d;
                        push = 0.5 * alpha * need;
                        sphere_x[i] += push * (ddx / d);
                        sphere_y[i] += push * (ddy / d);
                        sphere_z[i] += push * (ddz / d);
                        sphere_x[j] -= push * (ddx / d);
                        sphere_y[j] -= push * (ddy / d);
                        sphere_z[j] -= push * (ddz / d);
                        sg_wall_project(i, cx, cy, Rd, band_half, R, zmin,
                                        zmax);
                        sg_wall_project(j, cx, cy, Rd, band_half, R, zmin,
                                        zmax);
                        moved = 1;
                    }
                }
    }
    sg_grid_free(&g);
    return moved;
}

static int sg_count_overlap(int n, double R, double sep_eps, double xmin,
                            double xmax, double ymin, double ymax, double zmin,
                            double zmax, double *min_gap_rel)
{
    SgGrid g;
    int i, nov = 0;
    double lim = (1.0 + sep_eps) * 2.0 * R;
    double min_lam = 1e300;
    memset(&g, 0, sizeof(g));
    if (sg_grid_build(&g, n, lim, xmin, xmax, ymin, ymax, zmin, zmax) != 0)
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
    sg_grid_free(&g);
    if (min_gap_rel)
        *min_gap_rel = (n >= 2) ? (min_lam - 1.0) : 0.0;
    return nov;
}

/* Disk ∩ |x|<=w area. */
static double sg_strip_area(double Rd, double w)
{
    double a, aclip;
    if (Rd <= 0.0 || w <= 0.0) return 0.0;
    aclip = (w >= Rd) ? Rd : w;
    a = 2.0 * Rd * Rd * acos(aclip / Rd) -
        2.0 * aclip * sqrt(Rd * Rd - aclip * aclip);
    return a;
}

static int sg_in_domain_center(double x, double y, double z, double cx,
                               double cy, double Rd, double band_half,
                               double R, double zmin, double zmax)
{
    double dx = x - cx, dy = y - cy;
    if (fabs(dx) > band_half - R) return 0;
    if (dx * dx + dy * dy > (Rd - R) * (Rd - R)) return 0;
    if (z < zmin + R || z > zmax - R) return 0;
    return 1;
}

int sphere_generate_strip_gravity_settle(const StripGSettleConfig *cfg,
                                         StripGSettleReport *rep)
{
    double R, mass, V_sph, A_strip, V_strip, kn, dt, damp, g, sep_eps;
    double xmin, xmax, ymin, ymax, zmin, zmax, cx, cy, Rd, band_half;
    double ke_tol_abs, ke, phi_a, zmid;
    int n, i, step, max_steps, settled = 0, tries, placed, push_i;

    if (!cfg || !rep) return -1;
    memset(rep, 0, sizeof(*rep));
    R = cfg->R;
    Rd = cfg->Rd;
    band_half = cfg->band_half;
    cx = cfg->cx;
    cy = cfg->cy;
    zmin = cfg->zmin;
    zmax = cfg->zmax;
    phi_a = cfg->phi_area;
    if (R <= 0.0 || Rd <= 2.0 * R || band_half <= R ||
        zmax - zmin <= 2.0 * R || cfg->rho <= 0.0 || phi_a <= 0.0)
        return -1;

    V_sph = (4.0 / 3.0) * M_PI * R * R * R;
    A_strip = sg_strip_area(Rd, band_half);
    V_strip = A_strip * (zmax - zmin);
    /* Thick slab (t > 4R): N from 3D solid fraction; thin: 2D area fraction. */
    if ((zmax - zmin) > 4.0 * R)
        n = (int)floor(phi_a * V_strip / V_sph + 0.5);
    else
        n = (int)floor(phi_a * A_strip / (M_PI * R * R) + 0.5);
    if (n < 1) n = 1;
    if (n > proto_cap_sphere) {
        fprintf(stderr, "[StripGSettle] N=%d exceeds cap=%d\n", n,
                proto_cap_sphere);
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
    zmid = 0.5 * (zmin + zmax);

    xmin = cx - band_half;
    xmax = cx + band_half;
    ymin = cy - Rd;
    ymax = cy + Rd;

    sg_seed(cfg->seed);
    placed = 0;
    tries = 0;
    while (placed < n && tries < n * 1200) {
        double x = cx + (2.0 * sg_u01() - 1.0) * (band_half - R);
        double yspan = sqrt((Rd - R) * (Rd - R) - (x - cx) * (x - cx));
        double y, z, lim2;
        int ok = 1;
        tries++;
        if (yspan <= 0.0) continue;
        y = cy + (2.0 * sg_u01() - 1.0) * yspan;
        if ((zmax - zmin) > 4.0 * R)
            z = zmin + R + sg_u01() * ((zmax - zmin) - 2.0 * R);
        else
            z = zmid + (2.0 * sg_u01() - 1.0) * 0.35 *
                           ((zmax - zmin) * 0.5 - R);
        if (!sg_in_domain_center(x, y, z, cx, cy, Rd, band_half, R, zmin,
                                 zmax))
            continue;
        if (tries < n * 60)
            lim2 = (2.05 * R) * (2.05 * R);
        else if (tries < n * 200)
            lim2 = (1.85 * R) * (1.85 * R);
        else
            lim2 = (1.45 * R) * (1.45 * R);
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
        sg_write(placed, x, y, z, R, mass);
        placed++;
    }
    if (placed < (n * 1) / 2) {
        fprintf(stderr, "[StripGSettle] RSA only placed %d / %d\n", placed, n);
        return -1;
    }
    if (placed < n)
        printf("[StripGSettle] RSA placed %d / %d (using placed)\n", placed, n);
    n = placed;
    sphere_num = n;
    printf("[StripGSettle] placed=%d target_was~%d  A_strip=%.4e V_strip=%.4e "
           "kn=%.3e dt=%.3e\n",
           n,
           (int)floor(((zmax - zmin) > 4.0 * R)
                          ? (phi_a * V_strip / V_sph)
                          : (phi_a * A_strip / (M_PI * R * R)) +
                                0.5),
           A_strip, V_strip, kn, dt);

    for (step = 0; step < max_steps; ++step) {
        double xhalf = band_half - R;
        for (i = 0; i < n; ++i) {
            sphere_fx[i] = 0.0;
            sphere_fy[i] = 0.0;
            sphere_fz[i] = -mass * g;
        }
        sg_apply_pair_forces(n, R, kn, xmin, xmax, ymin, ymax, zmin, zmax);

        for (i = 0; i < n; ++i) {
            double dx = sphere_x[i] - cx;
            double dy = sphere_y[i] - cy;
            double r = sqrt(dx * dx + dy * dy);
            double rmax = Rd - R;
            /* strip walls */
            if (sphere_x[i] > cx + xhalf)
                sphere_fx[i] -= kn * (sphere_x[i] - (cx + xhalf));
            if (sphere_x[i] < cx - xhalf)
                sphere_fx[i] += kn * ((cx - xhalf) - sphere_x[i]);
            /* disk wall */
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
            sg_wall_project(i, cx, cy, Rd, band_half, R, zmin, zmax);
            ke += 0.5 * mass *
                  (sphere_vx[i] * sphere_vx[i] + sphere_vy[i] * sphere_vy[i] +
                   sphere_vz[i] * sphere_vz[i]);
        }

        if ((step + 1) % 500 == 0 || step == 0)
            printf("[StripGSettle] step=%d KE=%.3e tol=%.3e\n", step + 1, ke,
                   ke_tol_abs);

        if (step > 200 && ke < ke_tol_abs) {
            settled = 1;
            break;
        }
    }

    for (push_i = 0; push_i < 400; ++push_i) {
        if (!sg_hard_push(n, R, sep_eps, 0.52, cx, cy, Rd, band_half, zmin,
                          zmax, xmin, xmax, ymin, ymax))
            break;
        if ((push_i + 1) % 50 == 0) {
            int nov = sg_count_overlap(n, R, sep_eps, xmin, xmax, ymin, ymax,
                                       zmin, zmax, NULL);
            printf("[StripGSettle] hard_push %d overlap=%d\n", push_i + 1, nov);
            if (nov == 0) break;
        }
    }
    for (i = 0; i < n; ++i) {
        sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
        sg_wall_project(i, cx, cy, Rd, band_half, R, zmin, zmax);
    }

    {
        double min_gap = 0.0;
        int nov = sg_count_overlap(n, R, sep_eps, xmin, xmax, ymin, ymax,
                                   zmin, zmax, &min_gap);
        int shrink_round = 0;
        while (nov > 0 && shrink_round < 40) {
            double s = 0.995;
            shrink_round++;
            printf("[StripGSettle] hard-only cleanup #%d R*=%.3f (nov=%d "
                   "min_gap_rel=%.3e)\n",
                   shrink_round, s, nov, min_gap);
            R *= s;
            mass = cfg->rho * (4.0 / 3.0) * M_PI * R * R * R;
            V_sph = (4.0 / 3.0) * M_PI * R * R * R;
            for (i = 0; i < n; ++i) {
                sphere_radius[i] = R;
                sphere_mass[i] = mass;
                sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
                sg_wall_project(i, cx, cy, Rd, band_half, R, zmin, zmax);
            }
            for (push_i = 0; push_i < 200; ++push_i) {
                if (!sg_hard_push(n, R, sep_eps, 0.55, cx, cy, Rd, band_half,
                                  zmin, zmax, xmin, xmax, ymin, ymax))
                    break;
            }
            nov = sg_count_overlap(n, R, sep_eps, xmin, xmax, ymin, ymax,
                                   zmin, zmax, &min_gap);
            if ((shrink_round % 5) == 0 || nov == 0)
                printf("[StripGSettle]   -> nov=%d min_gap_rel=%.3e R=%.6g\n",
                       nov, min_gap, R);
        }
    }

    {
        double min_gap = 0.0;
        int nov = sg_count_overlap(n, R, sep_eps, xmin, xmax, ymin, ymax,
                                   zmin, zmax, &min_gap);
        rep->n_spheres = n;
        rep->steps_used = settled ? (step + 1) : max_steps;
        rep->settled = settled;
        rep->overlap_pairs = nov;
        rep->ke_final = 0.0;
        rep->min_gap_rel = min_gap;
        rep->A_strip = A_strip;
        rep->V_strip = V_strip;
        rep->V_solid = (double)n * V_sph;
        rep->phi_solid_3d =
            (V_strip > 0.0) ? (rep->V_solid / V_strip) : 0.0;
        rep->porosity_3d = 1.0 - rep->phi_solid_3d;
        rep->phi_area =
            (A_strip > 0.0) ? ((double)n * M_PI * R * R / A_strip) : 0.0;
        rep->R_used = R;
        printf("[StripGSettle] done n=%d settled=%d overlap=%d phi_area=%.4f "
               "phi3d=%.4f R_used=%.6g\n",
               n, settled, nov, rep->phi_area, rep->phi_solid_3d, R);
    }
    return 0;
}
