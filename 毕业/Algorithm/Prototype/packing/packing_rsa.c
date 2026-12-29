#include <math.h>
#include <stdio.h>
#include <time.h>

#include "proto_api.h"
#include "packing.h"

/* Shared LCG with uniform sampler (same sequence semantics if seed matches) */
static unsigned g_rng_state = 1u;

static void rng_seed(unsigned seed)
{
    if (seed == 0u) {
        /* Runtime random seed (not for locked thesis / verification) */
        seed = (unsigned)time(0);
        if (seed == 0u) {
            seed = 1u;
        }
        printf("[Packing] seed=0 -> runtime seed=%u\n", seed);
    }
    g_rng_state = seed;
}

static double rng_uniform01(void)
{
    g_rng_state = g_rng_state * 1664525u + 1013904223u;
    return (double)((g_rng_state >> 8) & 0x00ffffffu) / 16777216.0;
}

static double lerp(double a, double b, double t)
{
    return a + (b - a) * t;
}

static int violates_min_separation(int n_acc, double x, double y, double z,
                                   double R, double min_center_lambda)
{
    int i;
    double dx, dy, dz, d;
    double lim = min_center_lambda * 2.0 * R;

    if (min_center_lambda <= 0.0)
        min_center_lambda = 1.0 + 1.0e-9;

    for (i = 0; i < n_acc; ++i) {
        dx = sphere_x[i] - x;
        dy = sphere_y[i] - y;
        dz = sphere_z[i] - z;
        d = sqrt(dx * dx + dy * dy + dz * dz);
        if (d < lim - 1.0e-12)
            return 1;
    }
    return 0;
}

static int overlaps_existing(int n_acc, double x, double y, double z, double R)
{
    return violates_min_separation(n_acc, x, y, z, R, 1.0 + 1.0e-9);
}

static void write_particle(int i, double x, double y, double z,
                           double radius, double mass)
{
    sphere_x[i] = x;
    sphere_y[i] = y;
    sphere_z[i] = z;
    sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
    sphere_ax[i] = sphere_ay[i] = sphere_az[i] = 0.0;
    sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;
    sphere_radius[i] = radius;
    sphere_mass[i] = mass;
    sphere_motion_mode[i] = MOTION_FREE;
    sphere_region[i] = REGION_DEM;
    sphere_hostTet[i] = HOST_INVALID;
    sphere_N1[i] = sphere_N2[i] = 0.0;
    sphere_N3[i] = sphere_N4[i] = 0.0;
}

/*
 * G4-2 — Classic RSA (Random Sequential Addition)
 *   while (N < target):
 *     sample uniform in box
 *     if overlap with accepted -> reject
 *     else accept
 * No makeup / local fix / relaxation. Boundary sphere-fit clip is G4-3.
 */
int packing_generate_rsa(double xmin, double ymin, double zmin,
                         double xmax, double ymax, double zmax,
                         int n_target, double radius, double mass,
                         unsigned seed, long max_trials)
{
    long trials = 0;
    int n_acc = 0;
    double x, y, z;

    if (n_target < 1 || radius <= 0.0 || mass <= 0.0) {
        fprintf(stderr, "[Packing] rsa: invalid args\n");
        return -1;
    }
    if (!(xmax > xmin && ymax > ymin && zmax > zmin)) {
        fprintf(stderr, "[Packing] rsa: empty box\n");
        return -1;
    }
    if (n_target > proto_cap_sphere) {
        fprintf(stderr, "[Packing] rsa: n=%d > cap=%d\n",
                n_target, proto_cap_sphere);
        return -1;
    }
    if (max_trials <= 0) {
        max_trials = (long)n_target * 100000L;
        if (max_trials < 100000L) {
            max_trials = 100000L;
        }
    }

    rng_seed(seed);
    sphere_num = 0;

    while (n_acc < n_target && trials < max_trials) {
        trials++;
        x = lerp(xmin, xmax, rng_uniform01());
        y = lerp(ymin, ymax, rng_uniform01());
        z = lerp(zmin, zmax, rng_uniform01());
        if (overlaps_existing(n_acc, x, y, z, radius)) {
            continue;
        }
        write_particle(n_acc, x, y, z, radius, mass);
        n_acc++;
    }

    sphere_num = n_acc;
    if (n_acc < n_target) {
        fprintf(stderr,
                "[Packing] rsa: incomplete n=%d/%d trials=%ld (box too dense?)\n",
                n_acc, n_target, trials);
        return -1;
    }

    printf("[Packing] rsa: n=%d seed=%u R=%.6g trials=%ld (no overlap)\n",
           sphere_num, seed, radius, trials);
    return 0;
}

/*
 * G4-3 — RSA with Generic Region Clip
 *
 * Sample in AABB envelope; accept only if:
 *   1) inside(x,y,z, ctx) == 1   (Generic Region API)
 *   2) no overlap with accepted (dist > 2R)
 *
 * Packing code never knows Cylinder / Tet / L — only the callback.
 */
int packing_generate_rsa_region_minlambda(double xmin, double ymin, double zmin,
                                double xmax, double ymax, double zmax,
                                int n_target, double radius, double mass,
                                unsigned seed, long max_trials,
                                double min_center_lambda,
                                PackingRegionFn inside, void *ctx,
                                long *n_generated, long *n_rejected)
{
    long trials = 0;
    long rejected = 0;
    int n_acc = 0;
    double x, y, z;

    if (inside == 0) {
        fprintf(stderr, "[Packing] rsa_region: null inside()\n");
        return -1;
    }
    if (n_target < 1 || radius <= 0.0 || mass <= 0.0) {
        fprintf(stderr, "[Packing] rsa_region: invalid args\n");
        return -1;
    }
    if (min_center_lambda < 1.0)
        min_center_lambda = 1.0;
    if (!(xmax > xmin && ymax > ymin && zmax > zmin)) {
        fprintf(stderr, "[Packing] rsa_region: empty bbox\n");
        return -1;
    }
    if (n_target > proto_cap_sphere) {
        fprintf(stderr, "[Packing] rsa_region: n=%d > cap=%d\n",
                n_target, proto_cap_sphere);
        return -1;
    }
    if (max_trials <= 0) {
        max_trials = (long)n_target * 200000L;
        if (max_trials < 200000L)
            max_trials = 200000L;
    }

    rng_seed(seed);
    sphere_num = 0;

    while (n_acc < n_target && trials < max_trials) {
        trials++;
        x = lerp(xmin, xmax, rng_uniform01());
        y = lerp(ymin, ymax, rng_uniform01());
        z = lerp(zmin, zmax, rng_uniform01());

        if (!inside(x, y, z, ctx)) {
            rejected++;
            continue;
        }
        if (violates_min_separation(n_acc, x, y, z, radius, min_center_lambda)) {
            rejected++;
            continue;
        }
        write_particle(n_acc, x, y, z, radius, mass);
        n_acc++;
    }

    sphere_num = n_acc;
    if (n_generated)
        *n_generated = trials;
    if (n_rejected)
        *n_rejected = rejected;

    if (n_acc < n_target) {
        fprintf(stderr,
                "[Packing] rsa_region: incomplete n=%d/%d gen=%ld rej=%ld min_lam=%.4f\n",
                n_acc, n_target, trials, rejected, min_center_lambda);
        return -1;
    }

    printf("[Packing] rsa_region: n=%d gen=%ld rej=%ld min_lam=%.4f accept=%.1f%%\n",
           sphere_num, trials, rejected, min_center_lambda,
           100.0 * (double)n_acc / (double)trials);
    return 0;
}

int packing_generate_rsa_region(double xmin, double ymin, double zmin,
                                double xmax, double ymax, double zmax,
                                int n_target, double radius, double mass,
                                unsigned seed, long max_trials,
                                PackingRegionFn inside, void *ctx,
                                long *n_generated, long *n_rejected)
{
    return packing_generate_rsa_region_minlambda(
        xmin, ymin, zmin, xmax, ymax, zmax,
        n_target, radius, mass, seed, max_trials,
        1.0 + 1.0e-9, inside, ctx, n_generated, n_rejected);
}

