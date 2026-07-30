#include <stdio.h>

#include "proto_api.h"
#include "packing.h"

/* Simple LCG — reproducible across platforms */
static unsigned g_rng_state = 1u;

static void rng_seed(unsigned seed)
{
    g_rng_state = (seed == 0u) ? 1u : seed;
}

static double rng_uniform01(void)
{
    /* Numerical Recipes LCG */
    g_rng_state = g_rng_state * 1664525u + 1013904223u;
    return (double)((g_rng_state >> 8) & 0x00ffffffu) / 16777216.0;
}

static double lerp(double a, double b, double t)
{
    return a + (b - a) * t;
}

/*
 * G4-1 — Uniform random sampling inside DEM AABB.
 * Centers: x,y,z ~ U[min,max] independently.
 * Overlap allowed. No Reject / Clip refinement here.
 * hostTet = HOST_INVALID, region = DEM, motion = FREE.
 */
int packing_generate_uniform_random(double xmin, double ymin, double zmin,
                                    double xmax, double ymax, double zmax,
                                    int n_target, double radius, double mass,
                                    unsigned seed)
{
    int i;

    if (n_target < 1 || radius <= 0.0 || mass <= 0.0) {
        fprintf(stderr, "[Packing] uniform_random: invalid args\n");
        return -1;
    }
    if (!(xmax > xmin && ymax > ymin && zmax > zmin)) {
        fprintf(stderr, "[Packing] uniform_random: empty box\n");
        return -1;
    }
    if (n_target > proto_cap_sphere) {
        fprintf(stderr, "[Packing] uniform_random: n=%d > cap=%d\n",
                n_target, proto_cap_sphere);
        return -1;
    }

    rng_seed(seed);

    for (i = 0; i < n_target; ++i) {
        sphere_x[i] = lerp(xmin, xmax, rng_uniform01());
        sphere_y[i] = lerp(ymin, ymax, rng_uniform01());
        sphere_z[i] = lerp(zmin, zmax, rng_uniform01());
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

    sphere_num = n_target;
    printf("[Packing] uniform_random: n=%d seed=%u R=%.6g (overlap allowed)\n",
           sphere_num, seed, radius);
    return 0;
}

int packing_generate(PackingMethod method,
                     double xmin, double ymin, double zmin,
                     double xmax, double ymax, double zmax,
                     int n_target, int n_axis,
                     double radius, double mass,
                     unsigned seed)
{
    switch (method) {
    case PACKING_STRUCTURED_SC:
        return sphere_generate_structured_box(xmin, ymin, zmin, xmax, ymax, zmax,
                                              radius, mass, n_axis, n_axis, n_axis);
    case PACKING_UNIFORM_RANDOM:
        (void)n_axis;
        return packing_generate_uniform_random(xmin, ymin, zmin, xmax, ymax, zmax,
                                               n_target, radius, mass, seed);
    case PACKING_RSA:
        (void)n_axis;
        return packing_generate_rsa(xmin, ymin, zmin, xmax, ymax, zmax,
                                    n_target, radius, mass, seed, 0);
    default:
        fprintf(stderr, "[Packing] unknown method %d\n", (int)method);
        return -1;
    }
}
