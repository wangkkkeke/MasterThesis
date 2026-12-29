#ifndef PACKING_H
#define PACKING_H

/*
 * Phase-2 G4 — Particle Packing Generator
 * Unified interface: PackingGenerator → Particle List
 * Solver must not depend on which method filled the list.
 *
 * Seed policy:
 *   seed != 0  → fixed, reproducible (thesis figures / verification)
 *   seed == 0  → random at runtime (production; not for locked results)
 */
#define PACKING_SEED_THESIS 20260714u

typedef enum {
    PACKING_STRUCTURED_SC = 0,
    PACKING_UNIFORM_RANDOM = 1,
    PACKING_RSA = 2
    /* Future: FCC, HEX, POISSON_DISK, IMPORT */
} PackingMethod;

/* Region predicate for G4-3 Generic Region API. Return 1 if inside. */
typedef int (*PackingRegionFn)(double x, double y, double z, void *ctx);

/* Uniform random centers in AABB (G4-1). Overlaps allowed. */
int packing_generate_uniform_random(double xmin, double ymin, double zmin,
                                    double xmax, double ymax, double zmax,
                                    int n_target, double radius, double mass,
                                    unsigned seed);

/* Classic RSA — reject if dist <= 2R (G4-2). max_trials<=0 => default. */
int packing_generate_rsa(double xmin, double ymin, double zmin,
                         double xmax, double ymax, double zmax,
                         int n_target, double radius, double mass,
                         unsigned seed, long max_trials);

/* G4-3 variant: min_center_lambda = min allowed d/(2R) between centers (>=1, 1=touching ok). */
int packing_generate_rsa_region_minlambda(double xmin, double ymin, double zmin,
                                double xmax, double ymax, double zmax,
                                int n_target, double radius, double mass,
                                unsigned seed, long max_trials,
                                double min_center_lambda,
                                PackingRegionFn inside, void *ctx,
                                long *n_generated, long *n_rejected);

/*
 * Dispatch entry. Structured uses nx=ny=nz=n_axis when method=STRUCTURED_SC;
 * for random methods, n_axis is ignored and n_target is used.
 */
int packing_generate(PackingMethod method,
                     double xmin, double ymin, double zmin,
                     double xmax, double ymax, double zmax,
                     int n_target, int n_axis,
                     double radius, double mass,
                     unsigned seed);

#endif /* PACKING_H */
