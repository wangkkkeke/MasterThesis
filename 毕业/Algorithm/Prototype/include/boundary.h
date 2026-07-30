#ifndef BOUNDARY_H
#define BOUNDARY_H

/*
 * Boundary-Controlled DEM conditions (G6-3+).
 * Independent of Packing / Bond / FEM — applied around dem_step.
 *
 * BC kinds:
 *   BC_FREE                     — MOTION_FREE, integrated by dem_step
 *   BC_FIXED                    — pinned to reference (x0,y0,z0)
 *   BC_PRESCRIBED_DISPLACEMENT  — x = x0 + u(t)
 *   BC_PRESCRIBED_VELOCITY      — reserved: x += v * dt (not used in G6-3)
 */
#define BC_FREE                    0
#define BC_FIXED                   1
#define BC_PRESCRIBED_DISPLACEMENT 2
#define BC_PRESCRIBED_VELOCITY     3

typedef struct {
    int   *kind;   /* per-sphere BC_* */
    double *x0, *y0, *z0;
    double *ux, *uy, *uz; /* prescribed displacement (relative to ref) */
    double *vx, *vy, *vz; /* prescribed velocity */
    int n;
} BoundaryBC;

/* Allocate / free per-sphere BC arrays for n spheres. */
int  boundary_alloc(BoundaryBC *bc, int n);
void boundary_free(BoundaryBC *bc);

/* Default all FREE; copy current positions into reference. */
void boundary_init_free_from_current(BoundaryBC *bc);

/* Sync sphere_motion_mode for dem_step (FREE→MOTION_FREE, else MOTION_UNSET). */
void boundary_sync_motion_mode(const BoundaryBC *bc);

/*
 * Apply kinematic BCs to sphere positions/velocities.
 * Call before force compute and again after dem_step (re-pin).
 * dt used only for PRESCRIBED_VELOCITY.
 */
void boundary_apply(const BoundaryBC *bc, double dt);

#endif /* BOUNDARY_H */
