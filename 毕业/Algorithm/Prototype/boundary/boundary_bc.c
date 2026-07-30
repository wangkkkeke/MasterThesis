#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "boundary.h"

int boundary_alloc(BoundaryBC *bc, int n)
{
    if (!bc || n <= 0) {
        return -1;
    }
    memset(bc, 0, sizeof(*bc));
    bc->n = n;
    bc->kind = (int *)calloc((size_t)n, sizeof(int));
    bc->x0 = (double *)calloc((size_t)n, sizeof(double));
    bc->y0 = (double *)calloc((size_t)n, sizeof(double));
    bc->z0 = (double *)calloc((size_t)n, sizeof(double));
    bc->ux = (double *)calloc((size_t)n, sizeof(double));
    bc->uy = (double *)calloc((size_t)n, sizeof(double));
    bc->uz = (double *)calloc((size_t)n, sizeof(double));
    bc->vx = (double *)calloc((size_t)n, sizeof(double));
    bc->vy = (double *)calloc((size_t)n, sizeof(double));
    bc->vz = (double *)calloc((size_t)n, sizeof(double));
    if (!bc->kind || !bc->x0 || !bc->y0 || !bc->z0 ||
        !bc->ux || !bc->uy || !bc->uz ||
        !bc->vx || !bc->vy || !bc->vz) {
        boundary_free(bc);
        return -1;
    }
    return 0;
}

void boundary_free(BoundaryBC *bc)
{
    if (!bc) {
        return;
    }
    free(bc->kind);
    free(bc->x0);
    free(bc->y0);
    free(bc->z0);
    free(bc->ux);
    free(bc->uy);
    free(bc->uz);
    free(bc->vx);
    free(bc->vy);
    free(bc->vz);
    memset(bc, 0, sizeof(*bc));
}

void boundary_init_free_from_current(BoundaryBC *bc)
{
    int i;
    if (!bc) {
        return;
    }
    for (i = 0; i < bc->n && i < sphere_num; ++i) {
        bc->kind[i] = BC_FREE;
        bc->x0[i] = sphere_x[i];
        bc->y0[i] = sphere_y[i];
        bc->z0[i] = sphere_z[i];
        bc->ux[i] = bc->uy[i] = bc->uz[i] = 0.0;
        bc->vx[i] = bc->vy[i] = bc->vz[i] = 0.0;
    }
}

void boundary_sync_motion_mode(const BoundaryBC *bc)
{
    int i;
    if (!bc) {
        return;
    }
    for (i = 0; i < bc->n && i < sphere_num; ++i) {
        if (bc->kind[i] == BC_FREE) {
            sphere_motion_mode[i] = MOTION_FREE;
        } else {
            /* FIXED / PRESCRIBED_* — dem_step skips (not MOTION_FREE) */
            sphere_motion_mode[i] = MOTION_UNSET;
        }
    }
}

void boundary_apply(const BoundaryBC *bc, double dt)
{
    int i;
    if (!bc) {
        return;
    }
    for (i = 0; i < bc->n && i < sphere_num; ++i) {
        switch (bc->kind[i]) {
        case BC_FIXED:
            sphere_x[i] = bc->x0[i];
            sphere_y[i] = bc->y0[i];
            sphere_z[i] = bc->z0[i];
            sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
            break;
        case BC_PRESCRIBED_DISPLACEMENT:
            sphere_x[i] = bc->x0[i] + bc->ux[i];
            sphere_y[i] = bc->y0[i] + bc->uy[i];
            sphere_z[i] = bc->z0[i] + bc->uz[i];
            sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
            break;
        case BC_PRESCRIBED_VELOCITY:
            /* Reserved for G6-4+; update position by prescribed velocity. */
            sphere_x[i] += bc->vx[i] * dt;
            sphere_y[i] += bc->vy[i] * dt;
            sphere_z[i] += bc->vz[i] * dt;
            sphere_vx[i] = bc->vx[i];
            sphere_vy[i] = bc->vy[i];
            sphere_vz[i] = bc->vz[i];
            break;
        case BC_FREE:
        default:
            break;
        }
    }
}
