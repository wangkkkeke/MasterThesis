#ifndef REGION_H
#define REGION_H

/*
 * Generic Region API (G4-3+)
 *
 * Packing Generator only calls: inside(x,y,z, ctx)
 * Concrete geometry is a Region implementation — not part of Packing core.
 *
 * Impls:
 *   RegionCylinder — G4-3 verification
 *   RegionTet      — G5-1 (wraps point_in_tet); Packing Generator unchanged
 */

#include "packing.h" /* PackingRegionFn */

typedef struct {
    double cx, cy;   /* axis in XY */
    double radius;   /* cylinder radius */
    double z0, z1;   /* inclusive height range */
} RegionCylinder;

typedef struct {
    double x1, y1, z1;
    double x2, y2, z2;
    double x3, y3, z3;
    double x4, y4, z4;
} RegionTet;

/* Return 1 if point is inside cylinder (solid), else 0. */
int region_cylinder_inside(double x, double y, double z, void *ctx);

void region_cylinder_bbox(const RegionCylinder *c,
                          double *xmin, double *ymin, double *zmin,
                          double *xmax, double *ymax, double *zmax);

/* G5-1: RegionTet::inside — closed tet under same tol as point_in_tet */
int region_tet_inside(double x, double y, double z, void *ctx);

void region_tet_bbox(const RegionTet *t,
                     double *xmin, double *ymin, double *zmin,
                     double *xmax, double *ymax, double *zmax);

#endif /* REGION_H */
