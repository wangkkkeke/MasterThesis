#include <math.h>
#include <stdio.h>

#include "region.h"

int region_cylinder_inside(double x, double y, double z, void *ctx)
{
    const RegionCylinder *c;
    double dx, dy, rr;

    if (ctx == 0) {
        return 0;
    }
    c = (const RegionCylinder *)ctx;
    if (z < c->z0 || z > c->z1) {
        return 0;
    }
    dx = x - c->cx;
    dy = y - c->cy;
    rr = c->radius * c->radius;
    return (dx * dx + dy * dy) <= rr + 1.0e-15;
}

void region_cylinder_bbox(const RegionCylinder *c,
                          double *xmin, double *ymin, double *zmin,
                          double *xmax, double *ymax, double *zmax)
{
    if (c == 0) {
        return;
    }
    *xmin = c->cx - c->radius;
    *xmax = c->cx + c->radius;
    *ymin = c->cy - c->radius;
    *ymax = c->cy + c->radius;
    *zmin = c->z0;
    *zmax = c->z1;
}
