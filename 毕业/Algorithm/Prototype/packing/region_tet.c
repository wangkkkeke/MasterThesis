#include <stdio.h>

#include "proto_api.h"
#include "region.h"

/*
 * G5-1 — RegionTet::inside
 * Thin wrapper: Packing / Host call PackingRegionFn only.
 * Boundary (face / edge / vertex) = inside, same eps as point_in_tet.
 */
int region_tet_inside(double x, double y, double z, void *ctx)
{
    const RegionTet *t;

    if (ctx == 0) {
        return 0;
    }
    t = (const RegionTet *)ctx;
    return point_in_tet(x, y, z,
                        t->x1, t->y1, t->z1,
                        t->x2, t->y2, t->z2,
                        t->x3, t->y3, t->z3,
                        t->x4, t->y4, t->z4);
}

static double dmin4(double a, double b, double c, double d)
{
    double m = a;
    if (b < m) m = b;
    if (c < m) m = c;
    if (d < m) m = d;
    return m;
}

static double dmax4(double a, double b, double c, double d)
{
    double m = a;
    if (b > m) m = b;
    if (c > m) m = c;
    if (d > m) m = d;
    return m;
}

void region_tet_bbox(const RegionTet *t,
                     double *xmin, double *ymin, double *zmin,
                     double *xmax, double *ymax, double *zmax)
{
    if (t == 0) {
        return;
    }
    *xmin = dmin4(t->x1, t->x2, t->x3, t->x4);
    *xmax = dmax4(t->x1, t->x2, t->x3, t->x4);
    *ymin = dmin4(t->y1, t->y2, t->y3, t->y4);
    *ymax = dmax4(t->y1, t->y2, t->y3, t->y4);
    *zmin = dmin4(t->z1, t->z2, t->z3, t->z4);
    *zmax = dmax4(t->z1, t->z2, t->z3, t->z4);
}
