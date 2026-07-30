#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "boundary_representation.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

void boundary_representation_init(BoundaryRepresentation *rep)
{
    if (!rep) return;
    rep->n = 0;
    rep->n_sphere = 0;
    rep->sphere = NULL;
}

void boundary_representation_free(BoundaryRepresentation *rep)
{
    if (!rep) return;
    free(rep->sphere);
    rep->sphere = NULL;
    rep->n_sphere = 0;
    rep->n = 0;
}

int boundary_representation_write_csv(const char *path,
                                        const BoundaryRepresentation *rep)
{
    FILE *fp;
    int i;

    if (!path || !rep) return -1;
    fp = fopen(path, "w");
    if (!fp) return -1;

    fprintf(fp,
            "entity_type,boundary_id,body_id,"
            "normal_sign,face_y,x_lo,x_hi,kn,gap_tol,"
            "sphere_id,cx,cy,cz,radius,surface_area,geom_source\n");

    for (i = 0; i < rep->n; ++i) {
        const BoundaryPlaneRep *p = &rep->plane[i];
        fprintf(fp,
                "plane,%d,%d,%d,%.16e,%.16e,%.16e,%.16e,%.16e,"
                ",,,,,,\n",
                p->boundary_id, p->body_id, p->normal_sign,
                p->face_y, p->x_lo, p->x_hi, p->kn, p->gap_tol);
    }

    for (i = 0; i < rep->n_sphere; ++i) {
        const BoundarySphereRep *s = &rep->sphere[i];
        fprintf(fp,
                "sphere,%d,%d,,,,,,,"
                "%d,%.16e,%.16e,%.16e,%.16e,%.16e,%d\n",
                s->boundary_id, s->body_id,
                s->sphere_id, s->cx, s->cy, s->cz, s->radius, s->surface_area,
                s->geom_source);
    }

    fclose(fp);
    return 0;
}

static int dbl_eq(double a, double b, double tol)
{
    return fabs(a - b) <= tol;
}

int boundary_representation_compare(const BoundaryRepresentation *a,
                                    const BoundaryRepresentation *b,
                                    double tol)
{
    int i;

    if (!a || !b) return -1;
    if (a->n != b->n || a->n_sphere != b->n_sphere) return 1;

    for (i = 0; i < a->n; ++i) {
        const BoundaryPlaneRep *pa = &a->plane[i];
        const BoundaryPlaneRep *pb = &b->plane[i];
        if (pa->boundary_id != pb->boundary_id || pa->body_id != pb->body_id
            || pa->normal_sign != pb->normal_sign
            || !dbl_eq(pa->face_y, pb->face_y, tol)
            || !dbl_eq(pa->x_lo, pb->x_lo, tol)
            || !dbl_eq(pa->x_hi, pb->x_hi, tol)
            || !dbl_eq(pa->kn, pb->kn, tol)
            || !dbl_eq(pa->gap_tol, pb->gap_tol, tol)) {
            return 1;
        }
    }

    for (i = 0; i < a->n_sphere; ++i) {
        const BoundarySphereRep *sa = &a->sphere[i];
        const BoundarySphereRep *sb = &b->sphere[i];
        if (sa->boundary_id != sb->boundary_id || sa->body_id != sb->body_id
            || sa->sphere_id != sb->sphere_id
            || !dbl_eq(sa->cx, sb->cx, tol)
            || !dbl_eq(sa->cy, sb->cy, tol)
            || !dbl_eq(sa->cz, sb->cz, tol)
            || !dbl_eq(sa->radius, sb->radius, tol)
            || !dbl_eq(sa->surface_area, sb->surface_area, tol)) {
            return 1;
        }
    }
    return 0;
}
