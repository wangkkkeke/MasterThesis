#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "boundary_builder.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int boundary_builder_add_plane(BoundaryRepresentation *rep,
                               int boundary_id,
                               int body_id,
                               int normal_sign,
                               double face_y,
                               double x_lo,
                               double x_hi,
                               double kn,
                               double gap_tol)
{
    BoundaryPlaneRep *p;

    if (!rep || rep->n >= BOUNDARY_REP_MAX) return -1;
    p = &rep->plane[rep->n];
    p->boundary_id = boundary_id;
    p->body_id = body_id;
    p->normal_sign = normal_sign;
    p->face_y = face_y;
    p->x_lo = x_lo;
    p->x_hi = x_hi;
    p->kn = kn;
    p->gap_tol = gap_tol;
    rep->n++;
    return 0;
}

void boundary_builder_sync_face_y(BoundaryRepresentation *rep,
                                  int boundary_id,
                                  double face_y)
{
    int i;

    if (!rep) return;
    for (i = 0; i < rep->n; ++i) {
        if (rep->plane[i].boundary_id == boundary_id) {
            rep->plane[i].face_y = face_y;
            return;
        }
    }
}

int boundary_builder_add_candidate_a_free_spheres(BoundaryRepresentation *rep,
                                                  int specimen_body_id,
                                                  double x_lo,
                                                  double x_hi)
{
    int i;
    int count = 0;
    BoundarySphereRep *buf;

    if (!rep || specimen_body_id < 0) return -1;

    free(rep->sphere);
    rep->sphere = NULL;
    rep->n_sphere = 0;

    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        if (sphere_x[i] < x_lo || sphere_x[i] > x_hi) continue;
        count++;
    }
    if (count <= 0) return 0;

    buf = (BoundarySphereRep *)calloc((size_t)count, sizeof(BoundarySphereRep));
    if (!buf) return -1;

    count = 0;
    for (i = 0; i < sphere_num; ++i) {
        double R, area;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        if (sphere_x[i] < x_lo || sphere_x[i] > x_hi) continue;

        R = sphere_radius[i];
        area = 4.0 * M_PI * R * R;
        buf[count].boundary_id = BOUNDARY_SPHERE_ID_BASE + count;
        buf[count].body_id = specimen_body_id;
        buf[count].sphere_id = i;
        buf[count].geom_source = BOUNDARY_GEOM_DEM_SPHERE;
        buf[count].cx = sphere_x[i];
        buf[count].cy = sphere_y[i];
        buf[count].cz = sphere_z[i];
        buf[count].radius = R;
        buf[count].surface_area = area;
        count++;
    }

    rep->sphere = buf;
    rep->n_sphere = count;
    return 0;
}

typedef struct {
    int a, b, c;
} FaceKey3;

static int face_key_cmp(const void *pa, const void *pb)
{
    const FaceKey3 *fa = (const FaceKey3 *)pa;
    const FaceKey3 *fb = (const FaceKey3 *)pb;
    if (fa->a != fb->a) return fa->a - fb->a;
    if (fa->b != fb->b) return fa->b - fb->b;
    return fa->c - fb->c;
}

static void face_key_sort3(int *n0, int *n1, int *n2)
{
    int t;
    if (*n0 > *n1) { t = *n0; *n0 = *n1; *n1 = t; }
    if (*n1 > *n2) { t = *n1; *n1 = *n2; *n2 = t; }
    if (*n0 > *n1) { t = *n0; *n0 = *n1; *n1 = t; }
}

int boundary_builder_add_candidate_b_fem_exterior(BoundaryRepresentation *rep,
                                                   int specimen_body_id,
                                                   double x_lo,
                                                   double x_hi,
                                                   double y_abs_min,
                                                   double default_radius)
{
    FaceKey3 *faces = NULL;
    int *mark = NULL;
    int nface = 0;
    int i, j, count = 0;
    BoundarySphereRep *buf;
    double R;

    if (!rep || specimen_body_id < 0 || tet_num <= 0 || node_num <= 0) return -1;

    free(rep->sphere);
    rep->sphere = NULL;
    rep->n_sphere = 0;

    faces = (FaceKey3 *)malloc((size_t)tet_num * 4u * sizeof(FaceKey3));
    if (!faces) return -1;

    for (i = 0; i < tet_num; ++i) {
        int n[4];
        int f;
        n[0] = tet_node1[i];
        n[1] = tet_node2[i];
        n[2] = tet_node3[i];
        n[3] = tet_node4[i];
        for (f = 0; f < 4; ++f) {
            int a = n[(f + 1) % 4];
            int b = n[(f + 2) % 4];
            int c = n[(f + 3) % 4];
            face_key_sort3(&a, &b, &c);
            faces[nface].a = a;
            faces[nface].b = b;
            faces[nface].c = c;
            nface++;
        }
    }

    qsort(faces, (size_t)nface, sizeof(FaceKey3), face_key_cmp);

    mark = (int *)calloc((size_t)node_num, sizeof(int));
    if (!mark) {
        free(faces);
        return -1;
    }

    i = 0;
    while (i < nface) {
        int j0 = i;
        while (i < nface
               && faces[i].a == faces[j0].a
               && faces[i].b == faces[j0].b
               && faces[i].c == faces[j0].c)
            i++;
        if (i - j0 == 1) {
            /* exterior face */
            mark[faces[j0].a] = 1;
            mark[faces[j0].b] = 1;
            mark[faces[j0].c] = 1;
        }
    }
    free(faces);

    R = (default_radius > 0.0) ? default_radius : 1.0e-4;
    for (i = 0; i < node_num; ++i) {
        if (!mark[i]) continue;
        if (node_x[i] < x_lo || node_x[i] > x_hi) continue;
        /* Round 2.2 M-B: plate-neighborhood coverage filter */
        if (y_abs_min > 0.0 && fabs(node_y[i]) < y_abs_min) continue;
        count++;
    }
    if (count <= 0) {
        free(mark);
        return 0;
    }

    buf = (BoundarySphereRep *)calloc((size_t)count, sizeof(BoundarySphereRep));
    if (!buf) {
        free(mark);
        return -1;
    }

    j = 0;
    for (i = 0; i < node_num; ++i) {
        if (!mark[i]) continue;
        if (node_x[i] < x_lo || node_x[i] > x_hi) continue;
        if (y_abs_min > 0.0 && fabs(node_y[i]) < y_abs_min) continue;
        buf[j].boundary_id = BOUNDARY_SPHERE_ID_BASE + j;
        buf[j].body_id = specimen_body_id;
        buf[j].sphere_id = i; /* node id */
        buf[j].geom_source = BOUNDARY_GEOM_FEM_NODE;
        buf[j].cx = node_x[i];
        buf[j].cy = node_y[i];
        buf[j].cz = node_z[i];
        buf[j].radius = R;
        buf[j].surface_area = 4.0 * M_PI * R * R;
        j++;
    }
    free(mark);

    rep->sphere = buf;
    rep->n_sphere = j;
    return 0;
}

void boundary_builder_sync_sphere_kinematics(BoundaryRepresentation *rep)
{
    int i;

    if (!rep || !rep->sphere) return;
    for (i = 0; i < rep->n_sphere; ++i) {
        BoundarySphereRep *s = &rep->sphere[i];
        if (s->geom_source == BOUNDARY_GEOM_FEM_NODE) {
            int nid = s->sphere_id;
            if (nid < 0 || nid >= node_num) continue;
            s->cx = node_x[nid];
            s->cy = node_y[nid];
            s->cz = node_z[nid];
            s->surface_area = 4.0 * M_PI * s->radius * s->radius;
        } else {
            int sid = s->sphere_id;
            if (sid < 0 || sid >= sphere_num) continue;
            s->cx = sphere_x[sid];
            s->cy = sphere_y[sid];
            s->cz = sphere_z[sid];
            s->radius = sphere_radius[sid];
            s->surface_area = 4.0 * M_PI * s->radius * s->radius;
        }
    }
}

int boundary_builder_write_statistics_csv(const char *path,
                                          const BoundaryRepresentation *rep,
                                          int specimen_body_id)
{
    FILE *fp;
    int i;
    double ymin = 1.0e100, ymax = -1.0e100;
    double xmin = 1.0e100, xmax = -1.0e100;
    double area_sum = 0.0;

    if (!path || !rep) return -1;
    fp = fopen(path, "w");
    if (!fp) return -1;

    for (i = 0; i < rep->n_sphere; ++i) {
        const BoundarySphereRep *s = &rep->sphere[i];
        double ylo = s->cy - s->radius;
        double yhi = s->cy + s->radius;
        if (s->cx < xmin) xmin = s->cx;
        if (s->cx > xmax) xmax = s->cx;
        if (ylo < ymin) ymin = ylo;
        if (yhi > ymax) ymax = yhi;
        area_sum += s->surface_area;
    }

    fprintf(fp, "metric,value\n");
    fprintf(fp, "specimen_body_id,%d\n", specimen_body_id);
    fprintf(fp, "plane_count,%d\n", rep->n);
    fprintf(fp, "sphere_count,%d\n", rep->n_sphere);
    fprintf(fp, "boundary_count,%d\n", rep->n + rep->n_sphere);
    fprintf(fp, "bbox_xmin,%.16e\n", rep->n_sphere ? xmin : 0.0);
    fprintf(fp, "bbox_xmax,%.16e\n", rep->n_sphere ? xmax : 0.0);
    fprintf(fp, "bbox_ymin,%.16e\n", rep->n_sphere ? ymin : 0.0);
    fprintf(fp, "bbox_ymax,%.16e\n", rep->n_sphere ? ymax : 0.0);
    fprintf(fp, "sphere_surface_area_sum,%.16e\n", area_sum);
    if (rep->n_sphere > 0 && rep->sphere
        && rep->sphere[0].geom_source == BOUNDARY_GEOM_FEM_NODE)
        fprintf(fp, "coverage_strategy,Candidate_B_FEM_exterior_MB\n");
    else
        fprintf(fp, "coverage_strategy,Candidate_A_FREE_DEM_spheres\n");
    fclose(fp);
    return 0;
}
