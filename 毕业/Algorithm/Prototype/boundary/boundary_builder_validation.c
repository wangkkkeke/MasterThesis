#include <math.h>
#include <stdio.h>
#include <string.h>

#include "proto_api.h"
#include "boundary_builder.h"
#include "boundary_builder_validation.h"

static int body_seen(int id, const int *ids, int n)
{
    int i;
    for (i = 0; i < n; ++i)
        if (ids[i] == id) return 1;
    return 0;
}

int boundary_builder_validate_g1(const BoundaryRepresentation *rep,
                                 BoundaryBuilderValidation *out)
{
    int i;
    int bodies[16];
    int n_bodies = 0;
    int ids[65536];
    int n_ids = 0;
    int sphere_contig = 1;

    if (!rep || !out) return -1;
    memset(out, 0, sizeof(*out));

    out->plane_count = rep->n;
    out->sphere_count = rep->n_sphere;
    out->boundary_count = rep->n + rep->n_sphere;

    if (out->boundary_count <= 0) {
        snprintf(out->g1_note, sizeof(out->g1_note),
                 "boundary_count=0");
        out->g1_pass = 0;
        return 0;
    }

    for (i = 0; i < rep->n; ++i) {
        int bid = rep->plane[i].body_id;
        int bnd = rep->plane[i].boundary_id;
        if (!body_seen(bid, bodies, n_bodies))
            bodies[n_bodies++] = bid;
        ids[n_ids++] = bnd;
    }

    for (i = 0; i < rep->n_sphere; ++i) {
        int bid = rep->sphere[i].body_id;
        int bnd = rep->sphere[i].boundary_id;
        int expect = BOUNDARY_SPHERE_ID_BASE + i;
        if (!body_seen(bid, bodies, n_bodies))
            bodies[n_bodies++] = bid;
        ids[n_ids++] = bnd;
        if (bnd != expect) sphere_contig = 0;
    }

    out->body_count = n_bodies;
    out->sphere_id_contiguous = sphere_contig;

    for (i = 0; i < n_ids; ++i) {
        int j;
        for (j = i + 1; j < n_ids; ++j) {
            if (ids[i] == ids[j]) {
                out->boundary_id_unique = 0;
                snprintf(out->g1_note, sizeof(out->g1_note),
                         "duplicate boundary_id=%d", ids[i]);
                out->g1_pass = 0;
                return 0;
            }
        }
    }
    out->boundary_id_unique = 1;

    out->g1_pass = (out->boundary_count > 0
                    && out->body_count > 0
                    && out->boundary_id_unique
                    && out->sphere_id_contiguous);
    if (out->g1_pass) {
        snprintf(out->g1_note, sizeof(out->g1_note),
                 "boundary_count=%d body_count=%d ids_unique=1 sphere_ids_contiguous=1",
                 out->boundary_count, out->body_count);
    } else if (!out->sphere_id_contiguous) {
        snprintf(out->g1_note, sizeof(out->g1_note),
                 "sphere boundary_id not contiguous from %d",
                 BOUNDARY_SPHERE_ID_BASE);
    }
    return 0;
}

int boundary_builder_validate_g2(const BoundaryRepresentation *rep,
                                   double tol,
                                   BoundaryBuilderValidation *out)
{
    int i;
    double max_err = 0.0;

    if (!rep || !out) return -1;
    if (tol <= 0.0) tol = 1.0e-12;

    for (i = 0; i < rep->n_sphere; ++i) {
        const BoundarySphereRep *s = &rep->sphere[i];
        int sid = s->sphere_id;
        double err, area_expect;

        if (s->geom_source == BOUNDARY_GEOM_FEM_NODE) {
            if (sid < 0 || sid >= node_num) {
                snprintf(out->g2_note, sizeof(out->g2_note),
                         "invalid node_id=%d", sid);
                out->g2_pass = 0;
                out->geom_max_abs_err = max_err;
                return 0;
            }
            err = fabs(s->cx - node_x[sid]); if (err > max_err) max_err = err;
            err = fabs(s->cy - node_y[sid]); if (err > max_err) max_err = err;
            err = fabs(s->cz - node_z[sid]); if (err > max_err) max_err = err;
        } else {
            if (sid < 0 || sid >= sphere_num) {
                snprintf(out->g2_note, sizeof(out->g2_note),
                         "invalid sphere_id=%d", sid);
                out->g2_pass = 0;
                out->geom_max_abs_err = max_err;
                return 0;
            }
            if (sphere_motion_mode[sid] != MOTION_FREE) {
                snprintf(out->g2_note, sizeof(out->g2_note),
                         "sphere_id=%d not FREE", sid);
                out->g2_pass = 0;
                out->geom_max_abs_err = max_err;
                return 0;
            }
            err = fabs(s->cx - sphere_x[sid]); if (err > max_err) max_err = err;
            err = fabs(s->cy - sphere_y[sid]); if (err > max_err) max_err = err;
            err = fabs(s->cz - sphere_z[sid]); if (err > max_err) max_err = err;
            err = fabs(s->radius - sphere_radius[sid]); if (err > max_err) max_err = err;
        }

        area_expect = 4.0 * 3.14159265358979323846 * s->radius * s->radius;
        err = fabs(s->surface_area - area_expect);
        if (err > max_err) max_err = err;

        if (max_err > tol) {
            snprintf(out->g2_note, sizeof(out->g2_note),
                     "geom mismatch id=%d geom_source=%d max_err=%.3e tol=%.3e",
                     sid, s->geom_source, max_err, tol);
            out->g2_pass = 0;
            out->geom_max_abs_err = max_err;
            return 0;
        }
    }

    out->geom_max_abs_err = max_err;
    out->g2_pass = 1;
    snprintf(out->g2_note, sizeof(out->g2_note),
             "rep geom match source SoA max_err=%.3e", max_err);
    return 0;
}

int boundary_builder_validate_g3(const BoundaryRepresentation *a,
                                   const BoundaryRepresentation *b,
                                   double tol,
                                   BoundaryBuilderValidation *out)
{
    int cmp;

    if (!a || !b || !out) return -1;
    if (tol <= 0.0) tol = 1.0e-12;

    cmp = boundary_representation_compare(a, b, tol);
    if (cmp == 0) {
        out->g3_pass = 1;
        snprintf(out->g3_note, sizeof(out->g3_note),
                 "two runs identical within tol=%.3e", tol);
    } else {
        out->g3_pass = 0;
        snprintf(out->g3_note, sizeof(out->g3_note),
                 "determinism fail cmp=%d tol=%.3e", cmp, tol);
    }
    return 0;
}

int boundary_builder_validation_write_csv(const char *path,
                                          const BoundaryBuilderValidation *v)
{
    FILE *fp;

    if (!path || !v) return -1;
    fp = fopen(path, "w");
    if (!fp) return -1;

    fprintf(fp, "gate,status,detail\n");
    fprintf(fp, "G1_Completeness,%s,%s\n",
            v->g1_pass ? "PASS" : "FAIL", v->g1_note);
    fprintf(fp, "G2_Geometry_Consistency,%s,%s\n",
            v->g2_pass ? "PASS" : "FAIL", v->g2_note);
    fprintf(fp, "G3_Determinism,%s,%s\n",
            v->g3_pass ? "PASS" : "FAIL", v->g3_note);
    fprintf(fp, "boundary_count,%d,\n", v->boundary_count);
    fprintf(fp, "plane_count,%d,\n", v->plane_count);
    fprintf(fp, "sphere_count,%d,\n", v->sphere_count);
    fprintf(fp, "body_count,%d,\n", v->body_count);
    fprintf(fp, "geom_max_abs_err,%.16e,\n", v->geom_max_abs_err);
    fclose(fp);
    return 0;
}
