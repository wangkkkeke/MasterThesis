#ifndef BOUNDARY_REPRESENTATION_H
#define BOUNDARY_REPRESENTATION_H

/*
 * ADR019 — Boundary Representation (Target VS-1 / VS-1.5a).
 */

#define BOUNDARY_REP_MAX        8
#define BOUNDARY_SPHERE_ID_BASE 10000

typedef struct {
    int    boundary_id;
    int    body_id;
    int    normal_sign; /* -1 ceiling (top), +1 floor (bottom) */
    double face_y;
    double x_lo;
    double x_hi;
    double kn;
    double gap_tol;
} BoundaryPlaneRep;

typedef struct {
    int    boundary_id;
    int    body_id;
    int    sphere_id;   /* DEM sphere index, or FEM node index if geom_source=1 */
    int    geom_source; /* 0 = DEM sphere (Candidate A); 1 = FEM node (Candidate B) */
    double cx;
    double cy;
    double cz;
    double radius;
    double surface_area;
} BoundarySphereRep;

typedef struct {
    int n; /* plane count */
    BoundaryPlaneRep plane[BOUNDARY_REP_MAX];
    int n_sphere;
    BoundarySphereRep *sphere;
} BoundaryRepresentation;

void boundary_representation_init(BoundaryRepresentation *rep);
void boundary_representation_free(BoundaryRepresentation *rep);

int boundary_representation_write_csv(const char *path,
                                        const BoundaryRepresentation *rep);
int boundary_representation_compare(const BoundaryRepresentation *a,
                                    const BoundaryRepresentation *b,
                                    double tol);

#endif /* BOUNDARY_REPRESENTATION_H */
