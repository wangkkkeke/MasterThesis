#ifndef BOUNDARY_BUILDER_VALIDATION_H
#define BOUNDARY_BUILDER_VALIDATION_H

#include "boundary_representation.h"

typedef struct {
    int    g1_pass;
    int    g2_pass;
    int    g3_pass;
    int    boundary_count;
    int    plane_count;
    int    sphere_count;
    int    body_count;
    int    boundary_id_unique;
    int    sphere_id_contiguous;
    double geom_max_abs_err;
    char   g1_note[160];
    char   g2_note[160];
    char   g3_note[160];
} BoundaryBuilderValidation;

int boundary_builder_validate_g1(const BoundaryRepresentation *rep,
                                 BoundaryBuilderValidation *out);
int boundary_builder_validate_g2(const BoundaryRepresentation *rep,
                                   double tol,
                                   BoundaryBuilderValidation *out);
int boundary_builder_validate_g3(const BoundaryRepresentation *a,
                                   const BoundaryRepresentation *b,
                                   double tol,
                                   BoundaryBuilderValidation *out);

int boundary_builder_validation_write_csv(const char *path,
                                          const BoundaryBuilderValidation *v);

#endif /* BOUNDARY_BUILDER_VALIDATION_H */
