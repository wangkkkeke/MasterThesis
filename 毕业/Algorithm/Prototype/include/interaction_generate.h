#ifndef INTERACTION_GENERATE_H
#define INTERACTION_GENERATE_H

#include "boundary_representation.h"
#include "interaction_contact.h"
#include "interaction_result.h"

/*
 * Produce Interaction Result from Boundary Representation (Target VS-1).
 */

typedef struct {
    int contacts_dem_top;
    int contacts_dem_bot;
    double max_pen_dem_top;
    double max_pen_dem_bot;
    double reaction_top;
    double reaction_bot;
    InteractionContactStats top_diag;
    InteractionContactStats bot_diag;
} InteractionGenerateStats;

int interaction_generate_sphere_boundary(const BoundaryRepresentation *brep,
                                         InteractionResult *result,
                                         InteractionGenerateStats *stats);

#endif /* INTERACTION_GENERATE_H */
