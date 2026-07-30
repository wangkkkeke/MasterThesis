#ifndef INTERACTION_ASSEMBLY_H
#define INTERACTION_ASSEMBLY_H

#include "boundary_representation.h"
#include "interaction_result.h"

/*
 * ADR021 — map Interaction Result to Solver DOF contributions.
 */

typedef struct {
    double reaction_by_boundary[BOUNDARY_REP_MAX];
    int    contacts_sphere;
    int    contacts_node;
} InteractionAssemblyStats;

void interaction_assembly_reset_stats(InteractionAssemblyStats *stats);

int interaction_assembly_apply(const InteractionResult *result,
                               InteractionAssemblyStats *stats);

#endif /* INTERACTION_ASSEMBLY_H */
