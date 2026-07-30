#ifndef INTERACTION_CONTACT_H
#define INTERACTION_CONTACT_H

#include "boundary_representation.h"
#include "interaction_result.h"

/*
 * ADR017/020 — Sphere–Boundary contact; emits Interaction Result only.
 */

typedef struct {
    int    candidate_count;
    int    contacts;
    double min_gap;
    double p10_gap;
    double mean_gap;
    double max_gap;
    double max_pen;
    double reaction;
    int    sample_n;
    int    sample_sphere_id[10];
    double sample_distance[10];
    double sample_radius[10];
    double sample_gap[10];
    double sample_normal_dot[10];
    int    sample_active[10];
    double threshold;

    /* VS-1.3 Geometry Closure */
    double face_y;
    int    nearest_sphere_id;
    double sphere_center_y;
    double sphere_radius_near;
    double sphere_surface_y;
    double computed_gap;
    double reconstructed_gap;
    double global_min_gap;
    int    gap_match;
} InteractionContactStats;

int interaction_contact_sphere_plane(const BoundaryPlaneRep *plane,
                                     InteractionResult *result,
                                     InteractionContactStats *stats);

int interaction_contact_sphere_plane_rep(const BoundaryPlaneRep *plane,
                                         const BoundarySphereRep *spheres,
                                         int n_sphere,
                                         InteractionResult *result,
                                         InteractionContactStats *stats);

#endif /* INTERACTION_CONTACT_H */
