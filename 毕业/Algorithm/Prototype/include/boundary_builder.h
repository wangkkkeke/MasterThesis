#ifndef BOUNDARY_BUILDER_H
#define BOUNDARY_BUILDER_H

#include "boundary_representation.h"

/*
 * ADR019 — build / sync Boundary Representation.
 * VS-1.5a: Candidate A (FREE DEM sphere surfaces) + rigid plates.
 * Round 2.1: Candidate B (FEM exterior surface nodes) + rigid plates.
 */

#define BOUNDARY_GEOM_DEM_SPHERE 0
#define BOUNDARY_GEOM_FEM_NODE   1

int boundary_builder_add_plane(BoundaryRepresentation *rep,
                               int boundary_id,
                               int body_id,
                               int normal_sign,
                               double face_y,
                               double x_lo,
                               double x_hi,
                               double kn,
                               double gap_tol);

void boundary_builder_sync_face_y(BoundaryRepresentation *rep,
                                  int boundary_id,
                                  double face_y);

/*
 * Candidate A: FREE DEM spheres within [x_lo, x_hi] (plate corridor).
 * boundary_id = BOUNDARY_SPHERE_ID_BASE + ordinal (contiguous).
 */
int boundary_builder_add_candidate_a_free_spheres(BoundaryRepresentation *rep,
                                                  int specimen_body_id,
                                                  double x_lo,
                                                  double x_hi);

/*
 * Candidate B: FEM exterior surface nodes (specimen tets) within [x_lo, x_hi].
 * Optional plate-neighborhood filter (Round 2.2 M-B):
 *   keep if |node_y| >= y_abs_min (Coverage region selection; not contact tuning).
 * Encoded as BoundarySphereRep (geom_source=FEM_NODE) for existing plane-contact
 * query interface; Contact still reads Representation only (ADR019).
 */
int boundary_builder_add_candidate_b_fem_exterior(BoundaryRepresentation *rep,
                                                   int specimen_body_id,
                                                   double x_lo,
                                                   double x_hi,
                                                   double y_abs_min,
                                                   double default_radius);

/* Sync sphere/node geometry from SoA into Representation (Contact reads rep only). */
void boundary_builder_sync_sphere_kinematics(BoundaryRepresentation *rep);

int boundary_builder_write_statistics_csv(const char *path,
                                          const BoundaryRepresentation *rep,
                                          int specimen_body_id);

#endif /* BOUNDARY_BUILDER_H */
