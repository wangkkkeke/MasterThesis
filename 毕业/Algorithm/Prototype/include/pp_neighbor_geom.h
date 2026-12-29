#ifndef PP_NEIGHBOR_GEOM_H
#define PP_NEIGHBOR_GEOM_H

#include "candidate_pair.h"

/*
 * ADR027 CAP-N′ — Geometric Neighbor (PP domain only).
 * Default OFF; does not replace legacy neighbor_search_all_pairs (CAP-N).
 * See docs/ADR027_CAP-N_Prime_Contact_Bond_Builder_Contract.md
 */

typedef enum {
    NEIGHBOR_GEOM_LAMBDA = 0,   /* lambda = dist/(Ri+Rj) <= geom_lambda_max */
    NEIGHBOR_GEOM_GAP_R    = 1, /* gap <= geom_gap_max_R * R_ref */
    NEIGHBOR_GEOM_TOUCH    = 2, /* gap <= geom_touch_eps */
    NEIGHBOR_GEOM_LAMBDA_RCUT = 3 /* lambda gate + optional rcut envelope */
} NeighborGeomKind;

typedef struct {
    NeighborGeomKind kind;
    double geom_rcut;          /* <=0: no rcut envelope */
    double geom_lambda_max;    /* NEIGHBOR_GEOM_LAMBDA* */
    double geom_gap_max_R;     /* k in gap <= k*R_ref for NEIGHBOR_GEOM_GAP_R */
    double geom_touch_eps;     /* NEIGHBOR_GEOM_TOUCH */
    double R_ref;              /* reference radius for GAP_R; <=0 → proto_sphere_radius */
    int free_free_only;        /* 1: skip pairs without at least two MOTION_FREE */
} NeighborGeomConfig;

/* Fill out with CAND_SRC_GEOM pairs only. Return 0 ok, -1 error. */
int neighbor_search_geom_pairs(CandidateList *out, const NeighborGeomConfig *cfg);

#endif /* PP_NEIGHBOR_GEOM_H */
