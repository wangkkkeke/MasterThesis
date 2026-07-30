#ifndef REGION_INACTIVE_H
#define REGION_INACTIVE_H

#include "region.h"

/*
 * G5-2 — Inactive Tet Region (DEM partition filter)
 *
 * REGION_DEM <=> Inactive Tet (ADR007 / architecture).
 * Collect ids from tet_region; optional composite inside() = OR over those tets.
 * No Host / Packing / Solver in this stage.
 */

/* Scan tet_region; write DEM tet ids into out_ids. Returns 0 on success. */
int region_collect_inactive_tets(int *out_ids, int cap, int *n_out);

/*
 * Composite region: ctx points to RegionInactiveTets.
 * inside = 1 if point lies in any listed tet (closed, same tol as RegionTet).
 */
typedef struct {
    int *tet_ids;
    int n;
} RegionInactiveTets;

int region_inactive_inside(double x, double y, double z, void *ctx);

/* Fill RegionTet from mesh soa for tet id (helper for tests / later G5). */
int region_tet_from_mesh(int tet_id, RegionTet *out);

#endif
