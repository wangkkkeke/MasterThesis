#ifndef SPHERE_PROXY_LAYER_H
#define SPHERE_PROXY_LAYER_H

#include "geometry_mask.h"

/*
 * ADR025 Stage-3 min — Proxy Layer from Geometry Mask (S1).
 * Does not invent spheres; only rewrites motion_mode + region after
 * host tet / N* already set. DELETE-only packing must run first.
 *
 * Rule (min layer, not "exactly one row" locked forever):
 *   INTERFACE zone              -> PROXY (needs hostTet)
 *   DEM and |band_s| >= half_w - shell_w  -> PROXY (needs hostTet)
 *   DEM and |band_s| <  half_w - shell_w  -> FREE
 *   no host when would be PROXY -> leave FREE, counted as fail candidate
 *
 * shell_w <= 0 uses default 0.5 * half_width (clamped).
 * Returns 0 ok, -1 if invalid mask or zero spheres.
 */
int sphere_apply_proxy_layer_from_mask(const GeometryMask *m, double shell_w,
                                       int *out_n_proxy, int *out_n_free,
                                       int *out_proxy_without_host);

/*
 * Strategy A (full-disk spheres kept):
 *   DEM core (|s| < half_width - shell) → FREE
 *   DEM rim + INTERFACE + FAR_FEM       → PROXY (needs hostTet)
 * Differs from ADR025 strip pack where FAR spheres are deleted.
 */
int sphere_apply_strategy_a_from_mask(const GeometryMask *m, double shell_w,
                                      int *out_n_proxy, int *out_n_free,
                                      int *out_proxy_without_host);

#endif /* SPHERE_PROXY_LAYER_H */
