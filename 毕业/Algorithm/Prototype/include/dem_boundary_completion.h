#ifndef DEM_BOUNDARY_COMPLETION_H
#define DEM_BOUNDARY_COMPLETION_H

#include "contact_wall.h"  /* reuse WallProfileFn: double f(x,z,ctx) */

/*
 * Boundary Completion -- Geometry Preprocessing layer.
 *
 * Sits strictly between Sphere Generator and Host Search:
 *   Sphere Generator (SC/FCC/Random) -> [Boundary Completion] -> Host
 *   Search -> Classify -> Bond Search -> ...
 *
 * Problem it solves: any regular/random packing generator quantizes sphere
 * centers onto its own lattice/sampling, so the outermost row of Free
 * spheres is generically recessed from an analytic boundary surface (a
 * disc arc, a platen profile, ...) by an amount on the order of one
 * sphere radius -- this is NOT a numerical/floating-point gap, it is a
 * genuine geometric gap. See BR1.2 Phase A (docs/RegressionNotes.md) for
 * the measured 0.6R gap that motivated this module.
 *
 * Design principles (frozen):
 *   1. Geometry Preprocessing only -- runs once, before Host Search.
 *      Never touches the packing algorithm and never repositions any
 *      existing sphere.
 *   2. Projection, not resampling: candidates are found by scanning the
 *      EXISTING packing's own spheres, not by independently sampling a
 *      fixed lateral grid. For each existing sphere that is the locally
 *      outermost one in its column (smallest gap to the boundary among
 *      spheres within column_tol of its x), if its gap exceeds
 *      skip_gap_tol, ONE new sphere is inserted directly above/below it
 *      (same x,z) snapped onto the boundary surface. This guarantees the
 *      new sphere sits within one packing spacing of an existing sphere,
 *      so it can always bond into the network -- and guarantees it came
 *      from "completing" the real outer layer, not from an unrelated
 *      independent sampling grid.
 *   3. If the outermost sphere in a column already has gap <=
 *      skip_gap_tol, nothing is inserted for that column (idempotent --
 *      a well-packed boundary is left untouched).
 *   4. Inserted spheres are ordinary Free spheres (MOTION_UNSET /
 *      REGION_UNSET / HOST_INVALID, exactly like the generator's own
 *      output). No new Sphere kind, no new Bond kind. Host Search, Sphere
 *      Classify, and Bond Search process them exactly like any other
 *      sphere -- Boundary Completion has zero special-case footprint
 *      downstream.
 *   5. Reusable across Benchmarks and across Packing types (SC/FCC/
 *      Random): parameterized purely by a boundary profile function +
 *      the existing packing's own spheres, not by anything
 *      Brazilian-specific or SC-specific.
 */

/* Runs Boundary Completion for one boundary surface, by projecting from
 * the existing packing's own outermost spheres (see design principle #2
 * above) -- does NOT resample an independent lateral grid.
 *   profile, profile_ctx : boundary surface y0(x,z), same convention as
 *                           WallContact (see contact_wall.h).
 *   normal_sign           : +1 particles must stay ABOVE the surface
 *                            (surface is a floor, sphere's bottom touches);
 *                           -1 particles must stay BELOW the surface
 *                            (surface is a ceiling, sphere's top touches).
 *   x_lo, x_hi             : range of existing spheres to consider.
 *   column_tol             : two existing spheres are considered to be in
 *                            the same "column" (competing for the same
 *                            outermost-projection slot) if |dx| <=
 *                            column_tol. Typically ~0.5 * packing spacing.
 *   R, mass                : radius/mass for inserted spheres (typically
 *                            proto_sphere_radius / proto_sphere_mass).
 *   skip_gap_tol           : if a column's outermost existing sphere
 *                            already has gap <= this value, skip that
 *                            column (numerical tolerance, not a geometric
 *                            parameter -- keep this small, e.g. 1e-6*R).
 *   out_added              : if non-NULL, receives the number of spheres
 *                            inserted.
 *
 * Only spheres present in the SoA arrays at call time are treated as
 * "existing" (i.e. eligible projection sources); spheres inserted by this
 * same call are never themselves used as projection sources.
 *
 * Returns 0 on success, -1 if sphere capacity would be exceeded.
 */
int dem_boundary_complete(WallProfileFn profile, void *profile_ctx,
                           int normal_sign, double x_lo, double x_hi,
                           double column_tol,
                           double R, double mass, double skip_gap_tol,
                           int *out_added);

/* Diagnostic only: scans existing Free spheres in [x_lo,x_hi] and returns
 * the minimum gap to the given boundary surface (does not insert
 * anything). Returns +HUGE_VAL if no Free sphere is in range. */
double dem_boundary_min_gap(WallProfileFn profile, void *profile_ctx,
                             int normal_sign, double x_lo, double x_hi);

#endif /* DEM_BOUNDARY_COMPLETION_H */
