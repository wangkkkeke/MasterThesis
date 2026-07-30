#ifndef COUPLING_STEP_H
#define COUPLING_STEP_H

/*
 * Symbiotic Explicit Coupling Loop v2 — see CouplingAlgorithm_v2.md
 * Design frozen; default mode starts as LAG until J3/Cantilever/BR1 PASS,
 * then callers should set SYNC (and eventually flip library default).
 */

#define COUPLING_TIME_LAG  0
#define COUPLING_TIME_SYNC 1

void coupling_set_time_mode(int mode);
int  coupling_get_time_mode(void);

typedef void (*CouplingVoidFn)(void);
typedef void (*CouplingDampFn)(double alpha);

typedef struct CouplingWallOps {
    CouplingVoidFn advance;   /* optional; often done by driver already */
    CouplingVoidFn apply_fem; /* optional */
    CouplingVoidFn apply_dem; /* optional */
} CouplingWallOps;

/*
 * One symbiotic step. Does not advance proto_time.
 * wall may be NULL. damp_fn may be NULL.
 */
void coupling_step(const CouplingWallOps *wall,
                   CouplingDampFn damp_fn,
                   double damp_alpha);

#endif /* COUPLING_STEP_H */
