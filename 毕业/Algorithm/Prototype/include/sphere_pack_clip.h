#ifndef SPHERE_PACK_CLIP_H
#define SPHERE_PACK_CLIP_H

#include "geometry_extractor.h"
#include "geometry_mask.h"

/*
 * ADR024 particle layer: Generator + Clip (DELETE only).
 * Scheme plug-in ready; first scheme = SC.
 * ADR025 Stage 2.5: mask-zone clip (far-field no sphere).
 */

#define PACK_SCHEME_SC  0

/* SC in packing box, centers inset by R; spacing default 2R if <=0.
 * Sets sphere_num. Motion UNSET until classify. Returns 0/-1. */
int sphere_generate_in_box(const PackingBox *box, double R, double mass,
                           double spacing, int scheme);

/*
 * Strategy A / G0 only: origin-symmetric SC on a disk.
 * x = cx + ix*sp (includes x=0); y = cy + (iy+1/2)*sp so polar rows
 * sit at ±(Rd-R) when that half-step lands on the lattice.
 * Does not change generate_in_box (strip / Strategy B). Returns 0/-1.
 */
int sphere_generate_disk_sc_ymid(double cx, double cy, double Rd,
                                 double R, double mass, double spacing);

/*
 * A-2 polar topology: DELETE SC particles in the DEM polar band
 * (|y|>=y_polar and |x|<=x_half), then refill with a same-R hexagonal
 * lattice (NN spacing = packing spacing). Does not change rcut.
 * Returns 0/-1. Overlap vs remaining SC/FEM is rejected per candidate.
 */
int sphere_polar_hex_refill(double cx, double cy, double Rd, double R,
                            double mass, double spacing,
                            double y_polar, double x_half);

/*
 * L1NET-C: DELETE all particles in the DEM strip (|x-cx|<=x_half),
 * then refill with same-R triangular (hex packing) lattice, NN spacing.
 * Outermost DEM rows sit at y = cy +/- (Rd-R) for polar plate contact.
 * Overlap vs remaining FEM-side particles uses (R+Rj). Returns 0/-1.
 */
int sphere_dem_band_hex_refill(double cx, double cy, double Rd, double R,
                               double mass, double spacing, double x_half);

/*
 * L1 (BPM line): random dense, non-uniform radii on a 2D disk.
 * Unit radii r_i ~ U[R_min,R_max] are frozen; a single global scale s sets
 * R_i = s*r_i. Densification is an O'Hern frictionless soft-sphere jam
 * followed by a hard-sphere projection, so the accepted state is jammed to
 * within ds_tol instead of carrying a uniform artificial gap. Centers stay
 * inset by R.
 * Generates particles only — no bonds, no direction-dependent construction.
 */
typedef struct RandDensePackConfig {
    double cx, cy;      /* disk center */
    double Rd;          /* disk radius */
    double R_min;       /* unit-radius sampling range */
    double R_max;
    double rho;         /* material density */
    double thickness;   /* quasi-2D thickness used for mass */
    double phi_target;  /* sets N; achieved fraction follows s_final */
    unsigned int seed;
    double relax;       /* push-apart relaxation factor; <=0 => 1.0 */
    double sep_eps;     /* required relative separation; <=0 => 1e-9 */
    double s_start;     /* initial global radius scale */
    double ds_init;     /* initial expansion step */
    double ds_tol;      /* stop when the step falls below this */
    int max_stage;      /* max accepted expansions (failed attempts excluded) */
    int max_recov;      /* max recovery attempts: drift / jiggle / step halving */
    int iter_per_stage; /* relaxation sweeps per stage */
    double shake_frac;  /* random jiggle amplitude / R_min_cur on a failed stage */
    int shake_per_level;/* jiggle attempts allowed before the step is halved */
    int void_step_div;  /* void scan step = R_min_cur / void_step_div */
    int max_insert;     /* cap on cumulative particles added by void filling */
    /* L1-V: cavity-aware fill during densification. 0 = legacy
     * (R_new from void size). 1 = sample unit R from U[R_min,R_max],
     * insert only if the cavity hosts it, then local relax. */
    int cavity_aware;
    /* Sweeps of neighborhood relax after each cavity insert; <=0 => 64. */
    int cavity_local_iters;
    /* Rattler pruning runs inside the expansion loop (fill -> prune -> settle)
     * so freed space can still be re-expanded and re-filled. */
    double rattler_tol_rel;
    int rattler_z_min;
    int rattler_max_pass;
    /* Directed local rearrangement step / R_min_cur, used on a stalled stage
     * before falling back to the random jiggle. */
    double drift_frac;
    /* Pruning is enabled once s has stopped growing freely, measured as this
     * many consecutive failed expansions before the current one succeeded.
     * Before that, a low contact count is normal rather than a rattler. */
    int prune_stall_gate;
    /*
     * Opt-in D3 interface void bias (PUREDEM corridor). 0 = off.
     * When >0, void fill prefers cavities that can form a true near-neighbor
     * bridge across fixed macro cuts (CM/MP), using depth=2*Rmean*nlayers.
     * Caps only stop the bias; they are not hard packing targets.
     */
    int iface_nlayers;
    double iface_band_half;     /* DEM strip half-width; <=0 => ignore band */
    double iface_cut_cm;        /* CORE/MID cut as fraction of Rd (e.g. 0.30) */
    double iface_cut_mp;        /* MID/POLAR cut as fraction of Rd (e.g. 0.80) */
    double iface_gap_tol_rel;   /* near-neighbor: d <= (1+tol)*(Ri+Rj) */
    double iface_Z_cap;         /* stop bias in a strip if mean Z >= cap; <=0 off */
    double iface_phi_cap;       /* stop bias if strip phi >= cap; <=0 off */
    /* Opt-in jam-stage topology CSV (empty string = off). Read-only probes. */
    char jam_audit_path[512];
    /*
     * Opt-in corridor interface seed at initial_placed (weak geometric prior).
     * 0 = off (baseline). When >0: place up to 4 half-layers (CM±, MP±) with
     * tangential spacing ~2*Rmean before the usual random fill; illegal seeds
     * are discarded with no backfill. Does not alter O'Hern relax.
     */
    int iface_seed_enable;
} RandDensePackConfig;

typedef struct RandDensePackReport {
    int n_spheres;
    int iters_used;
    int stages_used;     /* accepted expansions */
    int recov_used;      /* recovery attempts consumed */
    int n_inserted;      /* cumulative particles added by void filling */
    int n_rattler_gen;   /* cumulative rattlers pruned inside the generator */
    int n_shake;         /* jiggle retries triggered */
    int n_drift;         /* directed rearrangement retries triggered */
    double r_void_max_final; /* largest inscribed void radius at exit */
    int n_void_ge_Rmin_final; /* scan sites with r_void >= R_min at exit */
    int converged;
    double s_final;
    double phi_jammed;   /* fraction at s_final, before rattler removal */
    double phi_achieved;
    double min_gap_rel;  /* min over pairs of d/(Ri+Rj) - 1 at s_final */
    double R_min_actual;
    double R_max_actual;
    double R_mean;
} RandDensePackReport;

int sphere_generate_disk_random_dense(const RandDensePackConfig *cfg,
                                      RandDensePackReport *rep);

/*
 * G1 Mesh-guided Packing: original Gmsh tets (phys 1/2/3, centroid in disk)
 * provide size/seed priors; jitter + overlap reject + light relax.
 * Does not map Tet connectivity to Bond. Does not wall-promote.
 */
int sphere_generate_disk_mesh_guided(const RandDensePackConfig *cfg,
                                     const char *msh_path,
                                     RandDensePackReport *rep);

/* Packing-only near-wall / arc audit CSV (G0 or G1). */
int packing_write_nearwall_audit(const char *path, double cx, double cy,
                                 double Rd, double plate_x_half,
                                 double z_alpha);

/*
 * DELETE-only rattler removal: drop particles whose geometric contact count
 * (d <= (Ri+Rj)*(1+tol_rel)) is below z_min_keep, repeated up to max_pass
 * times because a deletion can expose new rattlers. Never moves or resizes.
 */
int sphere_pack_remove_rattlers(double tol_rel, int z_min_keep, int max_pass,
                                int *n_removed);

/*
 * Insert a short vertical chain (along +y from disk center) after clip.
 * sep_factor multiplies 2R for center-to-center spacing (1.025 ≈ touching).
 * Clears a corridor first (can isolate the chain). Returns 0 if added>=1.
 */
int sphere_pack_insert_center_chain(const GeometryMask *mask, int keep_zone_bits,
                                    double cx, double cy, double Rd,
                                    double R, double rho, double thickness,
                                    int n_chain, double sep_factor,
                                    int *n_added, int *n_skipped);

/*
 * Connective center fill: NO corridor wipe. Scan voids near disk center
 * inside keep zones, insert into largest cavities, then soft local relax so
 * new spheres contact surrounding fabric. Returns 0 if added>=1.
 */
int sphere_pack_insert_center_connective(const GeometryMask *mask,
                                         int keep_zone_bits,
                                         double cx, double cy, double Rd,
                                         double R, double rho, double thickness,
                                         int n_target, double y_half_over_Rd,
                                         int *n_added, int *n_contacts);

/* DELETE-only clip for Geometry Context shape. Returns 0/-1. */
int sphere_clip_to_geometry(const ProtoGeometryContext *g);

/*
 * DELETE-only, R-tolerance (intersect) clip:
 * keep if distance from sphere center to geometry domain <= R.
 * Disk: keep when r <= Rd + R (sphere intersects disk).
 * Box:  keep when center is within R of pack AABB.
 */
int sphere_clip_to_geometry_r_tol(const ProtoGeometryContext *g);

/* DELETE-only: keep only zones allowed by keep_bitmask.
 * Bit k set => GEOM_ZONE_k kept. Typical Stage 2.5:
 *   keep = (1<<GEOM_ZONE_DEM) | (1<<GEOM_ZONE_INTERFACE)
 * FAR_FEM and OUTSIDE deleted. Returns 0 if n>0 after, -1 fail. */
int sphere_clip_to_mask(const GeometryMask *m, int keep_zone_bits);

/*
 * DELETE-only mask clip with R-tolerance:
 * keep if sphere intersects the union of keep zones
 * (center may sit up to R outside the keep set).
 */
int sphere_clip_to_mask_r_tol(const GeometryMask *m, int keep_zone_bits);

/* DELETE-only: keep spheres with |y| <= y_lim. Returns 0 if n>0. */
int sphere_clip_abs_y_le(double y_lim);

/* DELETE-only polar clip, but keep the central DEM band |x| < x_half
 * even when |y| > y_lim (disk clip already applied). */
int sphere_clip_polar_except_band(double y_lim, double x_half);

/* Count sphere centers per zone into counts[4] (OUTSIDE..INTERFACE). */
void sphere_mask_zone_census(const GeometryMask *m, int counts[4]);

/* Particle verification (not Geometry Extractor). */
typedef struct ParticlePackReport {
    int n_spheres;
    int overlap_pairs;
    double min_lambda; /* min dist/(Ri+Rj); 1e300 if n<2 */
    double min_dist;
} ParticlePackReport;

int particle_pack_verify(ParticlePackReport *rep, double eps);
int particle_pack_write_report(const ParticlePackReport *rep, const char *path);

#endif /* SPHERE_PACK_CLIP_H */
