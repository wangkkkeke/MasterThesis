#ifndef SPHERE_PACK_RECT_DENSE_H
#define SPHERE_PACK_RECT_DENSE_H

/*
 * Phase-1 BPM calibration — 2D rectangular O'Hern packing.
 * Same reduced-unit MD as sphere_pack_random_dense (kn/dt/damp),
 * axis-aligned walls instead of a circular vessel.
 *
 * phi_target / phi_jammed = TRUE 2D area fraction:
 *   φ = Σ(π R_i²) / Area
 * N0 uses the same convention (aligned with disk packer intent).
 */

typedef struct RectDensePackConfig {
    double cx, cy;       /* specimen center */
    double half_w;       /* |x-cx| <= half_w - R */
    double half_h;       /* |y-cy| <= half_h - R */
    double R_min, R_max;
    double rho;
    double thickness;    /* quasi-2D mass = rho*pi*R^2*thickness */
    double phi_target;   /* true area fraction Σ(πR²)/Area; N0 from same */
    unsigned int seed;
    double sep_eps;
    double s_start;
    double ds_init;
    double ds_tol;
    int max_stage;
    int max_recov;
    int iter_per_stage;
    double shake_frac;
    int shake_per_level;
    int max_insert;
    int void_step_div; /* grid step = R_min_cur / void_step_div (L1-like) */
    double drift_frac; /* 0 disables; recovery-only, once per stall */
    char drift_audit_path[512]; /* optional CSV; empty = off */
    char geom_snapshot_path[512]; /* optional: write pre_harden x,y,R; empty=off */
    char jam_traj_path[512]; /* optional: s/phi/ov trajectory; empty=off */
    int harden_policy; /* RECT_HARDEN_* ; 0=default (formal) */
    int jam_quench_mult; /* >=1; 0/1 = baseline iter_per_stage */
    int jam_requench_rounds; /* extra fixed-s quench rounds after rearrange (J3) */
    int jam_accept_check_hard; /* 1: also log hard ov at accept (J2 diag) */
    double jam_alpha_z; /* 0 => 1.05; alpha for Z/orient on accept log */
    double jam_phi_cand_gate; /* 0 => off; first phi_all>=gate writes geom */
    char jam_accept_metrics_path[512]; /* accept-point CSV; empty=off */
    char jam_phi_cand_path[512]; /* first candidate geom; empty=off */
    /*
     * Packing Reproducibility v2 (optional; default NULL/0 = legacy).
     * unit_preset + n_preset: freeze radius multiset (length n_preset).
     * arrangement_seed: RNG for positions/shake only (0 => use seed).
     * lock_composition: no random-radius void-fill; place full preset N.
     */
    const double *unit_preset;
    int n_preset;
    unsigned int arrangement_seed;
    int lock_composition;
    int post_ovclean_enable; /* 1: J3 geom+MD unstack after jam (fixed R) */
    double post_ovclean_tol; /* max hard ov; 0 => 1e-10 */
} RectDensePackConfig;

/* harden_policy values (diag-only unless explicitly set) */
#define RECT_HARDEN_DEFAULT  0 /* seps*s*Rmin — current formal */
#define RECT_HARDEN_SKIP     1 /* skip harden; keep jam exit */
#define RECT_HARDEN_JAM_TOL  2 /* RD_MD_OV_SOFT*s*Rmin — jam-aligned */

typedef struct RectDensePackReport {
    int n_spheres;
    int iters_used;
    int stages_used;
    int recov_used;
    int n_inserted;
    int n_drift;
    int converged;
    double s_final;
    double s_pre_harden;
    double phi_jammed;
    double phi_pre_harden;
    double phi_achieved;
    double phi_interior;
    double phi_interior_pre_harden;
    int n_pre_harden;
    double min_gap_rel;
    double R_min_actual;
    double R_max_actual;
    double R_mean;
    double area;
    double overlap_max;  /* hard geometric: max((Ri+Rj)-d, 0) */
    double overlap_sum;
    int n_overlap_pairs;
    double overlap_soft_max;     /* post: inflated contact */
    double overlap_hard_pre;
    double overlap_soft_pre;
    int n_overlap_hard_pre;
    int harden_policy_used;
    int harden_skipped;
    double Z_all_exit;
    double Z_int_exit;
    double orient_aniso_exit; /* max/min of 3 angle thirds; 1=isotropic */
    int phi_cand_captured;
    double phi_cand;
    double s_cand;
    int post_ovclean_applied;
    int post_ovclean_clean;
    double overlap_max_post_ovclean;
} RectDensePackReport;

int sphere_generate_rect_random_dense(const RectDensePackConfig *cfg,
                                      RectDensePackReport *rep);

/*
 * Diag-only geometry exit: fixed-radii MD quench (positions only).
 * Never shrinks R / s. Stops when hard geometric ov_max <= ov_hard_tol
 * or max_steps exhausted. Uses current sphere_x/y/radius arrays.
 */
int sphere_rect_fixed_radii_hard_quench(double cx, double cy, double half_w,
                                        double half_h, double rho,
                                        double thickness, int max_steps,
                                        double ov_hard_tol, double *ov_hard_out,
                                        int *n_hard_out, int *steps_used);

/*
 * Diag-only: pairwise geometric push-apart (positions only, fixed R).
 * Never shrinks R / s. Wall clamp after each sweep.
 */
int sphere_rect_fixed_radii_geom_unstack(double cx, double cy, double half_w,
                                         double half_h, int max_sweeps,
                                         double ov_hard_tol, double *ov_hard_out,
                                         int *n_hard_out, int *sweeps_used);

#endif /* SPHERE_PACK_RECT_DENSE_H */
