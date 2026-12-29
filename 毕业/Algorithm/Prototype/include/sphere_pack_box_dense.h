#ifndef SPHERE_PACK_BOX_DENSE_H
#define SPHERE_PACK_BOX_DENSE_H

/*
 * BPM_PACKED Phase 1 — 3D axis-aligned box packing (旁路).
 * Primary: RSA at R_target (overlap-free). Optional mild push settle.
 * Hard requirement: phi_solid/porosity from ACTUAL R; phi_nominal is reference only.
 */

typedef struct BoxDensePackConfig {
    double xmin, ymin, zmin;
    double xmax, ymax, zmax;
    double R;              /* final radius (monodisperse) */
    double rho;            /* material density -> mass */
    double phi_target;     /* sets initial N; achieved phi is reported */
    unsigned int seed;
    double sep_eps;        /* hard gap: d >= (1+sep_eps)*(Ri+Rj); <=0 => 1e-9 */
    double R_start_frac;   /* start radius / R; <=0 => 0.35 */
    double dR_frac;        /* growth step / R; <=0 => 0.02 */
    int max_stage;         /* growth stages; <=0 => 80 */
    int iter_per_stage;    /* push sweeps per stage; <=0 => 80 */
    double push_frac;      /* overlap correction fraction; <=0 => 0.52 */
} BoxDensePackConfig;

typedef struct BoxDensePackReport {
    int n_spheres;
    int stages_used;
    int iters_used;
    int converged;         /* 1 if reached R_target with no hard overlap */
    double R;              /* ACTUAL sphere radius used (= R_achieved) */
    double R_target;       /* requested final radius */
    double R_achieved;     /* last overlap-free radius (equals R) */
    double V_box;
    double V_solid;        /* sum (4/3)pi R^3 with ACTUAL R — REQUIRED */
    double phi_solid;      /* V_solid / V_box from ACTUAL R — REQUIRED / gate */
    double porosity;       /* 1 - phi_solid */
    double phi_nominal;    /* N * V(R_target) / V_box — reference ONLY, not gate */
    double phi_target;     /* requested packing fraction used to set N */
    int overlap_pairs;     /* after final projection; gate requires 0 */
    double min_lambda;     /* min dist/(Ri+Rj) with ACTUAL R */
    double min_dist;
    double min_gap_rel;    /* min_lambda - 1 */
} BoxDensePackReport;

/* Fill sphere_* SoA. Returns 0 on success (even if not fully converged).
 * On failure (bad args / alloc): -1, sphere_num unchanged or 0. */
int sphere_generate_box_random_dense(const BoxDensePackConfig *cfg,
                                     BoxDensePackReport *rep);

#endif /* SPHERE_PACK_BOX_DENSE_H */
