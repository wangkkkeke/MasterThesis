#ifndef SPHERE_PACK_CYL_GSETTLE_H
#define SPHERE_PACK_CYL_GSETTLE_H

/*
 * Numerical packing only: gravity settle inside a finite cylinder.
 * Not Brazilian-test physics gravity — generation-stage fabric builder.
 */

typedef struct CylGSettleConfig {
    double cx, cy;       /* disk axis in xy */
    double Rd;           /* cylinder radius */
    double zmin, zmax;   /* thickness span (gravity along -z) */
    double R;            /* monodisperse radius */
    double rho;
    double phi_target;   /* sets N = phi * V_cyl / V_sphere */
    unsigned int seed;
    double g;            /* gravity magnitude (>0) */
    double kn;           /* linear overlap stiffness; <=0 => auto */
    double damp;         /* velocity damping factor per step; e.g. 0.98 */
    double dt;           /* <=0 => auto from sqrt(m/kn) */
    int max_steps;
    double ke_tol;       /* stop when KE < ke_tol * N * m * g * R */
    double sep_eps;      /* final hard gap; <=0 => 1e-9 */
    /* If nonzero: Strip-style hard-only R*=0.995 until PP overlap=0
     * (no soft re-settle that reintroduces residual overlap). Default 0. */
    int hard_shrink_zero;
    /* If >0 and hard_shrink_zero: after nov=0, keep R*=0.995 until R<=R_target.
     * Used by pack-equivalence probes (diag 3F). Default 0 = off. */
    double R_target;
} CylGSettleConfig;

typedef struct CylGSettleReport {
    int n_spheres;
    int steps_used;
    int settled;         /* 1 if KE gate hit */
    int overlap_pairs;   /* after final push */
    double phi_solid;    /* V_solid / V_cylinder */
    double porosity;
    double ke_final;
    double min_gap_rel;
    double V_cyl;
    double V_solid;
    double R_used;       /* actual radius after cleanup */
} CylGSettleReport;

int sphere_generate_disk_gravity_settle(const CylGSettleConfig *cfg,
                                        CylGSettleReport *rep);

#endif /* SPHERE_PACK_CYL_GSETTLE_H */
