#ifndef SPHERE_PACK_STRIP_GSETTLE_H
#define SPHERE_PACK_STRIP_GSETTLE_H

/*
 * DEM-strip gravity settle (generation only).
 * Domain: disk ∩ |x-cx| <= band_half, z in [zmin,zmax], gravity along -z.
 * Isolated from sphere_pack_cyl_gsettle (full-disk / Irazu path).
 */

typedef struct StripGSettleConfig {
    double cx, cy;
    double Rd;
    double band_half; /* DEM half-width in x */
    double zmin, zmax;
    double R;         /* monodisperse */
    double rho;
    double phi_area;  /* 2D packing fraction target (thin slab) */
    unsigned int seed;
    double g;
    double kn;        /* <=0 => auto */
    double damp;
    double dt;        /* <=0 => auto */
    int max_steps;
    double ke_tol;
    double sep_eps;
} StripGSettleConfig;

typedef struct StripGSettleReport {
    int n_spheres;
    int steps_used;
    int settled;
    int overlap_pairs;
    double phi_area;
    double phi_solid_3d;
    double porosity_3d;
    double ke_final;
    double min_gap_rel;
    double A_strip;
    double V_strip;
    double V_solid;
    double R_used; /* may shrink slightly after hard-push repair */
} StripGSettleReport;

int sphere_generate_strip_gravity_settle(const StripGSettleConfig *cfg,
                                         StripGSettleReport *rep);

#endif /* SPHERE_PACK_STRIP_GSETTLE_H */
