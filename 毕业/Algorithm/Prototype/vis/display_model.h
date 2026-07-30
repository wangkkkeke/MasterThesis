#ifndef VIS_DISPLAY_MODEL_H
#define VIS_DISPLAY_MODEL_H

/*
 * Internal DisplayModel — read-only snapshot + projected display fields.
 * Views must only interpolate / project; never recompute physics.
 */

typedef struct DisplayModel {
    int n_node;
    int n_tet;
    int n_sphere;
    int n_bond;

    /* Deformed positions (copied) */
    double *nx, *ny, *nz;
    double *sx, *sy, *sz;

    /* Displacement = current - rest (projected / copied, not solved here) */
    double *nux, *nuy, *nuz;
    double *sux, *suy, *suz;
    double *nu_mag;
    double *su_mag;

    /* Velocity / force copies */
    double *nvx, *nvy, *nvz;
    double *svx, *svy, *svz;
    double *sfx, *sfy, *sfz;
    double *nfx, *nfy, *nfz;

    /* Topology / tags */
    int *tet_n1, *tet_n2, *tet_n3, *tet_n4;
    int *tet_region;
    int *motion_mode;
    int *sphere_region;
    int *host_tet;
    double *N1, *N2, *N3, *N4;
    double *radius;
    int *bond_a, *bond_b;
    char *bond_active;
    double *bond_fn, *bond_fs, *bond_kn, *bond_L0;

    double pack_spacing;
} DisplayModel;

int dm_alloc(DisplayModel *dm);
void dm_free(DisplayModel *dm);

/* Fill from Solver SOA + rest refs. sphere_x0 may be NULL → use vis-captured. */
int dm_snapshot(DisplayModel *dm,
                const double *node_x0,
                const double *node_y0,
                const double *node_z0,
                const double *sphere_x0,
                const double *sphere_y0,
                const double *sphere_z0);

#endif /* VIS_DISPLAY_MODEL_H */
