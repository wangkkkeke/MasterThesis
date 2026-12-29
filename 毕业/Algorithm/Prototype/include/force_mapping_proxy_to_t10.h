#ifndef FORCE_MAPPING_PROXY_TO_T10_H
#define FORCE_MAPPING_PROXY_TO_T10_H

/*
 * T10-only FEM↔DEM coupling. Does not modify T4 force_mapping_proxy_to_tet /
 * proxy_update. Uses barycentric L in sphere_N1..N4 + quadratic N1..N10.
 */

int fem_t10_refresh_proxy_barycentric(void);
void proxy_update_t10(void);
void force_mapping_proxy_to_t10(void);

#endif /* FORCE_MAPPING_PROXY_TO_T10_H */
