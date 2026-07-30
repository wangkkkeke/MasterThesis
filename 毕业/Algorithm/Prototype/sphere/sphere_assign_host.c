#include <stdio.h>

#include "proto_api.h"
#include "proto_types.h"

/*
 * G5-3 — Assign unique Host Tet for each DEM particle.
 *
 * Search ONLY the Inactive Tet list (REGION_DEM partition).
 * On hit:  sphere_hostTet = tet_id, store barycentric N1..N4.
 * On miss: HOST_INVALID, N = 0.
 *
 * Does NOT: bond / mapping / classify / dem / fem.
 * One particle -> one host (first hit; inactive tets should not overlap).
 */
int sphere_assign_host_inactive(const int *inactive_ids, int n_inactive)
{
    int s, i, t;
    int n1i, n2i, n3i, n4i;
    double n1, n2, n3, n4;
    int n_found = 0;

    if (inactive_ids == 0 || n_inactive < 0) {
        fprintf(stderr, "[Host] assign: invalid inactive list\n");
        return -1;
    }

    for (s = 0; s < sphere_num; ++s) {
        sphere_hostTet[s] = HOST_INVALID;
        sphere_N1[s] = sphere_N2[s] = sphere_N3[s] = sphere_N4[s] = 0.0;

        for (i = 0; i < n_inactive; ++i) {
            t = inactive_ids[i];
            if (t < 0 || t >= tet_num) {
                continue;
            }
            if (tet_region[t] != REGION_DEM) {
                /* Safety: ignore non-inactive even if listed */
                continue;
            }

            n1i = tet_node1[t];
            n2i = tet_node2[t];
            n3i = tet_node3[t];
            n4i = tet_node4[t];

            if (!point_in_tet(sphere_x[s], sphere_y[s], sphere_z[s],
                              node_x[n1i], node_y[n1i], node_z[n1i],
                              node_x[n2i], node_y[n2i], node_z[n2i],
                              node_x[n3i], node_y[n3i], node_z[n3i],
                              node_x[n4i], node_y[n4i], node_z[n4i])) {
                continue;
            }

            barycentric(sphere_x[s], sphere_y[s], sphere_z[s],
                        node_x[n1i], node_y[n1i], node_z[n1i],
                        node_x[n2i], node_y[n2i], node_z[n2i],
                        node_x[n3i], node_y[n3i], node_z[n3i],
                        node_x[n4i], node_y[n4i], node_z[n4i],
                        &n1, &n2, &n3, &n4);

            sphere_hostTet[s] = t;
            sphere_N1[s] = n1;
            sphere_N2[s] = n2;
            sphere_N3[s] = n3;
            sphere_N4[s] = n4;
            n_found++;
            break; /* unique host */
        }
    }

    printf("[Host] assign_inactive: found=%d / %d (inactive_tets=%d)\n",
           n_found, sphere_num, n_inactive);
    return 0;
}

