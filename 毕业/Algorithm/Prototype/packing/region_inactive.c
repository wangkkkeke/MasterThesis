#include <stdio.h>

#include "proto_api.h"
#include "region.h"
#include "region_inactive.h"

int region_tet_from_mesh(int tet_id, RegionTet *out)
{
    int n1, n2, n3, n4;

    if (out == 0 || tet_id < 0 || tet_id >= tet_num) {
        return -1;
    }
    n1 = tet_node1[tet_id];
    n2 = tet_node2[tet_id];
    n3 = tet_node3[tet_id];
    n4 = tet_node4[tet_id];
    if (n1 < 0 || n2 < 0 || n3 < 0 || n4 < 0 ||
        n1 >= node_num || n2 >= node_num || n3 >= node_num || n4 >= node_num) {
        return -1;
    }
    out->x1 = node_x[n1]; out->y1 = node_y[n1]; out->z1 = node_z[n1];
    out->x2 = node_x[n2]; out->y2 = node_y[n2]; out->z2 = node_z[n2];
    out->x3 = node_x[n3]; out->y3 = node_y[n3]; out->z3 = node_z[n3];
    out->x4 = node_x[n4]; out->y4 = node_y[n4]; out->z4 = node_z[n4];
    return 0;
}

int region_collect_inactive_tets(int *out_ids, int cap, int *n_out)
{
    int t, n = 0;

    if (n_out == 0) {
        return -1;
    }
    *n_out = 0;
    if (out_ids == 0 || cap < 1) {
        return -1;
    }
    if (tet_region == 0 || tet_num < 0) {
        return -1;
    }

    for (t = 0; t < tet_num; ++t) {
        if (tet_region[t] != REGION_DEM) {
            continue;
        }
        if (n >= cap) {
            fprintf(stderr, "[Region] inactive overflow cap=%d\n", cap);
            *n_out = n;
            return -1;
        }
        out_ids[n++] = t;
    }
    *n_out = n;
    return 0;
}

int region_inactive_inside(double x, double y, double z, void *ctx)
{
    const RegionInactiveTets *R;
    RegionTet tet;
    int i;

    if (ctx == 0) {
        return 0;
    }
    R = (const RegionInactiveTets *)ctx;
    if (R->tet_ids == 0 || R->n <= 0) {
        return 0;
    }
    for (i = 0; i < R->n; ++i) {
        if (region_tet_from_mesh(R->tet_ids[i], &tet) != 0) {
            continue;
        }
        if (region_tet_inside(x, y, z, &tet)) {
            return 1;
        }
    }
    return 0;
}
