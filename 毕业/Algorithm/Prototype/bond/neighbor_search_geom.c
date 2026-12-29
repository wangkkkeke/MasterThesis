#include <math.h>
#include <stdio.h>

#include "proto_api.h"
#include "pp_neighbor_geom.h"

static int pp_pair_motion_ok(int i, int j, int free_free_only)
{
    int mi, mj;
    if (!free_free_only)
        return 1;
    mi = sphere_motion_mode[i];
    mj = sphere_motion_mode[j];
    return mi == MOTION_FREE && mj == MOTION_FREE;
}

static int geom_pair_accepts(double dist, double gap, double lam,
                             const NeighborGeomConfig *cfg, double R_ref,
                             double rcut)
{
    if (rcut > 0.0 && dist > rcut + 1.0e-15)
        return 0;
    switch (cfg->kind) {
    case NEIGHBOR_GEOM_LAMBDA:
    case NEIGHBOR_GEOM_LAMBDA_RCUT:
        return lam <= cfg->geom_lambda_max + 1.0e-15;
    case NEIGHBOR_GEOM_GAP_R:
        return gap <= cfg->geom_gap_max_R * R_ref + 1.0e-15;
    case NEIGHBOR_GEOM_TOUCH:
        return gap <= cfg->geom_touch_eps + 1.0e-15;
    default:
        fprintf(stderr, "[CAP-N'] unknown geom kind %d\n", (int)cfg->kind);
        return 0;
    }
}

int neighbor_search_geom_pairs(CandidateList *out, const NeighborGeomConfig *cfg)
{
    int i, j;
    double R_ref, rcut;

    if (!out || !cfg) return -1;
    candidate_list_clear(out);

    R_ref = cfg->R_ref;
    if (R_ref <= 0.0)
        R_ref = proto_sphere_radius;
    if (R_ref <= 0.0)
        R_ref = 0.25;

    rcut = cfg->geom_rcut;

    for (i = 0; i < sphere_num; ++i) {
        for (j = i + 1; j < sphere_num; ++j) {
            double dx, dy, dz, dist, gap, lam, Ri, Rj;
            if (!pp_pair_motion_ok(i, j, cfg->free_free_only))
                continue;
            dx = sphere_x[i] - sphere_x[j];
            dy = sphere_y[i] - sphere_y[j];
            dz = sphere_z[i] - sphere_z[j];
            dist = sqrt(dx * dx + dy * dy + dz * dz);
            Ri = sphere_radius[i];
            Rj = sphere_radius[j];
            gap = dist - (Ri + Rj);
            lam = (Ri + Rj > 0.0) ? dist / (Ri + Rj) : 0.0;
            if (!geom_pair_accepts(dist, gap, lam, cfg, R_ref, rcut))
                continue;
            if (candidate_list_push(out, i, j, dist, gap, CAND_SRC_GEOM) != 0)
                return -1;
        }
    }
    return 0;
}
