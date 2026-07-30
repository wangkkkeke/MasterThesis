#include <math.h>

#include "proto_api.h"
#include "interaction_assembly.h"

void interaction_assembly_reset_stats(InteractionAssemblyStats *stats)
{
    int i;

    if (!stats) return;
    stats->contacts_sphere = 0;
    stats->contacts_node = 0;
    for (i = 0; i < BOUNDARY_REP_MAX; ++i)
        stats->reaction_by_boundary[i] = 0.0;
}

int interaction_assembly_apply(const InteractionResult *result,
                               InteractionAssemblyStats *stats)
{
    int k;

    if (!result) return -1;

    if (stats) interaction_assembly_reset_stats(stats);

    for (k = 0; k < result->n; ++k) {
        if (!result->active[k]) continue;

        if (result->entity_b_type[k] == (int)ENTITY_SPHERE) {
            int sid = result->entity_b_id[k];
            if (sid < 0 || sid >= sphere_num) continue;
            sphere_fx[sid] += result->fx[k];
            sphere_fy[sid] += result->fy[k];
            sphere_fz[sid] += result->fz[k];
            if (stats) stats->contacts_sphere++;
        } else if (result->entity_b_type[k] == (int)ENTITY_NODE) {
            int nid = result->entity_b_id[k];
            if (nid < 0 || nid >= node_num) continue;
            node_fx[nid] += result->fx[k];
            node_fy[nid] += result->fy[k];
            node_fz[nid] += result->fz[k];
            if (stats) stats->contacts_node++;
        }

        if (stats && result->entity_a_type[k] == (int)ENTITY_BOUNDARY) {
            int bid = result->entity_a_id[k];
            double mag;
            if (bid < 0 || bid >= BOUNDARY_REP_MAX) continue;
            mag = sqrt(result->fx[k] * result->fx[k] +
                       result->fy[k] * result->fy[k] +
                       result->fz[k] * result->fz[k]);
            stats->reaction_by_boundary[bid] += mag;
        }
    }
    return 0;
}
