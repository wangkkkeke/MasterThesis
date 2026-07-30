#include "interaction_generate.h"

int interaction_generate_sphere_boundary(const BoundaryRepresentation *brep,
                                         InteractionResult *result,
                                         InteractionGenerateStats *stats)
{
    int b;
    InteractionContactStats cstats;

    if (!brep || !result) return -1;

    interaction_result_clear(result);

    if (stats) {
        stats->contacts_dem_top = 0;
        stats->contacts_dem_bot = 0;
        stats->max_pen_dem_top = 0.0;
        stats->max_pen_dem_bot = 0.0;
        stats->reaction_top = 0.0;
        stats->reaction_bot = 0.0;
        stats->top_diag.candidate_count = 0;
        stats->bot_diag.candidate_count = 0;
    }

    for (b = 0; b < brep->n; ++b) {
        const BoundaryPlaneRep *plane = &brep->plane[b];
        int rc;

        if (brep->n_sphere > 0) {
            rc = interaction_contact_sphere_plane_rep(plane, brep->sphere,
                                                      brep->n_sphere,
                                                      result, &cstats);
        } else {
            rc = interaction_contact_sphere_plane(plane, result, &cstats);
        }
        if (rc != 0)
            return -1;

        if (!stats) continue;

        if (plane->normal_sign < 0) {
            stats->contacts_dem_top = cstats.contacts;
            stats->max_pen_dem_top = cstats.max_pen;
            stats->reaction_top = cstats.reaction;
            stats->top_diag = cstats;
        } else {
            stats->contacts_dem_bot = cstats.contacts;
            stats->max_pen_dem_bot = cstats.max_pen;
            stats->reaction_bot = cstats.reaction;
            stats->bot_diag = cstats;
        }
    }
    return 0;
}
