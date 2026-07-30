#include <math.h>
#include <stdlib.h>

#include "proto_api.h"
#include "interaction_contact.h"

/*
 * Phase 2A — Contact pipeline (behavior-preserving reorg):
 *   Discovery (ContactDiscoveryFacts)
 *     -> Penalty Law (pure)
 *     -> Binding Adapter (existing ENTITY_* only)
 *     -> Emit InteractionResult (SoA)
 * Assembly is unchanged and outside this file.
 *
 * Binding is a Compatibility Adapter only — no Geometry/Mechanical
 * Endpoint semantics, no Candidate ABI.
 */

/* ---- Discovery facts (stack AoS per hit; not Framework Candidate) ---- */

typedef struct {
    int    valid;          /* 1 if passed geometric filters */
    int    sphere_id;
    double x, y, R;
    double surface_y;
    double pen;
    double gap_raw;
    double dist_to_face;
    double reconstructed;
    int    geom_source;    /* 0=DEM sphere, 1=FEM node; Free path uses 0 */
} ContactDiscoveryFacts;

typedef struct {
    int    active;
    double Fy;
} ContactLawOutput;

static int cmp_dbl_asc(const void *a, const void *b)
{
    double da = *(const double *)a;
    double db = *(const double *)b;
    if (da < db) return -1;
    if (da > db) return 1;
    return 0;
}

/* Discovery: Free DEM spheres (MOTION_FREE + x-band). Geometry facts only. */
static void contact_discover_plane_free(const BoundaryPlaneRep *plane,
                                        int sphere_index,
                                        ContactDiscoveryFacts *facts)
{
    double x, y, R, face_y, surface_y, pen, dist_to_face, reconstructed, gap_raw;

    facts->valid = 0;
    facts->sphere_id = sphere_index;
    facts->geom_source = 0;

    if (sphere_motion_mode[sphere_index] != MOTION_FREE) return;

    x = sphere_x[sphere_index];
    y = sphere_y[sphere_index];
    R = sphere_radius[sphere_index];
    if (x < plane->x_lo || x > plane->x_hi) return;

    face_y = plane->face_y;
    if (plane->normal_sign < 0) {
        /* Top plate: specimen below face; surface = y+R */
        surface_y = y + R;
        pen = surface_y - face_y;
        dist_to_face = face_y - surface_y;
        reconstructed = face_y - surface_y;
        gap_raw = -(pen + plane->gap_tol);
    } else {
        /* Bottom plate: specimen above face; surface = y-R */
        surface_y = y - R;
        pen = face_y - surface_y;
        dist_to_face = surface_y - face_y;
        reconstructed = surface_y - face_y;
        gap_raw = -(pen + plane->gap_tol);
    }

    facts->valid = 1;
    facts->x = x;
    facts->y = y;
    facts->R = R;
    facts->surface_y = surface_y;
    facts->pen = pen;
    facts->gap_raw = gap_raw;
    facts->dist_to_face = dist_to_face;
    facts->reconstructed = reconstructed;
}

/* Discovery: BoundarySphereRep list (x-band). Geometry facts only. */
static void contact_discover_plane_rep(const BoundaryPlaneRep *plane,
                                       const BoundarySphereRep *s,
                                       ContactDiscoveryFacts *facts)
{
    double x, y, R, face_y, surface_y, pen, dist_to_face, reconstructed, gap_raw;

    facts->valid = 0;
    facts->sphere_id = s->sphere_id;
    facts->geom_source = s->geom_source;

    x = s->cx;
    y = s->cy;
    R = s->radius;
    if (x < plane->x_lo || x > plane->x_hi) return;

    face_y = plane->face_y;
    if (plane->normal_sign < 0) {
        surface_y = y + R;
        pen = surface_y - face_y;
        dist_to_face = face_y - surface_y;
        reconstructed = face_y - surface_y;
        gap_raw = -(pen + plane->gap_tol);
    } else {
        surface_y = y - R;
        pen = face_y - surface_y;
        dist_to_face = surface_y - face_y;
        reconstructed = surface_y - face_y;
        gap_raw = -(pen + plane->gap_tol);
    }

    facts->valid = 1;
    facts->x = x;
    facts->y = y;
    facts->R = R;
    facts->surface_y = surface_y;
    facts->pen = pen;
    facts->gap_raw = gap_raw;
    facts->dist_to_face = dist_to_face;
    facts->reconstructed = reconstructed;
}

/*
 * Penalty Law — pure function. No append / stats / entity / id / globals.
 */
static ContactLawOutput contact_law_penalty_plane(double pen,
                                                  double kn,
                                                  double gap_tol,
                                                  int normal_sign)
{
    ContactLawOutput out;
    out.active = (pen > -gap_tol) ? 1 : 0;
    if (!out.active) {
        out.Fy = 0.0;
        return out;
    }
    if (normal_sign < 0)
        out.Fy = -kn * (pen + gap_tol);
    else
        out.Fy = kn * (pen + gap_tol);
    return out;
}

/*
 * Binding Adapter — Compatibility only: map facts to existing ENTITY_*.
 * No new architecture semantics.
 */
static void contact_bind_plane_adapter(const BoundaryPlaneRep *plane,
                                       const ContactDiscoveryFacts *facts,
                                       EntityRef *ea,
                                       EntityRef *eb)
{
    ea->type = ENTITY_BOUNDARY;
    ea->id = plane->boundary_id;
    if (facts->geom_source == 1) {
        eb->type = ENTITY_NODE;
        eb->id = facts->sphere_id; /* node id when geom_source=1 */
    } else {
        eb->type = ENTITY_SPHERE;
        eb->id = facts->sphere_id;
    }
}

static void contact_stats_init(InteractionContactStats *stats, double face_y,
                               double gap_tol)
{
    if (!stats) return;
    stats->threshold = -gap_tol;
    stats->sample_n = 0;
    stats->face_y = face_y;
    stats->nearest_sphere_id = -1;
    stats->sphere_center_y = 0.0;
    stats->sphere_radius_near = 0.0;
    stats->sphere_surface_y = 0.0;
    stats->computed_gap = 0.0;
    stats->reconstructed_gap = 0.0;
    stats->global_min_gap = 0.0;
    stats->gap_match = 0;
}

static void contact_stats_sample(InteractionContactStats *stats,
                                 const ContactDiscoveryFacts *facts,
                                 int is_active,
                                 int *sample_n)
{
    if (!stats || *sample_n >= 10) return;
    stats->sample_sphere_id[*sample_n] = facts->sphere_id;
    stats->sample_distance[*sample_n] = facts->dist_to_face;
    stats->sample_radius[*sample_n] = facts->R;
    stats->sample_gap[*sample_n] = facts->gap_raw;
    stats->sample_normal_dot[*sample_n] = 1.0;
    stats->sample_active[*sample_n] = is_active;
    (*sample_n)++;
    stats->sample_n = *sample_n;
}

static void contact_stats_finalize(InteractionContactStats *stats,
                                   const BoundaryPlaneRep *plane,
                                   int candidate_count,
                                   int contacts,
                                   int gap_n,
                                   double *gaps,
                                   double min_gap,
                                   double max_gap,
                                   double sum_gap,
                                   double max_pen,
                                   double reaction,
                                   int nearest_id,
                                   double nearest_center_y,
                                   double nearest_radius,
                                   double nearest_surface_y,
                                   double nearest_computed_gap,
                                   double nearest_reconstructed_gap)
{
    int p10_idx;
    double p10_gap = 0.0;

    if (!stats) return;

    if (gap_n > 0 && gaps) {
        qsort(gaps, (size_t)gap_n, sizeof(double), cmp_dbl_asc);
        p10_idx = (int)(0.1 * (double)(gap_n - 1));
        if (p10_idx < 0) p10_idx = 0;
        if (p10_idx >= gap_n) p10_idx = gap_n - 1;
        p10_gap = gaps[p10_idx];
    }

    stats->candidate_count = candidate_count;
    stats->contacts = contacts;
    stats->min_gap = (gap_n > 0) ? min_gap : 0.0;
    stats->p10_gap = (gap_n > 0) ? p10_gap : 0.0;
    stats->mean_gap = (gap_n > 0) ? (sum_gap / (double)gap_n) : 0.0;
    stats->max_gap = (gap_n > 0) ? max_gap : 0.0;
    stats->max_pen = max_pen;
    stats->reaction = reaction;

    stats->face_y = plane->face_y;
    stats->nearest_sphere_id = nearest_id;
    stats->sphere_center_y = nearest_center_y;
    stats->sphere_radius_near = nearest_radius;
    stats->sphere_surface_y = nearest_surface_y;
    stats->computed_gap = nearest_computed_gap;
    stats->reconstructed_gap = nearest_reconstructed_gap;
    stats->global_min_gap = (gap_n > 0) ? min_gap : 0.0;
    stats->gap_match = (gap_n > 0 &&
                        fabs(nearest_computed_gap - nearest_reconstructed_gap) < 1.0e-12)
                           ? 1 : 0;
    /* When gap_tol != 0, computed_gap = reconstructed - gap_tol by construction. */
    if (gap_n > 0 &&
        fabs(nearest_computed_gap -
             (nearest_reconstructed_gap - plane->gap_tol)) < 1.0e-12) {
        stats->gap_match = 1;
    }
}

int interaction_contact_sphere_plane(const BoundaryPlaneRep *plane,
                                     InteractionResult *result,
                                     InteractionContactStats *stats)
{
    int i;
    int candidate_count = 0;
    int contacts = 0;
    double min_gap = 1.0e100;
    double max_gap = -1.0e100;
    double sum_gap = 0.0;
    double max_pen = 0.0;
    double reaction = 0.0;
    double *gaps = NULL;
    int gap_n = 0;
    int sample_n = 0;
    int nearest_id = -1;
    double nearest_center_y = 0.0;
    double nearest_radius = 0.0;
    double nearest_surface_y = 0.0;
    double nearest_computed_gap = 0.0;
    double nearest_reconstructed_gap = 0.0;

    if (!plane || !result) return -1;

    contact_stats_init(stats, plane->face_y, plane->gap_tol);

    for (i = 0; i < sphere_num; ++i) {
        ContactDiscoveryFacts facts;
        ContactLawOutput law;
        EntityRef ea, eb;

        contact_discover_plane_free(plane, i, &facts);
        if (!facts.valid) continue;

        candidate_count++;
        law = contact_law_penalty_plane(facts.pen, plane->kn, plane->gap_tol,
                                        plane->normal_sign);

        contact_stats_sample(stats, &facts, law.active, &sample_n);

        if (facts.gap_raw < min_gap) {
            min_gap = facts.gap_raw;
            nearest_id = facts.sphere_id;
            nearest_center_y = facts.y;
            nearest_radius = facts.R;
            nearest_surface_y = facts.surface_y;
            nearest_computed_gap = facts.gap_raw;
            nearest_reconstructed_gap = facts.reconstructed;
        }
        if (facts.gap_raw > max_gap) max_gap = facts.gap_raw;
        sum_gap += facts.gap_raw;
        gap_n++;

        if (gap_n == 1) {
            gaps = (double *)malloc((size_t)sphere_num * sizeof(double));
            if (!gaps) return -1;
        }
        gaps[gap_n - 1] = facts.gap_raw;

        if (!law.active) continue;

        contact_bind_plane_adapter(plane, &facts, &ea, &eb);

        /* Emit into InteractionResult SoA; gap slot stores pen (legacy). */
        if (interaction_result_append(result, ea, eb,
                                      0.0, 1.0, 0.0,
                                      facts.pen,
                                      0.0, law.Fy, 0.0,
                                      1) != 0) {
            free(gaps);
            return -1;
        }

        reaction += fabs(law.Fy);
        contacts++;
        if (facts.pen > max_pen) max_pen = facts.pen;
    }

    contact_stats_finalize(stats, plane, candidate_count, contacts, gap_n, gaps,
                           min_gap, max_gap, sum_gap, max_pen, reaction,
                           nearest_id, nearest_center_y, nearest_radius,
                           nearest_surface_y, nearest_computed_gap,
                           nearest_reconstructed_gap);
    free(gaps);
    return 0;
}

int interaction_contact_sphere_plane_rep(const BoundaryPlaneRep *plane,
                                         const BoundarySphereRep *spheres,
                                         int n_sphere,
                                         InteractionResult *result,
                                         InteractionContactStats *stats)
{
    int i;
    int candidate_count = 0;
    int contacts = 0;
    double min_gap = 1.0e100;
    double max_gap = -1.0e100;
    double sum_gap = 0.0;
    double max_pen = 0.0;
    double reaction = 0.0;
    double *gaps = NULL;
    int gap_n = 0;
    int sample_n = 0;
    int nearest_id = -1;
    double nearest_center_y = 0.0;
    double nearest_radius = 0.0;
    double nearest_surface_y = 0.0;
    double nearest_computed_gap = 0.0;
    double nearest_reconstructed_gap = 0.0;

    if (!plane || !result) return -1;
    if (n_sphere > 0 && !spheres) return -1;

    contact_stats_init(stats, plane->face_y, plane->gap_tol);

    for (i = 0; i < n_sphere; ++i) {
        ContactDiscoveryFacts facts;
        ContactLawOutput law;
        EntityRef ea, eb;

        contact_discover_plane_rep(plane, &spheres[i], &facts);
        if (!facts.valid) continue;

        candidate_count++;
        law = contact_law_penalty_plane(facts.pen, plane->kn, plane->gap_tol,
                                        plane->normal_sign);

        contact_stats_sample(stats, &facts, law.active, &sample_n);

        if (facts.gap_raw < min_gap) {
            min_gap = facts.gap_raw;
            nearest_id = facts.sphere_id;
            nearest_center_y = facts.y;
            nearest_radius = facts.R;
            nearest_surface_y = facts.surface_y;
            nearest_computed_gap = facts.gap_raw;
            nearest_reconstructed_gap = facts.reconstructed;
        }
        if (facts.gap_raw > max_gap) max_gap = facts.gap_raw;
        sum_gap += facts.gap_raw;
        gap_n++;

        if (gap_n == 1) {
            gaps = (double *)malloc((size_t)n_sphere * sizeof(double));
            if (!gaps) return -1;
        }
        gaps[gap_n - 1] = facts.gap_raw;

        if (!law.active) continue;

        contact_bind_plane_adapter(plane, &facts, &ea, &eb);

        if (interaction_result_append(result, ea, eb,
                                      0.0, 1.0, 0.0,
                                      facts.pen,
                                      0.0, law.Fy, 0.0,
                                      1) != 0) {
            free(gaps);
            return -1;
        }

        reaction += fabs(law.Fy);
        contacts++;
        if (facts.pen > max_pen) max_pen = facts.pen;
    }

    contact_stats_finalize(stats, plane, candidate_count, contacts, gap_n, gaps,
                           min_gap, max_gap, sum_gap, max_pen, reaction,
                           nearest_id, nearest_center_y, nearest_radius,
                           nearest_surface_y, nearest_computed_gap,
                           nearest_reconstructed_gap);
    free(gaps);
    return 0;
}
