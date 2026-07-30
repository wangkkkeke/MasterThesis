#include <math.h>
#include <stddef.h>

#include "proto_soa.h"
#include "proto_types.h"
#include "dem_boundary_completion.h"

/* Signed gap from a sphere's near surface to the boundary, using the same
 * sign convention as WallContact::apply_to_dem (positive = still short of
 * the surface / not yet touching, per the header's convention: for
 * normal_sign<0 (ceiling) gap = wall_y - (y+R); for normal_sign>0 (floor)
 * gap = (y-R) - wall_y). */
static double gap_of(int normal_sign, double wall_y, double y, double R)
{
    if (normal_sign < 0) return wall_y - (y + R);
    return (y - R) - wall_y;
}

double dem_boundary_min_gap(WallProfileFn profile, void *profile_ctx,
                             int normal_sign, double x_lo, double x_hi)
{
    int i;
    double min_gap = 1.0e300;
    for (i = 0; i < sphere_num; ++i) {
        double x = sphere_x[i], y = sphere_y[i], z = sphere_z[i], R = sphere_radius[i];
        double wall_y, gap;
        if (x < x_lo || x > x_hi) continue;
        wall_y = profile(x, z, profile_ctx);
        gap = gap_of(normal_sign, wall_y, y, R);
        if (gap < min_gap) min_gap = gap;
    }
    return min_gap;
}

int dem_boundary_complete(WallProfileFn profile, void *profile_ctx,
                           int normal_sign, double x_lo, double x_hi,
                           double column_tol,
                           double R, double mass, double skip_gap_tol,
                           int *out_added)
{
    int n0 = sphere_num; /* snapshot: only existing spheres are projection sources */
    int i, j, added = 0;

    if (column_tol <= 0.0) return -1;

    for (i = 0; i < n0; ++i) {
        double xi = sphere_x[i], zi = sphere_z[i];
        double wall_y, gap_i, y_new;
        int is_outermost = 1;

        if (xi < x_lo || xi > x_hi) continue;
        wall_y = profile(xi, zi, profile_ctx);
        gap_i = gap_of(normal_sign, wall_y, sphere_y[i], sphere_radius[i]);

        /* i must be the (unique) outermost sphere in its column: no other
         * existing sphere within column_tol may have a strictly smaller
         * gap. Ties (equal gap) are resolved by lower index, so exactly
         * one projection happens per column. */
        for (j = 0; j < n0; ++j) {
            double gap_j;
            if (j == i) continue;
            if (fabs(sphere_x[j] - xi) > column_tol) continue;
            gap_j = gap_of(normal_sign, profile(sphere_x[j], sphere_z[j], profile_ctx),
                            sphere_y[j], sphere_radius[j]);
            if (gap_j < gap_i || (gap_j == gap_i && j < i)) { is_outermost = 0; break; }
        }
        if (!is_outermost) continue;
        if (gap_i <= skip_gap_tol) continue; /* already touching close enough */

        {
            int idx = sphere_num;
            if (idx >= proto_cap_sphere) return -1;

            y_new = (normal_sign < 0) ? (wall_y - R) : (wall_y + R);

            sphere_x[idx] = xi;
            sphere_y[idx] = y_new;
            sphere_z[idx] = zi;
            sphere_vx[idx] = sphere_vy[idx] = sphere_vz[idx] = 0.0;
            sphere_ax[idx] = sphere_ay[idx] = sphere_az[idx] = 0.0;
            sphere_fx[idx] = sphere_fy[idx] = sphere_fz[idx] = 0.0;
            sphere_radius[idx] = R;
            sphere_mass[idx] = mass;
            sphere_motion_mode[idx] = MOTION_UNSET;
            sphere_region[idx] = REGION_UNSET;
            sphere_hostTet[idx] = HOST_INVALID;
            sphere_N1[idx] = sphere_N2[idx] = sphere_N3[idx] = sphere_N4[idx] = 0.0;

            sphere_num = idx + 1;
            added++;
        }
    }

    if (out_added) *out_added = added;
    return 0;
}
