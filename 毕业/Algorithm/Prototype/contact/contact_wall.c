#include <math.h>

#include "proto_api.h"
#include "contact_wall.h"

static double wall_height_now(const WallContact *w, double x, double z)
{
    double y0 = w->profile ? (w->profile(x, z, w->profile_ctx) + w->y_ref) : w->y_ref;
    return y0 + w->cur_offset;
}

void wall_contact_reset(WallContact *w)
{
    w->cur_offset = 0.0;
    w->reaction_fem = 0.0;
    w->reaction_dem = 0.0;
    w->contacts_fem = 0;
    w->contacts_dem = 0;
    w->max_pen_fem = 0.0;
    w->max_pen_dem = 0.0;
}

void wall_contact_advance(WallContact *w, double t)
{
    if (w->t_ramp > 0.0 && t < w->t_ramp) {
        w->cur_offset = w->disp_max * (t / w->t_ramp);
    } else {
        w->cur_offset = w->disp_max;
    }
}

/* normal_sign<0 : ceiling -- blocks point.y from exceeding the wall
 *   (e.g. a TOP platen pressing down). Penetration = point above wall.
 * normal_sign>0 : floor -- blocks point.y from going below the wall
 *   (e.g. a BOTTOM platen). Penetration = point below wall.
 * Compression only: a non-penetrating point gets exactly zero force
 * (no adhesion, matches WALL_CONTACT_DESIGN.md's "single-sided penalty"). */
void wall_contact_apply_to_fem(WallContact *w)
{
    int i;
    double reaction = 0.0;
    int contacts = 0;
    double max_pen = 0.0;

    for (i = 0; i < node_num; ++i) {
        double x = node_x[i], y = node_y[i], z = node_z[i];
        double wall_y, pen, F;

        if (x < w->x_lo || x > w->x_hi) continue;
        wall_y = wall_height_now(w, x, z);

        if (w->normal_sign < 0) {
            pen = y - wall_y;
            if (pen <= -w->gap_tol) continue;
            F = -w->kn * (pen + w->gap_tol);
        } else {
            pen = wall_y - y;
            if (pen <= -w->gap_tol) continue;
            F = w->kn * (pen + w->gap_tol);
        }

        node_fy[i] += F;
        reaction += fabs(F);
        contacts++;
        if (pen > max_pen) max_pen = pen;
    }

    w->reaction_fem = reaction;
    w->contacts_fem = contacts;
    w->max_pen_fem = max_pen;
}

void wall_contact_apply_to_dem(WallContact *w)
{
    int i;
    double reaction = 0.0;
    int contacts = 0;
    double max_pen = 0.0;

    for (i = 0; i < sphere_num; ++i) {
        double x, y, z, R, wall_y, pen, F;

        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        x = sphere_x[i]; y = sphere_y[i]; z = sphere_z[i]; R = sphere_radius[i];
        if (x < w->x_lo || x > w->x_hi) continue;
        wall_y = wall_height_now(w, x, z);

        if (w->normal_sign < 0) {
            pen = (y + R) - wall_y;
            if (pen <= -w->gap_tol) continue;
            F = -w->kn * (pen + w->gap_tol);
        } else {
            pen = wall_y - (y - R);
            if (pen <= -w->gap_tol) continue;
            F = w->kn * (pen + w->gap_tol);
        }

        sphere_fy[i] += F;
        reaction += fabs(F);
        contacts++;
        if (pen > max_pen) max_pen = pen;
    }

    w->reaction_dem = reaction;
    w->contacts_dem = contacts;
    w->max_pen_dem = max_pen;
}
