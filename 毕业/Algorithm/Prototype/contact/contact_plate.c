#include <math.h>

#include "proto_api.h"
#include "contact_plate.h"

void plate_contact_reset(PlateContact *p)
{
    p->cur_offset = 0.0;
    p->reaction_fem = 0.0;
    p->reaction_dem = 0.0;
    p->contacts_fem = 0;
    p->contacts_dem = 0;
    p->max_pen_fem = 0.0;
    p->max_pen_dem = 0.0;
}

void plate_contact_set_ramp(PlateContact *p, double u_max, double t_ramp)
{
    plate_motion_init_ramp(&p->motion, u_max, t_ramp);
    p->disp_max = u_max;
    p->t_ramp = t_ramp;
}

void plate_contact_advance(PlateContact *p, double t)
{
    /* Prefer motion law. If driver only set legacy disp_max/t_ramp, sync once. */
    if (p->motion.mode == PLATE_MOTION_RAMP &&
        p->motion.u_max == 0.0 && p->motion.t_ramp == 0.0 &&
        (p->disp_max != 0.0 || p->t_ramp != 0.0)) {
        plate_motion_init_ramp(&p->motion, p->disp_max, p->t_ramp);
    }
    p->cur_offset = plate_motion_u(&p->motion, t);
}

double plate_contact_face_y(const PlateContact *p)
{
    return p->face_y0 + p->cur_offset;
}

double plate_contact_reaction_total(const PlateContact *p)
{
    return p->reaction_fem + p->reaction_dem;
}

double plate_contact_load_avg(const PlateContact *a, const PlateContact *b)
{
    double ra = fabs(plate_contact_reaction_total(a));
    double rb = fabs(plate_contact_reaction_total(b));
    return 0.5 * (ra + rb);
}

static void record_pair(PlateContactPairs *pairs, const PlateContact *p,
                        double x, double y, double z, int kind)
{
    if (!pairs || pairs->n >= PLATE_PAIR_CAP) return;
    pairs->x[pairs->n] = x;
    pairs->y[pairs->n] = y;
    pairs->z[pairs->n] = z;
    pairs->kind[pairs->n] = kind;
    pairs->plate[pairs->n] = p->body_id;
    pairs->n++;
}

void plate_contact_apply_to_fem(PlateContact *p, PlateContactPairs *pairs)
{
    int i;
    double reaction = 0.0;
    int contacts = 0;
    double max_pen = 0.0;
    double face_y = plate_contact_face_y(p);

    for (i = 0; i < node_num; ++i) {
        double x = node_x[i], y = node_y[i], z = node_z[i];
        double pen, F;

        if (x < p->x_lo || x > p->x_hi) continue;

        if (p->normal_sign < 0) {
            pen = y - face_y;
            if (pen <= -p->gap_tol) continue;
            F = -p->kn * (pen + p->gap_tol);
        } else {
            pen = face_y - y;
            if (pen <= -p->gap_tol) continue;
            F = p->kn * (pen + p->gap_tol);
        }

        node_fy[i] += F;
        reaction += fabs(F);
        contacts++;
        if (pen > max_pen) max_pen = pen;
        record_pair(pairs, p, x, y, z, 0);
    }

    p->reaction_fem = reaction;
    p->contacts_fem = contacts;
    p->max_pen_fem = max_pen;
}

void plate_contact_apply_to_dem(PlateContact *p, PlateContactPairs *pairs)
{
    int i;
    double reaction = 0.0;
    int contacts = 0;
    double max_pen = 0.0;
    double face_y = plate_contact_face_y(p);

    for (i = 0; i < sphere_num; ++i) {
        double x, y, z, R, pen, F;

        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        x = sphere_x[i];
        y = sphere_y[i];
        z = sphere_z[i];
        R = sphere_radius[i];
        if (x < p->x_lo || x > p->x_hi) continue;

        if (p->normal_sign < 0) {
            pen = (y + R) - face_y;
            if (pen <= -p->gap_tol) continue;
            F = -p->kn * (pen + p->gap_tol);
        } else {
            pen = face_y - (y - R);
            if (pen <= -p->gap_tol) continue;
            F = p->kn * (pen + p->gap_tol);
        }

        sphere_fy[i] += F;
        reaction += fabs(F);
        contacts++;
        if (pen > max_pen) max_pen = pen;
        record_pair(pairs, p, x, y, z, 1);
    }

    p->reaction_dem = reaction;
    p->contacts_dem = contacts;
    p->max_pen_dem = max_pen;
}
