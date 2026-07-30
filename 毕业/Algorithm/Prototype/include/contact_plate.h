#ifndef CONTACT_PLATE_H
#define CONTACT_PLATE_H

/*
 * ADR014 — Rigid Plate Contact (flat platen → Specimen).
 *
 * RigidBody participates in contact only, not in symbiotic coupling.
 * Contact uses BodyType / ContactBody identity; never if (physical==4).
 *
 * Motion history: PlateMotionLaw (plate_motion.h).
 * Contact only sets face_y = face_y0 + u(t). Penalty unchanged.
 * Reactions are Measured, not prescribed BCs.
 */

#include "plate_motion.h"

#define PLATE_PAIR_CAP 8192

typedef struct {
    const char *name;   /* "TopPlate" / "BottomPlate" */
    int body_id;        /* ProtoBody.id (BODY_RIGID) */
    int normal_sign;    /* -1 ceiling (top), +1 floor (bottom) */
    double face_y0;     /* initial contact-face y (plate facing specimen) */
    double kn;
    double x_lo, x_hi;  /* full plate width, typically [-Rd, Rd] */
    double cur_offset;  /* last u(t) from motion law */
    double gap_tol;
    PlateMotionLaw motion;

    /* Legacy mirrors for older drivers; prefer plate_contact_set_ramp / motion */
    double disp_max;
    double t_ramp;

    /* Measured reactions (penalty), not BC */
    double reaction_fem;
    double reaction_dem;
    int contacts_fem;
    int contacts_dem;
    double max_pen_fem;
    double max_pen_dem;
} PlateContact;

typedef struct {
    int n;
    double x[PLATE_PAIR_CAP];
    double y[PLATE_PAIR_CAP];
    double z[PLATE_PAIR_CAP];
    int kind[PLATE_PAIR_CAP];
    int plate[PLATE_PAIR_CAP];
} PlateContactPairs;

void plate_contact_reset(PlateContact *p);
void plate_contact_advance(PlateContact *p, double t);
double plate_contact_face_y(const PlateContact *p);
void plate_contact_set_ramp(PlateContact *p, double u_max, double t_ramp);

void plate_contact_apply_to_fem(PlateContact *p, PlateContactPairs *pairs);
void plate_contact_apply_to_dem(PlateContact *p, PlateContactPairs *pairs);

double plate_contact_reaction_total(const PlateContact *p);
double plate_contact_load_avg(const PlateContact *a, const PlateContact *b);

static inline double plate_contact_ratio_dem(const PlateContact *p)
{
    int tot = p->contacts_fem + p->contacts_dem;
    if (tot < 1) return 0.0;
    return (double)p->contacts_dem / (double)tot;
}

#endif /* CONTACT_PLATE_H */
