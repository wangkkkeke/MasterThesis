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
#define PLATE_GEOM_FLAT   0
#define PLATE_GEOM_ARC    1  /* concave Brazilian platen: pen = d - R */
#define PLATE_GEOM_CONVEX 2  /* convex cutter tip: pen = R - d */

typedef struct {
    const char *name;   /* "TopPlate" / "BottomPlate" */
    int body_id;        /* ProtoBody.id (BODY_RIGID) */
    int normal_sign;    /* -1 ceiling (top), +1 floor (bottom) */
    double face_y0;     /* initial contact-face y (plate facing specimen) */
    double kn;
    double x_lo, x_hi;  /* full plate width, typically [-Rd, Rd] */
    double cur_offset;  /* last u(t) from motion law */
    double gap_tol;
    /* 0 = flat; 1 = concave circular (Brazilian); 2 = convex cutter tip.
     * Center sits at (0, arc_cy0 + cur_offset). */
    int geom;
    double arc_R;
    double arc_alpha;   /* half-angle (rad), sector about ±y */
    double arc_cy0;     /* ARC center y at u=0; Cy = arc_cy0 + cur_offset */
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
    /* DEM mapping diagnostic: Sigma x*Fn; hit list for xbin/Hertz experiments */
    double reaction_dem_xf;
    double dem_uncovered_load; /* M1/M2: Fn_raw with no local FREE receiver */
    int dem_map_n;
    int dem_map_id[64];
    double dem_map_fn[64];
    int dem_map_bin_n;
    int dem_map_bin_valid[16];
    double dem_map_bin_x[16];
    double dem_map_bin_fn_raw[16];
    double dem_map_bin_fn_eff[16];
    double dem_map_bin_xf_raw[16];
    double dem_map_bin_xf_eff[16];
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
void plate_contact_set_parab_vel(PlateContact *p, double v_max, double t_ramp);
void plate_contact_set_arc(PlateContact *p, double R, double alpha_rad);
void plate_contact_set_convex_arc(PlateContact *p, double R, double alpha_rad);

void plate_contact_apply_to_fem(PlateContact *p, PlateContactPairs *pairs);
void plate_contact_apply_to_dem(PlateContact *p, PlateContactPairs *pairs);

/* Diagnostic: FREE-sphere flat-plate contact census (no force write). */
typedef struct {
    int contact_count;
    double sum_overlap;
    double max_overlap;
    double sum_force;
    double max_force;
} PlateDemContactStats;

int plate_contact_count_dem(const PlateContact *p);
int plate_contact_count_unique_dem(const PlateContact *a, const PlateContact *b);
void plate_contact_dem_stats_pair(const PlateContact *a, const PlateContact *b,
                                  PlateDemContactStats *out);

/* Diagnostic: sum |F| of FREE flat-plate contacts with |x-cx| <= x_half.
 * Does not modify forces; same kn/gap as apply path. */
double plate_contact_dem_reaction_band(const PlateContact *p, double cx,
                                       double x_half);
/* 0.5*(|R_top_band|+|R_bot_band|) */
double plate_p_dem_band(const PlateContact *a, const PlateContact *b, double cx,
                        double x_half);

double plate_contact_reaction_total(const PlateContact *p);
double plate_contact_load_avg(const PlateContact *a, const PlateContact *b);

static inline double plate_contact_ratio_dem(const PlateContact *p)
{
    int tot = p->contacts_fem + p->contacts_dem;
    if (tot < 1) return 0.0;
    return (double)p->contacts_dem / (double)tot;
}

static inline double plate_contact_arc_cy(const PlateContact *p)
{
    return p->arc_cy0 + p->cur_offset;
}

#endif /* CONTACT_PLATE_H */
