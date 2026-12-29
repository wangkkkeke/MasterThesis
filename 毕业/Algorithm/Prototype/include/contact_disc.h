#ifndef CONTACT_DISC_H
#define CONTACT_DISC_H

/*
 * B6-E: finite-thickness rigid disc vs DEM spheres (penalty).
 * Disc axis = +z through center; outer radius R_d; thickness W_c.
 * Does NOT modify plate_contact (2D convex arc stays separate).
 */

typedef struct {
    double cx, cy, cz;   /* center */
    double theta;        /* spin about +z (pose only; contact is axisymmetric) */
    double R_d;          /* outer radius */
    double W_c;          /* thickness along z */
    double kn;           /* penalty stiffness */
    double gap_tol;

    /* diagnostics (filled by apply) */
    double reaction;     /* sum |F| */
    double Fn;           /* net force on disc (+y upward on disc from rock) */
    double Fr;           /* net force on disc along -x (rolling resistance sense) */
    double Fs;           /* net force on disc along z */
    int    contacts;
    double max_pen;
} DiscContact;

void disc_contact_reset_stats(DiscContact *d);

/* Apply penalty forces to FREE spheres; reaction stats on disc. */
void disc_contact_apply_to_dem(DiscContact *d);

#endif /* CONTACT_DISC_H */
