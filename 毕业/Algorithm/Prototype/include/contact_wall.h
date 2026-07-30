#ifndef CONTACT_WALL_H
#define CONTACT_WALL_H

/*
 * Rigid Analytical Wall Contact (Penalty Method) -- Boundary Interaction
 * layer, see WALL_CONTACT_DESIGN.md.
 *
 * A WallContact is a RIGID, kinematically-driven, analytical surface
 * (no Tet/Sphere/Proxy/Bond of its own). It only pushes on the specimen
 * (FEM nodes, DEM Free spheres); it never gets pushed back into the
 * solver's own integration -- its own "reaction" is a diagnostic
 * (sum of contact forces it applied), not a force balanced by anything.
 *
 * Design principle (frozen, applies to ALL future Benchmarks):
 *   Contact is a Boundary Interaction; InterfaceBond is an Internal
 *   Material Interaction. The two must remain completely independent in
 *   both implementation and data structures -- never mix them.
 */

typedef double (*WallProfileFn)(double x, double z, void *ctx);

typedef struct {
    const char *id;         /* "Top" / "Bottom" / ... -- printf/report only */
    int    normal_sign;     /* +1: blocks point.y < wall_y (floor, e.g. bottom
                                platen); -1: blocks point.y > wall_y (ceiling,
                                e.g. top platen) */
    WallProfileFn profile;  /* reference profile y0(x,z); NULL => flat y_ref */
    void  *profile_ctx;
    double y_ref;           /* flat-wall reference height, or additive offset
                                when profile != NULL */
    double kn;              /* penalty normal stiffness (force/length) */
    double disp_max;        /* signed target normal displacement, ramp-then-hold */
    double t_ramp;
    double x_lo, x_hi;      /* lateral filter (contact arc/width); pass
                                -HUGE_VAL/+HUGE_VAL for "everywhere" */
    double cur_offset;      /* current wall offset, maintained by wall_contact_advance */
    double gap_tol;         /* contact-detection tolerance (same spirit as
                                Initial Contact Bonding's gap_tol): a point
                                counts as "in contact" once gap<=gap_tol, not
                                only once gap<=0; force stays continuous
                                across that threshold (F=kn*(pen+gap_tol),
                                zero exactly at gap==gap_tol). Default 0.0
                                reduces to strict "pen>0" contact -- needed
                                because a DEM sphere PACK's outermost row is
                                inherently recessed by up to ~R from a
                                continuum reference surface (grid
                                quantization), unlike a continuum FEM
                                boundary, which touches the wall exactly. */

    /* ---- diagnostics, written by wall_contact_apply_* -- callers read
     * these, never sum return values or touch node_fx[]/sphere_fx[] directly ---- */
    double reaction_fem;    /* sum |F| applied to FEM nodes this call */
    double reaction_dem;    /* sum |F| applied to DEM Free spheres this call */
    int    contacts_fem;    /* number of FEM nodes currently penetrating */
    int    contacts_dem;    /* number of DEM Free spheres currently penetrating */
    double max_pen_fem;     /* max penetration depth this call (FEM), for
                                BR1.1 Numerical Stability Audit -- large or
                                growing values indicate contact chatter/
                                divergence, not just "reaction is nonzero". */
    double max_pen_dem;
} WallContact;

/* Zero cur_offset and all diagnostics (call once before the time loop). */
void wall_contact_reset(WallContact *w);

/* Update cur_offset from disp_max/t_ramp for the given simulation time
 * (ramp then hold; disp_max==0 keeps the wall fixed at its reference). */
void wall_contact_advance(WallContact *w, double t);

/* Detect penetration + apply penalty force in one pass over ALL FEM
 * nodes / DEM Free spheres (filtered by x_lo/x_hi); writes
 * reaction_fem/contacts_fem or reaction_dem/contacts_dem. Compression
 * only (no adhesion) -- a point that is not penetrating gets no force. */
void wall_contact_apply_to_fem(WallContact *w);
void wall_contact_apply_to_dem(WallContact *w);

#endif /* CONTACT_WALL_H */
