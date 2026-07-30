#ifndef BODY_TYPES_H
#define BODY_TYPES_H

/*
 * ADR014 — BodyType abstraction (independent of Gmsh Physical ID).
 *
 * Import maps Physical → Body once; Solver/Contact must use BodyType only.
 * Never scatter: if (physical == 4) ...
 *
 * Rigid Body participates in contact only, not in symbiotic coupling.
 */

#define BODY_SPECIMEN 0
#define BODY_RIGID    1

#define PROTO_MAX_BODY 16
#define PROTO_MAX_PHYS_PER_BODY 8

typedef struct {
    int id;           /* body index 0..n_body-1 */
    int type;         /* BODY_SPECIMEN or BODY_RIGID */
    const char *name;
    int n_phys;
    int phys_ids[PROTO_MAX_PHYS_PER_BODY];
    int tet_count;    /* diagnostic: tets tagged with these physicals in .msh */
    int allow_sphere; /* 1 = specimen packing; 0 = rigid */
    int allow_bond;   /* 1 = specimen; 0 = rigid */
} ProtoBody;

/* Brazilian BR1.5 default map (ADR014). */
static inline void body_registry_br15(ProtoBody *out, int *n_out)
{
    ProtoBody *b;
    *n_out = 3;

    b = &out[0];
    b->id = 0;
    b->type = BODY_SPECIMEN;
    b->name = "Specimen";
    b->n_phys = 3;
    b->phys_ids[0] = 1; /* RightFEM */
    b->phys_ids[1] = 2; /* DEM Strip / DEMVoid */
    b->phys_ids[2] = 3; /* LeftFEM */
    b->tet_count = 0;
    b->allow_sphere = 1;
    b->allow_bond = 1;

    b = &out[1];
    b->id = 1;
    b->type = BODY_RIGID;
    b->name = "TopPlate";
    b->n_phys = 1;
    b->phys_ids[0] = 5; /* UpperRigidPlate */
    b->tet_count = 0;
    b->allow_sphere = 0;
    b->allow_bond = 0;

    b = &out[2];
    b->id = 2;
    b->type = BODY_RIGID;
    b->name = "BottomPlate";
    b->n_phys = 1;
    b->phys_ids[0] = 4; /* LowerRigidPlate */
    b->tet_count = 0;
    b->allow_sphere = 0;
    b->allow_bond = 0;
}

static inline int body_type_from_physical_br15(int phys_id)
{
    if (phys_id == 1 || phys_id == 2 || phys_id == 3) return BODY_SPECIMEN;
    if (phys_id == 4 || phys_id == 5) return BODY_RIGID;
    return -1;
}

static inline const char *body_type_name(int type)
{
    if (type == BODY_SPECIMEN) return "BODY_SPECIMEN";
    if (type == BODY_RIGID) return "BODY_RIGID";
    return "BODY_UNKNOWN";
}

#endif /* BODY_TYPES_H */
