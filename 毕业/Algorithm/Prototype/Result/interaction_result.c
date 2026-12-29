#include <stdlib.h>
#include <string.h>

#include "interaction_result.h"

static int ir_grow(InteractionResult *ir)
{
    int new_cap;
    size_t sz;
    int *pi;
    double *pd;

    if (!ir) return -1;
    if (ir->n < ir->cap) return 0;

    new_cap = ir->cap ? ir->cap * 2 : INTERACTION_RESULT_CAP;
    if (new_cap > INTERACTION_RESULT_CAP) new_cap = INTERACTION_RESULT_CAP;
    if (new_cap <= ir->cap) return -1;

    sz = (size_t)new_cap;

#define GROW_INT(field) \
    pi = (int *)realloc(ir->field, sz * sizeof(int)); \
    if (!pi) return -1; \
    ir->field = pi

#define GROW_DBL(field) \
    pd = (double *)realloc(ir->field, sz * sizeof(double)); \
    if (!pd) return -1; \
    ir->field = pd

    GROW_INT(interaction_id);
    GROW_INT(entity_a_type);
    GROW_INT(entity_a_id);
    GROW_INT(entity_b_type);
    GROW_INT(entity_b_id);
    GROW_INT(active);
    GROW_DBL(nx);
    GROW_DBL(ny);
    GROW_DBL(nz);
    GROW_DBL(gap);
    GROW_DBL(fx);
    GROW_DBL(fy);
    GROW_DBL(fz);

#undef GROW_INT
#undef GROW_DBL

    ir->cap = new_cap;
    return 0;
}

int interaction_result_init(InteractionResult *ir, int cap)
{
    if (!ir) return -1;
    if (cap <= 0) cap = INTERACTION_RESULT_CAP;
    if (cap > INTERACTION_RESULT_CAP) cap = INTERACTION_RESULT_CAP;

    memset(ir, 0, sizeof(*ir));
    ir->cap = cap;
    ir->n = 0;

    ir->interaction_id = (int *)calloc((size_t)cap, sizeof(int));
    ir->entity_a_type = (int *)calloc((size_t)cap, sizeof(int));
    ir->entity_a_id = (int *)calloc((size_t)cap, sizeof(int));
    ir->entity_b_type = (int *)calloc((size_t)cap, sizeof(int));
    ir->entity_b_id = (int *)calloc((size_t)cap, sizeof(int));
    ir->active = (int *)calloc((size_t)cap, sizeof(int));
    ir->nx = (double *)calloc((size_t)cap, sizeof(double));
    ir->ny = (double *)calloc((size_t)cap, sizeof(double));
    ir->nz = (double *)calloc((size_t)cap, sizeof(double));
    ir->gap = (double *)calloc((size_t)cap, sizeof(double));
    ir->fx = (double *)calloc((size_t)cap, sizeof(double));
    ir->fy = (double *)calloc((size_t)cap, sizeof(double));
    ir->fz = (double *)calloc((size_t)cap, sizeof(double));

    if (!ir->interaction_id || !ir->entity_a_type || !ir->entity_a_id ||
        !ir->entity_b_type || !ir->entity_b_id || !ir->active ||
        !ir->nx || !ir->ny || !ir->nz || !ir->gap ||
        !ir->fx || !ir->fy || !ir->fz) {
        interaction_result_free(ir);
        return -1;
    }
    return 0;
}

void interaction_result_free(InteractionResult *ir)
{
    if (!ir) return;
    free(ir->interaction_id);
    free(ir->entity_a_type);
    free(ir->entity_a_id);
    free(ir->entity_b_type);
    free(ir->entity_b_id);
    free(ir->active);
    free(ir->nx);
    free(ir->ny);
    free(ir->nz);
    free(ir->gap);
    free(ir->fx);
    free(ir->fy);
    free(ir->fz);
    memset(ir, 0, sizeof(*ir));
}

void interaction_result_clear(InteractionResult *ir)
{
    if (ir) ir->n = 0;
}

int interaction_result_append(InteractionResult *ir,
                              EntityRef a,
                              EntityRef b,
                              double nx, double ny, double nz,
                              double gap,
                              double fx, double fy, double fz,
                              int active)
{
    int k;

    if (!ir) return -1;
    if (ir->n >= INTERACTION_RESULT_CAP) return -1;
    if (ir->n >= ir->cap && ir_grow(ir) != 0) return -1;

    k = ir->n;
    ir->interaction_id[k] = k;
    ir->entity_a_type[k] = (int)a.type;
    ir->entity_a_id[k] = a.id;
    ir->entity_b_type[k] = (int)b.type;
    ir->entity_b_id[k] = b.id;
    ir->nx[k] = nx;
    ir->ny[k] = ny;
    ir->nz[k] = nz;
    ir->gap[k] = gap;
    ir->fx[k] = fx;
    ir->fy[k] = fy;
    ir->fz[k] = fz;
    ir->active[k] = active;
    ir->n++;
    return 0;
}
