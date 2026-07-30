#ifndef INTERACTION_RESULT_H
#define INTERACTION_RESULT_H

#include "entity_ref.h"

/*
 * ADR020 — Interaction Result SoA (Target VS-1 minimum).
 */

#define INTERACTION_RESULT_CAP 8192

typedef struct {
    int n;
    int cap;

    int *interaction_id;

    int *entity_a_type;
    int *entity_a_id;
    int *entity_b_type;
    int *entity_b_id;

    double *nx;
    double *ny;
    double *nz;
    double *gap;

    double *fx;
    double *fy;
    double *fz;

    int *active;
} InteractionResult;

int  interaction_result_init(InteractionResult *ir, int cap);
void interaction_result_free(InteractionResult *ir);
void interaction_result_clear(InteractionResult *ir);

int interaction_result_append(InteractionResult *ir,
                              EntityRef a,
                              EntityRef b,
                              double nx, double ny, double nz,
                              double gap,
                              double fx, double fy, double fz,
                              int active);

#endif /* INTERACTION_RESULT_H */
