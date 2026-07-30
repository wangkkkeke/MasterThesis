#ifndef ENTITY_REF_H
#define ENTITY_REF_H

/*
 * ADR020 — typed entity reference (concept only; no persistent pointers).
 */

typedef enum {
    ENTITY_SPHERE   = 0,
    ENTITY_BOUNDARY = 1,
    ENTITY_NODE     = 2
} EntityType;

typedef struct {
    EntityType type;
    int        id;
} EntityRef;

#endif /* ENTITY_REF_H */
