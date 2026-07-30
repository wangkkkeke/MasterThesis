#ifndef BOND_RESULT_EMIT_H
#define BOND_RESULT_EMIT_H

#include "interaction_result.h"

/*
 * G-MIG-1 — Bond dual-record force emit (ADR023).
 * Does not modify bond_force.c or InteractionResult schema.
 */

/* Pack active bonds into ir (dual entity_b records per bond). Updates bond_fn/fs. */
int bond_pack_force_result(InteractionResult *ir);

/* Pack + interaction_assembly_apply -> sphere_f. Updates bond_fn/fs. */
int bond_emit_force_via_result(void);

#endif /* BOND_RESULT_EMIT_H */
