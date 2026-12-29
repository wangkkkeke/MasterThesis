#include <stdio.h>

#include "proto_api.h"
#include "interaction_pp_law.h"
#include "bond_pb.h"

/*
 * ADR027 Phase 3 — dispatch PP forces by law.
 * Default BOND_LED: exactly pre-Phase-3 bond path (emit or compute).
 * CONTACT_ONLY: soft overlap only.
 * CONTACT_PLUS_BOND: bond then contact (additive).
 *
 * Contact source:
 *   proto_pp_contact_consume_table == 0 (default): O(N^2) pp_contact_compute_force
 *   == 1: table-driven pp_contact_compute_force_from_table (Capability path)
 */
static void apply_contact_force(void)
{
    if (proto_pp_contact_consume_table)
        pp_contact_compute_force_from_table();
    else
        pp_contact_compute_force();
}

static void apply_bond_force(void)
{
    if (proto_bond_mech_law == BOND_MECH_PARALLEL_MIN) {
        /* PARALLEL_MIN: direct force path only (emit not supported in v0.1) */
        bond_compute_force_parallel();
        return;
    }
    if (proto_bond_emit_via_result)
        bond_emit_force_via_result();
    else
        bond_compute_force();
}

void pp_apply_interaction_law(void)
{
    int law = proto_pp_interaction_law;

    switch (law) {
    case PP_LAW_CONTACT_ONLY:
        apply_contact_force();
        break;

    case PP_LAW_CONTACT_PLUS_BOND:
        apply_bond_force();
        apply_contact_force();
        break;

    case PP_LAW_BOND_LED:
    default:
        if (law != PP_LAW_BOND_LED && law != 0) {
            fprintf(stderr, "[PP_LAW] unknown law=%d → BOND_LED\n", law);
        }
        apply_bond_force();
        break;
    }
}
