#ifndef PP_STATE_POLICY_H
#define PP_STATE_POLICY_H

/*
 * ADR027 — PP runtime state policy (Law/State layer).
 * Bond break → optional Contact enable/create. Not a Neighbor concern.
 */

typedef enum {
    PP_STATE_CONTACT_NEVER = 0,
    PP_STATE_CONTACT_ON_BREAK_ENABLE = 1,
    PP_STATE_CONTACT_ON_BREAK_CREATE = 2,
    PP_STATE_CONTACT_ALWAYS_OVERLAP = 3
} PpStateContactPolicy;

extern int proto_pp_state_contact_policy; /* default PP_STATE_CONTACT_NEVER */

/* Called after bond_check_break marks BOND_BROKEN; contract hook (stub ok). */
void pp_state_on_bond_break(int bond_index, int break_step);

#endif /* PP_STATE_POLICY_H */
