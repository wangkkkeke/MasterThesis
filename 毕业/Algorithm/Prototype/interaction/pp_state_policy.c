#include <stdio.h>

#include "proto_api.h"
#include "pp_state_policy.h"
#include "pp_contact_table.h"

int proto_pp_state_contact_policy = PP_STATE_CONTACT_NEVER;

void pp_state_on_bond_break(int bond_index, int break_step)
{
    int a, c, i;
    int policy = proto_pp_state_contact_policy;

    if (bond_index < 0 || bond_index >= bond_num)
        return;
    if (policy == PP_STATE_CONTACT_NEVER ||
        policy == PP_STATE_CONTACT_ALWAYS_OVERLAP)
        return;

    a = bond_sphereA[bond_index];
    c = bond_sphereB[bond_index];
    if (a > c) {
        int t = a;
        a = c;
        c = t;
    }

    for (i = 0; i < pp_contact_num; ++i) {
        if (pp_contact_sphereA[i] == a && pp_contact_sphereB[i] == c) {
            if (policy == PP_STATE_CONTACT_ON_BREAK_ENABLE ||
                policy == PP_STATE_CONTACT_ON_BREAK_CREATE) {
                pp_contact_active[i] = PP_CONTACT_ACTIVE;
                printf("[PP_State] break bond %d step %d -> enable contact (%d,%d)\n",
                       bond_index, break_step, a, c);
            }
            return;
        }
    }

    if (policy == PP_STATE_CONTACT_ON_BREAK_ENABLE) {
        /* row missing: ENABLE does not create (Builder/State separation) */
        printf("[PP_State] break bond %d: ENABLE but no contact row (%d,%d)\n",
               bond_index, a, c);
        return;
    }

    if (policy == PP_STATE_CONTACT_ON_BREAK_CREATE &&
        pp_contact_num < pp_contact_table_capacity()) {
        i = pp_contact_num;
        pp_contact_sphereA[i] = a;
        pp_contact_sphereB[i] = c;
        pp_contact_kn[i] = 0.0;
        pp_contact_active[i] = PP_CONTACT_ACTIVE;
        pp_contact_num++;
        printf("[PP_State] break bond %d step %d -> create contact (%d,%d)\n",
               bond_index, break_step, a, c);
    }
}
