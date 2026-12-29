#include <math.h>
#include <stdio.h>

#include "proto_api.h"
#include "interaction_build.h"
#include "pp_contact_table.h"

static int contact_cand_accepts(const CandidatePair *p, BuildPolicyContact policy,
                                double gap_contact_build)
{
    double overlap, lam, Ri, Rj;

    Ri = sphere_radius[p->id_a];
    Rj = sphere_radius[p->id_b];
    overlap = (Ri + Rj) - p->dist;
    lam = (Ri + Rj > 0.0) ? p->dist / (Ri + Rj) : 0.0;
    (void)lam;

    switch (policy) {
    case BUILD_CONTACT_FROM_CANDIDATE_ALL:
        return 1;
    case BUILD_CONTACT_OVERLAP_ONLY:
        return overlap > 1.0e-18;
    case BUILD_CONTACT_GAP_LE:
        return p->gap <= gap_contact_build + 1.0e-15;
    default:
        fprintf(stderr, "[ContactBuilder] unknown policy %d\n", (int)policy);
        return 0;
    }
}

int interaction_build_contacts_from_candidates(const CandidateList *cands,
                                               BuildPolicyContact policy,
                                               double gap_contact_build)
{
    int i, n = 0;
    int a, c;

    if (!cands) {
        fprintf(stderr, "[ContactBuilder] null candidates\n");
        return -1;
    }
    pp_contact_table_clear();

    for (i = 0; i < cands->n; ++i) {
        if (!contact_cand_accepts(&cands->pairs[i], policy, gap_contact_build))
            continue;
        if (n >= pp_contact_table_capacity()) {
            fprintf(stderr, "[ContactBuilder] overflow\n");
            return -1;
        }
        a = cands->pairs[i].id_a;
        c = cands->pairs[i].id_b;
        pp_contact_sphereA[n] = a;
        pp_contact_sphereB[n] = c;
        pp_contact_kn[n] = 0.0;
        pp_contact_active[n] = PP_CONTACT_INACTIVE;
        n++;
    }
    pp_contact_num = n;
    printf("[ContactBuilder] policy=%d n_cand=%d n_contact=%d\n",
           (int)policy, cands->n, pp_contact_num);
    return 0;
}
