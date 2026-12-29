#include <stdio.h>
#include <stdlib.h>

#include "candidate_pair.h"

int candidate_list_init(CandidateList *list, int capacity)
{
    if (!list || capacity <= 0) return -1;
    list->pairs = (CandidatePair *)malloc(sizeof(CandidatePair) * (size_t)capacity);
    if (!list->pairs) return -1;
    list->n = 0;
    list->cap = capacity;
    return 0;
}

void candidate_list_clear(CandidateList *list)
{
    if (!list) return;
    list->n = 0;
}

void candidate_list_free(CandidateList *list)
{
    if (!list) return;
    free(list->pairs);
    list->pairs = 0;
    list->n = 0;
    list->cap = 0;
}

int candidate_list_push(CandidateList *list, int id_a, int id_b,
                        double dist, double gap, int flags)
{
    CandidatePair *p;
    int lo, hi;
    if (!list || !list->pairs) return -1;
    if (id_a == id_b) {
        fprintf(stderr, "[Candidate] reject id_a == id_b (%d)\n", id_a);
        return -1;
    }
    if (list->n >= list->cap) {
        fprintf(stderr, "[Candidate] overflow cap=%d\n", list->cap);
        return -1;
    }
    /* Canonical unordered pair: always id_a < id_b */
    if (id_a < id_b) {
        lo = id_a;
        hi = id_b;
    } else {
        lo = id_b;
        hi = id_a;
    }
    p = &list->pairs[list->n];
    p->id_a = lo;
    p->id_b = hi;
    p->dist = dist;
    p->gap = gap;
    p->flags = flags;
    list->n++;
    return 0;
}
