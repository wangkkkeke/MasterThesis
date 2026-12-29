#include <stdio.h>
#include <stdlib.h>

#include "pp_contact_table.h"

int pp_contact_num = 0;
int *pp_contact_sphereA = 0;
int *pp_contact_sphereB = 0;
char *pp_contact_active = 0;
double *pp_contact_kn = 0;

static int g_pp_contact_cap = 0;

int pp_contact_table_init(int capacity)
{
    if (capacity <= 0) return -1;
    pp_contact_table_free();
    pp_contact_sphereA = (int *)calloc((size_t)capacity, sizeof(int));
    pp_contact_sphereB = (int *)calloc((size_t)capacity, sizeof(int));
    pp_contact_active = (char *)calloc((size_t)capacity, sizeof(char));
    pp_contact_kn = (double *)calloc((size_t)capacity, sizeof(double));
    if (!pp_contact_sphereA || !pp_contact_sphereB || !pp_contact_active ||
        !pp_contact_kn) {
        pp_contact_table_free();
        return -1;
    }
    g_pp_contact_cap = capacity;
    pp_contact_num = 0;
    return 0;
}

void pp_contact_table_clear(void)
{
    pp_contact_num = 0;
}

void pp_contact_table_free(void)
{
    free(pp_contact_sphereA); pp_contact_sphereA = 0;
    free(pp_contact_sphereB); pp_contact_sphereB = 0;
    free(pp_contact_active); pp_contact_active = 0;
    free(pp_contact_kn); pp_contact_kn = 0;
    g_pp_contact_cap = 0;
    pp_contact_num = 0;
}

int pp_contact_finalize(double default_kn)
{
    int c;
    double kn = default_kn;
    if (kn <= 0.0)
        kn = 1.0e3;
    for (c = 0; c < pp_contact_num; ++c) {
        /* topology finalize: draft rows become ACTIVE */
        pp_contact_active[c] = PP_CONTACT_ACTIVE;
        if (pp_contact_kn[c] <= 0.0)
            pp_contact_kn[c] = kn;
    }
    printf("[Contact] finalize: n_contact=%d kn=%.3e\n", pp_contact_num, kn);
    return 0;
}

int pp_contact_table_capacity(void)
{
    return g_pp_contact_cap;
}
