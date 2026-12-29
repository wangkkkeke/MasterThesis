#ifndef PP_CONTACT_TABLE_H
#define PP_CONTACT_TABLE_H

/*
 * ADR027 — PP particle–particle Contact topology table (CAP-Bld-C output).
 * Independent from bond_* and pc_attach_*.
 * Contract only; default product path does not populate this table.
 */

#define PP_CONTACT_INACTIVE 0
#define PP_CONTACT_ACTIVE   1

extern int pp_contact_num;
extern int *pp_contact_sphereA;
extern int *pp_contact_sphereB;
extern char *pp_contact_active;
extern double *pp_contact_kn;

int pp_contact_table_init(int capacity);
void pp_contact_table_clear(void);
void pp_contact_table_free(void);
int pp_contact_table_capacity(void);

/* Set draft active/kn on all rows (topology finalize lite). */
int pp_contact_finalize(double default_kn);

#endif /* PP_CONTACT_TABLE_H */
