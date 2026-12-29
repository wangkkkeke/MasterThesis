#ifndef FEM_SETUP_H
#define FEM_SETUP_H

/*
 * FEM-only setup helpers for Prototype v0.2.
 * Does not change frozen symbiotic API in proto_api.h.
 */

int fem_setup_from_current_mesh(void);
void fem_clear_bc(void);
void fem_fix_node(int nid);
int fem_node_is_fixed(int nid);
/* Update reference position used by fem_fix_node (prescribed motion). */
void fem_set_ref_position(int nid, double x, double y, double z);
void fem_set_material(double E, double nu, double rho);
void fem_set_damping(double alpha);
void fem_compute_energies(double *kinetic, double *strain);

/* Voigt: s[0]=sxx s[1]=syy s[2]=szz s[3]=syz s[4]=sxz s[5]=sxy. 0=ok. */
int fem_tet_stress(int t, double s[6]);

/* Diagnostic only: W_int = Σ F_int · v · dt with F_int = -fe (same as assemble).
 * Does not modify node forces / positions / velocities. */
double fem_compute_internal_work(double dt);

#endif /* FEM_SETUP_H */
