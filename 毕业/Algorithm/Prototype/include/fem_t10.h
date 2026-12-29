#ifndef FEM_T10_H
#define FEM_T10_H

/*
 * Independent 10-node quadratic tet explicit FEM.
 * Does not modify T4 fem_solver / tet_node1..4 semantics.
 * Connectivity is 10 integers per tet, passed into fem_t10_setup.
 */

void fem_t10_set_material(double E, double nu, double rho);
void fem_t10_set_damping(double alpha);
int fem_t10_setup(const int *tet10, int ntet);
void fem_t10_clear_bc(void);
void fem_t10_fix_node(int nid);
int fem_t10_node_is_fixed(int nid);
void fem_t10_step(void);
void fem_t10_assemble_internal(void);
void fem_t10_energies(double *kinetic, double *strain);
void fem_t10_mean_stress(double s[6]);
double fem_t10_volume(void);
double fem_t10_mass_sum(void);
void fem_t10_orient_stats(int *nflip, int *nneg);
void fem_t10_free(void);

/* Coupling helpers: quadratic shape from barycentric L; oriented 10-node connect. */
void fem_t10_shape_N(const double L[4], double N[10]);
int fem_t10_ntet(void);
int fem_t10_tet_nodes(int e, int nid[10]);

#endif /* FEM_T10_H */
