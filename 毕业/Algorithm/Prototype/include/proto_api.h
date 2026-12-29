#ifndef PROTO_API_H
#define PROTO_API_H

#include "proto_soa.h"

/* ---- Lifecycle (Stage 1) ---- */
int prototype_initialize(int max_node, int max_tet, int max_sphere, int max_bond);
void prototype_finalize(void);

/* ---- Memory helpers (Stage 1) ---- */
int proto_alloc_arrays(int max_node, int max_tet, int max_sphere, int max_bond);
void proto_free_arrays(void);

/* ---- Geometry (Stage 2) ---- */
int point_in_tet(double px, double py, double pz,
                 double x1, double y1, double z1,
                 double x2, double y2, double z2,
                 double x3, double y3, double z3,
                 double x4, double y4, double z4);
void barycentric(double px, double py, double pz,
                 double x1, double y1, double z1,
                 double x2, double y2, double z2,
                 double x3, double y3, double z3,
                 double x4, double y4, double z4,
                 double *n1, double *n2, double *n3, double *n4);
void shape_function_tet(double n1, double n2, double n3, double n4,
                        double u1, double u2, double u3, double u4,
                        double *u);

/* ---- Sphere (Stage 3–5) ---- */
int sphere_generate(void);
int sphere_generate_regular(void);
/* Phase-2 G1: SC lattice in AABB DEM box; hostTet=HOST_INVALID */
int sphere_generate_structured_box(double xmin, double ymin, double zmin,
                                   double xmax, double ymax, double zmax,
                                   double radius, double mass,
                                   int nx, int ny, int nz);
void sphere_classify(void);
int sphere_find_host_tet(void);
/* G5-3: assign host_id + N1..N4 from Inactive Tet list only */
int sphere_assign_host_inactive(const int *inactive_ids, int n_inactive);
void sphere_clear_force(void);
void proxy_update(void);

/* ---- Bond (Stage 6) ---- */
/* Compatible shells: Neighbor → Candidate → legacy 1:1 Builder (ADR027 Ph2) */
int bond_search_neighbor(void);
/* Phase-3 S3: PROXY–FREE only (1-to-many Interface Bond topology) */
int bond_search_interface(void);
int bond_create(void);
void bond_compute_force(void);
void bond_compute_force_parallel(void);
/* Phase AJ diagnostic (default 0): skip APPLY of C01 down-oblique compression.
 * Topology/kn unchanged. bond_fn still stored. Product path must leave at 0. */
extern int proto_aj_c01_down_comp_zero;
extern int *proto_aj_c01_down_mark; /* NULL or [bond_num], 1=down-oblique C01 */
extern int proto_aj_n_skip;
/* AJ2: skip APPLY of cross_1_2 horiz tensile that pulls hop1 inward. */
extern int proto_aj2_c12_ten_zero;
extern int *proto_aj2_c12_in_mark;
/* AJ2c: also skip tensile break on the same marked bonds. */
extern int proto_aj2_c12_ten_skip_break;
/* G-MIG-1: dual-record pack + assembly -> sphere_f (ADR023) */
int bond_emit_force_via_result(void);
/* G6-5: after force — Fn=kn*(L-L0)>Ft (tension) => ACTIVE->BROKEN + event log.
 * PARALLEL_MIN / SPRING_MC: dispatch to stress criteria. */
int bond_check_break(int step);
int bond_check_break_parallel(int step);
int bond_check_break_mc(int step);
int bond_mc_fill_area(int b);
int bond_mc_fill_area_all(void);
void bond_mc_set_strength_all(double ft_pa, double c_pa, double phi_deg);
int bond_pb_calibrate_bond(int b, double E, double nu);
int bond_pb_calibrate_all(double E, double nu);
const char *bond_pb_calibration_statement(void);

/* ---- FEM / DEM / Coupling (Stage 7–8) ---- */
void driver_fem_step(void);
void fem_step(void);
void dem_step(void);
void force_mapping_proxy_to_tet(void);

/* ---- I/O (Stage 10) ---- */
int vtk_write(const char *path);
int csv_write(const char *path);

#endif /* PROTO_API_H */
