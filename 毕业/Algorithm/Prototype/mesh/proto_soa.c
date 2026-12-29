#include "proto_soa.h"

/* SoA storage definitions */

int node_num = 0;
double *node_x = 0;
double *node_y = 0;
double *node_z = 0;
double *node_vx = 0;
double *node_vy = 0;
double *node_vz = 0;
double *node_ax = 0;
double *node_ay = 0;
double *node_az = 0;
double *node_fx = 0;
double *node_fy = 0;
double *node_fz = 0;
double *node_mass = 0;

int tet_num = 0;
int *tet_node1 = 0;
int *tet_node2 = 0;
int *tet_node3 = 0;
int *tet_node4 = 0;
int *tet_region = 0;

int sphere_num = 0;
double *sphere_x = 0;
double *sphere_y = 0;
double *sphere_z = 0;
double *sphere_vx = 0;
double *sphere_vy = 0;
double *sphere_vz = 0;
double *sphere_ax = 0;
double *sphere_ay = 0;
double *sphere_az = 0;
double *sphere_fx = 0;
double *sphere_fy = 0;
double *sphere_fz = 0;
double *sphere_radius = 0;
double *sphere_mass = 0;
double *sphere_wx = 0;
double *sphere_wy = 0;
double *sphere_wz = 0;
double *sphere_tx = 0;
double *sphere_ty = 0;
double *sphere_tz = 0;
double *sphere_inertia = 0;
int *sphere_motion_mode = 0;
int *sphere_region = 0;
int *sphere_hostTet = 0;
double *sphere_N1 = 0;
double *sphere_N2 = 0;
double *sphere_N3 = 0;
double *sphere_N4 = 0;

int bond_num = 0;
int *bond_sphereA = 0;
int *bond_sphereB = 0;
char *bond_active = 0;
double *bond_kn = 0;
double *bond_ks = 0;
double *bond_L0 = 0;
double *bond_rx0 = 0;
double *bond_ry0 = 0;
double *bond_rz0 = 0;
double *bond_fn = 0;
double *bond_fs = 0;
double *bond_ft = 0;
int *bond_break_step = 0;
double *bond_break_force = 0;
int *bond_break_mode = 0;
double *bond_c = 0;
double *bond_phi = 0;
double *bond_Rb = 0;
double *bond_A = 0;
double *bond_I = 0;
double *bond_J = 0;
double *bond_pb_kn = 0;
double *bond_pb_ks = 0;
double *bond_usx = 0;
double *bond_usy = 0;
double *bond_usz = 0;
double *bond_thbx = 0;
double *bond_thby = 0;
double *bond_thbz = 0;
double *bond_tht = 0;
double *bond_mb = 0;
double *bond_mt = 0;
double *bond_sig_c = 0;
double *bond_tau_c = 0;
double *bond_beta = 0;

int *cell_head = 0;
int *cell_next = 0;
int cell_num = 0;

double proto_time = 0.0;
double proto_dt = 0.0;
double proto_t_end = 0.0;

int proto_cap_node = 0;
int proto_cap_tet = 0;
int proto_cap_sphere = 0;
int proto_cap_bond = 0;

double proto_sphere_radius = 0.1;
double proto_sphere_mass = 1.0;
double proto_bond_rcut = 0.0;
double proto_pack_spacing = 0.0;

/* Prototype V2 FROZEN default: Initial Contact Bonding (see proto_types.h) */
int proto_bond_policy = BOND_POLICY_CONTACT;
double proto_bond_gap_tol = 0.0;

/* Default: legacy center-spring bond (T4/V2/BR2 unchanged) */
int proto_bond_mech_law = BOND_MECH_SPRING_CENTER;

/* PARALLEL_MIN Mb scale; 1.0 = formal v0.1 */
double proto_pb_bending_scale = 1.0;
/* Channel enables; all 1 = formal v0.1 */
int proto_pb_enable_fn = 1;
int proto_pb_enable_fs = 1;
int proto_pb_enable_mb = 1;
int proto_pb_enable_mt = 1;

/* G-MIG-1 default-off: legacy bond_compute_force remains production path */
int proto_bond_emit_via_result = 0;

/* ADR027 Phase 3: default Bond-led (= historical coupling_step force path) */
int proto_pp_interaction_law = PP_LAW_BOND_LED;
double proto_pp_contact_kn = 0.0; /* <=0: use 1e3 as draft scale */
int proto_pp_contact_consume_table = 0; /* default OFF: product O(N^2) path */
int proto_pp_skip_active_bond = 0;
int proto_pp_skip_pf_allow_contact = 0;
double proto_pp_pf_extra_rel = 0.0;

/* Default off: full FEM–DEM coupling_step. PUREDEM对照 sets 1. */
int proto_coupling_dem_only = 0;
