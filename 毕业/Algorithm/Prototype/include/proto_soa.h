#ifndef PROTO_SOA_H
#define PROTO_SOA_H

#include "proto_types.h"

/*
 * Structure of Arrays (SoA) — Architecture Freeze v1.0
 * Forbidden: Array of Structures (e.g. Sphere sphere[N])
 */

/* ---- Node ---- */
extern int node_num;
extern double *node_x;
extern double *node_y;
extern double *node_z;
extern double *node_vx;
extern double *node_vy;
extern double *node_vz;
extern double *node_ax;
extern double *node_ay;
extern double *node_az;
extern double *node_fx;
extern double *node_fy;
extern double *node_fz;
extern double *node_mass;

/* ---- Tet ---- */
extern int tet_num;
extern int *tet_node1;
extern int *tet_node2;
extern int *tet_node3;
extern int *tet_node4;
extern int *tet_region;

/* ---- Sphere ---- */
extern int sphere_num;
extern double *sphere_x;
extern double *sphere_y;
extern double *sphere_z;
extern double *sphere_vx;
extern double *sphere_vy;
extern double *sphere_vz;
extern double *sphere_ax;
extern double *sphere_ay;
extern double *sphere_az;
extern double *sphere_fx;
extern double *sphere_fy;
extern double *sphere_fz;
extern double *sphere_radius;
extern double *sphere_mass;
/* PARALLEL_MIN: angular velocity, torque accumulator, scalar inertia */
extern double *sphere_wx;
extern double *sphere_wy;
extern double *sphere_wz;
extern double *sphere_tx;
extern double *sphere_ty;
extern double *sphere_tz;
extern double *sphere_inertia;
extern int *sphere_motion_mode;
extern int *sphere_region;
extern int *sphere_hostTet;
extern double *sphere_N1;
extern double *sphere_N2;
extern double *sphere_N3;
extern double *sphere_N4;

/* ---- Bond ---- */
extern int bond_num;
extern int *bond_sphereA;
extern int *bond_sphereB;
extern char *bond_active;
extern double *bond_kn;
extern double *bond_ks;
extern double *bond_L0;
/* Rest A−C vector at bond_create (for tangential spring when ks>0) */
extern double *bond_rx0;
extern double *bond_ry0;
extern double *bond_rz0;
extern double *bond_fn;
extern double *bond_fs;
extern double *bond_ft;          /* CS: tensile force Ft [N]; MC: stress ft [Pa] */
extern int *bond_break_step;     /* first break step; -1 if never */
extern double *bond_break_force; /* Fn or Fs at first break; frozen after */
extern int *bond_break_mode;     /* BOND_BREAK_MODE_*; MC sets T/S/TS */
extern double *bond_c;           /* MC cohesion c [Pa]; unused on CS */
extern double *bond_phi;         /* MC friction angle phi [deg]; unused on CS */
/* PARALLEL_MIN v0.1 section + pb stiffness (stress/displacement) */
extern double *bond_Rb;
extern double *bond_A;
extern double *bond_I;
extern double *bond_J;
extern double *bond_pb_kn;
extern double *bond_pb_ks;
extern double *bond_usx;
extern double *bond_usy;
extern double *bond_usz;
extern double *bond_thbx;
extern double *bond_thby;
extern double *bond_thbz;
extern double *bond_tht;
extern double *bond_mb;
extern double *bond_mt;
extern double *bond_sig_c;
extern double *bond_tau_c;
extern double *bond_beta;

/* ---- Neighbor (Cell Linked List; Stage 6+ may use) ---- */
extern int *cell_head;
extern int *cell_next;
extern int cell_num;

/* ---- Time / packing params ---- */
extern double proto_time;
extern double proto_dt;
extern double proto_t_end;

extern int proto_cap_node;
extern int proto_cap_tet;
extern int proto_cap_sphere;
extern int proto_cap_bond;

extern double proto_sphere_radius;
extern double proto_sphere_mass;
extern double proto_bond_rcut;
extern double proto_pack_spacing;

/* Prototype V2 — DEM Bond generation policy (see proto_types.h) */
extern int proto_bond_policy;     /* BOND_POLICY_DISTANCE (default V1) or BOND_POLICY_CONTACT (V2) */
extern double proto_bond_gap_tol; /* CONTACT: surface_gap <= proto_bond_gap_tol; numerical tolerance, not frozen */

/* Bond mechanical law: SPRING_CENTER | PARALLEL_MIN | SPRING_MC */
extern int proto_bond_mech_law;

/* Diagnostic only: multiplies PARALLEL_MIN Mb (bending) channel. Default 1.0 =
 * formal PARALLEL_MIN v0.1. Does not alter Fn/Fs/Mt. */
extern double proto_pb_bending_scale;
/* Diagnostic channel enables (1=on). All 1 => formal PARALLEL_MIN v0.1. */
extern int proto_pb_enable_fn;
extern int proto_pb_enable_fs;
extern int proto_pb_enable_mb;
extern int proto_pb_enable_mt;

/* G-MIG-1: 0 = legacy bond_compute_force (default); 1 = dual-record emit path */
extern int proto_bond_emit_via_result;

/* ADR027 Phase 3 — PP Interaction Law (default = Bond-led, unchanged product path) */
extern int proto_pp_interaction_law;   /* PP_LAW_* */
extern double proto_pp_contact_kn;     /* linear soft-overlap stiffness; <=0 → auto */
/* 0 (default): O(N^2) soft contact; 1: consume pp_contact_* table only */
extern int proto_pp_contact_consume_table;
/* 1: do not apply PP penalty to a pair that still has an ACTIVE bond */
extern int proto_pp_skip_active_bond;
/* 1: FREE–PROXY still get PP overlap even if PF bond is ACTIVE (FF skip unchanged) */
extern int proto_pp_skip_pf_allow_contact;
/* >0: active PF pair gets extra PP only for overlap beyond this * (Ri+Rj). 0=off */
extern double proto_pp_pf_extra_rel;

/* 1: DEM-only coupling_step — skip FEM, proxy_update, force_mapping_proxy_to_tet */
extern int proto_coupling_dem_only;

#endif /* PROTO_SOA_H */
