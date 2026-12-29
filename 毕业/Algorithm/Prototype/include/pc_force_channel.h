#ifndef PC_FORCE_CHANNEL_H
#define PC_FORCE_CHANNEL_H

/*
 * ADR027 Phase O/T — C2 Interface Force / Momentum Channel.
 *
 * Applies FORCE ONLY onto existing PC-attach spheres from FEM material-point
 * motion of B. Never writes sphere x/v (Proxy gate).
 *
 * Product default: proto_pc_force_channel_enable = 0.
 *
 * Phase T/AB/AD load forms (diagnostic; only when enable!=0):
 *   0 = T0 current: F = k * (uBx, 0, 0)
 *   1 = T1 redistribute: keep total outward force, reassign on ATTACH
 *   2 = T2 radial: F = k * (u_B·ê_r) ê_r  (in-plane radial)
 *   3 = T3 AB1 clamp: T0 then zero local inward (fx*sx < 0 -> fx=0)
 *
 * Phase AD joint BOUNDARY_STATE (after C2 apply; uses C2 + ATTACH spring):
 *   proto_pc_joint_boundary_mode:
 *     0 = off (product)
 *     1 = AD1 clamp: zero local (C2+spring) inward
 *     2 = AD2 clamp then equal-redistribute joint outward
 */

extern int proto_pc_force_channel_enable;
extern double proto_pc_force_channel_k; /* force scale [N/m] on u_B */
extern int proto_pc_force_channel_form; /* 0=T0, 1=T1, 2=T2, 3=T3 */
extern int proto_pc_joint_boundary_mode; /* 0=off, 1=AD1, 2=AD2 */

/* Capture B0 after attach table built (call once post-mapping). */
int pc_force_channel_capture_B0(void);

/* Apply channel force; reaction to face nodes by w. Attach-only. */
int pc_force_channel_apply(void);

/* Diagnostics */
double pc_force_channel_rms(void);
int pc_force_channel_n_applied(void);

/* Phase P/T read-only aggregates */
double pc_force_channel_diag_sum_fx(void);
double pc_force_channel_diag_sum_abs_fx(void);
double pc_force_channel_diag_max_abs_fx(void);
double pc_force_channel_diag_mean_ax_c2(void);
double pc_force_channel_diag_sum_fout(void); /* sum Fx*sx (outward) */

/* Last C2 force applied on sphere s this step (0 if not attach target). */
double pc_force_channel_last_fx(int s);
double pc_force_channel_last_fy(int s);

/*
 * Proxy gate: returns 0 if channel only targets attach spheres and never
 * claims deep kinematic map. Always 0 by construction; for reports.
 */
int pc_force_channel_proxy_gate(void);

/* Phase AL C4.0: hop1 strain-equivalent FORCE (default 0). Never writes x/v. */
extern int proto_c4_hop1_force_enable;
int pc_c4_hop1_bind(const int *hop, const double *sx0, const double *sy0, int ns);
int pc_c4_hop1_force_apply(void);
void pc_c4_hop1_clear(void);
int pc_c4_hop1_n(void);
int pc_c4_hop1_n_applied(void);
double pc_c4_hop1_last_sum_fx(void);

/* D3 symbiotic: C4 on hop1 via PROXY partner (default 0). */
extern int proto_d3_c4_hop1_force_enable;
int d3_c4_hop1_bind(const int *hop, const double *sx0, const double *sy0, int ns);
int d3_c4_hop1_force_apply(void);
void d3_c4_hop1_clear(void);
int d3_c4_hop1_n(void);
int d3_c4_hop1_n_applied(void);
double d3_c4_hop1_last_sum_fx(void);

#endif /* PC_FORCE_CHANNEL_H */
