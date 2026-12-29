#ifndef PC_PROJECTION_ATTACH_H
#define PC_PROJECTION_ATTACH_H

/*
 * ADR027 Phase 4.0/4.1 — PC Projection Attachment
 *
 * Projection  — choose face material point parameters w[3] (write once)
 * Mapping     — x_B(t) = sum w_a * x_node_a(t)
 * Interaction — spring A–B; fail_mode = Interface Attachment Policy
 *
 * NOT a PP Bond. Storage is pc_attach_*, not bond_*.
 * Product default: proto_pc_projection_enable=0.
 * Phase 5.1: coupling_step (SYNC) calls mapping/apply when enable!=0.
 * LAG + enable: skipped with one-time warning.
 *
 * Spec: docs/ADR027_Phase4.0_PC_Projection_Data_Contract.md
 */

#define PC_ATTACH_FAIL_NEVER      0
#define PC_ATTACH_FAIL_OPTIONAL   1

/* Product default off; set 1 only in Projection evidence / future cases */
extern int proto_pc_projection_enable;

/* ---- SoA (independent of bond_*) ---- */
extern int pc_attach_num;
extern int *pc_attach_sphere_id;
extern int *pc_attach_tet_id;
extern int *pc_attach_local_face;
extern int *pc_attach_face_id;
extern int *pc_attach_n0;        /* triangle node indices */
extern int *pc_attach_n1;
extern int *pc_attach_n2;
extern double *pc_attach_w0;     /* area coords; sum≈1 */
extern double *pc_attach_w1;
extern double *pc_attach_w2;
extern double *pc_attach_L0;
extern double *pc_attach_k;
extern double *pc_attach_c;
extern int *pc_attach_fail_mode;
extern int *pc_attach_valid;
/* Mapping cache (updated by pc_attach_mapping_update) */
extern double *pc_attach_bx;
extern double *pc_attach_by;
extern double *pc_attach_bz;
/* Last applied force on sphere A (diagnostics) */
extern double *pc_attach_fax;
extern double *pc_attach_fay;
extern double *pc_attach_faz;

typedef struct PcProjectionAttach {
    int sphere_id;
    int tet_id;
    int local_face;
    int face_id;
    int n0, n1, n2;
    double w[3];
    double L0;
    double stiffness_k;
    double damping_c;
    int fail_mode;
    int valid;
} PcProjectionAttach;

/* Lifecycle for attach table (separate from prototype_initialize bond caps) */
int  pc_attach_init(int max_attach);
void pc_attach_shutdown(void);
int  pc_attach_clear(void);
int  pc_attach_count(void);

/*
 * Projection: closest-point (plane) area coords of sphere onto triangle
 * (n0,n1,n2). Requires interior projection (all w>=0, sum≈1).
 * fail_mode forced to NEVER unless OPTIONAL explicitly requested later.
 * Returns attach index >=0, or -1 on failure.
 */
int pc_attach_project_build(int sphere_id,
                            int n0, int n1, int n2,
                            int tet_id, int local_face, int face_id,
                            double stiffness_k, double damping_c);

/*
 * Phase 4.2: among face list, pick nearest interior projection and build.
 * face_id written = winning face index. Returns attach index or -1.
 */
int pc_attach_project_nearest(int sphere_id,
                              const int *face_n0,
                              const int *face_n1,
                              const int *face_n2,
                              int nface,
                              double stiffness_k, double damping_c);

/* Mapping: refresh B from frozen w and current node positions */
int pc_attach_mapping_update(void);

/* Interaction: F_A = -k (x_A - x_B) - c (v_A - v_B); reaction to nodes by w */
int pc_attach_apply_force(void);

/*
 * NEVER policy check: all NEVER rows still valid==1.
 * Does NOT call bond_check_break. Returns 0 if ok, -1 if any NEVER invalid.
 */
int pc_attach_verify_never_broken(void);

/* Read one row into AoS (optional helper) */
int pc_attach_get(int i, PcProjectionAttach *out);

#endif /* PC_PROJECTION_ATTACH_H */
