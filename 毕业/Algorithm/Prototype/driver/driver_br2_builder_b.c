/*
 * Round 2 Phase 4 — Gate B1: Candidate B Builder Validation
 *
 * Mesh -> Builder -> Boundary Representation
 * No Contact / Interaction Result / Assembly / Solver loop.
 *
 * Candidate B: FEM exterior surface nodes + rigid plates.
 * Reuses VS-1.5a validation interface (G1/G2/G3).
 * Output: Result/BR2_Candidate_B_Builder/
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include "proto_api.h"
#include "mesh_import.h"
#include "body_types.h"
#include "contact_plate.h"
#include "boundary_representation.h"
#include "boundary_builder.h"
#include "boundary_builder_validation.h"

#define RD          0.050
#define SPACING     0.005
#define PLATE_GAP   1.0e-4
#define MSH_PATH    "gmsh/brazilian/disk_br15.msh"
#define OUT_DIR     "Result/BR2_Candidate_B_Builder"

/* M-A1: α=0.5 First Probe → R' = α * R0 = 0.25*SPACING; keep M-B filter */
#if defined(ROUND22_MA_MITIGATION)
#define CAND_B_REP_RADIUS (0.25 * SPACING)
#else
#define CAND_B_REP_RADIUS (0.5 * SPACING)
#endif

static const int FEM_SPECIMEN_IDS[2] = {1, 3};

static int *g_tet_phys = NULL;

static void set_bond_kn_all(double kn)
{
    int i;
    for (i = 0; i < bond_num; ++i)
        bond_kn[i] = kn;
}

static int gen_global_spheres(double Rd, double R, double sp, double mass)
{
    int N = (int)(Rd / sp) + 2;
    int ix, iy, count = 0;
    double margin2 = (Rd - R) * (Rd - R);

    sphere_num = 0;
    for (ix = -N; ix <= N; ++ix) {
        double x = (double)ix * sp;
        for (iy = -N; iy <= N; ++iy) {
            double y = (double)iy * sp;
            if (x * x + y * y > margin2 + 1.0e-18) continue;
            if (count >= proto_cap_sphere) { sphere_num = count; return -1; }
            sphere_x[count] = x;
            sphere_y[count] = y;
            sphere_z[count] = 0.0;
            sphere_vx[count] = sphere_vy[count] = sphere_vz[count] = 0.0;
            sphere_fx[count] = sphere_fy[count] = sphere_fz[count] = 0.0;
            sphere_radius[count] = R;
            sphere_mass[count] = mass;
            sphere_motion_mode[count] = MOTION_UNSET;
            sphere_hostTet[count] = HOST_INVALID;
            count++;
        }
    }
    sphere_num = count;
    return 0;
}

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\BR2_Candidate_B_Builder mkdir Result\\BR2_Candidate_B_Builder");
#else
    system("mkdir -p Result/BR2_Candidate_B_Builder");
#endif
}

static int load_br2_mesh_and_spheres(double *kn_plate_out)
{
    const double R = 0.5 * SPACING;
    const double rho = 2000.0;
    const double mass = rho * SPACING * SPACING * SPACING;
    const double E = 60.0e9;
    const double kn_bond = E * SPACING;

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0) return -1;
    g_tet_phys = (int *)malloc(sizeof(int) * 32768);
    if (!g_tet_phys) return -1;
    if (mesh_import_gmsh(MSH_PATH, FEM_SPECIMEN_IDS, 2, g_tet_phys) != 0)
        return -1;

    proto_sphere_radius = R;
    proto_pack_spacing = SPACING;
    proto_bond_rcut = SPACING * 1.42;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * R;
    proto_sphere_mass = mass;

    if (gen_global_spheres(RD, R, SPACING, mass) != 0) return -1;
    if (sphere_find_host_tet() != 0) return -1;
    sphere_classify();
    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) return -1;
    set_bond_kn_all(kn_bond);

    if (kn_plate_out) *kn_plate_out = kn_bond;
    return 0;
}

static int build_representation_b(BoundaryRepresentation *rep,
                                  int specimen_body_id,
                                  double kn_plate)
{
    PlateContact top, bottom;
    const double disp_close = PLATE_GAP + 1.0e-5;
    const double R_rep = CAND_B_REP_RADIUS;

    memset(&top, 0, sizeof(top));
    top.body_id = 1;
    top.normal_sign = -1;
    top.face_y0 = RD + PLATE_GAP;
    top.kn = kn_plate;
    top.x_lo = -RD;
    top.x_hi = RD;
    top.gap_tol = 0.0;
    plate_contact_set_ramp(&top, -disp_close, 1.0e-3);
    plate_contact_reset(&top);
    plate_contact_set_ramp(&top, -disp_close, 1.0e-3);
    plate_contact_advance(&top, 0.0);

    memset(&bottom, 0, sizeof(bottom));
    bottom.body_id = 2;
    bottom.normal_sign = 1;
    bottom.face_y0 = -(RD + PLATE_GAP);
    bottom.kn = kn_plate;
    bottom.x_lo = -RD;
    bottom.x_hi = RD;
    bottom.gap_tol = 0.0;
    plate_contact_set_ramp(&bottom, +disp_close, 1.0e-3);
    plate_contact_reset(&bottom);
    plate_contact_set_ramp(&bottom, +disp_close, 1.0e-3);
    plate_contact_advance(&bottom, 0.0);

    boundary_representation_init(rep);
    if (boundary_builder_add_plane(rep, top.body_id, top.body_id,
                                   top.normal_sign, plate_contact_face_y(&top),
                                   top.x_lo, top.x_hi, top.kn, top.gap_tol) != 0
        || boundary_builder_add_plane(rep, bottom.body_id, bottom.body_id,
                                      bottom.normal_sign,
                                      plate_contact_face_y(&bottom),
                                      bottom.x_lo, bottom.x_hi, bottom.kn,
                                      bottom.gap_tol) != 0) {
        return -1;
    }
    if (boundary_builder_add_candidate_b_fem_exterior(rep, specimen_body_id,
                                                       -RD, RD,
                                                       RD - 1.0 * SPACING,
                                                       R_rep) != 0) {
        return -1;
    }
    return 0;
}

int main(void)
{
    ProtoBody bodies[PROTO_MAX_BODY];
    BoundaryRepresentation rep_a, rep_b;
    BoundaryBuilderValidation val;
    double kn_plate = 0.0;
    int n_body = 0;
    int specimen_body_id = 0;
    int rc = 0;
    const double tol = 1.0e-12;

    ensure_dirs();
#if defined(ROUND22_MA_MITIGATION)
    printf("[Phase4-B1] Candidate B Builder Validation (M-A1 α=0.5 First Probe)\n");
#else
    printf("[Phase4-B1] Candidate B Builder Validation\n");
#endif
    printf("[Phase4-B1] Goal: Mesh -> Builder -> Representation (no Contact)\n");
    printf("[Phase4-B1] Output: %s/\n", OUT_DIR);

    body_registry_br15(bodies, &n_body);
    (void)n_body;
    specimen_body_id = bodies[0].id;

    if (load_br2_mesh_and_spheres(&kn_plate) != 0) {
        printf("[Phase4-B1] FAIL: mesh/sphere load\n");
        rc = 1;
        goto done;
    }

    if (build_representation_b(&rep_a, specimen_body_id, kn_plate) != 0
        || build_representation_b(&rep_b, specimen_body_id, kn_plate) != 0) {
        printf("[Phase4-B1] FAIL: build_representation_b\n");
        rc = 1;
        goto done_rep;
    }

    memset(&val, 0, sizeof(val));
    boundary_builder_validate_g1(&rep_a, &val);
    boundary_builder_validate_g2(&rep_a, tol, &val);
    boundary_builder_validate_g3(&rep_a, &rep_b, tol, &val);

    if (boundary_representation_write_csv(OUT_DIR "/boundary_representation.csv",
                                          &rep_a) != 0
        || boundary_builder_write_statistics_csv(OUT_DIR "/builder_statistics.csv",
                                                 &rep_a, specimen_body_id) != 0
        || boundary_builder_validation_write_csv(OUT_DIR "/builder_validation.csv",
                                                 &val) != 0) {
        printf("[Phase4-B1] FAIL: write outputs\n");
        rc = 1;
        goto done_rep;
    }

    printf("[Phase4-B1] planes=%d spheres(Rep)=%d boundaries=%d\n",
           rep_a.n, rep_a.n_sphere, rep_a.n + rep_a.n_sphere);
    printf("[Phase4-B1] G1=%s G2=%s G3=%s\n",
           val.g1_pass ? "PASS" : "FAIL",
           val.g2_pass ? "PASS" : "FAIL",
           val.g3_pass ? "PASS" : "FAIL");
    printf("[Phase4-B1] Gate B1=%s\n",
           (val.g1_pass && val.g2_pass && val.g3_pass) ? "PASS" : "FAIL");

    if (!val.g1_pass || !val.g2_pass || !val.g3_pass)
        rc = 1;

done_rep:
    boundary_representation_free(&rep_a);
    boundary_representation_free(&rep_b);
done:
    free(g_tet_phys);
    g_tet_phys = NULL;
    prototype_finalize();
    printf("[Phase4-B1] VERDICT %s\n", rc == 0 ? "PASS" : "FAIL");
    return rc;
}
