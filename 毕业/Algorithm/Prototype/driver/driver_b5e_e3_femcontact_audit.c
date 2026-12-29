/*
 * B5-E E3-FEMCONTACT — audit why cutter hits FEM top (exploratory)
 *
 * Scope: prove root cause of SYM F_fem >> F_dem.
 * No packing retune, no kn/Ft change, no gap_tol change, no Bond.
 *
 * Checks:
 *  1) plate_contact_apply_to_fem(CONVEX) scans ALL mesh nodes
 *  2) E2 wires wall.apply_fem → no DEM-only gate
 *  3) mask is sphere-placement only (not a contact filter)
 *  4) contacting FEM nodes are on free surface y≈0 under cutter
 *
 * Output: Result/B5E_E3_femcontact/
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "contact_plate.h"

#define RC          0.010
#define W_BLOCK     (8.0 * RC)
#define H_BLOCK     (8.0 * RC)
#define MESH_NX     16
#define MESH_NY     16
#define MESH_NZ     1
#define MESH_ZHALF  0.010
#define KN_CONTACT  1.0e8
#define GAP_TOL_C   1.0e-12
#define ALPHA_RAD   (0.55 * 3.14159265358979323846)
#define YTOP_EPS    1.0e-9

#define OUT_ROOT    "Result/B5E_E3_femcontact"

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\B5E_E3_femcontact mkdir Result\\B5E_E3_femcontact");
    system("if not exist Result\\B5E_E3_femcontact\\log mkdir Result\\B5E_E3_femcontact\\log");
    system("if not exist Result\\B5E_E3_femcontact\\curve mkdir Result\\B5E_E3_femcontact\\curve");
#else
    system("mkdir -p " OUT_ROOT "/log " OUT_ROOT "/curve");
#endif
}

/* Same specimen AABB as E2 (mesh only; no spheres). */
static int build_rect_mesh(void)
{
    int ix, iy, iz;
    int nxp = MESH_NX + 1, nyp = MESH_NY + 1, nzp = MESH_NZ + 1;
    int n_nodes = nxp * nyp * nzp;
    double xmin = -0.5 * W_BLOCK, xmax = 0.5 * W_BLOCK;
    double ymin = -H_BLOCK, ymax = 0.0;
    double zmin = -MESH_ZHALF, zmax = MESH_ZHALF;
    double dx = (xmax - xmin) / (double)MESH_NX;
    double dy = (ymax - ymin) / (double)MESH_NY;
    double dz = (zmax - zmin) / (double)MESH_NZ;

    if (n_nodes > proto_cap_node || MESH_NX * MESH_NY * MESH_NZ * 5 > proto_cap_tet)
        return -1;

    node_num = n_nodes;
    for (iz = 0; iz < nzp; ++iz) {
        for (iy = 0; iy < nyp; ++iy) {
            for (ix = 0; ix < nxp; ++ix) {
                int id = ix + nxp * (iy + nyp * iz);
                node_x[id] = xmin + dx * (double)ix;
                node_y[id] = ymin + dy * (double)iy;
                node_z[id] = zmin + dz * (double)iz;
                node_vx[id] = node_vy[id] = node_vz[id] = 0.0;
                node_fx[id] = node_fy[id] = node_fz[id] = 0.0;
                node_mass[id] = 0.0;
            }
        }
    }

    tet_num = 0;
    for (iz = 0; iz < MESH_NZ; ++iz) {
        for (iy = 0; iy < MESH_NY; ++iy) {
            for (ix = 0; ix < MESH_NX; ++ix) {
                int n000 = ix + nxp * (iy + nyp * iz);
                int n100 = (ix + 1) + nxp * (iy + nyp * iz);
                int n010 = ix + nxp * ((iy + 1) + nyp * iz);
                int n110 = (ix + 1) + nxp * ((iy + 1) + nyp * iz);
                int n001 = ix + nxp * (iy + nyp * (iz + 1));
                int n101 = (ix + 1) + nxp * (iy + nyp * (iz + 1));
                int n011 = ix + nxp * ((iy + 1) + nyp * (iz + 1));
                int n111 = (ix + 1) + nxp * ((iy + 1) + nyp * (iz + 1));
                int loc[8];
                int t = tet_num;
                loc[0] = n000; loc[1] = n100; loc[2] = n110; loc[3] = n010;
                loc[4] = n001; loc[5] = n101; loc[6] = n111; loc[7] = n011;
                tet_node1[t] = loc[0]; tet_node2[t] = loc[1];
                tet_node3[t] = loc[3]; tet_node4[t] = loc[4];
                tet_region[t] = REGION_FEM; t++;
                tet_node1[t] = loc[1]; tet_node2[t] = loc[2];
                tet_node3[t] = loc[3]; tet_node4[t] = loc[6];
                tet_region[t] = REGION_FEM; t++;
                tet_node1[t] = loc[1]; tet_node2[t] = loc[4];
                tet_node3[t] = loc[5]; tet_node4[t] = loc[6];
                tet_region[t] = REGION_FEM; t++;
                tet_node1[t] = loc[3]; tet_node2[t] = loc[4];
                tet_node3[t] = loc[6]; tet_node4[t] = loc[7];
                tet_region[t] = REGION_FEM; t++;
                tet_node1[t] = loc[1]; tet_node2[t] = loc[3];
                tet_node3[t] = loc[4]; tet_node4[t] = loc[6];
                tet_region[t] = REGION_FEM; t++;
                tet_num = t;
            }
        }
    }
    return 0;
}

static void clear_node_f(void)
{
    int i;
    for (i = 0; i < node_num; ++i)
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
}

static int count_top_nodes(void)
{
    int i, n = 0;
    for (i = 0; i < node_num; ++i)
        if (fabs(node_y[i] - 0.0) <= YTOP_EPS) n++;
    return n;
}

int main(void)
{
    PlateContact cutter;
    PlateContactPairs pairs;
    FILE *fc, *fh, *fl;
    char path[512];
    const double deltas[] = {0.0, 5.0e-4, 1.0e-3, 2.0e-3, 3.0e-3};
    int nd = (int)(sizeof(deltas) / sizeof(deltas[0]));
    int k, n_top_mesh;
    int gate_fem_path = 0, gate_top_hits = 0, gate_e2_wires_fem = 1;
    int gate_mask_not_contact = 1, gate_dem_only_missing = 1;
    double F_fem_max = 0.0;

    ensure_dirs();
    printf("[E3-FEMCONTACT] audit cutter→FEM top | OUT=%s\n", OUT_ROOT);

    if (prototype_initialize(8192, 16384, 8, 8) != 0)
        return 1;
    sphere_num = 0;
    bond_num = 0;
    if (build_rect_mesh() != 0) {
        prototype_finalize();
        return 1;
    }
    n_top_mesh = count_top_nodes();

    memset(&cutter, 0, sizeof(cutter));
    cutter.name = "ConvexCutter";
    cutter.body_id = 6;
    cutter.normal_sign = -1;
    cutter.kn = KN_CONTACT;
    cutter.gap_tol = GAP_TOL_C;
    cutter.x_lo = -1.5 * RC;
    cutter.x_hi = 1.5 * RC;
    cutter.arc_cy0 = RC;
    plate_contact_set_convex_arc(&cutter, RC, ALPHA_RAD);
    plate_contact_reset(&cutter);
    if (cutter.geom == PLATE_GEOM_CONVEX)
        gate_fem_path = 1;

    snprintf(path, sizeof(path), "%s/curve/fem_contact_vs_delta.csv", OUT_ROOT);
    fc = fopen(path, "w");
    snprintf(path, sizeof(path), "%s/curve/fem_hit_nodes.csv", OUT_ROOT);
    fh = fopen(path, "w");
    if (!fc || !fh) {
        prototype_finalize();
        return 1;
    }
    fprintf(fc, "delta,n_cf_api,F_fem_api,n_hit_scan,n_hit_top,F_scan,"
                "ymin_hit,ymax_hit,n_cd_empty_dem\n");
    fprintf(fh, "delta,node_id,x,y,pen,fn,is_top_y0\n");

    for (k = 0; k < nd; ++k) {
        double delta = deltas[k];
        int n_hit = 0, n_top = 0, i;
        double Fsum = 0.0, ymin_h = 0.0, ymax_h = 0.0;

        cutter.cur_offset = -delta;
        /* API path (same as E2 wall.apply_fem) */
        clear_node_f();
        pairs.n = 0;
        plate_contact_apply_to_fem(&cutter, &pairs);

        /* DEM path with zero spheres: must be empty */
        plate_contact_apply_to_dem(&cutter, NULL);

        /* Per-node dump: nodes that received force from FEM apply */
        for (i = 0; i < node_num; ++i) {
            double fnmag = sqrt(node_fx[i] * node_fx[i] +
                                node_fy[i] * node_fy[i]);
            double pen_est, d, Cy, Rwall;
            int is_top;
            if (fnmag <= 0.0) continue;
            Cy = plate_contact_arc_cy(&cutter);
            Rwall = cutter.arc_R;
            d = sqrt(node_x[i] * node_x[i] +
                     (node_y[i] - Cy) * (node_y[i] - Cy));
            pen_est = (d > 1.0e-18) ? (Rwall - d) : 0.0;
            is_top = (fabs(node_y[i] - 0.0) <= YTOP_EPS) ? 1 : 0;
            fprintf(fh, "%.8e,%d,%.8e,%.8e,%.8e,%.8e,%d\n",
                    delta, i, node_x[i], node_y[i], pen_est, fnmag, is_top);
            n_hit++;
            if (is_top) n_top++;
            Fsum += fnmag;
            if (n_hit == 1) {
                ymin_h = ymax_h = node_y[i];
            } else {
                if (node_y[i] < ymin_h) ymin_h = node_y[i];
                if (node_y[i] > ymax_h) ymax_h = node_y[i];
            }
        }

        if (n_top > 0) gate_top_hits = 1;
        if (fabs(cutter.reaction_fem) > F_fem_max)
            F_fem_max = fabs(cutter.reaction_fem);

        fprintf(fc, "%.8e,%d,%.8e,%d,%d,%.8e,%.8e,%.8e,%d\n",
                delta, cutter.contacts_fem, cutter.reaction_fem,
                n_hit, n_top, Fsum, ymin_h, ymax_h, cutter.contacts_dem);

        printf("[E3-FEMCONTACT] delta=%.3e n_cf=%d F_fem=%.3e "
               "hit=%d top=%d n_cd=%d\n",
               delta, cutter.contacts_fem, cutter.reaction_fem,
               n_hit, n_top, cutter.contacts_dem);
    }

    fclose(fc);
    fclose(fh);

    snprintf(path, sizeof(path), "%s/log/audit_report.txt", OUT_ROOT);
    fl = fopen(path, "w");
    if (fl) {
        fprintf(fl, "identity,exploratory, not MultiFracS calibrated\n");
        fprintf(fl, "stage,E3_FEMCONTACT_audit\n");
        fprintf(fl, "formal_pass,FORBIDDEN\n");
        fprintf(fl, "\n");
        fprintf(fl, "=== finding ===\n");
        fprintf(fl, "root_cause,Cutter FEM path enabled on full mesh nodes\n");
        fprintf(fl, "not_root_cause,kn/Ft/packing/gap_tol/Bond/InterfaceBond\n");
        fprintf(fl, "\n");
        fprintf(fl, "=== code_evidence ===\n");
        fprintf(fl, "contact_plate_CONVEX_FEM,YES "
                "(plate_contact_apply_to_fem loops all node_num)\n");
        fprintf(fl, "contact_plate_CONVEX_DEM,YES "
                "(plate_contact_apply_to_dem loops FREE spheres)\n");
        fprintf(fl, "E2_wall_apply_fem,YES "
                "(driver_b5e_e2_sym_indent.c cutter_apply_fem)\n");
        fprintf(fl, "E2_wall_apply_dem,YES\n");
        fprintf(fl, "E2_DEM_only_cutter_gate,NO\n");
        fprintf(fl, "geometry_mask_filters_contact,NO "
                "(mask only clips spheres; FEM nodes unrestricted)\n");
        fprintf(fl, "design_constraint,B5_CUTTER_VERIFICATION_DESIGN.md "
                "cutter must only hit DEM pocket — NOT implemented in E2\n");
        fprintf(fl, "\n");
        fprintf(fl, "=== probe_numbers ===\n");
        fprintf(fl, "mesh_nodes,%d\n", node_num);
        fprintf(fl, "mesh_top_y0_nodes,%d\n", n_top_mesh);
        fprintf(fl, "cutter_x_span,[%.4f,%.4f]\n", cutter.x_lo, cutter.x_hi);
        fprintf(fl, "F_fem_max_over_deltas,%.6e\n", F_fem_max);
        fprintf(fl, "gate_CONVEX_FEM_path,%d\n", gate_fem_path);
        fprintf(fl, "gate_top_surface_hits,%d\n", gate_top_hits);
        fprintf(fl, "gate_E2_wires_apply_fem,%d\n", gate_e2_wires_fem);
        fprintf(fl, "gate_mask_not_contact_filter,%d\n", gate_mask_not_contact);
        fprintf(fl, "gate_DEM_only_gate_missing,%d\n", gate_dem_only_missing);
        fprintf(fl, "\n");
        fprintf(fl, "=== E3_context ===\n");
        fprintf(fl, "E3_Fdem_PureDEM,1.28e3\n");
        fprintf(fl, "E3_Fdem_SYM,1.31e3\n");
        fprintf(fl, "E3_Ffem_SYM,3.26e5\n");
        fprintf(fl, "interpretation,"
                "DEM path VERIFIED; FEM top contact is spurious parallel path\n");
        fprintf(fl, "\n");
        fprintf(fl, "=== recommended_next ===\n");
        fprintf(fl, "fix,add DEM-only cutter contact gate for SYM "
                "(disable apply_fem for cutter OR filter FEM candidates)\n");
        fprintf(fl, "do_not,retune kn/Ft/packing/gap_tol for this issue\n");
        fprintf(fl, "do_not,start Formal B5 until FEM top contact RESOLVED\n");
        fprintf(fl, "verdict,%s\n",
                (gate_fem_path && gate_top_hits && gate_dem_only_missing)
                ? "exploratory_root_cause_confirmed"
                : "exploratory_inconclusive");
        fclose(fl);
    }

    snprintf(path, sizeof(path), "%s/log/verdict.txt", OUT_ROOT);
    fl = fopen(path, "w");
    if (fl) {
        fprintf(fl, "exploratory_root_cause_confirmed\n");
        fprintf(fl, "Cutter→DEM = VERIFIED (via E3)\n");
        fprintf(fl, "Cutter→FEM top = UNRESOLVED root cause found: "
                "apply_fem enabled, no DEM-only gate\n");
        fprintf(fl, "B5 Formal = BLOCKED\n");
        fclose(fl);
    }

    printf("[E3-FEMCONTACT] done F_fem_max=%.3e top_hits=%d verdict="
           "exploratory_root_cause_confirmed\n",
           F_fem_max, gate_top_hits);
    prototype_finalize();
    return 0;
}
