/*
 * ADR027 Phase 4.1 — Single Particle–Face Projection Attachment evidence.
 *
 * Independent mini-case: 1 FREE sphere + 1 FEM triangle (3 nodes).
 * NOT BR2. Does not change Bond-led / Proxy product defaults.
 * Does not call bond_check_break. Storage: pc_attach_* only.
 *
 * Gates: Projection | Mapping | Attachment | NEVER | force closure
 * VTK: Result/ADR027_Phase4.1/vtk/
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "pc_projection_attach.h"

#define OUT "Result/ADR027_Phase4.1"
#define K_ATTACH 1.0e4
#define R_SPHERE 0.08
#define N_FRAME  40

static void ensure_dirs(void)
{
    system("mkdir -p " OUT "/report " OUT "/vtk");
    system("if not exist Result\\ADR027_Phase4.1\\report mkdir Result\\ADR027_Phase4.1\\report");
    system("if not exist Result\\ADR027_Phase4.1\\vtk mkdir Result\\ADR027_Phase4.1\\vtk");
}

static void clear_forces(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i)
        sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;
    for (i = 0; i < node_num; ++i)
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
}

static int write_scene_vtk(const char *path, int frame)
{
    FILE *fp;
    int a0, a1, a2, s;
    double bx, by, bz;

    if (pc_attach_num < 1)
        return -1;
    a0 = pc_attach_n0[0];
    a1 = pc_attach_n1[0];
    a2 = pc_attach_n2[0];
    s = pc_attach_sphere_id[0];
    bx = pc_attach_bx[0];
    by = pc_attach_by[0];
    bz = pc_attach_bz[0];

    fp = fopen(path, "w");
    if (!fp)
        return -1;

    /* Points: 3 face nodes + sphere center + anchor B = 5 */
    fprintf(fp, "# vtk DataFile Version 3.0\n");
    fprintf(fp, "ADR027 Phase4.1 frame %d sphere-face attach\n", frame);
    fprintf(fp, "ASCII\n");
    fprintf(fp, "DATASET UNSTRUCTURED_GRID\n");
    fprintf(fp, "POINTS 5 double\n");
    fprintf(fp, "%.8e %.8e %.8e\n", node_x[a0], node_y[a0], node_z[a0]);
    fprintf(fp, "%.8e %.8e %.8e\n", node_x[a1], node_y[a1], node_z[a1]);
    fprintf(fp, "%.8e %.8e %.8e\n", node_x[a2], node_y[a2], node_z[a2]);
    fprintf(fp, "%.8e %.8e %.8e\n", sphere_x[s], sphere_y[s], sphere_z[s]);
    fprintf(fp, "%.8e %.8e %.8e\n", bx, by, bz);

    /* Cells: triangle(face) + vertex(sphere) + vertex(B) + line(A-B) */
    fprintf(fp, "CELLS 4 14\n");
    fprintf(fp, "3 0 1 2\n");   /* triangle */
    fprintf(fp, "1 3\n");       /* sphere vertex */
    fprintf(fp, "1 4\n");       /* anchor vertex */
    fprintf(fp, "2 3 4\n");     /* attachment line A-B */
    fprintf(fp, "CELL_TYPES 4\n");
    fprintf(fp, "5\n");  /* VTK_TRIANGLE */
    fprintf(fp, "1\n");  /* VTK_VERTEX */
    fprintf(fp, "1\n");
    fprintf(fp, "3\n");  /* VTK_LINE */

    fprintf(fp, "CELL_DATA 4\n");
    fprintf(fp, "SCALARS cell_role int 1\nLOOKUP_TABLE default\n");
    fprintf(fp, "1\n2\n3\n4\n"); /* face / sphere / anchor / attach */

    fprintf(fp, "POINT_DATA 5\n");
    fprintf(fp, "SCALARS point_role int 1\nLOOKUP_TABLE default\n");
    fprintf(fp, "10\n10\n10\n20\n30\n"); /* nodes / sphere / B */
    fprintf(fp, "SCALARS radius double 1\nLOOKUP_TABLE default\n");
    fprintf(fp, "0 0 0 %.8e 0\n", R_SPHERE);
    fprintf(fp, "VECTORS force double\n");
    fprintf(fp, "0 0 0\n0 0 0\n0 0 0\n");
    fprintf(fp, "%.8e %.8e %.8e\n", sphere_fx[s], sphere_fy[s], sphere_fz[s]);
    fprintf(fp, "0 0 0\n");

    fclose(fp);
    return 0;
}

static int setup_geometry(void)
{
    /* Triangle in z=0: (0,0,0)(1,0,0)(0,1,0); sphere above near centroid */
    if (prototype_initialize(8, 4, 4, 4) != 0)
        return -1;
    if (pc_attach_init(4) != 0)
        return -1;

    node_num = 3;
    node_x[0] = 0.0; node_y[0] = 0.0; node_z[0] = 0.0;
    node_x[1] = 1.0; node_y[1] = 0.0; node_z[1] = 0.0;
    node_x[2] = 0.0; node_y[2] = 1.0; node_z[2] = 0.0;
    {
        int i;
        for (i = 0; i < 3; ++i) {
            node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
            node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
            node_mass[i] = 1.0;
        }
    }

    /* No tet required for face-only evidence; leave tet_num=0 */
    tet_num = 0;
    bond_num = 0;

    sphere_num = 1;
    sphere_x[0] = 1.0 / 3.0;
    sphere_y[0] = 1.0 / 3.0;
    sphere_z[0] = 0.20;
    sphere_vx[0] = sphere_vy[0] = sphere_vz[0] = 0.0;
    sphere_fx[0] = sphere_fy[0] = sphere_fz[0] = 0.0;
    sphere_radius[0] = R_SPHERE;
    sphere_mass[0] = 1.0;
    sphere_motion_mode[0] = MOTION_FREE;
    sphere_region[0] = REGION_DEM;
    sphere_hostTet[0] = HOST_INVALID;

    proto_pc_projection_enable = 1; /* local evidence only */
    /* Leave PP law / Proxy defaults untouched (do not set) */
    return 0;
}

int main(void)
{
    FILE *fp;
    int idx;
    int pass_proj = 0, pass_map = 0, pass_att = 0, pass_never = 0, pass_close = 0;
    int pass_all = 0;
    int frame;
    double wsum, bx0, by0, bz0, bx1, by1, bz1;
    double f_sph_z, f_node_sum_z, residual;
    double L_stretch;
    char path[256];
    PcProjectionAttach row;

    ensure_dirs();

    if (setup_geometry() != 0) {
        fprintf(stderr, "[P4.1] setup fail\n");
        return 1;
    }

    /* ---- Gate 1: Projection ---- */
    idx = pc_attach_project_build(0, 0, 1, 2, -1, -1, 0, K_ATTACH, 0.0);
    if (idx >= 0 && pc_attach_get(idx, &row) == 0) {
        wsum = row.w[0] + row.w[1] + row.w[2];
        if (row.w[0] > -1e-8 && row.w[1] > -1e-8 && row.w[2] > -1e-8 &&
            fabs(wsum - 1.0) < 1e-6 &&
            fabs(row.w[0] - 1.0 / 3.0) < 5e-3 &&
            fabs(row.w[1] - 1.0 / 3.0) < 5e-3 &&
            fabs(row.w[2] - 1.0 / 3.0) < 5e-3)
            pass_proj = 1;
    }

    bx0 = pc_attach_bx[0];
    by0 = pc_attach_by[0];
    bz0 = pc_attach_bz[0];

    write_scene_vtk(OUT "/vtk/frame_0000_initial.vtk", 0);

    /* ---- Gate 2: Mapping (freeze w; move face) ---- */
    {
        int i;
        for (i = 0; i < 3; ++i) {
            node_x[i] += 0.05;
            node_y[i] += 0.02;
            node_z[i] += 0.01;
        }
    }
    pc_attach_mapping_update();
    bx1 = pc_attach_bx[0];
    by1 = pc_attach_by[0];
    bz1 = pc_attach_bz[0];
    if (fabs(bx1 - (bx0 + 0.05)) < 1e-9 &&
        fabs(by1 - (by0 + 0.02)) < 1e-9 &&
        fabs(bz1 - (bz0 + 0.01)) < 1e-9 &&
        fabs(pc_attach_w0[0] - row.w[0]) < 1e-15)
        pass_map = 1;

    write_scene_vtk(OUT "/vtk/frame_0001_mapped.vtk", 1);

    /* ---- Gate 3: Attachment force (stretch sphere along z) ---- */
    sphere_z[0] += 0.05; /* increase |A-B| beyond L0 */
    clear_forces();
    pc_attach_apply_force();
    f_sph_z = sphere_fz[0];
    f_node_sum_z = node_fz[0] + node_fz[1] + node_fz[2];
    residual = fabs(f_sph_z + f_node_sum_z);
    L_stretch = fabs(sphere_z[0] - pc_attach_bz[0]) - pc_attach_L0[0];
    if (fabs(f_sph_z) > 1e-8 && L_stretch > 0.0)
        pass_att = 1;
    if (residual < 1e-8 * (1.0 + fabs(f_sph_z)))
        pass_close = 1;

    write_scene_vtk(OUT "/vtk/frame_0002_force.vtk", 2);

    /* ---- Gate 4: NEVER — no bond path, attach stays valid ---- */
    /* Intentionally do NOT call bond_check_break. */
    pass_never = (bond_num == 0 &&
                  pc_attach_verify_never_broken() == 0 &&
                  pc_attach_fail_mode[0] == PC_ATTACH_FAIL_NEVER &&
                  pc_attach_valid[0] == 1) ? 1 : 0;

    /* ---- Animation frames: pull sphere further, write VTK ---- */
    for (frame = 3; frame < N_FRAME; ++frame) {
        sphere_z[0] += 0.002;
        clear_forces();
        pc_attach_apply_force();
        /* NEVER: keep valid; never deactivate */
        if (pc_attach_fail_mode[0] == PC_ATTACH_FAIL_NEVER)
            pc_attach_valid[0] = 1;
        sprintf(path, OUT "/vtk/frame_%04d.vtk", frame);
        write_scene_vtk(path, frame);
    }

    pass_all = pass_proj && pass_map && pass_att && pass_never && pass_close;

    fp = fopen(OUT "/report/gates.csv", "w");
    if (fp) {
        fprintf(fp, "gate,result\n");
        fprintf(fp, "Projection_w3,%s\n", pass_proj ? "PASS" : "FAIL");
        fprintf(fp, "Mapping_frozen_w,%s\n", pass_map ? "PASS" : "FAIL");
        fprintf(fp, "Attachment_force,%s\n", pass_att ? "PASS" : "FAIL");
        fprintf(fp, "NEVER_no_bond_break,%s\n", pass_never ? "PASS" : "FAIL");
        fprintf(fp, "Force_closure,%s\n", pass_close ? "PASS" : "FAIL");
        fprintf(fp, "Phase4.1_overall,%s\n", pass_all ? "PASS" : "FAIL");
        fclose(fp);
    }

    fp = fopen(OUT "/report/metrics.csv", "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "w0,%.8e\n", pc_attach_w0[0]);
        fprintf(fp, "w1,%.8e\n", pc_attach_w1[0]);
        fprintf(fp, "w2,%.8e\n", pc_attach_w2[0]);
        fprintf(fp, "L0,%.8e\n", pc_attach_L0[0]);
        fprintf(fp, "B0_x,%.8e\n", bx0);
        fprintf(fp, "B0_y,%.8e\n", by0);
        fprintf(fp, "B0_z,%.8e\n", bz0);
        fprintf(fp, "B1_x,%.8e\n", bx1);
        fprintf(fp, "B1_y,%.8e\n", by1);
        fprintf(fp, "B1_z,%.8e\n", bz1);
        fprintf(fp, "sphere_fz,%.8e\n", f_sph_z);
        fprintf(fp, "node_fz_sum,%.8e\n", f_node_sum_z);
        fprintf(fp, "force_residual,%.8e\n", residual);
        fprintf(fp, "bond_num,%d\n", bond_num);
        fprintf(fp, "fail_mode,%d\n", pc_attach_fail_mode[0]);
        fprintf(fp, "proto_pc_projection_enable,%d\n", proto_pc_projection_enable);
        fclose(fp);
    }

    fp = fopen(OUT "/report/report.txt", "w");
    if (fp) {
        fprintf(fp, "ADR027 Phase 4.1 — Single Particle-Face Evidence\n");
        fprintf(fp, "Projection: w=(%.6f,%.6f,%.6f) %s\n",
                pc_attach_w0[0], pc_attach_w1[0], pc_attach_w2[0],
                pass_proj ? "PASS" : "FAIL");
        fprintf(fp, "Mapping: B moved with face (frozen w) %s\n",
                pass_map ? "PASS" : "FAIL");
        fprintf(fp, "Attachment: sphere_fz=%.6e %s\n",
                f_sph_z, pass_att ? "PASS" : "FAIL");
        fprintf(fp, "NEVER: bond_num=%d valid=%d (no bond_check_break) %s\n",
                bond_num, pc_attach_valid[0], pass_never ? "PASS" : "FAIL");
        fprintf(fp, "Force closure residual=%.3e %s\n",
                residual, pass_close ? "PASS" : "FAIL");
        fprintf(fp, "VTK: %s/vtk/frame_*.vtk\n", OUT);
        fprintf(fp, "Overall: %s\n", pass_all ? "PASS" : "FAIL");
        fprintf(fp, "Note: NOT product default; Bond-led/Proxy unchanged in coupling.\n");
        fclose(fp);
    }

    /* Also dump a ParaView-friendly collection note */
    fp = fopen(OUT "/vtk/README.txt", "w");
    if (fp) {
        fprintf(fp, "Open frame_*.vtk in ParaView.\n");
        fprintf(fp, "cell_role: 1=FEM face, 2=sphere, 3=anchor B, 4=attach line A-B\n");
        fprintf(fp, "Glyph sphere by radius; show force vectors on sphere point.\n");
        fclose(fp);
    }

    printf("[P4.1] proj=%s map=%s att=%s never=%s close=%s | %s\n",
           pass_proj ? "PASS" : "FAIL",
           pass_map ? "PASS" : "FAIL",
           pass_att ? "PASS" : "FAIL",
           pass_never ? "PASS" : "FAIL",
           pass_close ? "PASS" : "FAIL",
           pass_all ? "PASS" : "FAIL");

    pc_attach_shutdown();
    prototype_finalize();
    return pass_all ? 0 : 2;
}
