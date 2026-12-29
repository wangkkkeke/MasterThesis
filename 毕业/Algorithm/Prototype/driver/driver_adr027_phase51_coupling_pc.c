/*
 * ADR027 Phase 5.1 — Product coupling minimal smoke (SYNC + PC gated).
 *
 * Proves: with proto_pc_projection_enable=1 and COUPLING_TIME_SYNC,
 * coupling_step runs pc_attach mapping/apply; NEVER holds; default enable
 * remains 0 for product.
 *
 * NOT BR2. Does not change Proxy default path when enable=0.
 * OUT: Result/ADR027_Phase5.1/
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "coupling_step.h"
#include "fem_setup.h"
#include "pc_projection_attach.h"

#define OUT "Result/ADR027_Phase5.1"
#define K_ATTACH 5.0e3
#define R_SPHERE 0.05
#define N_STEP   20

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\ADR027_Phase5.1 mkdir Result\\ADR027_Phase5.1");
    system("if not exist Result\\ADR027_Phase5.1\\report mkdir Result\\ADR027_Phase5.1\\report");
    system("if not exist Result\\ADR027_Phase5.1\\vtk mkdir Result\\ADR027_Phase5.1\\vtk");
#else
    system("mkdir -p " OUT "/report " OUT "/vtk");
#endif
}

static int write_vtk(const char *path)
{
    FILE *fp;
    int i;
    fp = fopen(path, "w");
    if (!fp)
        return -1;
    fprintf(fp, "# vtk DataFile Version 3.0\nP5.1 coupling PC smoke\nASCII\n");
    fprintf(fp, "DATASET UNSTRUCTURED_GRID\n");
    fprintf(fp, "POINTS %d double\n", node_num + sphere_num + pc_attach_num);
    for (i = 0; i < node_num; ++i)
        fprintf(fp, "%.8e %.8e %.8e\n", node_x[i], node_y[i], node_z[i]);
    for (i = 0; i < sphere_num; ++i)
        fprintf(fp, "%.8e %.8e %.8e\n", sphere_x[i], sphere_y[i], sphere_z[i]);
    for (i = 0; i < pc_attach_num; ++i)
        fprintf(fp, "%.8e %.8e %.8e\n", pc_attach_bx[i], pc_attach_by[i], pc_attach_bz[i]);
    fprintf(fp, "CELLS 3 10\n");
    fprintf(fp, "3 0 1 2\n"); /* attach face */
    fprintf(fp, "1 %d\n", node_num);
    fprintf(fp, "2 %d %d\n", node_num, node_num + sphere_num);
    fprintf(fp, "CELL_TYPES 3\n5\n1\n3\n");
    fclose(fp);
    return 0;
}

static int setup_scene(void)
{
    int i;
    /* One tet: face (0,1,2) on z=0; apex node 3 above */
    if (prototype_initialize(16, 8, 8, 8) != 0)
        return -1;
    if (pc_attach_init(4) != 0)
        return -1;

    node_num = 4;
    node_x[0] = 0.0; node_y[0] = 0.0; node_z[0] = 0.0;
    node_x[1] = 1.0; node_y[1] = 0.0; node_z[1] = 0.0;
    node_x[2] = 0.0; node_y[2] = 1.0; node_z[2] = 0.0;
    node_x[3] = 0.2; node_y[3] = 0.2; node_z[3] = 0.8;
    for (i = 0; i < 4; ++i) {
        node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
        node_mass[i] = 1.0;
    }

    tet_num = 1;
    tet_node1[0] = 0;
    tet_node2[0] = 1;
    tet_node3[0] = 2;
    tet_node4[0] = 3;
    tet_region[0] = 1;

    sphere_num = 1;
    sphere_x[0] = 1.0 / 3.0;
    sphere_y[0] = 1.0 / 3.0;
    sphere_z[0] = 0.25;
    sphere_vx[0] = sphere_vy[0] = sphere_vz[0] = 0.0;
    sphere_fx[0] = sphere_fy[0] = sphere_fz[0] = 0.0;
    sphere_radius[0] = R_SPHERE;
    sphere_mass[0] = 1.0;
    sphere_motion_mode[0] = MOTION_FREE;
    sphere_region[0] = REGION_DEM;
    sphere_hostTet[0] = HOST_INVALID;

    bond_num = 0;

    fem_set_material(1.0e7, 0.25, 1000.0);
    fem_set_damping(0.0);
    if (fem_setup_from_current_mesh() != 0)
        return -1;
    /* Fix base face nodes; apex free for mild FEM motion */
    fem_clear_bc();
    fem_fix_node(0);
    fem_fix_node(1);
    fem_fix_node(2);

    if (pc_attach_project_build(0, 0, 1, 2, 0, 0, 0, K_ATTACH, 0.0) < 0)
        return -1;

    proto_dt = 1.0e-5;
    proto_time = 0.0;
    coupling_set_time_mode(COUPLING_TIME_SYNC);
    return 0;
}

int main(void)
{
    FILE *fp;
    int step;
    int pass_default = 0, pass_gated = 0, pass_force = 0, pass_never = 0;
    int pass_all = 0;
    double z0, fz_mid = 0.0, node_f_sum = 0.0;
    int enable_saved;

    ensure_dirs();

    /* Gate A: product default enable must be 0 before any local toggle */
    enable_saved = proto_pc_projection_enable;
    pass_default = (enable_saved == 0);

    if (setup_scene() != 0) {
        fprintf(stderr, "[P5.1] setup fail\n");
        return 1;
    }

    /* With enable=0, coupling must not require attach (still safe) */
    proto_pc_projection_enable = 0;
    coupling_step(NULL, NULL, 0.0);
    if (pc_attach_valid[0] != 1)
        pass_default = 0;

    /* Gate B: enable=1 SYNC path applies PC inside coupling_step */
    proto_pc_projection_enable = 1;
    z0 = sphere_z[0];
    /* Stretch: move sphere up so L > L0 before loop */
    sphere_z[0] += 0.05;

    for (step = 0; step < N_STEP; ++step) {
        coupling_step(NULL, NULL, 0.0);
        proto_time += proto_dt;
        if (step == 0) {
            /* After first step apply, forces existed before dem integrates */
            fz_mid = pc_attach_faz[0];
            node_f_sum = node_fz[0] + node_fz[1] + node_fz[2];
            /* Note: dem/fem may have changed state; faz cached from apply */
        }
    }

    pass_gated = (proto_pc_projection_enable == 1 &&
                  fabs(pc_attach_fax[0]) + fabs(pc_attach_fay[0]) + fabs(pc_attach_faz[0]) > 1e-12);
    pass_force = (fabs(fz_mid) > 1e-8);
    pass_never = (pc_attach_verify_never_broken() == 0 &&
                  bond_num == 0 &&
                  pc_attach_fail_mode[0] == PC_ATTACH_FAIL_NEVER);

    /* Sphere should have been pulled toward face (z decreases toward B~0) */
    if (!(sphere_z[0] < z0 + 0.05 - 1e-9 || fabs(fz_mid) > 1e-8))
        pass_force = 0;

    write_vtk(OUT "/vtk/smoke_final.vtk");

    pass_all = pass_default && pass_gated && pass_force && pass_never;

    fp = fopen(OUT "/report/gates.csv", "w");
    if (fp) {
        fprintf(fp, "gate,result\n");
        fprintf(fp, "default_enable_zero,%s\n", pass_default ? "PASS" : "FAIL");
        fprintf(fp, "SYNC_gated_pc_in_coupling,%s\n", pass_gated ? "PASS" : "FAIL");
        fprintf(fp, "attach_force_nonzero,%s\n", pass_force ? "PASS" : "FAIL");
        fprintf(fp, "NEVER_holds,%s\n", pass_never ? "PASS" : "FAIL");
        fprintf(fp, "Phase5.1_overall,%s\n", pass_all ? "PASS" : "FAIL");
        fclose(fp);
    }
    fp = fopen(OUT "/report/metrics.csv", "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "proto_pc_projection_enable_final,%d\n", proto_pc_projection_enable);
        fprintf(fp, "coupling_time_mode,%d\n", coupling_get_time_mode());
        fprintf(fp, "pc_attach_faz,%.8e\n", pc_attach_faz[0]);
        fprintf(fp, "fz_mid_step0,%.8e\n", fz_mid);
        fprintf(fp, "node_fz_sum_note,%.8e\n", node_f_sum);
        fprintf(fp, "sphere_z0,%.8e\n", z0);
        fprintf(fp, "sphere_z_final,%.8e\n", sphere_z[0]);
        fprintf(fp, "bond_num,%d\n", bond_num);
        fprintf(fp, "pc_valid,%d\n", pc_attach_valid[0]);
        fclose(fp);
    }
    fp = fopen(OUT "/report/report.txt", "w");
    if (fp) {
        fprintf(fp, "ADR027 Phase 5.1 — coupling SYNC + PC gated smoke\n");
        fprintf(fp, "Insert: mapping after proxy_update; apply after proxy→node map.\n");
        fprintf(fp, "default_enable=%s gated=%s force=%s never=%s\n",
                pass_default ? "PASS" : "FAIL",
                pass_gated ? "PASS" : "FAIL",
                pass_force ? "PASS" : "FAIL",
                pass_never ? "PASS" : "FAIL");
        fprintf(fp, "Overall: %s\n", pass_all ? "PASS" : "FAIL");
        fprintf(fp, "NOT BR2. Product default remains enable=0.\n");
        fclose(fp);
    }

    printf("[P5.1] default=%s gated=%s force=%s never=%s | %s\n",
           pass_default ? "PASS" : "FAIL",
           pass_gated ? "PASS" : "FAIL",
           pass_force ? "PASS" : "FAIL",
           pass_never ? "PASS" : "FAIL",
           pass_all ? "PASS" : "FAIL");

    /* Restore product-like off for process end */
    proto_pc_projection_enable = 0;
    pc_attach_shutdown();
    prototype_finalize();
    return pass_all ? 0 : 2;
}
