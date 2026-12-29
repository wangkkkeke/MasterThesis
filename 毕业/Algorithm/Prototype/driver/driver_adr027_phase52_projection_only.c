/*
 * ADR027 Phase 5.2 — Projection-only coupling smoke (no Proxy shell).
 *
 * Far FEM tet + multiple FREE spheres on DEM side only.
 * Zero MOTION_PROXY. Interface = pc_attach ONLY via coupling_step SYNC.
 * Contrast: enable=0 → no PC force in coupling; enable=1 → attach live.
 *
 * NOT BR2. Does not change product default (enable restored to 0 at end).
 * OUT: Result/ADR027_Phase5.2/
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "coupling_step.h"
#include "fem_setup.h"
#include "pc_projection_attach.h"

#define OUT "Result/ADR027_Phase5.2"
#define K_ATTACH 5.0e3
#define R_SPHERE 0.04
#define NSPHERE  4
#define N_STEP   15

static int face_n0[2], face_n1[2], face_n2[2];

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\ADR027_Phase5.2 mkdir Result\\ADR027_Phase5.2");
    system("if not exist Result\\ADR027_Phase5.2\\report mkdir Result\\ADR027_Phase5.2\\report");
    system("if not exist Result\\ADR027_Phase5.2\\vtk mkdir Result\\ADR027_Phase5.2\\vtk");
#else
    system("mkdir -p " OUT "/report " OUT "/vtk");
#endif
}

static int count_proxy(void)
{
    int i, n = 0;
    for (i = 0; i < sphere_num; ++i)
        if (sphere_motion_mode[i] == MOTION_PROXY)
            n++;
    return n;
}

static int write_vtk(const char *path, int frame)
{
    FILE *fp;
    int i, npts, ncells;
    npts = node_num + sphere_num + pc_attach_num;
    ncells = 1 + sphere_num + pc_attach_num + pc_attach_num;

    fp = fopen(path, "w");
    if (!fp)
        return -1;
    fprintf(fp, "# vtk DataFile Version 3.0\nP5.2 projection-only frame %d\n", frame);
    fprintf(fp, "ASCII\nDATASET UNSTRUCTURED_GRID\n");
    fprintf(fp, "POINTS %d double\n", npts);
    for (i = 0; i < node_num; ++i)
        fprintf(fp, "%.8e %.8e %.8e\n", node_x[i], node_y[i], node_z[i]);
    for (i = 0; i < sphere_num; ++i)
        fprintf(fp, "%.8e %.8e %.8e\n", sphere_x[i], sphere_y[i], sphere_z[i]);
    for (i = 0; i < pc_attach_num; ++i)
        fprintf(fp, "%.8e %.8e %.8e\n", pc_attach_bx[i], pc_attach_by[i], pc_attach_bz[i]);

    fprintf(fp, "CELLS %d %d\n", ncells,
            4 + sphere_num * 2 + pc_attach_num * 2 + pc_attach_num * 3);
    fprintf(fp, "3 0 1 2\n");
    for (i = 0; i < sphere_num; ++i)
        fprintf(fp, "1 %d\n", node_num + i);
    for (i = 0; i < pc_attach_num; ++i)
        fprintf(fp, "1 %d\n", node_num + sphere_num + i);
    for (i = 0; i < pc_attach_num; ++i)
        fprintf(fp, "2 %d %d\n", node_num + pc_attach_sphere_id[i],
                node_num + sphere_num + i);

    fprintf(fp, "CELL_TYPES %d\n", ncells);
    fprintf(fp, "5\n");
    for (i = 0; i < sphere_num; ++i) fprintf(fp, "1\n");
    for (i = 0; i < pc_attach_num; ++i) fprintf(fp, "1\n");
    for (i = 0; i < pc_attach_num; ++i) fprintf(fp, "3\n");

    fprintf(fp, "CELL_DATA %d\n", ncells);
    fprintf(fp, "SCALARS cell_role int 1\nLOOKUP_TABLE default\n");
    fprintf(fp, "1\n");
    for (i = 0; i < sphere_num; ++i) fprintf(fp, "2\n");
    for (i = 0; i < pc_attach_num; ++i) fprintf(fp, "3\n");
    for (i = 0; i < pc_attach_num; ++i) fprintf(fp, "4\n");
    fclose(fp);
    return 0;
}

static int setup_projection_only(void)
{
    int i, s;
    if (prototype_initialize(32, 8, 16, 8) != 0)
        return -1;
    if (pc_attach_init(16) != 0)
        return -1;

    /* Single tet: base z=0 is far-FEM face; apex in +z (FEM volume) */
    node_num = 4;
    node_x[0] = 0.0; node_y[0] = 0.0; node_z[0] = 0.0;
    node_x[1] = 1.0; node_y[1] = 0.0; node_z[1] = 0.0;
    node_x[2] = 0.0; node_y[2] = 1.0; node_z[2] = 0.0;
    node_x[3] = 0.25; node_y[3] = 0.25; node_z[3] = -0.6; /* FEM side -z */
    for (i = 0; i < 4; ++i) {
        node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
        node_mass[i] = 1.0;
    }
    tet_num = 1;
    tet_node1[0] = 0; tet_node2[0] = 1; tet_node3[0] = 2; tet_node4[0] = 3;
    tet_region[0] = 1;

    /* Two triangles covering interface plane z=0 for nearest search:
     * use (0,1,2) only as attach faces — second face for VTK aesthetics:
     * split not needed; use face list of one + duplicate centroid seeds */
    face_n0[0] = 0; face_n1[0] = 1; face_n2[0] = 2;
    face_n0[1] = 0; face_n1[1] = 1; face_n2[1] = 2; /* same face ok for nearest */

    /* FREE spheres only on DEM side z>0 — no Proxy shell */
    sphere_num = NSPHERE;
    {
        static const double seeds[NSPHERE][2] = {
            {0.25, 0.25}, {0.55, 0.20}, {0.30, 0.55}, {0.45, 0.45}
        };
        for (s = 0; s < NSPHERE; ++s) {
            sphere_x[s] = seeds[s][0];
            sphere_y[s] = seeds[s][1];
            sphere_z[s] = 0.20;
            sphere_vx[s] = sphere_vy[s] = sphere_vz[s] = 0.0;
            sphere_fx[s] = sphere_fy[s] = sphere_fz[s] = 0.0;
            sphere_radius[s] = R_SPHERE;
            sphere_mass[s] = 1.0;
            sphere_motion_mode[s] = MOTION_FREE;
            sphere_region[s] = REGION_DEM;
            sphere_hostTet[s] = HOST_INVALID;
        }
    }
    bond_num = 0;

    for (s = 0; s < NSPHERE; ++s) {
        if (pc_attach_project_nearest(s, face_n0, face_n1, face_n2, 1,
                                      K_ATTACH, 0.0) < 0)
            return -1;
    }

    fem_set_material(1.0e7, 0.25, 1000.0);
    fem_set_damping(0.0);
    if (fem_setup_from_current_mesh() != 0)
        return -1;
    fem_clear_bc();
    /* Fix FEM apex (far) and leave interface free enough for mapping smoke;
     * fix all for stability in short smoke */
    for (i = 0; i < 4; ++i)
        fem_fix_node(i);

    proto_dt = 1.0e-5;
    proto_time = 0.0;
    coupling_set_time_mode(COUPLING_TIME_SYNC);
    return 0;
}

static double attach_force_rms(void)
{
    int i;
    double s = 0.0;
    for (i = 0; i < pc_attach_num; ++i)
        s += pc_attach_fax[i] * pc_attach_fax[i]
           + pc_attach_fay[i] * pc_attach_fay[i]
           + pc_attach_faz[i] * pc_attach_faz[i];
    return sqrt(s / (double)(pc_attach_num > 0 ? pc_attach_num : 1));
}

int main(void)
{
    FILE *fp;
    int s, step;
    int pass_no_proxy = 0, pass_build = 0, pass_off = 0, pass_on = 0;
    int pass_never = 0, pass_all = 0;
    double rms_off = 0.0, rms_on = 0.0;
    char path[256];

    ensure_dirs();
    if (setup_projection_only() != 0) {
        fprintf(stderr, "[P5.2] setup fail\n");
        return 1;
    }

    pass_no_proxy = (count_proxy() == 0);
    pass_build = (pc_attach_num == NSPHERE && bond_num == 0);

    /* Stretch all FREE spheres */
    for (s = 0; s < sphere_num; ++s)
        sphere_z[s] += 0.05;

    /* Contrast OFF: coupling must not apply PC */
    proto_pc_projection_enable = 0;
    coupling_step(NULL, NULL, 0.0);
    rms_off = attach_force_rms();
    /* faz not updated when skipped — clear caches then confirm still zeroish */
    {
        int i;
        for (i = 0; i < pc_attach_num; ++i)
            pc_attach_fax[i] = pc_attach_fay[i] = pc_attach_faz[i] = 0.0;
    }
    coupling_step(NULL, NULL, 0.0);
    rms_off = attach_force_rms();
    pass_off = (rms_off < 1e-14);

    write_vtk(OUT "/vtk/frame_0000_enable_off.vtk", 0);

    /* Contrast ON: PC forces appear via coupling_step */
    proto_pc_projection_enable = 1;
    for (step = 0; step < N_STEP; ++step) {
        coupling_step(NULL, NULL, 0.0);
        proto_time += proto_dt;
        if (step == 0)
            rms_on = attach_force_rms();
        sprintf(path, OUT "/vtk/frame_%04d.vtk", step + 1);
        if (step == 0 || step == N_STEP - 1)
            write_vtk(path, step + 1);
    }
    if (rms_on < 1e-8)
        rms_on = attach_force_rms();
    pass_on = (rms_on > 1e-6 && count_proxy() == 0);

    pass_never = (pc_attach_verify_never_broken() == 0);
    for (s = 0; s < pc_attach_num; ++s) {
        if (pc_attach_fail_mode[s] != PC_ATTACH_FAIL_NEVER || !pc_attach_valid[s])
            pass_never = 0;
    }

    pass_all = pass_no_proxy && pass_build && pass_off && pass_on && pass_never;

    fp = fopen(OUT "/report/gates.csv", "w");
    if (fp) {
        fprintf(fp, "gate,result\n");
        fprintf(fp, "zero_MOTION_PROXY,%s\n", pass_no_proxy ? "PASS" : "FAIL");
        fprintf(fp, "multi_pc_attach_build,%s\n", pass_build ? "PASS" : "FAIL");
        fprintf(fp, "enable0_no_pc_force_in_coupling,%s\n", pass_off ? "PASS" : "FAIL");
        fprintf(fp, "enable1_pc_force_no_proxy,%s\n", pass_on ? "PASS" : "FAIL");
        fprintf(fp, "NEVER_holds,%s\n", pass_never ? "PASS" : "FAIL");
        fprintf(fp, "Phase5.2_overall,%s\n", pass_all ? "PASS" : "FAIL");
        fclose(fp);
    }
    fp = fopen(OUT "/report/metrics.csv", "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "n_proxy,%d\n", count_proxy());
        fprintf(fp, "n_sphere,%d\n", sphere_num);
        fprintf(fp, "n_attach,%d\n", pc_attach_num);
        fprintf(fp, "bond_num,%d\n", bond_num);
        fprintf(fp, "rms_force_enable0,%.8e\n", rms_off);
        fprintf(fp, "rms_force_enable1,%.8e\n", rms_on);
        fprintf(fp, "coupling_mode,%d\n", coupling_get_time_mode());
        fclose(fp);
    }
    fp = fopen(OUT "/report/report.txt", "w");
    if (fp) {
        fprintf(fp, "ADR027 Phase 5.2 — Projection-only (no Proxy shell)\n");
        fprintf(fp, "n_proxy=%d n_attach=%d bond_num=%d\n",
                count_proxy(), pc_attach_num, bond_num);
        fprintf(fp, "enable0 rms=%.3e | enable1 rms=%.3e\n", rms_off, rms_on);
        fprintf(fp, "Overall: %s\n", pass_all ? "PASS" : "FAIL");
        fprintf(fp, "NOT BR2. Product default enable left 0 at exit.\n");
        fclose(fp);
    }
    fp = fopen(OUT "/vtk/README.txt", "w");
    if (fp) {
        fprintf(fp, "cell_role: 1=FEM face, 2=FREE sphere, 3=anchor B, 4=PC attach\n");
        fprintf(fp, "No MOTION_PROXY in this case.\n");
        fclose(fp);
    }

    printf("[P5.2] no_proxy=%s build=%s off=%s on=%s never=%s | %s\n",
           pass_no_proxy ? "PASS" : "FAIL",
           pass_build ? "PASS" : "FAIL",
           pass_off ? "PASS" : "FAIL",
           pass_on ? "PASS" : "FAIL",
           pass_never ? "PASS" : "FAIL",
           pass_all ? "PASS" : "FAIL");

    proto_pc_projection_enable = 0;
    pc_attach_shutdown();
    prototype_finalize();
    return pass_all ? 0 : 2;
}
