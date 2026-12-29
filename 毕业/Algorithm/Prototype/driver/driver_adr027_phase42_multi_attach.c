/*
 * ADR027 Phase 4.2 — Strip-like far FEM (no spheres) + multi-attach smoke.
 *
 * Synthetic strip (NOT BR2 product path, NOT disk_br15.msh):
 *   - FEM face strip on z=0 (grid of triangles) — far continuum face
 *   - FREE spheres only on DEM side (z>0); zero spheres in FEM plane/volume
 *   - Multiple pc_attach via nearest-face Projection; NEVER; force smoke
 *   - VTK multi-attach scene
 *
 * Does not change Bond-led / Proxy defaults; does not call bond_check_break;
 * does not wire coupling_step product path.
 *
 * OUT: Result/ADR027_Phase4.2/
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "pc_projection_attach.h"

#define OUT "Result/ADR027_Phase4.2"
#define NX 4
#define NY 2
#define NNODE ((NX + 1) * (NY + 1))
#define NFACE (2 * NX * NY)
#define NSPHERE 6
#define K_ATTACH 1.0e4
#define R_SPHERE 0.04
#define Z_GAP 0.16
#define N_FRAME 24

static int face_n0[NFACE], face_n1[NFACE], face_n2[NFACE];

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\ADR027_Phase4.2 mkdir Result\\ADR027_Phase4.2");
    system("if not exist Result\\ADR027_Phase4.2\\report mkdir Result\\ADR027_Phase4.2\\report");
    system("if not exist Result\\ADR027_Phase4.2\\vtk mkdir Result\\ADR027_Phase4.2\\vtk");
#else
    system("mkdir -p " OUT "/report " OUT "/vtk");
#endif
}

static void clear_forces(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i)
        sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;
    for (i = 0; i < node_num; ++i)
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
}

static int nid(int ix, int iy)
{
    return iy * (NX + 1) + ix;
}

static void build_faces(void)
{
    int ix, iy, f = 0;
    for (iy = 0; iy < NY; ++iy) {
        for (ix = 0; ix < NX; ++ix) {
            int a = nid(ix, iy);
            int b = nid(ix + 1, iy);
            int c = nid(ix + 1, iy + 1);
            int d = nid(ix, iy + 1);
            face_n0[f] = a; face_n1[f] = b; face_n2[f] = c; ++f;
            face_n0[f] = a; face_n1[f] = c; face_n2[f] = d; ++f;
        }
    }
}

static void face_centroid(int f, double *cx, double *cy, double *cz)
{
    int a = face_n0[f], b = face_n1[f], c = face_n2[f];
    *cx = (node_x[a] + node_x[b] + node_x[c]) / 3.0;
    *cy = (node_y[a] + node_y[b] + node_y[c]) / 3.0;
    *cz = (node_z[a] + node_z[b] + node_z[c]) / 3.0;
}

static int setup_strip(void)
{
    int ix, iy, i, s;
    /* pick 6 faces spread along strip for sphere seeds */
    static const int seed_face[NSPHERE] = {0, 3, 6, 9, 12, 15};

    if (prototype_initialize(64, 8, 16, 8) != 0)
        return -1;
    if (pc_attach_init(32) != 0)
        return -1;

    node_num = NNODE;
    for (iy = 0; iy <= NY; ++iy) {
        for (ix = 0; ix <= NX; ++ix) {
            i = nid(ix, iy);
            node_x[i] = (double)ix / (double)NX;           /* strip length */
            node_y[i] = 0.25 * (double)iy / (double)NY;    /* narrow width */
            node_z[i] = 0.0;                               /* FEM face plane */
            node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
            node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
            node_mass[i] = 1.0;
        }
    }
    tet_num = 0;
    bond_num = 0;
    build_faces();

    sphere_num = NSPHERE;
    for (s = 0; s < NSPHERE; ++s) {
        double cx, cy, cz;
        face_centroid(seed_face[s], &cx, &cy, &cz);
        sphere_x[s] = cx;
        sphere_y[s] = cy;
        sphere_z[s] = Z_GAP; /* DEM side only */
        sphere_vx[s] = sphere_vy[s] = sphere_vz[s] = 0.0;
        sphere_fx[s] = sphere_fy[s] = sphere_fz[s] = 0.0;
        sphere_radius[s] = R_SPHERE;
        sphere_mass[s] = 1.0;
        sphere_motion_mode[s] = MOTION_FREE;
        sphere_region[s] = REGION_DEM;
        sphere_hostTet[s] = HOST_INVALID;
    }

    proto_pc_projection_enable = 1;
    return 0;
}

static int write_scene_vtk(const char *path, int frame)
{
    FILE *fp;
    int i, npts, ncells, cell_size;
    /* points: nodes + spheres + anchors */
    npts = node_num + sphere_num + pc_attach_num;
    ncells = NFACE + sphere_num + pc_attach_num + pc_attach_num;
    /* each tri: 1+3; vertex: 1+1; line: 1+2 */
    cell_size = NFACE * 4 + sphere_num * 2 + pc_attach_num * 2 + pc_attach_num * 3;

    fp = fopen(path, "w");
    if (!fp)
        return -1;

    fprintf(fp, "# vtk DataFile Version 3.0\n");
    fprintf(fp, "ADR027 Phase4.2 multi-attach frame %d\n", frame);
    fprintf(fp, "ASCII\nDATASET UNSTRUCTURED_GRID\n");
    fprintf(fp, "POINTS %d double\n", npts);
    for (i = 0; i < node_num; ++i)
        fprintf(fp, "%.8e %.8e %.8e\n", node_x[i], node_y[i], node_z[i]);
    for (i = 0; i < sphere_num; ++i)
        fprintf(fp, "%.8e %.8e %.8e\n", sphere_x[i], sphere_y[i], sphere_z[i]);
    for (i = 0; i < pc_attach_num; ++i)
        fprintf(fp, "%.8e %.8e %.8e\n", pc_attach_bx[i], pc_attach_by[i], pc_attach_bz[i]);

    fprintf(fp, "CELLS %d %d\n", ncells, cell_size);
    for (i = 0; i < NFACE; ++i)
        fprintf(fp, "3 %d %d %d\n", face_n0[i], face_n1[i], face_n2[i]);
    for (i = 0; i < sphere_num; ++i)
        fprintf(fp, "1 %d\n", node_num + i);
    for (i = 0; i < pc_attach_num; ++i)
        fprintf(fp, "1 %d\n", node_num + sphere_num + i);
    for (i = 0; i < pc_attach_num; ++i) {
        int sid = pc_attach_sphere_id[i];
        fprintf(fp, "2 %d %d\n", node_num + sid, node_num + sphere_num + i);
    }

    fprintf(fp, "CELL_TYPES %d\n", ncells);
    for (i = 0; i < NFACE; ++i) fprintf(fp, "5\n");
    for (i = 0; i < sphere_num; ++i) fprintf(fp, "1\n");
    for (i = 0; i < pc_attach_num; ++i) fprintf(fp, "1\n");
    for (i = 0; i < pc_attach_num; ++i) fprintf(fp, "3\n");

    fprintf(fp, "CELL_DATA %d\n", ncells);
    fprintf(fp, "SCALARS cell_role int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < NFACE; ++i) fprintf(fp, "1\n");           /* FEM face */
    for (i = 0; i < sphere_num; ++i) fprintf(fp, "2\n");      /* sphere */
    for (i = 0; i < pc_attach_num; ++i) fprintf(fp, "3\n");   /* anchor */
    for (i = 0; i < pc_attach_num; ++i) fprintf(fp, "4\n");   /* attach */

    fclose(fp);
    return 0;
}

int main(void)
{
    FILE *fp;
    int s, i, frame;
    int n_built = 0, n_unique_faces = 0;
    int pass_far = 1, pass_multi = 0, pass_map = 0, pass_force = 0;
    int pass_never = 0, pass_close = 0, pass_all = 0;
    int face_used[NFACE];
    double max_map_err = 0.0, max_resid = 0.0, sum_abs_fz = 0.0;
    double *bx0, *by0, *bz0;
    char path[256];

    ensure_dirs();
    if (setup_strip() != 0) {
        fprintf(stderr, "[P4.2] setup fail\n");
        return 1;
    }

    /* Far-field / FEM plane: no sphere with z <= 0 */
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_z[s] <= 0.0)
            pass_far = 0;
    }

    memset(face_used, 0, sizeof(face_used));
    for (s = 0; s < sphere_num; ++s) {
        int idx = pc_attach_project_nearest(s, face_n0, face_n1, face_n2, NFACE,
                                            K_ATTACH, 0.0);
        if (idx >= 0) {
            n_built++;
            if (pc_attach_face_id[idx] >= 0 && pc_attach_face_id[idx] < NFACE)
                face_used[pc_attach_face_id[idx]] = 1;
        }
    }
    for (i = 0; i < NFACE; ++i)
        if (face_used[i]) n_unique_faces++;

    pass_multi = (n_built == NSPHERE && n_unique_faces >= 4 && pc_attach_num == NSPHERE);

    write_scene_vtk(OUT "/vtk/frame_0000_build.vtk", 0);

    /* Mapping: translate entire FEM face; freeze w */
    bx0 = (double *)malloc(sizeof(double) * (size_t)pc_attach_num);
    by0 = (double *)malloc(sizeof(double) * (size_t)pc_attach_num);
    bz0 = (double *)malloc(sizeof(double) * (size_t)pc_attach_num);
    if (!bx0 || !by0 || !bz0) {
        fprintf(stderr, "[P4.2] oom\n");
        return 1;
    }
    for (i = 0; i < pc_attach_num; ++i) {
        bx0[i] = pc_attach_bx[i];
        by0[i] = pc_attach_by[i];
        bz0[i] = pc_attach_bz[i];
    }
    for (i = 0; i < node_num; ++i) {
        node_x[i] += 0.03;
        node_z[i] -= 0.01; /* "far FEM" motion */
    }
    pc_attach_mapping_update();
    pass_map = 1;
    for (i = 0; i < pc_attach_num; ++i) {
        double ex = fabs(pc_attach_bx[i] - (bx0[i] + 0.03));
        double ez = fabs(pc_attach_bz[i] - (bz0[i] - 0.01));
        if (ex > max_map_err) max_map_err = ex;
        if (ez > max_map_err) max_map_err = ez;
        if (ex > 1e-9 || ez > 1e-9 || fabs(pc_attach_by[i] - by0[i]) > 1e-9)
            pass_map = 0;
    }
    write_scene_vtk(OUT "/vtk/frame_0001_mapped.vtk", 1);

    /* Attachment + closure */
    for (s = 0; s < sphere_num; ++s)
        sphere_z[s] += 0.04;
    clear_forces();
    pc_attach_apply_force();
    {
        double fsx = 0, fsy = 0, fsz = 0;
        double fnx = 0, fny = 0, fnz = 0;
        for (s = 0; s < sphere_num; ++s) {
            fsx += sphere_fx[s]; fsy += sphere_fy[s]; fsz += sphere_fz[s];
            sum_abs_fz += fabs(sphere_fz[s]);
        }
        for (i = 0; i < node_num; ++i) {
            fnx += node_fx[i]; fny += node_fy[i]; fnz += node_fz[i];
        }
        max_resid = fabs(fsx + fnx) + fabs(fsy + fny) + fabs(fsz + fnz);
        pass_force = (sum_abs_fz > 1e-6);
        pass_close = (max_resid < 1e-8 * (1.0 + sum_abs_fz));
    }
    write_scene_vtk(OUT "/vtk/frame_0002_force.vtk", 2);

    pass_never = (bond_num == 0 &&
                  pc_attach_verify_never_broken() == 0) ? 1 : 0;
    for (i = 0; i < pc_attach_num; ++i) {
        if (pc_attach_fail_mode[i] != PC_ATTACH_FAIL_NEVER || !pc_attach_valid[i])
            pass_never = 0;
    }

    for (frame = 3; frame < N_FRAME; ++frame) {
        for (s = 0; s < sphere_num; ++s)
            sphere_z[s] += 0.0015;
        clear_forces();
        pc_attach_apply_force();
        for (i = 0; i < pc_attach_num; ++i)
            if (pc_attach_fail_mode[i] == PC_ATTACH_FAIL_NEVER)
                pc_attach_valid[i] = 1;
        sprintf(path, OUT "/vtk/frame_%04d.vtk", frame);
        write_scene_vtk(path, frame);
    }

    pass_all = pass_far && pass_multi && pass_map && pass_force &&
               pass_never && pass_close;

    fp = fopen(OUT "/report/gates.csv", "w");
    if (fp) {
        fprintf(fp, "gate,result\n");
        fprintf(fp, "FarFEM_no_sphere_in_plane,%s\n", pass_far ? "PASS" : "FAIL");
        fprintf(fp, "Multi_attach_build,%s\n", pass_multi ? "PASS" : "FAIL");
        fprintf(fp, "Mapping_all_B,%s\n", pass_map ? "PASS" : "FAIL");
        fprintf(fp, "Attachment_forces,%s\n", pass_force ? "PASS" : "FAIL");
        fprintf(fp, "NEVER_no_bond_break,%s\n", pass_never ? "PASS" : "FAIL");
        fprintf(fp, "Force_closure,%s\n", pass_close ? "PASS" : "FAIL");
        fprintf(fp, "Phase4.2_overall,%s\n", pass_all ? "PASS" : "FAIL");
        fclose(fp);
    }
    fp = fopen(OUT "/report/metrics.csv", "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "n_node,%d\n", node_num);
        fprintf(fp, "n_face,%d\n", NFACE);
        fprintf(fp, "n_sphere,%d\n", sphere_num);
        fprintf(fp, "n_attach,%d\n", pc_attach_num);
        fprintf(fp, "n_unique_faces,%d\n", n_unique_faces);
        fprintf(fp, "bond_num,%d\n", bond_num);
        fprintf(fp, "max_map_err,%.8e\n", max_map_err);
        fprintf(fp, "sum_abs_sphere_fz,%.8e\n", sum_abs_fz);
        fprintf(fp, "force_residual,%.8e\n", max_resid);
        fprintf(fp, "proto_pc_projection_enable,%d\n", proto_pc_projection_enable);
        fclose(fp);
    }
    fp = fopen(OUT "/report/report.txt", "w");
    if (fp) {
        fprintf(fp, "ADR027 Phase 4.2 — Strip far-FEM + multi-attach smoke\n");
        fprintf(fp, "Synthetic strip (NOT BR2 / NOT disk_br15).\n");
        fprintf(fp, "n_face=%d n_sphere=%d n_attach=%d unique_faces=%d bond_num=%d\n",
                NFACE, sphere_num, pc_attach_num, n_unique_faces, bond_num);
        fprintf(fp, "far=%s multi=%s map=%s force=%s never=%s close=%s\n",
                pass_far ? "PASS" : "FAIL",
                pass_multi ? "PASS" : "FAIL",
                pass_map ? "PASS" : "FAIL",
                pass_force ? "PASS" : "FAIL",
                pass_never ? "PASS" : "FAIL",
                pass_close ? "PASS" : "FAIL");
        fprintf(fp, "VTK: %s/vtk/\n", OUT);
        fprintf(fp, "Overall: %s\n", pass_all ? "PASS" : "FAIL");
        fclose(fp);
    }
    fp = fopen(OUT "/vtk/README.txt", "w");
    if (fp) {
        fprintf(fp, "cell_role: 1=FEM strip faces, 2=spheres, 3=anchors B, 4=attach lines\n");
        fprintf(fp, "Spheres exist only on DEM side (z>0); FEM plane has no spheres.\n");
        fclose(fp);
    }

    printf("[P4.2] attach=%d/%d faces_used=%d far=%s multi=%s map=%s force=%s never=%s close=%s | %s\n",
           pc_attach_num, NSPHERE, n_unique_faces,
           pass_far ? "PASS" : "FAIL",
           pass_multi ? "PASS" : "FAIL",
           pass_map ? "PASS" : "FAIL",
           pass_force ? "PASS" : "FAIL",
           pass_never ? "PASS" : "FAIL",
           pass_close ? "PASS" : "FAIL",
           pass_all ? "PASS" : "FAIL");

    free(bx0); free(by0); free(bz0);
    pc_attach_shutdown();
    prototype_finalize();
    return pass_all ? 0 : 2;
}
