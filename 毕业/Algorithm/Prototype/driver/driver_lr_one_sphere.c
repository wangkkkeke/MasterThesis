/*
 * Exact geometry the user asked for:
 *   Left  : 1 tet + 1 CONSTRAINED (Proxy) sphere at centroid
 *   Middle: 1 FREE sphere (no tet)
 *   Right : 1 tet + 1 CONSTRAINED (Proxy) sphere at centroid
 * Total: 2 tets, 3 spheres.
 */
#include <stdio.h>
#include <stdlib.h>

#include "proto_api.h"
#include "vtk_detail.h"

static double *g_x0, *g_y0, *g_z0;

static void set_node(int id, double x, double y, double z)
{
    node_x[id] = x;
    node_y[id] = y;
    node_z[id] = z;
    node_vx[id] = node_vy[id] = node_vz[id] = 0.0;
    node_fx[id] = node_fy[id] = node_fz[id] = 0.0;
    node_mass[id] = 0.0;
}

static void add_one_tet(int n1, int n2, int n3, int n4)
{
    int t = tet_num;
    tet_node1[t] = n1;
    tet_node2[t] = n2;
    tet_node3[t] = n3;
    tet_node4[t] = n4;
    tet_region[t] = REGION_FEM;
    tet_num = t + 1;
}

static void bind_proxy_at_tet(int sid, int tid, double R)
{
    int n1 = tet_node1[tid], n2 = tet_node2[tid];
    int n3 = tet_node3[tid], n4 = tet_node4[tid];
    double cx = 0.25 * (node_x[n1] + node_x[n2] + node_x[n3] + node_x[n4]);
    double cy = 0.25 * (node_y[n1] + node_y[n2] + node_y[n3] + node_y[n4]);
    double cz = 0.25 * (node_z[n1] + node_z[n2] + node_z[n3] + node_z[n4]);
    double N1, N2, N3, N4;

    sphere_x[sid] = cx;
    sphere_y[sid] = cy;
    sphere_z[sid] = cz;
    sphere_vx[sid] = sphere_vy[sid] = sphere_vz[sid] = 0.0;
    sphere_ax[sid] = sphere_ay[sid] = sphere_az[sid] = 0.0;
    sphere_fx[sid] = sphere_fy[sid] = sphere_fz[sid] = 0.0;
    sphere_radius[sid] = R;
    sphere_mass[sid] = 1.0;
    sphere_hostTet[sid] = tid;
    sphere_region[sid] = REGION_FEM;
    sphere_motion_mode[sid] = MOTION_PROXY;
    barycentric(cx, cy, cz,
                node_x[n1], node_y[n1], node_z[n1],
                node_x[n2], node_y[n2], node_z[n2],
                node_x[n3], node_y[n3], node_z[n3],
                node_x[n4], node_y[n4], node_z[n4],
                &N1, &N2, &N3, &N4);
    sphere_N1[sid] = N1;
    sphere_N2[sid] = N2;
    sphere_N3[sid] = N3;
    sphere_N4[sid] = N4;
}

int main(void)
{
    const double R = 0.08;
    int i;
    int ok;

    printf("[Demo] Left 1 tet+1 sphere | Mid 1 free sphere | Right 1 tet+1 sphere\n");

#ifdef _WIN32
    system("if not exist output mkdir output");
#else
    system("mkdir -p output");
#endif

    if (prototype_initialize(16, 4, 8, 8) != 0) {
        return 1;
    }

    /* 8 nodes: left tet (0-3), right tet (4-7) */
    node_num = 8;
    tet_num = 0;

    /* Left tet in x~[0,1] */
    set_node(0, 0.0, 0.0, 0.0);
    set_node(1, 1.0, 0.0, 0.0);
    set_node(2, 0.0, 1.0, 0.0);
    set_node(3, 0.0, 0.0, 1.0);
    add_one_tet(0, 1, 2, 3);

    /* Right tet in x~[2,3] */
    set_node(4, 2.0, 0.0, 0.0);
    set_node(5, 3.0, 0.0, 0.0);
    set_node(6, 2.0, 1.0, 0.0);
    set_node(7, 2.0, 0.0, 1.0);
    add_one_tet(4, 5, 6, 7);

    g_x0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    for (i = 0; i < node_num; ++i) {
        g_x0[i] = node_x[i];
        g_y0[i] = node_y[i];
        g_z0[i] = node_z[i];
    }

    sphere_num = 3;
    /* sphere 0 <-> left tet 0 */
    bind_proxy_at_tet(0, 0, R);
    /* sphere 1: middle FREE, no host tet */
    sphere_x[1] = 1.5;
    sphere_y[1] = 0.25;
    sphere_z[1] = 0.25;
    sphere_vx[1] = sphere_vy[1] = sphere_vz[1] = 0.0;
    sphere_ax[1] = sphere_ay[1] = sphere_az[1] = 0.0;
    sphere_fx[1] = sphere_fy[1] = sphere_fz[1] = 0.0;
    sphere_radius[1] = R;
    sphere_mass[1] = 1.0;
    sphere_hostTet[1] = -1;
    sphere_N1[1] = sphere_N2[1] = sphere_N3[1] = sphere_N4[1] = 0.0;
    sphere_region[1] = REGION_DEM;
    sphere_motion_mode[1] = MOTION_FREE;
    /* sphere 2 <-> right tet 1 */
    bind_proxy_at_tet(2, 1, R);

    /* Two interface bonds: left Proxy--mid Free, mid Free--right Proxy */
    bond_num = 2;
    bond_sphereA[0] = 0; bond_sphereB[0] = 1;
    bond_sphereA[1] = 1; bond_sphereB[1] = 2;
    bond_kn[0] = bond_kn[1] = 1.0e3;
    bond_ks[0] = bond_ks[1] = 0.0;
    if (bond_create() != 0) {
        prototype_finalize();
        return 1;
    }

    printf("[Demo] tets=%d (expect 2) spheres=%d (expect 3: Proxy,Free,Proxy)\n",
           tet_num, sphere_num);
    printf("[Demo] modes: %d %d %d  (0=Proxy,1=Free) hosts: %d %d %d\n",
           sphere_motion_mode[0], sphere_motion_mode[1], sphere_motion_mode[2],
           sphere_hostTet[0], sphere_hostTet[1], sphere_hostTet[2]);

    vtk_write_all_detail("output/two_tet_one_mid", g_x0, g_y0, g_z0);

    printf("[Demo] VTK:\n");
    printf("  output/two_tet_one_mid_mesh_active.vtk   (exactly 2 tets)\n");
    printf("  output/two_tet_one_mid_spheres.vtk       (3 spheres: blue/red/blue)\n");
    printf("  output/two_tet_one_mid_bonds.vtk         (2 bonds)\n");

    ok = (tet_num == 2 && sphere_num == 3 &&
          sphere_motion_mode[0] == MOTION_PROXY &&
          sphere_motion_mode[1] == MOTION_FREE &&
          sphere_motion_mode[2] == MOTION_PROXY);
    printf(ok ? "[Demo] EXPORT_OK\n" : "[Demo] FAIL count/mode\n");
    prototype_finalize();
    return ok ? 0 : 1;
}
