/*
 * Demo: 1 Tet <-> 1 Particle symbiotic beam (VTK look)
 *
 * Whole beam starts as tet + particle (bound at tet centroid).
 * Middle band: tet "inactive" (tet_region=DEM) -> particle FREE.
 * Sides: tet active (FEM) -> particle CONSTRAINED/PROXY.
 *
 * This is a visualization / topology demo of mentor model, not full fracture solver.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "vtk_detail.h"

static double *g_x0, *g_y0, *g_z0;

static void add_hex_tets(int n000, int n100, int n110, int n010,
                         int n001, int n101, int n111, int n011)
{
    int t = tet_num;
    int loc[8];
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

static int build_full_beam(int nx, int ny, int nz, double L, double W, double H)
{
    int ix, iy, iz;
    int nxp = nx + 1, nyp = ny + 1, nzp = nz + 1;
    double dx = L / (double)nx, dy = W / (double)ny, dz = H / (double)nz;

    node_num = nxp * nyp * nzp;
    tet_num = 0;
    for (iz = 0; iz < nzp; ++iz) {
        for (iy = 0; iy < nyp; ++iy) {
            for (ix = 0; ix < nxp; ++ix) {
                int id = ix + nxp * (iy + nyp * iz);
                node_x[id] = dx * (double)ix;
                node_y[id] = -0.5 * W + dy * (double)iy;
                node_z[id] = -0.5 * H + dz * (double)iz;
                node_vx[id] = node_vy[id] = node_vz[id] = 0.0;
                node_fx[id] = node_fy[id] = node_fz[id] = 0.0;
                node_mass[id] = 0.0;
            }
        }
    }
    for (iz = 0; iz < nz; ++iz) {
        for (iy = 0; iy < ny; ++iy) {
            for (ix = 0; ix < nx; ++ix) {
                int n000 = ix + nxp * (iy + nyp * iz);
                int n100 = (ix + 1) + nxp * (iy + nyp * iz);
                int n010 = ix + nxp * ((iy + 1) + nyp * iz);
                int n110 = (ix + 1) + nxp * ((iy + 1) + nyp * iz);
                int n001 = ix + nxp * (iy + nyp * (iz + 1));
                int n101 = (ix + 1) + nxp * (iy + nyp * (iz + 1));
                int n011 = ix + nxp * ((iy + 1) + nyp * (iz + 1));
                int n111 = (ix + 1) + nxp * ((iy + 1) + nyp * (iz + 1));
                add_hex_tets(n000, n100, n110, n010, n001, n101, n111, n011);
            }
        }
    }
    printf("[Demo] full beam nodes=%d tets=%d\n", node_num, tet_num);
    return 0;
}

/* 1 tet -> 1 particle at centroid, bound by tet_id == sphere_id */
static int generate_particle_per_tet(double radius, double mass)
{
    int t;
    if (tet_num > proto_cap_sphere) {
        fprintf(stderr, "[Demo] tet_num exceeds sphere cap\n");
        return -1;
    }
    sphere_num = tet_num;
    for (t = 0; t < tet_num; ++t) {
        int n1 = tet_node1[t], n2 = tet_node2[t], n3 = tet_node3[t], n4 = tet_node4[t];
        double cx = 0.25 * (node_x[n1] + node_x[n2] + node_x[n3] + node_x[n4]);
        double cy = 0.25 * (node_y[n1] + node_y[n2] + node_y[n3] + node_y[n4]);
        double cz = 0.25 * (node_z[n1] + node_z[n2] + node_z[n3] + node_z[n4]);
        double N1, N2, N3, N4;

        sphere_x[t] = cx;
        sphere_y[t] = cy;
        sphere_z[t] = cz;
        sphere_vx[t] = sphere_vy[t] = sphere_vz[t] = 0.0;
        sphere_ax[t] = sphere_ay[t] = sphere_az[t] = 0.0;
        sphere_fx[t] = sphere_fy[t] = sphere_fz[t] = 0.0;
        sphere_radius[t] = radius;
        sphere_mass[t] = mass;
        sphere_hostTet[t] = t; /* 1-to-1 bind */
        sphere_region[t] = REGION_UNSET;
        sphere_motion_mode[t] = MOTION_UNSET;

        barycentric(cx, cy, cz,
                    node_x[n1], node_y[n1], node_z[n1],
                    node_x[n2], node_y[n2], node_z[n2],
                    node_x[n3], node_y[n3], node_z[n3],
                    node_x[n4], node_y[n4], node_z[n4],
                    &N1, &N2, &N3, &N4);
        sphere_N1[t] = N1;
        sphere_N2[t] = N2;
        sphere_N3[t] = N3;
        sphere_N4[t] = N4;
    }
    printf("[Demo] 1-to-1 particles: sphere_num=%d (= tet_num)\n", sphere_num);
    return 0;
}

/* Fracture band: deactivate tets whose centroid x in (x0,x1) */
static void deactivate_fracture_band(double x0, double x1)
{
    int t, n_dead = 0;
    for (t = 0; t < tet_num; ++t) {
        int n1 = tet_node1[t], n2 = tet_node2[t], n3 = tet_node3[t], n4 = tet_node4[t];
        double cx = 0.25 * (node_x[n1] + node_x[n2] + node_x[n3] + node_x[n4]);
        if (cx > x0 && cx < x1) {
            tet_region[t] = REGION_DEM; /* inactive FEM <=> DEM/FREE zone */
            n_dead++;
        } else {
            tet_region[t] = REGION_FEM;
        }
    }
    printf("[Demo] fracture band (%.3f,%.3f): inactive_tets=%d active_tets=%d\n",
           x0, x1, n_dead, tet_num - n_dead);
}

static int count_mode(int mode)
{
    int i, n = 0;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] == mode) {
            n++;
        }
    }
    return n;
}

static int count_active_bonds(void)
{
    int b, n = 0;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] == BOND_ACTIVE) {
            n++;
        }
    }
    return n;
}

int main(void)
{
    const double L = 0.20;
    const double W = 0.04;
    const double H = 0.04;
    const double x_frac0 = 0.08;
    const double x_frac1 = 0.12;
    int nx = 10, ny = 2, nz = 2; /* 10*2*2*5 = 200 tets = 200 particles */
    double dx, R, mass;
    int i, n_proxy, n_free;

    printf("[Demo] 1 Tet : 1 Particle symbiotic look\n");
    printf("[Demo] ParaView: open *_mesh_active + *_spheres + *_bonds\n");

#ifdef _WIN32
    system("if not exist output mkdir output");
#else
    system("mkdir -p output");
#endif

    if (prototype_initialize(2048, 4096, 4096, 65536) != 0) {
        return 1;
    }
    if (build_full_beam(nx, ny, nz, L, W, H) != 0) {
        prototype_finalize();
        return 1;
    }

    g_x0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    for (i = 0; i < node_num; ++i) {
        g_x0[i] = node_x[i];
        g_y0[i] = node_y[i];
        g_z0[i] = node_z[i];
    }

    dx = L / (double)nx;
    R = 0.25 * dx; /* glyph size: smaller than element */
    if (R > 0.25 * W / ny) {
        R = 0.25 * W / (double)ny;
    }
    mass = 1.0;
    if (generate_particle_per_tet(R, mass) != 0) {
        prototype_finalize();
        return 1;
    }

    /* BEFORE fracture: all FEM — dump intact state */
    for (i = 0; i < tet_num; ++i) {
        tet_region[i] = REGION_FEM;
    }
    sphere_classify();
    proto_bond_rcut = 1.35 * dx; /* neighbor tets' particles */
    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) {
        prototype_finalize();
        return 1;
    }
    vtk_write_all_detail("output/onetone_intact", g_x0, g_y0, g_z0);
    printf("[Demo] intact: proxy=%d free=%d bonds=%d active=%d\n",
           count_mode(MOTION_PROXY), count_mode(MOTION_FREE),
           bond_num, count_active_bonds());

    /* AFTER fracture band deactivation */
    deactivate_fracture_band(x_frac0, x_frac1);
    sphere_classify(); /* tet_region -> motion_mode */
    /* rebuild bond active flags from new modes */
    if (bond_create() != 0) {
        prototype_finalize();
        return 1;
    }
    n_proxy = count_mode(MOTION_PROXY);
    n_free = count_mode(MOTION_FREE);
    vtk_write_all_detail("output/onetone_fracture", g_x0, g_y0, g_z0);

    printf("[Demo] fracture: proxy=%d free=%d bonds=%d active=%d\n",
           n_proxy, n_free, bond_num, count_active_bonds());
    printf("[Demo] VTK files:\n");
    printf("  output/onetone_fracture_mesh.vtk        (all tets, tet_active=0/1)\n");
    printf("  output/onetone_fracture_mesh_active.vtk (only live FEM tets)\n");
    printf("  output/onetone_fracture_spheres.vtk     (blue=CONSTRAINED, red=FREE)\n");
    printf("  output/onetone_fracture_bonds.vtk       (active bonds in crack band)\n");
    printf("[Demo] ParaView: Glyph spheres by radius; color by motion_mode or rgb\n");

    if (sphere_num != tet_num || n_free < 1 || n_proxy < 1) {
        printf("[Demo] FAIL topology check\n");
        prototype_finalize();
        return 1;
    }
    printf("[Demo] EXPORT_OK 1-to-1 look ready\n");
    prototype_finalize();
    return 0;
}
