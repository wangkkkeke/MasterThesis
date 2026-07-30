#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "vtk_detail.h"

static int bond_pair_type(int a, int b)
{
    /* 0=Proxy-Proxy, 1=Proxy-Free, 2=Free-Free, -1=other */
    int ma = sphere_motion_mode[a];
    int mb = sphere_motion_mode[b];
    if (ma == MOTION_PROXY && mb == MOTION_PROXY) {
        return 0;
    }
    if ((ma == MOTION_PROXY && mb == MOTION_FREE) ||
        (ma == MOTION_FREE && mb == MOTION_PROXY)) {
        return 1;
    }
    if (ma == MOTION_FREE && mb == MOTION_FREE) {
        return 2;
    }
    return -1;
}

int vtk_write_mesh(const char *path,
                   const double *x0, const double *y0, const double *z0)
{
    FILE *fp;
    int i;

    if (!path) {
        return -1;
    }
    fp = fopen(path, "w");
    if (!fp) {
        return -1;
    }

    fprintf(fp, "# vtk DataFile Version 3.0\n");
    fprintf(fp, "Symbiotic FEM mesh (tets)\n");
    fprintf(fp, "ASCII\n");
    fprintf(fp, "DATASET UNSTRUCTURED_GRID\n");

    fprintf(fp, "POINTS %d double\n", node_num);
    for (i = 0; i < node_num; ++i) {
        fprintf(fp, "%.8e %.8e %.8e\n", node_x[i], node_y[i], node_z[i]);
    }

    fprintf(fp, "CELLS %d %d\n", tet_num, tet_num * 5);
    for (i = 0; i < tet_num; ++i) {
        fprintf(fp, "4 %d %d %d %d\n",
                tet_node1[i], tet_node2[i], tet_node3[i], tet_node4[i]);
    }
    fprintf(fp, "CELL_TYPES %d\n", tet_num);
    for (i = 0; i < tet_num; ++i) {
        fprintf(fp, "10\n");
    }

    fprintf(fp, "CELL_DATA %d\n", tet_num);
    fprintf(fp, "SCALARS tet_region int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < tet_num; ++i) {
        fprintf(fp, "%d\n", tet_region[i]);
    }
    fprintf(fp, "SCALARS tet_active int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < tet_num; ++i) {
        fprintf(fp, "%d\n", (tet_region[i] == REGION_FEM) ? 1 : 0);
    }
    fprintf(fp, "SCALARS particle_id int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < tet_num; ++i) {
        /* 1 tet : 1 particle binding (particle_id == tet_id in 1-to-1 model) */
        fprintf(fp, "%d\n", i);
    }
    fprintf(fp, "SCALARS tet_id int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < tet_num; ++i) {
        fprintf(fp, "%d\n", i);
    }

    fprintf(fp, "POINT_DATA %d\n", node_num);
    fprintf(fp, "VECTORS displacement double\n");
    for (i = 0; i < node_num; ++i) {
        double ux = x0 ? (node_x[i] - x0[i]) : 0.0;
        double uy = y0 ? (node_y[i] - y0[i]) : 0.0;
        double uz = z0 ? (node_z[i] - z0[i]) : 0.0;
        fprintf(fp, "%.8e %.8e %.8e\n", ux, uy, uz);
    }
    fprintf(fp, "VECTORS velocity double\n");
    for (i = 0; i < node_num; ++i) {
        fprintf(fp, "%.8e %.8e %.8e\n", node_vx[i], node_vy[i], node_vz[i]);
    }
    fprintf(fp, "VECTORS force double\n");
    for (i = 0; i < node_num; ++i) {
        fprintf(fp, "%.8e %.8e %.8e\n", node_fx[i], node_fy[i], node_fz[i]);
    }
    fprintf(fp, "SCALARS mass double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < node_num; ++i) {
        fprintf(fp, "%.8e\n", node_mass[i]);
    }
    fprintf(fp, "SCALARS node_id int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < node_num; ++i) {
        fprintf(fp, "%d\n", i);
    }

    fclose(fp);
    printf("[VTK] wrote %s (mesh)\n", path);
    return 0;
}

int vtk_write_mesh_active(const char *path,
                          const double *x0, const double *y0, const double *z0)
{
    FILE *fp;
    int i, n_act = 0;

    if (!path) {
        return -1;
    }
    for (i = 0; i < tet_num; ++i) {
        if (tet_region[i] == REGION_FEM) {
            n_act++;
        }
    }
    fp = fopen(path, "w");
    if (!fp) {
        return -1;
    }

    fprintf(fp, "# vtk DataFile Version 3.0\n");
    fprintf(fp, "Active FEM tets only (fracture tets hidden)\n");
    fprintf(fp, "ASCII\n");
    fprintf(fp, "DATASET UNSTRUCTURED_GRID\n");
    fprintf(fp, "POINTS %d double\n", node_num);
    for (i = 0; i < node_num; ++i) {
        fprintf(fp, "%.8e %.8e %.8e\n", node_x[i], node_y[i], node_z[i]);
    }
    fprintf(fp, "CELLS %d %d\n", n_act, n_act * 5);
    for (i = 0; i < tet_num; ++i) {
        if (tet_region[i] != REGION_FEM) {
            continue;
        }
        fprintf(fp, "4 %d %d %d %d\n",
                tet_node1[i], tet_node2[i], tet_node3[i], tet_node4[i]);
    }
    fprintf(fp, "CELL_TYPES %d\n", n_act);
    for (i = 0; i < n_act; ++i) {
        fprintf(fp, "10\n");
    }
    fprintf(fp, "CELL_DATA %d\n", n_act);
    fprintf(fp, "SCALARS tet_id int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < tet_num; ++i) {
        if (tet_region[i] == REGION_FEM) {
            fprintf(fp, "%d\n", i);
        }
    }
    fprintf(fp, "SCALARS particle_id int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < tet_num; ++i) {
        if (tet_region[i] == REGION_FEM) {
            fprintf(fp, "%d\n", i);
        }
    }
    fprintf(fp, "POINT_DATA %d\n", node_num);
    fprintf(fp, "VECTORS displacement double\n");
    for (i = 0; i < node_num; ++i) {
        fprintf(fp, "%.8e %.8e %.8e\n",
                x0 ? node_x[i] - x0[i] : 0.0,
                y0 ? node_y[i] - y0[i] : 0.0,
                z0 ? node_z[i] - z0[i] : 0.0);
    }
    fclose(fp);
    printf("[VTK] wrote %s (mesh_active n=%d)\n", path, n_act);
    return 0;
}

int vtk_write_spheres(const char *path)
{
    FILE *fp;
    int i;

    if (!path) {
        return -1;
    }
    fp = fopen(path, "w");
    if (!fp) {
        return -1;
    }

    fprintf(fp, "# vtk DataFile Version 3.0\n");
    fprintf(fp, "Symbiotic spheres (glyph by radius)\n");
    fprintf(fp, "ASCII\n");
    fprintf(fp, "DATASET UNSTRUCTURED_GRID\n");

    fprintf(fp, "POINTS %d double\n", sphere_num);
    for (i = 0; i < sphere_num; ++i) {
        fprintf(fp, "%.8e %.8e %.8e\n", sphere_x[i], sphere_y[i], sphere_z[i]);
    }

    /* Vertex cells so ParaView can Glyph */
    fprintf(fp, "CELLS %d %d\n", sphere_num, sphere_num * 2);
    for (i = 0; i < sphere_num; ++i) {
        fprintf(fp, "1 %d\n", i);
    }
    fprintf(fp, "CELL_TYPES %d\n", sphere_num);
    for (i = 0; i < sphere_num; ++i) {
        fprintf(fp, "1\n"); /* VTK_VERTEX */
    }

    fprintf(fp, "POINT_DATA %d\n", sphere_num);
    fprintf(fp, "SCALARS radius double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < sphere_num; ++i) {
        fprintf(fp, "%.8e\n", sphere_radius[i]);
    }
    fprintf(fp, "SCALARS mass double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < sphere_num; ++i) {
        fprintf(fp, "%.8e\n", sphere_mass[i]);
    }
    fprintf(fp, "SCALARS motion_mode int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < sphere_num; ++i) {
        fprintf(fp, "%d\n", sphere_motion_mode[i]);
    }
    fprintf(fp, "SCALARS region int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < sphere_num; ++i) {
        fprintf(fp, "%d\n", sphere_region[i]);
    }
    fprintf(fp, "SCALARS hostTet int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < sphere_num; ++i) {
        fprintf(fp, "%d\n", sphere_hostTet[i]);
    }
    /* Alias: host_id == sphere_hostTet (HOST_INVALID until Point-in-Tet) */
    fprintf(fp, "SCALARS host_id int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < sphere_num; ++i) {
        fprintf(fp, "%d\n", sphere_hostTet[i]);
    }
    fprintf(fp, "SCALARS tet_id int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < sphere_num; ++i) {
        fprintf(fp, "%d\n", sphere_hostTet[i]); /* 1-to-1: same as bound tet */
    }
    fprintf(fp, "SCALARS sphere_id int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < sphere_num; ++i) {
        fprintf(fp, "%d\n", i);
    }
    fprintf(fp, "COLOR_SCALARS rgb 3\n");
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] == MOTION_PROXY) {
            fprintf(fp, "0.0 0.35 1.0\n");
        } else if (sphere_motion_mode[i] == MOTION_FREE) {
            fprintf(fp, "1.0 0.15 0.1\n");
        } else {
            fprintf(fp, "0.5 0.5 0.5\n");
        }
    }
    fprintf(fp, "VECTORS velocity double\n");
    for (i = 0; i < sphere_num; ++i) {
        fprintf(fp, "%.8e %.8e %.8e\n",
                sphere_vx[i], sphere_vy[i], sphere_vz[i]);
    }
    fprintf(fp, "VECTORS force double\n");
    for (i = 0; i < sphere_num; ++i) {
        fprintf(fp, "%.8e %.8e %.8e\n",
                sphere_fx[i], sphere_fy[i], sphere_fz[i]);
    }
    fprintf(fp, "VECTORS shape_N123 double\n");
    for (i = 0; i < sphere_num; ++i) {
        fprintf(fp, "%.8e %.8e %.8e\n",
                sphere_N1[i], sphere_N2[i], sphere_N3[i]);
    }
    fprintf(fp, "SCALARS shape_N4 double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < sphere_num; ++i) {
        fprintf(fp, "%.8e\n", sphere_N4[i]);
    }

    fclose(fp);
    printf("[VTK] wrote %s (spheres)\n", path);
    return 0;
}

int vtk_write_spheres_mesh(const char *path, int nlat, int nlon)
{
    const double PI = 3.14159265358979323846;
    FILE *fp;
    int i, ilat, ilon, k;
    int pts_per_sphere, tris_per_sphere, total_pts, total_tris, base;

    if (!path) {
        return -1;
    }
    if (nlat <= 0) nlat = 4;
    if (nlon <= 2) nlon = 6;
    pts_per_sphere = (nlat + 1) * nlon;
    tris_per_sphere = nlat * nlon * 2;
    total_pts = sphere_num * pts_per_sphere;
    total_tris = sphere_num * tris_per_sphere;

    fp = fopen(path, "w");
    if (!fp) {
        return -1;
    }

    fprintf(fp, "# vtk DataFile Version 3.0\n");
    fprintf(fp, "Symbiotic spheres (real triangulated sphere geometry)\n");
    fprintf(fp, "ASCII\n");
    fprintf(fp, "DATASET UNSTRUCTURED_GRID\n");

    fprintf(fp, "POINTS %d double\n", total_pts);
    for (i = 0; i < sphere_num; ++i) {
        double cx = sphere_x[i], cy = sphere_y[i], cz = sphere_z[i], R = sphere_radius[i];
        for (ilat = 0; ilat <= nlat; ++ilat) {
            double theta = PI * (double)ilat / (double)nlat;
            double st = sin(theta), ct = cos(theta);
            for (ilon = 0; ilon < nlon; ++ilon) {
                double phi = 2.0 * PI * (double)ilon / (double)nlon;
                fprintf(fp, "%.6e %.6e %.6e\n",
                        cx + R * st * cos(phi), cy + R * st * sin(phi), cz + R * ct);
            }
        }
    }

    fprintf(fp, "CELLS %d %d\n", total_tris, total_tris * 4);
    for (i = 0; i < sphere_num; ++i) {
        base = i * pts_per_sphere;
        for (ilat = 0; ilat < nlat; ++ilat) {
            for (ilon = 0; ilon < nlon; ++ilon) {
                int ilon2 = (ilon + 1) % nlon;
                int a = base + ilat * nlon + ilon;
                int b = base + ilat * nlon + ilon2;
                int c = base + (ilat + 1) * nlon + ilon2;
                int d = base + (ilat + 1) * nlon + ilon;
                fprintf(fp, "3 %d %d %d\n", a, b, c);
                fprintf(fp, "3 %d %d %d\n", a, c, d);
            }
        }
    }
    fprintf(fp, "CELL_TYPES %d\n", total_tris);
    for (i = 0; i < total_tris; ++i) {
        fprintf(fp, "5\n"); /* VTK_TRIANGLE */
    }

    fprintf(fp, "CELL_DATA %d\n", total_tris);
    fprintf(fp, "SCALARS motion_mode int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < sphere_num; ++i) {
        for (k = 0; k < tris_per_sphere; ++k) fprintf(fp, "%d\n", sphere_motion_mode[i]);
    }
    fprintf(fp, "SCALARS sphere_id int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < sphere_num; ++i) {
        for (k = 0; k < tris_per_sphere; ++k) fprintf(fp, "%d\n", i);
    }
    fprintf(fp, "SCALARS region int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < sphere_num; ++i) {
        for (k = 0; k < tris_per_sphere; ++k) fprintf(fp, "%d\n", sphere_region[i]);
    }

    fclose(fp);
    printf("[VTK] wrote %s (spheres_mesh n=%d tris=%d)\n", path, sphere_num, total_tris);
    return 0;
}

int vtk_write_mesh_region(const char *path, const int *tet_phys_id,
                          const double *x0, const double *y0, const double *z0)
{
    FILE *fp;
    int i;

    if (!path) {
        return -1;
    }
    fp = fopen(path, "w");
    if (!fp) {
        return -1;
    }

    fprintf(fp, "# vtk DataFile Version 3.0\n");
    fprintf(fp, "Symbiotic FEM mesh (tets, colored by sub-region)\n");
    fprintf(fp, "ASCII\n");
    fprintf(fp, "DATASET UNSTRUCTURED_GRID\n");

    fprintf(fp, "POINTS %d double\n", node_num);
    for (i = 0; i < node_num; ++i) {
        fprintf(fp, "%.8e %.8e %.8e\n", node_x[i], node_y[i], node_z[i]);
    }

    fprintf(fp, "CELLS %d %d\n", tet_num, tet_num * 5);
    for (i = 0; i < tet_num; ++i) {
        fprintf(fp, "4 %d %d %d %d\n",
                tet_node1[i], tet_node2[i], tet_node3[i], tet_node4[i]);
    }
    fprintf(fp, "CELL_TYPES %d\n", tet_num);
    for (i = 0; i < tet_num; ++i) {
        fprintf(fp, "10\n");
    }

    fprintf(fp, "CELL_DATA %d\n", tet_num);
    fprintf(fp, "SCALARS physical_id int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < tet_num; ++i) {
        fprintf(fp, "%d\n", tet_phys_id ? tet_phys_id[i] : 0);
    }
    fprintf(fp, "SCALARS tet_region int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < tet_num; ++i) {
        fprintf(fp, "%d\n", tet_region[i]);
    }
    fprintf(fp, "SCALARS tet_id int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < tet_num; ++i) {
        fprintf(fp, "%d\n", i);
    }

    fprintf(fp, "POINT_DATA %d\n", node_num);
    fprintf(fp, "VECTORS displacement double\n");
    for (i = 0; i < node_num; ++i) {
        fprintf(fp, "%.8e %.8e %.8e\n",
                x0 ? node_x[i] - x0[i] : 0.0,
                y0 ? node_y[i] - y0[i] : 0.0,
                z0 ? node_z[i] - z0[i] : 0.0);
    }
    fprintf(fp, "VECTORS force double\n");
    for (i = 0; i < node_num; ++i) {
        fprintf(fp, "%.8e %.8e %.8e\n", node_fx[i], node_fy[i], node_fz[i]);
    }
    fprintf(fp, "SCALARS mass double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < node_num; ++i) {
        fprintf(fp, "%.8e\n", node_mass[i]);
    }

    fclose(fp);
    printf("[VTK] wrote %s (mesh_region)\n", path);
    return 0;
}

int vtk_write_fem_stress(const char *path,
                         const double *sxx, const double *syy, const double *sxy,
                         const int *tet_phys_id,
                         const double *x0, const double *y0, const double *z0)
{
    FILE *fp;
    int i;

    if (!path || !sxx || !syy) {
        return -1;
    }
    fp = fopen(path, "w");
    if (!fp) {
        return -1;
    }

    fprintf(fp, "# vtk DataFile Version 3.0\n");
    fprintf(fp, "Symbiotic FEM stress (cell Voigt)\n");
    fprintf(fp, "ASCII\n");
    fprintf(fp, "DATASET UNSTRUCTURED_GRID\n");

    fprintf(fp, "POINTS %d double\n", node_num);
    for (i = 0; i < node_num; ++i) {
        fprintf(fp, "%.8e %.8e %.8e\n", node_x[i], node_y[i], node_z[i]);
    }

    fprintf(fp, "CELLS %d %d\n", tet_num, tet_num * 5);
    for (i = 0; i < tet_num; ++i) {
        fprintf(fp, "4 %d %d %d %d\n",
                tet_node1[i], tet_node2[i], tet_node3[i], tet_node4[i]);
    }
    fprintf(fp, "CELL_TYPES %d\n", tet_num);
    for (i = 0; i < tet_num; ++i) {
        fprintf(fp, "10\n");
    }

    fprintf(fp, "CELL_DATA %d\n", tet_num);
    if (tet_phys_id) {
        fprintf(fp, "SCALARS physical_id int 1\nLOOKUP_TABLE default\n");
        for (i = 0; i < tet_num; ++i) {
            fprintf(fp, "%d\n", tet_phys_id[i]);
        }
    }
    fprintf(fp, "SCALARS sigma_xx double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < tet_num; ++i) {
        fprintf(fp, "%.8e\n", sxx[i]);
    }
    fprintf(fp, "SCALARS sigma_yy double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < tet_num; ++i) {
        fprintf(fp, "%.8e\n", syy[i]);
    }
    if (sxy) {
        fprintf(fp, "SCALARS sigma_xy double 1\nLOOKUP_TABLE default\n");
        for (i = 0; i < tet_num; ++i) {
            fprintf(fp, "%.8e\n", sxy[i]);
        }
    }

    if (x0 && y0 && z0) {
        fprintf(fp, "POINT_DATA %d\n", node_num);
        fprintf(fp, "VECTORS displacement double\n");
        for (i = 0; i < node_num; ++i) {
            fprintf(fp, "%.8e %.8e %.8e\n",
                    node_x[i] - x0[i],
                    node_y[i] - y0[i],
                    node_z[i] - z0[i]);
        }
    }

    fclose(fp);
    printf("[VTK] wrote %s (fem_stress)\n", path);
    return 0;
}

int vtk_write_bonds(const char *path)
{
    FILE *fp;
    int i, a, b, n_out = 0;
    double dx, dy, dz, L;

    if (!path) {
        return -1;
    }
    fp = fopen(path, "w");
    if (!fp) {
        return -1;
    }

    /* Visualization policy (O2): only ACTIVE bonds — BROKEN disappear
     * from Bond_*.vtk (Crack_*.vtk still carries broken-bond path). */
    for (i = 0; i < bond_num; ++i) {
        if (bond_active[i] == BOND_ACTIVE) n_out++;
    }

    fprintf(fp, "# vtk DataFile Version 3.0\n");
    fprintf(fp, "Symbiotic bonds (ACTIVE only; BROKEN omitted)\n");
    fprintf(fp, "ASCII\n");
    fprintf(fp, "DATASET UNSTRUCTURED_GRID\n");

    /* Unique points = spheres; lines reference sphere indices */
    fprintf(fp, "POINTS %d double\n", sphere_num);
    for (i = 0; i < sphere_num; ++i) {
        fprintf(fp, "%.8e %.8e %.8e\n", sphere_x[i], sphere_y[i], sphere_z[i]);
    }

    fprintf(fp, "CELLS %d %d\n", n_out, n_out * 3);
    for (i = 0; i < bond_num; ++i) {
        if (bond_active[i] != BOND_ACTIVE) continue;
        fprintf(fp, "2 %d %d\n", bond_sphereA[i], bond_sphereB[i]);
    }
    fprintf(fp, "CELL_TYPES %d\n", n_out);
    for (i = 0; i < n_out; ++i) {
        fprintf(fp, "3\n");
    }

    fprintf(fp, "CELL_DATA %d\n", n_out);
    /* Remaining cells are ACTIVE by construction */
    fprintf(fp, "SCALARS BondState int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < bond_num; ++i) {
        if (bond_active[i] != BOND_ACTIVE) continue;
        fprintf(fp, "%d\n", BONDSTATE_ACTIVE);
    }
    fprintf(fp, "SCALARS bond_active int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < bond_num; ++i) {
        if (bond_active[i] != BOND_ACTIVE) continue;
        fprintf(fp, "%d\n", (int)bond_active[i]);
    }
    fprintf(fp, "SCALARS bond_pair_type int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < bond_num; ++i) {
        if (bond_active[i] != BOND_ACTIVE) continue;
        fprintf(fp, "%d\n", bond_pair_type(bond_sphereA[i], bond_sphereB[i]));
    }
    fprintf(fp, "SCALARS bond_fn double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < bond_num; ++i) {
        if (bond_active[i] != BOND_ACTIVE) continue;
        fprintf(fp, "%.8e\n", bond_fn[i]);
    }
    fprintf(fp, "SCALARS bond_fs double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < bond_num; ++i) {
        if (bond_active[i] != BOND_ACTIVE) continue;
        fprintf(fp, "%.8e\n", bond_fs[i]);
    }
    fprintf(fp, "SCALARS bond_kn double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < bond_num; ++i) {
        if (bond_active[i] != BOND_ACTIVE) continue;
        fprintf(fp, "%.8e\n", bond_kn[i]);
    }
    fprintf(fp, "SCALARS bond_L0 double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < bond_num; ++i) {
        if (bond_active[i] != BOND_ACTIVE) continue;
        fprintf(fp, "%.8e\n", bond_L0[i]);
    }
    fprintf(fp, "SCALARS bond_L double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < bond_num; ++i) {
        if (bond_active[i] != BOND_ACTIVE) continue;
        a = bond_sphereA[i];
        b = bond_sphereB[i];
        dx = sphere_x[a] - sphere_x[b];
        dy = sphere_y[a] - sphere_y[b];
        dz = sphere_z[a] - sphere_z[b];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        fprintf(fp, "%.8e\n", L);
    }
    fprintf(fp, "SCALARS bond_stretch double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < bond_num; ++i) {
        if (bond_active[i] != BOND_ACTIVE) continue;
        a = bond_sphereA[i];
        b = bond_sphereB[i];
        dx = sphere_x[a] - sphere_x[b];
        dy = sphere_y[a] - sphere_y[b];
        dz = sphere_z[a] - sphere_z[b];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        fprintf(fp, "%.8e\n", L - bond_L0[i]);
    }
    fprintf(fp, "SCALARS bond_id int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < bond_num; ++i) {
        if (bond_active[i] != BOND_ACTIVE) continue;
        fprintf(fp, "%d\n", i);
    }

    fclose(fp);
    printf("[VTK] wrote %s (bonds active=%d / total=%d)\n", path, n_out, bond_num);
    return 0;
}

int vtk_write_broken_bonds(const char *path)
{
    FILE *fp;
    int i, n_br = 0, k;
    int *ids = NULL;

    if (!path) return -1;
    for (i = 0; i < bond_num; ++i)
        if (bond_active[i] == BOND_BROKEN) n_br++;

    fp = fopen(path, "w");
    if (!fp) return -1;

    fprintf(fp, "# vtk DataFile Version 3.0\n");
    fprintf(fp, "BR2 Fracture broken-bond PolyData (Phase 3)\n");
    fprintf(fp, "ASCII\n");
    fprintf(fp, "DATASET POLYDATA\n");

    if (n_br <= 0) {
        fprintf(fp, "POINTS 0 double\n");
        fprintf(fp, "LINES 0 0\n");
        fclose(fp);
        printf("[VTK] wrote %s (broken_bonds n=0)\n", path);
        return 0;
    }

    ids = (int *)malloc((size_t)n_br * sizeof(int));
    if (!ids) { fclose(fp); return -1; }
    k = 0;
    for (i = 0; i < bond_num; ++i)
        if (bond_active[i] == BOND_BROKEN) ids[k++] = i;

    fprintf(fp, "POINTS %d double\n", n_br * 2);
    for (k = 0; k < n_br; ++k) {
        int a = bond_sphereA[ids[k]], b = bond_sphereB[ids[k]];
        fprintf(fp, "%.8e %.8e %.8e\n", sphere_x[a], sphere_y[a], sphere_z[a]);
        fprintf(fp, "%.8e %.8e %.8e\n", sphere_x[b], sphere_y[b], sphere_z[b]);
    }
    fprintf(fp, "LINES %d %d\n", n_br, n_br * 3);
    for (k = 0; k < n_br; ++k)
        fprintf(fp, "2 %d %d\n", 2 * k, 2 * k + 1);

    fprintf(fp, "CELL_DATA %d\n", n_br);
    fprintf(fp, "SCALARS BondID int 1\nLOOKUP_TABLE default\n");
    for (k = 0; k < n_br; ++k) fprintf(fp, "%d\n", ids[k]);
    fprintf(fp, "SCALARS BondType int 1\nLOOKUP_TABLE default\n");
    for (k = 0; k < n_br; ++k)
        fprintf(fp, "%d\n", bond_pair_type(bond_sphereA[ids[k]], bond_sphereB[ids[k]]));
    fprintf(fp, "SCALARS BreakStep int 1\nLOOKUP_TABLE default\n");
    for (k = 0; k < n_br; ++k) fprintf(fp, "%d\n", bond_break_step[ids[k]]);
    fprintf(fp, "SCALARS BreakTime double 1\nLOOKUP_TABLE default\n");
    for (k = 0; k < n_br; ++k) {
        int s = bond_break_step[ids[k]];
        double tbr = (s >= 0) ? (double)s * proto_dt : -1.0;
        fprintf(fp, "%.8e\n", tbr);
    }
    fprintf(fp, "SCALARS Broken int 1\nLOOKUP_TABLE default\n");
    for (k = 0; k < n_br; ++k) fprintf(fp, "1\n");

    free(ids);
    fclose(fp);
    printf("[VTK] wrote %s (broken_bonds n=%d)\n", path, n_br);
    return 0;
}

int vtk_write_nodes(const char *path,
                    const double *x0, const double *y0, const double *z0)
{
    FILE *fp;
    int i;

    if (!path) {
        return -1;
    }
    fp = fopen(path, "w");
    if (!fp) {
        return -1;
    }

    fprintf(fp, "# vtk DataFile Version 3.0\n");
    fprintf(fp, "FEM nodes as vertices\n");
    fprintf(fp, "ASCII\n");
    fprintf(fp, "DATASET UNSTRUCTURED_GRID\n");
    fprintf(fp, "POINTS %d double\n", node_num);
    for (i = 0; i < node_num; ++i) {
        fprintf(fp, "%.8e %.8e %.8e\n", node_x[i], node_y[i], node_z[i]);
    }
    fprintf(fp, "CELLS %d %d\n", node_num, node_num * 2);
    for (i = 0; i < node_num; ++i) {
        fprintf(fp, "1 %d\n", i);
    }
    fprintf(fp, "CELL_TYPES %d\n", node_num);
    for (i = 0; i < node_num; ++i) {
        fprintf(fp, "1\n");
    }
    fprintf(fp, "POINT_DATA %d\n", node_num);
    fprintf(fp, "VECTORS displacement double\n");
    for (i = 0; i < node_num; ++i) {
        fprintf(fp, "%.8e %.8e %.8e\n",
                x0 ? node_x[i] - x0[i] : 0.0,
                y0 ? node_y[i] - y0[i] : 0.0,
                z0 ? node_z[i] - z0[i] : 0.0);
    }
    fprintf(fp, "VECTORS force double\n");
    for (i = 0; i < node_num; ++i) {
        fprintf(fp, "%.8e %.8e %.8e\n", node_fx[i], node_fy[i], node_fz[i]);
    }
    fprintf(fp, "SCALARS node_id int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < node_num; ++i) {
        fprintf(fp, "%d\n", i);
    }
    fclose(fp);
    printf("[VTK] wrote %s (nodes)\n", path);
    return 0;
}

int vtk_write_all_detail(const char *prefix,
                         const double *x0, const double *y0, const double *z0)
{
    char path[512];
    int rc = 0;

    sprintf(path, "%s_mesh.vtk", prefix);
    rc |= vtk_write_mesh(path, x0, y0, z0);
    sprintf(path, "%s_mesh_active.vtk", prefix);
    rc |= vtk_write_mesh_active(path, x0, y0, z0);
    sprintf(path, "%s_spheres.vtk", prefix);
    rc |= vtk_write_spheres(path);
    sprintf(path, "%s_bonds.vtk", prefix);
    rc |= vtk_write_bonds(path);
    sprintf(path, "%s_nodes.vtk", prefix);
    rc |= vtk_write_nodes(path, x0, y0, z0);
    sprintf(path, "%s_topology.vtk", prefix);
    rc |= vtk_write(path);
    return rc;
}
