#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "vtk_detail.h"
#include "fem_setup.h"

static const double *vtk_sx0, *vtk_sy0, *vtk_sz0;
static const int *vtk_hop;
static int vtk_tip_valid;
static double vtk_tip_x, vtk_tip_y, vtk_tip_z;
static double vtk_detach_u_frac = 0.5;
static double vtk_fem_stress_sign = 1.0;

void vtk_set_sphere_ref(const double *sx0, const double *sy0, const double *sz0,
                        const int *hop)
{
    vtk_sx0 = sx0;
    vtk_sy0 = sy0;
    vtk_sz0 = sz0;
    vtk_hop = hop;
}

void vtk_set_fem_stress_sign(double sign)
{
    vtk_fem_stress_sign = (sign == 0.0) ? 1.0 : sign;
}

void vtk_set_tip_ref(double tip_x, double tip_y, double tip_z)
{
    vtk_tip_valid = 1;
    vtk_tip_x = tip_x;
    vtk_tip_y = tip_y;
    vtk_tip_z = tip_z;
}

void vtk_set_detach_u_frac(double frac)
{
    vtk_detach_u_frac = frac;
}

static int uf_find(int *p, int x)
{
    while (p[x] != x) {
        p[x] = p[p[x]];
        x = p[x];
    }
    return x;
}

static void uf_union(int *p, int a, int b)
{
    int ra = uf_find(p, a), rb = uf_find(p, b);
    if (ra != rb) p[rb] = ra;
}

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
    {
        int t;
        double s[6];
        fprintf(fp, "SCALARS sigma_xx double 1\nLOOKUP_TABLE default\n");
        for (t = 0; t < tet_num; ++t) {
            if (fem_tet_stress(t, s) != 0)
                fprintf(fp, "0\n");
            else
                fprintf(fp, "%.8e\n", vtk_fem_stress_sign * s[0]);
        }
        fprintf(fp, "SCALARS sigma_yy double 1\nLOOKUP_TABLE default\n");
        for (t = 0; t < tet_num; ++t) {
            if (fem_tet_stress(t, s) != 0)
                fprintf(fp, "0\n");
            else
                fprintf(fp, "%.8e\n", vtk_fem_stress_sign * s[1]);
        }
        fprintf(fp, "SCALARS sigma_xy double 1\nLOOKUP_TABLE default\n");
        for (t = 0; t < tet_num; ++t) {
            if (fem_tet_stress(t, s) != 0)
                fprintf(fp, "0\n");
            else
                fprintf(fp, "%.8e\n", vtk_fem_stress_sign * s[5]);
        }
        fprintf(fp, "SCALARS von_mises double 1\nLOOKUP_TABLE default\n");
        for (t = 0; t < tet_num; ++t) {
            double vm, dxx, dyy, dzz;
            if (fem_tet_stress(t, s) != 0) {
                fprintf(fp, "0\n");
                continue;
            }
            s[0] *= vtk_fem_stress_sign;
            s[1] *= vtk_fem_stress_sign;
            s[2] *= vtk_fem_stress_sign;
            s[3] *= vtk_fem_stress_sign;
            s[4] *= vtk_fem_stress_sign;
            s[5] *= vtk_fem_stress_sign;
            dxx = s[0] - s[1];
            dyy = s[1] - s[2];
            dzz = s[2] - s[0];
            vm = sqrt(0.5 * (dxx * dxx + dyy * dyy + dzz * dzz)
                      + 3.0 * (s[5] * s[5] + s[4] * s[4] + s[3] * s[3]));
            fprintf(fp, "%.8e\n", vm);
        }
    }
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
    fprintf(fp, "SCALARS ux double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < node_num; ++i) {
        fprintf(fp, "%.8e\n", x0 ? (node_x[i] - x0[i]) : 0.0);
    }
    fprintf(fp, "SCALARS uy double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < node_num; ++i) {
        fprintf(fp, "%.8e\n", y0 ? (node_y[i] - y0[i]) : 0.0);
    }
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
    /* Scalars for continuous-beam / wave-field coloring in ParaView */
    fprintf(fp, "SCALARS uz double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < node_num; ++i) {
        double uz = z0 ? (node_z[i] - z0[i]) : 0.0;
        fprintf(fp, "%.8e\n", uz);
    }
    fprintf(fp, "SCALARS u_mag double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < node_num; ++i) {
        double ux = x0 ? (node_x[i] - x0[i]) : 0.0;
        double uy = y0 ? (node_y[i] - y0[i]) : 0.0;
        double uz = z0 ? (node_z[i] - z0[i]) : 0.0;
        fprintf(fp, "%.8e\n", sqrt(ux * ux + uy * uy + uz * uz));
    }
    fprintf(fp, "SCALARS v_mag double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < node_num; ++i) {
        double vx = node_vx[i], vy = node_vy[i], vz = node_vz[i];
        fprintf(fp, "%.8e\n", sqrt(vx * vx + vy * vy + vz * vz));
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
    printf("[VTK] wrote %s (mesh nnode=%d ntet=%d)\n", path, node_num, tet_num);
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
    {
        double s[6];
        fprintf(fp, "SCALARS sigma_xx double 1\nLOOKUP_TABLE default\n");
        for (i = 0; i < tet_num; ++i) {
            if (tet_region[i] != REGION_FEM) continue;
            if (fem_tet_stress(i, s) != 0)
                fprintf(fp, "0\n");
            else
                fprintf(fp, "%.8e\n", vtk_fem_stress_sign * s[0]);
        }
        fprintf(fp, "SCALARS sigma_yy double 1\nLOOKUP_TABLE default\n");
        for (i = 0; i < tet_num; ++i) {
            if (tet_region[i] != REGION_FEM) continue;
            if (fem_tet_stress(i, s) != 0)
                fprintf(fp, "0\n");
            else
                fprintf(fp, "%.8e\n", vtk_fem_stress_sign * s[1]);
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
    fprintf(fp, "VECTORS velocity double\n");
    for (i = 0; i < node_num; ++i) {
        fprintf(fp, "%.8e %.8e %.8e\n", node_vx[i], node_vy[i], node_vz[i]);
    }
    fprintf(fp, "VECTORS force double\n");
    for (i = 0; i < node_num; ++i) {
        fprintf(fp, "%.8e %.8e %.8e\n", node_fx[i], node_fy[i], node_fz[i]);
    }
    fprintf(fp, "SCALARS v_mag double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < node_num; ++i) {
        double vx = node_vx[i], vy = node_vy[i], vz = node_vz[i];
        fprintf(fp, "%.8e\n", sqrt(vx * vx + vy * vy + vz * vz));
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
    /* Presentation aliases for ParaView Threshold / Glyph */
    fprintf(fp, "SCALARS RegionType int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < sphere_num; ++i) {
        fprintf(fp, "%d\n", sphere_motion_mode[i]); /* 0=PROXY 1=FREE */
    }
    fprintf(fp, "SCALARS is_proxy int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < sphere_num; ++i) {
        fprintf(fp, "%d\n", (sphere_motion_mode[i] == MOTION_PROXY) ? 1 : 0);
    }
    fprintf(fp, "SCALARS is_free int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < sphere_num; ++i) {
        fprintf(fp, "%d\n", (sphere_motion_mode[i] == MOTION_FREE) ? 1 : 0);
    }
    {
        int *nbc = (int *)calloc((size_t)(sphere_num > 0 ? sphere_num : 1),
                                 sizeof(int));
        int *nac = (int *)calloc((size_t)(sphere_num > 0 ? sphere_num : 1),
                                 sizeof(int));
        int *parent = (int *)malloc((size_t)(sphere_num > 0 ? sphere_num : 1) *
                                    sizeof(int));
        int *cid = (int *)calloc((size_t)(sphere_num > 0 ? sphere_num : 1),
                                 sizeof(int));
        int b;
        if (nbc && nac) {
            for (b = 0; b < bond_num; ++b) {
                int a = bond_sphereA[b], c = bond_sphereB[b];
                if (a < 0 || a >= sphere_num || c < 0 || c >= sphere_num)
                    continue;
                if (bond_active[b] == BOND_BROKEN) {
                    nbc[a]++; nbc[c]++;
                } else if (bond_active[b] == BOND_ACTIVE) {
                    nac[a]++; nac[c]++;
                }
            }
        }
        if (parent && cid && sphere_num > 0) {
            int next_id = 1;
            int *anchored = (int *)calloc((size_t)sphere_num, sizeof(int));
            for (i = 0; i < sphere_num; ++i) parent[i] = i;
            for (b = 0; b < bond_num; ++b) {
                int a = bond_sphereA[b], c = bond_sphereB[b];
                if (bond_active[b] != BOND_ACTIVE) continue;
                if (a < 0 || a >= sphere_num || c < 0 || c >= sphere_num)
                    continue;
                uf_union(parent, a, c);
            }
            for (i = 0; i < sphere_num; ++i) {
                int r = uf_find(parent, i);
                if (cid[r] == 0) cid[r] = next_id++;
                cid[i] = cid[r];
            }
            if (anchored) {
                for (i = 0; i < sphere_num; ++i) {
                    if (sphere_motion_mode[i] == MOTION_PROXY)
                        anchored[uf_find(parent, i)] = 1;
                }
            }
            fprintf(fp, "SCALARS BondBrokenCount int 1\nLOOKUP_TABLE default\n");
            for (i = 0; i < sphere_num; ++i)
                fprintf(fp, "%d\n", nbc ? nbc[i] : 0);
            fprintf(fp, "SCALARS Damage int 1\nLOOKUP_TABLE default\n");
            for (i = 0; i < sphere_num; ++i)
                fprintf(fp, "%d\n", nbc ? nbc[i] : 0);
            /* Teacher crack path: 1 = particle touched by ≥1 broken bond */
            fprintf(fp, "SCALARS is_crack int 1\nLOOKUP_TABLE default\n");
            for (i = 0; i < sphere_num; ++i)
                fprintf(fp, "%d\n", (nbc && nbc[i] > 0) ? 1 : 0);
            fprintf(fp, "SCALARS broken_flag int 1\nLOOKUP_TABLE default\n");
            for (i = 0; i < sphere_num; ++i)
                fprintf(fp, "%d\n", (nbc && nbc[i] > 0) ? 1 : 0);
            fprintf(fp, "SCALARS n_broken_bonds int 1\nLOOKUP_TABLE default\n");
            for (i = 0; i < sphere_num; ++i)
                fprintf(fp, "%d\n", nbc ? nbc[i] : 0);
            /* Earliest incident broken-bond step (-1 = intact) */
            {
                int *bstep = (int *)malloc((size_t)(sphere_num > 0 ? sphere_num : 1) *
                                           sizeof(int));
                if (bstep) {
                    for (i = 0; i < sphere_num; ++i) bstep[i] = -1;
                    for (b = 0; b < bond_num; ++b) {
                        int a = bond_sphereA[b], c = bond_sphereB[b];
                        int bs;
                        if (bond_active[b] != BOND_BROKEN) continue;
                        if (a < 0 || a >= sphere_num || c < 0 || c >= sphere_num)
                            continue;
                        bs = bond_break_step ? bond_break_step[b] : -1;
                        if (bs < 0) continue;
                        if (bstep[a] < 0 || bs < bstep[a]) bstep[a] = bs;
                        if (bstep[c] < 0 || bs < bstep[c]) bstep[c] = bs;
                    }
                    fprintf(fp, "SCALARS crack_break_step int 1\nLOOKUP_TABLE default\n");
                    for (i = 0; i < sphere_num; ++i)
                        fprintf(fp, "%d\n", bstep[i]);
                    fprintf(fp, "SCALARS FirstBreakStep int 1\nLOOKUP_TABLE default\n");
                    for (i = 0; i < sphere_num; ++i)
                        fprintf(fp, "%d\n", bstep[i]);
                    free(bstep);
                }
            }
            /* Legacy: FREE with zero active bonds (may still be jammed). */
            fprintf(fp, "SCALARS is_detached int 1\nLOOKUP_TABLE default\n");
            for (i = 0; i < sphere_num; ++i) {
                int det = 0;
                if (sphere_motion_mode[i] == MOTION_FREE && nac && nac[i] == 0)
                    det = 1;
                fprintf(fp, "%d\n", det);
            }
            /* Detached: FREE cluster not bonded to PROXY + separation |u|. */
            fprintf(fp, "SCALARS Detached int 1\nLOOKUP_TABLE default\n");
            for (i = 0; i < sphere_num; ++i) {
                int det = 0;
                double ux = 0.0, uy = 0.0, uz = 0.0, um = 0.0, uth;
                int r;
                if (sphere_motion_mode[i] == MOTION_FREE) {
                    r = uf_find(parent, i);
                    if (!(anchored && anchored[r])) {
                        if (vtk_sx0 && vtk_sy0 && vtk_sz0) {
                            ux = sphere_x[i] - vtk_sx0[i];
                            uy = sphere_y[i] - vtk_sy0[i];
                            uz = sphere_z[i] - vtk_sz0[i];
                            um = sqrt(ux * ux + uy * uy + uz * uz);
                        }
                        uth = (vtk_detach_u_frac > 0.0)
                                  ? vtk_detach_u_frac * sphere_radius[i]
                                  : 0.0;
                        if (um + 1.0e-18 >= uth)
                            det = 1;
                    }
                }
                fprintf(fp, "%d\n", det);
            }
            free(anchored);
        } else {
            fprintf(fp, "SCALARS BondBrokenCount int 1\nLOOKUP_TABLE default\n");
            for (i = 0; i < sphere_num; ++i)
                fprintf(fp, "%d\n", nbc ? nbc[i] : 0);
            fprintf(fp, "SCALARS Damage int 1\nLOOKUP_TABLE default\n");
            for (i = 0; i < sphere_num; ++i)
                fprintf(fp, "%d\n", nbc ? nbc[i] : 0);
            fprintf(fp, "SCALARS is_crack int 1\nLOOKUP_TABLE default\n");
            for (i = 0; i < sphere_num; ++i)
                fprintf(fp, "%d\n", (nbc && nbc[i] > 0) ? 1 : 0);
            fprintf(fp, "SCALARS broken_flag int 1\nLOOKUP_TABLE default\n");
            for (i = 0; i < sphere_num; ++i)
                fprintf(fp, "%d\n", (nbc && nbc[i] > 0) ? 1 : 0);
            fprintf(fp, "SCALARS n_broken_bonds int 1\nLOOKUP_TABLE default\n");
            for (i = 0; i < sphere_num; ++i)
                fprintf(fp, "%d\n", nbc ? nbc[i] : 0);
            {
                int *bstep = (int *)malloc((size_t)(sphere_num > 0 ? sphere_num : 1) *
                                           sizeof(int));
                if (bstep) {
                    for (i = 0; i < sphere_num; ++i) bstep[i] = -1;
                    for (b = 0; b < bond_num; ++b) {
                        int a = bond_sphereA[b], c = bond_sphereB[b];
                        int bs;
                        if (bond_active[b] != BOND_BROKEN) continue;
                        if (a < 0 || a >= sphere_num || c < 0 || c >= sphere_num)
                            continue;
                        bs = bond_break_step ? bond_break_step[b] : -1;
                        if (bs < 0) continue;
                        if (bstep[a] < 0 || bs < bstep[a]) bstep[a] = bs;
                        if (bstep[c] < 0 || bs < bstep[c]) bstep[c] = bs;
                    }
                    fprintf(fp, "SCALARS crack_break_step int 1\nLOOKUP_TABLE default\n");
                    for (i = 0; i < sphere_num; ++i)
                        fprintf(fp, "%d\n", bstep[i]);
                    fprintf(fp, "SCALARS FirstBreakStep int 1\nLOOKUP_TABLE default\n");
                    for (i = 0; i < sphere_num; ++i)
                        fprintf(fp, "%d\n", bstep[i]);
                    free(bstep);
                }
            }
            fprintf(fp, "SCALARS is_detached int 1\nLOOKUP_TABLE default\n");
            for (i = 0; i < sphere_num; ++i) {
                int det = 0;
                if (sphere_motion_mode[i] == MOTION_FREE && nac && nac[i] == 0)
                    det = 1;
                fprintf(fp, "%d\n", det);
            }
            fprintf(fp, "SCALARS Detached int 1\nLOOKUP_TABLE default\n");
            for (i = 0; i < sphere_num; ++i)
                fprintf(fp, "0\n");
        }
        fprintf(fp, "SCALARS ClusterID int 1\nLOOKUP_TABLE default\n");
        for (i = 0; i < sphere_num; ++i)
            fprintf(fp, "%d\n", cid ? cid[i] : 0);
        free(nbc);
        free(nac);
        free(parent);
        free(cid);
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
    fprintf(fp, "VECTORS displacement double\n");
    for (i = 0; i < sphere_num; ++i) {
        double ux = vtk_sx0 ? (sphere_x[i] - vtk_sx0[i]) : 0.0;
        double uy = vtk_sy0 ? (sphere_y[i] - vtk_sy0[i]) : 0.0;
        double uz = vtk_sz0 ? (sphere_z[i] - vtk_sz0[i]) : 0.0;
        fprintf(fp, "%.8e %.8e %.8e\n", ux, uy, uz);
    }
    fprintf(fp, "SCALARS ux double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < sphere_num; ++i)
        fprintf(fp, "%.8e\n", vtk_sx0 ? (sphere_x[i] - vtk_sx0[i]) : 0.0);
    fprintf(fp, "SCALARS uy double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < sphere_num; ++i)
        fprintf(fp, "%.8e\n", vtk_sy0 ? (sphere_y[i] - vtk_sy0[i]) : 0.0);
    fprintf(fp, "SCALARS uz double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < sphere_num; ++i)
        fprintf(fp, "%.8e\n", vtk_sz0 ? (sphere_z[i] - vtk_sz0[i]) : 0.0);
    fprintf(fp, "SCALARS u_mag double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < sphere_num; ++i) {
        double ux = vtk_sx0 ? (sphere_x[i] - vtk_sx0[i]) : 0.0;
        double uy = vtk_sy0 ? (sphere_y[i] - vtk_sy0[i]) : 0.0;
        double uz = vtk_sz0 ? (sphere_z[i] - vtk_sz0[i]) : 0.0;
        fprintf(fp, "%.8e\n", sqrt(ux * ux + uy * uy + uz * uz));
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
    printf("[VTK] wrote %s (spheres glyph-points)\n", path);
    return 0;
}

int vtk_write_spheres_mode(const char *path, int mode)
{
    FILE *fp;
    int i, n = 0, *map = NULL;

    if (!path) return -1;
    for (i = 0; i < sphere_num; ++i)
        if (sphere_motion_mode[i] == mode) n++;

    fp = fopen(path, "w");
    if (!fp) return -1;

    fprintf(fp, "# vtk DataFile Version 3.0\n");
    fprintf(fp, "Spheres filtered by motion_mode=%d (glyph by radius)\n", mode);
    fprintf(fp, "ASCII\n");
    fprintf(fp, "DATASET UNSTRUCTURED_GRID\n");

    if (n <= 0) {
        fprintf(fp, "POINTS 0 double\n");
        fprintf(fp, "CELLS 0 0\n");
        fclose(fp);
        return 0;
    }
    map = (int *)malloc((size_t)n * sizeof(int));
    if (!map) { fclose(fp); return -1; }
    n = 0;
    for (i = 0; i < sphere_num; ++i)
        if (sphere_motion_mode[i] == mode) map[n++] = i;

    fprintf(fp, "POINTS %d double\n", n);
    for (i = 0; i < n; ++i)
        fprintf(fp, "%.8e %.8e %.8e\n",
                sphere_x[map[i]], sphere_y[map[i]], sphere_z[map[i]]);
    fprintf(fp, "CELLS %d %d\n", n, n * 2);
    for (i = 0; i < n; ++i) fprintf(fp, "1 %d\n", i);
    fprintf(fp, "CELL_TYPES %d\n", n);
    for (i = 0; i < n; ++i) fprintf(fp, "1\n");

    fprintf(fp, "POINT_DATA %d\n", n);
    fprintf(fp, "SCALARS radius double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < n; ++i) fprintf(fp, "%.8e\n", sphere_radius[map[i]]);
    fprintf(fp, "SCALARS motion_mode int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < n; ++i) fprintf(fp, "%d\n", sphere_motion_mode[map[i]]);
    fprintf(fp, "SCALARS RegionType int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < n; ++i) fprintf(fp, "%d\n", sphere_motion_mode[map[i]]);
    fprintf(fp, "SCALARS sphere_id int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < n; ++i) fprintf(fp, "%d\n", map[i]);
    fprintf(fp, "VECTORS velocity double\n");
    for (i = 0; i < n; ++i)
        fprintf(fp, "%.8e %.8e %.8e\n",
                sphere_vx[map[i]], sphere_vy[map[i]], sphere_vz[map[i]]);
    fprintf(fp, "VECTORS displacement double\n");
    for (i = 0; i < n; ++i) {
        int s = map[i];
        double ux = vtk_sx0 ? (sphere_x[s] - vtk_sx0[s]) : 0.0;
        double uy = vtk_sy0 ? (sphere_y[s] - vtk_sy0[s]) : 0.0;
        double uz = vtk_sz0 ? (sphere_z[s] - vtk_sz0[s]) : 0.0;
        fprintf(fp, "%.8e %.8e %.8e\n", ux, uy, uz);
    }

    free(map);
    fclose(fp);
    printf("[VTK] wrote %s (spheres mode=%d n=%d)\n", path, mode, n);
    return 0;
}

int vtk_write_spheres_broken(const char *path)
{
    FILE *fp;
    int i, b, n = 0, *map = NULL;
    int *nbc = NULL, *bstep = NULL;

    if (!path) return -1;
    nbc = (int *)calloc((size_t)(sphere_num > 0 ? sphere_num : 1), sizeof(int));
    bstep = (int *)malloc((size_t)(sphere_num > 0 ? sphere_num : 1) * sizeof(int));
    if (!nbc || !bstep) {
        free(nbc);
        free(bstep);
        return -1;
    }
    for (i = 0; i < sphere_num; ++i) bstep[i] = -1;
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        int bs;
        if (bond_active[b] != BOND_BROKEN) continue;
        if (a < 0 || a >= sphere_num || c < 0 || c >= sphere_num) continue;
        nbc[a]++;
        nbc[c]++;
        bs = bond_break_step ? bond_break_step[b] : -1;
        if (bs < 0) continue;
        if (bstep[a] < 0 || bs < bstep[a]) bstep[a] = bs;
        if (bstep[c] < 0 || bs < bstep[c]) bstep[c] = bs;
    }
    for (i = 0; i < sphere_num; ++i)
        if (nbc[i] > 0) n++;

    fp = fopen(path, "w");
    if (!fp) {
        free(nbc);
        free(bstep);
        return -1;
    }
    fprintf(fp, "# vtk DataFile Version 3.0\n");
    fprintf(fp, "Crack particles only (glyph by radius)\n");
    fprintf(fp, "ASCII\nDATASET UNSTRUCTURED_GRID\n");
    if (n <= 0) {
        fprintf(fp, "POINTS 0 double\nCELLS 0 0\n");
        fclose(fp);
        free(nbc);
        free(bstep);
        printf("[VTK] wrote %s (crack particles n=0)\n", path);
        return 0;
    }
    map = (int *)malloc((size_t)n * sizeof(int));
    if (!map) {
        fclose(fp);
        free(nbc);
        free(bstep);
        return -1;
    }
    n = 0;
    for (i = 0; i < sphere_num; ++i)
        if (nbc[i] > 0) map[n++] = i;

    fprintf(fp, "POINTS %d double\n", n);
    for (i = 0; i < n; ++i)
        fprintf(fp, "%.8e %.8e %.8e\n",
                sphere_x[map[i]], sphere_y[map[i]], sphere_z[map[i]]);
    fprintf(fp, "CELLS %d %d\n", n, n * 2);
    for (i = 0; i < n; ++i) fprintf(fp, "1 %d\n", i);
    fprintf(fp, "CELL_TYPES %d\n", n);
    for (i = 0; i < n; ++i) fprintf(fp, "1\n");

    fprintf(fp, "POINT_DATA %d\n", n);
    fprintf(fp, "SCALARS radius double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < n; ++i) fprintf(fp, "%.8e\n", sphere_radius[map[i]]);
    fprintf(fp, "SCALARS sphere_id int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < n; ++i) fprintf(fp, "%d\n", map[i]);
    fprintf(fp, "SCALARS broken_flag int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < n; ++i) fprintf(fp, "1\n");
    fprintf(fp, "SCALARS n_broken_bonds int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < n; ++i) fprintf(fp, "%d\n", nbc[map[i]]);
    fprintf(fp, "SCALARS BondBrokenCount int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < n; ++i) fprintf(fp, "%d\n", nbc[map[i]]);
    fprintf(fp, "SCALARS FirstBreakStep int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < n; ++i) fprintf(fp, "%d\n", bstep[map[i]]);

    free(map);
    free(nbc);
    free(bstep);
    fclose(fp);
    printf("[VTK] wrote %s (crack particles n=%d)\n", path, n);
    return 0;
}

int vtk_write_cutter_convex(const char *path,
                            double cx, double Cy, double R, double alpha_rad,
                            int n_seg)
{
    FILE *fp;
    int i, n;
    double a0, a1;

    if (!path || R <= 0.0) return -1;
    if (n_seg < 8) n_seg = 48;
    if (alpha_rad <= 0.0) alpha_rad = 0.55 * 3.14159265358979323846;
    a0 = -alpha_rad;
    a1 = +alpha_rad;
    n = n_seg + 1;

    fp = fopen(path, "w");
    if (!fp) return -1;

    fprintf(fp, "# vtk DataFile Version 3.0\n");
    fprintf(fp, "Convex cutter tip arc (follows delta)\n");
    fprintf(fp, "ASCII\n");
    fprintf(fp, "DATASET POLYDATA\n");
    fprintf(fp, "POINTS %d double\n", n + 1);
    for (i = 0; i < n; ++i) {
        double t = (n > 1) ? (double)i / (double)(n - 1) : 0.0;
        double ang = a0 + (a1 - a0) * t;
        double x = cx + R * sin(ang);
        double y = Cy - R * cos(ang);
        fprintf(fp, "%.8e %.8e %.8e\n", x, y, 0.0);
    }
    fprintf(fp, "%.8e %.8e %.8e\n", cx, Cy, 0.0);

    fprintf(fp, "LINES 1 %d\n", n + 1);
    fprintf(fp, "%d", n);
    for (i = 0; i < n; ++i) fprintf(fp, " %d", i);
    fprintf(fp, "\n");

    fprintf(fp, "POLYGONS %d %d\n", n_seg, n_seg * 4);
    for (i = 0; i < n_seg; ++i)
        fprintf(fp, "3 %d %d %d\n", n, i, i + 1);

    fclose(fp);
    printf("[VTK] wrote %s (cutter convex)\n", path);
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
    fprintf(fp, "SCALARS ux double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < sphere_num; ++i) {
        double v = vtk_sx0 ? (sphere_x[i] - vtk_sx0[i]) : 0.0;
        for (k = 0; k < tris_per_sphere; ++k) fprintf(fp, "%.8e\n", v);
    }
    fprintf(fp, "SCALARS uy double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < sphere_num; ++i) {
        double v = vtk_sy0 ? (sphere_y[i] - vtk_sy0[i]) : 0.0;
        for (k = 0; k < tris_per_sphere; ++k) fprintf(fp, "%.8e\n", v);
    }
    fprintf(fp, "SCALARS uz double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < sphere_num; ++i) {
        double v = vtk_sz0 ? (sphere_z[i] - vtk_sz0[i]) : 0.0;
        for (k = 0; k < tris_per_sphere; ++k) fprintf(fp, "%.8e\n", v);
    }
    fprintf(fp, "SCALARS u_mag double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < sphere_num; ++i) {
        double ux = vtk_sx0 ? (sphere_x[i] - vtk_sx0[i]) : 0.0;
        double uy = vtk_sy0 ? (sphere_y[i] - vtk_sy0[i]) : 0.0;
        double uz = vtk_sz0 ? (sphere_z[i] - vtk_sz0[i]) : 0.0;
        double v = sqrt(ux * ux + uy * uy + uz * uz);
        for (k = 0; k < tris_per_sphere; ++k) fprintf(fp, "%.8e\n", v);
    }
    fprintf(fp, "SCALARS fx double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < sphere_num; ++i) {
        for (k = 0; k < tris_per_sphere; ++k) fprintf(fp, "%.8e\n", sphere_fx[i]);
    }
    fprintf(fp, "SCALARS fy double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < sphere_num; ++i) {
        for (k = 0; k < tris_per_sphere; ++k) fprintf(fp, "%.8e\n", sphere_fy[i]);
    }
    fprintf(fp, "SCALARS hop int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < sphere_num; ++i) {
        int h = vtk_hop ? vtk_hop[i] : -1;
        for (k = 0; k < tris_per_sphere; ++k) fprintf(fp, "%d\n", h);
    }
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

    /* Point vectors so Warp By Vector can exaggerate DEM deformation. */
    fprintf(fp, "POINT_DATA %d\n", total_pts);
    fprintf(fp, "VECTORS displacement double\n");
    for (i = 0; i < sphere_num; ++i) {
        double ux = vtk_sx0 ? (sphere_x[i] - vtk_sx0[i]) : 0.0;
        double uy = vtk_sy0 ? (sphere_y[i] - vtk_sy0[i]) : 0.0;
        double uz = vtk_sz0 ? (sphere_z[i] - vtk_sz0[i]) : 0.0;
        for (k = 0; k < pts_per_sphere; ++k)
            fprintf(fp, "%.8e %.8e %.8e\n", ux, uy, uz);
    }
    fprintf(fp, "SCALARS uz double 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < sphere_num; ++i) {
        double uz = vtk_sz0 ? (sphere_z[i] - vtk_sz0[i]) : 0.0;
        for (k = 0; k < pts_per_sphere; ++k) fprintf(fp, "%.8e\n", uz);
    }

    fclose(fp);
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
    {
        int *parent = (int *)malloc((size_t)n_br * sizeof(int));
        int *cid = (int *)calloc((size_t)n_br, sizeof(int));
        int *sphere_comp = (int *)malloc((size_t)(sphere_num > 0 ? sphere_num : 1) *
                                         sizeof(int));
        if (parent && cid && sphere_comp && sphere_num > 0) {
            int next_id = 1;
            for (i = 0; i < sphere_num; ++i) sphere_comp[i] = i;
            for (k = 0; k < n_br; ++k) {
                int a = bond_sphereA[ids[k]], b = bond_sphereB[ids[k]];
                if (a >= 0 && a < sphere_num && b >= 0 && b < sphere_num)
                    uf_union(sphere_comp, a, b);
            }
            for (k = 0; k < n_br; ++k) {
                int a = bond_sphereA[ids[k]];
                int r = (a >= 0 && a < sphere_num) ? uf_find(sphere_comp, a) : k;
                parent[k] = r;
            }
            for (k = 0; k < n_br; ++k) {
                int r = parent[k];
                int found = 0, j;
                for (j = 0; j < k; ++j) {
                    if (parent[j] == r) {
                        cid[k] = cid[j];
                        found = 1;
                        break;
                    }
                }
                if (!found) cid[k] = next_id++;
            }
        }
        fprintf(fp, "SCALARS ClusterID int 1\nLOOKUP_TABLE default\n");
        for (k = 0; k < n_br; ++k) fprintf(fp, "%d\n", cid ? cid[k] : 0);
        fprintf(fp, "SCALARS DistToTip double 1\nLOOKUP_TABLE default\n");
        for (k = 0; k < n_br; ++k) {
            int a = bond_sphereA[ids[k]], b = bond_sphereB[ids[k]];
            double mx = 0.5 * (sphere_x[a] + sphere_x[b]);
            double my = 0.5 * (sphere_y[a] + sphere_y[b]);
            double mz = 0.5 * (sphere_z[a] + sphere_z[b]);
            double d = -1.0;
            if (vtk_tip_valid) {
                double dx = mx - vtk_tip_x, dy = my - vtk_tip_y, dz = mz - vtk_tip_z;
                d = sqrt(dx * dx + dy * dy + dz * dz);
            }
            fprintf(fp, "%.8e\n", d);
        }
        free(parent);
        free(cid);
        free(sphere_comp);
    }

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

int vtk_timeline_want(int step, int step_end, int every)
{
    if (step < 0 || step_end < 0) return 0;
    if (step == 0 || step == step_end) return 1;
    if (every > 0 && (step % every) == 0) return 1;
    return 0;
}

int vtk_write_plates_flat(const char *path,
                          double top_face_y, double bot_face_y,
                          double x_lo, double x_hi,
                          double z0, double z1, double plate_h,
                          double top_offset, double bot_offset)
{
    FILE *fp;
    double yt0, yt1, yb1, yb0;

    if (!path || plate_h <= 0.0) return -1;
    fp = fopen(path, "w");
    if (!fp) return -1;

    yt0 = top_face_y;
    yt1 = yt0 + plate_h;
    yb1 = bot_face_y;
    yb0 = yb1 - plate_h;

    fprintf(fp, "# vtk DataFile Version 3.0\n");
    fprintf(fp, "Flat loading plates (top+bottom hex)\n");
    fprintf(fp, "ASCII\nDATASET UNSTRUCTURED_GRID\n");
    fprintf(fp, "POINTS 16 double\n");
    fprintf(fp, "%.8e %.8e %.8e\n", x_lo, yt0, z0);
    fprintf(fp, "%.8e %.8e %.8e\n", x_hi, yt0, z0);
    fprintf(fp, "%.8e %.8e %.8e\n", x_hi, yt0, z1);
    fprintf(fp, "%.8e %.8e %.8e\n", x_lo, yt0, z1);
    fprintf(fp, "%.8e %.8e %.8e\n", x_lo, yt1, z0);
    fprintf(fp, "%.8e %.8e %.8e\n", x_hi, yt1, z0);
    fprintf(fp, "%.8e %.8e %.8e\n", x_hi, yt1, z1);
    fprintf(fp, "%.8e %.8e %.8e\n", x_lo, yt1, z1);
    fprintf(fp, "%.8e %.8e %.8e\n", x_lo, yb0, z0);
    fprintf(fp, "%.8e %.8e %.8e\n", x_hi, yb0, z0);
    fprintf(fp, "%.8e %.8e %.8e\n", x_hi, yb0, z1);
    fprintf(fp, "%.8e %.8e %.8e\n", x_lo, yb0, z1);
    fprintf(fp, "%.8e %.8e %.8e\n", x_lo, yb1, z0);
    fprintf(fp, "%.8e %.8e %.8e\n", x_hi, yb1, z0);
    fprintf(fp, "%.8e %.8e %.8e\n", x_hi, yb1, z1);
    fprintf(fp, "%.8e %.8e %.8e\n", x_lo, yb1, z1);
    fprintf(fp, "CELLS 2 18\n");
    fprintf(fp, "8 0 1 2 3 4 5 6 7\n");
    fprintf(fp, "8 8 9 10 11 12 13 14 15\n");
    fprintf(fp, "CELL_TYPES 2\n12\n12\n");
    fprintf(fp, "CELL_DATA 2\n");
    fprintf(fp, "SCALARS which_plate int 1\nLOOKUP_TABLE default\n0\n1\n");
    fprintf(fp, "SCALARS cur_offset double 1\nLOOKUP_TABLE default\n");
    fprintf(fp, "%.8e\n%.8e\n", top_offset, bot_offset);
    fclose(fp);
    printf("[VTK] wrote %s (plates flat)\n", path);
    return 0;
}

int vtk_timeline_write_irazu(const char *out_dir, int step, int with_crack,
                             const double *x0, const double *y0, const double *z0)
{
    char path[512];
    int rc = 0;
    if (!out_dir) return -1;

    if (x0 && y0 && z0 && node_num > 0 && tet_num > 0) {
        snprintf(path, sizeof(path), "%s/vtk/Mesh_step_%06d.vtk", out_dir, step);
        /* Active FEM only — excavated DEM-zone tets omitted from display */
        rc |= vtk_write_mesh_active(path, x0, y0, z0);
    }

    snprintf(path, sizeof(path), "%s/vtk/Particle_step_%06d.vtk", out_dir, step);
    rc |= vtk_write_spheres(path);

    if (with_crack) {
        snprintf(path, sizeof(path), "%s/vtk/Crack_step_%06d.vtk", out_dir, step);
        rc |= vtk_write_broken_bonds(path);
        /* Standalone crack grains (same idea as Crack lines) */
        snprintf(path, sizeof(path), "%s/vtk/CrackParticle_step_%06d.vtk",
                 out_dir, step);
        rc |= vtk_write_spheres_broken(path);
    }
    return rc;
}

int vtk_timeline_write(const char *out_dir, int step, int with_crack)
{
    return vtk_timeline_write_beam(out_dir, step, with_crack, NULL, NULL, NULL);
}

int vtk_timeline_write_b5e(const char *out_dir, int step, int with_crack,
                           const double *nx0, const double *ny0, const double *nz0,
                           double cutter_cx, double cutter_Cy,
                           double cutter_R, double cutter_alpha)
{
    char path[512];
    int rc = 0;
    if (!out_dir) return -1;

    if (nx0 && ny0 && nz0 && node_num > 0 && tet_num > 0) {
        snprintf(path, sizeof(path), "%s/vtk/Mesh_step_%06d.vtk", out_dir, step);
        rc |= vtk_write_mesh(path, nx0, ny0, nz0);
    }

    /* Glyph points — not coarse UV mesh (avoids visual interpenetration). */
    snprintf(path, sizeof(path), "%s/vtk/Particle_step_%06d.vtk", out_dir, step);
    rc |= vtk_write_spheres(path);

    snprintf(path, sizeof(path), "%s/vtk/Bond_step_%06d.vtk", out_dir, step);
    rc |= vtk_write_bonds(path);

    if (with_crack) {
        snprintf(path, sizeof(path), "%s/vtk/Crack_step_%06d.vtk", out_dir, step);
        rc |= vtk_write_broken_bonds(path);
    }

    snprintf(path, sizeof(path), "%s/vtk/Cutter_step_%06d.vtk", out_dir, step);
    rc |= vtk_write_cutter_convex(path, cutter_cx, cutter_Cy, cutter_R,
                                  cutter_alpha, 64);

    snprintf(path, sizeof(path), "%s/vtk/Interface_step_%06d.vtk", out_dir, step);
    rc |= vtk_write_spheres_mode(path, MOTION_PROXY);

    return rc;
}

int vtk_timeline_write_beam(const char *out_dir, int step, int with_crack,
                            const double *x0, const double *y0, const double *z0)
{
    char path[512];
    int rc = 0;
    if (!out_dir) return -1;
    /* Continuum beam (full tet mesh) when reference geometry given */
    if (x0 && y0 && z0 && node_num > 0 && tet_num > 0) {
        snprintf(path, sizeof(path), "%s/vtk/Mesh_step_%06d.vtk", out_dir, step);
        rc |= vtk_write_mesh(path, x0, y0, z0);
    }
    snprintf(path, sizeof(path), "%s/vtk/Particle_step_%06d.vtk", out_dir, step);
    rc |= vtk_write_spheres_mesh(path, 6, 8);
    snprintf(path, sizeof(path), "%s/vtk/Bond_step_%06d.vtk", out_dir, step);
    rc |= vtk_write_bonds(path);
    if (with_crack) {
        snprintf(path, sizeof(path), "%s/vtk/Crack_step_%06d.vtk", out_dir, step);
        rc |= vtk_write_broken_bonds(path);
    }
    return rc;
}

int vtk_timeline_write_pvd(const char *pvd_path, const char *rel_pattern,
                           const int *steps, int n_steps)
{
    FILE *fp;
    int i;
    if (!pvd_path || !rel_pattern || !steps || n_steps <= 0)
        return -1;
    fp = fopen(pvd_path, "w");
    if (!fp)
        return -1;
    fprintf(fp, "<?xml version=\"1.0\"?>\n");
    fprintf(fp, "<VTKFile type=\"Collection\" version=\"0.1\" byte_order=\"LittleEndian\">\n");
    fprintf(fp, "  <Collection>\n");
    for (i = 0; i < n_steps; ++i) {
        fprintf(fp, "    <DataSet timestep=\"%d\" group=\"\" part=\"0\" file=\"", steps[i]);
        fprintf(fp, rel_pattern, steps[i]);
        fprintf(fp, "\"/>\n");
    }
    fprintf(fp, "  </Collection>\n</VTKFile>\n");
    fclose(fp);
    printf("[VTK] wrote %s (n=%d)\n", pvd_path, n_steps);
    return 0;
}

static int file_exists(const char *path)
{
    FILE *fp = fopen(path, "rb");
    if (!fp) return 0;
    fclose(fp);
    return 1;
}

static int vtk_timeline_verify_impl(const char *out_dir, const int *steps, int n_steps,
                                    int step_end, int crack_required, int mesh_required)
{
    char path[512], rep_path[512];
    FILE *rep;
    int i, n_part = 0, n_bond = 0, n_crack = 0, n_mesh = 0;
    int has0 = 0, has_end = 0, miss = 0, pass = 0;
    int need_mid = (step_end > 0) ? 1 : 0;

    if (!out_dir || !steps || n_steps <= 0) return 0;

    snprintf(rep_path, sizeof(rep_path), "%s/report/vtk_timeline.csv", out_dir);
    rep = fopen(rep_path, "w");
    if (rep)
        fprintf(rep, "step,mesh,particle,bond,crack,ok\n");

    for (i = 0; i < n_steps; ++i) {
        int s = steps[i];
        int ok_p, ok_b, ok_c = 1, ok_m = 1, ok;
        if (mesh_required) {
            snprintf(path, sizeof(path), "%s/vtk/Mesh_step_%06d.vtk", out_dir, s);
            ok_m = file_exists(path);
            if (ok_m) n_mesh++;
        }
        snprintf(path, sizeof(path), "%s/vtk/Particle_step_%06d.vtk", out_dir, s);
        ok_p = file_exists(path);
        snprintf(path, sizeof(path), "%s/vtk/Bond_step_%06d.vtk", out_dir, s);
        ok_b = file_exists(path);
        if (crack_required) {
            snprintf(path, sizeof(path), "%s/vtk/Crack_step_%06d.vtk", out_dir, s);
            ok_c = file_exists(path);
        }
        if (ok_p) n_part++;
        if (ok_b) n_bond++;
        if (crack_required && ok_c) n_crack++;
        ok = ok_p && ok_b && ok_c && ok_m;
        if (!ok) miss++;
        if (s == 0 && ok) has0 = 1;
        if (s == step_end && ok) has_end = 1;
        if (rep)
            fprintf(rep, "%d,%d,%d,%d,%d,%d\n", s,
                    mesh_required ? ok_m : -1, ok_p, ok_b,
                    crack_required ? ok_c : -1, ok);
    }

    pass = has0 && has_end && (n_part >= (need_mid ? 3 : 1)) && miss == 0;
    if (rep) {
        fprintf(rep, "metric,value\n");
        fprintf(rep, "n_steps_listed,%d\n", n_steps);
        fprintf(rep, "n_mesh_ok,%d\n", n_mesh);
        fprintf(rep, "n_particle_ok,%d\n", n_part);
        fprintf(rep, "n_bond_ok,%d\n", n_bond);
        fprintf(rep, "n_crack_ok,%d\n", n_crack);
        fprintf(rep, "has_step0,%d\n", has0);
        fprintf(rep, "has_step_end,%d\n", has_end);
        fprintf(rep, "missing_frames,%d\n", miss);
        fprintf(rep, "crack_required,%d\n", crack_required);
        fprintf(rep, "mesh_required,%d\n", mesh_required);
        fprintf(rep, "gate_vtk_timeline,%s\n", pass ? "PASS" : "FAIL");
        fprintf(rep, "note,auto file check only; human ParaView review still required\n");
        fclose(rep);
    }
    printf("[VTK_TL] out=%s frames_particle=%d mesh_req=%d miss=%d step0=%d end=%d → %s\n",
           out_dir, n_part, mesh_required, miss, has0, has_end, pass ? "PASS" : "FAIL");
    return pass ? 1 : 0;
}

int vtk_timeline_verify(const char *out_dir, const int *steps, int n_steps,
                        int step_end, int crack_required)
{
    return vtk_timeline_verify_impl(out_dir, steps, n_steps, step_end,
                                    crack_required, 0);
}

int vtk_timeline_verify_beam(const char *out_dir, const int *steps, int n_steps,
                             int step_end, int crack_required)
{
    return vtk_timeline_verify_impl(out_dir, steps, n_steps, step_end,
                                    crack_required, 1);
}

