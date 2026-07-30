/*
 * Cantilever Pure FEM — demonstration / Abaqus-compare case.
 *
 * Theory gate for explicit linear FEM is NOT this file.
 * See: driver_fem_tension.c (vs EA) and driver_fem_shear.c (vs G).
 *
 * Linear 4-node tets lock in slender bending; tip uz stays far below EB
 * even after mesh refine. Do not treat EB match as PASS here.
 *
 * Small-strain load (1 mm EB target), L=0.2 m, for stable quasi-static run.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <float.h>

#ifndef isfinite
#ifdef _MSC_VER
#define isfinite(x) _finite(x)
#endif
#endif

#include "proto_api.h"
#include "fem_setup.h"

static double *g_x0 = 0;
static double *g_y0 = 0;
static double *g_z0 = 0;

static int build_cantilever_mesh(int nx, int ny, int nz,
                                 double L, double W, double H)
{
    int ix, iy, iz;
    int nxp = nx + 1, nyp = ny + 1, nzp = nz + 1;
    int n_nodes = nxp * nyp * nzp;
    double dx = L / (double)nx;
    double dy = W / (double)ny;
    double dz = H / (double)nz;

    if (n_nodes > proto_cap_node || nx * ny * nz * 5 > proto_cap_tet) {
        fprintf(stderr, "[Driver] mesh exceeds capacity\n");
        return -1;
    }

    node_num = n_nodes;
    for (iz = 0; iz < nzp; ++iz) {
        for (iy = 0; iy < nyp; ++iy) {
            for (ix = 0; ix < nxp; ++ix) {
                int id = ix + nxp * (iy + nyp * iz);
                node_x[id] = dx * (double)ix;
                node_y[id] = dy * (double)iy - 0.5 * W;
                node_z[id] = dz * (double)iz - 0.5 * H;
                node_vx[id] = node_vy[id] = node_vz[id] = 0.0;
                node_fx[id] = node_fy[id] = node_fz[id] = 0.0;
                node_mass[id] = 0.0;
            }
        }
    }

    tet_num = 0;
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

    printf("[Driver] cantilever mesh: nodes=%d tets=%d\n", node_num, tet_num);
    return 0;
}

static void apply_bc(void)
{
    int i;
    fem_clear_bc();
    for (i = 0; i < node_num; ++i) {
        if (g_x0[i] <= 1.0e-12) {
            fem_fix_node(i);
        }
    }
}

static void apply_tip_load(double L, double Ftip)
{
    int i, n_tip = 0;
    for (i = 0; i < node_num; ++i) {
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
        if (fabs(g_x0[i] - L) < 1.0e-12) {
            n_tip++;
        }
    }
    if (n_tip == 0) {
        return;
    }
    for (i = 0; i < node_num; ++i) {
        if (fabs(g_x0[i] - L) < 1.0e-12) {
            node_fz[i] = Ftip / (double)n_tip;
        }
    }
}

static void tip_mean_disp_vel(double L,
                              double *ux, double *uy, double *uz,
                              double *vx, double *vy, double *vz)
{
    int i, n = 0;
    double sx = 0, sy = 0, sz = 0, svx = 0, svy = 0, svz = 0;

    for (i = 0; i < node_num; ++i) {
        if (!g_x0 || fabs(g_x0[i] - L) > 1.0e-12) {
            continue;
        }
        sx += node_x[i] - g_x0[i];
        sy += node_y[i] - g_y0[i];
        sz += node_z[i] - g_z0[i];
        svx += node_vx[i];
        svy += node_vy[i];
        svz += node_vz[i];
        n++;
    }
    if (n == 0) {
        *ux = *uy = *uz = *vx = *vy = *vz = 0.0;
        return;
    }
    *ux = sx / n;
    *uy = sy / n;
    *uz = sz / n;
    *vx = svx / n;
    *vy = svy / n;
    *vz = svz / n;
}

static void zero_velocity(void)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
    }
}

static int write_beam_vtk(const char *path)
{
    FILE *fp;
    int i;
    fp = fopen(path, "w");
    if (!fp) {
        return -1;
    }
    fprintf(fp, "# vtk DataFile Version 3.0\nCantilever Pure FEM\nASCII\n");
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
    fprintf(fp, "POINT_DATA %d\n", node_num);
    fprintf(fp, "VECTORS displacement double\n");
    for (i = 0; i < node_num; ++i) {
        fprintf(fp, "%.8e %.8e %.8e\n",
                node_x[i] - g_x0[i], node_y[i] - g_y0[i], node_z[i] - g_z0[i]);
    }
    fclose(fp);
    printf("[VTK] wrote %s\n", path);
    return 0;
}

int main(void)
{
    const double L = 0.20;
    const double W = 0.01;
    const double H = 0.01;
    const double E = 60.0e9;
    const double nu = 0.20;
    const double rho = 2000.0;
    const double uz_target = 1.0e-3;
    const double t_ramp = 8.0e-3;
    const double t_end = 2.5e-2;
    double Izz, uz_analytic, Fmax;
    double ux, uy, uz, vx, vy, vz, ke, se, Fnow;
    double ke_prev = 0.0;
    int step, nstep, i;
    int nx = 16, ny = 6, nz = 6;
    char path[256];
    FILE *csv;

    Izz = W * H * H * H / 12.0;
    Fmax = -uz_target * (3.0 * E * Izz) / (L * L * L);
    uz_analytic = Fmax * L * L * L / (3.0 * E * Izz);

    printf("[Driver] Cantilever Pure FEM (not EB theory gate)\n");
    printf("[Driver] Theory gates: proto_tension + proto_shear\n");
    printf("[Driver] L=%.3f Fmax=%.6e uz_EB=%.6e (reference only)\n",
           L, Fmax, uz_analytic);

#ifdef _WIN32
    system("if not exist output mkdir output");
#else
    system("mkdir -p output");
#endif

    if (prototype_initialize(4096, 8192, 8, 8) != 0) {
        return 1;
    }
    if (build_cantilever_mesh(nx, ny, nz, L, W, H) != 0) {
        prototype_finalize();
        return 1;
    }

    g_x0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    if (!g_x0 || !g_y0 || !g_z0) {
        prototype_finalize();
        return 1;
    }
    for (i = 0; i < node_num; ++i) {
        g_x0[i] = node_x[i];
        g_y0[i] = node_y[i];
        g_z0[i] = node_z[i];
    }

    fem_set_material(E, nu, rho);
    fem_set_damping(100.0);
    if (fem_setup_from_current_mesh() != 0) {
        prototype_finalize();
        return 1;
    }
    apply_bc();

    proto_dt = 1.0e-7;
    proto_t_end = t_end;
    proto_time = 0.0;
    nstep = (int)(proto_t_end / proto_dt + 0.5);

    remove("output/cantilever_eb_verify.csv");
    csv = fopen("output/cantilever_eb_verify.csv", "w");
    if (!csv) {
        prototype_finalize();
        return 1;
    }
    fprintf(csv,
            "time,Ftip,tip_Ux,tip_Uy,tip_Uz,tip_Vx,tip_Vy,tip_Vz,"
            "kinetic_energy,strain_energy,uz_analytic\n");

    for (step = 0; step <= nstep; ++step) {
        if (proto_time < t_ramp) {
            Fnow = Fmax * (proto_time / t_ramp);
        } else {
            Fnow = Fmax;
        }
        apply_tip_load(L, Fnow);
        fem_step();
        fem_compute_energies(&ke, &se);
        if (step > 100 && ke < ke_prev && ke_prev > 1.0e-16) {
            zero_velocity();
            ke = 0.0;
        }
        ke_prev = ke;

        if (step % 500 == 0) {
            tip_mean_disp_vel(L, &ux, &uy, &uz, &vx, &vy, &vz);
            fprintf(csv, "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                    proto_time, Fnow, ux, uy, uz, vx, vy, vz, ke, se, uz_analytic);
            if (step % 20000 == 0) {
                sprintf(path, "output/cantilever_eb_%05d.vtk", step);
                write_beam_vtk(path);
                printf("[FEM] t=%.4e Uz=%.6e EB=%.6e ratio=%.3f KE=%.2e\n",
                       proto_time, uz, uz_analytic, uz / uz_analytic, ke);
            }
        }
        if (proto_time > t_ramp + 5.0e-3 && ke < 1.0e-14) {
            tip_mean_disp_vel(L, &ux, &uy, &uz, &vx, &vy, &vz);
            printf("[Driver] quasi-static at t=%.4e\n", proto_time);
            break;
        }
        proto_time += proto_dt;
    }

    tip_mean_disp_vel(L, &ux, &uy, &uz, &vx, &vy, &vz);
    fem_compute_energies(&ke, &se);
    fprintf(csv, "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
            proto_time, Fmax, ux, uy, uz, vx, vy, vz, ke, se, uz_analytic);
    fclose(csv);
    write_beam_vtk("output/cantilever_eb_final.vtk");

    printf("[Driver] tip Uz=%.6e  EB=%.6e  |err|=%.1f%% (expected large: tet lock)\n",
           uz, uz_analytic, fabs(uz - uz_analytic) / fabs(uz_analytic) * 100.0);

    if (!isfinite(uz) || uz * uz_analytic <= 0.0) {
        printf("[Driver] FAIL unstable/wrong sign\n");
        prototype_finalize();
        return 1;
    }

    printf("[Driver] EXPORT_OK (cantilever demo; EB gate = tension+shear)\n");
    prototype_finalize();
    return 0;
}
