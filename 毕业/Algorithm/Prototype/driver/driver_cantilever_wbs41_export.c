/*
 * WBS-4.1 cantilever — full 0.5 s export for thesis Fig 4-2/4-3/4-4.
 * Same physics as driver_f2_pure_fem_cantilever.c; does NOT change F2 gates.
 * Writes output/cantilever_wbs41.csv (+ VTK) and Result/F2/curve/tip_history_full.csv
 *
 * Build: make wbs41_export
 * Run:   proto_wbs41_export   (or ./proto_wbs41_export)
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#ifndef isfinite
#ifdef _MSC_VER
#define isfinite(x) _finite(x)
#endif
#endif

#include "proto_api.h"
#include "fem_setup.h"

#define CSV_EVERY   500L      /* dt=1e-7 -> 50 us */
#define VTK_EVERY   200000L   /* 20 ms, match prior series naming */
#define LOG_EVERY   500000L

static double *g_x0, *g_y0, *g_z0;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist output mkdir output");
    system("if not exist Result mkdir Result");
    system("if not exist Result\\F2 mkdir Result\\F2");
    system("if not exist Result\\F2\\curve mkdir Result\\F2\\curve");
#else
    system("mkdir -p output Result/F2/curve");
#endif
}

static int build_mesh(int nx, int ny, int nz, double L, double W, double H)
{
    int ix, iy, iz;
    int nxp = nx + 1, nyp = ny + 1, nzp = nz + 1;
    int n_nodes = nxp * nyp * nzp;
    double dx = L / (double)nx;
    double dy = W / (double)ny;
    double dz = H / (double)nz;

    if (n_nodes > proto_cap_node || nx * ny * nz * 5 > proto_cap_tet) {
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
                int loc[8], t = tet_num;
                loc[0] = n000; loc[1] = n100; loc[2] = n110; loc[3] = n010;
                loc[4] = n001; loc[5] = n101; loc[6] = n111; loc[7] = n011;
                tet_node1[t] = loc[0]; tet_node2[t] = loc[1]; tet_node3[t] = loc[3]; tet_node4[t] = loc[4]; tet_region[t] = REGION_FEM; t++;
                tet_node1[t] = loc[1]; tet_node2[t] = loc[2]; tet_node3[t] = loc[3]; tet_node4[t] = loc[6]; tet_region[t] = REGION_FEM; t++;
                tet_node1[t] = loc[1]; tet_node2[t] = loc[4]; tet_node3[t] = loc[5]; tet_node4[t] = loc[6]; tet_region[t] = REGION_FEM; t++;
                tet_node1[t] = loc[3]; tet_node2[t] = loc[4]; tet_node3[t] = loc[6]; tet_node4[t] = loc[7]; tet_region[t] = REGION_FEM; t++;
                tet_node1[t] = loc[1]; tet_node2[t] = loc[3]; tet_node3[t] = loc[4]; tet_node4[t] = loc[6]; tet_region[t] = REGION_FEM; t++;
                tet_num = t;
            }
        }
    }
    printf("[WBS41] mesh nodes=%d tets=%d\n", node_num, tet_num);
    return 0;
}

static void apply_bc(void)
{
    int i;
    fem_clear_bc();
    for (i = 0; i < node_num; ++i) {
        if (g_x0[i] <= 1.0e-12) fem_fix_node(i);
    }
}

static void clear_node_force(void)
{
    int i;
    for (i = 0; i < node_num; ++i) node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
}

static void apply_tip_load_z(double L, double Fz)
{
    int i, n = 0;
    for (i = 0; i < node_num; ++i) if (fabs(g_x0[i] - L) < 1.0e-9) n++;
    if (n == 0) return;
    for (i = 0; i < node_num; ++i) {
        if (fabs(g_x0[i] - L) < 1.0e-9) node_fz[i] += Fz / (double)n;
    }
}

static void tip_mean_disp_vel(double L, double *ux, double *uy, double *uz,
                              double *vx, double *vy, double *vz)
{
    int i, n = 0;
    double sx = 0, sy = 0, sz = 0, svx = 0, svy = 0, svz = 0;
    for (i = 0; i < node_num; ++i) {
        if (fabs(g_x0[i] - L) > 1.0e-9) continue;
        sx += node_x[i] - g_x0[i]; sy += node_y[i] - g_y0[i]; sz += node_z[i] - g_z0[i];
        svx += node_vx[i]; svy += node_vy[i]; svz += node_vz[i]; n++;
    }
    if (n == 0) { *ux = *uy = *uz = *vx = *vy = *vz = 0.0; return; }
    *ux = sx / n; *uy = sy / n; *uz = sz / n;
    *vx = svx / n; *vy = svy / n; *vz = svz / n;
}

static void zero_velocity(void)
{
    int i;
    for (i = 0; i < node_num; ++i) node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
}

static int write_vtk(const char *path)
{
    FILE *fp = fopen(path, "w");
    int i;
    if (!fp) return -1;
    fprintf(fp, "# vtk DataFile Version 3.0\nCantilever WBS-4.1\nASCII\n");
    fprintf(fp, "DATASET UNSTRUCTURED_GRID\nPOINTS %d double\n", node_num);
    for (i = 0; i < node_num; ++i)
        fprintf(fp, "%.8e %.8e %.8e\n", node_x[i], node_y[i], node_z[i]);
    fprintf(fp, "CELLS %d %d\n", tet_num, tet_num * 5);
    for (i = 0; i < tet_num; ++i)
        fprintf(fp, "4 %d %d %d %d\n", tet_node1[i], tet_node2[i], tet_node3[i], tet_node4[i]);
    fprintf(fp, "CELL_TYPES %d\n", tet_num);
    for (i = 0; i < tet_num; ++i) fprintf(fp, "10\n");
    fprintf(fp, "POINT_DATA %d\nVECTORS displacement double\n", node_num);
    for (i = 0; i < node_num; ++i)
        fprintf(fp, "%.8e %.8e %.8e\n", node_x[i]-g_x0[i], node_y[i]-g_y0[i], node_z[i]-g_z0[i]);
    fclose(fp);
    printf("[WBS41] VTK %s\n", path);
    return 0;
}

static void write_csv_row(FILE *csv, double t, double Fnow, double uz_analytic)
{
    double ux, uy, uz, vx, vy, vz, ke, se;
    tip_mean_disp_vel(1.0, &ux, &uy, &uz, &vx, &vy, &vz);
    fem_compute_energies(&ke, &se);
    fprintf(csv, "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
            t, Fnow, ux, uy, uz, vx, vy, vz, ke, se, uz_analytic);
}

int main(void)
{
    const double L = 1.0, W = 0.01, H = 0.01;
    const int nx = 12, ny = 2, nz = 2;
    const double E = 6.0e10, nu = 0.20, rho = 2000.0;
    const double Fz = -80.0, t_ramp = 1.0e-3, DT = 1.0e-7;
    const long N_STEPS = 5000000L; /* 0.5 s, match Abaqus T_PERIOD */
    const double uz_EB = Fz * L * L * L / (3.0 * E * (W * H * H * H / 12.0));
    long step;
    int i;
    double Fnow, ke_prev = 0.0, ke, se;
    char vpath[256];
    FILE *csv_out, *csv_f2;

    printf("[WBS41] export T=0.5 s dt=%.1e Fz=%.1f (figure pipeline)\n", DT, Fz);
    ensure_dirs();

    if (prototype_initialize(4096, 8192, 8, 8) != 0) return 1;
    if (build_mesh(nx, ny, nz, L, W, H) != 0) { prototype_finalize(); return 1; }

    g_x0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    if (!g_x0 || !g_y0 || !g_z0) { prototype_finalize(); return 1; }
    for (i = 0; i < node_num; ++i) { g_x0[i] = node_x[i]; g_y0[i] = node_y[i]; g_z0[i] = node_z[i]; }

    fem_set_material(E, nu, rho);
    fem_set_damping(60.0);
    if (fem_setup_from_current_mesh() != 0) { prototype_finalize(); return 1; }
    apply_bc();

    proto_dt = DT;
    proto_time = 0.0;

    csv_out = fopen("output/cantilever_wbs41.csv", "w");
    csv_f2 = fopen("Result/F2/curve/tip_history_full.csv", "w");
    if (!csv_out || !csv_f2) { prototype_finalize(); return 1; }
    fprintf(csv_out, "time,Ftip,tip_Ux,tip_Uy,tip_Uz,tip_Vx,tip_Vy,tip_Vz,kinetic_energy,strain_energy,uz_analytic\n");
    fprintf(csv_f2, "time,tip_Ux,tip_Uy,tip_Uz,tip_Vx,tip_Vy,tip_Vz,Ek,Ei,Etotal\n");

    for (step = 0; step <= N_STEPS; ++step) {
        Fnow = (proto_time < t_ramp) ? Fz * (proto_time / t_ramp) : Fz;
        clear_node_force();
        apply_tip_load_z(L, Fnow);
        fem_step();

        if (proto_time > t_ramp) {
            fem_compute_energies(&ke, &se);
            if (ke < ke_prev && ke_prev > 1.0e-14) { zero_velocity(); ke = 0.0; }
            ke_prev = ke;
        }

        if (step % CSV_EVERY == 0 || step == N_STEPS) {
            double ux, uy, uz, vx, vy, vz;
            write_csv_row(csv_out, proto_time, Fnow, uz_EB);
            tip_mean_disp_vel(L, &ux, &uy, &uz, &vx, &vy, &vz);
            fem_compute_energies(&ke, &se);
            fprintf(csv_f2, "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                    proto_time, ux, uy, uz, vx, vy, vz, ke, se, ke + se);
        }

        if (step % VTK_EVERY == 0 || step == N_STEPS) {
            sprintf(vpath, "output/cantilever_wbs41_%05ld.vtk", step);
            write_vtk(vpath);
        }

        if (step % LOG_EVERY == 0) {
            double ux, uy, uz, vx, vy, vz;
            tip_mean_disp_vel(L, &ux, &uy, &uz, &vx, &vy, &vz);
            printf("[WBS41] t=%.4f uz=%.6e\n", proto_time, uz);
        }
        proto_time += proto_dt;
    }

    write_vtk("output/cantilever_wbs41_final.vtk");
    fclose(csv_out);
    fclose(csv_f2);

    {
        double ux, uy, uz, vx, vy, vz;
        tip_mean_disp_vel(L, &ux, &uy, &uz, &vx, &vy, &vz);
        printf("[WBS41] done tip_Uz=%.6e (EB=%.6e)\n", uz, uz_EB);
    }

    free(g_x0); free(g_y0); free(g_z0);
    prototype_finalize();
    return 0;
}
