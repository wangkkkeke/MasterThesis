/*
 * Pure FEM uniaxial tension patch — must match EA theory before bending.
 * Bar along x: L=1, A=0.01^2, fixed at x=0, F at x=L.
 * Target: |ux - F*L/(E*A)| / |ux_th| <= 1%.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef isfinite
#ifdef _MSC_VER
#define isfinite(x) _finite(x)
#endif
#endif

#include "proto_api.h"
#include "fem_setup.h"

static double *g_x0, *g_y0, *g_z0;

static int build_bar(int nx, int ny, int nz, double L, double W, double H)
{
    int ix, iy, iz, nxp = nx + 1, nyp = ny + 1, nzp = nz + 1;
    double dx = L / (double)nx, dy = W / (double)ny, dz = H / (double)nz;

    node_num = nxp * nyp * nzp;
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
    return 0;
}

static void apply_end_load(double L, double Fx)
{
    int i, n = 0;
    for (i = 0; i < node_num; ++i) {
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
        if (fabs(g_x0[i] - L) < 1.0e-12) {
            n++;
        }
    }
    for (i = 0; i < node_num; ++i) {
        if (fabs(g_x0[i] - L) < 1.0e-12) {
            node_fx[i] = Fx / (double)n;
        }
    }
}

static double tip_mean_ux(double L)
{
    int i, n = 0;
    double s = 0.0;
    for (i = 0; i < node_num; ++i) {
        if (fabs(g_x0[i] - L) > 1.0e-12) {
            continue;
        }
        s += node_x[i] - g_x0[i];
        n++;
    }
    return n ? s / (double)n : 0.0;
}

int main(void)
{
    const double L = 1.0, W = 0.01, H = 0.01;
    const double E = 60.0e9, nu = 0.20, rho = 2000.0;
    const double A = W * H;
    const double ux_target = 1.0e-4; /* 0.1 mm, small strain */
    const double Fmax = E * A * ux_target / L;
    const double ux_th = Fmax * L / (E * A);
    const double tol = 0.01;
    const double t_ramp = 5.0e-3;
    const double t_end = 4.0e-2;
    double ux, err, ke, se;
    int i, step, nstep;
    int nx = 10, ny = 2, nz = 2;

    printf("[Tension] Pure FEM uniaxial verification\n");
    if (prototype_initialize(512, 1024, 8, 8) != 0) {
        return 1;
    }
    if (build_bar(nx, ny, nz, L, W, H) != 0) {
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

    fem_set_material(E, nu, rho);
    fem_set_damping(80.0);
    if (fem_setup_from_current_mesh() != 0) {
        return 1;
    }
    fem_clear_bc();
    for (i = 0; i < node_num; ++i) {
        if (g_x0[i] <= 1.0e-12) {
            fem_fix_node(i);
        }
    }

    proto_dt = 1.0e-7;
    proto_time = 0.0;
    nstep = (int)(t_end / proto_dt + 0.5);

    printf("[Tension] F=%.6e N  ux_th=%.6e  tets=%d\n", Fmax, ux_th, tet_num);

    for (step = 0; step <= nstep; ++step) {
        double Fnow = (proto_time < t_ramp) ? Fmax * (proto_time / t_ramp) : Fmax;
        apply_end_load(L, Fnow);
        fem_step();
        if (step % 20000 == 0) {
            ux = tip_mean_ux(L);
            fem_compute_energies(&ke, &se);
            printf("[Tension] t=%.4e ux=%.6e th=%.6e KE=%.2e SE=%.2e\n",
                   proto_time, ux, ux_th, ke, se);
        }
        proto_time += proto_dt;
    }

    ux = tip_mean_ux(L);
    err = fabs(ux - ux_th) / fabs(ux_th);
    printf("[Tension] final ux=%.6e th=%.6e rel_err=%.4f%%\n",
           ux, ux_th, err * 100.0);

    if (!isfinite(ux) || err > tol) {
        printf("[Tension] FAIL (tol=%.1f%%)\n", tol * 100.0);
        prototype_finalize();
        return 1;
    }
    printf("[Tension] PASS\n");
    prototype_finalize();
    return 0;
}
