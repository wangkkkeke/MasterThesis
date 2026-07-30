/*
 * Pure FEM simple-shear vs G theory (constrained field).
 * All nodes: ux=uz=0; z=0: uy=0; top z=a: total Fy = G*(uy/a)*A.
 * Theory: uy_top = F*a/(G*A).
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

static double *g_x0, *g_y0, *g_z0;
static char *fix_ux, *fix_uy, *fix_uz;

static int build_cube(int n, double a)
{
    int ix, iy, iz, np = n + 1;
    double h = a / (double)n;
    node_num = np * np * np;
    tet_num = 0;
    for (iz = 0; iz < np; ++iz) {
        for (iy = 0; iy < np; ++iy) {
            for (ix = 0; ix < np; ++ix) {
                int id = ix + np * (iy + np * iz);
                node_x[id] = h * ix;
                node_y[id] = h * iy;
                node_z[id] = h * iz;
                node_vx[id] = node_vy[id] = node_vz[id] = 0.0;
                node_fx[id] = node_fy[id] = node_fz[id] = 0.0;
                node_mass[id] = 0.0;
            }
        }
    }
    for (iz = 0; iz < n; ++iz) {
        for (iy = 0; iy < n; ++iy) {
            for (ix = 0; ix < n; ++ix) {
                int n000 = ix + np * (iy + np * iz);
                int n100 = (ix + 1) + np * (iy + np * iz);
                int n010 = ix + np * ((iy + 1) + np * iz);
                int n110 = (ix + 1) + np * ((iy + 1) + np * iz);
                int n001 = ix + np * (iy + np * (iz + 1));
                int n101 = (ix + 1) + np * (iy + np * (iz + 1));
                int n011 = ix + np * ((iy + 1) + np * (iz + 1));
                int n111 = (ix + 1) + np * ((iy + 1) + np * (iz + 1));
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

/* fem_fix_node fixes all DOF; for shear we need per-DOF — apply in step wrapper */
static void apply_constraints(void)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        if (fix_ux[i]) {
            node_x[i] = g_x0[i];
            node_vx[i] = 0.0;
        }
        if (fix_uy[i]) {
            node_y[i] = g_y0[i];
            node_vy[i] = 0.0;
        }
        if (fix_uz[i]) {
            node_z[i] = g_z0[i];
            node_vz[i] = 0.0;
        }
    }
}

static void apply_shear(double a, double Fy_total)
{
    int i, n = 0;
    for (i = 0; i < node_num; ++i) {
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
        if (fabs(g_z0[i] - a) < 1.0e-12 && !fix_uy[i]) {
            n++;
        }
    }
    if (n == 0) {
        return;
    }
    for (i = 0; i < node_num; ++i) {
        if (fabs(g_z0[i] - a) < 1.0e-12 && !fix_uy[i]) {
            node_fy[i] = Fy_total / (double)n;
        }
    }
}

static double top_mean_uy(double a)
{
    int i, n = 0;
    double s = 0.0;
    for (i = 0; i < node_num; ++i) {
        if (fabs(g_z0[i] - a) > 1.0e-12) {
            continue;
        }
        s += node_y[i] - g_y0[i];
        n++;
    }
    return n ? s / (double)n : 0.0;
}

int main(void)
{
    const double a = 0.1;
    const double E = 60.0e9, nu = 0.20, rho = 2000.0;
    const double G = E / (2.0 * (1.0 + nu));
    const double uy_th = 1.0e-4;
    const double T = G * uy_th / a;
    const double F = T * a * a;
    const double tol = 0.02;
    const double t_ramp = 5.0e-3, t_end = 3.0e-2;
    double uy, err, ke, se, kep = 0.0;
    int i, step, nstep, n = 8;

    printf("[Shear] Pure FEM constrained simple-shear\n");
    if (prototype_initialize(2048, 8192, 8, 8) != 0) {
        return 1;
    }
    build_cube(n, a);
    g_x0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    fix_ux = (char *)calloc((size_t)node_num, 1);
    fix_uy = (char *)calloc((size_t)node_num, 1);
    fix_uz = (char *)calloc((size_t)node_num, 1);
    for (i = 0; i < node_num; ++i) {
        g_x0[i] = node_x[i];
        g_y0[i] = node_y[i];
        g_z0[i] = node_z[i];
        fix_ux[i] = 1; /* ux=0 all */
        fix_uz[i] = 1; /* uz=0 all */
        if (g_z0[i] <= 1.0e-12) {
            fix_uy[i] = 1; /* bottom uy=0 */
        }
    }

    fem_set_material(E, nu, rho);
    fem_set_damping(100.0);
    if (fem_setup_from_current_mesh() != 0) {
        return 1;
    }
    /* Do not use fem_fix_node (all-DOF); constraints applied manually */
    fem_clear_bc();

    proto_dt = 1.0e-7;
    proto_time = 0.0;
    nstep = (int)(t_end / proto_dt + 0.5);
    printf("[Shear] F=%.6e uy_th=%.6e tets=%d\n", F, uy_th, tet_num);

    for (step = 0; step <= nstep; ++step) {
        double Fnow = (proto_time < t_ramp) ? F * (proto_time / t_ramp) : F;
        apply_shear(a, Fnow);
        fem_step();
        apply_constraints();
        fem_compute_energies(&ke, &se);
        if (step > 100 && ke < kep && kep > 1.0e-16) {
            for (i = 0; i < node_num; ++i) {
                node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
            }
            ke = 0.0;
        }
        kep = ke;
        if (step % 20000 == 0) {
            uy = top_mean_uy(a);
            printf("[Shear] t=%.4e uy=%.6e th=%.6e KE=%.2e\n",
                   proto_time, uy, uy_th, ke);
        }
        proto_time += proto_dt;
    }

    uy = top_mean_uy(a);
    err = fabs(uy - uy_th) / fabs(uy_th);
    printf("[Shear] final uy=%.6e th=%.6e rel_err=%.4f%%\n", uy, uy_th, err * 100.0);
    if (!isfinite(uy) || err > tol) {
        printf("[Shear] FAIL\n");
        prototype_finalize();
        return 1;
    }
    printf("[Shear] PASS\n");
    prototype_finalize();
    return 0;
}
