/*
 * Level 2 — Multi Tet + Multi Particle CONSTRAINED field
 *
 * All particles CONSTRAINED; no Bond; no force mapping into FEM.
 * Particles only track FEM via proxy_update (dual representation).
 *
 * Metrics:
 *   e_i = |x_p - x_interp| for each particle
 *   PASS if e_max <= tol
 *
 * Result/L2/{vtk,curve,log}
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
#include "vtk_detail.h"

static double *g_x0, *g_y0, *g_z0;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\L2 mkdir Result\\L2");
    system("if not exist Result\\L2\\vtk mkdir Result\\L2\\vtk");
    system("if not exist Result\\L2\\curve mkdir Result\\L2\\curve");
    system("if not exist Result\\L2\\log mkdir Result\\L2\\log");
#else
    system("mkdir -p Result/L2/vtk Result/L2/curve Result/L2/log");
#endif
}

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

static int build_beam(int nx, int ny, int nz, double L, double W, double H)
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
    return 0;
}

static int generate_one_particle_per_tet(double R)
{
    int t;
    if (tet_num > proto_cap_sphere) {
        return -1;
    }
    sphere_num = tet_num;
    for (t = 0; t < tet_num; ++t) {
        int n1 = tet_node1[t], n2 = tet_node2[t];
        int n3 = tet_node3[t], n4 = tet_node4[t];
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
        sphere_radius[t] = R;
        sphere_mass[t] = 1.0;
        sphere_hostTet[t] = t;
        sphere_region[t] = REGION_FEM;
        sphere_motion_mode[t] = MOTION_PROXY;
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
    bond_num = 0;
    return 0;
}

static void clear_node_force(void)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
    }
}

static void apply_left_bc(void)
{
    int i;
    fem_clear_bc();
    for (i = 0; i < node_num; ++i) {
        if (g_x0[i] <= 1.0e-12) {
            fem_fix_node(i);
        }
    }
}

static void apply_tip_load(double L, double Fz)
{
    int i, n = 0;
    for (i = 0; i < node_num; ++i) {
        if (fabs(g_x0[i] - L) < 1.0e-12) {
            n++;
        }
    }
    if (n == 0) {
        return;
    }
    for (i = 0; i < node_num; ++i) {
        if (fabs(g_x0[i] - L) < 1.0e-12) {
            node_fz[i] += Fz / (double)n;
        }
    }
}

/* Compare each CONSTRAINED particle to FEM interpolation; store |e| in sphere_fx */
static void evaluate_field_error(double *emax, double *eavg, int *n_out)
{
    int s, n_bad = 0;
    double sum = 0.0, mx = 0.0;

    for (s = 0; s < sphere_num; ++s) {
        int t = sphere_hostTet[s];
        int n1, n2, n3, n4;
        double ix, iy, iz, ex, ey, ez, e;
        int inside;

        if (t < 0 || t >= tet_num) {
            n_bad++;
            sphere_fx[s] = 1.0e30;
            continue;
        }
        n1 = tet_node1[t];
        n2 = tet_node2[t];
        n3 = tet_node3[t];
        n4 = tet_node4[t];

        shape_function_tet(sphere_N1[s], sphere_N2[s], sphere_N3[s], sphere_N4[s],
                           node_x[n1], node_x[n2], node_x[n3], node_x[n4], &ix);
        shape_function_tet(sphere_N1[s], sphere_N2[s], sphere_N3[s], sphere_N4[s],
                           node_y[n1], node_y[n2], node_y[n3], node_y[n4], &iy);
        shape_function_tet(sphere_N1[s], sphere_N2[s], sphere_N3[s], sphere_N4[s],
                           node_z[n1], node_z[n2], node_z[n3], node_z[n4], &iz);

        ex = sphere_x[s] - ix;
        ey = sphere_y[s] - iy;
        ez = sphere_z[s] - iz;
        e = sqrt(ex * ex + ey * ey + ez * ez);
        sphere_fx[s] = e; /* reuse as error scalar for VTK inspection */
        sphere_fy[s] = 0.0;
        sphere_fz[s] = 0.0;

        inside = point_in_tet(sphere_x[s], sphere_y[s], sphere_z[s],
                              node_x[n1], node_y[n1], node_z[n1],
                              node_x[n2], node_y[n2], node_z[n2],
                              node_x[n3], node_y[n3], node_z[n3],
                              node_x[n4], node_y[n4], node_z[n4]);
        if (!inside || !isfinite(e)) {
            n_bad++;
        }
        sum += e;
        if (e > mx) {
            mx = e;
        }
    }
    *emax = mx;
    *eavg = (sphere_num > 0) ? sum / (double)sphere_num : 0.0;
    *n_out = n_bad;
}

static int write_error_spheres(const char *path)
{
    /* spheres VTK already writes force; error stored in sphere_fx */
    return vtk_write_spheres(path);
}

int main(void)
{
    const double L = 0.20;
    const double W = 0.04;
    const double H = 0.04;
    const double E = 60.0e9;
    const double nu = 0.20;
    const double rho = 2000.0;
    const double Fmax = -20.0; /* small tip load -z */
    const double t_ramp = 5.0e-3;
    const double t_end = 2.0e-2;
    const double tol = 1.0e-12;
    int nx = 4, ny = 2, nz = 2; /* 4*2*2*5 = 80 tets = 80 particles */
    double dx, R;
    double emax, eavg, emax_run = 0.0;
    int i, step, nstep, n_bad, n_bad_run = 0;
    int ok = 1;
    char path[256];
    FILE *csv;
    FILE *rep;

    printf("[L2] Multi Tet Multi Particle CONSTRAINED field\n");
    ensure_dirs();

    if (prototype_initialize(2048, 4096, 4096, 8) != 0) {
        return 1;
    }
    if (build_beam(nx, ny, nz, L, W, H) != 0) {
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
    R = 0.20 * dx;
    if (generate_one_particle_per_tet(R) != 0) {
        prototype_finalize();
        return 1;
    }

    printf("[L2] nodes=%d tets=%d particles=%d bonds=%d (expect bonds=0)\n",
           node_num, tet_num, sphere_num, bond_num);

    fem_set_material(E, nu, rho);
    fem_set_damping(80.0);
    if (fem_setup_from_current_mesh() != 0) {
        prototype_finalize();
        return 1;
    }
    apply_left_bc();

    proto_dt = 1.0e-7;
    proto_time = 0.0;
    nstep = (int)(t_end / proto_dt + 0.5);

    csv = fopen("Result/L2/curve/field_error.csv", "w");
    rep = fopen("Result/L2/log/report.txt", "w");
    if (!csv || !rep) {
        prototype_finalize();
        return 1;
    }
    fprintf(csv, "time,Ftip,emax,eavg,n_outside_or_bad,tip_uz_node_mean\n");
    fprintf(rep, "Level 2 — Multi Tet Multi Particle CONSTRAINED field\n");
    fprintf(rep, "Physics: every particle is FEM field representative; no Bond; no mapping\n");
    fprintf(rep, "Metric: e_i = |x_p - x_interp|; PASS if emax<=%.3e and no outside\n", tol);
    fprintf(rep, "Mesh: nx=%d ny=%d nz=%d tets=%d particles=%d\n",
            nx, ny, nz, tet_num, sphere_num);

    /* initial */
    proxy_update();
    evaluate_field_error(&emax, &eavg, &n_bad);
    vtk_write_mesh("Result/L2/vtk/step_00000_mesh.vtk", g_x0, g_y0, g_z0);
    write_error_spheres("Result/L2/vtk/step_00000_spheres.vtk");
    fprintf(csv, "%.8e,0,%.8e,%.8e,%d,0\n", 0.0, emax, eavg, n_bad);

    for (step = 1; step <= nstep; ++step) {
        double Fnow = (proto_time < t_ramp) ? Fmax * (proto_time / t_ramp) : Fmax;
        double tip = 0.0;
        int nt = 0;

        clear_node_force();
        apply_tip_load(L, Fnow);
        fem_step();          /* pure FEM update */
        proxy_update();      /* particles follow FEM only */
        evaluate_field_error(&emax, &eavg, &n_bad);

        if (emax > emax_run) {
            emax_run = emax;
        }
        n_bad_run += n_bad;

        for (i = 0; i < node_num; ++i) {
            if (fabs(g_x0[i] - L) < 1.0e-12) {
                tip += node_z[i] - g_z0[i];
                nt++;
            }
        }
        if (nt > 0) {
            tip /= (double)nt;
        }

        if (step % 500 == 0) {
            fprintf(csv, "%.8e,%.8e,%.8e,%.8e,%d,%.8e\n",
                    proto_time, Fnow, emax, eavg, n_bad, tip);
        }
        if (step % 20000 == 0 || step == nstep) {
            sprintf(path, "Result/L2/vtk/step_%05d_mesh.vtk", step);
            vtk_write_mesh(path, g_x0, g_y0, g_z0);
            sprintf(path, "Result/L2/vtk/step_%05d_spheres.vtk", step);
            write_error_spheres(path);
            printf("[L2] t=%.4e F=%.3f emax=%.3e eavg=%.3e tip_uz=%.6e\n",
                   proto_time, Fnow, emax, eavg, tip);
        }

        if (!isfinite(emax) || emax > tol || n_bad > 0) {
            ok = 0;
        }

        proto_time += proto_dt;
    }

    if (bond_num != 0) {
        ok = 0;
        fprintf(rep, "FAIL unexpected bonds=%d\n", bond_num);
    }
    if (sphere_num != tet_num) {
        ok = 0;
        fprintf(rep, "FAIL sphere_num != tet_num\n");
    }

    fprintf(rep, "emax_run=%.6e  eavg_final=%.6e  n_bad_events=%d\n",
            emax_run, eavg, n_bad_run);
    fprintf(rep, "RESULT: %s\n", ok ? "PASS" : "FAIL");
    fclose(csv);
    fclose(rep);

    printf("[L2] emax_run=%.3e tol=%.3e  %s\n", emax_run, tol, ok ? "PASS" : "FAIL");
    printf("[L2] Result/L2/curve/field_error.csv\n");
    printf("[L2] Result/L2/log/report.txt\n");
    printf("[L2] VTK: mesh wireframe + spheres (force_x = mapping error)\n");

    prototype_finalize();
    return ok ? 0 : 1;
}
