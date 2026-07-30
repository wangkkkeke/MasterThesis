/*
 * Level 1 — One Tet + One CONSTRAINED Particle
 *
 * Unified Result layout:
 *   Result/L1/vtk/
 *   Result/L1/curve/mapping_error.csv
 *   Result/L1/log/report.txt
 *
 * Physics: u_p == sum N_i u_i  (no Bond)
 * Metric:  e = |u_p - u_interp|  <= tol (1e-12)
 * Viz:     tet + sphere; curves u_fem vs u_p overlap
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
#include "vtk_detail.h"

static double *g_x0, *g_y0, *g_z0;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\L1 mkdir Result\\L1");
    system("if not exist Result\\L1\\vtk mkdir Result\\L1\\vtk");
    system("if not exist Result\\L1\\curve mkdir Result\\L1\\curve");
    system("if not exist Result\\L1\\log mkdir Result\\L1\\log");
#else
    system("mkdir -p Result/L1/vtk Result/L1/curve Result/L1/log");
#endif
}

static void set_node(int id, double x, double y, double z)
{
    node_x[id] = x;
    node_y[id] = y;
    node_z[id] = z;
    node_vx[id] = node_vy[id] = node_vz[id] = 0.0;
    node_fx[id] = node_fy[id] = node_fz[id] = 0.0;
    node_mass[id] = 1.0;
}

static void interp_particle(double *px, double *py, double *pz)
{
    double n1 = sphere_N1[0], n2 = sphere_N2[0], n3 = sphere_N3[0], n4 = sphere_N4[0];
    shape_function_tet(n1, n2, n3, n4,
                       node_x[0], node_x[1], node_x[2], node_x[3], px);
    shape_function_tet(n1, n2, n3, n4,
                       node_y[0], node_y[1], node_y[2], node_y[3], py);
    shape_function_tet(n1, n2, n3, n4,
                       node_z[0], node_z[1], node_z[2], node_z[3], pz);
}

static double particle_disp_mag(void)
{
    double dx = sphere_x[0] - 0.25;
    double dy = sphere_y[0] - 0.25;
    double dz = sphere_z[0] - 0.25;
    return sqrt(dx * dx + dy * dy + dz * dz);
}

static double interp_disp_mag(double ix, double iy, double iz)
{
    double dx = ix - 0.25;
    double dy = iy - 0.25;
    double dz = iz - 0.25;
    return sqrt(dx * dx + dy * dy + dz * dz);
}

int main(void)
{
    const double R = 0.15;
    const double tol = 1.0e-12;
    const int nstep = 40;
    const double u_amp = 1.0e-3; /* 1 mm peak on node1 */
    int i, step, ok = 1;
    int n_fail = 0;
    double emax = 0.0;
    double nsum;
    FILE *csv;
    FILE *rep;
    char prefix[256];

    printf("[L1] One Tet + One CONSTRAINED Particle — unified Result/\n");
    ensure_dirs();

    if (prototype_initialize(8, 2, 2, 2) != 0) {
        return 1;
    }

    node_num = 4;
    tet_num = 1;
    set_node(0, 0.0, 0.0, 0.0);
    set_node(1, 1.0, 0.0, 0.0);
    set_node(2, 0.0, 1.0, 0.0);
    set_node(3, 0.0, 0.0, 1.0);
    tet_node1[0] = 0;
    tet_node2[0] = 1;
    tet_node3[0] = 2;
    tet_node4[0] = 3;
    tet_region[0] = REGION_FEM;

    g_x0 = (double *)malloc(sizeof(double) * 4);
    g_y0 = (double *)malloc(sizeof(double) * 4);
    g_z0 = (double *)malloc(sizeof(double) * 4);
    for (i = 0; i < 4; ++i) {
        g_x0[i] = node_x[i];
        g_y0[i] = node_y[i];
        g_z0[i] = node_z[i];
    }

    sphere_num = 1;
    bond_num = 0;
    {
        double cx = 0.25, cy = 0.25, cz = 0.25;
        double N1, N2, N3, N4;
        sphere_x[0] = cx;
        sphere_y[0] = cy;
        sphere_z[0] = cz;
        sphere_vx[0] = sphere_vy[0] = sphere_vz[0] = 0.0;
        sphere_ax[0] = sphere_ay[0] = sphere_az[0] = 0.0;
        sphere_fx[0] = sphere_fy[0] = sphere_fz[0] = 0.0;
        sphere_radius[0] = R;
        sphere_mass[0] = 1.0;
        sphere_hostTet[0] = 0;
        sphere_region[0] = REGION_FEM;
        sphere_motion_mode[0] = MOTION_PROXY;
        barycentric(cx, cy, cz,
                    node_x[0], node_y[0], node_z[0],
                    node_x[1], node_y[1], node_z[1],
                    node_x[2], node_y[2], node_z[2],
                    node_x[3], node_y[3], node_z[3],
                    &N1, &N2, &N3, &N4);
        sphere_N1[0] = N1;
        sphere_N2[0] = N2;
        sphere_N3[0] = N3;
        sphere_N4[0] = N4;
        nsum = N1 + N2 + N3 + N4;
        printf("[L1] bind tet0<->particle0  N=(%.4f,%.4f,%.4f,%.4f) sum=%.4f\n",
               N1, N2, N3, N4, nsum);
    }

    csv = fopen("Result/L1/curve/mapping_error.csv", "w");
    rep = fopen("Result/L1/log/report.txt", "w");
    if (!csv || !rep) {
        fprintf(stderr, "[L1] cannot open Result/L1 outputs\n");
        prototype_finalize();
        return 1;
    }

    fprintf(csv,
            "t,"
            "node1_ux,"
            "u_particle_mag,u_interp_mag,"
            "u_particle_x,u_interp_x,"
            "u_particle_y,u_interp_y,"
            "u_particle_z,u_interp_z,"
            "error_pos,error_x,inside_tet\n");

    fprintf(rep, "Level 1 — One Tet + One Particle (CONSTRAINED)\n");
    fprintf(rep, "Physics: particle follows FEM by u_p = sum N_i u_i; no Bond\n");
    fprintf(rep, "Metric:  e = |x_p - x_interp| <= %.3e\n", tol);
    fprintf(rep, "Viz:     Result/L1/vtk (mesh+sphere); curve mapping_error.csv\n");
    fprintf(rep, "N=(%.8e,%.8e,%.8e,%.8e) sum=%.8e\n",
            sphere_N1[0], sphere_N2[0], sphere_N3[0], sphere_N4[0], nsum);
    fprintf(rep, "Prescribe: node1 ux = u_amp * sin(pi*t), u_amp=%.6e, nstep=%d\n",
            u_amp, nstep);

    /* Time series: node1 moves sinusoidally; others fixed */
    for (step = 0; step <= nstep; ++step) {
        double t = (double)step / (double)nstep;
        double ux1 = u_amp * sin(3.14159265358979323846 * t);
        double ix, iy, iz, epos, ex;
        int inside;

        /* reset nodal positions then apply BC-like prescribe */
        for (i = 0; i < 4; ++i) {
            node_x[i] = g_x0[i];
            node_y[i] = g_y0[i];
            node_z[i] = g_z0[i];
            node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
        }
        node_x[1] = g_x0[1] + ux1;
        node_vx[1] = u_amp * 3.14159265358979323846 * cos(3.14159265358979323846 * t);

        interp_particle(&ix, &iy, &iz);
        proxy_update();

        ex = sphere_x[0] - ix;
        epos = sqrt(ex * ex +
                    (sphere_y[0] - iy) * (sphere_y[0] - iy) +
                    (sphere_z[0] - iz) * (sphere_z[0] - iz));
        if (epos > emax) {
            emax = epos;
        }
        inside = point_in_tet(sphere_x[0], sphere_y[0], sphere_z[0],
                              node_x[0], node_y[0], node_z[0],
                              node_x[1], node_y[1], node_z[1],
                              node_x[2], node_y[2], node_z[2],
                              node_x[3], node_y[3], node_z[3]);

        fprintf(csv,
                "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%d\n",
                t, ux1,
                particle_disp_mag(), interp_disp_mag(ix, iy, iz),
                sphere_x[0] - 0.25, ix - 0.25,
                sphere_y[0] - 0.25, iy - 0.25,
                sphere_z[0] - 0.25, iz - 0.25,
                epos, fabs(ex), inside);

        if (!isfinite(epos) || epos > tol || !inside) {
            n_fail++;
            ok = 0;
        }

        if (step == 0 || step == nstep / 2 || step == nstep) {
            sprintf(prefix, "Result/L1/vtk/step_%03d", step);
            vtk_write_all_detail(prefix, g_x0, g_y0, g_z0);
            printf("[L1] t=%.3f node1_ux=%.6e e=%.3e inside=%d\n",
                   t, ux1, epos, inside);
        }
    }

    fprintf(rep, "emax=%.6e  n_fail=%d / %d\n", emax, n_fail, nstep + 1);
    fprintf(rep, "PASS rule: emax<=tol AND all samples inside tet AND no Bond\n");
    if (bond_num != 0) {
        ok = 0;
        fprintf(rep, "FAIL: unexpected bonds=%d\n", bond_num);
    }
    fprintf(rep, "RESULT: %s\n", ok ? "PASS" : "FAIL");
    fclose(csv);
    fclose(rep);

    printf("[L1] emax=%.3e tol=%.3e  %s\n", emax, tol, ok ? "PASS" : "FAIL");
    printf("[L1] Result/L1/curve/mapping_error.csv\n");
    printf("[L1] Result/L1/log/report.txt\n");
    printf("[L1] Result/L1/vtk/step_*_{mesh,spheres,...}.vtk\n");
    printf("[L1] plot tip: u_particle_x vs u_interp_x should overlap\n");

    prototype_finalize();
    return ok ? 0 : 1;
}
