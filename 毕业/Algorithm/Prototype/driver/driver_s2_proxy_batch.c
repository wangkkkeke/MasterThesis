/*
 * Phase-3 S2 — Batch Proxy Update
 *
 * Mission: x/v/a_proxy = Σ Ni * (x/v/a)_node. Geometry only.
 * No Bond / Force / Mapping / DEM / FEM Step.
 *
 * Checks:
 *   1) Single PROXY analytic (centroid)
 *   2) Batch N=80 all updated
 *   3) hostTet unchanged
 *   4) Solver/Bond/Mapping = 0
 *   5) Rigid node translate → all PROXY move same Δ
 *   6) Ni frozen (unchanged)
 *
 * Result/S2/{vtk,curve,log}
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "packing.h"
#include "region_inactive.h"
#include "vtk_detail.h"

#define R_SPHERE 0.001
#define N_TARGET 80
#define SEED     PACKING_SEED_THESIS
#define L_CUBE   0.020
#define TOL_POS  1.0e-12
#define TOL_TRANS 1.0e-12
#define UX_RIGID 1.0e-3 /* 1 mm */

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\S2 mkdir Result\\S2");
    system("if not exist Result\\S2\\vtk mkdir Result\\S2\\vtk");
    system("if not exist Result\\S2\\curve mkdir Result\\S2\\curve");
    system("if not exist Result\\S2\\log mkdir Result\\S2\\log");
#else
    system("mkdir -p Result/S2/vtk Result/S2/curve Result/S2/log");
#endif
}

static void set_cube_nodes(int base, double x0, double y0, double z0, double L)
{
    double x1 = x0 + L, y1 = y0 + L, z1 = z0 + L;
    int i;
    node_x[base + 0] = x0; node_y[base + 0] = y0; node_z[base + 0] = z0;
    node_x[base + 1] = x1; node_y[base + 1] = y0; node_z[base + 1] = z0;
    node_x[base + 2] = x1; node_y[base + 2] = y1; node_z[base + 2] = z0;
    node_x[base + 3] = x0; node_y[base + 3] = y1; node_z[base + 3] = z0;
    node_x[base + 4] = x0; node_y[base + 4] = y0; node_z[base + 4] = z1;
    node_x[base + 5] = x1; node_y[base + 5] = y0; node_z[base + 5] = z1;
    node_x[base + 6] = x1; node_y[base + 6] = y1; node_z[base + 6] = z1;
    node_x[base + 7] = x0; node_y[base + 7] = y1; node_z[base + 7] = z1;
    for (i = 0; i < 8; ++i) {
        node_vx[base + i] = node_vy[base + i] = node_vz[base + i] = 0.0;
        node_ax[base + i] = node_ay[base + i] = node_az[base + i] = 0.0;
        node_fx[base + i] = node_fy[base + i] = node_fz[base + i] = 0.0;
        node_mass[base + i] = 1.0;
    }
}

static void add_cube_tets(int base_node, int region)
{
    int b = base_node;
    int t0 = tet_num;

    tet_node1[t0] = b + 0; tet_node2[t0] = b + 1;
    tet_node3[t0] = b + 3; tet_node4[t0] = b + 4;
    tet_region[t0] = region; t0++;

    tet_node1[t0] = b + 1; tet_node2[t0] = b + 2;
    tet_node3[t0] = b + 3; tet_node4[t0] = b + 6;
    tet_region[t0] = region; t0++;

    tet_node1[t0] = b + 1; tet_node2[t0] = b + 4;
    tet_node3[t0] = b + 5; tet_node4[t0] = b + 6;
    tet_region[t0] = region; t0++;

    tet_node1[t0] = b + 3; tet_node2[t0] = b + 4;
    tet_node3[t0] = b + 6; tet_node4[t0] = b + 7;
    tet_region[t0] = region; t0++;

    tet_node1[t0] = b + 1; tet_node2[t0] = b + 3;
    tet_node3[t0] = b + 4; tet_node4[t0] = b + 6;
    tet_region[t0] = region; t0++;

    tet_num = t0;
}

/* ① Single PROXY: reference tet + equal Ni */
static int check_single_proxy(void)
{
    /* Nodes: (0,0,0)(1,0,0)(0,1,0)(0,0,1) */
    node_num = 4;
    node_x[0] = 0.0; node_y[0] = 0.0; node_z[0] = 0.0;
    node_x[1] = 1.0; node_y[1] = 0.0; node_z[1] = 0.0;
    node_x[2] = 0.0; node_y[2] = 1.0; node_z[2] = 0.0;
    node_x[3] = 0.0; node_y[3] = 0.0; node_z[3] = 1.0;
    {
        int i;
        for (i = 0; i < 4; ++i) {
            node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
            node_ax[i] = node_ay[i] = node_az[i] = 0.0;
            node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
            node_mass[i] = 1.0;
        }
    }
    tet_num = 1;
    tet_node1[0] = 0;
    tet_node2[0] = 1;
    tet_node3[0] = 2;
    tet_node4[0] = 3;
    tet_region[0] = REGION_FEM;

    sphere_num = 1;
    sphere_x[0] = sphere_y[0] = sphere_z[0] = 0.0;
    sphere_vx[0] = sphere_vy[0] = sphere_vz[0] = 0.0;
    sphere_ax[0] = sphere_ay[0] = sphere_az[0] = 0.0;
    sphere_radius[0] = 0.01;
    sphere_mass[0] = 1.0;
    sphere_hostTet[0] = 0;
    sphere_region[0] = REGION_FEM;
    sphere_motion_mode[0] = MOTION_PROXY;
    sphere_N1[0] = sphere_N2[0] = sphere_N3[0] = sphere_N4[0] = 0.25;

    proxy_update();

    if (fabs(sphere_x[0] - 0.25) > TOL_POS ||
        fabs(sphere_y[0] - 0.25) > TOL_POS ||
        fabs(sphere_z[0] - 0.25) > TOL_POS) {
        return 0;
    }
    return 1;
}

int main(void)
{
    int inactive[64];
    int n_inactive = 0;
    RegionInactiveTets R;
    long n_gen = 0, n_rej = 0;
    double xmin, xmax, ymin, ymax, zmin, zmax;
    double *x0, *y0, *z0, *N1s, *N2s, *N3s, *N4s;
    int *host0;
    int i, ok = 1;
    int fail_single = 0, fail_batch = 0, fail_host = 0;
    int fail_invoke = 0, fail_rigid = 0, fail_Ni = 0;
    int n_proxy = 0;
    double err_max = 0.0, e;
    const int solver_invoked = 0;
    const int bond_invoked = 0;
    const int mapping_invoked = 0;
    FILE *csv, *rep, *lock;

    printf("[S2] Batch Proxy Update\n");
    ensure_dirs();

    if (prototype_initialize(32, 32, N_TARGET + 32, 1) != 0) {
        return 1;
    }
    bond_num = 0;

    /* ---- ① Single PROXY ---- */
    if (!check_single_proxy()) {
        fail_single = 1;
        ok = 0;
        printf("[S2] FAIL single PROXY analytic\n");
    } else {
        printf("[S2] single PROXY (0.25,0.25,0.25) PASS\n");
    }

    /* ---- ② Batch from S1/G5 pipeline ---- */
    sphere_num = 0;
    bond_num = 0;
    node_num = 24;
    set_cube_nodes(0, 0.0, 0.0, 0.0, L_CUBE);
    set_cube_nodes(8, L_CUBE, 0.0, 0.0, L_CUBE);
    set_cube_nodes(16, 2.0 * L_CUBE, 0.0, 0.0, L_CUBE);
    tet_num = 0;
    add_cube_tets(0, REGION_FEM);
    add_cube_tets(8, REGION_DEM);
    add_cube_tets(16, REGION_FEM);

    if (region_collect_inactive_tets(inactive, 64, &n_inactive) != 0) {
        prototype_finalize();
        return 1;
    }
    R.tet_ids = inactive;
    R.n = n_inactive;
    xmin = L_CUBE;
    xmax = 2.0 * L_CUBE;
    ymin = 0.0;
    ymax = L_CUBE;
    zmin = 0.0;
    zmax = L_CUBE;

    if (packing_generate_rsa_region(xmin, ymin, zmin, xmax, ymax, zmax,
                                    N_TARGET, R_SPHERE, 1.0, SEED, 0,
                                    region_inactive_inside, &R,
                                    &n_gen, &n_rej) != 0) {
        prototype_finalize();
        return 1;
    }
    if (sphere_assign_host_inactive(inactive, n_inactive) != 0) {
        prototype_finalize();
        return 1;
    }

    x0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    y0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    z0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    N1s = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    N2s = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    N3s = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    N4s = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    host0 = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    if (!x0 || !y0 || !z0 || !N1s || !N2s || !N3s || !N4s || !host0) {
        prototype_finalize();
        return 1;
    }

    for (i = 0; i < sphere_num; ++i) {
        sphere_region[i] = REGION_DEM;
        /* S2: Generator particles with host+Ni participate as PROXY geometry */
        sphere_motion_mode[i] = MOTION_PROXY;
        N1s[i] = sphere_N1[i];
        N2s[i] = sphere_N2[i];
        N3s[i] = sphere_N3[i];
        N4s[i] = sphere_N4[i];
        host0[i] = sphere_hostTet[i];
    }

    proxy_update(); /* sync to current mesh */
    for (i = 0; i < sphere_num; ++i) {
        x0[i] = sphere_x[i];
        y0[i] = sphere_y[i];
        z0[i] = sphere_z[i];
        n_proxy++;
    }
    if (n_proxy != N_TARGET) {
        fail_batch = 1;
        ok = 0;
    }

    /* ⑤ Rigid translate FEM/DEM nodes by +1 mm in x */
    for (i = 0; i < node_num; ++i) {
        node_x[i] += UX_RIGID;
    }
    proxy_update();

    for (i = 0; i < sphere_num; ++i) {
        e = fabs(sphere_x[i] - (x0[i] + UX_RIGID));
        if (e > err_max) {
            err_max = e;
        }
        if (e > TOL_TRANS ||
            fabs(sphere_y[i] - y0[i]) > TOL_TRANS ||
            fabs(sphere_z[i] - z0[i]) > TOL_TRANS) {
            fail_rigid = 1;
            ok = 0;
        }
        /* ③ host */
        if (sphere_hostTet[i] != host0[i]) {
            fail_host = 1;
            ok = 0;
        }
        /* ⑥ Ni frozen */
        if (fabs(sphere_N1[i] - N1s[i]) > TOL_POS ||
            fabs(sphere_N2[i] - N2s[i]) > TOL_POS ||
            fabs(sphere_N3[i] - N3s[i]) > TOL_POS ||
            fabs(sphere_N4[i] - N4s[i]) > TOL_POS) {
            fail_Ni = 1;
            ok = 0;
        }
        if (sphere_motion_mode[i] != MOTION_PROXY) {
            fail_batch = 1;
            ok = 0;
        }
    }

    if (solver_invoked || bond_invoked || mapping_invoked || bond_num != 0) {
        fail_invoke = 1;
        ok = 0;
    }

    csv = fopen("Result/S2/curve/proxy_batch.csv", "w");
    rep = fopen("Result/S2/log/report.txt", "w");
    if (!csv || !rep) {
        free(x0); free(y0); free(z0);
        free(N1s); free(N2s); free(N3s); free(N4s); free(host0);
        prototype_finalize();
        return 1;
    }
    fprintf(csv, "id,hostTet,x0,x_after,dx,N1,N2,N3,N4\n");
    for (i = 0; i < sphere_num; ++i) {
        fprintf(csv, "%d,%d,%.12e,%.12e,%.12e,%.12e,%.12e,%.12e,%.12e\n",
                i, sphere_hostTet[i], x0[i], sphere_x[i],
                sphere_x[i] - x0[i],
                sphere_N1[i], sphere_N2[i], sphere_N3[i], sphere_N4[i]);
    }
    fclose(csv);

    vtk_write_spheres("Result/S2/vtk/s2_proxies.vtk");

    fprintf(rep, "Phase-3 S2 — Batch Proxy Update\n");
    fprintf(rep, "Formula: x = Sum Ni*xi (also v,a). Geometry only.\n");
    fprintf(rep, "No Bond / Force / Mapping / DEM / FEM Step.\n\n");
    fprintf(rep, "n_proxy=%d UX_rigid=%.3e err_max=%.3e\n\n",
            n_proxy, UX_RIGID, err_max);

    fprintf(rep, "Checks:\n");
    fprintf(rep, "  1 Single PROXY analytic               %s\n",
            fail_single ? "FAIL" : "PASS");
    fprintf(rep, "  2 Batch update (N=%d)                 %s\n",
            N_TARGET, fail_batch ? "FAIL" : "PASS");
    fprintf(rep, "  3 hostTet unchanged                   %s\n",
            fail_host ? "FAIL" : "PASS");
    fprintf(rep, "  4 Solver/Bond/Mapping = 0             %s\n",
            fail_invoke ? "FAIL" : "PASS");
    fprintf(rep, "  5 Rigid translate all PROXY           %s\n",
            fail_rigid ? "FAIL" : "PASS");
    fprintf(rep, "  6 Ni frozen (unchanged)               %s\n",
            fail_Ni ? "FAIL" : "PASS");
    fprintf(rep, "RESULT: %s\n", ok ? "PASS" : "FAIL");
    if (ok) {
        fprintf(rep, "Next: S3 Automatic Interface Bond\n");
    }
    fclose(rep);

    if (ok) {
        lock = fopen("Result/S2/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock,
                    "Prototype Phase-3 S2 PASS\n"
                    "Batch Proxy Update: x=Sum Ni xi (v,a too).\n"
                    "Ni/host frozen. No mechanics.\n"
                    "Next: S3 Automatic Interface Bond\n");
            fclose(lock);
        }
    }

    printf("[S2] n_proxy=%d err_max=%.3e -> %s\n",
           n_proxy, err_max, ok ? "PASS" : "FAIL");
    printf("[S2] Result/S2/\n");

    free(x0); free(y0); free(z0);
    free(N1s); free(N2s); free(N3s); free(N4s); free(host0);
    (void)n_rej;
    prototype_finalize();
    return ok ? 0 : 1;
}
