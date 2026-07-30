/*
 * Phase-2 G5-4 — DEM Region Automatic Filling
 *
 * Mission: fill Inactive DEM region + host association.
 * Output: Particle list ready for Solver (no dynamics).
 *
 * Pipeline:
 *   Tet Mesh → Inactive list → PackingGenerator(RSA+Region)
 *            → Host Search (host_id + N1..N4)
 *
 * No Bond / Mapping / DEM / FEM step. Solver Invoked = 0.
 * Result/G5-4/{vtk,curve,log,fig}
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "proto_api.h"
#include "packing.h"
#include "packing_fig.h"
#include "region_inactive.h"
#include "vtk_detail.h"

#define R_SPHERE 0.001
#define N_TARGET 80
#define SEED     PACKING_SEED_THESIS
#define TOL_N    1.0e-9
#define L_CUBE   0.020  /* 20 mm cubes */

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\G5-4 mkdir Result\\G5-4");
    system("if not exist Result\\G5-4\\vtk mkdir Result\\G5-4\\vtk");
    system("if not exist Result\\G5-4\\curve mkdir Result\\G5-4\\curve");
    system("if not exist Result\\G5-4\\log mkdir Result\\G5-4\\log");
    system("if not exist Result\\G5-4\\fig mkdir Result\\G5-4\\fig");
#else
    system("mkdir -p Result/G5-4/vtk Result/G5-4/curve Result/G5-4/log Result/G5-4/fig");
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

static int count_multi_host(const int *inactive, int n_inactive)
{
    int *cnt;
    int i, h, multi = 0;

    cnt = (int *)calloc((size_t)tet_num, sizeof(int));
    if (!cnt) {
        return -1;
    }
    for (i = 0; i < sphere_num; ++i) {
        h = sphere_hostTet[i];
        if (h >= 0 && h < tet_num) {
            cnt[h]++;
        }
    }
    for (i = 0; i < n_inactive; ++i) {
        h = inactive[i];
        if (h >= 0 && h < tet_num && cnt[h] > 1) {
            multi++;
        }
    }
    free(cnt);
    return multi;
}

int main(void)
{
    int inactive[64];
    int n_inactive = 0;
    RegionInactiveTets R;
    long n_gen = 0, n_rej = 0;
    double xmin, ymin, zmin, xmax, ymax, zmax;
    double sumN;
    int i, h, ok = 1;
    int fail_fill = 0, fail_host = 0, fail_inactive = 0;
    int fail_bary = 0, fail_solver = 0, fail_n = 0;
    int n_multi;
    const int solver_invoked = 0;
    FILE *csv, *rep, *lock;

    printf("[G5-4] DEM Region Automatic Filling\n");
    ensure_dirs();

    if (prototype_initialize(32, 32, N_TARGET + 32, 1) != 0) {
        return 1;
    }
    bond_num = 0;
    sphere_num = 0;

    /* FEM | DEM | FEM along x, each cube 20 mm */
    node_num = 24;
    set_cube_nodes(0, 0.0, 0.0, 0.0, L_CUBE);           /* FEM */
    set_cube_nodes(8, L_CUBE, 0.0, 0.0, L_CUBE);         /* DEM inactive */
    set_cube_nodes(16, 2.0 * L_CUBE, 0.0, 0.0, L_CUBE);  /* FEM */

    tet_num = 0;
    add_cube_tets(0, REGION_FEM);
    add_cube_tets(8, REGION_DEM);
    add_cube_tets(16, REGION_FEM);

    if (region_collect_inactive_tets(inactive, 64, &n_inactive) != 0 ||
        n_inactive != 5) {
        printf("[G5-4] FAIL inactive count=%d expect=5\n", n_inactive);
        prototype_finalize();
        return 1;
    }

    R.tet_ids = inactive;
    R.n = n_inactive;

    /* Sampling AABB = DEM cube */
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

    /* motion / region labels for Solver-ready Particle list */
    for (i = 0; i < sphere_num; ++i) {
        sphere_region[i] = REGION_DEM;
        sphere_motion_mode[i] = MOTION_FREE;
    }

    /* ---- Acceptance ---- */
    if (sphere_num != N_TARGET) {
        fail_n = 1;
        ok = 0;
    }
    if (sphere_num < 1 || n_inactive < 1) {
        fail_fill = 1;
        ok = 0;
    }
    for (i = 0; i < sphere_num; ++i) {
        h = sphere_hostTet[i];
        if (h == HOST_INVALID) {
            fail_host = 1;
            ok = 0;
        } else if (h < 0 || h >= tet_num) {
            fail_host = 1;
            ok = 0;
        } else if (tet_region[h] != REGION_DEM) {
            fail_inactive = 1;
            ok = 0;
        }
        sumN = sphere_N1[i] + sphere_N2[i] + sphere_N3[i] + sphere_N4[i];
        if (fabs(sumN - 1.0) > TOL_N) {
            fail_bary = 1;
            ok = 0;
        }
    }
    if (solver_invoked != 0 || bond_num != 0) {
        fail_solver = 1;
        ok = 0;
    }
    n_multi = count_multi_host(inactive, n_inactive);

    csv = fopen("Result/G5-4/curve/particles.csv", "w");
    rep = fopen("Result/G5-4/log/report.txt", "w");
    if (!csv || !rep) {
        prototype_finalize();
        return 1;
    }

    fprintf(csv,
            "id,x,y,z,radius,region,motion_mode,host_id,N1,N2,N3,N4,sumN\n");
    for (i = 0; i < sphere_num; ++i) {
        sumN = sphere_N1[i] + sphere_N2[i] + sphere_N3[i] + sphere_N4[i];
        fprintf(csv,
                "%d,%.12e,%.12e,%.12e,%.12e,%d,%d,%d,"
                "%.12e,%.12e,%.12e,%.12e,%.12e\n",
                i, sphere_x[i], sphere_y[i], sphere_z[i], sphere_radius[i],
                sphere_region[i], sphere_motion_mode[i], sphere_hostTet[i],
                sphere_N1[i], sphere_N2[i], sphere_N3[i], sphere_N4[i], sumN);
    }

    fprintf(rep, "Phase-2 G5-4 — DEM Region Automatic Filling\n");
    fprintf(rep, "Mission: fill Inactive DEM + host association.\n");
    fprintf(rep, "Solver Invoked = %d (must be 0)\n\n", solver_invoked);
    fprintf(rep, "Mesh: FEM|DEM|FEM cubes L=%.0f mm\n", L_CUBE * 1000.0);
    fprintf(rep, "Inactive Tet      = %d\n", n_inactive);
    fprintf(rep, "Generated Particle = %d  (target %d)\n", sphere_num, N_TARGET);
    fprintf(rep, "RSA generated=%ld rejected=%ld\n", n_gen, n_rej);
    fprintf(rep, "Tets with multi-particle host = %d\n", n_multi);
    fprintf(rep, "Seed = %u  R = %.3g mm\n\n", SEED, R_SPHERE * 1000.0);
    fprintf(rep, "Checks:\n");
    fprintf(rep, "  Automatic fill (N==target)         %s\n",
            fail_n ? "FAIL" : "PASS");
    fprintf(rep, "  Fill + Inactive present            %s\n",
            fail_fill ? "FAIL" : "PASS");
    fprintf(rep, "  Every particle has Host            %s\n",
            fail_host ? "FAIL" : "PASS");
    fprintf(rep, "  Host all Inactive (REGION_DEM)     %s\n",
            fail_inactive ? "FAIL" : "PASS");
    fprintf(rep, "  Barycentric sum N ~ 1              %s\n",
            fail_bary ? "FAIL" : "PASS");
    fprintf(rep, "  Solver Invoked = 0 (no dynamics)   %s\n",
            fail_solver ? "FAIL" : "PASS");
    fprintf(rep, "RESULT: %s\n", ok ? "PASS" : "FAIL");
    if (ok) {
        fprintf(rep, "\n*** Generator route FROZEN (G1–G5) ***\n");
        fprintf(rep, "Next: G6 Dynamic DEM Evolution\n");
    }
    fclose(csv);
    fclose(rep);

    vtk_write_spheres("Result/G5-4/vtk/g5_4_spheres.vtk");
    packing_write_fig_svg("Result/G5-4/fig/fig_g5_4_dem_fill.svg",
                          "G5-4 DEM Automatic Filling",
                          xmin, xmax, ymin, ymax, R_SPHERE, SEED);

    if (ok) {
        lock = fopen("Result/G5-4/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock,
                    "Prototype Phase-2 G5-4 PASS\n"
                    "DEM auto-fill + Host association complete.\n"
                    "Particle list Solver-ready (no dynamics).\n"
                    "*** Generator route FROZEN ***\n"
                    "Next: G6 Dynamic DEM Evolution\n");
            fclose(lock);
        }
    }

    printf("[G5-4] inactive=%d particles=%d multi_host_tets=%d -> %s\n",
           n_inactive, sphere_num, n_multi, ok ? "PASS" : "FAIL");
    if (ok) {
        printf("[G5-4] *** Generator route FROZEN ***\n");
    }
    printf("[G5-4] Result/G5-4/\n");

    prototype_finalize();
    return ok ? 0 : 1;
}

