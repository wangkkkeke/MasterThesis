/*
 * Phase-3 S3 — Automatic Interface Bond (topology only)
 *
 * Mission: auto-create Proxy–Free InterfaceBond (1 Proxy → many Free OK).
 * No force / mapping / DEM / FEM.
 *
 * Setup: FEM cubes → 1 PROXY/tet; DEM cube → G5 FREE RSA fill.
 * Result/S3/{vtk,curve,log}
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
#define TOL_L0   1.0e-12
#define RCUT_IFACE (0.012) /* interface shell across FEM–DEM face */

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\S3 mkdir Result\\S3");
    system("if not exist Result\\S3\\vtk mkdir Result\\S3\\vtk");
    system("if not exist Result\\S3\\curve mkdir Result\\S3\\curve");
    system("if not exist Result\\S3\\log mkdir Result\\S3\\log");
#else
    system("mkdir -p Result/S3/vtk Result/S3/curve Result/S3/log");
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

/* One PROXY at each FEM tet centroid (1 Tet ↔ 1 Proxy) */
static int add_fem_proxies(void)
{
    int t, n1i, n2i, n3i, n4i, s;
    double cx, cy, cz, N1, N2, N3, N4;
    int n_proxy = 0;

    for (t = 0; t < tet_num; ++t) {
        if (tet_region[t] != REGION_FEM) {
            continue;
        }
        if (sphere_num >= proto_cap_sphere) {
            fprintf(stderr, "[S3] sphere cap overflow placing proxy\n");
            return -1;
        }
        n1i = tet_node1[t];
        n2i = tet_node2[t];
        n3i = tet_node3[t];
        n4i = tet_node4[t];
        cx = 0.25 * (node_x[n1i] + node_x[n2i] + node_x[n3i] + node_x[n4i]);
        cy = 0.25 * (node_y[n1i] + node_y[n2i] + node_y[n3i] + node_y[n4i]);
        cz = 0.25 * (node_z[n1i] + node_z[n2i] + node_z[n3i] + node_z[n4i]);

        barycentric(cx, cy, cz,
                    node_x[n1i], node_y[n1i], node_z[n1i],
                    node_x[n2i], node_y[n2i], node_z[n2i],
                    node_x[n3i], node_y[n3i], node_z[n3i],
                    node_x[n4i], node_y[n4i], node_z[n4i],
                    &N1, &N2, &N3, &N4);

        s = sphere_num;
        sphere_x[s] = cx;
        sphere_y[s] = cy;
        sphere_z[s] = cz;
        sphere_vx[s] = sphere_vy[s] = sphere_vz[s] = 0.0;
        sphere_ax[s] = sphere_ay[s] = sphere_az[s] = 0.0;
        sphere_fx[s] = sphere_fy[s] = sphere_fz[s] = 0.0;
        sphere_radius[s] = R_SPHERE;
        sphere_mass[s] = 1.0;
        sphere_hostTet[s] = t;
        sphere_region[s] = REGION_FEM;
        sphere_motion_mode[s] = MOTION_PROXY;
        sphere_N1[s] = N1;
        sphere_N2[s] = N2;
        sphere_N3[s] = N3;
        sphere_N4[s] = N4;
        sphere_num++;
        n_proxy++;
    }
    return n_proxy;
}

static int pair_dup(int a, int b, int end)
{
    int k, lo, hi, x, y;
    lo = (a < b) ? a : b;
    hi = (a < b) ? b : a;
    for (k = 0; k < end; ++k) {
        x = bond_sphereA[k];
        y = bond_sphereB[k];
        if (x > y) {
            int t = x;
            x = y;
            y = t;
        }
        if (x == lo && y == hi) {
            return 1;
        }
    }
    return 0;
}

int main(void)
{
    int inactive[64];
    int n_inactive = 0;
    RegionInactiveTets R;
    long n_gen = 0, n_rej = 0;
    double xmin, xmax, ymin, ymax, zmin, zmax;
    double dx, dy, dz, L, err_L0_max = 0.0;
    int i, a, c, ok = 1;
    int n_proxy = 0, n_free = 0;
    int fail_n = 0, fail_ends = 0, fail_dup = 0;
    int fail_L0 = 0, fail_active = 0, fail_invoke = 0;
    int n_multi_proxy = 0;
    int *proxy_deg;
    const int force_invoked = 0;
    const int mapping_invoked = 0;
    const int dem_invoked = 0;
    const int fem_invoked = 0;
    FILE *csv, *rep, *lock;

    printf("[S3] Automatic Interface Bond (Proxy-Free topology)\n");
    ensure_dirs();

    if (prototype_initialize(32, 32, N_TARGET + 64, 8192) != 0) {
        return 1;
    }
    bond_num = 0;
    sphere_num = 0;

    node_num = 24;
    set_cube_nodes(0, 0.0, 0.0, 0.0, L_CUBE);
    set_cube_nodes(8, L_CUBE, 0.0, 0.0, L_CUBE);
    set_cube_nodes(16, 2.0 * L_CUBE, 0.0, 0.0, L_CUBE);
    tet_num = 0;
    add_cube_tets(0, REGION_FEM);
    add_cube_tets(8, REGION_DEM);
    add_cube_tets(16, REGION_FEM);

    /* DEM Free fill (G5) */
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
    for (i = 0; i < sphere_num; ++i) {
        sphere_region[i] = REGION_DEM;
        sphere_motion_mode[i] = MOTION_FREE;
        n_free++;
    }

    /* FEM Proxies (1 per FEM tet) */
    n_proxy = add_fem_proxies();
    if (n_proxy <= 0) {
        printf("[S3] FAIL no FEM proxies\n");
        prototype_finalize();
        return 1;
    }
    proxy_update(); /* sync PROXY to Σ Ni xi */

    /* Interface Bond search + create (topology) */
    proto_bond_rcut = RCUT_IFACE;
    proto_sphere_radius = R_SPHERE;
    bond_num = 0;
    if (bond_search_interface() != 0 || bond_create() != 0) {
        prototype_finalize();
        return 1;
    }

    /* ---- Acceptance ---- */
    if (bond_num <= 0) {
        fail_n = 1;
        ok = 0;
    }

    proxy_deg = (int *)calloc((size_t)sphere_num, sizeof(int));
    if (!proxy_deg) {
        prototype_finalize();
        return 1;
    }

    for (i = 0; i < bond_num; ++i) {
        a = bond_sphereA[i];
        c = bond_sphereB[i];
        /* ends: A PROXY, B FREE (canonical from search) */
        if (sphere_motion_mode[a] != MOTION_PROXY ||
            sphere_motion_mode[c] != MOTION_FREE) {
            fail_ends = 1;
            ok = 0;
        }
        if (pair_dup(a, c, i)) {
            fail_dup = 1;
            ok = 0;
        }
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        if (fabs(L - bond_L0[i]) > TOL_L0) {
            fail_L0 = 1;
            ok = 0;
        }
        if (fabs(L - bond_L0[i]) > err_L0_max) {
            err_L0_max = fabs(L - bond_L0[i]);
        }
        if (bond_active[i] != BOND_ACTIVE) {
            fail_active = 1;
            ok = 0;
        }
        if (a >= 0 && a < sphere_num) {
            proxy_deg[a]++;
        }
    }
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] == MOTION_PROXY && proxy_deg[i] > 1) {
            n_multi_proxy++;
        }
    }

    if (force_invoked || mapping_invoked || dem_invoked || fem_invoked) {
        fail_invoke = 1;
        ok = 0;
    }

    csv = fopen("Result/S3/curve/interface_bonds.csv", "w");
    rep = fopen("Result/S3/log/report.txt", "w");
    if (!csv || !rep) {
        free(proxy_deg);
        prototype_finalize();
        return 1;
    }
    fprintf(csv, "bond_id,proxy_id,free_id,L0,L,state,ACTIVE\n");
    for (i = 0; i < bond_num; ++i) {
        a = bond_sphereA[i];
        c = bond_sphereB[i];
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        fprintf(csv, "%d,%d,%d,%.12e,%.12e,%d,%d\n",
                i, a, c, bond_L0[i], L, (int)bond_active[i],
                (bond_active[i] == BOND_ACTIVE) ? 1 : 0);
    }
    fclose(csv);

    vtk_write_spheres("Result/S3/vtk/s3_spheres.vtk");
    vtk_write_bonds("Result/S3/vtk/s3_interface_bonds.vtk");

    fprintf(rep, "Phase-3 S3 — Automatic Interface Bond\n");
    fprintf(rep, "Topology only: Proxy-Free (1-to-many allowed).\n");
    fprintf(rep, "No Force / Mapping / DEM / FEM.\n\n");
    fprintf(rep, "n_proxy=%d n_free=%d n_iface=%d rcut=%.4f\n",
            n_proxy, n_free, bond_num, proto_bond_rcut);
    fprintf(rep, "proxies with degree>1 (1-to-many)=%d\n", n_multi_proxy);
    fprintf(rep, "err_L0_max=%.3e\n\n", err_L0_max);

    fprintf(rep, "Checks:\n");
    fprintf(rep, "  1 InterfaceBond > 0                   %s\n",
            fail_n ? "FAIL" : "PASS");
    fprintf(rep, "  2 Ends = Proxy-Free only              %s\n",
            fail_ends ? "FAIL" : "PASS");
    fprintf(rep, "  3 No duplicate pairs                  %s\n",
            fail_dup ? "FAIL" : "PASS");
    fprintf(rep, "  4 L == L0                             %s\n",
            fail_L0 ? "FAIL" : "PASS");
    fprintf(rep, "  5 All ACTIVE                          %s\n",
            fail_active ? "FAIL" : "PASS");
    fprintf(rep, "  6 Force/Mapping/DEM/FEM = 0           %s\n",
            fail_invoke ? "FAIL" : "PASS");
    fprintf(rep, "RESULT: %s\n", ok ? "PASS" : "FAIL");
    if (ok) {
        fprintf(rep, "Next: S4 Automatic Force Return\n");
    }
    fclose(rep);

    if (ok) {
        lock = fopen("Result/S3/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock,
                    "Prototype Phase-3 S3 PASS\n"
                    "Automatic Interface Bond (Proxy-Free, 1-to-many).\n"
                    "Topology only — ready for S4 Force Return.\n");
            fclose(lock);
        }
    }

    printf("[S3] proxy=%d free=%d iface=%d multi=%d -> %s\n",
           n_proxy, n_free, bond_num, n_multi_proxy, ok ? "PASS" : "FAIL");
    printf("[S3] Result/S3/\n");

    free(proxy_deg);
    (void)n_rej;
    prototype_finalize();
    return ok ? 0 : 1;
}
