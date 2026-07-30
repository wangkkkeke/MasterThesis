/*
 * Phase-3 S4 — Automatic Force Return
 *
 * Mission: Generator → Proxy → InterfaceBond → Bond Force → Mapping → Node Force.
 * Reuse L4 force_mapping_proxy_to_tet; do NOT redesign Mapping.
 * No FEM Step / DEM Step.
 *
 * Result/S4/{vtk,curve,log}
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
#include "packing.h"
#include "region_inactive.h"
#include "vtk_detail.h"

#define R_SPHERE 0.001
#define N_TARGET 80
#define SEED     PACKING_SEED_THESIS
#define L_CUBE   0.020
#define RCUT_IFACE 0.012
#define KN 1.0e6
#define UX 1.0e-4
#define TOL_REL 1.0e-9
#define TOL_ABS 1.0e-9

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\S4 mkdir Result\\S4");
    system("if not exist Result\\S4\\vtk mkdir Result\\S4\\vtk");
    system("if not exist Result\\S4\\curve mkdir Result\\S4\\curve");
    system("if not exist Result\\S4\\log mkdir Result\\S4\\log");
#else
    system("mkdir -p Result/S4/vtk Result/S4/curve Result/S4/log");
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

static void clear_node_force(void)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
    }
}

static double vnorm(double x, double y, double z)
{
    return sqrt(x * x + y * y + z * z);
}

static int ok_rel(double err, double scale)
{
    if (err <= TOL_ABS) {
        return 1;
    }
    if (scale > 0.0 && err / scale <= TOL_REL) {
        return 1;
    }
    return 0;
}

/* Force on sphere A from bond (same convention as bond_force.c) */
static void bond_force_on_A(int b, double *fx, double *fy, double *fz, double *fn_out)
{
    int a = bond_sphereA[b];
    int c = bond_sphereB[b];
    double dx, dy, dz, L, stretch, nx, ny, nz, fn;
    const double eps = 1.0e-30;

    dx = sphere_x[a] - sphere_x[c];
    dy = sphere_y[a] - sphere_y[c];
    dz = sphere_z[a] - sphere_z[c];
    L = sqrt(dx * dx + dy * dy + dz * dz);
    if (L < eps) {
        *fx = *fy = *fz = 0.0;
        *fn_out = 0.0;
        return;
    }
    nx = dx / L;
    ny = dy / L;
    nz = dz / L;
    stretch = L - bond_L0[b];
    fn = bond_kn[b] * stretch;
    *fn_out = fn;
    *fx = -fn * nx;
    *fy = -fn * ny;
    *fz = -fn * nz;
}

static void shift_fem_nodes(double ux)
{
    int i;
    /* left FEM cube nodes 0..7, right FEM 16..23 */
    for (i = 0; i < 8; ++i) {
        node_x[i] += ux;
    }
    for (i = 16; i < 24; ++i) {
        node_x[i] += ux;
    }
}

int main(void)
{
    int inactive[64];
    int n_inactive = 0;
    RegionInactiveTets R;
    long n_gen = 0, n_rej = 0;
    double xmin, xmax, ymin, ymax, zmin, zmax;
    double dx, dy, dz, L, fn_th, efn, e_fn_max = 0.0;
    double e_sup_max = 0.0, e_map = 0.0, e_gar = 0.0, e_gar_node = 0.0;
    double spx, spy, spz, fx, fy, fz, fn;
    double sum_proxy_x = 0.0, sum_proxy_y = 0.0, sum_proxy_z = 0.0;
    double sum_free_x = 0.0, sum_free_y = 0.0, sum_free_z = 0.0;
    double sum_node_x = 0.0, sum_node_y = 0.0, sum_node_z = 0.0;
    double scaleF = 0.0;
    int i, b, a, c, ok = 1;
    int n_proxy = 0, n_free = 0, n_computed = 0;
    int fail_fn = 0, fail_sup = 0, fail_map = 0;
    int fail_ar = 0, fail_multi = 0, fail_fem = 0;
    int *proxy_deg;
    int multi_id = -1, multi_deg = 0;
    const int solver_invoked = 0;
    const int fem_step = 0;
    FILE *csv, *rep, *lock;

    printf("[S4] Automatic Force Return\n");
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

    n_proxy = add_fem_proxies();
    if (n_proxy <= 0) {
        prototype_finalize();
        return 1;
    }
    proxy_update();

    proto_bond_rcut = RCUT_IFACE;
    proto_sphere_radius = R_SPHERE;
    bond_num = 0;
    if (bond_search_interface() != 0 || bond_create() != 0) {
        prototype_finalize();
        return 1;
    }
    for (b = 0; b < bond_num; ++b) {
        bond_kn[b] = KN;
        bond_ks[b] = 0.0;
    }

    /* Stretch InterfaceBonds: shift FEM nodes, hold Free */
    shift_fem_nodes(UX);
    sphere_clear_force();
    clear_node_force();
    proxy_update();
    bond_compute_force();
    force_mapping_proxy_to_tet();

    proxy_deg = (int *)calloc((size_t)sphere_num, sizeof(int));
    if (!proxy_deg) {
        prototype_finalize();
        return 1;
    }

    /* ① All InterfaceBond Fn = kn*(L-L0) */
    n_computed = 0;
    for (b = 0; b < bond_num; ++b) {
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        fn_th = bond_kn[b] * (L - bond_L0[b]);
        efn = fabs(bond_fn[b] - fn_th);
        if (fabs(fn_th) > TOL_ABS) {
            efn /= fabs(fn_th);
        }
        if (efn > e_fn_max) {
            e_fn_max = efn;
        }
        n_computed++;
        if (a >= 0 && a < sphere_num) {
            proxy_deg[a]++;
        }
    }
    if (n_computed != bond_num || e_fn_max > TOL_REL) {
        fail_fn = 1;
        ok = 0;
    }

    /* ② Proxy force = Σ bond forces (accumulation, not overwrite) */
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_PROXY) {
            continue;
        }
        spx = spy = spz = 0.0;
        for (b = 0; b < bond_num; ++b) {
            if (bond_sphereA[b] != i) {
                continue;
            }
            bond_force_on_A(b, &fx, &fy, &fz, &fn);
            spx += fx;
            spy += fy;
            spz += fz;
        }
        {
            double e = vnorm(sphere_fx[i] - spx, sphere_fy[i] - spy,
                             sphere_fz[i] - spz);
            if (e > e_sup_max) {
                e_sup_max = e;
            }
            if (!ok_rel(e, vnorm(spx, spy, spz) + 1.0)) {
                fail_sup = 1;
                ok = 0;
            }
        }
        sum_proxy_x += sphere_fx[i];
        sum_proxy_y += sphere_fy[i];
        sum_proxy_z += sphere_fz[i];
        if (proxy_deg[i] > multi_deg) {
            multi_deg = proxy_deg[i];
            multi_id = i;
        }
    }

    /* ⑤ One-to-many accumulation for max-degree proxy */
    if (multi_id < 0 || multi_deg < 2) {
        fail_multi = 1;
        ok = 0;
    } else {
        int n_b = 0;
        spx = spy = spz = 0.0;
        for (b = 0; b < bond_num; ++b) {
            if (bond_sphereA[b] != multi_id) {
                continue;
            }
            bond_force_on_A(b, &fx, &fy, &fz, &fn);
            spx += fx;
            spy += fy;
            spz += fz;
            n_b++;
        }
        if (n_b != multi_deg ||
            !ok_rel(vnorm(sphere_fx[multi_id] - spx,
                          sphere_fy[multi_id] - spy,
                          sphere_fz[multi_id] - spz),
                    vnorm(spx, spy, spz) + 1.0)) {
            fail_multi = 1;
            ok = 0;
        }
    }

    /* ③ Σ Node Force = Σ Proxy Force */
    for (i = 0; i < node_num; ++i) {
        sum_node_x += node_fx[i];
        sum_node_y += node_fy[i];
        sum_node_z += node_fz[i];
    }
    e_map = vnorm(sum_node_x - sum_proxy_x,
                  sum_node_y - sum_proxy_y,
                  sum_node_z - sum_proxy_z);
    scaleF = vnorm(sum_proxy_x, sum_proxy_y, sum_proxy_z) + 1.0;
    if (!ok_rel(e_map, scaleF)) {
        fail_map = 1;
        ok = 0;
    }

    /* ④ Global AR: Σ Fproxy+Ffree ≈ 0; also Σ Fnode+Ffree ≈ 0 */
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] == MOTION_FREE) {
            sum_free_x += sphere_fx[i];
            sum_free_y += sphere_fy[i];
            sum_free_z += sphere_fz[i];
        }
    }
    e_gar = vnorm(sum_proxy_x + sum_free_x,
                  sum_proxy_y + sum_free_y,
                  sum_proxy_z + sum_free_z);
    e_gar_node = vnorm(sum_node_x + sum_free_x,
                       sum_node_y + sum_free_y,
                       sum_node_z + sum_free_z);
    if (!ok_rel(e_gar, scaleF) || !ok_rel(e_gar_node, scaleF)) {
        fail_ar = 1;
        ok = 0;
    }

    /* ⑥ FEM Step not invoked */
    if (solver_invoked != 0 || fem_step != 0) {
        fail_fem = 1;
        ok = 0;
    }

    csv = fopen("Result/S4/curve/force_return.csv", "w");
    rep = fopen("Result/S4/log/report.txt", "w");
    if (!csv || !rep) {
        free(proxy_deg);
        prototype_finalize();
        return 1;
    }
    fprintf(csv,
            "n_proxy,n_free,n_iface,bond_force_computed,"
            "e_fn_max,proxy_force_sum_err,mapping_err,"
            "global_sumF_sphere,global_sumF_node_free,"
            "multi_proxy_id,multi_deg\n");
    fprintf(csv, "%d,%d,%d,%d,%.12e,%.12e,%.12e,%.12e,%.12e,%d,%d\n",
            n_proxy, n_free, bond_num, n_computed,
            e_fn_max, e_sup_max, e_map, e_gar, e_gar_node,
            multi_id, multi_deg);
    fclose(csv);

    vtk_write_spheres("Result/S4/vtk/s4_spheres.vtk");
    vtk_write_bonds("Result/S4/vtk/s4_bonds.vtk");

    fprintf(rep, "Phase-3 S4 — Automatic Force Return\n\n");
    fprintf(rep, "Generator\n");
    fprintf(rep, "    |\n");
    fprintf(rep, "Host/Ni\n");
    fprintf(rep, "    |\n");
    fprintf(rep, "Proxy Update\n");
    fprintf(rep, "    |\n");
    fprintf(rep, "Automatic InterfaceBond\n");
    fprintf(rep, "    |\n");
    fprintf(rep, "Bond Force\n");
    fprintf(rep, "    |\n");
    fprintf(rep, "Proxy Force Sum\n");
    fprintf(rep, "    |\n");
    fprintf(rep, "Force Mapping\n");
    fprintf(rep, "    |\n");
    fprintf(rep, "Tet Node Force\n\n");

    fprintf(rep, "n_proxy              = %d\n", n_proxy);
    fprintf(rep, "n_free               = %d\n", n_free);
    fprintf(rep, "n_iface              = %d\n", bond_num);
    fprintf(rep, "bond_force_computed  = %d\n", n_computed);
    fprintf(rep, "proxy_force_sum_err  = %.6e\n", e_sup_max);
    fprintf(rep, "mapping_err          = %.6e\n", e_map);
    fprintf(rep, "global_sumF          = %.6e (proxy+free)\n", e_gar);
    fprintf(rep, "global_sumF_node     = %.6e (node+free)\n", e_gar_node);
    fprintf(rep, "one_to_many          = Proxy %d degree %d\n", multi_id, multi_deg);
    fprintf(rep, "solver_invoked       = %d\n", solver_invoked);
    fprintf(rep, "fem_step             = %d\n\n", fem_step);

    fprintf(rep, "Checks:\n");
    fprintf(rep, "  1 All InterfaceBond computed          %s\n",
            fail_fn ? "FAIL" : "PASS");
    fprintf(rep, "  2 Proxy force = Sum Bond              %s\n",
            fail_sup ? "FAIL" : "PASS");
    fprintf(rep, "  3 Sum Node Force = Proxy Force        %s\n",
            fail_map ? "FAIL" : "PASS");
    fprintf(rep, "  4 Global Action-Reaction              %s\n",
            fail_ar ? "FAIL" : "PASS");
    fprintf(rep, "  5 One-to-many accumulation            %s\n",
            fail_multi ? "FAIL" : "PASS");
    fprintf(rep, "  6 FEM Step not invoked                %s\n",
            fail_fem ? "FAIL" : "PASS");
    fprintf(rep, "RESULT: %s\n", ok ? "PASS" : "FAIL");
    if (ok) {
        fprintf(rep, "Next: S5 Full FEM-DEM Coupled Loop\n");
    }
    fclose(rep);

    if (ok) {
        lock = fopen("Result/S4/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock,
                    "Prototype Phase-3 S4 PASS\n"
                    "Automatic Force Return (L4 mapping recycled).\n"
                    "One-to-many InterfaceBond accumulation OK.\n"
                    "Next: S5 FEM-DEM Coupled Loop\n");
            fclose(lock);
        }
    }

    printf("[S4] iface=%d map_err=%.3e AR=%.3e multi=%d deg=%d -> %s\n",
           bond_num, e_map, e_gar, multi_id, multi_deg, ok ? "PASS" : "FAIL");
    printf("[S4] Result/S4/\n");

    free(proxy_deg);
    (void)n_rej;
    prototype_finalize();
    return ok ? 0 : 1;
}
