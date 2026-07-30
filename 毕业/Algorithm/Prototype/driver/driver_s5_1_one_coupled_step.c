/*
 * Phase-3 S5-1 — One Coupled Step
 *
 * Call order (exactly once each):
 *   FEM Step → Proxy Update → Bond Force → DEM Step → Force Return
 *
 * Scene: S3/S4 three-cube FEM|DEM|FEM, RSA N=80, InterfaceBond.
 * No multi-step / wave / break.
 *
 * Result/S5-1/{vtk,curve,log}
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
#define E_MAT 1.0e7
#define NU_MAT 0.25
#define RHO_MAT 1000.0
#define TOL_REL 1.0e-9
#define TOL_ABS 1.0e-9

static int g_n_fem = 0;
static int g_n_proxy = 0;
static int g_n_bond = 0;
static int g_n_dem = 0;
static int g_n_map = 0;
static char g_order[16];
static int g_ord_len = 0;

static void ord_push(char c)
{
    if (g_ord_len < (int)sizeof(g_order) - 1) {
        g_order[g_ord_len++] = c;
        g_order[g_ord_len] = '\0';
    }
}

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\S5-1 mkdir Result\\S5-1");
    system("if not exist Result\\S5-1\\vtk mkdir Result\\S5-1\\vtk");
    system("if not exist Result\\S5-1\\curve mkdir Result\\S5-1\\curve");
    system("if not exist Result\\S5-1\\log mkdir Result\\S5-1\\log");
#else
    system("mkdir -p Result/S5-1/vtk Result/S5-1/curve Result/S5-1/log");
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

static void shift_fem_nodes(double ux)
{
    int i;
    for (i = 0; i < 8; ++i) {
        node_x[i] += ux;
    }
    for (i = 16; i < 24; ++i) {
        node_x[i] += ux;
    }
}

static void fix_left_face(void)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        if (node_x[i] <= 1.0e-12) {
            fem_fix_node(i);
        }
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

static int any_nan(void)
{
    int i, b;
    for (i = 0; i < node_num; ++i) {
        if (!isfinite(node_x[i]) || !isfinite(node_y[i]) || !isfinite(node_z[i]) ||
            !isfinite(node_vx[i]) || !isfinite(node_fx[i])) {
            return 1;
        }
    }
    for (i = 0; i < sphere_num; ++i) {
        if (!isfinite(sphere_x[i]) || !isfinite(sphere_y[i]) || !isfinite(sphere_z[i]) ||
            !isfinite(sphere_vx[i]) || !isfinite(sphere_fx[i])) {
            return 1;
        }
    }
    for (b = 0; b < bond_num; ++b) {
        if (!isfinite(bond_fn[b]) || !isfinite(bond_L0[b])) {
            return 1;
        }
    }
    return 0;
}

static void bond_energy(double *PE)
{
    int b, a, c;
    double dx, dy, dz, L, st;
    *PE = 0.0;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) {
            continue;
        }
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        st = L - bond_L0[b];
        *PE += 0.5 * bond_kn[b] * st * st;
    }
}

static void dem_ke(double *KE)
{
    int s;
    double m;
    *KE = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) {
            continue;
        }
        m = sphere_mass[s];
        *KE += 0.5 * m * (sphere_vx[s] * sphere_vx[s] +
                          sphere_vy[s] * sphere_vy[s] +
                          sphere_vz[s] * sphere_vz[s]);
    }
}

int main(void)
{
    int inactive[64];
    int n_inactive = 0;
    RegionInactiveTets R;
    long n_gen = 0, n_rej = 0;
    double xmin, xmax, ymin, ymax, zmin, zmax;
    double e_gar = 0.0, e_map = 0.0, scaleF = 0.0;
    double sum_proxy_x = 0.0, sum_proxy_y = 0.0, sum_proxy_z = 0.0;
    double sum_free_x = 0.0, sum_free_y = 0.0, sum_free_z = 0.0;
    double sum_node_x = 0.0, sum_node_y = 0.0, sum_node_z = 0.0;
    double ke_fem = 0.0, se_fem = 0.0, ke_dem = 0.0, pe_bond = 0.0;
    double max_free_disp = 0.0;
    int i, b, ok = 1;
    int n_proxy = 0, n_free = 0;
    int fail_ord = 0, fail_nan = 0, fail_ar = 0, fail_map = 0, fail_e = 0;
    int fail_cnt = 0;
    FILE *csv, *rep, *lock;

    printf("[S5-1] One Coupled Step\n");
    ensure_dirs();
    g_order[0] = '\0';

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

    fem_set_material(E_MAT, NU_MAT, RHO_MAT);
    fem_set_damping(0.0);
    if (fem_setup_from_current_mesh() != 0) {
        prototype_finalize();
        return 1;
    }
    fem_clear_bc();
    fix_left_face();

    /* Pretension Interface: FEM nodes shift, Free held (same as S4 excitation) */
    shift_fem_nodes(UX);

    proto_dt = 1.0e-7;
    proto_time = 0.0;

    /* ---- One coupled step ---- */
    sphere_clear_force();
    clear_node_force();

    g_n_fem++;
    ord_push('F');
    fem_step();

    g_n_proxy++;
    ord_push('P');
    proxy_update();

    g_n_bond++;
    ord_push('B');
    bond_compute_force();

    /* AR snapshot after Bond (before DEM moves Free) */
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] == MOTION_PROXY) {
            sum_proxy_x += sphere_fx[i];
            sum_proxy_y += sphere_fy[i];
            sum_proxy_z += sphere_fz[i];
        } else if (sphere_motion_mode[i] == MOTION_FREE) {
            sum_free_x += sphere_fx[i];
            sum_free_y += sphere_fy[i];
            sum_free_z += sphere_fz[i];
        }
    }
    e_gar = vnorm(sum_proxy_x + sum_free_x,
                  sum_proxy_y + sum_free_y,
                  sum_proxy_z + sum_free_z);
    scaleF = vnorm(sum_proxy_x, sum_proxy_y, sum_proxy_z) + 1.0;

    g_n_dem++;
    ord_push('D');
    dem_step();

    clear_node_force();
    g_n_map++;
    ord_push('M');
    force_mapping_proxy_to_tet();

    for (i = 0; i < node_num; ++i) {
        sum_node_x += node_fx[i];
        sum_node_y += node_fy[i];
        sum_node_z += node_fz[i];
    }
    e_map = vnorm(sum_node_x - sum_proxy_x,
                  sum_node_y - sum_proxy_y,
                  sum_node_z - sum_proxy_z);

    for (i = 0; i < sphere_num; ++i) {
        double d;
        if (sphere_motion_mode[i] != MOTION_FREE) {
            continue;
        }
        d = vnorm(sphere_vx[i] * proto_dt, sphere_vy[i] * proto_dt,
                  sphere_vz[i] * proto_dt);
        if (d > max_free_disp) {
            max_free_disp = d;
        }
    }

    fem_compute_energies(&ke_fem, &se_fem);
    dem_ke(&ke_dem);
    bond_energy(&pe_bond);

    if (strcmp(g_order, "FPBDM") != 0) {
        fail_ord = 1;
        ok = 0;
    }
    if (g_n_fem != 1 || g_n_proxy != 1 || g_n_bond != 1 ||
        g_n_dem != 1 || g_n_map != 1) {
        fail_cnt = 1;
        ok = 0;
    }
    if (any_nan()) {
        fail_nan = 1;
        ok = 0;
    }
    if (!ok_rel(e_gar, scaleF)) {
        fail_ar = 1;
        ok = 0;
    }
    if (!ok_rel(e_map, scaleF)) {
        fail_map = 1;
        ok = 0;
    }
    if (!isfinite(ke_fem) || !isfinite(se_fem) ||
        !isfinite(ke_dem) || !isfinite(pe_bond) ||
        ke_fem < 0.0 || ke_dem < 0.0 || pe_bond < 0.0) {
        fail_e = 1;
        ok = 0;
    }

    csv = fopen("Result/S5-1/curve/one_step.csv", "w");
    rep = fopen("Result/S5-1/log/report.txt", "w");
    if (!csv || !rep) {
        prototype_finalize();
        return 1;
    }
    fprintf(csv,
            "order,n_fem,n_proxy,n_bond,n_dem,n_map,"
            "n_iface,e_AR,e_map,ke_fem,se_fem,ke_dem,pe_bond,max_free_disp\n");
    fprintf(csv, "%s,%d,%d,%d,%d,%d,%d,%.12e,%.12e,%.12e,%.12e,%.12e,%.12e,%.12e\n",
            g_order, g_n_fem, g_n_proxy, g_n_bond, g_n_dem, g_n_map,
            bond_num, e_gar, e_map, ke_fem, se_fem, ke_dem, pe_bond,
            max_free_disp);
    fclose(csv);

    vtk_write_spheres("Result/S5-1/vtk/s51_spheres.vtk");
    vtk_write_bonds("Result/S5-1/vtk/s51_bonds.vtk");

    fprintf(rep, "Phase-3 S5-1 — One Coupled Step\n\n");
    fprintf(rep, "FEM Step\n");
    fprintf(rep, "    |\n");
    fprintf(rep, "Proxy Update\n");
    fprintf(rep, "    |\n");
    fprintf(rep, "Bond Force\n");
    fprintf(rep, "    |\n");
    fprintf(rep, "DEM Step\n");
    fprintf(rep, "    |\n");
    fprintf(rep, "Force Return\n\n");
    fprintf(rep, "order_recorded     = %s (expect FPBDM)\n", g_order);
    fprintf(rep, "n_proxy / n_free   = %d / %d\n", n_proxy, n_free);
    fprintf(rep, "n_iface            = %d\n", bond_num);
    fprintf(rep, "calls F/P/B/D/M    = %d/%d/%d/%d/%d\n",
            g_n_fem, g_n_proxy, g_n_bond, g_n_dem, g_n_map);
    fprintf(rep, "e_AR (proxy+free)  = %.6e\n", e_gar);
    fprintf(rep, "e_map (node-proxy) = %.6e\n", e_map);
    fprintf(rep, "KE_fem / SE_fem    = %.6e / %.6e\n", ke_fem, se_fem);
    fprintf(rep, "KE_dem / PE_bond   = %.6e / %.6e\n", ke_dem, pe_bond);
    fprintf(rep, "max_free_step_disp = %.6e\n\n", max_free_disp);

    fprintf(rep, "Checks:\n");
    fprintf(rep, "  1 Call order F->P->B->D->M            %s\n",
            fail_ord ? "FAIL" : "PASS");
    fprintf(rep, "  2 Each module exactly once            %s\n",
            fail_cnt ? "FAIL" : "PASS");
    fprintf(rep, "  3 No NaN/Inf                          %s\n",
            fail_nan ? "FAIL" : "PASS");
    fprintf(rep, "  4 Global Action-Reaction              %s\n",
            fail_ar ? "FAIL" : "PASS");
    fprintf(rep, "  5 Mapping Sum Node = Sum Proxy        %s\n",
            fail_map ? "FAIL" : "PASS");
    fprintf(rep, "  6 Energy finite                       %s\n",
            fail_e ? "FAIL" : "PASS");
    fprintf(rep, "RESULT: %s\n", ok ? "PASS" : "FAIL");
    if (ok) {
        fprintf(rep, "Next: S5-2 multi-step coupled loop\n");
    }
    fclose(rep);

    if (ok) {
        lock = fopen("Result/S5-1/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock,
                    "Prototype Phase-3 S5-1 PASS\n"
                    "One Coupled Step: FEM->Proxy->Bond->DEM->ForceReturn\n"
                    "Next: S5-2 continuous coupled loop\n");
            fclose(lock);
        }
    }

    printf("[S5-1] order=%s iface=%d AR=%.3e map=%.3e E={%.2e,%.2e} -> %s\n",
           g_order, bond_num, e_gar, e_map, ke_fem + ke_dem, pe_bond,
           ok ? "PASS" : "FAIL");
    printf("[S5-1] Result/S5-1/\n");

    (void)n_rej;
    prototype_finalize();
    return ok ? 0 : 1;
}
