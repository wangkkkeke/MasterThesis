/*
 * Phase-3 S5-2 — Coupled Loop (System Validation)
 *
 * No new modules. Reuses FPBDM from S5-1 inside:
 *   for (step) { FEM; Proxy; Bond; DEM; ForceReturn; }
 *
 * Result/S5-2/{vtk,curve,log} + simulation.pvd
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

#define R_SPHERE   0.001
#define N_TARGET   80
#define SEED       PACKING_SEED_THESIS
#define L_CUBE     0.020
#define RCUT_IFACE 0.012
#define KN         1.0e6
#define UX         1.0e-4
#define E_MAT      1.0e7
#define NU_MAT     0.25
#define RHO_MAT    1000.0

#define N_STEPS    2000
#define VTK_EVERY  100
#define DT         1.0e-7

#define TOL_REL    1.0e-8
#define TOL_ABS    1.0e-8
#define E_CAP      1.0e3
#define BOX_MARGIN 0.050

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\S5-2 mkdir Result\\S5-2");
    system("if not exist Result\\S5-2\\vtk mkdir Result\\S5-2\\vtk");
    system("if not exist Result\\S5-2\\curve mkdir Result\\S5-2\\curve");
    system("if not exist Result\\S5-2\\log mkdir Result\\S5-2\\log");
#else
    system("mkdir -p Result/S5-2/vtk Result/S5-2/curve Result/S5-2/log");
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

static int out_of_bounds(void)
{
    int i;
    double xmin = -BOX_MARGIN;
    double xmax = 3.0 * L_CUBE + BOX_MARGIN;
    double ymin = -BOX_MARGIN;
    double ymax = L_CUBE + BOX_MARGIN;
    double zmin = -BOX_MARGIN;
    double zmax = L_CUBE + BOX_MARGIN;

    for (i = 0; i < node_num; ++i) {
        if (node_x[i] < xmin || node_x[i] > xmax ||
            node_y[i] < ymin || node_y[i] > ymax ||
            node_z[i] < zmin || node_z[i] > zmax) {
            return 1;
        }
    }
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_x[i] < xmin || sphere_x[i] > xmax ||
            sphere_y[i] < ymin || sphere_y[i] > ymax ||
            sphere_z[i] < zmin || sphere_z[i] > zmax) {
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

static void sum_proxy_free(double *spx, double *spy, double *spz,
                           double *sfx, double *sfy, double *sfz)
{
    int i;
    *spx = *spy = *spz = 0.0;
    *sfx = *sfy = *sfz = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] == MOTION_PROXY) {
            *spx += sphere_fx[i];
            *spy += sphere_fy[i];
            *spz += sphere_fz[i];
        } else if (sphere_motion_mode[i] == MOTION_FREE) {
            *sfx += sphere_fx[i];
            *sfy += sphere_fy[i];
            *sfz += sphere_fz[i];
        }
    }
}

static void sum_node(double *nx, double *ny, double *nz)
{
    int i;
    *nx = *ny = *nz = 0.0;
    for (i = 0; i < node_num; ++i) {
        *nx += node_fx[i];
        *ny += node_fy[i];
        *nz += node_fz[i];
    }
}

static int count_active_bonds(void)
{
    int b, n = 0;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] == BOND_ACTIVE) {
            n++;
        }
    }
    return n;
}

static int write_step_vtk(int step)
{
    char ps[256], pb[256];
#ifdef _WIN32
    sprintf(ps, "Result/S5-2/vtk/step%04d_spheres.vtk", step);
    sprintf(pb, "Result/S5-2/vtk/step%04d_bonds.vtk", step);
#else
    snprintf(ps, sizeof(ps), "Result/S5-2/vtk/step%04d_spheres.vtk", step);
    snprintf(pb, sizeof(pb), "Result/S5-2/vtk/step%04d_bonds.vtk", step);
#endif
    if (vtk_write_spheres(ps) != 0) {
        return -1;
    }
    return vtk_write_bonds(pb);
}

static int write_pvd(const int *frames, int n_frames)
{
    int k;
    FILE *fp = fopen("Result/S5-2/vtk/simulation.pvd", "w");
    if (!fp) {
        return -1;
    }
    fprintf(fp, "<?xml version=\"1.0\"?>\n");
    fprintf(fp, "<VTKFile type=\"Collection\" version=\"0.1\">\n");
    fprintf(fp, "  <Collection>\n");
    for (k = 0; k < n_frames; ++k) {
        fprintf(fp,
                "    <DataSet timestep=\"%d\" group=\"\" part=\"0\" "
                "file=\"step%04d_spheres.vtk\"/>\n",
                frames[k], frames[k]);
    }
    fprintf(fp, "  </Collection>\n");
    fprintf(fp, "</VTKFile>\n");
    fclose(fp);
    return 0;
}

int main(void)
{
    int inactive[64];
    int n_inactive = 0;
    RegionInactiveTets R;
    long n_gen = 0, n_rej = 0;
    double xmin, xmax, ymin, ymax, zmin, zmax;
    double spx, spy, spz, sfx, sfy, sfz, snx, sny, snz;
    double e_ar, e_map, scaleF;
    double ke_fem, se_fem, ke_dem, pe_bond, E_tot;
    double E0 = 0.0, E_max = 0.0, E_last = 0.0;
    double max_ar = 0.0, max_map = 0.0;
    int i, b, step;
    int n_proxy = 0, n_free = 0;
    int iface0 = 0;
    int ok = 1;
    int fail_ord = 0, fail_nan = 0, fail_bound = 0, fail_iface = 0;
    int fail_ar = 0, fail_map = 0, fail_e = 0, fail_vtk = 0;
    int fail_step = -1;
    int frames[64];
    int n_frames = 0;
    char order[8];
    FILE *csv, *rep, *lock;

    printf("[S5-2] Coupled Loop System Validation (nstep=%d)\n", N_STEPS);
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
    iface0 = count_active_bonds();

    fem_set_material(E_MAT, NU_MAT, RHO_MAT);
    fem_set_damping(0.0);
    if (fem_setup_from_current_mesh() != 0) {
        prototype_finalize();
        return 1;
    }
    fem_clear_bc();
    fix_left_face();
    shift_fem_nodes(UX);

    proto_dt = DT;
    proto_time = 0.0;

    csv = fopen("Result/S5-2/curve/energy.csv", "w");
    if (!csv) {
        prototype_finalize();
        return 1;
    }
    fprintf(csv, "step,time,e_AR,e_map,ke_fem,se_fem,ke_dem,pe_bond,E_tot,n_iface\n");

    sphere_clear_force();
    clear_node_force();

    for (step = 0; step <= N_STEPS; ++step) {
        /* Carry ForceReturn into FEM; first step starts with zero external. */
        order[0] = 'F';
        fem_step();

        sphere_clear_force();
        order[1] = 'P';
        proxy_update();

        order[2] = 'B';
        bond_compute_force();

        sum_proxy_free(&spx, &spy, &spz, &sfx, &sfy, &sfz);
        e_ar = vnorm(spx + sfx, spy + sfy, spz + sfz);
        scaleF = vnorm(spx, spy, spz) + 1.0;

        order[3] = 'D';
        dem_step();

        clear_node_force();
        order[4] = 'M';
        force_mapping_proxy_to_tet();
        order[5] = '\0';

        sum_node(&snx, &sny, &snz);
        e_map = vnorm(snx - spx, sny - spy, snz - spz);

        fem_compute_energies(&ke_fem, &se_fem);
        dem_ke(&ke_dem);
        bond_energy(&pe_bond);
        E_tot = ke_fem + se_fem + ke_dem + pe_bond;
        if (step == 0) {
            E0 = E_tot;
        }
        if (E_tot > E_max) {
            E_max = E_tot;
        }
        E_last = E_tot;
        if (e_ar > max_ar) {
            max_ar = e_ar;
        }
        if (e_map > max_map) {
            max_map = e_map;
        }

        fprintf(csv, "%d,%.9e,%.12e,%.12e,%.12e,%.12e,%.12e,%.12e,%.12e,%d\n",
                step, proto_time, e_ar, e_map, ke_fem, se_fem, ke_dem, pe_bond,
                E_tot, count_active_bonds());

        if (strcmp(order, "FPBDM") != 0) {
            fail_ord = 1;
            ok = 0;
            fail_step = step;
            break;
        }
        if (any_nan()) {
            fail_nan = 1;
            ok = 0;
            fail_step = step;
            break;
        }
        if (out_of_bounds()) {
            fail_bound = 1;
            ok = 0;
            fail_step = step;
            break;
        }
        if (count_active_bonds() != iface0 || bond_num != iface0) {
            fail_iface = 1;
            ok = 0;
            fail_step = step;
            break;
        }
        if (!ok_rel(e_ar, scaleF)) {
            fail_ar = 1;
            ok = 0;
            fail_step = step;
            break;
        }
        if (!ok_rel(e_map, scaleF)) {
            fail_map = 1;
            ok = 0;
            fail_step = step;
            break;
        }
        if (!isfinite(E_tot) || E_tot < 0.0 || E_tot > E_CAP) {
            fail_e = 1;
            ok = 0;
            fail_step = step;
            break;
        }

        if (step % VTK_EVERY == 0 || step == N_STEPS) {
            if (n_frames < (int)(sizeof(frames) / sizeof(frames[0]))) {
                frames[n_frames++] = step;
            }
            if (write_step_vtk(step) != 0) {
                fail_vtk = 1;
                ok = 0;
                fail_step = step;
                break;
            }
        }

        if (step % 500 == 0) {
            printf("[S5-2] step=%d t=%.3e E=%.3e AR=%.2e map=%.2e\n",
                   step, proto_time, E_tot, e_ar, e_map);
        }

        proto_time += proto_dt;
    }
    fclose(csv);

    if (write_pvd(frames, n_frames) != 0) {
        fail_vtk = 1;
        ok = 0;
    }

    rep = fopen("Result/S5-2/log/report.txt", "w");
    if (!rep) {
        prototype_finalize();
        return 1;
    }
    fprintf(rep, "Phase-3 S5-2 — Coupled Loop (System Validation)\n\n");
    fprintf(rep, "for step:\n");
    fprintf(rep, "  FEM -> Proxy -> Bond -> DEM -> ForceReturn\n\n");
    fprintf(rep, "nstep              = %d\n", N_STEPS);
    fprintf(rep, "dt                 = %.3e\n", DT);
    fprintf(rep, "n_proxy / n_free   = %d / %d\n", n_proxy, n_free);
    fprintf(rep, "n_iface (locked)   = %d\n", iface0);
    fprintf(rep, "max_AR             = %.6e\n", max_ar);
    fprintf(rep, "max_map            = %.6e\n", max_map);
    fprintf(rep, "E0 / E_last / Emax = %.6e / %.6e / %.6e\n", E0, E_last, E_max);
    fprintf(rep, "vtk_frames         = %d (every %d + final)\n", n_frames, VTK_EVERY);
    fprintf(rep, "pvd                = Result/S5-2/vtk/simulation.pvd\n");
    if (fail_step >= 0) {
        fprintf(rep, "first_fail_step    = %d\n", fail_step);
    }
    fprintf(rep, "\nChecks:\n");
    fprintf(rep, "  1 Runtime %d steps completed           %s\n",
            N_STEPS, (fail_step < 0 && ok) ? "PASS" : "FAIL");
    fprintf(rep, "  2 Call order FPBDM each step           %s\n",
            fail_ord ? "FAIL" : "PASS");
    fprintf(rep, "  3 No NaN/Inf                           %s\n",
            fail_nan ? "FAIL" : "PASS");
    fprintf(rep, "  4 No out-of-bounds                     %s\n",
            fail_bound ? "FAIL" : "PASS");
    fprintf(rep, "  5 Energy finite (E <= %.0e)            %s\n",
            E_CAP, fail_e ? "FAIL" : "PASS");
    fprintf(rep, "  6 Interface bond count stable          %s\n",
            fail_iface ? "FAIL" : "PASS");
    fprintf(rep, "  7 Mapping err float-scale              %s\n",
            fail_map ? "FAIL" : "PASS");
    fprintf(rep, "  8 Global Action-Reaction               %s\n",
            fail_ar ? "FAIL" : "PASS");
    fprintf(rep, "  9 VTK sequence + pvd                   %s\n",
            fail_vtk ? "FAIL" : "PASS");
    fprintf(rep, "RESULT: %s\n", ok ? "PASS" : "FAIL");
    if (ok) {
        fprintf(rep, "Phase-3 Symbiotic Coupling: FROZEN\n");
    }
    fclose(rep);

    if (ok) {
        lock = fopen("Result/S5-2/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock,
                    "Prototype Phase-3 S5-2 PASS\n"
                    "System Validation: %d-step FPBDM coupled loop.\n"
                    "No new modules. VTK+pvd ready.\n"
                    "Phase-3 Symbiotic Coupling FROZEN.\n",
                    N_STEPS);
            fclose(lock);
        }
    }

    printf("[S5-2] steps=%d iface=%d maxAR=%.3e maxMap=%.3e Emax=%.3e -> %s\n",
           N_STEPS, iface0, max_ar, max_map, E_max, ok ? "PASS" : "FAIL");
    printf("[S5-2] Result/S5-2/\n");

    (void)n_rej;
    prototype_finalize();
    return ok ? 0 : 1;
}
