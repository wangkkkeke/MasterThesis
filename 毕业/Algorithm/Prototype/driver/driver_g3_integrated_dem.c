/*
 * Phase-2 G3 — Integrated DEM Solver (Generator–Solver Integration)
 *
 * Pipeline: G1 particles + G2 bonds → frozen Solver (bond_compute_force / dem_step)
 * No FEM / Mapping. Solver Core sources used as-is (not modified).
 *
 * Checks:
 *   1) Rest: all |fn|~0, sum F ~ 0
 *   2) Rigid translation: still zero stretch / force
 *   3) Right-plane ux stretch: interface bonds fn = kn*ux; L-L0 = ux;
 *      global action-reaction; dem_step called at least once
 *
 * Result/G3/{vtk,curve,log}
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "vtk_detail.h"

#define NX 5
#define NY 5
#define NZ 5
#define EXPECT_N (NX * NY * NZ)
#define TOL_REL 1.0e-10
#define TOL_ABS 1.0e-12

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\G3 mkdir Result\\G3");
    system("if not exist Result\\G3\\vtk mkdir Result\\G3\\vtk");
    system("if not exist Result\\G3\\curve mkdir Result\\G3\\curve");
    system("if not exist Result\\G3\\log mkdir Result\\G3\\log");
#else
    system("mkdir -p Result/G3/vtk Result/G3/curve Result/G3/log");
#endif
}

static int sphere_index(int ix, int iy, int iz)
{
    return ix * (NY * NZ) + iy * NZ + iz;
}

static void set_all_kn(double kn)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        bond_kn[b] = kn;
        bond_ks[b] = 0.0;
    }
}

static void sum_sphere_force(double *sfx, double *sfy, double *sfz)
{
    int s;
    *sfx = *sfy = *sfz = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        *sfx += sphere_fx[s];
        *sfy += sphere_fy[s];
        *sfz += sphere_fz[s];
    }
}

static double max_abs_fn(void)
{
    int b;
    double m = 0.0;
    for (b = 0; b < bond_num; ++b) {
        if (fabs(bond_fn[b]) > m) {
            m = fabs(bond_fn[b]);
        }
    }
    return m;
}

static int ok_close(double a, double b)
{
    double d = fabs(a - b);
    double s = fabs(a) + fabs(b);
    if (d <= TOL_ABS) {
        return 1;
    }
    if (s > 0.0 && d / s <= TOL_REL) {
        return 1;
    }
    return 0;
}

int main(void)
{
    const double xmin = 0.0, ymin = 0.0, zmin = 0.0;
    const double xmax = 0.020, ymax = 0.020, zmax = 0.020;
    const double R = 0.001;
    const double mass = 1.0;
    const double kn = 1.0e6;
    const double ux = 1.0e-4; /* 0.1 mm stretch on right plane */
    const int cap_bond = 8192;
    const int expect_iface = NY * NZ; /* x-bonds between last two planes */

    double spacing, rcut;
    double sfx, sfy, sfz;
    double dx, dy, dz, L, stretch, fn_th, e_fn, e_fn_max;
    double x_left, x_right;
    int iy, iz, sid, b, a, c;
    int n_iface, ok = 1;
    int fail_gen = 0, fail_rest = 0, fail_rigid = 0;
    int fail_stretch = 0, fail_ar = 0, fail_dem = 0;
    int dem_steps_run = 0;
    double *x0, *y0, *z0;
    FILE *csv, *rep, *lock;

    printf("[G3] Integrated DEM Solver (Generator–Solver Integration)\n");
    ensure_dirs();

    if (prototype_initialize(4, 1, EXPECT_N + 8, cap_bond) != 0) {
        return 1;
    }
    node_num = 0;
    tet_num = 0;
    bond_num = 0;

    /* ---- Generator (G1 + G2) ---- */
    if (sphere_generate_structured_box(xmin, ymin, zmin, xmax, ymax, zmax,
                                       R, mass, NX, NY, NZ) != 0) {
        prototype_finalize();
        return 1;
    }
    spacing = (xmax - xmin - 2.0 * R) / (double)(NX - 1);
    rcut = spacing * 1.01;
    proto_bond_rcut = rcut;
    proto_sphere_radius = R;
    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) {
        prototype_finalize();
        return 1;
    }
    set_all_kn(kn);
    {
        int expect_bonds = NY * NZ * (NX - 1)
                         + NX * NZ * (NY - 1)
                         + NX * NY * (NZ - 1);
        if (sphere_num != EXPECT_N || bond_num != expect_bonds) {
            fail_gen = 1;
            ok = 0;
        }
    }

    x0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    y0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    z0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!x0 || !y0 || !z0) {
        prototype_finalize();
        return 1;
    }
    for (sid = 0; sid < sphere_num; ++sid) {
        x0[sid] = sphere_x[sid];
        y0[sid] = sphere_y[sid];
        z0[sid] = sphere_z[sid];
    }

    vtk_write_spheres("Result/G3/vtk/g3_rest_spheres.vtk");
    vtk_write_bonds("Result/G3/vtk/g3_rest_bonds.vtk");

    /* ---- Check 1: Rest ---- */
    sphere_clear_force();
    bond_compute_force();
    sum_sphere_force(&sfx, &sfy, &sfz);
    if (max_abs_fn() > TOL_ABS || !ok_close(sfx, 0.0) ||
        !ok_close(sfy, 0.0) || !ok_close(sfz, 0.0)) {
        fail_rest = 1;
        ok = 0;
    }

    /* ---- Check 2: Rigid translation ---- */
    for (sid = 0; sid < sphere_num; ++sid) {
        sphere_x[sid] = x0[sid] + ux;
        sphere_y[sid] = y0[sid];
        sphere_z[sid] = z0[sid];
    }
    sphere_clear_force();
    bond_compute_force();
    sum_sphere_force(&sfx, &sfy, &sfz);
    if (max_abs_fn() > TOL_ABS || !ok_close(sfx, 0.0)) {
        fail_rigid = 1;
        ok = 0;
    }
    /* restore */
    for (sid = 0; sid < sphere_num; ++sid) {
        sphere_x[sid] = x0[sid];
        sphere_y[sid] = y0[sid];
        sphere_z[sid] = z0[sid];
        sphere_vx[sid] = sphere_vy[sid] = sphere_vz[sid] = 0.0;
    }

    /* ---- Check 3: Right-plane stretch + Solver ---- */
    x_left = xmin + R;
    x_right = xmax - R;
    for (sid = 0; sid < sphere_num; ++sid) {
        if (fabs(sphere_x[sid] - x_left) <= 1.0e-12) {
            sphere_motion_mode[sid] = MOTION_UNSET; /* held (not integrated) */
        } else {
            sphere_motion_mode[sid] = MOTION_FREE;
        }
    }
    for (iy = 0; iy < NY; ++iy) {
        for (iz = 0; iz < NZ; ++iz) {
            sid = sphere_index(NX - 1, iy, iz);
            sphere_x[sid] = x0[sid] + ux;
        }
    }

    sphere_clear_force();
    bond_compute_force();

    e_fn_max = 0.0;
    n_iface = 0;
    for (b = 0; b < bond_num; ++b) {
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        stretch = L - bond_L0[b];
        fn_th = kn * stretch;
        e_fn = fabs(bond_fn[b] - fn_th);
        if (e_fn > e_fn_max) {
            e_fn_max = e_fn;
        }

        /* interface: connects last two x-planes, nearly along x */
        if (fabs(stretch - ux) <= 1.0e-9 * (1.0 + fabs(ux)) &&
            fabs(dy) < 1.0e-12 && fabs(dz) < 1.0e-12) {
            n_iface++;
            if (!ok_close(bond_fn[b], kn * ux)) {
                fail_stretch = 1;
                ok = 0;
            }
        } else if (fabs(stretch) > TOL_ABS * 100.0) {
            /* other bonds should remain near L0 at this kinematic step */
            fail_stretch = 1;
            ok = 0;
        }
    }
    if (n_iface != expect_iface || e_fn_max > TOL_ABS * 10.0) {
        fail_stretch = 1;
        ok = 0;
    }

    sum_sphere_force(&sfx, &sfy, &sfz);
    if (!ok_close(sfx, 0.0) || !ok_close(sfy, 0.0) || !ok_close(sfz, 0.0)) {
        fail_ar = 1;
        ok = 0;
    }

    csv = fopen("Result/G3/curve/integration.csv", "w");
    if (csv) {
        fprintf(csv, "bond_id,i,j,L0,L,stretch,fn,fn_th\n");
        for (b = 0; b < bond_num; ++b) {
            a = bond_sphereA[b];
            c = bond_sphereB[b];
            dx = sphere_x[a] - sphere_x[c];
            dy = sphere_y[a] - sphere_y[c];
            dz = sphere_z[a] - sphere_z[c];
            L = sqrt(dx * dx + dy * dy + dz * dz);
            stretch = L - bond_L0[b];
            fn_th = kn * stretch;
            fprintf(csv, "%d,%d,%d,%.12e,%.12e,%.12e,%.12e,%.12e\n",
                    b, a, c, bond_L0[b], L, stretch, bond_fn[b], fn_th);
        }
        fclose(csv);
    }

    vtk_write_spheres("Result/G3/vtk/g3_stretch_spheres.vtk");
    vtk_write_bonds("Result/G3/vtk/g3_stretch_bonds.vtk");

    /* dem_step once: frozen Solver path exercised */
    proto_dt = 1.0e-6;
    dem_step();
    dem_steps_run = 1;
    /* left plane held: must not move */
    for (iy = 0; iy < NY; ++iy) {
        for (iz = 0; iz < NZ; ++iz) {
            sid = sphere_index(0, iy, iz);
            if (!ok_close(sphere_x[sid], x0[sid])) {
                fail_dem = 1;
                ok = 0;
            }
        }
    }
    /* right free plane under tension should start moving toward -x */
    {
        sid = sphere_index(NX - 1, 0, 0);
        if (!(sphere_x[sid] < x0[sid] + ux)) {
            fail_dem = 1;
            ok = 0;
        }
    }

    vtk_write_spheres("Result/G3/vtk/g3_after_dem_spheres.vtk");
    vtk_write_bonds("Result/G3/vtk/g3_after_dem_bonds.vtk");

    rep = fopen("Result/G3/log/report.txt", "w");
    if (!rep) {
        free(x0); free(y0); free(z0);
        prototype_finalize();
        return 1;
    }
    fprintf(rep, "Phase-2 G3 — Integrated DEM Solver (Generator–Solver Integration)\n");
    fprintf(rep, "N=%d bonds=%d kn=%.3e ux=%.3e spacing=%.6g\n",
            sphere_num, bond_num, kn, ux, spacing);
    fprintf(rep, "iface_bonds got=%d expect=%d  e_fn_max=%.3e\n",
            n_iface, expect_iface, e_fn_max);
    fprintf(rep, "sumF=(%.3e,%.3e,%.3e) dem_steps=%d\n",
            sfx, sfy, sfz, dem_steps_run);
    fprintf(rep, "Checks:\n");
    fprintf(rep, "  Generator feed (N,bonds)     %s\n", fail_gen ? "FAIL" : "PASS");
    fprintf(rep, "  Rest zero stress             %s\n", fail_rest ? "FAIL" : "PASS");
    fprintf(rep, "  Rigid translation null       %s\n", fail_rigid ? "FAIL" : "PASS");
    fprintf(rep, "  Stretch fn=kn*dL (iface)     %s\n", fail_stretch ? "FAIL" : "PASS");
    fprintf(rep, "  Action-Reaction sumF=0       %s\n", fail_ar ? "FAIL" : "PASS");
    fprintf(rep, "  dem_step path (hold/move)    %s\n", fail_dem ? "FAIL" : "PASS");
    fprintf(rep, "RESULT: %s\n", ok ? "PASS" : "FAIL");
    fclose(rep);

    if (ok) {
        lock = fopen("Result/G3/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock,
                    "Prototype Phase-2 G3 PASS\n"
                    "Integrated DEM Solver: Generator output drives frozen Solver.\n"
                    "Rest / rigid / stretch+AR / dem_step verified.\n"
                    "Next: G4 Cell Linked List Optimization\n");
            fclose(lock);
        }
    }

    printf("[G3] N=%d bonds=%d iface=%d e_fn_max=%.2e -> %s\n",
           sphere_num, bond_num, n_iface, e_fn_max, ok ? "PASS" : "FAIL");
    printf("[G3] Result/G3/vtk/  Result/G3/curve/integration.csv\n");

    free(x0); free(y0); free(z0);
    prototype_finalize();
    return ok ? 0 : 1;
}

