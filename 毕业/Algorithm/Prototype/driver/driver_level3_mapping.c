/*
 * Level 3 — Single CONSTRAINED <-> Single FREE
 * Loop: prescribe FEM nodes -> proxy_update -> bond -> force_mapping
 *
 * No Random Packing, no one-to-many, no dem_step (FREE held fixed).
 *
 * Checks:
 *   1) Fn == kn * (L - L0)
 *   2) F_proxy + F_free == 0  (action-reaction)
 *   3) sum(N_i * R) on nodes == F_proxy  (force return)
 *
 * Result/L3/{vtk,curve,log}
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
    system("if not exist Result\\L3 mkdir Result\\L3");
    system("if not exist Result\\L3\\vtk mkdir Result\\L3\\vtk");
    system("if not exist Result\\L3\\curve mkdir Result\\L3\\curve");
    system("if not exist Result\\L3\\log mkdir Result\\L3\\log");
#else
    system("mkdir -p Result/L3/vtk Result/L3/curve Result/L3/log");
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

static void clear_node_force(void)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
    }
}

static void clear_sphere_force(void)
{
    sphere_clear_force();
}

static double vec_norm(double x, double y, double z)
{
    return sqrt(x * x + y * y + z * z);
}

int main(void)
{
    const double kn = 1.0e6;
    const double R = 0.08;
    const double tol_rel = 1.0e-10;
    const double tol_abs = 1.0e-9;
    const int nstep = 20;
    const double stretch_max = 5.0e-3; /* 5 mm end stretch */
    int i, step, ok = 1;
    double L0, free_x0, free_y0, free_z0;
    FILE *csv, *rep;
    char prefix[256];

    printf("[L3] Single CONSTRAINED <-> Single FREE — Mapping/Bond/Return\n");
    ensure_dirs();

    if (prototype_initialize(8, 2, 4, 4) != 0) {
        return 1;
    }

    /* One tet */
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

    sphere_num = 2;
    /* 0: CONSTRAINED at centroid */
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
    }
    /* 1: FREE along +x (fixed during test) */
    sphere_x[1] = 0.60;
    sphere_y[1] = 0.25;
    sphere_z[1] = 0.25;
    free_x0 = sphere_x[1];
    free_y0 = sphere_y[1];
    free_z0 = sphere_z[1];
    sphere_vx[1] = sphere_vy[1] = sphere_vz[1] = 0.0;
    sphere_ax[1] = sphere_ay[1] = sphere_az[1] = 0.0;
    sphere_fx[1] = sphere_fy[1] = sphere_fz[1] = 0.0;
    sphere_radius[1] = R;
    sphere_mass[1] = 1.0;
    sphere_hostTet[1] = -1;
    sphere_N1[1] = sphere_N2[1] = sphere_N3[1] = sphere_N4[1] = 0.0;
    sphere_region[1] = REGION_DEM;
    sphere_motion_mode[1] = MOTION_FREE;

    bond_num = 1;
    bond_sphereA[0] = 0; /* proxy */
    bond_sphereB[0] = 1; /* free */
    bond_kn[0] = kn;
    bond_ks[0] = 0.0;
    if (bond_create() != 0) {
        prototype_finalize();
        return 1;
    }
    L0 = bond_L0[0];
    printf("[L3] L0=%.6e kn=%.3e active=%d\n", L0, kn, (int)bond_active[0]);
    if (bond_active[0] != BOND_ACTIVE) {
        printf("[L3] FAIL bond not ACTIVE\n");
        prototype_finalize();
        return 1;
    }

    csv = fopen("Result/L3/curve/bond_mapping.csv", "w");
    rep = fopen("Result/L3/log/report.txt", "w");
    if (!csv || !rep) {
        prototype_finalize();
        return 1;
    }
    fprintf(csv,
            "step,stretch_cmd,L,dL,fn,fn_theory,"
            "e_fn_rel,"
            "Fpx,Fpy,Fpz,Ffx,Ffy,Ffz,e_AR,"
            "Snx,Sny,Snz,e_map\n");
    fprintf(rep, "Level 3 — Single CONSTRAINED <-> Single FREE\n");
    fprintf(rep, "Loop: node prescribe -> proxy_update -> bond -> mapping\n");
    fprintf(rep, "FREE held fixed (no dem_step). No packing / one-to-many.\n");
    fprintf(rep, "kn=%.6e L0=%.8e tol_rel=%.1e tol_abs=%.1e\n",
            kn, L0, tol_rel, tol_abs);

    for (step = 0; step <= nstep; ++step) {
        double s = (double)step / (double)nstep;
        double ux = stretch_max * s; /* rigid +x move of tet */
        double L, dL, fn_th, e_fn, e_ar, e_map;
        double snx, sny, snz;
        double dx, dy, dz;

        /* reset FREE (held), move all FEM nodes rigidly in +x */
        for (i = 0; i < 4; ++i) {
            node_x[i] = g_x0[i] + ux;
            node_y[i] = g_y0[i];
            node_z[i] = g_z0[i];
            node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
        }
        sphere_x[1] = free_x0;
        sphere_y[1] = free_y0;
        sphere_z[1] = free_z0;
        sphere_vx[1] = sphere_vy[1] = sphere_vz[1] = 0.0;

        clear_sphere_force();
        clear_node_force();

        proxy_update();          /* CONSTRAINED follows FEM */
        bond_compute_force();    /* Bond forces on both spheres */
        force_mapping_proxy_to_tet(); /* Force return to nodes */

        dx = sphere_x[0] - sphere_x[1];
        dy = sphere_y[0] - sphere_y[1];
        dz = sphere_z[0] - sphere_z[1];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        dL = L - L0;
        fn_th = kn * dL;

        e_fn = fabs(bond_fn[0] - fn_th);
        if (fabs(fn_th) > tol_abs) {
            e_fn /= fabs(fn_th);
        }

        e_ar = vec_norm(sphere_fx[0] + sphere_fx[1],
                        sphere_fy[0] + sphere_fy[1],
                        sphere_fz[0] + sphere_fz[1]);

        snx = node_fx[0] + node_fx[1] + node_fx[2] + node_fx[3];
        sny = node_fy[0] + node_fy[1] + node_fy[2] + node_fy[3];
        snz = node_fz[0] + node_fz[1] + node_fz[2] + node_fz[3];
        e_map = vec_norm(snx - sphere_fx[0], sny - sphere_fy[0], snz - sphere_fz[0]);

        fprintf(csv,
                "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                "%.8e,%.8e,%.8e,%.8e\n",
                step, ux, L, dL, bond_fn[0], fn_th, e_fn,
                sphere_fx[0], sphere_fy[0], sphere_fz[0],
                sphere_fx[1], sphere_fy[1], sphere_fz[1], e_ar,
                snx, sny, snz, e_map);

        if (!isfinite(e_fn) || !isfinite(e_ar) || !isfinite(e_map) ||
            e_fn > tol_rel || e_ar > tol_abs || e_map > tol_abs) {
            ok = 0;
            printf("[L3] FAIL step=%d e_fn=%.3e e_ar=%.3e e_map=%.3e\n",
                   step, e_fn, e_ar, e_map);
        }

        if (step == 0 || step == nstep / 2 || step == nstep) {
            sprintf(prefix, "Result/L3/vtk/step_%02d", step);
            vtk_write_all_detail(prefix, g_x0, g_y0, g_z0);
            printf("[L3] step=%d dL=%.4e fn=%.6e th=%.6e e_fn=%.2e e_AR=%.2e e_map=%.2e\n",
                   step, dL, bond_fn[0], fn_th, e_fn, e_ar, e_map);
        }
    }

    fprintf(rep, "Checks: e_fn_rel<=%.1e; |F_p+F_f|<=%.1e; |sum F_node - F_p|<=%.1e\n",
            tol_rel, tol_abs, tol_abs);
    fprintf(rep, "RESULT: %s\n", ok ? "PASS" : "FAIL");
    fclose(csv);
    fclose(rep);

    {
        FILE *lock = fopen("Result/L3/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock,
                    "Level 3 Verification\n"
                    "Status: %s\n"
                    "Single CONSTRAINED <-> Single FREE\n"
                    "Closed loop: Proxy update -> Bond -> Force Return\n"
                    "No Random Packing / No one-to-many.\n"
                    "Next: Level 4 One CONSTRAINED <-> Multiple FREE\n",
                    ok ? "PASS" : "FAIL");
            fclose(lock);
        }
    }

    printf("[L3] %s\n", ok ? "PASS" : "FAIL");
    printf("[L3] Result/L3/curve/bond_mapping.csv\n");
    printf("[L3] Result/L3/log/report.txt\n");

    prototype_finalize();
    return ok ? 0 : 1;
}
