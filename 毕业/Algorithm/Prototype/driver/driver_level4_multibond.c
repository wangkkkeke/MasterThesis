/*
 * Level 4 — One CONSTRAINED <-> Multiple FREE (multi-bond superposition)
 *
 * Hand-placed FREEs + bonds (no packing / radius search / auto generate).
 *
 * Checks:
 *   1) Each bond: Fn_i == kn * (L_i - L0_i) independently
 *   2) F_proxy == sum over bonds of force_on_proxy_from_bond_i  (accumulation)
 *   3) sum(node forces) == F_proxy  (mapping of total reaction, not overwrite)
 *   4) F_proxy + sum(F_free) == 0  (global AR on particles)
 *
 * Result/L4/{vtk,curve,log}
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

#define N_FREE 4

static double *g_x0, *g_y0, *g_z0;
static double free0_x[N_FREE], free0_y[N_FREE], free0_z[N_FREE];

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\L4 mkdir Result\\L4");
    system("if not exist Result\\L4\\vtk mkdir Result\\L4\\vtk");
    system("if not exist Result\\L4\\curve mkdir Result\\L4\\curve");
    system("if not exist Result\\L4\\log mkdir Result\\L4\\log");
#else
    system("mkdir -p Result/L4/vtk Result/L4/curve Result/L4/log");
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

static double vnorm(double x, double y, double z)
{
    return sqrt(x * x + y * y + z * z);
}

/* Force on sphere A from one bond (same convention as bond_force.c) */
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

int main(void)
{
    const double kn = 1.0e6;
    const double R = 0.06;
    const double tol_rel = 1.0e-10;
    const double tol_abs = 1.0e-8;
    const int nstep = 16;
    const double ux_max = 4.0e-3;
    /* FREE offsets from proxy rest (0.25,0.25,0.25) */
    const double off[N_FREE][3] = {
        { 0.35, 0.00, 0.00},
        {-0.20, 0.30, 0.00},
        { 0.00,-0.25, 0.30},
        { 0.15, 0.15,-0.25}
    };
    int i, step, b, ok = 1;
    FILE *csv, *rep;
    char prefix[256];

    printf("[L4] One CONSTRAINED <-> %d FREE — multi-bond superposition\n", N_FREE);
    ensure_dirs();

    if (prototype_initialize(8, 2, 16, 16) != 0) {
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

    sphere_num = 1 + N_FREE;
    /* Proxy id=0 */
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
    /* FREE ids 1..N_FREE — held fixed */
    for (i = 0; i < N_FREE; ++i) {
        int sid = 1 + i;
        sphere_x[sid] = 0.25 + off[i][0];
        sphere_y[sid] = 0.25 + off[i][1];
        sphere_z[sid] = 0.25 + off[i][2];
        free0_x[i] = sphere_x[sid];
        free0_y[i] = sphere_y[sid];
        free0_z[i] = sphere_z[sid];
        sphere_vx[sid] = sphere_vy[sid] = sphere_vz[sid] = 0.0;
        sphere_ax[sid] = sphere_ay[sid] = sphere_az[sid] = 0.0;
        sphere_fx[sid] = sphere_fy[sid] = sphere_fz[sid] = 0.0;
        sphere_radius[sid] = R;
        sphere_mass[sid] = 1.0;
        sphere_hostTet[sid] = -1;
        sphere_N1[sid] = sphere_N2[sid] = sphere_N3[sid] = sphere_N4[sid] = 0.0;
        sphere_region[sid] = REGION_DEM;
        sphere_motion_mode[sid] = MOTION_FREE;
    }

    bond_num = N_FREE;
    for (b = 0; b < N_FREE; ++b) {
        bond_sphereA[b] = 0;       /* always Proxy as A */
        bond_sphereB[b] = 1 + b; /* Free */
        bond_kn[b] = kn;
        bond_ks[b] = 0.0;
    }
    if (bond_create() != 0) {
        prototype_finalize();
        return 1;
    }
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) {
            printf("[L4] FAIL bond %d inactive\n", b);
            prototype_finalize();
            return 1;
        }
    }
    printf("[L4] bonds=%d all ACTIVE (hand-placed)\n", bond_num);

    csv = fopen("Result/L4/curve/multibond.csv", "w");
    rep = fopen("Result/L4/log/report.txt", "w");
    if (!csv || !rep) {
        prototype_finalize();
        return 1;
    }
    fprintf(csv,
            "step,ux,"
            "e_fn_max,e_superpose,e_map,e_global_AR,"
            "Fpx,Fpy,Fpz\n");
    fprintf(rep, "Level 4 — One CONSTRAINED <-> Multiple FREE\n");
    fprintf(rep, "N_FREE=%d bonds=%d kn=%.3e\n", N_FREE, bond_num, kn);
    fprintf(rep, "Goals: independent bonds, Proxy sum, mapping of total, global AR\n");
    fprintf(rep, "No packing / radius search / auto generate.\n");

    for (step = 0; step <= nstep; ++step) {
        double s = (double)step / (double)nstep;
        double ux = ux_max * s;
        double e_fn_max = 0.0, e_sup, e_map, e_gar;
        double spx = 0.0, spy = 0.0, spz = 0.0; /* analytic sum on proxy */
        double sfx = 0.0, sfy = 0.0, sfz = 0.0; /* sum free forces */
        double snx, sny, snz;
        double fx, fy, fz, fn, fn_th, L, dx, dy, dz;

        for (i = 0; i < 4; ++i) {
            node_x[i] = g_x0[i] + ux;
            node_y[i] = g_y0[i];
            node_z[i] = g_z0[i];
            node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
        }
        for (i = 0; i < N_FREE; ++i) {
            int sid = 1 + i;
            sphere_x[sid] = free0_x[i];
            sphere_y[sid] = free0_y[i];
            sphere_z[sid] = free0_z[i];
            sphere_vx[sid] = sphere_vy[sid] = sphere_vz[sid] = 0.0;
        }

        sphere_clear_force();
        clear_node_force();
        proxy_update();
        bond_compute_force();
        force_mapping_proxy_to_tet();

        /* (1) each bond independent Fn check + (2) analytic Proxy sum */
        for (b = 0; b < bond_num; ++b) {
            int a = bond_sphereA[b];
            int c = bond_sphereB[b];
            double efn;
            dx = sphere_x[a] - sphere_x[c];
            dy = sphere_y[a] - sphere_y[c];
            dz = sphere_z[a] - sphere_z[c];
            L = sqrt(dx * dx + dy * dy + dz * dz);
            fn_th = bond_kn[b] * (L - bond_L0[b]);
            efn = fabs(bond_fn[b] - fn_th);
            if (fabs(fn_th) > tol_abs) {
                efn /= fabs(fn_th);
            }
            if (efn > e_fn_max) {
                e_fn_max = efn;
            }
            bond_force_on_A(b, &fx, &fy, &fz, &fn);
            spx += fx;
            spy += fy;
            spz += fz;
        }

        e_sup = vnorm(sphere_fx[0] - spx, sphere_fy[0] - spy, sphere_fz[0] - spz);

        snx = node_fx[0] + node_fx[1] + node_fx[2] + node_fx[3];
        sny = node_fy[0] + node_fy[1] + node_fy[2] + node_fy[3];
        snz = node_fz[0] + node_fz[1] + node_fz[2] + node_fz[3];
        e_map = vnorm(snx - sphere_fx[0], sny - sphere_fy[0], snz - sphere_fz[0]);

        for (i = 0; i < N_FREE; ++i) {
            int sid = 1 + i;
            sfx += sphere_fx[sid];
            sfy += sphere_fy[sid];
            sfz += sphere_fz[sid];
        }
        e_gar = vnorm(sphere_fx[0] + sfx, sphere_fy[0] + sfy, sphere_fz[0] + sfz);

        fprintf(csv, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                step, ux, e_fn_max, e_sup, e_map, e_gar,
                sphere_fx[0], sphere_fy[0], sphere_fz[0]);

        if (!isfinite(e_fn_max) || !isfinite(e_sup) || !isfinite(e_map) || !isfinite(e_gar) ||
            e_fn_max > tol_rel || e_sup > tol_abs || e_map > tol_abs || e_gar > tol_abs) {
            ok = 0;
            printf("[L4] FAIL step=%d e_fn=%.2e e_sup=%.2e e_map=%.2e e_AR=%.2e\n",
                   step, e_fn_max, e_sup, e_map, e_gar);
        }

        if (step == 0 || step == nstep / 2 || step == nstep) {
            sprintf(prefix, "Result/L4/vtk/step_%02d", step);
            vtk_write_all_detail(prefix, g_x0, g_y0, g_z0);
            printf("[L4] step=%d ux=%.3e e_fn=%.2e e_sup=%.2e e_map=%.2e e_AR=%.2e\n",
                   step, ux, e_fn_max, e_sup, e_map, e_gar);
        }
    }

    fprintf(rep, "PASS if e_fn_max<=%.1e and e_sup/e_map/e_AR<=%.1e\n",
            tol_rel, tol_abs);
    fprintf(rep, "RESULT: %s\n", ok ? "PASS" : "FAIL");
    fclose(csv);
    fclose(rep);

    {
        FILE *lock = fopen("Result/L4/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock,
                    "Level 4 Verification\n"
                    "Status: %s\n"
                    "One CONSTRAINED <-> Multiple FREE\n"
                    "Multi-bond superposition + Mapping of total reaction\n"
                    "No Random Packing / auto bond search.\n"
                    "Next (later): auto bond / Random Packing / DEM fill\n",
                    ok ? "PASS" : "FAIL");
            fclose(lock);
        }
    }

    printf("[L4] %s\n", ok ? "PASS" : "FAIL");
    printf("[L4] Result/L4/curve/multibond.csv\n");
    printf("[L4] Result/L4/log/report.txt\n");

    prototype_finalize();
    return ok ? 0 : 1;
}
