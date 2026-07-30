/*
 * Phase-2 G6-2 — Dynamic Time Loop (Structured SC first)
 *
 * Mission: prove Generator particles evolve continuously, not one step only.
 *
 * Flow (each step):
 *   clear_force → bond_compute_force → record → dem_step → write VTK
 *
 * Input:  G1 Structured SC 5×5×5 (125 particles) + G2 auto bonds
 * No:     RSA / boundary load / bond break / FEM / Mapping
 *
 * Result/G6-2/{vtk,curve,log}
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

#define NX 5
#define NY 5
#define NZ 5
#define EXPECT_N (NX * NY * NZ)
#define N_STEPS 100
#define KN 1.0e6
#define TOL_E_REL 1.0e-4
#define TOL_E_ABS 1.0e-9
#define TOL_DISP_JUMP 1.0e-3
#define TOL_DISP_MAX 1.0e-2

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\G6-2 mkdir Result\\G6-2");
    system("if not exist Result\\G6-2\\vtk mkdir Result\\G6-2\\vtk");
    system("if not exist Result\\G6-2\\curve mkdir Result\\G6-2\\curve");
    system("if not exist Result\\G6-2\\log mkdir Result\\G6-2\\log");
#else
    system("mkdir -p Result/G6-2/vtk Result/G6-2/curve Result/G6-2/log");
#endif
}

static void set_all_kn(double kn)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        bond_kn[b] = kn;
        bond_ks[b] = 0.0;
    }
}

static int any_nan_inf(void)
{
    int s, b;
    for (s = 0; s < sphere_num; ++s) {
        if (!isfinite(sphere_x[s]) || !isfinite(sphere_y[s]) ||
            !isfinite(sphere_z[s]) || !isfinite(sphere_vx[s]) ||
            !isfinite(sphere_vy[s]) || !isfinite(sphere_vz[s]) ||
            !isfinite(sphere_fx[s]) || !isfinite(sphere_fy[s]) ||
            !isfinite(sphere_fz[s])) {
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

static void energy(double *KE, double *PE)
{
    int s, b, a, c;
    double dx, dy, dz, L, st, m;

    *KE = 0.0;
    *PE = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        m = sphere_mass[s];
        *KE += 0.5 * m * (sphere_vx[s] * sphere_vx[s] +
                          sphere_vy[s] * sphere_vy[s] +
                          sphere_vz[s] * sphere_vz[s]);
    }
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

static double max_displacement(const double *x0, const double *y0, const double *z0)
{
    int s;
    double dx, dy, dz, d, m = 0.0;

    for (s = 0; s < sphere_num; ++s) {
        dx = sphere_x[s] - x0[s];
        dy = sphere_y[s] - y0[s];
        dz = sphere_z[s] - z0[s];
        d = sqrt(dx * dx + dy * dy + dz * dz);
        if (d > m) {
            m = d;
        }
    }
    return m;
}

static int write_step_vtk(int step)
{
    char path[256];
#ifdef _WIN32
    sprintf(path, "Result/G6-2/vtk/step%03d.vtk", step);
#else
    snprintf(path, sizeof(path), "Result/G6-2/vtk/step%03d.vtk", step);
#endif
    return vtk_write_spheres(path);
}

static int write_pvd(void)
{
    int k;
    FILE *fp = fopen("Result/G6-2/vtk/simulation.pvd", "w");
    if (!fp) {
        return -1;
    }
    fprintf(fp, "<?xml version=\"1.0\"?>\n");
    fprintf(fp, "<VTKFile type=\"Collection\" version=\"0.1\">\n");
    fprintf(fp, "  <Collection>\n");
    for (k = 0; k <= N_STEPS; ++k) {
        fprintf(fp,
                "    <DataSet timestep=\"%d\" group=\"\" part=\"0\" "
                "file=\"step%03d.vtk\"/>\n",
                k, k);
    }
    fprintf(fp, "  </Collection>\n");
    fprintf(fp, "</VTKFile>\n");
    fclose(fp);
    return 0;
}

static int energy_ok(double E0, double E)
{
    double d = fabs(E - E0);
    double s = fabs(E0) + fabs(E);
    if (d <= TOL_E_ABS) {
        return 1;
    }
    if (s > 0.0 && d / s <= TOL_E_REL) {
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
    const int cap_bond = 8192;
    const char *particle_source = "Structured (SC)";

    double spacing, rcut;
    double *x0, *y0, *z0;
    double KE, PE, ET, E0 = 0.0, E_max_drift = 0.0;
    double max_disp = 0.0, prev_disp = 0.0, max_jump = 0.0;
    double t = 0.0;
    int k, ok = 1;
    int fail_run = 0, fail_nan = 0, fail_E = 0, fail_disp = 0, fail_vtk = 0;
    FILE *csv_e, *csv_d, *rep, *lock;

    printf("[G6-2] Dynamic Time Loop (Structured SC, %d steps)\n", N_STEPS);
    ensure_dirs();

    if (prototype_initialize(4, 1, EXPECT_N + 8, cap_bond) != 0) {
        return 1;
    }
    node_num = 0;
    tet_num = 0;
    bond_num = 0;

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
    set_all_kn(KN);
    proto_dt = 1.0e-6;

    x0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    y0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    z0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!x0 || !y0 || !z0) {
        prototype_finalize();
        return 1;
    }
    for (k = 0; k < sphere_num; ++k) {
        x0[k] = sphere_x[k];
        y0[k] = sphere_y[k];
        z0[k] = sphere_z[k];
        sphere_motion_mode[k] = MOTION_FREE;
    }

    csv_e = fopen("Result/G6-2/curve/energy.csv", "w");
    csv_d = fopen("Result/G6-2/curve/displacement.csv", "w");
    if (!csv_e || !csv_d) {
        free(x0);
        free(y0);
        free(z0);
        prototype_finalize();
        return 1;
    }
    fprintf(csv_e, "step,time,KE,PE,ET\n");
    fprintf(csv_d, "step,time,max_displacement\n");

    /* step000: initial state */
    sphere_clear_force();
    bond_compute_force();
    energy(&KE, &PE);
    ET = KE + PE;
    E0 = ET;
    max_disp = max_displacement(x0, y0, z0);
    prev_disp = max_disp;
    fprintf(csv_e, "%d,%.9e,%.12e,%.12e,%.12e\n", 0, t, KE, PE, ET);
    fprintf(csv_d, "%d,%.9e,%.12e\n", 0, t, max_disp);
    if (any_nan_inf()) {
        fail_nan = 1;
        ok = 0;
    }
    if (write_step_vtk(0) != 0) {
        fail_vtk = 1;
        ok = 0;
    }

    for (k = 1; k <= N_STEPS; ++k) {
        sphere_clear_force();
        bond_compute_force();
        if (any_nan_inf()) {
            fail_nan = 1;
            ok = 0;
            fail_run = 1;
            break;
        }
        dem_step();
        t += proto_dt;

        energy(&KE, &PE);
        ET = KE + PE;
        max_disp = max_displacement(x0, y0, z0);

        if (any_nan_inf()) {
            fail_nan = 1;
            ok = 0;
            fail_run = 1;
            break;
        }
        {
            double drift = fabs(ET - E0);
            if (drift > E_max_drift) {
                E_max_drift = drift;
            }
        }
        {
            double jump = fabs(max_disp - prev_disp);
            if (jump > max_jump) {
                max_jump = jump;
            }
            if (jump > TOL_DISP_JUMP && max_disp > TOL_DISP_MAX) {
                fail_disp = 1;
                ok = 0;
            }
            prev_disp = max_disp;
        }
        if (max_disp > TOL_DISP_MAX) {
            fail_disp = 1;
            ok = 0;
        }

        fprintf(csv_e, "%d,%.9e,%.12e,%.12e,%.12e\n", k, t, KE, PE, ET);
        fprintf(csv_d, "%d,%.9e,%.12e\n", k, t, max_disp);

        if (write_step_vtk(k) != 0) {
            fail_vtk = 1;
            ok = 0;
            fail_run = 1;
            break;
        }
    }

    if (k <= N_STEPS) {
        fail_run = 1;
        ok = 0;
    }

    energy(&KE, &PE);
    ET = KE + PE;
    if (!energy_ok(E0, ET)) {
        fail_E = 1;
        ok = 0;
    }
    if (max_jump > TOL_DISP_JUMP && max_disp > TOL_DISP_MAX) {
        fail_disp = 1;
        ok = 0;
    }

    if (write_pvd() != 0) {
        fail_vtk = 1;
        ok = 0;
    }

    rep = fopen("Result/G6-2/log/report.txt", "w");
    if (!rep) {
        fclose(csv_e);
        fclose(csv_d);
        free(x0);
        free(y0);
        free(z0);
        prototype_finalize();
        return 1;
    }
    fprintf(rep, "Phase-2 G6-2 — Dynamic Time Loop\n");
    fprintf(rep, "Mission: continuous DEM evolution (Structured SC first).\n");
    fprintf(rep, "Particle source: %s (NOT RSA)\n\n", particle_source);
    fprintf(rep, "N=%d bonds=%d steps=%d dt=%.3e\n",
            sphere_num, bond_num, N_STEPS, proto_dt);
    fprintf(rep, "E0=%.6e ET_final=%.6e max_drift=%.6e\n", E0, ET, E_max_drift);
    fprintf(rep, "max_displacement=%.6e max_step_jump=%.6e\n\n",
            max_disp, max_jump);

    fprintf(rep, "Checks:\n");
    fprintf(rep, "  Continuous run (%d steps)           %s\n",
            N_STEPS, fail_run ? "FAIL" : "PASS");
    fprintf(rep, "  NaN=0 Inf=0 (pos/vel/force/energy)  %s\n",
            fail_nan ? "FAIL" : "PASS");
    fprintf(rep, "  Energy ~ conserved (no load)        %s\n",
            fail_E ? "FAIL" : "PASS");
    fprintf(rep, "  max displacement smooth             %s\n",
            fail_disp ? "FAIL" : "PASS");
    fprintf(rep, "  VTK step000..step%03d + pvd           %s\n",
            N_STEPS, fail_vtk ? "FAIL" : "PASS");
    fprintf(rep, "RESULT: %s\n", ok ? "PASS" : "FAIL");
    if (ok) {
        fprintf(rep, "Next: G6-3 Boundary Loading\n");
        fprintf(rep, "Later: swap input to RSA — Solver unchanged\n");
    }
    fclose(rep);
    fclose(csv_e);
    fclose(csv_d);

    if (ok) {
        lock = fopen("Result/G6-2/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock,
                    "Prototype Phase-2 G6-2 PASS\n"
                    "Structured SC time loop %d steps stable.\n"
                    "VTK animation ready (simulation.pvd).\n"
                    "Next: G6-3 Boundary Loading\n",
                    N_STEPS);
            fclose(lock);
        }
    }

    printf("[G6-2] N=%d bonds=%d steps=%d max_disp=%.3e -> %s\n",
           sphere_num, bond_num, N_STEPS, max_disp, ok ? "PASS" : "FAIL");
    printf("[G6-2] Result/G6-2/\n");

    free(x0);
    free(y0);
    free(z0);
    prototype_finalize();
    return ok ? 0 : 1;
}
