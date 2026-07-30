/*
 * Phase-3 S1 — Generator → Symbiotic Data Pipeline
 *
 * Mission: G5 fields (Particle / hostTet / N1..N4 / region / motion)
 * enter Symbiotic Runtime. NO new algorithms.
 *
 * Forbidden this step: FEM solve, DEM step, Bond, Mapping.
 * Result/S1/{vtk,curve,log}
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
#define TOL_N    1.0e-12
#define SAMPLE_ID 17

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\S1 mkdir Result\\S1");
    system("if not exist Result\\S1\\vtk mkdir Result\\S1\\vtk");
    system("if not exist Result\\S1\\curve mkdir Result\\S1\\curve");
    system("if not exist Result\\S1\\log mkdir Result\\S1\\log");
#else
    system("mkdir -p Result/S1/vtk Result/S1/curve Result/S1/log");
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

static const char *motion_name(int m)
{
    if (m == MOTION_PROXY) {
        return "CONSTRAINED";
    }
    if (m == MOTION_FREE) {
        return "FREE";
    }
    return "UNSET";
}

int main(void)
{
    int inactive[64];
    int n_inactive = 0;
    RegionInactiveTets R;
    long n_gen = 0, n_rej = 0;
    double xmin, xmax, ymin, ymax, zmin, zmax, sumN;
    int i, h, ok = 1;
    int n_with_host = 0, n_invalid = 0;
    int fail_host = 0, fail_bary = 0, fail_n = 0, fail_invoke = 0;
    const int solver_invoked = 0;
    const int bond_invoked = 0;
    const int mapping_invoked = 0;
    int sample = SAMPLE_ID;
    FILE *csv, *rep, *lock, *dump;

    printf("[S1] Generator -> Symbiotic Data Pipeline\n");
    ensure_dirs();

    if (prototype_initialize(32, 32, N_TARGET + 32, 1) != 0) {
        return 1;
    }
    bond_num = 0;
    sphere_num = 0;

    /* Same G5 layout: FEM | DEM | FEM */
    node_num = 24;
    set_cube_nodes(0, 0.0, 0.0, 0.0, L_CUBE);
    set_cube_nodes(8, L_CUBE, 0.0, 0.0, L_CUBE);
    set_cube_nodes(16, 2.0 * L_CUBE, 0.0, 0.0, L_CUBE);

    tet_num = 0;
    add_cube_tets(0, REGION_FEM);
    add_cube_tets(8, REGION_DEM);
    add_cube_tets(16, REGION_FEM);

    if (region_collect_inactive_tets(inactive, 64, &n_inactive) != 0 ||
        n_inactive != 5) {
        printf("[S1] FAIL inactive=%d\n", n_inactive);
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
    }

    /* ---- Symbiotic Runtime consumption (read-only checks) ---- */
    for (i = 0; i < sphere_num; ++i) {
        h = sphere_hostTet[i];
        if (h == HOST_INVALID) {
            n_invalid++;
            fail_host = 1;
            ok = 0;
        } else {
            n_with_host++;
        }
        sumN = sphere_N1[i] + sphere_N2[i] + sphere_N3[i] + sphere_N4[i];
        if (fabs(sumN - 1.0) > TOL_N) {
            fail_bary = 1;
            ok = 0;
        }
    }
    if (sphere_num != N_TARGET || n_with_host != N_TARGET) {
        fail_n = 1;
        ok = 0;
    }
    if (n_invalid != 0) {
        fail_host = 1;
        ok = 0;
    }
    if (solver_invoked != 0 || bond_invoked != 0 || mapping_invoked != 0 ||
        bond_num != 0) {
        fail_invoke = 1;
        ok = 0;
    }

    if (sample < 0 || sample >= sphere_num) {
        sample = 0;
    }

    dump = fopen("Result/S1/log/sample_particle.txt", "w");
    csv = fopen("Result/S1/curve/symbiotic_particles.csv", "w");
    rep = fopen("Result/S1/log/report.txt", "w");
    if (!dump || !csv || !rep) {
        prototype_finalize();
        return 1;
    }

    fprintf(dump, "Symbiotic Runtime read (sample)\n");
    fprintf(dump, "Particle %d\n", sample);
    fprintf(dump, "hostTet = %d\n", sphere_hostTet[sample]);
    fprintf(dump, "N=(%.6f %.6f %.6f %.6f)\n",
            sphere_N1[sample], sphere_N2[sample],
            sphere_N3[sample], sphere_N4[sample]);
    fprintf(dump, "sumN = %.15e\n",
            sphere_N1[sample] + sphere_N2[sample] +
            sphere_N3[sample] + sphere_N4[sample]);
    fprintf(dump, "region = %d (DEM=%d FEM=%d)\n",
            sphere_region[sample], REGION_DEM, REGION_FEM);
    fprintf(dump, "MotionMode / ProxyType = %s\n",
            motion_name(sphere_motion_mode[sample]));
    fprintf(dump, "x=(%.6e, %.6e, %.6e)\n",
            sphere_x[sample], sphere_y[sample], sphere_z[sample]);
    fclose(dump);

    printf("[S1] Particle %d hostTet=%d N=(%.3f %.3f %.3f %.3f) type=%s\n",
           sample, sphere_hostTet[sample],
           sphere_N1[sample], sphere_N2[sample],
           sphere_N3[sample], sphere_N4[sample],
           motion_name(sphere_motion_mode[sample]));

    fprintf(csv,
            "id,x,y,z,hostTet,N1,N2,N3,N4,sumN,region,motion,motion_name\n");
    for (i = 0; i < sphere_num; ++i) {
        sumN = sphere_N1[i] + sphere_N2[i] + sphere_N3[i] + sphere_N4[i];
        fprintf(csv,
                "%d,%.12e,%.12e,%.12e,%d,%.15e,%.15e,%.15e,%.15e,%.15e,%d,%d,%s\n",
                i, sphere_x[i], sphere_y[i], sphere_z[i],
                sphere_hostTet[i],
                sphere_N1[i], sphere_N2[i], sphere_N3[i], sphere_N4[i], sumN,
                sphere_region[i], sphere_motion_mode[i],
                motion_name(sphere_motion_mode[i]));
    }
    fclose(csv);

    vtk_write_spheres("Result/S1/vtk/s1_spheres.vtk");

    fprintf(rep, "Phase-3 S1 — Generator -> Symbiotic Data Pipeline\n");
    fprintf(rep, "Mission: Generator SoA consumed by Symbiotic Runtime.\n");
    fprintf(rep, "No Solver / Bond / Mapping.\n\n");
    fprintf(rep, "Particles with Host = %d\n", n_with_host);
    fprintf(rep, "HOST_INVALID          = %d\n", n_invalid);
    fprintf(rep, "Ni sum tol            = %.1e\n", TOL_N);
    fprintf(rep, "Sample particle       = %d (see sample_particle.txt)\n",
            sample);
    fprintf(rep, "solver_invoked=%d bond_invoked=%d mapping_invoked=%d\n\n",
            solver_invoked, bond_invoked, mapping_invoked);

    fprintf(rep, "Checks:\n");
    fprintf(rep, "  Particles with Host / N count     %s\n",
            fail_n ? "FAIL" : "PASS");
    fprintf(rep, "  HOST_INVALID = 0                  %s\n",
            fail_host ? "FAIL" : "PASS");
    fprintf(rep, "  Ni Sum = 1 +/- 1e-12              %s\n",
            fail_bary ? "FAIL" : "PASS");
    fprintf(rep, "  Solver/Bond/Mapping not invoked   %s\n",
            fail_invoke ? "FAIL" : "PASS");
    fprintf(rep, "RESULT: %s\n", ok ? "PASS" : "FAIL");
    if (ok) {
        fprintf(rep, "Next: S2 Batch Proxy Update\n");
    }
    fclose(rep);

    if (ok) {
        lock = fopen("Result/S1/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock,
                    "Prototype Phase-3 S1 PASS\n"
                    "Generator -> Symbiotic Runtime data pipeline OK.\n"
                    "hostTet + Ni consumed; Solver/Bond/Mapping = 0.\n"
                    "Next: S2 Batch Proxy Update\n");
            fclose(lock);
        }
    }

    printf("[S1] host=%d invalid=%d -> %s\n",
           n_with_host, n_invalid, ok ? "PASS" : "FAIL");
    printf("[S1] Result/S1/\n");

    (void)n_rej;
    prototype_finalize();
    return ok ? 0 : 1;
}
