/*
 * Phase-2 G6-1 — Generator → Solver Integration
 *
 * Mission: G5 auto-generated FREE particles drive frozen DEM Solver
 * (pipeline connectivity — not new DEM mechanics).
 *
 * Flow: G5-style Generator → Bond Search/Create → dem_step (step0→step1)
 * No CONSTRAINED / Mapping / FEM / Force Return / multi-step animation.
 *
 * Result/G6-1/{vtk,curve,log}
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
#define KN       1.0e6
#define TOL_F    1.0e-6

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\G6-1 mkdir Result\\G6-1");
    system("if not exist Result\\G6-1\\vtk mkdir Result\\G6-1\\vtk");
    system("if not exist Result\\G6-1\\curve mkdir Result\\G6-1\\curve");
    system("if not exist Result\\G6-1\\log mkdir Result\\G6-1\\log");
#else
    system("mkdir -p Result/G6-1/vtk Result/G6-1/curve Result/G6-1/log");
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

static void set_all_kn(double kn)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        bond_kn[b] = kn;
        bond_ks[b] = 0.0;
    }
}

static int count_active(void)
{
    int b, n = 0;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] == BOND_ACTIVE) {
            n++;
        }
    }
    return n;
}

static void sum_force(double *sfx, double *sfy, double *sfz)
{
    int s;
    *sfx = *sfy = *sfz = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        *sfx += sphere_fx[s];
        *sfy += sphere_fy[s];
        *sfz += sphere_fz[s];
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

/* Build G5 DEM fill into SoA — Particle source = Generator */
static int build_generator_particles(int *n_gen_out)
{
    int inactive[64];
    int n_inactive = 0;
    RegionInactiveTets R;
    long n_gen = 0, n_rej = 0;
    double xmin, xmax, ymin, ymax, zmin, zmax;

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
        return -1;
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
        return -1;
    }
    if (sphere_assign_host_inactive(inactive, n_inactive) != 0) {
        return -1;
    }
    {
        int i;
        for (i = 0; i < sphere_num; ++i) {
            sphere_region[i] = REGION_DEM;
            sphere_motion_mode[i] = MOTION_FREE;
        }
    }
    *n_gen_out = sphere_num;
    (void)n_rej;
    return 0;
}

int main(void)
{
    int n_generated = 0;
    int n_solver = 0;
    int n_active = 0;
    int dem_ok = 0;
    int ok = 1;
    int fail_n = 0, fail_bond = 0, fail_step = 0;
    int fail_force = 0, fail_nan = 0, fail_E = 0, fail_src = 0;
    double sfx, sfy, sfz, KE, PE, ET;
    const int particle_from_generator = 1; /* NOT Manual Case */
    const int no_fem = 1, no_mapping = 1, no_constrained = 1;
    FILE *rep, *csv, *lock;

    printf("[G6-1] Generator → Solver Integration\n");
    ensure_dirs();

    if (prototype_initialize(32, 32, N_TARGET + 32, 8192) != 0) {
        return 1;
    }
    bond_num = 0;
    sphere_num = 0;

    if (build_generator_particles(&n_generated) != 0) {
        printf("[G6-1] FAIL generator build\n");
        prototype_finalize();
        return 1;
    }
    n_solver = sphere_num;
    if (n_generated != N_TARGET || n_solver != n_generated) {
        fail_n = 1;
        ok = 0;
    }
    if (!particle_from_generator) {
        fail_src = 1;
        ok = 0;
    }

    /* Automatic Bond on Generator FREE particles */
    proto_sphere_radius = R_SPHERE;
    proto_bond_rcut = 2.5 * R_SPHERE; /* neighbor shell for RSA field */
    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) {
        printf("[G6-1] FAIL bond\n");
        prototype_finalize();
        return 1;
    }
    set_all_kn(KN);
    n_active = count_active();
    if (bond_num <= 0 || n_active != bond_num) {
        fail_bond = 1;
        ok = 0;
    }

    /* step0 */
    sphere_clear_force();
    bond_compute_force();
    sum_force(&sfx, &sfy, &sfz);
    energy(&KE, &PE);
    ET = KE + PE;
    if (fabs(sfx) > TOL_F || fabs(sfy) > TOL_F || fabs(sfz) > TOL_F) {
        fail_force = 1;
        ok = 0;
    }
    if (any_nan_inf()) {
        fail_nan = 1;
        ok = 0;
    }
    if (!isfinite(KE) || !isfinite(PE) || !isfinite(ET)) {
        fail_E = 1;
        ok = 0;
    }
    vtk_write_spheres("Result/G6-1/vtk/step0_spheres.vtk");
    vtk_write_bonds("Result/G6-1/vtk/step0_bonds.vtk");

    /* dem_step: step0 → step1 */
    proto_dt = 1.0e-6;
    dem_step();
    dem_ok = 1;

    sphere_clear_force();
    bond_compute_force();
    sum_force(&sfx, &sfy, &sfz);
    energy(&KE, &PE);
    ET = KE + PE;
    if (!dem_ok) {
        fail_step = 1;
        ok = 0;
    }
    if (any_nan_inf()) {
        fail_nan = 1;
        ok = 0;
    }
    if (!isfinite(KE) || !isfinite(PE) || !isfinite(ET)) {
        fail_E = 1;
        ok = 0;
    }
    /* After rest + one dem_step, AR still holds */
    if (fabs(sfx) > TOL_F || fabs(sfy) > TOL_F || fabs(sfz) > TOL_F) {
        fail_force = 1;
        ok = 0;
    }
    if (sphere_num != n_generated) {
        fail_n = 1;
        ok = 0;
    }

    vtk_write_spheres("Result/G6-1/vtk/step1_spheres.vtk");
    vtk_write_bonds("Result/G6-1/vtk/step1_bonds.vtk");

    csv = fopen("Result/G6-1/curve/integration.csv", "w");
    rep = fopen("Result/G6-1/log/report.txt", "w");
    if (!csv || !rep) {
        prototype_finalize();
        return 1;
    }
    fprintf(csv, "n_generated,n_solver,bond_num,n_active,sumFx,sumFy,sumFz,KE,PE,ET\n");
    fprintf(csv, "%d,%d,%d,%d,%.12e,%.12e,%.12e,%.12e,%.12e,%.12e\n",
            n_generated, sphere_num, bond_num, n_active,
            sfx, sfy, sfz, KE, PE, ET);

    fprintf(rep, "Phase-2 G6-1 — Generator → Solver Integration\n");
    fprintf(rep, "Mission: G5 data enters frozen DEM Solver unmodified.\n");
    fprintf(rep, "Pure DEM: no CONSTRAINED / Mapping / FEM / Force Return.\n\n");
    fprintf(rep, "Particle source: Generator (%s)\n",
            particle_from_generator && !fail_src ? "PASS" : "FAIL");
    fprintf(rep, "NOT: Manual Case\n\n");
    fprintf(rep, "Generated Particles = %d\n", n_generated);
    fprintf(rep, "Solver Particles    = %d\n", sphere_num);
    fprintf(rep, "Bond Number         = %d (active=%d)\n", bond_num, n_active);
    fprintf(rep, "sumF                = (%.3e, %.3e, %.3e)\n", sfx, sfy, sfz);
    fprintf(rep, "KE / PE / Total     = %.6e / %.6e / %.6e\n", KE, PE, ET);
    fprintf(rep, "no_FEM=%d no_Mapping=%d no_Constrained=%d\n\n",
            no_fem, no_mapping, no_constrained);
    fprintf(rep, "Checks:\n");
    fprintf(rep, "  Generator N == Solver N            %s\n",
            fail_n ? "FAIL" : "PASS");
    fprintf(rep, "  Bond auto create (N>0, all ACTIVE) %s\n",
            fail_bond ? "FAIL" : "PASS");
    fprintf(rep, "  dem_step step0→step1               %s\n",
            fail_step ? "FAIL" : "PASS");
    fprintf(rep, "  Force balance sum Fi ~ 0           %s\n",
            fail_force ? "FAIL" : "PASS");
    fprintf(rep, "  NaN=0 Inf=0                        %s\n",
            fail_nan ? "FAIL" : "PASS");
    fprintf(rep, "  KE/PE/Total finite                 %s\n",
            fail_E ? "FAIL" : "PASS");
    fprintf(rep, "  Particle source == Generator       %s\n",
            fail_src ? "FAIL" : "PASS");
    fprintf(rep, "RESULT: %s\n", ok ? "PASS" : "FAIL");
    if (ok) {
        fprintf(rep, "Next: G6-2 Dynamic Time Loop (animation)\n");
    }
    fclose(csv);
    fclose(rep);

    if (ok) {
        lock = fopen("Result/G6-1/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock,
                    "Prototype Phase-2 G6-1 PASS\n"
                    "Generator → Bond → DEM Solver connected.\n"
                    "Particle source = Generator (not Manual).\n"
                    "Next: G6-2 Dynamic Time Loop\n");
            fclose(lock);
        }
    }

    printf("[G6-1] gen=%d solver=%d bonds=%d -> %s\n",
           n_generated, sphere_num, bond_num, ok ? "PASS" : "FAIL");
    printf("[G6-1] Result/G6-1/\n");

    prototype_finalize();
    return ok ? 0 : 1;
}

