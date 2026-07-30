/*
 * Phase-2 G6-3 — Boundary-Controlled Dynamic DEM Verification
 *
 * Mission: under boundary drive, DEM propagates displacement & internal force
 * stably through time. NOT re-validating Bond or Packing.
 *
 * BC infra: FIXED / PRESCRIBED_DISPLACEMENT / PRESCRIBED_VELOCITY / FREE
 * This step: left FIXED, right PRESCRIBED_DISPLACEMENT (ux→0.1 mm), mid FREE.
 * Velocity BC reserved, not enabled.
 *
 * Input: Structured SC 5×5×5 (same as G6-2)
 * Result/G6-3/{vtk,curve,log}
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
#include "boundary.h"
#include "vtk_detail.h"

#define NX 5
#define NY 5
#define NZ 5
#define EXPECT_N (NX * NY * NZ)
#define N_STEPS 200
#define KN 1.0e6
#define UX_FINAL 1.0e-4 /* 0.1 mm */
#define TOL_UX 1.0e-9
#define TOL_F 1.0e-3
#define TOL_VMAX 10.0
#define TOL_DMAX 5.0e-3

static int sphere_index(int ix, int iy, int iz)
{
    return ix * (NY * NZ) + iy * NZ + iz;
}

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\G6-3 mkdir Result\\G6-3");
    system("if not exist Result\\G6-3\\vtk mkdir Result\\G6-3\\vtk");
    system("if not exist Result\\G6-3\\curve mkdir Result\\G6-3\\curve");
    system("if not exist Result\\G6-3\\log mkdir Result\\G6-3\\log");
#else
    system("mkdir -p Result/G6-3/vtk Result/G6-3/curve Result/G6-3/log");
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
        if (!isfinite(bond_fn[b])) {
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

static double max_abs_vel(void)
{
    int s;
    double v, m = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        v = sqrt(sphere_vx[s] * sphere_vx[s] +
                 sphere_vy[s] * sphere_vy[s] +
                 sphere_vz[s] * sphere_vz[s]);
        if (v > m) {
            m = v;
        }
    }
    return m;
}

static double max_abs_disp(const BoundaryBC *bc)
{
    int s;
    double dx, dy, dz, d, m = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        dx = sphere_x[s] - bc->x0[s];
        dy = sphere_y[s] - bc->y0[s];
        dz = sphere_z[s] - bc->z0[s];
        d = sqrt(dx * dx + dy * dy + dz * dz);
        if (d > m) {
            m = d;
        }
    }
    return m;
}

/* Layer ix: ΣFx (primary), mean|Fx|, max|Fx| */
static void layer_fx_stats(int ix, double *sumFx, double *meanAbs, double *maxAbs)
{
    int iy, iz, sid, n = 0;
    double s = 0.0, mabs = 0.0, mx = 0.0, a;

    for (iy = 0; iy < NY; ++iy) {
        for (iz = 0; iz < NZ; ++iz) {
            sid = sphere_index(ix, iy, iz);
            s += sphere_fx[sid];
            a = fabs(sphere_fx[sid]);
            mabs += a;
            if (a > mx) {
                mx = a;
            }
            n++;
        }
    }
    *sumFx = s;
    *meanAbs = (n > 0) ? mabs / (double)n : 0.0;
    *maxAbs = mx;
}

/* Find one x-facing bond between planes NX-2 and NX-1 near mid (iy,iz≈center) */
static int find_probe_bond(void)
{
    int mid_y = NY / 2;
    int mid_z = NZ / 2;
    int right = sphere_index(NX - 1, mid_y, mid_z);
    int left = sphere_index(NX - 2, mid_y, mid_z);
    int b, a, c;

    for (b = 0; b < bond_num; ++b) {
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if ((a == left && c == right) || (a == right && c == left)) {
            return b;
        }
    }
    /* fallback: any bond connecting the two planes */
    for (b = 0; b < bond_num; ++b) {
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if ((a / (NY * NZ) == NX - 2 && c / (NY * NZ) == NX - 1) ||
            (c / (NY * NZ) == NX - 2 && a / (NY * NZ) == NX - 1)) {
            return b;
        }
    }
    return -1;
}

static void probe_bond_state(int bid, double *L, double *dL, double *fn)
{
    int a, c;
    double dx, dy, dz;

    *L = *dL = *fn = 0.0;
    if (bid < 0 || bid >= bond_num) {
        return;
    }
    a = bond_sphereA[bid];
    c = bond_sphereB[bid];
    dx = sphere_x[a] - sphere_x[c];
    dy = sphere_y[a] - sphere_y[c];
    dz = sphere_z[a] - sphere_z[c];
    *L = sqrt(dx * dx + dy * dy + dz * dz);
    *dL = *L - bond_L0[bid];
    *fn = bond_fn[bid];
}

static double mean_right_ux(const BoundaryBC *bc)
{
    int iy, iz, sid, n = 0;
    double s = 0.0;
    for (iy = 0; iy < NY; ++iy) {
        for (iz = 0; iz < NZ; ++iz) {
            sid = sphere_index(NX - 1, iy, iz);
            s += sphere_x[sid] - bc->x0[sid];
            n++;
        }
    }
    return (n > 0) ? s / (double)n : 0.0;
}

static int write_step_vtk(int step)
{
    char path[256];
#ifdef _WIN32
    sprintf(path, "Result/G6-3/vtk/step%03d.vtk", step);
#else
    snprintf(path, sizeof(path), "Result/G6-3/vtk/step%03d.vtk", step);
#endif
    return vtk_write_spheres(path);
}

static int write_pvd(void)
{
    int k;
    FILE *fp = fopen("Result/G6-3/vtk/simulation.pvd", "w");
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

static void set_right_ux(BoundaryBC *bc, double ux)
{
    int iy, iz, sid;
    for (iy = 0; iy < NY; ++iy) {
        for (iz = 0; iz < NZ; ++iz) {
            sid = sphere_index(NX - 1, iy, iz);
            bc->ux[sid] = ux;
            bc->uy[sid] = 0.0;
            bc->uz[sid] = 0.0;
        }
    }
}

int main(void)
{
    const double xmin = 0.0, ymin = 0.0, zmin = 0.0;
    const double xmax = 0.020, ymax = 0.020, zmax = 0.020;
    const double R = 0.001;
    const double mass = 1.0;
    const int cap_bond = 8192;

    BoundaryBC bc;
    double spacing, rcut, ux_t, t = 0.0;
    double KE, PE, ET, sfx, sfy, sfz;
    double L, dL, fn, vmax = 0.0, dmax = 0.0, right_ux = 0.0;
    double sumFx[NX], meanAbs[NX], maxAbs[NX];
    double max_layer_sum_abs = 0.0;
    int k, iy, iz, sid, probe = -1, ok = 1;
    int fail_bc = 0, fail_bond = 0, fail_prop = 0;
    int fail_osc = 0, fail_E = 0, fail_mom = 0, fail_run = 0;
    int prop_seen = 0; /* Σ|Fx| grows on layers near right early */
    FILE *csv_e, *csv_b, *csv_l, *csv_p, *rep, *lock;

    printf("[G6-3] Boundary-Controlled Dynamic DEM (%d steps)\n", N_STEPS);
    ensure_dirs();
    memset(&bc, 0, sizeof(bc));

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

    if (boundary_alloc(&bc, sphere_num) != 0) {
        prototype_finalize();
        return 1;
    }
    boundary_init_free_from_current(&bc);

    /* Left FIXED, right PRESCRIBED_DISPLACEMENT, middle FREE */
    for (iy = 0; iy < NY; ++iy) {
        for (iz = 0; iz < NZ; ++iz) {
            sid = sphere_index(0, iy, iz);
            bc.kind[sid] = BC_FIXED;
            sid = sphere_index(NX - 1, iy, iz);
            bc.kind[sid] = BC_PRESCRIBED_DISPLACEMENT;
        }
    }
    boundary_sync_motion_mode(&bc);

    probe = find_probe_bond();
    if (probe < 0) {
        printf("[G6-3] FAIL: no probe bond\n");
        boundary_free(&bc);
        prototype_finalize();
        return 1;
    }

    csv_e = fopen("Result/G6-3/curve/energy.csv", "w");
    csv_b = fopen("Result/G6-3/curve/boundary.csv", "w");
    csv_l = fopen("Result/G6-3/curve/layer_force.csv", "w");
    csv_p = fopen("Result/G6-3/curve/bond_probe.csv", "w");
    if (!csv_e || !csv_b || !csv_l || !csv_p) {
        boundary_free(&bc);
        prototype_finalize();
        return 1;
    }
    fprintf(csv_e, "step,time,KE,PE,ET\n");
    fprintf(csv_b, "step,time,ux_prescribed,ux_right_mean\n");
    fprintf(csv_l, "step,time");
    for (k = 0; k < NX; ++k) {
        fprintf(csv_l, ",sumFx_L%d,meanAbsFx_L%d,maxAbsFx_L%d", k, k, k);
    }
    fprintf(csv_l, "\n");
    fprintf(csv_p, "step,time,bond_id,L,dL,Fn\n");

    /* step 0 */
    set_right_ux(&bc, 0.0);
    boundary_apply(&bc, proto_dt);
    sphere_clear_force();
    bond_compute_force();
    energy(&KE, &PE);
    ET = KE + PE;
    probe_bond_state(probe, &L, &dL, &fn);
    right_ux = mean_right_ux(&bc);
    fprintf(csv_e, "%d,%.9e,%.12e,%.12e,%.12e\n", 0, t, KE, PE, ET);
    fprintf(csv_b, "%d,%.9e,%.12e,%.12e\n", 0, t, 0.0, right_ux);
    fprintf(csv_p, "%d,%.9e,%d,%.12e,%.12e,%.12e\n", 0, t, probe, L, dL, fn);
    fprintf(csv_l, "%d,%.9e", 0, t);
    for (k = 0; k < NX; ++k) {
        layer_fx_stats(k, &sumFx[k], &meanAbs[k], &maxAbs[k]);
        fprintf(csv_l, ",%.12e,%.12e,%.12e", sumFx[k], meanAbs[k], maxAbs[k]);
    }
    fprintf(csv_l, "\n");
    if (write_step_vtk(0) != 0) {
        fail_run = 1;
        ok = 0;
    }

    for (k = 1; k <= N_STEPS; ++k) {
        ux_t = UX_FINAL * ((double)k / (double)N_STEPS);
        set_right_ux(&bc, ux_t);
        boundary_apply(&bc, proto_dt);

        sphere_clear_force();
        bond_compute_force();

        if (any_nan_inf()) {
            fail_E = 1;
            fail_run = 1;
            ok = 0;
            break;
        }

        sum_force(&sfx, &sfy, &sfz);
        energy(&KE, &PE);
        ET = KE + PE;
        probe_bond_state(probe, &L, &dL, &fn);
        right_ux = mean_right_ux(&bc);
        {
            double vmax_now = max_abs_vel();
            double dmax_now = max_abs_disp(&bc);
            if (vmax_now > vmax) {
                vmax = vmax_now;
            }
            if (dmax_now > dmax) {
                dmax = dmax_now;
            }
        }

        fprintf(csv_e, "%d,%.9e,%.12e,%.12e,%.12e\n", k, t + proto_dt, KE, PE, ET);
        fprintf(csv_b, "%d,%.9e,%.12e,%.12e\n", k, t + proto_dt, ux_t, right_ux);
        fprintf(csv_p, "%d,%.9e,%d,%.12e,%.12e,%.12e\n",
                k, t + proto_dt, probe, L, dL, fn);
        fprintf(csv_l, "%d,%.9e", k, t + proto_dt);
        for (sid = 0; sid < NX; ++sid) {
            layer_fx_stats(sid, &sumFx[sid], &meanAbs[sid], &maxAbs[sid]);
            fprintf(csv_l, ",%.12e,%.12e,%.12e",
                    sumFx[sid], meanAbs[sid], maxAbs[sid]);
            if (fabs(sumFx[sid]) > max_layer_sum_abs) {
                max_layer_sum_abs = fabs(sumFx[sid]);
            }
        }
        fprintf(csv_l, "\n");

        /* Early propagation signal: right-neighbor layers carry force */
        if (k == 1 || k == 5 || k == 20) {
            if (fabs(sumFx[NX - 2]) > 1.0e-12 || fabs(sumFx[NX - 1]) > 1.0e-12) {
                prop_seen = 1;
            }
        }

        if (fabs(sfx) > TOL_F || fabs(sfy) > TOL_F || fabs(sfz) > TOL_F) {
            fail_mom = 1;
            ok = 0;
        }
        if (!isfinite(KE) || !isfinite(PE) || !isfinite(ET)) {
            fail_E = 1;
            ok = 0;
        }
        if (vmax > TOL_VMAX || dmax > TOL_DMAX) {
            fail_osc = 1;
            ok = 0;
        }

        dem_step();
        boundary_apply(&bc, proto_dt); /* re-pin after integrate */
        t += proto_dt;

        if (any_nan_inf()) {
            fail_E = 1;
            fail_run = 1;
            ok = 0;
            break;
        }
        if (write_step_vtk(k) != 0) {
            fail_run = 1;
            ok = 0;
            break;
        }
    }

    if (k <= N_STEPS) {
        fail_run = 1;
        ok = 0;
    }

    /* Final acceptance samples */
    right_ux = mean_right_ux(&bc);
    if (fabs(right_ux - UX_FINAL) > TOL_UX) {
        fail_bc = 1;
        ok = 0;
    }
    probe_bond_state(probe, &L, &dL, &fn);
    if (!(dL > 0.0) || !(fabs(fn) > 0.0)) {
        fail_bond = 1;
        ok = 0;
    }
    if (!prop_seen || max_layer_sum_abs < 1.0e-12) {
        fail_prop = 1;
        ok = 0;
    }
    if (vmax > TOL_VMAX || dmax > TOL_DMAX) {
        fail_osc = 1;
        ok = 0;
    }
    energy(&KE, &PE);
    ET = KE + PE;
    if (!isfinite(KE) || !isfinite(PE) || !isfinite(ET) || any_nan_inf()) {
        fail_E = 1;
        ok = 0;
    }
    sum_force(&sfx, &sfy, &sfz);
    if (fabs(sfx) > TOL_F || fabs(sfy) > TOL_F || fabs(sfz) > TOL_F) {
        fail_mom = 1;
        ok = 0;
    }

    if (write_pvd() != 0) {
        fail_run = 1;
        ok = 0;
    }

    fclose(csv_e);
    fclose(csv_b);
    fclose(csv_l);
    fclose(csv_p);

    rep = fopen("Result/G6-3/log/report.txt", "w");
    if (!rep) {
        boundary_free(&bc);
        prototype_finalize();
        return 1;
    }
    fprintf(rep, "Phase-2 G6-3 — Boundary-Controlled Dynamic DEM\n");
    fprintf(rep, "Mission: displacement/force propagate under BC drive.\n");
    fprintf(rep, "BC: left FIXED | right PRESCRIBED_DISPLACEMENT | mid FREE\n");
    fprintf(rep, "Velocity BC reserved (not enabled).\n\n");
    fprintf(rep, "N=%d bonds=%d steps=%d dt=%.3e ux_final=%.3e m\n",
            sphere_num, bond_num, N_STEPS, proto_dt, UX_FINAL);
    fprintf(rep, "probe_bond=%d final dL=%.6e Fn=%.6e\n", probe, dL, fn);
    fprintf(rep, "right_ux=%.6e vmax=%.6e dmax=%.6e\n", right_ux, vmax, dmax);
    fprintf(rep, "sumF=(%.3e,%.3e,%.3e) ET=%.6e\n\n", sfx, sfy, sfz, ET);

    fprintf(rep, "Checks:\n");
    fprintf(rep, "  1 Boundary displacement imposed     %s\n",
            fail_bc ? "FAIL" : "PASS");
    fprintf(rep, "  2 First bond elongated              %s\n",
            fail_bond ? "FAIL" : "PASS");
    fprintf(rep, "  3 Force propagates layer by layer   %s\n",
            fail_prop ? "FAIL" : "PASS");
    fprintf(rep, "  4 No oscillation explosion          %s\n",
            fail_osc ? "FAIL" : "PASS");
    fprintf(rep, "  5 Energy finite                     %s\n",
            fail_E ? "FAIL" : "PASS");
    fprintf(rep, "  6 Internal force balance (AR)       %s\n",
            fail_mom ? "FAIL" : "PASS");
    fprintf(rep, "  Continuous run                      %s\n",
            fail_run ? "FAIL" : "PASS");
    fprintf(rep, "RESULT: %s\n", ok ? "PASS" : "FAIL");
    if (ok) {
        fprintf(rep, "Next: G6-4 Wave / G6-5 Bond Break (reuse BoundaryBC)\n");
    }
    fclose(rep);

    if (ok) {
        lock = fopen("Result/G6-3/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock,
                    "Prototype Phase-2 G6-3 PASS\n"
                    "Boundary-Controlled Dynamic DEM Verification.\n"
                    "FIXED + PRESCRIBED_DISPLACEMENT infra ready.\n"
                    "Next: wave / bond failure on this BC framework.\n");
            fclose(lock);
        }
    }

    printf("[G6-3] ux=%.3e dL=%.3e vmax=%.3e -> %s\n",
           right_ux, dL, vmax, ok ? "PASS" : "FAIL");
    printf("[G6-3] Result/G6-3/\n");

    boundary_free(&bc);
    prototype_finalize();
    return ok ? 0 : 1;
}
