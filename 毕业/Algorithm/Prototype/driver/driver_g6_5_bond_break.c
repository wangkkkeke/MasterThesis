/*
 * Phase-2 G6-5 — Elastic → Fracture Transition Verification
 *
 * Mission: Fn = kn*(L-L0) > Ft  =>  ACTIVE -> BROKEN (permanent).
 * Only Bond.state (+ event) changes. No shear / Mohr / contact rebuild.
 *
 * BC: left FIXED, right PRESCRIBED_DISPLACEMENT ramp (reuse BoundaryBC).
 * Result/G6-5/{vtk,curve,log}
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
#define N_STEPS 300
#define KN 1.0e6
#define FT 50.0 /* N — below G6-3 peak Fn~100 so fracture triggers */
#define UX_FINAL 1.5e-4 /* 0.15 mm to ensure break */
#define TOL_F 1.0e-3
#define TOL_VMAX 100.0
#define TOL_DMAX 1.0e-2

static int sphere_index(int ix, int iy, int iz)
{
    return ix * (NY * NZ) + iy * NZ + iz;
}

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\G6-5 mkdir Result\\G6-5");
    system("if not exist Result\\G6-5\\vtk mkdir Result\\G6-5\\vtk");
    system("if not exist Result\\G6-5\\curve mkdir Result\\G6-5\\curve");
    system("if not exist Result\\G6-5\\log mkdir Result\\G6-5\\log");
#else
    system("mkdir -p Result/G6-5/vtk Result/G6-5/curve Result/G6-5/log");
#endif
}

static void set_all_kn_ft(double kn, double ft)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        bond_kn[b] = kn;
        bond_ks[b] = 0.0;
        bond_ft[b] = ft;
    }
}

static int any_nan_inf(void)
{
    int s, b;
    for (s = 0; s < sphere_num; ++s) {
        if (!isfinite(sphere_x[s]) || !isfinite(sphere_y[s]) ||
            !isfinite(sphere_z[s]) || !isfinite(sphere_fx[s])) {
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

static int count_state(int state)
{
    int b, n = 0;
    for (b = 0; b < bond_num; ++b) {
        if ((int)bond_active[b] == state) {
            n++;
        }
    }
    return n;
}

static int first_broken_id(void)
{
    int b, best = -1, best_step = 0x7fffffff;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] == BOND_BROKEN && bond_break_step[b] >= 0) {
            if (bond_break_step[b] < best_step) {
                best_step = bond_break_step[b];
                best = b;
            }
        }
    }
    return best;
}

/* Bond mainly along +x (loading axis): |dx| >> |dy|,|dz| */
static int bond_is_x_aligned(int b)
{
    int a = bond_sphereA[b];
    int c = bond_sphereB[b];
    double dx = fabs(sphere_x[a] - sphere_x[c]);
    double dy = fabs(sphere_y[a] - sphere_y[c]);
    double dz = fabs(sphere_z[a] - sphere_z[c]);
    return (dx > dy * 5.0 && dx > dz * 5.0);
}

static int write_vtk(int step)
{
    char ps[256], pb[256];
#ifdef _WIN32
    sprintf(ps, "Result/G6-5/vtk/step%03d_spheres.vtk", step);
    sprintf(pb, "Result/G6-5/vtk/step%03d_bonds.vtk", step);
#else
    snprintf(ps, sizeof(ps), "Result/G6-5/vtk/step%03d_spheres.vtk", step);
    snprintf(pb, sizeof(pb), "Result/G6-5/vtk/step%03d_bonds.vtk", step);
#endif
    if (vtk_write_spheres(ps) != 0) {
        return -1;
    }
    return vtk_write_bonds(pb);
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
    double KE, PE, ET, vmax = 0.0;
    int k, iy, iz, sid, ok = 1;
    int fail_ft = 0, fail_state = 0, fail_fn0 = 0;
    int fail_other = 0, fail_E = 0, fail_path = 0, fail_run = 0;
    int first_id = -1, first_step = -1;
    double first_fn = 0.0;
    int n_broken = 0, n_active = 0, n_x_broken = 0;
    int n_new;
    FILE *csv_e, *csv_ev, *csv_br, *rep, *lock;

    printf("[G6-5] Elastic -> Fracture (Fn>Ft, Ft=%.1f)\n", FT);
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
    set_all_kn_ft(KN, FT);
    proto_dt = 1.0e-6;

    if (boundary_alloc(&bc, sphere_num) != 0) {
        prototype_finalize();
        return 1;
    }
    boundary_init_free_from_current(&bc);
    for (iy = 0; iy < NY; ++iy) {
        for (iz = 0; iz < NZ; ++iz) {
            sid = sphere_index(0, iy, iz);
            bc.kind[sid] = BC_FIXED;
            sid = sphere_index(NX - 1, iy, iz);
            bc.kind[sid] = BC_PRESCRIBED_DISPLACEMENT;
        }
    }
    boundary_sync_motion_mode(&bc);

    csv_e = fopen("Result/G6-5/curve/energy.csv", "w");
    csv_ev = fopen("Result/G6-5/curve/break_events.csv", "w");
    csv_br = fopen("Result/G6-5/curve/broken_list.csv", "w");
    if (!csv_e || !csv_ev || !csv_br) {
        boundary_free(&bc);
        prototype_finalize();
        return 1;
    }
    fprintf(csv_e, "step,time,KE,PE,ET,n_active,n_broken,ux\n");
    fprintf(csv_ev, "step,bond_id,Fn,Ft,break_force,L,dL\n");
    fprintf(csv_br, "bond_id,break_step,break_force,sphereA,sphereB\n");

    set_right_ux(&bc, 0.0);
    boundary_apply(&bc, proto_dt);
    sphere_clear_force();
    bond_compute_force();
    energy(&KE, &PE);
    ET = KE + PE;
    fprintf(csv_e, "%d,%.9e,%.12e,%.12e,%.12e,%d,%d,%.12e\n",
            0, t, KE, PE, ET, count_state(BOND_ACTIVE), count_state(BOND_BROKEN),
            0.0);
    write_vtk(0);

    for (k = 1; k <= N_STEPS; ++k) {
        ux_t = UX_FINAL * ((double)k / (double)N_STEPS);
        set_right_ux(&bc, ux_t);
        boundary_apply(&bc, proto_dt);

        sphere_clear_force();
        bond_compute_force();

        n_new = bond_check_break(k);
        if (n_new < 0) {
            fail_run = 1;
            ok = 0;
            break;
        }
        if (n_new > 0) {
            int b, a, c;
            double dx, dy, dz, L;
            for (b = 0; b < bond_num; ++b) {
                if (bond_break_step[b] == k) {
                    a = bond_sphereA[b];
                    c = bond_sphereB[b];
                    dx = sphere_x[a] - sphere_x[c];
                    dy = sphere_y[a] - sphere_y[c];
                    dz = sphere_z[a] - sphere_z[c];
                    L = sqrt(dx * dx + dy * dy + dz * dz);
                    fprintf(csv_ev, "%d,%d,%.12e,%.12e,%.12e,%.12e,%.12e\n",
                            k, b, bond_break_force[b], FT, bond_break_force[b],
                            L, L - bond_L0[b]);
                }
            }
            if (first_id < 0) {
                first_id = first_broken_id();
                if (first_id >= 0) {
                    first_step = bond_break_step[first_id];
                    first_fn = bond_break_force[first_id];
                }
            }
        }

        /* After break: BROKEN must have Fn==0 */
        {
            int b;
            for (b = 0; b < bond_num; ++b) {
                if (bond_active[b] == BOND_BROKEN && fabs(bond_fn[b]) > 1.0e-15) {
                    fail_fn0 = 1;
                    ok = 0;
                }
            }
        }

        energy(&KE, &PE);
        ET = KE + PE;
        if (!isfinite(ET) || any_nan_inf()) {
            fail_E = 1;
            ok = 0;
            break;
        }
        {
            int s;
            double v;
            for (s = 0; s < sphere_num; ++s) {
                v = sqrt(sphere_vx[s] * sphere_vx[s] +
                         sphere_vy[s] * sphere_vy[s] +
                         sphere_vz[s] * sphere_vz[s]);
                if (v > vmax) {
                    vmax = v;
                }
            }
            if (vmax > TOL_VMAX) {
                fail_E = 1;
                ok = 0;
            }
        }

        fprintf(csv_e, "%d,%.9e,%.12e,%.12e,%.12e,%d,%d,%.12e\n",
                k, t + proto_dt, KE, PE, ET,
                count_state(BOND_ACTIVE), count_state(BOND_BROKEN), ux_t);

        dem_step();
        boundary_apply(&bc, proto_dt);
        t += proto_dt;

        /* Recompute once to confirm BROKEN stay Fn=0 after integrate */
        if (n_new > 0 || k == N_STEPS) {
            sphere_clear_force();
            bond_compute_force();
            {
                int b;
                for (b = 0; b < bond_num; ++b) {
                    if (bond_active[b] == BOND_BROKEN && fabs(bond_fn[b]) > 1.0e-15) {
                        fail_fn0 = 1;
                        ok = 0;
                    }
                }
            }
        }

        if (k % 10 == 0 || k == N_STEPS || n_new > 0) {
            if (write_vtk(k) != 0) {
                fail_run = 1;
                ok = 0;
                break;
            }
        }
    }

    if (k <= N_STEPS) {
        fail_run = 1;
        ok = 0;
    }

    n_broken = count_state(BOND_BROKEN);
    n_active = count_state(BOND_ACTIVE);
    first_id = first_broken_id();
    if (first_id < 0 || first_fn <= FT || first_step < 1) {
        fail_ft = 1;
        ok = 0;
    } else {
        first_step = bond_break_step[first_id];
        first_fn = bond_break_force[first_id];
    }

    /* State machine: all broken stay BROKEN; none resurrect */
    {
        int b;
        for (b = 0; b < bond_num; ++b) {
            if (bond_break_step[b] >= 0 && bond_active[b] != BOND_BROKEN) {
                fail_state = 1;
                ok = 0;
            }
        }
        if (n_broken < 1) {
            fail_state = 1;
            ok = 0;
        }
    }

    /* Other bonds remain ACTIVE (some may break; need survivors) */
    if (n_active < 1) {
        fail_other = 1;
        ok = 0;
    }

    /* Crack path: majority of broken bonds are x-aligned (loading direction) */
    {
        int b;
        fprintf(csv_br, "# broken bonds (expect x-aligned near loading)\n");
        for (b = 0; b < bond_num; ++b) {
            if (bond_active[b] != BOND_BROKEN) {
                continue;
            }
            fprintf(csv_br, "%d,%d,%.12e,%d,%d\n",
                    b, bond_break_step[b], bond_break_force[b],
                    bond_sphereA[b], bond_sphereB[b]);
            if (bond_is_x_aligned(b)) {
                n_x_broken++;
            }
        }
        if (n_broken > 0 && n_x_broken * 2 < n_broken) {
            fail_path = 1;
            ok = 0;
        }
    }

    energy(&KE, &PE);
    ET = KE + PE;
    if (!isfinite(ET)) {
        fail_E = 1;
        ok = 0;
    }

    fclose(csv_e);
    fclose(csv_ev);
    fclose(csv_br);

    rep = fopen("Result/G6-5/log/report.txt", "w");
    if (!rep) {
        boundary_free(&bc);
        prototype_finalize();
        return 1;
    }
    fprintf(rep, "Phase-2 G6-5 — Elastic -> Fracture Transition\n");
    fprintf(rep, "Criterion: Fn = kn*(L-L0); if Fn > Ft (tension) => BROKEN\n");
    fprintf(rep, "No shear / Mohr / contact rebuild.\n\n");
    fprintf(rep, "N=%d bonds=%d steps=%d dt=%.3e kn=%.3e Ft=%.3e\n",
            sphere_num, bond_num, N_STEPS, proto_dt, KN, FT);
    fprintf(rep, "First broken bond : id=%d\n", first_id);
    fprintf(rep, "Step              : %d\n", first_step);
    fprintf(rep, "Fn                : %.6e N\n", first_fn);
    fprintf(rep, "Ft                : %.6e N\n", FT);
    fprintf(rep, "n_broken=%d n_active=%d n_x_aligned_broken=%d\n",
            n_broken, n_active, n_x_broken);
    fprintf(rep, "ET=%.6e vmax=%.6e\n\n", ET, vmax);

    fprintf(rep, "Checks:\n");
    fprintf(rep, "  1 First bond reaches Ft               %s\n",
            fail_ft ? "FAIL" : "PASS");
    fprintf(rep, "  2 Bond state ACTIVE->BROKEN           %s\n",
            fail_state ? "FAIL" : "PASS");
    fprintf(rep, "  3 Broken bond Fn == 0 afterwards      %s\n",
            fail_fn0 ? "FAIL" : "PASS");
    fprintf(rep, "  4 Other bonds remain ACTIVE           %s\n",
            fail_other ? "FAIL" : "PASS");
    fprintf(rep, "  5 Total energy finite                 %s\n",
            fail_E ? "FAIL" : "PASS");
    fprintf(rep, "  6 Crack path follows loading          %s\n",
            fail_path ? "FAIL" : "PASS");
    fprintf(rep, "  Continuous run                        %s\n",
            fail_run ? "FAIL" : "PASS");
    fprintf(rep, "RESULT: %s\n", ok ? "PASS" : "FAIL");
    if (ok) {
        fprintf(rep, "Next: G6-6 Fragment Motion\n");
    }
    fclose(rep);

    if (ok) {
        lock = fopen("Result/G6-5/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock,
                    "Prototype Phase-2 G6-5 PASS\n"
                    "Elastic -> Fracture: Fn=kn*(L-L0)>Ft => BROKEN.\n"
                    "Event logged (break_step/break_force). BondState in VTK.\n"
                    "Next: G6-6 Fragment Motion\n");
            fclose(lock);
        }
    }

    printf("[G6-5] first_break id=%d step=%d Fn=%.3e Ft=%.1f broken=%d -> %s\n",
           first_id, first_step, first_fn, FT, n_broken, ok ? "PASS" : "FAIL");
    printf("[G6-5] Result/G6-5/\n");

    boundary_free(&bc);
    prototype_finalize();
    return ok ? 0 : 1;
}
