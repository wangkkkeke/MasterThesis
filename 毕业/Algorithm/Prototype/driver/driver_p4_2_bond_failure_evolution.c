/*
 * Prototype V2 -- P4.2 Bond Failure Evolution (Verification, see
 * PROTOTYPE_V2_VERIFICATION_ROADMAP.md)
 *
 * NOT "Crack Evolution" / rock fracture (that is an Engineering Benchmark,
 * e.g. Brazilian/Mode I/Rock Cutter). What is actually verified here is
 * the BOND FAILURE ENGINE itself: when MANY bonds coexist, does the
 * network fail/propagate correctly (no random/duplicate/missed breaks,
 * no resurrection), independent of any particular rock/geometry.
 *
 * Minimal system (pure DEM, no FEM/Proxy/Interface):
 *   9x5x1 simple-cubic sphere lattice, nearest-neighbor Contact Bonds
 *   only (no diagonals). A pre-set WEAK BAND (the single column of
 *   x-oriented bonds crossing the mid-plane) has a low Ft; every other
 *   bond has an effectively-infinite Ft (never breaks in this loading
 *   range). Left face fixed, right face pulled by a ramped prescribed
 *   x-displacement (uniaxial tension) via BoundaryBC (G6-3 style).
 *
 * Checks (frozen in the Roadmap):
 *   C0 Initial Topology   : bond counts (total/weak/strong) as designed;
 *                           cluster_count==1, largest_cluster==sphere_num
 *   C1 First Break         : the very first bond to break must be a WEAK
 *                           (pre-marked) bond
 *   C2 Monotonic Failure   : broken_count(t) never decreases; no
 *                           duplicate break events (sum(new_breaks) ==
 *                           final broken_count)
 *   C3 Topology Evolution  : largest_cluster(t) never increases;
 *                           cluster_count(t) reported (Union-Find over
 *                           ACTIVE bonds)
 *   C4 Crack Geometry       : VTK export (bond_state colored ACTIVE/
 *                           BROKEN via existing vtk_write_bonds) is a
 *                           STANDARD output for P4.2 (unlike P4.1's
 *                           debug-only hook)
 *   C5 Never Heal (engine-wide): BROKEN->ACTIVE transitions == 0 across
 *                           the whole run (P4.1 proved this for one bond
 *                           in isolation; C5 is the network-scale
 *                           regression check)
 *
 * Result/P4/2/{curve,log,vtk}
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

#define NX 9
#define NY 5
#define NZ 1
#define N_SPHERE (NX * NY * NZ)
#define N_STEPS 3000
#define RAMP_STEPS 1200  /* hold constant for the remaining steps to settle */
#define KN       1.0e6
#define FT_WEAK  50.0
#define FT_STRONG 1.0e12 /* effectively immortal in this loading range */
#define UX_FINAL 6.0e-4
#define P_MASS   1.0e-3  /* light mass -> fast wave transit across the small
                             lattice (avoids the effective mass=1 case where
                             a full quasi-static settle needs >>N_STEPS) */
#define DEM_DAMP 63.2    /* ~critical, alpha_crit=2*sqrt(kn*m) for P_MASS */

static int g_weak_col; /* smaller ix of the weak crossing bonds */
static int *g_is_weak; /* per-bond flag, size bond_num */
static int *g_uf_parent, *g_uf_size; /* Union-Find over spheres */

static int sphere_index(int ix, int iy, int iz)
{
    return ix * (NY * NZ) + iy * NZ + iz;
}

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\P4 mkdir Result\\P4");
    system("if not exist Result\\P4\\2 mkdir Result\\P4\\2");
    system("if not exist Result\\P4\\2\\curve mkdir Result\\P4\\2\\curve");
    system("if not exist Result\\P4\\2\\log mkdir Result\\P4\\2\\log");
    system("if not exist Result\\P4\\2\\vtk mkdir Result\\P4\\2\\vtk");
#else
    system("mkdir -p Result/P4/2/curve Result/P4/2/log Result/P4/2/vtk");
#endif
}

static int uf_find(int i)
{
    while (g_uf_parent[i] != i) {
        g_uf_parent[i] = g_uf_parent[g_uf_parent[i]]; /* path halving */
        i = g_uf_parent[i];
    }
    return i;
}

static void uf_union(int a, int b)
{
    int ra = uf_find(a), rb = uf_find(b);
    if (ra == rb) return;
    if (g_uf_size[ra] < g_uf_size[rb]) { int t = ra; ra = rb; rb = t; }
    g_uf_parent[rb] = ra;
    g_uf_size[ra] += g_uf_size[rb];
}

/* Rebuild Union-Find from scratch using only ACTIVE bonds; returns
 * largest_cluster and writes cluster_count via out param. */
static int compute_clusters(int *out_cluster_count)
{
    int i, b, largest = 0, cc = 0;
    for (i = 0; i < sphere_num; ++i) {
        g_uf_parent[i] = i;
        g_uf_size[i] = 1;
    }
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] == BOND_ACTIVE) {
            uf_union(bond_sphereA[b], bond_sphereB[b]);
        }
    }
    for (i = 0; i < sphere_num; ++i) {
        if (uf_find(i) == i) {
            cc++;
            if (g_uf_size[i] > largest) largest = g_uf_size[i];
        }
    }
    *out_cluster_count = cc;
    return largest;
}

static double bond_stretch_of(int b)
{
    int a = bond_sphereA[b], c = bond_sphereB[b];
    double dx = sphere_x[a] - sphere_x[c];
    double dy = sphere_y[a] - sphere_y[c];
    double dz = sphere_z[a] - sphere_z[c];
    double L = sqrt(dx * dx + dy * dy + dz * dz);
    return L - bond_L0[b];
}

static int count_active(void)
{
    int b, n = 0;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] == BOND_ACTIVE) n++;
    }
    return n;
}

static int count_broken(void)
{
    int b, n = 0;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] == BOND_BROKEN) n++;
    }
    return n;
}

static void damp_free_spheres(double alpha)
{
    int s;
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        sphere_fx[s] -= alpha * sphere_mass[s] * sphere_vx[s];
        sphere_fy[s] -= alpha * sphere_mass[s] * sphere_vy[s];
        sphere_fz[s] -= alpha * sphere_mass[s] * sphere_vz[s];
    }
}

static int any_nan_inf(void)
{
    int s, b;
    for (s = 0; s < sphere_num; ++s) {
        if (!isfinite(sphere_x[s]) || !isfinite(sphere_fx[s])) return 1;
    }
    for (b = 0; b < bond_num; ++b) {
        if (!isfinite(bond_fn[b])) return 1;
    }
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

static int write_vtk(int step)
{
    char pb[256];
#ifdef _WIN32
    sprintf(pb, "Result/P4/2/vtk/crack_%04d_bonds.vtk", step);
#else
    snprintf(pb, sizeof(pb), "Result/P4/2/vtk/crack_%04d_bonds.vtk", step);
#endif
    return vtk_write_bonds(pb);
}

int main(void)
{
    const double xmin = 0.0, ymin = 0.0, zmin = 0.0;
    const double xmax = 0.018, ymax = 0.010, zmax = 0.002;
    const double R = 0.001;
    const double mass = P_MASS;
    const int cap_bond = 512;

    BoundaryBC bc;
    double spacing, rcut, ux_t, t = 0.0;
    int b, k, iy, iz, sid;
    int n_weak = 0, n_strong = 0;
    int cluster_count0, largest0;
    int prev_broken_count = 0, sum_new_breaks = 0;
    int prev_largest = 0;
    int heal_events = 0;
    double released_total = 0.0;
    int first_break_id_g = -1;
    int *prev_state = 0;

    int ok = 1;
    int fail_c0 = 0, fail_c1 = 0, fail_c2 = 0, fail_c3 = 0, fail_c5 = 0;
    int fail_run = 0, fail_e = 0;
    FILE *csv, *rep, *lock;

    printf("[P4.2] Bond Failure Evolution (%dx%dx%d lattice, weak band)\n", NX, NY, NZ);
    ensure_dirs();
    memset(&bc, 0, sizeof(bc));

    if (prototype_initialize(4, 1, N_SPHERE + 8, cap_bond) != 0) {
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
    rcut = spacing * 1.01; /* nearest-neighbor only, no diagonals */
    proto_bond_rcut = rcut;
    proto_sphere_radius = R;
    /* BOND_POLICY_CONTACT default: surface_gap<=gap_tol. Touching spheres
     * (dist==2R exactly) can have gap fall a hair above 0.0 due to sqrt()
     * round-off; use a small positive tolerance (same convention as
     * B1R/P3.1/P3.2) instead of a brittle exact-zero comparison. */
    proto_bond_gap_tol = 1.0e-6 * R;
    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) {
        prototype_finalize();
        return 1;
    }

    g_weak_col = NX / 2 - 1; /* connects column g_weak_col <-> g_weak_col+1 */
    g_is_weak = (int *)calloc((size_t)bond_num, sizeof(int));
    g_uf_parent = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    g_uf_size = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    prev_state = (int *)malloc(sizeof(int) * (size_t)bond_num);
    if (!g_is_weak || !g_uf_parent || !g_uf_size || !prev_state) {
        prototype_finalize();
        return 1;
    }

    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        double dx = sphere_x[a] - sphere_x[c];
        double dy = fabs(sphere_y[a] - sphere_y[c]);
        double dz = fabs(sphere_z[a] - sphere_z[c]);
        int is_x_bond = (fabs(dx) > dy * 2.0 && fabs(dx) > dz * 2.0 && fabs(dx) > 0.5 * spacing);
        double xmin_pair = (sphere_x[a] < sphere_x[c]) ? sphere_x[a] : sphere_x[c];
        double x_weak_lo = xmin + R + (double)g_weak_col * spacing - 0.25 * spacing;
        double x_weak_hi = x_weak_lo + 0.5 * spacing;

        bond_kn[b] = KN;
        bond_ks[b] = 0.0;
        if (is_x_bond && xmin_pair > x_weak_lo && xmin_pair < x_weak_hi) {
            bond_ft[b] = FT_WEAK;
            g_is_weak[b] = 1;
            n_weak++;
        } else {
            bond_ft[b] = FT_STRONG;
            n_strong++;
        }
        prev_state[b] = bond_active[b];
    }

    /* ---------------- C0: Initial Topology ---------------- */
    largest0 = compute_clusters(&cluster_count0);
    if (n_weak != NY * NZ || cluster_count0 != 1 || largest0 != sphere_num) {
        fail_c0 = 1;
        ok = 0;
    }
    printf("[P4.2] C0: bonds=%d weak=%d strong=%d cluster_count=%d largest=%d -> %s\n",
           bond_num, n_weak, n_strong, cluster_count0, largest0,
           fail_c0 ? "FAIL" : "PASS");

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
    proto_dt = 1.0e-6;

    csv = fopen("Result/P4/2/curve/crack_history.csv", "w");
    if (!csv) {
        boundary_free(&bc);
        prototype_finalize();
        return 1;
    }
    fprintf(csv, "step,broken_count,new_breaks,active_count,released_energy_step,"
                "released_energy_total,largest_cluster,cluster_count,first_break_id\n");

    set_right_ux(&bc, 0.0);
    boundary_apply(&bc, proto_dt);
    write_vtk(0);

    for (k = 1; k <= N_STEPS; ++k) {
        int n_new, cluster_count, largest, broken_count, active_count;
        double released_step = 0.0;

        ux_t = (k < RAMP_STEPS) ? UX_FINAL * ((double)k / (double)RAMP_STEPS) : UX_FINAL;
        set_right_ux(&bc, ux_t);
        boundary_apply(&bc, proto_dt);

        sphere_clear_force();
        bond_compute_force();

        /* Snapshot pre-break PE per bond about to break, for released_energy_step */
        {
            int bb;
            for (bb = 0; bb < bond_num; ++bb) {
                if (bond_active[bb] == BOND_ACTIVE && bond_fn[bb] > bond_ft[bb]) {
                    double st = bond_stretch_of(bb);
                    released_step += 0.5 * bond_kn[bb] * st * st;
                }
            }
        }

        n_new = bond_check_break(k);
        if (n_new < 0) {
            fail_run = 1; ok = 0;
            break;
        }
        sum_new_breaks += n_new;
        released_total += released_step;

        /* C5: Never Heal -- scan ALL bonds for BROKEN->ACTIVE transitions */
        for (b = 0; b < bond_num; ++b) {
            if (prev_state[b] == BOND_BROKEN && bond_active[b] != BOND_BROKEN) {
                heal_events++;
            }
            prev_state[b] = bond_active[b];
        }

        if (n_new > 0 && first_break_id_g < 0) {
            int bb;
            for (bb = 0; bb < bond_num; ++bb) {
                if (bond_break_step[bb] == k) { first_break_id_g = bb; break; }
            }
        }

        broken_count = count_broken();
        active_count = count_active();
        /* C2: monotonic, no duplicate accounting */
        if (broken_count < prev_broken_count) {
            fail_c2 = 1; ok = 0;
        }
        prev_broken_count = broken_count;

        largest = compute_clusters(&cluster_count);
        if (k > 1 && largest > prev_largest) {
            fail_c3 = 1; ok = 0;
        }
        prev_largest = largest;

        if (any_nan_inf() || !isfinite(released_step)) {
            fail_e = 1; ok = 0;
            break;
        }

        fprintf(csv, "%d,%d,%d,%d,%.8e,%.8e,%d,%d,%d\n",
                k, broken_count, n_new, active_count, released_step,
                released_total, largest, cluster_count, first_break_id_g);

        damp_free_spheres(DEM_DAMP);
        dem_step();
        boundary_apply(&bc, proto_dt);
        t += proto_dt;

        if (k % 100 == 0 || n_new > 0 || k == N_STEPS) {
            write_vtk(k);
        }
    }
    if (k <= N_STEPS && !fail_run && !fail_e) {
        fail_run = 1; ok = 0; /* loop broke early without setting a fail flag? defensive */
    }
    fclose(csv);

    /* C2 duplicate-accounting cross-check */
    if (sum_new_breaks != count_broken()) {
        fail_c2 = 1; ok = 0;
    }

    /* C1: first broken bond must be pre-marked weak */
    if (first_break_id_g < 0 || !g_is_weak[first_break_id_g]) {
        fail_c1 = 1; ok = 0;
    }

    /* C5 final tally */
    if (heal_events != 0) {
        fail_c5 = 1; ok = 0;
    }

    {
        int final_broken = count_broken();
        int final_active = count_active();
        int final_largest, final_cc;
        final_largest = compute_clusters(&final_cc);

        rep = fopen("Result/P4/2/log/report.txt", "w");
        if (!rep) {
            boundary_free(&bc);
            prototype_finalize();
            return 1;
        }
        fprintf(rep, "Prototype V2 - P4.2 Bond Failure Evolution\n\n");
        fprintf(rep, "Scope: Bond Failure Engine on a %dx%dx%d lattice (%d spheres, %d bonds).\n",
                NX, NY, NZ, sphere_num, bond_num);
        fprintf(rep, "NOT a rock-fracture Benchmark (Brazilian/Mode I/Rock Cutter are later,\n");
        fprintf(rep, "Engineering-level verification that reuses this Engine).\n\n");
        fprintf(rep, "Weak band: %d bonds Ft=%.1f; strong: %d bonds Ft=%.3e; kn=%.3e\n",
                n_weak, FT_WEAK, n_strong, FT_STRONG, KN);
        fprintf(rep, "BC: left FIXED, right PRESCRIBED_DISPLACEMENT ramp to %.3e m over %d steps\n\n",
                UX_FINAL, N_STEPS);

        fprintf(rep, "--- C0 Initial Topology ---\n");
        fprintf(rep, "bonds=%d weak=%d(expect %d) strong=%d cluster_count=%d(expect 1) largest=%d(expect %d)\n",
                bond_num, n_weak, NY * NZ, n_strong, cluster_count0, largest0, sphere_num);
        fprintf(rep, "RESULT: %s\n\n", fail_c0 ? "FAIL" : "PASS");

        fprintf(rep, "--- C1 First Break inside weak band ---\n");
        fprintf(rep, "first_break_id=%d is_weak=%s\n", first_break_id_g,
                (first_break_id_g >= 0 && g_is_weak[first_break_id_g]) ? "yes" : "NO/UNKNOWN");
        fprintf(rep, "RESULT: %s\n\n", fail_c1 ? "FAIL" : "PASS");

        fprintf(rep, "--- C2 Monotonic Failure (no duplicate/decreasing break count) ---\n");
        fprintf(rep, "final_broken=%d sum(new_breaks)=%d (must match)\n", final_broken, sum_new_breaks);
        fprintf(rep, "RESULT: %s\n\n", fail_c2 ? "FAIL" : "PASS");

        fprintf(rep, "--- C3 Topology Evolution (largest_cluster non-increasing) ---\n");
        fprintf(rep, "initial: largest=%d cluster_count=%d\n", largest0, cluster_count0);
        fprintf(rep, "final  : largest=%d cluster_count=%d active=%d\n",
                final_largest, final_cc, final_active);
        fprintf(rep, "RESULT: %s\n\n", fail_c3 ? "FAIL" : "PASS");

        fprintf(rep, "--- C4 Crack Geometry (VTK, standard output for P4.2) ---\n");
        fprintf(rep, "Result/P4/2/vtk/crack_STEP_bonds.vtk (BondState: ACTIVE/BROKEN colored)\n\n");

        fprintf(rep, "--- C5 Never Heal (network-wide) ---\n");
        fprintf(rep, "heal_events(BROKEN->ACTIVE transitions)=%d (expect 0)\n", heal_events);
        fprintf(rep, "RESULT: %s\n\n", fail_c5 ? "FAIL" : "PASS");

        fprintf(rep, "released_energy_total=%.6e J\n", released_total);
        fprintf(rep, "Runtime: NaN/Inf=%s\n\n", (fail_run || fail_e) ? "HIT" : "none");

        fprintf(rep, "Checks:\n");
        fprintf(rep, "  C0 Initial Topology       %s\n", fail_c0 ? "FAIL" : "PASS");
        fprintf(rep, "  C1 First Break (weak band) %s\n", fail_c1 ? "FAIL" : "PASS");
        fprintf(rep, "  C2 Monotonic Failure       %s\n", fail_c2 ? "FAIL" : "PASS");
        fprintf(rep, "  C3 Topology Evolution      %s\n", fail_c3 ? "FAIL" : "PASS");
        fprintf(rep, "  C4 Crack Geometry (VTK)    n/a (standard output, see above)\n");
        fprintf(rep, "  C5 Never Heal (network)    %s\n", fail_c5 ? "FAIL" : "PASS");
        fprintf(rep, "  Runtime stability          %s\n", (fail_run || fail_e) ? "FAIL" : "PASS");
        fprintf(rep, "RESULT: %s\n", ok ? "PASS" : "FAIL");
        fprintf(rep, "\nData: Result/P4/2/curve/crack_history.csv\n");
        fprintf(rep, "Next: P4.2 completes Prototype V2's own verification chain;\n");
        fprintf(rep, "subsequent work moves to Engineering Benchmarks (Brazilian/Mode I/Rock Cutter).\n");
        fclose(rep);
    }

    if (ok) {
        lock = fopen("Result/P4/2/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock,
                    "Prototype V2 - P4.2 Bond Failure Evolution\n"
                    "RESULT: PASS\n"
                    "Status: P4.2 FROZEN. Bond Failure Engine verified at network\n"
                    "scale (initial topology, first-break location, monotonic\n"
                    "failure, topology evolution, VTK crack geometry, network-wide\n"
                    "Never Heal). Prototype V2 verification chain (P1-P4) closed.\n"
                    "Next: Engineering Benchmarks (Brazilian/Mode I/Rock Cutter)\n");
            fclose(lock);
        }
    }

    printf("\n[P4.2] first_break_id=%d(weak=%s) broken=%d/%d heal_events=%d -> %s\n",
           first_break_id_g,
           (first_break_id_g >= 0 && g_is_weak[first_break_id_g]) ? "yes" : "no",
           count_broken(), bond_num, heal_events, ok ? "PASS" : "FAIL");
    printf("[P4.2] Result/P4/2/\n");

    free(g_is_weak); free(g_uf_parent); free(g_uf_size); free(prev_state);
    boundary_free(&bc);
    prototype_finalize();
    return ok ? 0 : 1;
}
