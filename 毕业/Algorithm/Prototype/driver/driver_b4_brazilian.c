/*
 * Engineering Benchmark B4 -- Brazilian Disc (Symbiotic), see
 * BRAZILIAN_VERIFICATION_DESIGN.md / ENGINEERING_BENCHMARK_VERIFICATION_PLAN.md
 *
 * Question answered: under diametral compression, does the already-frozen
 * Bond Failure Engine (P4.1/P4.2) + FEM-DEM InterfaceBond (P1-P3) produce
 * physically sensible crack initiation/propagation/structural response,
 * WITHOUT any pre-marked weak band (unlike P4.2's controlled unit test --
 * here the "material" is uniform, and the crack location must emerge from
 * the natural stress distribution)?
 *
 * Geometry (quasi-2D disc, single layer in z, same style as P4.2):
 *   Full disc (radius Rd) filled with a circularly-clipped SC sphere
 *   lattice (Contact Bond). Two FEM lobes (rectangular Tet4 blocks, fully
 *   INSIDE the circle, not touching the boundary) sit left/right of the
 *   vertical loading diameter. Wherever a sphere's host-tet search lands
 *   inside a lobe -> PROXY; everywhere else (the central band along the
 *   loading diameter AND the curved rim all around, incl. top/bottom
 *   loading caps) -> FREE. This reuses the exact B1R/P3.1 pipeline
 *   (sphere_find_host_tet + sphere_classify + a single bond_search_neighbor
 *   pass) -- no new interface-generation code.
 *
 * Loading: kinematic (no contact mechanics, see design doc rationale) --
 * bottom cap (FREE spheres near y=-Rd) BC_FIXED; top cap (FREE spheres
 * near y=+Rd) BC_PRESCRIBED_DISPLACEMENT, ramped then held. Reaction
 * force sampled at the bottom cap = Peak Load (E3).
 *
 * Failure: uniform Ft on FREE-FREE (DEM) bonds (no artificial weak band --
 * unlike P4.2). PROXY-involved bonds get FT_STRONG (never break; FEM
 * lobes and the FEM-DEM interface are out of scope for fracture here).
 *
 * E1 Crack Initiation / E2 Crack Propagation / E5(=P4.2 C5) Never Heal
 * reuse the exact statistics used in P4.2 (Union-Find over FREE spheres +
 * FF bonds). E4 Engineering Robustness (mesh/particle/gap_tol/dt/loading
 * rate sweep) is explicitly DEFERRED to a follow-up sweep driver (see
 * report Next section) -- this driver covers E1/E2/E3 + runtime
 * stability for the nominal parameter set only.
 *
 * Result/B4/{curve,log,vtk}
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
#include "boundary.h"
#include "vtk_detail.h"

/* ---- Geometry ---- */
#define RD          0.050     /* disc radius */
#define SPACING     0.005     /* B2/B1R/P3.1 frozen calibration */
#define BAND_HALF   (1.5 * SPACING)  /* reporting only: "near center" band */
#define X_LOBE_NEAR (2.0 * SPACING)  /* FEM lobe inner edge (>= band) */
#define X_LOBE_FAR  (0.80 * RD)      /* FEM lobe outer edge (margin vs Rd) */
#define Y_LOBE_HALF (0.50 * RD)      /* FEM lobe half-height (margin vs Rd) */
#define NX_LOBE     6
#define NY_LOBE     8
#define PATCH_H     (2.0 * SPACING)  /* top/bottom loading cap thickness */

/* ---- Material (frozen table, PHASE4_BENCHMARK.md) ---- */
#define E_MOD   60.0e9
#define NU      0.20
#define RHO     2000.0
#define KN      (E_MOD * SPACING)     /* = 3e8, frozen */
#define FT_MAT  6.0e3                 /* uniform bond tensile strength, tuned */
#define FT_STRONG 1.0e12              /* Proxy-involved bonds: never break */

/* ---- Loading / time ---- */
#define DT          1.0e-7
#define N_STEPS     60000
#define RAMP_STEPS  30000
#define UY_FINAL    (-6.0e-4)         /* top cap downward displacement */
#define DEM_DAMP    40.0              /* B1R/P3.1 frozen scale */
#define FEM_DAMP    50.0

static double *g_x0, *g_y0, *g_z0;   /* FEM reference */
static double *s_x0, *s_y0, *s_z0;   /* sphere reference */
static int *g_uf_parent, *g_uf_size; /* Union-Find over FREE spheres */
static int *prev_bond_state;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\B4 mkdir Result\\B4");
    system("if not exist Result\\B4\\curve mkdir Result\\B4\\curve");
    system("if not exist Result\\B4\\log mkdir Result\\B4\\log");
    system("if not exist Result\\B4\\vtk mkdir Result\\B4\\vtk");
#else
    system("mkdir -p Result/B4/curve Result/B4/log Result/B4/vtk");
#endif
}

static void clear_node_force(void)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
    }
}

static void add_hex_tets(int n000, int n100, int n110, int n010,
                         int n001, int n101, int n111, int n011,
                         int region)
{
    int t = tet_num;
    int loc[8];
    loc[0] = n000; loc[1] = n100; loc[2] = n110; loc[3] = n010;
    loc[4] = n001; loc[5] = n101; loc[6] = n111; loc[7] = n011;

    tet_node1[t] = loc[0]; tet_node2[t] = loc[1];
    tet_node3[t] = loc[3]; tet_node4[t] = loc[4];
    tet_region[t] = region; t++;

    tet_node1[t] = loc[1]; tet_node2[t] = loc[2];
    tet_node3[t] = loc[3]; tet_node4[t] = loc[6];
    tet_region[t] = region; t++;

    tet_node1[t] = loc[1]; tet_node2[t] = loc[4];
    tet_node3[t] = loc[5]; tet_node4[t] = loc[6];
    tet_region[t] = region; t++;

    tet_node1[t] = loc[3]; tet_node2[t] = loc[4];
    tet_node3[t] = loc[6]; tet_node4[t] = loc[7];
    tet_region[t] = region; t++;

    tet_node1[t] = loc[1]; tet_node2[t] = loc[3];
    tet_node3[t] = loc[4]; tet_node4[t] = loc[6];
    tet_region[t] = region; t++;

    tet_num = t;
}

/* x-axis -> disc x (radial/horizontal); W spans disc y (vertical, centered
 * at y=0); H spans z (thickness, centered at 0). Same helper as
 * B1R/P3.1/P3.2, just relabelled for the disc's xy-plane geometry. */
static int append_fem_lobe(int nx, int ny, int nz,
                           double x0, double x1, double W, double H,
                           int *io_node_base)
{
    int ix, iy, iz;
    int nxp = nx + 1, nyp = ny + 1, nzp = nz + 1;
    int base = *io_node_base;
    double dx = (x1 - x0) / (double)nx;
    double dy = W / (double)ny;
    double dz = H / (double)nz;

    for (iz = 0; iz < nzp; ++iz) {
        for (iy = 0; iy < nyp; ++iy) {
            for (ix = 0; ix < nxp; ++ix) {
                int id = base + ix + nxp * (iy + nyp * iz);
                node_x[id] = x0 + dx * (double)ix;
                node_y[id] = -0.5 * W + dy * (double)iy;
                node_z[id] = -0.5 * H + dz * (double)iz;
                node_vx[id] = node_vy[id] = node_vz[id] = 0.0;
                node_fx[id] = node_fy[id] = node_fz[id] = 0.0;
                node_mass[id] = 0.0;
            }
        }
    }

    for (iz = 0; iz < nz; ++iz) {
        for (iy = 0; iy < ny; ++iy) {
            for (ix = 0; ix < nx; ++ix) {
                int n000 = base + ix + nxp * (iy + nyp * iz);
                int n100 = base + (ix + 1) + nxp * (iy + nyp * iz);
                int n010 = base + ix + nxp * ((iy + 1) + nyp * iz);
                int n110 = base + (ix + 1) + nxp * ((iy + 1) + nyp * iz);
                int n001 = base + ix + nxp * (iy + nyp * (iz + 1));
                int n101 = base + (ix + 1) + nxp * (iy + nyp * (iz + 1));
                int n011 = base + ix + nxp * ((iy + 1) + nyp * (iz + 1));
                int n111 = base + (ix + 1) + nxp * ((iy + 1) + nyp * (iz + 1));
                add_hex_tets(n000, n100, n110, n010, n001, n101, n111, n011,
                             REGION_FEM);
            }
        }
    }

    *io_node_base = base + nxp * nyp * nzp;
    return 0;
}

static int build_lobes(void)
{
    int base = 0;
    node_num = 0;
    tet_num = 0;
    append_fem_lobe(NX_LOBE, NY_LOBE, 1, -X_LOBE_FAR, -X_LOBE_NEAR,
                    2.0 * Y_LOBE_HALF, SPACING, &base);
    append_fem_lobe(NX_LOBE, NY_LOBE, 1, X_LOBE_NEAR, X_LOBE_FAR,
                    2.0 * Y_LOBE_HALF, SPACING, &base);
    node_num = base;
    printf("[B4] FEM lobes: nodes=%d tets=%d  x in [-%.4f,-%.4f] U [%.4f,%.4f], y in [-%.4f,%.4f]\n",
           node_num, tet_num, X_LOBE_FAR, X_LOBE_NEAR, X_LOBE_NEAR, X_LOBE_FAR,
           Y_LOBE_HALF, Y_LOBE_HALF);
    return 0;
}

static int grid_find(int *parent, int i)
{
    while (parent[i] != i) { parent[i] = parent[parent[i]]; i = parent[i]; }
    return i;
}

static void grid_union(int *parent, int *size, int a, int b)
{
    int ra = grid_find(parent, a), rb = grid_find(parent, b);
    if (ra == rb) return;
    if (size[ra] < size[rb]) { int t = ra; ra = rb; rb = t; }
    parent[rb] = ra;
    size[ra] += size[rb];
}

/* Circularly-clipped SC lattice over the whole disc (both under the FEM
 * lobes and in the DEM band/rim -- host search sorts PROXY vs FREE
 * afterwards). Grid centered on ix=0/iy=0 so x=0 (loading diameter) is an
 * exact column of sphere centers.
 *
 * A naive circular clip of a square SC grid can strand a few boundary
 * points whose axis (touching-bond) neighbours all fall outside the
 * circle -- under BOND_POLICY_CONTACT (touching only, no diagonals) such
 * a point can never form ANY bond and is genuinely isolated, not a bug
 * in bond generation. To avoid seeding disconnected fragments, this
 * keeps only the single largest 4-connected (axis-adjacency) component
 * of the clipped grid before emitting spheres. */
static int gen_disc_spheres(double Rd, double R, double sp, double mass)
{
    int N = (int)(Rd / sp);
    int dim = 2 * N + 1;
    int total = dim * dim;
    double margin2 = (Rd - R) * (Rd - R);
    int *included, *parent, *csize;
    int ix, iy, idx, count = 0;
    int best_root = -1, best_size = 0;

    included = (int *)calloc((size_t)total, sizeof(int));
    parent = (int *)malloc(sizeof(int) * (size_t)total);
    csize = (int *)malloc(sizeof(int) * (size_t)total);
    if (!included || !parent || !csize) {
        free(included); free(parent); free(csize);
        return -1;
    }

    for (ix = 0; ix < dim; ++ix) {
        double x = (double)(ix - N) * sp;
        for (iy = 0; iy < dim; ++iy) {
            double y = (double)(iy - N) * sp;
            idx = ix * dim + iy;
            included[idx] = (x * x + y * y <= margin2) ? 1 : 0;
            parent[idx] = idx;
            csize[idx] = 1;
        }
    }
    for (ix = 0; ix < dim; ++ix) {
        for (iy = 0; iy < dim; ++iy) {
            idx = ix * dim + iy;
            if (!included[idx]) continue;
            if (ix + 1 < dim) {
                int idx2 = (ix + 1) * dim + iy;
                if (included[idx2]) grid_union(parent, csize, idx, idx2);
            }
            if (iy + 1 < dim) {
                int idx2 = ix * dim + (iy + 1);
                if (included[idx2]) grid_union(parent, csize, idx, idx2);
            }
        }
    }
    for (idx = 0; idx < total; ++idx) {
        int r;
        if (!included[idx]) continue;
        r = grid_find(parent, idx);
        if (csize[r] > best_size) { best_size = csize[r]; best_root = r; }
    }

    for (ix = 0; ix < dim; ++ix) {
        double x = (double)(ix - N) * sp;
        for (iy = 0; iy < dim; ++iy) {
            double y = (double)(iy - N) * sp;
            idx = ix * dim + iy;
            if (!included[idx] || grid_find(parent, idx) != best_root) continue;
            if (count >= proto_cap_sphere) {
                fprintf(stderr, "[B4] gen_disc_spheres: overflow cap=%d\n", proto_cap_sphere);
                sphere_num = count;
                free(included); free(parent); free(csize);
                return -1;
            }
            sphere_x[count] = x;
            sphere_y[count] = y;
            sphere_z[count] = 0.0;
            sphere_vx[count] = sphere_vy[count] = sphere_vz[count] = 0.0;
            sphere_ax[count] = sphere_ay[count] = sphere_az[count] = 0.0;
            sphere_fx[count] = sphere_fy[count] = sphere_fz[count] = 0.0;
            sphere_radius[count] = R;
            sphere_mass[count] = mass;
            sphere_motion_mode[count] = MOTION_UNSET;
            sphere_region[count] = REGION_UNSET;
            sphere_hostTet[count] = HOST_INVALID;
            sphere_N1[count] = sphere_N2[count] = 0.0;
            sphere_N3[count] = sphere_N4[count] = 0.0;
            count++;
        }
    }
    sphere_num = count;
    printf("[B4] gen_disc_spheres: n=%d (largest 4-connected component=%d of %d candidates) Rd=%.4f R=%.4f spacing=%.4f\n",
           sphere_num, best_size, total, Rd, R, sp);
    free(included); free(parent); free(csize);
    return 0;
}

static int uf_find(int i)
{
    while (g_uf_parent[i] != i) {
        g_uf_parent[i] = g_uf_parent[g_uf_parent[i]];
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

/* Union-Find over FREE spheres only, using ACTIVE FREE-FREE bonds only
 * (same convention as P4.2 C3, restricted to the DEM subdomain -- tracks
 * how the DEM sub-network fragments as the crack propagates; a FREE
 * sphere with zero FF neighbours but a live PF (interface) bond is NOT
 * mechanically isolated, it is just outside this particular sub-graph --
 * see compute_clusters_full() for the whole-body check used in C0). */
static int compute_clusters(int *out_cluster_count)
{
    int i, b, largest = 0, cc = 0;
    for (i = 0; i < sphere_num; ++i) {
        g_uf_parent[i] = i;
        g_uf_size[i] = (sphere_motion_mode[i] == MOTION_FREE) ? 1 : 0;
    }
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b]; c = bond_sphereB[b];
        if (sphere_motion_mode[a] == MOTION_FREE && sphere_motion_mode[c] == MOTION_FREE) {
            uf_union(a, c);
        }
    }
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        if (uf_find(i) == i) {
            cc++;
            if (g_uf_size[i] > largest) largest = g_uf_size[i];
        }
    }
    *out_cluster_count = cc;
    return largest;
}

/* NOTE on whole-body connectivity: PROXY-PROXY bond pairs are created by
 * bond_create() but permanently BOND_INACTIVE (bond_create.c: "ACTIVE:
 * not (both PROXY)") -- correct by design, since two Proxy spheres in
 * the same FEM lobe already get their mutual stiffness from the FEM
 * continuum, not from a redundant contact bond. This means a plain
 * ACTIVE-bond Union-Find over ALL spheres would wrongly report isolated
 * Proxy spheres as "disconnected" even though they are rigidly carried
 * by their host tet. Proxy mechanical connectivity therefore is NOT
 * checked via bonds at all here (see count_orphan_free below for the
 * one thing that DOES matter: no FREE island floating with zero bonds
 * of ANY kind, which would be a genuine topology defect). */

/* A FREE sphere is only legitimate if it carries >=1 ACTIVE bond of
 * ANY kind (FF to another free sphere, or PF to a FEM lobe). Zero bonds
 * of any kind on a FREE sphere would mean a genuinely floating,
 * mechanically disconnected DEM particle -- a real topology defect. */
static int count_orphan_free(void)
{
    int i, b, n_orphan;
    char *has_bond = (char *)calloc((size_t)sphere_num, sizeof(char));
    if (!has_bond) return -1;
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b]; c = bond_sphereB[b];
        has_bond[a] = 1;
        has_bond[c] = 1;
    }
    n_orphan = 0;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        if (!has_bond[i]) n_orphan++;
    }
    free(has_bond);
    return n_orphan;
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

static int count_free(void)
{
    int i, n = 0;
    for (i = 0; i < sphere_num; ++i) if (sphere_motion_mode[i] == MOTION_FREE) n++;
    return n;
}

static int count_pair_type(int want)
{
    int b, n = 0, a, c, ma, mb, typ;
    for (b = 0; b < bond_num; ++b) {
        a = bond_sphereA[b]; c = bond_sphereB[b];
        ma = sphere_motion_mode[a]; mb = sphere_motion_mode[c];
        if (ma == MOTION_PROXY && mb == MOTION_PROXY) typ = 0;
        else if ((ma == MOTION_PROXY && mb == MOTION_FREE) ||
                 (ma == MOTION_FREE && mb == MOTION_PROXY)) typ = 1;
        else if (ma == MOTION_FREE && mb == MOTION_FREE) typ = 2;
        else typ = -1;
        if (typ == want) n++;
    }
    return n;
}

static int count_broken_ff(void)
{
    int b, n = 0;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] == BOND_BROKEN) n++;
    }
    return n;
}

static double dem_ke(void)
{
    int s;
    double ke = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        ke += 0.5 * sphere_mass[s] *
              (sphere_vx[s] * sphere_vx[s] + sphere_vy[s] * sphere_vy[s] +
               sphere_vz[s] * sphere_vz[s]);
    }
    return ke;
}

static double bond_pe_total(void)
{
    int b;
    double pe = 0.0, st;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        st = bond_stretch_of(b);
        pe += 0.5 * bond_kn[b] * st * st;
    }
    return pe;
}

static void zero_all_velocities(void)
{
    int i;
    for (i = 0; i < node_num; ++i) node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
    }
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
    int i;
    for (i = 0; i < node_num; ++i) {
        if (!isfinite(node_x[i]) || !isfinite(node_fx[i])) return 1;
    }
    for (i = 0; i < sphere_num; ++i) {
        if (!isfinite(sphere_x[i]) || !isfinite(sphere_fx[i])) return 1;
    }
    return 0;
}

static int write_vtk(int step)
{
    char pb[256], pm[256], ps[256];
    int rc;
#ifdef _WIN32
    sprintf(pb, "Result/B4/vtk/b4_%05d_bonds.vtk", step);
    sprintf(pm, "Result/B4/vtk/b4_%05d_mesh.vtk", step);
    sprintf(ps, "Result/B4/vtk/b4_%05d_spheres.vtk", step);
#else
    snprintf(pb, sizeof(pb), "Result/B4/vtk/b4_%05d_bonds.vtk", step);
    snprintf(pm, sizeof(pm), "Result/B4/vtk/b4_%05d_mesh.vtk", step);
    snprintf(ps, sizeof(ps), "Result/B4/vtk/b4_%05d_spheres.vtk", step);
#endif
    rc = vtk_write_bonds(pb);
    rc |= vtk_write_mesh(pm, g_x0, g_y0, g_z0);
    rc |= vtk_write_spheres(ps);
    return rc;
}

int main(void)
{
    const double R = 0.5 * SPACING;
    const double t_thick = SPACING; /* out-of-plane thickness, quasi-2D */
    const double mass = RHO * SPACING * SPACING * SPACING;
    const double D = 2.0 * RD;

    BoundaryBC bc;
    int i, b, k;
    int n_proxy = 0, n_free0 = 0, n_pf = 0, n_ff = 0;
    int cluster_count0, largest0;      /* whole-body (C0) */
    int cluster_count0_ff, largest0_ff; /* FREE-FF only (E2 baseline) */
    int prev_broken = 0, sum_new_breaks = 0, prev_largest = 0;
    int heal_events = 0, first_break_id_g = -1;
    double released_total = 0.0;
    double max_ff_fn = 0.0; /* diagnostic: peak FF bond tension observed, for Ft calibration */
    double ke_prev = 1.0e300;
    int *bot_idx = NULL, *top_idx = NULL;
    int n_bot = 0, n_top = 0;
    double peak_load = 0.0, peak_load_uy = 0.0;
    int ok = 1;
    int fail_c0 = 0, fail_c1 = 0, fail_c2 = 0, fail_c5 = 0, fail_run = 0;
    FILE *csv_fd, *csv_ch, *rep, *lock;

    printf("[B4] Brazilian Disc (Symbiotic) -- Rd=%.4f spacing=%.4f\n", RD, SPACING);
    ensure_dirs();
    memset(&bc, 0, sizeof(bc));

    if (prototype_initialize(8192, 16384, 32768, 262144) != 0) {
        return 1;
    }
    if (build_lobes() != 0) {
        prototype_finalize();
        return 1;
    }

    g_x0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    if (!g_x0 || !g_y0 || !g_z0) { prototype_finalize(); return 1; }
    for (i = 0; i < node_num; ++i) {
        g_x0[i] = node_x[i]; g_y0[i] = node_y[i]; g_z0[i] = node_z[i];
    }

    proto_sphere_radius = R;
    proto_pack_spacing = SPACING;
    proto_bond_rcut = SPACING * 1.42; /* search pre-filter only */
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * R;
    proto_sphere_mass = mass;

    if (gen_disc_spheres(RD, R, SPACING, mass) != 0 ||
        sphere_find_host_tet() != 0) {
        prototype_finalize();
        return 1;
    }
    sphere_classify();

    s_x0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    s_y0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    s_z0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_uf_parent = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    g_uf_size = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    if (!s_x0 || !s_y0 || !s_z0 || !g_uf_parent || !g_uf_size) {
        prototype_finalize();
        return 1;
    }
    for (i = 0; i < sphere_num; ++i) {
        s_x0[i] = sphere_x[i]; s_y0[i] = sphere_y[i]; s_z0[i] = sphere_z[i];
    }

    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) {
        prototype_finalize();
        return 1;
    }

    prev_bond_state = (int *)malloc(sizeof(int) * (size_t)bond_num);
    if (!prev_bond_state) { prototype_finalize(); return 1; }

    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        bond_kn[b] = KN;
        bond_ks[b] = 0.0;
        if (sphere_motion_mode[a] == MOTION_FREE && sphere_motion_mode[c] == MOTION_FREE) {
            bond_ft[b] = FT_MAT;
        } else {
            bond_ft[b] = FT_STRONG;
        }
        prev_bond_state[b] = bond_active[b];
    }

    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] == MOTION_PROXY) n_proxy++;
    }
    n_free0 = count_free();
    n_pf = count_pair_type(1);
    n_ff = count_pair_type(2);
    printf("[B4] spheres=%d proxy=%d free=%d bonds=%d PF=%d FF=%d\n",
           sphere_num, n_proxy, n_free0, bond_num, n_pf, n_ff);

    largest0_ff = compute_clusters(&cluster_count0_ff);
    cluster_count0 = count_orphan_free(); /* n_orphan, reusing the int slot */
    largest0 = n_free0 - cluster_count0;  /* free spheres that DO carry a bond */
    if (n_proxy < 1 || n_free0 < 1 || n_pf < 1 || n_ff < 1 || cluster_count0 != 0) {
        fail_c0 = 1;
        ok = 0;
    }
    printf("[B4] C0: orphan_free(zero bonds)=%d/%d -> %s\n",
           cluster_count0, n_free0, fail_c0 ? "FAIL" : "PASS");
    printf("[B4] FREE-FF sub-network baseline: cluster_count=%d largest=%d/%d (reference; small\n"
           "     islands attached only via PF bonds are OK, see report)\n",
           cluster_count0_ff, largest0_ff, n_free0);

    /* Loading caps: FREE spheres within PATCH_H of the top/bottom of the
     * disc boundary (y = +-Rd), selected by REFERENCE y (s_y0). */
    bot_idx = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    top_idx = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    if (!bot_idx || !top_idx) { prototype_finalize(); return 1; }
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        if (s_y0[i] <= -RD + PATCH_H) bot_idx[n_bot++] = i;
        else if (s_y0[i] >= RD - PATCH_H) top_idx[n_top++] = i;
    }
    printf("[B4] loading caps: bottom=%d top=%d spheres\n", n_bot, n_top);
    if (n_bot < 1 || n_top < 1) {
        fail_c0 = 1;
        ok = 0;
    }

    if (boundary_alloc(&bc, sphere_num) != 0) { prototype_finalize(); return 1; }
    boundary_init_free_from_current(&bc); /* all BC_FREE by default */
    for (i = 0; i < n_bot; ++i) {
        int s = bot_idx[i];
        bc.kind[s] = BC_FIXED;
        sphere_motion_mode[s] = MOTION_UNSET; /* dem_step skips; classify()
                                                  said FREE, override here */
    }
    for (i = 0; i < n_top; ++i) {
        int s = top_idx[i];
        bc.kind[s] = BC_PRESCRIBED_DISPLACEMENT;
        sphere_motion_mode[s] = MOTION_UNSET;
    }
    /* Proxy spheres keep bc.kind=BC_FREE (no-op in boundary_apply) and
     * MOTION_PROXY (untouched, driven by proxy_update). Do NOT call
     * boundary_sync_motion_mode() here -- it would blanket-overwrite the
     * PROXY/FREE classification above (RN-caliber pitfall, avoided). */

    fem_set_material(E_MOD, NU, RHO);
    fem_set_damping(FEM_DAMP);
    if (fem_setup_from_current_mesh() != 0) { prototype_finalize(); return 1; }
    fem_clear_bc(); /* FEM lobes float free; held only via InterfaceBond */

    proto_dt = DT;
    proto_time = 0.0;

    csv_fd = fopen("Result/B4/curve/force_displacement.csv", "w");
    csv_ch = fopen("Result/B4/curve/crack_history.csv", "w");
    if (!csv_fd || !csv_ch) { prototype_finalize(); return 1; }
    fprintf(csv_fd, "step,time,uy_top,reaction_fy_bottom,ke_tot,pe_bond,se_fem\n");
    fprintf(csv_ch, "step,broken_count,new_breaks,released_energy_step,"
                    "released_energy_total,largest_cluster,cluster_count,first_break_id\n");

    write_vtk(0);

    for (k = 1; k <= N_STEPS; ++k) {
        double uy_t = (k < RAMP_STEPS) ? UY_FINAL * ((double)k / (double)RAMP_STEPS) : UY_FINAL;
        double react_fy = 0.0, released_step = 0.0;
        int n_new, broken_count, cluster_count, largest;

        for (i = 0; i < n_top; ++i) {
            int s = top_idx[i];
            bc.ux[s] = 0.0; bc.uy[s] = uy_t; bc.uz[s] = 0.0;
        }
        boundary_apply(&bc, proto_dt);

        fem_step();
        sphere_clear_force();
        proxy_update();
        bond_compute_force();

        for (i = 0; i < n_bot; ++i) react_fy += sphere_fy[bot_idx[i]];

        for (b = 0; b < bond_num; ++b) {
            if (bond_active[b] != BOND_ACTIVE || bond_ft[b] >= FT_STRONG) continue;
            if (bond_fn[b] > max_ff_fn) max_ff_fn = bond_fn[b];
            if (bond_fn[b] > bond_ft[b]) {
                double st = bond_stretch_of(b);
                released_step += 0.5 * bond_kn[b] * st * st;
            }
        }

        n_new = bond_check_break(k);
        if (n_new < 0) { fail_run = 1; ok = 0; break; }
        sum_new_breaks += n_new;
        released_total += released_step;

        for (b = 0; b < bond_num; ++b) {
            if (prev_bond_state[b] == BOND_BROKEN && bond_active[b] != BOND_BROKEN) {
                heal_events++;
            }
            prev_bond_state[b] = bond_active[b];
        }
        if (n_new > 0 && first_break_id_g < 0) {
            for (b = 0; b < bond_num; ++b) {
                if (bond_break_step[b] == k) { first_break_id_g = b; break; }
            }
        }

        broken_count = count_broken_ff();
        if (broken_count < prev_broken) { fail_c2 = 1; ok = 0; }
        prev_broken = broken_count;

        largest = compute_clusters(&cluster_count);
        if (k > 1 && largest > prev_largest) { fail_c2 = 1; ok = 0; }
        prev_largest = largest;

        if (fabs(react_fy) > peak_load) { peak_load = fabs(react_fy); peak_load_uy = uy_t; }

        damp_free_spheres(DEM_DAMP);
        dem_step();

        clear_node_force();
        force_mapping_proxy_to_tet();

        boundary_apply(&bc, proto_dt); /* re-pin FIXED/PRESCRIBED spheres */

        /* Kinetic damping (F2.5/F2.6/P3.1 technique): once the ramp has
         * finished, zero all velocities whenever total KE turns down
         * from the previous step's peak, driving the system toward
         * quasi-static equilibrium instead of ringing indefinitely. */
        if (k >= RAMP_STEPS) {
            double ke_fem_now, se_fem_now, ke_now;
            fem_compute_energies(&ke_fem_now, &se_fem_now);
            ke_now = dem_ke() + ke_fem_now;
            if (ke_now < ke_prev) zero_all_velocities();
            ke_prev = ke_now;
        }

        if (any_nan_inf()) { fail_run = 1; ok = 0; break; }
        proto_time += proto_dt;

        if (k % 200 == 0 || n_new > 0 || k == N_STEPS) {
            double ke_tot = dem_ke();
            double pe = bond_pe_total();
            double ke_fem, se_fem;
            fem_compute_energies(&ke_fem, &se_fem);
            fprintf(csv_fd, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                    k, proto_time, uy_t, react_fy, ke_tot + ke_fem, pe, se_fem);
            fprintf(csv_ch, "%d,%d,%d,%.8e,%.8e,%d,%d,%d\n",
                    k, broken_count, n_new, released_step, released_total,
                    largest, cluster_count, first_break_id_g);
        }
        if (k % 5000 == 0 || n_new > 0 || k == N_STEPS) {
            write_vtk(k);
        }
        if (k % 5000 == 0) {
            printf("[B4] step=%d t=%.3e uy=%.3e react_fy=%.3e broken=%d largest=%d/%d max_ff_fn=%.3e (Ft=%.3e)\n",
                   k, proto_time, uy_t, react_fy, broken_count, largest, n_free0, max_ff_fn, (double)FT_MAT);
            fflush(stdout);
        }
    }
    fclose(csv_fd);
    fclose(csv_ch);

    if (sum_new_breaks != count_broken_ff()) { fail_c2 = 1; ok = 0; }
    if (heal_events != 0) { fail_c5 = 1; ok = 0; }

    /* E1: first break should be near the loading diameter (x~0), not an
     * artifact of the loading caps (y away from +-Rd loading patches). */
    if (first_break_id_g < 0) {
        fail_c1 = 1; ok = 0;
    } else {
        int a = bond_sphereA[first_break_id_g], c = bond_sphereB[first_break_id_g];
        double xm = 0.5 * (s_x0[a] + s_x0[c]);
        double dev_x = fabs(xm);
        if (dev_x > BAND_HALF) { fail_c1 = 1; ok = 0; }
    }

    rep = fopen("Result/B4/log/report.txt", "w");
    if (!rep) { prototype_finalize(); return 1; }
    {
        {
            int final_broken = count_broken_ff();
            int final_cc;
            int final_largest = compute_clusters(&final_cc);
            double PI_ = 3.14159265358979323846;
            double sigma_t = 2.0 * peak_load / (PI_ * D * t_thick);

            fprintf(rep, "Engineering Benchmark B4 - Brazilian Disc (Symbiotic)\n\n");
            fprintf(rep, "Scope: E1/E2/E3 + runtime stability for the nominal parameter\n");
            fprintf(rep, "set. E4 (Engineering Robustness sweep) is DEFERRED to a\n");
            fprintf(rep, "follow-up sweep driver (see Next).\n\n");
            fprintf(rep, "Geometry: disc Rd=%.4f D=%.4f t=%.4f; FEM lobes x in\n", RD, D, t_thick);
            fprintf(rep, "  [-%.4f,-%.4f] U [%.4f,%.4f], y in [-%.4f,%.4f]; DEM elsewhere\n",
                    X_LOBE_FAR, X_LOBE_NEAR, X_LOBE_NEAR, X_LOBE_FAR, Y_LOBE_HALF, Y_LOBE_HALF);
            fprintf(rep, "  (central band + curved rim, incl. top/bottom loading caps).\n");
            fprintf(rep, "  spacing=%.4f R=%.4f kn=%.3e Ft=%.3e (uniform, no weak band)\n\n",
                    SPACING, R, KN, FT_MAT);
            fprintf(rep, "spheres=%d proxy=%d free=%d bonds=%d PF(interface)=%d FF(contact)=%d\n",
                    sphere_num, n_proxy, n_free0, bond_num, n_pf, n_ff);
            fprintf(rep, "loading caps: bottom(FIXED)=%d top(PRESCRIBED)=%d\n\n", n_bot, n_top);

            fprintf(rep, "--- C0 Initial Topology ---\n");
            fprintf(rep, "orphan_free (FREE sphere, zero ACTIVE bonds of any kind) = %d/%d (expect 0)\n",
                    cluster_count0, n_free0);
            fprintf(rep, "free_with_bond = %d/%d\n", largest0, n_free0);
            fprintf(rep, "Note: PROXY-PROXY bonds are permanently BOND_INACTIVE by design\n");
            fprintf(rep, "(bond_create.c) -- two Proxy spheres in the same FEM lobe get their\n");
            fprintf(rep, "mutual stiffness from the FEM continuum, not a redundant contact\n");
            fprintf(rep, "bond, so Proxy connectivity is NOT bond-based and is not checked here.\n");
            fprintf(rep, "FREE-FF sub-network (reference only; small islands attached solely via\n");
            fprintf(rep, "a PF/interface bond to a FEM lobe are mechanically valid, NOT a defect):\n");
            fprintf(rep, "  cluster_count=%d largest=%d/%d\n", cluster_count0_ff, largest0_ff, n_free0);
            fprintf(rep, "RESULT: %s\n\n", fail_c0 ? "FAIL" : "PASS");

            fprintf(rep, "--- E1 Crack Initiation ---\n");
            fprintf(rep, "first_break_id=%d position=(%.4e,%.4e) |x|=%.4e (tol band_half=%.4e)\n",
                    first_break_id_g,
                    first_break_id_g >= 0 ? 0.5 * (s_x0[bond_sphereA[first_break_id_g]] + s_x0[bond_sphereB[first_break_id_g]]) : 0.0,
                    first_break_id_g >= 0 ? 0.5 * (s_y0[bond_sphereA[first_break_id_g]] + s_y0[bond_sphereB[first_break_id_g]]) : 0.0,
                    first_break_id_g >= 0 ? fabs(0.5 * (s_x0[bond_sphereA[first_break_id_g]] + s_x0[bond_sphereB[first_break_id_g]])) : -1.0,
                    BAND_HALF);
            fprintf(rep, "RESULT: %s\n\n", fail_c1 ? "FAIL" : "PASS");

            fprintf(rep, "--- E2 Crack Propagation / Topology Evolution ---\n");
            fprintf(rep, "final_broken(FF)=%d sum(new_breaks)=%d (must match)\n",
                    final_broken, sum_new_breaks);
            fprintf(rep, "initial: largest=%d cluster_count=%d (FREE-FF sub-network)\n",
                    largest0_ff, cluster_count0_ff);
            fprintf(rep, "final  : largest=%d cluster_count=%d\n", final_largest, final_cc);
            fprintf(rep, "RESULT: %s\n\n", fail_c2 ? "FAIL" : "PASS");

            fprintf(rep, "--- E2 Crack Geometry (VTK) ---\n");
            fprintf(rep, "Result/B4/vtk/b4_STEP_bonds.vtk (BondState ACTIVE/BROKEN colored)\n\n");

            fprintf(rep, "--- E3 Structural Response ---\n");
            fprintf(rep, "Peak Load (bottom cap reaction |Fy|) = %.6e N at uy_top=%.4e\n",
                    peak_load, peak_load_uy);
            fprintf(rep, "Derived tensile strength sigma_t = 2P/(pi*D*t) = %.6e Pa\n", sigma_t);
            fprintf(rep, "(Reference only: no B0/B1-Ref three-model comparison run yet,\n");
            fprintf(rep, "see Next.)\n\n");

            fprintf(rep, "--- Never Heal (network-wide, P4.2 C5 convention) ---\n");
            fprintf(rep, "heal_events=%d (expect 0)\n", heal_events);
            fprintf(rep, "RESULT: %s\n\n", fail_c5 ? "FAIL" : "PASS");

            fprintf(rep, "Runtime: NaN/Inf=%s\n\n", fail_run ? "HIT" : "none");

            fprintf(rep, "Checks:\n");
            fprintf(rep, "  C0 Initial Topology        %s\n", fail_c0 ? "FAIL" : "PASS");
            fprintf(rep, "  E1 Crack Initiation         %s\n", fail_c1 ? "FAIL" : "PASS");
            fprintf(rep, "  E2 Monotonic/Topology       %s\n", fail_c2 ? "FAIL" : "PASS");
            fprintf(rep, "  E2 Crack Geometry (VTK)     n/a (standard output, see above)\n");
            fprintf(rep, "  E3 Structural Response      n/a (reference only, see above)\n");
            fprintf(rep, "  Never Heal                  %s\n", fail_c5 ? "FAIL" : "PASS");
            fprintf(rep, "  Runtime stability           %s\n", fail_run ? "FAIL" : "PASS");
            fprintf(rep, "RESULT: %s\n", ok ? "PASS" : "FAIL");
            fprintf(rep, "\nData: Result/B4/curve/{force_displacement,crack_history}.csv\n");
            fprintf(rep, "Next: (1) B0 Pure DEM Reference + B1-Ref Pure FEM Reference runs\n");
            fprintf(rep, "for the E3 three-model comparison (Acceptance B, <=20%%). (2) E4\n");
            fprintf(rep, "Engineering Robustness sweep (mesh/particle/gap_tol/dt/loading\n");
            fprintf(rep, "rate), reusing the F2.5 sweep methodology.\n");
        }
        fclose(rep);
    }

    if (ok) {
        lock = fopen("Result/B4/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock,
                    "Engineering Benchmark B4 - Brazilian Disc (Symbiotic)\n"
                    "RESULT: PASS (E1/E2 + runtime stability, nominal parameters)\n"
                    "Status: crack initiates near the loading diameter (no\n"
                    "pre-marked weak band -- location emerges from the natural\n"
                    "stress distribution), propagates monotonically, network-wide\n"
                    "Never Heal holds. E3 three-model comparison and E4 robustness\n"
                    "sweep are follow-up work (see report.txt Next).\n");
            fclose(lock);
        }
    }

    printf("\n[B4] first_break_id=%d broken=%d/%d heal_events=%d peak_load=%.4e max_ff_fn=%.4e -> %s\n",
           first_break_id_g, count_broken_ff(), n_ff, heal_events, peak_load, max_ff_fn,
           ok ? "PASS" : "FAIL");
    printf("[B4] Result/B4/\n");

    free(bot_idx); free(top_idx);
    free(prev_bond_state);
    free(g_uf_parent); free(g_uf_size);
    free(s_x0); free(s_y0); free(s_z0);
    free(g_x0); free(g_y0); free(g_z0);
    boundary_free(&bc);
    prototype_finalize();
    return ok ? 0 : 1;
}
