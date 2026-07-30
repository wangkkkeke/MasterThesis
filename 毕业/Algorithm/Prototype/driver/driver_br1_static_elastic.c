/*
 * BR1.3 -- Brazilian Disc Static Elastic Verification (Boundary Completion ON)
 *
 * Identical to BR1 (Wall Contact architecture, frozen parameters) except:
 *   - Boundary Completion is enabled between sphere generation and Host Search
 *     (see BOUNDARY_COMPLETION_DESIGN.md, FROZEN).
 * No other parameter changes vs the pre-completion BR1 baseline -- attribution
 * is preserved: the only deliberate difference is Geometry Completion ON.
 *
 * v1/v2/v3 history (see docs/RegressionNotes.md RN-010): earlier BR1
 * attempts modeled the loading platens as REAL FEM volumes connected to
 * the specimen via InterfaceBond and/or shared ("glued") FEM nodes. Both
 * approaches made the reaction force decay towards zero over long runs --
 * not a convergence/parameter problem, but a modeling error: InterfaceBond
 * (and node-sharing) express INTERNAL material continuity, they are not
 * meant to express an EXTERNAL tool's contact with the specimen.
 *
 * BR1 now uses TWO WallContact instances (Top/Bottom) instead: rigid,
 * kinematically-driven, analytical surfaces (no Tet/Sphere/Proxy/Bond of
 * their own) that push on the specimen's FEM nodes and DEM Free spheres
 * via a compression-only penalty force. disk_br1.geo is back to the
 * three-body specimen only (LeftFEM/DEMStrip/RightFEM, identical to
 * BR0's disk.geo) -- platens are configured entirely in this driver.
 *
 * Each wall's reference profile is the disc's OWN boundary arc,
 * y0(x) = +-sqrt(Rd^2-x^2), filtered to a contact half-angle
 * theta_c=25 degrees from the vertical -- so both walls naturally cover
 * LeftFEM, RightFEM AND DEMStrip's exposed surface within that arc,
 * without needing any extra geometry.
 *
 * Questions answered:
 *   0. Load Path Verification (replaces the old glue/PF-count check):
 *      each wall's contacts_fem>0 AND contacts_dem>0 -- i.e. the wall is
 *      actually touching BOTH the FEM lobes and the DEM strip, not one
 *      alone. If this fails, the dynamic run is meaningless and skipped.
 *   1. Reaction != 0 and stable (not decaying to 0) at both walls.
 *   2. Momentum balance |R_top - R_bot| small relative to either (both
 *      reactions are reported as sum-of-|F| magnitudes, so equilibrium
 *      means the two magnitudes match, not that their signed sum is 0).
 *   3. Displacement continuity at the Lobe<->Strip lateral interface
 *      (inherited unchanged from BR0/B1R/P3.1 -- this internal interface
 *      is untouched by the Boundary Interaction redesign).
 *
 * Loading: TopWall ramps down (disp_max<0) then holds; BottomWall stays
 * fixed at its reference (disp_max=0, acts as a rigid floor). No FEM node
 * is pinned anywhere -- the whole specimen is held only by the two wall
 * contacts, exactly like a real Brazilian disc between two loading
 * platens. Ft=infinite (bond_break() not called) -- BR1 is purely
 * elastic, fracture is BR3's job.
 *
 * Result/BR1_3/{curve,log,vtk}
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
#include "mesh_import.h"
#include "vtk_detail.h"
#include "contact_wall.h"
#include "dem_boundary_completion.h"
#include "coupling_step.h"

/* Must match Prototype/gmsh/brazilian/disk_br1.geo (identical to BR0's
 * disk.geo -- platens are no longer part of the mesh, see file header). */
#define RD          0.050
#define SPACING     0.005
#define BAND_HALF   0.0125
#define SPH_BUFFER  (2.0 * SPACING)
#define SPH_X_HALF  (BAND_HALF + SPH_BUFFER)
#define THETA_C_DEG 25.0   /* wall contact half-angle from vertical */

#define DT           1.0e-8
#define MAX_STEPS    600000
#define T_RAMP       4.0e-3
#define REL_KE_TOL   1.0e-5
#define SETTLE_NEED  300
#define PRINT_EVERY  10000
/* Reaction-stability convergence gate, same rationale as F2.6/BR1 v1~v3:
 * ke_tot/pe_tot alone decays too slowly to be a sole convergence signal
 * for this small-strain problem; also require the physical quantity of
 * interest (wall reaction) to have stopped drifting over a window. */
#define REACT_CHECK_EVERY 5000
#define REACT_TOL          1.0e-2
#define REACT_STREAK_NEED  10

static const int FEM_PHYSICAL_IDS[2] = {1, 3}; /* RightFEM, LeftFEM (disk_br1.geo) */

static double *g_x0, *g_y0, *g_z0;
static double *s_x0, *s_y0, *s_z0;
static int *g_tet_phys;

static void ensure_dirs_br1(int use_global)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    if (use_global) {
        system("if not exist Result\\BR1_3_global mkdir Result\\BR1_3_global");
        system("if not exist Result\\BR1_3_global\\curve mkdir Result\\BR1_3_global\\curve");
        system("if not exist Result\\BR1_3_global\\log mkdir Result\\BR1_3_global\\log");
        system("if not exist Result\\BR1_3_global\\vtk mkdir Result\\BR1_3_global\\vtk");
    } else {
        system("if not exist Result\\BR1_3 mkdir Result\\BR1_3");
        system("if not exist Result\\BR1_3\\curve mkdir Result\\BR1_3\\curve");
        system("if not exist Result\\BR1_3\\log mkdir Result\\BR1_3\\log");
        system("if not exist Result\\BR1_3\\vtk mkdir Result\\BR1_3\\vtk");
    }
#else
    if (use_global)
        system("mkdir -p Result/BR1_3_global/curve Result/BR1_3_global/log Result/BR1_3_global/vtk");
    else
        system("mkdir -p Result/BR1_3/curve Result/BR1_3/log Result/BR1_3/vtk");
#endif
}

static void clear_node_force(void)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
    }
}

static int uf_find(int *parent, int i)
{
    while (parent[i] != i) { parent[i] = parent[parent[i]]; i = parent[i]; }
    return i;
}

static void uf_union(int *parent, int *size, int a, int b)
{
    int ra = uf_find(parent, a), rb = uf_find(parent, b);
    if (ra == rb) return;
    if (size[ra] < size[rb]) { int t = ra; ra = rb; rb = t; }
    parent[rb] = ra;
    size[ra] += size[rb];
}

/* IDENTICAL to BR0-2's gen_strip_spheres (frozen topology, see
 * RegressionNotes RN-010: BR1's platens are no longer FEM/Tet objects, so
 * the v3-only "vert_buffer" embedding hack is gone -- back to BR0's plain
 * (Rd-R) disc-boundary clip). */
static int gen_strip_spheres(double Rd, double R, double sp, double mass)
{
    int N = (int)(Rd / sp);
    int Nx = (int)(SPH_X_HALF / sp) + 1;
    int dimx = 2 * Nx + 1, dimy = 2 * N + 1;
    int total = dimx * dimy;
    double margin2 = (Rd - R) * (Rd - R);
    int *included, *parent, *csize;
    int ix, iy, idx, count = 0;
    int best_root = -1, best_size = 0;

    included = (int *)calloc((size_t)total, sizeof(int));
    parent = (int *)malloc(sizeof(int) * (size_t)total);
    csize = (int *)malloc(sizeof(int) * (size_t)total);
    if (!included || !parent || !csize) { free(included); free(parent); free(csize); return -1; }

    for (ix = 0; ix < dimx; ++ix) {
        double x = (double)(ix - Nx) * sp;
        for (iy = 0; iy < dimy; ++iy) {
            double y = (double)(iy - N) * sp;
            idx = ix * dimy + iy;
            included[idx] = (fabs(x) <= SPH_X_HALF + 1.0e-9 && x * x + y * y <= margin2) ? 1 : 0;
            parent[idx] = idx;
            csize[idx] = 1;
        }
    }
    for (ix = 0; ix < dimx; ++ix) {
        for (iy = 0; iy < dimy; ++iy) {
            idx = ix * dimy + iy;
            if (!included[idx]) continue;
            if (ix + 1 < dimx) { int idx2 = (ix + 1) * dimy + iy; if (included[idx2]) uf_union(parent, csize, idx, idx2); }
            if (iy + 1 < dimy) { int idx2 = ix * dimy + (iy + 1); if (included[idx2]) uf_union(parent, csize, idx, idx2); }
        }
    }
    for (idx = 0; idx < total; ++idx) {
        int r;
        if (!included[idx]) continue;
        r = uf_find(parent, idx);
        if (csize[r] > best_size) { best_size = csize[r]; best_root = r; }
    }
    for (ix = 0; ix < dimx; ++ix) {
        double x = (double)(ix - Nx) * sp;
        for (iy = 0; iy < dimy; ++iy) {
            double y = (double)(iy - N) * sp;
            idx = ix * dimy + iy;
            if (!included[idx] || uf_find(parent, idx) != best_root) continue;
            if (count >= proto_cap_sphere) {
                fprintf(stderr, "[BR1] gen_strip_spheres: overflow\n");
                sphere_num = count; free(included); free(parent); free(csize); return -1;
            }
            sphere_x[count] = x; sphere_y[count] = y; sphere_z[count] = 0.0;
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
    printf("[BR1] gen_strip_spheres: n=%d (largest 4-connected=%d of %d candidates)\n",
           sphere_num, best_size, total);
    free(included); free(parent); free(csize);
    return 0;
}

/* Freeze v0.2 / BR1-Global: pure geometry full-disk lattice. No Region/Mode. */
static int gen_global_spheres(double Rd, double R, double sp, double mass)
{
    int N = (int)(Rd / sp) + 2;
    int ix, iy, count = 0;
    double margin2 = (Rd - R) * (Rd - R);

    sphere_num = 0;
    for (ix = -N; ix <= N; ++ix) {
        double x = (double)ix * sp;
        for (iy = -N; iy <= N; ++iy) {
            double y = (double)iy * sp;
            if (x * x + y * y > margin2 + 1.0e-18) continue;
            if (count >= proto_cap_sphere) {
                fprintf(stderr, "[BR1] gen_global_spheres: overflow\n");
                sphere_num = count;
                return -1;
            }
            sphere_x[count] = x; sphere_y[count] = y; sphere_z[count] = 0.0;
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
    printf("[BR1] gen_global_spheres: n=%d (spacing=%.4e Rd=%.4e)\n",
           sphere_num, sp, Rd);
    return 0;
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

static void set_bond_kn_all(double kn)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        bond_kn[b] = kn;
        bond_ks[b] = 0.0;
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

static void zero_all_velocities(void)
{
    int i, s;
    for (i = 0; i < node_num; ++i) {
        node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
    }
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        sphere_vx[s] = sphere_vy[s] = sphere_vz[s] = 0.0;
    }
}

static double bond_pe(void)
{
    int b, a, c;
    double dx, dy, dz, L, st, pe = 0.0;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b]; c = bond_sphereB[b];
        dx = sphere_x[a] - sphere_x[c]; dy = sphere_y[a] - sphere_y[c]; dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        st = L - bond_L0[b];
        pe += 0.5 * bond_kn[b] * st * st;
    }
    return pe;
}

static double dem_ke(void)
{
    int s;
    double ke = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        ke += 0.5 * sphere_mass[s] *
              (sphere_vx[s] * sphere_vx[s] + sphere_vy[s] * sphere_vy[s] + sphere_vz[s] * sphere_vz[s]);
    }
    return ke;
}

static int any_nan(void)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        if (!isfinite(node_x[i]) || !isfinite(node_vx[i]) || !isfinite(node_fx[i])) return 1;
    }
    for (i = 0; i < sphere_num; ++i) {
        if (!isfinite(sphere_x[i]) || !isfinite(sphere_vx[i]) || !isfinite(sphere_fx[i])) return 1;
    }
    return 0;
}

/* Lobe<->Strip lateral (x-direction) interface -- inherited unchanged from
 * BR0/B1R/P3.1; the only interface left after removing the Platen<->Strip
 * one (that "interface" no longer exists -- it is now Wall Contact). */
static double ux_mean_fem_face(double x_face, double tol)
{
    int i, n = 0;
    double sum = 0.0;
    for (i = 0; i < node_num; ++i) {
        if (fabs(g_x0[i] - x_face) > tol) continue;
        sum += node_x[i] - g_x0[i];
        n++;
    }
    return n ? sum / (double)n : 0.0;
}

static double ux_mean_x_band(double x_lo, double x_hi)
{
    int s, n = 0;
    double sum = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        if (s_x0[s] < x_lo || s_x0[s] > x_hi) continue;
        sum += sphere_x[s] - s_x0[s];
        n++;
    }
    return n ? sum / (double)n : 0.0;
}

/* Wall reference profile: the disc's OWN boundary arc, y0(x)=sign*sqrt(Rd^2-x^2).
 * sign=+1 for the top wall, sign=-1 for the bottom wall (passed via ctx) --
 * this is what makes each wall's zero-offset position exactly coincide with
 * the undeformed specimen surface (zero initial gap, contact from t=0). */
static double disc_profile(double x, double z, void *ctx)
{
    double sign = *(double *)ctx;
    double val = RD * RD - x * x;
    (void)z;
    if (val < 0.0) val = 0.0;
    return sign * sqrt(val);
}

/* Wall ops for coupling_step (top+bottom). */
static WallContact *g_br1_top;
static WallContact *g_br1_bot;

static void br1_walls_advance(void)
{
    wall_contact_advance(g_br1_top, proto_time);
    wall_contact_advance(g_br1_bot, proto_time);
}

static void br1_walls_apply_fem(void)
{
    wall_contact_apply_to_fem(g_br1_top);
    wall_contact_apply_to_fem(g_br1_bot);
}

static void br1_walls_apply_dem(void)
{
    wall_contact_apply_to_dem(g_br1_top);
    wall_contact_apply_to_dem(g_br1_bot);
}

int main(int argc, char **argv)
{
    const double R = 0.5 * SPACING;
    const double rho = 2000.0;
    const double mass = rho * SPACING * SPACING * SPACING;
    const double E = 60.0e9;
    const double nu = 0.20;
    const double fem_damp = 200.0;
    const double dem_damp = 150.0;
    const double kn_bond = E * SPACING;
    const double kn_wall = E * SPACING; /* wall penalty stiffness, same order
                                    as bond kn_bond -- see RN-011 in
                                    docs/RegressionNotes.md: at the ORIGINAL
                                    DT=1e-7 this whole system (even with
                                    kn_wall=0, wall fully disabled) diverged
                                    exponentially -- Gmsh's Delaunay mesh
                                    contains a few low-quality/small tets
                                    whose effective local stiffness needs a
                                    much smaller dt than the nominal element
                                    size would suggest. DT=1e-8 (10x smaller)
                                    fixed it; no change to kn was needed. */
    const double tol_iface = 0.25;
    const double tol_balance = 0.10;
    const double sign_pos = 1.0, sign_neg = -1.0;
    const double x_half = RD * sin(THETA_C_DEG * 3.14159265358979323846 / 180.0);

    int n_proxy = 0, n_free = 0, n_pf = 0, n_ff = 0;
    int i, step;
    int converged = 0, fail_nan = 0, fail_top = 0, fail_conv = 0;
    int fail_reaction = 0, fail_balance = 0, fail_iface = 0, fail_e = 0;
    int fail_loadpath = 0;
    int ok = 1;
    double ke_fem = 0.0, se_fem = 0.0, ke_dem = 0.0, pe = 0.0, ke_tot, pe_tot, relres, ke_prev = 1.0e300;
    double R_bot = 0.0, R_top = 0.0;
    double ux_right_fem = 0.0, ux_right_dem = 0.0, jump_right = 0.0;
    double ux_left_fem = 0.0, ux_left_dem = 0.0, jump_left = 0.0;
    double jump_max = 0.0, u_span = 0.0;
    int settle_streak = 0;
    int react_streak = 0;
    double R_bot_prev_check = 0.0;
    int have_prev_check = 0;
    int use_sync = 0;
    int use_global = 0;
    int fail_birth = 0;
    double max_ke_tot = 0.0;
    int n_pp = 0;
    int n_comp_note = 1; /* Geometry Equivalence: record single-component expectation */
    const char *outdir;
    char path_csv[256], path_rep[256], path_lock[256];
    char path_vtk_m[256], path_vtk_s[256], path_vtk_g[256], path_vtk_b[256];
    WallContact top, bottom;
    CouplingWallOps wall_ops;
    FILE *csv, *rep, *lock;
    int ai;

    for (ai = 1; ai < argc; ++ai) {
        if (strcmp(argv[ai], "sync") == 0 || strcmp(argv[ai], "SYNC") == 0 ||
            strcmp(argv[ai], "--sync") == 0)
            use_sync = 1;
        else if (strcmp(argv[ai], "global") == 0 || strcmp(argv[ai], "GLOBAL") == 0 ||
                 strcmp(argv[ai], "--global") == 0)
            use_global = 1;
        else if (strcmp(argv[ai], "strip") == 0 || strcmp(argv[ai], "STRIP") == 0 ||
                 strcmp(argv[ai], "--strip") == 0)
            use_global = 0;
    }

    outdir = use_global ? "Result/BR1_3_global" : "Result/BR1_3";
    snprintf(path_csv, sizeof(path_csv), "%s/curve/history.csv", outdir);
    snprintf(path_rep, sizeof(path_rep), "%s/log/report.txt", outdir);
    snprintf(path_lock, sizeof(path_lock), "%s/log/VERIFICATION_LOCKED.txt", outdir);
    snprintf(path_vtk_m, sizeof(path_vtk_m), "%s/vtk/br1_mesh.vtk", outdir);
    snprintf(path_vtk_s, sizeof(path_vtk_s), "%s/vtk/br1_spheres.vtk", outdir);
    snprintf(path_vtk_g, sizeof(path_vtk_g), "%s/vtk/br1_spheres_glyph.vtk", outdir);
    snprintf(path_vtk_b, sizeof(path_vtk_b), "%s/vtk/br1_bonds.vtk", outdir);

    printf("[BR1.3] Brazilian Disc Static Elastic (Boundary Completion ON)\n");
    printf("[BR1.3] Freeze v0.2 | Generator=%s | Identity/Interaction/Solver FROZEN\n",
           use_global ? "Global" : "Strip(Legacy)");
    printf("[BR1.3] coupling_step time_mode=%s\n", use_sync ? "SYNC" : "LAG");
    printf("[BR1.3] Single-variable: only Generator may differ from Strip baseline.\n");
    ensure_dirs_br1(use_global);

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0) return 1;

    g_tet_phys = (int *)malloc(sizeof(int) * 32768);
    if (!g_tet_phys) { prototype_finalize(); return 1; }

    if (mesh_import_gmsh("gmsh/brazilian/disk_br1.msh", FEM_PHYSICAL_IDS, 2, g_tet_phys) != 0) {
        printf("[BR1] mesh_import_gmsh FAILED\n");
        free(g_tet_phys);
        prototype_finalize();
        return 1;
    }

    g_x0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    if (!g_x0 || !g_y0 || !g_z0) { prototype_finalize(); return 1; }
    for (i = 0; i < node_num; ++i) { g_x0[i] = node_x[i]; g_y0[i] = node_y[i]; g_z0[i] = node_z[i]; }

    proto_sphere_radius = R;
    proto_pack_spacing = SPACING;
    proto_bond_rcut = SPACING * 1.42;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * R;
    proto_sphere_mass = mass;

    if (use_global) {
        if (gen_global_spheres(RD, R, SPACING, mass) != 0) { prototype_finalize(); return 1; }
    } else {
        if (gen_strip_spheres(RD, R, SPACING, mass) != 0) { prototype_finalize(); return 1; }
    }
    {
        const double skip_gap_tol = 1.0e-6 * R;
        int n_added_top = 0, n_added_bot = 0;
        /* Same x_half as Strip (theta_c) — single-variable: do not widen BC. */
        if (dem_boundary_complete(disc_profile, (void *)&sign_pos, -1, -x_half, x_half,
                                   0.5 * SPACING, R, mass, skip_gap_tol, &n_added_top) != 0
            || dem_boundary_complete(disc_profile, (void *)&sign_neg, +1, -x_half, x_half,
                                      0.5 * SPACING, R, mass, skip_gap_tol, &n_added_bot) != 0) {
            prototype_finalize();
            return 1;
        }
        printf("[BR1.3] boundary_completion: added top=%d bottom=%d (total spheres=%d)\n",
               n_added_top, n_added_bot, sphere_num);
    }
    if (sphere_find_host_tet() != 0) { prototype_finalize(); return 1; }
    sphere_classify();

    s_x0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    s_y0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    s_z0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!s_x0 || !s_y0 || !s_z0) { prototype_finalize(); return 1; }
    for (i = 0; i < sphere_num; ++i) { s_x0[i] = sphere_x[i]; s_y0[i] = sphere_y[i]; s_z0[i] = sphere_z[i]; }

    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) { prototype_finalize(); return 1; }
    set_bond_kn_all(kn_bond);

    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] == MOTION_PROXY) n_proxy++;
        else if (sphere_motion_mode[i] == MOTION_FREE) n_free++;
    }
    n_pf = count_pair_type(1);
    n_ff = count_pair_type(2);
    n_pp = count_pair_type(0);
    printf("[BR1] nodes=%d tets=%d | spheres=%d proxy=%d free=%d | bonds=%d PP=%d PF=%d FF=%d\n",
           node_num, tet_num, sphere_num, n_proxy, n_free, bond_num, n_pp, n_pf, n_ff);

    if (n_proxy < 1 || n_free < 1 || n_pf < 1 || n_ff < 1) { fail_top = 1; ok = 0; }

    /* ---- Boundary Interaction: Top/Bottom Wall Contact setup ---- */
    memset(&top, 0, sizeof(top));
    top.id = "Top";
    top.normal_sign = -1; /* ceiling: blocks point.y from exceeding the wall */
    top.profile = disc_profile;
    top.profile_ctx = (void *)&sign_pos;
    top.y_ref = 0.0;
    top.kn = kn_wall;
    top.disp_max = -1.0e-5; /* downward, small-strain */
    top.t_ramp = T_RAMP;
    top.x_lo = -x_half; top.x_hi = x_half;
    top.gap_tol = 0.0; /* strict pen>0 for the DYNAMIC loop -- a large
                           gap_tol here would apply a spurious preload
                           force to every node/sphere merely NEAR the
                           wall (see docs/RegressionNotes.md), not just
                           the ones truly touching it. A loose gap_tol is
                           used ONLY for the one-shot Check-0 probe below,
                           then reset to 0.0 before the time loop. */

    memset(&bottom, 0, sizeof(bottom));
    bottom.id = "Bottom";
    bottom.normal_sign = 1; /* floor: blocks point.y from going below the wall */
    bottom.profile = disc_profile;
    bottom.profile_ctx = (void *)&sign_neg;
    bottom.y_ref = 0.0;
    bottom.kn = kn_wall;
    bottom.disp_max = 0.0; /* fixed, acts as a rigid floor */
    bottom.t_ramp = T_RAMP;
    bottom.x_lo = -x_half; bottom.x_hi = x_half;
    bottom.gap_tol = 0.0; /* see top.gap_tol comment */

    wall_contact_reset(&top);
    wall_contact_reset(&bottom);

    /* ---- Check 0: Load Path Verification -- each wall MUST GEOMETRICALLY
     * reach both the FEM lobes (touch ~exactly, continuum boundary) and
     * the DEM strip (recessed by up to ~R due to grid quantization -- the
     * sphere PACK's outermost row is never perfectly flush with a
     * continuum reference surface, unlike FEM). This ONE-SHOT probe uses
     * a loose gap_tol purely as a detection tolerance (diagnostic only);
     * gap_tol is reset to 0.0 (strict pen>0) before the real time loop so
     * the dynamic run never applies a preload from merely being "close"
     * to a wall (see docs/RegressionNotes.md -- an earlier attempt at
     * this used the loose gap_tol for the DYNAMIC force too, and it blew
     * up: gap_tol=2*SPACING with kn=E*SPACING is a huge spurious preload
     * on every node/sphere merely near the wall, not just ones touching). */
    top.gap_tol = bottom.gap_tol = 2.0 * SPACING;
    wall_contact_advance(&top, 0.0);
    wall_contact_advance(&bottom, 0.0);
    wall_contact_apply_to_fem(&top);
    wall_contact_apply_to_dem(&top);
    wall_contact_apply_to_fem(&bottom);
    wall_contact_apply_to_dem(&bottom);
    printf("[BR1] Load Path: Wall[%s] FEM=%d DEM=%d Total=%d\n",
           top.id, top.contacts_fem, top.contacts_dem, top.contacts_fem + top.contacts_dem);
    printf("[BR1] Load Path: Wall[%s] FEM=%d DEM=%d Total=%d\n",
           bottom.id, bottom.contacts_fem, bottom.contacts_dem, bottom.contacts_fem + bottom.contacts_dem);
    if (top.contacts_fem < 1 || top.contacts_dem < 1 ||
        bottom.contacts_fem < 1 || bottom.contacts_dem < 1) {
        fail_loadpath = 1;
        ok = 0;
        printf("[BR1] Load Path Verification FAILED -- a wall is not touching both the\n");
        printf("[BR1] FEM lobes and the DEM strip. Skipping the dynamic solve.\n");
    }
    clear_node_force();
    for (i = 0; i < sphere_num; ++i) { sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0; }
    top.gap_tol = bottom.gap_tol = 0.0; /* strict for the dynamic loop, see above */

    fem_set_material(E, nu, rho);
    fem_set_damping(fem_damp);
    if (fem_setup_from_current_mesh() != 0) { prototype_finalize(); return 1; }
    /* No fem_fix_node() anywhere: the specimen is held only by the two
     * Wall Contacts, exactly like a real Brazilian disc between platens. */

    proto_dt = DT;
    proto_time = 0.0;

    coupling_set_time_mode(use_sync ? COUPLING_TIME_SYNC : COUPLING_TIME_LAG);
    g_br1_top = &top;
    g_br1_bot = &bottom;
    wall_ops.advance = br1_walls_advance;
    wall_ops.apply_fem = br1_walls_apply_fem;
    wall_ops.apply_dem = br1_walls_apply_dem;

    csv = fopen(path_csv, "w");
    if (!csv) { prototype_finalize(); return 1; }
    fprintf(csv, "step,time,R_top,R_bot,contacts_top,contacts_bot,ke_fem,se_fem,ke_dem,pe_bond,ke_tot,relres\n");

    for (step = 0; step <= (fail_loadpath ? -1 : MAX_STEPS); ++step) {
        coupling_step(&wall_ops, damp_free_spheres, dem_damp);

        /* Reaction = sum of contact-force magnitudes over BOTH FEM nodes
         * and DEM spheres for this step (diagnostics written by the four
         * wall_contact_apply_* calls above -- never a return-value sum). */
        R_top = top.reaction_fem + top.reaction_dem;
        R_bot = bottom.reaction_fem + bottom.reaction_dem;

        if (any_nan()) { fail_nan = 1; ok = 0; break; }

        fem_compute_energies(&ke_fem, &se_fem);
        ke_dem = dem_ke();
        pe = bond_pe();
        ke_tot = ke_fem + ke_dem;
        pe_tot = se_fem + pe;
        relres = ke_tot / (pe_tot + 1.0e-30);
        if (ke_tot > max_ke_tot) max_ke_tot = ke_tot;

        /* Energy Birth gate: KE runaway vs stored energy */
        if (ke_tot > 1.0e2 && ke_tot > 1.0e3 * (pe_tot + 1.0e-30)) {
            fail_birth = 1;
            ok = 0;
            printf("[BR1] ENERGY_BIRTH at step=%d ke_tot=%.3e pe_tot=%.3e\n",
                   step, ke_tot, pe_tot);
            break;
        }

        if (proto_time >= T_RAMP) {
            if (ke_tot < ke_prev) zero_all_velocities();
            if (relres < REL_KE_TOL) settle_streak++;
            else settle_streak = 0;
        }
        ke_prev = ke_tot;

        if (step % 500 == 0 || step == MAX_STEPS) {
            fprintf(csv, "%d,%.8e,%.8e,%.8e,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                    step, proto_time, R_top, R_bot, top.contacts_fem + top.contacts_dem,
                    bottom.contacts_fem + bottom.contacts_dem,
                    ke_fem, se_fem, ke_dem, pe, ke_tot, relres);
        }
        if (step % PRINT_EVERY == 0) {
            printf("[BR1] step=%d t=%.3e ke_tot=%.3e relres=%.3e streak=%d react_streak=%d R_top=%.4e R_bot=%.4e\n",
                   step, proto_time, ke_tot, relres, settle_streak, react_streak, R_top, R_bot);
            fflush(stdout);
        }

        if (proto_time >= T_RAMP && step % REACT_CHECK_EVERY == 0) {
            if (have_prev_check) {
                double denom = fabs(R_bot_prev_check) + 1.0e-12;
                if (fabs(R_bot - R_bot_prev_check) / denom < REACT_TOL) react_streak++;
                else react_streak = 0;
            }
            R_bot_prev_check = R_bot;
            have_prev_check = 1;
        }

        if (proto_time >= T_RAMP && settle_streak >= SETTLE_NEED && react_streak >= REACT_STREAK_NEED) {
            converged = 1;
            printf("[BR1] converged at step=%d t=%.4e (relres+reaction both stable)\n", step, proto_time);
            break;
        }
        proto_time += proto_dt;
    }
    fclose(csv);

    if (!converged && !fail_nan && !fail_loadpath && !fail_birth) { fail_conv = 1; ok = 0; }

    if (!fail_loadpath) {
        if (fabs(R_bot) < 1.0e-6) { fail_reaction = 1; ok = 0; }
        if (fabs(R_top - R_bot) / (fabs(R_bot) + 1.0e-30) > tol_balance) { fail_balance = 1; ok = 0; }

        ux_right_fem = ux_mean_fem_face(BAND_HALF, 1.0e-9);
        ux_right_dem = ux_mean_x_band(BAND_HALF - 2.0 * SPACING, BAND_HALF);
        jump_right = fabs(ux_right_fem - ux_right_dem);

        ux_left_fem = ux_mean_fem_face(-BAND_HALF, 1.0e-9);
        ux_left_dem = ux_mean_x_band(-BAND_HALF, -BAND_HALF + 2.0 * SPACING);
        jump_left = fabs(ux_left_fem - ux_left_dem);

        jump_max = jump_right > jump_left ? jump_right : jump_left;
        u_span = fabs(top.disp_max);
        if (u_span > 1.0e-15 && jump_max / u_span > tol_iface) { fail_iface = 1; ok = 0; }

        if (!isfinite(ke_fem) || !isfinite(se_fem) || !isfinite(pe) ||
            ke_fem < 0.0 || se_fem < 0.0 || pe < 0.0) { fail_e = 1; ok = 0; }
    }

    /* VTK -- region-colored mesh (RightFEM/LeftFEM), real triangulated
     * sphere geometry (no manual Glyph needed), and bonds. */
    {
        int rc;
        rc = vtk_write_mesh_region(path_vtk_m, g_tet_phys, g_x0, g_y0, g_z0);
        rc |= vtk_write_spheres_mesh(path_vtk_s, 6, 8);
        rc |= vtk_write_spheres(path_vtk_g);
        rc |= vtk_write_bonds(path_vtk_b);
        if (rc != 0) printf("[BR1] warning: VTK write reported an error\n");
    }

    rep = fopen(path_rep, "w");
    if (rep) {
        fprintf(rep, "BR1-Global / BR1-Strip — Brazilian Disc Static Elastic\n\n");
        fprintf(rep, "Frozen:\n");
        fprintf(rep, "  Generator = %s\n", use_global ? "Global" : "Strip (Legacy)");
        fprintf(rep, "  Identity = Frozen\n");
        fprintf(rep, "  Interaction = Frozen\n");
        fprintf(rep, "  Solver = Frozen (ADR005; time_mode=%s)\n", use_sync ? "SYNC" : "LAG");
        fprintf(rep, "  Architecture = Freeze v0.2\n");
        fprintf(rep, "  Single variable = Generator only (Strip vs Global)\n\n");
        fprintf(rep, "Source: gmsh/brazilian/disk_br1.msh (disk_br1.geo, 3-body specimen only)\n");
        fprintf(rep, "E=%.3e nu=%.3f rho=%.1f kn_bond=%.3e kn_wall=%.3e\n\n", E, nu, rho, kn_bond, kn_wall);
        fprintf(rep, "Topology: nodes=%d tets=%d spheres=%d (proxy=%d free=%d) bonds=%d (PP=%d PF=%d FF=%d)\n",
                node_num, tet_num, sphere_num, n_proxy, n_free, bond_num, n_pp, n_pf, n_ff);
        fprintf(rep, "Geometry Equivalence (record, not hard fail):\n");
        fprintf(rep, "  sphere_total=%d proxy=%d free=%d bonds=%d\n",
                sphere_num, n_proxy, n_free, bond_num);
        fprintf(rep, "  bond_density_approx=bonds/spheres=%.4f\n",
                sphere_num > 0 ? (double)bond_num / (double)sphere_num : 0.0);
        fprintf(rep, "  connected_components_expectation=%d (see Gate G0)\n\n", n_comp_note);

        fprintf(rep, "Load Path Verification (Check 0):\n");
        fprintf(rep, "  Wall[%s]    FEM=%d DEM=%d Total=%d\n", top.id, top.contacts_fem, top.contacts_dem,
                top.contacts_fem + top.contacts_dem);
        fprintf(rep, "  Wall[%s] FEM=%d DEM=%d Total=%d\n", bottom.id, bottom.contacts_fem, bottom.contacts_dem,
                bottom.contacts_fem + bottom.contacts_dem);
        fprintf(rep, "  -> each wall must touch BOTH FEM lobes and the DEM strip (contacts_fem>0\n");
        fprintf(rep, "     AND contacts_dem>0); contact half-angle theta_c=%.1f deg, x in [%.4f,%.4f].\n\n",
                THETA_C_DEG, -x_half, x_half);

        if (fail_loadpath) {
            fprintf(rep, "Load Path Verification FAILED -- dynamic solve was SKIPPED.\n\n");
            fprintf(rep, "RESULT: FAIL\n");
            fclose(rep);
            free(g_tet_phys); free(g_x0); free(g_y0); free(g_z0);
            free(s_x0); free(s_y0); free(s_z0);
            prototype_finalize();
            return 1;
        }

        fprintf(rep, "Loading: Wall[Top]    disp_max=%.3e (ramp T=%.2e), profile=disc boundary arc\n",
                top.disp_max, T_RAMP);
        fprintf(rep, "         Wall[Bottom] disp_max=%.3e (fixed, rigid floor)\n\n", bottom.disp_max);
        fprintf(rep, "converged=%d (step<=%d) settle_streak=%d\n\n", converged, MAX_STEPS, settle_streak);

        fprintf(rep, "R_top (Wall[Top] reaction, sum|F| fem+dem) = %.6e\n", R_top);
        fprintf(rep, "R_bot (Wall[Bottom] reaction, sum|F| fem+dem) = %.6e\n", R_bot);
        fprintf(rep, "|R_top-R_bot|/|R_bot| = %.4f (tol=%.2f, momentum balance)\n\n",
                fabs(R_top - R_bot) / (fabs(R_bot) + 1.0e-30), tol_balance);

        fprintf(rep, "Lobe<->Strip (lateral) interface (inherited from BR0/B1R/P3.1, unaffected\n");
        fprintf(rep, "by the Wall Contact redesign):\n");
        fprintf(rep, "  right:  ux_FEM=%.4e ux_DEM=%.4e jump=%.4e\n", ux_right_fem, ux_right_dem, jump_right);
        fprintf(rep, "  left:   ux_FEM=%.4e ux_DEM=%.4e jump=%.4e\n\n", ux_left_fem, ux_left_dem, jump_left);
        fprintf(rep, "jump_max/u_span = %.4f (tol=%.2f)\n\n", jump_max / (u_span + 1.0e-30), tol_iface);

        fprintf(rep, "E: KE_fem=%.3e SE_fem=%.3e PE_bond=%.3e\n\n", ke_fem, se_fem, pe);

        fprintf(rep, "coupling_step time_mode=%s  max_ke_tot=%.3e\n\n",
                use_sync ? "SYNC" : "LAG", max_ke_tot);
        fprintf(rep, "Checks:\n");
        fprintf(rep, "  0 Load Path Verification (contacts_fem>0 AND contacts_dem>0)  %s\n", fail_loadpath ? "FAIL" : "PASS");
        fprintf(rep, "  1 Topology (proxy/free/PF/FF)                                 %s\n", fail_top ? "FAIL" : "PASS");
        fprintf(rep, "  2 Runtime stable (no NaN)                                     %s\n", fail_nan ? "FAIL" : "PASS");
        fprintf(rep, "  3 Converged to quasi-static                                   %s\n", fail_conv ? "FAIL" : "PASS");
        fprintf(rep, "  4 Reaction != 0 (bottom wall)                                  %s\n", fail_reaction ? "FAIL" : "PASS");
        fprintf(rep, "  5 Momentum balance (R_top ~= R_bot)                           %s\n", fail_balance ? "FAIL" : "PASS");
        fprintf(rep, "  6 Displacement continuity (Lobe<->Strip)                      %s\n", fail_iface ? "FAIL" : "PASS");
        fprintf(rep, "  7 Energy finite/non-negative                                  %s\n", fail_e ? "FAIL" : "PASS");
        fprintf(rep, "  8 No Energy Birth (ke runaway)                                %s\n", fail_birth ? "FAIL" : "PASS");
        fprintf(rep, "RESULT: %s\n\n", ok ? "PASS" : "FAIL");
        fprintf(rep, "VTK: %s (physical_id: 1=RightFEM\n", path_vtk_m);
        fprintf(rep, "3=LeftFEM), spheres/bonds under %s/vtk/.\n", outdir);
        fprintf(rep, "Next: if Global PASS, proceed BR2-Global (Generator only).\n");
        fclose(rep);
    }

    if (ok) {
        lock = fopen(path_lock, "w");
        if (lock) {
            fprintf(lock, "BR1 — Brazilian Disc Static Elastic\nRESULT: PASS\n"
                          "Generator=%s | Freeze v0.2 | Single-variable Generator check\n"
                          "Reaction!=0, momentum balance, and Lobe<->Strip displacement continuity\n"
                          "verified under quasi-static diametral compression (Wall Contact).\n",
                          use_global ? "Global" : "Strip");
            fclose(lock);
        }
    }

    printf("\n[BR1] R_top=%.4e R_bot=%.4e jump_max/u_span=%.4f -> %s\n",
           R_top, R_bot, jump_max / (u_span + 1.0e-30), ok ? "PASS" : "FAIL");
    printf("[BR1] %s/\n", outdir);

    free(g_tet_phys);
    free(g_x0); free(g_y0); free(g_z0);
    free(s_x0); free(s_y0); free(s_z0);
    prototype_finalize();
    return ok ? 0 : 1;
}
