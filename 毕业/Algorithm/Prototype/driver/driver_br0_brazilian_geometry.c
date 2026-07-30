/*
 * BR0 -- Brazilian Disc Geometry Builder (PURE GEOMETRY, no solver)
 *
 * Question answered: is this model actually a Brazilian disc topology?
 * NOT "does it load correctly" (BR1), NOT "is the elastic response
 * reasonable" (BR2), NOT "does it crack correctly" (BR3). This driver
 * calls NEITHER fem_step() NOR dem_step() NOR bond_compute_force() --
 * it only builds geometry, runs host search / classify / bond topology
 * (needed for the Interface check and for VTK bond coloring), and writes
 * mesh.vtk / spheres.vtk / bonds.vtk for manual inspection in ParaView.
 *
 * Layout (per user-frozen BR0 design, see chat 2026-07-20):
 *
 *            top FEM (load region, y > +y_top)
 *       ─────────────────────────────────────
 *      /                                     \
 *     |   FEM   |  DEM   |   FEM   |  DEM strip |  ...   (schematic)
 *
 * Concretely: build a FULL circular disc as a voxelized Tet4 mesh
 * (clipped SC grid of hex->5tet bricks), THEN remove the tets whose
 * cell lies in the central vertical strip |x| <= BAND_HALF -- that
 * strip is filled with DEM spheres instead. The strip spans the WHOLE
 * disc height (from the bottom load region to the top load region, NOT
 * just the middle), so the load path is platen -> FEM/DEM -> platen,
 * never "platen -> floating DEM island". Top/bottom load regions ARE
 * FEM (no separate platen part, no contact mechanics -- kinematic BC
 * directly on those FEM nodes, deferred to BR1).
 *
 * DEM sphere generation extends slightly BEYOND the strip
 * (+-SPH_BUFFER) so that some spheres land inside the FEM cells
 * immediately adjacent to the strip (-> PROXY) while the strip interior
 * spheres remain outside any tet (-> FREE); bond_search_neighbor then
 * creates the FEM<->DEM InterfaceBond automatically at that boundary,
 * exactly like B1R/P3.1/P3.2 (no new interface-generation code).
 *
 * Result/BR0/{log,vtk}
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "vtk_detail.h"

#define RD          0.050
#define SPACING     0.005
#define BAND_HALF   (2.5 * SPACING)   /* DEM strip half-width */
#define FEM_HOLE_HALF BAND_HALF       /* FEM voxel hole half-width (aligned) */
#define SPH_BUFFER  (2.0 * SPACING)   /* extra sphere reach into FEM for Proxy embedding */
#define SPH_X_HALF  (BAND_HALF + SPH_BUFFER)
#define FEM_MARGIN  (0.5 * SPACING)   /* circle-clip margin for FEM cells */

static int *g_node_map = NULL;
static int g_dim = 0, g_offset = 0;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\BR0 mkdir Result\\BR0");
    system("if not exist Result\\BR0\\log mkdir Result\\BR0\\log");
    system("if not exist Result\\BR0\\vtk mkdir Result\\BR0\\vtk");
#else
    system("mkdir -p Result/BR0/log Result/BR0/vtk");
#endif
}

static int node_map_index(int ix, int iy, int iz)
{
    int jx = ix + g_offset, jy = iy + g_offset;
    return (jx * g_dim + jy) * 2 + iz;
}

static int get_or_create_node(int ix, int iy, int iz, double sp)
{
    int idx = node_map_index(ix, iy, iz);
    int id = g_node_map[idx];
    if (id < 0) {
        id = node_num++;
        node_x[id] = (double)ix * sp;
        node_y[id] = (double)iy * sp;
        node_z[id] = (iz == 0) ? -0.5 * sp : 0.5 * sp;
        node_vx[id] = node_vy[id] = node_vz[id] = 0.0;
        node_fx[id] = node_fy[id] = node_fz[id] = 0.0;
        node_mass[id] = 0.0;
        g_node_map[idx] = id;
    }
    return id;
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

/* Voxelized full disc, central vertical strip |x|<=FEM_HOLE_HALF removed
 * (becomes DEM). One z layer (thickness = SPACING). Cell (ix,iy) spans
 * x in [ix*sp,(ix+1)*sp], y in [iy*sp,(iy+1)*sp]; included if its center
 * is inside the circle (margin FEM_MARGIN) and outside the strip. */
static int build_disc_fem_with_hole(double Rd, double sp)
{
    int Ncell = (int)(Rd / sp) + 1;
    int ix, iy, n_fem_cell = 0, n_left = 0, n_right = 0;
    double margin2 = (Rd - FEM_MARGIN) * (Rd - FEM_MARGIN);

    g_offset = Ncell + 2;
    g_dim = 2 * g_offset + 2;
    g_node_map = (int *)malloc(sizeof(int) * (size_t)(g_dim * g_dim * 2));
    if (!g_node_map) return -1;
    memset(g_node_map, -1, sizeof(int) * (size_t)(g_dim * g_dim * 2));
    for (ix = 0; ix < g_dim * g_dim * 2; ++ix) g_node_map[ix] = -1;

    node_num = 0;
    tet_num = 0;

    for (ix = -Ncell; ix < Ncell; ++ix) {
        double xc = ((double)ix + 0.5) * sp;
        for (iy = -Ncell; iy < Ncell; ++iy) {
            double yc = ((double)iy + 0.5) * sp;
            int n000, n100, n110, n010, n001, n101, n111, n011;
            if (xc * xc + yc * yc > margin2) continue;      /* outside circle */
            if (fabs(xc) <= FEM_HOLE_HALF) continue;         /* strip hole -> DEM */

            n000 = get_or_create_node(ix,     iy,     0, sp);
            n100 = get_or_create_node(ix + 1, iy,     0, sp);
            n010 = get_or_create_node(ix,     iy + 1, 0, sp);
            n110 = get_or_create_node(ix + 1, iy + 1, 0, sp);
            n001 = get_or_create_node(ix,     iy,     1, sp);
            n101 = get_or_create_node(ix + 1, iy,     1, sp);
            n011 = get_or_create_node(ix,     iy + 1, 1, sp);
            n111 = get_or_create_node(ix + 1, iy + 1, 1, sp);
            add_hex_tets(n000, n100, n110, n010, n001, n101, n111, n011, REGION_FEM);
            n_fem_cell++;
            if (xc < 0.0) n_left++; else n_right++;
        }
    }
    printf("[BR0] FEM voxel disc: cells=%d (left=%d right=%d) nodes=%d tets=%d\n",
           n_fem_cell, n_left, n_right, node_num, tet_num);
    return 0;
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

/* Strip DEM spheres: |x| <= SPH_X_HALF (strip + a buffer reaching into
 * the FEM cells either side), circle-clipped, largest 4-connected
 * (axis-touching) component kept -- same rationale as P4.2/B4: a naive
 * circular clip can strand a few boundary points that could never form
 * a touching bond under BOND_POLICY_CONTACT. */
static int gen_strip_spheres(double Rd, double R, double sp)
{
    int N = (int)(Rd / sp);
    int Nx = (int)(SPH_X_HALF / sp) + 1;
    int dimx = 2 * Nx + 1, dimy = 2 * N + 1;
    int total = dimx * dimy;
    double margin2 = (Rd - R) * (Rd - R);
    int *included, *parent, *csize;
    int ix, iy, idx, count = 0;
    int best_root = -1, best_size = 0;
    double mass = proto_sphere_mass;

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
                fprintf(stderr, "[BR0] gen_strip_spheres: overflow\n");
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
    printf("[BR0] gen_strip_spheres: n=%d (largest 4-connected=%d of %d candidates)\n",
           sphere_num, best_size, total);
    free(included); free(parent); free(csize);
    return 0;
}

static int write_all_vtk(const char *tag)
{
    char pm[256], ps[256], pb[256];
    int rc;
#ifdef _WIN32
    sprintf(pm, "Result/BR0/vtk/br0_%s_mesh.vtk", tag);
    sprintf(ps, "Result/BR0/vtk/br0_%s_spheres.vtk", tag);
    sprintf(pb, "Result/BR0/vtk/br0_%s_bonds.vtk", tag);
#else
    snprintf(pm, sizeof(pm), "Result/BR0/vtk/br0_%s_mesh.vtk", tag);
    snprintf(ps, sizeof(ps), "Result/BR0/vtk/br0_%s_spheres.vtk", tag);
    snprintf(pb, sizeof(pb), "Result/BR0/vtk/br0_%s_bonds.vtk", tag);
#endif
    rc = vtk_write_mesh(pm, NULL, NULL, NULL);
    rc |= vtk_write_spheres(ps);
    rc |= vtk_write_bonds(pb);
    return rc;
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

int main(void)
{
    const double R = 0.5 * SPACING;
    const double rho = 2000.0;
    const double mass = rho * SPACING * SPACING * SPACING;
    int n_proxy = 0, n_free = 0, n_pf, n_ff;
    int i, b;
    int fail_topo = 0, fail_iface_span = 0, fail_orphan = 0;
    double y_pf_min = 1.0e300, y_pf_max = -1.0e300;
    double y_free_min = 1.0e300, y_free_max = -1.0e300;
    FILE *rep, *lock;

    printf("[BR0] Brazilian Disc Geometry Builder (no solver) -- Rd=%.4f spacing=%.4f\n",
           RD, SPACING);
    printf("[BR0] band_half=%.4f fem_hole_half=%.4f sph_x_half=%.4f\n",
           BAND_HALF, FEM_HOLE_HALF, SPH_X_HALF);
    ensure_dirs();

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0) return 1;

    if (build_disc_fem_with_hole(RD, SPACING) != 0) { prototype_finalize(); return 1; }

    proto_sphere_radius = R;
    proto_pack_spacing = SPACING;
    proto_bond_rcut = SPACING * 1.42;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * R;
    proto_sphere_mass = mass;

    if (gen_strip_spheres(RD, R, SPACING) != 0) { prototype_finalize(); return 1; }
    if (sphere_find_host_tet() != 0) { prototype_finalize(); return 1; }
    sphere_classify();

    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) { prototype_finalize(); return 1; }

    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] == MOTION_PROXY) n_proxy++;
        else if (sphere_motion_mode[i] == MOTION_FREE) n_free++;
    }
    n_pf = count_pair_type(1);
    n_ff = count_pair_type(2);
    printf("[BR0] spheres=%d proxy=%d free=%d bonds=%d PF(interface)=%d FF(contact)=%d\n",
           sphere_num, n_proxy, n_free, bond_num, n_pf, n_ff);

    /* Check 1: strip (FREE spheres) spans (close to) the full disc height,
     * i.e. the DEM path truly connects the top load region to the bottom
     * load region, not a floating island in the middle. */
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        if (sphere_y[i] < y_free_min) y_free_min = sphere_y[i];
        if (sphere_y[i] > y_free_max) y_free_max = sphere_y[i];
    }
    if (n_free < 1 || (y_free_max - y_free_min) < 1.7 * RD) {
        fail_topo = 1;
    }
    printf("[BR0] check1 DEM strip y-span = [%.4f,%.4f] (span=%.4f, disc D=%.4f) -> %s\n",
           y_free_min, y_free_max, y_free_max - y_free_min, 2.0 * RD,
           fail_topo ? "FAIL" : "PASS");

    /* Check 2: Interface (PF bonds) also spans close to the full height,
     * i.e. FEM<->DEM coupling is not clustered at one spot only. */
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        double ym;
        if (!((sphere_motion_mode[a] == MOTION_PROXY && sphere_motion_mode[c] == MOTION_FREE) ||
              (sphere_motion_mode[c] == MOTION_PROXY && sphere_motion_mode[a] == MOTION_FREE))) continue;
        ym = 0.5 * (sphere_y[a] + sphere_y[c]);
        if (ym < y_pf_min) y_pf_min = ym;
        if (ym > y_pf_max) y_pf_max = ym;
    }
    if (n_pf < 1 || (y_pf_max - y_pf_min) < 1.5 * RD) {
        fail_iface_span = 1;
    }
    printf("[BR0] check2 Interface(PF) y-span = [%.4f,%.4f] (span=%.4f) -> %s\n",
           y_pf_min, y_pf_max, y_pf_max - y_pf_min, fail_iface_span ? "FAIL" : "PASS");

    /* Check 3: no FREE sphere with zero bonds of any kind (floating). */
    {
        char *has_bond = (char *)calloc((size_t)sphere_num, sizeof(char));
        int n_orphan = 0;
        for (b = 0; b < bond_num; ++b) {
            has_bond[bond_sphereA[b]] = 1;
            has_bond[bond_sphereB[b]] = 1;
        }
        for (i = 0; i < sphere_num; ++i) {
            if (sphere_motion_mode[i] == MOTION_FREE && !has_bond[i]) n_orphan++;
        }
        free(has_bond);
        fail_orphan = (n_orphan > 0);
        printf("[BR0] check3 orphan FREE spheres = %d -> %s\n", n_orphan, fail_orphan ? "FAIL" : "PASS");
    }

    write_all_vtk("geometry");

    rep = fopen("Result/BR0/log/report.txt", "w");
    if (rep) {
        fprintf(rep, "BR0 - Brazilian Disc Geometry Builder (no solver)\n\n");
        fprintf(rep, "Rd=%.4f spacing=%.4f band_half=%.4f fem_hole_half=%.4f sph_x_half=%.4f\n\n",
                RD, SPACING, BAND_HALF, FEM_HOLE_HALF, SPH_X_HALF);
        fprintf(rep, "FEM: nodes=%d tets=%d (voxelized disc minus central strip)\n", node_num, tet_num);
        fprintf(rep, "DEM: spheres=%d proxy=%d free=%d\n", sphere_num, n_proxy, n_free);
        fprintf(rep, "Bonds: total=%d PF(interface)=%d FF(contact)=%d\n\n", bond_num, n_pf, n_ff);
        fprintf(rep, "Check1 DEM strip spans full height: y=[%.4f,%.4f] span=%.4f vs D=%.4f -> %s\n",
                y_free_min, y_free_max, y_free_max - y_free_min, 2.0 * RD, fail_topo ? "FAIL" : "PASS");
        fprintf(rep, "Check2 Interface spans full height: y=[%.4f,%.4f] span=%.4f -> %s\n",
                y_pf_min, y_pf_max, y_pf_max - y_pf_min, fail_iface_span ? "FAIL" : "PASS");
        fprintf(rep, "Check3 no orphan FREE spheres -> %s\n\n", fail_orphan ? "FAIL" : "PASS");
        fprintf(rep, "RESULT: %s\n\n", (fail_topo || fail_iface_span || fail_orphan) ? "FAIL" : "PASS");
        fprintf(rep, "Manual inspection: open Result/BR0/vtk/br0_geometry_{mesh,spheres,bonds}.vtk\n");
        fprintf(rep, "in ParaView. Verify visually: (1) FEM forms left+right pieces of the disc,\n");
        fprintf(rep, "(2) DEM strip cuts all the way through from top to bottom, (3) top/bottom of\n");
        fprintf(rep, "the disc are FEM (future load regions, BR1), (4) BondState colors show PF\n");
        fprintf(rep, "bonds along both strip/FEM boundaries over the FULL height, not clustered.\n\n");
        fprintf(rep, "Next: BR1 Static Elastic (Ft=inf, kinematic BC on top/bottom FEM nodes,\n");
        fprintf(rep, "verify Reaction != 0 and displacement/traction continuity).\n");
        fclose(rep);
    }

    if (!fail_topo && !fail_iface_span && !fail_orphan) {
        lock = fopen("Result/BR0/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock, "BR0 - Brazilian Disc Geometry Builder\nRESULT: PASS (topology only, no solver run)\n"
                          "Manual VTK inspection in ParaView is still required before freezing BR0.\n");
            fclose(lock);
        }
    }

    printf("\n[BR0] Result/BR0/ -- %s (see report.txt; ALSO open VTK in ParaView for manual check)\n",
           (fail_topo || fail_iface_span || fail_orphan) ? "FAIL" : "PASS");

    free(g_node_map);
    prototype_finalize();
    return (fail_topo || fail_iface_span || fail_orphan) ? 1 : 0;
}
