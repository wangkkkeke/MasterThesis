/*
 * BR0-2 -- Gmsh Mesh Import Validation (PURE GEOMETRY, no solver)
 *
 * Reads Prototype/gmsh/brazilian/disk.msh (built in BR0-1, see disk.geo:
 * Physical Volume 1=RightFEM, 2=DEMStrip, 3=LeftFEM) via mesh_import_gmsh().
 * Only the RightFEM/LeftFEM tets are kept (DEMStrip tets are discarded --
 * that space is filled by the already-frozen Sphere Generator, same as
 * BR0-1's driver_br0_brazilian_geometry.c, just now the FEM lobes come
 * from Gmsh instead of the driver's own voxel builder).
 *
 * Still NO fem_step()/dem_step()/bond_compute_force() -- topology only:
 * node/tet counts, Sphere fill + host search + classify, bond topology,
 * and the same three sanity checks as BR0-1 (strip spans full height,
 * Interface spans full height, no orphan FREE spheres), plus a new
 * Importer-specific check (no LeftFEM<->RightFEM PF/FF bond -- would
 * mean a "bond skipping over the strip" defect).
 *
 * Result/BR0_2/{log,vtk}
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "mesh_import.h"
#include "vtk_detail.h"

/* Must match Prototype/gmsh/brazilian/disk.geo (Rd, band, t, lc). */
#define RD          0.050
#define SPACING     0.005
#define BAND_HALF   0.0125
#define SPH_BUFFER  (2.0 * SPACING)
#define SPH_X_HALF  (BAND_HALF + SPH_BUFFER)

static const int FEM_PHYSICAL_IDS[2] = {1, 3}; /* RightFEM, LeftFEM (disk.geo) */

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\BR0_2 mkdir Result\\BR0_2");
    system("if not exist Result\\BR0_2\\log mkdir Result\\BR0_2\\log");
    system("if not exist Result\\BR0_2\\vtk mkdir Result\\BR0_2\\vtk");
#else
    system("mkdir -p Result/BR0_2/log Result/BR0_2/vtk");
#endif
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

/* Same technique as BR0-1: circularly-clipped point grid over the strip
 * (+ a small buffer reaching into the FEM lobes for Proxy embedding),
 * keeping only the largest 4-connected (axis-touching) component so no
 * BOND_POLICY_CONTACT particle is stranded with zero possible bonds. */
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
                fprintf(stderr, "[BR0-2] gen_strip_spheres: overflow\n");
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
    printf("[BR0-2] gen_strip_spheres: n=%d (largest 4-connected=%d of %d candidates)\n",
           sphere_num, best_size, total);
    free(included); free(parent); free(csize);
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

static int write_all_vtk(const char *tag)
{
    char pm[256], ps[256], pb[256];
    int rc;
#ifdef _WIN32
    sprintf(pm, "Result/BR0_2/vtk/br0_2_%s_mesh.vtk", tag);
    sprintf(ps, "Result/BR0_2/vtk/br0_2_%s_spheres.vtk", tag);
    sprintf(pb, "Result/BR0_2/vtk/br0_2_%s_bonds.vtk", tag);
#else
    snprintf(pm, sizeof(pm), "Result/BR0_2/vtk/br0_2_%s_mesh.vtk", tag);
    snprintf(ps, sizeof(ps), "Result/BR0_2/vtk/br0_2_%s_spheres.vtk", tag);
    snprintf(pb, sizeof(pb), "Result/BR0_2/vtk/br0_2_%s_bonds.vtk", tag);
#endif
    rc = vtk_write_mesh(pm, NULL, NULL, NULL);
    rc |= vtk_write_spheres(ps);
    rc |= vtk_write_bonds(pb);
    return rc;
}

int main(void)
{
    const double R = 0.5 * SPACING;
    const double rho = 2000.0;
    const double mass = rho * SPACING * SPACING * SPACING;
    int n_proxy = 0, n_free = 0, n_pf, n_ff;
    int i, b;
    int fail_import = 0, fail_topo = 0, fail_iface_span = 0, fail_orphan = 0, fail_shortcut = 0;
    double y_pf_min = 1.0e300, y_pf_max = -1.0e300;
    double y_free_min = 1.0e300, y_free_max = -1.0e300;
    int n_shortcut = 0; /* Left-Proxy <-> Right-Proxy bonds "jumping" the strip -- must be 0 */
    FILE *rep, *lock;

    printf("[BR0-2] Gmsh Mesh Import Validation (no solver)\n");
    ensure_dirs();

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0) return 1;

    if (mesh_import_gmsh("gmsh/brazilian/disk.msh", FEM_PHYSICAL_IDS, 2, NULL) != 0) {
        fail_import = 1;
        printf("[BR0-2] mesh_import_gmsh FAILED\n");
        prototype_finalize();
        return 1;
    }

    proto_sphere_radius = R;
    proto_pack_spacing = SPACING;
    proto_bond_rcut = SPACING * 1.42;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * R;
    proto_sphere_mass = mass;

    if (gen_strip_spheres(RD, R, SPACING, mass) != 0) { prototype_finalize(); return 1; }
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
    printf("[BR0-2] imported: nodes=%d tets=%d | spheres=%d proxy=%d free=%d bonds=%d PF=%d FF=%d\n",
           node_num, tet_num, sphere_num, n_proxy, n_free, bond_num, n_pf, n_ff);

    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        if (sphere_y[i] < y_free_min) y_free_min = sphere_y[i];
        if (sphere_y[i] > y_free_max) y_free_max = sphere_y[i];
    }
    fail_topo = (n_free < 1 || (y_free_max - y_free_min) < 1.7 * RD);
    printf("[BR0-2] check1 DEM strip y-span=[%.4f,%.4f] span=%.4f (D=%.4f) -> %s\n",
           y_free_min, y_free_max, y_free_max - y_free_min, 2.0 * RD, fail_topo ? "FAIL" : "PASS");

    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        double ym;
        if (!((sphere_motion_mode[a] == MOTION_PROXY && sphere_motion_mode[c] == MOTION_FREE) ||
              (sphere_motion_mode[c] == MOTION_PROXY && sphere_motion_mode[a] == MOTION_FREE))) continue;
        ym = 0.5 * (sphere_y[a] + sphere_y[c]);
        if (ym < y_pf_min) y_pf_min = ym;
        if (ym > y_pf_max) y_pf_max = ym;
    }
    fail_iface_span = (n_pf < 1 || (y_pf_max - y_pf_min) < 1.5 * RD);
    printf("[BR0-2] check2 Interface(PF) y-span=[%.4f,%.4f] span=%.4f -> %s\n",
           y_pf_min, y_pf_max, y_pf_max - y_pf_min, fail_iface_span ? "FAIL" : "PASS");

    {
        char *has_bond = (char *)calloc((size_t)sphere_num, sizeof(char));
        int n_orphan = 0;
        for (b = 0; b < bond_num; ++b) { has_bond[bond_sphereA[b]] = 1; has_bond[bond_sphereB[b]] = 1; }
        for (i = 0; i < sphere_num; ++i) {
            if (sphere_motion_mode[i] == MOTION_FREE && !has_bond[i]) n_orphan++;
        }
        free(has_bond);
        fail_orphan = (n_orphan > 0);
        printf("[BR0-2] check3 orphan FREE spheres=%d -> %s\n", n_orphan, fail_orphan ? "FAIL" : "PASS");
    }

    /* check4: no Proxy(Left)<->Proxy(Right) bond "jumping" the strip.
     * Proxies are distinguished by the sign of their reference x. */
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        if (sphere_motion_mode[a] == MOTION_PROXY && sphere_motion_mode[c] == MOTION_PROXY &&
            ((sphere_x[a] < 0.0) != (sphere_x[c] < 0.0))) {
            n_shortcut++;
        }
    }
    fail_shortcut = (n_shortcut > 0);
    printf("[BR0-2] check4 Left<->Right shortcut bonds=%d -> %s\n", n_shortcut, fail_shortcut ? "FAIL" : "PASS");

    {
        FILE *csv = fopen("Result/BR0_2/log/spheres_dump.csv", "w");
        if (csv) {
            fprintf(csv, "id,x,y,motion_mode,hostTet\n");
            for (i = 0; i < sphere_num; ++i) {
                fprintf(csv, "%d,%.6f,%.6f,%d,%d\n", i, sphere_x[i], sphere_y[i],
                        sphere_motion_mode[i], sphere_hostTet[i]);
            }
            fclose(csv);
        }
    }

    write_all_vtk("import");

    rep = fopen("Result/BR0_2/log/report.txt", "w");
    if (rep) {
        fprintf(rep, "BR0-2 - Gmsh Mesh Import Validation (no solver)\n\n");
        fprintf(rep, "Source: gmsh/brazilian/disk.msh (disk.geo, Physical Volume 1=RightFEM,\n");
        fprintf(rep, "2=DEMStrip, 3=LeftFEM). Only ids {1,3} kept as Tet4/REGION_FEM; id 2\n");
        fprintf(rep, "(DEMStrip) discarded -- filled by the Sphere Generator instead.\n\n");
        fprintf(rep, "Imported: nodes=%d tets=%d\n", node_num, tet_num);
        fprintf(rep, "Spheres: n=%d proxy=%d free=%d\n", sphere_num, n_proxy, n_free);
        fprintf(rep, "Bonds: total=%d PF(interface)=%d FF(contact)=%d\n\n", bond_num, n_pf, n_ff);
        {
            double ratio = SPACING / (2.0 * R);
            /* SC theoretical porosity = 1 - (4/3 pi R^3) / spacing^3 (sphere volume
             * fraction of a simple-cubic cell of side = spacing). */
            double sc_porosity = 1.0 - (4.0 / 3.0 * 3.14159265358979323846 * R * R * R) /
                                  (SPACING * SPACING * SPACING);
            fprintf(rep, "=========================\n");
            fprintf(rep, "DEM Packing Summary\n");
            fprintf(rep, "=========================\n");
            fprintf(rep, "Packing type          : SC (Simple Cubic)\n");
            fprintf(rep, "Sphere radius         : %.4e m\n", R);
            fprintf(rep, "Center spacing        : %.4e m\n", SPACING);
            fprintf(rep, "spacing/(2R)          : %.4f\n", ratio);
            fprintf(rep, "gap_tol               : %.4e m\n", proto_bond_gap_tol);
            fprintf(rep, "Nearest neighbors     : 6 (theoretical, SC)\n");
            fprintf(rep, "Estimated porosity    : %.2f%% (SC theoretical)\n\n", sc_porosity * 100.0);
            fprintf(rep, "Note:\n");
            fprintf(rep, "- spacing/(2R)=1.0 indicates spheres are in point contact.\n");
            fprintf(rep, "- The exported spheres.vtk stores sphere centers (VTK_VERTEX) with a\n");
            fprintf(rep, "  radius field. ParaView should visualize them using\n");
            fprintf(rep, "  Glyph -> Sphere (Scale Array = radius, Scale Factor = 1).\n");
            fprintf(rep, "- Apparent gaps in the default VTK display are a visualization\n");
            fprintf(rep, "  artifact, not a geometric gap in the particle packing.\n");
            fprintf(rep, "- Proxy spheres near the FEM/DEM interface are geometrically embedded\n");
            fprintf(rep, "  INSIDE the FEM tets by design (that is what makes them Proxy); the\n");
            fprintf(rep, "  opaque FEM mesh surface will visually occlude part of those glyphs.\n");
            fprintf(rep, "  Hide/wireframe the mesh, or Threshold spheres by motion_mode==1\n");
            fprintf(rep, "  (FREE) vs 0 (PROXY), to inspect each population separately.\n\n");
        }
        fprintf(rep, "Check1 DEM strip spans full height: span=%.4f vs D=%.4f -> %s\n",
                y_free_max - y_free_min, 2.0 * RD, fail_topo ? "FAIL" : "PASS");
        fprintf(rep, "Check2 Interface spans full height: span=%.4f -> %s\n",
                y_pf_max - y_pf_min, fail_iface_span ? "FAIL" : "PASS");
        fprintf(rep, "Check3 no orphan FREE spheres -> %s\n", fail_orphan ? "FAIL" : "PASS");
        fprintf(rep, "Check4 no Left<->Right shortcut bonds (n=%d) -> %s\n\n",
                n_shortcut, fail_shortcut ? "FAIL" : "PASS");
        fprintf(rep, "RESULT: %s\n\n", (fail_topo || fail_iface_span || fail_orphan || fail_shortcut) ? "FAIL" : "PASS");
        fprintf(rep, "Manual inspection: open Result/BR0_2/vtk/br0_2_import_{mesh,spheres,bonds}.vtk\n");
        fprintf(rep, "in ParaView -- same checklist as BR0-1, this time the FEM mesh comes from\n");
        fprintf(rep, "Gmsh instead of the driver's own voxel builder.\n\n");
        fprintf(rep, "Next: BR0-3/4 already covered by check1-4 above (Sphere classify + Bond\n");
        fprintf(rep, "topology). If this PASSes and looks correct in ParaView, BR0 (Gmsh Mesh\n");
        fprintf(rep, "Import pipeline) freezes. Next: BR1 Static Elastic.\n");
        fclose(rep);
    }

    if (!fail_topo && !fail_iface_span && !fail_orphan && !fail_shortcut) {
        lock = fopen("Result/BR0_2/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock, "BR0-2 - Gmsh Mesh Import Validation\nRESULT: PASS (topology only, no solver run)\n"
                          "Manual VTK inspection in ParaView is still required before freezing BR0.\n");
            fclose(lock);
        }
    }

    printf("\n[BR0-2] Result/BR0_2/ -- %s\n",
           (fail_import || fail_topo || fail_iface_span || fail_orphan || fail_shortcut) ? "FAIL" : "PASS");

    prototype_finalize();
    return (fail_topo || fail_iface_span || fail_orphan || fail_shortcut) ? 1 : 0;
}
