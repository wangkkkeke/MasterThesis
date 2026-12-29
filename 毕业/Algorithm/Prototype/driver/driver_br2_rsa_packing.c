/*
 * BR2_RSA_Packing — Brazilian disk RSA packing (new case line).
 *
 * Does NOT overwrite Result/BR2_F (SC lattice freeze).
 * Uses existing packing_generate_rsa_region (G4-3) with fixed thesis seed.
 *
 * Output: Result/BR2_RSA_Packing/
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include "proto_api.h"
#include "mesh_import.h"
#include "packing.h"
#include "vtk_detail.h"

#define RD        0.050
#define SPACING   0.005
#define R_SPHERE  (0.5 * SPACING)
#define N_TARGET  200
#define SEED      PACKING_SEED_THESIS
#define MSH_PATH  "gmsh/brazilian/disk_br15.msh"
#define OUT_DIR   "Result/BR2_RSA_Packing"

static const int FEM_SPECIMEN_IDS[2] = {1, 3};

typedef struct {
    double rd_in; /* max center radius = RD - R */
} DiskCtx;

static void ensure_dirs(void)
{
    system("mkdir -p " OUT_DIR "/vtk " OUT_DIR "/curve " OUT_DIR "/report");
}

static int inside_disk_xy(double x, double y, double z, void *ctx)
{
    DiskCtx *c = (DiskCtx *)ctx;
    double r2 = c->rd_in * c->rd_in;
    (void)z;
    return (x * x + y * y) <= r2 + 1.0e-18;
}

static int count_sc_lattice_reference(void)
{
    int N = (int)(RD / SPACING) + 2;
    int ix, iy, count = 0;
    double margin2 = (RD - R_SPHERE) * (RD - R_SPHERE);
    for (ix = -N; ix <= N; ++ix) {
        double x = (double)ix * SPACING;
        for (iy = -N; iy <= N; ++iy) {
            double y = (double)iy * SPACING;
            if (x * x + y * y > margin2 + 1.0e-18) continue;
            count++;
        }
    }
    return count;
}

static int count_overlaps(double R)
{
    int i, j, n = 0;
    double lim = 2.0 * R - 1.0e-12;
    for (i = 0; i < sphere_num; ++i) {
        for (j = i + 1; j < sphere_num; ++j) {
            double dx = sphere_x[i] - sphere_x[j];
            double dy = sphere_y[i] - sphere_y[j];
            double dz = sphere_z[i] - sphere_z[j];
            if (sqrt(dx * dx + dy * dy + dz * dz) < lim) n++;
        }
    }
    return n;
}

static double min_pair_distance(void)
{
    int i, j;
    double m = 1.0e300;
    if (sphere_num < 2) return 0.0;
    for (i = 0; i < sphere_num; ++i) {
        for (j = i + 1; j < sphere_num; ++j) {
            double dx = sphere_x[i] - sphere_x[j];
            double dy = sphere_y[i] - sphere_y[j];
            double dz = sphere_z[i] - sphere_z[j];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d < m) m = d;
        }
    }
    return m;
}

static double packing_area_fraction(void)
{
    double area_disk = M_PI * RD * RD;
    double area_sph = (double)sphere_num * M_PI * R_SPHERE * R_SPHERE;
    return area_sph / area_disk;
}

int main(void)
{
    DiskCtx disk;
    long n_gen = 0, n_rej = 0;
    int n_sc, n_ov, n_proxy = 0, n_free = 0, i;
    int n_bond = 0, rc_pack;
    double dmin, phi;
    double mass;
    FILE *fp;
    const double rho = 2000.0;
    int *tet_phys = NULL;

    ensure_dirs();
    mass = rho * SPACING * SPACING * SPACING;
    disk.rd_in = RD - R_SPHERE;
    n_sc = count_sc_lattice_reference();

    printf("[BR2_RSA] disk RSA packing (seed=%u) — does NOT touch Result/BR2_F\n",
           (unsigned)SEED);
    printf("[BR2_RSA] RD=%.3f R=%.4f n_target=%d SC_ref≈%d\n",
           RD, R_SPHERE, N_TARGET, n_sc);

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0)
        return 1;

    tet_phys = (int *)malloc(sizeof(int) * 32768);
    if (!tet_phys) { prototype_finalize(); return 1; }
    if (mesh_import_gmsh(MSH_PATH, FEM_SPECIMEN_IDS, 2, tet_phys) != 0) {
        free(tet_phys);
        prototype_finalize();
        return 1;
    }

    /* Thin slab envelope; force z=0 after accept for 2D BR disk. */
    rc_pack = packing_generate_rsa_region(
        -RD, -RD, -1.0e-6,
         RD,  RD,  1.0e-6,
        N_TARGET, R_SPHERE, mass,
        SEED, 0,
        inside_disk_xy, &disk,
        &n_gen, &n_rej);

    for (i = 0; i < sphere_num; ++i)
        sphere_z[i] = 0.0;

    n_ov = count_overlaps(R_SPHERE);
    dmin = min_pair_distance();
    phi = packing_area_fraction();

    if (sphere_find_host_tet() != 0) {
        fprintf(stderr, "[BR2_RSA] hostTet failed\n");
        free(tet_phys);
        prototype_finalize();
        return 1;
    }
    sphere_classify();
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] == MOTION_PROXY) n_proxy++;
        else if (sphere_motion_mode[i] == MOTION_FREE) n_free++;
    }

    /* RSA leaves clearance > 2R; CONTACT gap bonding yields 0 bonds.
     * Use DISTANCE topology for packing probe (not strength calibration). */
    proto_bond_policy = BOND_POLICY_DISTANCE;
    proto_bond_rcut = 2.6 * R_SPHERE; /* slightly above contact diameter */
    proto_bond_gap_tol = 0.0;
    bond_num = 0;
    if (bond_search_neighbor() == 0 && bond_create() == 0)
        n_bond = bond_num;

    {
        char path[256];
        snprintf(path, sizeof(path), "%s/vtk/Particle_rsa.vtk", OUT_DIR);
        vtk_write_spheres(path);
        snprintf(path, sizeof(path), "%s/vtk/Bond_rsa.vtk", OUT_DIR);
        vtk_write_bonds(path);
    }

    fp = fopen(OUT_DIR "/curve/packing_summary.csv", "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "method,RSA_disk\n");
        fprintf(fp, "seed,%u\n", (unsigned)SEED);
        fprintf(fp, "RD,%.8e\n", RD);
        fprintf(fp, "R_sphere,%.8e\n", R_SPHERE);
        fprintf(fp, "n_target,%d\n", N_TARGET);
        fprintf(fp, "n_accepted,%d\n", sphere_num);
        fprintf(fp, "n_sc_lattice_ref,%d\n", n_sc);
        fprintf(fp, "trials,%ld\n", n_gen);
        fprintf(fp, "rejected,%ld\n", n_rej);
        fprintf(fp, "accept_rate,%.8e\n",
                n_gen > 0 ? (double)sphere_num / (double)n_gen : 0.0);
        fprintf(fp, "overlap_pairs,%d\n", n_ov);
        fprintf(fp, "min_pair_dist,%.8e\n", dmin);
        fprintf(fp, "min_pair_dist_over_2R,%.8e\n", dmin / (2.0 * R_SPHERE));
        fprintf(fp, "area_fraction_phi,%.8e\n", phi);
        fprintf(fp, "n_proxy,%d\n", n_proxy);
        fprintf(fp, "n_free,%d\n", n_free);
        fprintf(fp, "bond_num,%d\n", n_bond);
        fprintf(fp, "pack_rc,%d\n", rc_pack);
        fclose(fp);
    }

    fp = fopen(OUT_DIR "/report/BR2_RSA_Packing_Report.md", "w");
    if (fp) {
        fprintf(fp, "# BR2_RSA Packing Report\n\n");
        fprintf(fp, "**Status:** Packing probe (not fracture validation)\n\n");
        fprintf(fp, "- Frozen SC baseline: `Result/BR2_F` (untouched)\n");
        fprintf(fp, "- Method: `packing_generate_rsa_region` + disk clip\n");
        fprintf(fp, "- Seed: %u (reproducible)\n\n", (unsigned)SEED);
        fprintf(fp, "| Metric | Value |\n|--------|------:|\n");
        fprintf(fp, "| n_accepted | %d |\n", sphere_num);
        fprintf(fp, "| n_target | %d |\n", N_TARGET);
        fprintf(fp, "| SC lattice ref (same R) | %d |\n", n_sc);
        fprintf(fp, "| area fraction φ | %.4f |\n", phi);
        fprintf(fp, "| min_dist / 2R | %.6f |\n", dmin / (2.0 * R_SPHERE));
        fprintf(fp, "| overlap pairs | %d |\n", n_ov);
        fprintf(fp, "| Proxy / Free | %d / %d |\n", n_proxy, n_free);
        fprintf(fp, "| bonds (CONTACT) | %d |\n\n", n_bond);
        fprintf(fp, "## Note\n\n");
        fprintf(fp, "RSA is **not** gravity-dense packing. Density is typically "
                "below SC/hex. Next upgrade: RSA seed → mild compaction → bond.\n");
        fprintf(fp, "VTK: `%s/vtk/Particle_rsa.vtk`\n", OUT_DIR);
        fclose(fp);
    }

    printf("[BR2_RSA] n=%d/%d phi=%.3f dmin/2R=%.4f ov=%d proxy=%d free=%d bonds=%d rc=%d\n",
           sphere_num, N_TARGET, phi, dmin / (2.0 * R_SPHERE), n_ov,
           n_proxy, n_free, n_bond, rc_pack);
    printf("[BR2_RSA] done -> %s\n", OUT_DIR);

    free(tet_phys);
    prototype_finalize();
    return (rc_pack != 0 || n_ov != 0) ? 1 : 0;
}
