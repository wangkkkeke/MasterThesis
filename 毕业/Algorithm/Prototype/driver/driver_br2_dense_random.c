/*
 * BR2_DenseRandom — 2D disk: RSA seed → soft densify → CONTACT bonds.
 *
 * Option A after BR2_RSA probe. Does NOT overwrite Result/BR2_F.
 * Not true 3D; not gravity pour. Mild soft-disk settle only.
 *
 * Output: Result/BR2_DenseRandom/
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

#define RD           0.050
#define SPACING      0.005
#define R_SPHERE     (0.5 * SPACING)
#define N_TARGET     200
#define SEED         PACKING_SEED_THESIS
#define MSH_PATH     "gmsh/brazilian/disk_br15.msh"
#define OUT_DIR      "Result/BR2_DenseRandom"

#define SETTLE_STEPS 6000
#define DT_SETTLE    2.0e-7
#define KN_SOFT      5.0e6
#define KN_WALL      1.0e7
#define DAMP_V       0.992
#define SHRINK_EVERY 40
#define SHRINK_FACTOR 0.9975
#define SHRINK_UNTIL  4500
#define GAP_TOL_CONTACT (0.05 * R_SPHERE)

static const int FEM_SPECIMEN_IDS[2] = {1, 3};

typedef struct {
    double rd_in;
} DiskCtx;

static void ensure_dirs(void)
{
    /* Windows cmd + MSYS both ok */
    system("if not exist Result mkdir Result");
    system("if not exist Result\\BR2_DenseRandom mkdir Result\\BR2_DenseRandom");
    system("if not exist Result\\BR2_DenseRandom\\vtk mkdir Result\\BR2_DenseRandom\\vtk");
    system("if not exist Result\\BR2_DenseRandom\\curve mkdir Result\\BR2_DenseRandom\\curve");
    system("if not exist Result\\BR2_DenseRandom\\report mkdir Result\\BR2_DenseRandom\\report");
    system("mkdir -p " OUT_DIR "/vtk " OUT_DIR "/curve " OUT_DIR "/report");
}

static int inside_disk_xy(double x, double y, double z, void *ctx)
{
    DiskCtx *c = (DiskCtx *)ctx;
    (void)z;
    return (x * x + y * y) <= c->rd_in * c->rd_in + 1.0e-18;
}

static void clear_forces(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i)
        sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;
}

static void zero_vel(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i)
        sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
}

static void force_z0(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        sphere_z[i] = 0.0;
        sphere_vz[i] = 0.0;
        sphere_fz[i] = 0.0;
    }
}

static void damp_vel(double a)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        sphere_vx[i] *= a;
        sphere_vy[i] *= a;
        sphere_vz[i] *= a;
    }
}

/* Soft repulsion when overlapping (d < 2R). */
static void apply_soft_contacts(double kn, double R)
{
    int i, j;
    double lim = 2.0 * R;
    for (i = 0; i < sphere_num; ++i) {
        for (j = i + 1; j < sphere_num; ++j) {
            double dx = sphere_x[i] - sphere_x[j];
            double dy = sphere_y[i] - sphere_y[j];
            double d = sqrt(dx * dx + dy * dy);
            double gap, f, nx, ny;
            if (d < 1.0e-18 || d >= lim) continue;
            gap = lim - d;
            f = kn * gap;
            nx = dx / d;
            ny = dy / d;
            sphere_fx[i] += f * nx;
            sphere_fy[i] += f * ny;
            sphere_fx[j] -= f * nx;
            sphere_fy[j] -= f * ny;
        }
    }
}

/* Mild isotropic shrink toward origin — creates overlaps for soft settle. */
static void shrink_toward_origin(double factor)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        sphere_x[i] *= factor;
        sphere_y[i] *= factor;
    }
}

/* Keep sphere bodies inside specimen disk. */
static void apply_disk_wall(double kn, double Rd, double R)
{
    int i;
    double rmax = Rd - R;
    for (i = 0; i < sphere_num; ++i) {
        double x = sphere_x[i], y = sphere_y[i];
        double r = sqrt(x * x + y * y);
        double over, f;
        if (r <= rmax + 1.0e-18 || r < 1.0e-18) continue;
        over = r - rmax;
        f = kn * over;
        sphere_fx[i] -= f * (x / r);
        sphere_fy[i] -= f * (y / r);
    }
}

static double min_pair_distance(void)
{
    int i, j;
    double m = 1.0e300;
    for (i = 0; i < sphere_num; ++i) {
        for (j = i + 1; j < sphere_num; ++j) {
            double dx = sphere_x[i] - sphere_x[j];
            double dy = sphere_y[i] - sphere_y[j];
            double d = sqrt(dx * dx + dy * dy);
            if (d < m) m = d;
        }
    }
    return (sphere_num < 2) ? 0.0 : m;
}

static int count_near_contacts(double R, double gap_tol)
{
    int i, j, n = 0;
    double lim = 2.0 * R + gap_tol;
    for (i = 0; i < sphere_num; ++i) {
        for (j = i + 1; j < sphere_num; ++j) {
            double dx = sphere_x[i] - sphere_x[j];
            double dy = sphere_y[i] - sphere_y[j];
            double d = sqrt(dx * dx + dy * dy);
            if (d <= lim) n++;
        }
    }
    return n;
}

static double mean_nn_gap(double R)
{
    int i, j, cnt = 0;
    double sum = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        double best = 1.0e300;
        for (j = 0; j < sphere_num; ++j) {
            double dx, dy, d;
            if (i == j) continue;
            dx = sphere_x[i] - sphere_x[j];
            dy = sphere_y[i] - sphere_y[j];
            d = sqrt(dx * dx + dy * dy);
            if (d < best) best = d;
        }
        if (best < 1.0e299) {
            sum += (best - 2.0 * R);
            cnt++;
        }
    }
    return cnt ? sum / (double)cnt : 0.0;
}

static double area_fraction(void)
{
    return (double)sphere_num * R_SPHERE * R_SPHERE / (RD * RD);
}

int main(void)
{
    DiskCtx disk;
    long n_gen = 0, n_rej = 0;
    int *tet_phys = NULL;
    int i, step, n_proxy = 0, n_free = 0;
    int near0, near1, bonds = 0, rc_pack;
    double dmin0, dmin1, gap0, gap1, phi, mass;
    const double rho = 2000.0;
    FILE *fp;

    ensure_dirs();
    mass = rho * SPACING * SPACING * SPACING;
    disk.rd_in = RD - R_SPHERE;

    printf("[BR2_Dense] A: RSA -> soft densify -> CONTACT (2D disk)\n");
    printf("[BR2_Dense] does NOT touch Result/BR2_F\n");

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0)
        return 1;
    tet_phys = (int *)malloc(sizeof(int) * 32768);
    if (!tet_phys) { prototype_finalize(); return 1; }
    if (mesh_import_gmsh(MSH_PATH, FEM_SPECIMEN_IDS, 2, tet_phys) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }

    rc_pack = packing_generate_rsa_region(
        -RD, -RD, -1.0e-6, RD, RD, 1.0e-6,
        N_TARGET, R_SPHERE, mass, SEED, 0,
        inside_disk_xy, &disk, &n_gen, &n_rej);
    force_z0();
    if (rc_pack != 0) {
        fprintf(stderr, "[BR2_Dense] RSA incomplete rc=%d n=%d\n",
                rc_pack, sphere_num);
        free(tet_phys); prototype_finalize(); return 1;
    }

    for (i = 0; i < sphere_num; ++i)
        sphere_motion_mode[i] = MOTION_FREE;

    dmin0 = min_pair_distance();
    near0 = count_near_contacts(R_SPHERE, GAP_TOL_CONTACT);
    gap0 = mean_nn_gap(R_SPHERE);
    phi = area_fraction();

    {
        char path[256];
        snprintf(path, sizeof(path), "%s/vtk/Particle_rsa_seed.vtk", OUT_DIR);
        vtk_write_spheres(path);
    }

    proto_dt = DT_SETTLE;
    for (step = 0; step < SETTLE_STEPS; ++step) {
        if (step < SHRINK_UNTIL && (step % SHRINK_EVERY) == 0)
            shrink_toward_origin(SHRINK_FACTOR);
        clear_forces();
        apply_soft_contacts(KN_SOFT, R_SPHERE);
        apply_disk_wall(KN_WALL, RD, R_SPHERE);
        damp_vel(DAMP_V);
        dem_step();
        force_z0();
    }
    zero_vel();
    clear_forces();

    dmin1 = min_pair_distance();
    near1 = count_near_contacts(R_SPHERE, GAP_TOL_CONTACT);
    gap1 = mean_nn_gap(R_SPHERE);

    if (sphere_find_host_tet() != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    sphere_classify();
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] == MOTION_PROXY) n_proxy++;
        else if (sphere_motion_mode[i] == MOTION_FREE) n_free++;
    }

    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = GAP_TOL_CONTACT;
    proto_bond_rcut = 2.0 * R_SPHERE + GAP_TOL_CONTACT + 1.0e-9;
    bond_num = 0;
    if (bond_search_neighbor() == 0 && bond_create() == 0)
        bonds = bond_num;

    {
        char path[256];
        snprintf(path, sizeof(path), "%s/vtk/Particle_dense.vtk", OUT_DIR);
        vtk_write_spheres(path);
        snprintf(path, sizeof(path), "%s/vtk/Bond_dense.vtk", OUT_DIR);
        vtk_write_bonds(path);
    }

    fp = fopen(OUT_DIR "/curve/dense_summary.csv", "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "method,RSA_soft_densify_CONTACT\n");
        fprintf(fp, "seed,%u\n", (unsigned)SEED);
        fprintf(fp, "n_spheres,%d\n", sphere_num);
        fprintf(fp, "phi_area,%.8e\n", phi);
        fprintf(fp, "settle_steps,%d\n", SETTLE_STEPS);
        fprintf(fp, "gap_tol_contact,%.8e\n", GAP_TOL_CONTACT);
        fprintf(fp, "dmin_over_2R_before,%.8e\n", dmin0 / (2.0 * R_SPHERE));
        fprintf(fp, "dmin_over_2R_after,%.8e\n", dmin1 / (2.0 * R_SPHERE));
        fprintf(fp, "near_contacts_before,%d\n", near0);
        fprintf(fp, "near_contacts_after,%d\n", near1);
        fprintf(fp, "mean_nn_gap_before,%.8e\n", gap0);
        fprintf(fp, "mean_nn_gap_after,%.8e\n", gap1);
        fprintf(fp, "n_proxy,%d\n", n_proxy);
        fprintf(fp, "n_free,%d\n", n_free);
        fprintf(fp, "bond_num_CONTACT,%d\n", bonds);
        fclose(fp);
    }

    fp = fopen(OUT_DIR "/report/BR2_DenseRandom_Report.md", "w");
    if (fp) {
        fprintf(fp, "# BR2_DenseRandom (Option A)\n\n");
        fprintf(fp, "2D disk: RSA seed → soft densify → CONTACT bonds.\n\n");
        fprintf(fp, "| Metric | Before settle | After settle |\n");
        fprintf(fp, "|--------|-------------:|-------------:|\n");
        fprintf(fp, "| min_dist/2R | %.6f | %.6f |\n",
                dmin0 / (2.0 * R_SPHERE), dmin1 / (2.0 * R_SPHERE));
        fprintf(fp, "| near-contacts (gap≤tol) | %d | %d |\n", near0, near1);
        fprintf(fp, "| mean NN gap | %.3e | %.3e |\n\n", gap0, gap1);
        fprintf(fp, "- spheres=%d  φ_area=%.3f (fixed n,R — densify ≠ raise φ)\n",
                sphere_num, phi);
        fprintf(fp, "- CONTACT bonds=%d  gap_tol=%.3e\n", bonds, GAP_TOL_CONTACT);
        fprintf(fp, "- Proxy/Free=%d/%d\n\n", n_proxy, n_free);
        fprintf(fp, "Not 3D. Not gravity-dense. Frozen BR2_F untouched.\n");
        fclose(fp);
    }

    printf("[BR2_Dense] near %d→%d  gap %.3e→%.3e  bonds=%d proxy/free=%d/%d\n",
           near0, near1, gap0, gap1, bonds, n_proxy, n_free);
    printf("[BR2_Dense] done -> %s\n", OUT_DIR);

    free(tet_phys);
    prototype_finalize();
    return (bonds > 0) ? 0 : 1;
}
