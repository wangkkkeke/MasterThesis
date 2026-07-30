/*
 * BR2-B.3A — DEM Region & Stress Audit (OBSERVE ONLY)
 *
 * A1: Free/Proxy geometry coverage of Brazilian center line
 * A2: Bond Fn sign audit (Fn=kn*(L-L0); Fn>0 => tension)
 * A3: Love-Weber particle stress
 *
 * Solver frozen: SYNC / kn / kt=0 / wall / packing / dt
 * Result/BR2_B3A/
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include "proto_api.h"
#include "fem_setup.h"
#include "mesh_import.h"
#include "contact_wall.h"
#include "dem_boundary_completion.h"
#include "coupling_step.h"

#define RD          0.050
#define SPACING     0.005
#define BAND_HALF   0.0125
#define SPH_BUFFER  (2.0 * SPACING)
#define SPH_X_HALF  (BAND_HALF + SPH_BUFFER)
#define THETA_C_DEG 25.0
#define CENTER_X    0.005   /* |x|<5mm center band */

#define DT           1.0e-8
#define MAX_STEPS    600000
#define T_RAMP       4.0e-3
#define PRINT_EVERY  50000

static const int FEM_PHYSICAL_IDS[2] = {1, 3};

static int *g_tet_phys;
static double g_R;
static WallContact *g_top, *g_bot;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\BR2_B3A mkdir Result\\BR2_B3A");
    system("if not exist Result\\BR2_B3A\\geometry mkdir Result\\BR2_B3A\\geometry");
    system("if not exist Result\\BR2_B3A\\bond mkdir Result\\BR2_B3A\\bond");
    system("if not exist Result\\BR2_B3A\\stress mkdir Result\\BR2_B3A\\stress");
    system("if not exist Result\\BR2_B3A\\log mkdir Result\\BR2_B3A\\log");
#else
    system("mkdir -p Result/BR2_B3A/geometry Result/BR2_B3A/bond "
           "Result/BR2_B3A/stress Result/BR2_B3A/log");
#endif
}

static void clear_node_force(void)
{
    int i;
    for (i = 0; i < node_num; ++i) node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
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
    if (!included || !parent || !csize) {
        free(included); free(parent); free(csize);
        return -1;
    }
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
            if (ix + 1 < dimx) {
                int idx2 = (ix + 1) * dimy + iy;
                if (included[idx2]) uf_union(parent, csize, idx, idx2);
            }
            if (iy + 1 < dimy) {
                int idx2 = ix * dimy + (iy + 1);
                if (included[idx2]) uf_union(parent, csize, idx, idx2);
            }
        }
    }
    for (idx = 0; idx < total; ++idx) {
        int r;
        if (!included[idx]) continue;
        r = uf_find(parent, idx);
        if (csize[r] > best_size) { best_size = csize[r]; best_root = r; }
    }
    for (ix = 0; ix < dimx; ++ix) {
        for (iy = 0; iy < dimy; ++iy) {
            idx = ix * dimy + iy;
            if (!included[idx] || uf_find(parent, idx) != best_root) continue;
            if (count >= proto_cap_sphere) {
                sphere_num = count;
                free(included); free(parent); free(csize);
                return -1;
            }
            sphere_x[count] = (double)(ix - Nx) * sp;
            sphere_y[count] = (double)(iy - N) * sp;
            sphere_z[count] = 0.0;
            sphere_vx[count] = sphere_vy[count] = sphere_vz[count] = 0.0;
            sphere_fx[count] = sphere_fy[count] = sphere_fz[count] = 0.0;
            sphere_radius[count] = R;
            sphere_mass[count] = mass;
            sphere_motion_mode[count] = MOTION_UNSET;
            sphere_hostTet[count] = HOST_INVALID;
            count++;
        }
    }
    sphere_num = count;
    free(included); free(parent); free(csize);
    return 0;
}

static void set_bond_kn_all(double kn)
{
    int b;
    for (b = 0; b < bond_num; ++b) { bond_kn[b] = kn; bond_ks[b] = 0.0; }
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

static double disc_profile(double x, double z, void *ctx)
{
    double sign = *(double *)ctx;
    double val = RD * RD - x * x;
    (void)z;
    if (val < 0.0) val = 0.0;
    return sign * sqrt(val);
}

static int bond_class(int b, int *is_pf, int *is_ff)
{
    int a = bond_sphereA[b], c = bond_sphereB[b];
    int ma = sphere_motion_mode[a], mb = sphere_motion_mode[c];
    *is_pf = 0; *is_ff = 0;
    if ((ma == MOTION_PROXY && mb == MOTION_FREE) ||
        (ma == MOTION_FREE && mb == MOTION_PROXY)) { *is_pf = 1; return 1; }
    if (ma == MOTION_FREE && mb == MOTION_FREE) { *is_ff = 1; return 1; }
    return 0;
}

static void run_sync_step(double dem_damp)
{
    wall_contact_advance(g_top, proto_time);
    wall_contact_advance(g_bot, proto_time);
    sphere_clear_force();
    proxy_update();
    bond_compute_force();
    damp_free_spheres(dem_damp);
    wall_contact_apply_to_dem(g_top);
    wall_contact_apply_to_dem(g_bot);
    clear_node_force();
    force_mapping_proxy_to_tet();
    wall_contact_apply_to_fem(g_top);
    wall_contact_apply_to_fem(g_bot);
    fem_step();
    dem_step();
}

/* ---- A1 geometry ---- */
static void write_free_sphere_vtk(const char *path)
{
    int s, n = 0;
    FILE *fp = fopen(path, "w");
    if (!fp) return;
    for (s = 0; s < sphere_num; ++s)
        if (sphere_motion_mode[s] == MOTION_FREE) n++;
    fprintf(fp, "# vtk DataFile Version 3.0\nBR2-B3A free spheres\nASCII\n");
    fprintf(fp, "DATASET POLYDATA\nPOINTS %d double\n", n);
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        fprintf(fp, "%.8e %.8e %.8e\n", sphere_x[s], sphere_y[s], sphere_z[s]);
    }
    fprintf(fp, "POINT_DATA %d\nSCALARS mode int 1\nLOOKUP_TABLE default\n", n);
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        fprintf(fp, "1\n");
    }
    fclose(fp);
}

static void write_pf_interface_vtk(const char *path)
{
    int b, a, c, n = 0, k, is_pf, is_ff;
    FILE *fp = fopen(path, "w");
    if (!fp) return;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        bond_class(b, &is_pf, &is_ff);
        if (is_pf) n++;
    }
    fprintf(fp, "# vtk DataFile Version 3.0\nBR2-B3A PF interface\nASCII\n");
    fprintf(fp, "DATASET UNSTRUCTURED_GRID\nPOINTS %d double\n", 2 * n);
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        bond_class(b, &is_pf, &is_ff);
        if (!is_pf) continue;
        a = bond_sphereA[b]; c = bond_sphereB[b];
        fprintf(fp, "%.8e %.8e %.8e\n", sphere_x[a], sphere_y[a], sphere_z[a]);
        fprintf(fp, "%.8e %.8e %.8e\n", sphere_x[c], sphere_y[c], sphere_z[c]);
    }
    fprintf(fp, "CELLS %d %d\n", n, n * 3);
    for (k = 0; k < n; ++k) fprintf(fp, "2 %d %d\n", 2 * k, 2 * k + 1);
    fprintf(fp, "CELL_TYPES %d\n", n);
    for (k = 0; k < n; ++k) fprintf(fp, "3\n");
    fprintf(fp, "CELL_DATA %d\nSCALARS Fn double 1\nLOOKUP_TABLE default\n", n);
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        bond_class(b, &is_pf, &is_ff);
        if (!is_pf) continue;
        fprintf(fp, "%.8e\n", bond_fn[b]);
    }
    fclose(fp);
}

/* ---- A2 bond sign ---- */
typedef struct {
    int n_pf, n_ff;
    int pf_pos, pf_neg, pf_zero;
    int ff_pos, ff_neg, ff_zero;
    int n_free_center;
    int n_ff_center;
} GeoBondStat;

static void audit_bond_sign(FILE *fbond, GeoBondStat *st)
{
    int b, a, c, is_pf, is_ff;
    double dx, dy, dz, L, gap, ext;
    const double eps = 1.0e-30;

    memset(st, 0, sizeof(*st));
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        if (!bond_class(b, &is_pf, &is_ff)) continue;
        a = bond_sphereA[b]; c = bond_sphereB[b];
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        ext = L - bond_L0[b];
        gap = L - (sphere_radius[a] + sphere_radius[c]);

        if (is_pf) {
            st->n_pf++;
            if (bond_fn[b] > eps) st->pf_pos++;
            else if (bond_fn[b] < -eps) st->pf_neg++;
            else st->pf_zero++;
        }
        if (is_ff) {
            st->n_ff++;
            if (bond_fn[b] > eps) st->ff_pos++;
            else if (bond_fn[b] < -eps) st->ff_neg++;
            else st->ff_zero++;
            if (fabs(0.5 * (sphere_x[a] + sphere_x[c])) < CENTER_X)
                st->n_ff_center++;
        }

        if (fbond)
            fprintf(fbond, "%d,%s,%.8e,%.8e,%.8e\n",
                    b, is_pf ? "PF" : "FF", bond_fn[b], gap, ext);
    }
    for (a = 0; a < sphere_num; ++a) {
        if (sphere_motion_mode[a] != MOTION_FREE) continue;
        if (fabs(sphere_x[a]) < CENTER_X) st->n_free_center++;
    }
}

/* ---- A3 Love-Weber ---- */
static void love_weber_stress(double *sxx, double *syy, double *sxy,
                              double *pmax, double *pmin, double *vm)
{
    int s, b, a, c;
    double V, dx, dy, dz, L, nx, ny, nz, fn;
    double fax, fay, faz, lx, ly, lz;
    double mid, rad;

    V = (4.0 / 3.0) * M_PI * g_R * g_R * g_R;
    if (V < 1.0e-30) V = 1.0e-30;

    for (s = 0; s < sphere_num; ++s) {
        sxx[s] = syy[s] = sxy[s] = 0.0;
        pmax[s] = pmin[s] = vm[s] = 0.0;
    }

    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        if (L < 1.0e-30) continue;
        nx = dx / L; ny = dy / L; nz = dz / L;
        fn = bond_fn[b];
        /* Force on A = -fn * n; branch A->C = -L*n */
        fax = -fn * nx; fay = -fn * ny; faz = -fn * nz;
        lx = -L * nx; ly = -L * ny; lz = -L * nz;
        (void)faz; (void)lz;
        if (sphere_motion_mode[a] == MOTION_FREE) {
            sxx[a] += fax * lx;
            syy[a] += fay * ly;
            sxy[a] += 0.5 * (fax * ly + fay * lx);
        }
        /* Force on C = +fn * n; branch C->A = +L*n */
        if (sphere_motion_mode[c] == MOTION_FREE) {
            sxx[c] += (fn * nx) * (L * nx);
            syy[c] += (fn * ny) * (L * ny);
            sxy[c] += 0.5 * ((fn * nx) * (L * ny) + (fn * ny) * (L * nx));
        }
    }

    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        sxx[s] /= V; syy[s] /= V; sxy[s] /= V;
        mid = 0.5 * (sxx[s] + syy[s]);
        rad = sqrt(0.25 * (sxx[s] - syy[s]) * (sxx[s] - syy[s]) + sxy[s] * sxy[s]);
        pmax[s] = mid + rad;
        pmin[s] = mid - rad;
        vm[s] = sqrt(sxx[s] * sxx[s] + syy[s] * syy[s] - sxx[s] * syy[s]
                     + 3.0 * sxy[s] * sxy[s]);
    }
}

static void write_dem_stress(const char *vtk_path, const char *csv_path,
                             const double *sxx, const double *syy, const double *sxy,
                             const double *pmax, const double *pmin, const double *vm)
{
    int s, n = 0;
    FILE *fv, *fc;

    for (s = 0; s < sphere_num; ++s)
        if (sphere_motion_mode[s] == MOTION_FREE) n++;

    fv = fopen(vtk_path, "w");
    if (fv) {
        fprintf(fv, "# vtk DataFile Version 3.0\nBR2-B3A Love-Weber stress\nASCII\n");
        fprintf(fv, "DATASET POLYDATA\nPOINTS %d double\n", n);
        for (s = 0; s < sphere_num; ++s) {
            if (sphere_motion_mode[s] != MOTION_FREE) continue;
            fprintf(fv, "%.8e %.8e %.8e\n", sphere_x[s], sphere_y[s], sphere_z[s]);
        }
        fprintf(fv, "POINT_DATA %d\n", n);
        fprintf(fv, "SCALARS sigma_xx double 1\nLOOKUP_TABLE default\n");
        for (s = 0; s < sphere_num; ++s)
            if (sphere_motion_mode[s] == MOTION_FREE) fprintf(fv, "%.8e\n", sxx[s]);
        fprintf(fv, "SCALARS sigma_yy double 1\nLOOKUP_TABLE default\n");
        for (s = 0; s < sphere_num; ++s)
            if (sphere_motion_mode[s] == MOTION_FREE) fprintf(fv, "%.8e\n", syy[s]);
        fprintf(fv, "SCALARS sigma_xy double 1\nLOOKUP_TABLE default\n");
        for (s = 0; s < sphere_num; ++s)
            if (sphere_motion_mode[s] == MOTION_FREE) fprintf(fv, "%.8e\n", sxy[s]);
        fprintf(fv, "SCALARS principal_max double 1\nLOOKUP_TABLE default\n");
        for (s = 0; s < sphere_num; ++s)
            if (sphere_motion_mode[s] == MOTION_FREE) fprintf(fv, "%.8e\n", pmax[s]);
        fprintf(fv, "SCALARS principal_min double 1\nLOOKUP_TABLE default\n");
        for (s = 0; s < sphere_num; ++s)
            if (sphere_motion_mode[s] == MOTION_FREE) fprintf(fv, "%.8e\n", pmin[s]);
        fprintf(fv, "SCALARS von_mises double 1\nLOOKUP_TABLE default\n");
        for (s = 0; s < sphere_num; ++s)
            if (sphere_motion_mode[s] == MOTION_FREE) fprintf(fv, "%.8e\n", vm[s]);
        fclose(fv);
    }

    fc = fopen(csv_path, "w");
    if (fc) {
        fprintf(fc, "sphere_id,x,y,sigma_xx,sigma_yy,sigma_xy,"
                    "principal_max,principal_min,von_mises\n");
        for (s = 0; s < sphere_num; ++s) {
            if (sphere_motion_mode[s] != MOTION_FREE) continue;
            fprintf(fc, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                    s, sphere_x[s], sphere_y[s],
                    sxx[s], syy[s], sxy[s], pmax[s], pmin[s], vm[s]);
        }
        fclose(fc);
    }
}

static void center_stress_stats(const double *pmax, const double *syy,
                                int *n_center, int *n_p1_pos, int *n_syy_pos,
                                double *p1_max, double *syy_max)
{
    int s;
    *n_center = 0; *n_p1_pos = 0; *n_syy_pos = 0;
    *p1_max = -1.0e300; *syy_max = -1.0e300;
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        if (fabs(sphere_x[s]) >= CENTER_X) continue;
        (*n_center)++;
        if (pmax[s] > 0.0) (*n_p1_pos)++;
        if (syy[s] > 0.0) (*n_syy_pos)++;
        if (pmax[s] > *p1_max) *p1_max = pmax[s];
        if (syy[s] > *syy_max) *syy_max = syy[s];
    }
}

int main(void)
{
    const double R = 0.5 * SPACING;
    const double rho = 2000.0;
    const double mass = rho * SPACING * SPACING * SPACING;
    const double E = 60.0e9, nu = 0.20;
    const double fem_damp = 200.0, dem_damp = 150.0;
    const double kn_bond = E * SPACING, kn_wall = E * SPACING;
    const double sign_pos = 1.0, sign_neg = -1.0;
    const double x_half = RD * sin(THETA_C_DEG * M_PI / 180.0);

    WallContact top, bottom;
    int i, step, fail_loadpath = 0;
    FILE *fbond, *rep;
    GeoBondStat st;
    double *sxx, *syy, *sxy, *pmax, *pmin, *vm;
    int n_center, n_p1_pos, n_syy_pos, case_id;
    double p1_max, syy_max;

    printf("[BR2-B.3A] DEM Region & Stress Audit (OBSERVE ONLY, SYNC)\n");
    ensure_dirs();
    g_R = R;

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0) return 1;
    g_tet_phys = (int *)malloc(sizeof(int) * 32768);
    if (!g_tet_phys) { prototype_finalize(); return 1; }
    if (mesh_import_gmsh("gmsh/brazilian/disk_br1.msh", FEM_PHYSICAL_IDS, 2, g_tet_phys) != 0) {
        prototype_finalize(); return 1;
    }

    proto_sphere_radius = R;
    proto_pack_spacing = SPACING;
    proto_bond_rcut = SPACING * 1.42;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * R;
    proto_sphere_mass = mass;

    if (gen_strip_spheres(RD, R, SPACING, mass) != 0) { prototype_finalize(); return 1; }
    {
        int nt = 0, nb = 0;
        const double skip = 1.0e-6 * R;
        if (dem_boundary_complete(disc_profile, (void *)&sign_pos, -1, -x_half, x_half,
                0.5 * SPACING, R, mass, skip, &nt) != 0
            || dem_boundary_complete(disc_profile, (void *)&sign_neg, +1, -x_half, x_half,
                0.5 * SPACING, R, mass, skip, &nb) != 0) {
            prototype_finalize(); return 1;
        }
    }
    if (sphere_find_host_tet() != 0) { prototype_finalize(); return 1; }
    sphere_classify();

    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) { prototype_finalize(); return 1; }
    set_bond_kn_all(kn_bond);

    memset(&top, 0, sizeof(top));
    top.id = "Top"; top.normal_sign = -1;
    top.profile = disc_profile; top.profile_ctx = (void *)&sign_pos;
    top.kn = kn_wall; top.disp_max = -1.0e-5; top.t_ramp = T_RAMP;
    top.x_lo = -x_half; top.x_hi = x_half;
    memset(&bottom, 0, sizeof(bottom));
    bottom.id = "Bottom"; bottom.normal_sign = 1;
    bottom.profile = disc_profile; bottom.profile_ctx = (void *)&sign_neg;
    bottom.kn = kn_wall; bottom.disp_max = 0.0; bottom.t_ramp = T_RAMP;
    bottom.x_lo = -x_half; bottom.x_hi = x_half;

    wall_contact_reset(&top);
    wall_contact_reset(&bottom);
    top.gap_tol = bottom.gap_tol = 2.0 * SPACING;
    wall_contact_advance(&top, 0.0);
    wall_contact_advance(&bottom, 0.0);
    wall_contact_apply_to_fem(&top);
    wall_contact_apply_to_dem(&top);
    wall_contact_apply_to_fem(&bottom);
    wall_contact_apply_to_dem(&bottom);
    if (top.contacts_fem < 1 || top.contacts_dem < 1 ||
        bottom.contacts_fem < 1 || bottom.contacts_dem < 1)
        fail_loadpath = 1;
    clear_node_force();
    for (i = 0; i < sphere_num; ++i) sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;
    top.gap_tol = bottom.gap_tol = 0.0;

    fem_set_material(E, nu, rho);
    fem_set_damping(fem_damp);
    if (fem_setup_from_current_mesh() != 0) { prototype_finalize(); return 1; }

    proto_dt = DT;
    proto_time = 0.0;
    coupling_set_time_mode(COUPLING_TIME_SYNC);
    g_top = &top;
    g_bot = &bottom;

    /* A1 at t=0 (geometry does not change topology) */
    write_free_sphere_vtk("Result/BR2_B3A/geometry/free_sphere_distribution.vtk");
    write_pf_interface_vtk("Result/BR2_B3A/geometry/proxy_free_interface.vtk");

    sxx = (double *)calloc((size_t)sphere_num, sizeof(double));
    syy = (double *)calloc((size_t)sphere_num, sizeof(double));
    sxy = (double *)calloc((size_t)sphere_num, sizeof(double));
    pmax = (double *)calloc((size_t)sphere_num, sizeof(double));
    pmin = (double *)calloc((size_t)sphere_num, sizeof(double));
    vm = (double *)calloc((size_t)sphere_num, sizeof(double));
    if (!sxx || !syy || !sxy || !pmax || !pmin || !vm) {
        prototype_finalize(); return 1;
    }

    for (step = 0; step <= (fail_loadpath ? -1 : MAX_STEPS); ++step) {
        run_sync_step(dem_damp);
        if (step % PRINT_EVERY == 0)
            printf("[BR2-B.3A] step=%d t=%.3e\n", step, proto_time);
        proto_time += proto_dt;
    }

    /* Plateau audits */
    fbond = fopen("Result/BR2_B3A/bond/bond_force_sign.csv", "w");
    if (fbond) fprintf(fbond, "bond_id,type,Fn,gap,extension\n");
    audit_bond_sign(fbond, &st);
    if (fbond) fclose(fbond);

    love_weber_stress(sxx, syy, sxy, pmax, pmin, vm);
    write_dem_stress("Result/BR2_B3A/stress/dem_particle_stress.vtk",
                     "Result/BR2_B3A/stress/dem_particle_stress.csv",
                     sxx, syy, sxy, pmax, pmin, vm);
    write_pf_interface_vtk("Result/BR2_B3A/geometry/proxy_free_interface.vtk");
    write_free_sphere_vtk("Result/BR2_B3A/geometry/free_sphere_distribution.vtk");

    center_stress_stats(pmax, syy, &n_center, &n_p1_pos, &n_syy_pos, &p1_max, &syy_max);

    if (st.n_free_center < 1)
        case_id = 3;
    else if (n_p1_pos > 0)
        case_id = 1;
    else
        case_id = 2;

    rep = fopen("Result/BR2_B3A/log/report.txt", "w");
    if (rep) {
        fprintf(rep, "BR2-B.3A DEM Region & Stress Audit (OBSERVE ONLY)\n\n");
        fprintf(rep, "Fn convention (bond_force.c):\n");
        fprintf(rep, "  Fn = kn * (L - L0)\n");
        fprintf(rep, "  Fn > 0  => extension > 0  => TENSION\n");
        fprintf(rep, "  Fn < 0  => extension < 0  => COMPRESSION\n");
        fprintf(rep, "  Ft = bond_fs = 0 (no tangential spring)\n\n");

        fprintf(rep, "A1 Geometry (center band |x| < %.3f m):\n", CENTER_X);
        fprintf(rep, "  n_free_center = %d\n", st.n_free_center);
        fprintf(rep, "  n_FF_bonds_crossing_center_x = %d\n", st.n_ff_center);
        fprintf(rep, "  n_PF = %d  n_FF = %d\n\n", st.n_pf, st.n_ff);

        fprintf(rep, "A2 Bond Fn sign (plateau):\n");
        fprintf(rep, "  PF: + %d (%.1f%%)  - %d (%.1f%%)  0 %d\n",
                st.pf_pos, st.n_pf ? 100.0*st.pf_pos/st.n_pf : 0.0,
                st.pf_neg, st.n_pf ? 100.0*st.pf_neg/st.n_pf : 0.0, st.pf_zero);
        fprintf(rep, "  FF: + %d (%.1f%%)  - %d (%.1f%%)  0 %d\n\n",
                st.ff_pos, st.n_ff ? 100.0*st.ff_pos/st.n_ff : 0.0,
                st.ff_neg, st.n_ff ? 100.0*st.ff_neg/st.n_ff : 0.0, st.ff_zero);

        fprintf(rep, "A3 Love-Weber center (|x|<%.3f):\n", CENTER_X);
        fprintf(rep, "  n_free=%d  n(principal_max>0)=%d  n(syy>0)=%d\n",
                n_center, n_p1_pos, n_syy_pos);
        fprintf(rep, "  max(principal_max)=%.3e  max(syy)=%.3e\n\n", p1_max, syy_max);

        fprintf(rep, "Classification: Case %d\n", case_id);
        if (case_id == 1)
            fprintf(rep, "  DEM covers center AND center has tensile principal_max>0\n"
                         "  -> direction OK for BR3 Stress Field\n");
        else if (case_id == 2)
            fprintf(rep, "  DEM covers center BUT no center tensile principal\n"
                         "  -> check load path / kn ratio (no solver change yet)\n");
        else
            fprintf(rep, "  DEM does NOT cover center |x|<%.3f\n"
                         "  -> geometry design issue (flexible interlayer risk)\n",
                    CENTER_X);

        fprintf(rep, "\nSolver unchanged. VTK/CSV under Result/BR2_B3A/\n");
        fclose(rep);
    }

    printf("[BR2-B.3A] Case=%d free_center=%d p1_pos=%d -> Result/BR2_B3A/\n",
           case_id, st.n_free_center, n_p1_pos);

    free(sxx); free(syy); free(sxy); free(pmax); free(pmin); free(vm);
    free(g_tet_phys);
    prototype_finalize();
    return 0;
}
