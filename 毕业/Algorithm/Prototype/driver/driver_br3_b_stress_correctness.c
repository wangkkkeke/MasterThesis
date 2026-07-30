/*
 * BR3-B — Stress Correctness Observer (OBSERVE ONLY)
 *
 * Phase A: Pure FEM (physical IDs 1,2,3) — full disk baseline
 * Phase B: Coupling SYNC (IDs 1,3) — DEM Love-Weber vs analytic
 *
 * Hard metrics:
 *   1) Center tensile compare (analytic / pure FEM / coupling DEM)
 *   2) Principal direction VTK
 *   3) sigma_xx profile along y≈0
 *
 * Solver frozen: SYNC / kn / kt=0 / wall / packing / dt
 * Result/BR3_B/
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifndef NAN
#define NAN (0.0 / 0.0)
#endif

#include "proto_api.h"
#include "fem_setup.h"
#include "mesh_import.h"
#include "contact_wall.h"
#include "dem_boundary_completion.h"
#include "coupling_step.h"

#define RD          0.050
#define DIAMETER    (2.0 * RD)
#define THICKNESS   0.005
#define SPACING     0.005
#define BAND_HALF   0.0125
#define SPH_BUFFER  (2.0 * SPACING)
#define SPH_X_HALF  (BAND_HALF + SPH_BUFFER)
#define THETA_C_DEG 25.0
#define Y0_HALF     (0.5 * SPACING)

#define DT           1.0e-8
#define MAX_STEPS    600000
#define T_RAMP       4.0e-3
#define PRINT_EVERY  50000
#define VTK_EVERY    100000
#define VTK_EVERY    100000

static const int FEM_IDS_PURE[3] = {1, 2, 3};
static const int FEM_IDS_CPL[2]  = {1, 3};

static double *g_x0, *g_y0, *g_z0;
static int *g_tet_phys;
static double g_E, g_nu, g_R;
static WallContact *g_top, *g_bot;

typedef struct {
    double sxx_sum, sxx_max;
    double s1_sum, s1_max;
    int n;
} CenterStats;

typedef struct {
    double x, y, sxx;
    const char *source;
} ProfSamp;

static ProfSamp *g_prof = NULL;
static int g_prof_n = 0, g_prof_cap = 0;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\BR3_B mkdir Result\\BR3_B");
    system("if not exist Result\\BR3_B\\vtk mkdir Result\\BR3_B\\vtk");
    system("if not exist Result\\BR3_B\\vtk\\series mkdir Result\\BR3_B\\vtk\\series");
    system("if not exist Result\\BR3_B\\curve mkdir Result\\BR3_B\\curve");
#else
    system("mkdir -p Result/BR3_B/vtk/series Result/BR3_B/curve");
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

static void run_pure_fem_step(void)
{
    wall_contact_advance(g_top, proto_time);
    wall_contact_advance(g_bot, proto_time);
    clear_node_force();
    wall_contact_apply_to_fem(g_top);
    wall_contact_apply_to_fem(g_bot);
    fem_step();
}

static int build_B_tet(double x1, double y1, double z1,
                       double x2, double y2, double z2,
                       double x3, double y3, double z3,
                       double x4, double y4, double z4,
                       double B[6][12], double *Vol)
{
    double J[3][3], invJ[3][3], det;
    double bx[4], by[4], bz[4];
    int i, c0;

    J[0][0] = x2 - x1; J[0][1] = x3 - x1; J[0][2] = x4 - x1;
    J[1][0] = y2 - y1; J[1][1] = y3 - y1; J[1][2] = y4 - y1;
    J[2][0] = z2 - z1; J[2][1] = z3 - z1; J[2][2] = z4 - z1;

    det = J[0][0] * (J[1][1]*J[2][2] - J[1][2]*J[2][1])
        - J[0][1] * (J[1][0]*J[2][2] - J[1][2]*J[2][0])
        + J[0][2] * (J[1][0]*J[2][1] - J[1][1]*J[2][0]);
    if (fabs(det) < 1.0e-30) return -1;
    *Vol = fabs(det) / 6.0;

    invJ[0][0] = (J[1][1]*J[2][2] - J[1][2]*J[2][1]) / det;
    invJ[0][1] = (J[0][2]*J[2][1] - J[0][1]*J[2][2]) / det;
    invJ[0][2] = (J[0][1]*J[1][2] - J[0][2]*J[1][1]) / det;
    invJ[1][0] = (J[1][2]*J[2][0] - J[1][0]*J[2][2]) / det;
    invJ[1][1] = (J[0][0]*J[2][2] - J[0][2]*J[2][0]) / det;
    invJ[1][2] = (J[0][2]*J[1][0] - J[0][0]*J[1][2]) / det;
    invJ[2][0] = (J[1][0]*J[2][1] - J[1][1]*J[2][0]) / det;
    invJ[2][1] = (J[0][1]*J[2][0] - J[0][0]*J[2][1]) / det;
    invJ[2][2] = (J[0][0]*J[1][1] - J[0][1]*J[1][0]) / det;

    bx[0] = -(invJ[0][0]+invJ[1][0]+invJ[2][0]);
    by[0] = -(invJ[0][1]+invJ[1][1]+invJ[2][1]);
    bz[0] = -(invJ[0][2]+invJ[1][2]+invJ[2][2]);
    bx[1] = invJ[0][0]; by[1] = invJ[0][1]; bz[1] = invJ[0][2];
    bx[2] = invJ[1][0]; by[2] = invJ[1][1]; bz[2] = invJ[1][2];
    bx[3] = invJ[2][0]; by[3] = invJ[2][1]; bz[3] = invJ[2][2];

    for (i = 0; i < 6; ++i)
        for (c0 = 0; c0 < 12; ++c0) B[i][c0] = 0.0;
    for (i = 0; i < 4; ++i) {
        c0 = 3 * i;
        B[0][c0+0] = bx[i]; B[1][c0+1] = by[i]; B[2][c0+2] = bz[i];
        B[3][c0+0] = by[i]; B[3][c0+1] = bx[i];
        B[4][c0+0] = bz[i]; B[4][c0+2] = bx[i];
        B[5][c0+1] = bz[i]; B[5][c0+2] = by[i];
    }
    return 0;
}

static int tet_stress_voigt(int t, double stress[6])
{
    double B[6][12], Vol, C[6][6], ue[12], strain[6];
    int nid[4], i, j;
    double lam, mu;

    if (t < 0 || t >= tet_num) return -1;
    nid[0] = tet_node1[t]; nid[1] = tet_node2[t];
    nid[2] = tet_node3[t]; nid[3] = tet_node4[t];

    if (build_B_tet(g_x0[nid[0]], g_y0[nid[0]], g_z0[nid[0]],
                    g_x0[nid[1]], g_y0[nid[1]], g_z0[nid[1]],
                    g_x0[nid[2]], g_y0[nid[2]], g_z0[nid[2]],
                    g_x0[nid[3]], g_y0[nid[3]], g_z0[nid[3]], B, &Vol) != 0)
        return -1;

    lam = g_E * g_nu / ((1.0 + g_nu) * (1.0 - 2.0 * g_nu));
    mu = g_E / (2.0 * (1.0 + g_nu));
    for (i = 0; i < 6; ++i)
        for (j = 0; j < 6; ++j) C[i][j] = 0.0;
    C[0][0]=lam+2*mu; C[0][1]=lam; C[0][2]=lam;
    C[1][0]=lam; C[1][1]=lam+2*mu; C[1][2]=lam;
    C[2][0]=lam; C[2][1]=lam; C[2][2]=lam+2*mu;
    C[3][3]=mu; C[4][4]=mu; C[5][5]=mu;

    for (i = 0; i < 4; ++i) {
        ue[3*i+0] = node_x[nid[i]] - g_x0[nid[i]];
        ue[3*i+1] = node_y[nid[i]] - g_y0[nid[i]];
        ue[3*i+2] = node_z[nid[i]] - g_z0[nid[i]];
    }
    for (i = 0; i < 6; ++i) {
        strain[i] = 0.0;
        for (j = 0; j < 12; ++j) strain[i] += B[i][j] * ue[j];
    }
    for (i = 0; i < 6; ++i) {
        stress[i] = 0.0;
        for (j = 0; j < 6; ++j) stress[i] += C[i][j] * strain[j];
    }
    return 0;
}

static void principals_2d(double sxx, double syy, double sxy,
                          double *p1, double *p3)
{
    double mid = 0.5 * (sxx + syy);
    double rad = sqrt(0.25 * (sxx - syy) * (sxx - syy) + sxy * sxy);
    *p1 = mid + rad;
    *p3 = mid - rad;
}

static double principal_theta(double sxx, double syy, double sxy)
{
    return 0.5 * atan2(2.0 * sxy, sxx - syy);
}

static void center_stats_init(CenterStats *c)
{
    c->sxx_sum = 0.0;
    c->sxx_max = -1.0e300;
    c->s1_sum = 0.0;
    c->s1_max = -1.0e300;
    c->n = 0;
}

static void center_stats_add(CenterStats *c, double sxx, double s1)
{
    c->sxx_sum += sxx;
    c->s1_sum += s1;
    if (sxx > c->sxx_max) c->sxx_max = sxx;
    if (s1 > c->s1_max) c->s1_max = s1;
    c->n++;
}

static int prof_push(double x, double y, double sxx, const char *src)
{
    if (g_prof_n >= g_prof_cap) {
        int nc = g_prof_cap ? g_prof_cap * 2 : 4096;
        ProfSamp *p = (ProfSamp *)realloc(g_prof, sizeof(ProfSamp) * (size_t)nc);
        if (!p) return -1;
        g_prof = p;
        g_prof_cap = nc;
    }
    g_prof[g_prof_n].x = x;
    g_prof[g_prof_n].y = y;
    g_prof[g_prof_n].sxx = sxx;
    g_prof[g_prof_n].source = src;
    g_prof_n++;
    return 0;
}

static void love_weber(double *sxx, double *syy, double *sxy,
                       double *p1, double *p3)
{
    int s, b, a, c;
    double V, dx, dy, dz, L, nx, ny, nz, fn, mid, rad;

    V = (4.0 / 3.0) * M_PI * g_R * g_R * g_R;
    if (V < 1.0e-30) V = 1.0e-30;
    for (s = 0; s < sphere_num; ++s)
        sxx[s] = syy[s] = sxy[s] = p1[s] = p3[s] = 0.0;

    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b]; c = bond_sphereB[b];
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx*dx+dy*dy+dz*dz);
        if (L < 1.0e-30) continue;
        nx = dx/L; ny = dy/L; nz = dz/L;
        fn = bond_fn[b];
        (void)nz;
        if (sphere_motion_mode[a] == MOTION_FREE) {
            sxx[a] += (-fn*nx) * (-L*nx);
            syy[a] += (-fn*ny) * (-L*ny);
            sxy[a] += 0.5 * ((-fn*nx)*(-L*ny) + (-fn*ny)*(-L*nx));
        }
        if (sphere_motion_mode[c] == MOTION_FREE) {
            sxx[c] += (fn*nx) * (L*nx);
            syy[c] += (fn*ny) * (L*ny);
            sxy[c] += 0.5 * ((fn*nx)*(L*ny) + (fn*ny)*(L*nx));
        }
    }
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        sxx[s] /= V; syy[s] /= V; sxy[s] /= V;
        mid = 0.5 * (sxx[s] + syy[s]);
        rad = sqrt(0.25*(sxx[s]-syy[s])*(sxx[s]-syy[s]) + sxy[s]*sxy[s]);
        p1[s] = mid + rad;
        p3[s] = mid - rad;
    }
}

static void write_fem_stress_vtk(const char *path,
                                 const double *sxx, const double *syy, const double *sxy,
                                 const double *s1)
{
    int i, t;
    FILE *fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "# vtk DataFile Version 3.0\nBR3-B FEM stress\nASCII\n");
    fprintf(fp, "DATASET UNSTRUCTURED_GRID\nPOINTS %d double\n", node_num);
    for (i = 0; i < node_num; ++i)
        fprintf(fp, "%.8e %.8e %.8e\n", node_x[i], node_y[i], node_z[i]);
    fprintf(fp, "CELLS %d %d\n", tet_num, tet_num * 5);
    for (t = 0; t < tet_num; ++t)
        fprintf(fp, "4 %d %d %d %d\n",
                tet_node1[t], tet_node2[t], tet_node3[t], tet_node4[t]);
    fprintf(fp, "CELL_TYPES %d\n", tet_num);
    for (t = 0; t < tet_num; ++t) fprintf(fp, "10\n");
    fprintf(fp, "CELL_DATA %d\n", tet_num);
    fprintf(fp, "SCALARS sigma_xx double 1\nLOOKUP_TABLE default\n");
    for (t = 0; t < tet_num; ++t) fprintf(fp, "%.8e\n", sxx[t]);
    if (syy) {
        fprintf(fp, "SCALARS sigma_yy double 1\nLOOKUP_TABLE default\n");
        for (t = 0; t < tet_num; ++t) fprintf(fp, "%.8e\n", syy[t]);
    }
    if (sxy) {
        fprintf(fp, "SCALARS sigma_xy double 1\nLOOKUP_TABLE default\n");
        for (t = 0; t < tet_num; ++t) fprintf(fp, "%.8e\n", sxy[t]);
    }
    fprintf(fp, "SCALARS sigma_1 double 1\nLOOKUP_TABLE default\n");
    for (t = 0; t < tet_num; ++t) fprintf(fp, "%.8e\n", s1[t]);
    fclose(fp);
}

static void write_dem_stress_vtk(const char *path,
                                 const double *sxx, const double *syy, const double *sxy,
                                 const double *p1, const double *p3)
{
    int s, n = 0;
    FILE *fp = fopen(path, "w");
    if (!fp) return;
    for (s = 0; s < sphere_num; ++s)
        if (sphere_motion_mode[s] == MOTION_FREE) n++;
    fprintf(fp, "# vtk DataFile Version 3.0\nBR3-B DEM Love-Weber stress\nASCII\n");
    fprintf(fp, "DATASET POLYDATA\nPOINTS %d double\n", n);
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        fprintf(fp, "%.8e %.8e %.8e\n", sphere_x[s], sphere_y[s], sphere_z[s]);
    }
    fprintf(fp, "VERTICES %d %d\n", n, n * 2);
    {
        int k = 0;
        for (s = 0; s < sphere_num; ++s) {
            if (sphere_motion_mode[s] != MOTION_FREE) continue;
            fprintf(fp, "1 %d\n", k++);
        }
    }
    fprintf(fp, "POINT_DATA %d\n", n);
    fprintf(fp, "SCALARS sigma_xx double 1\nLOOKUP_TABLE default\n");
    for (s = 0; s < sphere_num; ++s)
        if (sphere_motion_mode[s] == MOTION_FREE) fprintf(fp, "%.8e\n", sxx[s]);
    fprintf(fp, "SCALARS sigma_yy double 1\nLOOKUP_TABLE default\n");
    for (s = 0; s < sphere_num; ++s)
        if (sphere_motion_mode[s] == MOTION_FREE) fprintf(fp, "%.8e\n", syy[s]);
    fprintf(fp, "SCALARS sigma_xy double 1\nLOOKUP_TABLE default\n");
    for (s = 0; s < sphere_num; ++s)
        if (sphere_motion_mode[s] == MOTION_FREE) fprintf(fp, "%.8e\n", sxy[s]);
    fprintf(fp, "SCALARS principal_1 double 1\nLOOKUP_TABLE default\n");
    for (s = 0; s < sphere_num; ++s)
        if (sphere_motion_mode[s] == MOTION_FREE) fprintf(fp, "%.8e\n", p1[s]);
    fprintf(fp, "SCALARS principal_3 double 1\nLOOKUP_TABLE default\n");
    for (s = 0; s < sphere_num; ++s)
        if (sphere_motion_mode[s] == MOTION_FREE) fprintf(fp, "%.8e\n", p3[s]);
    fprintf(fp, "SCALARS radius double 1\nLOOKUP_TABLE default\n");
    for (s = 0; s < sphere_num; ++s)
        if (sphere_motion_mode[s] == MOTION_FREE) fprintf(fp, "%.8e\n", sphere_radius[s]);
    fclose(fp);
}

/* FEM tet centroids + DEM free sphere points; VECTORS = max-principal direction. */
static void write_principal_direction_vtk(const char *path,
                                          const double *fsxx, const double *fsyy,
                                          const double *fsxy,
                                          const double *dsxx, const double *dsyy,
                                          const double *dsxy)
{
    int t, s, i, nfree = 0, npts;
    double scale = SPACING;
    FILE *fp = fopen(path, "w");
    if (!fp) return;
    for (s = 0; s < sphere_num; ++s)
        if (sphere_motion_mode[s] == MOTION_FREE) nfree++;
    npts = tet_num + nfree;
    fprintf(fp, "# vtk DataFile Version 3.0\nBR3-B principal direction\nASCII\n");
    fprintf(fp, "DATASET POLYDATA\nPOINTS %d double\n", npts);
    for (t = 0; t < tet_num; ++t) {
        double cx = 0.25 * (g_x0[tet_node1[t]] + g_x0[tet_node2[t]]
                          + g_x0[tet_node3[t]] + g_x0[tet_node4[t]]);
        double cy = 0.25 * (g_y0[tet_node1[t]] + g_y0[tet_node2[t]]
                          + g_y0[tet_node3[t]] + g_y0[tet_node4[t]]);
        double cz = 0.25 * (g_z0[tet_node1[t]] + g_z0[tet_node2[t]]
                          + g_z0[tet_node3[t]] + g_z0[tet_node4[t]]);
        fprintf(fp, "%.8e %.8e %.8e\n", cx, cy, cz);
    }
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        fprintf(fp, "%.8e %.8e %.8e\n", sphere_x[s], sphere_y[s], sphere_z[s]);
    }
    fprintf(fp, "VERTICES %d %d\n", npts, npts * 2);
    for (i = 0; i < npts; ++i) fprintf(fp, "1 %d\n", i);
    fprintf(fp, "POINT_DATA %d\n", npts);
    fprintf(fp, "VECTORS principal_dir double\n");
    for (t = 0; t < tet_num; ++t) {
        double th = principal_theta(fsxx[t], fsyy[t], fsxy[t]);
        fprintf(fp, "%.8e %.8e %.8e\n", scale * cos(th), scale * sin(th), 0.0);
    }
    for (s = 0; s < sphere_num; ++s) {
        double th;
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        th = principal_theta(dsxx[s], dsyy[s], dsxy[s]);
        fprintf(fp, "%.8e %.8e %.8e\n", scale * cos(th), scale * sin(th), 0.0);
    }
    fprintf(fp, "SCALARS domain_tag int 1\nLOOKUP_TABLE default\n");
    for (t = 0; t < tet_num; ++t) fprintf(fp, "0\n");
    for (s = 0; s < nfree; ++s) fprintf(fp, "1\n");
    fclose(fp);
}

static void free_ref_geo(void)
{
    free(g_tet_phys); g_tet_phys = NULL;
    free(g_x0); g_x0 = NULL;
    free(g_y0); g_y0 = NULL;
    free(g_z0); g_z0 = NULL;
}

static int alloc_ref_geo(void)
{
    int i;
    g_x0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    if (!g_x0 || !g_y0 || !g_z0) return -1;
    for (i = 0; i < node_num; ++i) {
        g_x0[i] = node_x[i]; g_y0[i] = node_y[i]; g_z0[i] = node_z[i];
    }
    return 0;
}

static void setup_walls(WallContact *top, WallContact *bottom,
                        double kn_wall, double x_half,
                        const double *sign_pos, const double *sign_neg)
{
    memset(top, 0, sizeof(*top));
    top->id = "Top"; top->normal_sign = -1;
    top->profile = disc_profile; top->profile_ctx = (void *)sign_pos;
    top->kn = kn_wall; top->disp_max = -1.0e-5; top->t_ramp = T_RAMP;
    top->x_lo = -x_half; top->x_hi = x_half;

    memset(bottom, 0, sizeof(*bottom));
    bottom->id = "Bottom"; bottom->normal_sign = 1;
    bottom->profile = disc_profile; bottom->profile_ctx = (void *)sign_neg;
    bottom->kn = kn_wall; bottom->disp_max = 0.0; bottom->t_ramp = T_RAMP;
    bottom->x_lo = -x_half; bottom->x_hi = x_half;

    wall_contact_reset(top);
    wall_contact_reset(bottom);
}

/*
 * Seat analytical wall onto specimen BEFORE ramp.
 * Gmsh nodes / DEM centers sit slightly inside the analytical circle;
 * with gap_tol=0 and only 10um travel, Pure FEM barely engages
 * (P_pure << P_cpl). Seat removes the geometric gap; ramp still +10um.
 *
 * Top ceiling: seat = max(surface_y - wall0)  -> lower wall to outer surface
 * Bottom floor: seat = min(surface_y - wall0) -> raise wall to outer surface
 */
static double seat_wall_to_fem(WallContact *w)
{
    int i, found = 0;
    double seat = (w->normal_sign < 0) ? -1.0e300 : 1.0e300;
    for (i = 0; i < node_num; ++i) {
        double x = node_x[i], y = node_y[i], z = node_z[i];
        double wall0, cand;
        if (x < w->x_lo || x > w->x_hi) continue;
        wall0 = (w->profile ? w->profile(x, z, w->profile_ctx) : 0.0) + w->y_ref;
        cand = y - wall0;
        if (w->normal_sign < 0) {
            if (cand > seat) { seat = cand; found = 1; }
        } else {
            if (cand < seat) { seat = cand; found = 1; }
        }
    }
    if (!found) return 0.0;
    w->y_ref += seat;
    /* Engage so pen>0 (contact_wall skips pen<=0 when gap_tol=0).
     * 1um << 10um ramp; removes brittle skip of Pure FEM loop. */
    if (w->normal_sign < 0)
        w->y_ref -= 1.0e-6;
    else
        w->y_ref += 1.0e-6;
    return seat;
}

static double seat_wall_to_dem(WallContact *w)
{
    int i, found = 0;
    double seat = (w->normal_sign < 0) ? -1.0e300 : 1.0e300;
    for (i = 0; i < sphere_num; ++i) {
        double x, y, z, R, wall0, surf, cand;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        x = sphere_x[i]; y = sphere_y[i]; z = sphere_z[i]; R = sphere_radius[i];
        if (x < w->x_lo || x > w->x_hi) continue;
        wall0 = (w->profile ? w->profile(x, z, w->profile_ctx) : 0.0) + w->y_ref;
        surf = (w->normal_sign < 0) ? (y + R) : (y - R);
        cand = surf - wall0;
        if (w->normal_sign < 0) {
            if (cand > seat) { seat = cand; found = 1; }
        } else {
            if (cand < seat) { seat = cand; found = 1; }
        }
    }
    if (!found) return 0.0;
    w->y_ref += seat;
    if (w->normal_sign < 0)
        w->y_ref -= 1.0e-6;
    else
        w->y_ref += 1.0e-6;
    return seat;
}

static double wall_P(const WallContact *w)
{
    return w->reaction_fem + w->reaction_dem;
}

static void write_center_csv(const char *path,
                             double P_pure, double P_cpl,
                             const CenterStats *pure,
                             const CenterStats *cpl_dem)
{
    double a_pure, a_cpl;
    FILE *fp = fopen(path, "w");
    if (!fp) return;
    a_pure = 2.0 * P_pure / (M_PI * DIAMETER * THICKNESS);
    a_cpl  = 2.0 * P_cpl  / (M_PI * DIAMETER * THICKNESS);
    fprintf(fp, "source,P,sigma_t_analytic,sigma_t_xx_mean,sigma_t_xx_max,"
                "sigma_1_mean,sigma_1_max,n_samples,ratio_xx_mean\n");
    fprintf(fp, "analytic_pure,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%d,%.8e\n",
            P_pure, a_pure, a_pure, a_pure, a_pure, a_pure, 1, 1.0);
    fprintf(fp, "analytic_cpl,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%d,%.8e\n",
            P_cpl, a_cpl, a_cpl, a_cpl, a_cpl, a_cpl, 1, 1.0);
    fprintf(fp, "pure_fem,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%d,%.8e\n",
            P_pure, a_pure,
            pure->n ? pure->sxx_sum / pure->n : NAN,
            pure->n ? pure->sxx_max : NAN,
            pure->n ? pure->s1_sum / pure->n : NAN,
            pure->n ? pure->s1_max : NAN,
            pure->n,
            (pure->n && fabs(a_pure) > 1.0e-30) ?
                (pure->sxx_sum / pure->n) / a_pure : NAN);
    fprintf(fp, "coupling_dem,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%d,%.8e\n",
            P_cpl, a_cpl,
            cpl_dem->n ? cpl_dem->sxx_sum / cpl_dem->n : NAN,
            cpl_dem->n ? cpl_dem->sxx_max : NAN,
            cpl_dem->n ? cpl_dem->s1_sum / cpl_dem->n : NAN,
            cpl_dem->n ? cpl_dem->s1_max : NAN,
            cpl_dem->n,
            (cpl_dem->n && fabs(a_cpl) > 1.0e-30) ?
                (cpl_dem->sxx_sum / cpl_dem->n) / a_cpl : NAN);
    fclose(fp);
}

static int prof_cmp(const void *a, const void *b)
{
    const ProfSamp *pa = (const ProfSamp *)a;
    const ProfSamp *pb = (const ProfSamp *)b;
    int c = strcmp(pa->source, pb->source);
    if (c != 0) return c;
    if (pa->x < pb->x) return -1;
    if (pa->x > pb->x) return 1;
    return 0;
}

static void write_profile_csv(const char *path)
{
    int i;
    FILE *fp = fopen(path, "w");
    if (!fp) return;
    if (g_prof_n > 1)
        qsort(g_prof, (size_t)g_prof_n, sizeof(ProfSamp), prof_cmp);
    fprintf(fp, "x,y,source,sigma_xx\n");
    for (i = 0; i < g_prof_n; ++i)
        fprintf(fp, "%.8e,%.8e,%s,%.8e\n",
                g_prof[i].x, g_prof[i].y, g_prof[i].source, g_prof[i].sxx);
    fclose(fp);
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
    const double cx = 0.1 * RD, cy = 0.1 * RD;

    WallContact top, bottom;
    int i, step, fail_loadpath, t, s;
    double stress[6], p1, p3, cx_tet, cy_tet;
    double *fsxx, *fsyy, *fsxy, *fs1;
    double *dsxx, *dsyy, *dsxy, *dp1, *dp3;
    double P_pure = 0.0, P_cpl = 0.0, sig_a, ratio;
    CenterStats st_pure, st_dem;
    FILE *rep;
    int soft_ok = 0;

    printf("[BR3-B] Stress Correctness Observer (OBSERVE ONLY)\n");
    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    g_E = E; g_nu = nu; g_R = R;
    center_stats_init(&st_pure);
    center_stats_init(&st_dem);

    /* ========== Phase A: Pure FEM (full disk) ========== */
    printf("[BR3-B] Phase A: Pure FEM (IDs 1,2,3)\n");
    if (prototype_initialize(16384, 32768, 0, 0) != 0) return 1;
    g_tet_phys = (int *)malloc(sizeof(int) * 32768);
    if (!g_tet_phys) { prototype_finalize(); return 1; }
    if (mesh_import_gmsh("gmsh/brazilian/disk_br1.msh", FEM_IDS_PURE, 3, g_tet_phys) != 0) {
        prototype_finalize(); return 1;
    }
    sphere_num = 0;
    bond_num = 0;
    if (alloc_ref_geo() != 0) { free_ref_geo(); prototype_finalize(); return 1; }

    setup_walls(&top, &bottom, kn_wall, x_half, &sign_pos, &sign_neg);
    {
        double seat_t, seat_b;
        seat_t = seat_wall_to_fem(&top);
        seat_b = seat_wall_to_fem(&bottom);
        printf("[BR3-B][A] wall seat FEM: top=%.3e bottom=%.3e\n", seat_t, seat_b);
    }
    top.gap_tol = bottom.gap_tol = 0.0;
    wall_contact_advance(&top, 0.0);
    wall_contact_advance(&bottom, 0.0);
    wall_contact_apply_to_fem(&top);
    wall_contact_apply_to_fem(&bottom);
    fail_loadpath = (top.contacts_fem < 1 || bottom.contacts_fem < 1) ? 1 : 0;
    clear_node_force();
    printf("[BR3-B][A] contacts after seat: top=%d bot=%d max_pen=%.3e (warn=%d)\n",
           top.contacts_fem, bottom.contacts_fem, top.max_pen_fem, fail_loadpath);
    /* Never skip Pure FEM loop: seating/engage is for loading, not a hard gate. */
    fail_loadpath = 0;

    fem_set_material(E, nu, rho);
    fem_set_damping(fem_damp);
    if (fem_setup_from_current_mesh() != 0) {
        free_ref_geo(); prototype_finalize(); return 1;
    }
    proto_dt = DT;
    proto_time = 0.0;
    g_top = &top;
    g_bot = &bottom;

    for (step = 0; step <= (fail_loadpath ? -1 : MAX_STEPS); ++step) {
        run_pure_fem_step();
        if (step % PRINT_EVERY == 0)
            printf("[BR3-B][A] step=%d t=%.3e P=%.3e contacts=%d\n",
                   step, proto_time, wall_P(&top), top.contacts_fem);
        if (step % VTK_EVERY == 0) {
            char path[256];
            int tt;
            double *sxx = (double *)malloc(sizeof(double) * (size_t)tet_num);
            double *s1v = (double *)malloc(sizeof(double) * (size_t)tet_num);
            if (sxx && s1v) {
                for (tt = 0; tt < tet_num; ++tt) {
                    double st6[6], pa, pb;
                    if (tet_stress_voigt(tt, st6) != 0) { sxx[tt]=0; s1v[tt]=0; continue; }
                    sxx[tt] = st6[0];
                    principals_2d(st6[0], st6[1], st6[3], &pa, &pb);
                    s1v[tt] = pa;
                }
                sprintf(path, "Result/BR3_B/vtk/series/pure_fem_step%06d.vtk", step);
                write_fem_stress_vtk(path, sxx, NULL, NULL, s1v);
            }
            free(sxx); free(s1v);
        }
        proto_time += proto_dt;
    }
    P_pure = wall_P(&top);

    fsxx = (double *)calloc((size_t)tet_num, sizeof(double));
    fsyy = (double *)calloc((size_t)tet_num, sizeof(double));
    fsxy = (double *)calloc((size_t)tet_num, sizeof(double));
    fs1  = (double *)calloc((size_t)tet_num, sizeof(double));
    if (!fsxx || !fsyy || !fsxy || !fs1) {
        free(fsxx); free(fsyy); free(fsxy); free(fs1);
        free_ref_geo(); prototype_finalize(); return 1;
    }
    for (t = 0; t < tet_num; ++t) {
        if (tet_stress_voigt(t, stress) != 0) continue;
        fsxx[t] = stress[0];
        fsyy[t] = stress[1];
        fsxy[t] = stress[3];
        principals_2d(fsxx[t], fsyy[t], fsxy[t], &p1, &p3);
        fs1[t] = p1;
        cx_tet = 0.25 * (g_x0[tet_node1[t]] + g_x0[tet_node2[t]]
                       + g_x0[tet_node3[t]] + g_x0[tet_node4[t]]);
        cy_tet = 0.25 * (g_y0[tet_node1[t]] + g_y0[tet_node2[t]]
                       + g_y0[tet_node3[t]] + g_y0[tet_node4[t]]);
        if (fabs(cx_tet) < cx && fabs(cy_tet) < cy)
            center_stats_add(&st_pure, fsxx[t], p1);
        if (fabs(cy_tet) < Y0_HALF)
            prof_push(cx_tet, cy_tet, fsxx[t], "pure_fem");
    }
    write_fem_stress_vtk("Result/BR3_B/vtk/pure_fem_sigma_xx.vtk",
                         fsxx, NULL, NULL, fs1);
    free(fsxx); free(fsyy); free(fsxy); free(fs1);
    free_ref_geo();
    prototype_finalize();
    printf("[BR3-B] Phase A done: P_pure=%.6e n_center=%d\n", P_pure, st_pure.n);

    /* ========== Phase B: Coupling (SYNC, IDs 1,3) ========== */
    printf("[BR3-B] Phase B: Coupling SYNC (IDs 1,3)\n");
    if (prototype_initialize(16384, 32768, 32768, 262144) != 0) return 1;
    g_tet_phys = (int *)malloc(sizeof(int) * 32768);
    if (!g_tet_phys) { prototype_finalize(); return 1; }
    if (mesh_import_gmsh("gmsh/brazilian/disk_br1.msh", FEM_IDS_CPL, 2, g_tet_phys) != 0) {
        prototype_finalize(); return 1;
    }
    if (alloc_ref_geo() != 0) { free_ref_geo(); prototype_finalize(); return 1; }

    proto_sphere_radius = R;
    proto_pack_spacing = SPACING;
    proto_bond_rcut = SPACING * 1.42;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * R;
    proto_sphere_mass = mass;

    if (gen_strip_spheres(RD, R, SPACING, mass) != 0) {
        free_ref_geo(); prototype_finalize(); return 1;
    }
    {
        int nt = 0, nb = 0;
        const double skip = 1.0e-6 * R;
        if (dem_boundary_complete(disc_profile, (void *)&sign_pos, -1, -x_half, x_half,
                0.5*SPACING, R, mass, skip, &nt) != 0
            || dem_boundary_complete(disc_profile, (void *)&sign_neg, +1, -x_half, x_half,
                0.5*SPACING, R, mass, skip, &nb) != 0) {
            free_ref_geo(); prototype_finalize(); return 1;
        }
    }
    if (sphere_find_host_tet() != 0) { free_ref_geo(); prototype_finalize(); return 1; }
    sphere_classify();

    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) {
        free_ref_geo(); prototype_finalize(); return 1;
    }
    set_bond_kn_all(kn_bond);

    setup_walls(&top, &bottom, kn_wall, x_half, &sign_pos, &sign_neg);
    {
        double seat_td, seat_bd;
        /* Coupling: strip top/bottom contact is DEM — seat to Free sphere surface once. */
        seat_td = seat_wall_to_dem(&top);
        seat_bd = seat_wall_to_dem(&bottom);
        printf("[BR3-B][B] wall seat DEM: top=%.3e bot=%.3e\n", seat_td, seat_bd);
    }
    top.gap_tol = bottom.gap_tol = 0.0;
    wall_contact_advance(&top, 0.0);
    wall_contact_advance(&bottom, 0.0);
    wall_contact_apply_to_fem(&top);
    wall_contact_apply_to_dem(&top);
    wall_contact_apply_to_fem(&bottom);
    wall_contact_apply_to_dem(&bottom);
    fail_loadpath = (top.contacts_fem + top.contacts_dem < 1 ||
                     bottom.contacts_fem + bottom.contacts_dem < 1) ? 1 : 0;
    clear_node_force();
    for (i = 0; i < sphere_num; ++i) sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;
    printf("[BR3-B][B] contacts after seat: top_fem=%d top_dem=%d max_pen=%.3e (warn=%d)\n",
           top.contacts_fem, top.contacts_dem, top.max_pen_dem > top.max_pen_fem ?
           top.max_pen_dem : top.max_pen_fem, fail_loadpath);
    fail_loadpath = 0;

    fem_set_material(E, nu, rho);
    fem_set_damping(fem_damp);
    if (fem_setup_from_current_mesh() != 0) {
        free_ref_geo(); prototype_finalize(); return 1;
    }
    proto_dt = DT;
    proto_time = 0.0;
    coupling_set_time_mode(COUPLING_TIME_SYNC);
    g_top = &top;
    g_bot = &bottom;

    for (step = 0; step <= (fail_loadpath ? -1 : MAX_STEPS); ++step) {
        run_sync_step(dem_damp);
        if (step % PRINT_EVERY == 0)
            printf("[BR3-B][B] step=%d t=%.3e P=%.3e (fem=%.3e dem=%.3e)\n",
                   step, proto_time, wall_P(&top), top.reaction_fem, top.reaction_dem);
        if (step % VTK_EVERY == 0) {
            char pd[256], pf[256];
            double *sxx, *syy, *sxy, *p1a, *p3a;
            sxx = (double *)calloc((size_t)sphere_num, sizeof(double));
            syy = (double *)calloc((size_t)sphere_num, sizeof(double));
            sxy = (double *)calloc((size_t)sphere_num, sizeof(double));
            p1a = (double *)calloc((size_t)sphere_num, sizeof(double));
            p3a = (double *)calloc((size_t)sphere_num, sizeof(double));
            if (sxx && syy && sxy && p1a && p3a) {
                love_weber(sxx, syy, sxy, p1a, p3a);
                sprintf(pd, "Result/BR3_B/vtk/series/cpl_dem_step%06d.vtk", step);
                write_dem_stress_vtk(pd, sxx, syy, sxy, p1a, p3a);
            }
            free(sxx); free(syy); free(sxy); free(p1a); free(p3a);
            {
                int tt;
                double *fx = (double *)malloc(sizeof(double) * (size_t)tet_num);
                double *f1 = (double *)malloc(sizeof(double) * (size_t)tet_num);
                if (fx && f1) {
                    for (tt = 0; tt < tet_num; ++tt) {
                        double st6[6], pa, pb;
                        if (tet_stress_voigt(tt, st6) != 0) { fx[tt]=0; f1[tt]=0; continue; }
                        fx[tt] = st6[0];
                        principals_2d(st6[0], st6[1], st6[3], &pa, &pb);
                        f1[tt] = pa;
                    }
                    sprintf(pf, "Result/BR3_B/vtk/series/cpl_fem_step%06d.vtk", step);
                    write_fem_stress_vtk(pf, fx, NULL, NULL, f1);
                }
                free(fx); free(f1);
            }
        }
        proto_time += proto_dt;
    }
    P_cpl = wall_P(&top);

    fsxx = (double *)calloc((size_t)tet_num, sizeof(double));
    fsyy = (double *)calloc((size_t)tet_num, sizeof(double));
    fsxy = (double *)calloc((size_t)tet_num, sizeof(double));
    fs1  = (double *)calloc((size_t)tet_num, sizeof(double));
    dsxx = (double *)calloc((size_t)sphere_num, sizeof(double));
    dsyy = (double *)calloc((size_t)sphere_num, sizeof(double));
    dsxy = (double *)calloc((size_t)sphere_num, sizeof(double));
    dp1  = (double *)calloc((size_t)sphere_num, sizeof(double));
    dp3  = (double *)calloc((size_t)sphere_num, sizeof(double));
    if (!fsxx || !fsyy || !fsxy || !fs1 || !dsxx || !dsyy || !dsxy || !dp1 || !dp3) {
        free(fsxx); free(fsyy); free(fsxy); free(fs1);
        free(dsxx); free(dsyy); free(dsxy); free(dp1); free(dp3);
        free_ref_geo(); prototype_finalize(); return 1;
    }

    for (t = 0; t < tet_num; ++t) {
        if (tet_stress_voigt(t, stress) != 0) continue;
        fsxx[t] = stress[0];
        fsyy[t] = stress[1];
        fsxy[t] = stress[3];
        principals_2d(fsxx[t], fsyy[t], fsxy[t], &p1, &p3);
        fs1[t] = p1;
        cx_tet = 0.25 * (g_x0[tet_node1[t]] + g_x0[tet_node2[t]]
                       + g_x0[tet_node3[t]] + g_x0[tet_node4[t]]);
        cy_tet = 0.25 * (g_y0[tet_node1[t]] + g_y0[tet_node2[t]]
                       + g_y0[tet_node3[t]] + g_y0[tet_node4[t]]);
        if (fabs(cy_tet) < Y0_HALF)
            prof_push(cx_tet, cy_tet, fsxx[t], "coupling_fem");
    }

    love_weber(dsxx, dsyy, dsxy, dp1, dp3);
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        if (fabs(sphere_x[s]) < cx && fabs(sphere_y[s]) < cy)
            center_stats_add(&st_dem, dsxx[s], dp1[s]);
        if (fabs(sphere_y[s]) < Y0_HALF)
            prof_push(sphere_x[s], sphere_y[s], dsxx[s], "coupling_dem");
    }

    write_fem_stress_vtk("Result/BR3_B/vtk/coupling_fem_stress.vtk",
                         fsxx, fsyy, fsxy, fs1);
    write_dem_stress_vtk("Result/BR3_B/vtk/coupling_dem_stress.vtk",
                         dsxx, dsyy, dsxy, dp1, dp3);
    write_principal_direction_vtk("Result/BR3_B/vtk/principal_direction.vtk",
                                  fsxx, fsyy, fsxy, dsxx, dsyy, dsxy);

    write_center_csv("Result/BR3_B/curve/center_tension_compare.csv",
                     P_pure, P_cpl, &st_pure, &st_dem);
    write_profile_csv("Result/BR3_B/curve/sigma_xx_profile_y0.csv");

    sig_a = 2.0 * P_cpl / (M_PI * DIAMETER * THICKNESS);
    {
        double dem_sxx = st_dem.n ? st_dem.sxx_sum / st_dem.n : 0.0;
        double dem_s1  = st_dem.n ? st_dem.s1_sum / st_dem.n : 0.0;
        double a_pure = 2.0 * P_pure / (M_PI * DIAMETER * THICKNESS);
        double ref = (fabs(sig_a) > 1.0e-30) ? fabs(sig_a) : 1.0;
        int tens = (dem_sxx > 0.0 || dem_s1 > 0.0) ? 1 : 0;
        double mag = (fabs(dem_s1) > fabs(dem_sxx)) ? fabs(dem_s1) : fabs(dem_sxx);
        ratio = mag / ref;
        soft_ok = (tens && ratio > 0.0 && ratio < 10.0 &&
                   P_pure > 0.1 * P_cpl && P_pure < 10.0 * P_cpl) ? 1 : 0;
        (void)a_pure;
    }

    rep = fopen("Result/BR3_B/report.txt", "w");
    if (rep) {
        fprintf(rep, "BR3-B Stress Correctness Observer (OBSERVE ONLY) — closed loop\n\n");
        fprintf(rep, "P definition (SAME for both phases):\n");
        fprintf(rep, "  P = wall_top.reaction_fem + wall_top.reaction_dem\n");
        fprintf(rep, "  Analytic uses EACH source's own P: sigma_t=2P/(pi*D*t)\n\n");
        fprintf(rep, "Wall seating (fixes P_pure<<P_cpl geometric gap):\n");
        fprintf(rep, "  Pure FEM: seat wall onto FEM nodes before ramp\n");
        fprintf(rep, "  Coupling: seat wall onto DEM Free sphere surface before ramp\n");
        fprintf(rep, "  Then same disp_max=-10um, gap_tol=0, kn, x_lo/x_hi.\n\n");
        fprintf(rep, "Loads (plateau):\n");
        fprintf(rep, "  P_pure = %.6e\n", P_pure);
        fprintf(rep, "  P_cpl  = %.6e  (fem=%.6e dem=%.6e)\n",
                P_cpl, top.reaction_fem, top.reaction_dem);
        fprintf(rep, "  P_pure/P_cpl = %.3f\n\n",
                (fabs(P_cpl) > 1.0e-30) ? P_pure / P_cpl : 0.0);
        fprintf(rep, "Analytic (own P):\n");
        fprintf(rep, "  sigma_t(P_pure)=%.6e  sigma_t(P_cpl)=%.6e\n\n",
                2.0 * P_pure / (M_PI * DIAMETER * THICKNESS), sig_a);
        fprintf(rep, "Center (|x|,|y| < 0.1 Rd):\n");
        fprintf(rep, "  Pure FEM:  n=%d mean(sxx)=%.3e max=%.3e mean(s1)=%.3e max=%.3e\n",
                st_pure.n,
                st_pure.n ? st_pure.sxx_sum/st_pure.n : 0.0,
                st_pure.n ? st_pure.sxx_max : 0.0,
                st_pure.n ? st_pure.s1_sum/st_pure.n : 0.0,
                st_pure.n ? st_pure.s1_max : 0.0);
        fprintf(rep, "  Coupling DEM: n=%d mean(sxx)=%.3e max=%.3e mean(s1)=%.3e max=%.3e\n\n",
                st_dem.n,
                st_dem.n ? st_dem.sxx_sum/st_dem.n : 0.0,
                st_dem.n ? st_dem.sxx_max : 0.0,
                st_dem.n ? st_dem.s1_sum/st_dem.n : 0.0,
                st_dem.n ? st_dem.s1_max : 0.0);
        fprintf(rep, "Soft diagnostic (NOT Brazilian PASS/FAIL):\n");
        if (soft_ok)
            fprintf(rep, "  Case OK: loads comparable + DEM tensile + OOM ok (ratio=%.3f).\n", ratio);
        else
            fprintf(rep, "  WARN: load mismatch and/or DEM stress OOM (ratio=%.3f).\n", ratio);
        fprintf(rep, "\nVTK notes (ParaView):\n");
        fprintf(rep, "  - DEM is points+radius (not mesh). Use Glyph: Sphere, Scale By radius.\n");
        fprintf(rep, "  - Time series: Result/BR3_B/vtk/series/*_step######.vtk (every %d steps).\n",
                VTK_EVERY);
        fprintf(rep, "  - File group: File->Open series folder, select *step*.vtk group.\n");
        fprintf(rep, "\nDo not claim Brazilian stress field correct yet.\n");
        fprintf(rep, "Outputs: Result/BR3_B/\nSolver unchanged (SYNC/kn/kt/wall/packing/dt).\n");
        fclose(rep);
    }

    printf("[BR3-B] soft=%s P_pure=%.3e P_cpl=%.3e -> Result/BR3_B/\n",
           soft_ok ? "OK" : "WARN", P_pure, P_cpl);

    free(fsxx); free(fsyy); free(fsxy); free(fs1);
    free(dsxx); free(dsyy); free(dsxy); free(dp1); free(dp3);
    free(g_prof); g_prof = NULL;
    free_ref_geo();
    prototype_finalize();
    return 0;
}
