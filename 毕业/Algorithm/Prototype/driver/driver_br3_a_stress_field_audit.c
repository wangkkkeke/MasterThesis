/*
 * BR3-A — Stress Field Audit (OBSERVE ONLY)
 *
 * A1 FEM tet stress VTU
 * A2 DEM Love-Weber stress VTU
 * A3 Interface sigma_n (diagnostic, not PASS/FAIL)
 * A4 Center tension CSV for BR3-B prep
 *
 * Solver frozen: SYNC / kn / kt=0 / wall / packing / dt
 * Result/BR3_A/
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

#define DT           1.0e-8
#define MAX_STEPS    600000
#define T_RAMP       4.0e-3
#define PRINT_EVERY  50000

static const int FEM_PHYSICAL_IDS[2] = {1, 3};

static double *g_x0, *g_y0, *g_z0;
static int *g_tet_phys;
static double g_E, g_nu, g_R;
static WallContact *g_top, *g_bot;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\BR3_A mkdir Result\\BR3_A");
    system("if not exist Result\\BR3_A\\vtk mkdir Result\\BR3_A\\vtk");
    system("if not exist Result\\BR3_A\\curve mkdir Result\\BR3_A\\curve");
    system("if not exist Result\\BR3_A\\interface mkdir Result\\BR3_A\\interface");
#else
    system("mkdir -p Result/BR3_A/vtk Result/BR3_A/curve Result/BR3_A/interface");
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

static double stress_normal(const double s[6], double nx, double ny, double nz)
{
    return s[0]*nx*nx + s[1]*ny*ny + s[2]*nz*nz
         + 2.0*(s[3]*nx*ny + s[4]*ny*nz + s[5]*nx*nz);
}

static void principals_2d(double sxx, double syy, double sxy,
                          double *p1, double *p3)
{
    double mid = 0.5 * (sxx + syy);
    double rad = sqrt(0.25 * (sxx - syy) * (sxx - syy) + sxy * sxy);
    *p1 = mid + rad;
    *p3 = mid - rad;
}

static double von_mises_voigt(const double s[6])
{
    double sxx=s[0], syy=s[1], szz=s[2], sxy=s[3], syz=s[4], sxz=s[5];
    return sqrt(0.5 * ((sxx-syy)*(sxx-syy) + (syy-szz)*(syy-szz) + (szz-sxx)*(szz-sxx)
                       + 6.0*(sxy*sxy + syz*syz + sxz*sxz)));
}

static int bond_is_pf(int b, int *pid, int *fid)
{
    int a = bond_sphereA[b], c = bond_sphereB[b];
    int ma = sphere_motion_mode[a], mb = sphere_motion_mode[c];
    if (ma == MOTION_PROXY && mb == MOTION_FREE) { *pid=a; *fid=c; return 1; }
    if (ma == MOTION_FREE && mb == MOTION_PROXY) { *pid=c; *fid=a; return 1; }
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

static void write_fem_stress_vtu(const char *path,
                                 const double *sxx, const double *syy, const double *sxy,
                                 const double *s1, const double *vm)
{
    int i, t;
    FILE *fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "# vtk DataFile Version 3.0\nBR3-A FEM stress\nASCII\n");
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
    fprintf(fp, "SCALARS sigma_yy double 1\nLOOKUP_TABLE default\n");
    for (t = 0; t < tet_num; ++t) fprintf(fp, "%.8e\n", syy[t]);
    fprintf(fp, "SCALARS sigma_xy double 1\nLOOKUP_TABLE default\n");
    for (t = 0; t < tet_num; ++t) fprintf(fp, "%.8e\n", sxy[t]);
    fprintf(fp, "SCALARS sigma_1 double 1\nLOOKUP_TABLE default\n");
    for (t = 0; t < tet_num; ++t) fprintf(fp, "%.8e\n", s1[t]);
    fprintf(fp, "SCALARS von_mises double 1\nLOOKUP_TABLE default\n");
    for (t = 0; t < tet_num; ++t) fprintf(fp, "%.8e\n", vm[t]);
    fclose(fp);
}

static void write_dem_stress_vtu(const char *path,
                                 const double *sxx, const double *syy, const double *sxy,
                                 const double *p1, const double *p3)
{
    int s, n = 0;
    FILE *fp = fopen(path, "w");
    if (!fp) return;
    for (s = 0; s < sphere_num; ++s)
        if (sphere_motion_mode[s] == MOTION_FREE) n++;
    fprintf(fp, "# vtk DataFile Version 3.0\nBR3-A DEM Love-Weber stress\nASCII\n");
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
    fclose(fp);
}

/* Combined: FEM tets + DEM free points as vertices, shared principal_1 field name. */
static void write_combined_vtu(const char *path,
                               const double *fs1,
                               const double *dp1)
{
    int i, t, s, nfree = 0, npts, ncells, off;
    FILE *fp = fopen(path, "w");
    if (!fp) return;
    for (s = 0; s < sphere_num; ++s)
        if (sphere_motion_mode[s] == MOTION_FREE) nfree++;
    npts = node_num + nfree;
    ncells = tet_num + nfree;
    fprintf(fp, "# vtk DataFile Version 3.0\nBR3-A combined sigma_1\nASCII\n");
    fprintf(fp, "DATASET UNSTRUCTURED_GRID\nPOINTS %d double\n", npts);
    for (i = 0; i < node_num; ++i)
        fprintf(fp, "%.8e %.8e %.8e\n", node_x[i], node_y[i], node_z[i]);
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        fprintf(fp, "%.8e %.8e %.8e\n", sphere_x[s], sphere_y[s], sphere_z[s]);
    }
    fprintf(fp, "CELLS %d %d\n", ncells, tet_num * 5 + nfree * 2);
    for (t = 0; t < tet_num; ++t)
        fprintf(fp, "4 %d %d %d %d\n",
                tet_node1[t], tet_node2[t], tet_node3[t], tet_node4[t]);
    off = node_num;
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        fprintf(fp, "1 %d\n", off++);
    }
    fprintf(fp, "CELL_TYPES %d\n", ncells);
    for (t = 0; t < tet_num; ++t) fprintf(fp, "10\n");
    for (s = 0; s < nfree; ++s) fprintf(fp, "1\n");
    fprintf(fp, "CELL_DATA %d\nSCALARS sigma_1 double 1\nLOOKUP_TABLE default\n", ncells);
    for (t = 0; t < tet_num; ++t) fprintf(fp, "%.8e\n", fs1[t]);
    for (s = 0; s < sphere_num; ++s)
        if (sphere_motion_mode[s] == MOTION_FREE) fprintf(fp, "%.8e\n", dp1[s]);
    fprintf(fp, "SCALARS domain_tag int 1\nLOOKUP_TABLE default\n");
    for (t = 0; t < tet_num; ++t) fprintf(fp, "0\n"); /* FEM */
    for (s = 0; s < nfree; ++s) fprintf(fp, "1\n");   /* DEM */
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
    int i, step, fail_loadpath = 0, t, s, b, pid, fid;
    double stress[6], p1, p3;
    double *fsxx, *fsyy, *fsxy, *fs1, *fvm;
    double *dsxx, *dsyy, *dsxy, *dp1, *dp3;
    FILE *fcen, *fif, *rep;
    double fem_sum = 0.0, fem_max = -1.0e300;
    double dem_sum = 0.0, dem_max = -1.0e300;
    int n_fem_c = 0, n_dem_c = 0, n_dem_tens = 0, n_fem_tens = 0;
    int n_pf = 0, n_sign_ok = 0, n_oom = 0, case_id;
    double jump_sum = 0.0, jump_max = 0.0, sn_f, sn_d, jr, dx, dy, dz, L, nx, ny, nz;
    double cx_tet, cy_tet;

    printf("[BR3-A] Stress Field Audit (OBSERVE ONLY, SYNC)\n");
    ensure_dirs();
    g_E = E; g_nu = nu; g_R = R;

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0) return 1;
    g_tet_phys = (int *)malloc(sizeof(int) * 32768);
    if (!g_tet_phys) { prototype_finalize(); return 1; }
    if (mesh_import_gmsh("gmsh/brazilian/disk_br1.msh", FEM_PHYSICAL_IDS, 2, g_tet_phys) != 0) {
        prototype_finalize(); return 1;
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
    proto_bond_rcut = SPACING * 1.42;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * R;
    proto_sphere_mass = mass;

    if (gen_strip_spheres(RD, R, SPACING, mass) != 0) { prototype_finalize(); return 1; }
    {
        int nt = 0, nb = 0;
        const double skip = 1.0e-6 * R;
        if (dem_boundary_complete(disc_profile, (void *)&sign_pos, -1, -x_half, x_half,
                0.5*SPACING, R, mass, skip, &nt) != 0
            || dem_boundary_complete(disc_profile, (void *)&sign_neg, +1, -x_half, x_half,
                0.5*SPACING, R, mass, skip, &nb) != 0) {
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

    for (step = 0; step <= (fail_loadpath ? -1 : MAX_STEPS); ++step) {
        run_sync_step(dem_damp);
        if (step % PRINT_EVERY == 0)
            printf("[BR3-A] step=%d t=%.3e\n", step, proto_time);
        proto_time += proto_dt;
    }

    fsxx = (double *)calloc((size_t)tet_num, sizeof(double));
    fsyy = (double *)calloc((size_t)tet_num, sizeof(double));
    fsxy = (double *)calloc((size_t)tet_num, sizeof(double));
    fs1  = (double *)calloc((size_t)tet_num, sizeof(double));
    fvm  = (double *)calloc((size_t)tet_num, sizeof(double));
    dsxx = (double *)calloc((size_t)sphere_num, sizeof(double));
    dsyy = (double *)calloc((size_t)sphere_num, sizeof(double));
    dsxy = (double *)calloc((size_t)sphere_num, sizeof(double));
    dp1  = (double *)calloc((size_t)sphere_num, sizeof(double));
    dp3  = (double *)calloc((size_t)sphere_num, sizeof(double));
    if (!fsxx || !fsyy || !fsxy || !fs1 || !fvm || !dsxx || !dsyy || !dsxy || !dp1 || !dp3) {
        prototype_finalize(); return 1;
    }

    for (t = 0; t < tet_num; ++t) {
        if (tet_stress_voigt(t, stress) != 0) continue;
        fsxx[t] = stress[0];
        fsyy[t] = stress[1];
        fsxy[t] = stress[3];
        principals_2d(fsxx[t], fsyy[t], fsxy[t], &p1, &p3);
        fs1[t] = p1;
        fvm[t] = von_mises_voigt(stress);

        cx_tet = 0.25 * (g_x0[tet_node1[t]] + g_x0[tet_node2[t]]
                       + g_x0[tet_node3[t]] + g_x0[tet_node4[t]]);
        cy_tet = 0.25 * (g_y0[tet_node1[t]] + g_y0[tet_node2[t]]
                       + g_y0[tet_node3[t]] + g_y0[tet_node4[t]]);
        if (fabs(cx_tet) < cx && fabs(cy_tet) < cy) {
            fem_sum += p1;
            if (p1 > fem_max) fem_max = p1;
            n_fem_c++;
            if (p1 > 0.0) n_fem_tens++;
        }
    }

    love_weber(dsxx, dsyy, dsxy, dp1, dp3);
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        if (fabs(sphere_x[s]) < cx && fabs(sphere_y[s]) < cy) {
            dem_sum += dp1[s];
            if (dp1[s] > dem_max) dem_max = dp1[s];
            n_dem_c++;
            if (dp1[s] > 0.0) n_dem_tens++;
        }
    }

    write_fem_stress_vtu("Result/BR3_A/vtk/fem_stress.vtk", fsxx, fsyy, fsxy, fs1, fvm);
    write_dem_stress_vtu("Result/BR3_A/vtk/dem_stress.vtk", dsxx, dsyy, dsxy, dp1, dp3);
    write_combined_vtu("Result/BR3_A/vtk/combined_stress.vtk", fs1, dp1);

    fcen = fopen("Result/BR3_A/curve/center_tension.csv", "w");
    if (fcen) {
        fprintf(fcen, "domain,n,mean_sigma_1,max_sigma_1,n_tensile\n");
        fprintf(fcen, "FEM,%d,%.8e,%.8e,%d\n",
                n_fem_c, n_fem_c ? fem_sum / n_fem_c : 0.0, n_fem_c ? fem_max : 0.0, n_fem_tens);
        fprintf(fcen, "DEM,%d,%.8e,%.8e,%d\n",
                n_dem_c, n_dem_c ? dem_sum / n_dem_c : 0.0, n_dem_c ? dem_max : 0.0, n_dem_tens);
        fclose(fcen);
    }

    fif = fopen("Result/BR3_A/interface/interface_stress.csv", "w");
    if (fif) fprintf(fif, "PF_id,x,y,sigma_n_fem,sigma_n_dem,jump_ratio,sign_ok\n");
    for (b = 0; b < bond_num; ++b) {
        int sok;
        if (bond_active[b] != BOND_ACTIVE || !bond_is_pf(b, &pid, &fid)) continue;
        t = sphere_hostTet[pid];
        if (tet_stress_voigt(t, stress) != 0) continue;
        dx = sphere_x[fid] - sphere_x[pid];
        dy = sphere_y[fid] - sphere_y[pid];
        dz = sphere_z[fid] - sphere_z[pid];
        L = sqrt(dx*dx+dy*dy+dz*dz);
        if (L < 1.0e-30) continue;
        nx = dx/L; ny = dy/L; nz = dz/L;
        sn_f = stress_normal(stress, nx, ny, nz);
        /* DEM-side continuum equivalent normal on Free particle */
        sn_d = dsxx[fid]*nx*nx + dsyy[fid]*ny*ny + 2.0*dsxy[fid]*nx*ny;
        jr = fabs(sn_f - sn_d) / (fabs(sn_f) + 1.0e-30);
        sok = (fabs(sn_f) > 1.0e6 && sn_f * sn_d > 0.0) ? 1 : 0;
        n_pf++;
        jump_sum += jr;
        if (jr > jump_max) jump_max = jr;
        if (fabs(sn_f) > 1.0e6) {
            if (sok) n_sign_ok++;
            if (jr > 10.0) n_oom++;
        }
        if (fif)
            fprintf(fif, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%d\n",
                    b, 0.5*(sphere_x[pid]+sphere_x[fid]),
                    0.5*(sphere_y[pid]+sphere_y[fid]),
                    sn_f, sn_d, jr, sok);
    }
    if (fif) fclose(fif);

    if (n_dem_tens < 1)
        case_id = 3;
    else if (n_pf > 0 && (jump_sum / n_pf) > 50.0 && n_oom > n_pf / 2)
        case_id = 2;
    else
        case_id = 1;

    rep = fopen("Result/BR3_A/report.txt", "w");
    if (rep) {
        fprintf(rep, "BR3-A Stress Field Audit (OBSERVE ONLY)\n\n");
        fprintf(rep, "A4 Center (|x|,|y| < 0.1 Rd):\n");
        fprintf(rep, "  FEM: n=%d mean(s1)=%.3e max=%.3e tensile=%d\n",
                n_fem_c, n_fem_c ? fem_sum/n_fem_c : 0.0, n_fem_c ? fem_max : 0.0, n_fem_tens);
        fprintf(rep, "  DEM: n=%d mean(s1)=%.3e max=%.3e tensile=%d\n\n",
                n_dem_c, n_dem_c ? dem_sum/n_dem_c : 0.0, n_dem_c ? dem_max : 0.0, n_dem_tens);
        fprintf(rep, "A3 Interface (diagnostic; not PASS/FAIL):\n");
        fprintf(rep, "  n_PF=%d  jump mean=%.3f max=%.3f\n",
                n_pf, n_pf ? jump_sum/n_pf : 0.0, jump_max);
        fprintf(rep, "  note: compares FEM n.sigma.n vs DEM Love-Weber n.sigma.n\n");
        fprintf(rep, "        (scale mismatch expected; see BR2-B.2)\n\n");
        fprintf(rep, "Classification: Case %d\n", case_id);
        if (case_id == 1)
            fprintf(rep, "  Center DEM tension present; interface not flagged as anomaly.\n"
                         "  -> OK to enter BR3-B Brazilian analytic comparison.\n");
        else if (case_id == 2)
            fprintf(rep, "  Center tension present but interface jump extreme.\n"
                         "  -> review interface model (not kn/packing yet).\n");
        else
            fprintf(rep, "  No DEM center tensile principal_1.\n"
                         "  -> revisit DEM region / load path.\n");
        fprintf(rep, "\nVTK: Result/BR3_A/vtk/\nSolver unchanged.\n");
        fclose(rep);
    }

    printf("[BR3-A] Case=%d DEM_center_tensile=%d -> Result/BR3_A/\n",
           case_id, n_dem_tens);

    free(fsxx); free(fsyy); free(fsxy); free(fs1); free(fvm);
    free(dsxx); free(dsyy); free(dsxy); free(dp1); free(dp3);
    free(g_tet_phys); free(g_x0); free(g_y0); free(g_z0);
    prototype_finalize();
    return 0;
}
