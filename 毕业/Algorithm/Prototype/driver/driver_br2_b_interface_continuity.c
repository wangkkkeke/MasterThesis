/*
 * BR2-B.2 — Interface Traction Continuity (OBSERVE ONLY)
 * B1 timing: after proxy_update (BR2-B.1).
 * B2: PF traction t_n=Fn/A vs FEM n·σ·n (no absolute PASS threshold).
 * Solver unchanged. Result/BR2_B2/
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
#define LOG_EVERY    10000
#define PRINT_EVERY  50000
#define PASS1_DU     1.0e-10

static const int FEM_PHYSICAL_IDS[2] = {1, 3};

static double *g_x0, *g_y0, *g_z0;
static double *s_x0, *s_y0, *s_z0;
static int *g_tet_phys;
static double g_E, g_nu, g_R;
static WallContact *g_top, *g_bot;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\BR2_B2 mkdir Result\\BR2_B2");
    system("if not exist Result\\BR2_B2\\curve mkdir Result\\BR2_B2\\curve");
    system("if not exist Result\\BR2_B2\\vtk mkdir Result\\BR2_B2\\vtk");
    system("if not exist Result\\BR2_B2\\log mkdir Result\\BR2_B2\\log");
#else
    system("mkdir -p Result/BR2_B2/curve Result/BR2_B2/vtk Result/BR2_B2/log");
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

static double stress_normal(const double stress[6], double nx, double ny, double nz)
{
    double sxx = stress[0], syy = stress[1], szz = stress[2];
    double sxy = stress[3], syz = stress[4], sxz = stress[5];
    return sxx*nx*nx + syy*ny*ny + szz*nz*nz
         + 2.0*(sxy*nx*ny + syz*ny*nz + sxz*nx*nz);
}

static double bond_area(void)
{
    return M_PI * (2.0 * g_R) * (2.0 * g_R) / 4.0;
}

static int bond_is_pf(int b, int *pid, int *fid)
{
    int a = bond_sphereA[b], c = bond_sphereB[b];
    int ma = sphere_motion_mode[a], mb = sphere_motion_mode[c];
    if (ma == MOTION_PROXY && mb == MOTION_FREE) { *pid=a; *fid=c; return 1; }
    if (ma == MOTION_FREE && mb == MOTION_PROXY) { *pid=c; *fid=a; return 1; }
    return 0;
}

typedef struct {
    double max_du;
    double max_jump;
    double sum_jump;
    int n_jump;
    int n_pf_sign_ok, n_pf, n_pf_sig;
    int n_center_tensile;
    double center_fn_sum;
} BRow;

static void write_vtk_interface_force(const char *path)
{
    int b, pid, fid, n = 0, k;
    FILE *fp = fopen(path, "w");
    if (!fp) return;
    for (b = 0; b < bond_num; ++b)
        if (bond_active[b] == BOND_ACTIVE && bond_is_pf(b, &pid, &fid)) n++;
    fprintf(fp, "# vtk DataFile Version 3.0\nBR2-B PF interface force\nASCII\n");
    fprintf(fp, "DATASET UNSTRUCTURED_GRID\nPOINTS %d double\n", 2 * n);
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE || !bond_is_pf(b, &pid, &fid)) continue;
        fprintf(fp, "%.8e %.8e %.8e\n", sphere_x[pid], sphere_y[pid], sphere_z[pid]);
        fprintf(fp, "%.8e %.8e %.8e\n", sphere_x[fid], sphere_y[fid], sphere_z[fid]);
    }
    fprintf(fp, "CELLS %d %d\n", n, n * 3);
    for (k = 0; k < n; ++k)
        fprintf(fp, "2 %d %d\n", 2 * k, 2 * k + 1);
    fprintf(fp, "CELL_TYPES %d\n", n);
    for (k = 0; k < n; ++k) fprintf(fp, "3\n");
    fprintf(fp, "CELL_DATA %d\nSCALARS fn double 1\nLOOKUP_TABLE default\n", n);
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE || !bond_is_pf(b, &pid, &fid)) continue;
        fprintf(fp, "%.8e\n", bond_fn[b]);
    }
    fclose(fp);
}

static void write_vtk_dem_stress(const char *path)
{
    int s, b, a, c;
    double fn_max;
    FILE *fp = fopen(path, "w");
    int nfree = 0;
    if (!fp) return;
    for (s = 0; s < sphere_num; ++s)
        if (sphere_motion_mode[s] == MOTION_FREE) nfree++;
    fprintf(fp, "# vtk DataFile Version 3.0\nBR2-B DEM stress proxy\nASCII\n");
    fprintf(fp, "DATASET POLYDATA\nPOINTS %d double\n", nfree);
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        fprintf(fp, "%.8e %.8e %.8e\n", sphere_x[s], sphere_y[s], sphere_z[s]);
    }
    fprintf(fp, "POINT_DATA %d\nSCALARS sigma_fn double 1\nLOOKUP_TABLE default\n", nfree);
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        fn_max = 0.0;
        for (b = 0; b < bond_num; ++b) {
            if (bond_active[b] != BOND_ACTIVE) continue;
            a = bond_sphereA[b]; c = bond_sphereB[b];
            if (a != s && c != s) continue;
            if (fabs(bond_fn[b]) > fabs(fn_max)) fn_max = bond_fn[b];
        }
        fprintf(fp, "%.8e\n", fn_max / bond_area());
    }
    fclose(fp);
}

/* BR2-B.1: call immediately after proxy_update (same FEM time level). */
static double measure_b1_du(int step, FILE *fdisp)
{
    int s, t, n1i, n2i, n3i, n4i;
    double n1, n2, n3, n4, ux_i, uy_i, ux_p, uy_p, du;
    double max_du = 0.0;

    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_PROXY) continue;
        t = sphere_hostTet[s];
        if (t < 0) continue;
        n1i = tet_node1[t]; n2i = tet_node2[t];
        n3i = tet_node3[t]; n4i = tet_node4[t];
        n1 = sphere_N1[s]; n2 = sphere_N2[s];
        n3 = sphere_N3[s]; n4 = sphere_N4[s];
        shape_function_tet(n1,n2,n3,n4,
            node_x[n1i]-g_x0[n1i], node_x[n2i]-g_x0[n2i],
            node_x[n3i]-g_x0[n3i], node_x[n4i]-g_x0[n4i], &ux_i);
        shape_function_tet(n1,n2,n3,n4,
            node_y[n1i]-g_y0[n1i], node_y[n2i]-g_y0[n2i],
            node_y[n3i]-g_y0[n3i], node_y[n4i]-g_y0[n4i], &uy_i);
        ux_p = sphere_x[s] - s_x0[s];
        uy_p = sphere_y[s] - s_y0[s];
        du = sqrt((ux_p-ux_i)*(ux_p-ux_i) + (uy_p-uy_i)*(uy_p-uy_i));
        if (du > max_du) max_du = du;
        if (fdisp && step % LOG_EVERY == 0)
            fprintf(fdisp, "%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                    step, s, ux_i, ux_p, uy_i, uy_p, du);
    }
    return max_du;
}

static void audit_b2_b3(int step, FILE *ftrac, BRow *row)
{
    int b, pid, fid, t;
    double stress[6], A = bond_area();
    double dx, dy, dz, L, nx, ny, nz;
    double Fn, Ft, traction_n, traction_t;
    double sigma_fem_local, jr;

    row->n_pf = 0;
    row->n_pf_sign_ok = 0;
    row->n_pf_sig = 0;
    row->max_jump = 0.0;
    row->sum_jump = 0.0;
    row->n_jump = 0;
    row->n_center_tensile = 0;
    row->center_fn_sum = 0.0;

    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        if (!bond_is_pf(b, &pid, &fid)) continue;
        row->n_pf++;

        t = sphere_hostTet[pid];
        if (tet_stress_voigt(t, stress) != 0) continue;

        /* Interface normal: Proxy -> Free (into DEM crack zone). */
        dx = sphere_x[fid] - sphere_x[pid];
        dy = sphere_y[fid] - sphere_y[pid];
        dz = sphere_z[fid] - sphere_z[pid];
        L = sqrt(dx*dx+dy*dy+dz*dz);
        if (L < 1.0e-30) continue;
        nx = dx/L; ny = dy/L; nz = dz/L;

        Fn = bond_fn[b];
        Ft = bond_fs[b]; /* current model: always 0 */
        traction_n = Fn / A;
        traction_t = Ft / A;
        sigma_fem_local = stress_normal(stress, nx, ny, nz);

        jr = fabs(sigma_fem_local - traction_n) / (fabs(sigma_fem_local) + 1.0e-30);
        if (jr > row->max_jump) row->max_jump = jr;
        row->sum_jump += jr;
        row->n_jump++;

        if (fabs(sigma_fem_local) > 1.0e6) {
            row->n_pf_sig++;
            if (sigma_fem_local * traction_n > 0.0)
                row->n_pf_sign_ok++;
        }

        if (ftrac && step % LOG_EVERY == 0)
            fprintf(ftrac, "%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                    step, b, Fn, Ft, traction_n, traction_t, sigma_fem_local);

        if (fabs(sphere_x[fid]) < SPACING && fabs(sphere_y[fid]) < SPACING) {
            if (Fn > 0.0) {
                row->n_center_tensile++;
                row->center_fn_sum += Fn;
            }
        }
    }
}

/* Returns B1 max_du measured right after proxy_update. Solver order unchanged. */
static double run_sync_step(double dem_damp, int step, FILE *fdisp)
{
    double max_du;

    wall_contact_advance(g_top, proto_time);
    wall_contact_advance(g_bot, proto_time);
    sphere_clear_force();
    proxy_update();
    max_du = measure_b1_du(step, fdisp);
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
    return max_du;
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
    int i, step, fail_loadpath = 0, vtk_snaps = 0;
    FILE *fdisp, *ftrac, *rep;
    BRow last_plat = {0};
    int pass1 = 1;
    double sign_frac = 0.0, mean_jump = 0.0;

    printf("[BR2-B.2] Interface Traction Continuity (OBSERVE ONLY, SYNC)\n");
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

    s_x0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    s_y0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    s_z0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!s_x0 || !s_y0 || !s_z0) { prototype_finalize(); return 1; }
    for (i = 0; i < sphere_num; ++i) {
        s_x0[i] = sphere_x[i]; s_y0[i] = sphere_y[i]; s_z0[i] = sphere_z[i];
    }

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

    fdisp = fopen("Result/BR2_B2/curve/displacement_jump.csv", "w");
    ftrac = fopen("Result/BR2_B2/curve/interface_traction.csv", "w");
    if (!fdisp || !ftrac) { prototype_finalize(); return 1; }
    fprintf(fdisp, "step,proxy_id,ux_fem_interp,ux_proxy,uy_fem_interp,uy_proxy,du\n");
    fprintf(ftrac, "step,PF_id,Fn,Ft,traction_n,traction_t,sigma_fem_local\n");

    for (step = 0; step <= (fail_loadpath ? -1 : MAX_STEPS); ++step) {
        BRow row;

        row.max_du = run_sync_step(dem_damp, step, fdisp);
        audit_b2_b3(step, ftrac, &row);

        if (proto_time >= T_RAMP) last_plat = row;

        if (step % PRINT_EVERY == 0) {
            printf("[BR2-B.2] step=%d max_du=%.3e max_jump_tn=%.3e n_pf=%d center_tensile=%d\n",
                   step, row.max_du, row.max_jump, row.n_pf, row.n_center_tensile);
        }

        if (proto_time >= T_RAMP && vtk_snaps < 2 && step % (LOG_EVERY * 2) == 0) {
            char p1[128], p2[128];
            sprintf(p1, "Result/BR2_B2/vtk/interface_force_step%05d.vtk", step);
            sprintf(p2, "Result/BR2_B2/vtk/dem_stress_step%05d.vtk", step);
            write_vtk_interface_force(p1);
            write_vtk_dem_stress(p2);
            vtk_snaps++;
        }

        proto_time += proto_dt;
    }
    fclose(fdisp);
    fclose(ftrac);

    write_vtk_interface_force("Result/BR2_B2/vtk/interface_force.vtk");
    write_vtk_dem_stress("Result/BR2_B2/vtk/dem_stress.vtk");

    if (last_plat.max_du > PASS1_DU) pass1 = 0;
    sign_frac = (last_plat.n_pf_sig > 0) ?
        (double)last_plat.n_pf_sign_ok / (double)last_plat.n_pf_sig : 0.0;
    mean_jump = (last_plat.n_jump > 0) ?
        last_plat.sum_jump / (double)last_plat.n_jump : 0.0;

    rep = fopen("Result/BR2_B2/log/report.txt", "w");
    if (rep) {
        fprintf(rep, "BR2-B.2 Interface Traction Continuity (OBSERVE ONLY)\n");
        fprintf(rep, "B1 measure: after proxy_update. B2: t_n=Fn/A vs FEM n.sigma.n\n");
        fprintf(rep, "Note: bond_fs=Ft=0 (no tangential spring in current bond model).\n\n");
        fprintf(rep, "B1 Proxy kinematics: %s  max_du=%.3e (tol %.1e)\n",
                pass1 ? "PASS" : "FAIL", last_plat.max_du, PASS1_DU);
        fprintf(rep, "B2 Traction (diagnostic, no hard threshold):\n");
        fprintf(rep, "  n_pf=%d  jump_tn mean=%.4f max=%.4f\n",
                last_plat.n_pf, mean_jump, last_plat.max_jump);
        fprintf(rep, "  sign_ok among |sigma_fem|>1e6: %d/%d (%.1f%%)\n",
                last_plat.n_pf_sign_ok, last_plat.n_pf_sig, 100.0 * sign_frac);
        fprintf(rep, "B3 Center tensile (diagnostic): n_tensile_pf=%d fn_sum=%.3e\n\n",
                last_plat.n_center_tensile, last_plat.center_fn_sum);
        fprintf(rep, "Solver unchanged: SYNC order, kn, kt, wall, packing, dt.\n");
        fprintf(rep, "CSV: Result/BR2_B2/curve/interface_traction.csv\n");
        fclose(rep);
    }

    printf("[BR2-B.2] PASS1=%d jump_mean=%.3f sign_ok=%.1f%% -> Result/BR2_B2/\n",
           pass1, mean_jump, 100.0 * sign_frac);

    free(g_tet_phys); free(g_x0); free(g_y0); free(g_z0);
    free(s_x0); free(s_y0); free(s_z0);
    prototype_finalize();
    return 0;
}
