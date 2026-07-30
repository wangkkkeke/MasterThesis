/*
 * RN-011 Phase D3 -- Minimum Reproduction: FEM + DEM + Interface (no Wall)
 *
 * Isolates symbiotic coupling from Wall Contact.
 * Same mesh/packing/BC/bonds as BR1.3; loading via FEM tip forces (B1R-style
 * FPBDM order), NOT Wall Contact.
 *
 * If Energy Birth occurs here -> Interface / mapping / coupling suspect.
 * If stable -> BR1.3 birth needs Wall+DEM or Wall+FEM+DEM interaction.
 *
 * Result/RN011_D3/
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "fem_setup.h"
#include "mesh_import.h"
#include "dem_boundary_completion.h"

#define RD          0.050
#define SPACING     0.005
#define BAND_HALF   0.0125
#define SPH_BUFFER  (2.0 * SPACING)
#define SPH_X_HALF  (BAND_HALF + SPH_BUFFER)
#define THETA_C_DEG 25.0

#define DT           1.0e-8
#define MAX_STEPS    350000
#define T_RAMP       4.0e-3
#define F_MAX        1.0e4   /* total top compressive force (N), order of BR1 R_top early */
#define LOG_EVERY    100
#define PRINT_EVERY  20000
#define IMB_ABS_FLOOR 1.0e-2
#define IMB_RATIO     10.0

static const int FEM_PHYSICAL_IDS[2] = {1, 3};
static double *g_y0;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\RN011_D3 mkdir Result\\RN011_D3");
#else
    system("mkdir -p Result/RN011_D3");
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
    parent[rb] = ra; size[ra] += size[rb];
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
    if (!included || !parent || !csize) { free(included); free(parent); free(csize); return -1; }

    for (ix = 0; ix < dimx; ++ix) {
        double x = (double)(ix - Nx) * sp;
        for (iy = 0; iy < dimy; ++iy) {
            double y = (double)(iy - N) * sp;
            idx = ix * dimy + iy;
            included[idx] = (fabs(x) <= SPH_X_HALF + 1.0e-9 && x * x + y * y <= margin2) ? 1 : 0;
            parent[idx] = idx; csize[idx] = 1;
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
            if (count >= proto_cap_sphere) { sphere_num = count; free(included); free(parent); free(csize); return -1; }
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

static double dem_ke(void)
{
    int s;
    double ke = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        ke += 0.5 * sphere_mass[s] * (sphere_vx[s]*sphere_vx[s] + sphere_vy[s]*sphere_vy[s] + sphere_vz[s]*sphere_vz[s]);
    }
    return ke;
}

static double bond_pe(void)
{
    int b, a, c;
    double dx, dy, dz, L, st, pe = 0.0;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b]; c = bond_sphereB[b];
        dx = sphere_x[a]-sphere_x[c]; dy = sphere_y[a]-sphere_y[c]; dz = sphere_z[a]-sphere_z[c];
        L = sqrt(dx*dx+dy*dy+dz*dz); st = L - bond_L0[b];
        pe += 0.5 * bond_kn[b] * st * st;
    }
    return pe;
}

static double disc_profile(double x, double z, void *ctx)
{
    double sign = *(double *)ctx;
    double val = RD * RD - x * x;
    (void)z;
    if (val < 0.0) val = 0.0;
    return sign * sqrt(val);
}

/* Bottom support: fix nodes near lower arc within contact half-angle. */
static int apply_bottom_bc(double x_half)
{
    int i, n = 0;
    double y_cut = -RD + 2.0 * SPACING;
    for (i = 0; i < node_num; ++i) {
        if (node_y[i] > y_cut) continue;
        if (fabs(node_x[i]) > x_half) continue;
        fem_fix_node(i);
        n++;
    }
    return n;
}

/* Distribute downward force on top-arc FEM nodes. */
static int apply_top_load(double Ftot, double x_half)
{
    int i, n = 0;
    double y_cut = RD - 2.0 * SPACING;
    for (i = 0; i < node_num; ++i) {
        if (node_y[i] < y_cut) continue;
        if (fabs(node_x[i]) > x_half) continue;
        n++;
    }
    if (n < 1) return 0;
    for (i = 0; i < node_num; ++i) {
        if (node_y[i] < y_cut) continue;
        if (fabs(node_x[i]) > x_half) continue;
        node_fy[i] -= Ftot / (double)n;
    }
    return n;
}

/* Mean uy of top-loaded nodes (for W_ext = F * Δu). */
static double top_mean_uy(double x_half)
{
    int i, n = 0;
    double s = 0.0;
    double y_cut = RD - 2.0 * SPACING;
    for (i = 0; i < node_num; ++i) {
        if (g_y0[i] < y_cut) continue;
        if (fabs(node_x[i]) > x_half) continue;
        s += (node_y[i] - g_y0[i]);
        n++;
    }
    return (n > 0) ? s / (double)n : 0.0;
}

int main(void)
{
    const double R = 0.5 * SPACING;
    const double rho = 2000.0;
    const double mass = rho * SPACING * SPACING * SPACING;
    const double E = 60.0e9;
    const double nu = 0.20;
    const double fem_damp = 200.0;
    const double dem_damp = 150.0;
    const double kn_bond = E * SPACING;
    const double sign_pos = 1.0, sign_neg = -1.0;
    const double x_half = RD * sin(THETA_C_DEG * 3.14159265358979323846 / 180.0);
    const double skip_gap_tol = 1.0e-6 * R;

    int step, i, n_bot, n_proxy = 0, n_free = 0, first_birth = -1;
    double w_ext = 0.0, uy_prev = 0.0;
    double ke_fem, se_fem, ke_dem, pe, e_total;
    double prev_e = 0.0, prev_w = 0.0;
    double max_cum_imb = 0.0;
    int max_cum_step = 0;
    FILE *csv, *rep;

    printf("[RN011-D3] FEM + DEM + Interface (no Wall)\n");
    ensure_dirs();

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0) return 1;
    if (mesh_import_gmsh("gmsh/brazilian/disk_br1.msh", FEM_PHYSICAL_IDS, 2, NULL) != 0) return 1;

    g_y0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    for (i = 0; i < node_num; ++i) g_y0[i] = node_y[i];

    proto_sphere_radius = R;
    proto_pack_spacing = SPACING;
    proto_bond_rcut = SPACING * 1.42;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * R;
    proto_sphere_mass = mass;

    if (gen_strip_spheres(RD, R, SPACING, mass) != 0) return 1;
    if (dem_boundary_complete(disc_profile, (void *)&sign_pos, -1, -x_half, x_half,
                               0.5 * SPACING, R, mass, skip_gap_tol, NULL) != 0) return 1;
    if (dem_boundary_complete(disc_profile, (void *)&sign_neg, +1, -x_half, x_half,
                               0.5 * SPACING, R, mass, skip_gap_tol, NULL) != 0) return 1;

    if (sphere_find_host_tet() != 0) return 1;
    sphere_classify();
    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) return 1;
    set_bond_kn_all(kn_bond);

    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] == MOTION_PROXY) n_proxy++;
        else if (sphere_motion_mode[i] == MOTION_FREE) n_free++;
    }
    printf("[RN011-D3] nodes=%d tets=%d spheres=%d proxy=%d free=%d bonds=%d\n",
           node_num, tet_num, sphere_num, n_proxy, n_free, bond_num);

    fem_set_material(E, nu, rho);
    fem_set_damping(fem_damp);
    if (fem_setup_from_current_mesh() != 0) return 1;
    n_bot = apply_bottom_bc(x_half);
    printf("[RN011-D3] bottom fixed nodes=%d\n", n_bot);

    proto_dt = DT;
    proto_time = 0.0;

    csv = fopen("Result/RN011_D3/energy_budget.csv", "w");
    if (!csv) return 1;
    fprintf(csv, "step,time,Fnow,uy_top,ke_fem,se_fem,ke_dem,pe_bond,e_total,w_ext,"
                 "d_e_total,dw_ext,imbalance,cum_imbalance\n");

    for (step = 0; step <= MAX_STEPS; ++step) {
        double Fnow, uy, d_e, dw, imb, cum_imb;

        Fnow = (proto_time < T_RAMP) ? F_MAX * (proto_time / T_RAMP) : F_MAX;

        /* B1R-style FPBDM: load carries previous mapping into fem_step */
        apply_top_load(Fnow, x_half);
        fem_step();

        sphere_clear_force();
        proxy_update();
        bond_compute_force();
        damp_free_spheres(dem_damp);
        dem_step();

        clear_node_force();
        force_mapping_proxy_to_tet();

        uy = top_mean_uy(x_half);
        /* Work of applied compressive force: F * (-Δuy) since uy decreases */
        w_ext += Fnow * (uy_prev - uy);
        uy_prev = uy;

        fem_compute_energies(&ke_fem, &se_fem);
        ke_dem = dem_ke();
        pe = bond_pe();
        e_total = ke_fem + se_fem + ke_dem + pe;

        d_e = e_total - prev_e;
        dw = w_ext - prev_w;
        imb = d_e - dw;
        cum_imb = e_total - w_ext;

        if (first_birth < 0 && step > 0 &&
            fabs(imb) > IMB_ABS_FLOOR &&
            fabs(imb) > IMB_RATIO * fmax(fabs(dw), 1.0e-30)) {
            first_birth = step;
        }
        if (fabs(cum_imb) > fabs(max_cum_imb)) {
            max_cum_imb = cum_imb;
            max_cum_step = step;
        }

        if (step % LOG_EVERY == 0) {
            fprintf(csv, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                    step, proto_time, Fnow, uy, ke_fem, se_fem, ke_dem, pe, e_total, w_ext,
                    d_e, dw, imb, cum_imb);
        }
        if (step % PRINT_EVERY == 0) {
            printf("[RN011-D3] step=%d t=%.3e e_tot=%.3e w_ext=%.3e cum_imb=%.3e uy=%.3e\n",
                   step, proto_time, e_total, w_ext, cum_imb, uy);
            fflush(stdout);
        }

        prev_e = e_total; prev_w = w_ext;
        proto_time += proto_dt;
    }
    fclose(csv);

    rep = fopen("Result/RN011_D3/report.txt", "w");
    if (rep) {
        fprintf(rep, "RN-011 Phase D3 -- FEM + DEM + Interface (no Wall)\n\n");
        fprintf(rep, "Order: FPBDM (B1R-style). Load: top FEM force F_max=%.3e N\n", F_MAX);
        fprintf(rep, "nodes=%d tets=%d spheres=%d proxy=%d free=%d bonds=%d\n",
                node_num, tet_num, sphere_num, n_proxy, n_free, bond_num);
        fprintf(rep, "bottom fixed=%d\n", n_bot);
        if (first_birth >= 0)
            fprintf(rep, "First Energy Birth step: %d (t=%.4e s)\n", first_birth, first_birth * DT);
        else
            fprintf(rep, "First Energy Birth step: NONE in [0, %d]\n", MAX_STEPS);
        fprintf(rep, "Max |cum_imbalance|=%.6e at step %d\n", max_cum_imb, max_cum_step);
        fprintf(rep, "\nInterpretation:\n");
        fprintf(rep, "  Birth YES -> Interface/mapping/coupling injects energy (no Wall).\n");
        fprintf(rep, "  Birth NO  -> BR1.3 birth needs Wall interaction with coupling.\n");
        fclose(rep);
    }

    printf("[RN011-D3] first_birth=%d max_cum_imb=%.3e at step %d\n",
           first_birth, max_cum_imb, max_cum_step);
    printf("[RN011-D3] done -- Result/RN011_D3/\n");

    free(g_y0);
    prototype_finalize();
    return 0;
}
