/*
 * RN-011 Phase B -- Energy Budget Audit
 *
 * Same BR1.3 setup (frozen). Per step records energy budget:
 *   E_total = KE_fem + SE_fem + KE_dem + PE_bond
 *   W_ext   = cumulative top-wall work (R_top * d(cur_offset))
 *   dE_total, dW_ext, imbalance = dE_total - dW_ext
 *
 * Goal: locate the first step where imbalance >> |dW_ext| (Energy Birth).
 *
 * Log every 100 steps, run to step 350000 (BR1.1 divergence window).
 * Result/RN011_B/energy_budget.csv + report.txt
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "fem_setup.h"
#include "mesh_import.h"
#include "contact_wall.h"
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
#define LOG_EVERY    100
#define PRINT_EVERY  20000
/* flag when per-step |dE - dW| exceeds this absolute floor */
#define IMB_ABS_FLOOR 1.0e-2
/* and when |dE - dW| > ratio * max(|dW|, 1e-30) */
#define IMB_RATIO     10.0

static const int FEM_PHYSICAL_IDS[2] = {1, 3};

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\RN011_B mkdir Result\\RN011_B");
#else
    system("mkdir -p Result/RN011_B");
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
    const double kn_wall = E * SPACING;
    const double sign_pos = 1.0, sign_neg = -1.0;
    const double x_half = RD * sin(THETA_C_DEG * 3.14159265358979323846 / 180.0);
    const double skip_gap_tol = 1.0e-6 * R;

    int step, first_birth = -1;
    double w_ext = 0.0, top_offset_prev = 0.0;
    double ke_fem, se_fem, ke_dem, pe, e_total;
    double prev_ke_fem = 0.0, prev_se_fem = 0.0, prev_ke_dem = 0.0, prev_pe = 0.0, prev_e_total = 0.0;
    double prev_w_ext = 0.0;
    double max_cum_imbalance = 0.0;
    int max_cum_step = 0;
    WallContact top, bottom;
    FILE *csv, *rep;

    printf("[RN011-B] Energy Budget Audit (BR1.3 frozen setup)\n");
    ensure_dirs();

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0) return 1;
    if (mesh_import_gmsh("gmsh/brazilian/disk_br1.msh", FEM_PHYSICAL_IDS, 2, NULL) != 0) return 1;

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

    memset(&top, 0, sizeof(top));
    top.id = "Top"; top.normal_sign = -1;
    top.profile = disc_profile; top.profile_ctx = (void *)&sign_pos;
    top.kn = kn_wall; top.disp_max = -1.0e-5; top.t_ramp = T_RAMP;
    top.x_lo = -x_half; top.x_hi = x_half; top.gap_tol = 0.0;

    memset(&bottom, 0, sizeof(bottom));
    bottom.id = "Bottom"; bottom.normal_sign = 1;
    bottom.profile = disc_profile; bottom.profile_ctx = (void *)&sign_neg;
    bottom.kn = kn_wall; bottom.disp_max = 0.0; bottom.t_ramp = T_RAMP;
    bottom.x_lo = -x_half; bottom.x_hi = x_half; bottom.gap_tol = 0.0;

    wall_contact_reset(&top);
    wall_contact_reset(&bottom);

    fem_set_material(E, nu, rho);
    fem_set_damping(fem_damp);
    if (fem_setup_from_current_mesh() != 0) return 1;

    proto_dt = DT;
    proto_time = 0.0;

    csv = fopen("Result/RN011_B/energy_budget.csv", "w");
    if (!csv) return 1;
    fprintf(csv, "step,time,ke_fem,se_fem,ke_dem,pe_bond,e_total,w_ext,"
                 "d_ke_fem,d_se_fem,d_ke_dem,d_pe_bond,d_e_total,dw_ext,imbalance,cum_imbalance\n");

    for (step = 0; step <= MAX_STEPS; ++step) {
        double R_top, d_ke_fem, d_se_fem, d_ke_dem, d_pe, d_e_total, dw_ext, imbalance, cum_imb;

        wall_contact_advance(&top, proto_time);
        wall_contact_advance(&bottom, proto_time);
        wall_contact_apply_to_fem(&top);
        wall_contact_apply_to_fem(&bottom);
        fem_step();
        clear_node_force();
        force_mapping_proxy_to_tet();
        sphere_clear_force();
        proxy_update();
        bond_compute_force();
        damp_free_spheres(dem_damp);
        wall_contact_apply_to_dem(&top);
        wall_contact_apply_to_dem(&bottom);
        dem_step();

        R_top = top.reaction_fem + top.reaction_dem;
        w_ext += R_top * (top.cur_offset - top_offset_prev);
        top_offset_prev = top.cur_offset;

        fem_compute_energies(&ke_fem, &se_fem);
        ke_dem = dem_ke();
        pe = bond_pe();
        e_total = ke_fem + se_fem + ke_dem + pe;

        d_ke_fem = ke_fem - prev_ke_fem;
        d_se_fem = se_fem - prev_se_fem;
        d_ke_dem = ke_dem - prev_ke_dem;
        d_pe = pe - prev_pe;
        d_e_total = e_total - prev_e_total;
        dw_ext = w_ext - prev_w_ext;
        imbalance = d_e_total - dw_ext;
        cum_imb = e_total - w_ext;

        if (first_birth < 0 && step > 0 &&
            fabs(imbalance) > IMB_ABS_FLOOR &&
            fabs(imbalance) > IMB_RATIO * fmax(fabs(dw_ext), 1.0e-30)) {
            first_birth = step;
        }
        if (fabs(cum_imb) > fabs(max_cum_imbalance)) {
            max_cum_imbalance = cum_imb;
            max_cum_step = step;
        }

        if (step % LOG_EVERY == 0) {
            fprintf(csv, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                         "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                    step, proto_time, ke_fem, se_fem, ke_dem, pe, e_total, w_ext,
                    d_ke_fem, d_se_fem, d_ke_dem, d_pe, d_e_total, dw_ext, imbalance, cum_imb);
        }

        prev_ke_fem = ke_fem; prev_se_fem = se_fem; prev_ke_dem = ke_dem; prev_pe = pe;
        prev_e_total = e_total; prev_w_ext = w_ext;

        if (step % PRINT_EVERY == 0) {
            printf("[RN011-B] step=%d t=%.3e e_tot=%.3e w_ext=%.3e cum_imb=%.3e imb=%.3e\n",
                   step, proto_time, e_total, w_ext, cum_imb, imbalance);
            fflush(stdout);
        }
        proto_time += proto_dt;
    }
    fclose(csv);

    rep = fopen("Result/RN011_B/report.txt", "w");
    if (rep) {
        fprintf(rep, "RN-011 Phase B -- Energy Budget Audit\n\n");
        fprintf(rep, "E_total = KE_fem + SE_fem + KE_dem + PE_bond\n");
        fprintf(rep, "imbalance (per step) = dE_total - dW_ext\n");
        fprintf(rep, "cum_imbalance = E_total - W_ext (cumulative)\n\n");
        fprintf(rep, "Birth criterion: |imbalance| > %.1e AND > %.0f * |dW_ext|\n",
                IMB_ABS_FLOOR, IMB_RATIO);
        if (first_birth >= 0)
            fprintf(rep, "First Energy Birth step: %d (t=%.4e s)\n", first_birth, first_birth * DT);
        else
            fprintf(rep, "First Energy Birth step: NOT triggered in [0, %d]\n", MAX_STEPS);
        fprintf(rep, "Max |cum_imbalance|=%.6e at step %d (t=%.4e s)\n",
                max_cum_imbalance, max_cum_step, max_cum_step * DT);
        fprintf(rep, "\nSee Result/RN011_B/energy_budget.csv\n");
        fclose(rep);
    }

    printf("[RN011-B] first_birth_step=%d max_cum_imb=%.3e at step %d\n",
           first_birth, max_cum_imbalance, max_cum_step);
    printf("[RN011-B] done -- Result/RN011_B/\n");

    prototype_finalize();
    return 0;
}
