/*
 * RN-011 Phase I-1 -- FEM unilateral energy audit on BR1.3
 *
 * Diagnostic only. No dt / damp / material / contact / order changes.
 * Adds fem_compute_internal_work() read-only helper (no dynamics change).
 *
 * Records:
 *   W_ext  = wall force on FEM nodes · v · dt
 *   W_map  = mapping force on nodes · v · dt  (node side only)
 *   W_int  = F_int · v · dt  (F_int = -fe)
 *   W_damp = FEM viscous · v · dt
 *   KE_fem, SE_fem
 *   Residual = W_ext+W_map+W_int+W_damp - dKE - dSE
 *   Check: W_int + dSE ≈ 0
 *
 * Verdict A/B/C/D per RN011-I plan.
 * Result/RN011_I1/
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
#define MAX_STEPS    220000
#define T_RAMP       4.0e-3
#define LOG_EVERY    500
#define LOG_FINE_LO  160000
#define LOG_FINE_HI  210000
#define LOG_FINE_EVERY 50
#define PRINT_EVERY  20000

static const int FEM_PHYSICAL_IDS[2] = {1, 3};

static double *snap_fx = 0, *snap_fy = 0, *snap_fz = 0;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\RN011_I1 mkdir Result\\RN011_I1");
#else
    system("mkdir -p Result/RN011_I1");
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
        double x = (double)(ix - Nx) * sp;
        for (iy = 0; iy < dimy; ++iy) {
            double y = (double)(iy - N) * sp;
            idx = ix * dimy + iy;
            if (!included[idx] || uf_find(parent, idx) != best_root) continue;
            if (count >= proto_cap_sphere) {
                sphere_num = count;
                free(included); free(parent); free(csize);
                return -1;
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

static int alloc_snap(void)
{
    size_t n = (size_t)proto_cap_node;
    snap_fx = (double *)calloc(n, sizeof(double));
    snap_fy = (double *)calloc(n, sizeof(double));
    snap_fz = (double *)calloc(n, sizeof(double));
    return (snap_fx && snap_fy && snap_fz) ? 0 : -1;
}

static void free_snap(void)
{
    free(snap_fx); free(snap_fy); free(snap_fz);
}

static void save_node_f(void)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        snap_fx[i] = node_fx[i];
        snap_fy[i] = node_fy[i];
        snap_fz[i] = node_fz[i];
    }
}

static double work_node_current(double dt)
{
    int i;
    double W = 0.0;
    for (i = 0; i < node_num; ++i)
        W += (node_fx[i]*node_vx[i] + node_fy[i]*node_vy[i] + node_fz[i]*node_vz[i]) * dt;
    return W;
}

static double work_node_increment(double dt)
{
    int i;
    double W = 0.0;
    for (i = 0; i < node_num; ++i) {
        double dfx = node_fx[i] - snap_fx[i];
        double dfy = node_fy[i] - snap_fy[i];
        double dfz = node_fz[i] - snap_fz[i];
        W += (dfx*node_vx[i] + dfy*node_vy[i] + dfz*node_vz[i]) * dt;
    }
    return W;
}

static double fem_damp_work(double alpha, double dt)
{
    int i;
    double W = 0.0;
    for (i = 0; i < node_num; ++i) {
        double m = node_mass[i];
        if (m <= 0.0) continue;
        W += (-alpha * m * node_vx[i]) * node_vx[i] * dt;
        W += (-alpha * m * node_vy[i]) * node_vy[i] * dt;
        W += (-alpha * m * node_vz[i]) * node_vz[i] * dt;
    }
    return W;
}

static int should_log(int step)
{
    if (step >= LOG_FINE_LO && step <= LOG_FINE_HI && step % LOG_FINE_EVERY == 0) return 1;
    if (step % LOG_EVERY == 0) return 1;
    return 0;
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

    int step;
    double cum_W_ext = 0.0, cum_W_map = 0.0, cum_W_int = 0.0, cum_W_damp = 0.0;
    double cum_dKE = 0.0, cum_dSE = 0.0, cum_res = 0.0;
    double cum_Wint_plus_dSE = 0.0;
    double prev_ke = 0.0, prev_se = 0.0;
    double max_ke = 0.0, max_se = 0.0;
    double max_abs_res = 0.0;
    int max_res_step = 0;
    WallContact top, bottom;
    FILE *csv, *rep;
    const char *verdict = "UNCLEAR";

    printf("[RN011-I1] FEM energy audit on BR1.3\n");
    ensure_dirs();

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0) return 1;
    if (alloc_snap() != 0) return 1;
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
    clear_node_force();

    csv = fopen("Result/RN011_I1/fem_energy.csv", "w");
    if (!csv) return 1;
    fprintf(csv,
            "step,time,W_ext,W_map,W_int,W_damp,"
            "KE_fem,SE_fem,dKE,dSE,"
            "W_int_plus_dSE,Residual_fem,"
            "cum_W_ext,cum_W_map,cum_W_int,cum_W_damp,"
            "cum_dKE,cum_dSE,cum_Residual,cum_Wint_plus_dSE\n");

    for (step = 0; step <= MAX_STEPS; ++step) {
        double W_map, W_ext, W_int, W_damp, ke, se, dKE, dSE, res, wint_dse;

        /* Carry-over mapping from previous step (node-side only) */
        W_map = work_node_current(DT);

        save_node_f();
        wall_contact_advance(&top, proto_time);
        wall_contact_advance(&bottom, proto_time);
        wall_contact_apply_to_fem(&top);
        wall_contact_apply_to_fem(&bottom);
        W_ext = work_node_increment(DT);

        W_int = fem_compute_internal_work(DT);
        W_damp = fem_damp_work(fem_damp, DT);

        fem_compute_energies(&ke, &se); /* pre-integrate (same config as W_int) */
        /* Actually want dKE/dSE across fem_step: measure after */
        {
            double ke0 = ke, se0 = se;
            fem_step();
            fem_compute_energies(&ke, &se);
            dKE = ke - ke0;
            dSE = se - se0;
        }

        clear_node_force();
        force_mapping_proxy_to_tet();

        sphere_clear_force();
        proxy_update();
        bond_compute_force();
        damp_free_spheres(dem_damp);
        wall_contact_apply_to_dem(&top);
        wall_contact_apply_to_dem(&bottom);
        dem_step();

        res = W_ext + W_map + W_int + W_damp - dKE - dSE;
        wint_dse = W_int + dSE;

        cum_W_ext += W_ext;
        cum_W_map += W_map;
        cum_W_int += W_int;
        cum_W_damp += W_damp;
        cum_dKE += dKE;
        cum_dSE += dSE;
        cum_res += res;
        cum_Wint_plus_dSE += wint_dse;
        if (ke > max_ke) max_ke = ke;
        if (se > max_se) max_se = se;
        if (fabs(res) > fabs(max_abs_res)) {
            max_abs_res = res;
            max_res_step = step;
        }

        if (should_log(step)) {
            fprintf(csv,
                    "%d,%.8e,%.8e,%.8e,%.8e,%.8e,"
                    "%.8e,%.8e,%.8e,%.8e,"
                    "%.8e,%.8e,"
                    "%.8e,%.8e,%.8e,%.8e,"
                    "%.8e,%.8e,%.8e,%.8e\n",
                    step, proto_time, W_ext, W_map, W_int, W_damp,
                    ke, se, dKE, dSE,
                    wint_dse, res,
                    cum_W_ext, cum_W_map, cum_W_int, cum_W_damp,
                    cum_dKE, cum_dSE, cum_res, cum_Wint_plus_dSE);
        }
        if (step % PRINT_EVERY == 0) {
            printf("[RN011-I1] step=%d Wext=%.3e Wmap=%.3e Wint=%.3e "
                   "dKE=%.3e dSE=%.3e Wint+dSE=%.3e res=%.3e ke=%.3e se=%.3e\n",
                   step, W_ext, W_map, W_int, dKE, dSE, wint_dse, res, ke, se);
            fflush(stdout);
        }

        prev_ke = ke;
        prev_se = se;
        proto_time += proto_dt;
    }
    fclose(csv);

    /* Classify A/B/C/D */
    {
        double scale = fmax(fabs(cum_dSE) + fabs(cum_dKE), 1.0e-30);
        double rel_wint_se = fabs(cum_Wint_plus_dSE) / scale;
        double rel_res = fabs(cum_res) / scale;
        int ke_explode = (max_ke > 1.0);
        int se_explode = (max_se > 1.0);
        int wint_pos_with_growth = (cum_W_int > 0.0 && cum_dSE > 0.0 && cum_dKE > 0.0);

        if (rel_wint_se < 0.05 && !ke_explode && max_ke < 1.0e-2)
            verdict = "A_FEM_OK";
        else if (wint_pos_with_growth || (cum_W_int > 0.0 && cum_dSE > 0.0))
            verdict = "B_WINT_CREATES";
        else if (!ke_explode && se_explode && rel_wint_se > 0.2)
            verdict = "C_SE_STATS";
        else if (ke_explode && rel_wint_se < 0.2)
            verdict = "D_FEM_UNSTABLE";
        else if (ke_explode)
            verdict = "D_or_MIXED_KE_GROWTH";
        else
            verdict = "MIXED_INSPECT_CSV";

        (void)rel_res;
        (void)prev_ke;
        (void)prev_se;
    }

    rep = fopen("Result/RN011_I1/report.txt", "w");
    if (rep) {
        fprintf(rep, "RN-011 Phase I-1 -- FEM energy audit (BR1.3)\n\n");
        fprintf(rep, "Residual_fem = W_ext+W_map+W_int+W_damp - dKE - dSE\n");
        fprintf(rep, "Check: W_int + dSE ≈ 0\n\n");
        fprintf(rep, "cum W_ext  = %.6e\n", cum_W_ext);
        fprintf(rep, "cum W_map  = %.6e\n", cum_W_map);
        fprintf(rep, "cum W_int  = %.6e\n", cum_W_int);
        fprintf(rep, "cum W_damp = %.6e\n", cum_W_damp);
        fprintf(rep, "cum dKE    = %.6e\n", cum_dKE);
        fprintf(rep, "cum dSE    = %.6e\n", cum_dSE);
        fprintf(rep, "cum Residual = %.6e\n", cum_res);
        fprintf(rep, "cum (W_int+dSE) = %.6e\n", cum_Wint_plus_dSE);
        fprintf(rep, "max KE=%.6e  max SE=%.6e\n", max_ke, max_se);
        fprintf(rep, "max |per-step Residual|=%.6e at step %d\n", max_abs_res, max_res_step);
        fprintf(rep, "\nVERDICT: %s\n", verdict);
        fprintf(rep, "  A: W_int≈-dSE, KE stable\n");
        fprintf(rep, "  B: W_int creates (W_int>0 with SE/KE growth)\n");
        fprintf(rep, "  C: SE stats jump, KE ok\n");
        fprintf(rep, "  D: KE explodes while W_int≈-dSE\n");
        fprintf(rep, "\nNote: Residual_fem includes both W_int and dSE; when W_int≈-dSE\n");
        fprintf(rep, "the identity to check for external closure is\n");
        fprintf(rep, "  W_ext+W_map+W_damp ≈ dKE+dSE\n");
        fprintf(rep, "Here cum(W_ext+W_map+W_damp)=%.6e  cum(dKE+dSE)=%.6e\n",
                cum_W_ext + cum_W_map + cum_W_damp, cum_dKE + cum_dSE);
        fclose(rep);
    }

    printf("[RN011-I1] VERDICT=%s cumWmap=%.3e cumWint=%.3e cumdKE=%.3e cumdSE=%.3e cumRes=%.3e\n",
           verdict, cum_W_map, cum_W_int, cum_dKE, cum_dSE, cum_res);
    printf("[RN011-I1] done -- Result/RN011_I1/\n");

    free_snap();
    prototype_finalize();
    return 0;
}
