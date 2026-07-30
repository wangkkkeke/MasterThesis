/*
 * RN-011 Phase J1 (+J2 branch diagnostics) -- Proxy↔FEM power consistency
 *
 * BR1.3 setup unchanged. Diagnostic only.
 *
 * At bond time (same config as F_p, v_p = proxy_update):
 *   P_proxy     = Σ F_p · v_p
 *   P_map_same  = Σ_i (N_i F_p) · v_i   (= F_p·(Σ N v) if kinematics OK)
 *   resid_same  = P_proxy + P_map_same     (expect ~0)
 *   e_v         = |v_p - Σ N_i v_i| / max(|v_p|,eps)
 *
 * At mapping apply (next step, after fem_step, before clear_sphere):
 *   P_map_apply = Σ_i F_i^map · v_i^{n+1}   (F from previous bond)
 *   P_lag       = Σ F_p^n · v_p^{n+1}       (reconstructed)
 *   Compare F^n·v^n (stored) vs F^n·v^{n+1}
 *
 * Result/RN011_J1/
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

/* Carry previous-step proxy force for lag power */
static double *prev_fx = 0, *prev_fy = 0, *prev_fz = 0;
static double *prev_P_Fv_n = 0; /* per-proxy F^n·v^n at bond */
static int have_prev_F = 0;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\RN011_J1 mkdir Result\\RN011_J1");
#else
    system("mkdir -p Result/RN011_J1");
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

static int alloc_prev(void)
{
    size_t n = (size_t)proto_cap_sphere;
    prev_fx = (double *)calloc(n, sizeof(double));
    prev_fy = (double *)calloc(n, sizeof(double));
    prev_fz = (double *)calloc(n, sizeof(double));
    prev_P_Fv_n = (double *)calloc(n, sizeof(double));
    return (prev_fx && prev_fy && prev_fz && prev_P_Fv_n) ? 0 : -1;
}

static void free_prev(void)
{
    free(prev_fx); free(prev_fy); free(prev_fz); free(prev_P_Fv_n);
}

/* Instantaneous identity at bond config. */
static void audit_bond_power(double *P_proxy, double *P_map_same, double *max_ev)
{
    int s;
    double Pp = 0.0, Pm = 0.0, evmax = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        int t, n1i, n2i, n3i, n4i;
        double n1, n2, n3, n4, fx, fy, fz;
        double vx_n, vy_n, vz_n, dvx, dvy, dvz, ev, den;
        if (sphere_motion_mode[s] != MOTION_PROXY) continue;
        t = sphere_hostTet[s];
        if (t < 0 || t >= tet_num) continue;
        n1i = tet_node1[t]; n2i = tet_node2[t];
        n3i = tet_node3[t]; n4i = tet_node4[t];
        n1 = sphere_N1[s]; n2 = sphere_N2[s];
        n3 = sphere_N3[s]; n4 = sphere_N4[s];
        fx = sphere_fx[s]; fy = sphere_fy[s]; fz = sphere_fz[s];

        Pp += fx * sphere_vx[s] + fy * sphere_vy[s] + fz * sphere_vz[s];

        /* reconstructed map power at same node velocities */
        Pm += (n1 * fx) * node_vx[n1i] + (n1 * fy) * node_vy[n1i] + (n1 * fz) * node_vz[n1i];
        Pm += (n2 * fx) * node_vx[n2i] + (n2 * fy) * node_vy[n2i] + (n2 * fz) * node_vz[n2i];
        Pm += (n3 * fx) * node_vx[n3i] + (n3 * fy) * node_vy[n3i] + (n3 * fz) * node_vz[n3i];
        Pm += (n4 * fx) * node_vx[n4i] + (n4 * fy) * node_vy[n4i] + (n4 * fz) * node_vz[n4i];

        shape_function_tet(n1, n2, n3, n4,
                           node_vx[n1i], node_vx[n2i], node_vx[n3i], node_vx[n4i], &vx_n);
        shape_function_tet(n1, n2, n3, n4,
                           node_vy[n1i], node_vy[n2i], node_vy[n3i], node_vy[n4i], &vy_n);
        shape_function_tet(n1, n2, n3, n4,
                           node_vz[n1i], node_vz[n2i], node_vz[n3i], node_vz[n4i], &vz_n);
        dvx = sphere_vx[s] - vx_n;
        dvy = sphere_vy[s] - vy_n;
        dvz = sphere_vz[s] - vz_n;
        den = fabs(sphere_vx[s]) + fabs(sphere_vy[s]) + fabs(sphere_vz[s]) + 1.0e-30;
        ev = sqrt(dvx*dvx + dvy*dvy + dvz*dvz) / den;
        if (ev > evmax) evmax = ev;

        prev_fx[s] = fx; prev_fy[s] = fy; prev_fz[s] = fz;
        prev_P_Fv_n[s] = fx * sphere_vx[s] + fy * sphere_vy[s] + fz * sphere_vz[s];
    }
    *P_proxy = Pp;
    *P_map_same = Pm;
    *max_ev = evmax;
    have_prev_F = 1;
}

/* Power of previous F at current (post-fem) velocities -- lag check. */
static void audit_apply_power(double *P_map_apply, double *P_Fv_np1, double *P_Fv_n_sum)
{
    int s;
    double Pm = 0.0, Plag = 0.0, Pn = 0.0;
    if (!have_prev_F) {
        *P_map_apply = 0.0;
        *P_Fv_np1 = 0.0;
        *P_Fv_n_sum = 0.0;
        return;
    }
    for (s = 0; s < sphere_num; ++s) {
        int t, n1i, n2i, n3i, n4i;
        double n1, n2, n3, n4, fx, fy, fz;
        double vx_p, vy_p, vz_p;
        if (sphere_motion_mode[s] != MOTION_PROXY) continue;
        t = sphere_hostTet[s];
        if (t < 0 || t >= tet_num) continue;
        n1i = tet_node1[t]; n2i = tet_node2[t];
        n3i = tet_node3[t]; n4i = tet_node4[t];
        n1 = sphere_N1[s]; n2 = sphere_N2[s];
        n3 = sphere_N3[s]; n4 = sphere_N4[s];
        fx = prev_fx[s]; fy = prev_fy[s]; fz = prev_fz[s];

        Pm += (n1 * fx) * node_vx[n1i] + (n1 * fy) * node_vy[n1i] + (n1 * fz) * node_vz[n1i];
        Pm += (n2 * fx) * node_vx[n2i] + (n2 * fy) * node_vy[n2i] + (n2 * fz) * node_vz[n2i];
        Pm += (n3 * fx) * node_vx[n3i] + (n3 * fy) * node_vy[n3i] + (n3 * fz) * node_vz[n3i];
        Pm += (n4 * fx) * node_vx[n4i] + (n4 * fy) * node_vy[n4i] + (n4 * fz) * node_vz[n4i];

        /* v_p^{n+1} from current nodes (proxy_update not yet this step) */
        shape_function_tet(n1, n2, n3, n4,
                           node_vx[n1i], node_vx[n2i], node_vx[n3i], node_vx[n4i], &vx_p);
        shape_function_tet(n1, n2, n3, n4,
                           node_vy[n1i], node_vy[n2i], node_vy[n3i], node_vy[n4i], &vy_p);
        shape_function_tet(n1, n2, n3, n4,
                           node_vz[n1i], node_vz[n2i], node_vz[n3i], node_vz[n4i], &vz_p);
        Plag += fx * vx_p + fy * vy_p + fz * vz_p;
        Pn += prev_P_Fv_n[s];
    }
    *P_map_apply = Pm;
    *P_Fv_np1 = Plag;
    *P_Fv_n_sum = Pn;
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
    double cum_Pp = 0.0, cum_Pm_same = 0.0, cum_res_same = 0.0;
    double cum_Pm_apply = 0.0, cum_P_lag = 0.0, cum_P_n = 0.0;
    double max_ev = 0.0, max_abs_res_same = 0.0;
    double max_abs_lag_gap = 0.0;
    WallContact top, bottom;
    FILE *csv, *rep;
    const char *branch = "UNCLEAR";

    printf("[RN011-J1] Proxy↔FEM power consistency\n");
    ensure_dirs();

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0) return 1;
    if (alloc_prev() != 0) return 1;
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

    csv = fopen("Result/RN011_J1/power_audit.csv", "w");
    if (!csv) return 1;
    fprintf(csv,
            "step,time,P_proxy,P_map_same,resid_same,max_ev,"
            "P_map_apply,P_Fnv_np1,P_Fnv_n,lag_gap,"
            "cum_P_proxy,cum_P_map_same,cum_resid_same,"
            "cum_P_map_apply,cum_P_Fnv_np1,cum_P_Fnv_n\n");

    for (step = 0; step <= MAX_STEPS; ++step) {
        double P_proxy, P_map_same, resid_same, ev;
        double P_map_apply, P_lag, P_n, lag_gap;

        wall_contact_advance(&top, proto_time);
        wall_contact_advance(&bottom, proto_time);
        wall_contact_apply_to_fem(&top);
        wall_contact_apply_to_fem(&bottom);
        fem_step();

        /* J2 lag: F^{n-1} · v^n  right before mapping consumes F^{n-1} */
        audit_apply_power(&P_map_apply, &P_lag, &P_n);
        lag_gap = P_lag - P_n; /* F^n·v^{n+1} - F^n·v^n */

        clear_node_force();
        force_mapping_proxy_to_tet();

        sphere_clear_force();
        proxy_update();
        bond_compute_force();

        /* J1: same-config power identity */
        audit_bond_power(&P_proxy, &P_map_same, &ev);
        resid_same = P_map_same - P_proxy; /* identity: P_map == P_proxy (same sign) */

        damp_free_spheres(dem_damp);
        wall_contact_apply_to_dem(&top);
        wall_contact_apply_to_dem(&bottom);
        dem_step();

        cum_Pp += P_proxy * DT;
        cum_Pm_same += P_map_same * DT;
        cum_res_same += resid_same * DT;
        cum_Pm_apply += P_map_apply * DT;
        cum_P_lag += P_lag * DT;
        cum_P_n += P_n * DT;
        if (ev > max_ev) max_ev = ev;
        if (fabs(resid_same) > fabs(max_abs_res_same)) max_abs_res_same = resid_same;
        if (fabs(lag_gap) > fabs(max_abs_lag_gap)) max_abs_lag_gap = lag_gap;

        if (should_log(step)) {
            fprintf(csv,
                    "%d,%.8e,%.8e,%.8e,%.8e,%.8e,"
                    "%.8e,%.8e,%.8e,%.8e,"
                    "%.8e,%.8e,%.8e,"
                    "%.8e,%.8e,%.8e\n",
                    step, proto_time, P_proxy, P_map_same, resid_same, ev,
                    P_map_apply, P_lag, P_n, lag_gap,
                    cum_Pp, cum_Pm_same, cum_res_same,
                    cum_Pm_apply, cum_P_lag, cum_P_n);
        }
        if (step % PRINT_EVERY == 0) {
            printf("[RN011-J1] step=%d Pp=%.3e Pm_same=%.3e res=%.3e ev=%.3e "
                   "Pmap_app=%.3e lag_gap=%.3e cum_res=%.3e\n",
                   step, P_proxy, P_map_same, resid_same, ev,
                   P_map_apply, lag_gap, cum_res_same);
            fflush(stdout);
        }

        proto_time += proto_dt;
    }
    fclose(csv);

    {
        double scale = fmax(fabs(cum_Pp) + fabs(cum_Pm_same), 1.0e-30);
        double rel_same = fabs(cum_res_same) / scale;
        double scale_lag = fmax(fabs(cum_P_n), 1.0e-30);
        double rel_lag = fabs(cum_P_lag - cum_P_n) / scale_lag;

        if (max_ev > 1.0e-6)
            branch = "B_VELOCITY_MISMATCH";
        else if (rel_same < 1.0e-6 || fabs(cum_Pp - cum_Pm_same) < 1.0e-9 * scale) {
            if (rel_lag > 0.01 || fabs(cum_P_lag - cum_P_n) > 1.0)
                branch = "A2_TIME_LAG_SIGNIFICANT";
            else
                branch = "A1_MAPPING_IDENTITY_OK";
        } else
            branch = "B_POWER_NOT_CLOSED";
    }

    rep = fopen("Result/RN011_J1/report.txt", "w");
    if (rep) {
        fprintf(rep, "RN-011 Phase J1/J2 -- Proxy↔FEM power\n\n");
        fprintf(rep, "Same-config (at bond):\n");
        fprintf(rep, "  cum P_proxy    = %.6e\n", cum_Pp);
        fprintf(rep, "  cum P_map_same = %.6e\n", cum_Pm_same);
        fprintf(rep, "  cum resid_same = %.6e  (P_map - P_proxy; expect 0)\n", cum_res_same);
        fprintf(rep, "  max |resid_same| (power)=%.6e\n", max_abs_res_same);
        fprintf(rep, "  max e_v = %.6e\n\n", max_ev);
        fprintf(rep, "Lag (F^{n} at v^{n+1} when mapping applied):\n");
        fprintf(rep, "  cum P_map_apply = %.6e\n", cum_Pm_apply);
        fprintf(rep, "  cum F^n·v^n     = %.6e\n", cum_P_n);
        fprintf(rep, "  cum F^n·v^{n+1} = %.6e\n", cum_P_lag);
        fprintf(rep, "  cum lag_gap     = %.6e\n", cum_P_lag - cum_P_n);
        fprintf(rep, "  max |lag_gap| (power)=%.6e\n\n", max_abs_lag_gap);
        fprintf(rep, "BRANCH: %s\n", branch);
        fprintf(rep, "  A1: same-config closed, lag small\n");
        fprintf(rep, "  A2: same-config closed, time lag significant\n");
        fprintf(rep, "  B_*: velocity or power identity fail\n");
        fclose(rep);
    }

    printf("[RN011-J1] BRANCH=%s cum_res_same=%.3e cum_lag_gap=%.3e max_ev=%.3e\n",
           branch, cum_res_same, cum_P_lag - cum_P_n, max_ev);
    printf("[RN011-J1] done -- Result/RN011_J1/\n");

    free_prev();
    prototype_finalize();
    return 0;
}
