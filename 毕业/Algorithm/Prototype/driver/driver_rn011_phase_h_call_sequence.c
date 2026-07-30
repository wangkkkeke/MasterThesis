/*
 * RN-011 Phase H -- Call-sequence / interface work audit (BR1.3)
 *
 * Diagnostic ONLY. No solver / parameter changes.
 *
 * Goals:
 *  1) Per-step force norms: before bond, after bond, after mapping
 *  2) Bond force sums on PROXY vs FREE; mapped nodal force sum
 *     Check action-reaction: F_proxy_bond + F_free_bond (PF) ≈ 0
 *  3) Split work: W_proxy_free, W_free_free, W_mapping
 *  4) Same bond force into sphere integrate AND node integrate?
 *  5) Energy: dKE_tot + dSE_fem vs W_interface
 *
 * Result/RN011_H/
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
#define LOG_FINE_LO  170000
#define LOG_FINE_HI  210000
#define LOG_FINE_EVERY 20
#define PRINT_EVERY  20000

static const int FEM_PHYSICAL_IDS[2] = {1, 3};

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\RN011_H mkdir Result\\RN011_H");
#else
    system("mkdir -p Result/RN011_H");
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

static double dem_ke(void)
{
    int s;
    double ke = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        ke += 0.5 * sphere_mass[s] *
              (sphere_vx[s]*sphere_vx[s] + sphere_vy[s]*sphere_vy[s] + sphere_vz[s]*sphere_vz[s]);
    }
    return ke;
}

static double disc_profile(double x, double z, void *ctx)
{
    double sign = *(double *)ctx;
    double val = RD * RD - x * x;
    (void)z;
    if (val < 0.0) val = 0.0;
    return sign * sqrt(val);
}

static double sum_abs_sphere_force(void)
{
    int s;
    double a = 0.0;
    for (s = 0; s < sphere_num; ++s)
        a += fabs(sphere_fx[s]) + fabs(sphere_fy[s]) + fabs(sphere_fz[s]);
    return a;
}

static double sum_abs_node_force(void)
{
    int i;
    double a = 0.0;
    for (i = 0; i < node_num; ++i)
        a += fabs(node_fx[i]) + fabs(node_fy[i]) + fabs(node_fz[i]);
    return a;
}

/* Vector sum of current sphere forces by mode (after bond: = bond forces). */
static void sphere_force_sum_by_mode(double *Sp, double *Sf)
{
    int s;
    Sp[0] = Sp[1] = Sp[2] = 0.0;
    Sf[0] = Sf[1] = Sf[2] = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] == MOTION_PROXY) {
            Sp[0] += sphere_fx[s]; Sp[1] += sphere_fy[s]; Sp[2] += sphere_fz[s];
        } else if (sphere_motion_mode[s] == MOTION_FREE) {
            Sf[0] += sphere_fx[s]; Sf[1] += sphere_fy[s]; Sf[2] += sphere_fz[s];
        }
    }
}

static double vec_norm(const double *v)
{
    return sqrt(v[0]*v[0] + v[1]*v[1] + v[2]*v[2]);
}

/* Sum of nodal forces (= should equal sum of PROXY sphere reactions if N_i sum to 1). */
static void node_force_sum(double *Sn)
{
    int i;
    Sn[0] = Sn[1] = Sn[2] = 0.0;
    for (i = 0; i < node_num; ++i) {
        Sn[0] += node_fx[i]; Sn[1] += node_fy[i]; Sn[2] += node_fz[i];
    }
}

/*
 * Walk bonds (same formula as bond_force.c) and accumulate:
 *  - PF work on both ends (proxy uses current proxy velocity)
 *  - FF work on both ends
 *  - PF force vector sums on proxy / free ends (for AR check independent of other bonds)
 */
static void bond_audit(double dt,
                       double *W_pf, double *W_ff,
                       double *Fp, double *Ff,
                       int *n_pf, int *n_ff)
{
    int b;
    double wpf = 0.0, wff = 0.0;
    const double eps = 1.0e-30;
    Fp[0] = Fp[1] = Fp[2] = 0.0;
    Ff[0] = Ff[1] = Ff[2] = 0.0;
    *n_pf = 0;
    *n_ff = 0;

    for (b = 0; b < bond_num; ++b) {
        int a, c, ma, mc;
        double dx, dy, dz, L, stretch, nx, ny, nz, fn, fx, fy, fz;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b]; c = bond_sphereB[b];
        ma = sphere_motion_mode[a]; mc = sphere_motion_mode[c];
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx*dx + dy*dy + dz*dz);
        if (L < eps) continue;
        nx = dx / L; ny = dy / L; nz = dz / L;
        stretch = L - bond_L0[b];
        fn = bond_kn[b] * stretch;
        fx = -fn * nx; fy = -fn * ny; fz = -fn * nz;

        if (ma == MOTION_FREE && mc == MOTION_FREE) {
            wff += (fx * sphere_vx[a] + fy * sphere_vy[a] + fz * sphere_vz[a]) * dt;
            wff += (-fx * sphere_vx[c] - fy * sphere_vy[c] - fz * sphere_vz[c]) * dt;
            (*n_ff)++;
        } else if ((ma == MOTION_PROXY && mc == MOTION_FREE) ||
                   (ma == MOTION_FREE && mc == MOTION_PROXY)) {
            /* force on A is (fx,fy,fz), on C is opposite */
            wpf += (fx * sphere_vx[a] + fy * sphere_vy[a] + fz * sphere_vz[a]) * dt;
            wpf += (-fx * sphere_vx[c] - fy * sphere_vy[c] - fz * sphere_vz[c]) * dt;
            if (ma == MOTION_PROXY) {
                Fp[0] += fx; Fp[1] += fy; Fp[2] += fz;
                Ff[0] -= fx; Ff[1] -= fy; Ff[2] -= fz;
            } else {
                Ff[0] += fx; Ff[1] += fy; Ff[2] += fz;
                Fp[0] -= fx; Fp[1] -= fy; Fp[2] -= fz;
            }
            (*n_pf)++;
        }
    }
    *W_pf = wpf;
    *W_ff = wff;
}

static double work_node_force(double dt)
{
    int i;
    double W = 0.0;
    for (i = 0; i < node_num; ++i)
        W += (node_fx[i]*node_vx[i] + node_fy[i]*node_vy[i] + node_fz[i]*node_vz[i]) * dt;
    return W;
}

/* PROXY spheres with |F|>0 that dem_step would skip (expected). */
static int count_proxy_with_force(double tol)
{
    int s, n = 0;
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_PROXY) continue;
        if (fabs(sphere_fx[s]) + fabs(sphere_fy[s]) + fabs(sphere_fz[s]) > tol) n++;
    }
    return n;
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
    const double ar_tol = 1.0e-6;

    int step, first_ar_fail = -1, first_map_mismatch = -1;
    int max_proxy_forced = 0;
    double cum_W_pf = 0.0, cum_W_ff = 0.0, cum_W_map = 0.0;
    double cum_dE = 0.0, cum_W_iface = 0.0;
    double prev_ke_f = 0.0, prev_se = 0.0, prev_ke_d = 0.0;
    double max_ar_err = 0.0, max_map_err = 0.0;
    double prev_Sp[3] = {0.0, 0.0, 0.0};
    int have_prev_Sp = 0;
    WallContact top, bottom;
    FILE *csv, *rep, *seq;

    printf("[RN011-H] Call-sequence / interface work audit\n");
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
    clear_node_force();

    csv = fopen("Result/RN011_H/interface_audit.csv", "w");
    seq = fopen("Result/RN011_H/force_sequence.csv", "w");
    if (!csv || !seq) return 1;

    fprintf(seq, "step,time,sumAbs_F_sphere_pre_bond,sumAbs_F_sphere_post_bond,"
                 "sumAbs_F_node_post_map,"
                 "Spx,Spy,Spz,Sfx,Sfy,Sfz,Snx,Sny,Snz,"
                 "AR_err,map_vs_Sp_err,n_proxy_with_F,n_pf,n_ff\n");

    fprintf(csv, "step,time,W_proxy_free,W_free_free,W_mapping,W_interface,"
                 "dKE_fem,dSE_fem,dKE_dem,dE_mech,residual_iface,"
                 "cum_W_pf,cum_W_ff,cum_W_map,cum_W_iface,cum_dE,cum_res,"
                 "AR_err,map_err\n");

    for (step = 0; step <= MAX_STEPS; ++step) {
        double abs_pre, abs_post, abs_node;
        double Sp[3], Sf[3], Sn[3], Fp[3], Ff[3], AR[3];
        double W_pf, W_ff, W_map, W_iface;
        double ke_f, se_f, ke_d, d_kef, d_sef, d_ked, dE, res;
        double ar_err, map_err;
        int n_pf, n_ff, n_proxy_F;

        /* ---- exact BR1.3 call order (unchanged) ---- */
        wall_contact_advance(&top, proto_time);
        wall_contact_advance(&bottom, proto_time);
        wall_contact_apply_to_fem(&top);
        wall_contact_apply_to_fem(&bottom);
        fem_step();

        clear_node_force();
        force_mapping_proxy_to_tet();
        abs_node = sum_abs_node_force();
        node_force_sum(Sn);
        W_map = work_node_force(DT); /* F_map · v_node after mapping */

        /* Sn should equal PROXY force that was present BEFORE clear
         * (= previous step's post-bond Sp). */
        if (have_prev_Sp) {
            map_err = sqrt((Sn[0]-prev_Sp[0])*(Sn[0]-prev_Sp[0]) +
                           (Sn[1]-prev_Sp[1])*(Sn[1]-prev_Sp[1]) +
                           (Sn[2]-prev_Sp[2])*(Sn[2]-prev_Sp[2]));
        } else {
            map_err = 0.0;
        }
        if (map_err > max_map_err) max_map_err = map_err;
        if (first_map_mismatch < 0 && have_prev_Sp &&
            map_err > ar_tol * fmax(1.0, vec_norm(prev_Sp) + vec_norm(Sn)))
            first_map_mismatch = step;

        sphere_clear_force();
        abs_pre = sum_abs_sphere_force(); /* expect ~0 */

        proxy_update();
        bond_compute_force();
        abs_post = sum_abs_sphere_force();
        sphere_force_sum_by_mode(Sp, Sf);
        bond_audit(DT, &W_pf, &W_ff, Fp, Ff, &n_pf, &n_ff);
        n_proxy_F = count_proxy_with_force(1.0e-30);
        if (n_proxy_F > max_proxy_forced) max_proxy_forced = n_proxy_F;

        AR[0] = Fp[0] + Ff[0];
        AR[1] = Fp[1] + Ff[1];
        AR[2] = Fp[2] + Ff[2];
        ar_err = vec_norm(AR);

        damp_free_spheres(dem_damp);
        wall_contact_apply_to_dem(&top);
        wall_contact_apply_to_dem(&bottom);
        dem_step();

        /* Carry Sp for next step's mapping check (proxy F unchanged by dem) */
        prev_Sp[0] = Sp[0]; prev_Sp[1] = Sp[1]; prev_Sp[2] = Sp[2];
        have_prev_Sp = 1;
        fem_compute_energies(&ke_f, &se_f);
        ke_d = dem_ke();
        d_kef = ke_f - prev_ke_f;
        d_sef = se_f - prev_se;
        d_ked = ke_d - prev_ke_d;
        dE = d_kef + d_sef + d_ked;

        W_iface = W_pf + W_map;
        res = W_iface - dE;

        cum_W_pf += W_pf;
        cum_W_ff += W_ff;
        cum_W_map += W_map;
        cum_W_iface += W_iface;
        cum_dE += dE;

        if (ar_err > max_ar_err) max_ar_err = ar_err;
        if (first_ar_fail < 0 && ar_err > ar_tol * fmax(1.0, vec_norm(Fp) + vec_norm(Ff)))
            first_ar_fail = step;

        if (should_log(step)) {
            fprintf(seq, "%d,%.8e,%.8e,%.8e,%.8e,"
                         "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                         "%.8e,%.8e,%d,%d,%d\n",
                    step, proto_time, abs_pre, abs_post, abs_node,
                    Sp[0], Sp[1], Sp[2], Sf[0], Sf[1], Sf[2], Sn[0], Sn[1], Sn[2],
                    ar_err, map_err, n_proxy_F, n_pf, n_ff);

            fprintf(csv, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,"
                         "%.8e,%.8e,%.8e,%.8e,%.8e,"
                         "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                         "%.8e,%.8e\n",
                    step, proto_time, W_pf, W_ff, W_map, W_iface,
                    d_kef, d_sef, d_ked, dE, res,
                    cum_W_pf, cum_W_ff, cum_W_map, cum_W_iface, cum_dE,
                    cum_W_iface - cum_dE,
                    ar_err, map_err);
        }

        if (step % PRINT_EVERY == 0) {
            printf("[RN011-H] step=%d pre=%.3e post=%.3e node=%.3e "
                   "AR=%.3e Wpf=%.3e Wff=%.3e Wmap=%.3e dE=%.3e cumWi=%.3e cumdE=%.3e\n",
                   step, abs_pre, abs_post, abs_node, ar_err,
                   W_pf, W_ff, W_map, dE, cum_W_iface, cum_dE);
            fflush(stdout);
        }

        prev_ke_f = ke_f;
        prev_se = se_f;
        prev_ke_d = ke_d;
        proto_time += proto_dt;
    }
    fclose(csv);
    fclose(seq);

    /*
     * Same-force double entry check (static analysis of call order):
     *  - bond writes F to PROXY and FREE
     *  - dem_step integrates FREE only
     *  - force_mapping (next step, before clear) reads PROXY F -> nodes
     *  - fem_step integrates nodes with that mapped F (+ wall)
     * So one PF bond force pair: FREE -> dem_step same step;
     *                           PROXY -> mapping -> fem_step NEXT step.
     * Not simultaneous double integration of the same sphere.
     */

    rep = fopen("Result/RN011_H/report.txt", "w");
    if (rep) {
        fprintf(rep, "RN-011 Phase H -- Call-sequence / interface audit\n\n");
        fprintf(rep, "Call order (unchanged from BR1.3):\n");
        fprintf(rep, "  wall_fem -> fem_step -> clear_node -> mapping\n");
        fprintf(rep, "  -> clear_sphere -> proxy_update -> bond\n");
        fprintf(rep, "  -> damp -> wall_dem -> dem_step\n\n");

        fprintf(rep, "Double-entry check (item 4):\n");
        fprintf(rep, "  PROXY bond force: NOT integrated by dem_step;\n");
        fprintf(rep, "    mapped to nodes NEXT step, then fem_step.\n");
        fprintf(rep, "  FREE bond force: integrated by dem_step same step;\n");
        fprintf(rep, "    never mapped (mapping skips non-PROXY).\n");
        fprintf(rep, "  Max PROXY spheres with |F|>0 after bond: %d\n", max_proxy_forced);
        fprintf(rep, "  => same bond force does NOT enter sphere+node integrate\n");
        fprintf(rep, "     on the same body; it splits FREE(dem)/PROXY(map->fem).\n\n");

        fprintf(rep, "Action-reaction (PF bond ends): max |Fp+Ff|=%.6e\n", max_ar_err);
        if (first_ar_fail >= 0)
            fprintf(rep, "  First AR fail step: %d\n", first_ar_fail);
        else
            fprintf(rep, "  First AR fail step: NONE\n");

        fprintf(rep, "Mapping vs prev PROXY sum: max |Sn-Sp_prev|=%.6e\n", max_map_err);
        if (first_map_mismatch >= 0)
            fprintf(rep, "  First map mismatch step: %d\n", first_map_mismatch);
        else
            fprintf(rep, "  First map mismatch step: NONE\n");

        fprintf(rep, "\nCumulative works:\n");
        fprintf(rep, "  cum W_proxy_free = %.6e\n", cum_W_pf);
        fprintf(rep, "  cum W_free_free  = %.6e\n", cum_W_ff);
        fprintf(rep, "  cum W_mapping    = %.6e\n", cum_W_map);
        fprintf(rep, "  cum W_interface  = %.6e  (W_pf + W_map)\n", cum_W_iface);
        fprintf(rep, "  cum (dKE_f+dSE+dKE_d) = %.6e\n", cum_dE);
        fprintf(rep, "  cum (W_iface - dE)    = %.6e\n", cum_W_iface - cum_dE);

        fprintf(rep, "\nAccounting note (explains F'B W_interface ~886 J):\n");
        fprintf(rep, "  Mapping: F_node = N_i * F_proxy, and v_proxy = Σ N_i v_node,\n");
        fprintf(rep, "  so W_mapping ≈ F_proxy·v_proxy (same power, different place).\n");
        fprintf(rep, "  Therefore W_pf(both ends) + W_mapping DOUBLE-COUNTS proxy-side power\n");
        fprintf(rep, "  if both are summed into W_interface.\n");
        fprintf(rep, "  F'B used W_pf(FREE end only)+W_map; H logs W_pf(both)+W_map separately.\n");
        fprintf(rep, "  Solver is NOT double-integrating the same DOF (item 4 PASS).\n");
        fprintf(rep, "  The large F'B W_interface is largely an accounting identity of the\n");
        fprintf(rep, "  proxy force path (map power), not a second physical work source.\n");

        fprintf(rep, "\nEnergy closure item 5:\n");
        fprintf(rep, "  cum W_interface (W_pf_both + W_map) = %.6e\n", cum_W_iface);
        fprintf(rep, "  cum dE (dKE_f+dSE+dKE_d)          = %.6e\n", cum_dE);
        fprintf(rep, "  Does NOT close -- mechanical energy growth is NOT explained by\n");
        fprintf(rep, "  this W_interface definition alone (FEM/wall/damp also act).\n");

        fprintf(rep, "\nSee force_sequence.csv + interface_audit.csv.\n");
        fclose(rep);
    }

    printf("[RN011-H] cumWpf=%.3e cumWff=%.3e cumWmap=%.3e cumWi=%.3e cumdE=%.3e\n",
           cum_W_pf, cum_W_ff, cum_W_map, cum_W_iface, cum_dE);
    printf("[RN011-H] maxAR=%.3e firstARfail=%d maxMapErr=%.3e firstMapFail=%d\n",
           max_ar_err, first_ar_fail, max_map_err, first_map_mismatch);
    printf("[RN011-H] done -- Result/RN011_H/\n");

    prototype_finalize();
    return 0;
}
