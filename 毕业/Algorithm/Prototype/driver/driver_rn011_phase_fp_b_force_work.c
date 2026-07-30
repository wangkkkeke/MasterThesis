/*
 * RN-011 Phase F' B -- Per-force work + energy closure (BR1.3 full system)
 *
 * Runs ONLY after F' A bookkeeping gate passed.
 * Same frozen BR1.3 params. Diagnostic only.
 *
 * Logged work channels (diagnostics):
 *   W_wall      = W_wall_fem + W_wall_dem
 *   W_bond      = FF-bond F·v on both ends (diag; energy in dPE)
 *   W_interface = PF-bond F·v on FREE end + mapping F·v on nodes (diag)
 *   W_fem_damp  = FEM viscous damp F·v (known alpha)
 *   W_dem_damp  = DEM viscous damp F·v
 *
 * Gate residual (same rule as F' A -- internals via potentials):
 *   Residual = (W_wall + W_fem_damp + W_dem_damp)
 *            - (dKE_fem + dSE_fem + dKE_dem + dPE_bond + dU_contact)
 *
 * Result/RN011_FpB/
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
#define MAX_STEPS    280000
#define T_RAMP       4.0e-3
#define LOG_EVERY    500
#define LOG_FINE_LO  160000
#define LOG_FINE_HI  240000
#define LOG_FINE_EVERY 50
#define PRINT_EVERY  20000

#define RES_ABS_FLOOR 1.0e-2
#define RES_RATIO     10.0

static const int FEM_PHYSICAL_IDS[2] = {1, 3};

static double *snap_nfx = 0, *snap_nfy = 0, *snap_nfz = 0;
static double *snap_sfx = 0, *snap_sfy = 0, *snap_sfz = 0;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\RN011_FpB mkdir Result\\RN011_FpB");
#else
    system("mkdir -p Result/RN011_FpB");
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

static int alloc_snaps(void)
{
    size_t nn = (size_t)proto_cap_node;
    size_t ns = (size_t)proto_cap_sphere;
    snap_nfx = (double *)calloc(nn, sizeof(double));
    snap_nfy = (double *)calloc(nn, sizeof(double));
    snap_nfz = (double *)calloc(nn, sizeof(double));
    snap_sfx = (double *)calloc(ns, sizeof(double));
    snap_sfy = (double *)calloc(ns, sizeof(double));
    snap_sfz = (double *)calloc(ns, sizeof(double));
    return (snap_nfx && snap_nfy && snap_nfz && snap_sfx && snap_sfy && snap_sfz) ? 0 : -1;
}

static void free_snaps(void)
{
    free(snap_nfx); free(snap_nfy); free(snap_nfz);
    free(snap_sfx); free(snap_sfy); free(snap_sfz);
}

static void save_node_force(void)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        snap_nfx[i] = node_fx[i];
        snap_nfy[i] = node_fy[i];
        snap_nfz[i] = node_fz[i];
    }
}

static void save_sphere_force(void)
{
    int s;
    for (s = 0; s < sphere_num; ++s) {
        snap_sfx[s] = sphere_fx[s];
        snap_sfy[s] = sphere_fy[s];
        snap_sfz[s] = sphere_fz[s];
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
        double dfx = node_fx[i] - snap_nfx[i];
        double dfy = node_fy[i] - snap_nfy[i];
        double dfz = node_fz[i] - snap_nfz[i];
        W += (dfx*node_vx[i] + dfy*node_vy[i] + dfz*node_vz[i]) * dt;
    }
    return W;
}

static double work_sphere_increment(double dt)
{
    int s;
    double W = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        double dfx, dfy, dfz;
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        dfx = sphere_fx[s] - snap_sfx[s];
        dfy = sphere_fy[s] - snap_sfy[s];
        dfz = sphere_fz[s] - snap_sfz[s];
        W += (dfx*sphere_vx[s] + dfy*sphere_vy[s] + dfz*sphere_vz[s]) * dt;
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

/* Diagnostic: split bond power into FF vs PF (FREE-end only for PF). */
static void bond_work_split(double dt, double *W_ff, double *W_pf)
{
    int b;
    double wff = 0.0, wpf = 0.0;
    const double eps = 1.0e-30;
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
            wff += (fx*sphere_vx[a] + fy*sphere_vy[a] + fz*sphere_vz[a]) * dt;
            wff += (-fx*sphere_vx[c] - fy*sphere_vy[c] - fz*sphere_vz[c]) * dt;
        } else if ((ma == MOTION_PROXY && mc == MOTION_FREE) ||
                   (ma == MOTION_FREE && mc == MOTION_PROXY)) {
            if (ma == MOTION_FREE)
                wpf += (fx*sphere_vx[a] + fy*sphere_vy[a] + fz*sphere_vz[a]) * dt;
            if (mc == MOTION_FREE)
                wpf += (-fx*sphere_vx[c] - fy*sphere_vy[c] - fz*sphere_vz[c]) * dt;
        }
    }
    *W_ff = wff;
    *W_pf = wpf;
}

static void wall_dem_U(const WallContact *w, double *U_out, int *n_contact)
{
    int i;
    double U = 0.0;
    int nc = 0;
    for (i = 0; i < sphere_num; ++i) {
        double x, y, z, R, wall_y, pen, y0, d;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        x = sphere_x[i]; y = sphere_y[i]; z = sphere_z[i]; R = sphere_radius[i];
        if (x < w->x_lo || x > w->x_hi) continue;
        y0 = w->profile ? (w->profile(x, z, w->profile_ctx) + w->y_ref) : w->y_ref;
        wall_y = y0 + w->cur_offset;
        if (w->normal_sign < 0) {
            pen = (y + R) - wall_y;
            if (pen <= -w->gap_tol) continue;
        } else {
            pen = wall_y - (y - R);
            if (pen <= -w->gap_tol) continue;
        }
        d = pen + w->gap_tol;
        if (d < 0.0) d = 0.0;
        U += 0.5 * w->kn * d * d;
        nc++;
    }
    *U_out = U;
    *n_contact = nc;
}

static void wall_fem_U(const WallContact *w, double *U_out, int *n_contact)
{
    int i;
    double U = 0.0;
    int nc = 0;
    for (i = 0; i < node_num; ++i) {
        double x = node_x[i], y = node_y[i], z = node_z[i];
        double wall_y, pen, d;
        if (x < w->x_lo || x > w->x_hi) continue;
        wall_y = (w->profile ? (w->profile(x, z, w->profile_ctx) + w->y_ref) : w->y_ref)
                 + w->cur_offset;
        if (w->normal_sign < 0) {
            pen = y - wall_y;
            if (pen <= -w->gap_tol) continue;
        } else {
            pen = wall_y - y;
            if (pen <= -w->gap_tol) continue;
        }
        d = pen + w->gap_tol;
        if (d < 0.0) d = 0.0;
        U += 0.5 * w->kn * d * d;
        nc++;
    }
    *U_out = U;
    *n_contact = nc;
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

    int step, first_break = -1;
    double cum_W_wall = 0.0, cum_W_bond = 0.0, cum_W_iface = 0.0;
    double cum_W_fdamp = 0.0, cum_W_ddamp = 0.0, cum_W_map = 0.0;
    double cum_residual = 0.0, cum_W_kin = 0.0;
    double max_abs_res = 0.0, top_offset_prev = 0.0;
    int max_res_step = 0;
    WallContact top, bottom;
    FILE *csv, *rep;

    printf("[RN011-FpB] Per-force work closure (BR1.3 full system)\n");
    ensure_dirs();

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0) return 1;
    if (alloc_snaps() != 0) return 1;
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

    csv = fopen("Result/RN011_FpB/energy_closure.csv", "w");
    if (!csv) return 1;
    fprintf(csv,
            "step,time,"
            "W_wall,W_bond,W_interface,W_fem_damp,W_dem_damp,W_map,"
            "dKE_dem,dKE_fem,dSE_fem,dPE_bond,dU_contact,U_contact,"
            "Residual,cum_W_wall,cum_W_bond,cum_W_interface,cum_Residual,"
            "W_wall_kin,cum_W_wall_kin,"
            "ct_dem_top,ct_dem_bot,ct_fem_top,ct_fem_bot\n");

    for (step = 0; step <= MAX_STEPS; ++step) {
        double W_map, W_wall_fem, W_wall_dem, W_wall, W_ff, W_pf, W_iface;
        double W_fdamp, W_ddamp, W_kin, residual;
        double ke_f0, se_f0, ke_d0, pe0, U0, ke_f1, se_f1, ke_d1, pe1, U1;
        double d_kef, d_sef, d_ked, d_pe, d_U;
        double Ud_t, Ud_b, Uf_t, Uf_b, Ud_t2, Ud_b2, Uf_t2, Uf_b2;
        int cd_t, cd_b, cf_t, cf_b;

        wall_contact_advance(&top, proto_time);
        wall_contact_advance(&bottom, proto_time);

        /* Carry-over mapping from previous step (external to FEM this step) */
        W_map = work_node_current(DT);

        save_node_force();
        wall_contact_apply_to_fem(&top);
        wall_contact_apply_to_fem(&bottom);
        W_wall_fem = work_node_increment(DT);

        W_fdamp = fem_damp_work(fem_damp, DT);

        fem_compute_energies(&ke_f0, &se_f0);
        wall_fem_U(&top, &Uf_t, &cf_t);
        wall_fem_U(&bottom, &Uf_b, &cf_b);

        fem_step();

        clear_node_force();
        force_mapping_proxy_to_tet();
        /* mapping counted next step as W_map */

        sphere_clear_force();
        proxy_update();
        bond_compute_force();
        bond_work_split(DT, &W_ff, &W_pf);

        save_sphere_force();
        damp_free_spheres(dem_damp);
        W_ddamp = work_sphere_increment(DT);
        save_sphere_force();

        wall_contact_apply_to_dem(&top);
        wall_contact_apply_to_dem(&bottom);
        W_wall_dem = work_sphere_increment(DT);

        wall_dem_U(&top, &Ud_t, &cd_t);
        wall_dem_U(&bottom, &Ud_b, &cd_b);
        U0 = Ud_t + Ud_b + Uf_t + Uf_b;
        ke_d0 = dem_ke();
        pe0 = bond_pe();

        dem_step();

        fem_compute_energies(&ke_f1, &se_f1);
        ke_d1 = dem_ke();
        pe1 = bond_pe();
        wall_dem_U(&top, &Ud_t2, &cd_t);
        wall_dem_U(&bottom, &Ud_b2, &cd_b);
        wall_fem_U(&top, &Uf_t2, &cf_t);
        wall_fem_U(&bottom, &Uf_b2, &cf_b);
        U1 = Ud_t2 + Ud_b2 + Uf_t2 + Uf_b2;

        d_kef = ke_f1 - ke_f0;
        d_sef = se_f1 - se_f0;
        d_ked = ke_d1 - ke_d0;
        d_pe = pe1 - pe0;
        d_U = U1 - U0;

        W_wall = W_wall_fem + W_wall_dem;
        W_iface = W_pf + W_map; /* PF free-end + mapping into FEM */
        residual = (W_wall + W_fdamp + W_ddamp)
                   - (d_kef + d_sef + d_ked + d_pe + d_U);

        W_kin = (top.reaction_fem + top.reaction_dem) * (top.cur_offset - top_offset_prev);
        top_offset_prev = top.cur_offset;

        cum_W_wall += W_wall;
        cum_W_bond += W_ff;
        cum_W_iface += W_iface;
        cum_W_fdamp += W_fdamp;
        cum_W_ddamp += W_ddamp;
        cum_W_map += W_map;
        cum_W_kin += W_kin;
        cum_residual += residual;

        if (fabs(residual) > fabs(max_abs_res)) {
            max_abs_res = residual;
            max_res_step = step;
        }
        if (first_break < 0 && step > 0 &&
            fabs(residual) > RES_ABS_FLOOR &&
            fabs(residual) > RES_RATIO * fmax(fabs(W_wall + W_fdamp + W_ddamp), 1.0e-30)) {
            first_break = step;
        }

        if (should_log(step)) {
            fprintf(csv,
                    "%d,%.8e,"
                    "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                    "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                    "%.8e,%.8e,%.8e,%.8e,%.8e,"
                    "%.8e,%.8e,"
                    "%d,%d,%d,%d\n",
                    step, proto_time,
                    W_wall, W_ff, W_iface, W_fdamp, W_ddamp, W_map,
                    d_ked, d_kef, d_sef, d_pe, d_U, U1,
                    residual, cum_W_wall, cum_W_bond, cum_W_iface, cum_residual,
                    W_kin, cum_W_kin,
                    cd_t, cd_b, cf_t, cf_b);
        }
        if (step % PRINT_EVERY == 0) {
            printf("[RN011-FpB] step=%d Ww=%.3e Wb=%.3e Wi=%.3e "
                   "dKEf=%.3e dKEd=%.3e dSE=%.3e res=%.3e cumR=%.3e cumWw=%.3e\n",
                   step, W_wall, W_ff, W_iface, d_kef, d_ked, d_sef,
                   residual, cum_residual, cum_W_wall);
            fflush(stdout);
        }

        proto_time += proto_dt;
    }
    fclose(csv);

    rep = fopen("Result/RN011_FpB/report.txt", "w");
    if (rep) {
        fprintf(rep, "RN-011 Phase F' B -- Per-force work + energy closure (BR1.3)\n\n");
        fprintf(rep, "Residual = (W_wall+W_fem_damp+W_dem_damp)\n");
        fprintf(rep, "         - (dKE_fem+dSE_fem+dKE_dem+dPE_bond+dU_contact)\n");
        fprintf(rep, "W_bond / W_interface logged as diagnostics (energy via PE/SE).\n");
        fprintf(rep, "W_interface = W_PF_free + W_map\n\n");
        fprintf(rep, "cum W_wall=%.6e\n", cum_W_wall);
        fprintf(rep, "cum W_bond(FF diag)=%.6e\n", cum_W_bond);
        fprintf(rep, "cum W_interface=%.6e\n", cum_W_iface);
        fprintf(rep, "cum W_map=%.6e\n", cum_W_map);
        fprintf(rep, "cum W_fem_damp=%.6e\n", cum_W_fdamp);
        fprintf(rep, "cum W_dem_damp=%.6e\n", cum_W_ddamp);
        fprintf(rep, "cum W_wall_kin=%.6e\n", cum_W_kin);
        fprintf(rep, "cum Residual=%.6e\n", cum_residual);
        fprintf(rep, "Max |per-step Residual|=%.6e at step %d\n", max_abs_res, max_res_step);
        if (first_break >= 0)
            fprintf(rep, "First Residual break step: %d\n", first_break);
        else
            fprintf(rep, "First Residual break step: NONE in [0, %d]\n", MAX_STEPS);
        fclose(rep);
    }

    printf("[RN011-FpB] cumWw=%.3e cumWb=%.3e cumWi=%.3e cumR=%.3e break=%d\n",
           cum_W_wall, cum_W_bond, cum_W_iface, cum_residual, first_break);
    printf("[RN011-FpB] done -- Result/RN011_FpB/\n");

    free_snaps();
    prototype_finalize();
    return 0;
}
