/*
 * RN-011 Phase F' A -- Energy closure (D2: DEM + Wall, no FEM)
 *
 * Diagnostic only. Same frozen D2 params. Does not change kn/damping/integrator.
 *
 * Per force writer, accumulate work with midpoint velocity (matches dem_step
 * semi-implicit Euler identity for constant F over one step):
 *   W = sum F · 0.5*(v_pre + v_post) * dt
 *
 * Columns (energy closure table):
 *   W_wall, W_bond, W_damp, dKE, dPE_bond, dU_contact, Residual
 * where
 *   Residual = (W_wall + W_bond + W_damp) - (dKE + dPE + dU_c)
 *
 * Question for A:
 *   Does Wall→DEM bookkeeping close? If yes, proceed to F' B (BR1).
 *   If Residual blows while writers are single-pass, bug is in Wall–DEM.
 *
 * Result/RN011_FpA/
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "dem_boundary_completion.h"
#include "contact_wall.h"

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
#define LOG_FINE_LO  200000
#define LOG_FINE_HI  260000
#define LOG_FINE_EVERY 50
#define PRINT_EVERY  20000

/* Residual jump detector (same spirit as D2 birth, but on Residual) */
#define RES_ABS_FLOOR 1.0e-4
#define RES_RATIO     10.0

static double *snap_fx, *snap_fy, *snap_fz;
static double *vpre_x, *vpre_y, *vpre_z;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\RN011_FpA mkdir Result\\RN011_FpA");
#else
    system("mkdir -p Result/RN011_FpA");
#endif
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
            sphere_motion_mode[count] = MOTION_FREE;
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

static int alloc_audit_bufs(void)
{
    size_t n = (size_t)proto_cap_sphere;
    snap_fx = (double *)calloc(n, sizeof(double));
    snap_fy = (double *)calloc(n, sizeof(double));
    snap_fz = (double *)calloc(n, sizeof(double));
    vpre_x = (double *)calloc(n, sizeof(double));
    vpre_y = (double *)calloc(n, sizeof(double));
    vpre_z = (double *)calloc(n, sizeof(double));
    return (snap_fx && snap_fy && snap_fz && vpre_x && vpre_y && vpre_z) ? 0 : -1;
}

static void free_audit_bufs(void)
{
    free(snap_fx); free(snap_fy); free(snap_fz);
    free(vpre_x); free(vpre_y); free(vpre_z);
    snap_fx = snap_fy = snap_fz = 0;
    vpre_x = vpre_y = vpre_z = 0;
}

static void save_forces(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        snap_fx[i] = sphere_fx[i];
        snap_fy[i] = sphere_fy[i];
        snap_fz[i] = sphere_fz[i];
    }
}

static void save_vpre(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        vpre_x[i] = sphere_vx[i];
        vpre_y[i] = sphere_vy[i];
        vpre_z[i] = sphere_vz[i];
    }
}

/* Work of force *increment* since last save_forces, using midpoint velocity. */
static double work_increment_midpoint(double dt)
{
    int i;
    double W = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        double dFx, dFy, dFz, vx_m, vy_m, vz_m;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        dFx = sphere_fx[i] - snap_fx[i];
        dFy = sphere_fy[i] - snap_fy[i];
        dFz = sphere_fz[i] - snap_fz[i];
        vx_m = 0.5 * (vpre_x[i] + sphere_vx[i]);
        vy_m = 0.5 * (vpre_y[i] + sphere_vy[i]);
        vz_m = 0.5 * (vpre_z[i] + sphere_vz[i]);
        W += (dFx * vx_m + dFy * vy_m + dFz * vz_m) * dt;
    }
    return W;
}

static void wall_dem_U(const WallContact *w, double *U_out, int *n_contact, double *max_pen)
{
    int i;
    double U = 0.0, mp = 0.0;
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
        if (d > mp) mp = d;
        nc++;
    }
    *U_out = U;
    *n_contact = nc;
    *max_pen = mp;
}

static double sum_abs_force(void)
{
    int i;
    double s = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        s += fabs(sphere_fx[i]) + fabs(sphere_fy[i]) + fabs(sphere_fz[i]);
    }
    return s;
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
    const double dem_damp = 150.0;
    const double kn_bond = E * SPACING;
    const double kn_wall = E * SPACING;
    const double sign_pos = 1.0, sign_neg = -1.0;
    const double x_half = RD * sin(THETA_C_DEG * 3.14159265358979323846 / 180.0);
    const double skip_gap_tol = 1.0e-6 * R;

    int step, i;
    int ct_top, ct_bot;
    double mp_top, mp_bot;
    double cum_W_wall = 0.0, cum_W_bond = 0.0, cum_W_damp = 0.0;
    double cum_dKE = 0.0, cum_dPE = 0.0, cum_dU = 0.0, cum_res = 0.0;
    double max_abs_res = 0.0;
    int max_res_step = 0, first_res_jump = -1;
    double sumF_after_clear, sumF_after_bond, sumF_after_damp, sumF_after_wall;
    WallContact top, bottom;
    FILE *csv, *rep;

    printf("[RN011-FpA] Energy closure A -- DEM+Wall (no FEM)\n");
    ensure_dirs();

    if (prototype_initialize(0, 0, 32768, 262144) != 0) return 1;
    if (alloc_audit_bufs() != 0) return 1;
    node_num = 0;
    tet_num = 0;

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

    for (i = 0; i < sphere_num; ++i) sphere_motion_mode[i] = MOTION_FREE;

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

    proto_dt = DT;
    proto_time = 0.0;

    csv = fopen("Result/RN011_FpA/energy_closure.csv", "w");
    if (!csv) return 1;
    fprintf(csv,
            "step,time,W_wall,W_bond,W_damp,dKE,dPE_bond,dU_contact,Residual,"
            "cum_W_wall,cum_W_bond,cum_W_damp,cum_dKE,cum_dPE,cum_dU,cum_Residual,"
            "ke,pe_bond,U_contact,ct_top,ct_bot,max_pen_top,max_pen_bot,"
            "sumF_clear,sumF_bond,sumF_damp,sumF_wall\n");

    for (step = 0; step <= MAX_STEPS; ++step) {
        double U_pre, U_post, U_t, U_b;
        double ke_pre, ke_post, pe_pre, pe_post;
        double W_bond, W_damp, W_wall, dKE, dPE, dU, residual;
        double Wd;

        wall_contact_advance(&top, proto_time);
        wall_contact_advance(&bottom, proto_time);

        save_vpre();
        ke_pre = dem_ke();
        pe_pre = bond_pe();
        wall_dem_U(&top, &U_t, &ct_top, &mp_top);
        wall_dem_U(&bottom, &U_b, &ct_bot, &mp_bot);
        U_pre = U_t + U_b;

        sphere_clear_force();
        sumF_after_clear = sum_abs_force();

        /* ---- Bond ---- */
        save_forces();
        bond_compute_force();
        sumF_after_bond = sum_abs_force();
        /* work deferred until after dem_step (need v_post) — stash F increments */

        /* ---- Damp ---- */
        /* Will compute increments after dem_step via staged snapshots:
         * re-apply path with three force layers stored. */
        {
            /* Store bond forces, then damp, then wall into separate work
             * by re-snapshotting increments AFTER dem_step using saved
             * force layers. Simpler: keep three force arrays. */
        }

        /* Rebuild layered forces into three buffers:
         * After bond: snap = bond F
         * After damp: delta damp
         * After wall: delta wall
         * Then dem_step once; compute three works with midpoint v. */
        {
            static double *Fbx, *Fby, *Fbz, *Fdx, *Fdy, *Fdz, *Fwx, *Fwy, *Fwz;
            static int caps = 0;
            int s;
            if (caps < proto_cap_sphere) {
                free(Fbx); free(Fby); free(Fbz);
                free(Fdx); free(Fdy); free(Fdz);
                free(Fwx); free(Fwy); free(Fwz);
                Fbx = (double *)calloc((size_t)proto_cap_sphere, sizeof(double));
                Fby = (double *)calloc((size_t)proto_cap_sphere, sizeof(double));
                Fbz = (double *)calloc((size_t)proto_cap_sphere, sizeof(double));
                Fdx = (double *)calloc((size_t)proto_cap_sphere, sizeof(double));
                Fdy = (double *)calloc((size_t)proto_cap_sphere, sizeof(double));
                Fdz = (double *)calloc((size_t)proto_cap_sphere, sizeof(double));
                Fwx = (double *)calloc((size_t)proto_cap_sphere, sizeof(double));
                Fwy = (double *)calloc((size_t)proto_cap_sphere, sizeof(double));
                Fwz = (double *)calloc((size_t)proto_cap_sphere, sizeof(double));
                caps = proto_cap_sphere;
                if (!Fbx || !Fby || !Fbz || !Fdx || !Fdy || !Fdz || !Fwx || !Fwy || !Fwz) {
                    fprintf(stderr, "[RN011-FpA] force layer alloc failed\n");
                    return 1;
                }
            }

            /* bond already applied */
            for (s = 0; s < sphere_num; ++s) {
                Fbx[s] = sphere_fx[s]; Fby[s] = sphere_fy[s]; Fbz[s] = sphere_fz[s];
            }

            damp_free_spheres(dem_damp);
            sumF_after_damp = sum_abs_force();
            for (s = 0; s < sphere_num; ++s) {
                Fdx[s] = sphere_fx[s] - Fbx[s];
                Fdy[s] = sphere_fy[s] - Fby[s];
                Fdz[s] = sphere_fz[s] - Fbz[s];
            }

            wall_contact_apply_to_dem(&top);
            wall_contact_apply_to_dem(&bottom);
            sumF_after_wall = sum_abs_force();
            for (s = 0; s < sphere_num; ++s) {
                Fwx[s] = sphere_fx[s] - Fbx[s] - Fdx[s];
                Fwy[s] = sphere_fy[s] - Fby[s] - Fdy[s];
                Fwz[s] = sphere_fz[s] - Fbz[s] - Fdz[s];
            }

            dem_step();

            W_bond = W_damp = W_wall = 0.0;
            for (s = 0; s < sphere_num; ++s) {
                double vx_m, vy_m, vz_m;
                if (sphere_motion_mode[s] != MOTION_FREE) continue;
                vx_m = 0.5 * (vpre_x[s] + sphere_vx[s]);
                vy_m = 0.5 * (vpre_y[s] + sphere_vy[s]);
                vz_m = 0.5 * (vpre_z[s] + sphere_vz[s]);
                W_bond += (Fbx[s]*vx_m + Fby[s]*vy_m + Fbz[s]*vz_m) * DT;
                W_damp += (Fdx[s]*vx_m + Fdy[s]*vy_m + Fdz[s]*vz_m) * DT;
                W_wall += (Fwx[s]*vx_m + Fwy[s]*vy_m + Fwz[s]*vz_m) * DT;
            }
            (void)work_increment_midpoint; /* silence if unused on some compilers */
            (void)Wd;
        }

        ke_post = dem_ke();
        pe_post = bond_pe();
        wall_dem_U(&top, &U_t, &ct_top, &mp_top);
        wall_dem_U(&bottom, &U_b, &ct_bot, &mp_bot);
        U_post = U_t + U_b;

        dKE = ke_post - ke_pre;
        dPE = pe_post - pe_pre;
        dU = U_post - U_pre;
        residual = (W_wall + W_bond + W_damp) - (dKE + dPE + dU);

        cum_W_wall += W_wall;
        cum_W_bond += W_bond;
        cum_W_damp += W_damp;
        cum_dKE += dKE;
        cum_dPE += dPE;
        cum_dU += dU;
        cum_res += residual;

        if (fabs(residual) > fabs(max_abs_res)) {
            max_abs_res = residual;
            max_res_step = step;
        }
        if (first_res_jump < 0 && step > 0 &&
            fabs(residual) > RES_ABS_FLOOR &&
            fabs(residual) > RES_RATIO * fmax(fabs(W_wall) + fabs(W_bond) + fabs(W_damp), 1.0e-30)) {
            first_res_jump = step;
        }

        if (should_log(step)) {
            fprintf(csv,
                    "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                    "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                    "%.8e,%.8e,%.8e,%d,%d,%.8e,%.8e,"
                    "%.8e,%.8e,%.8e,%.8e\n",
                    step, proto_time, W_wall, W_bond, W_damp, dKE, dPE, dU, residual,
                    cum_W_wall, cum_W_bond, cum_W_damp, cum_dKE, cum_dPE, cum_dU, cum_res,
                    ke_post, pe_post, U_post, ct_top, ct_bot, mp_top, mp_bot,
                    sumF_after_clear, sumF_after_bond, sumF_after_damp, sumF_after_wall);
        }
        if (step % PRINT_EVERY == 0) {
            printf("[RN011-FpA] step=%d Ww=%.3e Wb=%.3e Wd=%.3e dKE=%.3e dU=%.3e res=%.3e "
                   "cumWw=%.3e cumRes=%.3e ct=%d/%d sumF0=%.3e\n",
                   step, W_wall, W_bond, W_damp, dKE, dU, residual,
                   cum_W_wall, cum_res, ct_top, ct_bot, sumF_after_clear);
            fflush(stdout);
        }

        proto_time += proto_dt;
    }
    fclose(csv);

    rep = fopen("Result/RN011_FpA/report.txt", "w");
    if (rep) {
        double mech_rhs = cum_dKE + cum_dPE + cum_dU;
        double mech_lhs = cum_W_wall + cum_W_bond + cum_W_damp;
        int closed;
        fprintf(rep, "RN-011 Phase F' A -- Energy closure (DEM + Wall, no FEM)\n\n");
        fprintf(rep, "Residual = (W_wall+W_bond+W_damp) - (dKE+dPE_bond+dU_contact)\n");
        fprintf(rep, "Work uses midpoint velocity (semi-implicit dem_step identity).\n\n");
        fprintf(rep, "spheres=%d bonds=%d\n", sphere_num, bond_num);
        fprintf(rep, "cum W_wall=%.6e\n", cum_W_wall);
        fprintf(rep, "cum W_bond=%.6e\n", cum_W_bond);
        fprintf(rep, "cum W_damp=%.6e\n", cum_W_damp);
        fprintf(rep, "cum dKE=%.6e\n", cum_dKE);
        fprintf(rep, "cum dPE=%.6e\n", cum_dPE);
        fprintf(rep, "cum dU_c=%.6e\n", cum_dU);
        fprintf(rep, "cum Residual=%.6e\n", cum_res);
        fprintf(rep, "LHS cum W=%.6e  RHS cum dE=%.6e\n", mech_lhs, mech_rhs);
        fprintf(rep, "Max |per-step Residual|=%.6e at step %d\n", max_abs_res, max_res_step);
        if (first_res_jump >= 0)
            fprintf(rep, "First Residual jump step: %d\n", first_res_jump);
        else
            fprintf(rep, "First Residual jump step: NONE\n");

        /* Closed if |cum Residual| << |cum W_wall| growth scale, or absolute small */
        closed = (fabs(cum_res) < 1.0e-2) ||
                 (fabs(cum_res) < 0.05 * fmax(fabs(mech_lhs), fabs(mech_rhs) + 1.0e-30));
        fprintf(rep, "\nVERDICT_A: %s\n", closed ? "CLOSED (bookkeeping)" : "NOT_CLOSED");
        if (closed) {
            fprintf(rep, "  Wall-DEM force bookkeeping closes. Energy growth (if any) is\n");
            fprintf(rep, "  carried by W_* terms — do NOT yet call Wall a Bug.\n");
            fprintf(rep, "  Proceed to F' B (BR1) to split coupling writers.\n");
        } else {
            fprintf(rep, "  Residual does not close at DEM+Wall level.\n");
            fprintf(rep, "  STOP before BR1; inspect Wall/Bond/damp/dem_step path.\n");
        }
        fprintf(rep, "\nNote: sumF_clear must stay ~0 (no uncleared force).\n");
        fprintf(rep, "See Result/RN011_FpA/energy_closure.csv\n");
        fclose(rep);
    }

    printf("[RN011-FpA] cumWw=%.3e cumWb=%.3e cumWd=%.3e cumRes=%.3e max|res|=%.3e@%d\n",
           cum_W_wall, cum_W_bond, cum_W_damp, cum_res, max_abs_res, max_res_step);
    printf("[RN011-FpA] done -- Result/RN011_FpA/\n");

    free_audit_bufs();
    prototype_finalize();
    return 0;
}
