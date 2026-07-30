/*
 * RN-011 Phase F' A -- Per-force work + energy closure (D2 setup)
 *
 * Same frozen D2 params: DEM + Wall + Bond, no FEM.
 * Diagnostic only: kn / damp / integrator untouched.
 *
 * Question (unique):
 *   Is the Wall→DEM energy chain bookkeeping-closed?
 *
 *   Bonds are INTERNAL: counted via dPE_bond, NOT via W_bond on the
 *   left-hand side (W_bond is still logged for diagnostics).
 *
 *   Residual = (W_wall + W_damp)
 *            - (dKE_dem + dPE_bond + dU_contact)
 *
 *   Ideal (user): W_wall ≈ dKE + dU_c + D,  D = -W_damp (>=0 if dissipative)
 *
 * Also logs kinematic wall work W_wall_kin = R_top * d(offset)
 * for comparison (not in Residual).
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

/* Birth-style flag on |Residual| (per-step), same floors as D2 imb */
#define RES_ABS_FLOOR 1.0e-2
#define RES_RATIO     10.0

static double *snap_fx = 0;
static double *snap_fy = 0;
static double *snap_fz = 0;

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

static int alloc_snap(void)
{
    size_t n = (size_t)proto_cap_sphere;
    snap_fx = (double *)calloc(n, sizeof(double));
    snap_fy = (double *)calloc(n, sizeof(double));
    snap_fz = (double *)calloc(n, sizeof(double));
    return (snap_fx && snap_fy && snap_fz) ? 0 : -1;
}

static void free_snap(void)
{
    free(snap_fx); free(snap_fy); free(snap_fz);
    snap_fx = snap_fy = snap_fz = 0;
}

static void save_force(void)
{
    int s;
    for (s = 0; s < sphere_num; ++s) {
        snap_fx[s] = sphere_fx[s];
        snap_fy[s] = sphere_fy[s];
        snap_fz[s] = sphere_fz[s];
    }
}

/* Work of force INCREMENT since last save: Σ (F-snap)·v · dt */
static double work_increment(double dt)
{
    int s;
    double W = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        double dfx, dfy, dfz;
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        dfx = sphere_fx[s] - snap_fx[s];
        dfy = sphere_fy[s] - snap_fy[s];
        dfz = sphere_fz[s] - snap_fz[s];
        W += (dfx * sphere_vx[s] + dfy * sphere_vy[s] + dfz * sphere_vz[s]) * dt;
    }
    return W;
}

/* Absolute work of current total force (after clear + writers): Σ F·v·dt */
static double work_current(double dt)
{
    int s;
    double W = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        W += (sphere_fx[s]*sphere_vx[s] + sphere_fy[s]*sphere_vy[s] + sphere_fz[s]*sphere_vz[s]) * dt;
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

    int step, i, first_break = -1;
    double top_offset_prev = 0.0;
    double cum_W_wall = 0.0, cum_W_bond = 0.0, cum_W_damp = 0.0;
    double cum_W_kin = 0.0, cum_residual = 0.0;
    double max_abs_res = 0.0, max_abs_cum_res = 0.0;
    int max_res_step = 0, max_cum_step = 0;
    WallContact top, bottom;
    FILE *csv, *rep;

    printf("[RN011-FpA] Per-force work closure (D2 setup)\n");
    ensure_dirs();

    if (prototype_initialize(0, 0, 32768, 262144) != 0) return 1;
    if (alloc_snap() != 0) return 1;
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
            "step,time,"
            "W_wall,W_bond,W_damp,W_ext,"
            "dKE_dem,dPE_bond,dU_contact,U_contact,"
            "Residual,cum_W_wall,cum_W_bond,cum_W_damp,cum_Residual,"
            "W_wall_kin,cum_W_wall_kin,"
            "ct_top,ct_bot,max_pen_top,max_pen_bot\n");

    for (step = 0; step <= MAX_STEPS; ++step) {
        double W_bond, W_damp, W_wall, W_sum, W_kin;
        double ke_pre, pe_pre, U_pre, ke, pe, U_after;
        double d_ke, d_pe, d_U, residual;
        double U_top, U_bot, U_top2, U_bot2, mp_top, mp_bot;
        int ct_top, ct_bot;

        wall_contact_advance(&top, proto_time);
        wall_contact_advance(&bottom, proto_time);

        sphere_clear_force();

        /* Bond */
        bond_compute_force();
        W_bond = work_current(DT);
        save_force();

        /* DEM viscous damp (same alpha as D2) */
        damp_free_spheres(dem_damp);
        W_damp = work_increment(DT);
        save_force();

        /* Wall */
        wall_contact_apply_to_dem(&top);
        wall_contact_apply_to_dem(&bottom);
        W_wall = work_increment(DT);

        wall_dem_U(&top, &U_top, &ct_top, &mp_top);
        wall_dem_U(&bottom, &U_bot, &ct_bot, &mp_bot);
        U_pre = U_top + U_bot;
        ke_pre = dem_ke();
        pe_pre = bond_pe();

        dem_step();

        ke = dem_ke();
        pe = bond_pe();
        wall_dem_U(&top, &U_top2, &ct_top, &mp_top);
        wall_dem_U(&bottom, &U_bot2, &ct_bot, &mp_bot);
        U_after = U_top2 + U_bot2;

        d_ke = ke - ke_pre;
        d_pe = pe - pe_pre;
        d_U = U_after - U_pre;
        /* External/dissipative only: bond energy is in dPE, not W_bond */
        W_sum = W_wall + W_damp;
        residual = W_sum - (d_ke + d_pe + d_U);

        W_kin = top.reaction_dem * (top.cur_offset - top_offset_prev);
        top_offset_prev = top.cur_offset;

        cum_W_wall += W_wall;
        cum_W_bond += W_bond;
        cum_W_damp += W_damp;
        cum_W_kin += W_kin;
        cum_residual += residual;

        if (fabs(residual) > fabs(max_abs_res)) {
            max_abs_res = residual;
            max_res_step = step;
        }
        if (fabs(cum_residual) > fabs(max_abs_cum_res)) {
            max_abs_cum_res = cum_residual;
            max_cum_step = step;
        }
        if (first_break < 0 && step > 0 &&
            fabs(residual) > RES_ABS_FLOOR &&
            fabs(residual) > RES_RATIO * fmax(fabs(W_sum), 1.0e-30)) {
            first_break = step;
        }

        if (should_log(step)) {
            fprintf(csv,
                    "%d,%.8e,"
                    "%.8e,%.8e,%.8e,%.8e,"
                    "%.8e,%.8e,%.8e,%.8e,"
                    "%.8e,%.8e,%.8e,%.8e,%.8e,"
                    "%.8e,%.8e,"
                    "%d,%d,%.8e,%.8e\n",
                    step, proto_time,
                    W_wall, W_bond, W_damp, W_sum,
                    d_ke, d_pe, d_U, U_after,
                    residual, cum_W_wall, cum_W_bond, cum_W_damp, cum_residual,
                    W_kin, cum_W_kin,
                    ct_top, ct_bot, mp_top, mp_bot);
        }
        if (step % PRINT_EVERY == 0) {
            printf("[RN011-FpA] step=%d Ww=%.3e Wb=%.3e Wd=%.3e "
                   "dKE=%.3e dU=%.3e res=%.3e cumR=%.3e ct=%d/%d\n",
                   step, W_wall, W_bond, W_damp, d_ke, d_U, residual,
                   cum_residual, ct_top, ct_bot);
            fflush(stdout);
        }

        proto_time += proto_dt;
    }
    fclose(csv);

    rep = fopen("Result/RN011_FpA/report.txt", "w");
    if (rep) {
        fprintf(rep, "RN-011 Phase F' A -- Per-force work + energy closure (D2)\n\n");
        fprintf(rep, "Residual = (W_wall+W_damp) - (dKE+dPE_bond+dU_contact)\n");
        fprintf(rep, "  (W_bond logged only; bond energy lives in dPE_bond)\n");
        fprintf(rep, "W_* = Sigma F_component · v · dt  (pre-integrate v)\n");
        fprintf(rep, "W_wall_kin = R_top * d(offset)  (logged, not in Residual)\n\n");
        fprintf(rep, "spheres=%d bonds=%d\n", sphere_num, bond_num);
        fprintf(rep, "Max |per-step Residual|=%.6e at step %d\n", max_abs_res, max_res_step);
        fprintf(rep, "Max |cum Residual|=%.6e at step %d\n", max_abs_cum_res, max_cum_step);
        fprintf(rep, "cum W_wall=%.6e  cum W_bond(diag)=%.6e  cum W_damp=%.6e\n",
                cum_W_wall, cum_W_bond, cum_W_damp);
        fprintf(rep, "cum W_wall_kin=%.6e\n", cum_W_kin);
        fprintf(rep, "cum Residual=%.6e\n", cum_residual);
        if (first_break >= 0)
            fprintf(rep, "First Residual break step: %d\n", first_break);
        else
            fprintf(rep, "First Residual break step: NONE in [0, %d]\n", MAX_STEPS);
        fprintf(rep, "\nGate for F' B:\n");
        fprintf(rep, "  CLOSED if |cum Residual| << |cum W_wall| (bookkeeping).\n");
        fprintf(rep, "  Note: CLOSED does not mean W_wall ~= W_wall_kin;\n");
        fprintf(rep, "  F·v vs motor work is a separate physical question.\n");
        fclose(rep);
    }

    printf("[RN011-FpA] cumWw=%.3e cumWb=%.3e cumWd=%.3e cumR=%.3e "
           "cumWkin=%.3e break=%d\n",
           cum_W_wall, cum_W_bond, cum_W_damp, cum_residual, cum_W_kin, first_break);
    printf("[RN011-FpA] done -- Result/RN011_FpA/\n");

    free_snap();
    prototype_finalize();
    return 0;
}
