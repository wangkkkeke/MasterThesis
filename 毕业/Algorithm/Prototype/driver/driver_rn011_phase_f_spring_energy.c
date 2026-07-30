/*
 * RN-011 Phase F -- Contact Spring Energy Audit
 *
 * Same frozen D2 setup (DEM + Wall, no FEM). Diagnostic only.
 *
 * Question: is F·v work a legitimate release of contact spring energy
 *   U = 0.5 * kn * pen^2, or numerical energy creation?
 *
 * Per step records:
 *   U_contact = sum over active contacts of 0.5*kn*pen^2
 *   dU_contact
 *   W_Fdotv   = sum F_y * v_y * dt
 *   dKE, dPE_bond, dE
 *   residual  = dKE + dPE_bond + dU_contact - W_Fdotv
 *     (no viscous contact damping: residual ~0 => energy closed;
 *      residual << 0 with dKE>>0 and dU~0 => numerical creation)
 *
 * Dense log [200000, 260000]. Result/RN011_F/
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

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\RN011_F mkdir Result\\RN011_F");
#else
    system("mkdir -p Result/RN011_F");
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

/* Accumulate contact spring energy and F·v work for one wall (read-only
 * reconstruction of the same penalty as contact_wall.c). */
static void wall_dem_spring_stats(const WallContact *w, double dt,
                                   double *U_out, double *W_Fv_out,
                                   int *n_contact, double *max_pen)
{
    int i;
    double U = 0.0, W = 0.0, mp = 0.0;
    int nc = 0;
    for (i = 0; i < sphere_num; ++i) {
        double x, y, z, R, wall_y, pen, F, y0;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        x = sphere_x[i]; y = sphere_y[i]; z = sphere_z[i]; R = sphere_radius[i];
        if (x < w->x_lo || x > w->x_hi) continue;
        y0 = w->profile ? (w->profile(x, z, w->profile_ctx) + w->y_ref) : w->y_ref;
        wall_y = y0 + w->cur_offset;
        if (w->normal_sign < 0) {
            pen = (y + R) - wall_y;
            if (pen <= -w->gap_tol) continue;
            F = -w->kn * (pen + w->gap_tol);
        } else {
            pen = wall_y - (y - R);
            if (pen <= -w->gap_tol) continue;
            F = w->kn * (pen + w->gap_tol);
        }
        /* Use positive penetration depth for spring energy (gap_tol=0 => pen) */
        {
            double d = pen + w->gap_tol;
            if (d < 0.0) d = 0.0;
            U += 0.5 * w->kn * d * d;
            if (d > mp) mp = d;
        }
        W += F * sphere_vy[i] * dt;
        nc++;
    }
    *U_out = U;
    *W_Fv_out = W;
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

    int step, i;
    double ke, pe, e_mech, U_c, W_Fv;
    double prev_ke = 0.0, prev_pe = 0.0, prev_U = 0.0;
    double cum_W_Fv = 0.0, cum_residual = 0.0;
    double max_abs_residual = 0.0;
    int max_res_step = 0;
    int ct_top, ct_bot;
    double mp_top, mp_bot;
    WallContact top, bottom;
    FILE *csv, *rep;

    printf("[RN011-F] Contact Spring Energy Audit\n");
    ensure_dirs();

    if (prototype_initialize(0, 0, 32768, 262144) != 0) return 1;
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

    csv = fopen("Result/RN011_F/spring_energy.csv", "w");
    if (!csv) return 1;
    fprintf(csv, "step,time,ke,pe_bond,U_contact,e_mech,W_Fdotv,d_ke,d_pe,d_U,d_e_mech,"
                 "residual,cum_W_Fdotv,cum_residual,ct_top,ct_bot,max_pen_top,max_pen_bot\n");

    for (step = 0; step <= MAX_STEPS; ++step) {
        double U_top, U_bot, W_top, W_bot, d_ke, d_pe, d_U, d_e, residual;
        double ke_pre, pe_pre, U_after;
        double U_top2, U_bot2, Wd;

        wall_contact_advance(&top, proto_time);
        wall_contact_advance(&bottom, proto_time);

        sphere_clear_force();
        bond_compute_force();
        damp_free_spheres(dem_damp);

        wall_contact_apply_to_dem(&top);
        wall_contact_apply_to_dem(&bottom);

        /* Pre-integrate: spring U and F·v at force-application configuration */
        wall_dem_spring_stats(&top, DT, &U_top, &W_top, &ct_top, &mp_top);
        wall_dem_spring_stats(&bottom, DT, &U_bot, &W_bot, &ct_bot, &mp_bot);
        U_c = U_top + U_bot;
        W_Fv = W_top + W_bot;
        ke_pre = dem_ke();
        pe_pre = bond_pe();

        dem_step();

        ke = dem_ke();
        pe = bond_pe();
        /* Post-integrate geometric spring energy (same wall offset, new y) */
        wall_dem_spring_stats(&top, 0.0, &U_top2, &Wd, &ct_top, &mp_top);
        wall_dem_spring_stats(&bottom, 0.0, &U_bot2, &Wd, &ct_bot, &mp_bot);
        U_after = U_top2 + U_bot2;

        e_mech = ke + pe;
        d_ke = ke - ke_pre;
        d_pe = pe - pe_pre;
        d_U = U_after - U_c;
        d_e = d_ke + d_pe;
        /* Ideal: W_Fdotv ≈ dKE + dPE + dU  (dem_damp adds negative bias) */
        residual = d_ke + d_pe + d_U - W_Fv;
        cum_W_Fv += W_Fv;
        cum_residual += residual;
        if (fabs(residual) > fabs(max_abs_residual)) {
            max_abs_residual = residual;
            max_res_step = step;
        }

        if (should_log(step)) {
            fprintf(csv, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                         "%.8e,%.8e,%.8e,%d,%d,%.8e,%.8e\n",
                    step, proto_time, ke, pe, U_after, e_mech, W_Fv,
                    d_ke, d_pe, d_U, d_e, residual, cum_W_Fv, cum_residual,
                    ct_top, ct_bot, mp_top, mp_bot);
        }
        if (step % PRINT_EVERY == 0) {
            printf("[RN011-F] step=%d t=%.3e ke=%.3e U_c=%.3e WFv=%.3e dU=%.3e res=%.3e ct=%d/%d\n",
                   step, proto_time, ke, U_after, W_Fv, d_U, residual, ct_top, ct_bot);
            fflush(stdout);
        }

        prev_ke = ke;
        prev_pe = pe;
        prev_U = U_after;
        proto_time += proto_dt;
    }
    fclose(csv);

    rep = fopen("Result/RN011_F/report.txt", "w");
    if (rep) {
        fprintf(rep, "RN-011 Phase F -- Contact Spring Energy Audit\n\n");
        fprintf(rep, "U_contact = sum 0.5*kn*pen^2 over active Wall-DEM contacts\n");
        fprintf(rep, "residual  = dKE + dPE_bond + dU_contact - W_Fdotv\n");
        fprintf(rep, "  (dem_damp also dissipates; expect small negative bias if closed)\n\n");
        fprintf(rep, "Interpretation:\n");
        fprintf(rep, "  If contact opens and dU ~ -X while dKE ~ +X, residual~0:\n");
        fprintf(rep, "    -> physical spring release.\n");
        fprintf(rep, "  If dKE large while |dU| tiny and residual large negative:\n");
        fprintf(rep, "    -> numerical energy creation (algorithm).\n\n");
        fprintf(rep, "Max |per-step residual|=%.6e at step %d\n", max_abs_residual, max_res_step);
        fprintf(rep, "Cumulative W_Fdotv=%.6e\n", cum_W_Fv);
        fprintf(rep, "Cumulative residual=%.6e\n", cum_residual);
        fprintf(rep, "\nSee Result/RN011_F/spring_energy.csv\n");
        fclose(rep);
    }

    printf("[RN011-F] cum_WFv=%.3e cum_residual=%.3e max|res|=%.3e@%d\n",
           cum_W_Fv, cum_residual, max_abs_residual, max_res_step);
    printf("[RN011-F] done -- Result/RN011_F/\n");

    prototype_finalize();
    return 0;
}
