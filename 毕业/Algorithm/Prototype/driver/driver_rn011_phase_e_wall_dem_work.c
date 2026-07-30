/*
 * RN-011 Phase E -- Wall-DEM Work & Chatter Audit
 *
 * Same frozen D2 setup (DEM + Wall, no FEM). Diagnostic only.
 * Goal: locate HOW DEM+Wall injects energy (D2 birth @ ~249449).
 *
 * Per logged step:
 *   W_wall_kin  = R_top_dem * d(cur_offset)   -- prescribed wall motion work
 *   W_Fdotv     = sum_i F_wall_y,i * v_y,i * dt  (pre-dem_step velocity)
 *   dE          = d(KE+PE)
 *   imbalance   = dE - W_wall_kin
 *   contacts, max_pen, contact open/close counts (chatter)
 *
 * Dense log around birth window [240000, 260000].
 * Result/RN011_E/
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
#define LOG_FINE_LO  240000
#define LOG_FINE_HI  260000
#define LOG_FINE_EVERY 50
#define PRINT_EVERY  20000
#define IMB_ABS_FLOOR 1.0e-2
#define IMB_RATIO     10.0

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\RN011_E mkdir Result\\RN011_E");
#else
    system("mkdir -p Result/RN011_E");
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

/* Sum F_wall_y * v_y * dt over FREE spheres currently in contact with wall.
 * Reconstructs F_y from same formula as contact_wall (read-only, no write). */
static double wall_dem_Fdotv_dt(const WallContact *w, double dt)
{
    int i;
    double work = 0.0;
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
        work += F * sphere_vy[i] * dt;
    }
    return work;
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

    int step, i, first_birth = -1;
    int prev_ct_top = 0, prev_ct_bot = 0;
    int first_contact_step = -1;
    double w_ext = 0.0, top_offset_prev = 0.0;
    double ke, pe, e_total;
    double prev_e = 0.0, prev_w = 0.0;
    double max_cum_imb = 0.0;
    int max_cum_step = 0;
    double cum_W_Fdotv = 0.0;
    WallContact top, bottom;
    FILE *csv, *rep;

    printf("[RN011-E] Wall-DEM Work & Chatter Audit (D2 setup frozen)\n");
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

    csv = fopen("Result/RN011_E/wall_dem_audit.csv", "w");
    if (!csv) return 1;
    fprintf(csv, "step,time,ke,pe,e_total,w_ext,d_e,dw_kin,W_Fdotv,imbalance,cum_imbalance,"
                 "ct_top,ct_bot,max_pen_top,max_pen_bot,opened,closed,cum_W_Fdotv\n");

    for (step = 0; step <= MAX_STEPS; ++step) {
        double R_top, d_e, dw_kin, W_Fv, imb, cum_imb;
        int opened, closed, ct_top, ct_bot;
        double max_pen_top, max_pen_bot;

        wall_contact_advance(&top, proto_time);
        wall_contact_advance(&bottom, proto_time);

        sphere_clear_force();
        bond_compute_force();
        damp_free_spheres(dem_damp);

        /* F·v work uses pre-dem_step velocities, after wall force applied */
        wall_contact_apply_to_dem(&top);
        wall_contact_apply_to_dem(&bottom);
        W_Fv = wall_dem_Fdotv_dt(&top, DT) + wall_dem_Fdotv_dt(&bottom, DT);
        cum_W_Fdotv += W_Fv;

        ct_top = top.contacts_dem;
        ct_bot = bottom.contacts_dem;
        max_pen_top = top.max_pen_dem;
        max_pen_bot = bottom.max_pen_dem;
        opened = 0;
        closed = 0;
        if (ct_top > prev_ct_top) opened += ct_top - prev_ct_top;
        if (ct_bot > prev_ct_bot) opened += ct_bot - prev_ct_bot;
        if (ct_top < prev_ct_top) closed += prev_ct_top - ct_top;
        if (ct_bot < prev_ct_bot) closed += prev_ct_bot - ct_bot;
        if (first_contact_step < 0 && (ct_top > 0 || ct_bot > 0)) first_contact_step = step;

        dem_step();

        R_top = top.reaction_dem;
        dw_kin = R_top * (top.cur_offset - top_offset_prev);
        w_ext += dw_kin;
        top_offset_prev = top.cur_offset;

        ke = dem_ke();
        pe = bond_pe();
        e_total = ke + pe;
        d_e = e_total - prev_e;
        imb = d_e - dw_kin;
        cum_imb = e_total - w_ext;

        if (first_birth < 0 && step > 0 &&
            fabs(imb) > IMB_ABS_FLOOR &&
            fabs(imb) > IMB_RATIO * fmax(fabs(dw_kin), 1.0e-30)) {
            first_birth = step;
        }
        if (fabs(cum_imb) > fabs(max_cum_imb)) {
            max_cum_imb = cum_imb;
            max_cum_step = step;
        }

        if (should_log(step)) {
            fprintf(csv, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                         "%d,%d,%.8e,%.8e,%d,%d,%.8e\n",
                    step, proto_time, ke, pe, e_total, w_ext, d_e, dw_kin, W_Fv, imb, cum_imb,
                    ct_top, ct_bot, max_pen_top, max_pen_bot, opened, closed, cum_W_Fdotv);
        }
        if (step % PRINT_EVERY == 0) {
            printf("[RN011-E] step=%d t=%.3e e=%.3e w_kin=%.3e WFv=%.3e ct=%d/%d imb=%.3e\n",
                   step, proto_time, e_total, w_ext, cum_W_Fdotv, ct_top, ct_bot, cum_imb);
            fflush(stdout);
        }

        prev_ct_top = ct_top;
        prev_ct_bot = ct_bot;
        prev_e = e_total;
        prev_w = w_ext;
        proto_time += proto_dt;
    }
    fclose(csv);

    rep = fopen("Result/RN011_E/report.txt", "w");
    if (rep) {
        fprintf(rep, "RN-011 Phase E -- Wall-DEM Work & Chatter Audit\n\n");
        fprintf(rep, "Setup: identical to D2 (DEM+Wall, no FEM).\n");
        fprintf(rep, "First non-zero DEM contact step: %d\n", first_contact_step);
        if (first_birth >= 0)
            fprintf(rep, "First Energy Birth step: %d (t=%.4e)\n", first_birth, first_birth * DT);
        else
            fprintf(rep, "First Energy Birth step: NONE\n");
        fprintf(rep, "Max |cum_imbalance|=%.6e at step %d\n", max_cum_imb, max_cum_step);
        fprintf(rep, "Cumulative W_Fdotv (sphere)=%.6e\n", cum_W_Fdotv);
        fprintf(rep, "\nCompare columns: dw_kin vs W_Fdotv vs d_e vs imbalance.\n");
        fprintf(rep, "Chatter signal: opened/closed counts flipping every fine step.\n");
        fclose(rep);
    }

    printf("[RN011-E] first_contact=%d first_birth=%d max_cum_imb=%.3e\n",
           first_contact_step, first_birth, max_cum_imb);
    printf("[RN011-E] done -- Result/RN011_E/\n");

    prototype_finalize();
    return 0;
}
