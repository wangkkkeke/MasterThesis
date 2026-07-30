/*
 * RN-011 Phase G -- Minimal Wall Contact: 1 sphere + 1 flat wall
 *
 * No FEM, no Bond, no Boundary Completion, no packing.
 * One FREE sphere above a fixed floor wall (or under a descending ceiling).
 *
 * Two sub-cases in one driver:
 *   G1: fixed floor, sphere dropped with initial vy < 0 (impact)
 *   G2: descending ceiling (same kn/ramp as BR1 top wall), sphere initially at rest
 *
 * Records same spring audit as Phase F:
 *   U = 0.5*kn*pen^2, W_Fdotv, dKE, dU, residual = dKE+dU-W_Fdotv
 *
 * If either case shows KE >> peak U with W_Fdotv ≈ dKE, bug is in Wall+DEM alone.
 * Result/RN011_G/
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "contact_wall.h"

#define DT           1.0e-8
#define MAX_STEPS    500000
#define KN           (60.0e9 * 0.005)  /* same kn_wall as BR1 */
#define MASS         (2000.0 * 0.005 * 0.005 * 0.005)
#define RADIUS       0.0025
#define LOG_EVERY    100
#define PRINT_EVERY  50000

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\RN011_G mkdir Result\\RN011_G");
#else
    system("mkdir -p Result/RN011_G");
#endif
}

static double flat_profile(double x, double z, void *ctx)
{
    (void)x; (void)z;
    return *(double *)ctx; /* absolute y of flat wall reference */
}

static void sphere_stats(const WallContact *w, double dt,
                          double *U, double *W_Fv, double *pen_out)
{
    double y0, wall_y, pen, F, d;
    y0 = w->profile ? (w->profile(sphere_x[0], sphere_z[0], w->profile_ctx) + w->y_ref)
                    : w->y_ref;
    wall_y = y0 + w->cur_offset;
    if (w->normal_sign < 0) {
        pen = (sphere_y[0] + sphere_radius[0]) - wall_y;
        if (pen <= -w->gap_tol) { *U = 0; *W_Fv = 0; *pen_out = 0; return; }
        F = -w->kn * (pen + w->gap_tol);
    } else {
        pen = wall_y - (sphere_y[0] - sphere_radius[0]);
        if (pen <= -w->gap_tol) { *U = 0; *W_Fv = 0; *pen_out = 0; return; }
        F = w->kn * (pen + w->gap_tol);
    }
    d = pen + w->gap_tol;
    if (d < 0.0) d = 0.0;
    *U = 0.5 * w->kn * d * d;
    *W_Fv = F * sphere_vy[0] * dt;
    *pen_out = d;
}

static double ke0(void)
{
    return 0.5 * sphere_mass[0] *
           (sphere_vx[0]*sphere_vx[0] + sphere_vy[0]*sphere_vy[0] + sphere_vz[0]*sphere_vz[0]);
}

static int run_case(const char *tag, WallContact *wall, FILE *csv, FILE *rep_all,
                     int max_steps)
{
    int step;
    double ke, U, W_Fv, pen, U_after, Wd, pen2;
    double ke_pre, d_ke, d_U, residual;
    double cum_W = 0.0, cum_res = 0.0, peak_U = 0.0, peak_ke = 0.0;
    int contact_steps = 0;

    proto_dt = DT;
    proto_time = 0.0;
    wall_contact_reset(wall);

    fprintf(csv, "case,step,time,ke,U,W_Fdotv,d_ke,d_U,residual,pen,cum_W,cum_res\n");

    for (step = 0; step <= max_steps; ++step) {
        wall_contact_advance(wall, proto_time);

        sphere_fx[0] = sphere_fy[0] = sphere_fz[0] = 0.0;
        wall_contact_apply_to_dem(wall);

        sphere_stats(wall, DT, &U, &W_Fv, &pen);
        ke_pre = ke0();

        dem_step();

        ke = ke0();
        sphere_stats(wall, 0.0, &U_after, &Wd, &pen2);

        d_ke = ke - ke_pre;
        d_U = U_after - U;
        residual = d_ke + d_U - W_Fv;
        cum_W += W_Fv;
        cum_res += residual;
        if (U_after > peak_U) peak_U = U_after;
        if (ke > peak_ke) peak_ke = ke;
        if (pen2 > 0.0 || pen > 0.0) contact_steps++;

        if (step % LOG_EVERY == 0) {
            fprintf(csv, "%s,%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                    tag, step, proto_time, ke, U_after, W_Fv, d_ke, d_U, residual,
                    pen2, cum_W, cum_res);
        }
        if (step % PRINT_EVERY == 0) {
            printf("[RN011-G/%s] step=%d ke=%.3e U=%.3e WFv=%.3e pen=%.3e cumW=%.3e\n",
                   tag, step, ke, U_after, W_Fv, pen2, cum_W);
            fflush(stdout);
        }
        proto_time += proto_dt;
    }

    fprintf(rep_all, "== Case %s ==\n", tag);
    fprintf(rep_all, "  peak_KE=%.6e  peak_U=%.6e  peak_KE/peak_U=%.3e\n",
            peak_ke, peak_U, peak_ke / (peak_U + 1.0e-30));
    fprintf(rep_all, "  cum_W_Fdotv=%.6e  cum_residual=%.6e\n", cum_W, cum_res);
    fprintf(rep_all, "  contact_steps=%d / %d\n", contact_steps, max_steps + 1);
    if (peak_ke > 100.0 * (peak_U + 1.0e-30) && fabs(cum_W) > 10.0 * (peak_U + 1.0e-30))
        fprintf(rep_all, "  VERDICT: numerical creation (KE and W >> stored U)\n\n");
    else if (peak_ke < 10.0 * (peak_U + 1.0e-30))
        fprintf(rep_all, "  VERDICT: energy scale consistent with spring U (no gross creation)\n\n");
    else
        fprintf(rep_all, "  VERDICT: intermediate -- inspect CSV\n\n");

    printf("[RN011-G/%s] peak_ke=%.3e peak_U=%.3e cumW=%.3e\n", tag, peak_ke, peak_U, cum_W);
    return 0;
}

int main(void)
{
    double y_floor = 0.0;
    double y_ceil0 = 0.010; /* ceiling reference: sphere center starts at 0.005, R=0.0025 -> top at 0.0075, gap=0.0025 */
    WallContact floor_w, ceil_w;
    FILE *csv1, *csv2, *rep;

    printf("[RN011-G] Minimal 1-sphere + 1-wall\n");
    ensure_dirs();

    if (prototype_initialize(0, 0, 8, 0) != 0) return 1;
    node_num = 0;
    tet_num = 0;
    bond_num = 0;
    sphere_num = 1;
    sphere_x[0] = 0.0;
    sphere_z[0] = 0.0;
    sphere_vx[0] = sphere_vz[0] = 0.0;
    sphere_ax[0] = sphere_ay[0] = sphere_az[0] = 0.0;
    sphere_fx[0] = sphere_fy[0] = sphere_fz[0] = 0.0;
    sphere_radius[0] = RADIUS;
    sphere_mass[0] = MASS;
    sphere_motion_mode[0] = MOTION_FREE;
    sphere_region[0] = REGION_UNSET;
    sphere_hostTet[0] = HOST_INVALID;

    /* ---- G1: fixed floor, drop from y=0.004 with vy=-2.0 ----
     * sphere bottom at y-R=0.0015; flight time ~0.00075 s = 75000 steps. */
    sphere_y[0] = 0.004;
    sphere_vy[0] = -2.0;
    memset(&floor_w, 0, sizeof(floor_w));
    floor_w.id = "Floor";
    floor_w.normal_sign = 1;
    floor_w.profile = flat_profile;
    floor_w.profile_ctx = &y_floor;
    floor_w.kn = KN;
    floor_w.disp_max = 0.0;
    floor_w.t_ramp = 1.0;
    floor_w.x_lo = -1.0;
    floor_w.x_hi = 1.0;
    floor_w.gap_tol = 0.0;

    csv1 = fopen("Result/RN011_G/g1_drop_floor.csv", "w");
    rep = fopen("Result/RN011_G/report.txt", "w");
    if (!csv1 || !rep) return 1;
    fprintf(rep, "RN-011 Phase G -- 1 sphere + 1 wall\n");
    fprintf(rep, "kn=%.6e mass=%.6e R=%.6e dt=%.3e\n\n", KN, MASS, RADIUS, DT);
    run_case("G1_drop_floor", &floor_w, csv1, rep, MAX_STEPS);
    fclose(csv1);

    /* ---- G2: descending ceiling, sphere at rest ---- */
    sphere_y[0] = 0.005;
    sphere_vy[0] = 0.0;
    memset(&ceil_w, 0, sizeof(ceil_w));
    ceil_w.id = "Ceiling";
    ceil_w.normal_sign = -1;
    ceil_w.profile = flat_profile;
    ceil_w.profile_ctx = &y_ceil0;
    ceil_w.kn = KN;
    ceil_w.disp_max = -0.006; /* push down past sphere top */
    ceil_w.t_ramp = 4.0e-3;
    ceil_w.x_lo = -1.0;
    ceil_w.x_hi = 1.0;
    ceil_w.gap_tol = 0.0;

    csv2 = fopen("Result/RN011_G/g2_descend_ceiling.csv", "w");
    if (!csv2) return 1;
    run_case("G2_descend_ceiling", &ceil_w, csv2, rep, MAX_STEPS);
    fclose(csv2);

    fprintf(rep, "Interpretation:\n");
    fprintf(rep, "  If G1/G2 show peak_KE >> peak_U: Wall Contact + dem_step alone create energy.\n");
    fprintf(rep, "  If both consistent: BR1/D2 creation needs multi-sphere/bond coupling.\n");
    fclose(rep);

    printf("[RN011-G] done -- Result/RN011_G/\n");
    prototype_finalize();
    return 0;
}
