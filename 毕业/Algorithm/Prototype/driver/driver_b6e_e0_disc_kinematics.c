/*
 * B6-E E0 — 3D disc cutter pure-rolling kinematics (exploratory)
 *
 * Scope (LOCKED B6_DISC_CUTTER_DESIGN.md §0.4 / §1.6):
 *   - 3D rigid disc geometry + VTK pose
 *   - Scheme A: V = ω * R_roll with R_roll = R_d (fixed)
 *   - NO Bond, NO rock fracture, NO DEM/FEM solve
 *
 * Output: Result/B6E_E0_disc_kinematics/
 * Identity: exploratory, not MultiFracS calibrated
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define R_D         0.010          /* disc outer radius = R_roll */
#define W_C         0.002          /* disc thickness (along axis z) */
#define P_PEN       0.001          /* fixed penetration (axis below y=0) */
#define V_ROLL      0.20           /* translation speed along +x [m/s] */
#define T_ROLL      0.050          /* rolling duration [s] */
#define DT          5.0e-4
#define VTK_EVERY   5
#define N_CIRC      48             /* circumference segments */
#define SLIP_TOL    1.0e-12

#define OUT_ROOT    "Result/B6E_E0_disc_kinematics"

typedef struct {
    double x, y, z;     /* disc center */
    double theta;       /* rotation about +z [rad] */
    double V;           /* prescribed translation speed */
    double omega;       /* prescribed spin */
    double R_roll;      /* = R_D */
} DiscState;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\B6E_E0_disc_kinematics mkdir Result\\B6E_E0_disc_kinematics");
    system("if not exist Result\\B6E_E0_disc_kinematics\\curve mkdir Result\\B6E_E0_disc_kinematics\\curve");
    system("if not exist Result\\B6E_E0_disc_kinematics\\log mkdir Result\\B6E_E0_disc_kinematics\\log");
    system("if not exist Result\\B6E_E0_disc_kinematics\\vtk mkdir Result\\B6E_E0_disc_kinematics\\vtk");
#else
    system("mkdir -p " OUT_ROOT "/curve " OUT_ROOT "/log " OUT_ROOT "/vtk");
#endif
}

static void disc_init(DiscState *d)
{
    d->R_roll = R_D;
    d->V = V_ROLL;
    d->omega = V_ROLL / R_D; /* scheme A: R_roll = R_d */
    d->x = 0.0;
    d->y = R_D - P_PEN;      /* tip sunk by P_PEN below y=0 */
    d->z = 0.0;
    d->theta = 0.0;
}

static void disc_advance(DiscState *d, double dt)
{
    d->x += d->V * dt;
    d->theta += d->omega * dt;
}

/* Local rim point at angle a (body frame), then rotate by theta about z,
 * place at center. Axis of disc is +z; rolling direction +x. */
static void rim_point(const DiscState *d, double a, double z_local,
                      double *ox, double *oy, double *oz)
{
    double xb = R_D * cos(a);
    double yb = R_D * sin(a);
    double c = cos(d->theta), s = sin(d->theta);
    /* rotate about z: (xb,yb) -> body spin in xy */
    double xr = c * xb - s * yb;
    double yr = s * xb + c * yb;
    *ox = d->x + xr;
    *oy = d->y + yr;
    *oz = d->z + z_local;
}

static int write_disc_vtk(const char *path, const DiscState *d)
{
    FILE *fp;
    int i, n = N_CIRC;
    int npts = 2 * n + 1; /* two rims + center */
    int nquad = n;
    double z0 = -0.5 * W_C, z1 = 0.5 * W_C;

    fp = fopen(path, "w");
    if (!fp) return -1;

    fprintf(fp, "# vtk DataFile Version 3.0\n");
    fprintf(fp, "B6-E0 3D disc pose (scheme A pure roll)\n");
    fprintf(fp, "ASCII\n");
    fprintf(fp, "DATASET POLYDATA\n");
    fprintf(fp, "POINTS %d double\n", npts);
    for (i = 0; i < n; ++i) {
        double a = 2.0 * M_PI * (double)i / (double)n;
        double x, y, z;
        rim_point(d, a, z0, &x, &y, &z);
        fprintf(fp, "%.8e %.8e %.8e\n", x, y, z);
    }
    for (i = 0; i < n; ++i) {
        double a = 2.0 * M_PI * (double)i / (double)n;
        double x, y, z;
        rim_point(d, a, z1, &x, &y, &z);
        fprintf(fp, "%.8e %.8e %.8e\n", x, y, z);
    }
    fprintf(fp, "%.8e %.8e %.8e\n", d->x, d->y, d->z);

    /* side wall quads */
    fprintf(fp, "POLYGONS %d %d\n", nquad, nquad * 5);
    for (i = 0; i < n; ++i) {
        int j = (i + 1) % n;
        fprintf(fp, "4 %d %d %d %d\n", i, j, n + j, n + i);
    }

    /* two radial spokes for spin visibility (body angles 0 and 90 deg) */
    fprintf(fp, "LINES 2 6\n");
    {
        int i0 = 0;
        int i1 = n / 4;
        int ctr = 2 * n;
        fprintf(fp, "2 %d %d\n", i0, ctr);
        fprintf(fp, "2 %d %d\n", i1, ctr);
    }

    fprintf(fp, "POINT_DATA %d\n", npts);
    fprintf(fp, "SCALARS theta_rad double 1\n");
    fprintf(fp, "LOOKUP_TABLE default\n");
    for (i = 0; i < npts; ++i)
        fprintf(fp, "%.8e\n", d->theta);

    fclose(fp);
    printf("[VTK] wrote %s\n", path);
    return 0;
}

static int write_ground_vtk(const char *path, double x0, double x1)
{
    FILE *fp = fopen(path, "w");
    double zhalf = 2.0 * W_C;
    if (!fp) return -1;
    fprintf(fp, "# vtk DataFile Version 3.0\n");
    fprintf(fp, "B6-E0 reference ground y=0\n");
    fprintf(fp, "ASCII\n");
    fprintf(fp, "DATASET POLYDATA\n");
    fprintf(fp, "POINTS 4 double\n");
    fprintf(fp, "%.8e 0 %.8e\n", x0, -zhalf);
    fprintf(fp, "%.8e 0 %.8e\n", x1, -zhalf);
    fprintf(fp, "%.8e 0 %.8e\n", x1, +zhalf);
    fprintf(fp, "%.8e 0 %.8e\n", x0, +zhalf);
    fprintf(fp, "POLYGONS 1 5\n");
    fprintf(fp, "4 0 1 2 3\n");
    fclose(fp);
    return 0;
}

int main(void)
{
    DiscState disc;
    FILE *fc, *fl;
    char path[512];
    int step, n_steps, n_vtk = 0, fail = 0;
    int gate_slip = 1, gate_traj = 1, gate_vtk = 1, gate_omega = 1;
    double t, x_analytic, slip, vmax;
    double tip_y;

    ensure_dirs();
    disc_init(&disc);

    n_steps = (int)(T_ROLL / DT + 0.5);
    if (n_steps < 1) n_steps = 1;

    snprintf(path, sizeof(path), "%s/curve/kinematics.csv", OUT_ROOT);
    fc = fopen(path, "w");
    if (!fc) {
        fprintf(stderr, "[E0] cannot open %s\n", path);
        return 1;
    }
    fprintf(fc,
            "step,t,x,y,theta,V,omega,R_roll,V_check,slip,x_analytic,tip_y\n");

    snprintf(path, sizeof(path), "%s/vtk/Ground.vtk", OUT_ROOT);
    write_ground_vtk(path, -0.02, V_ROLL * T_ROLL + 0.02);

    snprintf(path, sizeof(path), "%s/vtk/Disc_step_%06d.vtk", OUT_ROOT, 0);
    if (write_disc_vtk(path, &disc) != 0) gate_vtk = 0;
    else n_vtk++;

    printf("[B6-E0] scheme A: R_roll=R_d=%.6e V=%.6e omega=%.6e\n",
           disc.R_roll, disc.V, disc.omega);
    printf("[B6-E0] no Bond / no rock / kinematics only\n");

    for (step = 1; step <= n_steps; ++step) {
        disc_advance(&disc, DT);
        t = (double)step * DT;
        x_analytic = disc.V * t;
        vmax = fabs(disc.V) > 1.0e-30 ? fabs(disc.V) : 1.0;
        slip = fabs(disc.V - disc.omega * disc.R_roll) / vmax;
        tip_y = disc.y - R_D;

        if (slip > SLIP_TOL) gate_slip = 0;
        if (fabs(disc.x - x_analytic) > 1.0e-9) gate_traj = 0;
        if (fabs(disc.omega * disc.R_roll - disc.V) > SLIP_TOL) gate_omega = 0;

        fprintf(fc, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                step, t, disc.x, disc.y, disc.theta,
                disc.V, disc.omega, disc.R_roll,
                disc.omega * disc.R_roll, slip, x_analytic, tip_y);

        if (step % VTK_EVERY == 0 || step == n_steps) {
            snprintf(path, sizeof(path), "%s/vtk/Disc_step_%06d.vtk",
                     OUT_ROOT, step);
            if (write_disc_vtk(path, &disc) != 0) gate_vtk = 0;
            else n_vtk++;
        }
    }
    fclose(fc);

    if (!gate_slip || !gate_traj || !gate_vtk || !gate_omega) fail = 1;

    snprintf(path, sizeof(path), "%s/log/report.txt", OUT_ROOT);
    fl = fopen(path, "w");
    if (fl) {
        fprintf(fl, "identity,exploratory, not MultiFracS calibrated\n");
        fprintf(fl, "stage,B6E_E0_disc_kinematics\n");
        fprintf(fl, "scheme,A_forced_pure_roll\n");
        fprintf(fl, "R_d,%.6e\n", R_D);
        fprintf(fl, "R_roll,%.6e\n", disc.R_roll);
        fprintf(fl, "R_roll_equals_R_d,%d\n", fabs(disc.R_roll - R_D) < 1e-18);
        fprintf(fl, "W_c,%.6e\n", W_C);
        fprintf(fl, "p_pen,%.6e\n", P_PEN);
        fprintf(fl, "V,%.6e\n", disc.V);
        fprintf(fl, "omega,%.6e\n", disc.omega);
        fprintf(fl, "T_roll,%.6e\n", T_ROLL);
        fprintf(fl, "dt,%.6e\n", DT);
        fprintf(fl, "n_steps,%d\n", n_steps);
        fprintf(fl, "n_vtk,%d\n", n_vtk);
        fprintf(fl, "x_end,%.6e\n", disc.x);
        fprintf(fl, "theta_end,%.6e\n", disc.theta);
        fprintf(fl, "gate_slip,%d\n", gate_slip);
        fprintf(fl, "gate_traj,%d\n", gate_traj);
        fprintf(fl, "gate_omega,%d\n", gate_omega);
        fprintf(fl, "gate_vtk,%d\n", gate_vtk);
        fprintf(fl, "bond,OFF\n");
        fprintf(fl, "rock_fracture,OFF\n");
        fprintf(fl, "verdict,%s\n", fail ? "exploratory_fail" : "exploratory_ok");
        fclose(fl);
    }

    snprintf(path, sizeof(path), "%s/log/vtk_paraview.txt", OUT_ROOT);
    fl = fopen(path, "w");
    if (fl) {
        fprintf(fl, "B6-E0 ParaView (kinematics only)\n");
        fprintf(fl, "files: Disc_step_*.vtk Ground.vtk\n");
        fprintf(fl, "check: disc translates +x while spinning (fins move)\n");
        fprintf(fl, "scheme A: V=omega*R_d, R_roll=R_d fixed\n");
        fprintf(fl, "NO Bond / NO rock breakage expected\n");
        fprintf(fl, "next: B6-E1 PureDEM after E0 ok\n");
        fclose(fl);
    }

    snprintf(path, sizeof(path), "%s/log/verdict.txt", OUT_ROOT);
    fl = fopen(path, "w");
    if (fl) {
        fprintf(fl, "%s\n", fail ? "exploratory_fail" : "exploratory_ok");
        fclose(fl);
    }

    printf("[B6-E0] done verdict=%s x_end=%.4e theta_end=%.4e n_vtk=%d "
           "OUT=%s\n",
           fail ? "exploratory_fail" : "exploratory_ok",
           disc.x, disc.theta, n_vtk, OUT_ROOT);
    return fail ? 1 : 0;
}
