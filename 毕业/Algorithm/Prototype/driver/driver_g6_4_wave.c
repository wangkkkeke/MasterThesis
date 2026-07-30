/*
 * Phase-2 G6-4 — Wave Propagation
 *
 * Mission: short boundary pulse → displacement/force travel layer by layer
 * with measurable arrival delay. Reuses BoundaryBC. No bond break.
 *
 * BC: left FIXED; right PRESCRIBED_DISPLACEMENT pulse then HOLD;
 *      interior FREE.
 *
 * Input: Structured SC 5×5×5
 * Result/G6-4/{vtk,curve,log}
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef isfinite
#ifdef _MSC_VER
#define isfinite(x) _finite(x)
#endif
#endif

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include "proto_api.h"
#include "boundary.h"
#include "vtk_detail.h"

#define NX 5
#define NY 5
#define NZ 5
#define EXPECT_N (NX * NY * NZ)
#define N_STEPS 800
#define PULSE_STEPS 40
#define KN 1.0e6
#define MASS 0.01
#define UX_AMP 5.0e-5 /* 0.05 mm pulse amplitude */
#define TOL_F 1.0e-3
#define TOL_VMAX 50.0
#define TOL_DMAX 5.0e-3
#define ARRIVE_UX 1.0e-7 /* layer mean |ux| threshold */

static int sphere_index(int ix, int iy, int iz)
{
    return ix * (NY * NZ) + iy * NZ + iz;
}

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\G6-4 mkdir Result\\G6-4");
    system("if not exist Result\\G6-4\\vtk mkdir Result\\G6-4\\vtk");
    system("if not exist Result\\G6-4\\curve mkdir Result\\G6-4\\curve");
    system("if not exist Result\\G6-4\\log mkdir Result\\G6-4\\log");
    system("if not exist Result\\G6-4\\fig mkdir Result\\G6-4\\fig");
#else
    system("mkdir -p Result/G6-4/vtk Result/G6-4/curve Result/G6-4/log Result/G6-4/fig");
#endif
}

static void set_all_kn(double kn)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        bond_kn[b] = kn;
        bond_ks[b] = 0.0;
    }
}

static int any_nan_inf(void)
{
    int s, b;
    for (s = 0; s < sphere_num; ++s) {
        if (!isfinite(sphere_x[s]) || !isfinite(sphere_y[s]) ||
            !isfinite(sphere_z[s]) || !isfinite(sphere_vx[s]) ||
            !isfinite(sphere_vy[s]) || !isfinite(sphere_vz[s]) ||
            !isfinite(sphere_fx[s]) || !isfinite(sphere_fy[s]) ||
            !isfinite(sphere_fz[s])) {
            return 1;
        }
    }
    for (b = 0; b < bond_num; ++b) {
        if (!isfinite(bond_fn[b])) {
            return 1;
        }
    }
    return 0;
}

static void energy(double *KE, double *PE)
{
    int s, b, a, c;
    double dx, dy, dz, L, st, m;

    *KE = 0.0;
    *PE = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        m = sphere_mass[s];
        *KE += 0.5 * m * (sphere_vx[s] * sphere_vx[s] +
                          sphere_vy[s] * sphere_vy[s] +
                          sphere_vz[s] * sphere_vz[s]);
    }
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) {
            continue;
        }
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        st = L - bond_L0[b];
        *PE += 0.5 * bond_kn[b] * st * st;
    }
}

static void sum_force(double *sfx, double *sfy, double *sfz)
{
    int s;
    *sfx = *sfy = *sfz = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        *sfx += sphere_fx[s];
        *sfy += sphere_fy[s];
        *sfz += sphere_fz[s];
    }
}

static double max_abs_vel(void)
{
    int s;
    double v, m = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        v = sqrt(sphere_vx[s] * sphere_vx[s] +
                 sphere_vy[s] * sphere_vy[s] +
                 sphere_vz[s] * sphere_vz[s]);
        if (v > m) {
            m = v;
        }
    }
    return m;
}

static double max_abs_disp(const BoundaryBC *bc)
{
    int s;
    double dx, dy, dz, d, m = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        dx = sphere_x[s] - bc->x0[s];
        dy = sphere_y[s] - bc->y0[s];
        dz = sphere_z[s] - bc->z0[s];
        d = sqrt(dx * dx + dy * dy + dz * dz);
        if (d > m) {
            m = d;
        }
    }
    return m;
}

static void layer_fx_stats(int ix, double *sumFx, double *meanAbs, double *maxAbs)
{
    int iy, iz, sid, n = 0;
    double s = 0.0, mabs = 0.0, mx = 0.0, a;

    for (iy = 0; iy < NY; ++iy) {
        for (iz = 0; iz < NZ; ++iz) {
            sid = sphere_index(ix, iy, iz);
            s += sphere_fx[sid];
            a = fabs(sphere_fx[sid]);
            mabs += a;
            if (a > mx) {
                mx = a;
            }
            n++;
        }
    }
    *sumFx = s;
    *meanAbs = (n > 0) ? mabs / (double)n : 0.0;
    *maxAbs = mx;
}

static double layer_mean_abs_ux(int ix, const BoundaryBC *bc)
{
    int iy, iz, sid, n = 0;
    double s = 0.0;
    for (iy = 0; iy < NY; ++iy) {
        for (iz = 0; iz < NZ; ++iz) {
            sid = sphere_index(ix, iy, iz);
            s += fabs(sphere_x[sid] - bc->x0[sid]);
            n++;
        }
    }
    return (n > 0) ? s / (double)n : 0.0;
}

static int find_probe_bond(void)
{
    int mid_y = NY / 2;
    int mid_z = NZ / 2;
    int right = sphere_index(NX - 1, mid_y, mid_z);
    int left = sphere_index(NX - 2, mid_y, mid_z);
    int b, a, c;

    for (b = 0; b < bond_num; ++b) {
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if ((a == left && c == right) || (a == right && c == left)) {
            return b;
        }
    }
    for (b = 0; b < bond_num; ++b) {
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if ((a / (NY * NZ) == NX - 2 && c / (NY * NZ) == NX - 1) ||
            (c / (NY * NZ) == NX - 2 && a / (NY * NZ) == NX - 1)) {
            return b;
        }
    }
    return -1;
}

static void probe_bond_state(int bid, double *L, double *dL, double *fn)
{
    int a, c;
    double dx, dy, dz;

    *L = *dL = *fn = 0.0;
    if (bid < 0 || bid >= bond_num) {
        return;
    }
    a = bond_sphereA[bid];
    c = bond_sphereB[bid];
    dx = sphere_x[a] - sphere_x[c];
    dy = sphere_y[a] - sphere_y[c];
    dz = sphere_z[a] - sphere_z[c];
    *L = sqrt(dx * dx + dy * dy + dz * dz);
    *dL = *L - bond_L0[bid];
    *fn = bond_fn[bid];
}

static int count_active(void)
{
    int b, n = 0;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] == BOND_ACTIVE) {
            n++;
        }
    }
    return n;
}

/* Half-sine rise over PULSE_STEPS, then hold at UX_AMP */
static double pulse_ux(int step)
{
    if (step <= 0) {
        return 0.0;
    }
    if (step < PULSE_STEPS) {
        return UX_AMP * sin(0.5 * M_PI * (double)step / (double)PULSE_STEPS);
    }
    return UX_AMP;
}

static void set_right_ux(BoundaryBC *bc, double ux)
{
    int iy, iz, sid;
    for (iy = 0; iy < NY; ++iy) {
        for (iz = 0; iz < NZ; ++iz) {
            sid = sphere_index(NX - 1, iy, iz);
            bc->ux[sid] = ux;
            bc->uy[sid] = 0.0;
            bc->uz[sid] = 0.0;
        }
    }
}

static int write_step_vtk(int step)
{
    char path[256];
#ifdef _WIN32
    sprintf(path, "Result/G6-4/vtk/step%03d.vtk", step);
#else
    snprintf(path, sizeof(path), "Result/G6-4/vtk/step%03d.vtk", step);
#endif
    /* write every 10 steps + ends to keep Result light; still one frame per 10 */
    return vtk_write_spheres(path);
}

static int write_pvd(int n_frames, const int *frame_steps)
{
    int i;
    FILE *fp = fopen("Result/G6-4/vtk/simulation.pvd", "w");
    if (!fp) {
        return -1;
    }
    fprintf(fp, "<?xml version=\"1.0\"?>\n");
    fprintf(fp, "<VTKFile type=\"Collection\" version=\"0.1\">\n");
    fprintf(fp, "  <Collection>\n");
    for (i = 0; i < n_frames; ++i) {
        fprintf(fp,
                "    <DataSet timestep=\"%d\" group=\"\" part=\"0\" "
                "file=\"step%03d.vtk\"/>\n",
                frame_steps[i], frame_steps[i]);
    }
    fprintf(fp, "  </Collection>\n");
    fprintf(fp, "</VTKFile>\n");
    fclose(fp);
    return 0;
}

int main(void)
{
    const double xmin = 0.0, ymin = 0.0, zmin = 0.0;
    const double xmax = 0.020, ymax = 0.020, zmax = 0.020;
    const double R = 0.001;
    const int cap_bond = 8192;

    BoundaryBC bc;
    double spacing, rcut, ux_t, t = 0.0;
    double KE, PE, ET, sfx, sfy, sfz;
    double L, dL, fn, vmax = 0.0, dmax = 0.0;
    double sumFx[NX], meanAbs[NX], maxAbs[NX], meanUx[NX];
    int arrive[NX];
    int frame_steps[128];
    int n_frames = 0;
    int k, iy, iz, sid, probe = -1, ok = 1;
    int fail_pulse = 0, fail_delay = 0, fail_break = 0;
    int fail_osc = 0, fail_E = 0, fail_ar = 0, fail_run = 0;
    int n_active0 = 0, n_active = 0;
    double c_theory = 0.0, c_mean = 0.0, c_std = 0.0;
    int n_pair = 0;
    FILE *csv_e, *csv_l, *csv_p, *csv_a, *csv_w, *rep, *lock;

    printf("[G6-4] Wave Propagation (%d steps, pulse=%d)\n", N_STEPS, PULSE_STEPS);
    ensure_dirs();
    memset(&bc, 0, sizeof(bc));
    for (k = 0; k < NX; ++k) {
        arrive[k] = -1;
    }

    if (prototype_initialize(4, 1, EXPECT_N + 8, cap_bond) != 0) {
        return 1;
    }
    node_num = 0;
    tet_num = 0;
    bond_num = 0;

    if (sphere_generate_structured_box(xmin, ymin, zmin, xmax, ymax, zmax,
                                       R, MASS, NX, NY, NZ) != 0) {
        prototype_finalize();
        return 1;
    }
    spacing = (xmax - xmin - 2.0 * R) / (double)(NX - 1);
    rcut = spacing * 1.01;
    proto_bond_rcut = rcut;
    proto_sphere_radius = R;
    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) {
        prototype_finalize();
        return 1;
    }
    set_all_kn(KN);
    proto_dt = 1.0e-6;
    n_active0 = count_active();

    if (boundary_alloc(&bc, sphere_num) != 0) {
        prototype_finalize();
        return 1;
    }
    boundary_init_free_from_current(&bc);

    for (iy = 0; iy < NY; ++iy) {
        for (iz = 0; iz < NZ; ++iz) {
            sid = sphere_index(0, iy, iz);
            bc.kind[sid] = BC_FIXED;
            sid = sphere_index(NX - 1, iy, iz);
            bc.kind[sid] = BC_PRESCRIBED_DISPLACEMENT;
        }
    }
    boundary_sync_motion_mode(&bc);

    probe = find_probe_bond();
    if (probe < 0) {
        printf("[G6-4] FAIL: no probe bond\n");
        boundary_free(&bc);
        prototype_finalize();
        return 1;
    }

    csv_e = fopen("Result/G6-4/curve/energy.csv", "w");
    csv_l = fopen("Result/G6-4/curve/layer_force.csv", "w");
    csv_p = fopen("Result/G6-4/curve/bond_probe.csv", "w");
    csv_a = fopen("Result/G6-4/curve/arrival.csv", "w");
    if (!csv_e || !csv_l || !csv_p || !csv_a) {
        boundary_free(&bc);
        prototype_finalize();
        return 1;
    }
    fprintf(csv_e, "step,time,KE,PE,ET,ux_pulse\n");
    fprintf(csv_l, "step,time");
    for (k = 0; k < NX; ++k) {
        fprintf(csv_l, ",sumFx_L%d,meanAbsFx_L%d,meanUx_L%d", k, k, k);
    }
    fprintf(csv_l, "\n");
    fprintf(csv_p, "step,time,bond_id,L,dL,Fn\n");
    /* Layer order: source L4 (right) -> L0 (left FIXED). Do NOT list L0..L4. */
    fprintf(csv_a, "layer,role,arrival_step,arrival_time,note\n");

    /* step 0 */
    set_right_ux(&bc, 0.0);
    boundary_apply(&bc, proto_dt);
    sphere_clear_force();
    bond_compute_force();
    energy(&KE, &PE);
    ET = KE + PE;
    probe_bond_state(probe, &L, &dL, &fn);
    fprintf(csv_e, "%d,%.9e,%.12e,%.12e,%.12e,%.12e\n", 0, t, KE, PE, ET, 0.0);
    fprintf(csv_p, "%d,%.9e,%d,%.12e,%.12e,%.12e\n", 0, t, probe, L, dL, fn);
    fprintf(csv_l, "%d,%.9e", 0, t);
    for (k = 0; k < NX; ++k) {
        layer_fx_stats(k, &sumFx[k], &meanAbs[k], &maxAbs[k]);
        meanUx[k] = layer_mean_abs_ux(k, &bc);
        fprintf(csv_l, ",%.12e,%.12e,%.12e", sumFx[k], meanAbs[k], meanUx[k]);
    }
    fprintf(csv_l, "\n");
    if (write_step_vtk(0) != 0) {
        fail_run = 1;
        ok = 0;
    } else {
        frame_steps[n_frames++] = 0;
    }

    for (k = 1; k <= N_STEPS; ++k) {
        ux_t = pulse_ux(k);
        set_right_ux(&bc, ux_t);
        boundary_apply(&bc, proto_dt);

        sphere_clear_force();
        bond_compute_force();

        if (any_nan_inf()) {
            fail_E = 1;
            fail_run = 1;
            ok = 0;
            break;
        }

        sum_force(&sfx, &sfy, &sfz);
        energy(&KE, &PE);
        ET = KE + PE;
        probe_bond_state(probe, &L, &dL, &fn);
        {
            double vmax_now = max_abs_vel();
            double dmax_now = max_abs_disp(&bc);
            if (vmax_now > vmax) {
                vmax = vmax_now;
            }
            if (dmax_now > dmax) {
                dmax = dmax_now;
            }
        }

        fprintf(csv_e, "%d,%.9e,%.12e,%.12e,%.12e,%.12e\n",
                k, t + proto_dt, KE, PE, ET, ux_t);
        fprintf(csv_p, "%d,%.9e,%d,%.12e,%.12e,%.12e\n",
                k, t + proto_dt, probe, L, dL, fn);
        fprintf(csv_l, "%d,%.9e", k, t + proto_dt);
        for (sid = 0; sid < NX; ++sid) {
            layer_fx_stats(sid, &sumFx[sid], &meanAbs[sid], &maxAbs[sid]);
            meanUx[sid] = layer_mean_abs_ux(sid, &bc);
            fprintf(csv_l, ",%.12e,%.12e,%.12e",
                    sumFx[sid], meanAbs[sid], meanUx[sid]);
            /* arrival: first time interior/right-adjacent layers exceed threshold */
            if (arrive[sid] < 0 && meanUx[sid] >= ARRIVE_UX) {
                arrive[sid] = k;
            }
        }
        fprintf(csv_l, "\n");

        if (fabs(sfx) > TOL_F || fabs(sfy) > TOL_F || fabs(sfz) > TOL_F) {
            fail_ar = 1;
            ok = 0;
        }
        if (!isfinite(KE) || !isfinite(PE) || !isfinite(ET)) {
            fail_E = 1;
            ok = 0;
        }
        if (vmax > TOL_VMAX || dmax > TOL_DMAX) {
            fail_osc = 1;
            ok = 0;
        }

        dem_step();
        boundary_apply(&bc, proto_dt);
        t += proto_dt;

        if (any_nan_inf()) {
            fail_E = 1;
            fail_run = 1;
            ok = 0;
            break;
        }

        /* VTK every 10 steps + last + thesis keyframes 1/40/80/120 */
        if (k % 10 == 0 || k == N_STEPS ||
            k == 1 || k == 40 || k == 80 || k == 120) {
            if (write_step_vtk(k) != 0) {
                fail_run = 1;
                ok = 0;
                break;
            }
            if (n_frames < (int)(sizeof(frame_steps) / sizeof(frame_steps[0]))) {
                frame_steps[n_frames++] = k;
            }
        }
    }

    if (k <= N_STEPS) {
        fail_run = 1;
        ok = 0;
    }

    n_active = count_active();
    if (n_active != n_active0 || n_active != bond_num) {
        fail_break = 1;
        ok = 0;
    }

    /* Pulse hold: right ux == UX_AMP */
    {
        double right_ux = layer_mean_abs_ux(NX - 1, &bc);
        if (fabs(right_ux - UX_AMP) > 1.0e-9) {
            fail_pulse = 1;
            ok = 0;
        }
    }

    /*
     * Delay: from source (L4) toward left, arrival times should be
     * non-decreasing: arrive[4] <= arrive[3] <= arrive[2] <= arrive[1]
     * (L0 may be late or barely move due to FIXED left — only require it arrived
     *  after L1 if it arrives at all.)
     */
    if (arrive[NX - 1] < 0 || arrive[NX - 2] < 0 || arrive[NX - 3] < 0) {
        fail_delay = 1;
        ok = 0;
    } else {
        for (sid = NX - 1; sid > 1; --sid) {
            if (arrive[sid - 1] < 0 || arrive[sid - 1] < arrive[sid]) {
                fail_delay = 1;
                ok = 0;
                break;
            }
        }
        /* strict: L3 later than L4, L2 later than L3 (at least +1 step somewhere) */
        if (arrive[NX - 2] <= arrive[NX - 1] &&
            arrive[NX - 3] <= arrive[NX - 2] &&
            arrive[NX - 3] == arrive[NX - 1]) {
            /* all same step is not a proper wave delay */
            fail_delay = 1;
            ok = 0;
        }
        if (!(arrive[NX - 3] > arrive[NX - 1])) {
            fail_delay = 1;
            ok = 0;
        }
    }

    /* Arrival table: right (source) -> left (fixed). Wave direction = decreasing layer id. */
    {
        int L;
        for (L = NX - 1; L >= 0; --L) {
            if (L == 0) {
                fprintf(csv_a, "L%d,FIXED (left),N/A,N/A,boundary pin\n", L);
            } else if (L == NX - 1) {
                fprintf(csv_a, "L%d,SOURCE (right pulse),%d,%.9e,\n",
                        L, arrive[L],
                        (arrive[L] > 0) ? (double)arrive[L] * proto_dt : -1.0);
            } else if (arrive[L] < 0) {
                fprintf(csv_a, "L%d,FREE,N/A,N/A,no arrival\n", L);
            } else {
                fprintf(csv_a, "L%d,FREE,%d,%.9e,\n",
                        L, arrive[L], (double)arrive[L] * proto_dt);
            }
        }
    }

    /* wave_speed.csv: measured vs theory (c_theory = spacing * sqrt(kn/m)) */
    c_theory = spacing * sqrt(KN / MASS);
    {
        double c_sum = 0.0, c_sum2 = 0.0;
        int src, dst, dstep;
        double dtime, c_m, rel;

        csv_w = fopen("Result/G6-4/curve/wave_speed.csv", "w");
        if (!csv_w) {
            fail_run = 1;
            ok = 0;
        } else {
            fprintf(csv_w,
                    "LayerPair,Distance,ArrivalStepDelta,ArrivalTime,"
                    "MeasuredSpeed,EstimatedSpeed,RelativeError\n");
            for (src = NX - 1; src > 1; --src) {
                dst = src - 1;
                if (arrive[src] < 0 || arrive[dst] < 0) {
                    fprintf(csv_w, "L%d->L%d,%.12e,,,,%.12e,\n",
                            src, dst, spacing, c_theory);
                    continue;
                }
                dstep = arrive[dst] - arrive[src];
                if (dstep <= 0) {
                    fprintf(csv_w, "L%d->L%d,%.12e,%d,,,%.12e,\n",
                            src, dst, spacing, dstep, c_theory);
                    continue;
                }
                dtime = (double)dstep * proto_dt;
                c_m = spacing / dtime;
                rel = (c_theory > 0.0) ? (c_m - c_theory) / c_theory : 0.0;
                c_sum += c_m;
                c_sum2 += c_m * c_m;
                n_pair++;
                fprintf(csv_w, "L%d->L%d,%.12e,%d,%.12e,%.12e,%.12e,%.12e\n",
                        src, dst, spacing, dstep, dtime, c_m, c_theory, rel);
            }
            fclose(csv_w);
            if (n_pair > 0) {
                c_mean = c_sum / (double)n_pair;
                if (n_pair > 1) {
                    double c_var = c_sum2 / (double)n_pair - c_mean * c_mean;
                    if (c_var < 0.0) {
                        c_var = 0.0;
                    }
                    c_std = sqrt(c_var);
                }
            }
        }
    }

    if (vmax > TOL_VMAX || dmax > TOL_DMAX) {
        fail_osc = 1;
        ok = 0;
    }
    energy(&KE, &PE);
    ET = KE + PE;
    if (!isfinite(ET) || any_nan_inf()) {
        fail_E = 1;
        ok = 0;
    }
    sum_force(&sfx, &sfy, &sfz);
    if (fabs(sfx) > TOL_F || fabs(sfy) > TOL_F || fabs(sfz) > TOL_F) {
        fail_ar = 1;
        ok = 0;
    }

    if (write_pvd(n_frames, frame_steps) != 0) {
        fail_run = 1;
        ok = 0;
    }

#ifdef _WIN32
    system("copy /Y Result\\G6-4\\vtk\\step001.vtk Result\\G6-4\\fig\\thesis_step001.vtk >nul 2>&1");
    system("copy /Y Result\\G6-4\\vtk\\step040.vtk Result\\G6-4\\fig\\thesis_step040.vtk >nul 2>&1");
    system("copy /Y Result\\G6-4\\vtk\\step080.vtk Result\\G6-4\\fig\\thesis_step080.vtk >nul 2>&1");
    system("copy /Y Result\\G6-4\\vtk\\step120.vtk Result\\G6-4\\fig\\thesis_step120.vtk >nul 2>&1");
#else
    system("cp -f Result/G6-4/vtk/step001.vtk Result/G6-4/fig/thesis_step001.vtk");
    system("cp -f Result/G6-4/vtk/step040.vtk Result/G6-4/fig/thesis_step040.vtk");
    system("cp -f Result/G6-4/vtk/step080.vtk Result/G6-4/fig/thesis_step080.vtk");
    system("cp -f Result/G6-4/vtk/step120.vtk Result/G6-4/fig/thesis_step120.vtk");
#endif

    fclose(csv_e);
    fclose(csv_l);
    fclose(csv_p);
    fclose(csv_a);

    rep = fopen("Result/G6-4/log/report.txt", "w");
    if (!rep) {
        boundary_free(&bc);
        prototype_finalize();
        return 1;
    }
    fprintf(rep, "Phase-2 G6-4 — Wave Propagation (FROZEN)\n");
    fprintf(rep, "Mission: pulse -> layer-by-layer delay (no bond break).\n");
    fprintf(rep, "BC: left FIXED | right pulse+hold PRESCRIBED_DISPLACEMENT\n");
    fprintf(rep, "Wave direction: RIGHT (L4) -> LEFT (L0)\n\n");
    fprintf(rep, "N=%d bonds=%d steps=%d pulse=%d dt=%.3e mass=%.3e\n",
            sphere_num, bond_num, N_STEPS, PULSE_STEPS, proto_dt, MASS);
    fprintf(rep, "spacing=%.6e m\n", spacing);
    fprintf(rep, "Estimated Wave Speed (theory)  c_theory = %.6e m/s\n", c_theory);
    fprintf(rep, "Measured Wave Speed (mean)     c_meas   = %.6e m/s  (n=%d)\n",
            c_mean, n_pair);
    fprintf(rep, "Measured Wave Speed (std)      c_std    = %.6e m/s\n", c_std);
    if (c_theory > 0.0 && n_pair > 0) {
        fprintf(rep, "Relative error (mean)          (c_m-c_t)/c_t = %.4f\n",
                (c_mean - c_theory) / c_theory);
    }
    fprintf(rep, "ux_amp=%.3e vmax=%.6e dmax=%.6e ET=%.6e\n\n",
            UX_AMP, vmax, dmax, ET);

    fprintf(rep, "Arrival (RIGHT -> LEFT):\n");
    fprintf(rep, "  L4 : %d   (SOURCE pulse)\n", arrive[NX - 1]);
    fprintf(rep, "  L3 : %d\n", arrive[NX - 2]);
    fprintf(rep, "  L2 : %d\n", arrive[NX - 3]);
    fprintf(rep, "  L1 : %d\n", arrive[NX - 4]);
    fprintf(rep, "  L0 : Fixed (N/A)\n\n");
    fprintf(rep, "active bonds %d -> %d (must stay ACTIVE; Wave != Break)\n\n",
            n_active0, n_active);
    fprintf(rep, "Thesis keyframes: step001 / step040 / step080 / step120.vtk\n");
    fprintf(rep, "CSV: wave_speed.csv (Measured vs Estimated)\n\n");

    fprintf(rep, "Checks:\n");
    fprintf(rep, "  1 Pulse applied / held on right       %s\n",
            fail_pulse ? "FAIL" : "PASS");
    fprintf(rep, "  2 Arrival delay (right->left)         %s\n",
            fail_delay ? "FAIL" : "PASS");
    fprintf(rep, "  3 No bond break (all ACTIVE)          %s\n",
            fail_break ? "FAIL" : "PASS");
    fprintf(rep, "  4 No oscillation explosion            %s\n",
            fail_osc ? "FAIL" : "PASS");
    fprintf(rep, "  5 Energy finite / NaN=0               %s\n",
            fail_E ? "FAIL" : "PASS");
    fprintf(rep, "  6 Internal force balance (AR)         %s\n",
            fail_ar ? "FAIL" : "PASS");
    fprintf(rep, "  Continuous run                        %s\n",
            fail_run ? "FAIL" : "PASS");
    fprintf(rep, "RESULT: %s\n", ok ? "PASS" : "FAIL");
    if (ok) {
        fprintf(rep, "Status: G6-4 FROZEN. Next: G6-5 Bond Break\n");
    }
    fclose(rep);

    if (ok) {
        lock = fopen("Result/G6-4/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock,
                    "Prototype Phase-2 G6-4 PASS / FROZEN\n"
                    "Wave Propagation (RIGHT->LEFT).\n"
                    "Arrival delay + wave_speed.csv (theory vs measured).\n"
                    "Thesis frames: step001/040/080/120. No bond break.\n"
                    "Next: G6-5 Bond Break\n");
            fclose(lock);
        }
    }

    printf("[G6-4] arrival R->L: L4=%d L3=%d L2=%d L1=%d L0=Fixed\n",
           arrive[4], arrive[3], arrive[2], arrive[1]);
    printf("[G6-4] c_theory=%.3e c_meas=%.3e +/- %.3e -> %s\n",
           c_theory, c_mean, c_std, ok ? "PASS" : "FAIL");
    printf("[G6-4] Result/G6-4/\n");

    boundary_free(&bc);
    prototype_finalize();
    return ok ? 0 : 1;
}
