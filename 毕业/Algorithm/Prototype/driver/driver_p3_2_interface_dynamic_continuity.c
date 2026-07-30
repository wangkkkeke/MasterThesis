/*
 * Prototype V2 -- P3.2 Interface Dynamic Continuity (Verification, see
 * PROTOTYPE_V2_VERIFICATION_ROADMAP.md)
 *
 * Question answered: under DYNAMIC loading, can InterfaceCoupling transmit
 * motion and a stress wave across the FEM<->DEM interface continuously,
 * without anomalous jumps or ghost force? (P3.1 already answered the
 * static-equilibrium version of this question; P3.2 is orthogonal: it
 * assumes P3.1 static continuity and adds the time dimension.)
 *
 * Same sandwich topology/Contact-Bond generation as B1R/P3.1:
 *   FEM[0,Lf] | DEM gap[Lf,Lf+Ld] | FEM[Lf+Ld,L]
 * but geometry is FREE-FREE (no fem_fix_node anywhere) and undamped
 * (fem_damp=0, dem_damp=0), matching F3's convention so energy/wave
 * behaviour is not masked by artificial damping.
 *
 * Three cases, one build (topology reused, state reset between cases):
 *
 *   P3.2-A Static Ghost Force   : rest state, zero external load -> net
 *                                 force on every free node/sphere ~ 0.
 *   P3.2-B Rigid-body Ghost Force: uniform velocity on the WHOLE assembled
 *                                 topology (FEM nodes + free DEM spheres);
 *                                 bonds must not stretch, no anomalous
 *                                 force over several steps of real rigid
 *                                 motion.
 *   P3.2-C Dynamic Interface Continuity (main case): left-face prescribed
 *                                 axial velocity half-sine pulse (F3-style,
 *                                 NOT a force pulse, NOT a ramp). Tracks:
 *                                   - displacement jump(t), velocity jump(t)
 *                                     at both interfaces -> peak/RMS
 *                                   - 4 probes -> arrival order (PASS/FAIL)
 *                                   - transmission ratio (REFERENCE only)
 *                                   - runtime stability: NaN/Inf, energy
 *                                     finite & bounded (folded into C, not
 *                                     a separate case)
 *
 * Result/P3/2/{curve,log}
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

#include "proto_api.h"
#include "fem_setup.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define N_PROBE 4

static double *g_x0, *g_y0, *g_z0;   /* FEM reference */
static double *s_x0, *s_y0, *s_z0;   /* Sphere reference (all spheres) */

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\P3 mkdir Result\\P3");
    system("if not exist Result\\P3\\2 mkdir Result\\P3\\2");
    system("if not exist Result\\P3\\2\\curve mkdir Result\\P3\\2\\curve");
    system("if not exist Result\\P3\\2\\log mkdir Result\\P3\\2\\log");
#else
    system("mkdir -p Result/P3/2/curve Result/P3/2/log");
#endif
}

/* ===================== Geometry (same sandwich skeleton as B1R/P3.1) ===================== */

static void add_hex_tets(int n000, int n100, int n110, int n010,
                         int n001, int n101, int n111, int n011,
                         int region)
{
    int t = tet_num;
    int loc[8];
    loc[0] = n000; loc[1] = n100; loc[2] = n110; loc[3] = n010;
    loc[4] = n001; loc[5] = n101; loc[6] = n111; loc[7] = n011;

    tet_node1[t] = loc[0]; tet_node2[t] = loc[1];
    tet_node3[t] = loc[3]; tet_node4[t] = loc[4];
    tet_region[t] = region; t++;

    tet_node1[t] = loc[1]; tet_node2[t] = loc[2];
    tet_node3[t] = loc[3]; tet_node4[t] = loc[6];
    tet_region[t] = region; t++;

    tet_node1[t] = loc[1]; tet_node2[t] = loc[4];
    tet_node3[t] = loc[5]; tet_node4[t] = loc[6];
    tet_region[t] = region; t++;

    tet_node1[t] = loc[3]; tet_node2[t] = loc[4];
    tet_node3[t] = loc[6]; tet_node4[t] = loc[7];
    tet_region[t] = region; t++;

    tet_node1[t] = loc[1]; tet_node2[t] = loc[3];
    tet_node3[t] = loc[4]; tet_node4[t] = loc[6];
    tet_region[t] = region; t++;

    tet_num = t;
}

static int append_fem_brick(int nx, int ny, int nz,
                            double x0, double x1,
                            double W, double H,
                            int *io_node_base)
{
    int ix, iy, iz;
    int nxp = nx + 1, nyp = ny + 1, nzp = nz + 1;
    int base = *io_node_base;
    double dx = (x1 - x0) / (double)nx;
    double dy = W / (double)ny;
    double dz = H / (double)nz;

    for (iz = 0; iz < nzp; ++iz) {
        for (iy = 0; iy < nyp; ++iy) {
            for (ix = 0; ix < nxp; ++ix) {
                int id = base + ix + nxp * (iy + nyp * iz);
                node_x[id] = x0 + dx * (double)ix;
                node_y[id] = -0.5 * W + dy * (double)iy;
                node_z[id] = -0.5 * H + dz * (double)iz;
                node_vx[id] = node_vy[id] = node_vz[id] = 0.0;
                node_fx[id] = node_fy[id] = node_fz[id] = 0.0;
                node_mass[id] = 0.0;
            }
        }
    }

    for (iz = 0; iz < nz; ++iz) {
        for (iy = 0; iy < ny; ++iy) {
            for (ix = 0; ix < nx; ++ix) {
                int n000 = base + ix + nxp * (iy + nyp * iz);
                int n100 = base + (ix + 1) + nxp * (iy + nyp * iz);
                int n010 = base + ix + nxp * ((iy + 1) + nyp * iz);
                int n110 = base + (ix + 1) + nxp * ((iy + 1) + nyp * iz);
                int n001 = base + ix + nxp * (iy + nyp * (iz + 1));
                int n101 = base + (ix + 1) + nxp * (iy + nyp * (iz + 1));
                int n011 = base + ix + nxp * ((iy + 1) + nyp * (iz + 1));
                int n111 = base + (ix + 1) + nxp * ((iy + 1) + nyp * (iz + 1));
                add_hex_tets(n000, n100, n110, n010, n001, n101, n111, n011,
                             REGION_FEM);
            }
        }
    }

    *io_node_base = base + nxp * nyp * nzp;
    return 0;
}

static int build_beam(double Lf, double Ld, double Lr,
                      double W, double H,
                      int nx_f, int nx_r, int ny, int nz)
{
    int base = 0;
    node_num = 0;
    tet_num = 0;
    append_fem_brick(nx_f, ny, nz, 0.0, Lf, W, H, &base);
    append_fem_brick(nx_r, ny, nz, Lf + Ld, Lf + Ld + Lr, W, H, &base);
    node_num = base;
    printf("[P3.2] mesh nodes=%d tets=%d  FEM[0,%.3f]+gap+FEM[%.3f,%.3f]\n",
           node_num, tet_num, Lf, Lf + Ld, Lf + Ld + Lr);
    return 0;
}

static void reset_state(void)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        node_x[i] = g_x0[i]; node_y[i] = g_y0[i]; node_z[i] = g_z0[i];
        node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
    }
    for (i = 0; i < sphere_num; ++i) {
        sphere_x[i] = s_x0[i]; sphere_y[i] = s_y0[i]; sphere_z[i] = s_z0[i];
        sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
        sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;
    }
}

static void clear_node_force(void)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
    }
}

static void set_bond_kn_all(double kn)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        bond_kn[b] = kn;
        bond_ks[b] = 0.0;
    }
}

static int count_pair_type(int want)
{
    int b, n = 0, a, c, ma, mb, typ;
    for (b = 0; b < bond_num; ++b) {
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        ma = sphere_motion_mode[a];
        mb = sphere_motion_mode[c];
        if (ma == MOTION_PROXY && mb == MOTION_PROXY) {
            typ = 0;
        } else if ((ma == MOTION_PROXY && mb == MOTION_FREE) ||
                   (ma == MOTION_FREE && mb == MOTION_PROXY)) {
            typ = 1;
        } else if (ma == MOTION_FREE && mb == MOTION_FREE) {
            typ = 2;
        } else {
            typ = -1;
        }
        if (typ == want) n++;
    }
    return n;
}

static double vnorm3(double x, double y, double z)
{
    return sqrt(x * x + y * y + z * z);
}

static int any_nan(void)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        if (!isfinite(node_x[i]) || !isfinite(node_vx[i]) || !isfinite(node_fx[i])) {
            return 1;
        }
    }
    for (i = 0; i < sphere_num; ++i) {
        if (!isfinite(sphere_x[i]) || !isfinite(sphere_vx[i]) || !isfinite(sphere_fx[i])) {
            return 1;
        }
    }
    return 0;
}

static double bond_pe(void)
{
    int b, a, c;
    double dx, dy, dz, L, st, pe = 0.0;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        st = L - bond_L0[b];
        pe += 0.5 * bond_kn[b] * st * st;
    }
    return pe;
}

static double max_bond_stretch(void)
{
    int b, a, c;
    double dx, dy, dz, L, st, m = 0.0;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        st = fabs(L - bond_L0[b]);
        if (st > m) m = st;
    }
    return m;
}

static double max_abs_force_all(void)
{
    int i;
    double m = 0.0;
    for (i = 0; i < node_num; ++i) {
        double v = vnorm3(node_fx[i], node_fy[i], node_fz[i]);
        if (v > m) m = v;
    }
    for (i = 0; i < sphere_num; ++i) {
        double v;
        if (sphere_motion_mode[i] == MOTION_PROXY) continue; /* proxy force is a raw diagnostic, not physical */
        v = vnorm3(sphere_fx[i], sphere_fy[i], sphere_fz[i]);
        if (v > m) m = v;
    }
    return m;
}

/* Closed-form half-sine velocity pulse (F3 convention): V(t), u(t) */
static void pulse_vu(double t, double V0, double tp, double *V, double *u)
{
    if (t <= tp) {
        *V = V0 * sin(M_PI * t / tp);
        *u = V0 * tp / M_PI * (1.0 - cos(M_PI * t / tp));
    } else {
        *V = 0.0;
        *u = 2.0 * V0 * tp / M_PI;
    }
}

static void apply_pulse_bc(double t, double V0, double tp)
{
    int i;
    double V, u;
    pulse_vu(t, V0, tp, &V, &u);
    for (i = 0; i < node_num; ++i) {
        if (g_x0[i] > 1.0e-12) continue;
        node_vx[i] = V;
        node_vy[i] = 0.0;
        node_vz[i] = 0.0;
        node_x[i] = g_x0[i] + u;
        node_y[i] = g_y0[i];
        node_z[i] = g_z0[i];
    }
}

/* FEM cross-section mean vx/ux nearest x_target (mesh-aligned). */
static double fem_probe_vx(double x_target)
{
    int i, n = 0;
    double s = 0.0;
    for (i = 0; i < node_num; ++i) {
        if (fabs(g_x0[i] - x_target) < 1.0e-9) { s += node_vx[i]; n++; }
    }
    return n ? s / (double)n : 0.0;
}

static double fem_probe_ux(double x_target)
{
    int i, n = 0;
    double s = 0.0;
    for (i = 0; i < node_num; ++i) {
        if (fabs(g_x0[i] - x_target) < 1.0e-9) { s += node_x[i] - g_x0[i]; n++; }
    }
    return n ? s / (double)n : 0.0;
}

/* DEM band mean vx/ux over free spheres whose REFERENCE x is in [x_lo,x_hi]. */
static double dem_band_vx(double x_lo, double x_hi)
{
    int s, n = 0;
    double sum = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        if (s_x0[s] < x_lo || s_x0[s] > x_hi) continue;
        sum += sphere_vx[s]; n++;
    }
    return n ? sum / (double)n : 0.0;
}

static double dem_band_ux(double x_lo, double x_hi)
{
    int s, n = 0;
    double sum = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        if (s_x0[s] < x_lo || s_x0[s] > x_hi) continue;
        sum += sphere_x[s] - s_x0[s]; n++;
    }
    return n ? sum / (double)n : 0.0;
}

int main(void)
{
    const double Lf = 0.070, Ld = 0.060, Lr = 0.070;
    const double L = Lf + Ld + Lr;
    const double W = 0.040, H = 0.040;
    const double E = 60.0e9, nu = 0.20, rho = 2000.0;
    const double spacing = 0.005; /* B1R/P3.1 calibration */
    const double R = 0.5 * spacing;
    const double kn = E * spacing;
    const double band = 1.5 * spacing;
    const double c_analytic = sqrt(E / rho);
    const int nx_f = 4, nx_r = 4, ny = 3, nz = 3;

    const double DT = 1.0e-7;
    const double V0 = 0.01;      /* pulse peak axial velocity, m/s */
    const double tp = 4.0e-6;    /* pulse duration, s */
    const double t_end = 2.0 * L / c_analytic; /* stop well before far-end reflection */
    const double arrive_thresh = 0.05 * V0;
    const double tol_ghost = 1.0e-6;   /* absolute force tol for A/B (Newton); >>1e-8 FP
                                           round-off floor from ~7000 bonds at kn=3e8 */

    double probe_x[N_PROBE];
    int arrived[N_PROBE];
    double arrival_t[N_PROBE], peak_v[N_PROBE];

    int i, s, step;
    long N_STEPS;
    int n_proxy = 0, n_free = 0, n_pf = 0, n_ff = 0;
    int pass_A = 0, pass_B = 0, pass_C_order = 0, pass_C_stability = 0;
    int overall_pass;
    FILE *csv, *rep, *lock;

    printf("[P3.2] Interface Dynamic Continuity (axial pulse, Free-Free sandwich)\n");
    ensure_dirs();

    if (prototype_initialize(4096, 8192, 16384, 262144) != 0) {
        return 1;
    }
    if (build_beam(Lf, Ld, Lr, W, H, nx_f, nx_r, ny, nz) != 0) {
        prototype_finalize();
        return 1;
    }

    g_x0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    if (!g_x0 || !g_y0 || !g_z0) {
        prototype_finalize();
        return 1;
    }
    for (i = 0; i < node_num; ++i) {
        g_x0[i] = node_x[i]; g_y0[i] = node_y[i]; g_z0[i] = node_z[i];
    }

    proto_sphere_radius = R;
    proto_pack_spacing = spacing;
    proto_bond_rcut = spacing * 1.42;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * R;
    proto_sphere_mass = rho * spacing * spacing * spacing;

    if (sphere_generate() != 0 || sphere_find_host_tet() != 0) {
        prototype_finalize();
        return 1;
    }
    sphere_classify();

    s_x0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    s_y0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    s_z0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!s_x0 || !s_y0 || !s_z0) {
        prototype_finalize();
        return 1;
    }
    for (i = 0; i < sphere_num; ++i) {
        s_x0[i] = sphere_x[i]; s_y0[i] = sphere_y[i]; s_z0[i] = sphere_z[i];
    }

    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) {
        prototype_finalize();
        return 1;
    }
    set_bond_kn_all(kn);

    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] == MOTION_PROXY) n_proxy++;
        else if (sphere_motion_mode[i] == MOTION_FREE) n_free++;
    }
    n_pf = count_pair_type(1);
    n_ff = count_pair_type(2);
    printf("[P3.2] spheres=%d proxy=%d free=%d bonds=%d PF=%d FF=%d\n",
           sphere_num, n_proxy, n_free, bond_num, n_pf, n_ff);
    if (n_proxy < 1 || n_free < 1 || n_pf < 1 || n_ff < 1) {
        prototype_finalize();
        fprintf(stderr, "[P3.2] FATAL: topology incomplete\n");
        return 1;
    }

    fem_set_material(E, nu, rho);
    fem_set_damping(0.0); /* undamped: F3-style energy/wave diagnostics */
    if (fem_setup_from_current_mesh() != 0) {
        prototype_finalize();
        return 1;
    }
    fem_clear_bc(); /* Free-Free everywhere: no fem_fix_node in this driver */

    /* ==================== P3.2-A: Static Ghost Force ==================== */
    {
        double fmax0, fmax_after;
        int nan_hit;

        reset_state();
        clear_node_force();
        sphere_clear_force();
        fmax0 = max_abs_force_all();

        for (step = 0; step < 5; ++step) {
            fem_step();
            sphere_clear_force();
            proxy_update();
            bond_compute_force();
            dem_step();
            clear_node_force();
            force_mapping_proxy_to_tet();
        }
        nan_hit = any_nan();
        fmax_after = max_abs_force_all();

        pass_A = !nan_hit && fmax0 < tol_ghost && fmax_after < tol_ghost;
        printf("[P3.2] P3.2-A static ghost force: Fmax0=%.3e Fmax_after=%.3e -> %s\n",
               fmax0, fmax_after, pass_A ? "PASS" : "FAIL");
    }

    /* ==================== P3.2-B: Rigid-body Ghost Force ==================== */
    {
        const double Vrb = 0.37; /* arbitrary uniform rigid velocity, m/s */
        double stretch_max, fmax;
        int nan_hit, n;

        reset_state();
        for (i = 0; i < node_num; ++i) {
            node_vx[i] = Vrb;
        }
        for (s = 0; s < sphere_num; ++s) {
            if (sphere_motion_mode[s] == MOTION_FREE) sphere_vx[s] = Vrb;
        }
        proxy_update(); /* proxies inherit Vrb from nodal velocity field */

        stretch_max = 0.0;
        for (n = 0; n < 200; ++n) {
            fem_step();
            sphere_clear_force();
            proxy_update();
            bond_compute_force();
            {
                double sm = max_bond_stretch();
                if (sm > stretch_max) stretch_max = sm;
            }
            dem_step();
            clear_node_force();
            force_mapping_proxy_to_tet();
            proto_time += DT;
        }
        nan_hit = any_nan();
        fmax = max_abs_force_all();

        pass_B = !nan_hit && stretch_max < 1.0e-9 && fmax < tol_ghost;
        printf("[P3.2] P3.2-B rigid-body ghost force: stretch_max=%.3e Fmax=%.3e -> %s\n",
               stretch_max, fmax, pass_B ? "PASS" : "FAIL");
        proto_time = 0.0;
    }

    /* ==================== P3.2-C: Dynamic Interface Continuity ==================== */
    {
        double dxL = Lf / (double)nx_f;
        double dxR = Lr / (double)nx_r;
        double jumpL_peak = 0.0, jumpR_peak = 0.0;
        double vjumpL_peak = 0.0, vjumpR_peak = 0.0;
        double jumpL_sq = 0.0, jumpR_sq = 0.0;
        long n_samp = 0;
        double ke, se, pe, etot, e0 = 0.0, emin = 1.0e300, emax = -1.0e300;
        int have_e0 = 0, nan_hit = 0;
        int all_arrived, order_ok;

        reset_state();

        probe_x[0] = dxL * floor((0.3 * Lf) / dxL + 0.5);
        probe_x[1] = Lf + 0.5 * Ld; /* DEM gap probe (band mean, no mesh snap) */
        probe_x[2] = Lf + Ld + dxR * floor((0.3 * Lr) / dxR + 0.5);
        probe_x[3] = Lf + Ld + dxR * floor((0.8 * Lr) / dxR + 0.5);
        for (i = 0; i < N_PROBE; ++i) { arrived[i] = 0; arrival_t[i] = -1.0; peak_v[i] = 0.0; }

        N_STEPS = (long)(t_end / DT) + 1;
        printf("[P3.2] P3.2-C: c_analytic=%.3f m/s t_end=%.4e s N_STEPS=%ld\n",
               c_analytic, t_end, N_STEPS);

        proto_dt = DT;
        proto_time = 0.0;

        csv = fopen("Result/P3/2/curve/wave_history.csv", "w");
        if (!csv) { prototype_finalize(); return 1; }
        fprintf(csv, "time,vp1,vp2,vp3,vp4,jumpL,jumpR,vjumpL,vjumpR,KE,SE,PE,Etot\n");

        for (step = 0; step <= N_STEPS; ++step) {
            fem_step();
            apply_pulse_bc(proto_time + proto_dt, V0, tp);

            sphere_clear_force();
            proxy_update();
            bond_compute_force();
            dem_step();
            clear_node_force();
            force_mapping_proxy_to_tet();

            if (any_nan()) { nan_hit = 1; break; }
            proto_time += proto_dt;

            {
                double vp[N_PROBE];
                double uxL_fem, uxR_fem, uxGap_L, uxGap_R, jL, jR;
                double vxL_fem, vxR_fem, vGap_L, vGap_R, vjL, vjR;

                vp[0] = fem_probe_vx(probe_x[0]);
                vp[1] = dem_band_vx(probe_x[1] - band, probe_x[1] + band);
                vp[2] = fem_probe_vx(probe_x[2]);
                vp[3] = fem_probe_vx(probe_x[3]);
                for (i = 0; i < N_PROBE; ++i) {
                    if (!arrived[i] && fabs(vp[i]) >= arrive_thresh) {
                        arrived[i] = 1; arrival_t[i] = proto_time;
                    }
                    if (fabs(vp[i]) > peak_v[i]) peak_v[i] = fabs(vp[i]);
                }

                uxL_fem = fem_probe_ux(Lf);
                uxR_fem = fem_probe_ux(Lf + Ld);
                uxGap_L = dem_band_ux(Lf, Lf + band);
                uxGap_R = dem_band_ux(Lf + Ld - band, Lf + Ld);
                jL = fabs(uxL_fem - uxGap_L);
                jR = fabs(uxR_fem - uxGap_R);
                if (jL > jumpL_peak) jumpL_peak = jL;
                if (jR > jumpR_peak) jumpR_peak = jR;
                jumpL_sq += jL * jL; jumpR_sq += jR * jR;

                vxL_fem = fem_probe_vx(Lf);
                vxR_fem = fem_probe_vx(Lf + Ld);
                vGap_L = dem_band_vx(Lf, Lf + band);
                vGap_R = dem_band_vx(Lf + Ld - band, Lf + Ld);
                vjL = fabs(vxL_fem - vGap_L);
                vjR = fabs(vxR_fem - vGap_R);
                if (vjL > vjumpL_peak) vjumpL_peak = vjL;
                if (vjR > vjumpR_peak) vjumpR_peak = vjR;
                n_samp++;

                fem_compute_energies(&ke, &se);
                pe = bond_pe();
                etot = ke + se + pe;
                if (proto_time > tp) {
                    if (!have_e0) { e0 = etot; have_e0 = 1; }
                    if (etot < emin) emin = etot;
                    if (etot > emax) emax = etot;
                }

                if (step % 2 == 0 || step == N_STEPS) {
                    fprintf(csv, "%.8e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e\n",
                            proto_time, vp[0], vp[1], vp[2], vp[3], jL, jR, vjL, vjR, ke, se, pe, etot);
                }
            }
        }
        fclose(csv);

        pass_C_stability = !nan_hit && isfinite(e0) && isfinite(emin) && isfinite(emax);

        all_arrived = arrived[0] && arrived[1] && arrived[2] && arrived[3];
        order_ok = all_arrived &&
                   arrival_t[0] < arrival_t[1] && arrival_t[1] < arrival_t[2] &&
                   arrival_t[2] < arrival_t[3];
        pass_C_order = order_ok;

        {
            double jumpL_rms = sqrt(jumpL_sq / (double)(n_samp ? n_samp : 1));
            double jumpR_rms = sqrt(jumpR_sq / (double)(n_samp ? n_samp : 1));
            double drift_pct = (have_e0 && e0 > 1.0e-30) ? (emax - emin) / e0 * 100.0 : -1.0;
            double trans_LtoGap = (peak_v[0] > 1.0e-30) ? peak_v[1] / peak_v[0] : 0.0;
            double trans_GapToR = (peak_v[1] > 1.0e-30) ? peak_v[2] / peak_v[1] : 0.0;
            double trans_overall = (peak_v[0] > 1.0e-30) ? peak_v[3] / peak_v[0] : 0.0;

            rep = fopen("Result/P3/2/log/report.txt", "w");
            if (!rep) { prototype_finalize(); return 1; }

            fprintf(rep, "Prototype V2 - P3.2 Interface Dynamic Continuity\n\n");
            fprintf(rep, "Layout: Free-Free, FEM[0,%.3f] | DEM gap[%.3f,%.3f] | FEM[%.3f,%.3f]\n",
                    Lf, Lf, Lf + Ld, Lf + Ld, L);
            fprintf(rep, "kn=%.3e spacing=%.4f (B1R/P3.1 calibration), damping=0 (energy check)\n",
                    kn, spacing);
            fprintf(rep, "Excitation: left-face prescribed axial velocity half-sine pulse (F3-style)\n");
            fprintf(rep, "V0=%.4f m/s tp=%.3e s dt=%.3e s N_STEPS=%ld c_analytic=%.3f m/s\n\n",
                    V0, tp, DT, N_STEPS, c_analytic);
            fprintf(rep, "proxy=%d free=%d bonds=%d PF=%d FF=%d\n\n", n_proxy, n_free, bond_num, n_pf, n_ff);

            fprintf(rep, "--- P3.2-A Static Ghost Force ---\n");
            fprintf(rep, "RESULT: %s\n\n", pass_A ? "PASS" : "FAIL");
            fprintf(rep, "--- P3.2-B Rigid-body Ghost Force ---\n");
            fprintf(rep, "RESULT: %s\n\n", pass_B ? "PASS" : "FAIL");

            fprintf(rep, "--- P3.2-C Dynamic Interface Continuity ---\n");
            fprintf(rep, "Displacement jump  L: peak=%.6e RMS=%.6e\n", jumpL_peak, jumpL_rms);
            fprintf(rep, "Displacement jump  R: peak=%.6e RMS=%.6e\n", jumpR_peak, jumpR_rms);
            fprintf(rep, "Velocity jump      L: peak=%.6e\n", vjumpL_peak);
            fprintf(rep, "Velocity jump      R: peak=%.6e\n\n", vjumpR_peak);

            fprintf(rep, "Probes (x, arrived, t_arrival, peak|vx|):\n");
            for (i = 0; i < N_PROBE; ++i) {
                fprintf(rep, "  P%d x=%.4f arrived=%s t=%.6e peak=%.6e\n",
                        i + 1, probe_x[i], arrived[i] ? "yes" : "NO", arrival_t[i], peak_v[i]);
            }
            fprintf(rep, "Arrival order (t1<t2<t3<t4): %s\n\n", order_ok ? "PASS" : "FAIL/INCOMPLETE");

            fprintf(rep, "Transmission ratio (REFERENCE only, not a pass/fail gate):\n");
            fprintf(rep, "  P1->Gap(P2)  peak ratio = %.4f\n", trans_LtoGap);
            fprintf(rep, "  Gap(P2)->P3  peak ratio = %.4f\n", trans_GapToR);
            fprintf(rep, "  P1->P4 (overall) peak ratio = %.4f\n\n", trans_overall);

            fprintf(rep, "Runtime stability: NaN/Inf=%s  Etotal(t>tp) drift(range)=%.4f%% of baseline\n",
                    nan_hit ? "HIT" : "none", drift_pct);
            fprintf(rep, "RESULT: %s\n\n", pass_C_stability ? "PASS" : "FAIL");

            overall_pass = pass_A && pass_B && pass_C_order && pass_C_stability;
            fprintf(rep, "Checks:\n");
            fprintf(rep, "  1 Static Ghost Force               %s\n", pass_A ? "PASS" : "FAIL");
            fprintf(rep, "  2 Rigid-body Ghost Force            %s\n", pass_B ? "PASS" : "FAIL");
            fprintf(rep, "  3 Arrival order (dynamic continuity) %s\n", pass_C_order ? "PASS" : "FAIL");
            fprintf(rep, "  4 Runtime stability                 %s\n", pass_C_stability ? "PASS" : "FAIL");
            fprintf(rep, "  5 Reflection/Transmission coeff.     Reference only (see above)\n");
            fprintf(rep, "OVERALL: %s\n", overall_pass ? "PASS" : "FAIL");
            fprintf(rep, "\nData: Result/P3/2/curve/wave_history.csv\n");
            fprintf(rep, "Next: P4 Failure Evolution.\n");
            fclose(rep);

            printf("[P3.2] jumpL_peak=%.3e jumpR_peak=%.3e order=%s stability=%s\n",
                   jumpL_peak, jumpR_peak, order_ok ? "PASS" : "FAIL",
                   pass_C_stability ? "PASS" : "FAIL");
        }
    }

    if (overall_pass) {
        lock = fopen("Result/P3/2/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock,
                    "Prototype V2 - P3.2 Interface Dynamic Continuity\n"
                    "RESULT: PASS\n"
                    "Status: P3.2 FROZEN (Reflection/Transmission coefficients are\n"
                    "reference-only, not frozen as pass/fail thresholds).\n"
                    "Next: P4 Failure Evolution\n");
            fclose(lock);
        }
    }

    printf("\n[P3.2] OVERALL: %s\n", overall_pass ? "PASS" : "FAIL");
    printf("[P3.2] Result/P3/2/log/report.txt\n");

    free(g_x0); free(g_y0); free(g_z0);
    free(s_x0); free(s_y0); free(s_z0);
    prototype_finalize();
    return overall_pass ? 0 : 1;
}
