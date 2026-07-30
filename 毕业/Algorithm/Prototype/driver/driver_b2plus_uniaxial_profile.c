/*
 * Phase-4 B2+ — Uniaxial Tension Analytic Profiles
 *
 * Completes B2: same scene + B2 frozen kn, adds analytic checks
 *   u(x) = F x / (E A)
 *   eps  = F / (E A)   (uniform)
 *   sig  = F / A       (uniform)
 *
 * Sample symbiotic u(x) on stations; eps from du/dx; sig = E * eps_fd.
 *
 * Result/B2plus/{mesh,physical,hybrid,debug,curve,log,fig}
 * Visualization via view_export (VISUALIZATION_ARCHITECTURE.md V1).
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
#include "vis_export.h"

#define N_STEPS   80000
#define VTK_EVERY 10000
#define DT        1.0e-7
#define N_STAT    21

static double *g_x0, *g_y0, *g_z0;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\B2plus mkdir Result\\B2plus");
    system("if not exist Result\\B2plus\\curve mkdir Result\\B2plus\\curve");
    system("if not exist Result\\B2plus\\log mkdir Result\\B2plus\\log");
#else
    system("mkdir -p Result/B2plus/curve Result/B2plus/log");
#endif
}

static void clear_node_force(void)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
    }
}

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

static int build_bar(double Lf, double Ld, double Lr,
                     double W, double H,
                     int nx_f, int nx_r, int ny, int nz)
{
    int base = 0;
    node_num = 0;
    tet_num = 0;
    append_fem_brick(nx_f, ny, nz, 0.0, Lf, W, H, &base);
    append_fem_brick(nx_r, ny, nz, Lf + Ld, Lf + Ld + Lr, W, H, &base);
    node_num = base;
    printf("[B2+] mesh nodes=%d tets=%d\n", node_num, tet_num);
    return 0;
}

static void apply_left_bc(void)
{
    int i;
    fem_clear_bc();
    for (i = 0; i < node_num; ++i) {
        if (g_x0[i] <= 1.0e-12) {
            fem_fix_node(i);
        }
    }
}

static void apply_right_load(double x_right, double Fx)
{
    int i, n = 0;
    for (i = 0; i < node_num; ++i) {
        if (fabs(g_x0[i] - x_right) < 1.0e-12) {
            n++;
        }
    }
    if (n == 0) {
        return;
    }
    for (i = 0; i < node_num; ++i) {
        if (fabs(g_x0[i] - x_right) < 1.0e-12) {
            node_fx[i] += Fx / (double)n;
        }
    }
}

static double right_mean_ux(double x_right)
{
    int i, n = 0;
    double s = 0.0;
    for (i = 0; i < node_num; ++i) {
        if (fabs(g_x0[i] - x_right) > 1.0e-12) {
            continue;
        }
        s += node_x[i] - g_x0[i];
        n++;
    }
    return n ? s / (double)n : 0.0;
}

static void set_bond_kn_all(double kn)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        bond_kn[b] = kn;
        bond_ks[b] = 0.0;
    }
}

static void damp_free_spheres(double alpha)
{
    int s;
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) {
            continue;
        }
        sphere_fx[s] -= alpha * sphere_mass[s] * sphere_vx[s];
        sphere_fy[s] -= alpha * sphere_mass[s] * sphere_vy[s];
        sphere_fz[s] -= alpha * sphere_mass[s] * sphere_vz[s];
    }
}

static void zero_free_velocity_on_ke_drop(double *ke_prev)
{
    int s;
    double ke = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) {
            continue;
        }
        ke += 0.5 * sphere_mass[s] *
              (sphere_vx[s] * sphere_vx[s] +
               sphere_vy[s] * sphere_vy[s] +
               sphere_vz[s] * sphere_vz[s]);
    }
    if (*ke_prev > 1.0e-16 && ke < *ke_prev) {
        for (s = 0; s < sphere_num; ++s) {
            if (sphere_motion_mode[s] == MOTION_FREE) {
                sphere_vx[s] = sphere_vy[s] = sphere_vz[s] = 0.0;
            }
        }
        ke = 0.0;
    }
    *ke_prev = ke;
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
        if (typ == want) {
            n++;
        }
    }
    return n;
}

static double bond_pe(void)
{
    int b, a, c;
    double dx, dy, dz, L, st, pe = 0.0;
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
        pe += 0.5 * bond_kn[b] * st * st;
    }
    return pe;
}

static int any_nan(void)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        if (!isfinite(node_x[i]) || !isfinite(node_vx[i])) {
            return 1;
        }
    }
    for (i = 0; i < sphere_num; ++i) {
        if (!isfinite(sphere_x[i]) || !isfinite(sphere_fx[i])) {
            return 1;
        }
    }
    return 0;
}

static int write_step_views(int step)
{
    VisualizationConfig cfg;
    vis_config_default(&cfg);
    cfg.enable_debug = 1;
    return view_export(step, &cfg);
}

/* Mean ux on one unique x-plane (tol merge) */
static double plane_mean_ux(double xplane, double tol,
                            double Lf, double Ld, const double *free_x0)
{
    int i, n = 0;
    double s = 0.0;
    int in_dem = (xplane > Lf - 1.0e-9 && xplane < Lf + Ld + 1.0e-9);

    if (in_dem) {
        for (i = 0; i < sphere_num; ++i) {
            if (sphere_motion_mode[i] != MOTION_FREE) {
                continue;
            }
            if (fabs(free_x0[i] - xplane) > tol) {
                continue;
            }
            s += sphere_x[i] - free_x0[i];
            n++;
        }
    } else {
        for (i = 0; i < node_num; ++i) {
            if (fabs(g_x0[i] - xplane) > tol) {
                continue;
            }
            s += node_x[i] - g_x0[i];
            n++;
        }
    }
    return n > 0 ? s / (double)n : 0.0;
}

/*
 * Build sorted unique sampling planes from FEM nodes + DEM free particles.
 * Returns count; fills px[], pu[] (ux on each plane).
 */
static int build_ux_planes(double *px, double *pu, int cap,
                           double merge, double Lf, double Ld,
                           const double *free_x0)
{
    int i, n = 0, j, k;
    double tmp;

    for (i = 0; i < node_num && n < cap; ++i) {
        double x = g_x0[i];
        int dup = 0;
        for (j = 0; j < n; ++j) {
            if (fabs(px[j] - x) <= merge) {
                dup = 1;
                break;
            }
        }
        if (!dup) {
            px[n++] = x;
        }
    }
    for (i = 0; i < sphere_num && n < cap; ++i) {
        double x;
        int dup = 0;
        if (sphere_motion_mode[i] != MOTION_FREE) {
            continue;
        }
        x = free_x0[i];
        for (j = 0; j < n; ++j) {
            if (fabs(px[j] - x) <= merge) {
                dup = 1;
                break;
            }
        }
        if (!dup) {
            px[n++] = x;
        }
    }

    /* insertion sort */
    for (i = 1; i < n; ++i) {
        tmp = px[i];
        k = i;
        while (k > 0 && px[k - 1] > tmp) {
            px[k] = px[k - 1];
            k--;
        }
        px[k] = tmp;
    }

    for (i = 0; i < n; ++i) {
        pu[i] = plane_mean_ux(px[i], merge, Lf, Ld, free_x0);
    }
    return n;
}

/* Linear interpolate ux(x) from plane table */
static double interp_ux(double x, const double *px, const double *pu, int np)
{
    int i;
    if (np < 1) {
        return 0.0;
    }
    if (x <= px[0]) {
        return pu[0];
    }
    if (x >= px[np - 1]) {
        return pu[np - 1];
    }
    for (i = 0; i < np - 1; ++i) {
        if (x >= px[i] && x <= px[i + 1]) {
            double t = (x - px[i]) / (px[i + 1] - px[i] + 1e-30);
            return pu[i] * (1.0 - t) + pu[i + 1] * t;
        }
    }
    return pu[np - 1];
}

int main(void)
{
    const double Lf = 0.080;
    const double Ld = 0.040;
    const double Lr = 0.080;
    const double L = Lf + Ld + Lr;
    const double W = 0.020;
    const double H = 0.020;
    const double E = 60.0e9;
    const double nu = 0.20;
    const double rho = 2000.0;
    const double A = W * H;
    const double ux_target = 1.0e-4;
    const double Fmax = E * A * ux_target / L;
    const double ux_ref = Fmax * L / (E * A);
    const double eps_ref = Fmax / (E * A);
    const double sig_ref = Fmax / A;
    const double spacing = 0.005;
    const double R = 0.5 * spacing;
    const double kn = E * spacing; /* B2 frozen */
    const double dem_damp = 80.0;
    const double fem_damp = 100.0;
    const double t_ramp = 8.0e-3;
    const double tol_ux = 0.10;
    const double tol_u = 0.15;   /* u(x) max rel */
    const double tol_es = 0.25;  /* eps/sig RMS rel (FD noise) */
    const double merge = 0.6 * spacing;
    const double h_eps = 0.020;  /* FD half-window ~ FEM cell */

    double xs[N_STAT], ux_s[N_STAT], ux_a[N_STAT];
    double eps_s[N_STAT], eps_a[N_STAT];
    double sig_s[N_STAT], sig_a[N_STAT];
    double px[256], pu[256];
    double ux, ke, se, pe, Fnow, E_app;
    double ke_free_prev = 0.0;
    double err_u_max = 0.0, err_e_max = 0.0, err_s_max = 0.0;
    double err_u_rms = 0.0, err_e_rms = 0.0, err_s_rms = 0.0;
    double *free_x0 = 0;
    int i, s, step, n_ok, n_plane;
    int nx_f = 4, nx_r = 4, ny = 2, nz = 2;
    int n_proxy = 0, n_free = 0, n_pf = 0, n_ff = 0;
    int ok = 1;
    int fail_nan = 0, fail_top = 0, fail_ux = 0;
    int fail_u = 0, fail_e = 0, fail_s = 0, fail_eng = 0;
    char order[8];
    FILE *csv, *fp_u, *fp_e, *fp_s, *rep, *lock;

    printf("[B2+] Uniaxial Tension Analytic Profiles\n");
    printf("[B2+] F=%.4e ux_ref=%.4e eps_ref=%.4e sig_ref=%.4e kn=%.3e\n",
           Fmax, ux_ref, eps_ref, sig_ref, kn);
    ensure_dirs();

    if (prototype_initialize(2048, 4096, 8192, 65536) != 0) {
        return 1;
    }
    if (build_bar(Lf, Ld, Lr, W, H, nx_f, nx_r, ny, nz) != 0) {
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
        g_x0[i] = node_x[i];
        g_y0[i] = node_y[i];
        g_z0[i] = node_z[i];
    }

    proto_sphere_radius = R;
    proto_pack_spacing = spacing;
    /* rcut kept as harmless search-radius pre-filter; theoretical criterion
       is surface_gap<=gap_tol (BOND_POLICY_CONTACT, frozen V2 default). */
    proto_bond_rcut = spacing * 1.01;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * R;
    proto_sphere_mass = rho * spacing * spacing * spacing;

    if (sphere_generate() != 0 || sphere_find_host_tet() != 0) {
        prototype_finalize();
        return 1;
    }
    sphere_classify();
    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) {
        prototype_finalize();
        return 1;
    }
    set_bond_kn_all(kn);

    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] == MOTION_PROXY) {
            n_proxy++;
        } else if (sphere_motion_mode[i] == MOTION_FREE) {
            n_free++;
        }
    }
    n_pf = count_pair_type(1);
    n_ff = count_pair_type(2);
    printf("[B2+] spheres=%d proxy=%d free=%d bonds=%d PF=%d FF=%d\n",
           sphere_num, n_proxy, n_free, bond_num, n_pf, n_ff);

    if (n_proxy < 1 || n_free < 1 || n_pf < 1 || n_ff < 1) {
        fail_top = 1;
        ok = 0;
    }

    free_x0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!free_x0) {
        prototype_finalize();
        return 1;
    }
    for (s = 0; s < sphere_num; ++s) {
        free_x0[s] = sphere_x[s];
    }

    fem_set_material(E, nu, rho);
    fem_set_damping(fem_damp);
    if (fem_setup_from_current_mesh() != 0) {
        free(free_x0);
        prototype_finalize();
        return 1;
    }
    apply_left_bc();

    if (vis_begin("B2plus", g_x0, g_y0, g_z0) != 0) {
        free(free_x0);
        prototype_finalize();
        return 1;
    }

    proto_dt = DT;
    proto_time = 0.0;

    csv = fopen("Result/B2plus/curve/tip_history.csv", "w");
    if (!csv) {
        free(free_x0);
        prototype_finalize();
        return 1;
    }
    fprintf(csv, "step,time,Ftip,ux,ux_ref,E_app,ke,se,pe\n");

    for (step = 0; step <= N_STEPS; ++step) {
        Fnow = (proto_time < t_ramp) ? Fmax * (proto_time / t_ramp) : Fmax;

        apply_right_load(L, Fnow);

        order[0] = 'F';
        fem_step();

        sphere_clear_force();
        order[1] = 'P';
        proxy_update();

        order[2] = 'B';
        bond_compute_force();
        damp_free_spheres(dem_damp);

        order[3] = 'D';
        dem_step();
        zero_free_velocity_on_ke_drop(&ke_free_prev);

        clear_node_force();
        order[4] = 'M';
        force_mapping_proxy_to_tet();
        order[5] = '\0';

        if (strcmp(order, "FPBDM") != 0 || any_nan()) {
            fail_nan = 1;
            ok = 0;
            break;
        }

        if (step % 200 == 0 || step == N_STEPS) {
            ux = right_mean_ux(L);
            E_app = (fabs(ux) > 1.0e-30) ? (Fnow / A) / (ux / L) : 0.0;
            fem_compute_energies(&ke, &se);
            pe = bond_pe();
            fprintf(csv, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                    step, proto_time, Fnow, ux, ux_ref, E_app, ke, se, pe);
        }

        if (step % VTK_EVERY == 0 || step == N_STEPS) {
            write_step_views(step);
        }

        if (step % 10000 == 0) {
            ux = right_mean_ux(L);
            printf("[B2+] step=%d t=%.3e ux=%.4e ref=%.4e err=%.1f%%\n",
                   step, proto_time, ux, ux_ref,
                   fabs(ux - ux_ref) / (fabs(ux_ref) + 1e-30) * 100.0);
        }

        if (proto_time > t_ramp + 5.0e-3) {
            fem_compute_energies(&ke, &se);
            if (ke < 1.0e-8 && ke_free_prev < 1.0e-16) {
                printf("[B2+] quasi-static early stop t=%.4e\n", proto_time);
                write_step_views(step);
                break;
            }
        }

        proto_time += proto_dt;
    }
    fclose(csv);

    ux = right_mean_ux(L);
    if (fabs(ux - ux_ref) / (fabs(ux_ref) + 1e-30) > tol_ux) {
        fail_ux = 1;
        ok = 0;
    }

    /* ---- Analytic profiles (interp u; eps via wide FD) ---- */
    n_plane = build_ux_planes(px, pu, 256, merge, Lf, Ld, free_x0);
    printf("[B2+] ux planes=%d\n", n_plane);

    for (i = 0; i < N_STAT; ++i) {
        xs[i] = L * (double)i / (double)(N_STAT - 1);
        ux_a[i] = Fmax * xs[i] / (E * A);
        eps_a[i] = eps_ref;
        sig_a[i] = sig_ref;
        ux_s[i] = interp_ux(xs[i], px, pu, n_plane);
    }

    for (i = 0; i < N_STAT; ++i) {
        double x0 = xs[i] - h_eps;
        double x1 = xs[i] + h_eps;
        if (x0 < 0.0) {
            x0 = 0.0;
        }
        if (x1 > L) {
            x1 = L;
        }
        if (x1 - x0 < 0.5 * h_eps) {
            eps_s[i] = eps_ref;
        } else {
            eps_s[i] = (interp_ux(x1, px, pu, n_plane) -
                        interp_ux(x0, px, pu, n_plane)) /
                       (x1 - x0 + 1e-30);
        }
        sig_s[i] = E * eps_s[i];
    }

    n_ok = 0;
    for (i = 2; i < N_STAT - 2; ++i) { /* skip BC / tip FD fringe */
        double eu, ee, es;
        eu = fabs(ux_s[i] - ux_a[i]) / (fabs(ux_a[i]) + 1e-30);
        ee = fabs(eps_s[i] - eps_a[i]) / (fabs(eps_a[i]) + 1e-30);
        es = fabs(sig_s[i] - sig_a[i]) / (fabs(sig_a[i]) + 1e-30);
        if (eu > err_u_max) {
            err_u_max = eu;
        }
        if (ee > err_e_max) {
            err_e_max = ee;
        }
        if (es > err_s_max) {
            err_s_max = es;
        }
        err_u_rms += eu * eu;
        err_e_rms += ee * ee;
        err_s_rms += es * es;
        n_ok++;
    }
    if (n_ok > 0) {
        err_u_rms = sqrt(err_u_rms / (double)n_ok);
        err_e_rms = sqrt(err_e_rms / (double)n_ok);
        err_s_rms = sqrt(err_s_rms / (double)n_ok);
    }

    if (err_u_max > tol_u) {
        fail_u = 1;
        ok = 0;
    }
    if (err_e_rms > tol_es) {
        fail_e = 1;
        ok = 0;
    }
    if (err_s_rms > tol_es) {
        fail_s = 1;
        ok = 0;
    }

    fem_compute_energies(&ke, &se);
    pe = bond_pe();
    if (!isfinite(ke) || !isfinite(se) || !isfinite(pe)) {
        fail_eng = 1;
        ok = 0;
    }

    fp_u = fopen("Result/B2plus/curve/ux_profile.csv", "w");
    fp_e = fopen("Result/B2plus/curve/eps_profile.csv", "w");
    fp_s = fopen("Result/B2plus/curve/sig_profile.csv", "w");
    if (fp_u && fp_e && fp_s) {
        fprintf(fp_u, "x,ux_analytic,ux_symbiotic,err_rel,region\n");
        fprintf(fp_e, "x,eps_analytic,eps_symbiotic,err_rel,region\n");
        fprintf(fp_s, "x,sig_analytic,sig_symbiotic,err_rel,region\n");
        for (i = 0; i < N_STAT; ++i) {
            const char *reg;
            if (xs[i] < Lf - 1e-9) {
                reg = "FEM_L";
            } else if (xs[i] > Lf + Ld + 1e-9) {
                reg = "FEM_R";
            } else {
                reg = "DEM";
            }
            fprintf(fp_u, "%.8e,%.8e,%.8e,%.6e,%s\n",
                    xs[i], ux_a[i], ux_s[i],
                    fabs(ux_s[i] - ux_a[i]) / (fabs(ux_a[i]) + 1e-30), reg);
            fprintf(fp_e, "%.8e,%.8e,%.8e,%.6e,%s\n",
                    xs[i], eps_a[i], eps_s[i],
                    fabs(eps_s[i] - eps_a[i]) / (fabs(eps_a[i]) + 1e-30), reg);
            fprintf(fp_s, "%.8e,%.8e,%.8e,%.6e,%s\n",
                    xs[i], sig_a[i], sig_s[i],
                    fabs(sig_s[i] - sig_a[i]) / (fabs(sig_a[i]) + 1e-30), reg);
        }
        fclose(fp_u);
        fclose(fp_e);
        fclose(fp_s);
    }

    rep = fopen("Result/B2plus/log/report.txt", "w");
    if (!rep) {
        free(free_x0);
        prototype_finalize();
        return 1;
    }
    fprintf(rep, "Phase-4 B2+ - Uniaxial Tension Analytic Profiles\n\n");
    fprintf(rep, "Analytic (1D bar):\n");
    fprintf(rep, "  u(x) = F x / (E A)\n");
    fprintf(rep, "  eps  = F / (E A)\n");
    fprintf(rep, "  sig  = F / A\n\n");
    fprintf(rep, "Symbiotic: u=plane-interp; eps=du/dx (h=%.3f); sig=E*eps\n",
            h_eps);
    fprintf(rep, "kn frozen from B2: %.3e\n\n", kn);
    fprintf(rep, "L=%.6f A=%.6e F=%.6e planes=%d\n", L, A, Fmax, n_plane);
    fprintf(rep, "tip ux=%.6e  ref=%.6e  err=%.2f%%\n\n",
            ux, ux_ref, fabs(ux - ux_ref) / (fabs(ux_ref) + 1e-30) * 100.0);

    fprintf(rep, "Profile errors (interior; u_max<=%.0f%%, eps/sig_rms<=%.0f%%):\n",
            tol_u * 100.0, tol_es * 100.0);
    fprintf(rep, "  u(x):   max=%.2f%%  rms=%.2f%%\n",
            err_u_max * 100.0, err_u_rms * 100.0);
    fprintf(rep, "  eps(x): max=%.2f%%  rms=%.2f%%\n",
            err_e_max * 100.0, err_e_rms * 100.0);
    fprintf(rep, "  sig(x): max=%.2f%%  rms=%.2f%%\n\n",
            err_s_max * 100.0, err_s_rms * 100.0);

    fprintf(rep, "Checks:\n");
    fprintf(rep, "  1 Topology                               %s\n",
            fail_top ? "FAIL" : "PASS");
    fprintf(rep, "  2 Runtime / no NaN                       %s\n",
            fail_nan ? "FAIL" : "PASS");
    fprintf(rep, "  3 Tip ux vs FL/EA                        %s\n",
            fail_ux ? "FAIL" : "PASS");
    fprintf(rep, "  4 u(x) vs analytic (max)                 %s\n",
            fail_u ? "FAIL" : "PASS");
    fprintf(rep, "  5 eps(x) vs analytic (rms)               %s\n",
            fail_e ? "FAIL" : "PASS");
    fprintf(rep, "  6 sig(x) vs analytic (rms)               %s\n",
            fail_s ? "FAIL" : "PASS");
    fprintf(rep, "  7 Energy finite                          %s\n",
            fail_eng ? "FAIL" : "PASS");
    fprintf(rep, "RESULT: %s\n", ok ? "PASS" : "FAIL");
    fprintf(rep, "Next: B3+ wave speed c=dx/dt vs sqrt(E/rho).\n");
    fclose(rep);

    if (ok) {
        lock = fopen("Result/B2plus/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock,
                    "Phase-4 B2+ PASS\n"
                    "Uniaxial bar analytic profiles u/eps/sig.\n"
                    "u max_err=%.2f%% eps rms=%.2f%% sig rms=%.2f%%\n"
                    "Next: B3+\n",
                    err_u_max * 100.0, err_e_rms * 100.0, err_s_rms * 100.0);
            fclose(lock);
        }
    }

    printf("[B2+] tip_err=%.1f%% u_max=%.1f%% eps_rms=%.1f%% sig_rms=%.1f%% -> %s\n",
           fabs(ux - ux_ref) / (fabs(ux_ref) + 1e-30) * 100.0,
           err_u_max * 100.0, err_e_rms * 100.0, err_s_rms * 100.0,
           ok ? "PASS" : "FAIL");
    printf("[B2+] Result/B2plus/\n");

    free(free_x0);
    free(g_x0); free(g_y0); free(g_z0);
    vis_end();
    prototype_finalize();
    return ok ? 0 : 1;
}
