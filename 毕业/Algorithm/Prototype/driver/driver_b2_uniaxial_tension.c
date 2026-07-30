/*
 * Phase-4 B2 — Uniaxial Tension (Material Calibration)
 *
 * Mission: calibrate DEM lattice kn so apparent bar modulus matches continuum E.
 * Layout: FEM | DEM-gap | FEM , tip +Fx, loop FPBDM.
 *
 * Primary validation target: ux vs FL/(EA)  (NOT EB bending).
 * Soft: interface ux continuity; energy; nu (lateral) reported.
 *
 * Output: Result/B2/{mesh,physical,hybrid,debug,curve,log,fig} + kn for later B1R.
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

static double *g_x0, *g_y0, *g_z0;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\B2 mkdir Result\\B2");
    system("if not exist Result\\B2\\curve mkdir Result\\B2\\curve");
    system("if not exist Result\\B2\\log mkdir Result\\B2\\log");
#else
    system("mkdir -p Result/B2/curve Result/B2/log");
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
    printf("[B2] mesh nodes=%d tets=%d\n", node_num, tet_num);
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

static double face_mean_ux(double x_face)
{
    int i, n = 0;
    double s = 0.0;
    for (i = 0; i < node_num; ++i) {
        if (fabs(g_x0[i] - x_face) > 1.0e-12) {
            continue;
        }
        s += node_x[i] - g_x0[i];
        n++;
    }
    return n ? s / (double)n : 0.0;
}

static double tip_mean_lat(double x_right, double *uy, double *uz)
{
    int i, n = 0;
    double sy = 0.0, sz = 0.0;
    for (i = 0; i < node_num; ++i) {
        if (fabs(g_x0[i] - x_right) > 1.0e-12) {
            continue;
        }
        sy += node_y[i] - g_y0[i];
        sz += node_z[i] - g_z0[i];
        n++;
    }
    if (n == 0) {
        *uy = *uz = 0.0;
        return 0.0;
    }
    *uy = sy / (double)n;
    *uz = sz / (double)n;
    return 0.0;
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

static int count_active_bonds(void)
{
    int b, n = 0;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] == BOND_ACTIVE) {
            n++;
        }
    }
    return n;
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
    const double ux_ref = Fmax * L / (E * A); /* = ux_target */
    const double spacing = 0.005;
    const double R = 0.5 * spacing;
    /* SC lattice continuum-order kn; optional scale for calibration */
    const double kn0 = E * spacing;
    const double kn_scale = 1.0; /* B2 first pass; adjust if needed */
    const double kn = kn0 * kn_scale;
    const double dem_damp = 80.0;
    const double fem_damp = 100.0;
    const double t_ramp = 8.0e-3;
    const double tol_ux = 0.10;   /* primary: |ux-ux_ref|/ux_ref */
    const double tol_iface = 0.20;

    double ux, ux_L, ux_R, ux_gap, jump_L, jump_R, jump_max;
    double uy_tip, uz_tip, eps_x, eps_y, nu_app, E_app;
    double ke, se, pe, Fnow;
    double ke_free_prev = 0.0;
    double *free_x0 = 0;
    int i, s, step;
    int nx_f = 4, nx_r = 4, ny = 2, nz = 2;
    int n_proxy = 0, n_free = 0, n_pf = 0, n_ff = 0;
    int ok = 1;
    int fail_nan = 0, fail_ux = 0, fail_iface = 0, fail_e = 0, fail_top = 0;
    char order[8];
    FILE *csv, *csv_ss, *rep, *lock, *cal;

    printf("[B2] Uniaxial Tension Calibration\n");
    printf("[B2] F=%.4e ux_ref=%.4e kn=%.3e (scale=%.2f)\n",
           Fmax, ux_ref, kn, kn_scale);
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
    printf("[B2] spheres=%d proxy=%d free=%d bonds=%d PF=%d FF=%d\n",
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

    if (vis_begin("B2", g_x0, g_y0, g_z0) != 0) {
        free(free_x0);
        prototype_finalize();
        return 1;
    }

    proto_dt = DT;
    proto_time = 0.0;

    csv = fopen("Result/B2/curve/tip_history.csv", "w");
    csv_ss = fopen("Result/B2/curve/stress_strain.csv", "w");
    if (!csv || !csv_ss) {
        free(free_x0);
        prototype_finalize();
        return 1;
    }
    fprintf(csv, "step,time,Ftip,ux,ux_ref,E_app,ke,se,pe\n");
    fprintf(csv_ss, "step,time,stress,strain,E_app\n");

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
            eps_x = ux / L;
            E_app = (fabs(eps_x) > 1.0e-30) ? (Fnow / A) / eps_x : 0.0;
            fem_compute_energies(&ke, &se);
            pe = bond_pe();
            fprintf(csv, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                    step, proto_time, Fnow, ux, ux_ref, E_app, ke, se, pe);
            fprintf(csv_ss, "%d,%.8e,%.8e,%.8e,%.8e\n",
                    step, proto_time, Fnow / A, eps_x, E_app);
        }

        if (step % VTK_EVERY == 0 || step == N_STEPS) {
            write_step_views(step);
        }

        if (step % 10000 == 0) {
            ux = right_mean_ux(L);
            printf("[B2] step=%d t=%.3e ux=%.4e ref=%.4e err=%.1f%%\n",
                   step, proto_time, ux, ux_ref,
                   fabs(ux - ux_ref) / (fabs(ux_ref) + 1e-30) * 100.0);
        }

        if (proto_time > t_ramp + 5.0e-3) {
            fem_compute_energies(&ke, &se);
            if (ke < 1.0e-8 && ke_free_prev < 1.0e-16) {
                printf("[B2] quasi-static early stop t=%.4e\n", proto_time);
                write_step_views(step);
                break;
            }
        }

        proto_time += proto_dt;
    }
    fclose(csv);
    fclose(csv_ss);

    ux = right_mean_ux(L);
    ux_L = face_mean_ux(Lf);
    ux_R = face_mean_ux(Lf + Ld);
    {
        double sumL = 0.0, sumR = 0.0;
        int nL = 0, nR = 0;
        double band = 1.5 * spacing;
        for (s = 0; s < sphere_num; ++s) {
            double du;
            if (sphere_motion_mode[s] != MOTION_FREE) {
                continue;
            }
            du = sphere_x[s] - free_x0[s];
            if (sphere_x[s] >= Lf && sphere_x[s] <= Lf + band) {
                sumL += du;
                nL++;
            }
            if (sphere_x[s] >= Lf + Ld - band && sphere_x[s] <= Lf + Ld) {
                sumR += du;
                nR++;
            }
        }
        ux_gap = 0.5 * ((nL ? sumL / (double)nL : 0.0) +
                        (nR ? sumR / (double)nR : 0.0));
        jump_L = fabs(ux_L - (nL ? sumL / (double)nL : ux_L));
        jump_R = fabs(ux_R - (nR ? sumR / (double)nR : ux_R));
    }
    jump_max = (jump_L > jump_R) ? jump_L : jump_R;

    tip_mean_lat(L, &uy_tip, &uz_tip);
    eps_x = ux / L;
    eps_y = uy_tip / (0.5 * W); /* rough lateral at tip face */
    nu_app = (fabs(eps_x) > 1.0e-30) ? -eps_y / eps_x : 0.0;
    E_app = (fabs(eps_x) > 1.0e-30) ? (Fmax / A) / eps_x : 0.0;

    fem_compute_energies(&ke, &se);
    pe = bond_pe();

    if (fabs(ux - ux_ref) / (fabs(ux_ref) + 1e-30) > tol_ux) {
        fail_ux = 1;
        ok = 0;
    }
    if (fabs(ux) > 1.0e-12 && jump_max / fabs(ux) > tol_iface) {
        fail_iface = 1;
        ok = 0;
    }
    if (!isfinite(ke) || !isfinite(se) || !isfinite(pe) ||
        ke < 0.0 || se < 0.0 || pe < 0.0) {
        fail_e = 1;
        ok = 0;
    }

    rep = fopen("Result/B2/log/report.txt", "w");
    cal = fopen("Result/B2/log/calibration.txt", "w");
    if (!rep || !cal) {
        free(free_x0);
        prototype_finalize();
        return 1;
    }

    fprintf(rep, "Phase-4 B2 — Uniaxial Tension (Calibration)\n\n");
    fprintf(rep, "Layout: FEM | DEM-gap | FEM , tip +Fx, loop FPBDM\n");
    fprintf(rep, "Validation target: ux vs FL/(EA)  (primary)\n");
    fprintf(rep, "B1 was continuity-only; B2 calibrates kn for continuum E.\n\n");
    fprintf(rep, "L=%.6f W=%.6f H=%.6f E=%.3e nu=%.2f\n", L, W, H, E, nu);
    fprintf(rep, "Fmax=%.6e ux_ref=%.6e\n", Fmax, ux_ref);
    fprintf(rep, "spacing=%.4f kn0=E*s=%.3e kn_scale=%.3f kn=%.3e kt=0\n",
            spacing, kn0, kn_scale, kn);
    fprintf(rep, "proxy=%d free=%d bonds=%d PF=%d FF=%d\n\n",
            n_proxy, n_free, bond_num, n_pf, n_ff);

    fprintf(rep, "ux          = %.6e\n", ux);
    fprintf(rep, "ux_ref      = %.6e\n", ux_ref);
    fprintf(rep, "|err|_ux    = %.2f%% (tol %.0f%%)\n",
            fabs(ux - ux_ref) / (fabs(ux_ref) + 1e-30) * 100.0, tol_ux * 100.0);
    fprintf(rep, "E_app       = %.6e  (target E=%.3e)  err=%.2f%%\n",
            E_app, E, fabs(E_app - E) / E * 100.0);
    fprintf(rep, "nu_app      = %.4f  (target nu=%.2f)  [soft]\n", nu_app, nu);
    fprintf(rep, "jump_max/ux = %.4f (tol=%.2f)\n",
            jump_max / (fabs(ux) + 1e-30), tol_iface);
    fprintf(rep, "E: KE=%.3e SE=%.3e PE=%.3e\n\n", ke, se, pe);

    fprintf(rep, "Checks:\n");
    fprintf(rep, "  1 Topology                               %s\n",
            fail_top ? "FAIL" : "PASS");
    fprintf(rep, "  2 Runtime stable                         %s\n",
            fail_nan ? "FAIL" : "PASS");
    fprintf(rep, "  3 ux vs FL/EA (tol %.0f%%)                 %s\n",
            tol_ux * 100.0, fail_ux ? "FAIL" : "PASS");
    fprintf(rep, "  4 Interface ux continuity                %s\n",
            fail_iface ? "FAIL" : "PASS");
    fprintf(rep, "  5 Energy finite                          %s\n",
            fail_e ? "FAIL" : "PASS");
    fprintf(rep, "RESULT: %s\n", ok ? "PASS" : "FAIL");
    fprintf(rep, "Next: B1R re-run cantilever with calibrated kn; then B3 Wave.\n");
    fclose(rep);

    fprintf(cal,
            "# B2 calibration constants for B1R / later cases\n"
            "E=%.6e\n"
            "nu=%.6e\n"
            "rho=%.6e\n"
            "spacing=%.6e\n"
            "kn_scale=%.6e\n"
            "kn=%.6e\n"
            "kt=0.0\n"
            "E_app=%.6e\n"
            "ux_err_rel=%.6e\n"
            "status=%s\n",
            E, nu, rho, spacing, kn_scale, kn, E_app,
            fabs(ux - ux_ref) / (fabs(ux_ref) + 1e-30),
            ok ? "PASS" : "FAIL");
    fclose(cal);

    if (ok) {
        lock = fopen("Result/B2/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock,
                    "Phase-4 B2 PASS\n"
                    "Uniaxial tension: kn calibrated to continuum E order.\n"
                    "kn=%.6e (kn0=E*spacing, scale=%.3f)\n"
                    "Next: B1R or B3\n",
                    kn, kn_scale);
            fclose(lock);
        }
    }

    printf("[B2] ux=%.4e ref=%.4e E_app/E=%.3f jump=%.3f -> %s\n",
           ux, ux_ref, E_app / E, jump_max / (fabs(ux) + 1e-30),
           ok ? "PASS" : "FAIL");
    printf("[B2] Result/B2/\n");

    free(free_x0);
    free(g_x0); free(g_y0); free(g_z0);
    (void)ux_gap;
    vis_end();
    prototype_finalize();
    return ok ? 0 : 1;
}
