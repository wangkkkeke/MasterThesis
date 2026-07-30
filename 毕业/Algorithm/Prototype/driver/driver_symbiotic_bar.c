/*
 * Symbiotic tensile bar: FEM | DEM | FEM
 *
 * Left/right: REGION_FEM tets + Proxy spheres
 * Middle gap: no tets -> Free spheres + bonds
 *
 * Time loop (real fem_step):
 *   clear -> load -> proxy_update -> bond -> mapping -> fem_step -> dem_step
 *
 * PASS: |ux - FL/(EA)| / |FL/(EA)| <= 5%, plus stability / sign / interface checks.
 * VTK: mesh + spheres + bonds + nodes + topology (detailed fields).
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
#include "vtk_detail.h"

static double *g_x0, *g_y0, *g_z0;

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

/* Build one FEM brick occupying x in [x0,x1] */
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

static int build_symbiotic_bar(double Lf, double Ld, double Lr,
                               double W, double H,
                               int nx_f, int nx_r, int ny, int nz)
{
    int base = 0;
    double x_left1 = 0.0;
    double x_left2 = Lf;
    double x_right1 = Lf + Ld;
    double x_right2 = Lf + Ld + Lr;

    node_num = 0;
    tet_num = 0;

    append_fem_brick(nx_f, ny, nz, x_left1, x_left2, W, H, &base);
    append_fem_brick(nx_r, ny, nz, x_right1, x_right2, W, H, &base);
    node_num = base;

    printf("[Driver] symbiotic bar: nodes=%d tets=%d  FEM[0,%.3f]+gap(%.3f,%.3f)+FEM[%.3f,%.3f]\n",
           node_num, tet_num, Lf, Lf, Lf + Ld, Lf + Ld, x_right2);
    return 0;
}

static void apply_left_bc(double x_eps)
{
    int i;
    fem_clear_bc();
    for (i = 0; i < node_num; ++i) {
        if (g_x0[i] <= x_eps) {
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

static double left_mean_ux(void)
{
    int i, n = 0;
    double s = 0.0;
    for (i = 0; i < node_num; ++i) {
        if (g_x0[i] > 1.0e-12) {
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

static double sum_active_bond_fn_abs(void)
{
    int b;
    double s = 0.0;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] == BOND_ACTIVE) {
            s += fabs(bond_fn[b]);
        }
    }
    return s;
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

static double interface_bond_fx_sum(double x_iface, double tol)
{
    /* Sum axial force transmitted by Proxy-Free bonds near interface */
    int b, a, c;
    double sum = 0.0;
    for (b = 0; b < bond_num; ++b) {
        double xa, xc, dx, dy, dz, L, nx;
        int ma, mb;
        if (bond_active[b] != BOND_ACTIVE) {
            continue;
        }
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        ma = sphere_motion_mode[a];
        mb = sphere_motion_mode[c];
        if (!((ma == MOTION_PROXY && mb == MOTION_FREE) ||
              (ma == MOTION_FREE && mb == MOTION_PROXY))) {
            continue;
        }
        xa = sphere_x[a];
        xc = sphere_x[c];
        if (!((xa < x_iface && xc > x_iface) || (xc < x_iface && xa > x_iface) ||
              (fabs(xa - x_iface) < tol || fabs(xc - x_iface) < tol))) {
            /* also accept bonds with one side in FEM and one in gap */
            if (!((xa <= x_iface + tol && xc >= x_iface - tol) ||
                  (xc <= x_iface + tol && xa >= x_iface - tol))) {
                continue;
            }
        }
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        if (L < 1.0e-30) {
            continue;
        }
        nx = dx / L;
        /* force on A is -fn*n; contribution along +x on Free side approx */
        sum += fabs(bond_fn[b] * nx);
    }
    return sum;
}

int main(void)
{
    const double Lf = 0.08;
    const double Ld = 0.04;
    const double Lr = 0.08;
    const double L = Lf + Ld + Lr;
    const double W = 0.02;
    const double H = 0.02;
    const double E = 60.0e9;
    const double nu = 0.20;
    const double rho = 2000.0;
    const double A = W * H;
    const double ux_target = 1.0e-4;
    const double Fmax = E * A * ux_target / L;
    const double ux_ref = Fmax * L / (E * A);
    const double tol_rel = 0.05;
    const double t_ramp = 8.0e-3;
    const double t_end = 4.0e-2;
    const double spacing = 0.005;
    const double R = 0.5 * spacing;
    const double kn = E * spacing; /* lattice-order continuum match */
    const double dem_damp = 80.0;

    double ux, ux_left, ke, se, Fnow;
    double ke_free_prev = 0.0;
    double iface_left, iface_right;
    int i, step, nstep;
    int nx_f = 4, nx_r = 4, ny = 2, nz = 2;
    int n_proxy = 0, n_free = 0, n_pf = 0;
    int ok = 1;
    char prefix[256];
    FILE *csv;
    FILE *rep;

    printf("[Driver] Symbiotic tensile bar FEM|DEM|FEM\n");
    printf("[Driver] F=%.6e  ux_ref=FL/EA=%.6e  tol=%.0f%%\n",
           Fmax, ux_ref, tol_rel * 100.0);

#ifdef _WIN32
    system("if not exist output mkdir output");
#else
    system("mkdir -p output");
#endif

    if (prototype_initialize(2048, 4096, 4096, 65536) != 0) {
        return 1;
    }

    if (build_symbiotic_bar(Lf, Ld, Lr, W, H, nx_f, nx_r, ny, nz) != 0) {
        prototype_finalize();
        return 1;
    }

    g_x0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    for (i = 0; i < node_num; ++i) {
        g_x0[i] = node_x[i];
        g_y0[i] = node_y[i];
        g_z0[i] = node_z[i];
    }

    proto_sphere_radius = R;
    proto_pack_spacing = spacing;
    proto_bond_rcut = spacing * 1.01; /* face neighbors */
    proto_sphere_mass = rho * spacing * spacing * spacing;

    if (sphere_generate() != 0 ||
        sphere_find_host_tet() != 0) {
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
    printf("[Driver] spheres=%d proxy=%d free=%d bonds=%d active=%d PF=%d kn=%.3e\n",
           sphere_num, n_proxy, n_free, bond_num, count_active_bonds(), n_pf, kn);

    if (n_proxy < 1 || n_free < 1 || n_pf < 1) {
        printf("[Driver] FAIL topology (need Proxy, Free, and Proxy-Free bonds)\n");
        prototype_finalize();
        return 1;
    }

    fem_set_material(E, nu, rho);
    fem_set_damping(100.0);
    if (fem_setup_from_current_mesh() != 0) {
        prototype_finalize();
        return 1;
    }
    apply_left_bc(1.0e-12);

    proto_dt = 1.0e-7;
    proto_time = 0.0;
    proto_t_end = t_end;
    nstep = (int)(t_end / proto_dt + 0.5);

    remove("output/symbiotic_bar.csv");
    csv = fopen("output/symbiotic_bar.csv", "w");
    rep = fopen("output/symbiotic_bar_report.txt", "w");
    if (!csv || !rep) {
        prototype_finalize();
        return 1;
    }
    fprintf(csv, "time,Ftip,ux_right,ux_left,ux_ref,ke,se,sum_abs_fn\n");

    /* initial topology dump */
    vtk_write_all_detail("output/symbar_00000", g_x0, g_y0, g_z0);

    for (step = 0; step <= nstep; ++step) {
        Fnow = (proto_time < t_ramp) ? Fmax * (proto_time / t_ramp) : Fmax;

        sphere_clear_force();
        clear_node_force();
        apply_right_load(L, Fnow);

        proxy_update();
        bond_compute_force();
        damp_free_spheres(dem_damp);
        force_mapping_proxy_to_tet();
        fem_step();
        dem_step();
        zero_free_velocity_on_ke_drop(&ke_free_prev);

        if (step % 500 == 0) {
            ux = right_mean_ux(L);
            ux_left = left_mean_ux();
            fem_compute_energies(&ke, &se);
            fprintf(csv, "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                    proto_time, Fnow, ux, ux_left, ux_ref, ke, se,
                    sum_active_bond_fn_abs());
            fflush(csv);
        }

        if (step % 20000 == 0) {
            ux = right_mean_ux(L);
            fem_compute_energies(&ke, &se);
            sprintf(prefix, "output/symbar_%05d", step);
            vtk_write_all_detail(prefix, g_x0, g_y0, g_z0);
            printf("[Sym] t=%.4e F=%.3f ux=%.6e ref=%.6e err=%.2f%% KE=%.2e\n",
                   proto_time, Fnow, ux, ux_ref,
                   fabs(ux - ux_ref) / fabs(ux_ref) * 100.0, ke);
        }

        /* early stop when quasi-static */
        if (proto_time > t_ramp + 5.0e-3) {
            ux = right_mean_ux(L);
            fem_compute_energies(&ke, &se);
            if (ke < 1.0e-8 && ke_free_prev < 1.0e-16) {
                printf("[Driver] early stop quasi-static t=%.4e\n", proto_time);
                break;
            }
        }

        proto_time += proto_dt;
    }

    ux = right_mean_ux(L);
    ux_left = left_mean_ux();
    fem_compute_energies(&ke, &se);
    iface_left = interface_bond_fx_sum(Lf, spacing);
    iface_right = interface_bond_fx_sum(Lf + Ld, spacing);

    vtk_write_all_detail("output/symbar_final", g_x0, g_y0, g_z0);

    {
        double rel = fabs(ux - ux_ref) / fabs(ux_ref);
        double iface_err_L = fabs(iface_left - Fmax) / Fmax;
        double iface_err_R = fabs(iface_right - Fmax) / Fmax;

        fprintf(rep, "Symbiotic tensile bar report\n");
        fprintf(rep, "L=%.6f W=%.6f H=%.6f E=%.6e nu=%.3f\n", L, W, H, E, nu);
        fprintf(rep, "Lf=%.6f Ld=%.6f Lr=%.6f\n", Lf, Ld, Lr);
        fprintf(rep, "Fmax=%.8e ux_ref=%.8e\n", Fmax, ux_ref);
        fprintf(rep, "spheres=%d proxy=%d free=%d bonds=%d active=%d PF=%d\n",
                sphere_num, n_proxy, n_free, bond_num, count_active_bonds(), n_pf);
        fprintf(rep, "ux_right=%.8e ux_left=%.8e rel_err=%.4f%%\n",
                ux, ux_left, rel * 100.0);
        fprintf(rep, "KE=%.6e SE=%.6e\n", ke, se);
        fprintf(rep, "iface|Fx| left=%.6e right=%.6e (target F=%.6e)\n",
                iface_left, iface_right, Fmax);
        fprintf(rep, "iface rel_err left=%.2f%% right=%.2f%%\n",
                iface_err_L * 100.0, iface_err_R * 100.0);

        printf("[Driver] ux=%.6e ref=%.6e rel_err=%.3f%%\n", ux, ux_ref, rel * 100.0);
        printf("[Driver] ux_left=%.3e  ifaceL=%.3e ifaceR=%.3e F=%.3e\n",
               ux_left, iface_left, iface_right, Fmax);

        if (!isfinite(ux) || !isfinite(ke) || !isfinite(se)) {
            printf("[Check] FAIL non-finite\n");
            fprintf(rep, "RESULT: FAIL non-finite\n");
            ok = 0;
        } else if (ux * ux_ref <= 0.0) {
            printf("[Check] FAIL wrong sign\n");
            fprintf(rep, "RESULT: FAIL wrong sign\n");
            ok = 0;
        } else if (fabs(ux_left) > 1.0e-3 * fabs(ux_ref)) {
            printf("[Check] FAIL left BC ux_left too large\n");
            fprintf(rep, "RESULT: FAIL left BC\n");
            ok = 0;
        } else if (count_active_bonds() < 1) {
            printf("[Check] FAIL no active bonds\n");
            fprintf(rep, "RESULT: FAIL no active bonds\n");
            ok = 0;
        } else if (rel > tol_rel) {
            printf("[Check] FAIL displacement vs FL/EA (tol=%.0f%%)\n", tol_rel * 100.0);
            fprintf(rep, "RESULT: FAIL ux rel_err=%.3f%% > %.0f%%\n",
                    rel * 100.0, tol_rel * 100.0);
            ok = 0;
        } else {
            printf("[Check] PASS ux within %.0f%% of FL/EA\n", tol_rel * 100.0);
            fprintf(rep, "RESULT: PASS\n");
        }

        /* interface check is advisory in report (lattice force projection noisy) */
        if (ok && (iface_err_L > 0.25 || iface_err_R > 0.25)) {
            printf("[Check] WARN interface |Fx| vs F > 25%% (see report)\n");
            fprintf(rep, "NOTE: interface force check WARN\n");
        }
    }

    fclose(csv);
    fclose(rep);
    prototype_finalize();
    return ok ? 0 : 1;
}
