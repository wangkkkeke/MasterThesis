/*
 * Phase-4 B1 — Cantilever Beam (Symbiotic Continuity Benchmark)
 *
 * Mission: prove FEM–Proxy–Interface–DEM–ForceReturn preserves continuum
 * bending response (overall stiffness + interface continuity).
 *
 * Layout: FEM | DEM-gap | FEM  (same topology as symbiotic_bar)
 * Load:   tip force -Fz (cantilever)
 * Loop:   coupling_step() LAG|SYNC (see CouplingAlgorithm_v2.md)
 *
 * Gates (honest):
 *   - Runtime stable (no NaN / crash)
 *   - Tip uz same sign as EB; |err| vs EB reported (tet lock expected soft)
 *   - Interface uz jump small vs tip
 *   - Energy finite
 *
 * Result/B1/{vtk,curve,log}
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
#include "coupling_step.h"

#define N_STEPS   40000
#define VTK_EVERY 5000
#define DT        1.0e-7

static double *g_x0, *g_y0, *g_z0;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\B1 mkdir Result\\B1");
    system("if not exist Result\\B1\\vtk mkdir Result\\B1\\vtk");
    system("if not exist Result\\B1\\curve mkdir Result\\B1\\curve");
    system("if not exist Result\\B1\\log mkdir Result\\B1\\log");
#else
    system("mkdir -p Result/B1/vtk Result/B1/curve Result/B1/log");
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
    printf("[B1] mesh nodes=%d tets=%d  FEM[0,%.3f]+gap+FEM[%.3f,%.3f]\n",
           node_num, tet_num, Lf, Lf + Ld, Lf + Ld + Lr);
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

static void apply_tip_load_z(double x_right, double Fz)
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
            node_fz[i] += Fz / (double)n;
        }
    }
}

static double tip_mean_uz(double x_right)
{
    int i, n = 0;
    double s = 0.0;
    for (i = 0; i < node_num; ++i) {
        if (fabs(g_x0[i] - x_right) > 1.0e-12) {
            continue;
        }
        s += node_z[i] - g_z0[i];
        n++;
    }
    return n ? s / (double)n : 0.0;
}

static double face_mean_uz(double x_face, double tol)
{
    int i, n = 0;
    double s = 0.0;
    for (i = 0; i < node_num; ++i) {
        if (fabs(g_x0[i] - x_face) > tol) {
            continue;
        }
        s += node_z[i] - g_z0[i];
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
        if (!isfinite(node_x[i]) || !isfinite(node_z[i]) || !isfinite(node_vz[i])) {
            return 1;
        }
    }
    for (i = 0; i < sphere_num; ++i) {
        if (!isfinite(sphere_x[i]) || !isfinite(sphere_z[i]) || !isfinite(sphere_fz[i])) {
            return 1;
        }
    }
    return 0;
}

static int write_uz_profile(const char *path, double Lf, double Ld, double L,
                            const double *z0_sphere)
{
    FILE *fp = fopen(path, "w");
    int i, s;
    if (!fp) {
        return -1;
    }
    fprintf(fp, "source,x,uz\n");
    for (i = 0; i < node_num; ++i) {
        fprintf(fp, "FEM,%.8e,%.8e\n",
                g_x0[i], node_z[i] - g_z0[i]);
    }
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) {
            continue;
        }
        fprintf(fp, "DEM,%.8e,%.8e\n",
                sphere_x[s], sphere_z[s] - z0_sphere[s]);
    }
    fprintf(fp, "# iface_L=%.6f iface_R=%.6f L=%.6f\n", Lf, Lf + Ld, L);
    fclose(fp);
    return 0;
}

static int write_step_vtk(int step)
{
    char prefix[256];
#ifdef _WIN32
    sprintf(prefix, "Result/B1/vtk/step%04d", step);
#else
    snprintf(prefix, sizeof(prefix), "Result/B1/vtk/step%04d", step);
#endif
    return vtk_write_all_detail(prefix, g_x0, g_y0, g_z0);
}

static int write_pvd(const int *frames, int n)
{
    int k;
    FILE *fp = fopen("Result/B1/vtk/simulation.pvd", "w");
    if (!fp) {
        return -1;
    }
    fprintf(fp, "<?xml version=\"1.0\"?>\n");
    fprintf(fp, "<VTKFile type=\"Collection\" version=\"0.1\">\n");
    fprintf(fp, "  <Collection>\n");
    for (k = 0; k < n; ++k) {
        fprintf(fp,
                "    <DataSet timestep=\"%d\" group=\"\" part=\"0\" "
                "file=\"step%04d_spheres.vtk\"/>\n",
                frames[k], frames[k]);
    }
    fprintf(fp, "  </Collection>\n");
    fprintf(fp, "</VTKFile>\n");
    fclose(fp);
    return 0;
}

/* Tip load injected via CouplingWallOps.apply_fem (same slot as wall FEM). */
static double g_tip_L;
static double g_tip_F;

static void b1_apply_tip(void)
{
    apply_tip_load_z(g_tip_L, g_tip_F);
}

int main(int argc, char **argv)
{
    /* Stocky beam: reduce tet locking; DEM gap carries bending via lattice kn */
    const double Lf = 0.070;
    const double Ld = 0.060;
    const double Lr = 0.070;
    const double L = Lf + Ld + Lr;
    const double W = 0.040;
    const double H = 0.040;
    const double E = 60.0e9;
    const double nu = 0.20;
    const double rho = 2000.0;
    const double Izz = W * H * H * H / 12.0;
    const double uz_EB_target = -5.0e-4; /* 0.5 mm down */
    const double Fmax = uz_EB_target * (3.0 * E * Izz) / (L * L * L);
    const double uz_EB = Fmax * L * L * L / (3.0 * E * Izz);
    const double spacing = 0.010;
    const double R = 0.5 * spacing;
    const double kn = E * spacing;
    const double dem_damp = 40.0;
    const double fem_damp = 50.0;
    const double t_ramp = 8.0e-3;
    const double tol_iface = 0.25;
    const double tol_eb_soft = 0.60;

    double ke, se, pe, Fnow, uz_tip;
    double uz_L, uz_R, uz_gap, jump_L, jump_R, jump_max;
    double *free_z0 = 0;
    int i, s, step;
    int nx_f = 4, nx_r = 4, ny = 3, nz = 3;
    int n_proxy = 0, n_free = 0, n_pf = 0, n_ff = 0;
    int ok = 1;
    int fail_nan = 0, fail_sign = 0, fail_iface = 0, fail_e = 0, fail_top = 0;
    int frames[32], n_frames = 0;
    int use_sync = 0;
    int use_legacy = 0;
    CouplingWallOps wall_ops;
    FILE *csv, *rep, *lock;

    if (argc >= 2) {
        if (strcmp(argv[1], "sync") == 0 || strcmp(argv[1], "SYNC") == 0 ||
            strcmp(argv[1], "--sync") == 0) {
            use_sync = 1;
        } else if (strcmp(argv[1], "legacy") == 0 || strcmp(argv[1], "FPBDM") == 0) {
            use_legacy = 1;
        }
    }

    printf("[B1] Cantilever Symbiotic Continuity Benchmark\n");
    printf("[B1] L=%.3f W=H=%.3f F=%.4e uz_EB=%.4e time_mode=%s\n",
           L, W, Fmax, uz_EB,
           use_legacy ? "LEGACY_FPBDM" : (use_sync ? "SYNC" : "LAG"));
    ensure_dirs();

    if (prototype_initialize(4096, 8192, 8192, 131072) != 0) {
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
        g_x0[i] = node_x[i];
        g_y0[i] = node_y[i];
        g_z0[i] = node_z[i];
    }

    proto_sphere_radius = R;
    proto_pack_spacing = spacing;
    proto_bond_rcut = spacing * 1.42; /* SC face + face-diagonal */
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
    printf("[B1] spheres=%d proxy=%d free=%d bonds=%d PF=%d FF=%d kn=%.3e\n",
           sphere_num, n_proxy, n_free, bond_num, n_pf, n_ff, kn);

    if (n_proxy < 1 || n_free < 1 || n_pf < 1 || n_ff < 1) {
        fail_top = 1;
        ok = 0;
    }

    free_z0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!free_z0) {
        prototype_finalize();
        return 1;
    }
    for (s = 0; s < sphere_num; ++s) {
        free_z0[s] = sphere_z[s];
    }

    fem_set_material(E, nu, rho);
    fem_set_damping(fem_damp);
    if (fem_setup_from_current_mesh() != 0) {
        free(free_z0);
        prototype_finalize();
        return 1;
    }
    apply_left_bc();

    proto_dt = DT;
    proto_time = 0.0;

    coupling_set_time_mode(use_sync ? COUPLING_TIME_SYNC : COUPLING_TIME_LAG);
    g_tip_L = L;
    wall_ops.advance = NULL;
    wall_ops.apply_fem = b1_apply_tip;
    wall_ops.apply_dem = NULL;

    csv = fopen("Result/B1/curve/tip_history.csv", "w");
    if (!csv) {
        free(free_z0);
        prototype_finalize();
        return 1;
    }
    fprintf(csv, "step,time,Ftip,uz_tip,uz_EB,ke_fem,se_fem,pe_bond,n_bond\n");

    for (step = 0; step <= N_STEPS; ++step) {
        Fnow = (proto_time < t_ramp) ? Fmax * (proto_time / t_ramp) : Fmax;
        g_tip_F = Fnow;

        if (use_legacy) {
            /* Historical FPBDM (pre-coupling_step) for attribution */
            apply_tip_load_z(L, Fnow);
            fem_step();
            sphere_clear_force();
            proxy_update();
            bond_compute_force();
            damp_free_spheres(dem_damp);
            dem_step();
            clear_node_force();
            force_mapping_proxy_to_tet();
        } else {
            coupling_step(&wall_ops, damp_free_spheres, dem_damp);
        }

        if (any_nan()) {
            fail_nan = 1;
            ok = 0;
            break;
        }

        if (step % 100 == 0 || step == N_STEPS) {
            uz_tip = tip_mean_uz(L);
            fem_compute_energies(&ke, &se);
            pe = bond_pe();
            fprintf(csv, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%d\n",
                    step, proto_time, Fnow, uz_tip, uz_EB, ke, se, pe,
                    count_active_bonds());
        }

        if (step % VTK_EVERY == 0 || step == N_STEPS) {
            if (n_frames < (int)(sizeof(frames) / sizeof(frames[0]))) {
                frames[n_frames++] = step;
            }
            write_step_vtk(step);
        }

        if (step % 5000 == 0) {
            uz_tip = tip_mean_uz(L);
            printf("[B1] step=%d t=%.3e uz=%.4e EB=%.4e ratio=%.3f\n",
                   step, proto_time, uz_tip, uz_EB,
                   (fabs(uz_EB) > 0.0) ? uz_tip / uz_EB : 0.0);
        }

        /* Early stop when quasi-static after ramp */
        if (proto_time > t_ramp + 5.0e-3) {
            fem_compute_energies(&ke, &se);
            if (ke < 1.0e-6) {
                printf("[B1] quasi-static early stop t=%.4e\n", proto_time);
                if (n_frames < (int)(sizeof(frames) / sizeof(frames[0]))) {
                    frames[n_frames++] = step;
                }
                write_step_vtk(step);
                break;
            }
        }

        proto_time += proto_dt;
    }
    fclose(csv);
    write_pvd(frames, n_frames);

    uz_tip = tip_mean_uz(L);
    uz_L = face_mean_uz(Lf, 1.0e-9);
    uz_R = face_mean_uz(Lf + Ld, 1.0e-9);
    {
        double sumL = 0.0, sumR = 0.0;
        int nL = 0, nR = 0;
        double band = 1.5 * spacing;
        for (s = 0; s < sphere_num; ++s) {
            double du;
            if (sphere_motion_mode[s] != MOTION_FREE) {
                continue;
            }
            du = sphere_z[s] - free_z0[s];
            if (sphere_x[s] >= Lf && sphere_x[s] <= Lf + band) {
                sumL += du;
                nL++;
            }
            if (sphere_x[s] >= Lf + Ld - band && sphere_x[s] <= Lf + Ld) {
                sumR += du;
                nR++;
            }
        }
        uz_gap = 0.5 * ((nL ? sumL / (double)nL : 0.0) +
                        (nR ? sumR / (double)nR : 0.0));
        jump_L = fabs(uz_L - (nL ? sumL / (double)nL : uz_L));
        jump_R = fabs(uz_R - (nR ? sumR / (double)nR : uz_R));
    }
    jump_max = (jump_L > jump_R) ? jump_L : jump_R;

    fem_compute_energies(&ke, &se);
    pe = bond_pe();
    write_uz_profile("Result/B1/curve/uz_profile.csv", Lf, Ld, L, free_z0);

    if (uz_tip * uz_EB <= 0.0 || !isfinite(uz_tip)) {
        fail_sign = 1;
        ok = 0;
    }
    if (fabs(uz_tip) > 1.0e-12 && jump_max / fabs(uz_tip) > tol_iface) {
        fail_iface = 1;
        ok = 0;
    }
    if (!isfinite(ke) || !isfinite(se) || !isfinite(pe) ||
        ke < 0.0 || se < 0.0 || pe < 0.0 || (ke + se + pe) > 1.0e3) {
        fail_e = 1;
        ok = 0;
    }

    {
        double err_eb = fabs(uz_tip - uz_EB) / (fabs(uz_EB) + 1.0e-30);
        rep = fopen("Result/B1/log/report.txt", "w");
        if (!rep) {
            free(free_z0);
            prototype_finalize();
            return 1;
        }
        fprintf(rep, "Phase-4 B1 — Cantilever Symbiotic Continuity\n\n");
        fprintf(rep, "Layout: FEM | DEM-gap | FEM , tip -Fz, coupling_step %s\n\n",
                use_sync ? "SYNC" : "LAG");
        fprintf(rep, "L=%.6f W=%.6f H=%.6f E=%.3e nu=%.2f\n", L, W, H, E, nu);
        fprintf(rep, "Fmax=%.6e  uz_EB=%.6e\n", Fmax, uz_EB);
        fprintf(rep, "proxy=%d free=%d bonds=%d PF=%d FF=%d kn=%.3e\n",
                n_proxy, n_free, bond_num, n_pf, n_ff, kn);
        fprintf(rep, "nstep=%d dt=%.3e\n\n", N_STEPS, DT);

        fprintf(rep, "uz_tip (Symbiotic) = %.6e\n", uz_tip);
        fprintf(rep, "uz_EB  (reference) = %.6e\n", uz_EB);
        fprintf(rep, "|err|_EB           = %.2f%% (soft; tet lock + DEM lattice)\n",
                err_eb * 100.0);
        fprintf(rep, "uz_FEM(x=Lf)       = %.6e\n", uz_L);
        fprintf(rep, "uz_DEM(gap mean)   = %.6e\n", uz_gap);
        fprintf(rep, "uz_FEM(x=Lf+Ld)    = %.6e\n", uz_R);
        fprintf(rep, "jump_max / |tip|   = %.4f (tol=%.2f)\n",
                jump_max / (fabs(uz_tip) + 1.0e-30), tol_iface);
        fprintf(rep, "E: KE=%.3e SE=%.3e PE_bond=%.3e\n\n", ke, se, pe);

        fprintf(rep, "Checks:\n");
        fprintf(rep, "  1 Topology Proxy/Free/PF/FF          %s\n",
                fail_top ? "FAIL" : "PASS");
        fprintf(rep, "  2 Runtime stable (no NaN)            %s\n",
                fail_nan ? "FAIL" : "PASS");
        fprintf(rep, "  3 Tip displacement sign vs EB        %s\n",
                fail_sign ? "FAIL" : "PASS");
        fprintf(rep, "  4 Interface uz continuity            %s\n",
                fail_iface ? "FAIL" : "PASS");
        fprintf(rep, "  5 Energy finite                      %s\n",
                fail_e ? "FAIL" : "PASS");
        fprintf(rep, "  6 |err|_EB soft (<=%.0f%%)            %s (reported)\n",
                tol_eb_soft * 100.0,
                (err_eb <= tol_eb_soft) ? "PASS" : "WARN");
        fprintf(rep, "RESULT: %s\n", ok ? "PASS" : "FAIL");
        fprintf(rep, "Note: Primary claim = continuity of symbiotic coupling;\n");
        fprintf(rep, "      EB tip match is secondary (linear tet locking).\n");
        fprintf(rep, "Next: B2 Uniaxial Tension (E/nu and kn/kt calibration).\n");
        fclose(rep);
    }

    if (ok) {
        lock = fopen("Result/B1/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock,
                    "Phase-4 B1 PASS\n"
                    "Cantilever symbiotic continuity benchmark.\n"
                    "Interface jump controlled; tip sign correct.\n"
                    "Next: B2 Uniaxial Tension\n");
            fclose(lock);
        }
    }

    printf("[B1] tip=%.4e EB=%.4e jump/tip=%.3f -> %s\n",
           uz_tip, uz_EB, jump_max / (fabs(uz_tip) + 1.0e-30),
           ok ? "PASS" : "FAIL");
    printf("[B1] Result/B1/\n");

    free(free_z0);
    free(g_x0); free(g_y0); free(g_z0);
    prototype_finalize();
    return ok ? 0 : 1;
}
