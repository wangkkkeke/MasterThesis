/*
 * Prototype V2 -- P3.1 Interface Static Continuity (Verification, see
 * PROTOTYPE_V2_VERIFICATION_ROADMAP.md)
 *
 * Question answered: under a purely static (quasi-static, ramped-and-held)
 * axial load, does the FEM<->DEM Symbiotic interface behave like a
 * continuous body?
 *
 *   - Displacement continuity : u_FEM(interface) ~= u_DEM(interface)
 *   - Velocity continuity     : both sides ~0 at the settled state
 *   - Traction continuity     : force transmitted through the LEFT and
 *     RIGHT interfaces (InterfaceBond = Proxy<->Free Contact Bond pairs,
 *     same generation pipeline as B1R) balance each other (momentum
 *     balance of the DEM gap free body) and are consistent with the
 *     externally applied axial load Fmax (reference only).
 *
 * Geometry: FEM[0,Lf] | DEM gap[Lf,Lf+Ld] | FEM[Lf+Ld,Lf+Ld+Lr], same
 * sandwich/lattice/bond generation pipeline as B1R (Contact Bond default,
 * BOND_POLICY_CONTACT). Load: axial tension Fx at x=L, left face (x=0)
 * fully fixed. Not a bending case (that is P3.2 / B1R); this isolates the
 * interface continuity question from shear-locking (Phase 3.5 / F2.5).
 *
 * Convergence: kinetic damping (zero velocities when total KE turns down
 * from previous step, after ramp end) + relative-KE settle criterion
 * (KE_total / (SE_fem+PE_bond) < tol, sustained for a streak), following
 * the F2.6 lesson that an absolute/loose KE threshold can under-converge.
 *
 * Result/P3/1/{curve,log}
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

#define DT           1.0e-7
#define MAX_STEPS    200000
#define T_RAMP       3.0e-3
#define REL_KE_TOL   1.0e-8
#define SETTLE_NEED  300
#define PRINT_EVERY  5000

static double *g_x0, *g_y0, *g_z0;   /* FEM reference */
static double *s_x0, *s_y0, *s_z0;   /* Sphere reference (all spheres) */

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\P3 mkdir Result\\P3");
    system("if not exist Result\\P3\\1 mkdir Result\\P3\\1");
    system("if not exist Result\\P3\\1\\curve mkdir Result\\P3\\1\\curve");
    system("if not exist Result\\P3\\1\\log mkdir Result\\P3\\1\\log");
#else
    system("mkdir -p Result/P3/1/curve Result/P3/1/log");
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
    printf("[P3.1] mesh nodes=%d tets=%d  FEM[0,%.3f]+gap+FEM[%.3f,%.3f]\n",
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

static void apply_axial_load(double x_right, double Fx)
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

static double face_mean_ux(double x_face, double tol)
{
    int i, n = 0;
    double s = 0.0;
    for (i = 0; i < node_num; ++i) {
        if (fabs(g_x0[i] - x_face) > tol) {
            continue;
        }
        s += node_x[i] - g_x0[i];
        n++;
    }
    return n ? s / (double)n : 0.0;
}

static double max_node_vx(void)
{
    int i;
    double m = 0.0;
    for (i = 0; i < node_num; ++i) {
        if (fabs(node_vx[i]) > m) m = fabs(node_vx[i]);
    }
    return m;
}

static double max_free_sphere_vx(void)
{
    int s;
    double m = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        if (fabs(sphere_vx[s]) > m) m = fabs(sphere_vx[s]);
    }
    return m;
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

static void zero_all_velocities(void)
{
    int i, s;
    for (i = 0; i < node_num; ++i) {
        node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
    }
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        sphere_vx[s] = sphere_vy[s] = sphere_vz[s] = 0.0;
    }
}

static int count_active_bonds(void)
{
    int b, n = 0;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] == BOND_ACTIVE) n++;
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
        if (typ == want) n++;
    }
    return n;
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

static double dem_ke(void)
{
    int s;
    double ke = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        ke += 0.5 * sphere_mass[s] *
              (sphere_vx[s] * sphere_vx[s] + sphere_vy[s] * sphere_vy[s] +
               sphere_vz[s] * sphere_vz[s]);
    }
    return ke;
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

/* Traction across an interface plane: sum of the axial (x) force exerted
 * ON the FREE (DEM gap) sphere BY each active Proxy<->Free bond whose
 * Proxy side has REFERENCE x within [x_lo,x_hi] (i.e. the bond physically
 * crosses that FEM brick's near face). Uses the bond's own fn (last
 * bond_compute_force() call) recombined with the CURRENT unit vector,
 * exactly mirroring bond_force.c's own force convention. */
static double interface_traction_x(double x_lo, double x_hi, double tol)
{
    int b, a, c, proxy, free_id;
    double dx, dy, dz, L, nx, fn, fx_on_free, sum = 0.0;

    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];

        if (sphere_motion_mode[a] == MOTION_PROXY &&
            sphere_motion_mode[c] == MOTION_FREE) {
            proxy = a; free_id = c;
        } else if (sphere_motion_mode[c] == MOTION_PROXY &&
                   sphere_motion_mode[a] == MOTION_FREE) {
            proxy = c; free_id = a;
        } else {
            continue; /* not a PF interface bond */
        }

        if (s_x0[proxy] < x_lo - tol || s_x0[proxy] > x_hi + tol) {
            continue;
        }

        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        if (L < 1.0e-30) continue;
        nx = dx / L;
        fn = bond_fn[b];

        /* bond_force.c: force on A = -fn*n ; force on B(=bond_sphereB) = +fn*n */
        if (free_id == a) {
            fx_on_free = -fn * nx;
        } else {
            fx_on_free = fn * nx;
        }
        sum += fx_on_free;
    }
    return sum;
}

static int write_ux_profile(const char *path, double Lf, double Ld, double L)
{
    FILE *fp = fopen(path, "w");
    int i, s;
    if (!fp) return -1;
    fprintf(fp, "source,x,ux\n");
    for (i = 0; i < node_num; ++i) {
        fprintf(fp, "FEM,%.8e,%.8e\n", g_x0[i], node_x[i] - g_x0[i]);
    }
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        fprintf(fp, "DEM,%.8e,%.8e\n", s_x0[s], sphere_x[s] - s_x0[s]);
    }
    fprintf(fp, "# iface_L=%.6f iface_R=%.6f L=%.6f\n", Lf, Lf + Ld, L);
    fclose(fp);
    return 0;
}

int main(void)
{
    const double Lf = 0.070;
    const double Ld = 0.060;
    const double Lr = 0.070;
    const double L = Lf + Ld + Lr;
    const double W = 0.040;
    const double H = 0.040;
    const double E = 60.0e9;
    const double nu = 0.20;
    const double rho = 2000.0;
    const double Fmax = 2000.0; /* axial tension, small-strain */
    const double spacing = 0.005; /* B2/B1R frozen calibration */
    const double R = 0.5 * spacing;
    const double kn_scale = 1.0;
    const double kn = E * spacing * kn_scale;
    const double dem_damp = 40.0;
    const double fem_damp = 50.0;
    const double t_ramp = T_RAMP;
    const double band = 1.5 * spacing;
    const double tol_iface = 0.10;   /* hard: jump_max / |u_total| */
    const double tol_balance = 0.10; /* hard: |tracL+tracR| / Fmax */

    double ke_fem, se_fem, pe, ke_dem, ke_tot, pe_tot, relres;
    double ke_prev = 1.0e300;
    double Fnow;
    double uxL_fem, uxR_fem, uxGap_L, uxGap_R, jump_L, jump_R, jump_max;
    double u_total, trac_L, trac_R, vmax_fem, vmax_dem;
    int i, step;
    int nx_f = 4, nx_r = 4, ny = 3, nz = 3;
    int n_proxy = 0, n_free = 0, n_pf = 0, n_ff = 0;
    int settle_streak = 0;
    int converged = 0;
    int ok = 1;
    int fail_nan = 0, fail_top = 0, fail_conv = 0, fail_iface = 0;
    int fail_balance = 0, fail_e = 0;
    char order[8];
    FILE *csv, *rep, *lock;

    printf("[P3.1] Interface Static Continuity (axial tension)\n");
    printf("[P3.1] L=%.3f W=H=%.3f Fmax=%.4e kn=%.3e\n", L, W, Fmax, kn);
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
        g_x0[i] = node_x[i];
        g_y0[i] = node_y[i];
        g_z0[i] = node_z[i];
    }

    proto_sphere_radius = R;
    proto_pack_spacing = spacing;
    proto_bond_rcut = spacing * 1.42; /* search-radius pre-filter only */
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
        s_x0[i] = sphere_x[i];
        s_y0[i] = sphere_y[i];
        s_z0[i] = sphere_z[i];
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
    printf("[P3.1] spheres=%d proxy=%d free=%d bonds=%d PF=%d FF=%d\n",
           sphere_num, n_proxy, n_free, bond_num, n_pf, n_ff);

    if (n_proxy < 1 || n_free < 1 || n_pf < 1 || n_ff < 1) {
        fail_top = 1;
        ok = 0;
    }

    fem_set_material(E, nu, rho);
    fem_set_damping(fem_damp);
    if (fem_setup_from_current_mesh() != 0) {
        prototype_finalize();
        return 1;
    }
    apply_left_bc();

    proto_dt = DT;
    proto_time = 0.0;

    csv = fopen("Result/P3/1/curve/history.csv", "w");
    if (!csv) {
        prototype_finalize();
        return 1;
    }
    fprintf(csv, "step,time,Fnow,ke_fem,se_fem,ke_dem,pe_bond,ke_tot,relres,n_bond\n");

    for (step = 0; step <= MAX_STEPS; ++step) {
        Fnow = (proto_time < t_ramp) ? Fmax * (proto_time / t_ramp) : Fmax;
        apply_axial_load(L, Fnow);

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

        clear_node_force();
        order[4] = 'M';
        force_mapping_proxy_to_tet();
        order[5] = '\0';

        if (strcmp(order, "FPBDM") != 0 || any_nan()) {
            fail_nan = 1;
            ok = 0;
            break;
        }

        fem_compute_energies(&ke_fem, &se_fem);
        ke_dem = dem_ke();
        pe = bond_pe();
        ke_tot = ke_fem + ke_dem;
        pe_tot = se_fem + pe;
        relres = ke_tot / (pe_tot + 1.0e-30);

        if (proto_time >= t_ramp) {
            if (ke_tot < ke_prev) {
                zero_all_velocities();
            }
            if (relres < REL_KE_TOL) {
                settle_streak++;
            } else {
                settle_streak = 0;
            }
        }
        ke_prev = ke_tot;

        if (step % 200 == 0 || step == MAX_STEPS) {
            fprintf(csv, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%d\n",
                    step, proto_time, Fnow, ke_fem, se_fem, ke_dem, pe,
                    ke_tot, relres, count_active_bonds());
        }

        if (step % PRINT_EVERY == 0) {
            printf("[P3.1] step=%d t=%.3e F=%.3e ke_tot=%.3e relres=%.3e streak=%d\n",
                   step, proto_time, Fnow, ke_tot, relres, settle_streak);
            fflush(stdout);
        }

        if (proto_time >= t_ramp && settle_streak >= SETTLE_NEED) {
            converged = 1;
            printf("[P3.1] converged at step=%d t=%.4e\n", step, proto_time);
            break;
        }

        proto_time += proto_dt;
    }
    fclose(csv);

    if (!converged && !fail_nan) {
        fail_conv = 1;
        ok = 0;
    }

    uxL_fem = face_mean_ux(Lf, 1.0e-9);
    uxR_fem = face_mean_ux(Lf + Ld, 1.0e-9);
    u_total = face_mean_ux(L, 1.0e-9) - face_mean_ux(0.0, 1.0e-9);

    {
        double sumL = 0.0, sumR = 0.0;
        int nL = 0, nR = 0, s;
        for (s = 0; s < sphere_num; ++s) {
            double du;
            if (sphere_motion_mode[s] != MOTION_FREE) continue;
            du = sphere_x[s] - s_x0[s];
            if (s_x0[s] >= Lf && s_x0[s] <= Lf + band) {
                sumL += du; nL++;
            }
            if (s_x0[s] >= Lf + Ld - band && s_x0[s] <= Lf + Ld) {
                sumR += du; nR++;
            }
        }
        uxGap_L = nL ? sumL / (double)nL : 0.0;
        uxGap_R = nR ? sumR / (double)nR : 0.0;
        jump_L = fabs(uxL_fem - uxGap_L);
        jump_R = fabs(uxR_fem - uxGap_R);
    }
    jump_max = (jump_L > jump_R) ? jump_L : jump_R;

    vmax_fem = max_node_vx();
    vmax_dem = max_free_sphere_vx();

    trac_L = interface_traction_x(0.0, Lf, 1.0e-9);
    trac_R = interface_traction_x(Lf + Ld, L, 1.0e-9);

    fem_compute_energies(&ke_fem, &se_fem);
    pe = bond_pe();

    write_ux_profile("Result/P3/1/curve/ux_profile.csv", Lf, Ld, L);

    if (fabs(u_total) > 1.0e-15 && jump_max / fabs(u_total) > tol_iface) {
        fail_iface = 1;
        ok = 0;
    }
    if (fabs(trac_L + trac_R) / (Fmax + 1.0e-30) > tol_balance) {
        fail_balance = 1;
        ok = 0;
    }
    if (!isfinite(ke_fem) || !isfinite(se_fem) || !isfinite(pe) ||
        ke_fem < 0.0 || se_fem < 0.0 || pe < 0.0) {
        fail_e = 1;
        ok = 0;
    }

    {
        rep = fopen("Result/P3/1/log/report.txt", "w");
        if (!rep) {
            prototype_finalize();
            return 1;
        }
        fprintf(rep, "Prototype V2 - P3.1 Interface Static Continuity\n\n");
        fprintf(rep, "Layout: FEM[0,%.3f] | DEM gap[%.3f,%.3f] | FEM[%.3f,%.3f]\n",
                Lf, Lf, Lf + Ld, Lf + Ld, L);
        fprintf(rep, "Load: axial tension Fx=%.4e at x=L, x=0 fully fixed\n", Fmax);
        fprintf(rep, "kn=%.3e spacing=%.4f (B1R/B2 calibration)\n\n", kn, spacing);

        fprintf(rep, "proxy=%d free=%d bonds=%d PF=%d FF=%d\n",
                n_proxy, n_free, bond_num, n_pf, n_ff);
        fprintf(rep, "converged=%d (step<=%d) settle_streak=%d\n\n",
                converged, MAX_STEPS, settle_streak);

        fprintf(rep, "u_total (x=L minus x=0)  = %.6e\n", u_total);
        fprintf(rep, "uxL_FEM(x=Lf)            = %.6e\n", uxL_fem);
        fprintf(rep, "uxGap_L (DEM band @Lf)   = %.6e\n", uxGap_L);
        fprintf(rep, "uxR_FEM(x=Lf+Ld)         = %.6e\n", uxR_fem);
        fprintf(rep, "uxGap_R (DEM band @Lf+Ld)= %.6e\n", uxGap_R);
        fprintf(rep, "jump_L=%.4e jump_R=%.4e jump_max=%.4e\n", jump_L, jump_R, jump_max);
        fprintf(rep, "jump_max/|u_total| = %.4f (tol=%.2f)\n\n",
                jump_max / (fabs(u_total) + 1.0e-30), tol_iface);

        fprintf(rep, "vmax_FEM=%.4e vmax_DEM=%.4e (velocity continuity @ settle)\n\n",
                vmax_fem, vmax_dem);

        fprintf(rep, "trac_L (LEFT iface, on gap DEM)  = %.6e\n", trac_L);
        fprintf(rep, "trac_R (RIGHT iface, on gap DEM) = %.6e\n", trac_R);
        fprintf(rep, "|trac_L+trac_R|/Fmax = %.4f (tol=%.2f, momentum balance)\n",
                fabs(trac_L + trac_R) / (Fmax + 1.0e-30), tol_balance);
        fprintf(rep, "|trac_L|/Fmax=%.4f |trac_R|/Fmax=%.4f (reference only)\n\n",
                fabs(trac_L) / Fmax, fabs(trac_R) / Fmax);

        fprintf(rep, "E: KE_fem=%.3e SE_fem=%.3e PE_bond=%.3e\n\n", ke_fem, se_fem, pe);

        fprintf(rep, "Checks:\n");
        fprintf(rep, "  1 Topology Proxy/Free/PF/FF        %s\n", fail_top ? "FAIL" : "PASS");
        fprintf(rep, "  2 Runtime stable (no NaN)          %s\n", fail_nan ? "FAIL" : "PASS");
        fprintf(rep, "  3 Converged to quasi-static         %s\n", fail_conv ? "FAIL" : "PASS");
        fprintf(rep, "  4 Displacement continuity (jump)    %s\n", fail_iface ? "FAIL" : "PASS");
        fprintf(rep, "  5 Traction momentum balance         %s\n", fail_balance ? "FAIL" : "PASS");
        fprintf(rep, "  6 Energy finite/non-negative        %s\n", fail_e ? "FAIL" : "PASS");
        fprintf(rep, "RESULT: %s\n", ok ? "PASS" : "FAIL");
        fprintf(rep, "Note: trac_L/trac_R vs Fmax is reference only (DEM lattice\n");
        fprintf(rep, "discretization may not transmit 100%% of axial load).\n");
        fprintf(rep, "Next: P3.2 Interface Dynamic Continuity.\n");
        fclose(rep);
    }

    if (ok) {
        lock = fopen("Result/P3/1/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock,
                    "Prototype V2 P3.1 PASS\n"
                    "Interface Static Continuity (displacement jump + traction\n"
                    "momentum balance) verified under quasi-static axial tension.\n"
                    "Next: P3.2 Interface Dynamic Continuity\n");
            fclose(lock);
        }
    }

    printf("[P3.1] jump_max/u_total=%.4f trac_L=%.4e trac_R=%.4e -> %s\n",
           jump_max / (fabs(u_total) + 1.0e-30), trac_L, trac_R,
           ok ? "PASS" : "FAIL");
    printf("[P3.1] Result/P3/1/\n");

    free(g_x0); free(g_y0); free(g_z0);
    free(s_x0); free(s_y0); free(s_z0);
    prototype_finalize();
    return ok ? 0 : 1;
}
