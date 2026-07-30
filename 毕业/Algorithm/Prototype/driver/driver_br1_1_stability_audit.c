/*
 * BR1.1 -- Numerical Stability Audit (diagnostic only, no PASS/FAIL)
 *
 * Question answered: BR1's dynamic solve diverges around t~1-2ms (KE_fem/
 * SE_fem balloon to ~1e5 for a 1e-5-scale prescribed displacement, contact
 * counts collapse, R_bot -> 0). WHY? Candidate causes (see docs/
 * RegressionNotes.md RN-011 discussion):
 *   (1) Wall Contact injecting spurious energy (chatter: contact opens/
 *       closes every step, or the penalty force does net positive work
 *       beyond the legitimate external work of the wall's own motion).
 *   (2) A few low-quality Gmsh tets with a much smaller true dt_critical
 *       than the nominal element size suggests.
 *   (3) Damping (fem_damp/dem_damp) under-tuned for the new DT=1e-8.
 *
 * This driver does NOT fix anything -- it only instruments the SAME setup
 * as driver_br1_static_elastic.c with extra per-step diagnostics, logged
 * densely (every 100 steps) up to a fixed step budget that comfortably
 * covers the onset of divergence seen previously (~step 300000-400000):
 *   - W_ext         : cumulative external work done BY the top wall's own
 *                     prescribed motion (R_top * d(offset)) -- if this
 *                     stays small/bounded while KE/SE balloon, energy is
 *                     being created somewhere else (rules in favor of (1)
 *                     or (2), rules against "just needs more damping").
 *   - max_pen_top/bot (fem & dem) : if these grow large/oscillate every
 *                     step, that is direct evidence of contact chatter (1).
 *   - max |v| over all FEM nodes and DEM Free spheres : a clean way to see
 *     WHERE (in time) the blow-up starts, independent of energy sums.
 *
 * Result/BR1_1/{curve,log}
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
#include "mesh_import.h"
#include "contact_wall.h"

#define RD          0.050
#define SPACING     0.005
#define BAND_HALF   0.0125
#define SPH_BUFFER  (2.0 * SPACING)
#define SPH_X_HALF  (BAND_HALF + SPH_BUFFER)
#define THETA_C_DEG 25.0

#define DT           1.0e-8
#define MAX_STEPS    350000   /* previous run showed the R_bot spike near step 320000-350000 */
#define T_RAMP       4.0e-3
#define LOG_EVERY    100
#define PRINT_EVERY  10000

static const int FEM_PHYSICAL_IDS[2] = {1, 3};

static double *g_x0, *g_y0, *g_z0;
static int *g_tet_phys;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\BR1_1 mkdir Result\\BR1_1");
    system("if not exist Result\\BR1_1\\curve mkdir Result\\BR1_1\\curve");
    system("if not exist Result\\BR1_1\\log mkdir Result\\BR1_1\\log");
#else
    system("mkdir -p Result/BR1_1/curve Result/BR1_1/log");
#endif
}

static void clear_node_force(void)
{
    int i;
    for (i = 0; i < node_num; ++i) node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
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
    parent[rb] = ra;
    size[ra] += size[rb];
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
            parent[idx] = idx;
            csize[idx] = 1;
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
            sphere_motion_mode[count] = MOTION_UNSET;
            sphere_region[count] = REGION_UNSET;
            sphere_hostTet[count] = HOST_INVALID;
            sphere_N1[count] = sphere_N2[count] = 0.0;
            sphere_N3[count] = sphere_N4[count] = 0.0;
            count++;
        }
    }
    sphere_num = count;
    printf("[BR1.1] gen_strip_spheres: n=%d\n", sphere_num);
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

static double max_abs_velocity(void)
{
    int i;
    double m = 0.0;
    for (i = 0; i < node_num; ++i) {
        double v = sqrt(node_vx[i]*node_vx[i] + node_vy[i]*node_vy[i] + node_vz[i]*node_vz[i]);
        if (v > m) m = v;
    }
    for (i = 0; i < sphere_num; ++i) {
        double v;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        v = sqrt(sphere_vx[i]*sphere_vx[i] + sphere_vy[i]*sphere_vy[i] + sphere_vz[i]*sphere_vz[i]);
        if (v > m) m = v;
    }
    return m;
}

static int any_nan(void)
{
    int i;
    for (i = 0; i < node_num; ++i)
        if (!isfinite(node_x[i]) || !isfinite(node_vx[i]) || !isfinite(node_fx[i])) return 1;
    for (i = 0; i < sphere_num; ++i)
        if (!isfinite(sphere_x[i]) || !isfinite(sphere_vx[i]) || !isfinite(sphere_fx[i])) return 1;
    return 0;
}

static double disc_profile(double x, double z, void *ctx)
{
    double sign = *(double *)ctx;
    double val = RD * RD - x * x;
    (void)z;
    if (val < 0.0) val = 0.0;
    return sign * sqrt(val);
}

int main(void)
{
    const double R = 0.5 * SPACING;
    const double rho = 2000.0;
    const double mass = rho * SPACING * SPACING * SPACING;
    const double E = 60.0e9;
    const double nu = 0.20;
    const double fem_damp = 200.0;
    const double dem_damp = 150.0;
    const double kn_bond = E * SPACING;
    const double kn_wall = E * SPACING;
    const double sign_pos = 1.0, sign_neg = -1.0;
    const double x_half = RD * sin(THETA_C_DEG * 3.14159265358979323846 / 180.0);

    int n_proxy = 0, n_free = 0;
    int i, step;
    double ke_fem, se_fem, ke_dem, pe;
    double R_top, R_bot;
    double w_ext = 0.0, top_offset_prev = 0.0;
    WallContact top, bottom;
    FILE *csv, *rep;

    printf("[BR1.1] Numerical Stability Audit\n");
    ensure_dirs();

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0) return 1;
    g_tet_phys = (int *)malloc(sizeof(int) * 32768);
    if (mesh_import_gmsh("gmsh/brazilian/disk_br1.msh", FEM_PHYSICAL_IDS, 2, g_tet_phys) != 0) {
        printf("[BR1.1] mesh_import_gmsh FAILED\n");
        return 1;
    }
    g_x0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    for (i = 0; i < node_num; ++i) { g_x0[i] = node_x[i]; g_y0[i] = node_y[i]; g_z0[i] = node_z[i]; }

    proto_sphere_radius = R;
    proto_pack_spacing = SPACING;
    proto_bond_rcut = SPACING * 1.42;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * R;
    proto_sphere_mass = mass;

    if (gen_strip_spheres(RD, R, SPACING, mass) != 0) return 1;
    if (sphere_find_host_tet() != 0) return 1;
    sphere_classify();
    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) return 1;
    set_bond_kn_all(kn_bond);

    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] == MOTION_PROXY) n_proxy++;
        else if (sphere_motion_mode[i] == MOTION_FREE) n_free++;
    }
    printf("[BR1.1] nodes=%d tets=%d spheres=%d proxy=%d free=%d bonds=%d\n",
           node_num, tet_num, sphere_num, n_proxy, n_free, bond_num);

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

    fem_set_material(E, nu, rho);
    fem_set_damping(fem_damp);
    if (fem_setup_from_current_mesh() != 0) return 1;

    proto_dt = DT;
    proto_time = 0.0;

    csv = fopen("Result/BR1_1/curve/audit.csv", "w");
    if (!csv) return 1;
    fprintf(csv, "step,time,ke_fem,se_fem,ke_dem,pe_bond,ke_tot,w_ext,R_top,R_bot,"
                 "contacts_top_fem,contacts_top_dem,contacts_bot_fem,contacts_bot_dem,"
                 "max_pen_top_fem,max_pen_top_dem,max_pen_bot_fem,max_pen_bot_dem,max_v\n");

    for (step = 0; step <= MAX_STEPS; ++step) {
        wall_contact_advance(&top, proto_time);
        wall_contact_advance(&bottom, proto_time);

        wall_contact_apply_to_fem(&top);
        wall_contact_apply_to_fem(&bottom);

        fem_step();

        clear_node_force();
        force_mapping_proxy_to_tet();

        sphere_clear_force();
        proxy_update();
        bond_compute_force();
        damp_free_spheres(dem_damp);

        wall_contact_apply_to_dem(&top);
        wall_contact_apply_to_dem(&bottom);

        dem_step();

        R_top = top.reaction_fem + top.reaction_dem;
        R_bot = bottom.reaction_fem + bottom.reaction_dem;

        /* External work = force * wall's own displacement increment
         * (bottom wall never moves, contributes 0 by construction). */
        w_ext += R_top * (top.cur_offset - top_offset_prev);
        top_offset_prev = top.cur_offset;

        if (any_nan()) {
            printf("[BR1.1] NaN/Inf at step=%d t=%.4e -- stopping audit early\n", step, proto_time);
            break;
        }

        if (step % LOG_EVERY == 0) {
            fem_compute_energies(&ke_fem, &se_fem);
            ke_dem = dem_ke();
            pe = bond_pe();
            fprintf(csv, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%d,%d,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                    step, proto_time, ke_fem, se_fem, ke_dem, pe, ke_fem + ke_dem, w_ext, R_top, R_bot,
                    top.contacts_fem, top.contacts_dem, bottom.contacts_fem, bottom.contacts_dem,
                    top.max_pen_fem, top.max_pen_dem, bottom.max_pen_fem, bottom.max_pen_dem,
                    max_abs_velocity());
        }
        if (step % PRINT_EVERY == 0) {
            printf("[BR1.1] step=%d t=%.3e R_top=%.3e R_bot=%.3e w_ext=%.3e ctB_fem=%d ctB_dem=%d maxv=%.3e\n",
                   step, proto_time, R_top, R_bot, w_ext, bottom.contacts_fem, bottom.contacts_dem,
                   max_abs_velocity());
            fflush(stdout);
        }
        proto_time += proto_dt;
    }
    fclose(csv);

    rep = fopen("Result/BR1_1/log/report.txt", "w");
    if (rep) {
        fprintf(rep, "BR1.1 - Numerical Stability Audit (diagnostic only)\n\n");
        fprintf(rep, "See Result/BR1_1/curve/audit.csv for the full per-100-step trace.\n");
        fprintf(rep, "Key columns to plot: ke_tot vs w_ext (if ke_tot grows far beyond w_ext,\n");
        fprintf(rep, "energy is being created somewhere other than the prescribed loading --\n");
        fprintf(rep, "points to contact chatter or a mesh/dt issue, not 'just needs damping').\n");
        fprintf(rep, "Also check max_pen_* for chatter (oscillating on/off every ~1 step) and\n");
        fprintf(rep, "max_v for exactly when the blow-up in velocity starts.\n");
        fclose(rep);
    }

    printf("[BR1.1] done -- Result/BR1_1/curve/audit.csv\n");
    free(g_tet_phys); free(g_x0); free(g_y0); free(g_z0);
    prototype_finalize();
    return 0;
}
