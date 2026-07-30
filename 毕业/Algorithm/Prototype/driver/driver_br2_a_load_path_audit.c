/*
 * BR2-A — Load Transfer Audit (OBSERVE ONLY)
 *
 * BR1.3 geometry + coupling_step SYNC. Does NOT modify solver parameters.
 * Frozen CSV: step,wall,fem,dem,proxy,free,interface,reaction_top,reaction_bot,residual
 *
 * See BR2_LoadPathVerification.md
 * Result/BR2_A/{curve,log}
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
#include "dem_boundary_completion.h"
#include "coupling_step.h"

#define RD          0.050
#define SPACING     0.005
#define BAND_HALF   0.0125
#define SPH_BUFFER  (2.0 * SPACING)
#define SPH_X_HALF  (BAND_HALF + SPH_BUFFER)
#define THETA_C_DEG 25.0

#define DT           1.0e-8
#define MAX_STEPS    600000
#define T_RAMP       4.0e-3
#define LOG_EVERY    10000
#define PRINT_EVERY  50000

/* Target / Expected thresholds (BR2_LoadPathVerification.md) */
#define TGT_L12      0.01
#define EXP_L12      0.005
#define TGT_L3       0.01
#define EXP_L3       0.005
#define TGT_L4       0.10
#define EXP_L4       0.05
#define TGT_L1_DRIFT 0.01
#define EXP_L1_DRIFT 0.005

static const int FEM_PHYSICAL_IDS[2] = {1, 3};

static double *g_x0, *g_y0, *g_z0;
static double *s_x0, *s_y0, *s_z0;
static int *g_tet_phys;

static WallContact *g_top;
static WallContact *g_bot;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\BR2_A mkdir Result\\BR2_A");
    system("if not exist Result\\BR2_A\\curve mkdir Result\\BR2_A\\curve");
    system("if not exist Result\\BR2_A\\log mkdir Result\\BR2_A\\log");
#else
    system("mkdir -p Result/BR2_A/curve Result/BR2_A/log");
#endif
}

static void clear_node_force(void)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
    }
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
    if (!included || !parent || !csize) {
        free(included); free(parent); free(csize);
        return -1;
    }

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
            if (ix + 1 < dimx) {
                int idx2 = (ix + 1) * dimy + iy;
                if (included[idx2]) uf_union(parent, csize, idx, idx2);
            }
            if (iy + 1 < dimy) {
                int idx2 = ix * dimy + (iy + 1);
                if (included[idx2]) uf_union(parent, csize, idx, idx2);
            }
        }
    }
    for (idx = 0; idx < total; ++idx) {
        int r;
        if (!included[idx]) continue;
        r = uf_find(parent, idx);
        if (csize[r] > best_size) { best_size = csize[r]; best_root = r; }
    }
    for (ix = 0; ix < dimx; ++ix) {
        for (iy = 0; iy < dimy; ++iy) {
            idx = ix * dimy + iy;
            if (!included[idx] || uf_find(parent, idx) != best_root) continue;
            if (count >= proto_cap_sphere) {
                sphere_num = count;
                free(included); free(parent); free(csize);
                return -1;
            }
            sphere_x[count] = (double)(ix - Nx) * sp;
            sphere_y[count] = (double)(iy - N) * sp;
            sphere_z[count] = 0.0;
            sphere_vx[count] = sphere_vy[count] = sphere_vz[count] = 0.0;
            sphere_fx[count] = sphere_fy[count] = sphere_fz[count] = 0.0;
            sphere_radius[count] = R;
            sphere_mass[count] = mass;
            sphere_motion_mode[count] = MOTION_UNSET;
            sphere_hostTet[count] = HOST_INVALID;
            count++;
        }
    }
    sphere_num = count;
    free(included); free(parent); free(csize);
    return 0;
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
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        sphere_fx[s] -= alpha * sphere_mass[s] * sphere_vx[s];
        sphere_fy[s] -= alpha * sphere_mass[s] * sphere_vy[s];
        sphere_fz[s] -= alpha * sphere_mass[s] * sphere_vz[s];
    }
}

static double disc_profile(double x, double z, void *ctx)
{
    double sign = *(double *)ctx;
    double val = RD * RD - x * x;
    (void)z;
    if (val < 0.0) val = 0.0;
    return sign * sqrt(val);
}

static double sum_sphere_f_mag(int mode)
{
    int s;
    double ssum = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != mode) continue;
        ssum += sqrt(sphere_fx[s] * sphere_fx[s] +
                     sphere_fy[s] * sphere_fy[s] +
                     sphere_fz[s] * sphere_fz[s]);
    }
    return ssum;
}

static double sum_pf_bond_fn(void)
{
    int b, a, c, ma, mb;
    double s = 0.0;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b]; c = bond_sphereB[b];
        ma = sphere_motion_mode[a]; mb = sphere_motion_mode[c];
        if ((ma == MOTION_PROXY && mb == MOTION_FREE) ||
            (ma == MOTION_FREE && mb == MOTION_PROXY)) {
            s += fabs(bond_fn[b]);
        }
    }
    return s;
}

static double sum_mapped_force_mag(void)
{
    int s, t, n1i, n2i, n3i, n4i;
    double n1, n2, n3, n4, fx, fy, fz, mag;
    double total = 0.0;

    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_PROXY) continue;
        t = sphere_hostTet[s];
        if (t < 0 || t >= tet_num) continue;
        n1i = tet_node1[t]; n2i = tet_node2[t];
        n3i = tet_node3[t]; n4i = tet_node4[t];
        n1 = sphere_N1[s]; n2 = sphere_N2[s];
        n3 = sphere_N3[s]; n4 = sphere_N4[s];
        fx = sphere_fx[s]; fy = sphere_fy[s]; fz = sphere_fz[s];
        mag = sqrt((n1 * fx) * (n1 * fx) + (n1 * fy) * (n1 * fy) + (n1 * fz) * (n1 * fz));
        mag += sqrt((n2 * fx) * (n2 * fx) + (n2 * fy) * (n2 * fy) + (n2 * fz) * (n2 * fz));
        mag += sqrt((n3 * fx) * (n3 * fx) + (n3 * fy) * (n3 * fy) + (n3 * fz) * (n3 * fz));
        mag += sqrt((n4 * fx) * (n4 * fx) + (n4 * fy) * (n4 * fy) + (n4 * fz) * (n4 * fz));
        total += mag;
    }
    return total;
}

typedef struct {
    double wall, fem, dem, proxy, free_f, interface;
    double reaction_top, reaction_bot, residual;
    double l12_loss, l3_pf_balance, l3_map_loss;
} AuditRow;

static void audit_sync_step(AuditRow *row)
{
    double dem_damp = 150.0;
    double proxy_after_bond, free_after_bond, map_mag;

    wall_contact_advance(g_top, proto_time);
    wall_contact_advance(g_bot, proto_time);

    sphere_clear_force();
    proxy_update();
    bond_compute_force();

    row->interface = sum_pf_bond_fn();
    proxy_after_bond = sum_sphere_f_mag(MOTION_PROXY);
    free_after_bond = sum_sphere_f_mag(MOTION_FREE);

    damp_free_spheres(dem_damp);
    wall_contact_apply_to_dem(g_top);
    wall_contact_apply_to_dem(g_bot);

    row->free_f = sum_sphere_f_mag(MOTION_FREE);
    row->proxy = proxy_after_bond;

    clear_node_force();
    force_mapping_proxy_to_tet();
    map_mag = sum_mapped_force_mag();

    wall_contact_apply_to_fem(g_top);
    wall_contact_apply_to_fem(g_bot);

    fem_step();
    dem_step();

    row->fem = g_top->reaction_fem + g_bot->reaction_fem;
    row->dem = g_top->reaction_dem + g_bot->reaction_dem;
    row->reaction_top = g_top->reaction_fem + g_top->reaction_dem;
    row->reaction_bot = g_bot->reaction_fem + g_bot->reaction_dem;
    row->wall = row->reaction_top + row->reaction_bot;

    {
        double denom = row->wall + 1.0e-30;
        row->l12_loss = fabs(row->wall - (row->fem + row->dem)) / denom;
    }
    {
        double denom = proxy_after_bond + free_after_bond + 1.0e-30;
        row->l3_pf_balance = fabs(proxy_after_bond - free_after_bond) / denom;
    }
    {
        double denom = row->proxy + 1.0e-30;
        row->l3_map_loss = fabs(map_mag - row->proxy) / denom;
    }
    {
        double denom = fmax(fabs(row->reaction_top), fabs(row->reaction_bot)) + 1.0e-30;
        row->residual = fabs(row->reaction_top - row->reaction_bot) / denom;
    }
}

static void write_sankey(FILE *fp, int step, double t, const AuditRow *row,
                         double l1_drift, const char *fail_layer)
{
    double pct_fem, pct_dem, pct_if;

    if (!fp || !row) return;
    pct_fem = (row->wall > 0.0) ? 100.0 * row->fem / row->wall : 0.0;
    pct_dem = (row->wall > 0.0) ? 100.0 * row->dem / row->wall : 0.0;
    pct_if = (row->wall > 0.0) ? 100.0 * row->interface / row->wall : 0.0;

    fprintf(fp, "=== step=%d time=%.6e ===\n", step, t);
    fprintf(fp, "Wall                      %12.4e N\n", row->wall);
    fprintf(fp, " |\n");
    fprintf(fp, " +-- FEM                  %12.4e N  (%5.1f %%)\n", row->fem, pct_fem);
    fprintf(fp, " |      Interface (PF)    %12.4e N  (%5.1f %% of wall)\n",
            row->interface, pct_if);
    fprintf(fp, " |      Proxy |F| (bond)   %12.4e N\n", row->proxy);
    fprintf(fp, " |      Free  |F| (bond)   %12.4e N\n", row->free_f);
    fprintf(fp, " |\n");
    fprintf(fp, " +-- DEM                  %12.4e N  (%5.1f %%)\n", row->dem, pct_dem);
    fprintf(fp, "\n");
    fprintf(fp, "L1 drift (wall)            %8.4f %%\n", 100.0 * l1_drift);
    fprintf(fp, "L2 loss |wall-(fem+dem)|   %8.4f %%\n", 100.0 * row->l12_loss);
    fprintf(fp, "L3 PF balance proxy/free   %8.4f %%\n", 100.0 * row->l3_pf_balance);
    fprintf(fp, "L3 map loss                %8.4f %%\n", 100.0 * row->l3_map_loss);
    fprintf(fp, "L4 residual (R balance)    %8.4f %%\n", 100.0 * row->residual);
    fprintf(fp, "First FAIL layer: %s\n\n", fail_layer);
}

static const char *eval_fail_layer(double l1_drift, const AuditRow *row)
{
    if (l1_drift > TGT_L1_DRIFT) return "L1";
    if (row->l12_loss > TGT_L12) return "L2";
    if (row->l3_pf_balance > TGT_L3 || row->l3_map_loss > TGT_L3) return "L3";
    if (row->residual > TGT_L4) return "L4";
    return "NONE";
}

int main(void)
{
    const double R = 0.5 * SPACING;
    const double rho = 2000.0;
    const double mass = rho * SPACING * SPACING * SPACING;
    const double E = 60.0e9;
    const double nu = 0.20;
    const double fem_damp = 200.0;
    const double kn_bond = E * SPACING;
    const double kn_wall = E * SPACING;
    const double sign_pos = 1.0, sign_neg = -1.0;
    const double x_half = RD * sin(THETA_C_DEG * 3.14159265358979323846 / 180.0);

    WallContact top, bottom;
    int i, step;
    int fail_loadpath = 0;
    int snap_count = 0;
    int audit_snaps = 0;
    int ok = 1;
    double wall_ref = 0.0;
    int have_wall_ref = 0;
    AuditRow last_plat = {0};
    FILE *csv, *sankey, *rep;
    const char *verdict = "PASS";
    const char *fail_layer_final = "NONE";

    printf("[BR2-A] Load Transfer Audit (OBSERVE ONLY, SYNC)\n");
    ensure_dirs();

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0) return 1;

    g_tet_phys = (int *)malloc(sizeof(int) * 32768);
    if (!g_tet_phys) { prototype_finalize(); return 1; }

    if (mesh_import_gmsh("gmsh/brazilian/disk_br1.msh", FEM_PHYSICAL_IDS, 2, g_tet_phys) != 0) {
        prototype_finalize();
        return 1;
    }

    g_x0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    if (!g_x0 || !g_y0 || !g_z0) { prototype_finalize(); return 1; }
    for (i = 0; i < node_num; ++i) {
        g_x0[i] = node_x[i]; g_y0[i] = node_y[i]; g_z0[i] = node_z[i];
    }

    proto_sphere_radius = R;
    proto_pack_spacing = SPACING;
    proto_bond_rcut = SPACING * 1.42;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * R;
    proto_sphere_mass = mass;

    if (gen_strip_spheres(RD, R, SPACING, mass) != 0) { prototype_finalize(); return 1; }
    {
        int n_added_top = 0, n_added_bot = 0;
        const double skip_gap_tol = 1.0e-6 * R;
        if (dem_boundary_complete(disc_profile, (void *)&sign_pos, -1, -x_half, x_half,
                                   0.5 * SPACING, R, mass, skip_gap_tol, &n_added_top) != 0
            || dem_boundary_complete(disc_profile, (void *)&sign_neg, +1, -x_half, x_half,
                                      0.5 * SPACING, R, mass, skip_gap_tol, &n_added_bot) != 0) {
            prototype_finalize();
            return 1;
        }
    }
    if (sphere_find_host_tet() != 0) { prototype_finalize(); return 1; }
    sphere_classify();

    s_x0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!s_x0) { prototype_finalize(); return 1; }
    for (i = 0; i < sphere_num; ++i) s_x0[i] = sphere_x[i];

    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) { prototype_finalize(); return 1; }
    set_bond_kn_all(kn_bond);

    memset(&top, 0, sizeof(top));
    top.id = "Top";
    top.normal_sign = -1;
    top.profile = disc_profile;
    top.profile_ctx = (void *)&sign_pos;
    top.kn = kn_wall;
    top.disp_max = -1.0e-5;
    top.t_ramp = T_RAMP;
    top.x_lo = -x_half; top.x_hi = x_half;

    memset(&bottom, 0, sizeof(bottom));
    bottom.id = "Bottom";
    bottom.normal_sign = 1;
    bottom.profile = disc_profile;
    bottom.profile_ctx = (void *)&sign_neg;
    bottom.kn = kn_wall;
    bottom.disp_max = 0.0;
    bottom.t_ramp = T_RAMP;
    bottom.x_lo = -x_half; bottom.x_hi = x_half;

    wall_contact_reset(&top);
    wall_contact_reset(&bottom);

    top.gap_tol = bottom.gap_tol = 2.0 * SPACING;
    wall_contact_advance(&top, 0.0);
    wall_contact_advance(&bottom, 0.0);
    wall_contact_apply_to_fem(&top);
    wall_contact_apply_to_dem(&top);
    wall_contact_apply_to_fem(&bottom);
    wall_contact_apply_to_dem(&bottom);
    if (top.contacts_fem < 1 || top.contacts_dem < 1 ||
        bottom.contacts_fem < 1 || bottom.contacts_dem < 1) {
        fail_loadpath = 1;
        ok = 0;
    }
    clear_node_force();
    for (i = 0; i < sphere_num; ++i) sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;
    top.gap_tol = bottom.gap_tol = 0.0;

    fem_set_material(E, nu, rho);
    fem_set_damping(fem_damp);
    if (fem_setup_from_current_mesh() != 0) { prototype_finalize(); return 1; }

    proto_dt = DT;
    proto_time = 0.0;
    coupling_set_time_mode(COUPLING_TIME_SYNC);
    g_top = &top;
    g_bot = &bottom;

    csv = fopen("Result/BR2_A/curve/load_path.csv", "w");
    sankey = fopen("Result/BR2_A/log/sankey.txt", "w");
    if (!csv || !sankey) { prototype_finalize(); return 1; }
    fprintf(csv, "step,wall,fem,dem,proxy,free,interface,reaction_top,reaction_bot,residual\n");

    for (step = 0; step <= (fail_loadpath ? -1 : MAX_STEPS); ++step) {
        AuditRow row;
        double l1_drift = 0.0;
        const char *fail_layer;

        audit_sync_step(&row);

        if (proto_time >= T_RAMP) {
            if (!have_wall_ref) {
                wall_ref = row.wall;
                have_wall_ref = 1;
            }
            l1_drift = fabs(row.wall - wall_ref) / (fabs(wall_ref) + 1.0e-30);
            last_plat = row;
            audit_snaps++;
        }

        fail_layer = eval_fail_layer(l1_drift, &row);

        if (step % LOG_EVERY == 0 || step == MAX_STEPS) {
            fprintf(csv, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                    step, row.wall, row.fem, row.dem, row.proxy, row.free_f,
                    row.interface, row.reaction_top, row.reaction_bot, row.residual);
        }

        if (proto_time >= T_RAMP && snap_count < 3 &&
            (snap_count == 0 || step % (LOG_EVERY * 2) == 0)) {
            write_sankey(sankey, step, proto_time, &row, l1_drift, fail_layer);
            snap_count++;
            if (strcmp(fail_layer, "NONE") != 0) {
                fail_layer_final = fail_layer;
                verdict = "FAIL";
                ok = 0;
            }
        }

        if (step % PRINT_EVERY == 0) {
            printf("[BR2-A] step=%d t=%.3e wall=%.3e residual=%.3e layer=%s\n",
                   step, proto_time, row.wall, row.residual, fail_layer);
        }

        proto_time += proto_dt;
    }
    fclose(csv);
    fclose(sankey);

    if (fail_loadpath) {
        verdict = "FAIL";
        fail_layer_final = "L0_LOADPATH";
        ok = 0;
    } else if (strcmp(verdict, "PASS") == 0 && audit_snaps > 0) {
        double l1d = fabs(last_plat.wall - wall_ref) / (fabs(wall_ref) + 1.0e-30);
        fail_layer_final = eval_fail_layer(l1d, &last_plat);
        if (strcmp(fail_layer_final, "NONE") != 0) {
            verdict = "FAIL";
            ok = 0;
        }
    }

    rep = fopen("Result/BR2_A/log/report.txt", "w");
    if (rep) {
        fprintf(rep, "BR2-A Load Transfer Audit (OBSERVE ONLY)\n\n");
        fprintf(rep, "Config: BR1.3 disk_br1.msh, boundary completion ON, coupling_step SYNC\n");
        fprintf(rep, "E=%.3e nu=%.2f kn_bond=kn_wall=%.3e dt=%.3e T_ramp=%.3e\n\n",
                E, nu, kn_bond, DT, T_RAMP);
        fprintf(rep, "CSV columns (frozen): step,wall,fem,dem,proxy,free,interface,reaction_top,reaction_bot,residual\n");
        fprintf(rep, "Platform snapshots: %d  sankey blocks: %d\n\n", audit_snaps, snap_count);
        fprintf(rep, "Last platform row:\n");
        fprintf(rep, "  wall=%.6e fem=%.6e dem=%.6e\n",
                last_plat.wall, last_plat.fem, last_plat.dem);
        fprintf(rep, "  proxy=%.6e free=%.6e interface=%.6e\n",
                last_plat.proxy, last_plat.free_f, last_plat.interface);
        fprintf(rep, "  R_top=%.6e R_bot=%.6e residual=%.6e\n",
                last_plat.reaction_top, last_plat.reaction_bot, last_plat.residual);
        fprintf(rep, "  L12=%.4f%% L3_pf=%.4f%% L3_map=%.4f%%\n",
                100.0 * last_plat.l12_loss, 100.0 * last_plat.l3_pf_balance,
                100.0 * last_plat.l3_map_loss);
        fprintf(rep, "\nverdict_layer=%s\nRESULT=%s\n", fail_layer_final, verdict);
        fprintf(rep, "\nRN011 boundary: Energy Birth not in scope. No solver changes in this run.\n");
        fclose(rep);
    }

    printf("[BR2-A] RESULT=%s layer=%s -> Result/BR2_A/\n", verdict, fail_layer_final);

    free(g_tet_phys); free(g_x0); free(g_y0); free(g_z0); free(s_x0);
    prototype_finalize();
    return ok ? 0 : 1;
}
