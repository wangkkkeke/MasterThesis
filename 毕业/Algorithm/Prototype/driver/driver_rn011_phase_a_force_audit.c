/*
 * RN-011 Phase A -- Force Array Audit
 *
 * Same BR1.3 setup (Boundary Completion ON, all solver params frozen).
 * Diagnostic only: at each logged step, records sum|F| and max|F| for node
 * and sphere force arrays at every stage of the time-step pipeline.
 *
 * Fail-fast rule: after clear_node_force within a step, sum|node_f| must be 0.
 *
 * Log window: steps 180000-220000 (divergence onset region).
 *   - every 500 steps in [180000, 220000]
 *   - every 100 steps in [208000, 212000] (finer near R_bot collapse)
 *
 * Result/RN011_A/force_audit.csv
 * Result/RN011_A/report.txt
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "fem_setup.h"
#include "mesh_import.h"
#include "contact_wall.h"
#include "dem_boundary_completion.h"

#define RD          0.050
#define SPACING     0.005
#define BAND_HALF   0.0125
#define SPH_BUFFER  (2.0 * SPACING)
#define SPH_X_HALF  (BAND_HALF + SPH_BUFFER)
#define THETA_C_DEG 25.0

#define DT           1.0e-8
#define MAX_STEPS    220000
#define T_RAMP       4.0e-3
#define LOG_LO       180000
#define LOG_HI       220000
#define LOG_EVERY    500
#define LOG_FINE_LO  208000
#define LOG_FINE_HI  212000
#define LOG_FINE_EVERY 100

static const int FEM_PHYSICAL_IDS[2] = {1, 3};

static const char *STAGE_NAME[] = {
    "step_start",
    "after_wall_fem",
    "after_fem_step",
    "after_clear_node",
    "after_mapping",
    "after_sphere_clear",
    "after_bond",
    "after_damp",
    "after_wall_dem",
    "before_dem_step"
};
#define N_STAGES 10

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\RN011_A mkdir Result\\RN011_A");
#else
    system("mkdir -p Result/RN011_A");
#endif
}

static void clear_node_force(void)
{
    int i;
    for (i = 0; i < node_num; ++i) node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
}

static void force_stats(double *sum_node, double *max_node, double *sum_sphere, double *max_sphere)
{
    int i;
    double sn = 0.0, mn = 0.0, ss = 0.0, ms = 0.0, v;
    for (i = 0; i < node_num; ++i) {
        v = sqrt(node_fx[i]*node_fx[i] + node_fy[i]*node_fy[i] + node_fz[i]*node_fz[i]);
        sn += v;
        if (v > mn) mn = v;
    }
    for (i = 0; i < sphere_num; ++i) {
        v = sqrt(sphere_fx[i]*sphere_fx[i] + sphere_fy[i]*sphere_fy[i] + sphere_fz[i]*sphere_fz[i]);
        ss += v;
        if (v > ms) ms = v;
    }
    *sum_node = sn; *max_node = mn; *sum_sphere = ss; *max_sphere = ms;
}

static int should_log_step(int step)
{
    if (step < LOG_LO || step > LOG_HI) return 0;
    if (step >= LOG_FINE_LO && step <= LOG_FINE_HI && step % LOG_FINE_EVERY == 0) return 1;
    if (step % LOG_EVERY == 0) return 1;
    return 0;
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
    parent[rb] = ra; size[ra] += size[rb];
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
            parent[idx] = idx; csize[idx] = 1;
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

static double disc_profile(double x, double z, void *ctx)
{
    double sign = *(double *)ctx;
    double val = RD * RD - x * x;
    (void)z;
    if (val < 0.0) val = 0.0;
    return sign * sqrt(val);
}

/* Run one BR1.3 time step; if do_log, write force stats after each stage. */
static void run_step(WallContact *top, WallContact *bottom, double dem_damp,
                     FILE *csv, int step, double time, int do_log)
{
    double sn, mn, ss, ms;

    if (do_log) {
        force_stats(&sn, &mn, &ss, &ms);
        fprintf(csv, "%d,%.8e,%d,%s,%.8e,%.8e,%.8e,%.8e\n",
                step, time, 0, STAGE_NAME[0], sn, mn, ss, ms);
    }

    wall_contact_advance(top, time);
    wall_contact_advance(bottom, time);

    wall_contact_apply_to_fem(top);
    wall_contact_apply_to_fem(bottom);
    if (do_log) {
        force_stats(&sn, &mn, &ss, &ms);
        fprintf(csv, "%d,%.8e,%d,%s,%.8e,%.8e,%.8e,%.8e\n",
                step, time, 1, STAGE_NAME[1], sn, mn, ss, ms);
    }

    fem_step();
    if (do_log) {
        force_stats(&sn, &mn, &ss, &ms);
        fprintf(csv, "%d,%.8e,%d,%s,%.8e,%.8e,%.8e,%.8e\n",
                step, time, 2, STAGE_NAME[2], sn, mn, ss, ms);
    }

    clear_node_force();
    if (do_log) {
        force_stats(&sn, &mn, &ss, &ms);
        fprintf(csv, "%d,%.8e,%d,%s,%.8e,%.8e,%.8e,%.8e\n",
                step, time, 3, STAGE_NAME[3], sn, mn, ss, ms);
    }

    force_mapping_proxy_to_tet();
    if (do_log) {
        force_stats(&sn, &mn, &ss, &ms);
        fprintf(csv, "%d,%.8e,%d,%s,%.8e,%.8e,%.8e,%.8e\n",
                step, time, 4, STAGE_NAME[4], sn, mn, ss, ms);
    }

    sphere_clear_force();
    if (do_log) {
        force_stats(&sn, &mn, &ss, &ms);
        fprintf(csv, "%d,%.8e,%d,%s,%.8e,%.8e,%.8e,%.8e\n",
                step, time, 5, STAGE_NAME[5], sn, mn, ss, ms);
    }

    proxy_update();
    bond_compute_force();
    if (do_log) {
        force_stats(&sn, &mn, &ss, &ms);
        fprintf(csv, "%d,%.8e,%d,%s,%.8e,%.8e,%.8e,%.8e\n",
                step, time, 6, STAGE_NAME[6], sn, mn, ss, ms);
    }

    damp_free_spheres(dem_damp);
    if (do_log) {
        force_stats(&sn, &mn, &ss, &ms);
        fprintf(csv, "%d,%.8e,%d,%s,%.8e,%.8e,%.8e,%.8e\n",
                step, time, 7, STAGE_NAME[7], sn, mn, ss, ms);
    }

    wall_contact_apply_to_dem(top);
    wall_contact_apply_to_dem(bottom);
    if (do_log) {
        force_stats(&sn, &mn, &ss, &ms);
        fprintf(csv, "%d,%.8e,%d,%s,%.8e,%.8e,%.8e,%.8e\n",
                step, time, 8, STAGE_NAME[8], sn, mn, ss, ms);
        fprintf(csv, "%d,%.8e,%d,%s,%.8e,%.8e,%.8e,%.8e\n",
                step, time, 9, STAGE_NAME[9], sn, mn, ss, ms);
    }

    dem_step();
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
    const double skip_gap_tol = 1.0e-6 * R;

    int step, n_clear_fail = 0, n_sphere_clear_fail = 0;
    WallContact top, bottom;
    FILE *csv, *rep;

    printf("[RN011-A] Force Array Audit (BR1.3 frozen setup)\n");
    ensure_dirs();

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0) return 1;
    if (mesh_import_gmsh("gmsh/brazilian/disk_br1.msh", FEM_PHYSICAL_IDS, 2, NULL) != 0) return 1;

    proto_sphere_radius = R;
    proto_pack_spacing = SPACING;
    proto_bond_rcut = SPACING * 1.42;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * R;
    proto_sphere_mass = mass;

    if (gen_strip_spheres(RD, R, SPACING, mass) != 0) return 1;
    if (dem_boundary_complete(disc_profile, (void *)&sign_pos, -1, -x_half, x_half,
                               0.5 * SPACING, R, mass, skip_gap_tol, NULL) != 0) return 1;
    if (dem_boundary_complete(disc_profile, (void *)&sign_neg, +1, -x_half, x_half,
                               0.5 * SPACING, R, mass, skip_gap_tol, NULL) != 0) return 1;

    if (sphere_find_host_tet() != 0) return 1;
    sphere_classify();
    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) return 1;
    set_bond_kn_all(kn_bond);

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

    csv = fopen("Result/RN011_A/force_audit.csv", "w");
    if (!csv) return 1;
    fprintf(csv, "step,time,stage_id,stage,sum_node,max_node,sum_sphere,max_sphere\n");

    for (step = 0; step <= MAX_STEPS; ++step) {
        int do_log = should_log_step(step);
        run_step(&top, &bottom, dem_damp, csv, step, proto_time, do_log);
        proto_time += proto_dt;
        if (step % 20000 == 0) {
            printf("[RN011-A] step=%d t=%.3e\n", step, proto_time);
            fflush(stdout);
        }
    }
    fclose(csv);

    /* Post-scan CSV for fail-fast violations */
    {
        FILE *in = fopen("Result/RN011_A/force_audit.csv", "r");
        char line[512];
        if (in) {
            fgets(line, sizeof(line), in); /* header */
            while (fgets(line, sizeof(line), in)) {
                char stage[64];
                double sn, mn, ss, ms, t;
                int st, s;
                if (sscanf(line, "%d,%lf,%d,%63[^,],%lf,%lf,%lf,%lf",
                           &s, &t, &st, stage, &sn, &mn, &ss, &ms) == 8) {
                    if (strcmp(stage, "after_clear_node") == 0 && sn > 1.0e-12) n_clear_fail++;
                    if (strcmp(stage, "after_sphere_clear") == 0 && ss > 1.0e-12) n_sphere_clear_fail++;
                }
            }
            fclose(in);
        }
    }

    rep = fopen("Result/RN011_A/report.txt", "w");
    if (rep) {
        fprintf(rep, "RN-011 Phase A -- Force Array Audit\n\n");
        fprintf(rep, "Setup: identical to BR1.3 (Boundary Completion ON, params frozen).\n");
        fprintf(rep, "Log window: steps %d-%d (fine every %d in [%d,%d]).\n",
                LOG_LO, LOG_HI, LOG_FINE_EVERY, LOG_FINE_LO, LOG_FINE_HI);
        fprintf(rep, "Output: Result/RN011_A/force_audit.csv\n\n");
        fprintf(rep, "Fail-fast scan:\n");
        fprintf(rep, "  after_clear_node   nonzero rows: %d (expect 0)\n", n_clear_fail);
        fprintf(rep, "  after_sphere_clear nonzero rows: %d (expect 0)\n", n_sphere_clear_fail);
        fprintf(rep, "\nInterpretation:\n");
        fprintf(rep, "  - If after_clear_node is always 0: clear works; check step_start for\n");
        fprintf(rep, "    residual node_f from previous step mapping.\n");
        fprintf(rep, "  - Compare after_fem_step vs after_wall_fem: internal force magnitude.\n");
        fprintf(rep, "  - Compare step_start node_f vs previous after_mapping.\n");
        fclose(rep);
    }

    printf("[RN011-A] clear_node fail rows=%d sphere_clear fail rows=%d\n",
           n_clear_fail, n_sphere_clear_fail);
    printf("[RN011-A] done -- Result/RN011_A/\n");

    prototype_finalize();
    return 0;
}
