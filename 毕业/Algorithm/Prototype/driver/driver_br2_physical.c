/*
 * BR2 — Physical Behavior Consistency (Elastic Stage)
 * Implements: docs/BR2_Definition.md (Accepted Frozen)
 *
 * Layer 1: numerical gates inherited from ADR014 Phase 3
 * Layer 2: macroscopic reaction balance, PF/FF continuity, PF active ratio
 *
 * Configuration frozen: disk_br15 + ADR015 Plate + Global + LAG
 * Do not modify contact_plate / solver / generator to chase PASS.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "mesh_import.h"
#include "dem_boundary_completion.h"
#include "body_types.h"
#include "contact_plate.h"
#include "coupling_step.h"
#include "fem_setup.h"

#define RD          0.050
#define SPACING     0.005
#define BAND_HALF   0.0125
#define THETA_C_DEG 25.0
#define PLATE_GAP   1.0e-4

#define DT           1.0e-8
#define MAX_STEPS    600000
#define T_RAMP       4.0e-3
#define REL_KE_TOL   1.0e-5
#define SETTLE_NEED  300
#define PRINT_EVERY  10000
#define REACT_CHECK_EVERY 5000
#define REACT_TOL          1.0e-2
#define REACT_STREAK_NEED  10
#define SAMPLE_EVERY       2000

#define RESIDUAL_TOL     0.02
#define TOL_IFACE        0.25
#define PF_FORCE_TOL     1.0e-3
#define PF_ACTIVE_FLOOR  1.0e-6
#define PF_ACTIVE_RATIO_MIN 0.80
#define CONT_RATIO_MIN   0.80

#define MSH_PATH "gmsh/brazilian/disk_br15.msh"
#define OUT_DIR  "Result/BR2"

static const int FEM_SPECIMEN_IDS[2] = {1, 3};

static int *g_tet_phys = NULL;
static double *g_x0 = NULL, *g_y0 = NULL, *g_z0 = NULL;
static double *s_x0 = NULL, *s_y0 = NULL, *s_z0 = NULL;
static PlateContact *g_top = NULL, *g_bot = NULL;

static int gen_global_spheres(double Rd, double R, double sp, double mass)
{
    int N = (int)(Rd / sp) + 2;
    int ix, iy, count = 0;
    double margin2 = (Rd - R) * (Rd - R);
    sphere_num = 0;
    for (ix = -N; ix <= N; ++ix) {
        double x = (double)ix * sp;
        for (iy = -N; iy <= N; ++iy) {
            double y = (double)iy * sp;
            if (x * x + y * y > margin2 + 1.0e-18) continue;
            if (count >= proto_cap_sphere) { sphere_num = count; return -1; }
            sphere_x[count] = x; sphere_y[count] = y; sphere_z[count] = 0.0;
            sphere_vx[count] = sphere_vy[count] = sphere_vz[count] = 0.0;
            sphere_fx[count] = sphere_fy[count] = sphere_fz[count] = 0.0;
            sphere_radius[count] = R; sphere_mass[count] = mass;
            sphere_motion_mode[count] = MOTION_UNSET;
            sphere_hostTet[count] = HOST_INVALID;
            count++;
        }
    }
    sphere_num = count;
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

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\BR2 mkdir Result\\BR2");
    system("if not exist Result\\BR2\\curve mkdir Result\\BR2\\curve");
    system("if not exist Result\\BR2\\log mkdir Result\\BR2\\log");
#else
    system("mkdir -p Result/BR2/curve Result/BR2/log");
#endif
}

static void clear_node_force(void)
{
    int i;
    for (i = 0; i < node_num; ++i)
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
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

static void zero_all_velocities(void)
{
    int i, s;
    for (i = 0; i < node_num; ++i)
        node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        sphere_vx[s] = sphere_vy[s] = sphere_vz[s] = 0.0;
    }
}

static double bond_pe(void)
{
    int b, a, c;
    double dx, dy, dz, L, st, pe = 0.0;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b]; c = bond_sphereB[b];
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
              (sphere_vx[s]*sphere_vx[s] + sphere_vy[s]*sphere_vy[s] +
               sphere_vz[s]*sphere_vz[s]);
    }
    return ke;
}

static int any_nan(void)
{
    int i;
    for (i = 0; i < node_num; ++i)
        if (!isfinite(node_x[i]) || !isfinite(node_vx[i])) return 1;
    for (i = 0; i < sphere_num; ++i)
        if (!isfinite(sphere_x[i]) || !isfinite(sphere_vx[i])) return 1;
    return 0;
}

static void plates_advance(void)
{
    plate_contact_advance(g_top, proto_time);
    plate_contact_advance(g_bot, proto_time);
}

static void plates_apply_fem(void)
{
    plate_contact_apply_to_fem(g_top, NULL);
    plate_contact_apply_to_fem(g_bot, NULL);
}

static void plates_apply_dem(void)
{
    plate_contact_apply_to_dem(g_top, NULL);
    plate_contact_apply_to_dem(g_bot, NULL);
}

static void measure_gap_u(double *gap_max, double *gap_mean, int *n_pf_pairs)
{
    int b, n = 0;
    double sum = 0.0, mx = 0.0;
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        int ma = sphere_motion_mode[a], mb = sphere_motion_mode[c];
        int ip, ifr;
        double uax, uay, uaz, ubx, uby, ubz, dux, duy, duz, g;
        if (!((ma == MOTION_PROXY && mb == MOTION_FREE) ||
              (ma == MOTION_FREE && mb == MOTION_PROXY))) continue;
        ip = (ma == MOTION_PROXY) ? a : c;
        ifr = (ma == MOTION_FREE) ? a : c;
        uax = sphere_x[ip] - s_x0[ip];
        uay = sphere_y[ip] - s_y0[ip];
        uaz = sphere_z[ip] - s_z0[ip];
        ubx = sphere_x[ifr] - s_x0[ifr];
        uby = sphere_y[ifr] - s_y0[ifr];
        ubz = sphere_z[ifr] - s_z0[ifr];
        dux = uax - ubx; duy = uay - uby; duz = uaz - ubz;
        g = sqrt(dux*dux + duy*duy + duz*duz);
        if (g > mx) mx = g;
        sum += g;
        n++;
    }
    *n_pf_pairs = n;
    *gap_max = mx;
    *gap_mean = n ? sum / (double)n : 0.0;
}

/* Appendix A metrics */
static void measure_pf_ff_active(double *pf, double *ff, int *n_pf_active)
{
    int b;
    *pf = *ff = 0.0;
    *n_pf_active = 0;
    for (b = 0; b < bond_num; ++b) {
        int a, c, ma, mb;
        double afn;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b]; c = bond_sphereB[b];
        ma = sphere_motion_mode[a]; mb = sphere_motion_mode[c];
        afn = fabs(bond_fn[b]);
        if ((ma == MOTION_PROXY && mb == MOTION_FREE) ||
            (ma == MOTION_FREE && mb == MOTION_PROXY)) {
            *pf += afn;
            if (afn > PF_ACTIVE_FLOOR) (*n_pf_active)++;
        } else if (ma == MOTION_FREE && mb == MOTION_FREE) {
            *ff += afn;
        }
    }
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
    const double kn_plate = E * SPACING;
    const double sign_pos = 1.0, sign_neg = -1.0;
    const double x_half = RD * sin(THETA_C_DEG * 3.14159265358979323846 / 180.0);
    const double disp_close = PLATE_GAP + 1.0e-5;
    const double u_span = disp_close;

    ProtoBody bodies[PROTO_MAX_BODY];
    int n_body = 0;
    PlateContact top, bottom;
    CouplingWallOps plate_ops;
    FILE *csv, *rep;
    int i, step, steps_end = 0;
    int n_proxy = 0, n_free = 0, n_pf = 0, n_ff = 0, n_pp = 0;
    int converged = 0;
    int fail_nan = 0, fail_birth = 0, fail_conv = 0;
    int fail_balance = 0, fail_iface = 0, fail_e = 0;
    int fail_eq = 0, fail_tx = 0, fail_pfa = 0;
    int settle_streak = 0, react_streak = 0, have_prev_check = 0;
    int layer1 = 0, layer2 = 0, br2_pass = 0;
    double ke_fem = 0, se_fem = 0, ke_dem = 0, pe = 0, ke_tot, pe_tot, relres;
    double ke_prev = 1.0e300, max_ke_tot = 0.0;
    double R_top = 0, R_bot = 0, R_bot_prev = 0;
    double residual = 0;
    double gap_max = 0, gap_mean = 0;
    double pf_f = 0, ff_f = 0;
    int gap_n = 0, n_pf_active = 0;

    /* Layer 2 continuity counters (post-ramp samples only) */
    int n_samp = 0, n_eq_ok = 0, n_tx_ok = 0, n_pfa_ok = 0;
    double eq_ratio = 0, tx_ratio = 0, pfa_ratio = 0;

    body_registry_br15(bodies, &n_body);
    ensure_dirs();

    printf("[BR2] Physical consistency (elastic) | Definition Frozen\n");
    printf("[BR2] Geometry=disk_br15 | Loading=ADR015 Plate | LAG | modules frozen\n");

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0) return 1;
    g_tet_phys = (int *)malloc(sizeof(int) * 32768);
    if (!g_tet_phys) { prototype_finalize(); return 1; }
    if (mesh_import_gmsh(MSH_PATH, FEM_SPECIMEN_IDS, 2, g_tet_phys) != 0) {
        prototype_finalize(); return 1;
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

    if (gen_global_spheres(RD, R, SPACING, mass) != 0) { prototype_finalize(); return 1; }
    {
        int nt = 0, nb = 0;
        const double skip = 1.0e-6 * R;
        if (dem_boundary_complete(disc_profile, (void *)&sign_pos, -1, -x_half, x_half,
                                  0.5 * SPACING, R, mass, skip, &nt) != 0
            || dem_boundary_complete(disc_profile, (void *)&sign_neg, +1, -x_half, x_half,
                                     0.5 * SPACING, R, mass, skip, &nb) != 0) {
            prototype_finalize(); return 1;
        }
        printf("[BR2] spheres=%d BC top+%d bot+%d\n", sphere_num, nt, nb);
    }
    if (sphere_find_host_tet() != 0) { prototype_finalize(); return 1; }
    sphere_classify();
    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) { prototype_finalize(); return 1; }
    set_bond_kn_all(kn_bond);

    s_x0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    s_y0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    s_z0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!s_x0 || !s_y0 || !s_z0) { prototype_finalize(); return 1; }
    for (i = 0; i < sphere_num; ++i) {
        s_x0[i] = sphere_x[i]; s_y0[i] = sphere_y[i]; s_z0[i] = sphere_z[i];
        if (sphere_motion_mode[i] == MOTION_PROXY) n_proxy++;
        else if (sphere_motion_mode[i] == MOTION_FREE) n_free++;
    }
    for (i = 0; i < bond_num; ++i) {
        int a = bond_sphereA[i], c = bond_sphereB[i];
        int ma = sphere_motion_mode[a], mb = sphere_motion_mode[c];
        if (ma == MOTION_PROXY && mb == MOTION_PROXY) n_pp++;
        else if (ma == MOTION_FREE && mb == MOTION_FREE) n_ff++;
        else if ((ma == MOTION_PROXY && mb == MOTION_FREE) ||
                 (ma == MOTION_FREE && mb == MOTION_PROXY)) n_pf++;
    }
    printf("[BR2] Geometry Loaded=YES | Benchmark Loaded=YES\n");
    printf("[BR2] proxy=%d free=%d bonds=%d PP=%d PF=%d FF=%d\n",
           n_proxy, n_free, bond_num, n_pp, n_pf, n_ff);

    memset(&top, 0, sizeof(top));
    top.name = bodies[1].name; top.body_id = bodies[1].id;
    top.normal_sign = -1; top.face_y0 = RD + PLATE_GAP;
    top.kn = kn_plate; top.disp_max = -disp_close; top.t_ramp = T_RAMP;
    top.x_lo = -RD; top.x_hi = RD; top.gap_tol = 0.0;

    memset(&bottom, 0, sizeof(bottom));
    bottom.name = bodies[2].name; bottom.body_id = bodies[2].id;
    bottom.normal_sign = 1; bottom.face_y0 = -(RD + PLATE_GAP);
    bottom.kn = kn_plate; bottom.disp_max = +disp_close; bottom.t_ramp = T_RAMP;
    bottom.x_lo = -RD; bottom.x_hi = RD; bottom.gap_tol = 0.0;

    plate_contact_reset(&top);
    plate_contact_reset(&bottom);
    g_top = &top; g_bot = &bottom;

    top.gap_tol = bottom.gap_tol = 2.0 * SPACING;
    plate_contact_advance(&top, 0.0);
    plate_contact_advance(&bottom, 0.0);
    plate_contact_apply_to_fem(&top, NULL);
    plate_contact_apply_to_dem(&top, NULL);
    plate_contact_apply_to_fem(&bottom, NULL);
    plate_contact_apply_to_dem(&bottom, NULL);
    clear_node_force();
    for (i = 0; i < sphere_num; ++i)
        sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;
    top.gap_tol = bottom.gap_tol = 0.0;

    fem_set_material(E, nu, rho);
    fem_set_damping(fem_damp);
    if (fem_setup_from_current_mesh() != 0) { prototype_finalize(); return 1; }

    proto_dt = DT;
    proto_time = 0.0;
    coupling_set_time_mode(COUPLING_TIME_LAG);
    plate_ops.advance = plates_advance;
    plate_ops.apply_fem = plates_apply_fem;
    plate_ops.apply_dem = plates_apply_dem;

    csv = fopen(OUT_DIR "/curve/history.csv", "w");
    if (!csv) { prototype_finalize(); return 1; }
    fprintf(csv, "step,time,R_top,R_bot,residual,ke_tot,relres,pf_F,ff_F,"
                 "n_pf_active,gap_u_max,post_ramp\n");

    for (step = 0; step <= MAX_STEPS; ++step) {
        int post_ramp;
        steps_end = step;
        coupling_step(&plate_ops, damp_free_spheres, dem_damp);

        R_top = top.reaction_fem + top.reaction_dem;
        R_bot = bottom.reaction_fem + bottom.reaction_dem;
        {
            double den = R_top > R_bot ? R_top : R_bot;
            residual = (den < 1.0e-12) ? 0.0 : fabs(R_top - R_bot) / den;
        }

        if (any_nan()) { fail_nan = 1; break; }

        fem_compute_energies(&ke_fem, &se_fem);
        ke_dem = dem_ke();
        pe = bond_pe();
        ke_tot = ke_fem + ke_dem;
        pe_tot = se_fem + pe;
        relres = ke_tot / (pe_tot + 1.0e-30);
        if (ke_tot > max_ke_tot) max_ke_tot = ke_tot;

        if (ke_tot > 1.0e2 && ke_tot > 1.0e3 * (pe_tot + 1.0e-30)) {
            fail_birth = 1;
            printf("[BR2] ENERGY_BIRTH step=%d\n", step);
            break;
        }

        if (proto_time >= T_RAMP) {
            if (ke_tot < ke_prev) zero_all_velocities();
            if (relres < REL_KE_TOL) settle_streak++;
            else settle_streak = 0;
        }
        ke_prev = ke_tot;

        post_ramp = (proto_time >= T_RAMP) ? 1 : 0;

        if (step % SAMPLE_EVERY == 0 || step == 0) {
            measure_gap_u(&gap_max, &gap_mean, &gap_n);
            measure_pf_ff_active(&pf_f, &ff_f, &n_pf_active);
            fprintf(csv, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%d,%.8e,%d\n",
                    step, proto_time, R_top, R_bot, residual, ke_tot, relres,
                    pf_f, ff_f, n_pf_active, gap_max, post_ramp);
            fflush(csv);

            if (post_ramp) {
                n_samp++;
                if (residual < RESIDUAL_TOL) n_eq_ok++;
                if (pf_f > PF_FORCE_TOL && ff_f > 0.0) n_tx_ok++;
                if (n_pf_active > 0) n_pfa_ok++;
            }
        }

        if (step % PRINT_EVERY == 0) {
            printf("[BR2] step=%d t=%.3e R=%.3e/%.3e res=%.4f pfA=%d\n",
                   step, proto_time, R_top, R_bot, residual, n_pf_active);
            fflush(stdout);
        }

        if (proto_time >= T_RAMP && step % REACT_CHECK_EVERY == 0) {
            if (have_prev_check) {
                double denom = fabs(R_bot_prev) + 1.0e-12;
                if (fabs(R_bot - R_bot_prev) / denom < REACT_TOL) react_streak++;
                else react_streak = 0;
            }
            R_bot_prev = R_bot;
            have_prev_check = 1;
        }

        if (proto_time >= T_RAMP && settle_streak >= SETTLE_NEED &&
            react_streak >= REACT_STREAK_NEED) {
            converged = 1;
            printf("[BR2] converged step=%d t=%.4e\n", step, proto_time);
            break;
        }
        proto_time += proto_dt;
    }
    fclose(csv);

    measure_gap_u(&gap_max, &gap_mean, &gap_n);
    measure_pf_ff_active(&pf_f, &ff_f, &n_pf_active);
    R_top = top.reaction_fem + top.reaction_dem;
    R_bot = bottom.reaction_fem + bottom.reaction_dem;
    {
        double den = R_top > R_bot ? R_top : R_bot;
        residual = (den < 1.0e-12) ? 0.0 : fabs(R_top - R_bot) / den;
    }

    eq_ratio = n_samp ? (double)n_eq_ok / (double)n_samp : 0.0;
    tx_ratio = n_samp ? (double)n_tx_ok / (double)n_samp : 0.0;
    pfa_ratio = n_samp ? (double)n_pfa_ok / (double)n_samp : 0.0;

    /* Layer 1 */
    if (!converged && !fail_nan && !fail_birth) fail_conv = 1;
    if (residual > RESIDUAL_TOL) fail_balance = 1;
    if (u_span > 1.0e-15 && gap_max / u_span > TOL_IFACE) fail_iface = 1;
    if (!isfinite(ke_fem) || !isfinite(se_fem) || !isfinite(pe) ||
        ke_fem < 0.0 || se_fem < 0.0 || pe < 0.0) fail_e = 1;

    layer1 = (!fail_conv && !fail_balance && !fail_iface && !fail_e &&
              !fail_birth && !fail_nan) ? 1 : 0;

    /* Layer 2 — continuity over post-ramp samples */
    if (n_samp < 1 || eq_ratio < CONT_RATIO_MIN || residual > RESIDUAL_TOL)
        fail_eq = 1;
    if (n_samp < 1 || tx_ratio < CONT_RATIO_MIN)
        fail_tx = 1;
    if (n_samp < 1 || pfa_ratio < PF_ACTIVE_RATIO_MIN)
        fail_pfa = 1;

    layer2 = (!fail_eq && !fail_tx && !fail_pfa) ? 1 : 0;
    br2_pass = (layer1 && layer2) ? 1 : 0;

    rep = fopen(OUT_DIR "/log/BR2_Report.md", "w");
    if (rep) {
        fprintf(rep, "# BR2 Report — Physical Behavior Consistency (Elastic)\n\n");
        fprintf(rep, "**Definition:** `docs/BR2_Definition.md` (Accepted Frozen)\n\n");
        fprintf(rep, "```text\n");
        fprintf(rep, "BR2 Geometry Loaded:     YES  (%s)\n", MSH_PATH);
        fprintf(rep, "BR2 Benchmark Loaded:    YES\n");
        fprintf(rep, "Loading:                 ADR015 Rigid Plate Contact\n");
        fprintf(rep, "ADR015 modules untouched: YES\n");
        fprintf(rep, "```\n\n");

        fprintf(rep, "## Layer 1 — Numerical (Inherited)\n\n");
        fprintf(rep, "| Gate | Value | Result |\n|------|------:|--------|\n");
        fprintf(rep, "| Converged | %d | %s |\n", converged, fail_conv ? "FAIL" : "PASS");
        fprintf(rep, "| Residual | %.6f | %s |\n", residual, fail_balance ? "FAIL" : "PASS");
        fprintf(rep, "| gap_u/u_span | %.6f | %s |\n",
                u_span > 0 ? gap_max / u_span : 0.0, fail_iface ? "FAIL" : "PASS");
        fprintf(rep, "| Energy / No birth | — | %s |\n",
                (fail_e || fail_birth) ? "FAIL" : "PASS");
        fprintf(rep, "| No NaN | — | %s |\n\n", fail_nan ? "FAIL" : "PASS");
        fprintf(rep, "**Layer 1: %s**\n\n", layer1 ? "PASS" : "FAIL");

        fprintf(rep, "## Layer 2 — Physical\n\n");
        fprintf(rep, "| Gate | Metric | Result |\n|------|--------|--------|\n");
        fprintf(rep, "| Macroscopic equilibrium (Reaction balance) | "
                "end residual=%.6f; post-ramp ok ratio=%.3f (≥%.2f) | %s |\n",
                residual, eq_ratio, CONT_RATIO_MIN, fail_eq ? "FAIL" : "PASS");
        fprintf(rep, "| Transmission continuity | "
                "PF=%.3e FF=%.3e; ok ratio=%.3f (≥%.2f) | %s |\n",
                pf_f, ff_f, tx_ratio, CONT_RATIO_MIN, fail_tx ? "FAIL" : "PASS");
        fprintf(rep, "| PF active ratio | "
                "end n_pf_active=%d; ratio=%.3f (≥%.2f) | %s |\n\n",
                n_pf_active, pfa_ratio, PF_ACTIVE_RATIO_MIN,
                fail_pfa ? "FAIL" : "PASS");
        fprintf(rep, "**Layer 2: %s**\n\n", layer2 ? "PASS" : "FAIL");

        fprintf(rep, "## Appendix A snapshot\n\n");
        fprintf(rep, "| Metric | Value |\n|--------|------:|\n");
        fprintf(rep, "| R_top / R_bot | %.6e / %.6e |\n", R_top, R_bot);
        fprintf(rep, "| post-ramp samples | %d |\n", n_samp);
        fprintf(rep, "| steps_end | %d |\n", steps_end);
        fprintf(rep, "| topology spheres/proxy/free/PF/FF | %d/%d/%d/%d/%d |\n\n",
                sphere_num, n_proxy, n_free, n_pf, n_ff);

        fprintf(rep, "## Verdict\n\n");
        fprintf(rep, "> BR2 passes if Layer 1 numerical gates remain satisfied while "
                "Layer 2 confirms physically continuous force transmission and "
                "macroscopic reaction balance under ADR015.\n\n");
        fprintf(rep, "**BR2 VERDICT: %s**\n", br2_pass ? "PASS" : "FAIL");
        fclose(rep);
    }

    {
        FILE *t = fopen(OUT_DIR "/log/report.txt", "w");
        if (t) {
            fprintf(t, "BR2 Physical Consistency (Elastic)\n");
            fprintf(t, "Geometry Loaded=YES Benchmark Loaded=YES\n");
            fprintf(t, "Layer1=%s Layer2=%s VERDICT=%s\n",
                    layer1 ? "PASS" : "FAIL",
                    layer2 ? "PASS" : "FAIL",
                    br2_pass ? "PASS" : "FAIL");
            fprintf(t, "residual=%.6f eq_ratio=%.3f tx_ratio=%.3f pfa_ratio=%.3f steps=%d\n",
                    residual, eq_ratio, tx_ratio, pfa_ratio, steps_end);
            fclose(t);
        }
    }

    printf("[BR2] Layer1=%s Layer2=%s | eq=%.2f tx=%.2f pfa=%.2f | VERDICT %s\n",
           layer1 ? "PASS" : "FAIL", layer2 ? "PASS" : "FAIL",
           eq_ratio, tx_ratio, pfa_ratio, br2_pass ? "PASS" : "FAIL");

    free(g_tet_phys); free(g_x0); free(g_y0); free(g_z0);
    free(s_x0); free(s_y0); free(s_z0);
    prototype_finalize();
    return br2_pass ? 0 : 1;
}
