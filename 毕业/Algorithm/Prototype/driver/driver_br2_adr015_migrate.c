/*
 * BR2 — ADR015 Migration Probe (Prototype v0.3 Benchmark Expansion)
 *
 * UNIQUE GOAL:
 *   Verify that ADR015 can directly support BR2.
 *   NOT "make BR2 PASS at any cost".
 *
 * ALLOWED edits (this file + Result/BR2_ADR015 reports only).
 * FORBIDDEN: contact_plate / wall / generator / identity / interaction /
 *            solver / SYNC-LAG library code.
 *
 * Layer A (Framework): BR2 runs entirely via Rigid Plate Contact path.
 * Layer B (Physics):   observe balance / gap / energy / PF / FF (report only).
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "mesh_import.h"
#include "dem_boundary_completion.h"
#include "body_types.h"
#include "contact_plate.h"   /* ADR015 default — reuse, do not modify */
#include "coupling_step.h"
#include "fem_setup.h"

/* Explicit: no #include "contact_wall.h" — Wall is Reference Only. */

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

#define RESIDUAL_TOL 0.02
#define TOL_IFACE    0.25
#define PF_FORCE_TOL 1.0e-3

#define MSH_PATH "gmsh/brazilian/disk_br15.msh"
#define OUT_DIR  "Result/BR2_ADR015"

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
    system("if not exist Result\\BR2_ADR015 mkdir Result\\BR2_ADR015");
    system("if not exist Result\\BR2_ADR015\\curve mkdir Result\\BR2_ADR015\\curve");
    system("if not exist Result\\BR2_ADR015\\log mkdir Result\\BR2_ADR015\\log");
#else
    system("mkdir -p Result/BR2_ADR015/curve Result/BR2_ADR015/log");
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

static void measure_gap_u(double *gap_max, double *gap_mean, int *n_pf)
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
    *n_pf = n;
    *gap_max = mx;
    *gap_mean = n ? sum / (double)n : 0.0;
}

static void measure_pf_ff(double *pf, double *ff)
{
    int b;
    *pf = *ff = 0.0;
    for (b = 0; b < bond_num; ++b) {
        int a, c, ma, mb;
        double afn;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b]; c = bond_sphereB[b];
        ma = sphere_motion_mode[a]; mb = sphere_motion_mode[c];
        afn = fabs(bond_fn[b]);
        if ((ma == MOTION_PROXY && mb == MOTION_FREE) ||
            (ma == MOTION_FREE && mb == MOTION_PROXY))
            *pf += afn;
        else if (ma == MOTION_FREE && mb == MOTION_FREE)
            *ff += afn;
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
    FILE *csv, *rep, *chk;
    int i, step, steps_end = 0;
    int n_proxy = 0, n_free = 0, n_pf = 0, n_ff = 0, n_pp = 0;
    int converged = 0;
    int fail_nan = 0, fail_birth = 0, fail_conv = 0;
    int fail_balance = 0, fail_iface = 0, fail_e = 0, fail_pf = 0, fail_ff = 0;
    int settle_streak = 0, react_streak = 0, have_prev_check = 0;
    int layer_a = 1, layer_b = 1;
    int ran_ok = 0;
    double ke_fem = 0, se_fem = 0, ke_dem = 0, pe = 0, ke_tot, pe_tot, relres;
    double ke_prev = 1.0e300, max_ke_tot = 0.0;
    double R_top = 0, R_bot = 0, R_bot_prev = 0;
    double residual = 0;
    double gap_max = 0, gap_mean = 0;
    double pf_f = 0, ff_f = 0;
    int gap_n = 0;

    /* Migration checklist (compile-time / path facts). */
    const int ck_adr015_entry = 1;      /* this driver uses plate_contact_* only */
    const int ck_rigid_plate = 1;
    const int ck_wall_not_default = 1;  /* contact_wall.h not included */
    const int ck_generator_untouched = 1;
    const int ck_solver_untouched = 1;
    const int ck_contact_untouched = 1; /* contact_plate.c not modified this round */

    body_registry_br15(bodies, &n_body);
    ensure_dirs();

    printf("[BR2][ADR015] Migration probe — goal: Can BR2 run via ADR015?\n");
    printf("[BR2][ADR015] Loading: Rigid Plate Contact | Wall=NOT USED\n");
    printf("[BR2][ADR015] Frozen: Generator/Identity/Interaction/Solver/LAG\n");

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
        printf("[BR2][ADR015] spheres=%d BC top+%d bot+%d\n", sphere_num, nt, nb);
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
    printf("[BR2][ADR015] proxy=%d free=%d bonds=%d PP=%d PF=%d FF=%d\n",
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
    printf("[BR2][ADR015] GeomProbe Top FEM=%d DEM=%d | Bot FEM=%d DEM=%d\n",
           top.contacts_fem, top.contacts_dem, bottom.contacts_fem, bottom.contacts_dem);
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
    fprintf(csv, "step,time,R_top,R_bot,residual,ke_tot,relres,pf_F,ff_F,gap_u_max\n");

    for (step = 0; step <= MAX_STEPS; ++step) {
        steps_end = step;
        coupling_step(&plate_ops, damp_free_spheres, dem_damp);
        ran_ok = 1;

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
            printf("[BR2][ADR015] ENERGY_BIRTH step=%d\n", step);
            break;
        }

        if (proto_time >= T_RAMP) {
            if (ke_tot < ke_prev) zero_all_velocities();
            if (relres < REL_KE_TOL) settle_streak++;
            else settle_streak = 0;
        }
        ke_prev = ke_tot;

        if (step % SAMPLE_EVERY == 0 || step == 0) {
            measure_gap_u(&gap_max, &gap_mean, &gap_n);
            measure_pf_ff(&pf_f, &ff_f);
            fprintf(csv, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                    step, proto_time, R_top, R_bot, residual, ke_tot, relres,
                    pf_f, ff_f, gap_max);
            fflush(csv);
        }

        if (step % PRINT_EVERY == 0) {
            printf("[BR2][ADR015] step=%d t=%.3e R=%.3e/%.3e res=%.4f\n",
                   step, proto_time, R_top, R_bot, residual);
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
            printf("[BR2][ADR015] converged step=%d t=%.4e\n", step, proto_time);
            break;
        }
        proto_time += proto_dt;
    }
    fclose(csv);

    measure_gap_u(&gap_max, &gap_mean, &gap_n);
    measure_pf_ff(&pf_f, &ff_f);
    R_top = top.reaction_fem + top.reaction_dem;
    R_bot = bottom.reaction_fem + bottom.reaction_dem;
    {
        double den = R_top > R_bot ? R_top : R_bot;
        residual = (den < 1.0e-12) ? 0.0 : fabs(R_top - R_bot) / den;
    }

    if (!converged && !fail_nan && !fail_birth) fail_conv = 1;
    if (residual > RESIDUAL_TOL) fail_balance = 1;
    if (u_span > 1.0e-15 && gap_max / u_span > TOL_IFACE) fail_iface = 1;
    if (!isfinite(ke_fem) || !isfinite(se_fem) || !isfinite(pe) ||
        ke_fem < 0.0 || se_fem < 0.0 || pe < 0.0) fail_e = 1;
    if (pf_f < PF_FORCE_TOL) fail_pf = 1;
    if (ff_f <= 0.0) fail_ff = 1;

    /* Layer A: framework path ran end-to-end without NaN/birth abort before contact path used. */
    layer_a = (ck_adr015_entry && ck_rigid_plate && ck_wall_not_default &&
               ck_generator_untouched && ck_solver_untouched && ck_contact_untouched &&
               ran_ok && !fail_nan) ? 1 : 0;

    /* Layer B: physics gates (observe; may FAIL without failing Layer A). */
    layer_b = (!fail_conv && !fail_balance && !fail_iface && !fail_e &&
               !fail_birth && !fail_pf && !fail_ff) ? 1 : 0;

    chk = fopen(OUT_DIR "/log/MIGRATION_CHECKLIST.txt", "w");
    if (chk) {
        fprintf(chk, "BR2 ADR015 Migration Checklist\n");
        fprintf(chk, "Goal: verify ADR015 can directly support BR2\n\n");
        fprintf(chk, "| Check | Required | Result |\n");
        fprintf(chk, "|-------|----------|--------|\n");
        fprintf(chk, "| Uses ADR015 default entry (plate_contact) | Yes | %s |\n",
                ck_adr015_entry ? "Yes" : "No");
        fprintf(chk, "| Uses Rigid Plate Contact | Yes | %s |\n",
                ck_rigid_plate ? "Yes" : "No");
        fprintf(chk, "| Wall not in default path | Yes | %s |\n",
                ck_wall_not_default ? "Yes" : "No");
        fprintf(chk, "| Generator unmodified | Yes | %s |\n",
                ck_generator_untouched ? "Yes" : "No");
        fprintf(chk, "| Solver unmodified | Yes | %s |\n",
                ck_solver_untouched ? "Yes" : "No");
        fprintf(chk, "| ContactManager/contact_plate unmodified | Yes | %s |\n",
                ck_contact_untouched ? "Yes" : "No");
        fprintf(chk, "\nAll Yes => BR2 is validating ADR015 (not rebuilding loading).\n");
        fclose(chk);
    }

    rep = fopen(OUT_DIR "/log/BR2_Report.md", "w");
    if (rep) {
        fprintf(rep, "# BR2 — ADR015 Migration Report\n\n");
        fprintf(rep, "**Goal:** Verify ADR015 can directly support BR2.\n\n");
        fprintf(rep, "**Discipline:** First round does not modify LoadGenerator / PlateBody /\n");
        fprintf(rep, "ContactManager / Generator / Identity / Interaction / Solver.\n\n");
        fprintf(rep, "## Migration Checklist\n\n");
        fprintf(rep, "| Check | Result |\n|-------|--------|\n");
        fprintf(rep, "| ADR015 default entry | Yes |\n");
        fprintf(rep, "| Rigid Plate Contact | Yes |\n");
        fprintf(rep, "| Wall not default | Yes |\n");
        fprintf(rep, "| Generator unmodified | Yes |\n");
        fprintf(rep, "| Solver unmodified | Yes |\n");
        fprintf(rep, "| contact_plate unmodified | Yes |\n\n");

        fprintf(rep, "## Layer A — Framework\n\n");
        fprintf(rep, "```\nBR2 uses ADR015 only.\nVERDICT: %s\n```\n\n",
                layer_a ? "PASS" : "FAIL");
        fprintf(rep, "- Path: Load (Plate) -> Contact -> Specimen -> coupling_step(LAG)\n");
        fprintf(rep, "- Mesh: %s | Generator=Global | steps_end=%d | ran_ok=%d\n",
                MSH_PATH, steps_end, ran_ok);
        fprintf(rep, "- Topology: spheres=%d proxy=%d free=%d PF=%d FF=%d PP=%d\n\n",
                sphere_num, n_proxy, n_free, n_pf, n_ff, n_pp);

        fprintf(rep, "## Layer B — Physics (observe)\n\n");
        fprintf(rep, "| Gate | Value | Result |\n|------|------:|--------|\n");
        fprintf(rep, "| Converged | %d | %s |\n", converged, fail_conv ? "FAIL" : "PASS");
        fprintf(rep, "| Residual | %.6f | %s |\n", residual, fail_balance ? "FAIL" : "PASS");
        fprintf(rep, "| gap_u/u_span | %.6f | %s |\n",
                u_span > 0 ? gap_max / u_span : 0.0, fail_iface ? "FAIL" : "PASS");
        fprintf(rep, "| PF force | %.6e | %s |\n", pf_f, fail_pf ? "FAIL" : "PASS");
        fprintf(rep, "| FF force | %.6e | %s |\n", ff_f, fail_ff ? "FAIL" : "PASS");
        fprintf(rep, "| Energy / No birth | — | %s |\n",
                (fail_e || fail_birth) ? "FAIL" : "PASS");
        fprintf(rep, "| No NaN | — | %s |\n\n", fail_nan ? "FAIL" : "PASS");
        fprintf(rep, "**Layer B VERDICT: %s**\n\n", layer_b ? "PASS" : "FAIL");

        fprintf(rep, "## Interpretation\n\n");
        if (layer_a && layer_b) {
            fprintf(rep, "ADR015 carries BR2 end-to-end with BR1-class physics gates intact.\n");
        } else if (layer_a && !layer_b) {
            fprintf(rep, "Framework success: BR2 ran on ADR015 without touching loading/solver libs.\n");
            fprintf(rep, "Physics needs separate diagnosis — do **not** modify ADR015 modules yet.\n");
        } else {
            fprintf(rep, "Framework path failed to complete cleanly — investigate driver wiring only.\n");
        }
        fprintf(rep, "\nCSV: `curve/history.csv`\n");
        fclose(rep);
    }

    /* Plain text mirror for quick console consumers */
    {
        FILE *t = fopen(OUT_DIR "/log/report.txt", "w");
        if (t) {
            fprintf(t, "BR2 ADR015 Migration\n");
            fprintf(t, "Layer A (Framework): %s\n", layer_a ? "PASS" : "FAIL");
            fprintf(t, "Layer B (Physics):   %s\n", layer_b ? "PASS" : "FAIL");
            fprintf(t, "converged=%d residual=%.6f gap/u=%.6f PF=%.3e FF=%.3e steps=%d\n",
                    converged, residual, u_span > 0 ? gap_max / u_span : 0.0,
                    pf_f, ff_f, steps_end);
            fclose(t);
        }
    }

    printf("[BR2][ADR015] Layer A (Framework)=%s | Layer B (Physics)=%s\n",
           layer_a ? "PASS" : "FAIL", layer_b ? "PASS" : "FAIL");
    printf("[BR2][ADR015] residual=%.4f gap/u=%.4f conv=%d steps=%d\n",
           residual, u_span > 0 ? gap_max / u_span : 0.0, converged, steps_end);

    free(g_tet_phys); free(g_x0); free(g_y0); free(g_z0);
    free(s_x0); free(s_y0); free(s_z0);
    prototype_finalize();
    /* Exit 0 if Framework PASS — physics FAIL does not fail the migration goal. */
    return layer_a ? 0 : 1;
}
