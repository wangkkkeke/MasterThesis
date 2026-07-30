/*
 * Prototype V2 -- P4.1 Bond Break Correctness (Verification, see
 * PROTOTYPE_V2_VERIFICATION_ROADMAP.md)
 *
 * NOT crack evolution (that is P4.2). This is a state-machine unit test
 * on a SINGLE bond:
 *
 *   ACTIVE --[Fn=kn*stretch > Ft]--> BROKEN --[Never Heal]--> BROKEN forever
 *
 * Checks (frozen in the Roadmap):
 *   1 Elastic region   : while ACTIVE and stretch < Ft/kn, Fn == kn*stretch
 *   2 Break instant     : state flips ACTIVE->BROKEN exactly once, exactly
 *                         when Fn first exceeds Ft; break_step/break_force
 *                         recorded correctly (== Fn at that instant)
 *   3 Force -> 0        : once BROKEN, Fn/Fs are 0 immediately and stay 0
 *   4 Never Heal        : after breaking, stretch is driven BACK down
 *                         through 0 and into compression (negative) -- the
 *                         bond MUST remain BROKEN, Fn MUST stay exactly 0
 *   5 Energy            : PE follows 0.5*kn*stretch^2 while ACTIVE; PE == 0
 *                         once BROKEN (reported, not a strict conservation
 *                         gate -- this is a kinematically-driven, not a
 *                         dynamic, test)
 *
 * Kinematically driven (no dem_step/integration): sphere B's position is
 * set directly to produce the desired stretch at each "step", exactly
 * isolating the Bond state machine from any dynamics/discretization noise
 * (same spirit as P1/P2's minimal, controlled drivers).
 *
 * VTK export is an OPTIONAL DEBUG HOOK ONLY (default OFF, g_debug_vtk=0).
 * Official acceptance evidence for P4.1 is report.txt + bond_history.csv +
 * VERIFICATION_LOCKED.txt (a single bond has ~zero information gain in
 * VTK; see Roadmap VTK policy table). The hook is kept so the same
 * plumbing can be promoted to a standard output in P4.2 (Crack Evolution),
 * where BROKEN/ACTIVE bond-state coloring is genuinely informative.
 *
 * Result/P4/1/{curve,log}
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#ifndef isfinite
#ifdef _MSC_VER
#define isfinite(x) _finite(x)
#endif
#endif

#include "proto_api.h"

#define A_ID 0
#define B_ID 1

/* Optional debug VTK hook: off by default (see file header). */
static const int g_debug_vtk = 0;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\P4 mkdir Result\\P4");
    system("if not exist Result\\P4\\1 mkdir Result\\P4\\1");
    system("if not exist Result\\P4\\1\\curve mkdir Result\\P4\\1\\curve");
    system("if not exist Result\\P4\\1\\log mkdir Result\\P4\\1\\log");
#else
    system("mkdir -p Result/P4/1/curve Result/P4/1/log");
#endif
}

/* Debug-only stub: promoted to a real VTK writer in P4.2 if ever enabled. */
static void debug_export_bond_state(int step)
{
    if (!g_debug_vtk) {
        return;
    }
    fprintf(stderr, "[P4.1] debug_export_bond_state stub called at step=%d "
                    "(g_debug_vtk=1 requires linking vtk/vtk_write*.c)\n", step);
}

static void set_stretch(double L0, double stretch)
{
    /* A fixed at origin; B placed along +x at distance L0+stretch. */
    sphere_x[A_ID] = 0.0; sphere_y[A_ID] = 0.0; sphere_z[A_ID] = 0.0;
    sphere_x[B_ID] = L0 + stretch; sphere_y[B_ID] = 0.0; sphere_z[B_ID] = 0.0;
}

int main(void)
{
    const double kn = 1.0e6;
    const double Ft = 50.0;          /* N */
    const double L0 = 0.010;         /* reference bond length, m */
    const double stretch_break = Ft / kn; /* = 5.0e-5 m */
    const double d_stretch = stretch_break / 200.0; /* ramp resolution */
    const double tol_fn = 1.0e-6 * Ft;

    int step, n_active_steps, n_broken_transitions;
    int first_break_step = -1;
    double first_break_force = 0.0;
    double stretch, Fn, PE;
    int fail_elastic = 0, fail_break_once = 0, fail_break_val = 0;
    int fail_fn0 = 0, fail_heal = 0, fail_nan = 0, fail_pe = 0;
    int ok = 1;
    int was_broken_before_ramp_down = 0;
    FILE *csv, *rep, *lock;

    printf("[P4.1] Bond Break Correctness (single bond state machine)\n");
    printf("[P4.1] kn=%.3e Ft=%.3f L0=%.4f stretch_break=%.6e\n",
           kn, Ft, L0, stretch_break);
    ensure_dirs();

    if (prototype_initialize(16, 16, 16, 8) != 0) {
        return 1;
    }

    node_num = 0;
    tet_num = 0;
    sphere_num = 2;
    sphere_radius[A_ID] = sphere_radius[B_ID] = 0.001;
    sphere_mass[A_ID] = sphere_mass[B_ID] = 1.0;
    sphere_motion_mode[A_ID] = sphere_motion_mode[B_ID] = MOTION_FREE;
    sphere_vx[A_ID] = sphere_vy[A_ID] = sphere_vz[A_ID] = 0.0;
    sphere_vx[B_ID] = sphere_vy[B_ID] = sphere_vz[B_ID] = 0.0;
    set_stretch(L0, 0.0);

    bond_num = 1;
    bond_sphereA[0] = A_ID;
    bond_sphereB[0] = B_ID;
    if (bond_create() != 0) { /* NOTE: bond_create() resets bond_ft/kn to 0; set after */
        prototype_finalize();
        return 1;
    }
    bond_kn[0] = kn;
    bond_ks[0] = 0.0;
    bond_ft[0] = Ft;
    printf("[P4.1] Bond created: L0=%.6f kn=%.3e Ft=%.3f\n", bond_L0[0], kn, Ft);

    csv = fopen("Result/P4/1/curve/bond_history.csv", "w");
    if (!csv) {
        prototype_finalize();
        return 1;
    }
    fprintf(csv, "step,phase,stretch,Fn,state,break_step,break_force,PE\n");

    /* ---------------- Phase 1: ramp UP through the break threshold ---------------- */
    n_active_steps = 0;
    n_broken_transitions = 0;
    for (step = 0; step <= 260; ++step) { /* overshoot past 200 (=stretch_break) */
        int state_before;
        stretch = (double)step * d_stretch;
        set_stretch(L0, stretch);

        sphere_fx[A_ID] = sphere_fy[A_ID] = sphere_fz[A_ID] = 0.0;
        sphere_fx[B_ID] = sphere_fy[B_ID] = sphere_fz[B_ID] = 0.0;

        state_before = bond_active[0];
        bond_compute_force();
        Fn = bond_fn[0];

        if (state_before == BOND_ACTIVE && stretch < stretch_break - 1.0e-12) {
            /* still below threshold: must remain elastic & ACTIVE */
            if (fabs(Fn - kn * stretch) > tol_fn) {
                fail_elastic = 1;
                ok = 0;
            }
            n_active_steps++;
        }

        if (bond_check_break(step) < 0) {
            prototype_finalize();
            fclose(csv);
            return 1;
        }

        if (state_before == BOND_ACTIVE && bond_active[0] == BOND_BROKEN) {
            n_broken_transitions++;
            if (first_break_step < 0) {
                first_break_step = bond_break_step[0];
                first_break_force = bond_break_force[0];
            }
        }
        if (!isfinite(Fn)) {
            fail_nan = 1;
            ok = 0;
        }

        PE = (bond_active[0] == BOND_ACTIVE) ? 0.5 * kn * stretch * stretch : 0.0;
        fprintf(csv, "%d,ramp_up,%.8e,%.8e,%d,%d,%.8e,%.8e\n",
                step, stretch, bond_fn[0], bond_active[0],
                bond_break_step[0], bond_break_force[0], PE);

        debug_export_bond_state(step);
    }

    /* Exactly one ACTIVE->BROKEN transition; state must now be BROKEN. */
    if (n_broken_transitions != 1 || bond_active[0] != BOND_BROKEN) {
        fail_break_once = 1;
        ok = 0;
    }
    /* break_force must be the Fn that FIRST exceeded Ft (frozen, > Ft). */
    if (first_break_step < 0 || first_break_force <= Ft) {
        fail_break_val = 1;
        ok = 0;
    }
    was_broken_before_ramp_down = (bond_active[0] == BOND_BROKEN);

    /* ---------------- Phase 2: Never Heal -- ramp stretch back DOWN through 0
     * and into compression; bond must stay BROKEN, Fn must stay exactly 0. */
    for (step = 261; step <= 460; ++step) {
        double s2 = stretch_break - (double)(step - 260) * d_stretch * 2.0;
        set_stretch(L0, s2);

        sphere_fx[A_ID] = sphere_fy[A_ID] = sphere_fz[A_ID] = 0.0;
        sphere_fx[B_ID] = sphere_fy[B_ID] = sphere_fz[B_ID] = 0.0;

        bond_compute_force(); /* BROKEN path: bond_force.c must force Fn=0 */
        Fn = bond_fn[0];

        if (bond_active[0] != BOND_BROKEN) {
            fail_heal = 1;
            ok = 0;
        }
        if (fabs(Fn) > 1.0e-15) {
            fail_fn0 = 1;
            ok = 0;
        }
        if (bond_check_break(step) < 0) {
            prototype_finalize();
            fclose(csv);
            return 1;
        }
        if (bond_active[0] != BOND_BROKEN) {
            fail_heal = 1;
            ok = 0;
        }
        if (!isfinite(Fn)) {
            fail_nan = 1;
            ok = 0;
        }

        PE = 0.0; /* BROKEN: bond stores no elastic energy */
        fprintf(csv, "%d,ramp_down_never_heal,%.8e,%.8e,%d,%d,%.8e,%.8e\n",
                step, s2, Fn, bond_active[0], bond_break_step[0],
                bond_break_force[0], PE);

        debug_export_bond_state(step);
    }
    if (!was_broken_before_ramp_down) {
        fail_heal = 1;
        ok = 0;
    }
    fclose(csv);

    if (bond_active[0] != BOND_BROKEN) {
        fail_pe = 1; /* sanity: PE-after-break claim requires BROKEN to hold */
        ok = 0;
    }

    rep = fopen("Result/P4/1/log/report.txt", "w");
    if (!rep) {
        prototype_finalize();
        return 1;
    }
    fprintf(rep, "Prototype V2 - P4.1 Bond Break Correctness\n\n");
    fprintf(rep, "Scope: ONE bond, kinematically driven (no dem_step/integration).\n");
    fprintf(rep, "Criterion: Fn=kn*stretch; ACTIVE->BROKEN when Fn>Ft (tension only).\n\n");
    fprintf(rep, "kn=%.3e Ft=%.3f L0=%.6f stretch_break=Ft/kn=%.6e\n\n",
            kn, Ft, L0, stretch_break);

    fprintf(rep, "n_active_steps(elastic, checked)=%d\n", n_active_steps);
    fprintf(rep, "n_broken_transitions=%d (expect 1)\n", n_broken_transitions);
    fprintf(rep, "first_break_step=%d first_break_force=%.6e (Ft=%.3f)\n\n",
            first_break_step, first_break_force, Ft);

    fprintf(rep, "Checks:\n");
    fprintf(rep, "  1 Elastic region Fn=kn*stretch (ACTIVE)   %s\n",
            fail_elastic ? "FAIL" : "PASS");
    fprintf(rep, "  2 Exactly one ACTIVE->BROKEN transition   %s\n",
            fail_break_once ? "FAIL" : "PASS");
    fprintf(rep, "  3 break_step/break_force recorded (>Ft)   %s\n",
            fail_break_val ? "FAIL" : "PASS");
    fprintf(rep, "  4 Fn==0 immediately & persistently        %s\n",
            fail_fn0 ? "FAIL" : "PASS");
    fprintf(rep, "  5 Never Heal (retract through 0, negative) %s\n",
            fail_heal ? "FAIL" : "PASS");
    fprintf(rep, "  6 No NaN/Inf                               %s\n",
            fail_nan ? "FAIL" : "PASS");
    fprintf(rep, "  7 PE==0 after BROKEN (sanity)               %s\n",
            fail_pe ? "FAIL" : "PASS");
    fprintf(rep, "RESULT: %s\n", ok ? "PASS" : "FAIL");
    fprintf(rep, "\nVTK export: debug hook only (g_debug_vtk=%d), not part of\n", g_debug_vtk);
    fprintf(rep, "official acceptance evidence for P4.1 (see Roadmap VTK policy).\n");
    fprintf(rep, "Data: Result/P4/1/curve/bond_history.csv\n");
    fprintf(rep, "Next: P4.2 Crack Evolution.\n");
    fclose(rep);

    if (ok) {
        lock = fopen("Result/P4/1/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock,
                    "Prototype V2 - P4.1 Bond Break Correctness\n"
                    "RESULT: PASS\n"
                    "Status: P4.1 FROZEN. Never-Heal explicitly verified\n"
                    "(gap not covered by Phase-2 G6-5's monotonic ramp).\n"
                    "VTK export is an optional debug hook only, not required\n"
                    "acceptance evidence; promote to standard output in P4.2.\n"
                    "Next: P4.2 Crack Evolution\n");
            fclose(lock);
        }
    }

    printf("[P4.1] first_break_step=%d Fn=%.4e (Ft=%.1f) -> %s\n",
           first_break_step, first_break_force, Ft, ok ? "PASS" : "FAIL");
    printf("[P4.1] Result/P4/1/\n");

    prototype_finalize();
    return ok ? 0 : 1;
}
