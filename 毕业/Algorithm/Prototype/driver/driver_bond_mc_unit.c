/*
 * Bond-level verification for BOND_MECH_SPRING_MC.
 *
 * VERIFICATION-ONLY strengths (NOT macro-calibrated material):
 *   ft=1 MPa, c=2 MPa, phi=30 deg
 *
 * Does NOT run Brazilian. Default CS path untouched.
 * Force law not exercised here — inject Fn/Fs into SoA then call break check.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include "proto_api.h"
#include "bond_mc.h"
#include "pp_state_policy.h"
#include "pp_contact_table.h"

/* verification-only — do not reuse as Brazilian material */
#define MC_VT_FT   1.0e6
#define MC_VT_C    2.0e6
#define MC_VT_PHI  30.0
#define MC_R       2.0e-3

static int g_fail = 0;

static void expect(const char *name, int cond)
{
    if (cond) {
        printf("  PASS  %s\n", name);
    } else {
        printf("  FAIL  %s\n", name);
        g_fail++;
    }
}

static double Ab(void)
{
    return M_PI * MC_R * MC_R;
}

static double tau_max_of(double sigma_n)
{
    return MC_VT_C - sigma_n * tan(MC_VT_PHI * M_PI / 180.0);
}

static void reset_bond(void)
{
    bond_active[0] = BOND_ACTIVE;
    bond_fn[0] = 0.0;
    bond_fs[0] = 0.0;
    bond_break_step[0] = -1;
    bond_break_force[0] = 0.0;
    bond_break_mode[0] = BOND_BREAK_MODE_NONE;
    bond_ft[0] = MC_VT_FT;
    bond_c[0] = MC_VT_C;
    bond_phi[0] = MC_VT_PHI;
    bond_Rb[0] = MC_R;
    bond_A[0] = Ab();
}

static void run_case(const char *name, double Fn, double Fs,
                     int expect_broken, int expect_mode, double expect_bf)
{
    int n;
    reset_bond();
    bond_fn[0] = Fn;
    bond_fs[0] = Fs;
    n = bond_check_break(1);
    (void)n;
    expect(name,
           (expect_broken
                ? (bond_active[0] == BOND_BROKEN &&
                   bond_break_mode[0] == expect_mode &&
                   fabs(bond_break_force[0] - expect_bf) < 1e-6 * (1.0 + fabs(expect_bf)) &&
                   bond_fn[0] == 0.0 && bond_fs[0] == 0.0 &&
                   (int)bond_active[0] == 2)
                : (bond_active[0] == BOND_ACTIVE &&
                   bond_break_mode[0] == BOND_BREAK_MODE_NONE)));
}

int main(void)
{
    double A = Ab();
    double sn, tm, Fn, Fs;

    printf("=== BOND_MECH_SPRING_MC unit tests ===\n");
    printf("VERIFICATION-ONLY: ft=%.3e Pa c=%.3e Pa phi=%.1f deg  "
           "(NOT macro-calibrated; NOT Ft*=184.4 N)\n",
           MC_VT_FT, MC_VT_C, MC_VT_PHI);

    if (prototype_initialize(4, 4, 4, 4) != 0) {
        fprintf(stderr, "init failed\n");
        return 2;
    }

    sphere_num = 2;
    sphere_radius[0] = MC_R;
    sphere_radius[1] = MC_R;
    sphere_x[0] = 0.0;
    sphere_y[0] = 0.0;
    sphere_z[0] = 0.0;
    sphere_x[1] = 2.0 * MC_R;
    sphere_y[1] = 0.0;
    sphere_z[1] = 0.0;
    sphere_motion_mode[0] = MOTION_FREE;
    sphere_motion_mode[1] = MOTION_FREE;

    bond_num = 1;
    bond_sphereA[0] = 0;
    bond_sphereB[0] = 1;
    bond_kn[0] = 1.0e8;
    bond_ks[0] = 1.0e8;
    bond_L0[0] = 2.0 * MC_R;
    bond_rx0[0] = 2.0 * MC_R;
    bond_ry0[0] = 0.0;
    bond_rz0[0] = 0.0;

    proto_bond_mech_law = BOND_MECH_SPRING_MC;
    if (bond_mc_fill_area(0) != 0) {
        fprintf(stderr, "fill area failed\n");
        return 2;
    }
    bond_mc_set_strength_all(MC_VT_FT, MC_VT_C, MC_VT_PHI);
    expect("A_b = pi*R^2", fabs(bond_A[0] - A) < 1e-18);

    /* 1 pure tension below */
    run_case("pure tension sigma_n < ft -> alive",
             0.9 * MC_VT_FT * A, 0.0, 0, 0, 0.0);

    /* 2 pure tension above */
    Fn = 1.1 * MC_VT_FT * A;
    run_case("pure tension sigma_n > ft -> T",
             Fn, 0.0, 1, BOND_BREAK_MODE_T, Fn);

    /* 3 pure compression: large |Fn|, no shear */
    run_case("pure compression no ft break",
             -10.0 * MC_VT_FT * A, 0.0, 0, 0, 0.0);

    /* 4 pure shear under compression */
    sn = -1.0e6; /* 1 MPa compression */
    tm = tau_max_of(sn);
    Fn = sn * A;
    Fs = 1.05 * tm * A;
    run_case("shear under compression tau > tau_max -> S",
             Fn, Fs, 1, BOND_BREAK_MODE_S, Fs);

    /* 5 larger compression raises tau_max: same Fs that broke at -1MPa
       should survive at -5 MPa */
    {
        double sn1 = -1.0e6, sn2 = -5.0e6;
        double tm1 = tau_max_of(sn1);
        double Fs_mid = 1.02 * tm1 * A; /* breaks at sn1 */
        reset_bond();
        bond_fn[0] = sn1 * A;
        bond_fs[0] = Fs_mid;
        bond_check_break(1);
        expect("ref: Fs breaks at mild compression",
               bond_active[0] == BOND_BROKEN);
        reset_bond();
        bond_fn[0] = sn2 * A;
        bond_fs[0] = Fs_mid;
        bond_check_break(1);
        expect("same Fs alive under larger compression (tau_max up)",
               bond_active[0] == BOND_ACTIVE);
        (void)tm1;
    }

    /* 6 tension + shear: tensile alone */
    Fn = 1.2 * MC_VT_FT * A;
    Fs = 0.1 * MC_VT_C * A; /* small shear, still may be under tau_max */
    run_case("tension+shear tensile exceed -> T or TS",
             Fn, Fs, 1, BOND_BREAK_MODE_T, Fn);
    /* if shear also exceeds, mode becomes TS — recompute */
    {
        sn = 1.2 * MC_VT_FT;
        tm = tau_max_of(sn);
        Fs = (tm > 0.0 ? 1.1 * tm : 1.0) * A;
        Fn = sn * A;
        reset_bond();
        bond_fn[0] = Fn;
        bond_fs[0] = Fs;
        bond_check_break(1);
        expect("dual exceed -> TS and break_force=Fn",
               bond_active[0] == BOND_BROKEN &&
                   bond_break_mode[0] == BOND_BREAK_MODE_TS &&
                   fabs(bond_break_force[0] - Fn) < 1e-6 * Fn);
    }

    /* 7 post-break state + PP contact retained/created */
    {
        int ok;
        pp_contact_table_init(8);
        proto_pp_state_contact_policy = PP_STATE_CONTACT_ON_BREAK_CREATE;
        reset_bond();
        Fn = 1.5 * MC_VT_FT * A;
        bond_fn[0] = Fn;
        bond_fs[0] = 0.0;
        bond_check_break(7);
        ok = (bond_active[0] == BOND_BROKEN && (int)bond_active[0] == 2 &&
              bond_fn[0] == 0.0 && bond_fs[0] == 0.0 &&
              pp_contact_num >= 1 &&
              pp_contact_active[0] == PP_CONTACT_ACTIVE);
        expect("after break: BROKEN=2, forces 0, PP contact present", ok);
        proto_pp_state_contact_policy = PP_STATE_CONTACT_NEVER;
        pp_contact_table_free();
    }

    /* 8 ks=0 regression: Fs=0 => pure tensile like CS stress form */
    run_case("ks=0 / Fs=0 below ft -> alive (CS-like)",
             0.99 * MC_VT_FT * A, 0.0, 0, 0, 0.0);
    Fn = 1.01 * MC_VT_FT * A;
    run_case("ks=0 / Fs=0 above ft -> T (CS-like tensile)",
             Fn, 0.0, 1, BOND_BREAK_MODE_T, Fn);

    /* default law still SPRING_CENTER when not set — restore check */
    proto_bond_mech_law = BOND_MECH_SPRING_CENTER;
    reset_bond();
    bond_ft[0] = 100.0; /* CS force threshold [N] */
    bond_fn[0] = 50.0;
    bond_check_break(1);
    expect("CS path unchanged: Fn=50 < Ft=100 alive",
           bond_active[0] == BOND_ACTIVE);
    bond_fn[0] = 150.0;
    bond_check_break(2);
    expect("CS path unchanged: Fn=150 > Ft=100 BROKEN",
           bond_active[0] == BOND_BROKEN &&
               fabs(bond_break_force[0] - 150.0) < 1e-12);

    prototype_finalize();

    printf("=== %s (%d failures) ===\n", g_fail ? "FAIL" : "PASS", g_fail);
    return g_fail ? 1 : 0;
}
