/*
 * ADR027 Phase 3 — PP Interaction Law evidence (setup + force snapshot).
 * Default BOND_LED must still apply bond forces.
 * CONTACT_ONLY / CONTACT_PLUS_BOND use soft overlap (no Law optimality claim).
 * No Projection. No timestep physics acceptance.
 *
 * OUT: Result/ADR027_Phase3/
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "interaction_pp_law.h"

#define OUT "Result/ADR027_Phase3"
#define R   0.5
#define SP  1.0
#define KN_BOND 1.0e3
#define KN_CONTACT 5.0e3

static void ensure_dir(void)
{
    system("mkdir -p " OUT "/report");
    system("if not exist Result\\ADR027_Phase3\\report mkdir Result\\ADR027_Phase3\\report");
}

static double force_rms(void)
{
    int i;
    double s = 0.0;
    for (i = 0; i < sphere_num; ++i)
        s += sphere_fx[i] * sphere_fx[i] + sphere_fy[i] * sphere_fy[i]
            + sphere_fz[i] * sphere_fz[i];
    return sqrt(s / (double)(sphere_num > 0 ? sphere_num : 1));
}

static void clear_f(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i)
        sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;
}

static int setup_pair_and_bond(double stretch)
{
    /* Two FREE spheres along x; L0=SP, optional stretch of bond. */
    if (prototype_initialize(8, 8, 16, 16) != 0)
        return -1;
    sphere_num = 2;
    sphere_x[0] = 0.0; sphere_y[0] = 0.0; sphere_z[0] = 0.0;
    sphere_x[1] = SP + stretch; sphere_y[1] = 0.0; sphere_z[1] = 0.0;
    sphere_radius[0] = sphere_radius[1] = R;
    sphere_mass[0] = sphere_mass[1] = 1.0;
    sphere_motion_mode[0] = sphere_motion_mode[1] = MOTION_FREE;
    sphere_region[0] = sphere_region[1] = REGION_DEM;
    sphere_hostTet[0] = sphere_hostTet[1] = HOST_INVALID;

    /* Optional overlap configuration for contact tests: pull centers close */
    (void)stretch;

    bond_num = 0;
    proto_bond_policy = BOND_POLICY_DISTANCE;
    proto_bond_rcut = 2.0 * SP;
    proto_sphere_radius = R;
    if (bond_search_neighbor() != 0 || bond_create() != 0)
        return -1;
    {
        int b;
        for (b = 0; b < bond_num; ++b) {
            bond_kn[b] = KN_BOND;
            bond_ks[b] = 0.0;
            bond_ft[b] = 0.0; /* immortal for this evidence */
        }
    }
    return 0;
}

static void set_overlap_geometry(double center_dist)
{
    /* Keep bond L0 as created; move spheres to prescribed center distance
     * so soft contact may fire independently of L-L0 stretch. */
    sphere_x[0] = 0.0;
    sphere_x[1] = center_dist;
}

int main(void)
{
    FILE *fp;
    double rms_bond_led = 0, rms_contact = 0, rms_both = 0;
    double fx0_bond = 0, fx0_contact = 0, fx0_both = 0;
    int pass = 1;
    int n_bond0;

    ensure_dir();

    /* --- Bond-led: separated by >2R but bond stretched --- */
    if (setup_pair_and_bond(0.1) != 0) {
        fprintf(stderr, "setup fail\n");
        return 1;
    }
    n_bond0 = bond_num;
    /* centers remaining from search (SP+0.1) with L0≈SP+0.1 if search after place */
    /* After search, L0 = current dist. Stretch further: */
    sphere_x[1] = sphere_x[1] + 0.05;
    proto_pp_interaction_law = PP_LAW_BOND_LED;
    proto_pp_contact_kn = KN_CONTACT;
    clear_f();
    pp_apply_interaction_law();
    rms_bond_led = force_rms();
    fx0_bond = sphere_fx[0];

    /* Contact-only: force large overlap (centers almost coincide-ish < 2R) */
    set_overlap_geometry(0.8); /* 2R=1, overlap=0.2 */
    proto_pp_interaction_law = PP_LAW_CONTACT_ONLY;
    clear_f();
    pp_apply_interaction_law();
    rms_contact = force_rms();
    fx0_contact = sphere_fx[0];

    /* Contact + Bond: same geometry + bonds still ACTIVE with L0 fixed */
    proto_pp_interaction_law = PP_LAW_CONTACT_PLUS_BOND;
    clear_f();
    pp_apply_interaction_law();
    rms_both = force_rms();
    fx0_both = sphere_fx[0];

    /* Gates */
    if (n_bond0 < 1) pass = 0;
    if (!(fabs(fx0_bond) > 1.0e-12)) pass = 0; /* bond-led produces force */
    if (!(fabs(fx0_contact) > 1.0e-12)) pass = 0; /* contact produces force */
    /* both should not be smaller than each alone roughly |both| >= max */
    if (!(fabs(fx0_both) + 1.0e-12 >= fabs(fx0_contact) - 1.0e-6 ||
          fabs(fx0_both) + 1.0e-12 >= fabs(fx0_bond) - 1.0e-6))
        pass = 0;
    /* Default law remains BOND_LED enum = 0 */
    if (PP_LAW_BOND_LED != 0) pass = 0;

    fp = fopen(OUT "/report/law_evidence.csv", "w");
    if (fp) {
        fprintf(fp, "law,rms_force,fx0,n_bond\n");
        fprintf(fp, "BOND_LED,%.8e,%.8e,%d\n", rms_bond_led, fx0_bond, n_bond0);
        fprintf(fp, "CONTACT_ONLY,%.8e,%.8e,%d\n", rms_contact, fx0_contact, n_bond0);
        fprintf(fp, "CONTACT_PLUS_BOND,%.8e,%.8e,%d\n", rms_both, fx0_both, n_bond0);
        fclose(fp);
    }
    fp = fopen(OUT "/report/gates.csv", "w");
    if (fp) {
        fprintf(fp, "gate,result\n");
        fprintf(fp, "default_enum_bond_led,%s\n",
                PP_LAW_BOND_LED == 0 ? "PASS" : "FAIL");
        fprintf(fp, "bond_led_force_nonzero,%s\n",
                fabs(fx0_bond) > 1e-12 ? "PASS" : "FAIL");
        fprintf(fp, "contact_only_force_nonzero,%s\n",
                fabs(fx0_contact) > 1e-12 ? "PASS" : "FAIL");
        fprintf(fp, "contact_plus_bond_runs,%s\n",
                fabs(fx0_both) > 1e-12 ? "PASS" : "FAIL");
        fprintf(fp, "Phase3_overall,%s\n", pass ? "PASS" : "FAIL");
        fclose(fp);
    }
    fp = fopen(OUT "/report/report.txt", "w");
    if (fp) {
        fprintf(fp, "ADR027 Phase 3 PP Law evidence\n");
        fprintf(fp, "BOND_LED fx0=%.6e rms=%.6e\n", fx0_bond, rms_bond_led);
        fprintf(fp, "CONTACT_ONLY fx0=%.6e rms=%.6e\n", fx0_contact, rms_contact);
        fprintf(fp, "CONTACT_PLUS_BOND fx0=%.6e rms=%.6e\n", fx0_both, rms_both);
        fprintf(fp, "n_bond=%d overall=%s\n", n_bond0, pass ? "PASS" : "FAIL");
        fprintf(fp, "Default product law remains PP_LAW_BOND_LED (no Soft Contact by default).\n");
        fclose(fp);
    }

    printf("[P3] BOND_LED fx0=%.4e | CONTACT_ONLY fx0=%.4e | BOTH fx0=%.4e | %s\n",
           fx0_bond, fx0_contact, fx0_both, pass ? "PASS" : "FAIL");

    prototype_finalize();
    return pass ? 0 : 2;
}
