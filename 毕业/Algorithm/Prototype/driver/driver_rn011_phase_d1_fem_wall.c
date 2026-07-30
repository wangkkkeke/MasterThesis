/*
 * RN-011 Phase D1 -- Minimum Reproduction: FEM + Wall only (no DEM)
 *
 * Isolates the explicit FEM kernel + Wall Contact from all symbiotic coupling.
 * Same frozen BR1.3 parameters for FEM material, damping, DT, wall geometry.
 * No spheres, bonds, mapping, or Boundary Completion.
 *
 * If Energy Birth still occurs here, blame FEM kernel or wall-on-FEM integration.
 * If stable, coupling (D2/D3) is implicated.
 *
 * Result/RN011_D1/energy_budget.csv + report.txt
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "fem_setup.h"
#include "mesh_import.h"
#include "contact_wall.h"

#define RD          0.050
#define THETA_C_DEG 25.0

#define DT           1.0e-8
#define MAX_STEPS    350000
#define T_RAMP       4.0e-3
#define LOG_EVERY    100
#define PRINT_EVERY  20000
#define IMB_ABS_FLOOR 1.0e-2
#define IMB_RATIO     10.0

static const int FEM_PHYSICAL_IDS[2] = {1, 3};

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\RN011_D1 mkdir Result\\RN011_D1");
#else
    system("mkdir -p Result/RN011_D1");
#endif
}

static void clear_node_force(void)
{
    int i;
    for (i = 0; i < node_num; ++i) node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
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
    const double E = 60.0e9;
    const double nu = 0.20;
    const double rho = 2000.0;
    const double fem_damp = 200.0;
    const double kn_wall = 60.0e9 * 0.005;
    const double sign_pos = 1.0, sign_neg = -1.0;
    const double x_half = RD * sin(THETA_C_DEG * 3.14159265358979323846 / 180.0);

    int step, first_birth = -1;
    double w_ext = 0.0, top_offset_prev = 0.0;
    double ke_fem, se_fem, e_total;
    double prev_ke = 0.0, prev_se = 0.0, prev_e = 0.0, prev_w = 0.0;
    double max_cum_imb = 0.0;
    int max_cum_step = 0;
    WallContact top, bottom;
    FILE *csv, *rep;

    printf("[RN011-D1] FEM + Wall only (no DEM/coupling)\n");
    ensure_dirs();

    if (prototype_initialize(16384, 32768, 0, 0) != 0) return 1;
    if (mesh_import_gmsh("gmsh/brazilian/disk_br1.msh", FEM_PHYSICAL_IDS, 2, NULL) != 0) return 1;

    sphere_num = 0;
    bond_num = 0;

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

    /* Load-path probe (static, t=0) */
    wall_contact_apply_to_fem(&top);
    wall_contact_apply_to_fem(&bottom);
    printf("[RN011-D1] Load path probe: top contacts_fem=%d bottom contacts_fem=%d\n",
           top.contacts_fem, bottom.contacts_fem);
    clear_node_force();

    fem_set_material(E, nu, rho);
    fem_set_damping(fem_damp);
    if (fem_setup_from_current_mesh() != 0) return 1;

    proto_dt = DT;
    proto_time = 0.0;

    csv = fopen("Result/RN011_D1/energy_budget.csv", "w");
    if (!csv) return 1;
    fprintf(csv, "step,time,ke_fem,se_fem,e_total,w_ext,d_ke_fem,d_se_fem,d_e_total,dw_ext,imbalance,cum_imbalance\n");

    for (step = 0; step <= MAX_STEPS; ++step) {
        double R_top, d_ke, d_se, d_e, dw, imb, cum_imb;

        wall_contact_advance(&top, proto_time);
        wall_contact_advance(&bottom, proto_time);
        wall_contact_apply_to_fem(&top);
        wall_contact_apply_to_fem(&bottom);

        fem_step();
        clear_node_force();

        R_top = top.reaction_fem + top.reaction_dem;
        w_ext += R_top * (top.cur_offset - top_offset_prev);
        top_offset_prev = top.cur_offset;

        fem_compute_energies(&ke_fem, &se_fem);
        e_total = ke_fem + se_fem;

        d_ke = ke_fem - prev_ke;
        d_se = se_fem - prev_se;
        d_e = e_total - prev_e;
        dw = w_ext - prev_w;
        imb = d_e - dw;
        cum_imb = e_total - w_ext;

        if (first_birth < 0 && step > 0 &&
            fabs(imb) > IMB_ABS_FLOOR &&
            fabs(imb) > IMB_RATIO * fmax(fabs(dw), 1.0e-30)) {
            first_birth = step;
        }
        if (fabs(cum_imb) > fabs(max_cum_imb)) {
            max_cum_imb = cum_imb;
            max_cum_step = step;
        }

        if (step % LOG_EVERY == 0) {
            fprintf(csv, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                    step, proto_time, ke_fem, se_fem, e_total, w_ext,
                    d_ke, d_se, d_e, dw, imb, cum_imb);
        }
        if (step % PRINT_EVERY == 0) {
            printf("[RN011-D1] step=%d t=%.3e e_tot=%.3e w_ext=%.3e cum_imb=%.3e\n",
                   step, proto_time, e_total, w_ext, cum_imb);
            fflush(stdout);
        }

        prev_ke = ke_fem; prev_se = se_fem; prev_e = e_total; prev_w = w_ext;
        proto_time += proto_dt;
    }
    fclose(csv);

    rep = fopen("Result/RN011_D1/report.txt", "w");
    if (rep) {
        fprintf(rep, "RN-011 Phase D1 -- FEM + Wall only (no DEM/coupling)\n\n");
        fprintf(rep, "nodes=%d tets=%d spheres=0 bonds=0\n", node_num, tet_num);
        fprintf(rep, "Wall contacts (probe): top=%d bottom=%d\n",
                top.contacts_fem, bottom.contacts_fem);
        fprintf(rep, "Birth criterion: |imbalance| > %.1e AND > %.0f * |dW_ext|\n",
                IMB_ABS_FLOOR, IMB_RATIO);
        if (first_birth >= 0)
            fprintf(rep, "First Energy Birth step: %d (t=%.4e s)\n", first_birth, first_birth * DT);
        else
            fprintf(rep, "First Energy Birth step: NONE in [0, %d]\n", MAX_STEPS);
        fprintf(rep, "Max |cum_imbalance|=%.6e at step %d\n", max_cum_imb, max_cum_step);
        fprintf(rep, "\nInterpretation:\n");
        fprintf(rep, "  Birth YES -> FEM kernel or Wall-on-FEM integration suspect.\n");
        fprintf(rep, "  Birth NO  -> proceed to D2 (DEM+Wall) or D3 (FEM+DEM+Interface).\n");
        fclose(rep);
    }

    printf("[RN011-D1] first_birth=%d max_cum_imb=%.3e at step %d\n",
           first_birth, max_cum_imb, max_cum_step);
    printf("[RN011-D1] done -- Result/RN011_D1/\n");

    prototype_finalize();
    return 0;
}
