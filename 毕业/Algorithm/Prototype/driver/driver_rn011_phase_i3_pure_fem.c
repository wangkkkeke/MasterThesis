/*
 * RN-011 Phase I-3 -- Pure FEM Brazilian control (no DEM / Proxy / Bond)
 *
 * Same FEM mesh, material, dt, wall, damping as BR1.
 * Same FEM energy split as I-1 (W_map identically 0).
 *
 * If Pure FEM also explodes -> FEM solver.
 * If Pure FEM stable while I-1 explodes -> Proxy/map coupling.
 *
 * Result/RN011_I3/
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
#define MAX_STEPS    220000
#define T_RAMP       4.0e-3
#define LOG_EVERY    500
#define LOG_FINE_LO  160000
#define LOG_FINE_HI  210000
#define LOG_FINE_EVERY 50
#define PRINT_EVERY  20000

static const int FEM_PHYSICAL_IDS[2] = {1, 3};

static double *snap_fx = 0, *snap_fy = 0, *snap_fz = 0;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\RN011_I3 mkdir Result\\RN011_I3");
#else
    system("mkdir -p Result/RN011_I3");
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

static int alloc_snap(void)
{
    size_t n = (size_t)proto_cap_node;
    snap_fx = (double *)calloc(n, sizeof(double));
    snap_fy = (double *)calloc(n, sizeof(double));
    snap_fz = (double *)calloc(n, sizeof(double));
    return (snap_fx && snap_fy && snap_fz) ? 0 : -1;
}

static void free_snap(void)
{
    free(snap_fx); free(snap_fy); free(snap_fz);
}

static void save_node_f(void)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        snap_fx[i] = node_fx[i];
        snap_fy[i] = node_fy[i];
        snap_fz[i] = node_fz[i];
    }
}

static double work_node_increment(double dt)
{
    int i;
    double W = 0.0;
    for (i = 0; i < node_num; ++i) {
        double dfx = node_fx[i] - snap_fx[i];
        double dfy = node_fy[i] - snap_fy[i];
        double dfz = node_fz[i] - snap_fz[i];
        W += (dfx*node_vx[i] + dfy*node_vy[i] + dfz*node_vz[i]) * dt;
    }
    return W;
}

static double fem_damp_work(double alpha, double dt)
{
    int i;
    double W = 0.0;
    for (i = 0; i < node_num; ++i) {
        double m = node_mass[i];
        if (m <= 0.0) continue;
        W += (-alpha * m * node_vx[i]) * node_vx[i] * dt;
        W += (-alpha * m * node_vy[i]) * node_vy[i] * dt;
        W += (-alpha * m * node_vz[i]) * node_vz[i] * dt;
    }
    return W;
}

static int should_log(int step)
{
    if (step >= LOG_FINE_LO && step <= LOG_FINE_HI && step % LOG_FINE_EVERY == 0) return 1;
    if (step % LOG_EVERY == 0) return 1;
    return 0;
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

    int step;
    double cum_W_ext = 0.0, cum_W_int = 0.0, cum_W_damp = 0.0;
    double cum_dKE = 0.0, cum_dSE = 0.0, cum_res = 0.0, cum_Wint_plus_dSE = 0.0;
    double max_ke = 0.0, max_se = 0.0, max_abs_res = 0.0;
    int max_res_step = 0;
    WallContact top, bottom;
    FILE *csv, *rep;
    const char *verdict = "UNCLEAR";

    printf("[RN011-I3] Pure FEM Brazilian control\n");
    ensure_dirs();

    if (prototype_initialize(16384, 32768, 0, 0) != 0) return 1;
    if (alloc_snap() != 0) return 1;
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

    wall_contact_apply_to_fem(&top);
    wall_contact_apply_to_fem(&bottom);
    printf("[RN011-I3] probe contacts_fem top=%d bot=%d\n",
           top.contacts_fem, bottom.contacts_fem);
    clear_node_force();

    fem_set_material(E, nu, rho);
    fem_set_damping(fem_damp);
    if (fem_setup_from_current_mesh() != 0) return 1;

    proto_dt = DT;
    proto_time = 0.0;

    csv = fopen("Result/RN011_I3/fem_energy.csv", "w");
    if (!csv) return 1;
    fprintf(csv,
            "step,time,W_ext,W_map,W_int,W_damp,"
            "KE_fem,SE_fem,dKE,dSE,"
            "W_int_plus_dSE,Residual_fem,"
            "cum_W_ext,cum_W_map,cum_W_int,cum_W_damp,"
            "cum_dKE,cum_dSE,cum_Residual,cum_Wint_plus_dSE\n");

    for (step = 0; step <= MAX_STEPS; ++step) {
        double W_ext, W_int, W_damp, ke, se, dKE, dSE, res, wint_dse;
        double ke0, se0;

        clear_node_force(); /* Pure FEM: no mapping carry */
        save_node_f();
        wall_contact_advance(&top, proto_time);
        wall_contact_advance(&bottom, proto_time);
        wall_contact_apply_to_fem(&top);
        wall_contact_apply_to_fem(&bottom);
        W_ext = work_node_increment(DT);

        W_int = fem_compute_internal_work(DT);
        W_damp = fem_damp_work(fem_damp, DT);

        fem_compute_energies(&ke0, &se0);
        fem_step();
        fem_compute_energies(&ke, &se);
        dKE = ke - ke0;
        dSE = se - se0;

        res = W_ext + 0.0 + W_int + W_damp - dKE - dSE;
        wint_dse = W_int + dSE;

        cum_W_ext += W_ext;
        cum_W_int += W_int;
        cum_W_damp += W_damp;
        cum_dKE += dKE;
        cum_dSE += dSE;
        cum_res += res;
        cum_Wint_plus_dSE += wint_dse;
        if (ke > max_ke) max_ke = ke;
        if (se > max_se) max_se = se;
        if (fabs(res) > fabs(max_abs_res)) {
            max_abs_res = res;
            max_res_step = step;
        }

        if (should_log(step)) {
            fprintf(csv,
                    "%d,%.8e,%.8e,0,%.8e,%.8e,"
                    "%.8e,%.8e,%.8e,%.8e,"
                    "%.8e,%.8e,"
                    "%.8e,0,%.8e,%.8e,"
                    "%.8e,%.8e,%.8e,%.8e\n",
                    step, proto_time, W_ext, W_int, W_damp,
                    ke, se, dKE, dSE,
                    wint_dse, res,
                    cum_W_ext, cum_W_int, cum_W_damp,
                    cum_dKE, cum_dSE, cum_res, cum_Wint_plus_dSE);
        }
        if (step % PRINT_EVERY == 0) {
            printf("[RN011-I3] step=%d Wext=%.3e Wint=%.3e dKE=%.3e dSE=%.3e "
                   "Wint+dSE=%.3e res=%.3e ke=%.3e se=%.3e\n",
                   step, W_ext, W_int, dKE, dSE, wint_dse, res, ke, se);
            fflush(stdout);
        }

        proto_time += proto_dt;
    }
    fclose(csv);

    {
        double scale = fmax(fabs(cum_dSE) + fabs(cum_dKE), 1.0e-30);
        double rel_wint_se = fabs(cum_Wint_plus_dSE) / scale;
        int ke_explode = (max_ke > 1.0);
        int se_explode = (max_se > 1.0);

        if (rel_wint_se < 0.05 && !ke_explode && max_ke < 1.0e-2)
            verdict = "A_FEM_OK";
        else if (cum_W_int > 0.0 && cum_dSE > 0.0)
            verdict = "B_WINT_CREATES";
        else if (!ke_explode && se_explode)
            verdict = "C_SE_STATS";
        else if (ke_explode && rel_wint_se < 0.2)
            verdict = "D_FEM_UNSTABLE";
        else if (ke_explode)
            verdict = "D_or_MIXED_KE_GROWTH";
        else
            verdict = "MIXED_INSPECT_CSV";
    }

    rep = fopen("Result/RN011_I3/report.txt", "w");
    if (rep) {
        fprintf(rep, "RN-011 Phase I-3 -- Pure FEM Brazilian control\n\n");
        fprintf(rep, "No DEM / Proxy / Bond / Mapping. W_map=0.\n\n");
        fprintf(rep, "cum W_ext  = %.6e\n", cum_W_ext);
        fprintf(rep, "cum W_int  = %.6e\n", cum_W_int);
        fprintf(rep, "cum W_damp = %.6e\n", cum_W_damp);
        fprintf(rep, "cum dKE    = %.6e\n", cum_dKE);
        fprintf(rep, "cum dSE    = %.6e\n", cum_dSE);
        fprintf(rep, "cum Residual = %.6e\n", cum_res);
        fprintf(rep, "cum (W_int+dSE) = %.6e\n", cum_Wint_plus_dSE);
        fprintf(rep, "max KE=%.6e  max SE=%.6e\n", max_ke, max_se);
        fprintf(rep, "max |per-step Residual|=%.6e at step %d\n", max_abs_res, max_res_step);
        fprintf(rep, "\nVERDICT: %s\n", verdict);
        fprintf(rep, "\nCompare to I-1 (BR1 with coupling).\n");
        fclose(rep);
    }

    printf("[RN011-I3] VERDICT=%s maxKE=%.3e maxSE=%.3e cumRes=%.3e\n",
           verdict, max_ke, max_se, cum_res);
    printf("[RN011-I3] done -- Result/RN011_I3/\n");

    free_snap();
    prototype_finalize();
    return 0;
}
