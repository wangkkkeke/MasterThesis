/*
 * RN-011 Phase K -- Experimental time-sync A/B on J3 minimal model
 *
 * Does NOT modify formal fem_solver / BR1 defaults.
 * Driver-only loop reorder for K1.
 *
 * Usage:
 *   proto_rn011_k.exe k0   -- lag coupling (Bond n -> FEM n+1)
 *   proto_rn011_k.exe k1   -- same-layer consume (Bond n -> FEM n)
 *
 * Model identical to J3: 1 Tet + 1 Proxy + 1 Free + 1 Bond, no Wall.
 * Result/RN011_K0/ or Result/RN011_K1/
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "fem_setup.h"
#include "coupling_step.h"

#define DT           1.0e-8
#define MAX_STEPS    200000
#define LOG_EVERY    500
#define PRINT_EVERY  20000
#define KN           (60.0e9 * 0.005)
#define MASS_SPH     (2000.0 * 0.005 * 0.005 * 0.005)
#define R_SPH        0.0025

static int g_mode_k1 = 0; /* 0=K0 lag, 1=K1 sync */

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    if (g_mode_k1)
        system("if not exist Result\\RN011_K1 mkdir Result\\RN011_K1");
    else
        system("if not exist Result\\RN011_K0 mkdir Result\\RN011_K0");
#else
    if (g_mode_k1) system("mkdir -p Result/RN011_K1");
    else system("mkdir -p Result/RN011_K0");
#endif
}

static void clear_node_force(void)
{
    int i;
    for (i = 0; i < node_num; ++i) node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
}

static void set_node(int id, double x, double y, double z, double m)
{
    node_x[id] = x; node_y[id] = y; node_z[id] = z;
    node_vx[id] = node_vy[id] = node_vz[id] = 0.0;
    node_ax[id] = node_ay[id] = node_az[id] = 0.0;
    node_fx[id] = node_fy[id] = node_fz[id] = 0.0;
    node_mass[id] = m;
}

static double dem_ke(void)
{
    int s;
    double ke = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        ke += 0.5 * sphere_mass[s] *
              (sphere_vx[s]*sphere_vx[s] + sphere_vy[s]*sphere_vy[s] + sphere_vz[s]*sphere_vz[s]);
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

/* W_p = F_p·v_p, W_f = Σ F_map·v_node at current state (after bond+map or at consume). */
static void coupling_powers(double *Wp, double *Wf)
{
    int s = 0, t, n1i, n2i, n3i, n4i;
    double n1, n2, n3, n4, fx, fy, fz;
    *Wp = 0.0; *Wf = 0.0;
    if (sphere_motion_mode[s] != MOTION_PROXY) return;
    t = sphere_hostTet[s];
    n1i = tet_node1[t]; n2i = tet_node2[t];
    n3i = tet_node3[t]; n4i = tet_node4[t];
    n1 = sphere_N1[s]; n2 = sphere_N2[s];
    n3 = sphere_N3[s]; n4 = sphere_N4[s];
    fx = sphere_fx[s]; fy = sphere_fy[s]; fz = sphere_fz[s];
    *Wp = fx * sphere_vx[s] + fy * sphere_vy[s] + fz * sphere_vz[s];
    *Wf  = (n1*fx)*node_vx[n1i] + (n1*fy)*node_vy[n1i] + (n1*fz)*node_vz[n1i];
    *Wf += (n2*fx)*node_vx[n2i] + (n2*fy)*node_vy[n2i] + (n2*fz)*node_vz[n2i];
    *Wf += (n3*fx)*node_vx[n3i] + (n3*fy)*node_vy[n3i] + (n3*fz)*node_vz[n3i];
    *Wf += (n4*fx)*node_vx[n4i] + (n4*fy)*node_vy[n4i] + (n4*fz)*node_vz[n4i];
}

/* Work of current node_f (F_map sitting on nodes) · v · dt */
static double work_node_force(double dt)
{
    int i;
    double W = 0.0;
    for (i = 0; i < node_num; ++i)
        W += (node_fx[i]*node_vx[i] + node_fy[i]*node_vy[i] + node_fz[i]*node_vz[i]) * dt;
    return W;
}

static int setup_min_model(void)
{
    const double E = 60.0e9, nu = 0.20, rho = 2000.0;
    const double fem_damp = 200.0;
    const double L_edge = 0.01;
    double cx, cy, cz, N1, N2, N3, N4, dx, dy, dz;

    if (prototype_initialize(8, 2, 4, 4) != 0) return -1;

    node_num = 4;
    tet_num = 1;
    set_node(0, 0.0, 0.0, 0.0, 1.0);
    set_node(1, L_edge, 0.0, 0.0, 1.0);
    set_node(2, 0.5 * L_edge, 0.866 * L_edge, 0.0, 1.0);
    set_node(3, 0.5 * L_edge, 0.289 * L_edge, 0.816 * L_edge, 1.0);
    tet_node1[0] = 0; tet_node2[0] = 1; tet_node3[0] = 2; tet_node4[0] = 3;
    tet_region[0] = REGION_FEM;

    fem_set_material(E, nu, rho);
    fem_set_damping(fem_damp);
    if (fem_setup_from_current_mesh() != 0) return -1;

    sphere_num = 2;
    cx = 0.25 * (node_x[0]+node_x[1]+node_x[2]+node_x[3]);
    cy = 0.25 * (node_y[0]+node_y[1]+node_y[2]+node_y[3]);
    cz = 0.25 * (node_z[0]+node_z[1]+node_z[2]+node_z[3]);
    sphere_x[0] = cx; sphere_y[0] = cy; sphere_z[0] = cz;
    sphere_vx[0] = sphere_vy[0] = sphere_vz[0] = 0.0;
    sphere_fx[0] = sphere_fy[0] = sphere_fz[0] = 0.0;
    sphere_radius[0] = R_SPH;
    sphere_mass[0] = MASS_SPH;
    sphere_hostTet[0] = 0;
    sphere_motion_mode[0] = MOTION_PROXY;
    sphere_region[0] = REGION_FEM;
    barycentric(cx, cy, cz,
                node_x[0], node_y[0], node_z[0],
                node_x[1], node_y[1], node_z[1],
                node_x[2], node_y[2], node_z[2],
                node_x[3], node_y[3], node_z[3],
                &N1, &N2, &N3, &N4);
    sphere_N1[0] = N1; sphere_N2[0] = N2;
    sphere_N3[0] = N3; sphere_N4[0] = N4;

    sphere_x[1] = L_edge + 2.0 * R_SPH;
    sphere_y[1] = 0.25 * L_edge;
    sphere_z[1] = 0.25 * L_edge;
    sphere_vx[1] = -5.0;
    sphere_vy[1] = sphere_vz[1] = 0.0;
    sphere_fx[1] = sphere_fy[1] = sphere_fz[1] = 0.0;
    sphere_radius[1] = R_SPH;
    sphere_mass[1] = MASS_SPH;
    sphere_hostTet[1] = HOST_INVALID;
    sphere_motion_mode[1] = MOTION_FREE;
    sphere_region[1] = REGION_DEM;
    sphere_N1[1] = sphere_N2[1] = sphere_N3[1] = sphere_N4[1] = 0.0;

    bond_num = 1;
    bond_sphereA[0] = 0;
    bond_sphereB[0] = 1;
    dx = sphere_x[0]-sphere_x[1]; dy = sphere_y[0]-sphere_y[1]; dz = sphere_z[0]-sphere_z[1];
    bond_L0[0] = sqrt(dx*dx+dy*dy+dz*dz);
    bond_kn[0] = KN;
    bond_ks[0] = 0.0;
    bond_active[0] = BOND_ACTIVE;
    bond_fn[0] = bond_fs[0] = 0.0;
    return 0;
}

int main(int argc, char **argv)
{
    const double fem_damp = 200.0;
    int step;
    double ke_f, se_f, ke_d, pe, E, E0 = 0.0, dE;
    double Wp, Wf, W_consume, W_damp;
    double cum_Wp = 0.0, cum_Wf = 0.0, cum_Wc = 0.0, cum_Wd = 0.0;
    double max_E = 0.0, max_abs_RE = 0.0;
    double RE, creation;
    FILE *csv, *rep;
    char path_csv[128], path_rep[128];
    const char *tag;
    const char *verdict;

    if (argc >= 2 && (strcmp(argv[1], "k1") == 0 || strcmp(argv[1], "K1") == 0 ||
                      strcmp(argv[1], "sync") == 0 || strcmp(argv[1], "SYNC") == 0))
        g_mode_k1 = 1;
    else
        g_mode_k1 = 0;
    tag = g_mode_k1 ? "K1" : "K0";

    printf("[RN011-%s] J3 minimal via coupling_step(%s)\n",
           tag, g_mode_k1 ? "SYNC" : "LAG");
    ensure_dirs();

    if (setup_min_model() != 0) return 1;

    coupling_set_time_mode(g_mode_k1 ? COUPLING_TIME_SYNC : COUPLING_TIME_LAG);

    proto_dt = DT;
    proto_time = 0.0;
    clear_node_force();

    sprintf(path_csv, "Result/RN011_%s/energy.csv", tag);
    sprintf(path_rep, "Result/RN011_%s/report.txt", tag);
    csv = fopen(path_csv, "w");
    if (!csv) return 1;
    fprintf(csv,
            "step,time,KE_fem,SE_fem,KE_dem,U_bond,E,"
            "W_proxy,W_map_same,W_consume,W_damp,"
            "dE,cum_Wc,cum_Wd,creation,R_E\n");

    for (step = 0; step <= MAX_STEPS; ++step) {
        double E_pre;

        fem_compute_energies(&ke_f, &se_f);
        ke_d = dem_ke();
        pe = bond_pe();
        E_pre = ke_f + se_f + ke_d + pe;
        if (step == 0) E0 = E_pre;

        /* Pre-step audit (LAG: F_map^{n-1} on nodes; SYNC: cleared inside). */
        W_consume = work_node_force(DT);
        W_damp = fem_damp_work(fem_damp, DT);

        coupling_step(NULL, NULL, 0.0);
        coupling_powers(&Wp, &Wf);

        fem_compute_energies(&ke_f, &se_f);
        ke_d = dem_ke();
        pe = bond_pe();
        E = ke_f + se_f + ke_d + pe;
        dE = E - E_pre;
        if (E > max_E) max_E = E;

        cum_Wp += Wp * DT;
        cum_Wf += Wf * DT;
        cum_Wc += W_consume;
        cum_Wd += W_damp;

        /* Spurious creation vs damp-only expectation for closed system */
        creation = (E - E0) - cum_Wd;
        {
            double denom = fabs(cum_Wc) + fabs(cum_Wd) + fabs(E0) + 1.0e-30;
            RE = creation / denom;
        }
        if (fabs(RE) > fabs(max_abs_RE)) max_abs_RE = RE;

        if (step % LOG_EVERY == 0) {
            fprintf(csv,
                    "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                    "%.8e,%.8e,%.8e,%.8e,"
                    "%.8e,%.8e,%.8e,%.8e,%.8e\n",
                    step, proto_time, ke_f, se_f, ke_d, pe, E,
                    Wp * DT, Wf * DT, W_consume, W_damp,
                    dE, cum_Wc, cum_Wd, creation, RE);
        }
        if (step % PRINT_EVERY == 0) {
            printf("[RN011-%s] step=%d E=%.3e dE=%.3e Wc=%.3e creation=%.3e R_E=%.3e\n",
                   tag, step, E, dE, W_consume, creation, RE);
            fflush(stdout);
        }

        proto_time += proto_dt;
    }
    fclose(csv);

    creation = (max_E > 0 ? (max_E - E0) : 0.0) - cum_Wd;
    if (max_E > 100.0 * (fabs(E0) + 1.0e-6) && max_E > 1.0e-2)
        verdict = "ENERGY_EXPLODE";
    else if (fabs(creation) < 10.0 * (fabs(E0) + 1.0e-6))
        verdict = "ENERGY_BOUNDED";
    else
        verdict = "ENERGY_DRIFT";

    rep = fopen(path_rep, "w");
    if (rep) {
        fprintf(rep, "RN-011 Phase %s -- J3 minimal time-sync experiment\n\n", tag);
        fprintf(rep, "Mode: %s\n", g_mode_k1
                ? "K1 SYNC: proxy->bond->map->fem_step (F^n consumed at n)"
                : "K0 LAG:  fem_step(F^{n-1})->...->bond->map for n+1");
        fprintf(rep, "Same model/params as J3. Formal solver API unchanged.\n\n");
        fprintf(rep, "E0=%.6e  max_E=%.6e\n", E0, max_E);
        fprintf(rep, "cum W_proxy (F·v·dt)=%.6e\n", cum_Wp);
        fprintf(rep, "cum W_map_same      =%.6e\n", cum_Wf);
        fprintf(rep, "cum W_consume (at FEM)=%.6e\n", cum_Wc);
        fprintf(rep, "cum W_damp          =%.6e\n", cum_Wd);
        fprintf(rep, "final creation E-E0-cumWd=%.6e\n", (E - E0) - cum_Wd);
        fprintf(rep, "max |R_E|=%.6e\n", max_abs_RE);
        fprintf(rep, "\nVERDICT: %s\n", verdict);
        fclose(rep);
    }

    printf("[RN011-%s] VERDICT=%s max_E=%.3e creation=%.3e\n",
           tag, verdict, max_E, (E - E0) - cum_Wd);
    printf("[RN011-%s] done -- Result/RN011_%s/\n", tag, tag);

    prototype_finalize();
    return 0;
}
