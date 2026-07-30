/*
 * RN-011 Phase J3 -- Minimal Proxy–FEM coupling
 *
 * 1 Tet + 1 Proxy + 1 Free + 1 Bond. No Wall, no Brazilian, no multi-Proxy.
 *
 * Loop (same order as BR1 symbiotic core):
 *   fem_step -> clear_node -> mapping -> clear_sphere
 *   -> proxy_update -> bond -> dem_step
 *
 * Free sphere given initial velocity; observe energy + J1 power identity.
 *
 * Result/RN011_J3/
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "fem_setup.h"

#define DT           1.0e-8
#define MAX_STEPS    200000
#define LOG_EVERY    500
#define PRINT_EVERY  20000
#define KN           (60.0e9 * 0.005)
#define MASS_SPH     (2000.0 * 0.005 * 0.005 * 0.005)
#define R_SPH        0.0025

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\RN011_J3 mkdir Result\\RN011_J3");
#else
    system("mkdir -p Result/RN011_J3");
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

static void power_identity(double *Pp, double *Pm, double *ev)
{
    int s = 0; /* proxy id */
    int t, n1i, n2i, n3i, n4i;
    double n1, n2, n3, n4, fx, fy, fz, vx_n, vy_n, vz_n, den;
    *Pp = 0.0; *Pm = 0.0; *ev = 0.0;
    if (sphere_motion_mode[s] != MOTION_PROXY) return;
    t = sphere_hostTet[s];
    n1i = tet_node1[t]; n2i = tet_node2[t];
    n3i = tet_node3[t]; n4i = tet_node4[t];
    n1 = sphere_N1[s]; n2 = sphere_N2[s];
    n3 = sphere_N3[s]; n4 = sphere_N4[s];
    fx = sphere_fx[s]; fy = sphere_fy[s]; fz = sphere_fz[s];
    *Pp = fx * sphere_vx[s] + fy * sphere_vy[s] + fz * sphere_vz[s];
    *Pm  = (n1*fx)*node_vx[n1i] + (n1*fy)*node_vy[n1i] + (n1*fz)*node_vz[n1i];
    *Pm += (n2*fx)*node_vx[n2i] + (n2*fy)*node_vy[n2i] + (n2*fz)*node_vz[n2i];
    *Pm += (n3*fx)*node_vx[n3i] + (n3*fy)*node_vy[n3i] + (n3*fz)*node_vz[n3i];
    *Pm += (n4*fx)*node_vx[n4i] + (n4*fy)*node_vy[n4i] + (n4*fz)*node_vz[n4i];
    shape_function_tet(n1, n2, n3, n4,
                       node_vx[n1i], node_vx[n2i], node_vx[n3i], node_vx[n4i], &vx_n);
    shape_function_tet(n1, n2, n3, n4,
                       node_vy[n1i], node_vy[n2i], node_vy[n3i], node_vy[n4i], &vy_n);
    shape_function_tet(n1, n2, n3, n4,
                       node_vz[n1i], node_vz[n2i], node_vz[n3i], node_vz[n4i], &vz_n);
    den = fabs(sphere_vx[s]) + fabs(sphere_vy[s]) + fabs(sphere_vz[s]) + 1.0e-30;
    *ev = sqrt((sphere_vx[s]-vx_n)*(sphere_vx[s]-vx_n) +
               (sphere_vy[s]-vy_n)*(sphere_vy[s]-vy_n) +
               (sphere_vz[s]-vz_n)*(sphere_vz[s]-vz_n)) / den;
}

int main(void)
{
    const double E = 60.0e9, nu = 0.20, rho = 2000.0;
    const double fem_damp = 200.0;
    const double L_edge = 0.01;
    int step;
    double ke_f, se_f, ke_d, pe, e_tot, e0 = 0.0;
    double cum_Pp = 0.0, cum_Pm = 0.0, cum_res = 0.0;
    double max_e = 0.0, max_ev = 0.0;
    FILE *csv, *rep;
    const char *verdict;

    printf("[RN011-J3] Minimal 1Tet+1Proxy+1Free\n");
    ensure_dirs();

    if (prototype_initialize(8, 2, 4, 4) != 0) return 1;

    node_num = 4;
    tet_num = 1;
    /* Regular tet ~ size L_edge */
    set_node(0, 0.0, 0.0, 0.0, 1.0);
    set_node(1, L_edge, 0.0, 0.0, 1.0);
    set_node(2, 0.5 * L_edge, 0.866 * L_edge, 0.0, 1.0);
    set_node(3, 0.5 * L_edge, 0.289 * L_edge, 0.816 * L_edge, 1.0);
    tet_node1[0] = 0; tet_node2[0] = 1; tet_node3[0] = 2; tet_node4[0] = 3;
    tet_region[0] = REGION_FEM;

    fem_set_material(E, nu, rho);
    fem_set_damping(fem_damp);
    if (fem_setup_from_current_mesh() != 0) return 1;

    sphere_num = 2;
    /* Proxy at barycenter */
    {
        double cx = 0.25 * (node_x[0]+node_x[1]+node_x[2]+node_x[3]);
        double cy = 0.25 * (node_y[0]+node_y[1]+node_y[2]+node_y[3]);
        double cz = 0.25 * (node_z[0]+node_z[1]+node_z[2]+node_z[3]);
        double N1, N2, N3, N4;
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
    }
    /* Free sphere along +x outside tet */
    sphere_x[1] = L_edge + 2.0 * R_SPH;
    sphere_y[1] = 0.25 * L_edge;
    sphere_z[1] = 0.25 * L_edge;
    sphere_vx[1] = -5.0; /* impact toward proxy */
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
    {
        double dx = sphere_x[0]-sphere_x[1], dy = sphere_y[0]-sphere_y[1], dz = sphere_z[0]-sphere_z[1];
        bond_L0[0] = sqrt(dx*dx+dy*dy+dz*dz);
    }
    bond_kn[0] = KN;
    bond_ks[0] = 0.0;
    bond_active[0] = BOND_ACTIVE;
    bond_fn[0] = bond_fs[0] = 0.0;

    proto_dt = DT;
    proto_time = 0.0;
    clear_node_force();

    csv = fopen("Result/RN011_J3/energy.csv", "w");
    if (!csv) return 1;
    fprintf(csv, "step,time,ke_fem,se_fem,ke_dem,pe_bond,e_tot,"
                 "P_proxy,P_map_same,resid_same,e_v,cum_resid_work\n");

    for (step = 0; step <= MAX_STEPS; ++step) {
        double Pp, Pm, ev, resid;

        fem_step();
        clear_node_force();
        force_mapping_proxy_to_tet();
        sphere_clear_force();
        proxy_update();
        bond_compute_force();
        power_identity(&Pp, &Pm, &ev);
        dem_step();

        fem_compute_energies(&ke_f, &se_f);
        ke_d = dem_ke();
        pe = bond_pe();
        e_tot = ke_f + se_f + ke_d + pe;
        if (step == 0) e0 = e_tot;
        if (e_tot > max_e) max_e = e_tot;
        if (ev > max_ev) max_ev = ev;

        resid = Pp + Pm;
        cum_Pp += Pp * DT;
        cum_Pm += Pm * DT;
        cum_res += resid * DT;

        if (step % LOG_EVERY == 0) {
            fprintf(csv, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                         "%.8e,%.8e,%.8e,%.8e,%.8e\n",
                    step, proto_time, ke_f, se_f, ke_d, pe, e_tot,
                    Pp, Pm, resid, ev, cum_res);
        }
        if (step % PRINT_EVERY == 0) {
            printf("[RN011-J3] step=%d e=%.3e keF=%.3e se=%.3e keD=%.3e pe=%.3e "
                   "resP=%.3e ev=%.3e\n",
                   step, e_tot, ke_f, se_f, ke_d, pe, resid, ev);
            fflush(stdout);
        }
        proto_time += proto_dt;
    }
    fclose(csv);

    if (max_e > 100.0 * (fabs(e0) + 1.0e-6) && max_e > 1.0e-3)
        verdict = "EXPLODE_MAPPING_FORMAT";
    else if (fabs(cum_res) > 1.0e-3 * fmax(fabs(cum_Pp) + fabs(cum_Pm), 1.0e-30))
        verdict = "POWER_NOT_CLOSED";
    else if (max_ev > 1.0e-6)
        verdict = "VELOCITY_MISMATCH";
    else
        verdict = "STABLE_MIN_COUPLING";

    rep = fopen("Result/RN011_J3/report.txt", "w");
    if (rep) {
        fprintf(rep, "RN-011 Phase J3 -- Minimal Proxy-FEM coupling\n\n");
        fprintf(rep, "1 Tet, 1 Proxy, 1 Free, 1 Bond, no Wall\n");
        fprintf(rep, "Free initial vx=-5 m/s, kn=%.3e, dt=%.3e\n\n", KN, DT);
        fprintf(rep, "e0=%.6e  max_e=%.6e\n", e0, max_e);
        fprintf(rep, "cum P_proxy=%.6e  cum P_map=%.6e  cum resid=%.6e\n",
                cum_Pp, cum_Pm, cum_res);
        fprintf(rep, "max e_v=%.6e\n", max_ev);
        fprintf(rep, "\nVERDICT: %s\n", verdict);
        fprintf(rep, "  EXPLODE_* => mapping format issue independent of BR1\n");
        fprintf(rep, "  STABLE_*  => look at multi-Proxy accumulation in BR1\n");
        fclose(rep);
    }

    printf("[RN011-J3] VERDICT=%s max_e=%.3e cum_res=%.3e\n", verdict, max_e, cum_res);
    printf("[RN011-J3] done -- Result/RN011_J3/\n");
    prototype_finalize();
    return 0;
}
