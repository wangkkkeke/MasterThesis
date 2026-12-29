/*
 * End BC / load-transfer diagnostic for PARALLEL_MIN cantilever.
 * sp=0.005 2x2 P=-1; formal Bond Law unchanged.
 * After end-force QS: dump fixed/tip sphere ux,uz,thy; tip load share;
 * fixed lock check; end-section F/M vs P and P(L-x).
 * Goal: is ~23.7x from end BC/load discreteness?
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef isfinite
#ifdef _MSC_VER
#define isfinite(x) _finite(x)
#endif
#endif

#include "proto_api.h"
#include "bond_pb.h"
#include "interaction_pp_law.h"

#ifdef _WIN32
#include <direct.h>
#define MKDIR(p) _mkdir(p)
#else
#include <sys/stat.h>
#define MKDIR(p) mkdir(p, 0755)
#endif

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define OUT_DIR   "Result/Bond_PB_End_BC"
#define L_BEAM    1.0
#define W_BEAM    0.01
#define H_BEAM    0.01
#define E_MAT     6.0e10
#define NU_MAT    0.20
#define RHO_MAT   2000.0
#define FZ        (-1.0)
#define SPACING   0.005
#define R_SPH     (0.5 * SPACING)
#define NX 200
#define NY 2
#define NZ 2

#define T_RAMP    2.0e-3
#define T_MIN     8.0e-2
#define T_END     2.5e-1
#define SAMPLE    2000
#define STEPS_CAP 4000000
#define DEM_DAMP  0.995
#define RESID_TOL 0.05
#define KE_SE_TOL 1.0e-2
#define REACT_TOL 0.05
#define TIP_RATE_TOL 1.0e-5

static double *g_x0, *g_y0, *g_z0, *g_thy;
static int g_fixed_n, g_tip_n;
static int g_is_fixed[4096];
static int g_is_tip[4096];
static int g_fixed_ids[16], g_tip_ids[16];

static void ensure_dirs(void)
{
    MKDIR("Result");
    MKDIR(OUT_DIR);
    MKDIR(OUT_DIR "/report");
}

static double mass_rho(void)
{
    return RHO_MAT * (4.0 / 3.0) * M_PI * R_SPH * R_SPH * R_SPH;
}

static double I_cont(void)
{
    return W_BEAM * H_BEAM * H_BEAM * H_BEAM / 12.0;
}

static double tip_eb(void)
{
    return FZ * L_BEAM * L_BEAM * L_BEAM / (3.0 * E_MAT * I_cont());
}

static void capture_x0(void)
{
    int i;
    free(g_x0); free(g_y0); free(g_z0); free(g_thy);
    g_x0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_thy = (double *)calloc((size_t)sphere_num, sizeof(double));
    for (i = 0; i < sphere_num; ++i) {
        g_x0[i] = sphere_x[i];
        g_y0[i] = sphere_y[i];
        g_z0[i] = sphere_z[i];
    }
}

static void mark_bc(void)
{
    int i;
    double xmin = 1e30, xmax = -1e30;
    g_fixed_n = g_tip_n = 0;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_x[i] < xmin) xmin = sphere_x[i];
        if (sphere_x[i] > xmax) xmax = sphere_x[i];
        g_is_fixed[i] = g_is_tip[i] = 0;
    }
    for (i = 0; i < sphere_num; ++i) {
        if (fabs(sphere_x[i] - xmin) < 1e-9) {
            g_is_fixed[i] = 1;
            sphere_motion_mode[i] = MOTION_UNSET;
            if (g_fixed_n < 16) g_fixed_ids[g_fixed_n] = i;
            g_fixed_n++;
        } else if (fabs(sphere_x[i] - xmax) < 1e-9) {
            g_is_tip[i] = 1;
            sphere_motion_mode[i] = MOTION_FREE;
            if (g_tip_n < 16) g_tip_ids[g_tip_n] = i;
            g_tip_n++;
        } else {
            sphere_motion_mode[i] = MOTION_FREE;
        }
    }
}

static void apply_tip_load(double Fnow)
{
    int i;
    double fi;
    if (g_tip_n <= 0) return;
    fi = Fnow / (double)g_tip_n;
    for (i = 0; i < sphere_num; ++i)
        if (g_is_tip[i]) sphere_fz[i] += fi;
}

static void dem_damp(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        sphere_vx[i] *= DEM_DAMP;
        sphere_vy[i] *= DEM_DAMP;
        sphere_vz[i] *= DEM_DAMP;
        if (sphere_wx) {
            sphere_wx[i] *= DEM_DAMP;
            sphere_wy[i] *= DEM_DAMP;
            sphere_wz[i] *= DEM_DAMP;
        }
    }
}

static void pin_fixed(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        if (!g_is_fixed[i]) continue;
        sphere_x[i] = g_x0[i];
        sphere_y[i] = g_y0[i];
        sphere_z[i] = g_z0[i];
        sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
        if (sphere_wx)
            sphere_wx[i] = sphere_wy[i] = sphere_wz[i] = 0.0;
        g_thy[i] = 0.0;
    }
}

static void accum_thy(double dt)
{
    int i;
    if (!sphere_wy) return;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        g_thy[i] += sphere_wy[i] * dt;
    }
}

static double tip_uz(void)
{
    int i, n = 0;
    double s = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        if (!g_is_tip[i]) continue;
        s += sphere_z[i] - g_z0[i];
        n++;
    }
    return (n > 0) ? s / (double)n : 0.0;
}

static double kinetic(void)
{
    int i;
    double ke = 0.0, m, I;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        m = sphere_mass[i];
        ke += 0.5 * m * (sphere_vx[i] * sphere_vx[i] +
                         sphere_vy[i] * sphere_vy[i] +
                         sphere_vz[i] * sphere_vz[i]);
        if (sphere_inertia && sphere_wx) {
            I = sphere_inertia[i];
            if (I > 0.0)
                ke += 0.5 * I * (sphere_wx[i] * sphere_wx[i] +
                                 sphere_wy[i] * sphere_wy[i] +
                                 sphere_wz[i] * sphere_wz[i]);
        }
    }
    return ke;
}

static double bond_pe(void)
{
    int b;
    double pe = 0.0;
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        double dx, dy, dz, L, un, us2, thb2;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        un = L - bond_L0[b];
        us2 = bond_usx[b] * bond_usx[b] + bond_usy[b] * bond_usy[b] +
              bond_usz[b] * bond_usz[b];
        thb2 = bond_thbx[b] * bond_thbx[b] + bond_thby[b] * bond_thby[b] +
               bond_thbz[b] * bond_thbz[b];
        pe += 0.5 * bond_pb_kn[b] * bond_A[b] * un * un;
        pe += 0.5 * bond_pb_ks[b] * bond_A[b] * us2;
        pe += 0.5 * bond_pb_kn[b] * bond_I[b] * thb2;
        pe += 0.5 * bond_pb_ks[b] * bond_J[b] * bond_tht[b] * bond_tht[b];
    }
    return pe;
}

static double static_resid(double Fnow)
{
    int i;
    double rmax = 0.0, rm, fref = fabs(Fnow) + 1e-30;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        if (g_is_tip[i]) continue;
        rm = sqrt(sphere_fx[i] * sphere_fx[i] + sphere_fy[i] * sphere_fy[i] +
                  sphere_fz[i] * sphere_fz[i]) / fref;
        if (rm > rmax) rmax = rm;
    }
    return rmax;
}

static void fixed_reaction(double *Rx, double *Ry, double *Rz, double *My)
{
    int i;
    *Rx = *Ry = *Rz = *My = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        if (!g_is_fixed[i]) continue;
        *Rx += sphere_fx[i];
        *Ry += sphere_fy[i];
        *Rz += sphere_fz[i];
        /* moment about root centroid (xmin,0,0) approx using x0,z0 */
        *My += -(g_z0[i]) * sphere_fx[i] + (0.0) * sphere_fz[i];
        if (sphere_ty) *My += sphere_ty[i];
    }
}

static int setup(void)
{
    int i, b;
    double mass = mass_rho();
    sphere_num = 0;
    bond_num = 0;
    if (sphere_generate_structured_box(0.0, -0.5 * W_BEAM, -0.5 * H_BEAM,
                                       L_BEAM, 0.5 * W_BEAM, 0.5 * H_BEAM,
                                       R_SPH, mass, NX, NY, NZ) != 0)
        return -1;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_wx) {
            sphere_wx[i] = sphere_wy[i] = sphere_wz[i] = 0.0;
            sphere_tx[i] = sphere_ty[i] = sphere_tz[i] = 0.0;
            sphere_inertia[i] = 0.4 * mass * R_SPH * R_SPH;
        }
    }
    capture_x0();
    mark_bc();
    proto_bond_policy = BOND_POLICY_DISTANCE;
    proto_bond_rcut = SPACING * 1.01;
    proto_sphere_radius = R_SPH;
    proto_bond_mech_law = BOND_MECH_PARALLEL_MIN;
    proto_pp_interaction_law = PP_LAW_BOND_LED;
    proto_pb_enable_fn = proto_pb_enable_fs = 1;
    proto_pb_enable_mb = proto_pb_enable_mt = 1;
    proto_pb_bending_scale = 1.0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) return -2;
    if (bond_pb_calibrate_all(E_MAT, NU_MAT) != 0) return -3;
    for (b = 0; b < bond_num; ++b) {
        bond_sig_c[b] = 0.0;
        bond_tau_c[b] = 0.0;
    }
    return 0;
}

static double compute_dt(void)
{
    double kn = bond_kn[0];
    double m = mass_rho();
    double dt = 0.1 * sqrt(m / (kn + 1e-30));
    if (dt > 5.0e-7) dt = 5.0e-7;
    if (dt < 1.0e-8) dt = 1.0e-8;
    return dt;
}

static int run_qs(double *tip_out)
{
    int step, settle = 0;
    double dt, Fnow, ke, se, kese, resid, tip_prev = 0.0, tip_now;
    double Rx, Ry, Rz, My, react_err;
    double tip_eb_abs = fabs(tip_eb()) + 1e-30;
    dt = compute_dt();
    proto_dt = dt;
    proto_time = 0.0;
    printf("[EndBC] QS dt=%.3e fixed=%d tip=%d\n", dt, g_fixed_n, g_tip_n);

    for (step = 0; step <= STEPS_CAP; ++step) {
        Fnow = (proto_time < T_RAMP) ? FZ * (proto_time / T_RAMP) : FZ;
        sphere_clear_force();
        pp_apply_interaction_law();
        apply_tip_load(Fnow);
        dem_step();
        pin_fixed();
        dem_damp();
        accum_thy(dt);

        if (step % SAMPLE == 0) {
            tip_now = tip_uz();
            ke = kinetic();
            se = bond_pe();
            kese = (se > 0.0) ? ke / se : 0.0;
            resid = static_resid(Fnow);
            sphere_clear_force();
            pp_apply_interaction_law();
            apply_tip_load(Fnow);
            fixed_reaction(&Rx, &Ry, &Rz, &My);
            react_err = fabs(Rz - (-Fnow)) / (fabs(Fnow) + 1e-30);
            if (step % (SAMPLE * 10) == 0)
                printf("[EndBC] step=%d tip=%.4e resid=%.3e Rz=%.4e\n",
                       step, tip_now, resid, Rz);
            if (proto_time >= T_MIN && se > 0.0 && resid < RESID_TOL &&
                kese < KE_SE_TOL && react_err < REACT_TOL &&
                fabs(tip_now - tip_prev) / tip_eb_abs < TIP_RATE_TOL)
                settle++;
            else
                settle = 0;
            tip_prev = tip_now;
            if (settle >= 5) break;
        }
        proto_time += dt;
        if (proto_time > T_END) break;
        if (!isfinite(tip_uz())) return -5;
    }
    *tip_out = tip_uz();
    return 0;
}

/* Resultant of bond forces on spheres with |x0-x_ref|<tol (end section). */
static void section_resultant(double x_ref, double tol,
                              double *Fx, double *Fy, double *Fz, double *My)
{
    int i;
    *Fx = *Fy = *Fz = *My = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        if (fabs(g_x0[i] - x_ref) > tol) continue;
        *Fx += sphere_fx[i];
        *Fy += sphere_fy[i];
        *Fz += sphere_fz[i];
        *My += -(g_z0[i]) * sphere_fx[i];
        if (sphere_ty) *My += sphere_ty[i];
    }
}

static int count_bonds_of(int sid)
{
    int b, n = 0;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        if (bond_sphereA[b] == sid || bond_sphereB[b] == sid) n++;
    }
    return n;
}

static void tip_bond_force_on(int sid, double *fx, double *fy, double *fz,
                              double *fs_sum, double *fn_sum, double *mb_sum)
{
    /* After bond_compute: sphere_f includes all bonds; for tip share we also
     * sum |fs|/|fn|/|mb| on bonds incident to sid. */
    int b;
    *fx = sphere_fx[sid];
    *fy = sphere_fy[sid];
    *fz = sphere_fz[sid];
    *fs_sum = *fn_sum = *mb_sum = 0.0;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        if (bond_sphereA[b] != sid && bond_sphereB[b] != sid) continue;
        *fn_sum += fabs(bond_fn[b]);
        *fs_sum += fabs(bond_fs[b]);
        *mb_sum += fabs(bond_mb[b]);
    }
}

static void write_end_bc(double tip)
{
    char path[512];
    FILE *fp, *ft;
    int i, k;
    double xmin, xmax;
    double Rx, Ry, Rz, My_root;
    double Fx, Fy, Fz, My;
    double fi_each = FZ / (double)(g_tip_n > 0 ? g_tip_n : 1);
    double tip_fz_bond[16], tip_fs[16], tip_fn[16], tip_mb[16];
    double tip_fx[16], tip_fy[16];
    double max_tip_fs = 0, min_tip_fs = 1e300, sum_tip_fz = 0;
    double first_free_thy_max = 0, first_free_ux_max = 0;
    int n_first = 0;
    double x1;
    double ratio_tip;

    xmin = xmax = g_x0[0];
    for (i = 1; i < sphere_num; ++i) {
        if (g_x0[i] < xmin) xmin = g_x0[i];
        if (g_x0[i] > xmax) xmax = g_x0[i];
    }
    x1 = xmin + SPACING; /* first free station */

    /* Bond forces only (no tip load) then with tip load */
    sphere_clear_force();
    proto_dt = 0.0;
    bond_compute_force_parallel();

    snprintf(path, sizeof(path), "%s/report/end_spheres.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "end,id,x0,y0,z0,mode,ux,uy,uz,thy,vx,vy,vz,wx,wy,wz,"
                    "n_bonds,fx_bond,fy_bond,fz_bond,sum_abs_fn,sum_abs_fs,sum_abs_mb\n");
        for (k = 0; k < g_fixed_n; ++k) {
            int id = g_fixed_ids[k];
            double fxs, fys, fzs, sfs, sfn, smb;
            tip_bond_force_on(id, &fxs, &fys, &fzs, &sfs, &sfn, &smb);
            fprintf(fp,
                    "fixed,%d,%.16e,%.16e,%.16e,%d,%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%d,"
                    "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e\n",
                    id, g_x0[id], g_y0[id], g_z0[id],
                    (int)sphere_motion_mode[id],
                    sphere_x[id] - g_x0[id], sphere_y[id] - g_y0[id],
                    sphere_z[id] - g_z0[id], g_thy[id],
                    sphere_vx[id], sphere_vy[id], sphere_vz[id],
                    sphere_wx ? sphere_wx[id] : 0.0,
                    sphere_wy ? sphere_wy[id] : 0.0,
                    sphere_wz ? sphere_wz[id] : 0.0,
                    count_bonds_of(id), fxs, fys, fzs, sfn, sfs, smb);
        }
        for (k = 0; k < g_tip_n; ++k) {
            int id = g_tip_ids[k];
            tip_bond_force_on(id, &tip_fx[k], &tip_fy[k], &tip_fz_bond[k],
                              &tip_fs[k], &tip_fn[k], &tip_mb[k]);
            if (tip_fs[k] > max_tip_fs) max_tip_fs = tip_fs[k];
            if (tip_fs[k] < min_tip_fs) min_tip_fs = tip_fs[k];
            sum_tip_fz += tip_fz_bond[k];
            fprintf(fp,
                    "tip,%d,%.16e,%.16e,%.16e,%d,%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%d,"
                    "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e\n",
                    id, g_x0[id], g_y0[id], g_z0[id],
                    (int)sphere_motion_mode[id],
                    sphere_x[id] - g_x0[id], sphere_y[id] - g_y0[id],
                    sphere_z[id] - g_z0[id], g_thy[id],
                    sphere_vx[id], sphere_vy[id], sphere_vz[id],
                    sphere_wx ? sphere_wx[id] : 0.0,
                    sphere_wy ? sphere_wy[id] : 0.0,
                    sphere_wz ? sphere_wz[id] : 0.0,
                    count_bonds_of(id), tip_fx[k], tip_fy[k], tip_fz_bond[k],
                    tip_fn[k], tip_fs[k], tip_mb[k]);
        }
        fclose(fp);
    }

    /* Tip load share table */
    snprintf(path, sizeof(path), "%s/report/tip_load_share.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "id,y0,z0,F_applied_z,fz_bond_only,fz_bond_plus_load,"
                    "residual_z,sum_abs_fs_incident,n_bonds\n");
        sphere_clear_force();
        bond_compute_force_parallel();
        apply_tip_load(FZ);
        for (k = 0; k < g_tip_n; ++k) {
            int id = g_tip_ids[k];
            double fz_b = tip_fz_bond[k];
            double fz_tot = sphere_fz[id]; /* bond + load after apply */
            fprintf(fp, "%d,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%d\n",
                    id, g_y0[id], g_z0[id], fi_each, fz_b, fz_tot,
                    fz_tot, tip_fs[k], count_bonds_of(id));
        }
        fclose(fp);
    }

    /* Root reaction with bonds + no tip on fixed eval already done; recompute with tip */
    sphere_clear_force();
    bond_compute_force_parallel();
    apply_tip_load(FZ);
    fixed_reaction(&Rx, &Ry, &Rz, &My_root);

    /* End section resultants (bond-only on section spheres) */
    sphere_clear_force();
    bond_compute_force_parallel();

    snprintf(path, sizeof(path), "%s/report/end_section_FM.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "section,x,Fx,Fy,Fz,My,P_target,M_target,Fz_err,My_err\n");
        section_resultant(xmin, 1e-9, &Fx, &Fy, &Fz, &My);
        fprintf(fp, "fixed,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e\n",
                xmin, Fx, Fy, Fz, My, -FZ, FZ * L_BEAM,
                Fz - (-FZ), My - FZ * L_BEAM);
        section_resultant(xmax, 1e-9, &Fx, &Fy, &Fz, &My);
        fprintf(fp, "tip_bonds_only,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e\n",
                xmax, Fx, Fy, Fz, My, FZ, 0.0, Fz - FZ, My);
        /* tip bonds should ~ -P on tip spheres (resist load) */
        fclose(fp);
    }

    /* First free section kinematics vs root lock */
    for (i = 0; i < sphere_num; ++i) {
        double ux, th;
        if (fabs(g_x0[i] - x1) > 1e-9) continue;
        if (g_is_fixed[i]) continue;
        ux = sphere_x[i] - g_x0[i];
        th = g_thy[i];
        if (fabs(ux) > first_free_ux_max) first_free_ux_max = fabs(ux);
        if (fabs(th) > first_free_thy_max) first_free_thy_max = fabs(th);
        n_first++;
    }

    ratio_tip = fabs(tip_eb()) / (fabs(tip) + 1e-30);

    snprintf(path, sizeof(path), "%s/report/end_bc.txt", OUT_DIR);
    ft = fopen(path, "w");
    if (!ft) return;
    fprintf(ft, "End BC / load transfer diagnostic\n");
    fprintf(ft, "PARALLEL_MIN v0.1 unchanged; sp=0.005 2x2 P=%.3g\n\n", FZ);

    fprintf(ft, "=== BC policy (code) ===\n");
    fprintf(ft, "fixed: MOTION_UNSET + pin x=x0 each step; v=w=0; thy forced 0\n");
    fprintf(ft, "       => ALL translation AND rotation locked at root (4 spheres)\n");
    fprintf(ft, "tip:   MOTION_FREE; Fz = P/n_tip each step (equal share)\n");
    fprintf(ft, "n_fixed=%d n_tip=%d  P/n_tip=%.6e\n\n", g_fixed_n, g_tip_n, fi_each);

    fprintf(ft, "=== Tip load distribution ===\n");
    fprintf(ft, "equal share by construction: each tip sphere gets same Fz\n");
    fprintf(ft, "incident sum|Fs| range on tip spheres: min=%.6e max=%.6e ratio=%.4f\n",
            min_tip_fs, max_tip_fs,
            max_tip_fs / (min_tip_fs + 1e-30));
    fprintf(ft, "sum fz_bond on tip (no load)=%.6e  (expect ~ -P = %.6e)\n",
            sum_tip_fz, -FZ);
    fprintf(ft, "=> load NOT concentrated on 1 sphere; equal 4-way split.\n\n");

    fprintf(ft, "=== Fixed-end lock check (QS end) ===\n");
    for (k = 0; k < g_fixed_n; ++k) {
        int id = g_fixed_ids[k];
        fprintf(ft, "  id=%d y=%.4f z=%+.4f |u|=%.3e thy=%.3e mode=%d\n",
                id, g_y0[id], g_z0[id],
                sqrt(pow(sphere_x[id]-g_x0[id],2)+pow(sphere_y[id]-g_y0[id],2)+
                     pow(sphere_z[id]-g_z0[id],2)),
                g_thy[id], (int)sphere_motion_mode[id]);
    }
    fprintf(ft, "first free station x=xmin+sp: n=%d max|ux|=%.6e max|thy|=%.6e\n",
            n_first, first_free_ux_max, first_free_thy_max);
    fprintf(ft, "EB at x=sp: thy=P*sp*(2L-sp)/(2EI)=%.6e\n",
            FZ * SPACING * (2.0 * L_BEAM - SPACING) / (2.0 * E_MAT * I_cont()));
    fprintf(ft, "Root locks full section (u=0,thy=0) — correct for clamp, but\n");
    fprintf(ft, "4-point discrete clamp can add short-wavelength shear constraint\n");
    fprintf(ft, "over first spacing vs continuum.\n\n");

    fprintf(ft, "=== Global reaction (bonds+tip load) ===\n");
    fprintf(ft, "R=(%.6e,%.6e,%.6e)  target R=(0,0,%.6e)\n", Rx, Ry, Rz, -FZ);
    fprintf(ft, "My_root_from_fixed_f=%.6e  target M=P*L=%.6e\n",
            My_root, FZ * L_BEAM);
    fprintf(ft, "tip_DEM=%.6e tip_EB=%.6e |tip_EB/tip|=%.4f\n\n",
            tip, tip_eb(), ratio_tip);

    fprintf(ft, "=== Verdict on 23.7x source ===\n");
    {
        double load_skew = max_tip_fs / (min_tip_fs + 1e-30);
        int equal_ok = (g_tip_n == 4 && load_skew < 2.0);
        double tip_fz_err = fabs(sum_tip_fz - (-FZ));
        int tip_balance_ok = (tip_fz_err < 0.15 * fabs(FZ));
        /* Note: Rz on fixed spheres from sphere_f is bond force only;
         * pin constraint force is NOT stored — and QS often leaves Rerr~O(1).
         * Prefer tip bond sum and equal-split as load-path checks. */
        fprintf(ft, "tip equal-split: %s (Fs skew=%.2f, n_tip=%d, P/n=%.3e)\n",
                equal_ok ? "YES" : "NO", load_skew, g_tip_n, fi_each);
        fprintf(ft, "tip sum fz_bond vs -P: err=%.3e %s\n",
                tip_fz_err, tip_balance_ok ? "OK" : "CHECK");
        fprintf(ft, "fixed Rz from sphere_f=%.3e (pin reaction NOT in sphere_f; "
                "QS Rerr often large — not used as primary load-path test)\n", Rz);
        if (equal_ok && tip_balance_ok)
            fprintf(ft, "CONCLUSION: 23.7x NOT from single-sphere load injection\n"
                        "or missing tip balls. Load is equal 4-way; tip bond Fz~-P.\n"
                        "Fixed end locks all 4 spheres u+thy (full discrete clamp).\n"
                        "That clamp can add short-range constraint over first sp,\n"
                        "but primary stiffening remains lattice/Fs path — not unequal\n"
                        "end-force allocation. Bond Law unchanged.\n");
        else
            fprintf(ft, "CONCLUSION: inspect tip_load_share.csv / end_spheres.csv\n"
                        "for load-path anomaly.\n");
    }
    fclose(ft);
    printf("[EndBC] wrote %s/report/end_bc.txt\n", OUT_DIR);
}

int main(void)
{
    double tip;
    int rc;

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    printf("[EndBC] end BC/load transfer diag; no law change\n");

    if (prototype_initialize(16, 16, 4096, 16384) != 0) return 2;
    rc = setup();
    if (rc != 0) {
        printf("[EndBC] setup fail %d\n", rc);
        prototype_finalize();
        return 3;
    }
    printf("[EndBC] n_fixed=%d n_tip=%d (expect 4+4)\n", g_fixed_n, g_tip_n);
    rc = run_qs(&tip);
    if (rc != 0) {
        prototype_finalize();
        return 4;
    }
    write_end_bc(tip);
    prototype_finalize();
    free(g_x0); free(g_y0); free(g_z0); free(g_thy);
    printf("[EndBC] DONE tip=%.6e\n", tip);
    return 0;
}
