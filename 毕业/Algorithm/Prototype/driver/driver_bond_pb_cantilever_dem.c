/*
 * PARALLEL_MIN vs SPRING_CENTER — pure DEM cantilever (no FEM/T10/V2/BR2).
 * L=1, W=H=0.01, E=6e10, nu=0.2, P=-1 N, sp=0.005.
 * Same SC topology for both laws. Report section census + tip/x-w/react/FnFsMbMt.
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

#define OUT_DIR   "Result/Bond_PB_Cantilever_DEM"
#define L_BEAM    1.0
#define W_BEAM    0.01
#define H_BEAM    0.01
#define E_MAT     6.0e10
#define NU_MAT    0.20
#define RHO_MAT   2000.0
#define FZ        (-1.0)
#define SPACING   0.005
#define R_SPH     (0.5 * SPACING)

#define T_RAMP    2.0e-3
#define T_MIN     8.0e-2
#define T_END     2.5e-1
#define SAMPLE    2000
#define STEPS_CAP 4000000
#define DEM_DAMP  0.995
#define RESID_TOL 0.05
#define KE_SE_TOL 1.0e-2
#define REACT_TOL 0.05
#define TIP_RATE_TOL 1.0e-5 /* |dtip| per SAMPLE window relative to |tip_EB| */

#define NX 200
#define NY 2
#define NZ 2

static double *g_x0, *g_y0, *g_z0;
static int g_fixed_n, g_tip_n;
static int g_is_fixed[4096];
static int g_is_tip[4096];

typedef struct {
    const char *name;
    int law;
    double tip;
    double tip_eb;
    double err_eb;
    double Rx, Ry, Rz;
    double max_fn, max_fs, max_mb, max_mt;
    double mean_abs_fn, mean_abs_fs, mean_abs_mb, mean_abs_mt;
    int n_bond_active;
    int qs;
    double resid, kese;
    int steps;
    double Weff, Heff, I_cont, I_sph;
    int n_sec, ny_sec, nz_sec, n_sph;
} CaseResult;

static void ensure_dirs(void)
{
    MKDIR("Result");
    MKDIR(OUT_DIR);
    MKDIR(OUT_DIR "/report");
    MKDIR(OUT_DIR "/curve");
}

static double sphere_mass_rho(void)
{
    return RHO_MAT * (4.0 / 3.0) * 3.14159265358979323846 * R_SPH * R_SPH * R_SPH;
}

static double I_continuum(void)
{
    return W_BEAM * H_BEAM * H_BEAM * H_BEAM / 12.0;
}

static double tip_eb(void)
{
    double I = I_continuum();
    return FZ * L_BEAM * L_BEAM * L_BEAM / (3.0 * E_MAT * I);
}

static double w_eb_at_x(double x)
{
    double I = I_continuum();
    double P = FZ;
    if (x < 0.0) x = 0.0;
    if (x > L_BEAM) x = L_BEAM;
    return P * x * x * (3.0 * L_BEAM - x) / (6.0 * E_MAT * I);
}

static void capture_x0(void)
{
    int i;
    free(g_x0); free(g_y0); free(g_z0);
    g_x0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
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
        g_is_fixed[i] = 0;
        g_is_tip[i] = 0;
    }
    for (i = 0; i < sphere_num; ++i) {
        if (fabs(sphere_x[i] - xmin) < 1e-9) {
            g_is_fixed[i] = 1;
            sphere_motion_mode[i] = MOTION_UNSET; /* not integrated */
            g_fixed_n++;
        } else if (fabs(sphere_x[i] - xmax) < 1e-9) {
            g_is_tip[i] = 1;
            sphere_motion_mode[i] = MOTION_FREE;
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
    for (i = 0; i < sphere_num; ++i) {
        if (g_is_tip[i])
            sphere_fz[i] += fi;
    }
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
    double pe = 0.0, un, us2, thb2;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        if (proto_bond_mech_law == BOND_MECH_PARALLEL_MIN) {
            un = 0.0;
            {
                int a = bond_sphereA[b], c = bond_sphereB[b];
                double dx = sphere_x[a] - sphere_x[c];
                double dy = sphere_y[a] - sphere_y[c];
                double dz = sphere_z[a] - sphere_z[c];
                double L = sqrt(dx * dx + dy * dy + dz * dz);
                un = L - bond_L0[b];
            }
            us2 = bond_usx[b] * bond_usx[b] + bond_usy[b] * bond_usy[b] +
                  bond_usz[b] * bond_usz[b];
            thb2 = bond_thbx[b] * bond_thbx[b] + bond_thby[b] * bond_thby[b] +
                   bond_thbz[b] * bond_thbz[b];
            pe += 0.5 * bond_pb_kn[b] * bond_A[b] * un * un;
            pe += 0.5 * bond_pb_ks[b] * bond_A[b] * us2;
            pe += 0.5 * bond_pb_kn[b] * bond_I[b] * thb2;
            pe += 0.5 * bond_pb_ks[b] * bond_J[b] * bond_tht[b] * bond_tht[b];
        } else {
            int a = bond_sphereA[b], c = bond_sphereB[b];
            double dx = sphere_x[a] - sphere_x[c];
            double dy = sphere_y[a] - sphere_y[c];
            double dz = sphere_z[a] - sphere_z[c];
            double L = sqrt(dx * dx + dy * dy + dz * dz);
            double st = L - bond_L0[b];
            pe += 0.5 * bond_kn[b] * st * st;
            if (bond_ks[b] > 0.0) {
                double ux = dx - bond_rx0[b];
                double uy = dy - bond_ry0[b];
                double uz = dz - bond_rz0[b];
                double nx = dx / (L + 1e-30), ny = dy / (L + 1e-30),
                       nz = dz / (L + 1e-30);
                double un = ux * nx + uy * ny + uz * nz;
                double usx = ux - un * nx, usy = uy - un * ny, usz = uz - un * nz;
                pe += 0.5 * bond_ks[b] * (usx * usx + usy * usy + usz * usz);
            }
        }
    }
    return pe;
}

static double static_resid(double Fnow)
{
    int i;
    double rmax = 0.0, rm, fref;
    fref = fabs(Fnow) + 1e-30;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        if (g_is_tip[i]) continue; /* tip has applied load */
        rm = sqrt(sphere_fx[i] * sphere_fx[i] + sphere_fy[i] * sphere_fy[i] +
                  sphere_fz[i] * sphere_fz[i]) / fref;
        if (rm > rmax) rmax = rm;
    }
    return rmax;
}

static void compute_reaction(double *Rx, double *Ry, double *Rz)
{
    int i;
    *Rx = *Ry = *Rz = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        if (!g_is_fixed[i]) continue;
        *Rx += sphere_fx[i];
        *Ry += sphere_fy[i];
        *Rz += sphere_fz[i];
    }
}

static void bond_stats(CaseResult *cr)
{
    int b, n = 0;
    double sfn = 0, sfs = 0, smb = 0, smt = 0;
    cr->max_fn = cr->max_fs = cr->max_mb = cr->max_mt = 0.0;
    for (b = 0; b < bond_num; ++b) {
        double afn, afs, amb, amt;
        if (bond_active[b] != BOND_ACTIVE) continue;
        n++;
        afn = fabs(bond_fn[b]);
        afs = fabs(bond_fs[b]);
        amb = bond_mb ? fabs(bond_mb[b]) : 0.0;
        amt = bond_mt ? fabs(bond_mt[b]) : 0.0;
        sfn += afn; sfs += afs; smb += amb; smt += amt;
        if (afn > cr->max_fn) cr->max_fn = afn;
        if (afs > cr->max_fs) cr->max_fs = afs;
        if (amb > cr->max_mb) cr->max_mb = amb;
        if (amt > cr->max_mt) cr->max_mt = amt;
    }
    cr->n_bond_active = n;
    cr->mean_abs_fn = (n > 0) ? sfn / n : 0.0;
    cr->mean_abs_fs = (n > 0) ? sfs / n : 0.0;
    cr->mean_abs_mb = (n > 0) ? smb / n : 0.0;
    cr->mean_abs_mt = (n > 0) ? smt / n : 0.0;
}

static void section_census(CaseResult *cr)
{
    int i, j, found;
    double ymin = 1e30, ymax = -1e30, zmin = 1e30, zmax = -1e30;
    double yvals[16], zvals[16];
    int ny = 0, nz = 0;
    double xmin, m, I;

    for (i = 0; i < sphere_num; ++i) {
        if (g_y0[i] < ymin) ymin = g_y0[i];
        if (g_y0[i] > ymax) ymax = g_y0[i];
        if (g_z0[i] < zmin) zmin = g_z0[i];
        if (g_z0[i] > zmax) zmax = g_z0[i];
        found = 0;
        for (j = 0; j < ny; ++j)
            if (fabs(yvals[j] - g_y0[i]) < 1e-9) { found = 1; break; }
        if (!found && ny < 16) yvals[ny++] = g_y0[i];
        found = 0;
        for (j = 0; j < nz; ++j)
            if (fabs(zvals[j] - g_z0[i]) < 1e-9) { found = 1; break; }
        if (!found && nz < 16) zvals[nz++] = g_z0[i];
    }
    cr->ny_sec = ny;
    cr->nz_sec = nz;
    cr->n_sec = ny * nz;
    cr->n_sph = sphere_num;
    cr->Weff = (ymax - ymin) + 2.0 * R_SPH;
    cr->Heff = (zmax - zmin) + 2.0 * R_SPH;
    cr->I_cont = I_continuum();
    xmin = g_x0[0];
    for (i = 1; i < sphere_num; ++i)
        if (g_x0[i] < xmin) xmin = g_x0[i];
    m = sphere_mass_rho();
    I = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        if (fabs(g_x0[i] - xmin) > 1e-9) continue;
        I += m * g_z0[i] * g_z0[i];
    }
    cr->I_sph = I;
}

static void write_xw(const char *lawname)
{
    char path[512];
    FILE *fp;
    int ix, i, n;
    double x, wsum, x0;
    snprintf(path, sizeof(path), "%s/curve/xw_%s.csv", OUT_DIR, lawname);
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "x,w_dem,w_eb\n");
    for (ix = 0; ix < NX; ++ix) {
        n = 0;
        wsum = 0.0;
        x = 0.0;
        for (i = 0; i < sphere_num; ++i) {
            /* plane index via x0 */
            x0 = g_x0[i];
            if (fabs(x0 - (R_SPH + ix * SPACING)) > 1e-7) continue;
            wsum += sphere_z[i] - g_z0[i];
            x += x0;
            n++;
        }
        if (n == 0) continue;
        x /= (double)n;
        wsum /= (double)n;
        fprintf(fp, "%.16e,%.16e,%.16e\n", x, wsum, w_eb_at_x(x));
    }
    fclose(fp);
}

static void write_bond_sample(const char *lawname)
{
    char path[512];
    FILE *fp;
    int b, n = 0;
    snprintf(path, sizeof(path), "%s/report/bond_sample_%s.csv", OUT_DIR, lawname);
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "bond,a,b,L0,fn,fs,mb,mt,active\n");
    for (b = 0; b < bond_num && n < 200; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        fprintf(fp, "%d,%d,%d,%.6e,%.6e,%.6e,%.6e,%.6e,%d\n",
                b, bond_sphereA[b], bond_sphereB[b], bond_L0[b],
                bond_fn[b], bond_fs[b],
                bond_mb ? bond_mb[b] : 0.0,
                bond_mt ? bond_mt[b] : 0.0,
                (int)bond_active[b]);
        n++;
    }
    fclose(fp);
}

static int setup_pack_and_bonds(int law)
{
    double mass, xmin, xmax, ymin, ymax, zmin, zmax;
    int b;

    mass = sphere_mass_rho();
    xmin = 0.0;
    xmax = L_BEAM;
    ymin = -0.5 * W_BEAM;
    ymax = 0.5 * W_BEAM;
    zmin = -0.5 * H_BEAM;
    zmax = 0.5 * H_BEAM;

    sphere_num = 0;
    bond_num = 0;
    if (sphere_generate_structured_box(xmin, ymin, zmin, xmax, ymax, zmax,
                                       R_SPH, mass, NX, NY, NZ) != 0)
        return -1;

    {
        int i;
        double I = 0.4 * mass * R_SPH * R_SPH;
        for (i = 0; i < sphere_num; ++i) {
            if (sphere_wx) {
                sphere_wx[i] = sphere_wy[i] = sphere_wz[i] = 0.0;
                sphere_tx[i] = sphere_ty[i] = sphere_tz[i] = 0.0;
                sphere_inertia[i] = (law == BOND_MECH_PARALLEL_MIN) ? I : 0.0;
            }
        }
    }

    capture_x0();
    mark_bc();

    proto_bond_policy = BOND_POLICY_DISTANCE;
    proto_bond_rcut = SPACING * 1.01;
    proto_sphere_radius = R_SPH;
    proto_bond_mech_law = law;
    proto_pp_interaction_law = PP_LAW_BOND_LED;

    if (bond_search_neighbor() != 0 || bond_create() != 0)
        return -2;

    if (law == BOND_MECH_PARALLEL_MIN) {
        if (bond_pb_calibrate_all(E_MAT, NU_MAT) != 0) return -3;
        for (b = 0; b < bond_num; ++b) {
            bond_sig_c[b] = 0.0;
            bond_tau_c[b] = 0.0;
        }
    } else {
        double kn = E_MAT * SPACING;
        double ks = kn / (2.0 * (1.0 + NU_MAT));
        for (b = 0; b < bond_num; ++b) {
            bond_kn[b] = kn;
            bond_ks[b] = ks;
            bond_ft[b] = 0.0;
            if (bond_mb) {
                bond_mb[b] = 0.0;
                bond_mt[b] = 0.0;
            }
        }
    }
    return 0;
}

static double compute_dt(void)
{
    double kn = E_MAT * SPACING;
    double m = sphere_mass_rho();
    double dt;
    if (proto_bond_mech_law == BOND_MECH_PARALLEL_MIN && bond_num > 0 &&
        bond_kn[0] > 0.0)
        kn = bond_kn[0];
    dt = 0.1 * sqrt(m / (kn + 1e-30));
    if (dt > 5.0e-7) dt = 5.0e-7;
    if (dt < 1.0e-8) dt = 1.0e-8;
    return dt;
}

static int run_qs(CaseResult *cr)
{
    int step, settle = 0;
    double dt, Fnow, ke, se, kese, resid, kep = 0, last_peak = -1.0;
    double tip_prev = 0.0, tip_now, Rx, Ry, Rz, react_err;
    double tip_eb_abs = fabs(tip_eb()) + 1e-30;
    dt = compute_dt();
    proto_dt = dt;
    proto_time = 0.0;
    printf("[PBCant] %s dt=%.3e n_sph=%d n_bond=%d fixed=%d tip=%d\n",
           cr->name, dt, sphere_num, bond_num, g_fixed_n, g_tip_n);

    for (step = 0; step <= STEPS_CAP; ++step) {
        Fnow = (proto_time < T_RAMP) ? FZ * (proto_time / T_RAMP) : FZ;
        sphere_clear_force();
        pp_apply_interaction_law();
        apply_tip_load(Fnow);
        dem_step();
        pin_fixed();
        dem_damp();

        if (step % SAMPLE == 0) {
            ke = kinetic();
            se = bond_pe();
            if (proto_time > T_RAMP && ke < kep && kep > 1e-20) {
                last_peak = kep;
                {
                    int i;
                    for (i = 0; i < sphere_num; ++i) {
                        if (sphere_motion_mode[i] != MOTION_FREE) continue;
                        sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
                        if (sphere_wx)
                            sphere_wx[i] = sphere_wy[i] = sphere_wz[i] = 0.0;
                    }
                }
                ke = 0.0;
            }
            kep = ke;
            kese = (se > 0.0)
                ? ((last_peak >= 0.0 ? last_peak : ke) / se) : 0.0;
            resid = static_resid(Fnow);
            tip_now = tip_uz();
            sphere_clear_force();
            pp_apply_interaction_law();
            apply_tip_load(Fnow);
            compute_reaction(&Rx, &Ry, &Rz);
            react_err = fabs(Rz - FZ) / (fabs(FZ) + 1e-30);
            /* restore: forces will be recomputed next step */
            if (step % 20000 == 0)
                printf("[PBCant] %s step=%d t=%.3e tip=%.4e resid=%.3e "
                       "ke/se=%.3e Rerr=%.3e\n",
                       cr->name, step, proto_time, tip_now, resid, kese,
                       react_err);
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

    sphere_clear_force();
    pp_apply_interaction_law();
    apply_tip_load(FZ);
    compute_reaction(&cr->Rx, &cr->Ry, &cr->Rz);
    bond_stats(cr);
    cr->tip = tip_uz();
    cr->tip_eb = tip_eb();
    cr->err_eb = fabs(cr->tip - cr->tip_eb) / (fabs(cr->tip_eb) + 1e-30);
    cr->resid = static_resid(FZ);
    se = bond_pe();
    ke = kinetic();
    cr->kese = (se > 0.0) ? ke / se : 0.0;
    cr->qs = (cr->resid < RESID_TOL && cr->kese < KE_SE_TOL) ? 1 : 0;
    cr->steps = step;
    section_census(cr);
    write_xw(cr->name);
    write_bond_sample(cr->name);
    printf("[PBCant] %s end tip=%.6e tip_EB=%.6e err=%.4f qs=%s Mb_max=%.3e\n",
           cr->name, cr->tip, cr->tip_eb, cr->err_eb,
           cr->qs ? "YES" : "NO", cr->max_mb);
    return 0;
}

static int run_case(int law, CaseResult *cr)
{
    int rc;
    memset(cr, 0, sizeof(*cr));
    cr->law = law;
    cr->name = (law == BOND_MECH_PARALLEL_MIN) ? "PARALLEL_MIN" : "SPRING_CENTER";

    if (prototype_initialize(16, 16, 4096, 16384) != 0) return -1;
    rc = setup_pack_and_bonds(law);
    if (rc != 0) {
        printf("[PBCant] setup fail rc=%d\n", rc);
        prototype_finalize();
        return rc;
    }
    rc = run_qs(cr);
    prototype_finalize();
    free(g_x0); g_x0 = 0;
    free(g_y0); g_y0 = 0;
    free(g_z0); g_z0 = 0;
    return rc;
}

static void write_compare(const CaseResult *a, const CaseResult *b)
{
    char path[512];
    FILE *fp;
    const CaseResult *spr = (a->law == BOND_MECH_SPRING_CENTER) ? a : b;
    const CaseResult *par = (a->law == BOND_MECH_PARALLEL_MIN) ? a : b;
    double mb_fs_max = (par->max_fs > 1e-30) ? (par->max_mb / par->max_fs) : 0.0;
    double mb_fs_mean = (par->mean_abs_fs > 1e-30)
                            ? (par->mean_abs_mb / par->mean_abs_fs) : 0.0;

    snprintf(path, sizeof(path), "%s/report/compare.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "tag=corrected\n");
    fprintf(fp, "PURE DEM cantilever — end-force QS (no imposed EB displacement field)\n");
    fprintf(fp, "no FEM/T10/V2/BR2; formal PARALLEL_MIN v0.1 us=trans+rot unchanged\n");
    fprintf(fp, "L=%.3g W=%.3g H=%.3g E=%.3e nu=%.2f P=%.3g sp=%.4g\n",
            L_BEAM, W_BEAM, H_BEAM, E_MAT, NU_MAT, FZ, SPACING);
    fprintf(fp, "SC grid NX=%d NY=%d NZ=%d (section ny*nz=%d)\n",
            NX, NY, NZ, NY * NZ);
    fprintf(fp, "SPRING kn=E*sp, ks=kn/(2(1+nu)); PARALLEL=v0.1 project calib\n");
    fprintf(fp, "EB tip/w ref only: tip=PL^3/(3EI), w=Px^2(3L-x)/(6EI); P=Fz=-1\n");
    fprintf(fp, "VOID: kinematic probe claim EI_dem~100*EI (inconsistent ux sign)\n\n");

    fprintf(fp, "--- section (from %s pack) ---\n", a->name);
    fprintf(fp, "n_sph=%d n_sec=%d ny=%d nz=%d Weff=%.6e Heff=%.6e\n",
            a->n_sph, a->n_sec, a->ny_sec, a->nz_sec, a->Weff, a->Heff);
    fprintf(fp, "I_continuum=%.6e I_sph_plane(mass*z^2)=%.6e\n",
            a->I_cont, a->I_sph);
    fprintf(fp, "note: with W=H=0.01 and sp=0.005, SC max section is 2x2=4 spheres\n\n");

    fprintf(fp, "=== corrected (this run) ===\n");
    fprintf(fp, "tip_EB=%.16e\n\n", tip_eb());
    fprintf(fp, "%-14s tip=% .6e err_EB=%.4f qs=%d resid=%.3e\n",
            a->name, a->tip, a->err_eb, a->qs, a->resid);
    fprintf(fp, "  R=(%.4e,%.4e,%.4e)  max Fn/Fs/Mb/Mt=%.3e/%.3e/%.3e/%.3e\n",
            a->Rx, a->Ry, a->Rz, a->max_fn, a->max_fs, a->max_mb, a->max_mt);
    fprintf(fp, "  mean|Fn/Fs/Mb/Mt|=%.3e/%.3e/%.3e/%.3e  n_bond=%d\n",
            a->mean_abs_fn, a->mean_abs_fs, a->mean_abs_mb, a->mean_abs_mt,
            a->n_bond_active);

    fprintf(fp, "%-14s tip=% .6e err_EB=%.4f qs=%d resid=%.3e\n",
            b->name, b->tip, b->err_eb, b->qs, b->resid);
    fprintf(fp, "  R=(%.4e,%.4e,%.4e)  max Fn/Fs/Mb/Mt=%.3e/%.3e/%.3e/%.3e\n",
            b->Rx, b->Ry, b->Rz, b->max_fn, b->max_fs, b->max_mb, b->max_mt);
    fprintf(fp, "  mean|Fn/Fs/Mb/Mt|=%.3e/%.3e/%.3e/%.3e  n_bond=%d\n",
            b->mean_abs_fn, b->mean_abs_fs, b->mean_abs_mb, b->mean_abs_mt,
            b->n_bond_active);

    fprintf(fp, "\nMb/Fs (PARALLEL_MIN): maxMb/maxFs=%.6e  mean|Mb|/mean|Fs|=%.6e\n",
            mb_fs_max, mb_fs_mean);
    fprintf(fp, "Mb check: PARALLEL max|Mb|=%.6e  SPRING max|Mb|=%.6e\n",
            par->max_mb, spr->max_mb);
    fprintf(fp, "closer_to_EB=%s\n",
            (a->err_eb <= b->err_eb) ? a->name : b->name);

    fprintf(fp, "\n=== legacy_inconsistent (prior cant numbers; same end-force QS) ===\n");
    fprintf(fp,
            "SPRING_CENTER  tip=-3.980000e-07 err_EB=0.9999 qs=1\n"
            "  max Fn/Fs/Mb/Mt=1.200e-07/2.500e-01/0.000e+00/0.000e+00\n"
            "PARALLEL_MIN   tip=-2.710815e-04 err_EB=0.9593 qs=1\n"
            "  max Fn/Fs/Mb/Mt=7.827e+00/3.657e-01/4.871e-03/0.000e+00\n"
            "  Mb/Fs max=1.332e-02\n"
            "note: tag marks era of voided EI~100EI kinematic probe; Bond Law unchanged\n");
    fclose(fp);

    snprintf(path, sizeof(path), "%s/report/compare.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "tag,law,tip,tip_eb,err_eb,qs,Rx,Ry,Rz,max_fn,max_fs,max_mb,max_mt,"
                "mean_fn,mean_fs,mean_mb,mean_mt,mb_over_fs_max,mb_over_fs_mean,"
                "n_bond,n_sec,Weff,Heff\n");
    {
        const CaseResult *r;
        int k;
        for (k = 0; k < 2; ++k) {
            double mfs_max, mfs_mean;
            r = (k == 0) ? a : b;
            mfs_max = (r->max_fs > 1e-30) ? (r->max_mb / r->max_fs) : 0.0;
            mfs_mean = (r->mean_abs_fs > 1e-30)
                           ? (r->mean_abs_mb / r->mean_abs_fs) : 0.0;
            fprintf(fp,
                    "corrected,%s,%.16e,%.16e,%.16e,%d,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%d,%d,%.16e,%.16e\n",
                    r->name, r->tip, r->tip_eb, r->err_eb, r->qs,
                    r->Rx, r->Ry, r->Rz,
                    r->max_fn, r->max_fs, r->max_mb, r->max_mt,
                    r->mean_abs_fn, r->mean_abs_fs, r->mean_abs_mb,
                    r->mean_abs_mt, mfs_max, mfs_mean,
                    r->n_bond_active, r->n_sec, r->Weff, r->Heff);
        }
        /* legacy rows for side-by-side */
        fprintf(fp,
                "legacy_inconsistent,SPRING_CENTER,-3.980000e-07,-6.6666666666666654e-03,"
                "0.9999403,1,0,0,-1,1.2e-07,0.25,0,0,5.023e-08,0.1247,0,0,0,0,1596,4,0.01,0.01\n");
        fprintf(fp,
                "legacy_inconsistent,PARALLEL_MIN,-2.710815e-04,-6.6666666666666654e-03,"
                "0.9593378,1,6.826e-04,0,7.354e-02,7.827,0.3657,4.871e-03,0,"
                "1.798,4.896e-02,1.119e-03,0,1.332e-02,2.286e-02,1596,4,0.01,0.01\n");
    }
    fclose(fp);
}

int main(void)
{
    CaseResult spring, parallel;
    int rc;

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    printf("[PBCant] tag=corrected end-force QS; void EI~100EI kinematic claim\n");
    printf("[PBCant] pure DEM cantilever SPRING vs PARALLEL_MIN vs EB tip\n");
    printf("[PBCant] P=%.1f sp=%.3f section=%dx%d  out=%s\n",
           FZ, SPACING, NY, NZ, OUT_DIR);

    rc = run_case(BOND_MECH_SPRING_CENTER, &spring);
    if (rc != 0) return 2;
    rc = run_case(BOND_MECH_PARALLEL_MIN, &parallel);
    if (rc != 0) return 3;

    write_compare(&spring, &parallel);
    printf("[PBCant] DONE closer=%s  SPRING_err=%.4f PARALLEL_err=%.4f "
           "PARALLEL_maxMb=%.3e\n",
           (parallel.err_eb <= spring.err_eb) ? "PARALLEL_MIN" : "SPRING_CENTER",
           spring.err_eb, parallel.err_eb, parallel.max_mb);
    return 0;
}
