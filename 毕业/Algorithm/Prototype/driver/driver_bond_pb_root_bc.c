/*
 * Root BC sensitivity: PARALLEL_MIN cantilever 2x2 P=-1.
 * A: u=0 and theta/omega locked (current)
 * B: u=0 per root sphere, rotation free
 * C: root section centroid translation fixed, rotation free (relatives may drift)
 * Bond Law unchanged. No T10/V2/BR2.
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

#define OUT_DIR   "Result/Bond_PB_Root_BC"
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
#define REACT_TOL 0.15
#define TIP_RATE_TOL 1.0e-5

enum { BC_A = 0, BC_B = 1, BC_C = 2 };

static double *g_x0, *g_y0, *g_z0, *g_thy;
static double g_cx0, g_cy0, g_cz0;
static int g_fixed_n, g_tip_n;
static int g_is_fixed[4096];
static int g_is_tip[4096];
static int g_bc_mode;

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

static double EI_cont(void)
{
    return E_MAT * I_cont();
}

static double tip_eb(void)
{
    return FZ * L_BEAM * L_BEAM * L_BEAM / (3.0 * E_MAT * I_cont());
}

static double thy_eb_tip(void)
{
    return FZ * L_BEAM * (2.0 * L_BEAM - L_BEAM) / (2.0 * E_MAT * I_cont());
}

static void free_x0(void)
{
    free(g_x0); g_x0 = 0;
    free(g_y0); g_y0 = 0;
    free(g_z0); g_z0 = 0;
    free(g_thy); g_thy = 0;
}

static int capture_x0(void)
{
    int i, n = 0;
    free_x0();
    g_x0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_thy = (double *)calloc((size_t)sphere_num, sizeof(double));
    if (!g_x0 || !g_y0 || !g_z0 || !g_thy) return -1;
    g_cx0 = g_cy0 = g_cz0 = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        g_x0[i] = sphere_x[i];
        g_y0[i] = sphere_y[i];
        g_z0[i] = sphere_z[i];
    }
    /* root centroid filled after mark_bc */
    (void)n;
    return 0;
}

static void mark_bc(void)
{
    int i;
    double xmin = 1e30, xmax = -1e30;
    g_fixed_n = g_tip_n = 0;
    g_cx0 = g_cy0 = g_cz0 = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_x[i] < xmin) xmin = sphere_x[i];
        if (sphere_x[i] > xmax) xmax = sphere_x[i];
        g_is_fixed[i] = g_is_tip[i] = 0;
    }
    for (i = 0; i < sphere_num; ++i) {
        if (fabs(sphere_x[i] - xmin) < 1e-9) {
            g_is_fixed[i] = 1;
            g_cx0 += g_x0[i];
            g_cy0 += g_y0[i];
            g_cz0 += g_z0[i];
            g_fixed_n++;
            if (g_bc_mode == BC_A)
                sphere_motion_mode[i] = MOTION_UNSET;
            else
                sphere_motion_mode[i] = MOTION_FREE; /* B,C: integrate rotation */
        } else if (fabs(sphere_x[i] - xmax) < 1e-9) {
            g_is_tip[i] = 1;
            sphere_motion_mode[i] = MOTION_FREE;
            g_tip_n++;
        } else {
            sphere_motion_mode[i] = MOTION_FREE;
        }
    }
    if (g_fixed_n > 0) {
        g_cx0 /= (double)g_fixed_n;
        g_cy0 /= (double)g_fixed_n;
        g_cz0 /= (double)g_fixed_n;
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

static void apply_root_bc(void)
{
    int i;
    if (g_bc_mode == BC_A) {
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
    } else if (g_bc_mode == BC_B) {
        /* pin each root sphere translation; keep omega/thy */
        for (i = 0; i < sphere_num; ++i) {
            if (!g_is_fixed[i]) continue;
            sphere_x[i] = g_x0[i];
            sphere_y[i] = g_y0[i];
            sphere_z[i] = g_z0[i];
            sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
            /* do NOT zero wx/wy/wz or thy */
        }
    } else { /* BC_C: fix section centroid translation only */
        double cx = 0, cy = 0, cz = 0, dx, dy, dz;
        for (i = 0; i < sphere_num; ++i) {
            if (!g_is_fixed[i]) continue;
            cx += sphere_x[i];
            cy += sphere_y[i];
            cz += sphere_z[i];
        }
        if (g_fixed_n <= 0) return;
        cx /= (double)g_fixed_n;
        cy /= (double)g_fixed_n;
        cz /= (double)g_fixed_n;
        dx = cx - g_cx0;
        dy = cy - g_cy0;
        dz = cz - g_cz0;
        for (i = 0; i < sphere_num; ++i) {
            if (!g_is_fixed[i]) continue;
            sphere_x[i] -= dx;
            sphere_y[i] -= dy;
            sphere_z[i] -= dz;
            /* remove mean velocity roughly */
            sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
        }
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

static double tip_thy(void)
{
    int i, n = 0;
    double s = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        if (!g_is_tip[i]) continue;
        s += g_thy[i];
        n++;
    }
    return (n > 0) ? s / (double)n : 0.0;
}

static double root_thy(void)
{
    int i, n = 0;
    double s = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        if (!g_is_fixed[i]) continue;
        s += g_thy[i];
        n++;
    }
    return (n > 0) ? s / (double)n : 0.0;
}

static double kinetic(void)
{
    int i;
    double ke = 0.0, m, I;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE &&
            !(g_is_fixed[i] && g_bc_mode != BC_A))
            continue;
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
        if (g_is_fixed[i]) continue;
        if (g_is_tip[i]) continue;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        rm = sqrt(sphere_fx[i] * sphere_fx[i] + sphere_fy[i] * sphere_fy[i] +
                  sphere_fz[i] * sphere_fz[i]) / fref;
        if (rm > rmax) rmax = rm;
    }
    return rmax;
}

static void fixed_Rz(double *Rz)
{
    int i;
    *Rz = 0.0;
    for (i = 0; i < sphere_num; ++i)
        if (g_is_fixed[i]) *Rz += sphere_fz[i];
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
    if (capture_x0() != 0) return -2;
    mark_bc();
    proto_bond_policy = BOND_POLICY_DISTANCE;
    proto_bond_rcut = SPACING * 1.01;
    proto_sphere_radius = R_SPH;
    proto_bond_mech_law = BOND_MECH_PARALLEL_MIN;
    proto_pp_interaction_law = PP_LAW_BOND_LED;
    proto_pb_enable_fn = proto_pb_enable_fs = 1;
    proto_pb_enable_mb = proto_pb_enable_mt = 1;
    proto_pb_bending_scale = 1.0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) return -3;
    if (bond_pb_calibrate_all(E_MAT, NU_MAT) != 0) return -4;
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
    double dt, Fnow, ke, se, kese, resid, tip_prev = 0.0, tip_now, Rz, react_err;
    double tip_eb_abs = fabs(tip_eb()) + 1e-30;
    dt = compute_dt();
    proto_dt = dt;
    proto_time = 0.0;
    for (step = 0; step <= STEPS_CAP; ++step) {
        Fnow = (proto_time < T_RAMP) ? FZ * (proto_time / T_RAMP) : FZ;
        sphere_clear_force();
        pp_apply_interaction_law();
        apply_tip_load(Fnow);
        dem_step();
        apply_root_bc();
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
            fixed_Rz(&Rz);
            react_err = fabs(Rz - (-Fnow)) / (fabs(Fnow) + 1e-30);
            if (step % (SAMPLE * 10) == 0)
                printf("[RootBC] mode=%d step=%d tip=%.4e resid=%.3e\n",
                       g_bc_mode, step, tip_now, resid);
            if (proto_time >= T_MIN && se > 0.0 && resid < RESID_TOL &&
                kese < KE_SE_TOL &&
                (react_err < REACT_TOL || g_bc_mode != BC_A) &&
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

/* Mid-beam kappa from ux(z) fit difference over two stations */
static double mid_kappa_ratio(void)
{
    double xmin = g_x0[0], xmax = g_x0[0];
    double x1, x2, th1 = 0, th2 = 0;
    int i, n1 = 0, n2 = 0;
    double s1z = 0, s1u = 0, s1zz = 0, s1zu = 0, s1 = 0;
    double s2z = 0, s2u = 0, s2zz = 0, s2zu = 0, s2 = 0;
    double keb;
    for (i = 1; i < sphere_num; ++i) {
        if (g_x0[i] < xmin) xmin = g_x0[i];
        if (g_x0[i] > xmax) xmax = g_x0[i];
    }
    x1 = xmin + 0.4 * (xmax - xmin);
    x2 = xmin + 0.6 * (xmax - xmin);
    for (i = 0; i < sphere_num; ++i) {
        double z = g_z0[i], ux = sphere_x[i] - g_x0[i];
        if (fabs(g_x0[i] - x1) < 0.6 * SPACING) {
            s1 += 1; s1z += z; s1u += ux; s1zz += z*z; s1zu += z*ux; n1++;
        }
        if (fabs(g_x0[i] - x2) < 0.6 * SPACING) {
            s2 += 1; s2z += z; s2u += ux; s2zz += z*z; s2zu += z*ux; n2++;
        }
    }
    if (n1 >= 2) {
        double det = s1 * s1zz - s1z * s1z;
        if (fabs(det) > 1e-30) th1 = (s1 * s1zu - s1z * s1u) / det;
    }
    if (n2 >= 2) {
        double det = s2 * s2zz - s2z * s2z;
        if (fabs(det) > 1e-30) th2 = (s2 * s2zu - s2z * s2u) / det;
    }
    keb = FZ * (L_BEAM - 0.5) / EI_cont();
    if (fabs(keb) < 1e-30 || fabs(x2 - x1) < 1e-30) return 0.0;
    return fabs(((th2 - th1) / (x2 - x1)) / keb);
}

typedef struct {
    const char *name;
    int mode;
    double tip, tip_ratio, theta_tip, theta_ratio, root_th;
    double kap_ratio, EI_eff, EI_ratio;
    double sum_fs, sum_mb, fs_over_mb;
} CaseOut;

static void bond_fs_mb(double *sfs, double *smb)
{
    int b;
    *sfs = *smb = 0.0;
    sphere_clear_force();
    proto_dt = 0.0;
    bond_compute_force_parallel();
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        *sfs += fabs(bond_fs[b]);
        *smb += fabs(bond_mb[b]);
    }
}

static int run_case(int mode, CaseOut *o)
{
    double tip;
    int rc;
    const char *names[] = {"A_u0_theta0", "B_u0_thetaFree", "C_centroid_thetaFree"};

    g_bc_mode = mode;
    memset(o, 0, sizeof(*o));
    o->name = names[mode];
    o->mode = mode;

    if (prototype_initialize(16, 16, 4096, 16384) != 0) return -1;
    rc = setup();
    if (rc != 0) {
        prototype_finalize();
        return rc;
    }
    printf("[RootBC] === case %s ===\n", o->name);
    rc = run_qs(&tip);
    if (rc != 0) {
        prototype_finalize();
        return rc;
    }
    o->tip = tip;
    o->tip_ratio = fabs(tip_eb()) / (fabs(tip) + 1e-30);
    o->theta_tip = tip_thy();
    o->theta_ratio = fabs(o->theta_tip) / (fabs(thy_eb_tip()) + 1e-30);
    o->root_th = root_thy();
    o->kap_ratio = mid_kappa_ratio();
    o->EI_eff = fabs(FZ) * L_BEAM * L_BEAM * L_BEAM / (3.0 * fabs(tip) + 1e-30);
    o->EI_ratio = o->EI_eff / EI_cont();
    bond_fs_mb(&o->sum_fs, &o->sum_mb);
    o->fs_over_mb = o->sum_fs / (o->sum_mb + 1e-30);

    printf("[RootBC] %s tip=%.4e ratio=%.2f th_tip=%.3e th/EB=%.3f "
           "k/kEB=%.3f EI_eff/EI=%.2f Fs/Mb=%.2f root_th=%.3e\n",
           o->name, o->tip, o->tip_ratio, o->theta_tip, o->theta_ratio,
           o->kap_ratio, o->EI_ratio, o->fs_over_mb, o->root_th);

    prototype_finalize();
    free_x0();
    return 0;
}

int main(void)
{
    CaseOut cases[3];
    int i;
    FILE *fp;
    char path[512];

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    printf("[RootBC] root BC sensitivity A/B/C; law unchanged\n");

    for (i = 0; i < 3; ++i) {
        if (run_case(i, &cases[i]) != 0) {
            printf("[RootBC] case %d failed\n", i);
            return 2 + i;
        }
    }

    snprintf(path, sizeof(path), "%s/report/root_bc.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "case,tip,tip_EB_over_tip,theta_tip,theta_over_EB,"
                    "root_thy,kappa_over_EB,EI_eff,EI_eff_over_EI,"
                    "sum_abs_fs,sum_abs_mb,fs_over_mb\n");
        for (i = 0; i < 3; ++i)
            fprintf(fp, "%s,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
                        "%.16e,%.16e,%.16e\n",
                    cases[i].name, cases[i].tip, cases[i].tip_ratio,
                    cases[i].theta_tip, cases[i].theta_ratio, cases[i].root_th,
                    cases[i].kap_ratio, cases[i].EI_eff, cases[i].EI_ratio,
                    cases[i].sum_fs, cases[i].sum_mb, cases[i].fs_over_mb);
        fclose(fp);
    }

    snprintf(path, sizeof(path), "%s/report/root_bc.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "Root BC sensitivity (PARALLEL_MIN v0.1 unchanged)\n");
        fprintf(fp, "sp=0.005 2x2 P=-1\n");
        fprintf(fp, "A: u=0 + theta/omega locked\n");
        fprintf(fp, "B: u=0 per root sphere, theta free\n");
        fprintf(fp, "C: root centroid translation fixed, theta free\n\n");
        for (i = 0; i < 3; ++i) {
            fprintf(fp, "%s:\n", cases[i].name);
            fprintf(fp, "  tip=%.6e  |tip_EB/tip|=%.4f\n",
                    cases[i].tip, cases[i].tip_ratio);
            fprintf(fp, "  theta_tip=%.6e  |th/th_EB|=%.4f  root_thy=%.6e\n",
                    cases[i].theta_tip, cases[i].theta_ratio, cases[i].root_th);
            fprintf(fp, "  |kappa/kappa_EB|~%.4f  EI_eff/EI=%.4f\n",
                    cases[i].kap_ratio, cases[i].EI_ratio);
            fprintf(fp, "  sum|Fs|/sum|Mb|=%.4f\n\n", cases[i].fs_over_mb);
        }
        fprintf(fp, "Verdict on root-lock contribution to ~24x:\n");
        {
            double rA = cases[0].tip_ratio;
            double rB = cases[1].tip_ratio;
            double rC = cases[2].tip_ratio;
            fprintf(fp, "  tip_EB/tip: A=%.2f  B=%.2f  C=%.2f\n", rA, rB, rC);
            if (rB < 0.5 * rA || rC < 0.5 * rA)
                fprintf(fp, "  Releasing root rotation cuts stiff factor a lot "
                            "=> root theta-lock is a MAJOR part of 24x.\n");
            else if (fabs(rB - rA) / rA < 0.15 && fabs(rC - rA) / rA < 0.15)
                fprintf(fp, "  A/B/C tip ratios similar => root theta-lock is NOT "
                            "the main source of 24x (lattice path dominates).\n");
            else
                fprintf(fp, "  Partial sensitivity; root lock contributes but "
                            "does not alone explain 24x.\n");
        }
        fclose(fp);
    }

    printf("[RootBC] DONE %s/report/root_bc.txt\n", OUT_DIR);
    return 0;
}
