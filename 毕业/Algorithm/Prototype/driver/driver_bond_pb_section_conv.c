/*
 * PARALLEL_MIN pure-DEM cantilever section convergence (no FEM/T10/V2/BR2).
 * Fixed: L=1, W=H=0.01, E=6e10, nu=0.2, P=-1 N.
 * Vary sp: 0.005 / 0.0025 / 1/600 → SC section ~2x2 / 4x4 / 6x6.
 * Bond Law: PARALLEL_MIN v0.1 unchanged.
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

#define OUT_DIR   "Result/Bond_PB_Section_Conv"
#define L_BEAM    1.0
#define W_BEAM    0.01
#define H_BEAM    0.01
#define E_MAT     6.0e10
#define NU_MAT    0.20
#define RHO_MAT   2000.0
#define FZ        (-1.0)

#define T_RAMP    2.0e-3
#define T_MIN     8.0e-2
#define T_END     2.5e-1
#define SAMPLE    2000
#define STEPS_CAP 4000000
#define DEM_DAMP  0.995
#define RESID_TOL 0.05
#define KE_SE_TOL 1.0e-2
#define REACT_TOL 0.15
#define TIP_RATE_TOL 2.0e-5

static double g_sp, g_R;
static int g_nx, g_ny, g_nz;
static double *g_x0, *g_y0, *g_z0;
static int *g_is_fixed, *g_is_tip;
static int g_fixed_n, g_tip_n;

typedef struct {
    double sp;
    int nx, ny, nz;
    double tip, tip_eb, err_eb;
    double max_mb, mean_mb;
    double Rx, Ry, Rz;
    int n_sph, n_bond, n_sec, qs, steps;
    double Weff, Heff, resid, kese;
    char tag[32];
} SecRow;

static void ensure_dirs(void)
{
    MKDIR("Result");
    MKDIR(OUT_DIR);
    MKDIR(OUT_DIR "/report");
    MKDIR(OUT_DIR "/curve");
}

static double mass_rho(void)
{
    return RHO_MAT * (4.0 / 3.0) * 3.14159265358979323846 * g_R * g_R * g_R;
}

static double I_cont(void)
{
    return W_BEAM * H_BEAM * H_BEAM * H_BEAM / 12.0;
}

static double tip_eb(void)
{
    return FZ * L_BEAM * L_BEAM * L_BEAM / (3.0 * E_MAT * I_cont());
}

static double w_eb_at_x(double x)
{
    double I = I_cont();
    if (x < 0.0) x = 0.0;
    if (x > L_BEAM) x = L_BEAM;
    return FZ * x * x * (3.0 * L_BEAM - x) / (6.0 * E_MAT * I);
}

static void free_bc(void)
{
    free(g_x0); g_x0 = 0;
    free(g_y0); g_y0 = 0;
    free(g_z0); g_z0 = 0;
    free(g_is_fixed); g_is_fixed = 0;
    free(g_is_tip); g_is_tip = 0;
}

static int capture_and_bc(void)
{
    int i;
    double xmin = 1e30, xmax = -1e30;
    free_bc();
    g_x0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_is_fixed = (int *)calloc((size_t)sphere_num, sizeof(int));
    g_is_tip = (int *)calloc((size_t)sphere_num, sizeof(int));
    if (!g_x0 || !g_y0 || !g_z0 || !g_is_fixed || !g_is_tip) return -1;
    g_fixed_n = g_tip_n = 0;
    for (i = 0; i < sphere_num; ++i) {
        g_x0[i] = sphere_x[i];
        g_y0[i] = sphere_y[i];
        g_z0[i] = sphere_z[i];
        if (sphere_x[i] < xmin) xmin = sphere_x[i];
        if (sphere_x[i] > xmax) xmax = sphere_x[i];
    }
    for (i = 0; i < sphere_num; ++i) {
        if (fabs(sphere_x[i] - xmin) < 1e-9) {
            g_is_fixed[i] = 1;
            sphere_motion_mode[i] = MOTION_UNSET;
            g_fixed_n++;
        } else if (fabs(sphere_x[i] - xmax) < 1e-9) {
            g_is_tip[i] = 1;
            sphere_motion_mode[i] = MOTION_FREE;
            g_tip_n++;
        } else {
            sphere_motion_mode[i] = MOTION_FREE;
        }
    }
    return 0;
}

static void apply_tip(double Fnow)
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
    int b, a, c;
    double pe = 0.0, dx, dy, dz, L, un, us2, thb2;
    for (b = 0; b < bond_num; ++b) {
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
        if (sphere_motion_mode[i] != MOTION_FREE || g_is_tip[i]) continue;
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

static void mb_stats(double *max_mb, double *mean_mb)
{
    int b, n = 0;
    double s = 0.0, m = 0.0, a;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = fabs(bond_mb[b]);
        s += a;
        if (a > m) m = a;
        n++;
    }
    *max_mb = m;
    *mean_mb = (n > 0) ? s / (double)n : 0.0;
}

static void write_xw(const char *tag)
{
    char path[512];
    FILE *fp;
    int i, j, nplane;
    double *xuniq, x, w;
    int nuniq = 0, k, found;

    xuniq = (double *)malloc(sizeof(double) * (size_t)(g_nx + 8));
    if (!xuniq) return;
    for (i = 0; i < sphere_num; ++i) {
        found = 0;
        for (k = 0; k < nuniq; ++k)
            if (fabs(xuniq[k] - g_x0[i]) < 1e-9) { found = 1; break; }
        if (!found && nuniq < g_nx + 8) xuniq[nuniq++] = g_x0[i];
    }
    /* sort xuniq ascending (simple insertion) */
    for (i = 1; i < nuniq; ++i) {
        x = xuniq[i];
        j = i - 1;
        while (j >= 0 && xuniq[j] > x) {
            xuniq[j + 1] = xuniq[j];
            j--;
        }
        xuniq[j + 1] = x;
    }

    snprintf(path, sizeof(path), "%s/curve/xw_%s.csv", OUT_DIR, tag);
    fp = fopen(path, "w");
    if (!fp) { free(xuniq); return; }
    fprintf(fp, "x,w_dem,w_eb\n");
    for (k = 0; k < nuniq; ++k) {
        nplane = 0;
        w = 0.0;
        x = xuniq[k];
        for (i = 0; i < sphere_num; ++i) {
            if (fabs(g_x0[i] - x) > 1e-9) continue;
            w += sphere_z[i] - g_z0[i];
            nplane++;
        }
        if (nplane == 0) continue;
        w /= (double)nplane;
        fprintf(fp, "%.16e,%.16e,%.16e\n", x, w, w_eb_at_x(x));
    }
    fclose(fp);
    free(xuniq);
}

static double compute_dt(void)
{
    double kn = E_MAT * g_sp;
    double m = mass_rho();
    double dt;
    if (bond_num > 0 && bond_kn[0] > 0.0) kn = bond_kn[0];
    dt = 0.08 * sqrt(m / (kn + 1e-30));
    if (dt > 4.0e-7) dt = 4.0e-7;
    if (dt < 5.0e-9) dt = 5.0e-9;
    return dt;
}

static int setup_case(double sp, int ny, int nz)
{
    int i, b;
    double mass, xmin, xmax, ymin, ymax, zmin, zmax;
    int nx;

    g_sp = sp;
    g_R = 0.5 * sp;
    g_ny = ny;
    g_nz = nz;
    /* sp = W/ny => (W-2R)/(ny-1)=sp when R=sp/2 */
    nx = (int)(L_BEAM / sp + 0.5);
    if (nx < 2) nx = 2;
    g_nx = nx;

    mass = mass_rho();
    xmin = 0.0;
    xmax = L_BEAM;
    ymin = -0.5 * W_BEAM;
    ymax = 0.5 * W_BEAM;
    zmin = -0.5 * H_BEAM;
    zmax = 0.5 * H_BEAM;

    sphere_num = 0;
    bond_num = 0;
    if (sphere_generate_structured_box(xmin, ymin, zmin, xmax, ymax, zmax,
                                       g_R, mass, nx, ny, nz) != 0)
        return -1;

    {
        double I = 0.4 * mass * g_R * g_R;
        for (i = 0; i < sphere_num; ++i) {
            sphere_wx[i] = sphere_wy[i] = sphere_wz[i] = 0.0;
            sphere_tx[i] = sphere_ty[i] = sphere_tz[i] = 0.0;
            sphere_inertia[i] = I;
        }
    }

    if (capture_and_bc() != 0) return -2;

    proto_bond_policy = BOND_POLICY_DISTANCE;
    proto_bond_rcut = sp * 1.01;
    proto_sphere_radius = g_R;
    proto_bond_mech_law = BOND_MECH_PARALLEL_MIN;
    proto_pp_interaction_law = PP_LAW_BOND_LED;

    if (bond_search_neighbor() != 0 || bond_create() != 0) return -3;
    if (bond_pb_calibrate_all(E_MAT, NU_MAT) != 0) return -4;
    for (b = 0; b < bond_num; ++b) {
        bond_sig_c[b] = 0.0;
        bond_tau_c[b] = 0.0;
    }
    return 0;
}

static int run_qs(SecRow *row)
{
    int step, settle = 0;
    double dt, Fnow, ke, se, kese, resid, kep = 0, last_peak = -1.0;
    double tip_prev = 0.0, tip_now, Rx, Ry, Rz, react_err;
    double tip_eb_abs = fabs(tip_eb()) + 1e-30;
    double ymin = 1e30, ymax = -1e30, zmin = 1e30, zmax = -1e30;
    int i;

    dt = compute_dt();
    proto_dt = dt;
    proto_time = 0.0;
    printf("[SecConv] %s dt=%.3e n=%d bond=%d sec=%dx%d fixed=%d tip=%d\n",
           row->tag, dt, sphere_num, bond_num, g_ny, g_nz, g_fixed_n, g_tip_n);

    for (step = 0; step <= STEPS_CAP; ++step) {
        Fnow = (proto_time < T_RAMP) ? FZ * (proto_time / T_RAMP) : FZ;
        sphere_clear_force();
        pp_apply_interaction_law();
        apply_tip(Fnow);
        dem_step();
        pin_fixed();
        dem_damp();

        if (step % SAMPLE == 0) {
            ke = kinetic();
            se = bond_pe();
            if (proto_time > T_RAMP && ke < kep && kep > 1e-20) {
                last_peak = kep;
                for (i = 0; i < sphere_num; ++i) {
                    if (sphere_motion_mode[i] != MOTION_FREE) continue;
                    sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
                    if (sphere_wx)
                        sphere_wx[i] = sphere_wy[i] = sphere_wz[i] = 0.0;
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
            apply_tip(Fnow);
            compute_reaction(&Rx, &Ry, &Rz);
            react_err = fabs(Rz - FZ) / (fabs(FZ) + 1e-30);
            if (step % 40000 == 0)
                printf("[SecConv] %s step=%d t=%.3e tip=%.4e resid=%.3e "
                       "Rerr=%.3e\n",
                       row->tag, step, proto_time, tip_now, resid, react_err);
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
    apply_tip(FZ);
    compute_reaction(&row->Rx, &row->Ry, &row->Rz);
    mb_stats(&row->max_mb, &row->mean_mb);
    row->tip = tip_uz();
    row->tip_eb = tip_eb();
    row->err_eb = fabs(row->tip - row->tip_eb) / (fabs(row->tip_eb) + 1e-30);
    row->resid = static_resid(FZ);
    se = bond_pe();
    ke = kinetic();
    row->kese = (se > 0.0) ? ke / se : 0.0;
    row->qs = (row->resid < RESID_TOL && row->kese < KE_SE_TOL) ? 1 : 0;
    row->steps = step;
    row->n_sph = sphere_num;
    row->n_bond = bond_num;
    row->n_sec = g_ny * g_nz;
    for (i = 0; i < sphere_num; ++i) {
        if (g_y0[i] < ymin) ymin = g_y0[i];
        if (g_y0[i] > ymax) ymax = g_y0[i];
        if (g_z0[i] < zmin) zmin = g_z0[i];
        if (g_z0[i] > zmax) zmax = g_z0[i];
    }
    row->Weff = (ymax - ymin) + 2.0 * g_R;
    row->Heff = (zmax - zmin) + 2.0 * g_R;
    write_xw(row->tag);
    printf("[SecConv] %s end tip=%.6e err=%.4f maxMb=%.3e qs=%s\n",
           row->tag, row->tip, row->err_eb, row->max_mb,
           row->qs ? "YES" : "NO");
    return 0;
}

static int run_one(double sp, int ny, int nz, SecRow *row)
{
    int need_s, need_b, rc;
    memset(row, 0, sizeof(*row));
    row->sp = sp;
    row->nx = (int)(L_BEAM / sp + 0.5);
    row->ny = ny;
    row->nz = nz;
    snprintf(row->tag, sizeof(row->tag), "sec%dx%d", ny, nz);

    need_s = row->nx * ny * nz + 64;
    need_b = need_s * 4 + 256;
    if (prototype_initialize(16, 16, need_s, need_b) != 0) return -1;
    rc = setup_case(sp, ny, nz);
    if (rc != 0) {
        printf("[SecConv] setup fail rc=%d\n", rc);
        prototype_finalize();
        free_bc();
        return rc;
    }
    row->nx = g_nx;
    rc = run_qs(row);
    prototype_finalize();
    free_bc();
    return rc;
}

static void write_summary(const SecRow *rows, int n)
{
    char path[512];
    FILE *fp;
    int i;
    snprintf(path, sizeof(path), "%s/report/section_conv.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "tag,sp,nx,ny,nz,n_sec,n_sph,n_bond,tip,tip_eb,err_eb,"
                    "max_mb,mean_mb,Rz,Weff,Heff,qs,steps,resid\n");
        for (i = 0; i < n; ++i) {
            const SecRow *r = &rows[i];
            fprintf(fp,
                    "%s,%.16e,%d,%d,%d,%d,%d,%d,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,%.16e,%d,%d,%.16e\n",
                    r->tag, r->sp, r->nx, r->ny, r->nz, r->n_sec, r->n_sph,
                    r->n_bond, r->tip, r->tip_eb, r->err_eb,
                    r->max_mb, r->mean_mb, r->Rz, r->Weff, r->Heff,
                    r->qs, r->steps, r->resid);
        }
        fclose(fp);
    }
    snprintf(path, sizeof(path), "%s/report/section_conv.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "PARALLEL_MIN section convergence (pure DEM)\n");
    fprintf(fp, "L=1 W=H=0.01 E=6e10 nu=0.2 P=-1; Bond Law v0.1 unchanged\n");
    fprintf(fp, "tip_EB=%.16e\n\n", tip_eb());
    for (i = 0; i < n; ++i) {
        const SecRow *r = &rows[i];
        fprintf(fp, "%s sp=%.6g grid=%dx%dx%d n_sec=%d n_sph=%d\n",
                r->tag, r->sp, r->nx, r->ny, r->nz, r->n_sec, r->n_sph);
        fprintf(fp, "  tip=%.6e err_EB=%.4f maxMb=%.4e meanMb=%.4e qs=%d\n",
                r->tip, r->err_eb, r->max_mb, r->mean_mb, r->qs);
        fprintf(fp, "  Weff=%.4e Heff=%.4e Rz=%.4e\n\n",
                r->Weff, r->Heff, r->Rz);
    }
    if (n >= 2) {
        fprintf(fp, "trend tip: ");
        for (i = 0; i < n; ++i)
            fprintf(fp, "%s=%.4e%s", rows[i].tag, rows[i].tip,
                    (i + 1 < n) ? " -> " : "\n");
        fprintf(fp, "trend err: ");
        for (i = 0; i < n; ++i)
            fprintf(fp, "%s=%.4f%s", rows[i].tag, rows[i].err_eb,
                    (i + 1 < n) ? " -> " : "\n");
        fprintf(fp, "toward_EB=%s\n",
                (rows[n - 1].err_eb < rows[0].err_eb) ? "YES_err_decreased"
                                                       : "NO_err_not_decreased");
    }
    fclose(fp);
}

int main(void)
{
    SecRow rows[3];
    int rc;

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    printf("[SecConv] PARALLEL_MIN section conv 2x2 / 4x4 / 6x6\n");
    printf("[SecConv] tip_EB=%.6e out=%s\n", tip_eb(), OUT_DIR);

    /* sp = W/n_sec_side */
    rc = run_one(0.005, 2, 2, &rows[0]);
    if (rc != 0) return 2;
    rc = run_one(0.0025, 4, 4, &rows[1]);
    if (rc != 0) return 3;
    rc = run_one(W_BEAM / 6.0, 6, 6, &rows[2]);
    if (rc != 0) return 4;

    write_summary(rows, 3);
    printf("[SecConv] DONE err: 2x2=%.4f 4x4=%.4f 6x6=%.4f toward=%s\n",
           rows[0].err_eb, rows[1].err_eb, rows[2].err_eb,
           (rows[2].err_eb < rows[0].err_eb) ? "YES" : "NO");
    return 0;
}
