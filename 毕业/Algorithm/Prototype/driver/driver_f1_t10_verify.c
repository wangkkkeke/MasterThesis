/*
 * T10 unit/QS verify. Independent of T4/V2.
 * Does not overwrite Result/F1_T10.
 * Build: make f1_t10_verify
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
#include "fem_t10.h"

#define OUT_DIR "Result/F1_T10_Verify"
#define L_BEAM  1.0
#define W_BEAM  0.01
#define H_BEAM  0.01
#define E_MAT   6.0e10
#define NU_MAT  0.20
#define RHO_MAT 2000.0
#define FZ      (-1.0)
#define T_RAMP  2.0e-3
#define T_MIN   8.0e-2
#define T_END   1.8e-1
#define DAMP    100.0
#define CFL     0.32
#define STEPS_CAP 1500000
#define SAMPLE    2000
#define RESID_TOL 0.05
#define KE_SE_TOL 1.0e-3
#define PATCH_EPS 1.0e-4
#define PATCH_TOL 1.0e-3
#define VM_TOL    1.0e-6

static double *g_x0, *g_y0, *g_z0;
static int *g_tet10;
static int g_ntet10;
static double g_Lx, g_Ly, g_Lz;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\F1_T10_Verify mkdir Result\\F1_T10_Verify");
    system("if not exist Result\\F1_T10_Verify\\report mkdir Result\\F1_T10_Verify\\report");
    system("if not exist Result\\F1_T10_Verify\\curve mkdir Result\\F1_T10_Verify\\curve");
#else
    system("mkdir -p " OUT_DIR "/report " OUT_DIR "/curve");
#endif
}

static int vid(int ix, int iy, int iz, int nxp, int nyp)
{
    return ix + nxp * (iy + nyp * iz);
}

static void add_tet4(int *t4, int *nt, int a, int b, int c, int d)
{
    int k = (*nt) * 4;
    t4[k] = a; t4[k + 1] = b; t4[k + 2] = c; t4[k + 3] = d;
    (*nt)++;
}

typedef struct { int a, b, t, le; } Erec;

static int cmp_erec(const void *p, const void *q)
{
    const Erec *x = (const Erec *)p, *y = (const Erec *)q;
    if (x->a != y->a) return (x->a < y->a) ? -1 : 1;
    if (x->b != y->b) return (x->b < y->b) ? -1 : 1;
    return 0;
}

static int build_t10_mesh(int nx, int ny, int nz, double Lx, double Ly, double Lz)
{
    int ix, iy, iz, nxp = nx + 1, nyp = ny + 1, nzp = nz + 1;
    int nvert = nxp * nyp * nzp;
    int max_t4 = nx * ny * nz * 6;
    int *t4, nt4 = 0, nedge, i, e;
    Erec *er;
    double dx = Lx / (double)nx;
    double dy = Ly / (double)ny;
    double dz = Lz / (double)nz;
    static const int epair[6][2] = {
        { 0, 1 }, { 1, 2 }, { 2, 0 }, { 0, 3 }, { 1, 3 }, { 2, 3 }
    };

    g_Lx = Lx;
    g_Ly = Ly;
    g_Lz = Lz;
    if (nvert > proto_cap_node) return -1;
    node_num = nvert;
    tet_num = 0;
    for (iz = 0; iz < nzp; ++iz)
        for (iy = 0; iy < nyp; ++iy)
            for (ix = 0; ix < nxp; ++ix) {
                int id = vid(ix, iy, iz, nxp, nyp);
                node_x[id] = dx * (double)ix;
                node_y[id] = dy * (double)iy - 0.5 * Ly;
                node_z[id] = dz * (double)iz - 0.5 * Lz;
                node_vx[id] = node_vy[id] = node_vz[id] = 0.0;
                node_fx[id] = node_fy[id] = node_fz[id] = 0.0;
                node_mass[id] = 0.0;
            }

    t4 = (int *)malloc(sizeof(int) * (size_t)max_t4 * 4);
    if (!t4) return -1;
    for (iz = 0; iz < nz; ++iz)
        for (iy = 0; iy < ny; ++iy)
            for (ix = 0; ix < nx; ++ix) {
                int n000 = vid(ix, iy, iz, nxp, nyp);
                int n100 = vid(ix + 1, iy, iz, nxp, nyp);
                int n010 = vid(ix, iy + 1, iz, nxp, nyp);
                int n110 = vid(ix + 1, iy + 1, iz, nxp, nyp);
                int n001 = vid(ix, iy, iz + 1, nxp, nyp);
                int n101 = vid(ix + 1, iy, iz + 1, nxp, nyp);
                int n011 = vid(ix, iy + 1, iz + 1, nxp, nyp);
                int n111 = vid(ix + 1, iy + 1, iz + 1, nxp, nyp);
                /* 6-tet, body diagonal n000-n111; adjacent hex faces match. */
                add_tet4(t4, &nt4, n000, n100, n110, n111);
                add_tet4(t4, &nt4, n000, n110, n010, n111);
                add_tet4(t4, &nt4, n000, n010, n011, n111);
                add_tet4(t4, &nt4, n000, n011, n001, n111);
                add_tet4(t4, &nt4, n000, n001, n101, n111);
                add_tet4(t4, &nt4, n000, n101, n100, n111);
            }

    er = (Erec *)malloc(sizeof(Erec) * (size_t)nt4 * 6);
    if (!er) { free(t4); return -1; }
    nedge = 0;
    for (e = 0; e < nt4; ++e) {
        int v[4];
        v[0] = t4[e * 4]; v[1] = t4[e * 4 + 1];
        v[2] = t4[e * 4 + 2]; v[3] = t4[e * 4 + 3];
        for (i = 0; i < 6; ++i) {
            int a = v[epair[i][0]], b = v[epair[i][1]];
            er[nedge].a = (a < b) ? a : b;
            er[nedge].b = (a < b) ? b : a;
            er[nedge].t = e;
            er[nedge].le = i;
            nedge++;
        }
    }
    qsort(er, (size_t)nedge, sizeof(Erec), cmp_erec);

    g_ntet10 = nt4;
    free(g_tet10);
    g_tet10 = (int *)malloc(sizeof(int) * (size_t)nt4 * 10);
    if (!g_tet10) { free(t4); free(er); return -1; }
    for (e = 0; e < nt4; ++e) {
        g_tet10[e * 10 + 0] = t4[e * 4 + 0];
        g_tet10[e * 10 + 1] = t4[e * 4 + 1];
        g_tet10[e * 10 + 2] = t4[e * 4 + 2];
        g_tet10[e * 10 + 3] = t4[e * 4 + 3];
        g_tet10[e * 10 + 4] = g_tet10[e * 10 + 5] = -1;
        g_tet10[e * 10 + 6] = g_tet10[e * 10 + 7] = -1;
        g_tet10[e * 10 + 8] = g_tet10[e * 10 + 9] = -1;
    }

    i = 0;
    while (i < nedge) {
        int a = er[i].a, b = er[i].b, mid, j;
        if (node_num >= proto_cap_node) {
            free(t4); free(er); return -2;
        }
        mid = node_num++;
        node_x[mid] = 0.5 * (node_x[a] + node_x[b]);
        node_y[mid] = 0.5 * (node_y[a] + node_y[b]);
        node_z[mid] = 0.5 * (node_z[a] + node_z[b]);
        node_vx[mid] = node_vy[mid] = node_vz[mid] = 0.0;
        node_fx[mid] = node_fy[mid] = node_fz[mid] = 0.0;
        node_mass[mid] = 0.0;
        j = i;
        while (j < nedge && er[j].a == a && er[j].b == b) {
            g_tet10[er[j].t * 10 + 4 + er[j].le] = mid;
            j++;
        }
        i = j;
    }

    tet_num = nt4;
    for (e = 0; e < nt4; ++e) {
        tet_node1[e] = g_tet10[e * 10 + 0];
        tet_node2[e] = g_tet10[e * 10 + 1];
        tet_node3[e] = g_tet10[e * 10 + 2];
        tet_node4[e] = g_tet10[e * 10 + 3];
        tet_region[e] = REGION_FEM;
        for (i = 4; i < 10; ++i)
            if (g_tet10[e * 10 + i] < 0) {
                free(t4); free(er); return -3;
            }
    }
    free(t4);
    free(er);
    printf("[T10V] mesh nx=%d ny=%d nz=%d L=%.4g W=%.4g H=%.4g nnode=%d ntet=%d\n",
           nx, ny, nz, Lx, Ly, Lz, node_num, nt4);
    return 0;
}

static void capture_x0(void)
{
    int i;
    free(g_x0); free(g_y0); free(g_z0);
    g_x0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    for (i = 0; i < node_num; ++i) {
        g_x0[i] = node_x[i];
        g_y0[i] = node_y[i];
        g_z0[i] = node_z[i];
    }
}

static void clear_f(void)
{
    int i;
    for (i = 0; i < node_num; ++i)
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
}

static void tip_load(double Fnow)
{
    int i, n = 0;
    for (i = 0; i < node_num; ++i)
        if (fabs(g_x0[i] - g_Lx) < 1.0e-9) n++;
    if (n <= 0) return;
    for (i = 0; i < node_num; ++i)
        if (fabs(g_x0[i] - g_Lx) < 1.0e-9)
            node_fz[i] += Fnow / (double)n;
}

static double tip_uz(void)
{
    int i, n = 0;
    double s = 0;
    for (i = 0; i < node_num; ++i) {
        if (fabs(g_x0[i] - g_Lx) > 1.0e-9) continue;
        s += node_z[i] - g_z0[i];
        n++;
    }
    return (n > 0) ? s / (double)n : 0.0;
}

static int any_nan(void)
{
    int i;
    for (i = 0; i < node_num; ++i)
        if (!isfinite(node_z[i])) return 1;
    return 0;
}

static void zero_vel(void)
{
    int i;
    for (i = 0; i < node_num; ++i)
        node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
}

static double max_free_resid(void)
{
    int i;
    double b = 0, f;
    for (i = 0; i < node_num; ++i) {
        if (fem_t10_node_is_fixed(i)) continue;
        f = sqrt(node_fx[i] * node_fx[i] + node_fy[i] * node_fy[i]
               + node_fz[i] * node_fz[i]);
        if (f > b) b = f;
    }
    return b;
}

static double static_resid(double Fnow)
{
    clear_f();
    tip_load(Fnow);
    fem_t10_assemble_internal();
    return max_free_resid() / (fabs(FZ) + 1e-30);
}

static int on_box_face(int i, double tol)
{
    double x = g_x0[i], y = g_y0[i], z = g_z0[i];
    if (x <= tol || x >= g_Lx - tol) return 1;
    if (y <= -0.5 * g_Ly + tol || y >= 0.5 * g_Ly - tol) return 1;
    if (z <= -0.5 * g_Lz + tol || z >= 0.5 * g_Lz - tol) return 1;
    return 0;
}

static int run_patch(int *pass, double *fint_rel, double *sx_rel,
                     double *sy_rel, double *sz_rel, double *rx_rel)
{
    const double L = 0.01;
    const double A = L * L;
    const double eps = PATCH_EPS;
    const double sig = E_MAT * eps;
    const double Fref = sig * A;
    double s[6], fmax = 0.0, rx0 = 0.0, rxL = 0.0, se;
    int i, nint = 0, rc;

    *pass = 0;
    rc = build_t10_mesh(2, 2, 2, L, L, L);
    if (rc != 0) return rc;
    capture_x0();
    fem_t10_set_material(E_MAT, NU_MAT, RHO_MAT);
    fem_t10_set_damping(0.0);
    if (fem_t10_setup(g_tet10, g_ntet10) != 0) return -4;
    {
        int nflip = 0, nneg = 0;
        fem_t10_orient_stats(&nflip, &nneg);
        printf("[T10V] PATCH nflip=%d nneg_detJ=%d\n", nflip, nneg);
    }

    for (i = 0; i < node_num; ++i) {
        node_x[i] = g_x0[i] + eps * g_x0[i];
        node_y[i] = g_y0[i] - NU_MAT * eps * g_y0[i];
        node_z[i] = g_z0[i] - NU_MAT * eps * g_z0[i];
        node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
    }
    clear_f();
    fem_t10_assemble_internal();
    fem_t10_mean_stress(s);
    fem_t10_energies(NULL, &se);

    for (i = 0; i < node_num; ++i) {
        double f;
        if (g_x0[i] <= 1.0e-12) rx0 += node_fx[i];
        if (fabs(g_x0[i] - L) < 1.0e-9) rxL += node_fx[i];
        if (on_box_face(i, 1.0e-9)) continue;
        nint++;
        f = sqrt(node_fx[i] * node_fx[i] + node_fy[i] * node_fy[i]
               + node_fz[i] * node_fz[i]);
        if (f > fmax) fmax = f;
    }
    *fint_rel = fmax / (Fref + 1e-30);
    *sx_rel = fabs(s[0] - sig) / (fabs(sig) + 1e-30);
    *sy_rel = fabs(s[1]) / (fabs(sig) + 1e-30);
    *sz_rel = fabs(s[2]) / (fabs(sig) + 1e-30);
    *rx_rel = fabs(rxL + Fref) / (Fref + 1e-30);

    {
        int imax = -1, n_yface = 0, n_zface = 0;
        double fmax2 = 0.0, fymax = 0.0, fzmax = 0.0, sum_int = 0.0;
        double tol = 1.0e-9;
        for (i = 0; i < node_num; ++i) {
            double f, x = g_x0[i], y = g_y0[i], z = g_z0[i];
            int onx = (x <= tol || x >= L - tol);
            int ony = (y <= -0.5 * L + tol || y >= 0.5 * L - tol);
            int onz = (z <= -0.5 * L + tol || z >= 0.5 * L - tol);
            f = sqrt(node_fx[i] * node_fx[i] + node_fy[i] * node_fy[i]
                   + node_fz[i] * node_fz[i]);
            if (!onx && !ony && !onz) {
                sum_int += node_fx[i];
                if (f > fmax2) { fmax2 = f; imax = i; }
            } else if (ony && !onx) {
                n_yface++;
                if (f > fymax) fymax = f;
            } else if (onz && !onx && !ony) {
                n_zface++;
                if (f > fzmax) fzmax = f;
            }
        }
        if (imax >= 0)
            printf("[T10V] PATCH worst_int id=%d x=%.6e y=%.6e z=%.6e |f|=%.6e\n",
                   imax, g_x0[imax], g_y0[imax], g_z0[imax], fmax2);
        printf("[T10V] PATCH sum_int_fx=%.6e yface_fmax=%.6e zface_fmax=%.6e\n",
               sum_int, fymax, fzmax);
        *fint_rel = fmax2 / (Fref + 1e-30);
    }

    printf("[T10V] PATCH nint=%d se=%.6e Fref=%.6e\n", nint, se, Fref);
    printf("[T10V] PATCH fint_rel=%.3e sx_rel=%.3e sy_rel=%.3e sz_rel=%.3e rxL_rel=%.3e\n",
           *fint_rel, *sx_rel, *sy_rel, *sz_rel, *rx_rel);
    printf("[T10V] PATCH sxx=%.6e syy=%.6e szz=%.6e rx0=%.6e rxL=%.6e\n",
           s[0], s[1], s[2], rx0, rxL);

    *pass = (nint > 0
             && *fint_rel < PATCH_TOL
             && *sx_rel < PATCH_TOL
             && *sy_rel < PATCH_TOL
             && *sz_rel < PATCH_TOL
             && *rx_rel < PATCH_TOL) ? 1 : 0;
    return 0;
}

static int run_cantilever_qs(int *qs_pass, int *vol_pass, int *mass_pass,
                             double *vol, double *mass, double *tip,
                             double *ke, double *se, double *kese, double *resid,
                             int *steps, double *dt_out, int *nreset)
{
    const double Vexp = L_BEAM * W_BEAM * H_BEAM;
    const double Mexp = RHO_MAT * Vexp;
    double c = sqrt(E_MAT / RHO_MAT);
    double dx = L_BEAM / 20.0, dy = W_BEAM / 2.0, dz = H_BEAM / 2.0;
    double h, dt, Fnow, ke_now = 0, se_now = 0, resid_now = 0, tip_now;
    double kep = 0, last_peak = -1.0, kese_use;
    int step, settle = 0, rc, i, nf = 0, nt = 0, n_ke_reset = 0;
    FILE *hist;

    *qs_pass = *vol_pass = *mass_pass = 0;
    if (nreset) *nreset = 0;
    rc = build_t10_mesh(20, 2, 2, L_BEAM, W_BEAM, H_BEAM);
    if (rc != 0) return rc;
    capture_x0();
    fem_t10_set_material(E_MAT, NU_MAT, RHO_MAT);
    fem_t10_set_damping(DAMP);
    if (fem_t10_setup(g_tet10, g_ntet10) != 0) return -4;
    {
        int nflip = 0, nneg = 0;
        fem_t10_orient_stats(&nflip, &nneg);
        printf("[T10V] QS nflip=%d nneg_detJ=%d\n", nflip, nneg);
    }
    fem_t10_clear_bc();
    for (i = 0; i < node_num; ++i)
        if (g_x0[i] <= 1.0e-12) fem_t10_fix_node(i);

    *vol = fem_t10_volume();
    *mass = fem_t10_mass_sum();
    *vol_pass = (fabs(*vol - Vexp) / Vexp < VM_TOL) ? 1 : 0;
    *mass_pass = (fabs(*mass - Mexp) / Mexp < VM_TOL) ? 1 : 0;
    printf("[T10V] VOL=%.10e expect=%.10e pass=%s\n",
           *vol, Vexp, *vol_pass ? "YES" : "NO");
    printf("[T10V] MASS=%.10e expect=%.10e pass=%s\n",
           *mass, Mexp, *mass_pass ? "YES" : "NO");

    h = dx;
    if (dy < h) h = dy;
    if (dz < h) h = dz;
    h *= 0.5;
    dt = CFL * h / c;
    *dt_out = dt;
    proto_dt = dt;
    proto_time = 0.0;
    for (i = 0; i < node_num; ++i) {
        if (fem_t10_node_is_fixed(i)) nf++;
        if (fabs(g_x0[i] - L_BEAM) < 1.0e-9) nt++;
    }
    printf("[T10V] QS dt=%.3e n_fixed=%d n_tip=%d DAMP=%.0f DR=ke_peak\n",
           dt, nf, nt, DAMP);

    hist = fopen(OUT_DIR "/curve/qs_hist.csv", "w");
    if (hist) {
        fprintf(hist, "step,t,tip,resid,ke,se,ke_se\n");
        fflush(hist);
    }

    for (step = 0; step <= STEPS_CAP; ++step) {
        Fnow = (proto_time < T_RAMP) ? FZ * (proto_time / T_RAMP) : FZ;
        clear_f();
        tip_load(Fnow);
        fem_t10_step();
        if (any_nan()) {
            if (hist) fclose(hist);
            return -5;
        }
        if (proto_time > T_RAMP) {
            fem_t10_energies(&ke_now, &se_now);
            if (ke_now < kep && kep > 1e-16) {
                last_peak = kep;
                zero_vel();
                n_ke_reset++;
                ke_now = 0.0;
            }
            kep = ke_now;
        }
        if (step % SAMPLE == 0) {
            fem_t10_energies(&ke_now, &se_now);
            resid_now = static_resid(Fnow);
            tip_now = tip_uz();
            kese_use = (se_now > 0.0)
                ? ((last_peak >= 0.0) ? last_peak : ke_now) / se_now
                : 0.0;
            if (hist) {
                fprintf(hist, "%d,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e\n",
                        step, proto_time, tip_now, resid_now, ke_now, se_now,
                        kese_use);
                fflush(hist);
            }
            if (step % 20000 == 0)
                printf("[T10V] QS step=%d t=%.3e tip=%.4e resid=%.3e ke/se=%.3e ke=%.3e se=%.3e nDR=%d\n",
                       step, proto_time, tip_now, resid_now, kese_use,
                       ke_now, se_now, n_ke_reset);
            if (proto_time >= T_MIN && se_now > 0.0 &&
                resid_now < RESID_TOL &&
                kese_use < KE_SE_TOL)
                settle++;
            else
                settle = 0;
            if (settle >= 5) break;
        }
        proto_time += dt;
        if (proto_time > T_END) break;
    }

    fem_t10_energies(&ke_now, &se_now);
    resid_now = static_resid(FZ);
    *tip = tip_uz();
    *ke = (last_peak >= 0.0) ? last_peak : ke_now;
    *se = se_now;
    *kese = (se_now > 0.0) ? (*ke) / se_now : 0.0;
    *resid = resid_now;
    *steps = step;
    if (nreset) *nreset = n_ke_reset;
    *qs_pass = (isfinite(*tip) && se_now > 0.0 &&
                *kese < KE_SE_TOL && *resid < RESID_TOL) ? 1 : 0;
    if (hist) fclose(hist);
    printf("[T10V] QS end step=%d t=%.3e tip=%.6e resid=%.3e ke_peak=%.6e se=%.6e ke/se=%.3e nDR=%d pass=%s\n",
           step, proto_time, *tip, *resid, *ke, *se, *kese, n_ke_reset,
           *qs_pass ? "YES" : "NO");
    return 0;
}

int main(int argc, char **argv)
{
    const double I = W_BEAM * H_BEAM * H_BEAM * H_BEAM / 12.0;
    const double EI = E_MAT * I;
    const double w_eb = FZ * L_BEAM * L_BEAM * L_BEAM / (3.0 * EI);
    int patch_pass = 0, vol_pass = 0, mass_pass = 0, qs_pass = 0, all_pass;
    int rc, steps = 0, nreset = 0;
    double fint_rel = 0, sx_rel = 0, sy_rel = 0, sz_rel = 0, rx_rel = 0;
    double vol = 0, mass = 0, tip = 0, ke = 0, se = 0, kese = 0, resid = 0, dt = 0;
    FILE *rep;

    setvbuf(stdout, NULL, _IONBF, 0);
    printf("[T10V] T10 unit/QS verify  (no V2, no T4 change)\n");
    printf("[T10V] L=%.3f W=H=%.3f A=%.6e I=%.9e\n", L_BEAM, W_BEAM,
           W_BEAM * H_BEAM, I);
    printf("[T10V] E=%.3e nu=%.2f rho=%.0f P=%.1f EI=%.3f w_EB=%.6e\n",
           E_MAT, NU_MAT, RHO_MAT, FZ, EI, w_eb);
    ensure_dirs();

    if (prototype_initialize(16384, 8192, 8, 8) != 0) return 1;

    printf("[T10V] ---- patch (uniaxial stress, linear field) ----\n");
    rc = run_patch(&patch_pass, &fint_rel, &sx_rel, &sy_rel, &sz_rel, &rx_rel);
    printf("[T10V] PATCH rc=%d pass=%s\n", rc, patch_pass ? "YES" : "NO");

    if (argc > 1 && strcmp(argv[1], "patch") == 0) {
        printf("[T10V] patch-only, skip QS\n");
        fem_t10_free();
        free(g_x0); free(g_y0); free(g_z0); free(g_tet10);
        prototype_finalize();
        return patch_pass ? 0 : 2;
    }

    fem_t10_free();
    prototype_finalize();
    if (prototype_initialize(16384, 8192, 8, 8) != 0) return 1;

    printf("[T10V] ---- cantilever QS 20x2x2 ----\n");
    rc = run_cantilever_qs(&qs_pass, &vol_pass, &mass_pass,
                           &vol, &mass, &tip, &ke, &se, &kese, &resid,
                           &steps, &dt, &nreset);
    printf("[T10V] QS rc=%d\n", rc);

    all_pass = (patch_pass && vol_pass && mass_pass && qs_pass) ? 1 : 0;
    rep = fopen(OUT_DIR "/report/report.txt", "w");
    if (rep) {
        fprintf(rep, "phase=F1_T10_Verify\n");
        fprintf(rep, "L=%.16e W=%.16e H=%.16e A=%.16e I=%.16e\n",
                L_BEAM, W_BEAM, H_BEAM, W_BEAM * H_BEAM, I);
        fprintf(rep, "E=%.16e nu=%.16e rho=%.16e P=%.16e EI=%.16e w_EB=%.16e\n",
                E_MAT, NU_MAT, RHO_MAT, FZ, EI, w_eb);
        fprintf(rep, "T4_path,UNTOUCHED\n");
        fprintf(rep, "V2,NOT_THIS_PHASE\n");
        fprintf(rep, "DR_ke_peak,YES DAMP=%.16e CFL=%.16e nDR=%d hex_split=6tet\n",
                DAMP, CFL, nreset);
        fprintf(rep, "PATCH_PASS=%s fint_rel=%.16e sx_rel=%.16e sy_rel=%.16e sz_rel=%.16e rxL_rel=%.16e\n",
                patch_pass ? "YES" : "NO", fint_rel, sx_rel, sy_rel, sz_rel, rx_rel);
        fprintf(rep, "VOL_PASS=%s vol=%.16e vol_expect=%.16e\n",
                vol_pass ? "YES" : "NO", vol, L_BEAM * W_BEAM * H_BEAM);
        fprintf(rep, "MASS_PASS=%s mass=%.16e mass_expect=%.16e\n",
                mass_pass ? "YES" : "NO", mass, RHO_MAT * L_BEAM * W_BEAM * H_BEAM);
        fprintf(rep, "QS_PASS=%s steps=%d dt=%.16e t=%.16e\n",
                qs_pass ? "YES" : "NO", steps, dt, proto_time);
        fprintf(rep, "ke_peak=%.16e se=%.16e ke_se=%.16e resid=%.16e tip=%.16e\n",
                ke, se, kese, resid, tip);
        fprintf(rep, "EB_is_geometry_load_ref_only,YES\n");
        fprintf(rep, "err_tip_vs_EB=%.16e\n",
                fabs(tip - w_eb) / (fabs(w_eb) + 1e-30));
        fprintf(rep, "VERIFY_PASS=%s\n", all_pass ? "YES" : "NO");
        fclose(rep);
    }
    printf("[T10V] DONE PATCH=%s VOL=%s MASS=%s QS=%s ALL=%s\n",
           patch_pass ? "YES" : "NO", vol_pass ? "YES" : "NO",
           mass_pass ? "YES" : "NO", qs_pass ? "YES" : "NO",
           all_pass ? "YES" : "NO");
    printf("[T10V] tip=%.6e w_EB=%.6e (EB not a fail gate)\n", tip, w_eb);

    fem_t10_free();
    free(g_x0); free(g_y0); free(g_z0); free(g_tet10);
    prototype_finalize();
    return all_pass ? 0 : 2;
}
