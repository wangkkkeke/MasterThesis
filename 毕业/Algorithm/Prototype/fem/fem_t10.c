#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "fem_t10.h"

static double *g_x0, *g_y0, *g_z0;
static char *g_fixed;
static int *g_tet; /* 10 * ntet */
static int g_ntet, g_nalloc;
static double g_E = 6.0e10, g_nu = 0.20, g_rho = 2000.0, g_damp = 0.0;
static double g_se = 0.0;
static double g_vol = 0.0;
static double g_stress_mean[6];
static int g_nflip = 0, g_nneg = 0;

void fem_t10_set_material(double E, double nu, double rho)
{
    g_E = E;
    g_nu = nu;
    g_rho = rho;
}

void fem_t10_set_damping(double alpha)
{
    g_damp = alpha;
}

static void isotropic_C(double C[6][6])
{
    double lam, mu;
    int i, j;
    mu = g_E / (2.0 * (1.0 + g_nu));
    lam = g_E * g_nu / ((1.0 + g_nu) * (1.0 - 2.0 * g_nu));
    for (i = 0; i < 6; ++i)
        for (j = 0; j < 6; ++j)
            C[i][j] = 0.0;
    C[0][0] = C[1][1] = C[2][2] = lam + 2.0 * mu;
    C[0][1] = C[0][2] = C[1][0] = C[1][2] = C[2][0] = C[2][1] = lam;
    C[3][3] = C[4][4] = C[5][5] = mu;
}

static void t10_shape(const double L[4], double N[10], double dNdL[10][4])
{
    int a, k;
    for (a = 0; a < 10; ++a)
        for (k = 0; k < 4; ++k)
            dNdL[a][k] = 0.0;
    N[0] = L[0] * (2.0 * L[0] - 1.0);
    N[1] = L[1] * (2.0 * L[1] - 1.0);
    N[2] = L[2] * (2.0 * L[2] - 1.0);
    N[3] = L[3] * (2.0 * L[3] - 1.0);
    N[4] = 4.0 * L[0] * L[1];
    N[5] = 4.0 * L[1] * L[2];
    N[6] = 4.0 * L[2] * L[0];
    N[7] = 4.0 * L[0] * L[3];
    N[8] = 4.0 * L[1] * L[3];
    N[9] = 4.0 * L[2] * L[3];
    dNdL[0][0] = 4.0 * L[0] - 1.0;
    dNdL[1][1] = 4.0 * L[1] - 1.0;
    dNdL[2][2] = 4.0 * L[2] - 1.0;
    dNdL[3][3] = 4.0 * L[3] - 1.0;
    dNdL[4][0] = 4.0 * L[1];
    dNdL[4][1] = 4.0 * L[0];
    dNdL[5][1] = 4.0 * L[2];
    dNdL[5][2] = 4.0 * L[1];
    dNdL[6][2] = 4.0 * L[0];
    dNdL[6][0] = 4.0 * L[2];
    dNdL[7][0] = 4.0 * L[3];
    dNdL[7][3] = 4.0 * L[0];
    dNdL[8][1] = 4.0 * L[3];
    dNdL[8][3] = 4.0 * L[1];
    dNdL[9][2] = 4.0 * L[3];
    dNdL[9][3] = 4.0 * L[2];
}

static int invert3(const double A[3][3], double inv[3][3], double *det)
{
    double d;
    d = A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1])
      - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
      + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0]);
    *det = d;
    if (fabs(d) < 1e-30) return -1;
    inv[0][0] = (A[1][1] * A[2][2] - A[1][2] * A[2][1]) / d;
    inv[0][1] = (A[0][2] * A[2][1] - A[0][1] * A[2][2]) / d;
    inv[0][2] = (A[0][1] * A[1][2] - A[0][2] * A[1][1]) / d;
    inv[1][0] = (A[1][2] * A[2][0] - A[1][0] * A[2][2]) / d;
    inv[1][1] = (A[0][0] * A[2][2] - A[0][2] * A[2][0]) / d;
    inv[1][2] = (A[0][2] * A[1][0] - A[0][0] * A[1][2]) / d;
    inv[2][0] = (A[1][0] * A[2][1] - A[1][1] * A[2][0]) / d;
    inv[2][1] = (A[0][1] * A[2][0] - A[0][0] * A[2][1]) / d;
    inv[2][2] = (A[0][0] * A[1][1] - A[0][1] * A[1][0]) / d;
    return 0;
}

static int t10_dNdx(const int *nid, const double L[4],
                    double N[10], double dNdx[10][3], double *detJ)
{
    double dNdL[10][4], dNdxi[10][3];
    double J[3][3], invJ[3][3];
    double xa[10], ya[10], za[10];
    int a, i, j;

    t10_shape(L, N, dNdL);
    for (a = 0; a < 10; ++a) {
        xa[a] = g_x0[nid[a]];
        ya[a] = g_y0[nid[a]];
        za[a] = g_z0[nid[a]];
        dNdxi[a][0] = dNdL[a][1] - dNdL[a][0];
        dNdxi[a][1] = dNdL[a][2] - dNdL[a][0];
        dNdxi[a][2] = dNdL[a][3] - dNdL[a][0];
    }
    for (i = 0; i < 3; ++i)
        for (j = 0; j < 3; ++j)
            J[i][j] = 0.0;
    for (a = 0; a < 10; ++a) {
        J[0][0] += dNdxi[a][0] * xa[a];
        J[0][1] += dNdxi[a][1] * xa[a];
        J[0][2] += dNdxi[a][2] * xa[a];
        J[1][0] += dNdxi[a][0] * ya[a];
        J[1][1] += dNdxi[a][1] * ya[a];
        J[1][2] += dNdxi[a][2] * ya[a];
        J[2][0] += dNdxi[a][0] * za[a];
        J[2][1] += dNdxi[a][1] * za[a];
        J[2][2] += dNdxi[a][2] * za[a];
    }
    if (invert3(J, invJ, detJ) != 0) return -1;
    for (a = 0; a < 10; ++a) {
        dNdx[a][0] = invJ[0][0] * dNdxi[a][0] + invJ[1][0] * dNdxi[a][1]
                   + invJ[2][0] * dNdxi[a][2];
        dNdx[a][1] = invJ[0][1] * dNdxi[a][0] + invJ[1][1] * dNdxi[a][1]
                   + invJ[2][1] * dNdxi[a][2];
        dNdx[a][2] = invJ[0][2] * dNdxi[a][0] + invJ[1][2] * dNdxi[a][1]
                   + invJ[2][2] * dNdxi[a][2];
    }
    return 0;
}

/* Flip vertices 0-1 and the edge mids that move with them. */
static void tet10_swap01(int *n)
{
    int t;
    t = n[0]; n[0] = n[1]; n[1] = t;
    t = n[5]; n[5] = n[6]; n[6] = t;
    t = n[7]; n[7] = n[8]; n[8] = t;
}

static double tet10_detJ0(const int *nid)
{
    static const double A = 0.5854101966249685;
    static const double B = 0.1381966011250105;
    const double L[4] = { A, B, B, B };
    double N[10], dNdx[10][3], detJ;
    if (t10_dNdx(nid, L, N, dNdx, &detJ) != 0) return 0.0;
    return detJ;
}

void fem_t10_orient_stats(int *nflip, int *nneg)
{
    if (nflip) *nflip = g_nflip;
    if (nneg) *nneg = g_nneg;
}

void fem_t10_shape_N(const double L[4], double N[10])
{
    double dNdL[10][4];
    t10_shape(L, N, dNdL);
}

int fem_t10_ntet(void)
{
    return g_ntet;
}

int fem_t10_tet_nodes(int e, int nid[10])
{
    int a;
    if (!g_tet || !nid || e < 0 || e >= g_ntet) return -1;
    for (a = 0; a < 10; ++a) nid[a] = g_tet[e * 10 + a];
    return 0;
}

void fem_t10_free(void)
{
    free(g_x0); free(g_y0); free(g_z0); free(g_fixed); free(g_tet);
    g_x0 = g_y0 = g_z0 = 0;
    g_fixed = 0;
    g_tet = 0;
    g_ntet = g_nalloc = 0;
    g_vol = 0.0;
    g_se = 0.0;
    g_nflip = 0;
    g_nneg = 0;
}

int fem_t10_setup(const int *tet10, int ntet)
{
    static const double A = 0.5854101966249685;
    static const double B = 0.1381966011250105;
    static const double Wg = 1.0 / 24.0;
    const double Lg[4][4] = {
        { A, B, B, B }, { B, A, B, B }, { B, B, A, B }, { B, B, B, A }
    };
    int e, a, g, i;

    fem_t10_free();
    if (!tet10 || ntet <= 0 || node_num <= 0) return -1;

    g_ntet = ntet;
    g_nalloc = node_num;
    g_x0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_fixed = (char *)calloc((size_t)node_num, 1);
    g_tet = (int *)malloc(sizeof(int) * (size_t)ntet * 10);
    if (!g_x0 || !g_y0 || !g_z0 || !g_fixed || !g_tet) {
        fem_t10_free();
        return -1;
    }
    memcpy(g_tet, tet10, sizeof(int) * (size_t)ntet * 10);
    g_vol = 0.0;
    g_nflip = 0;
    g_nneg = 0;
    for (i = 0; i < node_num; ++i) {
        g_x0[i] = node_x[i];
        g_y0[i] = node_y[i];
        g_z0[i] = node_z[i];
        node_mass[i] = 0.0;
    }

    for (e = 0; e < ntet; ++e) {
        int *nid = g_tet + e * 10;
        if (tet10_detJ0(nid) < 0.0) {
            tet10_swap01(nid);
            g_nflip++;
        }
        if (tet10_detJ0(nid) <= 0.0) g_nneg++;
    }

    for (e = 0; e < ntet; ++e) {
        const int *nid = g_tet + e * 10;
        double Vol = 0.0;
        for (g = 0; g < 4; ++g) {
            double N[10], dNdx[10][3], detJ;
            if (t10_dNdx(nid, Lg[g], N, dNdx, &detJ) != 0) continue;
            if (detJ <= 0.0) continue;
            Vol += Wg * detJ;
        }
        if (Vol <= 0.0) continue;
        g_vol += Vol;
        for (a = 0; a < 10; ++a)
            node_mass[nid[a]] += g_rho * Vol / 10.0;
    }
    {
        double mtot = 0.0, mmin = 1e99;
        int nnegm = 0;
        for (i = 0; i < node_num; ++i) {
            mtot += node_mass[i];
            if (node_mass[i] < mmin) mmin = node_mass[i];
            if (node_mass[i] <= 0.0) nnegm++;
        }
        printf("[T10] setup nodes=%d tets=%d mtot=%.6e mmin=%.3e nneg_mass=%d nflip=%d nneg_detJ=%d\n",
               node_num, ntet, mtot, mmin, nnegm, g_nflip, g_nneg);
    }
    {
        int nvar = 0;
        for (e = 0; e < ntet && e < 8; ++e) {
            const int *nid = g_tet + e * 10;
            double d0 = 0.0, dmin = 1e99, dmax = -1e99;
            for (g = 0; g < 4; ++g) {
                double N[10], dNdx[10][3], detJ;
                if (t10_dNdx(nid, Lg[g], N, dNdx, &detJ) != 0) continue;
                if (g == 0) d0 = detJ;
                if (detJ < dmin) dmin = detJ;
                if (detJ > dmax) dmax = detJ;
            }
            if (d0 != 0.0 && (dmax - dmin) / (fabs(d0) + 1e-30) > 1e-8) nvar++;
            if (e == 0)
                printf("[T10] tet0 detJ min=%.6e max=%.6e relspan=%.3e\n",
                       dmin, dmax, (dmax - dmin) / (fabs(d0) + 1e-30));
        }
        if (nvar)
            printf("[T10] detJ varies in %d/%d sampled tets\n", nvar, ntet < 8 ? ntet : 8);
    }
    return 0;
}

void fem_t10_clear_bc(void)
{
    int i;
    if (!g_fixed) return;
    for (i = 0; i < g_nalloc; ++i) g_fixed[i] = 0;
}

void fem_t10_fix_node(int nid)
{
    if (!g_fixed || nid < 0 || nid >= node_num) return;
    g_fixed[nid] = 1;
}

int fem_t10_node_is_fixed(int nid)
{
    if (!g_fixed || nid < 0 || nid >= node_num) return 0;
    return g_fixed[nid] ? 1 : 0;
}

static void assemble(void)
{
    static const double A = 0.5854101966249685;
    static const double B = 0.1381966011250105;
    static const double Wg = 1.0 / 24.0;
    const double Lg[4][4] = {
        { A, B, B, B }, { B, A, B, B }, { B, B, A, B }, { B, B, B, A }
    };
    double C[6][6];
    int e, g, a, i, j;

    isotropic_C(C);
    g_se = 0.0;
    for (i = 0; i < 6; ++i) g_stress_mean[i] = 0.0;
    for (e = 0; e < g_ntet; ++e) {
        const int *nid = g_tet + e * 10;
        double ue[30];
        for (a = 0; a < 10; ++a) {
            int p = nid[a];
            ue[3 * a + 0] = node_x[p] - g_x0[p];
            ue[3 * a + 1] = node_y[p] - g_y0[p];
            ue[3 * a + 2] = node_z[p] - g_z0[p];
        }
        for (g = 0; g < 4; ++g) {
            double N[10], dNdx[10][3], detJ, dV;
            double strain[6], stress[6];
            if (t10_dNdx(nid, Lg[g], N, dNdx, &detJ) != 0) continue;
            if (detJ <= 0.0) continue;
            dV = Wg * detJ;
            for (i = 0; i < 6; ++i) strain[i] = 0.0;
            for (a = 0; a < 10; ++a) {
                double dNx = dNdx[a][0], dNy = dNdx[a][1], dNz = dNdx[a][2];
                double ux = ue[3 * a + 0], uy = ue[3 * a + 1], uz = ue[3 * a + 2];
                strain[0] += dNx * ux;
                strain[1] += dNy * uy;
                strain[2] += dNz * uz;
                strain[3] += dNy * uz + dNz * uy;
                strain[4] += dNx * uz + dNz * ux;
                strain[5] += dNx * uy + dNy * ux;
            }
            for (i = 0; i < 6; ++i) {
                stress[i] = 0.0;
                for (j = 0; j < 6; ++j)
                    stress[i] += C[i][j] * strain[j];
            }
            g_se += 0.5 * (stress[0] * strain[0] + stress[1] * strain[1]
                         + stress[2] * strain[2] + stress[3] * strain[3]
                         + stress[4] * strain[4] + stress[5] * strain[5]) * dV;
            for (i = 0; i < 6; ++i)
                g_stress_mean[i] += stress[i] * dV;
            for (a = 0; a < 10; ++a) {
                int p = nid[a];
                double dNx = dNdx[a][0], dNy = dNdx[a][1], dNz = dNdx[a][2];
                node_fx[p] -= (dNx * stress[0] + dNy * stress[5] + dNz * stress[4]) * dV;
                node_fy[p] -= (dNy * stress[1] + dNx * stress[5] + dNz * stress[3]) * dV;
                node_fz[p] -= (dNz * stress[2] + dNy * stress[3] + dNx * stress[4]) * dV;
            }
        }
    }
    if (g_vol > 0.0) {
        for (i = 0; i < 6; ++i)
            g_stress_mean[i] /= g_vol;
    }
}

void fem_t10_assemble_internal(void)
{
    assemble();
}

void fem_t10_mean_stress(double s[6])
{
    int i;
    if (!s) return;
    for (i = 0; i < 6; ++i) s[i] = g_stress_mean[i];
}

double fem_t10_volume(void)
{
    return g_vol;
}

double fem_t10_mass_sum(void)
{
    int i;
    double m = 0.0;
    for (i = 0; i < node_num; ++i)
        m += node_mass[i];
    return m;
}

void fem_t10_step(void)
{
    int i;
    double dt = proto_dt, m, ax, ay, az;

    if (!g_x0 || g_nalloc != node_num) {
        fprintf(stderr, "[T10] fem_t10_step: call fem_t10_setup first\n");
        return;
    }
    assemble();
    if (g_damp > 0.0) {
        for (i = 0; i < node_num; ++i) {
            if (g_fixed[i]) continue;
            node_fx[i] -= g_damp * node_mass[i] * node_vx[i];
            node_fy[i] -= g_damp * node_mass[i] * node_vy[i];
            node_fz[i] -= g_damp * node_mass[i] * node_vz[i];
        }
    }
    for (i = 0; i < node_num; ++i) {
        if (g_fixed[i]) {
            node_x[i] = g_x0[i];
            node_y[i] = g_y0[i];
            node_z[i] = g_z0[i];
            node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
            continue;
        }
        m = node_mass[i];
        if (m <= 0.0) continue;
        ax = node_fx[i] / m;
        ay = node_fy[i] / m;
        az = node_fz[i] / m;
        node_vx[i] += dt * ax;
        node_vy[i] += dt * ay;
        node_vz[i] += dt * az;
        node_x[i] += dt * node_vx[i];
        node_y[i] += dt * node_vy[i];
        node_z[i] += dt * node_vz[i];
    }
}

void fem_t10_energies(double *kinetic, double *strain)
{
    int i;
    double ke = 0.0;
    for (i = 0; i < node_num; ++i) {
        if (node_mass[i] <= 0.0) continue;
        ke += 0.5 * node_mass[i] * (node_vx[i] * node_vx[i]
            + node_vy[i] * node_vy[i] + node_vz[i] * node_vz[i]);
    }
    if (kinetic) *kinetic = ke;
    if (strain) *strain = g_se;
}
