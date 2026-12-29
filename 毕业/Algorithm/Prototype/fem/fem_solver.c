#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "fem_setup.h"

/*
 * Minimal explicit FEM (Prototype v0.2):
 * - 4-node linear tet, small-strain linear elasticity
 * - lumped mass
 * - central difference (semi-implicit: a -> v -> x)
 *
 * Does not touch Sphere / Bond / Mapping.
 */

static double *fem_x0 = 0;
static double *fem_y0 = 0;
static double *fem_z0 = 0;
static char *fem_fixed = 0;
static int fem_nalloc = 0;

static double fem_E = 1.0e7;
static double fem_nu = 0.25;
static double fem_rho = 1000.0;
static double fem_damp = 0.0; /* mass-proportional: f -= damp * m * v */

void fem_set_material(double E, double nu, double rho)
{
    fem_E = E;
    fem_nu = nu;
    fem_rho = rho;
}

void fem_set_damping(double alpha)
{
    fem_damp = alpha;
}

void fem_clear_bc(void)
{
    int i;
    if (!fem_fixed) {
        return;
    }
    for (i = 0; i < fem_nalloc; ++i) {
        fem_fixed[i] = 0;
    }
}

void fem_fix_node(int nid)
{
    if (!fem_fixed || nid < 0 || nid >= node_num) {
        return;
    }
    fem_fixed[nid] = 1;
}

int fem_node_is_fixed(int nid)
{
    if (!fem_fixed || nid < 0 || nid >= node_num) {
        return 0;
    }
    return fem_fixed[nid] ? 1 : 0;
}

void fem_set_ref_position(int nid, double x, double y, double z)
{
    if (!fem_x0 || nid < 0 || nid >= node_num || fem_nalloc != node_num) {
        return;
    }
    fem_x0[nid] = x;
    fem_y0[nid] = y;
    fem_z0[nid] = z;
}

int fem_setup_from_current_mesh(void)
{
    int i;

    free(fem_x0); free(fem_y0); free(fem_z0); free(fem_fixed);
    fem_x0 = fem_y0 = fem_z0 = 0;
    fem_fixed = 0;
    fem_nalloc = 0;

    if (node_num <= 0 || tet_num <= 0) {
        fprintf(stderr, "[FEM] setup: empty mesh\n");
        return -1;
    }

    fem_x0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    fem_y0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    fem_z0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    fem_fixed = (char *)calloc((size_t)node_num, sizeof(char));
    if (!fem_x0 || !fem_y0 || !fem_z0 || !fem_fixed) {
        fprintf(stderr, "[FEM] setup: allocation failed\n");
        return -1;
    }
    fem_nalloc = node_num;

    for (i = 0; i < node_num; ++i) {
        fem_x0[i] = node_x[i];
        fem_y0[i] = node_y[i];
        fem_z0[i] = node_z[i];
    }

    /* lumped mass from reference geometry */
    for (i = 0; i < node_num; ++i) {
        node_mass[i] = 0.0;
    }
    for (i = 0; i < tet_num; ++i) {
        int n1 = tet_node1[i], n2 = tet_node2[i], n3 = tet_node3[i], n4 = tet_node4[i];
        double x1, y1, z1, x2, y2, z2, x3, y3, z3, x4, y4, z4;
        double V6, V, m;
        if (tet_region && tet_region[i] != REGION_FEM)
            continue;
        x1 = fem_x0[n1]; y1 = fem_y0[n1]; z1 = fem_z0[n1];
        x2 = fem_x0[n2]; y2 = fem_y0[n2]; z2 = fem_z0[n2];
        x3 = fem_x0[n3]; y3 = fem_y0[n3]; z3 = fem_z0[n3];
        x4 = fem_x0[n4]; y4 = fem_y0[n4]; z4 = fem_z0[n4];
        V6 =
            (x2 - x1) * ((y3 - y1) * (z4 - z1) - (z3 - z1) * (y4 - y1))
          - (y2 - y1) * ((x3 - x1) * (z4 - z1) - (z3 - z1) * (x4 - x1))
          + (z2 - z1) * ((x3 - x1) * (y4 - y1) - (y3 - y1) * (x4 - x1));
        V = fabs(V6) / 6.0;
        m = fem_rho * V / 4.0;
        node_mass[n1] += m;
        node_mass[n2] += m;
        node_mass[n3] += m;
        node_mass[n4] += m;
    }

    printf("[FEM] setup: nodes=%d tets=%d E=%.3e nu=%.3f rho=%.3f\n",
           node_num, tet_num, fem_E, fem_nu, fem_rho);
    return 0;
}

static double tet_volume6(
    double x1, double y1, double z1,
    double x2, double y2, double z2,
    double x3, double y3, double z3,
    double x4, double y4, double z4)
{
    return (x2 - x1) * ((y3 - y1) * (z4 - z1) - (z3 - z1) * (y4 - y1))
         - (y2 - y1) * ((x3 - x1) * (z4 - z1) - (z3 - z1) * (x4 - x1))
         + (z2 - z1) * ((x3 - x1) * (y4 - y1) - (y3 - y1) * (x4 - x1));
}

/* Build constant B (6x12) for linear tet from reference coords.
 * Rows: ex, ey, ez, gyz, gxz, gxy
 * Cols: u1x u1y u1z u2x ... u4z
 */
static int build_B(
    double x1, double y1, double z1,
    double x2, double y2, double z2,
    double x3, double y3, double z3,
    double x4, double y4, double z4,
    double B[6][12], double *volume)
{
    double V6 = tet_volume6(x1, y1, z1, x2, y2, z2, x3, y3, z3, x4, y4, z4);
    double V = V6 / 6.0;
    int i, j;

    if (fabs(V) < 1.0e-30) {
        return -1;
    }
    *volume = fabs(V);

    {
        double s = (V6 >= 0.0) ? 1.0 : -1.0;
        double inv6V = s / V6;
        double bx[4], by[4], bz[4];

        bx[0] = (y2 * (z3 - z4) + y3 * (z4 - z2) + y4 * (z2 - z3)) * inv6V;
        by[0] = (z2 * (x3 - x4) + z3 * (x4 - x2) + z4 * (x2 - x3)) * inv6V;
        bz[0] = (x2 * (y3 - y4) + x3 * (y4 - y2) + x4 * (y2 - y3)) * inv6V;

        bx[1] = (y1 * (z4 - z3) + y3 * (z1 - z4) + y4 * (z3 - z1)) * inv6V;
        by[1] = (z1 * (x4 - x3) + z3 * (x1 - x4) + z4 * (x3 - x1)) * inv6V;
        bz[1] = (x1 * (y4 - y3) + x3 * (y1 - y4) + x4 * (y3 - y1)) * inv6V;

        bx[2] = (y1 * (z2 - z4) + y2 * (z4 - z1) + y4 * (z1 - z2)) * inv6V;
        by[2] = (z1 * (x2 - x4) + z2 * (x4 - x1) + z4 * (x1 - x2)) * inv6V;
        bz[2] = (x1 * (y2 - y4) + x2 * (y4 - y1) + x4 * (y1 - y2)) * inv6V;

        bx[3] = (y1 * (z3 - z2) + y2 * (z1 - z3) + y3 * (z2 - z1)) * inv6V;
        by[3] = (z1 * (x3 - x2) + z2 * (x1 - x3) + z3 * (x2 - x1)) * inv6V;
        bz[3] = (x1 * (y3 - y2) + x2 * (y1 - y3) + x3 * (y2 - y1)) * inv6V;

        for (i = 0; i < 6; ++i) {
            for (j = 0; j < 12; ++j) {
                B[i][j] = 0.0;
            }
        }
        for (i = 0; i < 4; ++i) {
            int c0 = 3 * i;
            B[0][c0 + 0] = bx[i];
            B[1][c0 + 1] = by[i];
            B[2][c0 + 2] = bz[i];
            B[3][c0 + 1] = bz[i];
            B[3][c0 + 2] = by[i];
            B[4][c0 + 0] = bz[i];
            B[4][c0 + 2] = bx[i];
            B[5][c0 + 0] = by[i];
            B[5][c0 + 1] = bx[i];
        }
    }

    return 0;
}

static void isotropic_C(double C[6][6])
{
    double lam, mu;
    int i, j;
    for (i = 0; i < 6; ++i) {
        for (j = 0; j < 6; ++j) {
            C[i][j] = 0.0;
        }
    }
    lam = fem_E * fem_nu / ((1.0 + fem_nu) * (1.0 - 2.0 * fem_nu));
    mu = fem_E / (2.0 * (1.0 + fem_nu));

    C[0][0] = lam + 2.0 * mu; C[0][1] = lam; C[0][2] = lam;
    C[1][0] = lam; C[1][1] = lam + 2.0 * mu; C[1][2] = lam;
    C[2][0] = lam; C[2][1] = lam; C[2][2] = lam + 2.0 * mu;
    C[3][3] = mu;
    C[4][4] = mu;
    C[5][5] = mu;
}

static void assemble_internal_forces(void)
{
    double C[6][6];
    double B[6][12];
    double ue[12], strain[6], stress[6], fe[12];
    double Vol;
    int e, i, j, p;
    int nid[4];

    isotropic_C(C);

    for (e = 0; e < tet_num; ++e) {
        nid[0] = tet_node1[e];
        nid[1] = tet_node2[e];
        nid[2] = tet_node3[e];
        nid[3] = tet_node4[e];

        if (tet_region && tet_region[e] != REGION_FEM)
            continue;

        if (build_B(
                fem_x0[nid[0]], fem_y0[nid[0]], fem_z0[nid[0]],
                fem_x0[nid[1]], fem_y0[nid[1]], fem_z0[nid[1]],
                fem_x0[nid[2]], fem_y0[nid[2]], fem_z0[nid[2]],
                fem_x0[nid[3]], fem_y0[nid[3]], fem_z0[nid[3]],
                B, &Vol) != 0) {
            continue;
        }

        for (i = 0; i < 4; ++i) {
            ue[3 * i + 0] = node_x[nid[i]] - fem_x0[nid[i]];
            ue[3 * i + 1] = node_y[nid[i]] - fem_y0[nid[i]];
            ue[3 * i + 2] = node_z[nid[i]] - fem_z0[nid[i]];
        }

        for (i = 0; i < 6; ++i) {
            strain[i] = 0.0;
            for (j = 0; j < 12; ++j) {
                strain[i] += B[i][j] * ue[j];
            }
        }

        for (i = 0; i < 6; ++i) {
            stress[i] = 0.0;
            for (j = 0; j < 6; ++j) {
                stress[i] += C[i][j] * strain[j];
            }
        }

        for (i = 0; i < 12; ++i) {
            fe[i] = 0.0;
            for (j = 0; j < 6; ++j) {
                fe[i] += B[j][i] * stress[j] * Vol;
            }
        }

        for (i = 0; i < 4; ++i) {
            p = nid[i];
            node_fx[p] -= fe[3 * i + 0];
            node_fy[p] -= fe[3 * i + 1];
            node_fz[p] -= fe[3 * i + 2];
        }
    }
}

void fem_step(void)
{
    int i;
    double dt = proto_dt;
    double m, ax, ay, az;

    if (!fem_x0 || fem_nalloc != node_num) {
        fprintf(stderr, "[FEM] fem_step: call fem_setup_from_current_mesh first\n");
        return;
    }

    /* Keep external forces already in node_f*; add -f_int and damping */
    assemble_internal_forces();

    if (fem_damp > 0.0) {
        for (i = 0; i < node_num; ++i) {
            if (fem_fixed[i]) {
                continue;
            }
            node_fx[i] -= fem_damp * node_mass[i] * node_vx[i];
            node_fy[i] -= fem_damp * node_mass[i] * node_vy[i];
            node_fz[i] -= fem_damp * node_mass[i] * node_vz[i];
        }
    }

    for (i = 0; i < node_num; ++i) {
        if (fem_fixed[i]) {
            node_x[i] = fem_x0[i];
            node_y[i] = fem_y0[i];
            node_z[i] = fem_z0[i];
            node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
            node_ax[i] = node_ay[i] = node_az[i] = 0.0;
            continue;
        }

        m = node_mass[i];
        if (m <= 0.0) {
            continue;
        }
        ax = node_fx[i] / m;
        ay = node_fy[i] / m;
        az = node_fz[i] / m;
        node_ax[i] = ax;
        node_ay[i] = ay;
        node_az[i] = az;

        node_vx[i] += ax * dt;
        node_vy[i] += ay * dt;
        node_vz[i] += az * dt;

        node_x[i] += node_vx[i] * dt;
        node_y[i] += node_vy[i] * dt;
        node_z[i] += node_vz[i] * dt;
    }
}

double fem_compute_internal_work(double dt)
{
    double C[6][6];
    double B[6][12];
    double ue[12], strain[6], stress[6], fe[12];
    double Vol, W = 0.0;
    int e, i, j, p;
    int nid[4];

    if (!fem_x0 || fem_nalloc != node_num || dt == 0.0) {
        return 0.0;
    }

    isotropic_C(C);
    for (e = 0; e < tet_num; ++e) {
        nid[0] = tet_node1[e];
        nid[1] = tet_node2[e];
        nid[2] = tet_node3[e];
        nid[3] = tet_node4[e];
        if (tet_region && tet_region[e] != REGION_FEM)
            continue;
        if (build_B(
                fem_x0[nid[0]], fem_y0[nid[0]], fem_z0[nid[0]],
                fem_x0[nid[1]], fem_y0[nid[1]], fem_z0[nid[1]],
                fem_x0[nid[2]], fem_y0[nid[2]], fem_z0[nid[2]],
                fem_x0[nid[3]], fem_y0[nid[3]], fem_z0[nid[3]],
                B, &Vol) != 0) {
            continue;
        }
        for (i = 0; i < 4; ++i) {
            ue[3 * i + 0] = node_x[nid[i]] - fem_x0[nid[i]];
            ue[3 * i + 1] = node_y[nid[i]] - fem_y0[nid[i]];
            ue[3 * i + 2] = node_z[nid[i]] - fem_z0[nid[i]];
        }
        for (i = 0; i < 6; ++i) {
            strain[i] = 0.0;
            for (j = 0; j < 12; ++j) {
                strain[i] += B[i][j] * ue[j];
            }
        }
        for (i = 0; i < 6; ++i) {
            stress[i] = 0.0;
            for (j = 0; j < 6; ++j) {
                stress[i] += C[i][j] * strain[j];
            }
        }
        for (i = 0; i < 12; ++i) {
            fe[i] = 0.0;
            for (j = 0; j < 6; ++j) {
                fe[i] += B[j][i] * stress[j] * Vol;
            }
        }
        /* F_int on node = -fe (matches assemble_internal: node_f -= fe) */
        for (i = 0; i < 4; ++i) {
            p = nid[i];
            W += (-fe[3 * i + 0]) * node_vx[p] * dt;
            W += (-fe[3 * i + 1]) * node_vy[p] * dt;
            W += (-fe[3 * i + 2]) * node_vz[p] * dt;
        }
    }
    return W;
}

void fem_compute_energies(double *kinetic, double *strain)
{
    double ke = 0.0;
    double se = 0.0;
    double C[6][6];
    double B[6][12];
    double ue[12], eps[6], sig[6];
    double Vol;
    int i, j, e;
    int nid[4];

    if (!fem_x0 || fem_nalloc != node_num) {
        if (kinetic) {
            *kinetic = 0.0;
        }
        if (strain) {
            *strain = 0.0;
        }
        return;
    }

    for (i = 0; i < node_num; ++i) {
        ke += 0.5 * node_mass[i] *
              (node_vx[i] * node_vx[i] +
               node_vy[i] * node_vy[i] +
               node_vz[i] * node_vz[i]);
    }

    isotropic_C(C);
    for (e = 0; e < tet_num; ++e) {
        nid[0] = tet_node1[e];
        nid[1] = tet_node2[e];
        nid[2] = tet_node3[e];
        nid[3] = tet_node4[e];
        if (tet_region && tet_region[e] != REGION_FEM)
            continue;
        if (build_B(
                fem_x0[nid[0]], fem_y0[nid[0]], fem_z0[nid[0]],
                fem_x0[nid[1]], fem_y0[nid[1]], fem_z0[nid[1]],
                fem_x0[nid[2]], fem_y0[nid[2]], fem_z0[nid[2]],
                fem_x0[nid[3]], fem_y0[nid[3]], fem_z0[nid[3]],
                B, &Vol) != 0) {
            continue;
        }
        for (i = 0; i < 4; ++i) {
            ue[3 * i + 0] = node_x[nid[i]] - fem_x0[nid[i]];
            ue[3 * i + 1] = node_y[nid[i]] - fem_y0[nid[i]];
            ue[3 * i + 2] = node_z[nid[i]] - fem_z0[nid[i]];
        }
        for (i = 0; i < 6; ++i) {
            eps[i] = 0.0;
            for (j = 0; j < 12; ++j) {
                eps[i] += B[i][j] * ue[j];
            }
        }
        for (i = 0; i < 6; ++i) {
            sig[i] = 0.0;
            for (j = 0; j < 6; ++j) {
                sig[i] += C[i][j] * eps[j];
            }
        }
        /* 0.5 * sigma : epsilon * V (engineering shear already in B) */
        se += 0.5 * Vol * (sig[0] * eps[0] + sig[1] * eps[1] + sig[2] * eps[2]
                           + sig[3] * eps[3] + sig[4] * eps[4] + sig[5] * eps[5]);
    }

    if (kinetic) {
        *kinetic = ke;
    }
    if (strain) {
        *strain = se;
    }
}

int fem_tet_stress(int t, double s[6])
{
    double C[6][6], B[6][12], ue[12], strain[6], Vol;
    int nid[4], i, j;
    if (!s || !fem_x0 || t < 0 || t >= tet_num)
        return -1;
    if (tet_region && tet_region[t] != REGION_FEM)
        return -1;
    nid[0] = tet_node1[t];
    nid[1] = tet_node2[t];
    nid[2] = tet_node3[t];
    nid[3] = tet_node4[t];
    if (build_B(
            fem_x0[nid[0]], fem_y0[nid[0]], fem_z0[nid[0]],
            fem_x0[nid[1]], fem_y0[nid[1]], fem_z0[nid[1]],
            fem_x0[nid[2]], fem_y0[nid[2]], fem_z0[nid[2]],
            fem_x0[nid[3]], fem_y0[nid[3]], fem_z0[nid[3]],
            B, &Vol) != 0)
        return -1;
    isotropic_C(C);
    for (i = 0; i < 4; ++i) {
        ue[3 * i + 0] = node_x[nid[i]] - fem_x0[nid[i]];
        ue[3 * i + 1] = node_y[nid[i]] - fem_y0[nid[i]];
        ue[3 * i + 2] = node_z[nid[i]] - fem_z0[nid[i]];
    }
    for (i = 0; i < 6; ++i) {
        strain[i] = 0.0;
        for (j = 0; j < 12; ++j)
            strain[i] += B[i][j] * ue[j];
    }
    for (i = 0; i < 6; ++i) {
        s[i] = 0.0;
        for (j = 0; j < 6; ++j)
            s[i] += C[i][j] * strain[j];
    }
    return 0;
}
