/*
 * Phase-0 F1 - Single Tetrahedron Elastic Verification
 *
 * Mechanics (primary): stiffness / u / eps / sig vs analytic (condensed K).
 * Sanity only: No NaN, energy finite (runtime covered by F0).
 * No DEM / Proxy / Bond. Does not modify Solver.
 *
 * Result/F1/{log,curve}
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
#include "fem_setup.h"

/* ---- Independent analytic helpers (mirror fem_solver theory; not Solver) ---- */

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

static void isotropic_C(double E, double nu, double C[6][6])
{
    double lam, mu;
    int i, j;
    for (i = 0; i < 6; ++i) {
        for (j = 0; j < 6; ++j) {
            C[i][j] = 0.0;
        }
    }
    lam = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
    mu = E / (2.0 * (1.0 + nu));
    C[0][0] = lam + 2.0 * mu; C[0][1] = lam; C[0][2] = lam;
    C[1][0] = lam; C[1][1] = lam + 2.0 * mu; C[1][2] = lam;
    C[2][0] = lam; C[2][1] = lam; C[2][2] = lam + 2.0 * mu;
    C[3][3] = mu;
    C[4][4] = mu;
    C[5][5] = mu;
}

/* K = V * B^T * C * B  (12x12) */
static void assemble_K(const double B[6][12], const double C[6][6],
                       double Vol, double K[12][12])
{
    double CB[6][12];
    int i, j, p, q;

    for (i = 0; i < 6; ++i) {
        for (j = 0; j < 12; ++j) {
            CB[i][j] = 0.0;
            for (p = 0; p < 6; ++p) {
                CB[i][j] += C[i][p] * B[p][j];
            }
        }
    }
    for (i = 0; i < 12; ++i) {
        for (j = 0; j < 12; ++j) {
            K[i][j] = 0.0;
            for (q = 0; q < 6; ++q) {
                K[i][j] += B[q][i] * CB[q][j] * Vol;
            }
        }
    }
}

/* Solve 3x3 A u = b (Gaussian elimination) */
static int solve3(double A[3][3], double b[3], double u[3])
{
    double M[3][4];
    int i, j, k, piv;
    double maxv, tmp, fac;

    for (i = 0; i < 3; ++i) {
        for (j = 0; j < 3; ++j) {
            M[i][j] = A[i][j];
        }
        M[i][3] = b[i];
    }
    for (k = 0; k < 3; ++k) {
        piv = k;
        maxv = fabs(M[k][k]);
        for (i = k + 1; i < 3; ++i) {
            if (fabs(M[i][k]) > maxv) {
                maxv = fabs(M[i][k]);
                piv = i;
            }
        }
        if (maxv < 1.0e-30) {
            return -1;
        }
        if (piv != k) {
            for (j = k; j < 4; ++j) {
                tmp = M[k][j];
                M[k][j] = M[piv][j];
                M[piv][j] = tmp;
            }
        }
        for (i = k + 1; i < 3; ++i) {
            fac = M[i][k] / M[k][k];
            for (j = k; j < 4; ++j) {
                M[i][j] -= fac * M[k][j];
            }
        }
    }
    for (i = 2; i >= 0; --i) {
        tmp = M[i][3];
        for (j = i + 1; j < 3; ++j) {
            tmp -= M[i][j] * u[j];
        }
        u[i] = tmp / M[i][i];
    }
    return 0;
}

static void clear_force(void)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
    }
}

static int any_nan(void)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        if (!isfinite(node_x[i]) || !isfinite(node_y[i]) || !isfinite(node_z[i]) ||
            !isfinite(node_vx[i]) || !isfinite(node_vy[i]) || !isfinite(node_vz[i])) {
            return 1;
        }
    }
    return 0;
}

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\F1 mkdir Result\\F1");
    system("if not exist Result\\F1\\log mkdir Result\\F1\\log");
    system("if not exist Result\\F1\\curve mkdir Result\\F1\\curve");
#else
    system("mkdir -p Result/F1/log Result/F1/curve");
#endif
}

static int build_single_tet(double h)
{
    int i;
    node_num = 4;
    tet_num = 1;
    node_x[0] = 0.0; node_y[0] = 0.0; node_z[0] = 0.0;
    node_x[1] = h;   node_y[1] = 0.0; node_z[1] = 0.0;
    node_x[2] = 0.0; node_y[2] = h;   node_z[2] = 0.0;
    node_x[3] = 0.0; node_y[3] = 0.0; node_z[3] = h;
    for (i = 0; i < 4; ++i) {
        node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
        node_ax[i] = node_ay[i] = node_az[i] = 0.0;
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
        node_mass[i] = 0.0;
    }
    tet_node1[0] = 0;
    tet_node2[0] = 1;
    tet_node3[0] = 2;
    tet_node4[0] = 3;
    tet_region[0] = REGION_FEM;
    return 0;
}

static void compute_eps_sig(const double B[6][12], const double C[6][6],
                            const double ue[12],
                            double eps[6], double sig[6])
{
    int i, j;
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
}

int main(void)
{
    const double h = 0.01;
    const double E = 60.0e9;
    const double nu = 0.20;
    const double rho = 2000.0;
    const double Fx = 100.0; /* N on free node */
    const double tol_u = 0.02;   /* 2% relative / abs mix */
    const double tol_e = 0.05;
    const double tol_s = 0.05;
    const double tol_k = 1.0e-6; /* relative residual on K u = F */
    const int n_max = 80000;
    const double t_ramp = 2.0e-3;

    double B[6][12], C[6][6], K[12][12];
    double Vol;
    double Kff[3][3], Ffree[3], u_exact[3];
    double ue_ex[12], ue_num[12];
    double eps_ex[6], sig_ex[6], eps_num[6], sig_num[6];
    double x0[4], y0[4], z0[4];
    double ke, se, Fnow, ux, uy, uz;
    double err_u, err_e, err_s, res_k, nrm_F, nrm_u, nrm_e, nrm_s;
    double det_hint;
    int i, j, step;
    int ok = 1;
    int fail_k = 0, fail_u = 0, fail_e = 0, fail_s = 0;
    int fail_nan = 0, fail_eng = 0;
    FILE *rep, *lock, *csv;

    printf("[F1] Single Tetrahedron Elastic Verification\n");
    ensure_dirs();

    if (prototype_initialize(32, 8, 8, 8) != 0) {
        return 1;
    }
    if (build_single_tet(h) != 0) {
        prototype_finalize();
        return 1;
    }
    for (i = 0; i < 4; ++i) {
        x0[i] = node_x[i];
        y0[i] = node_y[i];
        z0[i] = node_z[i];
    }

    /* Analytic: assemble K, condense free node 3 */
    if (build_B(x0[0], y0[0], z0[0], x0[1], y0[1], z0[1],
                x0[2], y0[2], z0[2], x0[3], y0[3], z0[3], B, &Vol) != 0) {
        prototype_finalize();
        return 1;
    }
    isotropic_C(E, nu, C);
    assemble_K(B, C, Vol, K);

    for (i = 0; i < 3; ++i) {
        for (j = 0; j < 3; ++j) {
            Kff[i][j] = K[9 + i][9 + j];
        }
    }
    Ffree[0] = Fx;
    Ffree[1] = 0.0;
    Ffree[2] = 0.0;
    if (solve3(Kff, Ffree, u_exact) != 0) {
        fprintf(stderr, "[F1] Kff singular\n");
        prototype_finalize();
        return 1;
    }

    /* stiffness check: |Kff u - F| / |F| */
    res_k = 0.0;
    nrm_F = fabs(Fx);
    for (i = 0; i < 3; ++i) {
        double r = Kff[i][0] * u_exact[0] + Kff[i][1] * u_exact[1] +
                   Kff[i][2] * u_exact[2] - Ffree[i];
        res_k += r * r;
    }
    res_k = sqrt(res_k) / (nrm_F + 1e-30);
    det_hint = Kff[0][0] * (Kff[1][1] * Kff[2][2] - Kff[1][2] * Kff[2][1])
             - Kff[0][1] * (Kff[1][0] * Kff[2][2] - Kff[1][2] * Kff[2][0])
             + Kff[0][2] * (Kff[1][0] * Kff[2][1] - Kff[1][1] * Kff[2][0]);
    if (!(det_hint > 0.0) || res_k > tol_k || !isfinite(res_k)) {
        fail_k = 1;
        ok = 0;
    }

    for (i = 0; i < 12; ++i) {
        ue_ex[i] = 0.0;
    }
    ue_ex[9] = u_exact[0];
    ue_ex[10] = u_exact[1];
    ue_ex[11] = u_exact[2];
    compute_eps_sig(B, C, ue_ex, eps_ex, sig_ex);

    printf("[F1] Vol=%.6e u_exact=(%.6e,%.6e,%.6e) Kff_res=%.3e det=%.3e\n",
           Vol, u_exact[0], u_exact[1], u_exact[2], res_k, det_hint);

    /* Numeric: damped fem_step to quasi-static */
    fem_set_material(E, nu, rho);
    fem_set_damping(200.0);
    if (fem_setup_from_current_mesh() != 0) {
        prototype_finalize();
        return 1;
    }
    fem_clear_bc();
    fem_fix_node(0);
    fem_fix_node(1);
    fem_fix_node(2);

    proto_dt = 1.0e-7;
    proto_time = 0.0;
    csv = fopen("Result/F1/curve/tip_history.csv", "w");
    if (csv) {
        fprintf(csv, "step,time,ux,uy,uz,ke,se\n");
    }

    for (step = 0; step <= n_max; ++step) {
        Fnow = (proto_time < t_ramp) ? Fx * (proto_time / t_ramp) : Fx;
        clear_force();
        node_fx[3] = Fnow;
        fem_step();

        if (any_nan()) {
            fail_nan = 1;
            ok = 0;
            break;
        }
        ux = node_x[3] - x0[3];
        uy = node_y[3] - y0[3];
        uz = node_z[3] - z0[3];
        fem_compute_energies(&ke, &se);
        if (!isfinite(ke) || !isfinite(se)) {
            fail_eng = 1;
            ok = 0;
            break;
        }
        if (csv && (step % 200 == 0 || step == n_max)) {
            fprintf(csv, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                    step, proto_time, ux, uy, uz, ke, se);
        }

        if (proto_time > t_ramp + 5.0e-3 && ke < 1.0e-16) {
            break;
        }
        proto_time += proto_dt;
    }
    if (csv) {
        fclose(csv);
    }

    ux = node_x[3] - x0[3];
    uy = node_y[3] - y0[3];
    uz = node_z[3] - z0[3];
    for (i = 0; i < 12; ++i) {
        ue_num[i] = 0.0;
    }
    ue_num[9] = ux;
    ue_num[10] = uy;
    ue_num[11] = uz;
    compute_eps_sig(B, C, ue_num, eps_num, sig_num);
    fem_compute_energies(&ke, &se);

    nrm_u = sqrt(u_exact[0] * u_exact[0] + u_exact[1] * u_exact[1] +
                 u_exact[2] * u_exact[2]) + 1e-30;
    err_u = sqrt((ux - u_exact[0]) * (ux - u_exact[0]) +
                 (uy - u_exact[1]) * (uy - u_exact[1]) +
                 (uz - u_exact[2]) * (uz - u_exact[2])) / nrm_u;

    nrm_e = 0.0;
    err_e = 0.0;
    for (i = 0; i < 6; ++i) {
        nrm_e += eps_ex[i] * eps_ex[i];
        err_e += (eps_num[i] - eps_ex[i]) * (eps_num[i] - eps_ex[i]);
    }
    nrm_e = sqrt(nrm_e) + 1e-30;
    err_e = sqrt(err_e) / nrm_e;

    nrm_s = 0.0;
    err_s = 0.0;
    for (i = 0; i < 6; ++i) {
        nrm_s += sig_ex[i] * sig_ex[i];
        err_s += (sig_num[i] - sig_ex[i]) * (sig_num[i] - sig_ex[i]);
    }
    nrm_s = sqrt(nrm_s) + 1e-30;
    err_s = sqrt(err_s) / nrm_s;

    if (err_u > tol_u) {
        fail_u = 1;
        ok = 0;
    }
    if (err_e > tol_e) {
        fail_e = 1;
        ok = 0;
    }
    if (err_s > tol_s) {
        fail_s = 1;
        ok = 0;
    }
    if (any_nan()) {
        fail_nan = 1;
        ok = 0;
    }
    if (!isfinite(ke) || !isfinite(se)) {
        fail_eng = 1;
        ok = 0;
    }

    printf("[F1] u_num=(%.6e,%.6e,%.6e) err_u=%.3f%% err_eps=%.3f%% err_sig=%.3f%%\n",
           ux, uy, uz, err_u * 100.0, err_e * 100.0, err_s * 100.0);

    rep = fopen("Result/F1/log/report.txt", "w");
    if (!rep) {
        prototype_finalize();
        return 1;
    }
    fprintf(rep, "Phase-0 F1 - Single Tetrahedron Elastic Verification\n\n");
    fprintf(rep, "Mesh          : Single Tet (3 nodes fixed, tip Fx)\n");
    fprintf(rep, "Analytic      : Condensed K_ff u = F  (linear elastic)\n");
    fprintf(rep, "Numeric       : damped fem_step() to quasi-static\n\n");
    fprintf(rep, "Fx=%.6e  Vol=%.8e\n", Fx, Vol);
    fprintf(rep, "u_exact = (%.8e, %.8e, %.8e)\n",
            u_exact[0], u_exact[1], u_exact[2]);
    fprintf(rep, "u_num   = (%.8e, %.8e, %.8e)\n", ux, uy, uz);
    fprintf(rep, "err_u=%.4f%%  err_eps=%.4f%%  err_sig=%.4f%%\n",
            err_u * 100.0, err_e * 100.0, err_s * 100.0);
    fprintf(rep, "Kff residual=%.3e  det(Kff)=%.6e\n", res_k, det_hint);
    fprintf(rep, "eps_ex0=%.6e eps_num0=%.6e  sig_ex0=%.6e sig_num0=%.6e\n\n",
            eps_ex[0], eps_num[0], sig_ex[0], sig_num[0]);

    fprintf(rep, "Checks:\n");
    fprintf(rep, "  Element stiffness assembled          %s\n",
            fail_k ? "FAIL" : "PASS");
    fprintf(rep, "  Tip displacement analytic            %s\n",
            fail_u ? "FAIL" : "PASS");
    fprintf(rep, "  Element strain analytic              %s\n",
            fail_e ? "FAIL" : "PASS");
    fprintf(rep, "  Element stress analytic              %s\n",
            fail_s ? "FAIL" : "PASS");
    fprintf(rep, "  No NaN / Inf                         %s\n",
            fail_nan ? "FAIL" : "PASS");
    fprintf(rep, "  Energy finite                        %s\n",
            fail_eng ? "FAIL" : "PASS");
    fprintf(rep, "\nRESULT: %s\n", ok ? "PASS" : "FAIL");
    if (ok) {
        fprintf(rep, "Status: F1 FROZEN\n");
        fprintf(rep, "Next: F2 Pure FEM Cantilever (Structure)\n");
    }
    fclose(rep);

    if (ok) {
        lock = fopen("Result/F1/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock,
                    "Phase-0 F1 PASS / FROZEN\n"
                    "Single Tetrahedron Elastic Verification\n"
                    "err_u=%.4f%% err_eps=%.4f%% err_sig=%.4f%%\n"
                    "Next: F2\n",
                    err_u * 100.0, err_e * 100.0, err_s * 100.0);
            fclose(lock);
        }
    }

    printf("[F1] -> %s\n", ok ? "PASS (F1 FROZEN)" : "FAIL");
    printf("[F1] Result/F1/\n");
    prototype_finalize();
    return ok ? 0 : 1;
}
