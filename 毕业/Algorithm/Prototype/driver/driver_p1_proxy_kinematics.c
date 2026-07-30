/*
 * Prototype V2 — P1 Proxy Kinematics (Verification, see
 * PROTOTYPE_V2_VERIFICATION_ROADMAP.md)
 *
 * Single question: does the Proxy strictly follow its Host Tet's motion?
 * Data flow under test (and ONLY this):
 *
 *     FEM (node_x/v) -> Host Tet -> Shape Function -> Proxy (sphere_x/v)
 *
 * NOT under test here: force, DEM, InterfaceBond, Bond break, Symbiotic
 * Runtime. Single Tet + single Proxy; no other module is touched.
 *
 * Motion model (unifies all 4 cases as one affine kinematics family, exact
 * under barycentric/linear interpolation because sum(Ni)=1):
 *
 *   current position : x(t) = R * x_ref + T
 *   velocity field    : v(x) = M * x(t) + Tdot      (affine in CURRENT x)
 *
 * Applying the same (R,T,M,Tdot) to the 4 tet nodes and to the proxy's own
 * reference position gives an exact analytic expected proxy position/
 * velocity; comparing against proxy_update()'s actual output isolates any
 * error to Host Search / Shape Function / Proxy Update, since no other
 * module is involved.
 *
 * Cases:
 *   P1-A Static Identity   : R=I,T=0,        M=0,           Tdot=0
 *   P1-B Rigid Translation : R=I,T=(dx,dy,dz), M=0,         Tdot=(Vx,Vy,Vz)
 *   P1-C Affine Deformation: R=diag(stretch), T=0, M=diag(rate), Tdot=0
 *   P1-D Rigid Rotation    : R=Rz(theta), T=0, M=skew(omega) (v=omega x x), Tdot=0
 *
 * Metrics per case: Position Error, Velocity Error, Shape Function Sum=1,
 * Barycentric In Range, NaN/Inf.
 *
 * Result/P1/{curve/kinematics.csv, log/report.txt, log/VERIFICATION_LOCKED.txt}
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#ifndef isfinite
#ifdef _MSC_VER
#define isfinite(x) _finite(x)
#endif
#endif

#include "proto_api.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\P1 mkdir Result\\P1");
    system("if not exist Result\\P1\\curve mkdir Result\\P1\\curve");
    system("if not exist Result\\P1\\log mkdir Result\\P1\\log");
#else
    system("mkdir -p Result/P1/curve Result/P1/log");
#endif
}

typedef double Mat3[3][3];
typedef double Vec3[3];

static void mat3_identity(Mat3 R)
{
    int i, j;
    for (i = 0; i < 3; ++i) {
        for (j = 0; j < 3; ++j) {
            R[i][j] = (i == j) ? 1.0 : 0.0;
        }
    }
}

static void mat3_zero(Mat3 M)
{
    int i, j;
    for (i = 0; i < 3; ++i) {
        for (j = 0; j < 3; ++j) {
            M[i][j] = 0.0;
        }
    }
}

static void mat3_diag(Mat3 M, double a, double b, double c)
{
    mat3_zero(M);
    M[0][0] = a; M[1][1] = b; M[2][2] = c;
}

static void mat3_rotz(Mat3 R, double theta)
{
    mat3_identity(R);
    R[0][0] = cos(theta); R[0][1] = -sin(theta);
    R[1][0] = sin(theta); R[1][1] = cos(theta);
}

/* skew matrix for angular velocity omega about z: v = omega * S * x */
static void mat3_skewz(Mat3 S, double omega)
{
    mat3_zero(S);
    S[0][1] = -omega;
    S[1][0] = omega;
}

static void mat3_mulvec(const Mat3 A, const Vec3 x, Vec3 out)
{
    int i, j;
    for (i = 0; i < 3; ++i) {
        out[i] = 0.0;
        for (j = 0; j < 3; ++j) {
            out[i] += A[i][j] * x[j];
        }
    }
}

static void vec3_add(const Vec3 a, const Vec3 b, Vec3 out)
{
    out[0] = a[0] + b[0];
    out[1] = a[1] + b[1];
    out[2] = a[2] + b[2];
}

static double vec3_norm(const Vec3 a)
{
    return sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
}

/* Apply x(t)=R*x_ref+T to the 4 tet nodes; then v(x)=M*x(t)+Tdot (affine in
 * the just-updated CURRENT position) to get node velocities. */
static void apply_motion(const double node_ref[4][3], int nid[4],
                         const Mat3 R, const Vec3 T, const Mat3 M, const Vec3 Tdot)
{
    int i;
    for (i = 0; i < 4; ++i) {
        Vec3 xref, xcur, vcur;
        xref[0] = node_ref[i][0]; xref[1] = node_ref[i][1]; xref[2] = node_ref[i][2];
        mat3_mulvec(R, xref, xcur);
        vec3_add(xcur, T, xcur);
        mat3_mulvec(M, xcur, vcur);
        vec3_add(vcur, Tdot, vcur);

        node_x[nid[i]] = xcur[0];
        node_y[nid[i]] = xcur[1];
        node_z[nid[i]] = xcur[2];
        node_vx[nid[i]] = vcur[0];
        node_vy[nid[i]] = vcur[1];
        node_vz[nid[i]] = vcur[2];
    }
}

static void expected_proxy(const Vec3 proxy_ref, const Mat3 R, const Vec3 T,
                           const Mat3 M, const Vec3 Tdot, Vec3 pos_out, Vec3 vel_out)
{
    mat3_mulvec(R, proxy_ref, pos_out);
    vec3_add(pos_out, T, pos_out);
    mat3_mulvec(M, pos_out, vel_out);
    vec3_add(vel_out, Tdot, vel_out);
}

int main(void)
{
    const double tol_u = 1.0e-9;
    const double tol_v = 1.0e-9;
    const double tol_N = 1.0e-9;

    /* Reference (undeformed) unit tet */
    double node_ref[4][3] = {
        { 0.0, 0.0, 0.0 },
        { 1.0, 0.0, 0.0 },
        { 0.0, 1.0, 0.0 },
        { 0.0, 0.0, 1.0 }
    };
    int nid[4];
    int s;
    Vec3 proxy_ref;

    FILE *csv, *rep, *lock;
    int case_pass[4];
    int overall_pass = 1;
    const char *case_name[4] = {
        "P1-A Static Identity",
        "P1-B Rigid Translation",
        "P1-C Affine Deformation",
        "P1-D Rigid Rotation"
    };

    printf("[P1] Proxy Kinematics (Prototype V2) - single Tet + single Proxy\n");
    ensure_dirs();

    if (prototype_initialize(16, 16, 16, 8) != 0) {
        return 1;
    }

    node_num = 4;
    for (s = 0; s < 4; ++s) {
        node_x[s] = node_ref[s][0];
        node_y[s] = node_ref[s][1];
        node_z[s] = node_ref[s][2];
        node_vx[s] = node_vy[s] = node_vz[s] = 0.0;
        nid[s] = s;
    }

    tet_num = 1;
    tet_node1[0] = 0; tet_node2[0] = 1; tet_node3[0] = 2; tet_node4[0] = 3;

    /* Single Proxy sphere, interior point (not centroid, generic test point) */
    sphere_num = 1;
    sphere_x[0] = 0.20; sphere_y[0] = 0.30; sphere_z[0] = 0.15;
    sphere_vx[0] = sphere_vy[0] = sphere_vz[0] = 0.0;
    sphere_radius[0] = 0.01;
    sphere_mass[0] = 1.0;
    sphere_motion_mode[0] = MOTION_PROXY;

    if (sphere_find_host_tet() != 0) {
        prototype_finalize();
        return 1;
    }

    if (sphere_hostTet[0] != 0) {
        fprintf(stderr, "[P1] FATAL: proxy did not resolve to the only tet (hostTet=%d)\n", sphere_hostTet[0]);
        prototype_finalize();
        return 1;
    }

    proxy_ref[0] = sphere_x[0];
    proxy_ref[1] = sphere_y[0];
    proxy_ref[2] = sphere_z[0];

    {
        double n_sum = sphere_N1[0] + sphere_N2[0] + sphere_N3[0] + sphere_N4[0];
        double n_min = sphere_N1[0], n_max = sphere_N1[0];
        double narr[4] = { sphere_N1[0], sphere_N2[0], sphere_N3[0], sphere_N4[0] };
        int k;
        for (k = 1; k < 4; ++k) {
            if (narr[k] < n_min) n_min = narr[k];
            if (narr[k] > n_max) n_max = narr[k];
        }
        printf("[P1] hostTet=0 N=(%.6f,%.6f,%.6f,%.6f) sum=%.12f range=[%.6f,%.6f]\n",
               sphere_N1[0], sphere_N2[0], sphere_N3[0], sphere_N4[0], n_sum, n_min, n_max);
    }

    csv = fopen("Result/P1/curve/kinematics.csv", "w");
    if (!csv) {
        prototype_finalize();
        return 1;
    }
    fprintf(csv, "case,ux_exp,uy_exp,uz_exp,ux_proxy,uy_proxy,uz_proxy,err_u,"
                 "vx_exp,vy_exp,vz_exp,vx_proxy,vy_proxy,vz_proxy,err_v,"
                 "N_sum,N_min,N_max,nan\n");

    {
        int c;
        for (c = 0; c < 4; ++c) {
            Mat3 R, M;
            Vec3 T = { 0.0, 0.0, 0.0 }, Tdot = { 0.0, 0.0, 0.0 };
            Vec3 exp_pos, exp_vel;
            Vec3 act_pos, act_vel;
            double err_u, err_v, n_sum, n_min, n_max;
            int nan_hit;

            switch (c) {
            case 0: /* P1-A Static Identity */
                mat3_identity(R);
                mat3_zero(M);
                break;
            case 1: /* P1-B Rigid Translation */
                mat3_identity(R);
                T[0] = 0.10; T[1] = -0.05; T[2] = 0.02;
                mat3_zero(M);
                Tdot[0] = 1.0; Tdot[1] = -0.5; Tdot[2] = 0.3;
                break;
            case 2: /* P1-C Affine Deformation (anisotropic stretch + velocity gradient) */
                mat3_diag(R, 1.05, 0.98, 1.02);
                mat3_diag(M, 0.02, -0.01, 0.015);
                break;
            case 3: /* P1-D Rigid Rotation about z, theta=10deg, omega=1.0 rad/s
                     * v(x) = omega * S * x(t)  (physical rigid-body rotation field,
                     * evaluated at the CURRENT rotated position, not reference) */
                mat3_rotz(R, 10.0 * M_PI / 180.0);
                mat3_skewz(M, 1.0);
                break;
            default:
                mat3_identity(R);
                mat3_zero(M);
                break;
            }

            apply_motion(node_ref, nid, R, T, M, Tdot);
            proxy_update();

            act_pos[0] = sphere_x[0]; act_pos[1] = sphere_y[0]; act_pos[2] = sphere_z[0];
            act_vel[0] = sphere_vx[0]; act_vel[1] = sphere_vy[0]; act_vel[2] = sphere_vz[0];

            expected_proxy(proxy_ref, R, T, M, Tdot, exp_pos, exp_vel);

            {
                Vec3 du, dv;
                du[0] = act_pos[0] - exp_pos[0]; du[1] = act_pos[1] - exp_pos[1]; du[2] = act_pos[2] - exp_pos[2];
                dv[0] = act_vel[0] - exp_vel[0]; dv[1] = act_vel[1] - exp_vel[1]; dv[2] = act_vel[2] - exp_vel[2];
                err_u = vec3_norm(du);
                err_v = vec3_norm(dv);
            }

            n_sum = sphere_N1[0] + sphere_N2[0] + sphere_N3[0] + sphere_N4[0];
            {
                double narr[4] = { sphere_N1[0], sphere_N2[0], sphere_N3[0], sphere_N4[0] };
                int k;
                n_min = narr[0]; n_max = narr[0];
                for (k = 1; k < 4; ++k) {
                    if (narr[k] < n_min) n_min = narr[k];
                    if (narr[k] > n_max) n_max = narr[k];
                }
            }

            nan_hit = !isfinite(act_pos[0]) || !isfinite(act_pos[1]) || !isfinite(act_pos[2]) ||
                      !isfinite(act_vel[0]) || !isfinite(act_vel[1]) || !isfinite(act_vel[2]);

            fprintf(csv, "%s,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.3e,"
                         "%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.3e,"
                         "%.12f,%.6f,%.6f,%d\n",
                    case_name[c],
                    exp_pos[0], exp_pos[1], exp_pos[2], act_pos[0], act_pos[1], act_pos[2], err_u,
                    exp_vel[0], exp_vel[1], exp_vel[2], act_vel[0], act_vel[1], act_vel[2], err_v,
                    n_sum, n_min, n_max, nan_hit);

            case_pass[c] = !nan_hit && err_u < tol_u && err_v < tol_v &&
                          fabs(n_sum - 1.0) < tol_N;
            if (!case_pass[c]) {
                overall_pass = 0;
            }

            printf("[P1] %-26s err_u=%.3e err_v=%.3e N_sum=%.12f -> %s\n",
                   case_name[c], err_u, err_v, n_sum, case_pass[c] ? "PASS" : "FAIL");
        }
    }
    fclose(csv);

    rep = fopen("Result/P1/log/report.txt", "w");
    if (!rep) {
        prototype_finalize();
        return 1;
    }
    fprintf(rep, "Prototype V2 - P1 Proxy Kinematics\n\n");
    fprintf(rep, "Question: does the Proxy strictly follow its Host Tet's motion?\n");
    fprintf(rep, "Scope: FEM -> Host Tet -> Shape Function -> Proxy ONLY.\n");
    fprintf(rep, "No force / DEM / InterfaceBond / Bond break / Symbiotic Runtime involved.\n\n");
    fprintf(rep, "Setup: 1 reference unit Tet (0,0,0)-(1,0,0)-(0,1,0)-(0,0,1); 1 Proxy sphere at (0.20,0.30,0.15).\n");
    fprintf(rep, "Host Tet resolved = 0 (only candidate). Shape function weights fixed at assignment.\n\n");
    fprintf(rep, "Tolerances: |err_u| < %.1e, |err_v| < %.1e, |sum(Ni)-1| < %.1e\n\n", tol_u, tol_v, tol_N);

    {
        int c;
        for (c = 0; c < 4; ++c) {
            fprintf(rep, "%-26s %s\n", case_name[c], case_pass[c] ? "PASS" : "FAIL");
        }
    }
    fprintf(rep, "\nOVERALL: %s\n", overall_pass ? "PASS" : "FAIL");
    fprintf(rep, "\nMetrics table: Result/P1/curve/kinematics.csv\n");
    fprintf(rep, "  (Position Error, Velocity Error, Shape Function Sum, Barycentric range, NaN/Inf)\n");
    fclose(rep);

    if (overall_pass) {
        lock = fopen("Result/P1/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock, "Prototype V2 - P1 Proxy Kinematics\n");
            fprintf(lock, "RESULT: PASS\n");
            fprintf(lock, "Status: P1 FROZEN\n");
            fprintf(lock, "Next: P2 Interface Coupling (IC-1/IC-2/IC-3)\n");
            fclose(lock);
        }
    }

    printf("\n[P1] OVERALL: %s\n", overall_pass ? "PASS" : "FAIL");
    printf("[P1] Result/P1/curve/kinematics.csv\n");
    printf("[P1] Result/P1/log/report.txt\n");

    prototype_finalize();
    return overall_pass ? 0 : 1;
}
