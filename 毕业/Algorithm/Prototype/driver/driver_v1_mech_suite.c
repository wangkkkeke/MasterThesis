/*
 * Phase-2 V1 (G3.5) — Mechanical behaviour verification suite
 *
 * Not a new feature: kinematic load cases on Generator output + frozen Solver.
 *   V1-1 Free bar tension      — displacement / force / energy
 *   V1-2 Uniaxial compression  — symmetry / reaction
 *   V1-3 Simple shear          — bond stretch distribution
 *   V1-4 Single-point perturb  — local force propagation
 *
 * Result/V1/{vtk,curve,log}
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "vtk_detail.h"

#define TOL_ABS 1.0e-10
#define TOL_REL 1.0e-9
#define KN      1.0e6
#define R_SPHERE 0.001

static int g_pass_n = 0;
static int g_fail_n = 0;
static FILE *g_rep = 0;
static FILE *g_sum = 0;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\V1 mkdir Result\\V1");
    system("if not exist Result\\V1\\vtk mkdir Result\\V1\\vtk");
    system("if not exist Result\\V1\\curve mkdir Result\\V1\\curve");
    system("if not exist Result\\V1\\log mkdir Result\\V1\\log");
#else
    system("mkdir -p Result/V1/vtk Result/V1/curve Result/V1/log");
#endif
}

static int ok_close(double a, double b)
{
    double d = fabs(a - b);
    double s = fabs(a) + fabs(b);
    if (d <= TOL_ABS) {
        return 1;
    }
    if (s > 0.0 && d / s <= TOL_REL) {
        return 1;
    }
    return 0;
}

static void set_all_kn(double kn)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        bond_kn[b] = kn;
        bond_ks[b] = 0.0;
    }
}

static int build_sc(int nx, int ny, int nz,
                    double xmin, double xmax,
                    double ymin, double ymax,
                    double zmin, double zmax)
{
    double spacing, rcut;
    int expect;

    bond_num = 0;
    sphere_num = 0;
    if (sphere_generate_structured_box(xmin, ymin, zmin, xmax, ymax, zmax,
                                       R_SPHERE, 1.0, nx, ny, nz) != 0) {
        return -1;
    }
    spacing = (nx > 1) ? (xmax - xmin - 2.0 * R_SPHERE) / (double)(nx - 1)
                       : 2.0 * R_SPHERE;
    /* use min axis spacing for isotropic SC (box fitted) */
    {
        double sx = (nx > 1) ? (xmax - xmin - 2.0 * R_SPHERE) / (double)(nx - 1) : 1e9;
        double sy = (ny > 1) ? (ymax - ymin - 2.0 * R_SPHERE) / (double)(ny - 1) : 1e9;
        double sz = (nz > 1) ? (zmax - zmin - 2.0 * R_SPHERE) / (double)(nz - 1) : 1e9;
        spacing = sx;
        if (sy < spacing) spacing = sy;
        if (sz < spacing) spacing = sz;
    }
    rcut = spacing * 1.01;
    proto_bond_rcut = rcut;
    proto_sphere_radius = R_SPHERE;
    if (bond_search_neighbor() != 0 || bond_create() != 0) {
        return -1;
    }
    set_all_kn(KN);
    expect = (ny * nz * (nx > 0 ? nx - 1 : 0))
           + (nx * nz * (ny > 0 ? ny - 1 : 0))
           + (nx * ny * (nz > 0 ? nz - 1 : 0));
    if (bond_num != expect) {
        fprintf(stderr, "[V1] bond count %d != expect %d\n", bond_num, expect);
        return -1;
    }
    return 0;
}

static void bond_energy_force(double *E, double *Fmag_max)
{
    int b, a, c;
    double dx, dy, dz, L, st, e, fx, fy, fz, fm;

    *E = 0.0;
    *Fmag_max = 0.0;
    for (b = 0; b < bond_num; ++b) {
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        st = L - bond_L0[b];
        e = 0.5 * bond_kn[b] * st * st;
        *E += e;
        fx = sphere_fx[a];
        fy = sphere_fy[a];
        fz = sphere_fz[a];
        (void)fx; (void)fy; (void)fz;
    }
    for (a = 0; a < sphere_num; ++a) {
        fm = sqrt(sphere_fx[a] * sphere_fx[a] +
                  sphere_fy[a] * sphere_fy[a] +
                  sphere_fz[a] * sphere_fz[a]);
        if (fm > *Fmag_max) {
            *Fmag_max = fm;
        }
    }
}

static double sum_Fx(void)
{
    int s;
    double sx = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        sx += sphere_fx[s];
    }
    return sx;
}

static void report_case(const char *name, int ok, const char *detail)
{
    fprintf(g_rep, "[%s] %s — %s\n", ok ? "PASS" : "FAIL", name, detail);
    fprintf(g_sum, "%s,%s,%s\n", name, ok ? "PASS" : "FAIL", detail);
    printf("[%s] %s — %s\n", ok ? "PASS" : "FAIL", name, detail);
    if (ok) {
        g_pass_n++;
    } else {
        g_fail_n++;
    }
}

/* ---- V1-1 Free bar tension (affine) ---- */
static int case_tension(void)
{
    const int nx = 8, ny = 1, nz = 1;
    const double Lbox = 0.016; /* 16 mm */
    const double U = 8.0e-4;   /* end-to-end elongation */
    double xL, xR, E, E_th, Fmax, F_th, st;
    int i, a, c, b, ok = 1;
    double dx, dy, dz, Lm;
    char detail[256];

    if (build_sc(nx, ny, nz, 0.0, Lbox, 0.0, 2.0 * R_SPHERE,
                 0.0, 2.0 * R_SPHERE) != 0) {
        report_case("V1-1_tension", 0, "build failed");
        return 0;
    }
    xL = sphere_x[0];
    xR = sphere_x[nx - 1];
    for (i = 0; i < sphere_num; ++i) {
        sphere_x[i] += U * (sphere_x[i] - xL) / (xR - xL);
    }
    sphere_clear_force();
    bond_compute_force();
    bond_energy_force(&E, &Fmax);

    st = U / (double)(nx - 1);
    E_th = (double)(nx - 1) * 0.5 * KN * st * st;
    F_th = KN * st; /* |end reaction| */

    if (!ok_close(E, E_th) || !ok_close(Fmax, F_th) || !ok_close(sum_Fx(), 0.0)) {
        ok = 0;
    }
    for (b = 0; b < bond_num; ++b) {
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        Lm = sqrt(dx * dx + dy * dy + dz * dz);
        if (!ok_close(Lm - bond_L0[b], st) || !ok_close(bond_fn[b], KN * st)) {
            ok = 0;
        }
    }

    vtk_write_spheres("Result/V1/vtk/v1_1_tension_spheres.vtk");
    vtk_write_bonds("Result/V1/vtk/v1_1_tension_bonds.vtk");
    {
        FILE *fp = fopen("Result/V1/curve/v1_1_tension.csv", "w");
        if (fp) {
            fprintf(fp, "U,stretch,E,E_th,Fmax,F_th,sumFx\n");
            fprintf(fp, "%.12e,%.12e,%.12e,%.12e,%.12e,%.12e,%.12e\n",
                    U, st, E, E_th, Fmax, F_th, sum_Fx());
            fclose(fp);
        }
    }
    sprintf(detail, "E=%.3e (th %.3e) Fmax=%.3e (th %.3e)", E, E_th, Fmax, F_th);
    report_case("V1-1_tension", ok, detail);
    return ok;
}

/* ---- V1-2 Uniaxial compression ---- */
static int case_compression(void)
{
    const int nx = 8, ny = 1, nz = 1;
    const double Lbox = 0.016;
    const double U = -6.0e-4; /* compression */
    double xL, xR, E, E_th, Fmax, F_th, st, sumF;
    int i, b, ok = 1;
    int n_comp = 0, n_tens = 0;
    char detail[256];

    if (build_sc(nx, ny, nz, 0.0, Lbox, 0.0, 2.0 * R_SPHERE,
                 0.0, 2.0 * R_SPHERE) != 0) {
        report_case("V1-2_compression", 0, "build failed");
        return 0;
    }
    xL = sphere_x[0];
    xR = sphere_x[nx - 1];
    for (i = 0; i < sphere_num; ++i) {
        sphere_x[i] += U * (sphere_x[i] - xL) / (xR - xL);
    }
    sphere_clear_force();
    bond_compute_force();
    bond_energy_force(&E, &Fmax);
    sumF = sum_Fx();

    st = U / (double)(nx - 1); /* negative */
    E_th = (double)(nx - 1) * 0.5 * KN * st * st;
    F_th = fabs(KN * st);

    for (b = 0; b < bond_num; ++b) {
        if (bond_fn[b] < -TOL_ABS) {
            n_comp++;
        } else if (bond_fn[b] > TOL_ABS) {
            n_tens++;
        }
        if (!ok_close(bond_fn[b], KN * st)) {
            ok = 0;
        }
    }
    /* all bonds same compression; AR; no tension */
    if (n_tens != 0 || n_comp != bond_num ||
        !ok_close(E, E_th) || !ok_close(Fmax, F_th) || !ok_close(sumF, 0.0)) {
        ok = 0;
    }
    /* end reaction symmetry: |Fx left particle| == |Fx right| */
    if (!ok_close(fabs(sphere_fx[0]), fabs(sphere_fx[nx - 1])) ||
        !ok_close(fabs(sphere_fx[0]), F_th)) {
        ok = 0;
    }

    vtk_write_spheres("Result/V1/vtk/v1_2_compression_spheres.vtk");
    vtk_write_bonds("Result/V1/vtk/v1_2_compression_bonds.vtk");
    {
        FILE *fp = fopen("Result/V1/curve/v1_2_compression.csv", "w");
        if (fp) {
            fprintf(fp, "U,stretch,E,E_th,Fmax,F_th,n_comp,n_tens,Fx0,FxN\n");
            fprintf(fp, "%.12e,%.12e,%.12e,%.12e,%.12e,%.12e,%d,%d,%.12e,%.12e\n",
                    U, st, E, E_th, Fmax, F_th, n_comp, n_tens,
                    sphere_fx[0], sphere_fx[nx - 1]);
            fclose(fp);
        }
    }
    sprintf(detail, "all %d bonds compress; |R|=%.3e sym", n_comp, F_th);
    report_case("V1-2_compression", ok, detail);
    return ok;
}

/* ---- V1-3 Simple shear (affine) ---- */
static int case_shear(void)
{
    const int nx = 5, ny = 5, nz = 1;
    const double Lx = 0.012, Ly = 0.012;
    const double Us = 5.0e-4; /* top shear displacement */
    double yL, yH, H, st_v;
    int i, b, a, c, ok = 1;
    int n_horiz = 0, n_vert = 0, n_other = 0;
    double dx0, dy0, dz0, dx, dy, dz, Lm;
    char *tag; /* 'H' horizontal, 'V' vertical, '?' other — at REST */
    char detail[256];

    if (build_sc(nx, ny, nz, 0.0, Lx, 0.0, Ly, 0.0, 2.0 * R_SPHERE) != 0) {
        report_case("V1-3_shear", 0, "build failed");
        return 0;
    }
    tag = (char *)malloc((size_t)bond_num);
    if (!tag) {
        report_case("V1-3_shear", 0, "oom");
        return 0;
    }
    for (b = 0; b < bond_num; ++b) {
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        dx0 = sphere_x[a] - sphere_x[c];
        dy0 = sphere_y[a] - sphere_y[c];
        dz0 = sphere_z[a] - sphere_z[c];
        if (fabs(dy0) > 1.0e-9 && fabs(dx0) < 1.0e-9 && fabs(dz0) < 1.0e-9) {
            tag[b] = 'V';
            n_vert++;
        } else if (fabs(dx0) > 1.0e-9 && fabs(dy0) < 1.0e-9 && fabs(dz0) < 1.0e-9) {
            tag[b] = 'H';
            n_horiz++;
        } else {
            tag[b] = '?';
            n_other++;
        }
    }

    yL = sphere_y[0];
    yH = yL;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_y[i] < yL) yL = sphere_y[i];
        if (sphere_y[i] > yH) yH = sphere_y[i];
    }
    H = yH - yL;
    for (i = 0; i < sphere_num; ++i) {
        sphere_x[i] += Us * (sphere_y[i] - yL) / H;
    }
    sphere_clear_force();
    bond_compute_force();

    st_v = -1.0;
    for (b = 0; b < bond_num; ++b) {
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        Lm = sqrt(dx * dx + dy * dy + dz * dz);
        if (tag[b] == 'V') {
            if (st_v < 0.0) {
                st_v = Lm - bond_L0[b];
            }
            if (!ok_close(Lm - bond_L0[b], st_v) ||
                !ok_close(bond_fn[b], KN * st_v) ||
                bond_fn[b] <= 0.0) {
                ok = 0;
            }
        } else if (tag[b] == 'H') {
            if (!ok_close(Lm - bond_L0[b], 0.0) || !ok_close(bond_fn[b], 0.0)) {
                ok = 0;
            }
        } else {
            ok = 0;
        }
    }
    if (n_vert <= 0 || n_horiz <= 0 || n_other != 0 || !ok_close(sum_Fx(), 0.0)) {
        ok = 0;
    }

    vtk_write_spheres("Result/V1/vtk/v1_3_shear_spheres.vtk");
    vtk_write_bonds("Result/V1/vtk/v1_3_shear_bonds.vtk");
    {
        FILE *fp = fopen("Result/V1/curve/v1_3_shear.csv", "w");
        if (fp) {
            fprintf(fp, "Us,n_horiz,n_vert,n_other,stretch_vert,fn_vert\n");
            fprintf(fp, "%.12e,%d,%d,%d,%.12e,%.12e\n",
                    Us, n_horiz, n_vert, n_other, st_v, KN * st_v);
            fclose(fp);
        }
    }
    free(tag);
    sprintf(detail, "horiz0=%d vert_t=%d st=%.3e", n_horiz, n_vert, st_v);
    report_case("V1-3_shear", ok, detail);
    return ok;
}

/* ---- V1-4 Single-point perturbation ---- */
static int case_perturb(void)
{
    const int nx = 5, ny = 5, nz = 5;
    const double Lbox = 0.020;
    const double du = 2.0e-4;
    int cx = 2, cy = 2, cz = 2;
    int cid, i, b, a, c, ok = 1;
    int n_touch = 0, n_far_force = 0, n_nonzero_bond = 0;
    double cx0, cy0, cz0, spacing, rx, ry, rz, rd, fm;
    double fsumx, fsumy, fsumz;
    char detail[256];

    if (build_sc(nx, ny, nz, 0.0, Lbox, 0.0, Lbox, 0.0, Lbox) != 0) {
        report_case("V1-4_perturb", 0, "build failed");
        return 0;
    }
    cid = cx * (ny * nz) + cy * nz + cz;
    cx0 = sphere_x[cid];
    cy0 = sphere_y[cid];
    cz0 = sphere_z[cid];
    spacing = (Lbox - 2.0 * R_SPHERE) / (double)(nx - 1);
    sphere_z[cid] += du;

    sphere_clear_force();
    bond_compute_force();

    fsumx = fsumy = fsumz = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        fsumx += sphere_fx[i];
        fsumy += sphere_fy[i];
        fsumz += sphere_fz[i];
        if (i == cid) {
            continue;
        }
        fm = sqrt(sphere_fx[i] * sphere_fx[i] +
                  sphere_fy[i] * sphere_fy[i] +
                  sphere_fz[i] * sphere_fz[i]);
        rx = sphere_x[i] - cx0;
        ry = sphere_y[i] - cy0;
        rz = sphere_z[i] - cz0;
        rd = sqrt(rx * rx + ry * ry + rz * rz);
        if (fabs(rd - spacing) < 1.0e-9) {
            n_touch++;
            if (fm < TOL_ABS) {
                ok = 0;
            }
        } else if (fm > TOL_ABS) {
            n_far_force++;
        }
    }
    for (b = 0; b < bond_num; ++b) {
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (fabs(bond_fn[b]) > TOL_ABS) {
            n_nonzero_bond++;
            if (a != cid && c != cid) {
                ok = 0;
            }
        }
    }
    if (n_touch != 6 || n_nonzero_bond != 6 || n_far_force != 0 ||
        !ok_close(fsumx, 0.0) || !ok_close(fsumy, 0.0) || !ok_close(fsumz, 0.0)) {
        ok = 0;
    }

    vtk_write_spheres("Result/V1/vtk/v1_4_perturb_spheres.vtk");
    vtk_write_bonds("Result/V1/vtk/v1_4_perturb_bonds.vtk");
    {
        FILE *fp = fopen("Result/V1/curve/v1_4_perturb.csv", "w");
        if (fp) {
            fprintf(fp, "cid,du,n_touch,n_nonzero_bond,n_far_force,sumFx,sumFy,sumFz\n");
            fprintf(fp, "%d,%.12e,%d,%d,%d,%.12e,%.12e,%.12e\n",
                    cid, du, n_touch, n_nonzero_bond, n_far_force,
                    fsumx, fsumy, fsumz);
            fclose(fp);
        }
    }
    sprintf(detail, "touch=%d active_bonds=%d farF=%d", n_touch, n_nonzero_bond,
            n_far_force);
    report_case("V1-4_perturb", ok, detail);
    return ok;
}

int main(void)
{
    int all_ok;
    FILE *lock;

    printf("[V1] Mechanical behaviour suite (Generator + frozen Solver)\n");
    ensure_dirs();

    if (prototype_initialize(4, 1, 256, 4096) != 0) {
        return 1;
    }
    node_num = 0;
    tet_num = 0;

    g_rep = fopen("Result/V1/log/report.txt", "w");
    g_sum = fopen("Result/V1/curve/summary.csv", "w");
    if (!g_rep || !g_sum) {
        prototype_finalize();
        return 1;
    }
    fprintf(g_rep, "Phase-2 V1 (G3.5) — Mechanical Verification Suite\n");
    fprintf(g_rep, "No new physics features; Solver Core unchanged.\n\n");
    fprintf(g_sum, "case,result,detail\n");

    case_tension();
    case_compression();
    case_shear();
    case_perturb();

    all_ok = (g_fail_n == 0);
    fprintf(g_rep, "\nSUMMARY: pass=%d fail=%d → %s\n",
            g_pass_n, g_fail_n, all_ok ? "PASS" : "FAIL");
    fclose(g_rep);
    fclose(g_sum);

    if (all_ok) {
        lock = fopen("Result/V1/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock,
                    "Prototype Phase-2 V1 PASS\n"
                    "Mechanical suite: tension / compression / shear / perturb.\n"
                    "Next feature: G4 Random Packing Generator\n"
                    "(Cell Linked List deferred.)\n");
            fclose(lock);
        }
    }

    printf("[V1] SUMMARY pass=%d fail=%d -> %s\n",
           g_pass_n, g_fail_n, all_ok ? "PASS" : "FAIL");
    printf("[V1] Result/V1/\n");

    prototype_finalize();
    return all_ok ? 0 : 1;
}

