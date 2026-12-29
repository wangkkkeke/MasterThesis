/*
 * ADR027 Phase AE — ATTACH→hop1 Bond reference-geometry diagnostic
 *
 * NOT BR2. No packing/kn/topology/Proxy change.
 *
 * AE1: pure geometry — displace ATTACH outward by delta*sx; report dL = L-L0
 * AE2: one-shot bond_compute_force after same displace; report fn, fout_hop1
 *
 * Geometry source: Result/BR2_Projection_PhaseZ_Z1/report/u3_cross_0_1_pairs.csv
 * (rest positions x0a,y0a,x0h,y0h). Hop1 fixed; ATTACH moves.
 *
 * Usage: proto_br2_proj_phase_ae
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"

#define ATT 0
#define H1  1
#define KN  1.0e6
#define DELTA 1.0e-5
#define MAX_PAIRS 256
#define PAIRS_CSV "Result/BR2_Projection_PhaseZ_Z1/report/u3_cross_0_1_pairs.csv"
#define OUT_DIR "Result/BR2_Projection_PhaseAE/report"

typedef struct {
    int bond, attach, hop1;
    double x0a, y0a, x0h, y0h;
    char cls[32];
    double ang;
} PairGeom;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result\\BR2_Projection_PhaseAE\\report "
           "mkdir Result\\BR2_Projection_PhaseAE\\report");
#else
    system("mkdir -p Result/BR2_Projection_PhaseAE/report");
#endif
}

static int load_pairs(PairGeom *out, int cap)
{
    FILE *fp;
    char line[1024];
    int n = 0;
    fp = fopen(PAIRS_CSV, "r");
    if (!fp) {
        fprintf(stderr, "[AE] cannot open %s\n", PAIRS_CSV);
        return -1;
    }
    if (!fgets(line, sizeof(line), fp)) {
        fclose(fp);
        return -1;
    }
    while (fgets(line, sizeof(line), fp) && n < cap) {
        PairGeom *p = &out[n];
        /* bond,attach,hop1,x0a,y0a,x0h,y0h,... ang,class,... */
        if (sscanf(line, "%d,%d,%d,%lf,%lf,%lf,%lf",
                   &p->bond, &p->attach, &p->hop1,
                   &p->x0a, &p->y0a, &p->x0h, &p->y0h) < 7)
            continue;
        {
            /* parse ang and class roughly from later fields */
            char *tok;
            int col = 0;
            char buf[1024];
            strncpy(buf, line, sizeof(buf) - 1);
            buf[sizeof(buf) - 1] = 0;
            tok = strtok(buf, ",");
            p->ang = 0.0;
            p->cls[0] = 0;
            while (tok) {
                if (col == 11) p->ang = atof(tok);
                if (col == 12) {
                    strncpy(p->cls, tok, sizeof(p->cls) - 1);
                    p->cls[sizeof(p->cls) - 1] = 0;
                }
                tok = strtok(NULL, ",");
                col++;
            }
        }
        n++;
    }
    fclose(fp);
    return n;
}

static void clear_f(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i)
        sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;
}

static void setup_pair(double xa, double ya, double xh, double yh)
{
    sphere_num = 2;
    sphere_x[ATT] = xa; sphere_y[ATT] = ya; sphere_z[ATT] = 0.0;
    sphere_x[H1] = xh; sphere_y[H1] = yh; sphere_z[H1] = 0.0;
    sphere_radius[ATT] = sphere_radius[H1] = 0.0025;
    sphere_mass[ATT] = sphere_mass[H1] = 1.0;
    sphere_motion_mode[ATT] = sphere_motion_mode[H1] = MOTION_FREE;
    sphere_vx[ATT] = sphere_vy[ATT] = sphere_vz[ATT] = 0.0;
    sphere_vx[H1] = sphere_vy[H1] = sphere_vz[H1] = 0.0;
    bond_num = 1;
    bond_sphereA[0] = ATT;
    bond_sphereB[0] = H1;
    bond_kn[0] = KN;
    bond_ks[0] = 0.0;
    bond_ft[0] = 0.0;
    bond_create();
}

int main(void)
{
    PairGeom pairs[MAX_PAIRS];
    int n_pairs, i;
    int ae1_pass = 0, ae1_fail = 0;
    int ae2_pass = 0, ae2_fail = 0;
    int n_dL_pos = 0, n_dL_neg = 0, n_dL_zero = 0;
    int n_fn_pos = 0, n_fn_neg = 0;
    int n_fout_pos = 0, n_fout_neg = 0;
    FILE *fp1, *fp2, *fs;
    double delta = DELTA;

    printf("[AE] ATTACH->hop1 reference-geometry diagnostic\n");
    ensure_dirs();
    n_pairs = load_pairs(pairs, MAX_PAIRS);
    if (n_pairs <= 0) {
        fprintf(stderr, "[AE] no pairs\n");
        return 1;
    }
    printf("[AE] loaded %d ATTACH-hop1 pairs from Z1 u3\n", n_pairs);

    if (prototype_initialize(16, 16, 16, 8) != 0)
        return 1;
    node_num = 0;
    tet_num = 0;

    fp1 = fopen(OUT_DIR "/ae1_geometry.csv", "w");
    fp2 = fopen(OUT_DIR "/ae2_force.csv", "w");
    if (!fp1 || !fp2) {
        prototype_finalize();
        return 1;
    }
    fprintf(fp1,
            "bond,attach,hop1,class,ang_x_deg,"
            "x0a,y0a,x0h,y0h,sx_a,"
            "L0,L1,dL,dL_sign,ra0,rh0,hop1_inward_of_attach,pass\n");
    fprintf(fp2,
            "bond,attach,hop1,class,"
            "fn,L,L0,eng,mode,"
            "fx_att,fy_att,fx_h1,fy_h1,"
            "fout_h1,frad_h1,"
            "pass_dL,pass_fn,pass_fout,pass\n");

    for (i = 0; i < n_pairs; ++i) {
        PairGeom *p = &pairs[i];
        double sx, L0, L1, dL, xa, ya, xh, yh;
        double ra0, rh0;
        int hop1_in, dL_sign, pass1;
        double dx, dy, L, nx, ny, fn, fxa, fya, fxh, fyh;
        double rh, erx, ery, fout, frad;
        const char *mode;
        int pass_dl, pass_fn, pass_fout, pass2;

        sx = (p->x0a >= 0.0) ? 1.0 : -1.0;
        if (fabs(p->x0a) < 1.0e-15) sx = 1.0;
        xa = p->x0a; ya = p->y0a;
        xh = p->x0h; yh = p->y0h;
        dx = xa - xh; dy = ya - yh;
        L0 = sqrt(dx * dx + dy * dy);
        ra0 = sqrt(xa * xa + ya * ya);
        rh0 = sqrt(xh * xh + yh * yh);
        hop1_in = (rh0 < ra0 - 1.0e-15) ? 1 : 0;

        /* AE1: ATTACH outward */
        xa = p->x0a + delta * sx;
        dx = xa - xh; dy = ya - yh;
        L1 = sqrt(dx * dx + dy * dy);
        dL = L1 - L0;
        if (dL > 1.0e-18) { dL_sign = 1; n_dL_pos++; }
        else if (dL < -1.0e-18) { dL_sign = -1; n_dL_neg++; }
        else { dL_sign = 0; n_dL_zero++; }
        pass1 = (dL_sign > 0) ? 1 : 0;
        if (pass1) ae1_pass++; else ae1_fail++;

        fprintf(fp1,
                "%d,%d,%d,%s,%.4f,"
                "%.8e,%.8e,%.8e,%.8e,%.3f,"
                "%.8e,%.8e,%.8e,%d,%.8e,%.8e,%d,%d\n",
                p->bond, p->attach, p->hop1, p->cls, p->ang,
                p->x0a, p->y0a, p->x0h, p->y0h, sx,
                L0, L1, dL, dL_sign, ra0, rh0, hop1_in, pass1);

        /* AE2: force after same displace */
        setup_pair(p->x0a, p->y0a, p->x0h, p->y0h);
        sphere_x[ATT] = p->x0a + delta * sx;
        sphere_y[ATT] = p->y0a;
        clear_f();
        bond_compute_force();

        dx = sphere_x[ATT] - sphere_x[H1];
        dy = sphere_y[ATT] - sphere_y[H1];
        L = sqrt(dx * dx + dy * dy);
        nx = dx / L; ny = dy / L;
        fn = bond_fn[0];
        fxa = -fn * nx; fya = -fn * ny;
        fxh = -fxa; fyh = -fya;
        rh = sqrt(p->x0h * p->x0h + p->y0h * p->y0h);
        if (rh < 1.0e-15) { erx = 1.0; ery = 0.0; }
        else { erx = p->x0h / rh; ery = p->y0h / rh; }
        {
            double sxh = (p->x0h >= 0.0) ? 1.0 : -1.0;
            if (fabs(p->x0h) < 1.0e-15) sxh = 1.0;
            fout = fxh * sxh;
        }
        frad = fxh * erx + fyh * ery;
        mode = (fn > 1.0e-12) ? "tension" : ((fn < -1.0e-12) ? "compression" : "zero");
        if (fn > 1.0e-12) n_fn_pos++;
        else if (fn < -1.0e-12) n_fn_neg++;
        if (fout > 1.0e-12) n_fout_pos++;
        else if (fout < -1.0e-12) n_fout_neg++;

        pass_dl = pass1;
        pass_fn = (fn > 1.0e-12) ? 1 : 0;
        pass_fout = (fout > 1.0e-12) ? 1 : 0;
        pass2 = (pass_dl && pass_fn && pass_fout) ? 1 : 0;
        if (pass2) ae2_pass++; else ae2_fail++;

        fprintf(fp2,
                "%d,%d,%d,%s,"
                "%.8e,%.8e,%.8e,%.8e,%s,"
                "%.8e,%.8e,%.8e,%.8e,"
                "%.8e,%.8e,"
                "%d,%d,%d,%d\n",
                p->bond, p->attach, p->hop1, p->cls,
                fn, L, bond_L0[0], (L - bond_L0[0]) / bond_L0[0], mode,
                fxa, fya, fxh, fyh,
                fout, frad,
                pass_dl, pass_fn, pass_fout, pass2);
    }
    fclose(fp1);
    fclose(fp2);

    fs = fopen(OUT_DIR "/ae_summary.csv", "w");
    if (fs) {
        fprintf(fs, "metric,value\n");
        fprintf(fs, "n_pairs,%d\n", n_pairs);
        fprintf(fs, "delta,%.8e\n", delta);
        fprintf(fs, "ae1_pass,%d\n", ae1_pass);
        fprintf(fs, "ae1_fail,%d\n", ae1_fail);
        fprintf(fs, "ae1_overall,%s\n", (ae1_fail == 0) ? "PASS" : "FAIL");
        fprintf(fs, "n_dL_pos,%d\n", n_dL_pos);
        fprintf(fs, "n_dL_neg,%d\n", n_dL_neg);
        fprintf(fs, "n_dL_zero,%d\n", n_dL_zero);
        fprintf(fs, "ae2_pass,%d\n", ae2_pass);
        fprintf(fs, "ae2_fail,%d\n", ae2_fail);
        fprintf(fs, "ae2_overall,%s\n", (ae2_fail == 0) ? "PASS" : "FAIL");
        fprintf(fs, "n_fn_pos,%d\n", n_fn_pos);
        fprintf(fs, "n_fn_neg,%d\n", n_fn_neg);
        fprintf(fs, "n_fout_pos,%d\n", n_fout_pos);
        fprintf(fs, "n_fout_neg,%d\n", n_fout_neg);
        fprintf(fs, "gate_dL_gt0,%s\n", (n_dL_neg == 0 && n_dL_pos == n_pairs) ? "PASS" : "FAIL");
        fprintf(fs, "gate_fn_gt0,%s\n", (n_fn_neg == 0 && n_fn_pos == n_pairs) ? "PASS" : "FAIL");
        fprintf(fs, "gate_fout_gt0,%s\n", (n_fout_neg == 0 && n_fout_pos == n_pairs) ? "PASS" : "FAIL");
        fclose(fs);
    }

    printf("[AE] AE1 geometry pass=%d fail=%d dL+/-=%d/%d\n",
           ae1_pass, ae1_fail, n_dL_pos, n_dL_neg);
    printf("[AE] AE2 force    pass=%d fail=%d fn+/-=%d/%d fout+/-=%d/%d\n",
           ae2_pass, ae2_fail, n_fn_pos, n_fn_neg, n_fout_pos, n_fout_neg);
    printf("[AE] overall=%s\n",
           (ae1_fail == 0 && ae2_fail == 0) ? "PASS" : "FAIL");

    prototype_finalize();
    return (ae1_fail == 0 && ae2_fail == 0) ? 0 : 2;
}
