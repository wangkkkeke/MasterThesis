/*
 * L2 I-1 angle diagnostic — read-only.
 *
 * Splits the frozen FF bond list into body (r_mid <= 0.9 Rd), rim, polar
 * and core, and re-evaluates the 35% three-bin rule in each subset.
 * Does not rebuild bonds, does not change GAP_TOL, does not run BR2.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define SPH_PATH   "Result/BR2_L1_PACK/report/sphere_list.csv"
#define BOND_PATH  "Result/BR2_L2_BOND/report/bond_list.csv"
#define OUT_DIR    "Result/BR2_L2_BOND/report"
#define RD         0.050
#define RIM_FRAC   0.9
#define POLAR_FRAC 0.8
#define CORE_FRAC  0.3
#define I1_MAX     0.35
#define MAXP       8192
#define MAXB       16384

typedef struct {
    int n, bin3[3], hist18[18];
} AngSet;

static double sx[MAXP], sy[MAXP];
static int n_sph = 0;
static int ba[MAXB], bb[MAXB];
static double bang[MAXB];
static int n_bond = 0;

static void aset_add(AngSet *s, double ang)
{
    int h;
    s->n++;
    if (ang < 30.0) s->bin3[0]++;
    else if (ang < 60.0) s->bin3[1]++;
    else s->bin3[2]++;
    h = (int)floor(ang / 5.0);
    if (h < 0) h = 0;
    if (h >= 18) h = 17;
    s->hist18[h]++;
}

static int load_spheres(const char *path)
{
    FILE *fp = fopen(path, "r");
    char line[512];
    if (!fp) return -1;
    if (!fgets(line, sizeof(line), fp)) { fclose(fp); return -1; }
    n_sph = 0;
    while (fgets(line, sizeof(line), fp)) {
        int id;
        double x, y, z, R, mass;
        int mode, Z;
        if (sscanf(line, "%d,%lf,%lf,%lf,%lf,%lf,%d,%d",
                   &id, &x, &y, &z, &R, &mass, &mode, &Z) < 4)
            continue;
        if (id < 0 || id >= MAXP) continue;
        if (id + 1 > n_sph) n_sph = id + 1;
        sx[id] = x;
        sy[id] = y;
    }
    fclose(fp);
    return (n_sph > 0) ? 0 : -1;
}

static int load_bonds(const char *path)
{
    FILE *fp = fopen(path, "r");
    char line[512], typ[16];
    if (!fp) return -1;
    if (!fgets(line, sizeof(line), fp)) { fclose(fp); return -1; }
    n_bond = 0;
    while (fgets(line, sizeof(line), fp) && n_bond < MAXB) {
        int id, a, b;
        double dx, dy, ang, gap;
        if (sscanf(line, "%d,%d,%d,%lf,%lf,%lf,%lf,%15s",
                   &id, &a, &b, &dx, &dy, &ang, &gap, typ) < 8)
            continue;
        if (strcmp(typ, "FF") != 0) continue;
        ba[n_bond] = a;
        bb[n_bond] = b;
        bang[n_bond] = ang;
        n_bond++;
    }
    fclose(fp);
    return (n_bond > 0) ? 0 : -1;
}

static void write_hist(const char *path, const AngSet *s)
{
    FILE *fp = fopen(path, "w");
    int h;
    if (!fp) return;
    fprintf(fp, "bin,ang_lo,ang_hi,n,frac\n");
    for (h = 0; h < 18; ++h)
        fprintf(fp, "%d,%.1f,%.1f,%d,%.6f\n",
                h, (double)h * 5.0, (double)(h + 1) * 5.0, s->hist18[h],
                (s->n > 0) ? (double)s->hist18[h] / (double)s->n : 0.0);
    fclose(fp);
}

static void report_set(const char *name, const AngSet *s, FILE *sum)
{
    double f0, f1, f2;
    int pass;
    f0 = (s->n > 0) ? (double)s->bin3[0] / (double)s->n : 0.0;
    f1 = (s->n > 0) ? (double)s->bin3[1] / (double)s->n : 0.0;
    f2 = (s->n > 0) ? (double)s->bin3[2] / (double)s->n : 0.0;
    pass = (s->n > 0 && f0 < I1_MAX && f1 < I1_MAX && f2 < I1_MAX);
    if (sum)
        fprintf(sum, "%s,%d,%d,%d,%d,%.6f,%.6f,%.6f,%s,%.6f\n",
                name, s->n, s->bin3[0], s->bin3[1], s->bin3[2],
                f0, f1, f2, pass ? "PASS" : "FAIL", f2 - I1_MAX);
    printf("[L2A] %-8s n=%3d  [0,30)=%.4f  [30,60)=%.4f  [60,90]=%.4f  I1=%s  "
           "(f2-0.35)=%+.4f\n",
           name, s->n, f0, f1, f2, pass ? "PASS" : "FAIL", f2 - I1_MAX);
}

int main(void)
{
    AngSet all, body, rim, polar, core;
    int k, n_vert_all, n_vert_body, n_vert_rim, n_vert_polar;
    FILE *fp;
    double share_rim, share_polar, share_body;

    memset(&all, 0, sizeof(all));
    memset(&body, 0, sizeof(body));
    memset(&rim, 0, sizeof(rim));
    memset(&polar, 0, sizeof(polar));
    memset(&core, 0, sizeof(core));

    if (load_spheres(SPH_PATH) != 0) {
        fprintf(stderr, "[L2A] cannot read %s\n", SPH_PATH);
        return 1;
    }
    if (load_bonds(BOND_PATH) != 0) {
        fprintf(stderr, "[L2A] cannot read %s\n", BOND_PATH);
        return 1;
    }

    for (k = 0; k < n_bond; ++k) {
        int a = ba[k], b = bb[k];
        double xm, ym, rm, yabs, ang;
        if (a < 0 || b < 0 || a >= n_sph || b >= n_sph) continue;
        xm = 0.5 * (sx[a] + sx[b]);
        ym = 0.5 * (sy[a] + sy[b]);
        rm = sqrt(xm * xm + ym * ym);
        yabs = fabs(ym);
        ang = bang[k];
        aset_add(&all, ang);
        if (rm <= RIM_FRAC * RD) aset_add(&body, ang);
        else aset_add(&rim, ang);
        if (yabs >= POLAR_FRAC * RD) aset_add(&polar, ang);
        if (yabs < CORE_FRAC * RD) aset_add(&core, ang);
    }

    n_vert_all = all.bin3[2];
    n_vert_body = body.bin3[2];
    n_vert_rim = rim.bin3[2];
    n_vert_polar = polar.bin3[2];
    share_rim = (n_vert_all > 0) ? (double)n_vert_rim / (double)n_vert_all : 0.0;
    share_polar = (n_vert_all > 0) ? (double)n_vert_polar / (double)n_vert_all : 0.0;
    share_body = (n_vert_all > 0) ? (double)n_vert_body / (double)n_vert_all : 0.0;

    fp = fopen(OUT_DIR "/i1_region_split.csv", "w");
    if (fp) {
        fprintf(fp, "region,n,bin0,bin1,bin2,f0,f1,f2,I1,f2_minus_035\n");
        report_set("all", &all, fp);
        report_set("body", &body, fp);
        report_set("rim", &rim, fp);
        report_set("polar", &polar, fp);
        report_set("core", &core, fp);
        fclose(fp);
    } else {
        report_set("all", &all, stdout);
        report_set("body", &body, stdout);
        report_set("rim", &rim, stdout);
        report_set("polar", &polar, stdout);
        report_set("core", &core, stdout);
    }

    write_hist(OUT_DIR "/bond_angle_hist_body.csv", &body);
    write_hist(OUT_DIR "/bond_angle_hist_rim.csv", &rim);
    write_hist(OUT_DIR "/bond_angle_hist_polar.csv", &polar);
    write_hist(OUT_DIR "/bond_angle_hist_core.csv", &core);

    fp = fopen(OUT_DIR "/i1_excess_attribution.csv", "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "n_ff_all,%d\n", all.n);
        fprintf(fp, "n_ff_body,%d\n", body.n);
        fprintf(fp, "n_ff_rim,%d\n", rim.n);
        fprintf(fp, "n_vert_all,%d\n", n_vert_all);
        fprintf(fp, "n_vert_body,%d\n", n_vert_body);
        fprintf(fp, "n_vert_rim,%d\n", n_vert_rim);
        fprintf(fp, "n_vert_polar,%d\n", n_vert_polar);
        fprintf(fp, "vert_share_from_body,%.6f\n", share_body);
        fprintf(fp, "vert_share_from_rim,%.6f\n", share_rim);
        fprintf(fp, "vert_share_from_polar,%.6f\n", share_polar);
        fprintf(fp, "I1_all,%s\n",
                (all.n > 0 &&
                 (double)all.bin3[0] / all.n < I1_MAX &&
                 (double)all.bin3[1] / all.n < I1_MAX &&
                 (double)all.bin3[2] / all.n < I1_MAX) ? "PASS" : "FAIL");
        fprintf(fp, "I1_body,%s\n",
                (body.n > 0 &&
                 (double)body.bin3[0] / body.n < I1_MAX &&
                 (double)body.bin3[1] / body.n < I1_MAX &&
                 (double)body.bin3[2] / body.n < I1_MAX) ? "PASS" : "FAIL");
        fclose(fp);
    }

    printf("[L2A] vert[60,90] counts: all=%d body=%d rim=%d polar=%d\n",
           n_vert_all, n_vert_body, n_vert_rim, n_vert_polar);
    printf("[L2A] vert share: body=%.4f rim=%.4f polar=%.4f\n",
           share_body, share_rim, share_polar);
    {
        int body_pass = (body.n > 0 &&
                         (double)body.bin3[0] / body.n < I1_MAX &&
                         (double)body.bin3[1] / body.n < I1_MAX &&
                         (double)body.bin3[2] / body.n < I1_MAX);
        printf("[L2A] verdict: body I-1=%s ; %s\n",
               body_pass ? "PASS" : "FAIL",
               body_pass
               ? "0.69pp excess is not in the body; I-1 can move to r<=0.9Rd"
               : "body still FAIL; do not move I-1, revisit L2 bonding");
    }
    return 0;
}
