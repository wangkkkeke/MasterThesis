/*
 * L3MAP — loading-arc to DEM contact mapping (static, read-only).
 *
 * Frozen L1 sphere_list. No pack replay, no bonds, no time step, no alpha scan.
 * Plate geometry frozen to L3A: y=±Rd, alpha=20°, x_half=Rd*sin(alpha).
 *
 * Gap A: particle surface to flat plate y=±Rd (what contact_plate actually uses).
 * Gap B: particle surface to disk r=Rd (literature circular arc).
 *
 * Gate: leading FREE count in the arc == 1 => finite arc degenerates to a point.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define SRC_LIST    "Result/BR2_L1_PACK/report/sphere_list.csv"
#define OUT_DIR     "Result/BR2_BPM_L3MAP"
#define RD          0.050
#define ALPHA_DEG   20
#define MOTION_FREE 1
#define MAXP        8192
#define LEAD_FRAC   0.01   /* lead band = this * R_mean */

static double px[MAXP], py[MAXP], pR[MAXP];
static int pid[MAXP];
static int n_all = 0, n_free = 0;

static void ensure_dirs(void)
{
    system("if not exist Result mkdir Result");
    system("if not exist Result\\BR2_BPM_L3MAP mkdir Result\\BR2_BPM_L3MAP");
    system("if not exist Result\\BR2_BPM_L3MAP\\report mkdir Result\\BR2_BPM_L3MAP\\report");
    system("mkdir -p " OUT_DIR "/report");
}

static int load_spheres(void)
{
    FILE *fp = fopen(SRC_LIST, "r");
    char line[1024];
    if (!fp) {
        fprintf(stderr, "[L3MAP] cannot open %s\n", SRC_LIST);
        return -1;
    }
    if (!fgets(line, sizeof(line), fp)) { fclose(fp); return -1; }
    while (fgets(line, sizeof(line), fp)) {
        int id, mode, z;
        double x, y, zc, R, m;
        if (sscanf(line, "%d,%lf,%lf,%lf,%lf,%lf,%d,%d",
                   &id, &x, &y, &zc, &R, &m, &mode, &z) != 8)
            continue;
        if (n_all >= MAXP) break;
        if (mode != MOTION_FREE) continue;
        pid[n_free] = id;
        px[n_free] = x;
        py[n_free] = y;
        pR[n_free] = R;
        n_free++;
        n_all++;
    }
    fclose(fp);
    return (n_free > 0) ? 0 : -1;
}

static int count_lead(const double *gap, const int *mask, int n,
                      double gmin, double tol)
{
    int i, c = 0;
    if (gmin >= 1.0e299) return 0;
    for (i = 0; i < n; ++i) {
        if (!mask[i]) continue;
        if (gap[i] <= gmin + tol) c++;
    }
    return c;
}

static double min_masked(const double *gap, const int *mask, int n, int *i_min)
{
    int i;
    double g = 1.0e300;
    *i_min = -1;
    for (i = 0; i < n; ++i) {
        if (!mask[i]) continue;
        if (gap[i] < g) { g = gap[i]; *i_min = i; }
    }
    return g;
}

static double second_min(const double *gap, const int *mask, int n, int i_min)
{
    int i;
    double g = 1.0e300;
    for (i = 0; i < n; ++i) {
        if (!mask[i] || i == i_min) continue;
        if (gap[i] < g) g = gap[i];
    }
    return g;
}

int main(void)
{
    int i;
    double alpha = (double)ALPHA_DEG * M_PI / 180.0;
    double x_half = RD * sin(alpha);
    double R_sum = 0.0, R_mean, lead_tol, wide_tol;
    int in_x[MAXP], in_topB[MAXP], in_botB[MAXP];
    double gapA_top[MAXP], gapA_bot[MAXP], gapB[MAXP];
    int n_x = 0, n_topB = 0, n_botB = 0;
    int iAt, iAb, iBt, iBb;
    double gAt, gAb, gBt, gBb, gAt2, gAb2, gBt2, gBb2;
    int nAt, nAb, nBt, nBb, nAtw, nAbw, nBtw, nBbw;
    int dA, dB, d_all;
    FILE *fp, *fg;

    ensure_dirs();
    printf("[BR2_BPM_L3MAP] static arc-to-DEM gap map | alpha=%d y=pm Rd\n",
           ALPHA_DEG);
    printf("[BR2_BPM_L3MAP] OUT=%s  src=%s\n", OUT_DIR, SRC_LIST);

    if (load_spheres() != 0) return 1;
    for (i = 0; i < n_free; ++i) R_sum += pR[i];
    R_mean = R_sum / (double)n_free;
    lead_tol = LEAD_FRAC * R_mean;
    wide_tol = 0.10 * R_mean;

    for (i = 0; i < n_free; ++i) {
        double r = sqrt(px[i] * px[i] + py[i] * py[i]);
        double ang_top = atan2(fabs(px[i]), py[i]);
        double ang_bot = atan2(fabs(px[i]), -py[i]);
        in_x[i] = (px[i] >= -x_half && px[i] <= x_half) ? 1 : 0;
        in_topB[i] = (py[i] > 0.0 && ang_top <= alpha) ? 1 : 0;
        in_botB[i] = (py[i] < 0.0 && ang_bot <= alpha) ? 1 : 0;
        gapA_top[i] = RD - (py[i] + pR[i]);
        gapA_bot[i] = (py[i] - pR[i]) + RD;
        gapB[i] = RD - (r + pR[i]);
        if (in_x[i]) n_x++;
        if (in_topB[i]) n_topB++;
        if (in_botB[i]) n_botB++;
    }

    gAt = min_masked(gapA_top, in_x, n_free, &iAt);
    gAb = min_masked(gapA_bot, in_x, n_free, &iAb);
    gBt = min_masked(gapB, in_topB, n_free, &iBt);
    gBb = min_masked(gapB, in_botB, n_free, &iBb);
    gAt2 = second_min(gapA_top, in_x, n_free, iAt);
    gAb2 = second_min(gapA_bot, in_x, n_free, iAb);
    gBt2 = second_min(gapB, in_topB, n_free, iBt);
    gBb2 = second_min(gapB, in_botB, n_free, iBb);
    nAt = count_lead(gapA_top, in_x, n_free, gAt, lead_tol);
    nAb = count_lead(gapA_bot, in_x, n_free, gAb, lead_tol);
    nBt = count_lead(gapB, in_topB, n_free, gBt, lead_tol);
    nBb = count_lead(gapB, in_botB, n_free, gBb, lead_tol);
    nAtw = count_lead(gapA_top, in_x, n_free, gAt, wide_tol);
    nAbw = count_lead(gapA_bot, in_x, n_free, gAb, wide_tol);
    nBtw = count_lead(gapB, in_topB, n_free, gBt, wide_tol);
    nBbw = count_lead(gapB, in_botB, n_free, gBb, wide_tol);

    dA = (nAt == 1 && nAb == 1) ? 1 : 0;
    dB = (nBt == 1 && nBb == 1) ? 1 : 0;
    d_all = (dA || dB) ? 1 : 0;

    fp = fopen(OUT_DIR "/report/gap_list.csv", "w");
    if (fp) {
        fprintf(fp, "id,x,y,R,in_xwin,in_top_arc,in_bot_arc,"
                "gap_A_top,gap_A_bot,gap_B\n");
        for (i = 0; i < n_free; ++i) {
            if (!in_x[i] && !in_topB[i] && !in_botB[i]) continue;
            fprintf(fp, "%d,%.16e,%.16e,%.16e,%d,%d,%d,%.16e,%.16e,%.16e\n",
                    pid[i], px[i], py[i], pR[i],
                    in_x[i], in_topB[i], in_botB[i],
                    gapA_top[i], gapA_bot[i], gapB[i]);
        }
        fclose(fp);
    }

    fp = fopen(OUT_DIR "/report/leaders.csv", "w");
    if (fp) {
        fprintf(fp, "side,kind,id,x,y,R,gap_min,gap_2nd,delta,n_lead_001R,n_lead_010R\n");
        if (iAt >= 0)
            fprintf(fp, "top,A,%d,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%d,%d\n",
                    pid[iAt], px[iAt], py[iAt], pR[iAt], gAt, gAt2, gAt2 - gAt,
                    nAt, nAtw);
        if (iAb >= 0)
            fprintf(fp, "bot,A,%d,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%d,%d\n",
                    pid[iAb], px[iAb], py[iAb], pR[iAb], gAb, gAb2, gAb2 - gAb,
                    nAb, nAbw);
        if (iBt >= 0)
            fprintf(fp, "top,B,%d,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%d,%d\n",
                    pid[iBt], px[iBt], py[iBt], pR[iBt], gBt, gBt2, gBt2 - gBt,
                    nBt, nBtw);
        if (iBb >= 0)
            fprintf(fp, "bot,B,%d,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%d,%d\n",
                    pid[iBb], px[iBb], py[iBb], pR[iBb], gBb, gBb2, gBb2 - gBb,
                    nBb, nBbw);
        fclose(fp);
    }

    fg = fopen(OUT_DIR "/report/gates_map.csv", "w");
    if (fg) {
        fprintf(fg, "gate,result,value,criterion\n");
        fprintf(fg, "n_free,INFO,%d,from frozen L1 list\n", n_free);
        fprintf(fg, "n_in_xwin,INFO,%d,|x|<=Rd*sin(20)\n", n_x);
        fprintf(fg, "n_top_arcB,INFO,%d,angular sector alpha=20\n", n_topB);
        fprintf(fg, "n_bot_arcB,INFO,%d,angular sector alpha=20\n", n_botB);
        fprintf(fg, "x_half,INFO,%.8e,Rd*sin(alpha)\n", x_half);
        fprintf(fg, "lead_tol,INFO,%.8e,0.01*R_mean\n", lead_tol);
        fprintf(fg, "A_top_nlead,INFO,%d,flat plate y=+Rd\n", nAt);
        fprintf(fg, "A_bot_nlead,INFO,%d,flat plate y=-Rd\n", nAb);
        fprintf(fg, "B_top_nlead,INFO,%d,disk r=Rd\n", nBt);
        fprintf(fg, "B_bot_nlead,INFO,%d,disk r=Rd\n", nBb);
        fprintf(fg, "D_A,%s,n_lead_top=%d n_lead_bot=%d,both sides == 1\n",
                dA ? "CONFIRMED" : "NOT_UNIQUE", nAt, nAb);
        fprintf(fg, "D_B,%s,n_lead_top=%d n_lead_bot=%d,both sides == 1\n",
                dB ? "CONFIRMED" : "NOT_UNIQUE", nBt, nBb);
        fprintf(fg, "D_map,%s,D_A=%d D_B=%d,"
                "finite arc degenerates to single FREE pole\n",
                d_all ? "CONFIRMED" : "NOT_CONFIRMED", dA, dB);
        fclose(fg);
    }

    printf("[BR2_BPM_L3MAP] n_free=%d n_xwin=%d x_half=%.6e R_mean=%.6e\n",
           n_free, n_x, x_half, R_mean);
    printf("[BR2_BPM_L3MAP] A flat plate: top n_lead=%d gap=%.6e d2=%.6e | "
           "bot n_lead=%d gap=%.6e d2=%.6e\n",
           nAt, gAt, (iAt >= 0) ? (gAt2 - gAt) : -1.0,
           nAb, gAb, (iAb >= 0) ? (gAb2 - gAb) : -1.0);
    printf("[BR2_BPM_L3MAP] B disk r=Rd: top n_lead=%d gap=%.6e d2=%.6e | "
           "bot n_lead=%d gap=%.6e d2=%.6e\n",
           nBt, gBt, (iBt >= 0) ? (gBt2 - gBt) : -1.0,
           nBb, gBb, (iBb >= 0) ? (gBb2 - gBb) : -1.0);
    printf("[BR2_BPM_L3MAP] D_A=%s D_B=%s D_map=%s\n",
           dA ? "CONFIRMED" : "NOT_UNIQUE",
           dB ? "CONFIRMED" : "NOT_UNIQUE",
           d_all ? "CONFIRMED" : "NOT_CONFIRMED");
    return d_all ? 0 : 1;
}
