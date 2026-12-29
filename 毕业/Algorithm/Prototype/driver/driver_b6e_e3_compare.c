/*
 * B6-E E3 compare — Matched PureDEM vs SYM-R3D (exploratory)
 *
 * Reads existing CSVs; does not re-simulate.
 * NOT Formal <=20% gate.
 * Output: Result/B6E_E3_compare/
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define PURE_ROOT "Result/B6E_E3_puredem_roll"
#define SYM_ROOT  "Result/B6E_E2_R3D_sym_roll"
#define OUT_ROOT  "Result/B6E_E3_compare"
#define MAX_ROWS  4096

typedef struct {
    int n;
    int step[MAX_ROWS];
    double t[MAX_ROWS];
    double x[MAX_ROWS];
    double Fn[MAX_ROWS];
    double Fr[MAX_ROWS];
    double Fs[MAX_ROWS];
    double F[MAX_ROWS];
    int n_broken[MAX_ROWS];
} ForcePath;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result\\B6E_E3_compare\\log mkdir Result\\B6E_E3_compare\\log");
    system("if not exist Result\\B6E_E3_compare\\curve mkdir Result\\B6E_E3_compare\\curve");
#else
    system("mkdir -p " OUT_ROOT "/log " OUT_ROOT "/curve");
#endif
}

static int read_kv(const char *path, const char *key, char *val, int vlen)
{
    FILE *fp;
    char line[512], k[256];
    fp = fopen(path, "r");
    if (!fp) return -1;
    while (fgets(line, sizeof(line), fp)) {
        char *comma = strchr(line, ',');
        if (!comma) continue;
        *comma = '\0';
        strncpy(k, line, sizeof(k) - 1);
        k[sizeof(k) - 1] = '\0';
        if (strcmp(k, key) == 0) {
            strncpy(val, comma + 1, (size_t)vlen - 1);
            val[vlen - 1] = '\0';
            {
                size_t n = strlen(val);
                while (n > 0 && (val[n - 1] == '\n' || val[n - 1] == '\r'))
                    val[--n] = '\0';
            }
            fclose(fp);
            return 0;
        }
    }
    fclose(fp);
    return -1;
}

static ForcePath *force_path_new(void)
{
    ForcePath *c = (ForcePath *)calloc(1, sizeof(ForcePath));
    return c;
}

static void force_path_free(ForcePath *c)
{
    free(c);
}

static int read_force_path(const char *path, ForcePath *c)
{
    FILE *fp;
    char line[1024];
    int n = 0;
    fp = fopen(path, "r");
    if (!fp) return -1;
    if (!fgets(line, sizeof(line), fp)) { fclose(fp); return -1; }
    while (fgets(line, sizeof(line), fp) && n < MAX_ROWS) {
        int step, ncd, nbr;
        double t, x, th, V, om, slip, Fn, Fr, Fs, F;
        if (sscanf(line, "%d,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%d,%d",
                   &step, &t, &x, &th, &V, &om, &slip,
                   &Fn, &Fr, &Fs, &F, &ncd, &nbr) < 13)
            continue;
        c->step[n] = step;
        c->t[n] = t;
        c->x[n] = x;
        c->Fn[n] = Fn;
        c->Fr[n] = Fr;
        c->Fs[n] = Fs;
        c->F[n] = F;
        c->n_broken[n] = nbr;
        n++;
    }
    fclose(fp);
    c->n = n;
    return (n > 0) ? 0 : -1;
}

static double peak(const double *v, int n)
{
    int i;
    double p = 0.0;
    for (i = 0; i < n; ++i) {
        double a = fabs(v[i]);
        if (a > p) p = a;
    }
    return p;
}

static double mean_roll(const ForcePath *c)
{
    int i, cnt = 0;
    double sfn = 0.0, sfr = 0.0;
    for (i = 0; i < c->n; ++i) {
        if (c->t[i] <= 2.0e-4 + 1e-12) continue;
        sfn += fabs(c->Fn[i]);
        sfr += fabs(c->Fr[i]);
        cnt++;
    }
    if (cnt <= 0 || sfn <= 0.0) return 0.0;
    return sfr / sfn;
}

static int find_step(const ForcePath *c, int step)
{
    int i;
    for (i = 0; i < c->n; ++i)
        if (c->step[i] == step) return i;
    return -1;
}

int main(void)
{
    ForcePath *pure = force_path_new();
    ForcePath *sym = force_path_new();
    FILE *fp;
    char path[512];
    int i, ok = 1;
    double dF_rms = 0.0, dFn_rms = 0.0, dFr_rms = 0.0;
    int n_common = 0;
    double Fpeak_p, Fpeak_s, FrFn_p, FrFn_s;
    double broken_p, broken_s;
    if (!pure || !sym) return 1;
    ensure_dirs();
    printf("[B6-E3] compare Matched PureDEM vs SYM-R3D\n");

    snprintf(path, sizeof(path), "%s/curve/force_path.csv", PURE_ROOT);
    if (read_force_path(path, pure) != 0) {
        fprintf(stderr, "[B6-E3] missing %s\n", path);
        ok = 0;
    }
    snprintf(path, sizeof(path), "%s/curve/force_path.csv", SYM_ROOT);
    if (read_force_path(path, sym) != 0) {
        fprintf(stderr, "[B6-E3] missing %s\n", path);
        ok = 0;
    }
    if (!ok) {
        force_path_free(pure);
        force_path_free(sym);
        return 2;
    }

    Fpeak_p = peak(pure->F, pure->n);
    Fpeak_s = peak(sym->F, sym->n);
    FrFn_p = mean_roll(pure);
    FrFn_s = mean_roll(sym);
    broken_p = (double)pure->n_broken[pure->n - 1];
    broken_s = (double)sym->n_broken[sym->n - 1];

    snprintf(path, sizeof(path), "%s/curve/force_overlay.csv", OUT_ROOT);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "step,t_pure,F_pure,Fn_pure,Fr_pure,n_broken_pure,"
                "F_sym,Fn_sym,Fr_sym,n_broken_sym,dF,dFn,dFr\n");
        for (i = 0; i < pure->n; ++i) {
            int j = find_step(sym, pure->step[i]);
            if (j < 0) continue;
            n_common++;
            dF_rms += (pure->F[i] - sym->F[j]) * (pure->F[i] - sym->F[j]);
            dFn_rms += (pure->Fn[i] - sym->Fn[j]) * (pure->Fn[i] - sym->Fn[j]);
            dFr_rms += (pure->Fr[i] - sym->Fr[j]) * (pure->Fr[i] - sym->Fr[j]);
            fprintf(fp, "%d,%.8e,%.8e,%.8e,%.8e,%d,%.8e,%.8e,%.8e,%d,%.8e,%.8e,%.8e\n",
                    pure->step[i], pure->t[i],
                    pure->F[i], pure->Fn[i], pure->Fr[i], pure->n_broken[i],
                    sym->F[j], sym->Fn[j], sym->Fr[j], sym->n_broken[j],
                    pure->F[i] - sym->F[j],
                    pure->Fn[i] - sym->Fn[j],
                    pure->Fr[i] - sym->Fr[j]);
        }
        fclose(fp);
    }
    if (n_common > 0) {
        dF_rms = sqrt(dF_rms / (double)n_common);
        dFn_rms = sqrt(dFn_rms / (double)n_common);
        dFr_rms = sqrt(dFr_rms / (double)n_common);
    }

    snprintf(path, sizeof(path), "%s/log/compare_report.txt", OUT_ROOT);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "identity,exploratory_compare, not Formal <=20%%\n");
        fprintf(fp, "pure_root,%s\n", PURE_ROOT);
        fprintf(fp, "sym_root,%s\n", SYM_ROOT);
        fprintf(fp, "n_common_steps,%d\n", n_common);
        fprintf(fp, "F_peak_pure,%.6e\n", Fpeak_p);
        fprintf(fp, "F_peak_sym,%.6e\n", Fpeak_s);
        fprintf(fp, "F_peak_ratio_pure_over_sym,%.6e\n",
                Fpeak_s > 0.0 ? Fpeak_p / Fpeak_s : 0.0);
        fprintf(fp, "Fr_over_Fn_mean_roll_pure,%.6e\n", FrFn_p);
        fprintf(fp, "Fr_over_Fn_mean_roll_sym,%.6e\n", FrFn_s);
        fprintf(fp, "broken_end_pure,%.0f\n", broken_p);
        fprintf(fp, "broken_end_sym,%.0f\n", broken_s);
        fprintf(fp, "dF_RMS,%.6e\n", dF_rms);
        fprintf(fp, "dFn_RMS,%.6e\n", dFn_rms);
        fprintf(fp, "dFr_RMS,%.6e\n", dFr_rms);
        fprintf(fp, "dF_RMS_over_Fpeak_sym,%.6e\n",
                Fpeak_s > 0.0 ? dF_rms / Fpeak_s : 0.0);
        fprintf(fp, "note,Matched geometry/material/timing; PureDEM=full block, SYM=pocket+FEM\n");
        fprintf(fp, "note2,No formal PASS; observational E3 only\n");
        fprintf(fp, "verdict,exploratory_compare_ok\n");
        fclose(fp);
    }

    snprintf(path, sizeof(path), "%s/log/verdict.txt", OUT_ROOT);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "exploratory_compare_ok\n");
        fclose(fp);
    }

    printf("[B6-E3] compare done n=%d dF_RMS/Fpeak_sym=%.3f Fr/Fn pure=%.3f sym=%.3f OUT=%s\n",
           n_common, Fpeak_s > 0 ? dF_rms / Fpeak_s : 0.0,
           FrFn_p, FrFn_s, OUT_ROOT);
    force_path_free(pure);
    force_path_free(sym);
    return 0;
}
