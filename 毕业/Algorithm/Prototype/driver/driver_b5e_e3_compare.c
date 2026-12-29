/*
 * B5-E E3 compare — PureDEM-REF (rdense) vs SYM (E2)
 *
 * Reads existing CSVs / report.txt; does not re-simulate.
 * Writes Result/B5E_E3_compare/log/ and curve overlay.
 *
 * Identity: exploratory / not MultiFracS calibrated / not Formal B5 Acceptance.
 * Does NOT emit formal PASS or ≤20% verdict.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define PURE_ROOT "Result/B5E_E3_compare/puredem"
#define SYM_ROOT  "Result/B5E_E2_sym_indent"
#define OUT_ROOT  "Result/B5E_E3_compare"

#define MAX_ROWS 8192

typedef struct {
    int n;
    double delta[MAX_ROWS];
    double F[MAX_ROWS];
    double F_dem[MAX_ROWS];
    double F_fem[MAX_ROWS];
    int n_broken[MAX_ROWS];
} ForceCurve;

typedef struct {
    int n;
    double x[MAX_ROWS];
    double y[MAX_ROWS];
    int step[MAX_ROWS];
} BreakEvents;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result\\B5E_E3_compare\\log mkdir Result\\B5E_E3_compare\\log");
    system("if not exist Result\\B5E_E3_compare\\curve mkdir Result\\B5E_E3_compare\\curve");
    system("if not exist Result\\B5E_E3_compare\\sym mkdir Result\\B5E_E3_compare\\sym");
#else
    system("mkdir -p " OUT_ROOT "/log " OUT_ROOT "/curve " OUT_ROOT "/sym");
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

static int read_force(const char *path, ForceCurve *c)
{
    FILE *fp;
    char line[1024];
    int n = 0;
    fp = fopen(path, "r");
    if (!fp) return -1;
    if (!fgets(line, sizeof(line), fp)) { fclose(fp); return -1; }
    while (fgets(line, sizeof(line), fp) && n < MAX_ROWS) {
        int step, ncd, ncf, nbr;
        double t, delta, tip, F, Fd, Ff, pen;
        int ncol = sscanf(line,
                          "%d,%lf,%lf,%lf,%lf,%lf,%lf,%d,%d,%lf,%d",
                          &step, &t, &delta, &tip, &F, &Fd, &Ff,
                          &ncd, &ncf, &pen, &nbr);
        if (ncol < 11) {
            /* older PureDEM without F_dem/F_fem: try shorter */
            ncol = sscanf(line, "%d,%lf,%lf,%lf,%lf,%d,%lf,%d",
                          &step, &t, &delta, &tip, &F, &ncd, &pen, &nbr);
            if (ncol < 8) continue;
            Fd = F; Ff = 0.0;
        }
        c->delta[n] = delta;
        c->F[n] = F;
        c->F_dem[n] = Fd;
        c->F_fem[n] = Ff;
        c->n_broken[n] = nbr;
        n++;
    }
    fclose(fp);
    c->n = n;
    return (n > 0) ? 0 : -1;
}

static int read_breaks(const char *path, BreakEvents *e)
{
    FILE *fp;
    char line[512];
    int n = 0;
    fp = fopen(path, "r");
    if (!fp) return -1;
    if (!fgets(line, sizeof(line), fp)) { fclose(fp); return -1; }
    while (fgets(line, sizeof(line), fp) && n < MAX_ROWS) {
        int step, id, ty;
        double x, y, Fn;
        if (sscanf(line, "%d,%d,%d,%lf,%lf,%lf",
                   &step, &id, &ty, &x, &y, &Fn) < 6)
            continue;
        e->step[n] = step;
        e->x[n] = x;
        e->y[n] = y;
        n++;
    }
    fclose(fp);
    e->n = n;
    return 0;
}

static void damage_from_events(const BreakEvents *e, double *W, double *D)
{
    int i, have = 0;
    double xmin = 0, xmax = 0, ymin = 0;
    for (i = 0; i < e->n; ++i) {
        if (!have) {
            xmin = xmax = e->x[i];
            ymin = e->y[i];
            have = 1;
        } else {
            if (e->x[i] < xmin) xmin = e->x[i];
            if (e->x[i] > xmax) xmax = e->x[i];
            if (e->y[i] < ymin) ymin = e->y[i];
        }
    }
    *W = have ? (xmax - xmin) : 0.0;
    *D = have ? ((ymin < 0.0) ? -ymin : 0.0) : 0.0;
}

static double peak_F(const ForceCurve *c)
{
    int i;
    double p = 0.0;
    for (i = 0; i < c->n; ++i)
        if (c->F[i] > p) p = c->F[i];
    return p;
}

static double peak_F_dem(const ForceCurve *c)
{
    int i;
    double p = 0.0;
    for (i = 0; i < c->n; ++i)
        if (c->F_dem[i] > p) p = c->F_dem[i];
    return p;
}

static double peak_F_fem(const ForceCurve *c)
{
    int i;
    double p = 0.0;
    for (i = 0; i < c->n; ++i)
        if (c->F_fem[i] > p) p = c->F_fem[i];
    return p;
}

/* Interpolate F at delta on curve (linear). */
static double F_at_delta(const ForceCurve *c, double d)
{
    int i;
    if (c->n <= 0) return 0.0;
    if (d <= c->delta[0]) return c->F[0];
    if (d >= c->delta[c->n - 1]) return c->F[c->n - 1];
    for (i = 0; i < c->n - 1; ++i) {
        if (d >= c->delta[i] && d <= c->delta[i + 1]) {
            double t = (c->delta[i + 1] - c->delta[i]);
            double a = (t > 0.0) ? (d - c->delta[i]) / t : 0.0;
            return c->F[i] * (1.0 - a) + c->F[i + 1] * a;
        }
    }
    return c->F[c->n - 1];
}

static double rms_F_delta(const ForceCurve *ref, const ForceCurve *oth)
{
    int i, n = 0;
    double s = 0.0;
    for (i = 0; i < ref->n; ++i) {
        double d = ref->delta[i];
        double Fr = ref->F[i];
        double Fo = F_at_delta(oth, d);
        double e = Fo - Fr;
        s += e * e;
        n++;
    }
    if (n <= 0) return 0.0;
    return sqrt(s / (double)n);
}

static int copy_sym_pointer(void)
{
    char cmd[1024];
#ifdef _WIN32
    snprintf(cmd, sizeof(cmd),
             "if exist \"%s\\log\\report.txt\" ("
             " copy /Y \"%s\\log\\report.txt\" \"%s\\sym\\report.txt\" >nul"
             " & copy /Y \"%s\\curve\\force_penetration.csv\" \"%s\\sym\\force_penetration.csv\" >nul"
             " & copy /Y \"%s\\curve\\broken_ratio.csv\" \"%s\\sym\\broken_ratio.csv\" >nul"
             " & copy /Y \"%s\\events\\bond_break.csv\" \"%s\\sym\\bond_break.csv\" >nul"
             ")",
             SYM_ROOT,
             SYM_ROOT, OUT_ROOT,
             SYM_ROOT, OUT_ROOT,
             SYM_ROOT, OUT_ROOT,
             SYM_ROOT, OUT_ROOT);
#else
    snprintf(cmd, sizeof(cmd),
             "cp -f %s/log/report.txt %s/sym/report.txt; "
             "cp -f %s/curve/force_penetration.csv %s/sym/; "
             "cp -f %s/curve/broken_ratio.csv %s/sym/; "
             "cp -f %s/events/bond_break.csv %s/sym/",
             SYM_ROOT, OUT_ROOT, SYM_ROOT, OUT_ROOT,
             SYM_ROOT, OUT_ROOT, SYM_ROOT, OUT_ROOT);
#endif
    return system(cmd);
}

int main(void)
{
    ForceCurve pure, sym;
    BreakEvents pure_ev, sym_ev;
    FILE *fp;
    char path[512], buf[256];
    double Fp, Fs, Wp, Dp, Ws, Ds, Erms;
    double Fd_p, Ff_p, Fd_s, Ff_s;
    double d1p = -1.0, d1s = -1.0;
    int nb_p = 0, nb_s = 0, ndet_p = -1;
    int i, ok_pure = 1, ok_sym = 1;

    ensure_dirs();
    printf("[E3] compare PureDEM-REF(rdense) vs SYM(E2)\n");
    printf("[E3] identity: exploratory / not MultiFracS calibrated / "
           "not Formal B5 Acceptance\n");

    snprintf(path, sizeof(path), "%s/curve/force_penetration.csv", PURE_ROOT);
    if (read_force(path, &pure) != 0) {
        fprintf(stderr, "[E3] missing PureDEM force curve: %s\n", path);
        ok_pure = 0;
    }
    snprintf(path, sizeof(path), "%s/curve/force_penetration.csv", SYM_ROOT);
    if (read_force(path, &sym) != 0) {
        fprintf(stderr, "[E3] missing SYM force curve: %s\n", path);
        ok_sym = 0;
    }
    snprintf(path, sizeof(path), "%s/events/bond_break.csv", PURE_ROOT);
    read_breaks(path, &pure_ev);
    snprintf(path, sizeof(path), "%s/events/bond_break.csv", SYM_ROOT);
    read_breaks(path, &sym_ev);

    if (!ok_pure || !ok_sym) {
        snprintf(path, sizeof(path), "%s/log/verdict.txt", OUT_ROOT);
        fp = fopen(path, "w");
        if (fp) {
            fprintf(fp, "exploratory_fail\n");
            fclose(fp);
        }
        return 2;
    }

    copy_sym_pointer();

    Fp = peak_F(&pure);
    Fs = peak_F(&sym);
    Fd_p = peak_F_dem(&pure);
    Ff_p = peak_F_fem(&pure);
    Fd_s = peak_F_dem(&sym);
    Ff_s = peak_F_fem(&sym);
    damage_from_events(&pure_ev, &Wp, &Dp);
    damage_from_events(&sym_ev, &Ws, &Ds);
    Erms = rms_F_delta(&pure, &sym);
    nb_p = pure_ev.n;
    nb_s = sym_ev.n;
    if (pure_ev.n > 0 && pure.n > 0) {
        /* delta at first break step from force curve nearest step */
        for (i = 0; i < pure.n; ++i) {
            if (pure.n_broken[i] > 0) {
                d1p = pure.delta[i];
                break;
            }
        }
    }
    if (sym_ev.n > 0 && sym.n > 0) {
        for (i = 0; i < sym.n; ++i) {
            if (sym.n_broken[i] > 0) {
                d1s = sym.delta[i];
                break;
            }
        }
    }

    snprintf(path, sizeof(path), "%s/log/report.txt", PURE_ROOT);
    if (read_kv(path, "n_detached", buf, sizeof(buf)) == 0)
        ndet_p = atoi(buf);
    if (read_kv(path, "W_damage", buf, sizeof(buf)) == 0)
        Wp = atof(buf);
    if (read_kv(path, "D_damage", buf, sizeof(buf)) == 0)
        Dp = atof(buf);
    if (read_kv(path, "delta_first", buf, sizeof(buf)) == 0)
        d1p = atof(buf);

    /* Overlay CSV */
    snprintf(path, sizeof(path), "%s/curve/F_delta_overlay.csv", OUT_ROOT);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "delta,F_puredem,F_sym,F_sym_dem,F_sym_fem,n_broken_puredem,n_broken_sym\n");
        for (i = 0; i < pure.n; ++i) {
            double d = pure.delta[i];
            double Fs_i = F_at_delta(&sym, d);
            double Fd_i = 0.0, Ff_i = 0.0;
            int nbr_s = 0, j;
            /* nearest sym row for dem/fem/broken */
            for (j = 0; j < sym.n; ++j) {
                if (fabs(sym.delta[j] - d) < 1.0e-12 ||
                    (j < sym.n - 1 && d >= sym.delta[j] && d <= sym.delta[j + 1])) {
                    Fd_i = sym.F_dem[j];
                    Ff_i = sym.F_fem[j];
                    nbr_s = sym.n_broken[j];
                    if (j < sym.n - 1 && d > sym.delta[j]) {
                        double t = sym.delta[j + 1] - sym.delta[j];
                        double a = (t > 0) ? (d - sym.delta[j]) / t : 0.0;
                        Fd_i = sym.F_dem[j] * (1 - a) + sym.F_dem[j + 1] * a;
                        Ff_i = sym.F_fem[j] * (1 - a) + sym.F_fem[j + 1] * a;
                        nbr_s = sym.n_broken[j];
                    }
                    break;
                }
            }
            fprintf(fp, "%.8e,%.8e,%.8e,%.8e,%.8e,%d,%d\n",
                    d, pure.F[i], Fs_i, Fd_i, Ff_i,
                    pure.n_broken[i], nbr_s);
        }
        fclose(fp);
    }

    snprintf(path, sizeof(path), "%s/log/compare_report.txt", OUT_ROOT);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "identity,exploratory\n");
        fprintf(fp, "not_MultiFracS_calibrated,YES\n");
        fprintf(fp, "not_Formal_B5_Acceptance,YES\n");
        fprintf(fp, "formal_pass,FORBIDDEN\n");
        fprintf(fp, "unique_variable,architecture PureDEM_full vs SYM_strip+Proxy\n");
        fprintf(fp, "packing,same_rdense_seed_%u_style\n", 20260827u);
        fprintf(fp, "gap_tol_locked,0.1*Rmean (same as E2)\n");
        fprintf(fp, "\n");
        fprintf(fp, "=== scalars ===\n");
        fprintf(fp, "F_peak_PureDEM,%.6e\n", Fp);
        fprintf(fp, "F_peak_SYM,%.6e\n", Fs);
        fprintf(fp, "F_peak_rel_diff,%.6e\n",
                (Fp > 0.0) ? fabs(Fs - Fp) / Fp : 0.0);
        fprintf(fp, "E_Fdelta_RMS,%.6e\n", Erms);
        fprintf(fp, "E_Fdelta_RMS_over_Fpeak_REF,%.6e\n",
                (Fp > 0.0) ? Erms / Fp : 0.0);
        fprintf(fp, "delta_first_PureDEM,%.6e\n", d1p);
        fprintf(fp, "delta_first_SYM,%.6e\n", d1s);
        fprintf(fp, "n_break_events_PureDEM,%d\n", nb_p);
        fprintf(fp, "n_break_events_SYM,%d\n", nb_s);
        fprintf(fp, "W_damage_PureDEM,%.6e\n", Wp);
        fprintf(fp, "D_damage_PureDEM,%.6e\n", Dp);
        fprintf(fp, "W_damage_SYM,%.6e\n", Ws);
        fprintf(fp, "D_damage_SYM,%.6e\n", Ds);
        fprintf(fp, "n_detached_PureDEM,%d\n", ndet_p);
        fprintf(fp, "n_detached_SYM,NA_postprocess\n");
        fprintf(fp, "\n");
        fprintf(fp, "=== force_path_audit ===\n");
        fprintf(fp, "PureDEM_Fdem_peak,%.6e\n", Fd_p);
        fprintf(fp, "PureDEM_Ffem_peak,%.6e\n", Ff_p);
        fprintf(fp, "SYM_Fdem_peak,%.6e\n", Fd_s);
        fprintf(fp, "SYM_Ffem_peak,%.6e\n", Ff_s);
        fprintf(fp, "SYM_load_into_FEM,%s\n",
                (Ff_s > 1.0e-3) ? "YES" : "NO_or_tiny");
        fprintf(fp, "\n");
        fprintf(fp, "=== observation_notes ===\n");
        fprintf(fp, "note1,Do NOT treat E2 alone as better/worse than PureDEM\n");
        fprintf(fp, "note2,Compare mechanism: tip damage + broken evolution + FEM path\n");
        fprintf(fp, "note3,No <=20%% Formal gate applied\n");
        fprintf(fp, "verdict,exploratory_compare_ok\n");
        fclose(fp);
    }

    snprintf(path, sizeof(path), "%s/log/verdict.txt", OUT_ROOT);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "exploratory_compare_ok\n");
        fprintf(fp, "not Formal B5 Acceptance\n");
        fclose(fp);
    }

    printf("[E3] Fpeak REF=%.3e SYM=%.3e |rel|=%.3f  E_rms/Fp=%.3f\n",
           Fp, Fs, (Fp > 0) ? fabs(Fs - Fp) / Fp : 0.0,
           (Fp > 0) ? Erms / Fp : 0.0);
    printf("[E3] W/D REF=%.3e/%.3e SYM=%.3e/%.3e\n", Wp, Dp, Ws, Ds);
    printf("[E3] force_path SYM Fdem_peak=%.3e Ffem_peak=%.3e\n", Fd_s, Ff_s);
    printf("[E3] wrote %s/log/compare_report.txt\n", OUT_ROOT);
    return 0;
}
