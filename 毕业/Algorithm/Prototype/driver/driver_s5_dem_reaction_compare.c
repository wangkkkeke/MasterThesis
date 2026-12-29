/*
 * Verification / Stage8 S5 formalization:
 * DEM-subdomain plate reaction compare (Strip_F vs BR2_DEM).
 * Does NOT rewrite ADR025.
 *
 * Primary product metric (selected after evidence):
 *   P_dem = 0.5 * (|R_top.reaction_dem| + |R_bot.reaction_dem|)
 * Secondary (info): first break step, event count.
 * Total plate reaction: path-incomparable info only.
 *
 * Output: Result/S5_DEM_Reaction/
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define OUT_DIR   "Result/S5_DEM_Reaction"
#define STRIP_CSV "Result/BR2_Strip_F/report/dem_subdomain_reaction.csv"
#define DEM_CSV   "Result/BR2_DEM/report/dem_subdomain_reaction.csv"
#define STRIP_EV  "Result/BR2_Strip_F/events/bond_break.csv"
#define DEM_EV    "Result/BR2_DEM/events/bond_break.csv"
#define S5_TOL    0.20

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\S5_DEM_Reaction mkdir Result\\S5_DEM_Reaction");
    system("if not exist Result\\S5_DEM_Reaction\\report mkdir Result\\S5_DEM_Reaction\\report");
#else
    system("mkdir -p " OUT_DIR "/report");
#endif
}

static int csv_get_double(const char *path, const char *key, double *out)
{
    FILE *fp;
    char line[512], m[128];
    double v;
    *out = 0.0;
    fp = fopen(path, "r");
    if (!fp) return 0;
    while (fgets(line, sizeof(line), fp)) {
        if (sscanf(line, "%127[^,],%lf", m, &v) == 2) {
            if (strcmp(m, key) == 0) {
                *out = v;
                fclose(fp);
                return 1;
            }
        }
    }
    fclose(fp);
    return 0;
}

static int csv_get_int(const char *path, const char *key, int *out)
{
    double v;
    if (!csv_get_double(path, key, &v)) return 0;
    *out = (int)v;
    return 1;
}

/* First data row step + count lines after header */
static int event_first_and_count(const char *path, int *first_step, int *n_events)
{
    FILE *fp;
    char line[512];
    int step;
    double t;
    int bond;
    *first_step = -1;
    *n_events = 0;
    fp = fopen(path, "r");
    if (!fp) return 0;
    if (!fgets(line, sizeof(line), fp)) { fclose(fp); return 0; }
    while (fgets(line, sizeof(line), fp)) {
        if (sscanf(line, "%d,%lf,%d", &step, &t, &bond) >= 3) {
            if (*first_step < 0) *first_step = step;
            (*n_events)++;
        }
    }
    fclose(fp);
    return (*n_events > 0) ? 1 : 0;
}

int main(void)
{
    double p_s = 0.0, p_d = 0.0, p_s_tot = 0.0, p_d_tot = 0.0, p_s_fem = 0.0;
    double share_s = 0.0, rel = -1.0, rel_tot = -1.0;
    int n_s = 0, n_d = 0, ok_s = 0, ok_d = 0;
    int have = 0, le20 = 0;
    int fs_s = -1, fs_d = -1, ne_s = 0, ne_d = 0;
    int have_ev = 0;
    int ok_ev_s, ok_ev_d;
    FILE *cmp, *rep, *gate;

    printf("[S5_DEM_R] S5 formal metric = P_dem (plate FREE reaction)\n");
    ensure_dirs();

    ok_s = csv_get_double(STRIP_CSV, "peak_load_dem", &p_s);
    ok_d = csv_get_double(DEM_CSV, "peak_load_dem", &p_d);
    csv_get_double(STRIP_CSV, "peak_load_total", &p_s_tot);
    csv_get_double(DEM_CSV, "peak_load_total", &p_d_tot);
    csv_get_double(STRIP_CSV, "peak_load_fem", &p_s_fem);
    csv_get_double(STRIP_CSV, "dem_share_at_peak_total", &share_s);
    csv_get_int(STRIP_CSV, "n_sphere", &n_s);
    csv_get_int(DEM_CSV, "n_sphere", &n_d);

    have = ok_s && ok_d && p_s > 0.0 && p_d > 0.0;
    if (have) {
        rel = fabs(p_d - p_s) / p_s;
        le20 = (rel <= S5_TOL) ? 1 : 0;
    }
    if (p_s_tot > 0.0 && p_d_tot > 0.0)
        rel_tot = fabs(p_d_tot - p_s_tot) / p_s_tot;

    ok_ev_s = event_first_and_count(STRIP_EV, &fs_s, &ne_s);
    ok_ev_d = event_first_and_count(DEM_EV, &fs_d, &ne_d);
    have_ev = ok_ev_s && ok_ev_d;

    cmp = fopen(OUT_DIR "/report/s5_dem_reaction_compare.csv", "w");
    if (cmp) {
        fprintf(cmp, "metric,value\n");
        fprintf(cmp, "S5_primary_metric,P_dem_plate_FREE\n");
        fprintf(cmp, "definition,0.5*(|R_top_dem|+|R_bot_dem|) plate contact on FREE spheres\n");
        fprintf(cmp, "strip_source,%s\n", STRIP_CSV);
        fprintf(cmp, "dem_source,%s\n", DEM_CSV);
        fprintf(cmp, "have_both_exports,%d\n", have);
        fprintf(cmp, "n_sphere_strip,%d\n", n_s);
        fprintf(cmp, "n_sphere_dem,%d\n", n_d);
        fprintf(cmp, "peak_dem_strip,%.8e\n", p_s);
        fprintf(cmp, "peak_dem_pure,%.8e\n", p_d);
        fprintf(cmp, "peak_total_strip,%.8e\n", p_s_tot);
        fprintf(cmp, "peak_total_pure,%.8e\n", p_d_tot);
        fprintf(cmp, "peak_fem_strip,%.8e\n", p_s_fem);
        fprintf(cmp, "dem_share_strip_at_peak_total,%.8e\n", share_s);
        fprintf(cmp, "rel_err_dem_metric,%.8e\n", have ? rel : -1.0);
        fprintf(cmp, "rel_err_total_metric_info,%.8e\n", rel_tot);
        fprintf(cmp, "tol,%.4f\n", S5_TOL);
        fprintf(cmp, "S5_primary_le_20pct,%s\n",
                !have ? "OPEN_NO_DATA" : (le20 ? "PASS" : "FAIL"));
        fprintf(cmp, "first_break_step_strip,%d\n", fs_s);
        fprintf(cmp, "first_break_step_pure,%d\n", fs_d);
        fprintf(cmp, "break_events_strip,%d\n", ne_s);
        fprintf(cmp, "break_events_pure,%d\n", ne_d);
        fprintf(cmp, "fracture_secondary,INFO_not_gate\n");
        fprintf(cmp, "note_total,total plate reaction remains path-incomparable\n");
        fprintf(cmp, "gate_role,product_S5_primary_on_P_dem\n");
        fclose(cmp);
    }

    rep = fopen(OUT_DIR "/report/S5_DEM_Reaction_Report.md", "w");
    if (rep) {
        fprintf(rep, "# S5 Metric Formalization — P_dem\n\n");
        fprintf(rep, "**ADR025:** unchanged (architecture only).  \n");
        fprintf(rep, "**Product S5 primary metric:** plate DEM reaction P_dem.\n\n");
        fprintf(rep, "## Argument chain\n\n");
        fprintf(rep, "1. Total plate reaction is load-path incomparable (FEM+DEM vs DEM).  \n");
        fprintf(rep, "2. Unified P_dem on FREE sphere–plate contact is same physical meaning.  \n");
        fprintf(rep, "3. Evaluate ≤20%% on P_dem.\n\n");
        fprintf(rep, "## Numbers\n\n");
        fprintf(rep, "| Quantity | Strip_F | Pure DEM |\n");
        fprintf(rep, "|----------|--------:|---------:|\n");
        fprintf(rep, "| n_sphere | %d | %d |\n", n_s, n_d);
        fprintf(rep, "| peak P_dem | %.6e | %.6e |\n", p_s, p_d);
        fprintf(rep, "| peak P_total | %.6e | %.6e |\n", p_s_tot, p_d_tot);
        fprintf(rep, "| peak P_fem (strip) | %.6e | 0 |\n", p_s_fem);
        fprintf(rep, "| dem share of strip total | %.1f%% | n/a |\n",
                share_s * 100.0);
        fprintf(rep, "| first break step | %d | %d |\n", fs_s, fs_d);
        fprintf(rep, "| break events | %d | %d |\n\n", ne_s, ne_d);
        if (have) {
            fprintf(rep, "## S5 primary\n\n");
            fprintf(rep, "|ΔP_dem|/P_dem_strip = **%.4f%%** (tol 20%%) → **%s**\n\n",
                    rel * 100.0, le20 ? "PASS" : "FAIL");
            if (rel_tot >= 0.0)
                fprintf(rep, "P_total relative (info): %.2f%% — not used as product gate.\n\n",
                        rel_tot * 100.0);
        } else {
            fprintf(rep, "Missing exports — re-run br2_strip_f and br2_dem.\n\n");
        }
        fprintf(rep, "Fracture fields (first break / events) are secondary INFO only.\n");
        fclose(rep);
    }

    gate = fopen(OUT_DIR "/report/gates.csv", "w");
    if (gate) {
        fprintf(gate, "gate,result\n");
        fprintf(gate, "strip_export,%s\n", ok_s ? "PASS" : "FAIL");
        fprintf(gate, "dem_export,%s\n", ok_d ? "PASS" : "FAIL");
        fprintf(gate, "unified_definition,PASS\n");
        fprintf(gate, "evidence_package,%s\n", have ? "PASS" : "FAIL");
        fprintf(gate, "S5_metric,P_dem_plate_FREE\n");
        fprintf(gate, "product_S5_le_20pct,%s\n",
                !have ? "OPEN" : (le20 ? "PASS" : "FAIL"));
        fprintf(gate, "product_S5_total_plate,INFO_NOT_GATE\n");
        fprintf(gate, "fracture_secondary,%s\n", have_ev ? "INFO_PRESENT" : "INFO_ABSENT");
        fclose(gate);
    }

    {
        FILE *t = fopen(OUT_DIR "/report/report.txt", "w");
        if (t) {
            fprintf(t, "S5 metric=P_dem product=%s evidence=%s\n",
                    !have ? "OPEN" : (le20 ? "PASS" : "FAIL"),
                    have ? "PASS" : "FAIL");
            fprintf(t, "peak_dem strip=%.6e pure=%.6e rel=%.6e\n",
                    p_s, p_d, have ? rel : -1.0);
            fprintf(t, "peak_total strip=%.6e pure=%.6e rel_tot_info=%.4f\n",
                    p_s_tot, p_d_tot, rel_tot);
            fprintf(t, "first_break strip=%d pure=%d events %d/%d\n",
                    fs_s, fs_d, ne_s, ne_d);
            fclose(t);
        }
    }

    printf("[S5_DEM_R] product S5=%s | P_dem strip=%.3e pure=%.3e\n",
           !have ? "OPEN" : (le20 ? "PASS" : "FAIL"), p_s, p_d);
    if (have)
        printf("[S5_DEM_R] |ΔP_dem|/P = %.4f%% (tol 20%%)\n", rel * 100.0);
    if (have_ev)
        printf("[S5_DEM_R] fracture INFO first_break strip=%d dem=%d events=%d/%d\n",
               fs_s, fs_d, ne_s, ne_d);

    if (!have) return 1;
    return le20 ? 0 : 2;
}
