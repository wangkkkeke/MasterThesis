/*
 * Ch5 fracture observation packaging (post-process only).
 * Freezes narrative + checklist for thesis Ch5 on Brazilian symbiotic case.
 * Does not re-run physics; reads BR2_Strip_F / BR2_DEM products.
 *
 * Contact morphology remains pre-partition Brazilian (see VERIF / discussion);
 * this package consolidates crack observables + VTK human gate checklist.
 *
 * Output: Result/Ch5_Fracture_Obs/
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define OUT_DIR "Result/Ch5_Fracture_Obs"
#define STRIP_DIR "Result/BR2_Strip_F"
#define DEM_DIR "Result/BR2_DEM"

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\Ch5_Fracture_Obs mkdir Result\\Ch5_Fracture_Obs");
    system("if not exist Result\\Ch5_Fracture_Obs\\report mkdir Result\\Ch5_Fracture_Obs\\report");
#else
    system("mkdir -p " OUT_DIR "/report");
#endif
}

static int file_ok(const char *path)
{
    FILE *fp = fopen(path, "rb");
    if (!fp) return 0;
    fclose(fp);
    return 1;
}

static int count_lines_after_header(const char *path)
{
    FILE *fp;
    char line[512];
    int n = 0;
    fp = fopen(path, "r");
    if (!fp) return -1;
    if (!fgets(line, sizeof(line), fp)) { fclose(fp); return -1; }
    while (fgets(line, sizeof(line), fp)) n++;
    fclose(fp);
    return n;
}

/* First data row: step,time,bond_id[,type] */
static int first_break(const char *path, int *step, double *t, int *bond)
{
    FILE *fp;
    char line[512];
    *step = -1; *t = 0.0; *bond = -1;
    fp = fopen(path, "r");
    if (!fp) return 0;
    if (!fgets(line, sizeof(line), fp)) { fclose(fp); return 0; }
    if (!fgets(line, sizeof(line), fp)) { fclose(fp); return 0; }
    if (sscanf(line, "%d,%lf,%d", step, t, bond) >= 3) {
        fclose(fp);
        return 1;
    }
    fclose(fp);
    return 0;
}

/* Last non-empty broken_ratio row */
static int last_broken_ratio(const char *path, int *broken, int *total,
                             double *ratio)
{
    FILE *fp;
    char line[512], last[512];
    int step, pp, pf, ff;
    double time, br;
    int n = 0;
    *broken = 0; *total = 0; *ratio = 0.0;
    last[0] = 0;
    fp = fopen(path, "r");
    if (!fp) return 0;
    if (!fgets(line, sizeof(line), fp)) { fclose(fp); return 0; }
    while (fgets(line, sizeof(line), fp)) {
        strcpy(last, line);
        n++;
    }
    fclose(fp);
    if (n < 1 || last[0] == 0) return 0;
    if (sscanf(last, "%d,%lf,%d,%d,%lf,%d,%d,%d",
               &step, &time, broken, total, &br, &pp, &pf, &ff) >= 5) {
        *ratio = br;
        return 1;
    }
    return 0;
}

/* Scan two integers after "broken=" (ASCII → / - > or UTF-8 arrow). */
static int scan_broken_pair(const char *p, int *b0, int *b1)
{
    const char *q;
    int n0, n1, len;
    if (!p || !b0 || !b1) return 0;
    p = strstr(p, "broken=");
    if (!p) return 0;
    p += 7;
    if (sscanf(p, "%d%n", b0, &n0) != 1) return 0;
    q = p + n0;
    while (*q && (*q < '0' || *q > '9')) q++;
    if (sscanf(q, "%d%n", b1, &n1) != 1) return 0;
    (void)len;
    return 1;
}

static int parse_report_strip(const char *path, int *broken0, int *broken1,
                              int *first_id, int *first_step, double *peak,
                              double *peak_dem, double *peak_fem)
{
    FILE *fp;
    char line[512];
    *broken0 = *broken1 = *first_id = *first_step = -1;
    *peak = *peak_dem = *peak_fem = 0.0;
    fp = fopen(path, "r");
    if (!fp) return 0;
    while (fgets(line, sizeof(line), fp)) {
        int x0, x1, fid, fstep;
        double p, pd, pf;
        char *pfst, *ppk;
        if (scan_broken_pair(line, &x0, &x1)) {
            *broken0 = x0;
            *broken1 = x1;
        }
        pfst = strstr(line, "first=");
        ppk = strstr(line, "peak=");
        if (pfst && sscanf(pfst, "first=%d@%d", &fid, &fstep) == 2) {
            *first_id = fid;
            *first_step = fstep;
        }
        if (ppk && sscanf(ppk, "peak=%lf", &p) == 1 &&
            strstr(line, "first=") != NULL) {
            *peak = p;
        }
        if (sscanf(line, "peak_dem=%lf peak_fem=%lf", &pd, &pf) == 2) {
            *peak_dem = pd;
            *peak_fem = pf;
        }
    }
    fclose(fp);
    return (*broken1 >= 0 && *peak > 0.0) ? 1 : 0;
}

static int parse_report_dem(const char *path, int *n, int *broken0, int *broken1,
                            double *peak_dem, int *first_step_ev)
{
    FILE *fp;
    char line[512];
    *n = *broken0 = *broken1 = -1;
    *peak_dem = 0.0;
    *first_step_ev = -1;
    fp = fopen(path, "r");
    if (!fp) return 0;
    while (fgets(line, sizeof(line), fp)) {
        int nn, b0, b1;
        double pd;
        if (sscanf(line, "n=%d broken=%d", &nn, &b0) >= 2) {
            char *q = strstr(line, "broken=");
            *n = nn;
            if (q) {
                int x0, x1;
                /* broken=0→36 or broken=0->36 */
                if (sscanf(q, "broken=%d", &x0) == 1) {
                    char *r = q + 7;
                    while (*r && (*r < '0' || *r > '9')) r++;
                    if (sscanf(r, "%d", &x1) == 1) {
                        *broken0 = x0; *broken1 = x1;
                    }
                }
            }
        }
        if (strstr(line, "peak_dem=") && strstr(line, "strip_P_dem=")) {
            sscanf(strstr(line, "peak_dem="), "peak_dem=%lf", peak_dem);
        }
    }
    fclose(fp);
    (void)broken1;
    return (*n > 0) ? 1 : 0;
}

static int crack_vtks(const char *dir)
{
    char path[320];
    int k, n = 0;
    const int steps[] = {0, 20000, 25000, 40000, 50000, 60000, 75000, 80000, 100000};
    for (k = 0; k < (int)(sizeof(steps) / sizeof(steps[0])); ++k) {
        snprintf(path, sizeof(path), "%s/vtk/Crack_step_%06d.vtk", dir, steps[k]);
        if (file_ok(path)) n++;
    }
    return n;
}

int main(void)
{
    int ok_strip = 0, ok_dem = 0, ok_pack = 0;
    int s_b0 = 0, s_b1 = 0, s_fid = -1, s_fstep = -1;
    int d_n = 0, d_b0 = 0, d_b1 = 0, d_fstep = -1;
    double s_peak = 0, s_pd = 0, s_pf = 0, d_pd = 0;
    double s_t = 0, d_t = 0, s_br = 0;
    int s_bond = -1, d_bond = -1, s_brok = 0, s_tot = 0;
    int ne_s = 0, ne_d = 0, ncrack_s = 0, ncrack_d = 0;
    int have_ev_s, have_ev_d, have_br, have_vtk_s, have_vtk_d;
    FILE *rep, *gates, *csv, *chk;

    printf("[Ch5] Fracture observation package (strip_f + dem products)\n");
    ensure_dirs();

    have_ev_s = first_break(STRIP_DIR "/events/bond_break.csv",
                            &s_fstep, &s_t, &s_bond);
    have_ev_d = first_break(DEM_DIR "/events/bond_break.csv",
                            &d_fstep, &d_t, &d_bond);
    ne_s = count_lines_after_header(STRIP_DIR "/events/bond_break.csv");
    ne_d = count_lines_after_header(DEM_DIR "/events/bond_break.csv");
    have_br = last_broken_ratio(STRIP_DIR "/curve/broken_ratio.csv",
                                &s_brok, &s_tot, &s_br);
    parse_report_strip(STRIP_DIR "/report/report.txt",
                       &s_b0, &s_b1, &s_fid, &s_fstep, &s_peak, &s_pd, &s_pf);
    parse_report_dem(DEM_DIR "/report/report.txt",
                     &d_n, &d_b0, &d_b1, &d_pd, &d_fstep);
    /* events are authoritative for first-break (report may use UTF symbols) */
    if (have_ev_s) first_break(STRIP_DIR "/events/bond_break.csv",
                               &s_fstep, &s_t, &s_bond);
    if (have_ev_d) first_break(DEM_DIR "/events/bond_break.csv",
                               &d_fstep, &d_t, &d_bond);
    if (s_b1 < 0 && s_brok > 0) s_b1 = s_brok;
    if (s_b0 < 0) s_b0 = 0;

    ncrack_s = crack_vtks(STRIP_DIR);
    ncrack_d = crack_vtks(DEM_DIR);
    have_vtk_s = ncrack_s >= 3;
    have_vtk_d = ncrack_d >= 3;

    /* Numeric package = artifacts present; COMPLETE still needs human VTK. */
    ok_strip = have_ev_s && have_br && have_vtk_s && ne_s > 0;
    ok_dem = have_ev_d && have_vtk_d && ne_d > 0;
    ok_pack = ok_strip && ok_dem;

    csv = fopen(OUT_DIR "/report/ch5_obs_table.csv", "w");
    if (csv) {
        fprintf(csv, "case,first_break_step,first_break_time,n_events,"
                     "broken_end,broken_ratio,peak_total,peak_dem,n_crack_vtk\n");
        fprintf(csv, "strip_f,%d,%.8e,%d,%d,%.8e,%.8e,%.8e,%d\n",
                s_fstep, s_t, ne_s, s_b1 > 0 ? s_b1 : s_brok, s_br,
                s_peak, s_pd, ncrack_s);
        fprintf(csv, "pure_dem,%d,%.8e,%d,%d,%.8e,%.8e,%.8e,%d\n",
                d_fstep, d_t, ne_d, d_b1 > 0 ? d_b1 : ne_d, -1.0,
                d_pd, d_pd, ncrack_d);
        fclose(csv);
    }

    rep = fopen(OUT_DIR "/report/Ch5_Fracture_Observation.md", "w");
    if (rep) {
        fprintf(rep, "# Ch5 — Brazilian Fracture Observation Package\n\n");
        fprintf(rep, "**Role:** Thesis / 验收 裂纹观测量整理（非架构 ADR）。  \n");
        fprintf(rep, "**Physics freeze:** pre-partition symbiotic Brazilian frozen "
                "(plate penalty, U ramp closes polar gap; strip poles may lack DEM seat).  \n");
        fprintf(rep, "**Sources:** `%s` · `%s`\n\n", STRIP_DIR, DEM_DIR);

        fprintf(rep, "## 1. Observable summary\n\n");
        fprintf(rep, "| Quantity | Strip symbiotic F | Pure DEM |\n");
        fprintf(rep, "|----------|------------------:|---------:|\n");
        fprintf(rep, "| First break step | %d | %d |\n", s_fstep, d_fstep);
        fprintf(rep, "| First break time | %.3e | %.3e |\n", s_t, d_t);
        fprintf(rep, "| Break events | %d | %d |\n", ne_s, ne_d);
        fprintf(rep, "| Broken end / ratio | %d / %.4f | ~%d / n/a |\n",
                s_brok > 0 ? s_brok : s_b1, s_br, ne_d);
        fprintf(rep, "| Peak P_total | %.3e | %.3e |\n", s_peak, d_pd);
        fprintf(rep, "| Peak P_dem | %.3e | %.3e |\n", s_pd, d_pd);
        fprintf(rep, "| Crack VTK frames | %d | %d |\n\n", ncrack_s, ncrack_d);

        fprintf(rep, "## 2. Meaning for Ch5 narrative\n\n");
        fprintf(rep, "1. **Initiation:** first break events recorded for both cases.  \n");
        fprintf(rep, "2. **Evolution:** `broken_ratio.csv` (strip) + event timeline.  \n");
        fprintf(rep, "3. **Localization:** open `Crack_step_*.vtk` with Particle/Bond "
                "in ParaView (time series).  \n");
        fprintf(rep, "4. **S5 link:** force metric remains P_dem (see "
                "`docs/VERIF_S5_Comparison_Metric.md`); crack fields are secondary.  \n");
        fprintf(rep, "5. **Contact caveat:** polar DEM gaps may reduce plate–DEM seating; "
                "load path FEM-dominant is **expected** under current morphology.\n\n");

        fprintf(rep, "## 3. Human VTK checklist (required for COMPLETE)\n\n");
        fprintf(rep, "- [ ] Strip: Particle + Bond + Crack series\n");
        fprintf(rep, "- [ ] Strip: confirm breaks cluster near diametral band intent\n");
        fprintf(rep, "- [ ] Pure DEM: Particle + Crack series (full disk)\n");
        fprintf(rep, "- [ ] Optional: overlay FEM mesh for strip only\n");
        fprintf(rep, "- [ ] Figure caption notes pre-partition morphology\n\n");

        fprintf(rep, "## 4. File index\n\n");
        fprintf(rep, "| Artifact | Path |\n|----------|------|\n");
        fprintf(rep, "| Strip events | `%s/events/bond_break.csv` |\n", STRIP_DIR);
        fprintf(rep, "| Strip broken_ratio | `%s/curve/broken_ratio.csv` |\n", STRIP_DIR);
        fprintf(rep, "| Strip Crack VTK | `%s/vtk/Crack_step_*.vtk` |\n", STRIP_DIR);
        fprintf(rep, "| DEM events | `%s/events/bond_break.csv` |\n", DEM_DIR);
        fprintf(rep, "| DEM Crack VTK | `%s/vtk/Crack_step_*.vtk` |\n", DEM_DIR);
        fprintf(rep, "| This package | `%s/report/` |\n\n", OUT_DIR);

        fprintf(rep, "**Package auto-status:** %s  \n",
                ok_pack ? "PASS (files present)" : "INCOMPLETE — re-run strip_f / br2_dem");
        fprintf(rep, "**Thesis COMPLETE still requires checked human VTK list above.**\n");
        fclose(rep);
    }

    chk = fopen(OUT_DIR "/report/vtk_checklist.txt", "w");
    if (chk) {
        fprintf(chk,
            "Ch5 human VTK checklist\n"
            "=======================\n"
            "Strip Fracture (BR2_Strip_F):\n"
            "  [ ] Particle_step_* series\n"
            "  [ ] Bond_step_* series\n"
            "  [ ] Crack_step_* series (break growth)\n"
            "  [ ] optional FEM mesh overlay\n"
            "Pure DEM (BR2_DEM):\n"
            "  [ ] Particle_step_* series\n"
            "  [ ] Crack_step_* series\n"
            "Notes:\n"
            "  - Contact is penalty platens; polar DEM voids OK under freeze.\n"
            "  - Call case pre-partition symbiotic Brazilian, not standard lab 1:1.\n");
        fclose(chk);
    }

    gates = fopen(OUT_DIR "/report/gates.csv", "w");
    if (gates) {
        fprintf(gates, "gate,result\n");
        fprintf(gates, "strip_events,%s\n", have_ev_s ? "PASS" : "FAIL");
        fprintf(gates, "strip_broken_ratio,%s\n", have_br ? "PASS" : "FAIL");
        fprintf(gates, "strip_crack_vtk,%s\n", have_vtk_s ? "PASS" : "FAIL");
        fprintf(gates, "dem_events,%s\n", have_ev_d ? "PASS" : "FAIL");
        fprintf(gates, "dem_crack_vtk,%s\n", have_vtk_d ? "PASS" : "FAIL");
        fprintf(gates, "ch5_package,%s\n", ok_pack ? "PASS" : "FAIL");
        fprintf(gates, "case_complete,%s\n",
                ok_pack ? "ELIGIBLE_AFTER_HUMAN_VTK" : "NO");
        fprintf(gates, "contact_morphology,PRE_PARTITION_SYMBIOTIC_FROZEN\n");
        fclose(gates);
    }

    {
        FILE *t = fopen(OUT_DIR "/report/report.txt", "w");
        if (t) {
            fprintf(t, "Ch5 package=%s strip=%s dem=%s\n",
                    ok_pack ? "PASS" : "FAIL",
                    ok_strip ? "PASS" : "FAIL",
                    ok_dem ? "PASS" : "FAIL");
            fprintf(t, "strip first@%d events=%d broken_ratio=%.4f crack_vtk=%d\n",
                    s_fstep, ne_s, s_br, ncrack_s);
            fprintf(t, "dem first@%d events=%d crack_vtk=%d\n",
                    d_fstep, ne_d, ncrack_d);
            fprintf(t, "contact_freeze=PRE_PARTITION_SYMBIOTIC\n");
            fclose(t);
        }
    }

    printf("[Ch5] package=%s | strip first@%d events=%d | dem first@%d events=%d\n",
           ok_pack ? "PASS" : "FAIL", s_fstep, ne_s, d_fstep, ne_d);
    printf("[Ch5] OUT=%s (human VTK checklist required for thesis COMPLETE)\n",
           OUT_DIR);
    return ok_pack ? 0 : 1;
}
