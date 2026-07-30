/*
 * G-MIG-1 M4f — BR2_F fracture lifecycle regression (ADR023).
 *
 * Dual run: legacy (bond_compute_force) vs emit (bond_result_emit + assembly).
 * Only variable: proto_bond_emit_via_result (via br2_fracture_simulate).
 *
 * Output: Result/G1_Bond_Result_Emit_BR2_F/
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "br2_fracture_simulate.h"
#include "proto_types.h"

#define ROOT_DIR "Result/G1_Bond_Result_Emit_BR2_F"
#define LEGACY_DIR ROOT_DIR "/legacy"
#define EMIT_DIR   ROOT_DIR "/emit"
#define TOL_BF     1.0e-12

typedef struct {
    char **lines;
    int n;
} CsvLines;

static void ensure_dirs(void)
{
    system("mkdir -p " ROOT_DIR " " LEGACY_DIR " " EMIT_DIR);
}

static void path_join(char *buf, size_t n, const char *dir, const char *rel)
{
    snprintf(buf, n, "%s/%s", dir, rel);
}

static int copy_file(const char *src, const char *dst)
{
    FILE *in, *out;
    char buf[4096];
    size_t nr;

    in = fopen(src, "rb");
    if (!in) return -1;
    out = fopen(dst, "wb");
    if (!out) { fclose(in); return -1; }
    while ((nr = fread(buf, 1, sizeof(buf), in)) > 0) {
        if (fwrite(buf, 1, nr, out) != nr) {
            fclose(in); fclose(out); return -1;
        }
    }
    fclose(in);
    fclose(out);
    return 0;
}

static void flatten_outputs(const char *run_dir)
{
    char src[512], dst[512];
    path_join(src, sizeof(src), run_dir, "curve/bond_history.csv");
    path_join(dst, sizeof(dst), run_dir, "bond_history.csv");
    copy_file(src, dst);
    path_join(src, sizeof(src), run_dir, "events/bond_break.csv");
    path_join(dst, sizeof(dst), run_dir, "bond_break.csv");
    copy_file(src, dst);
}

static void csv_lines_free(CsvLines *c)
{
    int i;
    if (!c) return;
    for (i = 0; i < c->n; ++i) free(c->lines[i]);
    free(c->lines);
    memset(c, 0, sizeof(*c));
}

static int csv_read_lines(const char *path, CsvLines *out)
{
    FILE *fp;
    char line[4096];
    int cap = 64, n = 0;
    char **lines;

    memset(out, 0, sizeof(*out));
    fp = fopen(path, "r");
    if (!fp) return -1;
    lines = (char **)malloc((size_t)cap * sizeof(char *));
    if (!lines) { fclose(fp); return -1; }
    while (fgets(line, sizeof(line), fp)) {
        if (n >= cap) {
            cap *= 2;
            lines = (char **)realloc(lines, (size_t)cap * sizeof(char *));
            if (!lines) { fclose(fp); return -1; }
        }
        lines[n] = strdup(line);
        if (!lines[n]) { fclose(fp); return -1; }
        n++;
    }
    fclose(fp);
    out->lines = lines;
    out->n = n;
    return 0;
}

static int files_byte_identical(const char *a, const char *b)
{
    FILE *fa, *fb;
    int ca, cb, same = 1;

    fa = fopen(a, "rb");
    fb = fopen(b, "rb");
    if (!fa || !fb) {
        if (fa) fclose(fa);
        if (fb) fclose(fb);
        return 0;
    }
    do {
        ca = fgetc(fa);
        cb = fgetc(fb);
        if (ca != cb) { same = 0; break; }
    } while (ca != EOF);
    fclose(fa);
    fclose(fb);
    return same;
}

static double compare_break_force(const Br2FractureStats *a,
                                  const Br2FractureStats *b,
                                  double *rms_out)
{
    int i, n = 0;
    double max_d = 0.0, sum_sq = 0.0, d;

    if (!a || !b || a->bond_num != b->bond_num) return -1.0;
    for (i = 0; i < a->bond_num; ++i) {
        if (a->break_step[i] < 0 && b->break_step[i] < 0) continue;
        if (a->break_step[i] < 0 || b->break_step[i] < 0) {
            max_d = 1.0e300;
            continue;
        }
        d = fabs(a->break_force[i] - b->break_force[i]);
        if (d > max_d) max_d = d;
        sum_sq += d * d;
        n++;
    }
    if (rms_out) *rms_out = (n > 0) ? sqrt(sum_sq / (double)n) : 0.0;
    return max_d;
}

static int broken_sets_match(const Br2FractureStats *a, const Br2FractureStats *b)
{
    int i;
    if (!a || !b || a->bond_num != b->bond_num) return 0;
    for (i = 0; i < a->bond_num; ++i) {
        int ba = (a->bond_active[i] == BOND_BROKEN);
        int bb = (b->bond_active[i] == BOND_BROKEN);
        if (ba != bb) return 0;
        if (ba && a->break_step[i] != b->break_step[i]) return 0;
    }
    return 1;
}

static int write_bond_break_compare(const char *path,
                                    const CsvLines *leg,
                                    const CsvLines *emi)
{
    FILE *fp;
    int i, max_n, n_diff = 0;

    fp = fopen(path, "w");
    if (!fp) return -1;
    fprintf(fp, "line,legacy,emit,match\n");
    max_n = leg->n > emi->n ? leg->n : emi->n;
    for (i = 0; i < max_n; ++i) {
        const char *l = (i < leg->n) ? leg->lines[i] : "";
        const char *e = (i < emi->n) ? emi->lines[i] : "";
        int match = (i < leg->n && i < emi->n && strcmp(l, e) == 0);
        if (!match) n_diff++;
        fprintf(fp, "%d,\"", i + 1);
        fputs(l, fp);
        fprintf(fp, "\",\"");
        fputs(e, fp);
        fprintf(fp, "\",%d\n", match);
    }
    fclose(fp);
    return n_diff;
}

static int write_bond_history_compare(const char *path,
                                      const CsvLines *leg,
                                      const CsvLines *emi)
{
    return write_bond_break_compare(path, leg, emi);
}

int main(void)
{
    Br2FractureStats leg = {0}, emi = {0};
    CsvLines leg_br = {0}, emi_br = {0}, leg_bh = {0}, emi_bh = {0};
    char path[512];
    int rc_leg, rc_emi;
    int pass_m4f1, pass_m4f2, pass_m4f3, pass_m4f4, pass_m4f5;
    int br_diff, bh_diff;
    double bf_max, bf_rms;
    FILE *fp;

    ensure_dirs();

    printf("[M4f] BR2_F legacy run -> %s\n", LEGACY_DIR);
    fflush(stdout);
    rc_leg = br2_fracture_simulate(LEGACY_DIR, 0, 1, &leg);
    flatten_outputs(LEGACY_DIR);

    printf("[M4f] BR2_F emit run -> %s\n", EMIT_DIR);
    fflush(stdout);
    rc_emi = br2_fracture_simulate(EMIT_DIR, 1, 1, &emi);
    flatten_outputs(EMIT_DIR);

    path_join(path, sizeof(path), LEGACY_DIR, "bond_break.csv");
    csv_read_lines(path, &leg_br);
    path_join(path, sizeof(path), EMIT_DIR, "bond_break.csv");
    csv_read_lines(path, &emi_br);
    path_join(path, sizeof(path), LEGACY_DIR, "bond_history.csv");
    csv_read_lines(path, &leg_bh);
    path_join(path, sizeof(path), EMIT_DIR, "bond_history.csv");
    csv_read_lines(path, &emi_bh);

    path_join(path, sizeof(path), ROOT_DIR, "bond_break_compare.csv");
    br_diff = write_bond_break_compare(path, &leg_br, &emi_br);
    path_join(path, sizeof(path), ROOT_DIR, "bond_history_compare.csv");
    bh_diff = write_bond_history_compare(path, &leg_bh, &emi_bh);

    char path_leg[512], path_emi[512];

    path_join(path_leg, sizeof(path_leg), LEGACY_DIR, "bond_history.csv");
    path_join(path_emi, sizeof(path_emi), EMIT_DIR, "bond_history.csv");
    pass_m4f4 = files_byte_identical(path_leg, path_emi);
    path_join(path_leg, sizeof(path_leg), LEGACY_DIR, "bond_break.csv");
    path_join(path_emi, sizeof(path_emi), EMIT_DIR, "bond_break.csv");
    pass_m4f5 = files_byte_identical(path_leg, path_emi);

    pass_m4f1 = (leg.first_break_step == emi.first_break_step
                 && leg.first_break_step >= 0);
    pass_m4f2 = broken_sets_match(&leg, &emi)
                && (leg.broken_end == emi.broken_end)
                && (leg.event_count == emi.event_count);
    bf_max = compare_break_force(&leg, &emi, &bf_rms);
    pass_m4f3 = (bf_max <= TOL_BF);

    fp = fopen(ROOT_DIR "/m4f_summary.csv", "w");
    if (fp) {
        int verdict = pass_m4f1 && pass_m4f2 && pass_m4f3 && pass_m4f4 && pass_m4f5
                      && rc_leg == 0 && rc_emi == 0;
        fprintf(fp, "metric,value\n");
        fprintf(fp, "legacy_sim_rc,%d\n", rc_leg);
        fprintf(fp, "emit_sim_rc,%d\n", rc_emi);
        fprintf(fp, "M4f1_first_break_step_legacy,%d\n", leg.first_break_step);
        fprintf(fp, "M4f1_first_break_step_emit,%d\n", emi.first_break_step);
        fprintf(fp, "M4f1_delta_step,%d\n",
                emi.first_break_step - leg.first_break_step);
        fprintf(fp, "M4f2_broken_end_legacy,%d\n", leg.broken_end);
        fprintf(fp, "M4f2_broken_end_emit,%d\n", emi.broken_end);
        fprintf(fp, "M4f2_event_count_legacy,%d\n", leg.event_count);
        fprintf(fp, "M4f2_event_count_emit,%d\n", emi.event_count);
        fprintf(fp, "M4f3_break_force_max_delta,%.16e\n", bf_max);
        fprintf(fp, "M4f3_break_force_rms_delta,%.16e\n", bf_rms);
        fprintf(fp, "M4f4_bond_history_identical,%d\n", pass_m4f4);
        fprintf(fp, "M4f5_bond_break_identical,%d\n", pass_m4f5);
        fprintf(fp, "bond_break_compare_diff_lines,%d\n", br_diff);
        fprintf(fp, "bond_history_compare_diff_lines,%d\n", bh_diff);
        fprintf(fp, "M4f1_pass,%d\n", pass_m4f1);
        fprintf(fp, "M4f2_pass,%d\n", pass_m4f2);
        fprintf(fp, "M4f3_pass,%d\n", pass_m4f3);
        fprintf(fp, "M4f4_pass,%d\n", pass_m4f4);
        fprintf(fp, "M4f5_pass,%d\n", pass_m4f5);
        fprintf(fp, "migration_gate1_m4f_pass,%d\n", verdict);
        fclose(fp);
    }

    fp = fopen(ROOT_DIR "/crack_compare.md", "w");
    if (fp) {
        fprintf(fp, "# M4f Crack VTK Compare\n\n");
        fprintf(fp, "VTK output skipped in M4f runs (`skip_vtk=1`).\n");
        fprintf(fp, "Auxiliary only — not a hard gate per ADR023 M4f-5.\n");
        fclose(fp);
    }

    printf("[M4f] first_break legacy=%d emit=%d delta=%d\n",
           leg.first_break_step, emi.first_break_step,
           emi.first_break_step - leg.first_break_step);
    printf("[M4f] broken=%d/%d events=%d/%d bf_max=%.3e\n",
           leg.broken_end, emi.broken_end, leg.event_count, emi.event_count, bf_max);
    printf("[M4f] bond_history_identical=%d bond_break_identical=%d\n",
           pass_m4f4, pass_m4f5);

    csv_lines_free(&leg_br);
    csv_lines_free(&emi_br);
    csv_lines_free(&leg_bh);
    csv_lines_free(&emi_bh);
    br2_fracture_stats_free(&leg);
    br2_fracture_stats_free(&emi);

    if (!(pass_m4f1 && pass_m4f2 && pass_m4f3 && pass_m4f4 && pass_m4f5
          && rc_leg == 0 && rc_emi == 0)) {
        printf("[M4f] FAIL -> " ROOT_DIR "\n");
        return 1;
    }
    printf("[M4f] PASS -> " ROOT_DIR "\n");
    return 0;
}
