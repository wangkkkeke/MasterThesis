# -*- coding: utf-8 -*-
from pathlib import Path

p = Path(r"d:\WK\毕业\Algorithm\Prototype\driver\driver_br2_irazu_puredem.c")
t = p.read_text(encoding="utf-8")

# Add diag_band flag
if "diag_band" not in t:
    t = t.replace(
        "int pack_to_peak = 0;\n    int pack_probe = 0;",
        "int pack_to_peak = 0, diag_band = 0;\n    int pack_probe = 0;",
    )

old = """    if (pack_probe && pack_to_peak)
        s5_export_only = 1; /* stop after P_dem peak hold */
    if (pack_probe)
        diag_overlap = 1; /* reuse hist path */"""

new = """    {
        const char *db = getenv(\"BR2_DIAG_BAND\");
        diag_band = (db && db[0] == '1') ? 1 : 0;
    }
    if (diag_band) {
        /* Band probe implies 3G packing + to-peak + hist. */
        pack_3g = 1;
        pack_3f = 0;
        pack_equiv = 0;
        pack_probe = 1;
        pack_to_peak = 1;
    }
    if (pack_probe && pack_to_peak)
        s5_export_only = 1; /* stop after P_dem peak hold */
    if (pack_probe)
        diag_overlap = 1; /* reuse hist path */"""

if old not in t:
    raise SystemExit("hook missing")
t = t.replace(old, new)

# banner
if "BR2_DIAG_BAND" not in t.split("printf")[0] and 'BR2_DIAG_BAND=1' not in t:
    pass
ins = """    if (diag_band)
        printf(\"[IRAZU_PUREDEM] BR2_DIAG_BAND=1 -- P_dem vs P_dem(|x|<0.25Rd); \"
               \"3G pack; TO_PEAK; out->S5_DIAG_4B\\n\");
"""
if "BR2_DIAG_BAND=1" not in t:
    t = t.replace(
        """    if (pack_3g)
        printf(\"[IRAZU_PUREDEM] BR2_DIAG_3G=1 -- mid phi~0.47 at Strip R; \"""",
        ins + """    if (pack_3g)
        printf(\"[IRAZU_PUREDEM] BR2_DIAG_3G=1 -- mid phi~0.47 at Strip R; \"""",
    )

# mkdir
if "S5_DIAG_4B" not in t:
    t = t.replace(
        'system("if not exist Result\\\\S5_DIAG_3G mkdir Result\\\\S5_DIAG_3G");',
        'system("if not exist Result\\\\S5_DIAG_3G mkdir Result\\\\S5_DIAG_3G");\n'
        '    system("if not exist Result\\\\S5_DIAG_4B mkdir Result\\\\S5_DIAG_4B");',
    )
    t = t.replace(
        'Result/S5_DIAG_3E Result/S5_DIAG_3F Result/S5_DIAG_3G");',
        'Result/S5_DIAG_3E Result/S5_DIAG_3F Result/S5_DIAG_3G Result/S5_DIAG_4B");',
    )

# hist path for band
old_h = """        if (pack_3g)
            ohist = \"Result/S5_DIAG_3G/puredem_3g_hist.csv\";"""
new_h = """        if (diag_band)
            ohist = \"Result/S5_DIAG_4B/puredem_band_hist.csv\";
        else if (pack_3g)
            ohist = \"Result/S5_DIAG_3G/puredem_3g_hist.csv\";"""
if old_h not in t:
    raise SystemExit("hist missing")
t = t.replace(old_h, new_h)

# hist header - add P_dem_band columns when diag_band
old_hdr = """        if (olap)
            fprintf(olap,
                    \"step,time,disp,P_dem,contact_count,sum_overlap,mean_overlap,\"
                    \"max_overlap,mean_contact_force,max_contact_force,\"
                    \"P_over_N,P_over_sum_delta,n_broken\\n\");"""
new_hdr = """        if (olap) {
            if (diag_band)
                fprintf(olap,
                        \"step,time,disp,P_dem,P_dem_band,contact_count,contact_count_band,\"
                        \"sum_overlap,mean_overlap,n_broken\\n\");
            else
                fprintf(olap,
                        \"step,time,disp,P_dem,contact_count,sum_overlap,mean_overlap,\"
                        \"max_overlap,mean_contact_force,max_contact_force,\"
                        \"P_over_N,P_over_sum_delta,n_broken\\n\");
        }"""
if old_hdr not in t:
    raise SystemExit("hdr missing")
t = t.replace(old_hdr, new_hdr)

# write hist rows - find olap fprintf block and branch
old_row = """            if (olap) {
                PlateDemContactStats st;
                double mean_ov = 0.0, mean_fn = 0.0, p_n = 0.0, p_sum = 0.0;
                plate_contact_dem_stats_pair(&top, &bottom, &st);
                if (st.contact_count > 0) {
                    mean_ov = st.sum_overlap / (double)st.contact_count;
                    mean_fn = st.sum_force / (double)st.contact_count;
                    p_n = P_dem / (double)st.contact_count;
                }
                if (st.sum_overlap > 0.0)
                    p_sum = P_dem / st.sum_overlap;
                fprintf(olap,
                        \"%d,%.8e,%.8e,%.8e,%d,%.8e,%.8e,%.8e,%.8e,%.8e,\"
                        \"%.8e,%.8e,%d\\n\",
                        step, proto_time, disp, P_dem, st.contact_count,
                        st.sum_overlap, mean_ov, st.max_overlap, mean_fn,
                        st.max_force, p_n, p_sum, n_brk);
            }"""

new_row = """            if (olap) {
                PlateDemContactStats st;
                double mean_ov = 0.0, mean_fn = 0.0, p_n = 0.0, p_sum = 0.0;
                double P_band = 0.0;
                int n_band = 0;
                plate_contact_dem_stats_pair(&top, &bottom, &st);
                if (st.contact_count > 0) {
                    mean_ov = st.sum_overlap / (double)st.contact_count;
                    mean_fn = st.sum_force / (double)st.contact_count;
                    p_n = P_dem / (double)st.contact_count;
                }
                if (st.sum_overlap > 0.0)
                    p_sum = P_dem / st.sum_overlap;
                if (diag_band) {
                    double bh = 0.25 * Rd;
                    P_band = plate_p_dem_band(&top, &bottom, 0.0, bh);
                    /* recount contacts in band via force>0 proxy: reuse stats filter */
                    {
                        int ii;
                        for (ii = 0; ii < sphere_num; ++ii) {
                            double x = sphere_x[ii], y = sphere_y[ii], R = sphere_radius[ii];
                            double fy0, pen;
                            if (sphere_motion_mode[ii] != MOTION_FREE) continue;
                            if (fabs(x) > bh) continue;
                            fy0 = plate_contact_face_y(&top);
                            pen = (y + R) - fy0;
                            if (pen > -top.gap_tol) n_band++;
                            fy0 = plate_contact_face_y(&bottom);
                            pen = fy0 - (y - R);
                            if (pen > -bottom.gap_tol) n_band++;
                        }
                    }
                    fprintf(olap,
                            \"%d,%.8e,%.8e,%.8e,%.8e,%d,%d,%.8e,%.8e,%d\\n\",
                            step, proto_time, disp, P_dem, P_band,
                            st.contact_count, n_band, st.sum_overlap, mean_ov,
                            n_brk);
                } else {
                    fprintf(olap,
                            \"%d,%.8e,%.8e,%.8e,%d,%.8e,%.8e,%.8e,%.8e,%.8e,\"
                            \"%.8e,%.8e,%d\\n\",
                            step, proto_time, disp, P_dem, st.contact_count,
                            st.sum_overlap, mean_ov, st.max_overlap, mean_fn,
                            st.max_force, p_n, p_sum, n_brk);
                }
            }"""

if old_row not in t:
    raise SystemExit("row missing")
t = t.replace(old_row, new_row)

# track P_dem_band peak and write compare at end
# Add variables near P_dem_peak
if "P_dem_band_peak" not in t:
    t = t.replace(
        "double P_dem = 0.0, P_dem_peak = 0.0;",
        "double P_dem = 0.0, P_dem_peak = 0.0;\n"
        "    double P_dem_band = 0.0, P_dem_band_peak = 0.0;\n"
        "    int peak_step_band = -1;",
    )

# update peak tracking after P_dem peak block
old_pk = """        if (P_dem > P_dem_peak) {
            P_dem_peak = P_dem;
            peak_step_dem = step;
        }"""
new_pk = """        if (P_dem > P_dem_peak) {
            P_dem_peak = P_dem;
            peak_step_dem = step;
        }
        if (diag_band) {
            P_dem_band = plate_p_dem_band(&top, &bottom, 0.0, 0.25 * Rd);
            if (P_dem_band > P_dem_band_peak) {
                P_dem_band_peak = P_dem_band;
                peak_step_band = step;
            }
        }"""
if old_pk not in t:
    raise SystemExit("peak missing")
t = t.replace(old_pk, new_pk)

# write band compare next to 3G s5_compare
old_cmp = """            printf(\"[DIAG_3G] S5 probe |P_pure-P_strip|/P_strip=%.4f%% -> %s\\n\",
                   (have_ref ? rel_err : -1.0) * 100.0,
                   !have_ref ? \"OPEN\" : (pass_s5 ? \"PASS\" : \"FAIL\"));
        }
    }"""

new_cmp = """            printf(\"[DIAG_3G] S5 probe |P_pure-P_strip|/P_strip=%.4f%% -> %s\\n\",
                   (have_ref ? rel_err : -1.0) * 100.0,
                   !have_ref ? \"OPEN\" : (pass_s5 ? \"PASS\" : \"FAIL\"));
        }
        if (diag_band) {
            double rel_b = -1.0;
            int pass_b = 0;
            fp = fopen(\"Result/S5_DIAG_4B/band_compare.csv\", \"w\");
            if (have_ref && peak_strip_dem > 0.0 && P_dem_band_peak > 0.0) {
                rel_b = fabs(P_dem_band_peak - peak_strip_dem) / peak_strip_dem;
                pass_b = (rel_b <= S5_TOL) ? 1 : 0;
            }
            if (fp) {
                fprintf(fp, \"metric,value\\n\");
                fprintf(fp, \"mode,BR2_DIAG_BAND\\n\");
                fprintf(fp, \"band_half_over_Rd,0.25\\n\");
                fprintf(fp, \"peak_P_dem_full,%.8e\\n\", P_dem_peak);
                fprintf(fp, \"peak_P_dem_band,%.8e\\n\", P_dem_band_peak);
                fprintf(fp, \"peak_step_band,%d\\n\", peak_step_band);
                fprintf(fp, \"peak_P_dem_strip,%.8e\\n\", peak_strip_dem);
                fprintf(fp, \"rel_err_band_vs_strip,%.8e\\n\", rel_b);
                fprintf(fp, \"band_le_20pct,%s\\n\",
                        !have_ref ? \"OPEN_NO_REF\" : (pass_b ? \"PASS\" : \"FAIL\"));
                fprintf(fp, \"note,diagnostic_not_frozen_S5_gate\\n\");
                fclose(fp);
            }
            printf(\"[DIAG_BAND] P_full_peak=%.3e P_band_peak=%.3e strip=%.3e \"
                   \"|band-strip|/strip=%.2f%% -> %s\\n\",
                   P_dem_peak, P_dem_band_peak, peak_strip_dem,
                   rel_b * 100.0,
                   !have_ref ? \"OPEN\" : (pass_b ? \"PASS\" : \"FAIL\"));
        }
    }"""

if old_cmp not in t:
    raise SystemExit("cmp missing")
t = t.replace(old_cmp, new_cmp)

p.write_text(t, encoding="utf-8", newline="\n")
print("driver patched")
