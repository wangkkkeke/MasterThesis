# -*- coding: utf-8 -*-
from pathlib import Path

p = Path(r"d:\WK\毕业\Algorithm\Prototype\driver\driver_br2_irazu_puredem.c")
t = p.read_text(encoding="utf-8")

# Add pack_to_peak flag after pack_probe assignment
old = """    pack_probe = (pack_equiv || pack_3f || pack_3g) ? 1 : 0;
    if (pack_probe)
        diag_overlap = 1; /* reuse hist + early stop path */"""

new = """    pack_probe = (pack_equiv || pack_3f || pack_3g) ? 1 : 0;
    {
        const char *ptp = getenv(\"BR2_PACK_TO_PEAK\");
        pack_to_peak = (ptp && ptp[0] == '1') ? 1 : 0;
    }
    if (pack_probe && pack_to_peak)
        s5_export_only = 1; /* stop after P_dem peak hold */
    if (pack_probe)
        diag_overlap = 1; /* reuse hist path */"""

if old not in t:
    raise SystemExit("pack_probe block missing")
t = t.replace(old, new)

# declare pack_to_peak
t = t.replace(
    "int s5_export_only = 0, diag_overlap = 0, pack_equiv = 0, pack_3f = 0, pack_3g = 0;",
    "int s5_export_only = 0, diag_overlap = 0, pack_equiv = 0, pack_3f = 0, pack_3g = 0;\n"
    "    int pack_to_peak = 0;",
)

# banner note
old_b = """    if (pack_3g)
        printf(\"[IRAZU_PUREDEM] BR2_DIAG_3G=1 -- mid phi~0.47 at Strip R; \"
               \"ov=0; hist->S5_DIAG_3G; stop@13%%U; no S5 overwrite\\n\");"""
new_b = """    if (pack_3g)
        printf(\"[IRAZU_PUREDEM] BR2_DIAG_3G=1 -- mid phi~0.47 at Strip R; \"
               \"ov=0; hist->S5_DIAG_3G; %s\\n\",
               pack_to_peak ? \"TO_PEAK S5-compare\" : \"stop@13%U\");"""
if old_b not in t:
    raise SystemExit("banner missing")
t = t.replace(old_b, new_b)

# early stop: skip 13% when pack_to_peak
old_stop = """        if (pack_probe && disp >= 0.13 * U_LOAD) {
            printf(\"[PUREDEM] PACK_PROBE stop step=%d disp=%.3e P_dem=%.3e \"
                   \"(13%%U probe)\\n\",
                   step, disp, P_dem);
            break;
        }"""
new_stop = """        if (pack_probe && !pack_to_peak && disp >= 0.13 * U_LOAD) {
            printf(\"[PUREDEM] PACK_PROBE stop step=%d disp=%.3e P_dem=%.3e \"
                   \"(13%%U probe)\\n\",
                   step, disp, P_dem);
            break;
        }"""
if old_stop not in t:
    raise SystemExit("stop block missing")
t = t.replace(old_stop, new_stop)

# When pack_probe writes metrics else branch, also write s5_compare for pack_to_peak
old_else = """    } else {
        const char *pm = pack_3g ? \"Result/S5_DIAG_3G/probe_metrics.csv\"
                                 : (pack_3f ? \"Result/S5_DIAG_3F/probe_metrics.csv\"
                                            : \"Result/S5_DIAG_3E/probe_metrics.csv\");
        fp = fopen(pm, \"w\");
        if (fp) {
            fprintf(fp, \"metric,value\\n\");
            fprintf(fp, \"mode,%s\\n\",
                    pack_3g ? \"BR2_DIAG_3G\"
                            : (pack_3f ? \"BR2_DIAG_3F\" : \"BR2_PACK_EQUIV\"));
            fprintf(fp, \"P_dem_peak_within_13pctU,%.8e\\n\", P_dem_peak);
            fprintf(fp, \"peak_step_dem,%d\\n\", peak_step_dem);
            fprintf(fp, \"last_step,%d\\n\", last_step);
            fprintf(fp, \"disp_end,%.8e\\n\", disp_end);
            fprintf(fp, \"n_spheres,%d\\n\", sphere_num);
            fprintf(fp, \"n_bond,%d\\n\", bond_num);
            fprintf(fp, \"first_break_step,%d\\n\", fb_step);
            fprintf(fp, \"n_broken_end,%d\\n\", n_brk);
            fclose(fp);
        }
    }"""

new_else = """    } else {
        const char *pm = pack_3g ? \"Result/S5_DIAG_3G/probe_metrics.csv\"
                                 : (pack_3f ? \"Result/S5_DIAG_3F/probe_metrics.csv\"
                                            : \"Result/S5_DIAG_3E/probe_metrics.csv\");
        fp = fopen(pm, \"w\");
        if (fp) {
            fprintf(fp, \"metric,value\\n\");
            fprintf(fp, \"mode,%s\\n\",
                    pack_3g ? \"BR2_DIAG_3G\"
                            : (pack_3f ? \"BR2_DIAG_3F\" : \"BR2_PACK_EQUIV\"));
            fprintf(fp, \"pack_to_peak,%d\\n\", pack_to_peak);
            fprintf(fp, \"P_dem_peak,%.8e\\n\", P_dem_peak);
            fprintf(fp, \"peak_step_dem,%d\\n\", peak_step_dem);
            fprintf(fp, \"last_step,%d\\n\", last_step);
            fprintf(fp, \"disp_end,%.8e\\n\", disp_end);
            fprintf(fp, \"n_spheres,%d\\n\", sphere_num);
            fprintf(fp, \"n_bond,%d\\n\", bond_num);
            fprintf(fp, \"first_break_step,%d\\n\", fb_step);
            fprintf(fp, \"n_broken_end,%d\\n\", n_brk);
            fclose(fp);
        }
        if (pack_to_peak && pack_3g) {
            fp = fopen(\"Result/S5_DIAG_3G/s5_compare.csv\", \"w\");
            if (fp) {
                fprintf(fp, \"metric,value\\n\");
                fprintf(fp, \"mode,BR2_DIAG_3G_TO_PEAK\\n\");
                fprintf(fp, \"note,probe_only_does_not_overwrite_frozen_S5\\n\");
                fprintf(fp, \"peak_P_dem_strip,%.8e\\n\", peak_strip_dem);
                fprintf(fp, \"peak_P_dem_pure_3G,%.8e\\n\", P_dem_peak);
                fprintf(fp, \"peak_step_dem_pure,%d\\n\", peak_step_dem);
                fprintf(fp, \"S5_relative_error,%.8e\\n\",
                        have_ref ? rel_err : -1.0);
                fprintf(fp, \"tol,%.4f\\n\", S5_TOL);
                fprintf(fp, \"S5_le_20pct,%s\\n\",
                        !have_ref ? \"OPEN_NO_REF\"
                                  : (pass_s5 ? \"PASS\" : \"FAIL\"));
                fprintf(fp, \"phi_place,0.47\\n\");
                fprintf(fp, \"R_used_place,strip_R_used_ref\\n\");
                fclose(fp);
            }
            printf(\"[DIAG_3G] S5 probe |P_pure-P_strip|/P_strip=%.4f%% -> %s\\n\",
                   (have_ref ? rel_err : -1.0) * 100.0,
                   !have_ref ? \"OPEN\" : (pass_s5 ? \"PASS\" : \"FAIL\"));
        }
    }"""

if old_else not in t:
    raise SystemExit("else metrics missing")
t = t.replace(old_else, new_else)

# soft stop: pack_to_peak should not stop on soft before peak hold
# currently: got_soft && !s5_export_only && !diag_overlap
# pack_to_peak sets s5_export_only=1, so OK

p.write_text(t, encoding="utf-8", newline="\n")
print("patched OK")
