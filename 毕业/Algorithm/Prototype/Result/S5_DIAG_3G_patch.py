# -*- coding: utf-8 -*-
"""Patch Pure DEM driver for BR2_DIAG_3G mid-phi probe."""
from pathlib import Path

p = Path(r"d:\WK\毕业\Algorithm\Prototype\driver\driver_br2_irazu_puredem.c")
t = p.read_text(encoding="utf-8")

# 1) declare pack_3g
t = t.replace(
    "int s5_export_only = 0, diag_overlap = 0, pack_equiv = 0, pack_3f = 0;",
    "int s5_export_only = 0, diag_overlap = 0, pack_equiv = 0, pack_3f = 0, pack_3g = 0;",
)

# 2) env parse after pack_3f block
old_env = """    p3env = getenv(\"BR2_DIAG_3F\");
    pack_3f = (p3env && p3env[0] == '1') ? 1 : 0;
    if (pack_3f)
        pack_equiv = 0; /* 3F supersedes 3E when both set */
    pack_probe = (pack_equiv || pack_3f) ? 1 : 0;"""

new_env = """    p3env = getenv(\"BR2_DIAG_3F\");
    pack_3f = (p3env && p3env[0] == '1') ? 1 : 0;
    p3genv = getenv(\"BR2_DIAG_3G\");
    pack_3g = (p3genv && p3genv[0] == '1') ? 1 : 0;
    if (pack_3g) {
        pack_3f = 0;
        pack_equiv = 0;
    } else if (pack_3f)
        pack_equiv = 0; /* 3F supersedes 3E when both set */
    pack_probe = (pack_equiv || pack_3f || pack_3g) ? 1 : 0;"""

if old_env not in t:
    raise SystemExit("env block not found")
t = t.replace(old_env, new_env)

# 3) add p3genv to decl
t = t.replace(
    'const char *s5env, *olenv, *peenv, *p3env;',
    'const char *s5env, *olenv, *peenv, *p3env, *p3genv;',
)

# 4) banner
old_banner = """    if (pack_3f)
        printf(\"[IRAZU_PUREDEM] BR2_DIAG_3F=1 -- align R_used+phi to Strip; \"
               \"ov=0; hist->S5_DIAG_3F; stop@13%%U; no S5 overwrite\\n\");
    else if (pack_equiv)"""

new_banner = """    if (pack_3g)
        printf(\"[IRAZU_PUREDEM] BR2_DIAG_3G=1 -- mid phi~0.47 at Strip R; \"
               \"ov=0; hist->S5_DIAG_3G; stop@13%%U; no S5 overwrite\\n\");
    else if (pack_3f)
        printf(\"[IRAZU_PUREDEM] BR2_DIAG_3F=1 -- align R_used+phi to Strip; \"
               \"ov=0; hist->S5_DIAG_3F; stop@13%%U; no S5 overwrite\\n\");
    else if (pack_equiv)"""

if old_banner not in t:
    raise SystemExit("banner not found")
t = t.replace(old_banner, new_banner)

# 5) mkdir
t = t.replace(
    'system("if not exist Result\\\\S5_DIAG_3F mkdir Result\\\\S5_DIAG_3F");',
    'system("if not exist Result\\\\S5_DIAG_3F mkdir Result\\\\S5_DIAG_3F");\n'
    '    system("if not exist Result\\\\S5_DIAG_3G mkdir Result\\\\S5_DIAG_3G");',
)
t = t.replace(
    'system("mkdir -p Result/S5_DIAG_2B Result/S5_DIAG_3E Result/S5_DIAG_3F");',
    'system("mkdir -p Result/S5_DIAG_2B Result/S5_DIAG_3E Result/S5_DIAG_3F '
    'Result/S5_DIAG_3G");',
)

# 6) packing config after pack_3f block
old_pack = """    if (pack_3f) {
        /* Place at Strip R_used with Strip phi (avoid post-shrink isolation). */
        scfg.R = strip_R_used_ref;
        scfg.phi_target = strip_phi_ref;
        scfg.R_target = 0.0;
        printf(\"[DIAG_3F] place R=%.6g phi_target=%.4f (Strip refs); \"
               \"hard_shrink_zero; keep fabric near-contact\\n\",
               scfg.R, scfg.phi_target);
    }"""

new_pack = """    if (pack_3f) {
        /* Place at Strip R_used with Strip phi (avoid post-shrink isolation). */
        scfg.R = strip_R_used_ref;
        scfg.phi_target = strip_phi_ref;
        scfg.R_target = 0.0;
        printf(\"[DIAG_3F] place R=%.6g phi_target=%.4f (Strip refs); \"
               \"hard_shrink_zero; keep fabric near-contact\\n\",
               scfg.R, scfg.phi_target);
    } else if (pack_3g) {
        /* Mid density between 3E(~0.57) and 3F(~0.28); R locked to Strip. */
        scfg.R = strip_R_used_ref;
        scfg.phi_target = 0.47;
        scfg.R_target = 0.0;
        printf(\"[DIAG_3G] place R=%.6g phi_target=%.4f (mid); \"
               \"hard_shrink_zero\\n\",
               scfg.R, scfg.phi_target);
    }"""

if old_pack not in t:
    raise SystemExit("pack block not found")
t = t.replace(old_pack, new_pack)

# 7) pack_state / mode tags — replace pack_probe report helpers
old_rep = """        const char *mode = pack_3f ? \"BR2_DIAG_3F\" : \"BR2_PACK_EQUIV\";
        const char *pstate = pack_3f ? \"Result/S5_DIAG_3F/pack_state.csv\"
                                     : \"Result/S5_DIAG_3E/pack_state.csv\";
        printf(\"[%s] n=%d R_used=%.6g phi=%.4f overlap=%d \"
               \"min_gap_rel=%.3e settled=%d seed=%u\\n\",
               pack_3f ? \"DIAG_3F\" : \"PACK_EQUIV\", srep.n_spheres, srep.R_used,"""

new_rep = """        const char *mode = pack_3g ? \"BR2_DIAG_3G\"
                                   : (pack_3f ? \"BR2_DIAG_3F\" : \"BR2_PACK_EQUIV\");
        const char *pstate = pack_3g ? \"Result/S5_DIAG_3G/pack_state.csv\"
                                     : (pack_3f ? \"Result/S5_DIAG_3F/pack_state.csv\"
                                                : \"Result/S5_DIAG_3E/pack_state.csv\");
        printf(\"[%s] n=%d R_used=%.6g phi=%.4f overlap=%d \"
               \"min_gap_rel=%.3e settled=%d seed=%u\\n\",
               pack_3g ? \"DIAG_3G\" : (pack_3f ? \"DIAG_3F\" : \"PACK_EQUIV\"),
               srep.n_spheres, srep.R_used,"""

if old_rep not in t:
    raise SystemExit("report block not found")
t = t.replace(old_rep, new_rep)

# 8) hist path
old_hist = """        if (pack_3f)
            ohist = \"Result/S5_DIAG_3F/puredem_3f_hist.csv\";
        else if (pack_equiv)
            ohist = \"Result/S5_DIAG_3E/puredem_equiv_hist.csv\";"""

new_hist = """        if (pack_3g)
            ohist = \"Result/S5_DIAG_3G/puredem_3g_hist.csv\";
        else if (pack_3f)
            ohist = \"Result/S5_DIAG_3F/puredem_3f_hist.csv\";
        else if (pack_equiv)
            ohist = \"Result/S5_DIAG_3E/puredem_equiv_hist.csv\";"""

if old_hist not in t:
    raise SystemExit("hist block not found")
t = t.replace(old_hist, new_hist)

# 9) probe metrics
old_pm = """        const char *pm = pack_3f ? \"Result/S5_DIAG_3F/probe_metrics.csv\"
                                 : \"Result/S5_DIAG_3E/probe_metrics.csv\";
        fp = fopen(pm, \"w\");
        if (fp) {
            fprintf(fp, \"metric,value\\n\");
            fprintf(fp, \"mode,%s\\n\", pack_3f ? \"BR2_DIAG_3F\" : \"BR2_PACK_EQUIV\");"""

new_pm = """        const char *pm = pack_3g ? \"Result/S5_DIAG_3G/probe_metrics.csv\"
                                 : (pack_3f ? \"Result/S5_DIAG_3F/probe_metrics.csv\"
                                            : \"Result/S5_DIAG_3E/probe_metrics.csv\");
        fp = fopen(pm, \"w\");
        if (fp) {
            fprintf(fp, \"metric,value\\n\");
            fprintf(fp, \"mode,%s\\n\",
                    pack_3g ? \"BR2_DIAG_3G\"
                            : (pack_3f ? \"BR2_DIAG_3F\" : \"BR2_PACK_EQUIV\"));"""

if old_pm not in t:
    raise SystemExit("probe metrics not found")
t = t.replace(old_pm, new_pm)

# 10) done message
old_done = """        printf(\"[IRAZU_PUREDEM] %s done (compare 5/10/13%%U hist only)\\n\",
               pack_3f ? \"DIAG_3F\" : \"PACK_EQUIV\");"""
new_done = """        printf(\"[IRAZU_PUREDEM] %s done (compare 5/10/13%%U hist only)\\n\",
               pack_3g ? \"DIAG_3G\" : (pack_3f ? \"DIAG_3F\" : \"PACK_EQUIV\"));"""
if old_done not in t:
    raise SystemExit("done msg not found")
t = t.replace(old_done, new_done)

p.write_text(t, encoding="utf-8", newline="\n")
print("patched OK")
