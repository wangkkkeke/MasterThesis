# -*- coding: utf-8 -*-
from pathlib import Path

p = Path(r"d:\WK\毕业\Algorithm\Prototype\driver\driver_br2_projection_phase_ad.c")
t = p.read_text(encoding="utf-8")

# --- flags ---
if "static int g_ar4" not in t:
    t = t.replace(
        "static int g_as1 = 0; /* AS1: band_half→1.5*sp geom repair; step0 L0/L1 only */",
        "static int g_as1 = 0; /* AS1: band_half→1.5*sp geom repair; step0 L0/L1 only */\n"
        "static int g_ar4 = 0; /* AR4: AS1 band force-transfer vs AR1; load; no M2 */",
        1,
    )

t = t.replace(
    "Usage: %s AD0|AD1|AD2|AJ1|AK1|AL1|AG1|AG2|AT1|AT2|AR1|AR2|AR3|AR3B|AS0|AS1\\n",
    "Usage: %s AD0|AD1|AD2|AJ1|AK1|AL1|AG1|AG2|AT1|AT2|AR1|AR2|AR3|AR3B|AS0|AS1|AR4\\n",
    1,
)

if "g_ar4 = 0;" not in t.split("g_as1 = 0;")[1][:200]:
    t = t.replace(
        "    g_as0 = 0;\n    g_as1 = 0;\n",
        "    g_as0 = 0;\n    g_as1 = 0;\n    g_ar4 = 0;\n",
        1,
    )

old_as1_else = '''    } else if (!strcmp(argv[1], "AS1")) {
        /* band_half=1.5*sp from AS0; AR1 keep; step0 L0/L1; no lambda widen */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_as1 = 1;
        g_band_half = BAND_HALF_AS1;
        /* iface kept at AG1 unless attach breaks; secondary only if needed */
        g_iface_half = IFACE_HALF;
    } else {
        fprintf(stderr,
                "Unknown '%s' (want ...|AR3B|AS0|AS1)\\n",
                argv[1]);
        return -1;
    }'''

new_as1_else = '''    } else if (!strcmp(argv[1], "AS1")) {
        /* band_half=1.5*sp from AS0; AR1 keep; step0 L0/L1; no lambda widen */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_as1 = 1;
        g_band_half = BAND_HALF_AS1;
        /* iface kept at AG1 unless attach breaks; secondary only if needed */
        g_iface_half = IFACE_HALF;
    } else if (!strcmp(argv[1], "AR4")) {
        /* AS1 band + AR1 keep; force-transfer L1/L2/L3 vs AR1; not M2 */
        proto_pc_joint_boundary_mode = 0;
        g_load_form = 0;
        g_ar1 = 1;
        g_ar4 = 1;
        g_band_half = BAND_HALF_AS1;
        g_iface_half = IFACE_HALF;
    } else {
        fprintf(stderr,
                "Unknown '%s' (want ...|AS0|AS1|AR4)\\n",
                argv[1]);
        return -1;
    }'''

if "AR4" not in t[t.find("AS1"):t.find("strncpy(g_case_label")]:
    if old_as1_else not in t:
        raise SystemExit("AS1 else block not found for AR4 insert")
    t = t.replace(old_as1_else, new_as1_else, 1)

# outdir: AR4 before generic g_ar1
if 'PhaseAR_AR4' not in t:
    t = t.replace(
        "    else if (g_ar3b)\n"
        '        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAR_AR3B");\n',
        "    else if (g_ar4)\n"
        '        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAR_AR4");\n'
        "    else if (g_ar3b)\n"
        '        snprintf(g_out_dir, sizeof(g_out_dir), "Result/BR2_Projection_PhaseAR_AR3B");\n',
        1,
    )

# use_ag_geom
t = t.replace(
    "                  g_as0 || g_as1);",
    "                  g_as0 || g_as1 || g_ar4);",
    1,
)

AR4_FUNCS = r'''
/* ---- AR4: AS1-band force transfer vs AR1 baseline (load; no M2) ---- */
static void dump_ar4_topo_step0(void)
{
    FILE *fp;
    int b, w1_h = 0, w1_v = 0, w1_o = 0, c01_h = 0;

    if (!g_ar4 || !g_sx0 || !g_hop)
        return;
    for (b = 0; b < bond_num; ++b) {
        int a, c, ha, hc, cls;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
        ha = g_hop[a];
        hc = g_hop[c];
        if (ha == 1 && hc == 1) {
            cls = bond_ang_class(a, c, NULL);
            if (cls == 0) w1_h++;
            else if (cls == 1) w1_v++;
            else w1_o++;
        }
        if ((ha == 0 && hc == 1) || (ha == 1 && hc == 0)) {
            cls = at_edge_class_xy(g_sx0[a], g_sy0[a], g_sx0[c], g_sy0[c], NULL);
            if (cls == 0) c01_h++;
        }
    }
    fp = fopen(out_subpath("/report/ar4_topo.csv"), "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "baseline_ref,AR1\n");
        fprintf(fp, "band_half,%.8e\n", g_band_half);
        fprintf(fp, "band_half_over_sp,%.6f\n", g_band_half / g_pack_sp);
        fprintf(fp, "ar1_band_half,%.8e\n", BAND_HALF);
        fprintf(fp, "n_c01_horiz,%d\n", c01_h);
        fprintf(fp, "within1_horiz,%d\n", w1_h);
        fprintf(fp, "within1_vert,%d\n", w1_v);
        fprintf(fp, "within1_oblique,%d\n", w1_o);
        fprintf(fp, "max_hop,%d\n", g_max_hop);
        fprintf(fp, "n_hop1,%d\n", g_n_hop1);
        fprintf(fp, "note,AS1_band_AR1_keep_no_lambda_widen\n");
        fclose(fp);
    }
    printf("[PhaseAR4] step0 C01_H=%d within1 H/V/O=%d/%d/%d max_hop=%d "
           "band/sp=%.2f\n",
           c01_h, w1_h, w1_v, w1_o, g_max_hop, g_band_half / g_pack_sp);
}

static void dump_ar4_fb_verdict(int step, double load, int fb_bond,
                               double fb_r_over_rd)
{
    FILE *fw, *fc, *fv, *fs;
    int b, i;
    int w1_h = 0, w1_h_ten = 0, w1_h_comp = 0, w1_h_live = 0;
    double sum_w1_fn = 0, sum_w1_dun = 0;
    int n_w1m = 0;
    double ux1 = 0, ux2 = 0, uxc = 0, n1 = 0, n2 = 0, nc = 0;
    double cos_lim = cos(HORIZ_ANG_DEG * PI_CONST / 180.0);
    int n_ch = 0, n_ch_ten = 0;
    double max_fn_ch = 0, sum_fn_ch = 0;
    /* AR1 first_break fingerprints (Result/.../AR1) */
    const double ar1_ux1 = 1.47304450e-08;
    const double ar1_ux2 = 3.10468711e-10;
    const double ar1_uxc = 1.35342162e-15;
    const double ar1_cmax_fn = 9.02923569e-08;
    const int ar1_w1_h = 0;
    int l1 = 0, l2 = 0, l3 = 0;
    int s_ux1 = 0, s_uxc = 0, s_cfn = 0;
    const char *mech;

    if (!g_ar4 || !g_sx0 || !g_hop)
        return;

    fw = fopen(out_subpath("/report/ar4_w1_mech.csv"), "w");
    if (fw)
        fprintf(fw,
                "step,load,bond,du_n,eng,fn,mode,dx0_over_sp\n");

    for (b = 0; b < bond_num; ++b) {
        int a, c, ha, hc, cls;
        double xa0, ya0, xb0, yb0, L0, L, nx, ny, nn, du_n, eng, fn;
        double uxa, uya, uxb, uyb;
        const char *mode;
        if (bond_active[b] != BOND_ACTIVE && bond_break_step[b] != step)
            continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) continue;
        ha = g_hop[a];
        hc = g_hop[c];
        if (!(ha == 1 && hc == 1)) continue;
        xa0 = g_sx0[a];
        ya0 = g_sy0[a];
        xb0 = g_sx0[c];
        yb0 = g_sy0[c];
        cls = at_edge_class_xy(xa0, ya0, xb0, yb0, NULL);
        if (cls != 0) continue;
        w1_h++;
        L0 = bond_L0[b];
        if (L0 < 1e-18) continue;
        nx = (xb0 - xa0) / L0;
        ny = (yb0 - ya0) / L0;
        nn = sqrt(nx * nx + ny * ny);
        if (nn > 1e-12) { nx /= nn; ny /= nn; }
        uxa = sphere_x[a] - xa0;
        uya = sphere_y[a] - ya0;
        uxb = sphere_x[c] - xb0;
        uyb = sphere_y[c] - yb0;
        du_n = (uxb - uxa) * nx + (uyb - uya) * ny;
        {
            double dx = sphere_x[c] - sphere_x[a];
            double dy = sphere_y[c] - sphere_y[a];
            L = sqrt(dx * dx + dy * dy);
        }
        eng = L - L0;
        fn = bond_fn[b];
        mode = (fn > 1e-12) ? "tension" : ((fn < -1e-12) ? "compression" : "zero");
        if (fn > 1e-12) w1_h_ten++;
        else if (fn < -1e-12) w1_h_comp++;
        if (fabs(fn) > 1e-12) w1_h_live++;
        sum_w1_fn += fn;
        sum_w1_dun += du_n;
        n_w1m++;
        if (fw)
            fprintf(fw, "%d,%.8e,%d,%.8e,%.8e,%.8e,%s,%.6f\n",
                    step, load, b, du_n, eng, fn, mode,
                    fabs(xb0 - xa0) / g_pack_sp);
    }
    if (fw) fclose(fw);

    for (i = 0; i < sphere_num; ++i) {
        double sx, r0;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        if (g_hop[i] == 1) {
            sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
            if (fabs(g_sx0[i]) < 1e-15) sx = 1.0;
            ux1 += (sphere_x[i] - g_sx0[i]) * sx;
            n1 += 1.0;
        } else if (g_hop[i] == 2) {
            sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
            if (fabs(g_sx0[i]) < 1e-15) sx = 1.0;
            ux2 += (sphere_x[i] - g_sx0[i]) * sx;
            n2 += 1.0;
        }
        r0 = sqrt(g_sx0[i] * g_sx0[i] + g_sy0[i] * g_sy0[i]);
        if (r0 < 0.015 && fabs(g_sx0[i]) < 0.0075) {
            sx = (g_sx0[i] >= 0.0) ? 1.0 : -1.0;
            if (fabs(g_sx0[i]) < 1e-15) sx = 1.0;
            uxc += (sphere_x[i] - g_sx0[i]) * sx;
            nc += 1.0;
        }
    }
    if (n1 > 0) ux1 /= n1;
    if (n2 > 0) ux2 /= n2;
    if (nc > 0) uxc /= nc;

    for (b = 0; b < bond_num; ++b) {
        int a, c;
        double dx0, dy0, L0g, absn, fn, r0a, r0c;
        if (bond_active[b] != BOND_ACTIVE && bond_break_step[b] != step)
            continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0) continue;
        dx0 = g_sx0[c] - g_sx0[a];
        dy0 = g_sy0[c] - g_sy0[a];
        L0g = sqrt(dx0 * dx0 + dy0 * dy0);
        if (L0g < 1e-30) continue;
        absn = fabs(dx0 / L0g);
        if (absn < cos_lim) continue;
        r0a = sqrt(g_sx0[a] * g_sx0[a] + g_sy0[a] * g_sy0[a]);
        r0c = sqrt(g_sx0[c] * g_sx0[c] + g_sy0[c] * g_sy0[c]);
        if (r0a >= CENTER_R_FRAC * RD_META && r0c >= CENTER_R_FRAC * RD_META)
            continue;
        fn = bond_fn[b];
        n_ch++;
        if (fn > 1e-12) n_ch_ten++;
        if (fn > max_fn_ch) max_fn_ch = fn;
        sum_fn_ch += fn;
    }

    /* L1: natural horiz within_1 exist and carry force */
    l1 = (w1_h > ar1_w1_h && w1_h_live > 0) ? 1 : 0;
    /* L2: net tension on w1H OR hop1 ux clearly above AR1 */
    l2 = 0;
    if (l1) {
        if (w1_h_ten > w1_h_comp) l2 = 1;
        if (n_w1m > 0 && sum_w1_fn / n_w1m > 0.0) l2 = 1;
        if (ux1 > ar1_ux1 * 2.0 && ux1 > 0.0) l2 = 1;
    }
    s_ux1 = (ux1 > ar1_ux1 * 2.0 && ux1 > 0.0) ? 1 : 0;
    s_uxc = (uxc > ar1_uxc * 2.0 && uxc > 1e-14) ? 1 : 0;
    if (g_max_hop >= 2 && ux2 > ar1_ux2 * 2.0 && ux2 > 1e-12)
        s_uxc = 1; /* hop2 response also counts for internal chain */
    s_cfn = (n_ch_ten > 0 && max_fn_ch > ar1_cmax_fn * 10.0 &&
             max_fn_ch > 1.0e-3)
                ? 1
                : 0;
    if (n_ch_ten > 0 && max_fn_ch > 1.0) s_cfn = 1;
    l3 = ((s_ux1 + s_uxc + s_cfn) >= 2) ? 1 : 0;

    if (!l1)
        mech = "AR4_NO_W1H_FORCE";
    else if (l1 && l2 && l3)
        mech = "AR4_TRANSFER_ESTABLISHED";
    else if (l1 && l2 && !l3)
        mech = "AR4_W1H_OK_NO_CENTER_CHAIN";
    else if (l1 && !l2)
        mech = "AR4_W1H_PRESENT_BUT_COMPRESSED";
    else
        mech = "AR4_INCONCLUSIVE";

    fs = fopen(out_subpath("/report/ar4_w1_summary.csv"), "w");
    if (fs) {
        fprintf(fs, "metric,value\n");
        fprintf(fs, "step,%d\n", step);
        fprintf(fs, "within1_horiz,%d\n", w1_h);
        fprintf(fs, "within1_horiz_live,%d\n", w1_h_live);
        fprintf(fs, "within1_horiz_ten,%d\n", w1_h_ten);
        fprintf(fs, "within1_horiz_comp,%d\n", w1_h_comp);
        fprintf(fs, "mean_w1_horiz_fn,%.8e\n",
                n_w1m ? sum_w1_fn / n_w1m : 0.0);
        fprintf(fs, "mean_w1_horiz_du_n,%.8e\n",
                n_w1m ? sum_w1_dun / n_w1m : 0.0);
        fprintf(fs, "ar1_within1_horiz,%d\n", ar1_w1_h);
        fprintf(fs, "L1_pass,%d\n", l1);
        fprintf(fs, "L2_pass,%d\n", l2);
        fclose(fs);
    }

    fc = fopen(out_subpath("/report/ar4_chain.csv"), "w");
    if (fc) {
        fprintf(fc, "metric,value\n");
        fprintf(fc, "step,%d\n", step);
        fprintf(fc, "max_hop,%d\n", g_max_hop);
        fprintf(fc, "hop1_ux_out,%.8e\n", ux1);
        fprintf(fc, "hop2_ux_out,%.8e\n", ux2);
        fprintf(fc, "center_ux_out,%.8e\n", uxc);
        fprintf(fc, "ar1_hop1_ux_out,%.8e\n", ar1_ux1);
        fprintf(fc, "ar1_hop2_ux_out,%.8e\n", ar1_ux2);
        fprintf(fc, "ar1_center_ux_out,%.8e\n", ar1_uxc);
        fprintf(fc, "center_horiz_n,%d\n", n_ch);
        fprintf(fc, "center_horiz_n_ten,%d\n", n_ch_ten);
        fprintf(fc, "center_horiz_max_fn,%.8e\n", max_fn_ch);
        fprintf(fc, "ar1_center_horiz_max_fn,%.8e\n", ar1_cmax_fn);
        fprintf(fc, "L3_signal_hop1_vs_ar1,%d\n", s_ux1);
        fprintf(fc, "L3_signal_hop2_or_center_ux,%d\n", s_uxc);
        fprintf(fc, "L3_signal_center_horiz_fn,%d\n", s_cfn);
        fprintf(fc, "L3_pass,%d\n", l3);
        fprintf(fc, "note,AS1_may_collapse_hop2_into_hop1\n");
        fclose(fc);
    }

    fv = fopen(out_subpath("/report/ar4_verdict.csv"), "w");
    if (fv) {
        fprintf(fv, "metric,value\n");
        fprintf(fv, "step,%d\n", step);
        fprintf(fv, "load,%.8e\n", load);
        fprintf(fv, "band_half,%.8e\n", g_band_half);
        fprintf(fv, "single_variable,BAND_HALF_AR1_to_AS1\n");
        fprintf(fv, "within1_horiz,%d\n", w1_h);
        fprintf(fv, "within1_horiz_ten,%d\n", w1_h_ten);
        fprintf(fv, "within1_horiz_comp,%d\n", w1_h_comp);
        fprintf(fv, "hop1_ux_out,%.8e\n", ux1);
        fprintf(fv, "hop2_ux_out,%.8e\n", ux2);
        fprintf(fv, "center_ux_out,%.8e\n", uxc);
        fprintf(fv, "L1_pass,%d\n", l1);
        fprintf(fv, "L2_pass,%d\n", l2);
        fprintf(fv, "L3_pass,%d\n", l3);
        fprintf(fv, "mechanism_verdict,%s\n", mech);
        fprintf(fv, "M2_judged,NO\n");
        fprintf(fv, "lambda_widened,NO\n");
        fprintf(fv, "first_break_observe_only,YES\n");
        fprintf(fv, "first_break_bond,%d\n", fb_bond);
        fprintf(fv, "first_break_r_over_Rd,%.6f\n", fb_r_over_rd);
        fclose(fv);
    }

    printf("[PhaseAR4] L1 w1H n=%d live=%d ten/comp=%d/%d mean_fn=%.3e L1=%s\n",
           w1_h, w1_h_live, w1_h_ten, w1_h_comp,
           n_w1m ? sum_w1_fn / n_w1m : 0.0, l1 ? "PASS" : "FAIL");
    printf("[PhaseAR4] L2 ux1=%.3e (AR1 %.3e) L2=%s\n",
           ux1, ar1_ux1, l2 ? "PASS" : "FAIL");
    printf("[PhaseAR4] L3 ux1/2/c=%.3e/%.3e/%.3e sig %d/%d/%d L3=%s | %s\n",
           ux1, ux2, uxc, s_ux1, s_uxc, s_cfn, l3 ? "PASS" : "FAIL", mech);
}

'''

marker = "/* Phase AB hard gates + kinematics chain at first_break. */"
if "dump_ar4_fb_verdict" not in t:
    if marker not in t:
        raise SystemExit("AB marker missing")
    t = t.replace(marker, AR4_FUNCS + marker, 1)

# step0 dump call
if "dump_ar4_topo_step0" not in t.split("if (g_as0 || g_as1)")[0][-500:]:
    t = t.replace(
        "    if (g_as0 || g_as1)\n        dump_as0_lattice();\n",
        "    if (g_as0 || g_as1)\n        dump_as0_lattice();\n"
        "    if (g_ar4)\n        dump_ar4_topo_step0();\n",
        1,
    )

# FB dump
if "dump_ar4_fb_verdict" not in t[t.find("if (g_ar3b)"):]:
    t = t.replace(
        "                if (g_ar3b)\n"
        "                    dump_ar3b_fb_verdict(step, load, first_id,\n"
        "                                        (RD_META > 0.0) ? (fb_r / RD_META) : 0.0);\n",
        "                if (g_ar3b)\n"
        "                    dump_ar3b_fb_verdict(step, load, first_id,\n"
        "                                        (RD_META > 0.0) ? (fb_r / RD_META) : 0.0);\n"
        "                if (g_ar4)\n"
        "                    dump_ar4_fb_verdict(step, load, first_id,\n"
        "                                       (RD_META > 0.0) ? (fb_r / RD_META) : 0.0);\n",
        1,
    )

# metrics
if "ar4_enable" not in t:
    t = t.replace(
        '        fprintf(metrics, "as1_enable,%d\\n", g_as1);\n',
        '        fprintf(metrics, "as1_enable,%d\\n", g_as1);\n'
        '        fprintf(metrics, "ar4_enable,%d\\n", g_ar4);\n',
        1,
    )

# plate-dem gate logging includes ar4 via g_ar1 already

p.write_text(t, encoding="utf-8")
print("AR4 wired")
# verify
t2 = p.read_text(encoding="utf-8")
for s in ["g_ar4 = 1", "PhaseAR_AR4", "dump_ar4_fb_verdict", "dump_ar4_topo_step0"]:
    print(s, s in t2)
