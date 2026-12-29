# -*- coding: utf-8 -*-
"""Add BR2_DIAG_A8P: Pure 3G + Strip-equivalent A8 soft (plate kn + FF)."""
from pathlib import Path

p = Path(r"d:\WK\毕业\Algorithm\Prototype\driver\driver_br2_irazu_puredem.c")
t = p.read_text(encoding="utf-8")

# Insert A8 constants and helpers after PLATE_H_DISP / S5_TOL block
marker = "#define S5_TOL    0.20\n"
helpers = r'''#define S5_TOL    0.20

/* A8-equivalent soft for Pure (no FEM): same damage law as Strip L. */
#define DAMAGE_ALPHA  0.98
#define E_FLOOR_FRAC  0.02
#define KN_FLOOR_FRAC 0.02
#define FT_FLOOR_FRAC 0.02

static double *g_ft0_a8 = NULL;
static double *g_kn0_a8 = NULL;
static double *g_ks0_a8 = NULL;

static void broken_y_extent_pure(double *ymin, double *ymax, int *n_out)
{
    int b, n = 0;
    double ylo = 1e300, yhi = -1e300;
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        double y;
        if (bond_active[b] != BOND_BROKEN) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        y = 0.5 * (sphere_y[a] + sphere_y[c]);
        if (y < ylo) ylo = y;
        if (y > yhi) yhi = y;
        n++;
    }
    *ymin = (n > 0) ? ylo : 0.0;
    *ymax = (n > 0) ? yhi : 0.0;
    if (n_out) *n_out = n;
}

static double crack_damage_pure(int n_brk, int n_bond_tot, double y_ext_over_R)
{
    double db = 0.0, dy = y_ext_over_R;
    if (n_bond_tot > 0) db = (double)n_brk / (double)n_bond_tot;
    if (dy < 0.0) dy = 0.0;
    if (dy > 1.0) dy = 1.0;
    if (db < 0.0) db = 0.0;
    if (db > 1.0) db = 1.0;
    return (db > dy) ? db : dy;
}

static double damage_scale_pure(double d, double floor_frac)
{
    double s = 1.0 - DAMAGE_ALPHA * d;
    if (s < floor_frac) s = floor_frac;
    return s;
}

static void apply_plate_kn_damage_pure(PlateContact *top, PlateContact *bot,
                                       double kn0, double d)
{
    double kn = kn0 * damage_scale_pure(d, KN_FLOOR_FRAC);
    top->kn = kn;
    bot->kn = kn;
}

static void apply_ff_stiffness_damage_pure(double E_eff, double nu)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        double Ri, Rj, Rb, L0, A, kn, ks;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        Ri = sphere_radius[a];
        Rj = sphere_radius[c];
        Rb = (Ri < Rj) ? Ri : Rj;
        L0 = bond_L0[b];
        if (L0 <= 0.0 || Rb <= 0.0) continue;
        A = M_PI * Rb * Rb;
        kn = E_eff * A / L0;
        ks = kn / (2.0 * (1.0 + nu));
        bond_kn[b] = kn;
        bond_ks[b] = ks;
    }
}

static void apply_ff_capacity_damage_pure(double d)
{
    double s = damage_scale_pure(d, FT_FLOOR_FRAC);
    int b;
    if (!g_ft0_a8) return;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        bond_ft[b] = g_ft0_a8[b] * s;
    }
}

static int snapshot_a8_capacity(void)
{
    int b;
    free(g_ft0_a8);
    free(g_kn0_a8);
    free(g_ks0_a8);
    g_ft0_a8 = (double *)malloc(sizeof(double) * (size_t)bond_num);
    g_kn0_a8 = (double *)malloc(sizeof(double) * (size_t)bond_num);
    g_ks0_a8 = (double *)malloc(sizeof(double) * (size_t)bond_num);
    if (!g_ft0_a8 || !g_kn0_a8 || !g_ks0_a8) return -1;
    for (b = 0; b < bond_num; ++b) {
        g_ft0_a8[b] = bond_ft[b];
        g_kn0_a8[b] = bond_kn[b];
        g_ks0_a8[b] = bond_ks[b];
    }
    return 0;
}

'''

if "#define DAMAGE_ALPHA" not in t:
    if marker not in t:
        raise SystemExit("S5_TOL marker missing")
    t = t.replace(marker, helpers)

# Add diag_a8p flag
t = t.replace(
    "int pack_to_peak = 0, diag_band = 0;",
    "int pack_to_peak = 0, diag_band = 0, diag_a8p = 0;",
)

# Env parse after diag_band block
old_band = """    if (diag_band) {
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

new_band = """    if (diag_band) {
        /* Band probe implies 3G packing + to-peak + hist. */
        pack_3g = 1;
        pack_3f = 0;
        pack_equiv = 0;
        pack_probe = 1;
        pack_to_peak = 1;
    }
    {
        const char *a8 = getenv(\"BR2_DIAG_A8P\");
        diag_a8p = (a8 && a8[0] == '1') ? 1 : 0;
    }
    if (diag_a8p) {
        /* Equivalent A8 soft on Pure: 3G pack + to-peak; out S5_DIAG_A8P. */
        pack_3g = 1;
        pack_3f = 0;
        pack_equiv = 0;
        pack_probe = 1;
        pack_to_peak = 1;
        diag_band = 0;
    }
    if (pack_probe && pack_to_peak)
        s5_export_only = 1; /* stop after P_dem peak hold */
    if (pack_probe)
        diag_overlap = 1; /* reuse hist path */"""

if old_band not in t:
    raise SystemExit("band block missing")
t = t.replace(old_band, new_band)

# Banner + mkdir
if "BR2_DIAG_A8P=1" not in t:
    t = t.replace(
        """    if (diag_band)
        printf(\"[IRAZU_PUREDEM] BR2_DIAG_BAND=1 -- P_dem vs P_dem(|x|<0.25Rd); \"
               \"3G pack; TO_PEAK; out->S5_DIAG_4B\\n\");""",
        """    if (diag_a8p)
        printf(\"[IRAZU_PUREDEM] BR2_DIAG_A8P=1 -- 3G pack + A8-equiv soft \"
               \"(plate kn+FF); TO_PEAK; out->S5_DIAG_A8P; no frozen S5 overwrite\\n\");
    if (diag_band)
        printf(\"[IRAZU_PUREDEM] BR2_DIAG_BAND=1 -- P_dem vs P_dem(|x|<0.25Rd); \"
               \"3G pack; TO_PEAK; out->S5_DIAG_4B\\n\");""",
    )
if "S5_DIAG_A8P" not in t:
    t = t.replace(
        'system("if not exist Result\\\\S5_DIAG_3G mkdir Result\\\\S5_DIAG_3G");',
        'system("if not exist Result\\\\S5_DIAG_3G mkdir Result\\\\S5_DIAG_3G");\n'
        '    system("if not exist Result\\\\S5_DIAG_A8P mkdir Result\\\\S5_DIAG_A8P");',
    )

# Variables for damage in main
t = t.replace(
    "double P_dem = 0.0, P_dem_peak = 0.0;\n"
    "    double P_dem_band = 0.0, P_dem_band_peak = 0.0;\n"
    "    int peak_step_band = -1;",
    "double P_dem = 0.0, P_dem_peak = 0.0;\n"
    "    double P_dem_band = 0.0, P_dem_band_peak = 0.0;\n"
    "    int peak_step_band = -1;\n"
    "    double dmg = 0.0, E_eff = BR2_MAT_E, kn0 = 0.0, kn_eff = 0.0;\n"
    "    double y_ext_max = 0.0;\n"
    "    int n_bond_tot = 0;",
)

# After plate kn init, store kn0; after calibrate snapshot ft
# Find top.kn = BR2_MAT_E * (2.0 * R);
old_kn = """    top.kn = BR2_MAT_E * (2.0 * R);
    top.x_lo = plates.x_lo; top.x_hi = plates.x_hi;
    memset(&bottom, 0, sizeof(bottom));
    bottom.name = bodies[2].name; bottom.body_id = bodies[2].id;
    bottom.normal_sign = 1; bottom.face_y0 = plates.bot_face_y0;
    bottom.kn = BR2_MAT_E * (2.0 * R);"""
new_kn = """    kn0 = BR2_MAT_E * (2.0 * R);
    top.kn = kn0;
    top.x_lo = plates.x_lo; top.x_hi = plates.x_hi;
    memset(&bottom, 0, sizeof(bottom));
    bottom.name = bodies[2].name; bottom.body_id = bodies[2].id;
    bottom.normal_sign = 1; bottom.face_y0 = plates.bot_face_y0;
    bottom.kn = kn0;"""
if old_kn not in t:
    raise SystemExit("kn init missing")
t = t.replace(old_kn, new_kn)

old_cal = """    calibrate_L_and_ft(BR2_MAT_E, BR2_MAT_NU, BR2_MAT_FT, Rd);
    printf(\"[PUREDEM] n_sph=%d n_bond=%d polar_ft=A6_20x3x U=%.2e R_bond=%.6g\\n\",
           sphere_num, bond_num, U_LOAD, R_bond);"""
new_cal = """    calibrate_L_and_ft(BR2_MAT_E, BR2_MAT_NU, BR2_MAT_FT, Rd);
    n_bond_tot = bond_num;
    if (diag_a8p && snapshot_a8_capacity() != 0) {
        free(sx0); free(sy0); free(sz0); free(tet_phys);
        prototype_finalize(); return 1;
    }
    printf(\"[PUREDEM] n_sph=%d n_bond=%d polar_ft=A6_20x3x U=%.2e R_bond=%.6g%s\\n\",
           sphere_num, bond_num, U_LOAD, R_bond,
           diag_a8p ? \" A8P=ON\" : \"\");"""
if old_cal not in t:
    raise SystemExit("calibrate block missing")
t = t.replace(old_cal, new_cal)

# Hist path for a8p
t = t.replace(
    """        if (diag_band)
            ohist = \"Result/S5_DIAG_4B/puredem_band_hist.csv\";
        else if (pack_3g)
            ohist = \"Result/S5_DIAG_3G/puredem_3g_hist.csv\";""",
    """        if (diag_a8p)
            ohist = \"Result/S5_DIAG_A8P/puredem_a8p_hist.csv\";
        else if (diag_band)
            ohist = \"Result/S5_DIAG_4B/puredem_band_hist.csv\";
        else if (pack_3g)
            ohist = \"Result/S5_DIAG_3G/puredem_3g_hist.csv\";""",
)

# A8P hist header with damage
old_hdr = """        if (olap) {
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
new_hdr = """        if (olap) {
            if (diag_a8p)
                fprintf(olap,
                        \"step,time,disp,P_dem,n_broken,damage,E_eff,kn_eff,y_ext_over_Rd\\n\");
            else if (diag_band)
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

# Main loop: apply damage before step; update after
old_loop = """    for (step = 0; step <= STEPS; ++step) {
        double sigma_t;
        pure_dem_step();
        n_new = bond_check_break(step);
        if (n_new < 0) n_new = 0;
        proto_time += proto_dt;
        last_step = step;

        P = plate_contact_load_avg(&top, &bottom);
        P_dem = plate_p_dem(&top, &bottom);
        disp = fabs(top.cur_offset);
        n_brk = count_broken();
        sigma_t = 2.0 * P / (M_PI * (2.0 * Rd) * t);
        P_end = P;
        disp_end = disp;

        if (P > P_peak) {
            P_peak = P;
            disp_peak = disp;
            sigma_t_peak = sigma_t;
            peak_step = step;
        }"""

new_loop = """    for (step = 0; step <= STEPS; ++step) {
        double sigma_t, ylo, yhi, yext;
        int n_end = 0;
        if (diag_a8p) {
            E_eff = BR2_MAT_E * damage_scale_pure(dmg, E_FLOOR_FRAC);
            apply_plate_kn_damage_pure(&top, &bottom, kn0, dmg);
            kn_eff = top.kn;
            apply_ff_stiffness_damage_pure(E_eff, BR2_MAT_NU);
            apply_ff_capacity_damage_pure(dmg);
        }
        pure_dem_step();
        n_new = bond_check_break(step);
        if (n_new < 0) n_new = 0;
        proto_time += proto_dt;
        last_step = step;

        P = plate_contact_load_avg(&top, &bottom);
        P_dem = plate_p_dem(&top, &bottom);
        disp = fabs(top.cur_offset);
        n_brk = count_broken();
        sigma_t = 2.0 * P / (M_PI * (2.0 * Rd) * t);
        P_end = P;
        disp_end = disp;

        if (diag_a8p) {
            broken_y_extent_pure(&ylo, &yhi, &n_end);
            yext = (n_end > 0)
                       ? ((fabs(ylo) > fabs(yhi)) ? fabs(ylo) : fabs(yhi))
                       : 0.0;
            if (yext > y_ext_max) y_ext_max = yext;
            dmg = crack_damage_pure(n_brk, n_bond_tot, y_ext_max / Rd);
        }

        if (P > P_peak && !got_soft) {
            P_peak = P;
            disp_peak = disp;
            sigma_t_peak = sigma_t;
            peak_step = step;
        }"""

if old_loop not in t:
    raise SystemExit("loop head missing")
t = t.replace(old_loop, new_loop)

# Soft stop for a8p early
old_soft = """        if (!got_soft && fb_id >= 0 && peak_step >= 0 &&
            step >= peak_step + PEAK_HOLD_STEPS &&
            P_peak > 0.0 && P <= POSTPEAK_FRAC * P_peak) {
            got_soft = 1;
            soft_step = step;
            printf(\"[PUREDEM] postpeak soft step=%d P=%.3e P_peak=%.3e \"
                   \"ratio=%.3f (INFO only)\\n\",
                   soft_step, P, P_peak, P / P_peak);
        }"""
new_soft = """        if (!got_soft && fb_id >= 0 && peak_step >= 0 &&
            step >= peak_step + PEAK_HOLD_STEPS &&
            P_peak > 0.0 && P <= POSTPEAK_FRAC * P_peak) {
            got_soft = 1;
            soft_step = step;
            printf(\"[PUREDEM] postpeak soft step=%d P=%.3e P_peak=%.3e \"
                   \"ratio=%.3f d=%.3f (INFO%s)\\n\",
                   soft_step, P, P_peak, P / P_peak, dmg,
                   diag_a8p ? \" A8P\" : \" only\");
        }"""
if old_soft not in t:
    raise SystemExit("soft missing")
t = t.replace(old_soft, new_soft)

# Sample write for a8p hist - prepend branch in olap write
# Find diag_band fprintf in olap and add a8p first
old_olap_write_start = """            if (olap) {
                PlateDemContactStats st;
                double mean_ov = 0.0, mean_fn = 0.0, p_n = 0.0, p_sum = 0.0;
                double P_band = 0.0;
                int n_band = 0;
                plate_contact_dem_stats_pair(&top, &bottom, &st);"""

new_olap_write_start = """            if (olap) {
                PlateDemContactStats st;
                double mean_ov = 0.0, mean_fn = 0.0, p_n = 0.0, p_sum = 0.0;
                double P_band = 0.0;
                int n_band = 0;
                if (diag_a8p) {
                    fprintf(olap,
                            \"%d,%.8e,%.8e,%.8e,%d,%.8e,%.8e,%.8e,%.8e\\n\",
                            step, proto_time, disp, P_dem, n_brk, dmg, E_eff,
                            kn_eff, (Rd > 0.0) ? (y_ext_max / Rd) : 0.0);
                }
                plate_contact_dem_stats_pair(&top, &bottom, &st);"""

if old_olap_write_start not in t:
    raise SystemExit("olap write missing")
t = t.replace(old_olap_write_start, new_olap_write_start)

# Avoid double-write: wrap the rest in if (!diag_a8p)
# After plate_contact_dem_stats_pair when diag_a8p already wrote, skip rest
# Change: if (diag_band) { ... } else { fprintf standard }
# to: if (diag_a8p) { /* already written */ } else if (diag_band)

# Find the block after mean_ov computation
old_branch = """                if (diag_band) {
                    double bh = 0.25 * Rd;
                    P_band = plate_p_dem_band(&top, &bottom, 0.0, bh);"""
new_branch = """                if (diag_a8p) {
                    /* row already written */
                } else if (diag_band) {
                    double bh = 0.25 * Rd;
                    P_band = plate_p_dem_band(&top, &bottom, 0.0, bh);"""
if old_branch not in t:
    raise SystemExit("diag_band branch missing")
t = t.replace(old_branch, new_branch)

# Stop conditions: a8p stop on soft
old_stop_s5 = """        if (s5_export_only && peak_step_dem >= 0 &&
            step >= peak_step_dem + PEAK_HOLD_STEPS &&
            disp >= 0.999 * U_LOAD) {
            printf(\"[PUREDEM] S5 export stop step=%d P_dem_peak=%.3e\\n\",
                   step, P_dem_peak);
            break;
        }"""
new_stop_s5 = """        if (diag_a8p && got_soft) {
            printf(\"[PUREDEM] A8P soft stop step=%d P_dem_peak=%.3e d=%.3e\\n\",
                   step, P_dem_peak, dmg);
            break;
        }
        if (s5_export_only && peak_step_dem >= 0 &&
            step >= peak_step_dem + PEAK_HOLD_STEPS &&
            disp >= 0.999 * U_LOAD) {
            printf(\"[PUREDEM] S5 export stop step=%d P_dem_peak=%.3e\\n\",
                   step, P_dem_peak);
            break;
        }"""
if old_stop_s5 not in t:
    raise SystemExit("s5 stop missing")
t = t.replace(old_stop_s5, new_stop_s5)

# End report for a8p
old_3g_cmp = """            printf(\"[DIAG_3G] S5 probe |P_pure-P_strip|/P_strip=%.4f%% -> %s\\n\",
                   (have_ref ? rel_err : -1.0) * 100.0,
                   !have_ref ? \"OPEN\" : (pass_s5 ? \"PASS\" : \"FAIL\"));
        }"""

new_3g_cmp = """            printf(\"[DIAG_3G] S5 probe |P_pure-P_strip|/P_strip=%.4f%% -> %s\\n\",
                   (have_ref ? rel_err : -1.0) * 100.0,
                   !have_ref ? \"OPEN\" : (pass_s5 ? \"PASS\" : \"FAIL\"));
        }
        if (diag_a8p) {
            fp = fopen(\"Result/S5_DIAG_A8P/s5_compare.csv\", \"w\");
            if (fp) {
                fprintf(fp, \"metric,value\\n\");
                fprintf(fp, \"mode,BR2_DIAG_A8P\\n\");
                fprintf(fp, \"note,probe_only_does_not_overwrite_frozen_S5\\n\");
                fprintf(fp, \"pack,3G_phi0.47_R_strip\\n\");
                fprintf(fp, \"soft,A8_equiv_plate_kn_FF_no_FEM\\n\");
                fprintf(fp, \"DAMAGE_ALPHA,%.4f\\n\", DAMAGE_ALPHA);
                fprintf(fp, \"peak_P_dem_strip,%.8e\\n\", peak_strip_dem);
                fprintf(fp, \"peak_P_dem_pure_A8P,%.8e\\n\", P_dem_peak);
                fprintf(fp, \"peak_step_dem_pure,%d\\n\", peak_step_dem);
                fprintf(fp, \"S5_relative_error,%.8e\\n\",
                        have_ref ? rel_err : -1.0);
                fprintf(fp, \"tol,%.4f\\n\", S5_TOL);
                fprintf(fp, \"S5_le_20pct,%s\\n\",
                        !have_ref ? \"OPEN_NO_REF\"
                                  : (pass_s5 ? \"PASS\" : \"FAIL\"));
                fprintf(fp, \"damage_end,%.8e\\n\", dmg);
                fprintf(fp, \"E_eff_end,%.8e\\n\", E_eff);
                fprintf(fp, \"kn_eff_end,%.8e\\n\", kn_eff);
                fprintf(fp, \"y_ext_max_over_Rd,%.8e\\n\",
                        (Rd > 0.0) ? (y_ext_max / Rd) : 0.0);
                fprintf(fp, \"soft_step,%d\\n\", soft_step);
                fprintf(fp, \"n_broken_end,%d\\n\", n_brk);
                fclose(fp);
            }
            printf(\"[DIAG_A8P] S5 |P_pure-P_strip|/P_strip=%.4f%% -> %s \"
                   \"(P_pure=%.3e P_strip=%.3e d_end=%.3f)\\n\",
                   (have_ref ? rel_err : -1.0) * 100.0,
                   !have_ref ? \"OPEN\" : (pass_s5 ? \"PASS\" : \"FAIL\"),
                   P_dem_peak, peak_strip_dem, dmg);
        }"""

if old_3g_cmp not in t:
    raise SystemExit("3g cmp missing")
t = t.replace(old_3g_cmp, new_3g_cmp)

# Free at end
t = t.replace(
    "    free(sx0); free(sy0); free(sz0);\n    free(tet_phys);\n    prototype_finalize();",
    "    free(sx0); free(sy0); free(sz0);\n"
    "    free(g_ft0_a8); free(g_kn0_a8); free(g_ks0_a8);\n"
    "    g_ft0_a8 = g_kn0_a8 = g_ks0_a8 = NULL;\n"
    "    free(tet_phys);\n    prototype_finalize();",
)

# Also update probe_metrics path for a8p - optional
t = t.replace(
    """        const char *pm = pack_3g ? \"Result/S5_DIAG_3G/probe_metrics.csv\"
                                 : (pack_3f ? \"Result/S5_DIAG_3F/probe_metrics.csv\"
                                            : \"Result/S5_DIAG_3E/probe_metrics.csv\");""",
    """        const char *pm = diag_a8p ? \"Result/S5_DIAG_A8P/probe_metrics.csv\"
                                 : (pack_3g ? \"Result/S5_DIAG_3G/probe_metrics.csv\"
                                 : (pack_3f ? \"Result/S5_DIAG_3F/probe_metrics.csv\"
                                            : \"Result/S5_DIAG_3E/probe_metrics.csv\"));""",
)

p.write_text(t, encoding="utf-8", newline="\n")
print("A8P patched OK")
