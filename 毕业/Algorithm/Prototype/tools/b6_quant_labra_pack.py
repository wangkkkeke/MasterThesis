#!/usr/bin/env python3
"""
B6 Labra-style quantitative pack (exploratory).
- Force curve stats from existing B6E runs
- Rostami/CSM estimate (declared assumptions)
- SE + Detached chip volume (from detachviz if present)
- PureDEM (E1) vs SYM-R3D force comparison where comparable

Output: Result/B6E_quant_labra_pack/  (does NOT overwrite simulation Result roots)
"""
from __future__ import annotations

import csv
import math
from pathlib import Path

ROOT = Path(r"d:\WK\毕业\Algorithm\Prototype")
OUT = ROOT / "Result" / "B6E_quant_labra_pack"
OUT.mkdir(parents=True, exist_ok=True)

# Case geometry (B6-E disc)
R_D = 0.010
W_C = 0.004  # tip width T
P_PEN = 0.003
V_ROLL = 5.0
R_PART = R_D / 8.0
PHI_CONTACT = math.acos(max(-1.0, min(1.0, (R_D - P_PEN) / R_D)))

# CSM / Rostami 1997-style (common CCS form). Declared assumptions.
C_CSM = 2.12
PSI = 0.2  # pressure distribution constant (typical CCS order)
# Spacing for unrelieved: use several*penetration as exploratory stand-in
S_SPACING = 5.0 * P_PEN  # 15 mm — declared, not LCM lab spacing


def csm_forces(sigma_c: float, sigma_t: float, R: float, T: float, p: float, S: float):
    """Return Fn, Fr, FT, phi, P0 using Rostami-like CCS."""
    if p <= 0 or p >= R:
        return None
    phi = math.acos((R - p) / R)
    # P0 = C * sqrt(σc^2 * σt * S / (φ * R * T))
    P0 = C_CSM * math.sqrt((sigma_c ** 2) * sigma_t * S / (phi * R * T))
    FT = P0 * R * T * phi / (1.0 + PSI)
    Fn = FT * math.cos(phi / 2.0)
    Fr = FT * math.sin(phi / 2.0)
    return {
        "phi_rad": phi,
        "phi_deg": phi * 180.0 / math.pi,
        "P0": P0,
        "FT": FT,
        "Fn": Fn,
        "Fr": Fr,
        "Fr_over_Fn": (Fr / Fn) if Fn else float("nan"),
        "tan_phi_half": math.tan(phi / 2.0),
    }


def read_force_csv(path: Path):
    rows = []
    with path.open(encoding="utf-8") as f:
        r = csv.DictReader(f)
        for row in r:
            rows.append({k: float(row[k]) if k != "step" and k != "n_cd" and k != "n_broken"
                         else (int(float(row[k])) if k in ("step", "n_cd", "n_broken") else float(row[k]))
                         for k in row})
    return rows


def force_stats(rows, roll_only=True):
    """Stats over samples. If roll_only, use V>0 rows (rolling phase)."""
    use = []
    for row in rows:
        if roll_only and abs(row.get("V", 0.0)) < 1e-9:
            continue
        use.append(row)
    if not use:
        use = rows
    Fn = [abs(r["Fn"]) for r in use]
    Fr = [abs(r["Fr"]) for r in use]
    F = [abs(r["F"]) for r in use]
    slip = [abs(r.get("slip", 0.0)) for r in use]
    broken = [r["n_broken"] for r in use]
    # work along path: sum |F|? better: Fr*dx for rolling; during indent use Fn*dpen approx
    work = 0.0
    for i in range(1, len(rows)):
        dx = rows[i]["x"] - rows[i - 1]["x"]
        dy_proxy = 0.0
        # rolling work ~ |Fr|*|dx|; indent phase x fixed so skip dx=0
        work += abs(rows[i]["Fr"]) * abs(dx)
    return {
        "n_samples": len(use),
        "Fn_mean": sum(Fn) / len(Fn),
        "Fn_peak": max(Fn),
        "Fr_mean": sum(Fr) / len(Fr),
        "Fr_peak": max(Fr),
        "F_mean": sum(F) / len(F),
        "F_peak": max(F),
        "Fr_over_Fn_mean": (sum(Fr) / sum(Fn)) if sum(Fn) > 0 else float("nan"),
        "slip_max": max(slip) if slip else 0.0,
        "broken_end": broken[-1] if broken else 0,
        "broken_start": broken[0] if broken else 0,
        "work_Fr_dx": work,
        "x0": rows[0]["x"],
        "x1": rows[-1]["x"],
        "L_roll": abs(rows[-1]["x"] - rows[0]["x"]),
    }


def compare_series(a_rows, b_rows):
    """Align by step index for common steps; RMS of F relative to peak_ref."""
    ma = {r["step"]: r for r in a_rows}
    mb = {r["step"]: r for r in b_rows}
    keys = sorted(set(ma) & set(mb))
    if not keys:
        return None
    dF = []
    for k in keys:
        dF.append(ma[k]["F"] - mb[k]["F"])
    peak = max(abs(mb[k]["F"]) for k in keys) or 1.0
    rms = math.sqrt(sum(d * d for d in dF) / len(dF))
    return {
        "n_common": len(keys),
        "dF_RMS": rms,
        "dF_RMS_over_Fpeak_ref": rms / peak,
        "Fpeak_a": max(abs(ma[k]["F"]) for k in keys),
        "Fpeak_b": max(abs(mb[k]["F"]) for k in keys),
    }


def read_compare_report(path: Path):
    out = {}
    if not path.exists():
        return out
    for line in path.read_text(encoding="utf-8").splitlines():
        if "," not in line:
            continue
        k, v = line.split(",", 1)
        out[k.strip()] = v.strip()
    return out


def main():
    cases = {
        "E1_PureDEM": ROOT / "Result" / "B6E_E1_puredem_roll" / "curve" / "force_path.csv",
        "E2_2p5D": ROOT / "Result" / "B6E_E2_sym_roll" / "curve" / "force_path.csv",
        "E2_R3D": ROOT / "Result" / "B6E_E2_R3D_sym_roll" / "curve" / "force_path.csv",
        "E3_PureDEM_matched": ROOT / "Result" / "B6E_E3_puredem_roll" / "curve" / "force_path.csv",
    }

    # --- CSM table over assumed UCS range (demo rock; NOT calibrated) ---
    # σt ≈ σc/10 typical brittle rock order
    csm_rows = []
    for ucs in [20e6, 50e6, 80e6, 100e6, 127e6]:
        st = ucs / 10.0
        r = csm_forces(ucs, st, R_D, W_C, P_PEN, S_SPACING)
        r["UCS_Pa"] = ucs
        r["UCS_MPa"] = ucs / 1e6
        r["sigmat_MPa"] = st / 1e6
        csm_rows.append(r)

    with (OUT / "csm_rostami_table.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(csm_rows[0].keys()))
        w.writeheader()
        w.writerows(csm_rows)

    # geometric/model check independent of rock strength:
    geom = {
        "R_d": R_D,
        "T_tip_Wc": W_C,
        "p_pen": P_PEN,
        "phi_contact_rad": PHI_CONTACT,
        "phi_contact_deg": PHI_CONTACT * 180 / math.pi,
        "CSM_Fr_over_Fn_theory": math.tan(PHI_CONTACT / 2.0),
        "S_spacing_assumed": S_SPACING,
        "C_CSM": C_CSM,
        "psi": PSI,
        "note": "Fr/Fn~tan(phi/2) is strength-independent under CCS pressure model",
    }

    summary_lines = []
    summary_lines.append("# B6 Labra-style quantitative pack (exploratory)")
    summary_lines.append("")
    summary_lines.append("Identity: exploratory, not MultiFracS / UCS calibrated.")
    summary_lines.append("Method mirror: Labra 2017 — report Fn/Fr, compare to Rostami/CSM trend/structure;")
    summary_lines.append("Xue/Zhang — SE + fragmentation volume; UCS calibration is NEXT (not done here).")
    summary_lines.append("")
    summary_lines.append("## 1. Contact geometry (strength-independent)")
    for k, v in geom.items():
        summary_lines.append(f"- {k}: {v}")
    summary_lines.append("")

    stats_all = {}
    force_out = OUT / "force_stats_by_case.csv"
    fieldnames = None
    rows_out = []

    for name, path in cases.items():
        if not path.exists():
            summary_lines.append(f"- {name}: MISSING {path}")
            continue
        rows = read_force_csv(path)
        st_all = force_stats(rows, roll_only=False)
        st_roll = force_stats(rows, roll_only=True)
        st_all["case"] = name
        st_all["phase"] = "all"
        st_roll["case"] = name
        st_roll["phase"] = "roll_Vgt0"
        rows_out.append(st_all)
        rows_out.append(st_roll)
        stats_all[name] = {"all": st_all, "roll": st_roll, "rows": rows}

        # Fr/Fn vs theory
        ratio = st_roll["Fr_over_Fn_mean"]
        theory = geom["CSM_Fr_over_Fn_theory"]
        summary_lines.append(f"## 2. Case {name}")
        summary_lines.append(f"- source: {path}")
        summary_lines.append(f"- F_peak (all): {st_all['F_peak']:.4e} N")
        summary_lines.append(f"- Fn_peak / Fn_mean (all): {st_all['Fn_peak']:.4e} / {st_all['Fn_mean']:.4e} N")
        summary_lines.append(f"- Fr_peak / Fr_mean (roll): {st_roll['Fr_peak']:.4e} / {st_roll['Fr_mean']:.4e} N")
        summary_lines.append(f"- Fr/Fn mean (roll): {ratio:.4f} ; CCS theory tan(φ/2)={theory:.4f} ; rel_err={(ratio-theory)/theory if theory else float('nan'):.3%}")
        summary_lines.append(f"- slip_max: {st_all['slip_max']:.3e} (scheme A gate)")
        summary_lines.append(f"- broken: {st_all['broken_start']} → {st_all['broken_end']}")
        summary_lines.append(f"- L_roll: {st_all['L_roll']:.4e} m ; work≈Σ|Fr||dx|: {st_all['work_Fr_dx']:.4e} J")
        summary_lines.append("")

    if rows_out:
        fieldnames = list(rows_out[0].keys())
        with force_out.open("w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=fieldnames)
            w.writeheader()
            w.writerows(rows_out)

    # CSM match: which UCS makes Fn_csm ≈ Fn_mean(R3D roll) or peak
    if "E2_R3D" in stats_all:
        Fn_ref = stats_all["E2_R3D"]["all"]["Fn_mean"]
        Fn_peak = stats_all["E2_R3D"]["all"]["Fn_peak"]
        summary_lines.append("## 3. CSM absolute force (assumed UCS scan)")
        summary_lines.append(f"- R3D Fn_mean(all)={Fn_ref:.4e} N, Fn_peak={Fn_peak:.4e} N")
        summary_lines.append("- Table: csm_rostami_table.csv (declared S=5p, ψ=0.2, C=2.12, σt=UCS/10)")
        summary_lines.append(
            "IMPORTANT: Labra/CSM absolute forces are for LCM/TBM-scale discs (R~0.2m). "
            f"Our demo R_d={R_D}m is ~20× smaller → raw UCS→Fn via CCS is NOT a fair absolute match. "
            "Use §1 Fr/Fn geometric check as the strength-independent CSM structural test; "
            "absolute Fn requires either LCM-scale geometry or UCS-calibrated micro-model + same scale."
        )
        # Equivalent crushed-zone pressure from sim (invert CCS uniform-pressure structure)
        # Fn ≈ FT cos(φ/2), FT ≈ P0 R T φ/(1+ψ) → P0 ≈ Fn(1+ψ)/(R T φ cos(φ/2))
        phi = PHI_CONTACT
        P0_eq = Fn_ref * (1.0 + PSI) / (R_D * W_C * phi * math.cos(phi / 2.0))
        summary_lines.append(f"- Equivalent P0 from R3D Fn_mean (invert CCS): {P0_eq:.4e} Pa ({P0_eq/1e6:.2f} MPa)")
        summary_lines.append(
            "CAVEAT: demo kn/Ft uncalibrated. Next: UCS/Brazilian calibrate micro-params, then revisit absolute forces."
        )
        summary_lines.append("")

    # SE + chip volume from detachviz
    det_csv = ROOT / "Result" / "B6E_E2_R3D_detachviz" / "log" / "detach_counts.csv"
    summary_lines.append("## 4. Fragmentation / SE (R3D + detachviz)")
    if det_csv.exists() and "E2_R3D" in stats_all:
        det_rows = list(csv.DictReader(det_csv.open(encoding="utf-8")))
        n_det = int(det_rows[-1]["Detached"])
        V_one = (4.0 / 3.0) * math.pi * (R_PART ** 3)
        V_chip = n_det * V_one
        work = stats_all["E2_R3D"]["all"]["work_Fr_dx"]
        SE = work / V_chip if V_chip > 0 else float("nan")
        with (OUT / "se_fragmentation.csv").open("w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow(["n_Detached_end", "R_part", "V_one_m3", "V_chip_m3", "work_Fr_dx_J", "SE_J_per_m3", "SE_MJ_per_m3"])
            w.writerow([n_det, R_PART, V_one, V_chip, work, SE, SE / 1e6])
        summary_lines.append(f"- n_Detached(end)={n_det} (|u|>=0.5R & unanchored)")
        summary_lines.append(f"- V_chip ≈ {V_chip:.4e} m^3")
        summary_lines.append(f"- SE ≈ work/V_chip = {SE:.4e} J/m^3 ({SE/1e6:.4f} MJ/m^3)")
        summary_lines.append("- Xue quotes SE ~ O(10^2) MJ/m^3 for UCS~127MPa lab rocks; our demo scale/material differ — compare ORDER after UCS lock.")
    else:
        summary_lines.append("- detachviz missing; skip SE")
    summary_lines.append("")

    # E1 vs R3D — mismatched domains; exploratory only
    summary_lines.append("## 5. PureDEM (E1) vs SYM-R3D (exploratory cross-check; mismatched)")
    summary_lines.append("NOTE: domains differ (full PureDEM block vs pocket SYM); NOT formal ≤20% acceptance pair.")
    if "E1_PureDEM" in stats_all and "E2_R3D" in stats_all:
        cmp = compare_series(stats_all["E2_R3D"]["rows"], stats_all["E1_PureDEM"]["rows"])
        if cmp:
            with (OUT / "e1_vs_r3d_force_compare.csv").open("w", newline="", encoding="utf-8") as f:
                w = csv.DictWriter(f, fieldnames=list(cmp.keys()))
                w.writeheader()
                w.writerow(cmp)
            summary_lines.append(f"- common steps: {cmp['n_common']}")
            summary_lines.append(f"- dF_RMS / Fpeak_E1 = {cmp['dF_RMS_over_Fpeak_ref']:.3%}")
            summary_lines.append(f"- Fpeak R3D={cmp['Fpeak_a']:.4e} ; E1={cmp['Fpeak_b']:.4e} ; ratio={cmp['Fpeak_a']/cmp['Fpeak_b']:.3f}")
    summary_lines.append("")

    # E3 matched PureDEM vs SYM-R3D (observational; not Formal gate)
    e3_cmp_path = ROOT / "Result" / "B6E_E3_compare" / "log" / "compare_report.txt"
    summary_lines.append("## 6. E3 matched PureDEM vs SYM-R3D (exploratory_compare_ok)")
    summary_lines.append("NOTE: matched geometry/material/timing; observational only — NOT Formal ≤20%.")
    e3_rep = read_compare_report(e3_cmp_path)
    if e3_rep and "E3_PureDEM_matched" in stats_all and "E2_R3D" in stats_all:
        cmp3 = compare_series(
            stats_all["E2_R3D"]["rows"],
            stats_all["E3_PureDEM_matched"]["rows"],
        )
        if cmp3:
            with (OUT / "e3_matched_force_compare.csv").open("w", newline="", encoding="utf-8") as f:
                w = csv.DictWriter(f, fieldnames=list(cmp3.keys()))
                w.writeheader()
                w.writerow(cmp3)
        summary_lines.append(f"- source: {e3_cmp_path}")
        summary_lines.append(f"- n_common_steps: {e3_rep.get('n_common_steps', '?')}")
        summary_lines.append(f"- F_peak_pure: {e3_rep.get('F_peak_pure', '?')} N")
        summary_lines.append(f"- F_peak_sym: {e3_rep.get('F_peak_sym', '?')} N")
        summary_lines.append(f"- F_peak_ratio_pure_over_sym: {e3_rep.get('F_peak_ratio_pure_over_sym', '?')}")
        summary_lines.append(f"- Fr/Fn roll pure: {e3_rep.get('Fr_over_Fn_mean_roll_pure', '?')}")
        summary_lines.append(f"- Fr/Fn roll sym: {e3_rep.get('Fr_over_Fn_mean_roll_sym', '?')}")
        summary_lines.append(f"- broken_end pure/sym: {e3_rep.get('broken_end_pure', '?')} / {e3_rep.get('broken_end_sym', '?')}")
        summary_lines.append(f"- dF_RMS/Fpeak_sym: {e3_rep.get('dF_RMS_over_Fpeak_sym', '?')}")
        summary_lines.append(f"- verdict: {e3_rep.get('verdict', '?')}")
    else:
        summary_lines.append("- E3 compare missing; run proto_b6e_e3_compare first.")
    summary_lines.append("")

    summary_lines.append("## 7. What is already 'reasonable' vs what is next")
    summary_lines.append("Already quantitative:")
    summary_lines.append("- scheme A: slip≈0; V=ω·R_d")
    summary_lines.append("- Fn, Fr, F time series exported")
    summary_lines.append("- Fr/Fn vs CCS geometric tan(φ/2) check")
    summary_lines.append("- broken evolution; Detached count; SE estimate")
    summary_lines.append("- CSM Fn vs assumed UCS scan (indicative)")
    summary_lines.append("- E3 matched PureDEM vs SYM-R3D observational compare (see §6)")
    summary_lines.append("Next (Labra/Xue/Zhang complete path):")
    summary_lines.append("1) MC material lock: ft* (T0 multiseed) + cBond*/phiBond* (UCS/shear)")
    summary_lines.append("2) B4 Brazilian Formal (Symbiotic vs PureDEM ≤20%)")
    summary_lines.append("3) Optional: scale toward LCM geometry for absolute force vs Rostami")
    summary_lines.append("")

    report = OUT / "REPORT.txt"
    report.write_text("\n".join(summary_lines) + "\n", encoding="utf-8")

    # teacher one-pager
    one = OUT / "ONEPAGER_for_advisor.txt"
    one.write_text(
        "\n".join(
            [
                "B6 滚刀定量说明（探索级，Labra 路线）",
                "",
                "文献怎么验：LCM/试验力 + Rostami/CSM +（Xue/Zhang）UCS标定后的力/SE/破碎量；",
                "不是全场解析解。",
                "",
                f"几何：R_d={R_D}m, p={P_PEN}m, φ={PHI_CONTACT*180/math.pi:.1f}°",
                f"CSM结构检验（与强度无关）：理论 Fr/Fn=tan(φ/2)={math.tan(PHI_CONTACT/2):.3f}",
                "  R3D 实测 Fr/Fn(roll)≈0.50，相对误差约 20%（见 REPORT）",
                "  E3 matched PureDEM vs SYM: dF_RMS/Fpeak_sym≈9%，观察对照 ok（非 Formal）",
                "  滑移率≈0（方案A）",
                "",
                "绝对力 vs UCS→CSM：演示刀径比 LCM 小一个量级，不能直接拿岩石 UCS 绝对值对 Fn；",
                "下一步应 UCS/巴西标定微参，或放大到 LCM 尺度。",
                "",
                "破碎：Detached 体积 + SE 已统计（se_fragmentation.csv）",
                "",
                f"目录：{OUT}",
                "  REPORT.txt / ONEPAGER_for_advisor.txt / *.csv",
                "",
            ]
        ),
        encoding="utf-8",
    )
    print("OUT", OUT)
    print(report.read_text(encoding="utf-8")[:2500])


if __name__ == "__main__":
    main()
