#!/usr/bin/env python3
"""
L2-A Continuous Baseline Verification package (pure FEM BR2_A1).

Formal goal:
  Can current FEM + plate loading recover Hondros basic stress features
  in a continuum disc (no DEM, no fracture)?

Standard triad (all future Brazilian cases):
  1) Center Probe
  2) Diameter Profile
  3) sigma_xx Contour (path to VTK)

Does not re-run A1; packages existing Result/BR2_A1 if present.
"""
from __future__ import annotations

import csv
import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
A1 = ROOT / "Result" / "BR2_A1"
OUT = ROOT / "Result" / "BR2_L2_Baseline"


def last_center():
    path = A1 / "monitor" / "CenterStress.csv"
    rows = list(csv.DictReader(open(path, encoding="utf-8")))
    # last with P > 0
    good = [r for r in rows if float(r["P"]) > 1.0]
    return good[-1] if good else rows[-1]


def diameter_stats():
    path = A1 / "monitor" / "probe_mid.csv"
    rows = list(csv.DictReader(open(path, encoding="utf-8")))
    ok = [r for r in rows if int(float(r["n_tet"])) > 0]
    mid = [r for r in ok if abs(float(r["y_over_R"])) < 0.12]
    sxx_same = sum(
        1
        for r in ok
        if float(r["sigma_xx"]) * float(r["sigma_xx_hondros"]) > 0
    )
    mid_sxx_pos = all(float(r["sigma_xx"]) > 0 for r in mid)
    mid_syy_neg = all(float(r["sigma_yy"]) < 0 for r in mid)
    return {
        "n_ok": len(ok),
        "sxx_sign_same_as_hondros": sxx_same,
        "mid_n": len(mid),
        "mid_sxx_all_positive": mid_sxx_pos,
        "mid_syy_all_negative": mid_syy_neg,
        "mid_rows": mid,
    }


def history_pd_tail(n=5):
    path = A1 / "curve" / "history.csv"
    rows = list(csv.DictReader(open(path, encoding="utf-8")))
    return rows[-n:]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    if not (A1 / "report" / "BR2_A1_Report.md").is_file():
        raise SystemExit("Missing Result/BR2_A1 — run proto_br2_a1_pfem first")

    c = last_center()
    d = diameter_stats()
    pd = history_pd_tail(3)

    sxx = float(c["sxx_fem"])
    syy = float(c["syy_fem"])
    hxx = float(c["sxx_hondros"])
    hyy = float(c["syy_hondros"])
    ratio_fem = float(c["ratio_fem"])
    err_ratio = float(c["err_ratio"])
    err_t = float(c["err_t"])
    err_c = float(c["err_c"])
    P = float(c["P"])

    classic = sxx > 0 and syy < 0
    # Fork: continuous baseline basic features
    pass_basic = classic and abs(err_ratio) < 0.15
    # Stronger absolute (observational)
    pass_abs = err_t < 0.15 and err_c < 0.15

    # Copy triad sources
    mon = OUT / "A1_pure_fem"
    mon.mkdir(exist_ok=True)
    for rel in [
        "monitor/CenterStress.csv",
        "monitor/probe_mid.csv",
        "monitor/probe_surface.csv",
        "monitor/SigmaXx_profile_y0.csv",
        "curve/history.csv",
        "report/BR2_A1_Report.md",
    ]:
        src = A1 / rel
        if src.is_file():
            shutil.copy2(src, mon / Path(rel).name)

    # Point to latest stress VTK for contour
    vtk_cands = sorted((A1 / "vtk").glob("stress_step_*.vtk"))
    vtk_last = vtk_cands[-1] if vtk_cands else None
    vtk_note = str(vtk_last.relative_to(ROOT)) if vtk_last else "MISSING"

    # Standard table
    with open(OUT / "l2_standard_triad.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["item", "path_or_value", "note"])
        w.writerow(["CenterProbe", "A1_pure_fem/CenterStress.csv", "true geometric center"])
        w.writerow(["DiameterProfile", "A1_pure_fem/probe_mid.csv", "x=0 loading diameter"])
        w.writerow(["SigmaXxContourVTK", vtk_note, "color by sigma_xx"])
        w.writerow(["ForceDisplacement", "A1_pure_fem/history.csv", "load vs disp"])

    verdict_lines = [
        "L2-A Continuous Baseline Verification",
        "=====================================",
        "Definition: pure-FEM + rigid plate, no DEM, no fracture.",
        "Question: can FEM+load recover Hondros basic stress features?",
        "",
        "NOT: parameter scan on P2.",
        "NOT: prove Corridor already matches Hondros.",
        "",
        "Source run: Result/BR2_A1 (proto_br2_a1_pfem / pure fem hondros)",
        f"  P (end-ish)     = {P:.6e} N",
        f"  sxx_fem         = {sxx:.6e}  (need >0 for Brazilian tension)",
        f"  syy_fem         = {syy:.6e}  (need <0 for axial compression)",
        f"  sxx_hondros     = {hxx:.6e}",
        f"  syy_hondros     = {hyy:.6e}",
        f"  ratio_fem       = {ratio_fem:.6e}  (Hondros center -1/3)",
        f"  err_ratio       = {err_ratio:.4f}",
        f"  err_t / err_c   = {err_t:.4f} / {err_c:.4f}",
        f"  n_tet center    = {c['n_tet']}",
        "",
        "Diameter (probe_mid):",
        f"  n_ok={d['n_ok']}  sxx same-sign vs finite-arc H: "
        f"{d['sxx_sign_same_as_hondros']}/{d['n_ok']}",
        f"  mid |y/R|<0.12: sxx>0? {d['mid_sxx_all_positive']}  "
        f"syy<0? {d['mid_syy_all_negative']}",
        "",
        "P-delta tail (history):",
    ]
    for r in pd:
        verdict_lines.append(
            f"  step={r['step']} load={r['load']} disp={r['disp']} residual={r['residual']}"
        )

    verdict_lines += [
        "",
        "FORK TREE",
        "---------",
        "          A1 Pure FEM",
        "               |",
        "    +----------+----------+",
        "    |                     |",
        " sxx>0 & syy<0         sxx<=0 (or no classic pair)",
        "    |                     |",
        " continuum OK          check load / BC / contact",
        "    |",
        " if P2/G0 still no horizontal tension:",
        "    -> DEM Corridor / symbiotic field changes stress",
        "       (not solver / plate inability)",
        "",
        "L2-A VERDICT",
        "------------",
    ]
    if pass_basic:
        verdict_lines.append(
            "PASS: Continuous baseline recovers Hondros BASIC features: "
            "center sxx>0, syy<0, ratio near -1/3 "
            f"(err_ratio={err_ratio:.3f})."
        )
        verdict_lines.append(
            f"Absolute errs observational: err_t={err_t:.3f} err_c={err_c:.3f} "
            f"({'also <15%' if pass_abs else 'looser than ratio'})."
        )
        verdict_lines.append(
            "Implication for P2 a20/a25: mid-band sxx compression is NOT "
            "explained by broken FEM/plate/stress sign. Path -> Corridor / "
            "validation-object (L2-B/C)."
        )
    else:
        verdict_lines.append(
            "FAIL / INCONCLUSIVE: Continuous baseline does NOT recover "
            "classic Hondros pair. Re-examine load/BC/contact before Corridor."
        )
        verdict_lines.append(f"classic_signs={classic} pass_basic={pass_basic}")

    verdict_lines += [
        "",
        "PAPER wording freeze",
        "--------------------",
        "YES: Pure FEM under ADR015 plate recovers center tension+compression "
        "and ratio ~ -1/3 (see this baseline).",
        "NO (still): Corridor/P2 models have demonstrated matching of Hondros "
        "center transversal tension field.",
        "NO: Do not scan P2 alpha further until L2-B elastic window documented.",
        "",
        f"Contour VTK: {vtk_note}",
        f"Packaged under: {OUT}",
    ]

    (OUT / "l2a_continuous_baseline_verdict.txt").write_text(
        "\n".join(verdict_lines) + "\n", encoding="utf-8"
    )

    # Decision tree one-pager
    (OUT / "l2_decision_tree.txt").write_text(
        """L2 Decision Tree (Continuous Baseline first)
============================================

                 A1 Pure FEM (full disc, no DEM, no break)
                              |
           +------------------+------------------+
           |                                     |
    center sxx>0 AND syy<0                 otherwise
    ratio ~ -1/3 OK                        |
           |                               check:
           |                                 - plate / contact
           |                                 - BC / U ramp
           |                                 - stress definition (done L1: OK)
           v
    P2 / G0 elastic (no break) still no mid/horizontal tension?
           |
      +----+----+
      |         |
     YES       NO (if eventually yes: separate study)
      |
      DEM Corridor / symbiotic continuity alters field;
      also L2-C: Hondros CENTER point not on mesh (DEM_VOID)

Standard triad for every future Brazilian run
---------------------------------------------
1. Center Probe     -> monitor/CenterStress.csv  (+ geo status DEM_VOID|FEM)
2. Diameter Profile -> monitor/probe_* diameter
3. Contour          -> vtk/stress_step_*.vtk  color sigma_xx
4. P-delta          -> curve/history.csv or force_displacement.csv
""",
        encoding="utf-8",
    )

    print((OUT / "l2a_continuous_baseline_verdict.txt").read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
