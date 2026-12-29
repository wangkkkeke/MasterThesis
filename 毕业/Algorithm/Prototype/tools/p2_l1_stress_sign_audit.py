#!/usr/bin/env python3
"""
L1 stress sign / definition audit for P2 Brazilian runs.

Does NOT re-solve FEM. Uses existing VTK + CenterStress + diameter profiles.
Verdict answers: is opposite Hondros mainly a global sign flip / Voigt bug?
"""
from __future__ import annotations

import csv
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "Result" / "BR2_G0_P2_Compare"
RD = 0.05
THICKNESS = 0.02
BAND_HALF = 0.0125
SPACING = 0.005


def parse_vtk_cell_scalars(path: Path):
    text = path.read_text(encoding="utf-8", errors="replace")
    # points
    m = re.search(r"POINTS\s+(\d+)\s+double", text)
    if not m:
        raise ValueError(f"no POINTS in {path}")
    npts = int(m.group(1))
    after = text[m.end() :]
    toks = after.split()
    pts = []
    i = 0
    for _ in range(npts):
        pts.append((float(toks[i]), float(toks[i + 1]), float(toks[i + 2])))
        i += 3
    # cells -> tet centers from first nodes (indices in CELLS block)
    cm = re.search(r"CELLS\s+(\d+)\s+\d+", text)
    ncell = int(cm.group(1))
    ctoks = text[cm.end() :].split()
    centers = []
    j = 0
    for _ in range(ncell):
        nn = int(ctoks[j])
        ids = [int(ctoks[j + 1 + k]) for k in range(nn)]
        j += 1 + nn
        xs = [pts[k][0] for k in ids]
        ys = [pts[k][1] for k in ids]
        zs = [pts[k][2] for k in ids]
        centers.append((sum(xs) / nn, sum(ys) / nn, sum(zs) / nn))

    def read_scalar(name: str):
        sm = re.search(rf"SCALARS\s+{re.escape(name)}\s+double\s+1", text)
        if not sm:
            raise ValueError(f"no scalar {name} in {path}")
        rest = text[sm.end() :]
        # skip LOOKUP_TABLE line
        lines = rest.splitlines()
        vals = []
        started = False
        for ln in lines:
            ln = ln.strip()
            if not started:
                if ln.startswith("LOOKUP_TABLE"):
                    started = True
                continue
            if not ln or ln.startswith("SCALARS") or ln.startswith("VECTORS"):
                break
            vals.append(float(ln.split()[0]))
            if len(vals) >= ncell:
                break
        if len(vals) != ncell:
            raise ValueError(f"{name}: got {len(vals)} want {ncell}")
        return vals

    sxx = read_scalar("sigma_xx")
    syy = read_scalar("sigma_yy")
    return centers, sxx, syy


def region_mean(centers, sxx, syy, pred):
    xs, ys = [], []
    for c, sx, sy in zip(centers, sxx, syy):
        if pred(c[0], c[1], c[2]):
            xs.append(sx)
            ys.append(sy)
    if not xs:
        return 0, None, None
    return len(xs), sum(xs) / len(xs), sum(ys) / len(ys)


def audit_case(tag: str, stress_vtk: Path, center_csv: Path, p_used: float):
    rows = []
    centers, sxx, syy = parse_vtk_cell_scalars(stress_vtk)

    # mid-height strip, DEM-flank FEM (same idea as sample_near_center_fem)
    y_cut = 0.15 * RD
    x_lo, x_hi = BAND_HALF, BAND_HALF + 2.0 * SPACING

    def mid_band(x, y, z):
        return abs(y) < y_cut and x_lo < abs(x) < x_hi

    # Near-pole FEM (corridor DEM void removes x≈0 polar FEM)
    def pole_top(x, y, z):
        return y > 0.70 * RD and abs(x) > BAND_HALF and abs(x) < 0.95 * RD

    def pole_bot(x, y, z):
        return y < -0.70 * RD and abs(x) > BAND_HALF and abs(x) < 0.95 * RD

    nm, mxx, myy = region_mean(centers, sxx, syy, mid_band)
    nt, txx, tyy = region_mean(centers, sxx, syy, pole_top)
    nb, bxx, byy = region_mean(centers, sxx, syy, pole_bot)

    # Hondros center limits (tension +)
    if p_used > 0:
        hxx = p_used / (3.141592653589793 * RD * THICKNESS)
        hyy = -3.0 * p_used / (3.141592653589793 * RD * THICKNESS)
    else:
        hxx = hyy = 0.0

    # Global flip test: under significant vertical load expect compression syy < 0.
    # Require |sigma| large so thermal/kickoff noise is not counted as a flip.
    load_sig = p_used >= 1.0e3
    mid_amp = abs(myy) if myy is not None else 0.0
    mid_syy_comp = load_sig and myy is not None and myy < 0 and mid_amp > 1.0e4
    pole_syy_comp = load_sig and (
        (tyy is not None and tyy < 0) or (byy is not None and byy < 0)
    )
    # Flip only "plausible" if significant load AND mid syy tension (wrong for Brazil)
    global_flip_plausible = load_sig and myy is not None and mid_amp > 1.0e4 and myy > 0

    rows.append(
        {
            "case": tag,
            "vtk": str(stress_vtk.name),
            "P_ref": f"{p_used:.8e}",
            "n_mid_band": nm,
            "mid_sxx": f"{mxx:.8e}" if mxx is not None else "",
            "mid_syy": f"{myy:.8e}" if myy is not None else "",
            "n_pole_top": nt,
            "pole_top_sxx": f"{txx:.8e}" if txx is not None else "",
            "pole_top_syy": f"{tyy:.8e}" if tyy is not None else "",
            "n_pole_bot": nb,
            "pole_bot_sxx": f"{bxx:.8e}" if bxx is not None else "",
            "pole_bot_syy": f"{byy:.8e}" if byy is not None else "",
            "hondros_sxx_center": f"{hxx:.8e}",
            "hondros_syy_center": f"{hyy:.8e}",
            "mid_syy_is_compression": "YES" if mid_syy_comp else "NO",
            "pole_syy_is_compression": "YES" if pole_syy_comp else "NO",
            "global_sign_flip_plausible": "YES" if global_flip_plausible else "NO",
            "mid_sxx_vs_hondros_sign": (
                "SAME"
                if mxx is not None and hxx != 0 and (mxx > 0) == (hxx > 0)
                else ("OPPOSITE" if mxx is not None and hxx != 0 else "N/A")
            ),
            "mid_syy_vs_hondros_sign": (
                "SAME"
                if myy is not None and hyy != 0 and (myy > 0) == (hyy > 0)
                else ("OPPOSITE" if myy is not None and hyy != 0 else "N/A")
            ),
        }
    )

    # CenterStress history: first sample with P>0 and large |syy|
    if center_csv.is_file():
        best = None
        for r in csv.DictReader(open(center_csv, encoding="utf-8")):
            P = float(r["P"])
            if P < 1.0e3:
                continue
            best = r
            break
        if best:
            rows[-1]["first_P_step"] = best["step"]
            rows[-1]["first_P"] = best["P"]
            rows[-1]["first_sxx_fem"] = best["sxx_fem"]
            rows[-1]["first_syy_fem"] = best["syy_fem"]
            rows[-1]["first_sxx_h"] = best["sxx_hondros"]
            rows[-1]["first_syy_h"] = best["syy_hondros"]
    return rows


def code_chain_notes() -> str:
    return """\
L1 code convention (from driver_br2_fracture.c, not re-derived math thesis)
===========================================================================
1) tet_stress_voigt:
   - B from reference coords g_x0 (small-strain green strain linearized)
   - ue = current - reference
   - strain = B * ue  (Voigt engineering γ for shear rows 3,4,5)
   - isotropic Hooke C with lam, mu
   - stress[0]=σxx, [1]=σyy, [2]=σzz, [3]=σxy, [4]=σxz, [5]=σyz
   - C[0][0]=λ+2μ > 0: extension exx>0 gives sxx>0  =>  TENSION POSITIVE

2) VTK vtk_write_fem_stress:
   - SCALARS sigma_xx / sigma_yy / sigma_xy  pass-through of stress[0/1/3]
   - NO coordinate rotation, NO sign flip, NO principal remap

3) Hondros compare / diameter formula (same driver):
   - center limit: σxx = +P/(π R t),  σyy = -3 P/(π R t)
   - same TENSION POSITIVE as FEM Voigt
   - P = history "load" (reaction path magnitude used in driver)

4) Geometry / loading:
   - load axis = y (plates at y≈±R, top uy negative / dual-plate open)
   - classic Brazilian: center horizontal tension (σxx>0), vertical compression (σyy<0)

5) Known prior note: Result/docs BR2_F_Step2 already saw band σxx,σyy both compressive.
   BR2_A1 pure-FEM claims opposite-sign center pattern — hybrid corridor is different object.
"""


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    cases = [
        (
            "a10",
            ROOT / "Result/BR2_G0_P2_a10/vtk/stress_step_054000.vtk",
            ROOT / "Result/BR2_G0_P2_a10/monitor/CenterStress.csv",
            1653.0,  # approx from prior probe
        ),
        (
            "a20",
            ROOT / "Result/BR2_G0_P2_a20/vtk/stress_step_066000.vtk",
            ROOT / "Result/BR2_G0_P2_a20/monitor/CenterStress.csv",
            23170.0,
        ),
        (
            "a25",
            ROOT / "Result/BR2_G0_P2_a25/vtk/stress_step_066000.vtk",
            ROOT / "Result/BR2_G0_P2_a25/monitor/CenterStress.csv",
            23170.0,
        ),
    ]
    # refine P from CenterStress at matched step if possible
    all_rows = []
    for tag, vtk, ccsv, p0 in cases:
        p = p0
        step_want = None
        m = re.search(r"step_(\d+)", vtk.name)
        if m:
            step_want = int(m.group(1))
        if ccsv.is_file() and step_want is not None:
            for r in csv.DictReader(open(ccsv, encoding="utf-8")):
                if int(r["step"]) == step_want:
                    p = float(r["P"])
                    break
        if not vtk.is_file():
            print(f"SKIP missing {vtk}")
            continue
        all_rows.extend(audit_case(tag, vtk, ccsv, p))

    csv_path = OUT / "l1_stress_sign_table.csv"
    if all_rows:
        keys = list(all_rows[0].keys())
        with open(csv_path, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader()
            w.writerows(all_rows)

    # verdict
    # Primary verdict on a20/a25 (meaningful reaction established)
    primary = [r for r in all_rows if r["case"] in ("a20", "a25")]
    any_flip = any(r["global_sign_flip_plausible"] == "YES" for r in primary)
    mid_yy_ok = all(r["mid_syy_is_compression"] == "YES" for r in primary)
    mid_yy_h_ok = all(r["mid_syy_vs_hondros_sign"] == "SAME" for r in primary)
    mid_xx_h_bad = any(r["mid_sxx_vs_hondros_sign"] == "OPPOSITE" for r in primary)

    report = []
    report.append(code_chain_notes())
    report.append("")
    report.append("L1 numerical checks (elastic-ish VTK frames used in diameter probe)")
    report.append("=" * 72)
    for r in all_rows:
        report.append(
            f"[{r['case']}] {r['vtk']} P={r['P_ref']}\n"
            f"  mid-band n={r['n_mid_band']}  sxx={r['mid_sxx']}  syy={r['mid_syy']}\n"
            f"  poleT n={r['n_pole_top']} sxx={r['pole_top_sxx']} syy={r['pole_top_syy']}\n"
            f"  poleB n={r['n_pole_bot']} sxx={r['pole_bot_sxx']} syy={r['pole_bot_syy']}\n"
            f"  Hondros center: sxx={r['hondros_sxx_center']} syy={r['hondros_syy_center']}\n"
            f"  mid_syy compression? {r['mid_syy_is_compression']} | "
            f"pole_syy compression? {r['pole_syy_is_compression']}\n"
            f"  mid sxx vs H: {r['mid_sxx_vs_hondros_sign']} | "
            f"mid syy vs H: {r['mid_syy_vs_hondros_sign']}\n"
            f"  global_sign_flip_plausible? {r['global_sign_flip_plausible']}"
        )
        if "first_P_step" in r:
            report.append(
                f"  first P>0 sample step={r['first_P_step']} "
                f"sxx={r['first_sxx_fem']} syy={r['first_syy_fem']} "
                f"Hxx={r['first_sxx_h']} Hy={r['first_syy_h']}"
            )
        report.append("")

    report.append("L1 VERDICT")
    report.append("=" * 72)
    report.append(
        "V1. Stress definition is continuum Voigt, TENSION POSITIVE; "
        "Hondros uses the same sign convention. No postprocess axis rotation."
    )
    if mid_yy_ok and not any_flip:
        report.append(
            "V2. REJECT pure global sign flip (a20/a25): diametral load frame "
            "has mid-band sigma_yy compressive (negative)."
        )
    else:
        report.append(
            "V2. WARNING: a20/a25 compression signature not clear; recheck frame/load."
        )
    if mid_yy_h_ok:
        report.append(
            "V3. Mid-band sigma_yy sign MATCHES Hondros compression branch "
            "(loading-axis signature OK)."
        )
    if mid_xx_h_bad:
        report.append(
            "V4. Mid-band sigma_xx still OPPOSITE Hondros tension. "
            "Not explained by L1 (definition/sign/postprocess)."
        )
    report.append(
        "V5. Note a10 frame P~1e3: stress tiny / reaction-poor; do not use a10 "
        "to claim global flip."
    )
    report.append(
        "V6. L1 closes: do NOT flip sigma_xx output. Proceed L2: pure-elastic "
        "window + continuous-object vs DEM-corridor comparison."
    )
    report.append("")
    report.append(f"Table: {csv_path}")

    txt = OUT / "l1_stress_sign_audit.txt"
    txt.write_text("\n".join(report) + "\n", encoding="utf-8")
    print(txt.read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
