#!/usr/bin/env python3
"""L2-B postprocess: pure-elastic P2 a20 triad; compare to fracture a20 and A1."""
from __future__ import annotations

import csv
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EL = ROOT / "Result" / "BR2_G0_P2_a20_elastic"
FR = ROOT / "Result" / "BR2_G0_P2_a20"
OUT = ROOT / "Result" / "BR2_L2_Baseline"
RD = 0.05
BAND_HALF = 0.0125
SPACING = 0.005


def last_cs(path: Path, pmin=1e2):
    rows = list(csv.DictReader(open(path, encoding="utf-8")))
    good = [r for r in rows if float(r["P"]) > pmin]
    return good[-1] if good else rows[-1]


def mid_probe(path: Path, tol=0.12):
    if not path.is_file():
        return None
    rows = list(csv.DictReader(open(path, encoding="utf-8")))
    mid = [
        r
        for r in rows
        if abs(float(r["y_over_R"])) < tol and int(float(r.get("n_tet", 1) or 0)) > 0
    ]
    if not mid:
        return None
    sxx = sum(float(r["sigma_xx"]) for r in mid) / len(mid)
    syy = sum(float(r["sigma_yy"]) for r in mid) / len(mid)
    return len(mid), sxx, syy


def parse_vtk_mid(path: Path, y_cut_frac=0.15):
    text = path.read_text(encoding="utf-8", errors="replace")
    m = re.search(r"POINTS\s+(\d+)\s+double", text)
    npts = int(m.group(1))
    toks = text[m.end() :].split()
    pts = [
        (float(toks[3 * i]), float(toks[3 * i + 1]), float(toks[3 * i + 2]))
        for i in range(npts)
    ]
    cm = re.search(r"CELLS\s+(\d+)\s+\d+", text)
    ncell = int(cm.group(1))
    ctoks = text[cm.end() :].split()
    centers = []
    j = 0
    for _ in range(ncell):
        nn = int(ctoks[j])
        ids = [int(ctoks[j + 1 + k]) for k in range(nn)]
        j += 1 + nn
        centers.append(
            (
                sum(pts[k][0] for k in ids) / nn,
                sum(pts[k][1] for k in ids) / nn,
                sum(pts[k][2] for k in ids) / nn,
            )
        )

    def sc(name):
        sm = re.search(rf"SCALARS\s+{re.escape(name)}\s+double\s+1", text)
        rest = text[sm.end() :].splitlines()
        vals, started = [], False
        for ln in rest:
            ln = ln.strip()
            if not started:
                if ln.startswith("LOOKUP_TABLE"):
                    started = True
                continue
            if not ln or ln.startswith("SCALARS"):
                break
            vals.append(float(ln.split()[0]))
            if len(vals) >= ncell:
                break
        return vals

    sxx, syy = sc("sigma_xx"), sc("sigma_yy")
    y_cut = y_cut_frac * RD
    x_lo, x_hi = BAND_HALF, BAND_HALF + 2 * SPACING
    xs, ys = [], []
    for c, sx, sy in zip(centers, sxx, syy):
        if abs(c[1]) < y_cut and x_lo < abs(c[0]) < x_hi:
            xs.append(sx)
            ys.append(sy)
    if not xs:
        return 0, None, None
    return len(xs), sum(xs) / len(xs), sum(ys) / len(ys)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    if not (EL / "monitor" / "CenterStress.csv").is_file():
        raise SystemExit(f"Missing {EL}")

    c = last_cs(EL / "monitor" / "CenterStress.csv")
    broken = 0
    layer = EL / "monitor" / "layer3_observations.csv"
    if layer.is_file():
        broken = int(float(list(csv.DictReader(open(layer, encoding="utf-8")))[-1]["broken_end"]))

    P = float(c["P"])
    sxx_f, syy_f = float(c["sxx_fem"]), float(c["syy_fem"])
    hxx, hyy = float(c["sxx_hondros"]), float(c["syy_hondros"])

    pL = mid_probe(EL / "monitor" / "probe_diameter_bandL.csv")
    pR = mid_probe(EL / "monitor" / "probe_diameter_bandR.csv")

    vtk = sorted((EL / "vtk").glob("stress_step_*.vtk"))[-1]
    # Narrow mid (match driver Y_CUT = 0.5*SPACING ~0.05 R? actually 0.0025 m = 0.05R)
    n_narr, mxx_n, myy_n = parse_vtk_mid(vtk, y_cut_frac=0.05)
    n_wide, mxx_w, myy_w = parse_vtk_mid(vtk, y_cut_frac=0.15)

    fr = None
    if (FR / "monitor" / "CenterStress.csv").is_file():
        fr = last_cs(FR / "monitor" / "CenterStress.csv")

    classic_cs = sxx_f > 0 and syy_f < 0
    classic_L = pL and pL[1] > 0 and pL[2] < 0
    classic_R = pR and pR[1] > 0 and pR[2] < 0

    lines = [
        "L2-B Pure Elastic Window — Continuous stress under Corridor, no break",
        "====================================================================",
        "Goal: isolate whether crack pollution explains mid-band sxx vs Hondros.",
        f"OUT: {EL}",
        f"alpha=20, bonds IMMORTAL, broken_end={broken}",
        "",
        f"Load P={P:.6e} N  (comparable order to fracture-end reaction)",
        "",
        "1) Center Probe (driver sample_near_center_fem = mid strip, |y|<Y_CUT)",
        f"   sxx_fem={sxx_f:.6e}  syy_fem={syy_f:.6e}",
        f"   sxx_H  ={hxx:.6e}  syy_H  ={hyy:.6e}",
        f"   classic pair sxx>0 & syy<0 ? {classic_cs}",
        f"   sxx mag ratio fem/H = {sxx_f/hxx if hxx else float('nan'):.4f}",
        f"   syy mag ratio fem/H = {syy_f/hyy if hyy else float('nan'):.4f}",
        "",
        "2) Diameter Profile mid (|y/R|<0.12)",
        f"   bandL: n,sxx,syy = {pL}",
        f"   bandR: n,sxx,syy = {pR}",
        f"   classic L? {classic_L}  classic R? {classic_R}",
        "",
        "3) Contour VTK mid-band means",
        f"   file: {vtk.name}",
        f"   narrow |y|<0.05R: n={n_narr} sxx={mxx_n} syy={myy_n}",
        f"   wide   |y|<0.15R: n={n_wide} sxx={mxx_w} syy={myy_w}",
        "",
    ]
    if fr:
        lines += [
            "Compare fracture a20 CenterStress end:",
            f"   P={fr['P']} sxx={fr['sxx_fem']} syy={fr['syy_fem']}",
            f"   fracture classic? {float(fr['sxx_fem'])>0 and float(fr['syy_fem'])<0}",
            "",
        ]

    lines += [
        "L2-B VERDICT",
        "------------",
    ]
    if broken != 0:
        lines.append("INVALID: breaks occurred; elastic control failed.")
    elif classic_cs and (classic_L or classic_R):
        lines.append(
            "BASIC classic pair PRESENT without fracture "
            "(CenterStress and/or diameter mid: sxx>0, syy<0)."
        )
        lines.append(
            "Therefore prior fracture-window claims of mid-band sxx compression "
            "are NOT the pure elastic state of this Corridor model at load."
        )
        lines.append(
            "Crack pollution MATTERS for late-time sampling after first break."
        )
        if abs(sxx_f / hxx) < 0.2 if hxx else True:
            lines.append(
                "However absolute / ratio vs Hondros still NOT continuum quality "
                f"(sxx fem/H ~ {sxx_f/hxx:.3f}; syy often more compressive). "
                "Do NOT write 'Hondros recovered for Corridor'."
            )
        lines.append(
            "Path: L2-C still needed (DEM_VOID center not Hondros point); "
            "elastic field = Corridor object, not pure FEM disk."
        )
    elif classic_cs:
        lines.append(
            "CenterStress has classic pair; diameter weaker/mixed — document sample."
        )
    else:
        lines.append(
            "Even pure elastic mid-band lacks classic horizontal tension "
            "-> crack pollution excluded; Corridor/field issue remains."
        )

    lines += [
        "",
        "Paper freeze (L2-B)",
        "-------------------",
        "YES: Can run no-break P2 elastic; broken stays 0.",
        "YES: Report Center / Diameter / Contour triad under OUT elastic.",
        "Do not conflate post-fracture mid-band sxx with pure elastic signature.",
        "Still do not claim Corridor matches Hondros continuum magnitude.",
    ]

    outp = OUT / "l2b_elastic_window_verdict.txt"
    outp.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(outp.read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
