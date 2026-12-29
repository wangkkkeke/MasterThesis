# -*- coding: utf-8 -*-
"""Readonly audit of formal D peak-neighborhood DEM bonds + BD/Monitor."""
from __future__ import annotations

import csv
import json
import re
from pathlib import Path

import numpy as np

OUT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\brazil共生-离散元-lsdyna对比\共生\out-D_d50pack_symbiotic_v2p2_ctype11")
REP = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\brazil共生-离散元-lsdyna对比\reports_D峰值偏低原因审计_20261130")
REP.mkdir(parents=True, exist_ok=True)
(DATA := REP / "data").mkdir(exist_ok=True)

STEPS = [1, 100000, 200000, 300000, 400000, 500000, 600000]


def parse_bond_vtk(path: Path):
    text = path.read_text(encoding="utf-8", errors="replace").splitlines()
    # POINTS
    i = 0
    while not text[i].startswith("POINTS"):
        i += 1
    npts = int(text[i].split()[1])
    i += 1
    coords = []
    while len(coords) < npts * 3:
        coords.extend(float(x) for x in text[i].split())
        i += 1
    pts = np.asarray(coords, dtype=float).reshape(npts, 3)

    while not text[i].startswith("LINES"):
        i += 1
    nlines = int(text[i].split()[1])
    i += 1
    lines = []
    while len(lines) < nlines:
        parts = [int(x) for x in text[i].split()]
        # format: 2 i j
        assert parts[0] == 2
        lines.append((parts[1], parts[2]))
        i += 1
    lines = np.asarray(lines, dtype=int)

    while not text[i].startswith("CELL_DATA"):
        i += 1
    ncell = int(text[i].split()[1])
    assert ncell == nlines

    def read_scalar(name: str):
        nonlocal i
        while not (text[i].startswith("SCALARS") and name in text[i]):
            i += 1
        i += 1  # LOOKUP
        assert text[i].startswith("LOOKUP")
        i += 1
        vals = []
        while len(vals) < ncell:
            vals.extend(float(x) for x in text[i].split())
            i += 1
        return np.asarray(vals)

    broken = read_scalar("broken").astype(int)
    # rewind not needed if order fixed; re-scan for normal_force
    i = 0
    while not (text[i].startswith("SCALARS") and "normal_force" in text[i]):
        i += 1
    i += 2
    nf = []
    while len(nf) < ncell:
        nf.extend(float(x) for x in text[i].split())
        i += 1
    nf = np.asarray(nf)

    # midpoints
    mid = 0.5 * (pts[lines[:, 0]] + pts[lines[:, 1]])
    return {
        "n_bonds": int(ncell),
        "n_broken": int((broken == 1).sum()),
        "frac_broken": float((broken == 1).mean()),
        "mid": mid,
        "broken": broken,
        "normal_force": nf,
        "pts": pts,
        "lines": lines,
    }


def spatial_stats(mid, broken):
    m = mid[broken == 1]
    if len(m) == 0:
        return {
            "n": 0,
            "x_mean": None,
            "y_mean": None,
            "absx_mean": None,
            "central_frac_|x|<0.005": None,
            "left_frac_x<0": None,
            "right_frac_x>0": None,
            "platen_near_|y|>0.020": None,
            "x_hist": None,
            "y_hist": None,
        }
    absx = np.abs(m[:, 0])
    return {
        "n": int(len(m)),
        "x_mean": float(m[:, 0].mean()),
        "y_mean": float(m[:, 1].mean()),
        "absx_mean": float(absx.mean()),
        "central_frac_|x|<0.005": float((absx < 0.005).mean()),
        "left_frac_x<0": float((m[:, 0] < 0).mean()),
        "right_frac_x>0": float((m[:, 0] > 0).mean()),
        "platen_near_|y|>0.020": float((np.abs(m[:, 1]) > 0.020).mean()),
        "x_hist": np.histogram(m[:, 0], bins=10, range=(-0.01, 0.01))[0].tolist(),
        "y_hist": np.histogram(m[:, 1], bins=10, range=(-0.025, 0.025))[0].tolist(),
    }


def load_bd(path: Path):
    rows = []
    with path.open(encoding="utf-8-sig", newline="") as f:
        r = csv.DictReader(f)
        for row in r:
            rows.append({k.strip(): v.strip() for k, v in row.items()})
    for row in rows:
        row["step"] = int(float(row["step"]))
        row["Uy_mm"] = abs(float(row["Uy(m)"])) * 1000
        row["Fy"] = abs(float(row["Fy(N)"]))
        row["sigma_MPa"] = float(row["sigma(Pa)"]) / 1e6
        row["Ek"] = float(row["Ek(J)"])
        row["Es"] = float(row["Es(J)"])
    return rows


def nearest(rows, step):
    return min(rows, key=lambda r: abs(r["step"] - step))


def load_monitor(path: Path):
    rows = []
    with path.open(encoding="utf-8-sig", newline="") as f:
        r = csv.DictReader(f)
        for row in r:
            d = {k.strip(): v.strip() for k, v in row.items()}
            d["step"] = int(float(d["nhcstep"]))
            d["Fy"] = float(d["Fy(N)"])
            d["Fx"] = float(d["Fx(N)"])
            d["Fz"] = float(d["Fz(N)"])
            d["Uy_mm"] = abs(float(d["Uy(m)"])) * 1000
            rows.append(d)
    return rows


def main():
    bd = load_bd(OUT / "z-BD-D_d50pack_symbiotic_v2p2_ctype11.csv")
    peak = max(bd, key=lambda r: r["Fy"])
    # find first significant drop after peak
    peak_i = bd.index(peak)
    drop = None
    for r in bd[peak_i:]:
        if r["Fy"] < 0.7 * peak["Fy"]:
            drop = r
            break

    # bond time series denser: every available VTK near peak
    bond_files = sorted(OUT.glob("*-dem-bonds-*.vtk"))
    series = []
    for bf in bond_files:
        m = re.search(r"dem-bonds-(\d+)\.vtk$", bf.name)
        if not m:
            continue
        step = int(m.group(1))
        if step > 1000000:
            continue
        dat = parse_bond_vtk(bf)
        nb = nearest(bd, step)
        series.append(
            {
                "vtk_step": step,
                "n_bonds": dat["n_bonds"],
                "n_broken": dat["n_broken"],
                "frac_broken": dat["frac_broken"],
                "bd_nearest_step": nb["step"],
                "bd_Uy_mm": nb["Uy_mm"],
                "bd_Fy": nb["Fy"],
                "bd_sigma_MPa": nb["sigma_MPa"],
                "spatial": spatial_stats(dat["mid"], dat["broken"]),
                "nf_intact_mean": float(dat["normal_force"][dat["broken"] == 0].mean())
                if (dat["broken"] == 0).any()
                else None,
                "nf_broken_mean": float(dat["normal_force"][dat["broken"] == 1].mean())
                if (dat["broken"] == 1).any()
                else None,
            }
        )

    # detailed stages
    detail = {}
    for step in STEPS:
        bf = OUT / f"D_d50pack_symbiotic_v2p2_ctype11-dem-bonds-{step}.vtk"
        if not bf.exists():
            detail[str(step)] = {"missing": True}
            continue
        dat = parse_bond_vtk(bf)
        detail[str(step)] = {
            "n_bonds": dat["n_bonds"],
            "n_broken": dat["n_broken"],
            "frac_broken": dat["frac_broken"],
            "spatial": spatial_stats(dat["mid"], dat["broken"]),
            "particle_x_span": [float(dat["pts"][:, 0].min()), float(dat["pts"][:, 0].max())],
            "particle_y_span": [float(dat["pts"][:, 1].min()), float(dat["pts"][:, 1].max())],
        }

    # new broken between stages (approx using counts only + spatial of later)
    # Compare 100k vs 200k midpoints of newly broken: approximate by broken mask diff needs same topology
    # Assume bond ordering stable across dumps (same n_bonds)
    newly = {}
    pairs = [(1, 100000), (100000, 200000), (200000, 300000), (300000, 400000)]
    for a, b in pairs:
        fa = OUT / f"D_d50pack_symbiotic_v2p2_ctype11-dem-bonds-{a}.vtk"
        fb = OUT / f"D_d50pack_symbiotic_v2p2_ctype11-dem-bonds-{b}.vtk"
        if not fa.exists() or not fb.exists():
            continue
        da, db = parse_bond_vtk(fa), parse_bond_vtk(fb)
        if da["n_bonds"] != db["n_bonds"]:
            newly[f"{a}->{b}"] = {"error": "n_bonds mismatch"}
            continue
        mask = (da["broken"] == 0) & (db["broken"] == 1)
        newly[f"{a}->{b}"] = {
            "n_new_broken": int(mask.sum()),
            "spatial": spatial_stats(db["mid"], mask.astype(int)),
        }

    top = load_monitor(OUT / "zMonitor-Node-plate_top.csv")
    bot = load_monitor(OUT / "zMonitor-Node-plate_bot.csv")

    def mon_near(rows, step):
        r = min(rows, key=lambda x: abs(x["step"] - step))
        return {"step": r["step"], "Fy": r["Fy"], "Fx": r["Fx"], "Fz": r["Fz"], "Uy_mm": r["Uy_mm"]}

    mon = {
        "peak_bd_step": peak["step"],
        "top_at_peak": mon_near(top, peak["step"]),
        "bot_at_peak": mon_near(bot, peak["step"]),
        "top_pre": mon_near(top, 100000),
        "bot_pre": mon_near(bot, 100000),
        "top_post200k": mon_near(top, 200000),
        "bot_post200k": mon_near(bot, 200000),
    }

    # sudden unload detection on BD around peak
    window = [r for r in bd if 100000 <= r["step"] <= 300000]
    fy = np.array([r["Fy"] for r in window])
    steps_w = np.array([r["step"] for r in window])
    dFy = np.diff(fy)
    worst = int(np.argmin(dFy)) if len(dFy) else None

    result = {
        "peak": {
            "step": peak["step"],
            "Uy_mm": peak["Uy_mm"],
            "Fy": peak["Fy"],
            "sigma_MPa": peak["sigma_MPa"],
            "Ek": peak["Ek"],
            "Es": peak["Es"],
        },
        "first_drop_below_70pct": drop,
        "vtk_exact_peak_126000": False,
        "nearest_vtk_steps": [100000, 200000],
        "bond_series_to_1e6": series,
        "detail_stages": detail,
        "newly_broken": newly,
        "monitors": mon,
        "bd_window_max_drop": None
        if worst is None
        else {
            "from_step": int(steps_w[worst]),
            "to_step": int(steps_w[worst + 1]),
            "dFy": float(dFy[worst]),
            "Fy_from": float(fy[worst]),
            "Fy_to": float(fy[worst + 1]),
        },
        "missing_channels": [
            "no dem-bonds VTK at exact step 126000 (interval 100000)",
            "no shear_force / failure-mode scalar in dem-bonds VTK (only broken + normal_force)",
            "no face-bond VTK or face-bond count time history in this out dir",
            "no DEM vs FEM load-share channel",
            "no continuum stress dump (*OutContinuumStresFileFrequency=1e8 effectively off)",
        ],
    }

    (DATA / "D_peak_audit.json").write_text(
        json.dumps(result, indent=2, ensure_ascii=False), encoding="utf-8"
    )

    # compact csv of series
    with (DATA / "bond_break_vs_load.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(
            [
                "vtk_step",
                "n_broken",
                "frac_broken",
                "bd_Fy",
                "bd_sigma_MPa",
                "bd_Uy_mm",
                "central_frac",
                "left_frac",
                "platen_near_frac",
            ]
        )
        for s in series:
            sp = s["spatial"]
            w.writerow(
                [
                    s["vtk_step"],
                    s["n_broken"],
                    s["frac_broken"],
                    s["bd_Fy"],
                    s["bd_sigma_MPa"],
                    s["bd_Uy_mm"],
                    sp.get("central_frac_|x|<0.005"),
                    sp.get("left_frac_x<0"),
                    sp.get("platen_near_|y|>0.020"),
                ]
            )

    print("WROTE", DATA / "D_peak_audit.json")
    print("peak", result["peak"])
    print("series_head", series[:6])
    print("newly", newly)
    print("mon", mon)
    print("drop", result["bd_window_max_drop"])


if __name__ == "__main__":
    main()
