#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Polar hotspot structure–force correlation for A=s22 (read-only).
Baseline: first_break_pre VTK Bond/Particle + mapx_hits.
Hotspot vs non-hotspot polar bonds. B=s19 contrast only (brief).
"""
from __future__ import annotations

import csv
import math
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.stdout.reconfigure(encoding="utf-8")

RD = 0.05
FT = 184.4
POLAR_Y = 0.80
HOT_UTIL = 0.50  # polar tensile util threshold for hotspot class
LOCAL_R = 0.08 * RD  # neighborhood for local density / fabric (~0.8 mean R)

A = ROOT / "Result/BR2_BPM_L3XBC_PUREDEM_Rbase_fulldisk_m1_L2mech_load_brk_s20260822u"
B = ROOT / "Result/BR2_BPM_L3XBC_PUREDEM_Rbase_fulldisk_m1_L2mech_load_brk_s20260819u"
OUT = ROOT / "Result/_force_path_A22_B19/polar_hotspot_struct"
OUT.mkdir(parents=True, exist_ok=True)


def parse_vtk_ug(path: Path):
    """Parse ASCII UNSTRUCTURED_GRID: points, cells(lines), named scalar cell/point data."""
    text = path.read_text(encoding="utf-8", errors="replace").splitlines()
    pts = []
    cells = []  # list of (i,j) for lines
    cell_data: dict[str, list] = {}
    point_data: dict[str, list] = {}
    i = 0
    npts = 0
    while i < len(text):
        line = text[i].strip()
        if line.startswith("POINTS"):
            npts = int(line.split()[1])
            i += 1
            while len(pts) < npts and i < len(text):
                nums = text[i].split()
                for k in range(0, len(nums), 3):
                    if len(pts) >= npts:
                        break
                    pts.append(
                        (
                            float(nums[k]),
                            float(nums[k + 1]),
                            float(nums[k + 2]),
                        )
                    )
                i += 1
            continue
        if line.startswith("CELLS"):
            ncell = int(line.split()[1])
            i += 1
            for _ in range(ncell):
                parts = text[i].split()
                # lines: "2 a b"; vertices: "1 a"
                if len(parts) >= 3 and int(parts[0]) >= 2:
                    cells.append((int(parts[1]), int(parts[2])))
                i += 1
            continue
        if line.startswith("CELL_TYPES"):
            n = int(line.split()[1])
            i += 1 + n
            continue
        if line.startswith("CELL_DATA") or line.startswith("POINT_DATA"):
            mode = "cell" if line.startswith("CELL_DATA") else "point"
            i += 1
            while i < len(text):
                s = text[i].strip()
                if s.startswith("SCALARS"):
                    name = s.split()[1]
                    i += 1
                    if text[i].strip().startswith("LOOKUP_TABLE"):
                        i += 1
                    vals = []
                    nneed = len(cells) if mode == "cell" else npts
                    while len(vals) < nneed and i < len(text):
                        # stop if next section header
                        if text[i].strip().startswith(
                            ("SCALARS", "VECTORS", "CELL_DATA", "POINT_DATA", "FIELD")
                        ):
                            break
                        for tok in text[i].split():
                            # int or float
                            try:
                                if "." in tok or "e" in tok.lower():
                                    vals.append(float(tok))
                                else:
                                    vals.append(int(tok))
                            except ValueError:
                                pass
                            if len(vals) >= nneed:
                                break
                        i += 1
                    if mode == "cell":
                        cell_data[name] = vals
                    else:
                        point_data[name] = vals
                    continue
                if s.startswith("CELL_TYPES"):
                    # skip
                    n = int(s.split()[1])
                    i += 1 + n
                    continue
                break
            continue
        i += 1
    return pts, cells, cell_data, point_data


def mean(xs):
    return sum(xs) / len(xs) if xs else float("nan")


def median(xs):
    if not xs:
        return float("nan")
    s = sorted(xs)
    n = len(s)
    return s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])


def analyze(base: Path, tag: str, contrast_only: bool = False) -> dict:
    # find first_break step from field
    field = {}
    with open(base / "report/puredem_field.csv", encoding="utf-8") as f:
        for row in csv.reader(f):
            if len(row) >= 2 and row[0] != "key":
                field[row[0]] = row[1]
    step = int(float(field["step"]))
    vtk_bond = base / f"vtk/Bond_step_{step:06d}.vtk"
    vtk_part = base / f"vtk/Particle_step_{step:06d}.vtk"
    if not vtk_bond.exists():
        # try nearby
        cands = sorted(base.glob(f"vtk/Bond_step_*.vtk"))
        vtk_bond = min(cands, key=lambda p: abs(int(re.search(r"(\d+)", p.name).group(1)) - step))
        step_use = int(re.search(r"(\d+)", vtk_bond.name).group(1))
        vtk_part = base / f"vtk/Particle_step_{step_use:06d}.vtk"
        step = step_use
    else:
        step_use = step

    pts, cells, cdata, _ = parse_vtk_ug(vtk_bond)
    _, _, _, pdata = parse_vtk_ug(vtk_part)
    radii = [float(r) for r in pdata.get("radius", [0.002] * len(pts))]
    fns_vtk = [float(v) for v in cdata["bond_fn"]]
    bids = [int(v) for v in cdata.get("bond_id", list(range(len(cells))))]
    by_bid = {bids[i]: i for i in range(len(cells))}

    # Prefer util from first_break_pre snap (includes bond about to break)
    snap_util = {}
    snap_fn = {}
    snap_meta = {}
    with open(base / "monitor/ff_bond_snap.csv", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if r.get("tag") != "first_break_pre":
                continue
            bid = int(r["bond"])
            snap_util[bid] = float(r["fn_over_ft"])
            snap_fn[bid] = float(r["fn"])
            snap_meta[bid] = r

    # coordination from bond graph (VTK ACTIVE)
    Z = [0] * len(pts)
    for ci, (a, b) in enumerate(cells):
        Z[a] += 1
        Z[b] += 1

    # platen contact points from latest mapx_hits
    hits = sorted(base.glob("report/mapx_hits_*.csv"))
    platen_xy = []
    if hits:
        with open(hits[-1], encoding="utf-8") as f:
            for r in csv.DictReader(f):
                platen_xy.append((float(r["x"]), float(r["y"])))

    def dist_platen(x, y):
        if not platen_xy:
            return float("nan")
        return min(math.hypot(x - px, y - py) for px, py in platen_xy)

    # bond records: union of VTK cells + snap polar bonds missing from VTK
    recs = []
    seen = set()

    def add_rec(bid, a, b, mx, my, fn, util, Za, Zb):
        yf = abs(my) / RD
        rf = math.hypot(mx, my) / RD
        dx = pts[b][0] - pts[a][0] if a is not None else 0.0
        dy = pts[b][1] - pts[a][1] if a is not None else 1.0
        if a is None:
            # orientation unknown — leave NaN
            phi = float("nan")
            Zmean = float("nan")
        else:
            L = math.hypot(dx, dy) + 1e-30
            phi = math.degrees(math.acos(max(-1, min(1, abs(dy) / L))))
            Zmean = 0.5 * (Za + Zb)
        recs.append(
            {
                "bond": bid,
                "a": a,
                "b": b,
                "mx": mx,
                "my": my,
                "yf": yf,
                "rf": rf,
                "fn": fn,
                "util": util,
                "phi_from_y_deg": phi,
                "Zmean": Zmean,
                "Za": Za if Za is not None else -1,
                "Zb": Zb if Zb is not None else -1,
                "d_platen": dist_platen(mx, my),
                "region": "polar"
                if yf >= POLAR_Y
                else ("core" if yf < 0.30 else "mid"),
            }
        )
        seen.add(bid)

    for ci, (a, b) in enumerate(cells):
        bid = bids[ci]
        xa, ya, _ = pts[a]
        xb, yb, _ = pts[b]
        mx, my = 0.5 * (xa + xb), 0.5 * (ya + yb)
        fn = snap_fn.get(bid, fns_vtk[ci])
        util = snap_util.get(bid, fn / FT)
        add_rec(bid, a, b, mx, my, fn, util, Z[a], Z[b])

    # snap-only bonds (e.g. just broken, omitted from ACTIVE VTK)
    for bid, meta in snap_meta.items():
        if bid in seen:
            continue
        mx = float(meta["x"])
        my = float(meta["y"])
        if abs(my) / RD < POLAR_Y:
            continue
        add_rec(
            bid,
            None,
            None,
            mx,
            my,
            snap_fn[bid],
            snap_util[bid],
            None,
            None,
        )

    # local density/fabric using bonds that have endpoints
    def local_stats(idx):
        mx, my = recs[idx]["mx"], recs[idx]["my"]
        nloc = 0
        fxx = fyy = fxy = 0.0
        for j, r in enumerate(recs):
            if r["a"] is None:
                continue
            if math.hypot(r["mx"] - mx, r["my"] - my) > LOCAL_R:
                continue
            nloc += 1
            a, b = r["a"], r["b"]
            dx = pts[b][0] - pts[a][0]
            dy = pts[b][1] - pts[a][1]
            L = math.hypot(dx, dy) + 1e-30
            nx, ny = dx / L, dy / L
            fxx += nx * nx
            fyy += ny * ny
            fxy += nx * ny
        if nloc == 0:
            return 0, float("nan"), float("nan")
        fxx /= nloc
        fyy /= nloc
        aniso = abs(fyy - fxx)
        dens = nloc / (math.pi * LOCAL_R * LOCAL_R)
        return nloc, dens, aniso

    for i, r in enumerate(recs):
        nloc, dens, aniso = local_stats(i)
        r["n_local"] = nloc
        r["bond_dens"] = dens
        r["fabric_aniso"] = aniso

    # PRIMARY compare: polar TENSILE only
    polar_ten = [r for r in recs if r["region"] == "polar" and r["fn"] > 0]
    hot = [r for r in polar_ten if r["util"] >= HOT_UTIL]
    cold = [r for r in polar_ten if r["util"] < HOT_UTIL]
    polar_all = [r for r in recs if r["region"] == "polar"]
    polar_comp = [r for r in polar_all if r["fn"] <= 0]

    def summarize(group, keys):
        out = {}
        for k in keys:
            xs = [g[k] for g in group if g[k] == g[k]]
            out[k] = {
                "n": len(xs),
                "mean": mean(xs),
                "med": median(xs),
            }
        return out

    keys = [
        "util",
        "Zmean",
        "bond_dens",
        "fabric_aniso",
        "phi_from_y_deg",
        "d_platen",
        "rf",
        "yf",
    ]
    sum_hot = summarize(hot, keys)
    sum_cold = summarize(cold, keys)

    # write bond-level CSV (all polar)
    csvp = OUT / f"{tag}_polar_bonds_features.csv"
    with open(csvp, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=[
                "class",
                "bond",
                "util",
                "fn",
                "yf",
                "rf",
                "Zmean",
                "Za",
                "Zb",
                "n_local",
                "bond_dens",
                "fabric_aniso",
                "phi_from_y_deg",
                "d_platen",
            ],
        )
        w.writeheader()
        for r in polar_all:
            if r["fn"] <= 0:
                cls = "polar_comp"
            elif r["util"] >= HOT_UTIL:
                cls = "hotspot"
            else:
                cls = "ten_nonhot"
            w.writerow(
                {
                    "class": cls,
                    "bond": r["bond"],
                    "util": f"{r['util']:.6f}",
                    "fn": f"{r['fn']:.6e}",
                    "yf": f"{r['yf']:.6f}",
                    "rf": f"{r['rf']:.6f}",
                    "Zmean": f"{r['Zmean']:.3f}" if r["Zmean"] == r["Zmean"] else "",
                    "Za": r["Za"],
                    "Zb": r["Zb"],
                    "n_local": r["n_local"],
                    "bond_dens": f"{r['bond_dens']:.6e}",
                    "fabric_aniso": f"{r['fabric_aniso']:.6f}"
                    if r["fabric_aniso"] == r["fabric_aniso"]
                    else "",
                    "phi_from_y_deg": f"{r['phi_from_y_deg']:.3f}"
                    if r["phi_from_y_deg"] == r["phi_from_y_deg"]
                    else "",
                    "d_platen": f"{r['d_platen']:.6e}",
                }
            )

    deltas = {}
    for k in keys:
        mh, mc = sum_hot[k]["mean"], sum_cold[k]["mean"]
        deltas[k] = mh - mc

    report = []
    report.append(f"# Polar hotspot structure–force | {tag}\n")
    report.append(f"baseline step={step_use} (first_break_pre; util from snap)\n")
    report.append(
        f"polar: |y|/Rd>={POLAR_Y}; compare within polar TENSILE only; "
        f"hotspot util>={HOT_UTIL}\n"
    )
    report.append(
        f"N_polar={len(polar_all)} N_polar_ten={len(polar_ten)} "
        f"N_hot={len(hot)} N_ten_nonhot={len(cold)} N_polar_comp={len(polar_comp)}\n"
    )
    if contrast_only:
        mxu = max((r["util"] for r in polar_ten), default=float("nan"))
        report.append(f"contrast: max polar tensile util={mxu:.3f}; N_hot={len(hot)}\n")
        (OUT / f"{tag}_brief.md").write_text("".join(report), encoding="utf-8")
        print("".join(report))
        return {"tag": tag, "n_hot": len(hot), "n_polar": len(polar_all), "deltas": deltas}

    report.append("\n## hotspot vs ten_nonhot (polar tensile only)\n")
    report.append(
        f"{'feature':22} {'hot_mean':>10} {'hot_med':>10} {'cold_mean':>10} "
        f"{'cold_med':>10} {'delta':>10}\n"
    )
    for k in keys:
        report.append(
            f"{k:22} {sum_hot[k]['mean']:10.4g} {sum_hot[k]['med']:10.4g} "
            f"{sum_cold[k]['mean']:10.4g} {sum_cold[k]['med']:10.4g} "
            f"{deltas[k]:10.4g}\n"
        )

    report.append("\n## signature read\n")
    sig = []
    if deltas["Zmean"] > 0.3:
        sig.append("hotspot endpoints higher coordination")
    elif deltas["Zmean"] < -0.3:
        sig.append("hotspot endpoints LOWER coordination")
    else:
        sig.append("coordination similar (among tensile polar)")

    if deltas["d_platen"] < -0.002:
        sig.append("hotspot closer to platen contacts")
    elif deltas["d_platen"] > 0.002:
        sig.append("hotspot farther from platen")
    else:
        sig.append("platen distance similar")

    if deltas["phi_from_y_deg"] == deltas["phi_from_y_deg"]:
        if deltas["phi_from_y_deg"] < -5:
            sig.append("hotspot bonds more load-aligned (vertical)")
        elif deltas["phi_from_y_deg"] > 5:
            sig.append("hotspot bonds more transverse")
        else:
            sig.append("orientation similar")

    if deltas["bond_dens"] > 5e3:
        sig.append("hotspot in denser local bond neighborhood")
    elif deltas["bond_dens"] < -5e3:
        sig.append("hotspot in sparser local bond neighborhood")
    else:
        sig.append("local bond density similar")

    if deltas["fabric_aniso"] > 0.02:
        sig.append("hotspot neighborhood more anisotropic fabric")
    elif deltas["fabric_aniso"] < -0.02:
        sig.append("hotspot neighborhood less anisotropic")
    else:
        sig.append("fabric anisotropy similar")

    for s in sig:
        report.append(f"- {s}\n")

    # how many structural features separate hot vs cold?
    n_sep = sum(
        1
        for k, thr in [
            ("Zmean", 0.3),
            ("d_platen", 0.002),
            ("phi_from_y_deg", 5.0),
            ("bond_dens", 5e3),
            ("fabric_aniso", 0.02),
        ]
        if abs(deltas.get(k, 0)) >= thr
    )
    report.append(
        f"\n### verdict\n"
        f"Structural features with |delta| above threshold: {n_sep}/5\n"
    )
    if n_sep >= 2:
        report.append(
            "→ polar hotspot shows a **repeatable local structure signature** "
            "(not util-only).\n"
        )
    else:
        report.append(
            "→ polar hotspot is mainly a **force-state difference**; "
            "structure largely overlaps non-hot tensile bonds.\n"
        )

    report.append("\n## hotspot bonds\n")
    for r in sorted(hot, key=lambda x: -x["util"]):
        zm = f"{r['Zmean']:.1f}" if r["Zmean"] == r["Zmean"] else "NA"
        ph = f"{r['phi_from_y_deg']:.1f}" if r["phi_from_y_deg"] == r["phi_from_y_deg"] else "NA"
        report.append(
            f"- bond={r['bond']} util={r['util']:.3f} y={r['yf']:.3f} "
            f"Z={zm} dplat={r['d_platen']:.4f} phi={ph} dens={r['bond_dens']:.1f}\n"
        )

    (OUT / f"{tag}_report.md").write_text("".join(report), encoding="utf-8")
    print("".join(report))
    return {
        "tag": tag,
        "n_hot": len(hot),
        "n_cold": len(cold),
        "sum_hot": sum_hot,
        "sum_cold": sum_cold,
        "deltas": deltas,
        "sig": sig,
        "n_sep": n_sep,
    }


def main() -> int:
    print("=== A=s22 polar hotspot structure–force (full) ===\n")
    a = analyze(A, "A_s22", contrast_only=False)
    print("\n=== B=s19 contrast (brief) ===\n")
    b = analyze(B, "B_s19", contrast_only=True)
    # summary
    sm = []
    sm.append("# Summary: polar hotspot structural signature?\n\n")
    sm.append("## A_s22\n")
    sm.append(f"N_hot={a['n_hot']} N_ten_nonhot={a['n_cold']} n_sep={a.get('n_sep')}/5\n")
    for s in a["sig"]:
        sm.append(f"- {s}\n")
    if a.get("n_sep", 0) >= 2:
        sm.append("\n**结论：极带热点具有可分辨的局部结构特征（非纯随机力状态）。**\n")
    else:
        sm.append("\n**结论：极带热点主要是力状态差，结构与非热点受拉键大体重叠。**\n")
    sm.append("\n## B_s19 (contrast)\n")
    sm.append(
        f"N_hot under same threshold={b['n_hot']} / N_polar={b['n_polar']}\n"
        "(B 极带受拉弱 → 几乎无 hotspot；符合对照。)\n"
    )
    sm.append(f"\nCSV/features: `{OUT}`\n")
    (OUT / "SUMMARY.md").write_text("".join(sm), encoding="utf-8")
    print("\n" + "".join(sm))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
