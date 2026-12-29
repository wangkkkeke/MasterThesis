#!/usr/bin/env python3
"""
Corridor width (eta_B=BAND_HALF/Rd) force-flow de-peak screen (read-only).

Gates (before first-break location):
  1) SigmaFn+(20-40) no longer above 10-20
  2) T(10-20->20-40) drops
  3) DEM SigmaFn+ peak moves toward Hondros ~0.13 or vanishes as local max
  4) core/shoulder SigmaFn+ ratio improves
"""
from __future__ import annotations

import csv
import math
import re
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RD = 0.05
FF_TYPE = 2

# eta_B, BAND_HALF, result dir (baseline reuses existing OUT)
CASES = [
    (0.25, 0.0125, "eta025", "BR2_BPM_L3XBC_PUREDEM_Rbase_band025_s20260819u"),
    (0.35, 0.0175, "eta035", "BR2_BPM_L3XBC_PUREDEM_Rbase_band035_s20260819u"),
    (0.50, 0.0250, "eta050", "BR2_BPM_L3XBC_PUREDEM_Rbase_band050_s20260819u"),
    (0.75, 0.0375, "eta075", "BR2_BPM_L3XBC_PUREDEM_Rbase_band075_s20260819u"),
]

DB_BINS = [
    ("00_05", 0.00, 0.05),
    ("05_10", 0.05, 0.10),
    ("10_20", 0.10, 0.20),
    ("20_40", 0.20, 0.40),
    ("40_60", 0.40, 0.60),
    ("60p", 0.60, 1.01),
]


def db_name(db):
    for name, lo, hi in DB_BINS:
        if lo <= db < hi:
            return name
    return "60p"


def parse_vtk_unstructured(path: Path):
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    pts, cells, cell_data, point_data = [], [], {}, {}
    i = 0
    while i < len(lines):
        line = lines[i].strip()
        if line.startswith("POINTS"):
            npts = int(line.split()[1])
            i += 1
            nums = []
            while len(pts) < npts:
                nums.extend(map(float, lines[i].split()))
                i += 1
                while len(nums) >= 3 and len(pts) < npts:
                    pts.append((nums.pop(0), nums.pop(0), nums.pop(0)))
            continue
        if line.startswith("CELLS"):
            ncells = int(line.split()[1])
            i += 1
            for _ in range(ncells):
                parts = list(map(int, lines[i].split()))
                cells.append(parts[1:])
                i += 1
            continue
        if line.startswith("CELL_DATA"):
            ncd = int(line.split()[1])
            i += 1
            while i < len(lines) and not lines[i].startswith("POINT_DATA"):
                ls = lines[i].strip()
                if ls.startswith("SCALARS") or ls.startswith("VECTORS"):
                    name = ls.split()[1]
                    ncomp = 3 if ls.startswith("VECTORS") else 1
                    if ls.startswith("SCALARS") and len(ls.split()) > 3:
                        ncomp = int(ls.split()[3])
                    i += 1
                    if lines[i].strip().startswith("LOOKUP_TABLE"):
                        i += 1
                    vals = []
                    need = ncd * ncomp
                    while len(vals) < need:
                        vals.extend(map(float, lines[i].split()))
                        i += 1
                    if ncomp == 1:
                        cell_data[name] = vals[:ncd]
                    else:
                        cell_data[name] = [
                            tuple(vals[k : k + ncomp])
                            for k in range(0, need, ncomp)
                        ][:ncd]
                    continue
                i += 1
            continue
        if line.startswith("POINT_DATA"):
            npd = int(line.split()[1])
            i += 1
            while i < len(lines):
                ls = lines[i].strip()
                if not ls:
                    i += 1
                    continue
                if ls.startswith("SCALARS") or ls.startswith("VECTORS"):
                    name = ls.split()[1]
                    ncomp = 3 if ls.startswith("VECTORS") else (
                        int(ls.split()[3]) if len(ls.split()) > 3 else 1
                    )
                    i += 1
                    if i < len(lines) and lines[i].strip().startswith("LOOKUP_TABLE"):
                        i += 1
                    vals = []
                    need = npd * ncomp
                    while len(vals) < need and i < len(lines):
                        vals.extend(map(float, lines[i].split()))
                        i += 1
                    if ncomp == 1:
                        point_data[name] = vals[:npd]
                    else:
                        point_data[name] = [
                            tuple(vals[k : k + ncomp])
                            for k in range(0, need, ncomp)
                        ][:npd]
                    continue
                i += 1
            break
        i += 1
    return pts, cells, cell_data, point_data


def load_bonds(bond_vtk: Path, band_half: float):
    pts, cells, cd, _ = parse_vtk_unstructured(bond_vtk)
    n = len(cells)
    ptype = cd.get("bond_pair_type", [0] * n)
    active = cd.get("bond_active", [1] * n)
    fns = cd.get("bond_fn", [0.0] * n)
    out = []
    for k in range(n):
        if int(ptype[k]) != FF_TYPE or int(active[k]) != 1:
            continue
        ids = cells[k]
        if len(ids) < 2:
            continue
        x0, y0, _ = pts[ids[0]]
        x1, y1, _ = pts[ids[1]]
        mx, my = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
        if abs(mx) > band_half:
            continue
        r = math.hypot(mx, my)
        db = max(0.0, (RD - r) / RD)
        fn = float(fns[k])
        out.append(dict(db=db, dbb=db_name(db), fn=fn))
    return out


def strata(bonds):
    raw = defaultdict(lambda: dict(pos=0.0, neg=0.0))
    for b in bonds:
        s = raw[b["dbb"]]
        if b["fn"] > 0:
            s["pos"] += b["fn"]
        else:
            s["neg"] += b["fn"]
    out = {}
    for name, _, _ in DB_BINS:
        s = raw.get(name, dict(pos=0.0, neg=0.0))
        out[name] = dict(sumFn_pos=s["pos"], sumFn_neg=s["neg"])
    return out


def load_break(base: Path):
    p = base / "monitor" / "ff_break_at_time.csv"
    if not p.is_file():
        return None
    with open(p, newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    return rows[0] if rows else None


def pick_bond(base: Path, step: int):
    p = base / "vtk" / f"Bond_step_{step:06d}.vtk"
    if p.is_file():
        return step, p
    avail = []
    for q in (base / "vtk").glob("Bond_step_*.vtk"):
        m = re.search(r"Bond_step_(\d+)\.vtk", q.name)
        if m and int(m.group(1)) <= step:
            avail.append(int(m.group(1)))
    if not avail:
        return None, None
    s = max(avail)
    return s, base / "vtk" / f"Bond_step_{s:06d}.vtk"


def analyze(eta, band, label, dirname):
    base = ROOT / "Result" / dirname
    if not base.is_dir():
        return dict(label=label, eta=eta, missing=True, reason="no dir")
    brk = load_break(base)
    if not brk:
        return dict(label=label, eta=eta, missing=True, reason="no break")
    step = int(float(brk["step"]))
    if "y_over_Rd" in brk and brk["y_over_Rd"] != "":
        yf = abs(float(brk["y_over_Rd"]))
    else:
        yf = abs(float(brk["y"]) / RD)
    vtk_step, bond_p = pick_bond(base, step)
    if bond_p is None:
        return dict(label=label, eta=eta, missing=True, reason="no vtk")
    st = strata(load_bonds(bond_p, band))
    f10 = st["10_20"]["sumFn_pos"]
    f20 = st["20_40"]["sumFn_pos"]
    f_core = st["40_60"]["sumFn_pos"] + st["60p"]["sumFn_pos"]
    sneg = abs(st["10_20"]["sumFn_neg"])
    T = f20 / sneg if sneg > 1e-18 else float("nan")
    peak = max(
        [(n, st[n]["sumFn_pos"]) for n, _, _ in DB_BINS],
        key=lambda t: t[1],
    )[0]
    sh_above_1020 = f20 > f10
    sh_local = f20 >= f10 and f20 >= st["40_60"]["sumFn_pos"]
    ratio_cs = f_core / f20 if f20 > 1e-18 else float("nan")
    # excess vs outer neighbor
    excess = (f20 - f10) / f10 if f10 > 1e-18 else float("nan")
    return dict(
        label=label,
        eta=eta,
        band=band,
        missing=False,
        step=step,
        vtk_step=vtk_step,
        yf=yf,
        F_shoulder=f20,
        F_1020=f10,
        F_core=f_core,
        T=T,
        peak=peak,
        sh_above_1020=sh_above_1020,
        sh_local=sh_local,
        ratio_cs=ratio_cs,
        excess=excess,
        st=st,
    )


def gate_line(r):
    if r.get("missing"):
        return "MISSING"
    g1 = not r["sh_above_1020"]  # SigmaFn+ 20-40 not above 10-20
    g2 = r["T"] == r["T"] and r["T"] < 0.20  # drop vs baseline ~0.275
    g3 = r["peak"] != "20_40" or not r["sh_local"]
    g4 = r["ratio_cs"] == r["ratio_cs"] and r["ratio_cs"] > 0.9
    return f"g1={g1} g2={g2} g3={g3} g4={g4} pass={sum([g1,g2,g3,g4])}/4"


def fmt(v, w=10):
    if v != v:
        return f"{'nan':>{w}}"
    return f"{v:{w}.3e}"


def main():
    rows = [analyze(e, b, lab, d) for e, b, lab, d in CASES]
    print("=== Corridor width force-flow screen (seed19 Rbase CS) ===\n")
    print(
        f"{'eta_B':>6} {'step':>6} {'peak':>7} {'F_sh':>10} {'F_1020':>10} "
        f"{'F_core':>10} {'T':>10} {'excess':>10} {'c/sh':>10} {'|y|/Rd':>8}  gates"
    )
    for r in rows:
        if r.get("missing"):
            print(f"{r['eta']:6.2f}  MISSING ({r.get('reason','')})")
            continue
        print(
            f"{r['eta']:6.2f} {r['step']:6d} {r['peak']:>7} "
            f"{fmt(r['F_shoulder'])} {fmt(r['F_1020'])} {fmt(r['F_core'])} "
            f"{fmt(r['T'])} {fmt(r['excess'])} {fmt(r['ratio_cs'])} "
            f"{r['yf']:8.3f}  {gate_line(r)}"
        )

    ok = [r for r in rows if not r.get("missing")]
    if len(ok) >= 2:
        print("\n=== Trend vs eta_B (baseline=first available) ===")
        base = ok[0]
        for r in ok[1:]:
            dT = r["T"] - base["T"] if r["T"] == r["T"] and base["T"] == base["T"] else float("nan")
            dEx = (
                r["excess"] - base["excess"]
                if r["excess"] == r["excess"] and base["excess"] == base["excess"]
                else float("nan")
            )
            print(
                f"  eta {base['eta']:.2f}->{r['eta']:.2f}: "
                f"dT={dT:+.3e}  d_excess={dEx:+.3e}  "
                f"peak {base['peak']}->{r['peak']}  "
                f"|y|/Rd {base['yf']:.3f}->{r['yf']:.3f}"
            )

    print("\n=== Gate legend ===")
    print("  g1: F_shoulder <= F_10_20")
    print("  g2: T(10_20->20_40) < 0.20")
    print("  g3: peak left 20_40 or not local max")
    print("  g4: F_core/F_shoulder > 0.9")
    print("  first_break |y|/Rd is reported only; not a gate.")


if __name__ == "__main__":
    main()
