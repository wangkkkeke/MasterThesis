#!/usr/bin/env python3
"""
eta_B=0.35 multi-seed mechanism check (read-only).
Ask: does 20-40 de-peak / T drop / peak inward hold across seeds?
Also contrasts each seed vs eta_B=0.25 (band_reclass) when available.
"""
from __future__ import annotations

import csv
import math
import re
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RD = 0.05
BAND035 = 0.0175
BAND025 = 0.0125
FF_TYPE = 2

SEEDS = [
    ("s19", "20260819u"),
    ("s20", "20260820u"),
    ("s21", "20260821u"),
    ("s22", "20260822u"),
    ("s23", "20260823u"),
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
        out.append(dict(dbb=db_name(db), fn=float(fns[k])))
    return out


def strata(bonds):
    raw = defaultdict(lambda: dict(pos=0.0, neg=0.0))
    for b in bonds:
        if b["fn"] > 0:
            raw[b["dbb"]]["pos"] += b["fn"]
        else:
            raw[b["dbb"]]["neg"] += b["fn"]
    out = {}
    for name, _, _ in DB_BINS:
        s = raw.get(name, dict(pos=0.0, neg=0.0))
        out[name] = dict(sumFn_pos=s["pos"], sumFn_neg=s["neg"])
    return out


def metrics(dirname: str, band: float):
    base = ROOT / "Result" / dirname
    brk_p = base / "monitor" / "ff_break_at_time.csv"
    if not brk_p.is_file():
        return None
    with open(brk_p, newline="", encoding="utf-8") as f:
        brk = list(csv.DictReader(f))[0]
    step = int(float(brk["step"]))
    yf = abs(float(brk["y_over_Rd"])) if "y_over_Rd" in brk else abs(float(brk["y"]) / RD)
    bond_p = base / "vtk" / f"Bond_step_{step:06d}.vtk"
    if not bond_p.is_file():
        avail = []
        for q in (base / "vtk").glob("Bond_step_*.vtk"):
            m = re.search(r"Bond_step_(\d+)\.vtk", q.name)
            if m and int(m.group(1)) <= step:
                avail.append(int(m.group(1)))
        if not avail:
            return None
        bond_p = base / "vtk" / f"Bond_step_{max(avail):06d}.vtk"
    st = strata(load_bonds(bond_p, band))
    f10 = st["10_20"]["sumFn_pos"]
    f20 = st["20_40"]["sumFn_pos"]
    f_core = st["40_60"]["sumFn_pos"] + st["60p"]["sumFn_pos"]
    sneg = abs(st["10_20"]["sumFn_neg"])
    T = f20 / sneg if sneg > 1e-18 else float("nan")
    peak = max([(n, st[n]["sumFn_pos"]) for n, _, _ in DB_BINS], key=lambda t: t[1])[0]
    peak_inward = peak in ("40_60", "60p")
    sh_local = f20 >= f10 and f20 >= st["40_60"]["sumFn_pos"]
    # mechanism flags relative to "bad" 0.25 pattern
    ok_T = T == T and T < 0.18
    ok_peak = peak != "20_40" or not sh_local
    ok_cs = (f_core / f20) > 1.5 if f20 > 1e-18 else False
    topo = base / "report" / "puredem_band_topo.csv"
    n_free = None
    if topo.is_file():
        with open(topo, newline="", encoding="utf-8") as f:
            tr = list(csv.DictReader(f))[0]
            n_free = int(float(tr["N_free"]))
    return dict(
        step=step,
        yf=yf,
        F_sh=f20,
        F_1020=f10,
        F_core=f_core,
        T=T,
        peak=peak,
        peak_inward=peak_inward,
        sh_local=sh_local,
        ratio_cs=f_core / f20 if f20 > 1e-18 else float("nan"),
        ok_T=ok_T,
        ok_peak=ok_peak,
        ok_cs=ok_cs,
        n_free=n_free,
        mech=sum([ok_T, ok_peak, ok_cs]),
    )


def fmt(v, w=9):
    if v != v:
        return f"{'nan':>{w}}"
    return f"{v:{w}.3e}"


def main():
    print("=== eta_B=0.35 multi-seed mechanism check ===\n")
    print(
        f"{'seed':>4} {'peak':>7} {'T':>9} {'F_sh':>9} {'c/sh':>9} "
        f"{'|y|/Rd':>8} {'Nfree':>6}  mech(T/peak/cs)"
    )
    rows35 = []
    for lab, seed in SEEDS:
        d = f"BR2_BPM_L3XBC_PUREDEM_Rbase_band035_s{seed}"
        m = metrics(d, BAND035)
        if not m:
            print(f"{lab:>4} MISSING {d}")
            continue
        rows35.append((lab, m))
        print(
            f"{lab:>4} {m['peak']:>7} {fmt(m['T'])} {fmt(m['F_sh'])} "
            f"{fmt(m['ratio_cs'])} {m['yf']:8.3f} "
            f"{str(m['n_free'] if m['n_free'] is not None else '—'):>6}  "
            f"{m['mech']}/3  T={m['ok_T']} peak={m['ok_peak']} cs={m['ok_cs']}"
        )

    # optional contrast vs eta0.25 same seed when present
    print("\n=== vs eta_B=0.25 (same seed, if present) ===")
    for lab, seed in SEEDS:
        d25 = f"BR2_BPM_L3XBC_PUREDEM_Rbase_band025_s{seed}"
        d35 = f"BR2_BPM_L3XBC_PUREDEM_Rbase_band035_s{seed}"
        # seed19 band025 exists; other seeds may only have legacy PUREDEM
        m25 = metrics(d25, BAND025)
        if m25 is None and seed == "20260819u":
            m25 = metrics("BR2_BPM_L3XBC_PUREDEM", BAND025)
        m35 = metrics(d35, BAND035)
        if not m35:
            continue
        if not m25:
            print(f"  {lab}: no eta0.25 counterpart")
            continue
        dT = m35["T"] - m25["T"] if m35["T"] == m35["T"] and m25["T"] == m25["T"] else float("nan")
        print(
            f"  {lab}: peak {m25['peak']}->{m35['peak']}  "
            f"T {m25['T']:.3f}->{m35['T']:.3f} (dT={dT:+.3f})  "
            f"|y|/Rd {m25['yf']:.3f}->{m35['yf']:.3f}"
        )

    print("\n=== Vote (eta0.35 only) ===")
    if not rows35:
        print("  no data")
        return
    n = len(rows35)
    n_Tin = sum(1 for _, m in rows35 if m["ok_T"])
    n_peak = sum(1 for _, m in rows35 if m["ok_peak"])
    n_inw = sum(1 for _, m in rows35 if m["peak_inward"])
    n_cs = sum(1 for _, m in rows35 if m["ok_cs"])
    n_mech2 = sum(1 for _, m in rows35 if m["mech"] >= 2)
    mean_T = sum(m["T"] for _, m in rows35 if m["T"] == m["T"]) / n
    mean_yf = sum(m["yf"] for _, m in rows35) / n
    print(f"  T<0.18:           {n_Tin}/{n}")
    print(f"  peak not 20_40-local: {n_peak}/{n}")
    print(f"  peak in 40_60/60p: {n_inw}/{n}")
    print(f"  c/sh > 1.5:       {n_cs}/{n}")
    print(f"  mech>=2/3:        {n_mech2}/{n}")
    print(f"  mean T={mean_T:.3f}  mean |y|/Rd={mean_yf:.3f}")
    if n_mech2 >= max(3, (n + 1) // 2) and n_Tin >= max(3, (n + 1) // 2):
        print(
            "  VERDICT: eta_B=0.35 is a stable corridor-width mechanism window "
            "across seeds (force-flow), not a single-seed accident."
        )
    elif n_mech2 <= 1:
        print(
            "  VERDICT: eta_B=0.35 looks realization-specific; do not freeze as window."
        )
    else:
        print(
            "  VERDICT: mixed — partial mechanism stability; inspect per-seed table."
        )
    print(
        "  Note: first-break centrality is NOT required for this mechanism freeze."
    )


if __name__ == "__main__":
    main()
