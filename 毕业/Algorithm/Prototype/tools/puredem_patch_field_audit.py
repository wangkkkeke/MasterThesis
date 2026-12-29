#!/usr/bin/env python3
"""Field audit for ellipse patch V1 vs baseline strip (read-only)."""
from __future__ import annotations

import csv
import math
import re
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RD = 0.05
FT = 500.0
FF_TYPE = 2
ALPHA = 20.0 * math.pi / 180.0
AX = 0.50
AY = 0.75

PATCH_DIR = "BR2_BPM_L3XBC_PUREDEM_patch_v1_s20260819u"
BASE_DIR = "BR2_BPM_L3XBC_PUREDEM_Rbase_band025_s20260819u"

Y_BINS = [
    ("y00_20", 0.00, 0.20),
    ("y20_40", 0.20, 0.40),
    ("y40_60", 0.40, 0.60),
    ("y60_80", 0.60, 0.80),
    ("y80_100", 0.80, 1.01),
]
CORE_BINS = ("y00_20", "y20_40")
OUTER_BINS = ("y60_80", "y80_100")


def in_patch(x, y, ax=AX, ay=AY):
    nx = x / (ax * RD)
    ny = y / (ay * RD)
    return nx * nx + ny * ny <= 1.0 + 1e-12


def pct(xs, p):
    if not xs:
        return float("nan")
    s = sorted(xs)
    k = (len(s) - 1) * p
    i = int(math.floor(k))
    j = min(i + 1, len(s) - 1)
    w = k - i
    return s[i] * (1.0 - w) + s[j] * w


def bin_name(ay):
    for name, lo, hi in Y_BINS:
        if lo <= ay < hi:
            return name
    return Y_BINS[-1][0]


def hondros_on_diameter(P, y, alpha):
    R, tck = RD, 0.005
    if alpha < 1e-8:
        return P / (math.pi * R * tck), -3.0 * P / (math.pi * R * tck)
    eta = y / R
    eta2, eta4 = eta * eta, eta * eta * eta * eta
    if abs(1.0 - eta2) < 1e-10:
        return P / (math.pi * R * tck), -3.0 * P / (math.pi * R * tck)
    s2a = math.sin(2.0 * alpha)
    c2a = math.cos(2.0 * alpha)
    denom = 1.0 - 2.0 * eta2 * c2a + eta4
    term = (1.0 - eta2) * s2a / denom
    at = math.atan(((1.0 + eta2) / (1.0 - eta2)) * math.tan(alpha))
    pref = P / (math.pi * R * tck * alpha)
    return pref * (term + at), -pref * (term - at)


def theory_flat(n=401):
    bags = defaultdict(list)
    for i in range(n):
        y = -0.95 * RD + 1.90 * RD * i / (n - 1)
        sxx, _ = hondros_on_diameter(1.0, y, 1e-12)
        st = max(sxx, 0.0)
        bags[bin_name(abs(y) / RD)].append(st)
    raw = {k: sum(v) / len(v) for k, v in bags.items()}
    mx = max(raw.values())
    return {k: v / mx for k, v in raw.items()}


def parse_vtk(path):
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    pts, cells, cd = [], [], {}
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
                cells.append(list(map(int, lines[i].split()))[1:])
                i += 1
            continue
        if line.startswith("CELL_DATA"):
            ncd = int(line.split()[1])
            i += 1
            while i < len(lines):
                ls = lines[i].strip()
                if ls.startswith("SCALARS"):
                    name = ls.split()[1]
                    i += 1
                    if lines[i].strip().startswith("LOOKUP_TABLE"):
                        i += 1
                    vals = []
                    while len(vals) < ncd:
                        vals.extend(map(float, lines[i].split()))
                        i += 1
                    cd[name] = vals[:ncd]
                    continue
                i += 1
            break
        i += 1
    return pts, cells, cd


def load_audit_step(base):
    p = base / "report" / "puredem_field_audit.csv"
    if p.is_file():
        with open(p, newline="", encoding="utf-8") as f:
            return int(float(list(csv.DictReader(f))[0]["step"]))
    brk = base / "monitor" / "ff_break_at_time.csv"
    if brk.is_file():
        with open(brk, newline="", encoding="utf-8") as f:
            return int(float(list(csv.DictReader(f))[0]["step"])) - 1
    vtk = sorted((base / "vtk").glob("Bond_step_*.vtk"))
    if vtk:
        m = re.search(r"(\d+)\.vtk", vtk[-1].name)
        return int(m.group(1)) if m else None
    return None


def pick_vtk(base, step):
    if step is None:
        return None
    p = base / "vtk" / f"Bond_step_{step:06d}.vtk"
    return p if p.is_file() else None


def analyze_dir(dirname, use_ellipse):
    base = ROOT / "Result" / dirname
    step = load_audit_step(base)
    vtk = pick_vtk(base, step)
    if not vtk:
        return None
    pts, cells, cd = parse_vtk(vtk)
    fns = cd.get("bond_fn", [])
    ptype = cd.get("bond_pair_type", [])
    active = cd.get("bond_active", [])
    bonds = []
    for k, ids in enumerate(cells):
        if int(ptype[k]) != FF_TYPE or int(active[k]) != 1:
            continue
        x0, y0, _ = pts[ids[0]]
        x1, y1, _ = pts[ids[1]]
        mx, my = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
        if use_ellipse:
            if not in_patch(mx, my):
                continue
        else:
            if abs(mx) > 0.0125 + 1e-12:
                continue
        fn = float(fns[k])
        if fn <= 0:
            continue
        bonds.append(dict(ay=abs(my) / RD, ratio=fn / FT, top=my >= 0.0))
    if len(bonds) < 10:
        return None
    p95 = {n: pct([b["ratio"] for b in bonds if bin_name(b["ay"]) == n], 0.95)
           for n, _, _ in Y_BINS}
    mx = max((v for v in p95.values() if v == v), default=1.0)
    udem = {k: v / mx for k, v in p95.items()}
    core = max(p95[k] for k in CORE_BINS if p95[k] == p95[k])
    outer = max(p95[k] for k in OUTER_BINS if p95[k] == p95[k])
    R_co = core / outer if outer > 1e-12 else float("nan")
    c = [udem[k] for k in CORE_BINS if udem[k] == udem[k]]
    o = [udem[k] for k in OUTER_BINS if udem[k] == udem[k]]
    grad = sum(o) / len(o) - sum(c) / len(c) if c and o else float("nan")
    th = theory_flat()
    E = sum(abs(udem[k] - th[k]) / max(abs(th[k]), 1e-3) for k, _, _ in Y_BINS) / len(Y_BINS)
    top = [b for b in bonds if b["top"]]
    bot = [b for b in bonds if not b["top"]]
    pt = {n: pct([b["ratio"] for b in top if bin_name(b["ay"]) == n], 0.95)
          for n, _, _ in Y_BINS}
    pb = {n: pct([b["ratio"] for b in bot if bin_name(b["ay"]) == n], 0.95)
          for n, _, _ in Y_BINS}
    mir = []
    for n, _, _ in Y_BINS:
        a, b = pt[n], pb[n]
        if a != a or b != b:
            continue
        m = 0.5 * (a + b)
        if m > 1e-12:
            mir.append(abs(a - b) / m)
    mirror = sum(mir) / len(mir) if mir else float("nan")
    return dict(step=step, n=len(bonds), R_co=R_co, E_flat=E, grad=grad, mirror=mirror)


def main():
    th = theory_flat()
    print("=== Patch V1 field audit (primary gate: alpha->0 flat) ===\n")
    base = analyze_dir(BASE_DIR, use_ellipse=False)
    patch = analyze_dir(PATCH_DIR, use_ellipse=True)
    if not patch:
        print(f"MISSING patch result {PATCH_DIR}")
        return
    print(f"{'case':<12} {'step':>6} {'R_co':>7} {'E_flat':>7} {'grad':>7} {'mir':>6} {'nFF':>5}")
    if base:
        print(
            f"{'strip025':<12} {base['step']:6d} {base['R_co']:7.3f} "
            f"{base['E_flat']:7.3f} {base['grad']:7.3f} {base['mirror']:6.3f} "
            f"{base['n']:5d}"
        )
    print(
        f"{'patch_v1':<12} {patch['step']:6d} {patch['R_co']:7.3f} "
        f"{patch['E_flat']:7.3f} {patch['grad']:7.3f} {patch['mirror']:6.3f} "
        f"{patch['n']:5d}"
    )
    if base:
        print(
            f"\n  delta: dR_co={patch['R_co']-base['R_co']:+.3f} "
            f"dE={patch['E_flat']-base['E_flat']:+.3f} "
            f"dgrad={patch['grad']-base['grad']:+.3f} "
            f"dmir={patch['mirror']-base['mirror']:+.3f}"
        )
    print("\n=== Success gates (patch vs baseline) ===")
    ok = patch["R_co"] > 0.45 and patch["E_flat"] < 0.35
    if base:
        ok = ok and patch["R_co"] > base["R_co"] and patch["E_flat"] < base["E_flat"]
    print(f"  R_co↑ E_flat↓: {'PASS' if ok else 'FAIL'}")
    print("  (Y not judged this round)")


if __name__ == "__main__":
    main()
