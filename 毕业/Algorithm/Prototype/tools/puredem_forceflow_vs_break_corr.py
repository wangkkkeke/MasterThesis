#!/usr/bin/env python3
"""
Unified forceflow-vs-firstbreak correlation (read-only).

Valid band_reclass cases only:
  eta 0.25/0.50 (seed19) + eta 0.35 (seeds 19-23)
Ask: is shoulder forceflow peak an effective predictor of first-break |y|/Rd?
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

# (label, eta_B, BAND_HALF, dirname) — true band_reclass OUTs only
CASES = [
    ("e025_s19", 0.25, 0.0125, "BR2_BPM_L3XBC_PUREDEM_Rbase_band025_s20260819u"),
    ("e035_s19", 0.35, 0.0175, "BR2_BPM_L3XBC_PUREDEM_Rbase_band035_s20260819u"),
    ("e035_s20", 0.35, 0.0175, "BR2_BPM_L3XBC_PUREDEM_Rbase_band035_s20260820u"),
    ("e035_s21", 0.35, 0.0175, "BR2_BPM_L3XBC_PUREDEM_Rbase_band035_s20260821u"),
    ("e035_s22", 0.35, 0.0175, "BR2_BPM_L3XBC_PUREDEM_Rbase_band035_s20260822u"),
    ("e035_s23", 0.35, 0.0175, "BR2_BPM_L3XBC_PUREDEM_Rbase_band035_s20260823u"),
    ("e050_s19", 0.50, 0.0250, "BR2_BPM_L3XBC_PUREDEM_Rbase_band050_s20260819u"),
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


def load_ff_bonds(bond_vtk: Path, band_half: float):
    pts, cells, cd, _ = parse_vtk_unstructured(bond_vtk)
    n = len(cells)
    ptype = cd.get("bond_pair_type", [0] * n)
    active = cd.get("bond_active", [1] * n)
    fns = cd.get("bond_fn", [0.0] * n)
    bids = cd.get("bond_id", list(range(n)))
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
        out.append(
            dict(
                bond_id=int(bids[k]),
                mx=mx,
                my=my,
                r=r,
                db=db,
                dbb=db_name(db),
                fn=fn,
                tensile=fn > 0.0,
            )
        )
    return out


def pick_bond_vtk(base: Path, step: int):
    p = base / "vtk" / f"Bond_step_{step:06d}.vtk"
    if p.is_file():
        return p
    avail = []
    for q in (base / "vtk").glob("Bond_step_*.vtk"):
        m = re.search(r"Bond_step_(\d+)\.vtk", q.name)
        if m and int(m.group(1)) <= step:
            avail.append(int(m.group(1)))
    if not avail:
        return None
    return base / "vtk" / f"Bond_step_{max(avail):06d}.vtk"


def spearman(xs, ys):
    """Spearman rho without scipy."""
    n = len(xs)
    if n < 3:
        return float("nan")

    def rank(a):
        order = sorted(range(n), key=lambda i: a[i])
        r = [0.0] * n
        i = 0
        while i < n:
            j = i
            while j + 1 < n and a[order[j + 1]] == a[order[i]]:
                j += 1
            avg = 0.5 * (i + j) + 1.0
            for k in range(i, j + 1):
                r[order[k]] = avg
            i = j + 1
        return r

    rx, ry = rank(xs), rank(ys)
    mx = sum(rx) / n
    my = sum(ry) / n
    num = sum((rx[i] - mx) * (ry[i] - my) for i in range(n))
    denx = math.sqrt(sum((rx[i] - mx) ** 2 for i in range(n)))
    deny = math.sqrt(sum((ry[i] - my) ** 2 for i in range(n)))
    if denx < 1e-18 or deny < 1e-18:
        return float("nan")
    return num / (denx * deny)


def pearson(xs, ys):
    n = len(xs)
    if n < 3:
        return float("nan")
    mx = sum(xs) / n
    my = sum(ys) / n
    num = sum((xs[i] - mx) * (ys[i] - my) for i in range(n))
    denx = math.sqrt(sum((xs[i] - mx) ** 2 for i in range(n)))
    deny = math.sqrt(sum((ys[i] - my) ** 2 for i in range(n)))
    if denx < 1e-18 or deny < 1e-18:
        return float("nan")
    return num / (denx * deny)


def analyze(label, eta, band, dirname):
    base = ROOT / "Result" / dirname
    brk_p = base / "monitor" / "ff_break_at_time.csv"
    if not brk_p.is_file():
        return None
    with open(brk_p, newline="", encoding="utf-8") as f:
        brk = list(csv.DictReader(f))[0]
    step = int(float(brk["step"]))
    bid = int(float(brk["bond"]))
    bx = float(brk["x"])
    by = float(brk["y"])
    br = math.hypot(bx, by)
    Y = abs(float(brk["y_over_Rd"])) if "y_over_Rd" in brk else abs(by) / RD
    D_core = br / RD

    bond_p = pick_bond_vtk(base, step)
    if bond_p is None:
        return None
    bonds = load_ff_bonds(bond_p, band)
    if not bonds:
        return None

    # strata sums
    pos = defaultdict(float)
    neg = defaultdict(float)
    for b in bonds:
        if b["tensile"]:
            pos[b["dbb"]] += b["fn"]
        else:
            neg[b["dbb"]] += b["fn"]
    f_sh = pos["20_40"]
    f_1020 = pos["10_20"]
    f_core = pos["40_60"] + pos["60p"]
    sneg = abs(neg["10_20"])
    S = f_sh / f_core if f_core > 1e-18 else float("nan")
    T = f_sh / sneg if sneg > 1e-18 else float("nan")
    # peak location among tensile bonds: max local SigmaFn+ by db bin center
    peak_bin = max(DB_BINS, key=lambda t: pos[t[0]])[0]
    # spatial peak of tensile Fn: bond with max Fn>0 (utilization hotspot proxy)
    tens = [b for b in bonds if b["tensile"]]
    if not tens:
        return None
    bmax = max(tens, key=lambda b: b["fn"])
    r_peak = bmax["r"]
    # also bin-centroid peak for SigmaFn+
    bin_cent_db = {
        "00_05": 0.025,
        "05_10": 0.075,
        "10_20": 0.15,
        "20_40": 0.30,
        "40_60": 0.50,
        "60p": 0.80,
    }
    r_sigma = RD * (1.0 - bin_cent_db[peak_bin])
    D_peak_bond = abs(br - r_peak) / RD
    D_peak_bin = abs(br - r_sigma) / RD
    # shoulder vs core peak magnitudes
    P = f_sh / f_core if f_core > 1e-18 else float("nan")

    # locate break bond in snap if present
    brk_in = next((b for b in bonds if b["bond_id"] == bid), None)
    util_at_break = (brk_in["fn"] / 500.0) if brk_in else float("nan")

    return dict(
        label=label,
        eta=eta,
        step=step,
        Y=Y,
        D_core=D_core,
        S=S,
        T=T,
        P=P,
        peak_bin=peak_bin,
        r_break=br,
        r_peak_bond=r_peak,
        r_peak_bin=r_sigma,
        D_peak=D_peak_bond,
        D_peak_bin=D_peak_bin,
        F_sh=f_sh,
        F_core=f_core,
        util_break=util_at_break,
    )


def fmt(v, w=8):
    if v != v:
        return f"{'nan':>{w}}"
    return f"{v:{w}.3f}"


def main():
    rows = []
    print("=== Forceflow vs first-break table (valid band_reclass cases) ===\n")
    print(
        f"{'case':<10} {'eta':>4} {'Y':>6} {'peak':>6} {'S':>7} {'T':>7} {'P':>7} "
        f"{'D_peak':>7} {'D_bin':>7} {'D_core':>7}"
    )
    for label, eta, band, d in CASES:
        r = analyze(label, eta, band, d)
        if not r:
            print(f"{label:<10} MISSING")
            continue
        rows.append(r)
        print(
            f"{r['label']:<10} {r['eta']:4.2f} {r['Y']:6.3f} {r['peak_bin']:>6} "
            f"{fmt(r['S'],7)} {fmt(r['T'],7)} {fmt(r['P'],7)} "
            f"{fmt(r['D_peak'],7)} {fmt(r['D_peak_bin'],7)} {fmt(r['D_core'],7)}"
        )

    if len(rows) < 3:
        print("\n insufficient cases")
        return

    Y = [r["Y"] for r in rows]
    print("\n=== Correlation with Y = |first_break_y|/Rd ===")
    for name, key in [("S", "S"), ("T", "T"), ("P", "P"), ("D_peak", "D_peak"),
                      ("D_peak_bin", "D_peak_bin"), ("D_core", "D_core")]:
        xs = [r[key] for r in rows]
        # drop nan pairs
        pairs = [(xs[i], Y[i]) for i in range(len(rows)) if xs[i] == xs[i] and Y[i] == Y[i]]
        if len(pairs) < 3:
            print(f"  {name}: n<{3}")
            continue
        xx = [p[0] for p in pairs]
        yy = [p[1] for p in pairs]
        sp = spearman(xx, yy)
        pe = pearson(xx, yy)
        print(f"  {name:>10}: Spearman={sp:+.3f}  Pearson={pe:+.3f}  n={len(pairs)}")

    # D_peak distribution
    dps = [r["D_peak"] for r in rows]
    mean_dp = sum(dps) / len(dps)
    print(f"\n=== Spatial mismatch forceflow peak vs break ===")
    print(f"  mean D_peak (break vs max-Fn tensile bond) = {mean_dp:.3f} Rd")
    print(f"  mean D_peak_bin (break vs SigmaFn+ bin center) = "
          f"{sum(r['D_peak_bin'] for r in rows)/len(rows):.3f} Rd")
    n_far = sum(1 for d in dps if d > 0.25)
    print(f"  cases with D_peak > 0.25 Rd: {n_far}/{len(rows)}")

    # qualitative: does lower S/T associate with lower Y?
    print("\n=== Verdict ===")
    sp_S = spearman([r["S"] for r in rows], Y)
    sp_T = spearman([r["T"] for r in rows], Y)
    abs_S = abs(sp_S) if sp_S == sp_S else 0.0
    abs_T = abs(sp_T) if sp_T == sp_T else 0.0

    print(
        f"  Spearman(Y,S)={sp_S:+.2f}, Spearman(Y,T)={sp_T:+.2f}; "
        f"mean D_peak={mean_dp:.2f} Rd; D_peak>0.25 in {n_far}/{len(rows)}."
    )
    if abs_T >= 0.5 and sp_T < 0:
        print(
            "  T anticorrelates with Y: cases with weaker shoulder C->T "
            "(low T) still often break polar; stronger T can coexist with "
            "more-central breaks (e.g. s22). "
            "Shoulder forceflow peak is NOT a reliable positive predictor "
            "of first-break location — abandon "
            "'kill shoulder peak = fix BR2 first-break'."
        )
    elif abs_T >= 0.5 and sp_T > 0:
        print(
            "  Higher shoulder T tends to higher Y (polar break). "
            "Width/forceflow remains relevant via a joint metric, "
            "but check D_peak for scale mismatch."
        )
    elif abs_S < 0.40 and abs_T < 0.40:
        print(
            "  S/T are WEAK predictors of Y. Forceflow peak and first-break "
            "are different-scale phenomena; seek local break indicators next."
        )
    else:
        print(
            "  Partial coupling only. Do not equate mid-scale shoulder "
            "SigmaFn+ peak with the discrete first-break site."
        )


if __name__ == "__main__":
    main()
