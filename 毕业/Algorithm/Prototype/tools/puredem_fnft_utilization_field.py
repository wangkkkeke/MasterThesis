#!/usr/bin/env python3
"""
Global Fn/Ft utilization spatial field @ first_break_pre (read-only).

7 valid band_reclass cases: map all corridor FF bonds to (x/Rd,y/Rd);
report global max/P95/P99; spatial-bin max & P95; mirror-averaged field;
test whether high-utilization envelope stably sits off-center.
"""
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

CASES = [
    ("e025_s19", 0.25, 0.0125, "BR2_BPM_L3XBC_PUREDEM_Rbase_band025_s20260819u"),
    ("e035_s19", 0.35, 0.0175, "BR2_BPM_L3XBC_PUREDEM_Rbase_band035_s20260819u"),
    ("e035_s20", 0.35, 0.0175, "BR2_BPM_L3XBC_PUREDEM_Rbase_band035_s20260820u"),
    ("e035_s21", 0.35, 0.0175, "BR2_BPM_L3XBC_PUREDEM_Rbase_band035_s20260821u"),
    ("e035_s22", 0.35, 0.0175, "BR2_BPM_L3XBC_PUREDEM_Rbase_band035_s20260822u"),
    ("e035_s23", 0.35, 0.0175, "BR2_BPM_L3XBC_PUREDEM_Rbase_band035_s20260823u"),
    ("e050_s19", 0.50, 0.0250, "BR2_BPM_L3XBC_PUREDEM_Rbase_band050_s20260819u"),
]

# radial bins by |y|/Rd (loading axis) and by r/Rd
Y_BINS = [
    ("y00_20", 0.00, 0.20),  # core-ish
    ("y20_40", 0.20, 0.40),
    ("y40_60", 0.40, 0.60),
    ("y60_80", 0.60, 0.80),  # shoulder/outer
    ("y80_100", 0.80, 1.01),  # near plate
]
R_BINS = [
    ("r00_30", 0.00, 0.30),  # core
    ("r30_50", 0.30, 0.50),
    ("r50_70", 0.50, 0.70),
    ("r70_85", 0.70, 0.85),
    ("r85_100", 0.85, 1.01),
]


def pct(xs, p):
    if not xs:
        return float("nan")
    s = sorted(xs)
    k = (len(s) - 1) * p
    i = int(math.floor(k))
    j = min(i + 1, len(s) - 1)
    w = k - i
    return s[i] * (1.0 - w) + s[j] * w


def bin_name(val, bins):
    for name, lo, hi in bins:
        if lo <= val < hi:
            return name
    return bins[-1][0]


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


def load_break(base: Path):
    with open(base / "monitor" / "ff_break_at_time.csv", newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    return rows[0] if rows else None


def pick_pre_bond_vtk(base: Path, break_step: int):
    avail = []
    for q in (base / "vtk").glob("Bond_step_*.vtk"):
        m = re.search(r"Bond_step_(\d+)\.vtk", q.name)
        if m:
            avail.append(int(m.group(1)))
    pre = [s for s in avail if s < break_step]
    if pre:
        s = max(pre)
    else:
        cand = [x for x in avail if x <= break_step]
        s = max(cand) if cand else None
    if s is None:
        return None, None
    return s, base / "vtk" / f"Bond_step_{s:06d}.vtk"


def load_ff(path: Path, band: float):
    pts, cells, cd, _ = parse_vtk_unstructured(path)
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
        if abs(mx) > band + 1e-12:
            continue
        fn = float(fns[k])
        # utilization: tensile only for envelope; keep all for completeness
        ratio = fn / FT if FT > 0 else 0.0
        out.append(
            dict(
                x=mx / RD,
                y=my / RD,
                ax=abs(mx) / RD,
                ay=abs(my) / RD,
                r=math.hypot(mx, my) / RD,
                ratio=ratio,
                ten=fn > 0.0,
            )
        )
    return out


def field_stats(bonds):
    tens = [b["ratio"] for b in bonds if b["ten"]]
    allr = [b["ratio"] for b in bonds]
    return dict(
        n=len(bonds),
        n_ten=len(tens),
        max=max(tens) if tens else float("nan"),
        p99=pct(tens, 0.99) if tens else float("nan"),
        p95=pct(tens, 0.95) if tens else float("nan"),
        p50=pct(tens, 0.50) if tens else float("nan"),
        max_all=max(allr) if allr else float("nan"),
    )


def bin_stats(bonds, key, bins):
    bags = defaultdict(list)
    for b in bonds:
        if not b["ten"]:
            continue
        bags[bin_name(b[key], bins)].append(b["ratio"])
    out = {}
    for name, _, _ in bins:
        xs = bags.get(name, [])
        out[name] = dict(
            n=len(xs),
            mx=max(xs) if xs else float("nan"),
            p95=pct(xs, 0.95) if xs else float("nan"),
            p50=pct(xs, 0.50) if xs else float("nan"),
        )
    return out


def mirror_avg_grid(bonds, nx=21, ny=41):
    """
    Fold bonds by (abs(x), abs(y)) into quadrant, average tensile ratio
    onto a coarse grid; return peak cell location in folded coords.
    """
    # grid on [0, band_x_max] x [0, 1] in |x|/Rd, |y|/Rd — use full disk
    xs = [i / (nx - 1) * 0.75 for i in range(nx)]  # cover up to 0.75 Rd
    ys = [j / (ny - 1) for j in range(ny)]
    acc = [[[] for _ in range(nx)] for _ in range(ny)]
    for b in bonds:
        if not b["ten"]:
            continue
        ax, ay = b["ax"], b["ay"]
        if ax > xs[-1] or ay > ys[-1]:
            continue
        ix = min(range(nx), key=lambda i: abs(xs[i] - ax))
        iy = min(range(ny), key=lambda j: abs(ys[j] - ay))
        acc[iy][ix].append(b["ratio"])
    field = [[(sum(v) / len(v) if v else float("nan")) for v in row] for row in acc]
    # also p95 per cell if enough
    best = None
    for j in range(ny):
        for i in range(nx):
            v = field[j][i]
            if v != v:
                continue
            if best is None or v > best[0]:
                best = (v, xs[i], ys[j], len(acc[j][i]))
    return field, xs, ys, best


def envelope_zone(y_stats):
    """Which |y| bin has highest P95 among tensile."""
    best = None
    for name, st in y_stats.items():
        v = st["p95"]
        if v != v:
            continue
        if best is None or v > best[1]:
            best = (name, v)
    return best


def analyze(label, eta, band, dirname):
    base = ROOT / "Result" / dirname
    brk = load_break(base)
    if not brk:
        return None
    step = int(float(brk["step"]))
    Y = abs(float(brk["y_over_Rd"]))
    vtk_s, bond_p = pick_pre_bond_vtk(base, step)
    if bond_p is None:
        return None
    bonds = load_ff(bond_p, band)
    if not bonds:
        return None
    g = field_stats(bonds)
    by_y = bin_stats(bonds, "ay", Y_BINS)
    by_r = bin_stats(bonds, "r", R_BINS)
    _, _, _, mpeak = mirror_avg_grid(bonds)
    env_y = envelope_zone(by_y)
    env_r = envelope_zone(by_r)
    # core vs outer contrast
    core_p95 = by_y["y00_20"]["p95"]
    outer_p95 = max(
        (
            by_y[k]["p95"]
            for k in ("y60_80", "y80_100")
            if by_y[k]["p95"] == by_y[k]["p95"]
        ),
        default=float("nan"),
    )
    ratio_oc = (
        outer_p95 / core_p95
        if core_p95 == core_p95 and core_p95 > 1e-12 and outer_p95 == outer_p95
        else float("nan")
    )
    # location of global max tensile bond
    tens = [b for b in bonds if b["ten"]]
    bmax = max(tens, key=lambda b: b["ratio"]) if tens else None
    return dict(
        label=label,
        eta=eta,
        step=step,
        vtk_step=vtk_s,
        Y=Y,
        g=g,
        by_y=by_y,
        by_r=by_r,
        env_y=env_y,
        env_r=env_r,
        mpeak=mpeak,
        core_p95=core_p95,
        outer_p95=outer_p95,
        ratio_oc=ratio_oc,
        max_ay=bmax["ay"] if bmax else float("nan"),
        max_r=bmax["r"] if bmax else float("nan"),
        n_ff=len(bonds),
    )


def fmt(v, w=7):
    if v != v:
        return f"{'nan':>{w}}"
    return f"{v:{w}.3f}"


def main():
    rows = []
    print("=== Fn/Ft utilization field @ first_break_pre ===\n")
    for label, eta, band, d in CASES:
        r = analyze(label, eta, band, d)
        if not r:
            print(f"[{label}] MISSING")
            continue
        rows.append(r)
        print(
            f"[{r['label']}] eta={r['eta']:.2f} vtk={r['vtk_step']} nFF={r['n_ff']} "
            f"breakY={r['Y']:.3f}"
        )
        print(
            f"  global ten: max={r['g']['max']:.3f} P99={r['g']['p99']:.3f} "
            f"P95={r['g']['p95']:.3f} P50={r['g']['p50']:.3f}"
        )
        print(
            f"  max-bond at |y|/Rd={r['max_ay']:.3f} r/Rd={r['max_r']:.3f}"
        )
        print(
            f"  |y|-bin P95: "
            + " ".join(f"{k}={fmt(r['by_y'][k]['p95'])}" for k, _, _ in Y_BINS)
        )
        print(
            f"  |y|-bin max: "
            + " ".join(f"{k}={fmt(r['by_y'][k]['mx'])}" for k, _, _ in Y_BINS)
        )
        print(
            f"  r-bin P95: "
            + " ".join(f"{k}={fmt(r['by_r'][k]['p95'])}" for k, _, _ in R_BINS)
        )
        ey = r["env_y"]
        er = r["env_r"]
        print(
            f"  envelope P95: |y|->{ey[0] if ey else None}={fmt(ey[1]) if ey else 'nan'}; "
            f"r->{er[0] if er else None}={fmt(er[1]) if er else 'nan'}"
        )
        print(
            f"  outer/core P95 ratio={fmt(r['ratio_oc'])} "
            f"(outer=max(y60-80,y80-100), core=y00-20)"
        )
        if r["mpeak"]:
            print(
                f"  mirror-avg peak: ratio={r['mpeak'][0]:.3f} "
                f"at (|x|,|y|)/Rd=({r['mpeak'][1]:.3f},{r['mpeak'][2]:.3f}) "
                f"n={r['mpeak'][3]}"
            )
        print()

    if len(rows) < 3:
        return

    print("=== Cross-case pooled (|y| P95 mean of case means) ===")
    print(f"  {'bin':>8} " + " ".join(f"{r['label']:>10}" for r in rows) + "   mean")
    for name, _, _ in Y_BINS:
        vals = [r["by_y"][name]["p95"] for r in rows]
        mean = sum(v for v in vals if v == v) / max(1, sum(1 for v in vals if v == v))
        print(
            f"  {name:>8} "
            + " ".join(fmt(v, 10) for v in vals)
            + f"  {fmt(mean, 7)}"
        )

    print("\n=== Envelope vote ===")
    votes_y = defaultdict(int)
    votes_r = defaultdict(int)
    outer_env = 0
    for r in rows:
        if r["env_y"]:
            votes_y[r["env_y"][0]] += 1
            if r["env_y"][0] in ("y60_80", "y80_100"):
                outer_env += 1
        if r["env_r"]:
            votes_r[r["env_r"][0]] += 1
    print(f"  |y| P95 envelope bins: {dict(votes_y)}")
    print(f"  r   P95 envelope bins: {dict(votes_r)}")
    print(f"  outer |y| envelope (y60+): {outer_env}/{len(rows)}")
    n_max_outer = sum(1 for r in rows if r["max_ay"] >= 0.60)
    print(f"  global max-bond |y|/Rd>=0.60: {n_max_outer}/{len(rows)}")
    mean_oc = sum(r["ratio_oc"] for r in rows if r["ratio_oc"] == r["ratio_oc"]) / len(
        [r for r in rows if r["ratio_oc"] == r["ratio_oc"]]
    )
    print(f"  mean outer/core P95(Fn/Ft) = {mean_oc:.2f}")

    # core persistently low?
    n_core_low = sum(
        1
        for r in rows
        if r["core_p95"] == r["core_p95"]
        and r["outer_p95"] == r["outer_p95"]
        and r["core_p95"] < 0.5 * r["outer_p95"]
    )
    print(f"  core P95 < 0.5*outer P95: {n_core_low}/{len(rows)}")

    print("\n=== Verdict ===")
    if outer_env >= len(rows) - 1 and n_max_outer >= len(rows) - 1 and mean_oc >= 1.5:
        print(
            "  CONFIRMED: Fn/Ft utilization high-value envelope is stably OUTER "
            f"(|y| P95 peak in y60+/y80+ for {outer_env}/{len(rows)}; "
            f"max-bond |y|>=0.6 in {n_max_outer}/{len(rows)}; "
            f"outer/core P95~{mean_oc:.1f}). "
            "Core remains systematically under-utilized. "
            "Problem = discrete utilization field bias, not CS argmax selection."
        )
    elif outer_env >= (len(rows) + 1) // 2:
        print(
            "  PARTIAL: utilization envelope often outer but not unanimous; "
            "inspect per-case |y|-bin table."
        )
    else:
        print(
            "  NOT confirmed as stable outer envelope; field may be realization-dependent."
        )


if __name__ == "__main__":
    main()
