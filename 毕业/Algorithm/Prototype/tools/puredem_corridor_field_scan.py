#!/usr/bin/env python3
"""
Corridor width (eta_B) field-metric scan (read-only).

Objective: eta_B -> R_co, E_field, outer gradient, mirror asymmetry.
Dual target gates:
  PRIMARY   alpha->0 flat tensile (detect non-physical outward DEM gradient)
  SECONDARY alpha=20deg Hondros st (keep legitimate near-plate effect)

Does NOT optimize first_break; Y reported last only.
"""
from __future__ import annotations

import csv
import math
import re
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RD = 0.05
THICKNESS = 0.005
FT = 500.0
FF_TYPE = 2
ALPHA = 20.0 * math.pi / 180.0

# (label, eta_B, BAND_HALF, seed_tag, dirname)
CASES = [
    ("e025_s19", 0.25, 0.0125, 19, "BR2_BPM_L3XBC_PUREDEM_Rbase_band025_s20260819u"),
    ("e025_s20", 0.25, 0.0125, 20, "BR2_BPM_L3XBC_PUREDEM_Rbase_band025_s20260820u"),
    ("e025_s21", 0.25, 0.0125, 21, "BR2_BPM_L3XBC_PUREDEM_Rbase_band025_s20260821u"),
    ("e025_s22", 0.25, 0.0125, 22, "BR2_BPM_L3XBC_PUREDEM_Rbase_band025_s20260822u"),
    ("e025_s23", 0.25, 0.0125, 23, "BR2_BPM_L3XBC_PUREDEM_Rbase_band025_s20260823u"),
    ("e035_s19", 0.35, 0.0175, 19, "BR2_BPM_L3XBC_PUREDEM_Rbase_band035_s20260819u"),
    ("e035_s20", 0.35, 0.0175, 20, "BR2_BPM_L3XBC_PUREDEM_Rbase_band035_s20260820u"),
    ("e035_s21", 0.35, 0.0175, 21, "BR2_BPM_L3XBC_PUREDEM_Rbase_band035_s20260821u"),
    ("e035_s22", 0.35, 0.0175, 22, "BR2_BPM_L3XBC_PUREDEM_Rbase_band035_s20260822u"),
    ("e035_s23", 0.35, 0.0175, 23, "BR2_BPM_L3XBC_PUREDEM_Rbase_band035_s20260823u"),
    ("e050_s19", 0.50, 0.0250, 19, "BR2_BPM_L3XBC_PUREDEM_Rbase_band050_s20260819u"),
    ("e050_s20", 0.50, 0.0250, 20, "BR2_BPM_L3XBC_PUREDEM_Rbase_band050_s20260820u"),
    ("e050_s21", 0.50, 0.0250, 21, "BR2_BPM_L3XBC_PUREDEM_Rbase_band050_s20260821u"),
    ("e050_s22", 0.50, 0.0250, 22, "BR2_BPM_L3XBC_PUREDEM_Rbase_band050_s20260822u"),
    ("e050_s23", 0.50, 0.0250, 23, "BR2_BPM_L3XBC_PUREDEM_Rbase_band050_s20260823u"),
    ("e075_s19", 0.75, 0.0375, 19, "BR2_BPM_L3XBC_PUREDEM_Rbase_band075_s20260819u"),
    ("e075_s20", 0.75, 0.0375, 20, "BR2_BPM_L3XBC_PUREDEM_Rbase_band075_s20260820u"),
    ("e075_s21", 0.75, 0.0375, 21, "BR2_BPM_L3XBC_PUREDEM_Rbase_band075_s20260821u"),
    ("e075_s22", 0.75, 0.0375, 22, "BR2_BPM_L3XBC_PUREDEM_Rbase_band075_s20260822u"),
    ("e075_s23", 0.75, 0.0375, 23, "BR2_BPM_L3XBC_PUREDEM_Rbase_band075_s20260823u"),
]

Y_BINS = [
    ("y00_20", 0.00, 0.20),
    ("y20_40", 0.20, 0.40),
    ("y40_60", 0.40, 0.60),
    ("y60_80", 0.60, 0.80),
    ("y80_100", 0.80, 1.01),
]
CORE_BINS = ("y00_20", "y20_40")
OUTER_BINS = ("y60_80", "y80_100")
ETA_ORDER = (0.25, 0.35, 0.50, 0.75)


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
    R, tck = RD, THICKNESS
    lim_xx = P / (math.pi * R * tck)
    lim_yy = -3.0 * P / (math.pi * R * tck)
    if alpha < 1e-8:
        return lim_xx, lim_yy
    eta = y / R
    eta2 = eta * eta
    eta4 = eta2 * eta2
    if abs(1.0 - eta2) < 1e-10 or abs(eta) > 0.999:
        return lim_xx, lim_yy
    s2a = math.sin(2.0 * alpha)
    c2a = math.cos(2.0 * alpha)
    denom = 1.0 - 2.0 * eta2 * c2a + eta4
    if abs(denom) < 1e-30:
        return lim_xx, lim_yy
    term = (1.0 - eta2) * s2a / denom
    at = math.atan(((1.0 + eta2) / (1.0 - eta2)) * math.tan(alpha))
    pref = P / (math.pi * R * tck * alpha)
    return pref * (term + at), -pref * (term - at)


def theory_bin_means(alpha, key="st", n=401):
    bags = defaultdict(list)
    for i in range(n):
        y = -0.95 * RD + 1.90 * RD * i / (n - 1)
        sxx, _ = hondros_on_diameter(1.0, y, alpha)
        st = max(sxx, 0.0)
        bags[bin_name(abs(y) / RD)].append(st)
    return {
        name: (sum(bags[name]) / len(bags[name]) if bags[name] else float("nan"))
        for name, _, _ in Y_BINS
    }


def normalize_pos(d):
    mx = max((v for v in d.values() if v == v and v > 0), default=float("nan"))
    if not (mx == mx) or mx <= 0:
        return {k: float("nan") for k in d}
    return {k: (v / mx if v == v else float("nan")) for k, v in d.items()}


def parse_vtk_unstructured(path: Path):
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    pts, cells, cell_data = [], [], {}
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
            break
        i += 1
    return pts, cells, cell_data


def load_break(base: Path):
    p = base / "monitor" / "ff_break_at_time.csv"
    if not p.exists():
        return None
    with open(p, newline="", encoding="utf-8") as f:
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
    pts, cells, cd = parse_vtk_unstructured(path)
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
        if fn <= 0.0:
            continue
        out.append(
            dict(ay=abs(my) / RD, ratio=fn / FT, top=my >= 0.0)
        )
    return out


def dem_bin_pct(bonds, p):
    bags = defaultdict(list)
    for b in bonds:
        bags[bin_name(b["ay"])].append(b["ratio"])
    return {name: pct(bags.get(name, []), p) for name, _, _ in Y_BINS}


def R_co_from(p95_map):
    core_vals = [p95_map[k] for k in CORE_BINS if p95_map[k] == p95_map[k]]
    outer_vals = [p95_map[k] for k in OUTER_BINS if p95_map[k] == p95_map[k]]
    if not core_vals or not outer_vals:
        return float("nan")
    core = max(core_vals)
    outer = max(outer_vals)
    if outer < 1e-12:
        return float("nan")
    return core / outer


def peak_bin(p95_map):
    best = None
    for name, _, _ in Y_BINS:
        v = p95_map[name]
        if v != v:
            continue
        if best is None or v > best[1]:
            best = (name, v)
    return best


def gradient_core_to_outer(norm_map):
    c = [norm_map[k] for k in CORE_BINS if norm_map[k] == norm_map[k]]
    o = [norm_map[k] for k in OUTER_BINS if norm_map[k] == norm_map[k]]
    if not c or not o:
        return float("nan")
    return sum(o) / len(o) - sum(c) / len(c)


def E_field(udem, utheory):
    errs = []
    for name, _, _ in Y_BINS:
        u = udem.get(name, float("nan"))
        t = utheory.get(name, float("nan"))
        if u != u or t != t:
            continue
        denom = max(abs(t), 1e-3)
        errs.append(abs(u - t) / denom)
    return sum(errs) / len(errs) if errs else float("nan")


def mirror_consistency(bonds):
    top = [b for b in bonds if b["top"]]
    bot = [b for b in bonds if not b["top"]]
    pt = dem_bin_pct(top, 0.95)
    pb = dem_bin_pct(bot, 0.95)
    diffs = []
    for name, _, _ in Y_BINS:
        a, b = pt[name], pb[name]
        if a != a or b != b:
            continue
        m = 0.5 * (a + b)
        if m < 1e-12:
            continue
        diffs.append(abs(a - b) / m)
    return sum(diffs) / len(diffs) if diffs else float("nan")


def analyze(label, eta, band, seed, dirname, th_flat, th_a20):
    base = ROOT / "Result" / dirname
    if not base.exists():
        return dict(label=label, eta=eta, seed=seed, status="MISSING")
    brk = load_break(base)
    if not brk:
        return dict(label=label, eta=eta, seed=seed, status="NO_BREAK")
    step = int(float(brk["step"]))
    Yb = abs(float(brk["y_over_Rd"]))
    vtk_s, bond_p = pick_pre_bond_vtk(base, step)
    if bond_p is None:
        return dict(label=label, eta=eta, seed=seed, status="NO_VTK")
    bonds = load_ff(bond_p, band)
    if len(bonds) < 10:
        return dict(label=label, eta=eta, seed=seed, status="FEW_BONDS", n=len(bonds))

    p95 = dem_bin_pct(bonds, 0.95)
    udem = normalize_pos(p95)
    Rco = R_co_from(p95)
    peak = peak_bin(p95)
    grad = gradient_core_to_outer(udem)
    Ef_flat = E_field(udem, th_flat)  # primary
    Ef_a20 = E_field(udem, th_a20)    # secondary
    mir = mirror_consistency(bonds)
    excess_grad = grad - 0.0  # vs flat target (grad_th_flat=0)
    return dict(
        label=label,
        eta=eta,
        seed=seed,
        status="OK",
        step=step,
        vtk_step=vtk_s,
        Y=Yb,
        p95=p95,
        udem=udem,
        R_co=Rco,
        peak=peak[0] if peak else None,
        grad=grad,
        excess_grad=excess_grad,
        E_flat=Ef_flat,
        E_a20=Ef_a20,
        mirror=mir,
        n=len(bonds),
    )


def mean_ok(rows, key):
    xs = [r[key] for r in rows if r.get("status") == "OK" and r[key] == r[key]]
    return sum(xs) / len(xs) if xs else float("nan")


def fmt(v, w=7):
    if v != v:
        return f"{'nan':>{w}}"
    return f"{v:{w}.3f}"


def main():
    th_flat_raw = theory_bin_means(1e-12)
    th_a20_raw = theory_bin_means(ALPHA)
    th_flat = normalize_pos(th_flat_raw)
    th_a20 = normalize_pos(th_a20_raw)

    print("=== Dual target gates (normalized st) ===")
    print(
        "  PRIMARY  alpha->0 flat: "
        + " ".join(f"{k}={fmt(th_flat[k])}" for k, _, _ in Y_BINS)
        + f"  R_co={fmt(R_co_from(th_flat_raw))} grad={fmt(gradient_core_to_outer(th_flat))}"
    )
    print(
        "  SECONDARY alpha=20:    "
        + " ".join(f"{k}={fmt(th_a20[k])}" for k, _, _ in Y_BINS)
        + f"  R_co={fmt(R_co_from(th_a20_raw))} grad={fmt(gradient_core_to_outer(th_a20))}"
    )
    print()

    rows = []
    missing = []
    for label, eta, band, seed, d in CASES:
        r = analyze(label, eta, band, seed, d, th_flat, th_a20)
        if r.get("status") != "OK":
            missing.append(r)
            continue
        rows.append(r)

    print("=== Per-case field metrics (rank: R_co, E_flat, mirror; Y last) ===")
    print(
        f"{'case':<10} {'eta':>5} {'R_co':>7} {'E_flat':>7} {'E_a20':>7} "
        f"{'grad':>7} {'mir':>6} {'peak':>8} {'Y':>6}"
    )
    for r in sorted(rows, key=lambda x: (x["eta"], x["seed"])):
        print(
            f"{r['label']:<10} {r['eta']:5.2f} {fmt(r['R_co'])} {fmt(r['E_flat'])} "
            f"{fmt(r['E_a20'])} {fmt(r['grad'])} {fmt(r['mirror'],6)} "
            f"{str(r['peak']):>8} {r['Y']:6.3f}"
        )

    if missing:
        print("\n=== Missing / incomplete (need runs) ===")
        for r in missing:
            print(f"  {r['label']} eta={r['eta']:.2f} status={r['status']}")

    print("\n=== By eta_B (available OK cases) ===")
    print(
        f"{'eta':>5} {'n':>3} {'R_co':>7} {'E_flat':>7} {'E_a20':>7} "
        f"{'grad':>7} {'mir':>6} {'Rco<0.5':>8} {'Ymean':>6}"
    )
    by_eta = {}
    for eta in ETA_ORDER:
        sub = [r for r in rows if abs(r["eta"] - eta) < 1e-9]
        by_eta[eta] = sub
        if not sub:
            print(f"{eta:5.2f}   0   ---")
            continue
        n_lt05 = sum(1 for r in sub if r["R_co"] < 0.5)
        print(
            f"{eta:5.2f} {len(sub):3d} {fmt(mean_ok(sub,'R_co'))} "
            f"{fmt(mean_ok(sub,'E_flat'))} {fmt(mean_ok(sub,'E_a20'))} "
            f"{fmt(mean_ok(sub,'grad'))} {fmt(mean_ok(sub,'mirror'),6)} "
            f"{n_lt05:3d}/{len(sub):<3d} {fmt(mean_ok(sub,'Y'),6)}"
        )

    # seed19-only sweep (matched packing realization)
    s19 = [r for r in rows if r["seed"] == 19]
    if len(s19) >= 2:
        print("\n=== Matched seed19 width sweep ===")
        print(
            f"{'eta':>5} {'R_co':>7} {'E_flat':>7} {'E_a20':>7} "
            f"{'grad':>7} {'mir':>6} {'peak':>8} {'Y':>6}"
        )
        for r in sorted(s19, key=lambda x: x["eta"]):
            print(
                f"{r['eta']:5.2f} {fmt(r['R_co'])} {fmt(r['E_flat'])} "
                f"{fmt(r['E_a20'])} {fmt(r['grad'])} {fmt(r['mirror'],6)} "
                f"{str(r['peak']):>8} {r['Y']:6.3f}"
            )
        # deltas vs eta=0.25 baseline
        base = next((r for r in s19 if abs(r["eta"] - 0.25) < 1e-9), None)
        if base:
            print("  delta vs eta=0.25 (R_co+, E_flat-, mir- preferred):")
            for r in sorted(s19, key=lambda x: x["eta"]):
                if abs(r["eta"] - 0.25) < 1e-9:
                    continue
                print(
                    f"    eta={r['eta']:.2f}: dR_co={r['R_co']-base['R_co']:+.3f} "
                    f"dE_flat={r['E_flat']-base['E_flat']:+.3f} "
                    f"dmir={r['mirror']-base['mirror']:+.3f}"
                )

    # Cross-seed stability where n>=3
    print("\n=== Cross-seed stability (eta with n_seed>=3) ===")
    for eta in ETA_ORDER:
        sub = by_eta.get(eta, [])
        if len(sub) < 3:
            print(f"  eta={eta:.2f}: n={len(sub)} (insufficient for cross-seed claim)")
            continue
        rcos = [r["R_co"] for r in sub]
        efs = [r["E_flat"] for r in sub]
        print(
            f"  eta={eta:.2f} n={len(sub)}: "
            f"R_co mean={sum(rcos)/len(rcos):.3f} "
            f"min={min(rcos):.3f} max={max(rcos):.3f}; "
            f"E_flat mean={sum(efs)/len(efs):.3f} "
            f"min={min(efs):.3f} max={max(efs):.3f}; "
            f"frac R_co>0.5 = {sum(1 for x in rcos if x>0.5)}/{len(rcos)}"
        )

    # Ranking among etas with data (by primary gate)
    scored = []
    for eta in ETA_ORDER:
        sub = by_eta.get(eta, [])
        if not sub:
            continue
        scored.append(
            (
                eta,
                len(sub),
                mean_ok(sub, "R_co"),
                mean_ok(sub, "E_flat"),
                mean_ok(sub, "mirror"),
                mean_ok(sub, "E_a20"),
            )
        )
    if scored:
        # sort: R_co desc, E_flat asc, mirror asc
        ranked = sorted(
            scored,
            key=lambda t: (-t[2] if t[2] == t[2] else 0, t[3], t[4]),
        )
        print("\n=== Provisional eta ranking (available data; primary=E_flat gate) ===")
        for i, (eta, n, rc, ef, mir, ea) in enumerate(ranked, 1):
            print(
                f"  #{i} eta={eta:.2f} (n={n}): "
                f"R_co={rc:.3f} E_flat={ef:.3f} E_a20={ea:.3f} mir={mir:.3f}"
            )

    print("\n=== Verdict notes ===")
    print(
        "  Primary gate: raise R_co / cut E_flat vs alpha->0 "
        "(non-physical outward utilization)."
    )
    print(
        "  Secondary: E_a20 should not explode; near-plate rise vs finite-alpha "
        "is partly legitimate."
    )
    print(
        "  first_break Y is appendix only; do not fail a width solely on Y."
    )
    n_miss = len(missing)
    if n_miss:
        print(
            f"  Incomplete matrix: {n_miss} cases missing; "
            "cross-seed claim only valid where n_seed>=3."
        )


if __name__ == "__main__":
    main()
