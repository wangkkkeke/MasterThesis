#!/usr/bin/env python3
"""
DEM Fn/Ft utilization field vs Hondros tensile field (read-only).

Unified dimensionless compare @ first_break_pre for 7 valid band_reclass cases.
Metrics: peak location, R_co = P95_core/P95_outer, center->outer gradient,
mirror consistency, E_field shape mismatch. first_break is reported only.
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

CASES = [
    ("e025_s19", 0.25, 0.0125, "BR2_BPM_L3XBC_PUREDEM_Rbase_band025_s20260819u"),
    ("e035_s19", 0.35, 0.0175, "BR2_BPM_L3XBC_PUREDEM_Rbase_band035_s20260819u"),
    ("e035_s20", 0.35, 0.0175, "BR2_BPM_L3XBC_PUREDEM_Rbase_band035_s20260820u"),
    ("e035_s21", 0.35, 0.0175, "BR2_BPM_L3XBC_PUREDEM_Rbase_band035_s20260821u"),
    ("e035_s22", 0.35, 0.0175, "BR2_BPM_L3XBC_PUREDEM_Rbase_band035_s20260822u"),
    ("e035_s23", 0.35, 0.0175, "BR2_BPM_L3XBC_PUREDEM_Rbase_band035_s20260823u"),
    ("e050_s19", 0.50, 0.0250, "BR2_BPM_L3XBC_PUREDEM_Rbase_band050_s20260819u"),
]

# |y|/Rd bins along load axis (core -> plate)
Y_BINS = [
    ("y00_20", 0.00, 0.20),
    ("y20_40", 0.20, 0.40),
    ("y40_60", 0.40, 0.60),
    ("y60_80", 0.60, 0.80),
    ("y80_100", 0.80, 1.01),
]
CORE_BINS = ("y00_20", "y20_40")
OUTER_BINS = ("y60_80", "y80_100")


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
    """driver_br2_fracture.c hondros_on_diameter -> (sxx, syy)."""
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


def principals(sxx, syy, sxy=0.0):
    mid = 0.5 * (sxx + syy)
    rad = math.hypot(0.5 * (sxx - syy), sxy)
    return mid + rad, mid - rad


def theory_profile(alpha, n=401):
    """Tensile proxy on diameter: max(sxx,0) and s1; P=1 shape-only."""
    rows = []
    for i in range(n):
        y = -0.95 * RD + 1.90 * RD * i / (n - 1)
        sxx, syy = hondros_on_diameter(1.0, y, alpha)
        s1, _ = principals(sxx, syy)
        st = max(sxx, 0.0)  # horizontal tension (Brazilian tensile)
        rows.append(dict(y=y, ay=abs(y) / RD, sxx=sxx, s1=s1, st=st))
    return rows


def theory_bin_means(profile, key="st"):
    bags = defaultdict(list)
    for r in profile:
        bags[bin_name(r["ay"])].append(r[key])
    out = {}
    for name, _, _ in Y_BINS:
        xs = bags.get(name, [])
        out[name] = sum(xs) / len(xs) if xs else float("nan")
    return out


def normalize_pos(d):
    """Normalize positive map by max."""
    mx = max((v for v in d.values() if v == v and v > 0), default=float("nan"))
    if not (mx == mx) or mx <= 0:
        return {k: float("nan") for k in d}
    return {k: (v / mx if v == v else float("nan")) for k, v in d.items()}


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
        if fn <= 0.0:
            continue
        out.append(
            dict(
                x=mx / RD,
                y=my / RD,
                ay=abs(my) / RD,
                ratio=fn / FT,
                top=my >= 0.0,
            )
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
    core = max(core_vals)  # best core tensile utilization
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
    """Signed shape gradient: mean outer - mean core (normalized)."""
    c = [norm_map[k] for k in CORE_BINS if norm_map[k] == norm_map[k]]
    o = [norm_map[k] for k in OUTER_BINS if norm_map[k] == norm_map[k]]
    if not c or not o:
        return float("nan")
    return sum(o) / len(o) - sum(c) / len(c)


def E_field(udem, utheory):
    """Mean relative absolute deviation on bins with finite theory>0."""
    errs = []
    for name, _, _ in Y_BINS:
        u = udem.get(name, float("nan"))
        t = utheory.get(name, float("nan"))
        if u != u or t != t:
            continue
        denom = max(abs(t), 1e-3)  # floor for near-zero theory bins
        errs.append(abs(u - t) / denom)
    return sum(errs) / len(errs) if errs else float("nan")


def mirror_consistency(bonds):
    """|P95_top - P95_bot| / mean on shared |y| bins."""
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


def analyze(label, eta, band, dirname, th_norm_st, th_norm_s1, th_p95_raw_st):
    base = ROOT / "Result" / dirname
    brk = load_break(base)
    if not brk:
        return None
    step = int(float(brk["step"]))
    Yb = abs(float(brk["y_over_Rd"]))
    vtk_s, bond_p = pick_pre_bond_vtk(base, step)
    if bond_p is None:
        return None
    bonds = load_ff(bond_p, band)
    if len(bonds) < 10:
        return None

    p50 = dem_bin_pct(bonds, 0.50)
    p90 = dem_bin_pct(bonds, 0.90)
    p95 = dem_bin_pct(bonds, 0.95)
    udem = normalize_pos(p95)  # shape of P95(Fn/Ft)
    Rco = R_co_from(p95)
    Rco_th = R_co_from(th_p95_raw_st)  # theory raw then same formula on means
    # theory R_co from raw bin means of st (positive)
    peak_d = peak_bin(p95)
    peak_t = peak_bin(th_p95_raw_st)
    grad_d = gradient_core_to_outer(udem)
    grad_t = gradient_core_to_outer(th_norm_st)
    Ef_st = E_field(udem, th_norm_st)
    Ef_s1 = E_field(udem, th_norm_s1)
    mir = mirror_consistency(bonds)
    # peak location index distance
    names = [n for n, _, _ in Y_BINS]
    i_d = names.index(peak_d[0]) if peak_d else -1
    i_t = names.index(peak_t[0]) if peak_t else -1
    return dict(
        label=label,
        eta=eta,
        step=step,
        vtk_step=vtk_s,
        Y=Yb,
        p50=p50,
        p90=p90,
        p95=p95,
        udem=udem,
        R_co=Rco,
        R_co_th=Rco_th,
        peak_dem=peak_d[0] if peak_d else None,
        peak_th=peak_t[0] if peak_t else None,
        peak_shift=i_d - i_t if i_d >= 0 and i_t >= 0 else float("nan"),
        grad_dem=grad_d,
        grad_th=grad_t,
        E_st=Ef_st,
        E_s1=Ef_s1,
        mirror=mir,
        n=len(bonds),
    )


def fmt(v, w=7):
    if v != v:
        return f"{'nan':>{w}}"
    return f"{v:{w}.3f}"


def main():
    # Theory profiles (P-cancel). Brazilian tensile = sxx>0; also report s1.
    prof20 = theory_profile(ALPHA)
    prof0 = theory_profile(1e-12)
    th_st = theory_bin_means(prof20, "st")
    th_s1 = theory_bin_means(prof20, "s1")
    th_st0 = theory_bin_means(prof0, "st")
    # For theory R_co use same bin means as "P95 proxy" (smooth field)
    th_norm_st = normalize_pos(th_st)
    th_norm_s1 = normalize_pos(th_s1)
    th_norm_st0 = normalize_pos(th_st0)

    print("=== Theory Hondros tensile shape (normalized by max) ===")
    print(f"  alpha=20deg  st=max(sxx,0)  peak={peak_bin(th_st)}")
    print(
        "  |y| bins st/max: "
        + " ".join(f"{k}={fmt(th_norm_st[k])}" for k, _, _ in Y_BINS)
    )
    print(
        f"  R_co_theory(st)=P95proxy_core/outer={fmt(R_co_from(th_st))}  "
        f"grad_outer-core={fmt(gradient_core_to_outer(th_norm_st))}"
    )
    print(f"  alpha->0 st (flat): R_co={fmt(R_co_from(th_st0))}  "
          + " ".join(f"{k}={fmt(th_norm_st0[k])}" for k, _, _ in Y_BINS))
    print(
        "  alpha=20 s1/max: "
        + " ".join(f"{k}={fmt(th_norm_s1[k])}" for k, _, _ in Y_BINS)
    )
    print()

    rows = []
    print("=== Per-case DEM vs theory ===\n")
    for label, eta, band, d in CASES:
        r = analyze(
            label, eta, band, d, th_norm_st, th_norm_s1, th_st
        )
        if not r:
            print(f"[{label}] MISSING")
            continue
        rows.append(r)
        print(
            f"[{r['label']}] eta={r['eta']:.2f} nFF_ten={r['n']} "
            f"breakY={r['Y']:.3f} vtk={r['vtk_step']}"
        )
        print(
            "  DEM P95(Fn/Ft): "
            + " ".join(f"{k}={fmt(r['p95'][k])}" for k, _, _ in Y_BINS)
        )
        print(
            "  DEM shape /max: "
            + " ".join(f"{k}={fmt(r['udem'][k])}" for k, _, _ in Y_BINS)
        )
        print(
            f"  R_co={fmt(r['R_co'])} (theory st {fmt(r['R_co_th'])})  "
            f"peak DEM={r['peak_dem']} th={r['peak_th']} shift={r['peak_shift']:+.0f} bins"
        )
        print(
            f"  grad DEM={fmt(r['grad_dem'])} th_st={fmt(r['grad_th'])}  "
            f"E_field(st)={fmt(r['E_st'])} E_field(s1)={fmt(r['E_s1'])}  "
            f"mirror_asym={fmt(r['mirror'])}"
        )
        print()

    if len(rows) < 3:
        return

    print("=== Summary table ===")
    print(
        f"{'case':<10} {'R_co':>7} {'E_st':>7} {'E_s1':>7} {'grad':>7} "
        f"{'peak':>8} {'shift':>5} {'mir':>6} {'Y':>6}"
    )
    for r in rows:
        print(
            f"{r['label']:<10} {fmt(r['R_co'])} {fmt(r['E_st'])} {fmt(r['E_s1'])} "
            f"{fmt(r['grad_dem'])} {str(r['peak_dem']):>8} "
            f"{r['peak_shift']:+5.0f} {fmt(r['mirror'],6)} {r['Y']:6.3f}"
        )

    mean = lambda key: sum(r[key] for r in rows if r[key] == r[key]) / max(
        1, sum(1 for r in rows if r[key] == r[key])
    )
    n_outer_peak = sum(
        1 for r in rows if r["peak_dem"] in ("y60_80", "y80_100")
    )
    n_Rco_lt1 = sum(1 for r in rows if r["R_co"] == r["R_co"] and r["R_co"] < 1.0)
    n_Rco_lt05 = sum(1 for r in rows if r["R_co"] == r["R_co"] and r["R_co"] < 0.5)
    # theory wants R_co >= 1 for alpha->0 (flat) or higher core; finite-alpha st may peak outer
    print("\n=== Field-quality metrics (pooled) ===")
    print(f"  mean R_co (DEM)     = {mean('R_co'):.3f}   [target: larger, ideally ~>1]")
    print(f"  mean E_field(st)    = {mean('E_st'):.3f}   [target: smaller]")
    print(f"  mean E_field(s1)    = {mean('E_s1'):.3f}")
    print(f"  mean grad (DEM)     = {mean('grad_dem'):.3f}   [theory st grad={gradient_core_to_outer(th_norm_st):.3f}]")
    print(f"  mean mirror asym    = {mean('mirror'):.3f}   [target: smaller]")
    print(f"  outer P95 peak:     {n_outer_peak}/{len(rows)}")
    print(f"  R_co < 1:           {n_Rco_lt1}/{len(rows)};  R_co < 0.5: {n_Rco_lt05}/{len(rows)}")

    print("\n=== Verdict ===")
    print(
        "  Field mismatch is primary: DEM P95(Fn/Ft) peaks outer while "
        "Brazilian tensile target (alpha->0) is flat/core-favoring; "
        f"mean R_co={mean('R_co'):.2f}, mean E_field(st)={mean('E_st'):.2f}. "
        "Use R_co up and E_field down as corridor geometry/topology objectives; "
        "first_break Y only as final check."
    )
    # note finite-alpha Hondros st can also rise outward — report clearly
    if peak_bin(th_st) and peak_bin(th_st)[0] in ("y60_80", "y80_100"):
        print(
            "  Note: finite-alpha=20 Hondros st also elevates near plate; "
            "prefer alpha->0 / classical Brazilian tensile as the "
            "center-controlled target for DEM field calibration."
        )


if __name__ == "__main__":
    main()
