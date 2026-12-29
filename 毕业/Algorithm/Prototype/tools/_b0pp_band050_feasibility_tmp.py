# -*- coding: utf-8 -*-
"""B0'' band050 + comparison band025/035/050 (read-only).

Question: does band050 provide a continuous real DEM contact arc
inside target +/-20 deg so that implementing B is a valid experiment?
Not: is wider band 'physically better'.
"""
from __future__ import annotations

import csv
import math
import sys
from pathlib import Path
import importlib.util

sys.stdout.reconfigure(encoding="utf-8")

spec = importlib.util.spec_from_file_location(
    "pks", "tools/puredem_prebreak_strata_kinematics.py"
)
pks = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pks)

RD = 0.05
ALPHA_T = 20.0
X_T = RD * math.sin(math.radians(ALPHA_T))
SP = 0.004
HULL_EPS = 1.0e-4
SEEDS = [20260819, 20260820, 20260821, 20260822, 20260823]

CASES = [
    ("band025", 0.0125, "BR2_BPM_L3XBC_PUREDEM_Rbase_band025"),
    ("band035", 0.0175, "BR2_BPM_L3XBC_PUREDEM_Rbase_band035"),
    ("band050", 0.0250, "BR2_BPM_L3XBC_PUREDEM_Rbase_band050"),
]
ROOT = Path("Result")


def rebuild_bins(pts, mm, rad, x_lo, x_hi, y_sign):
    span = x_hi - x_lo
    nbin = int((span + SP - 1e-15) / SP)
    if nbin < 1:
        nbin = 1
    if nbin > 16:
        nbin = 16
    width = span / float(nbin)
    best = [-1] * nbin
    best_gap = [1e300] * nbin
    for i in range(len(pts)):
        if mm[i] != 1:
            continue
        x, y = pts[i][0], pts[i][1]
        if y * y_sign <= 0:
            continue
        R = rad[i]
        if x < x_lo or x > x_hi:
            continue
        if abs(y) < 0.5 * RD:
            continue
        gapc = RD - (math.hypot(x, y) + R)
        if gapc >= HULL_EPS:
            continue
        ib = int(math.floor((x - x_lo) / width))
        ib = max(0, min(nbin - 1, ib))
        if gapc < best_gap[ib]:
            best_gap[ib] = gapc
            best[ib] = i
    xs = [x_lo + (b + 0.5) * width for b in range(nbin)]
    return nbin, best, xs


def side_stats(best, xs):
    n = len(best)
    in_idx = [b for b in range(n) if abs(xs[b]) <= X_T + 1e-12]
    valid = [b for b in in_idx if best[b] >= 0]
    empty = [b for b in in_idx if best[b] < 0]
    run = best_run = 0
    for b in range(n):
        if b not in set(in_idx):
            run = 0
            continue
        if best[b] < 0:
            run += 1
            best_run = max(best_run, run)
        else:
            run = 0
    cov = len(valid) / len(in_idx) if in_idx else 0.0
    return {
        "n_in": len(in_idx),
        "n_val": len(valid),
        "n_emp": len(empty),
        "cov": cov,
        "sph": len(valid),
        "run": best_run,
        "empty": empty,
        "need_comp": len(empty) > 0,
    }


def ledger_agg(base: Path, break_step: int):
    rows = []
    with open(base / "monitor/mapx_ledger.csv", newline="") as f:
        for r in csv.DictReader(f):
            s = int(float(r["step"]))
            if s <= 0 or s >= break_step:
                continue
            rows.append(r)
    cut = max(1, int(0.05 * len(rows)))
    rows = rows[cut:]
    if not rows:
        return None
    et = [int(float(r["eff_top"])) for r in rows]
    eb = [int(float(r["eff_bot"])) for r in rows]
    mt = [int(float(r["miss_top"])) for r in rows]
    mb = [int(float(r["miss_bot"])) for r in rows]
    nbin = int(float(rows[0]["nbin_top"]))
    return {
        "n": len(rows),
        "nbin": nbin,
        "effT": sum(et) / len(et),
        "effB": sum(eb) / len(eb),
        "missT": sum(mt) / len(mt),
        "missB": sum(mb) / len(mb),
        "pct_nocomp": 100.0
        * sum(1 for a, b in zip(mt, mb) if a == 0 and b == 0)
        / len(rows),
        "pct_T6": 100.0 * sum(1 for v in et if v >= 6) / len(et),
        "pct_B6": 100.0 * sum(1 for v in eb if v >= 6) / len(eb),
        "best": max(
            rows,
            key=lambda r: (
                int(float(r["eff_top"])) + int(float(r["eff_bot"])),
                -(int(float(r["miss_top"])) + int(float(r["miss_bot"]))),
                abs(float(r["P_top"])) + abs(float(r["P_bot"])),
            ),
        ),
    }


def cv(vals):
    vals = [v for v in vals if v > 0]
    if len(vals) < 2:
        return float("nan")
    m = sum(vals) / len(vals)
    return math.sqrt(sum((v - m) ** 2 for v in vals) / len(vals)) / m


def fn_from_bins(path: Path):
    out = {}
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            pl = r["plate"]
            out.setdefault(pl, []).append(
                {
                    "x": float(r["x_center"]),
                    "valid": int(r["valid"]),
                    "fn_eff": float(r["fn_eff"]),
                }
            )
    stats = {}
    for pl, rows in out.items():
        fn = [
            r["fn_eff"]
            for r in rows
            if r["valid"] == 1 and abs(r["x"]) <= X_T + 1e-12 and r["fn_eff"] > 0
        ]
        if not fn:
            stats[pl] = (float("nan"), float("nan"))
        else:
            stats[pl] = (cv(fn), max(fn) / sum(fn))
    return stats


def nearest_bins(base: Path, step: int):
    bins = sorted(base.glob("report/mapx_bins_*.csv"))
    if not bins:
        return None
    return min(bins, key=lambda p: abs(int(p.stem.split("_")[-1]) - step))


print("=" * 72)
print("B0'' — band050 feasibility + band025/035/050 comparison")
print("Only question: continuous real DEM arc inside +/-20 for legal B?")
print("=" * 72)

print("\n[0] GEOMETRY vs target alpha=20")
print(f"  X_T = Rd*sin(20) = {X_T:.6f}")
for tag, band, _ in CASES:
    a = math.degrees(math.asin(min(band / RD, 1.0)))
    print(
        f"  {tag}: BAND={band:.4f} ({band/RD:.2f} Rd) a_band={a:.2f} "
        f"cover20={'PASS' if band + 1e-15 >= X_T else 'FAIL'}"
    )

# Per-case aggregates
summary = []

for tag, band, pre in CASES:
    print(f"\n{'='*72}\n[{tag}] BAND={band}\n{'='*72}")
    print(
        f"{'seed':>10} {'effT':5} {'effB':5} {'missT':5} {'missB':5} "
        f"{'%nc':5} | {'covT':5} {'sphT':4} {'runT':4} {'cT':2} "
        f"{'covB':5} {'sphB':4} {'runB':4} {'cB':2}"
    )
    side_recs = []
    vtk_both = 0
    for seed in SEEDS:
        base = ROOT / f"{pre}_s{seed}u"
        br = list(
            csv.DictReader(open(base / "monitor/ff_break_at_time.csv", newline=""))
        )[0]
        brs = int(float(br["step"]))
        led = ledger_agg(base, brs)
        if led is None:
            print(f"{seed:10d} NO LEDGER")
            continue
        step = int(float(led["best"]["step"]))
        avail = pks.list_bond_steps(base / "vtk")
        cands = [s for s in avail if s <= step]
        step_u = max(cands) if cands else step
        pts, _, _, _ = pks.parse_vtk_unstructured(
            base / f"vtk/Particle_step_{step_u:06d}.vtk"
        )
        _, _, _, pd0 = pks.parse_vtk_unstructured(
            base / "vtk/Particle_step_000000.vtk"
        )
        mm = [int(v) for v in pd0["motion_mode"]]
        rad = [float(v) for v in pd0["radius"]]
        _, bT, xT = rebuild_bins(pts, mm, rad, -band, band, +1)
        _, bB, xB = rebuild_bins(pts, mm, rad, -band, band, -1)
        stT = side_stats(bT, xT)
        stB = side_stats(bB, xB)
        ok = (
            stT["cov"] >= 0.70
            and stB["cov"] >= 0.70
            and stT["sph"] >= 6
            and stB["sph"] >= 6
            and stT["run"] <= 2
            and stB["run"] <= 2
            and (not stT["need_comp"])
            and (not stB["need_comp"])
        )
        if ok:
            vtk_both += 1
        print(
            f"{seed:10d} {led['effT']:5.1f} {led['effB']:5.1f} "
            f"{led['missT']:5.1f} {led['missB']:5.1f} {led['pct_nocomp']:5.1f} | "
            f"{100*stT['cov']:5.1f} {stT['sph']:4d} {stT['run']:4d} "
            f"{'Y' if stT['need_comp'] else 'N':2} "
            f"{100*stB['cov']:5.1f} {stB['sph']:4d} {stB['run']:4d} "
            f"{'Y' if stB['need_comp'] else 'N':2}"
        )
        side_recs.append((stT, stB, led))

        bp = nearest_bins(base, step)
        if bp:
            fns = fn_from_bins(bp)
            for pl in ("top", "bot"):
                if pl in fns:
                    c, m = fns[pl]
                    side_recs[-1] = side_recs[-1] + ((pl, c, m),)

    # aggregate over sides
    covs, sphs, runs, comps = [], [], [], []
    cvs, monos = [], []
    for rec in side_recs:
        stT, stB, led = rec[0], rec[1], rec[2]
        for st in (stT, stB):
            covs.append(st["cov"])
            sphs.append(st["sph"])
            runs.append(st["run"])
            comps.append(1 if st["need_comp"] else 0)
        for item in rec[3:]:
            if isinstance(item, tuple) and len(item) == 3:
                _, c, m = item
                if c == c:
                    cvs.append(c)
                if m == m:
                    monos.append(m)

    empty_frac = sum(comps) / len(comps) if comps else 1.0
    # systematic one-side bias: mean missT vs missB from ledger
    missT = sum(r[2]["missT"] for r in side_recs) / len(side_recs)
    missB = sum(r[2]["missB"] for r in side_recs) / len(side_recs)
    bias = abs(missT - missB)

    gate_cov = (sum(1 for c in covs if c >= 0.70) / len(covs)) if covs else 0
    gate_sph = (sum(1 for s in sphs if s >= 6) / len(sphs)) if sphs else 0
    gate_run = (sum(1 for r in runs if r <= 2) / len(runs)) if runs else 0
    gate_comp = 1.0 - empty_frac  # fraction sides with zero empty

    # PASS: all seeds both sides pass hard gates
    case_pass = vtk_both == len(SEEDS)
    summary.append(
        {
            "tag": tag,
            "band": band,
            "a_band": math.degrees(math.asin(min(band / RD, 1.0))),
            "cover20": band >= X_T,
            "mean_cov": sum(covs) / len(covs) if covs else 0,
            "mean_sph": sum(sphs) / len(sphs) if sphs else 0,
            "mean_run": sum(runs) / len(runs) if runs else 0,
            "empty_side_frac": empty_frac,
            "pct_nocomp_led": sum(r[2]["pct_nocomp"] for r in side_recs)
            / len(side_recs),
            "missT": missT,
            "missB": missB,
            "bias": bias,
            "vtk_both": vtk_both,
            "mean_cv": sum(cvs) / len(cvs) if cvs else float("nan"),
            "mean_mono": sum(monos) / len(monos) if monos else float("nan"),
            "pass": case_pass,
            "frac_cov_ok": gate_cov,
            "frac_sph_ok": gate_sph,
            "frac_run_ok": gate_run,
            "frac_comp0": gate_comp,
        }
    )

print("\n" + "=" * 72)
print("COMPARISON TABLE: band025 -> band035 -> band050")
print("=" * 72)
print(
    f"{'case':8} {'BAND':6} {'a_b':5} {'cov20':5} {'cov%':6} {'sph':5} "
    f"{'run':5} {'empty%':7} {'led_nc%':7} {'missT/B':9} {'vtkOK':5} "
    f"{'CV':5} {'mono':5} {'PASS':4}"
)
for s in summary:
    print(
        f"{s['tag']:8} {s['band']:.4f} {s['a_band']:5.1f} "
        f"{'Y' if s['cover20'] else 'N':5} {100*s['mean_cov']:6.1f} "
        f"{s['mean_sph']:5.1f} {s['mean_run']:5.1f} "
        f"{100*s['empty_side_frac']:7.1f} {s['pct_nocomp_led']:7.1f} "
        f"{s['missT']:.1f}/{s['missB']:.1f}  {s['vtk_both']:2d}/5 "
        f"{s['mean_cv']:5.2f} {s['mean_mono']:5.2f} "
        f"{'Y' if s['pass'] else 'N':4}"
    )

b50 = summary[-1]
print("\n[B0'' GATES @ band050]")
print(f"  target-arc bin coverage mean={100*b50['mean_cov']:.1f}%  "
      f"(sides >=70%: {100*b50['frac_cov_ok']:.0f}%)")
print(f"  sph/side mean={b50['mean_sph']:.1f}  "
      f"(sides >=6: {100*b50['frac_sph_ok']:.0f}%)")
print(f"  max empty run mean={b50['mean_run']:.1f}  "
      f"(sides run<=2: {100*b50['frac_run_ok']:.0f}%)")
print(f"  virtual remap needed (sides with empty): "
      f"{100*b50['empty_side_frac']:.0f}%  "
      f"(must be 0 for PASS)")
print(f"  missT/missB={b50['missT']:.1f}/{b50['missB']:.1f} "
      f"bias={b50['bias']:.1f} (systematic one-side?)")
print(f"  aux Fn CV={b50['mean_cv']:.3f} mono={b50['mean_mono']:.3f}")

print("\n[VERDICT]")
if b50["pass"]:
    print("  B0'' PASS: band050 has continuous real DEM arc in +/-20.")
    print("  => OK to implement B (alpha=20), then elastic FIELD only first.")
else:
    print("  B0'' FAIL: band050 still lacks continuous real contact arc.")
    print("  Widening 025->035->050 did NOT eliminate empty-bin remap.")
    print("  STOP widening; next is packing/loading-particle coverage,")
    print("  not B weight tuning, not further BAND increase.")
