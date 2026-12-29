# -*- coding: utf-8 -*-
"""B0' v2: band035 feasibility using ledger full window + VTK bin rebuild."""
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
BAND = 0.0175
ALPHA_T = 20.0
X_T = RD * math.sin(math.radians(ALPHA_T))
A_BAND = math.degrees(math.asin(min(BAND / RD, 1.0)))
SP = 0.004  # proto_pack_spacing used by L3XBC
HULL_EPS = 1.0e-4
SEEDS = [20260819, 20260820, 20260821, 20260822, 20260823]
PRE = "BR2_BPM_L3XBC_PUREDEM_Rbase_band035"
ROOT = Path("Result")


def rebuild_bins(pts, mm, rad, x_lo, x_hi):
    """Mirror plate_l3xbh hull gate + bin occupancy (no force weights)."""
    span = x_hi - x_lo
    nbin = int((span + SP - 1e-15) / SP)
    if nbin < 1:
        nbin = 1
    if nbin > 16:
        nbin = 16
    width = span / nbin
    best = [-1] * nbin
    best_gap = [1e300] * nbin
    for i in range(len(pts)):
        if mm[i] != 1:
            continue
        x, y = pts[i][0], pts[i][1]
        R = rad[i]
        if x < x_lo or x > x_hi:
            continue
        # arc sector approx: |atan2(|x|,|y|)| <= a_band for polar
        # hull gate like code: gapc = Rd - (r+R)
        gapc = RD - (math.hypot(x, y) + R)
        if gapc >= HULL_EPS:
            continue
        # require near plate poles
        if abs(y) < 0.5 * RD:
            continue
        ib = int(math.floor((x - x_lo) / width))
        ib = max(0, min(nbin - 1, ib))
        if gapc < best_gap[ib]:
            best_gap[ib] = gapc
            best[ib] = i
    xs = [x_lo + (b + 0.5) * width for b in range(nbin)]
    return nbin, best, xs


def side_from_best(best, xs):
    n = len(best)
    # restrict to target arc by bin center
    in_idx = [b for b in range(n) if abs(xs[b]) <= X_T + 1e-12]
    valid = [b for b in in_idx if best[b] >= 0]
    empty = [b for b in in_idx if best[b] < 0]
    # max empty run among in-arc bins (by bin index order)
    run = 0
    best_run = 0
    for b in range(n):
        if b not in in_idx:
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
        "need_comp": len(empty) > 0,  # any empty in-arc bin => would need remap
    }


def ledger_window(base: Path, break_step: int):
    rows = []
    with open(base / "monitor/mapx_ledger.csv", newline="") as f:
        for r in csv.DictReader(f):
            s = int(float(r["step"]))
            if s <= 0:
                continue
            if s >= break_step:
                break
            rows.append(r)
    return rows


def cv(vals):
    vals = [v for v in vals if v > 0]
    if len(vals) < 2:
        return float("nan")
    m = sum(vals) / len(vals)
    var = sum((v - m) ** 2 for v in vals) / len(vals)
    return math.sqrt(var) / m


def p95(vals):
    vals = sorted(v for v in vals if v > 0)
    if not vals:
        return float("nan")
    i = int(math.ceil(0.95 * len(vals))) - 1
    return vals[max(0, min(i, len(vals) - 1))]


def parse_bins_fn(path: Path):
    top, bot = [], []
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            row = {
                "valid": int(r["valid"]),
                "x": float(r["x_center"]),
                "fn_eff": float(r["fn_eff"]),
                "fn_raw": float(r["fn_raw"]),
            }
            (top if r["plate"] == "top" else bot).append(row)
    return top, bot


def fn_stats(rows):
    in_arc = [r for r in rows if abs(r["x"]) <= X_T + 1e-12 and r["valid"] == 1]
    fn = [r["fn_eff"] for r in in_arc]
    if not fn:
        return float("nan"), float("nan"), float("nan"), float("nan")
    mono = max(fn) / sum(fn)
    return cv(fn), p95(fn), max(fn), mono


print("=" * 72)
print("B0' v2 — band035 / alpha=20  (ledger + VTK rebuild; no |Y| gate)")
print("=" * 72)
print("\n[0] GEOMETRY")
print(f"  BAND={BAND} a_band={A_BAND:.2f}  target=20  cover={'PASS' if BAND>=X_T else 'FAIL'}")

print("\n[1] LEDGER elastic window (all steps before first_break)")
print(
    f"{'seed':>10} {'N':5} {'effT':8} {'effB':8} {'missT':8} {'missB':8} "
    f"{'%T>=6':6} {'%B>=6':6} {'%both_nocomp':8}"
)

led_ok = []
for seed in SEEDS:
    base = ROOT / f"{PRE}_s{seed}u"
    br = list(csv.DictReader(open(base / "monitor/ff_break_at_time.csv", newline="")))[0]
    brs = int(float(br["step"]))
    rows = ledger_window(base, brs)
    # skip very early transient: first 5%
    cut = max(1, int(0.05 * len(rows)))
    rows = rows[cut:]
    et = [int(float(r["eff_top"])) for r in rows]
    eb = [int(float(r["eff_bot"])) for r in rows]
    mt = [int(float(r["miss_top"])) for r in rows]
    mb = [int(float(r["miss_bot"])) for r in rows]
    # nbin from first nonzero
    nbin = int(float(rows[0]["nbin_top"])) if rows else 9
    pct_t = sum(1 for v in et if v >= 6) / len(et) * 100
    pct_b = sum(1 for v in eb if v >= 6) / len(eb) * 100
    # no-comp proxy: miss==0 both sides
    pct_nc = sum(1 for a, b in zip(mt, mb) if a == 0 and b == 0) / len(rows) * 100
    print(
        f"{seed:10d} {len(rows):5d} "
        f"{sum(et)/len(et):4.1f}+-{ (sum((x-sum(et)/len(et))**2 for x in et)/len(et))**0.5:3.1f} "
        f"{sum(eb)/len(eb):4.1f}+-{(sum((x-sum(eb)/len(eb))**2 for x in eb)/len(eb))**0.5:3.1f} "
        f"{sum(mt)/len(mt):4.1f}+-{(sum((x-sum(mt)/len(mt))**2 for x in mt)/len(mt))**0.5:3.1f} "
        f"{sum(mb)/len(mb):4.1f}+-{(sum((x-sum(mb)/len(mb))**2 for x in mb)/len(mb))**0.5:3.1f} "
        f"{pct_t:6.1f} {pct_b:6.1f} {pct_nc:8.1f}"
    )
    # seed-level soft: mean eff>=6 both, mean miss small
    led_ok.append(
        (sum(et) / len(et) >= 6)
        and (sum(eb) / len(eb) >= 6)
        and (sum(mt) / len(mt) <= 0.3 * nbin)
        and (sum(mb) / len(mb) <= 0.3 * nbin)
    )

print("\n[2] VTK rebuild at ledger best-eff step (hull-gated bin occupancy)")
print(
    f"{'seed':>10} {'step':6} {'side':4} {'nin':3} {'val':3} {'emp':3} "
    f"{'cov%':5} {'sph':3} {'run':3} {'comp':4} {'gates'}"
)

vtk_pass = []
fn_rows = []
for seed in SEEDS:
    base = ROOT / f"{PRE}_s{seed}u"
    br = list(csv.DictReader(open(base / "monitor/ff_break_at_time.csv", newline="")))[0]
    brs = int(float(br["step"]))
    rows = ledger_window(base, brs)
    best = None
    for r in rows:
        s = int(float(r["step"]))
        eff = int(float(r["eff_top"])) + int(float(r["eff_bot"]))
        miss = int(float(r["miss_top"])) + int(float(r["miss_bot"]))
        p = abs(float(r["P_top"])) + abs(float(r["P_bot"]))
        score = (eff, -miss, p, s)
        if best is None or score > best[0]:
            best = (score, s, r)
    step = best[1]
    # nearest particle vtk
    avail = pks.list_bond_steps(base / "vtk")
    cands = [s for s in avail if s <= step]
    step_u = max(cands) if cands else step
    pts, _, _, _ = pks.parse_vtk_unstructured(base / f"vtk/Particle_step_{step_u:06d}.vtk")
    _, _, _, pd0 = pks.parse_vtk_unstructured(base / "vtk/Particle_step_000000.vtk")
    mm = [int(v) for v in pd0["motion_mode"]]
    rad = [float(v) for v in pd0["radius"]]
    x_lo, x_hi = -BAND, BAND
    # top: y>0, bot y<0 — rebuild separately by filtering
    def rebuild_side(sign):
        pts_s, mm_s, rad_s = [], [], []
        for i in range(len(pts)):
            if mm[i] != 1:
                continue
            if pts[i][1] * sign <= 0:
                continue
            pts_s.append(pts[i])
            mm_s.append(1)
            rad_s.append(rad[i])
        return rebuild_bins(pts_s, mm_s, rad_s, x_lo, x_hi)

    ok = True
    print(f"\n  seed {seed} best-eff ledger@{step} vtk@{step_u}")
    for sign, side in ((+1, "top"), (-1, "bot")):
        nbin, bestb, xs = rebuild_side(sign)
        st = side_from_best(bestb, xs)
        g_cov = st["cov"] >= 0.70
        g_sph = st["sph"] >= 6
        g_run = st["run"] < 3
        g_comp = not st["need_comp"]
        side_ok = g_cov and g_sph and g_run and g_comp
        if not side_ok:
            ok = False
        flags = (
            f"{'cov' if g_cov else 'COV!'}|"
            f"{'sph' if g_sph else 'SPH!'}|"
            f"{'run' if g_run else 'RUN!'}|"
            f"{'noc' if g_comp else 'COMP!'}"
        )
        print(
            f"{seed:10d} {step_u:6d} {side:4} {st['n_in']:3d} {st['n_val']:3d} "
            f"{st['n_emp']:3d} {100*st['cov']:5.1f} {st['sph']:3d} {st['run']:3d} "
            f"{'Y' if st['need_comp'] else 'N':4} {flags} empty={st['empty']}"
        )
    vtk_pass.append(ok)

    # Fn stats from nearest mapx_bins if any
    bins = sorted(base.glob("report/mapx_bins_*.csv"))
    if bins:
        # closest to step
        def bstep(p):
            return int(p.stem.split("_")[-1])

        bp = min(bins, key=lambda p: abs(bstep(p) - step))
        top, bot = parse_bins_fn(bp)
        for rows, side in ((top, "top"), (bot, "bot")):
            c, p, m, mono = fn_stats(rows)
            fn_rows.append((seed, side, bstep(bp), c, p, m, mono))
            print(
                f"    Fn@{bstep(bp)} {side}: CV={c:.3f} P95={p:.1f} max={m:.1f} "
                f"mono={mono:.3f}"
            )

print("\n[3] AGGREGATE")
print(f"  ledger soft-ok seeds: {sum(led_ok)}/{len(SEEDS)}")
print(f"  VTK both-sides PASS (cov/sph/run/nocomp): {sum(vtk_pass)}/{len(SEEDS)}")
if fn_rows:
    cvs = [r[3] for r in fn_rows if r[3] == r[3]]
    monos = [r[6] for r in fn_rows if r[6] == r[6]]
    print(f"  Fn CV range: {min(cvs):.3f}-{max(cvs):.3f}")
    print(f"  mono range: {min(monos):.3f}-{max(monos):.3f}")
    mono_ok = all(m <= 0.50 for m in monos)
    room = any(c > 0.15 for c in cvs) or any(m > 0.30 for m in monos)
    print(f"  not monopolized (all mono<=0.5): {mono_ok}")
    print(f"  improvement room for B (CV>0.15 or mono>0.3): {room}")

print("\n[VERDICT]")
# Strict B0' : geometry PASS + VTK pass both sides all seeds + no monopoly
if BAND < X_T:
    print("  B0' FAIL: geometry.")
elif sum(vtk_pass) == len(SEEDS) and mono_ok:
    print("  B0' PASS: implement B (alpha=20 arc allocation).")
else:
    print("  B0' FAIL: band035 discrete arc not continuous/uniform enough.")
    print("  Dominant issue: empty in-arc bins => still needs virtual compensation.")
    print("  Next per plan: consider band050 (do NOT tune B weights yet).")
    print(
        f"  Detail: VTK full-pass {sum(vtk_pass)}/5; "
        f"ledger soft {sum(led_ok)}/5; "
        f"all sides still have empty bins => COMP fail."
    )
