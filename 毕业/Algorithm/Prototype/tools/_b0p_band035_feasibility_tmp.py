# -*- coding: utf-8 -*-
"""B0' read-only feasibility: band035 vs target alpha=20 deg (2a=40).

Does NOT use first_break |Y| for pass/fail. Evaluates whether band035
provides a continuous, sufficiently uniform discrete loading arc.
"""
from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8")

RD = 0.05
BAND = 0.0175
ALPHA_T = 20.0
X_T = RD * math.sin(math.radians(ALPHA_T))
A_BAND = math.degrees(math.asin(min(BAND / RD, 1.0)))
SEEDS = [20260819, 20260820, 20260821, 20260822, 20260823]
PRE = "BR2_BPM_L3XBC_PUREDEM_Rbase_band035"
ROOT = Path("Result")


def cv(vals):
    vals = [v for v in vals if v > 0]
    if len(vals) < 2:
        return float("nan")
    m = sum(vals) / len(vals)
    if m <= 0:
        return float("nan")
    var = sum((v - m) ** 2 for v in vals) / len(vals)
    return math.sqrt(var) / m


def p95(vals):
    vals = sorted(v for v in vals if v > 0)
    if not vals:
        return float("nan")
    i = int(math.ceil(0.95 * len(vals))) - 1
    return vals[max(0, min(i, len(vals) - 1))]


def max_run(idxs):
    if not idxs:
        return 0
    s = sorted(idxs)
    best = run = 1
    for a, b in zip(s, s[1:]):
        if b == a + 1:
            run += 1
            best = max(best, run)
        else:
            run = 1
    return best


def parse_bins(path: Path):
    top, bot = [], []
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            row = {
                "bin": int(r["bin"]),
                "x": float(r["x_center"]),
                "valid": int(r["valid"]),
                "fn_raw": float(r["fn_raw"]),
                "fn_eff": float(r["fn_eff"]),
                "fn_loss": float(r["fn_loss"]),
            }
            (top if r["plate"] == "top" else bot).append(row)
    return top, bot


def side_stats(rows):
    nbin = len(rows)
    # bins whose center is inside target |x|<=X_T
    in_arc = [r for r in rows if abs(r["x"]) <= X_T + 1e-12]
    out_arc = [r for r in rows if abs(r["x"]) > X_T + 1e-12]
    valid_in = [r for r in in_arc if r["valid"] == 1]
    empty_in = [r for r in in_arc if r["valid"] == 0]
    valid_all = [r for r in rows if r["valid"] == 1]
    empty_all = [r for r in rows if r["valid"] == 0]

    n_in = len(in_arc) if in_arc else nbin
    cov = len(valid_in) / n_in if n_in else 0.0

    fn_eff = [r["fn_eff"] for r in valid_in]
    sum_eff_in = sum(r["fn_eff"] for r in valid_in)
    sum_eff_out = sum(r["fn_eff"] for r in out_arc if r["valid"] == 1)
    sum_eff_all = sum_eff_in + sum_eff_out
    out_frac = (sum_eff_out / sum_eff_all) if sum_eff_all > 1e-18 else 0.0

    need_comp = any(r["valid"] == 0 and r["fn_raw"] > 1e-12 for r in in_arc)
    # also flag if any valid bin has large remapped boost
    boost = []
    for r in valid_in:
        if r["fn_raw"] > 1e-12:
            boost.append(r["fn_eff"] / r["fn_raw"])
    max_boost = max(boost) if boost else float("nan")

    empty_idx = [r["bin"] for r in empty_in]
    run = max_run(empty_idx)

    # monopoly: max fn_eff / sum
    mono = (max(fn_eff) / sum(fn_eff)) if fn_eff and sum(fn_eff) > 0 else float("nan")

    return {
        "nbin": nbin,
        "n_in_arc": n_in,
        "n_valid_in": len(valid_in),
        "n_empty_in": len(empty_in),
        "cov": cov,
        "n_sph": len(valid_in),
        "empty_idx": empty_idx,
        "max_empty_run": run,
        "cv": cv(fn_eff),
        "p95": p95(fn_eff),
        "fmax": max(fn_eff) if fn_eff else float("nan"),
        "out_frac": out_frac,
        "need_comp": need_comp,
        "max_boost": max_boost,
        "mono": mono,
        "n_valid_all": len(valid_all),
        "n_empty_all": len(empty_all),
    }


def pick_frames(base: Path):
    """Prefer elastic/stable frames; report early + mid + late (pre-break)."""
    br_path = base / "monitor/ff_break_at_time.csv"
    break_step = None
    if br_path.is_file():
        br = list(csv.DictReader(open(br_path, newline="")))[0]
        break_step = int(float(br["step"]))

    bins = sorted(base.glob("report/mapx_bins_*.csv"))
    steps = [int(p.stem.split("_")[-1]) for p in bins]
    by_s = dict(zip(steps, bins))

    frames = {}
    if 8 in by_s:
        frames["early"] = (8, by_s[8])

    # mid: ~0.5 * break or median of available < break
    if break_step is not None:
        cands = [s for s in steps if 0 < s < break_step]
        if cands:
            target = break_step // 2
            mid_s = min(cands, key=lambda s: abs(s - target))
            frames["mid"] = (mid_s, by_s[mid_s])
            late_s = max(cands)
            frames["late"] = (late_s, by_s[late_s])
    else:
        if steps:
            frames["late"] = (steps[-1], by_s[steps[-1]])

    # ledger peak-eff mid sample
    led_path = base / "monitor/mapx_ledger.csv"
    best_led = None
    if led_path.is_file():
        with open(led_path, newline="") as f:
            for r in csv.DictReader(f):
                s = int(float(r["step"]))
                if break_step is not None and s >= break_step:
                    break
                eff = int(float(r["eff_top"])) + int(float(r["eff_bot"]))
                miss = int(float(r["miss_top"])) + int(float(r["miss_bot"]))
                p = abs(float(r["P_top"])) + abs(float(r["P_bot"]))
                score = (eff, -miss, p)
                if best_led is None or score > best_led[0]:
                    best_led = (score, s, r)
    return frames, break_step, best_led


def gate_side(st):
    # large consecutive empty: run >= 3 or run >= n_in/3
    bad_run = st["max_empty_run"] >= 3 or (
        st["n_in_arc"] > 0 and st["max_empty_run"] >= max(2, st["n_in_arc"] // 3)
    )
    # monopoly: single sphere takes >50% of Fn_eff
    mono_ok = st["mono"] == st["mono"] and st["mono"] <= 0.50
    # still room to improve: CV > 0.15 or mono > 0.30
    room = (st["cv"] == st["cv"] and st["cv"] > 0.15) or (
        st["mono"] == st["mono"] and st["mono"] > 0.30
    )
    g = {
        "cov": st["cov"] >= 0.70,
        "sph": st["n_sph"] >= 6,
        "run": not bad_run,
        "comp": not st["need_comp"],
        "mono": mono_ok,
        "room": room,
    }
    g["all"] = all([g["cov"], g["sph"], g["run"], g["comp"], g["mono"]]) and g["room"]
    # room is required as "Fn still improvable" - if perfectly uniform already, room=False
    # reinterpret: FAIL only if monopolized (no room AND mono high). User said:
    # "Fn分配仍有改善空间，而不是已经被少数球完全垄断"
    # So: must NOT be monopolized; having room to improve is good for doing B.
    # Pass if not monopolized; "room" is informational preference for doing B.
    g["all"] = g["cov"] and g["sph"] and g["run"] and g["comp"] and g["mono"]
    return g


print("=" * 72)
print("B0' FEASIBILITY — band035 vs target alpha=20 (2a=40)")
print("Pass/fail uses contact continuity only (NOT first_break Y).")
print("=" * 72)

print("\n[0] GEOMETRY")
print(f"  BAND_HALF={BAND} ({BAND/RD:.2f} Rd)")
print(f"  a_band={A_BAND:.2f} deg  2a_band={2*A_BAND:.1f} deg")
print(f"  target alpha={ALPHA_T:.0f}  x_target={X_T:.6f}")
print(f"  geometry covers +/-20? {'PASS' if BAND + 1e-15 >= X_T else 'FAIL'}")

# Primary evaluation frame: mid (elastic), fallback late
primary_label = "mid"

seed_pass = []
print("\n[PRIMARY FRAME = mid elastic / pre-break]")
print(
    f"{'seed':>10} {'fr':5} {'side':4} {'nin':3} {'val':3} {'emp':3} "
    f"{'cov%':5} {'sph':3} {'run':3} {'CV':5} {'P95':8} {'max':8} "
    f"{'out%':5} {'mono':5} {'comp':4} {'gates'}"
)

detail_rows = []

for seed in SEEDS:
    base = ROOT / f"{PRE}_s{seed}u"
    frames, br_step, best_led = pick_frames(base)
    # choose primary
    if primary_label in frames:
        label = primary_label
    elif "late" in frames:
        label = "late"
    else:
        label = next(iter(frames))
    step, path = frames[label]
    top, bot = parse_bins(path)
    print(f"\n  seed {seed}  frame={label}@{step}  (break={br_step})")
    if best_led:
        r = best_led[2]
        print(
            f"  ledger best-eff step={best_led[1]} "
            f"effT/B={r['eff_top']}/{r['eff_bot']} "
            f"missT/B={r['miss_top']}/{r['miss_bot']}"
        )
    ok_seed = True
    for rows, side in ((top, "top"), (bot, "bot")):
        st = side_stats(rows)
        g = gate_side(st)
        if not g["all"]:
            ok_seed = False
        flags = (
            f"{'cov' if g['cov'] else 'COV!'}|"
            f"{'sph' if g['sph'] else 'SPH!'}|"
            f"{'run' if g['run'] else 'RUN!'}|"
            f"{'noc' if g['comp'] else 'COMP!'}|"
            f"{'mon' if g['mono'] else 'MON!'}"
        )
        print(
            f"{seed:10d} {label:5} {side:4} {st['n_in_arc']:3d} {st['n_valid_in']:3d} "
            f"{st['n_empty_in']:3d} {100*st['cov']:5.1f} {st['n_sph']:3d} "
            f"{st['max_empty_run']:3d} {st['cv']:5.3f} {st['p95']:8.1f} "
            f"{st['fmax']:8.1f} {100*st['out_frac']:5.1f} {st['mono']:5.3f} "
            f"{'Y' if st['need_comp'] else 'N':4} {flags}"
        )
        detail_rows.append((seed, label, side, st, g))

    # also print early for reference
    if "early" in frames and label != "early":
        es, ep = frames["early"]
        et, eb = parse_bins(ep)
        print(f"  ref early@{es}:", end="")
        for rows, side in ((et, "T"), (eb, "B")):
            st = side_stats(rows)
            print(
                f" {side} cov={100*st['cov']:.0f}% sph={st['n_sph']} "
                f"run={st['max_empty_run']} comp={'Y' if st['need_comp'] else 'N'}",
                end="",
            )
        print()
    seed_pass.append(ok_seed)

print("\n[AGGREGATE @ primary frame]")
covs = [st["cov"] for _, _, _, st, _ in detail_rows]
sphs = [st["n_sph"] for _, _, _, st, _ in detail_rows]
runs = [st["max_empty_run"] for _, _, _, st, _ in detail_rows]
cvs = [st["cv"] for _, _, _, st, _ in detail_rows if st["cv"] == st["cv"]]
monos = [st["mono"] for _, _, _, st, _ in detail_rows if st["mono"] == st["mono"]]
comps = sum(1 for _, _, _, st, _ in detail_rows if st["need_comp"])
outs = [st["out_frac"] for _, _, _, st, _ in detail_rows]

print(f"  cov%     : {min(covs)*100:.1f}-{max(covs)*100:.1f}  mean={sum(covs)/len(covs)*100:.1f}")
print(f"  sph/side : {min(sphs)}-{max(sphs)}  mean={sum(sphs)/len(sphs):.1f}")
print(f"  max empty run: {min(runs)}-{max(runs)}")
print(f"  Fn CV    : {min(cvs):.3f}-{max(cvs):.3f}" if cvs else "  Fn CV: n/a")
print(f"  mono frac: {min(monos):.3f}-{max(monos):.3f}" if monos else "  mono: n/a")
print(f"  out-of-arc load frac: {min(outs)*100:.2f}-{max(outs)*100:.2f}%")
print(f"  sides needing compensation: {comps}/{len(detail_rows)}")
print(f"  seeds with BOTH sides PASS: {sum(seed_pass)}/{len(SEEDS)}")

print("\n[GATES]")
print("  cov>=70% | sph>=6 | no large empty run | no virtual comp | not monopolized(mono<=0.5)")

print("\n[VERDICT]")
geo_ok = BAND + 1e-15 >= X_T
if not geo_ok:
    print("  B0' FAIL: geometry still cannot host +/-20 deg.")
elif all(seed_pass):
    print("  B0' PASS: band035 provides usable 2a~40 discrete arc.")
    print("  => OK to implement B (alpha=20 Hondros/uniform arc allocation).")
    print("  Note: residual Fn CV means B still has improvement room.")
else:
    n = sum(seed_pass)
    print(f"  B0' FAIL: only {n}/{len(SEEDS)} seeds pass both plates.")
    print("  => Do NOT implement B yet; consider band050 (wider DEM window).")
    # diagnose dominant failures
    fail_c = sum(1 for *_, g in detail_rows if not g["cov"])
    fail_s = sum(1 for *_, g in detail_rows if not g["sph"])
    fail_r = sum(1 for *_, g in detail_rows if not g["run"])
    fail_p = sum(1 for *_, g in detail_rows if not g["comp"])
    fail_m = sum(1 for *_, g in detail_rows if not g["mono"])
    print(
        f"  fail counts (sides): COV={fail_c} SPH={fail_s} RUN={fail_r} "
        f"COMP={fail_p} MON={fail_m}"
    )
