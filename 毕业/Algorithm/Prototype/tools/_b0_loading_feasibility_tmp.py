# -*- coding: utf-8 -*-
"""B0 read-only feasibility: strip025 vs target alpha=20 deg (2a=40)."""
from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8")

RD = 0.05
BAND = 0.0125
ALPHA_T = 20.0  # target half-angle deg
X_T = RD * math.sin(math.radians(ALPHA_T))  # 0.017101
A_BAND = math.degrees(math.asin(BAND / RD))  # ~14.48
SEEDS = [20260819, 20260820, 20260821, 20260822, 20260823]
PRE = "BR2_BPM_L3XBC_PUREDEM_Rbase_band025"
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
    i = max(0, min(i, len(vals) - 1))
    return vals[i]


def latest_mapx_bins(base: Path, step: int):
    reps = sorted(base.glob("report/mapx_bins_*.csv"))
    if not reps:
        return None, -1
    # prefer largest step <= break
    best = None
    best_s = -1
    for p in reps:
        s = int(p.stem.split("_")[-1])
        if s <= step and s >= best_s:
            best_s = s
            best = p
    if best is None:
        best = reps[-1]
        best_s = int(best.stem.split("_")[-1])
    return best, best_s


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


def side_stats(rows, plate):
    nbin = len(rows)
    # bins whose |x| is inside target arc projection (always true for BAND<X_T)
    # Ideal target-arc bins if window were X_T: estimate missing outer fraction
    valid = [r for r in rows if r["valid"] == 1]
    empty = [r for r in rows if r["valid"] == 0]
    # coverage among existing bins
    cov = len(valid) / nbin if nbin else 0.0
    # target-arc geometric coverage: BAND angle / ALPHA_T
    # plus: fraction of ideal x-span covered
    geo_frac = BAND / X_T
    fn_eff = [r["fn_eff"] for r in valid]
    fn_raw_all = [r["fn_raw"] for r in rows]
    # compensation: bins with valid but |fn_loss| significant, or empty with fn_raw>0 remapped
    need_comp = any(r["valid"] == 0 and r["fn_raw"] > 1e-12 for r in rows)
    # empty bin indices
    empty_idx = [r["bin"] for r in empty]
    # clustered empties: consecutive runs
    clustered = False
    if len(empty_idx) >= 2:
        empty_idx_s = sorted(empty_idx)
        run = 1
        for a, b in zip(empty_idx_s, empty_idx_s[1:]):
            if b == a + 1:
                run += 1
                if run >= 2:
                    clustered = True
            else:
                run = 1
    xmax = max(abs(r["x"]) for r in rows) if rows else 0.0
    # edge of window ~ BAND; a_eff from max |x_center|+half_bin
    a_from_xmax = math.degrees(math.asin(min(BAND / RD, 1.0)))
    return {
        "plate": plate,
        "nbin": nbin,
        "n_valid": len(valid),
        "n_empty": len(empty),
        "cov": cov,
        "n_sphere_proxy": len(valid),  # 1 sphere per valid bin in L3XBC
        "cv_fn_eff": cv(fn_eff),
        "p95_fn_eff": p95(fn_eff),
        "sum_fn_eff": sum(fn_eff),
        "sum_fn_raw": sum(fn_raw_all),
        "need_comp": need_comp,
        "empty_bins": empty_idx,
        "empty_clustered": clustered,
        "a_window_deg": a_from_xmax,
        "geo_frac_vs_20": geo_frac,
        "xmax_bin": xmax,
    }


def ledger_at_step(base: Path, step: int):
    path = base / "monitor/mapx_ledger.csv"
    last = None
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            s = int(float(r["step"]))
            if s <= step:
                last = r
            else:
                break
    return last


print("=" * 72)
print("B0 FEASIBILITY AUDIT — strip025 vs target alpha=20 deg (2a=40)")
print("=" * 72)
print("\n[0] GEOMETRY GATE (independent of seeds)")
print(f"  BAND_HALF = {BAND} = {BAND/RD:.2f} Rd")
print(f"  a_band = asin(BAND/Rd) = {A_BAND:.2f} deg  => 2a_band = {2*A_BAND:.1f} deg")
print(f"  target alpha = {ALPHA_T:.0f} deg  => 2a = {2*ALPHA_T:.0f} deg")
print(f"  x_target = Rd*sin(20) = {X_T:.6f}  vs BAND = {BAND:.6f}")
print(f"  deficit = {X_T - BAND:.6f} m = {(X_T-BAND)/RD:.3f} Rd")
print(f"  geometric coverage of target arc = a_band/alpha = {A_BAND/ALPHA_T*100:.1f}%")
geo_pass = BAND + 1e-15 >= X_T
print(f"  GEOMETRY can cover +/-20 deg? {'PASS' if geo_pass else 'FAIL'}")

print("\n[1-6] PER-SEED mapx_bins near first_break")
print(
    f"{'seed':>10} {'side':4} {'nbin':4} {'valid':5} {'empty':5} "
    f"{'cov%':5} {'sph':3} {'CVeff':6} {'P95eff':8} {'comp':4} {'empties':12}"
)

rows_out = []
all_pass_flags = []

for seed in SEEDS:
    base = ROOT / f"{PRE}_s{seed}u"
    br = list(csv.DictReader(open(base / "monitor/ff_break_at_time.csv", newline="")))[0]
    step = int(float(br["step"]))
    yf = abs(float(br["y_over_Rd"]))
    bins_path, bs = latest_mapx_bins(base, step)
    top, bot = parse_bins(bins_path)
    led = ledger_at_step(base, step)
    print(f"\n  --- seed {seed} first_break step={step} |Y|/Rd={yf:.3f} "
          f"mapx_bins@{bs} ---")
    seed_ok = True
    for rows, name in ((top, "top"), (bot, "bot")):
        st = side_stats(rows, name)
        rows_out.append((seed, st))
        # gates per side
        g_cov = st["cov"] >= 0.70
        g_sph = st["n_sphere_proxy"] >= 6
        g_empty = (not st["empty_clustered"]) and st["n_empty"] <= max(1, st["nbin"] // 5)
        g_comp = not st["need_comp"]
        side_ok = g_cov and g_sph and g_empty and g_comp and geo_pass
        if not side_ok:
            seed_ok = False
        print(
            f"{seed:10d} {name:4} {st['nbin']:4d} {st['n_valid']:5d} {st['n_empty']:5d} "
            f"{100*st['cov']:5.1f} {st['n_sphere_proxy']:3d} {st['cv_fn_eff']:6.3f} "
            f"{st['p95_fn_eff']:8.1f} {'Y' if st['need_comp'] else 'N':4} "
            f"{str(st['empty_bins']):12} "
            f"[{'cov' if g_cov else 'COV!'}|"
            f"{'sph' if g_sph else 'SPH!'}|"
            f"{'emp' if g_empty else 'EMP!'}|"
            f"{'noc' if g_comp else 'COMP!'}]"
        )
    if led:
        print(
            f"  ledger@{led['step']}: effT/B={led['eff_top']}/{led['eff_bot']} "
            f"missT/B={led['miss_top']}/{led['miss_bot']} "
            f"lossT/B={float(led['loss_top']):.3e}/{float(led['loss_bot']):.3e}"
        )
    # also hits file for actual contact sphere count
    hits = base / f"report/mapx_hits_{bs:06d}.csv"
    if hits.is_file():
        nt = nb = 0
        with open(hits, newline="") as f:
            for r in csv.DictReader(f):
                if r["plate"] == "top":
                    nt += 1
                else:
                    nb += 1
        print(f"  mapx_hits contacts top/bot = {nt}/{nb}")
    all_pass_flags.append(seed_ok)

print("\n[SUMMARY] B0 PASS GATES")
print("  Gate1 bin coverage >=70% (existing bins in BAND window)")
print("  Gate2 effective load spheres/side >=6")
print("  Gate3 no concentrated empty bins")
print("  Gate4 no missing-bin virtual compensation needed")
print("  Gate0 geometry: BAND covers target +/-20 deg")
print(f"  Gate0 geometry: {'PASS' if geo_pass else 'FAIL (a_band=14.5 < 20)'}")
n_ok = sum(1 for x in all_pass_flags if x)
print(f"  Seeds fully passing all gates: {n_ok}/{len(SEEDS)}")

# aggregate
covs = [st["cov"] for _, st in rows_out]
sphs = [st["n_sphere_proxy"] for _, st in rows_out]
comps = sum(1 for _, st in rows_out if st["need_comp"])
print(f"  cov range: {min(covs)*100:.1f}-{max(covs)*100:.1f}%  "
      f"mean={sum(covs)/len(covs)*100:.1f}%")
print(f"  spheres/side range: {min(sphs)}-{max(sphs)}  "
      f"mean={sum(sphs)/len(sphs):.1f}")
print(f"  sides needing compensation: {comps}/{len(rows_out)}")

print("\n[VERDICT]")
if not geo_pass:
    print("  B0 FAIL on geometry: BAND_HALF=0.0125 cannot host alpha=20 deg arc.")
    print("  Realized window ~+/-14.5 deg (2a~29 deg); target +/-20 (2a=40) "
          "needs x_half>=0.0171 (~band035).")
    print("  => Do NOT implement pure B on strip025 alone.")
    print("  => Upgrade path per plan: A+B with BAND_HALF=0.0175 (band035) + B.")
else:
    if n_ok == len(SEEDS):
        print("  B0 PASS: proceed to implement B on strip025.")
    else:
        print("  B0 FAIL on contact quality gates; see per-seed flags.")
        print("  Consider A+B even if geometry ok.")

print("\n[NOTE] Current L3XBC already remaps empty-bin fn_raw to neighbors")
print("  (fn_eff can exceed fn_raw). That is exactly the 'virtual compensation'")
print("  Gate4 rejects. Pure B without widening cannot create bins outside BAND.")
