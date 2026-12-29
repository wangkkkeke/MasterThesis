# -*- coding: utf-8 -*-
"""Arc-bin force mapping audit (read-only).

For target alpha=20 deg arc: theta -> nearest FREE -> g_radial ->
geometric coverage -> mapx assigned arc/force (pre/post remap).
No new spheres, no Builder/packing/Bond/fracture.
"""
from __future__ import annotations

import csv
import math
import sys
from pathlib import Path
import importlib.util
from collections import defaultdict

sys.stdout.reconfigure(encoding="utf-8")

spec = importlib.util.spec_from_file_location(
    "pks", "tools/puredem_prebreak_strata_kinematics.py"
)
pks = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pks)

RD = 0.05
ALPHA_DEG = 20.0
ALPHA = math.radians(ALPHA_DEG)
BAND = 0.0175  # band035: covers +/-20
SEED = 20260819
STEP_PREF = 1234  # has mapx dump near mid/pre-break
BASE = Path(f"Result/BR2_BPM_L3XBC_PUREDEM_Rbase_band035_s{SEED}u")
HULL_EPS = 1.0e-4


def cv(vals):
    vals = [v for v in vals if v > 0]
    if len(vals) < 2:
        return float("nan")
    m = sum(vals) / len(vals)
    return math.sqrt(sum((v - m) ** 2 for v in vals) / len(vals)) / m


def load_bins(path):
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


def load_hits(path):
    top, bot = [], []
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            row = {
                "id": int(r["id"]),
                "x": float(r["x"]),
                "y": float(r["y"]),
                "R": float(r["R"]),
                "gap": float(r["gap_circle"]),
                "fn": float(r["fn"]),
            }
            (top if r["plate"] == "top" else bot).append(row)
    return top, bot


def free_list(pts, mm, rad, y_sign):
    out = []
    for i in range(len(pts)):
        if mm[i] != 1:
            continue
        x, y = pts[i][0], pts[i][1]
        if y * y_sign <= 0:
            continue
        if abs(x) > BAND + rad[i]:
            continue
        R = rad[i]
        r = math.hypot(x, y)
        gap = RD - (r + R)
        th = math.atan2(x, y * y_sign)
        out.append({"id": i, "x": x, "y": y, "R": R, "gap": gap, "th": th, "r": r})
    return out


def nearest(frees, th_q, x_q, y_q):
    """Nearest FREE by Euclidean distance to arc point (x_q,y_q)."""
    best = None
    best_d = 1e300
    for f in frees:
        d = math.hypot(f["x"] - x_q, f["y"] - y_q)
        if d < best_d:
            best_d = d
            best = f
    return best, best_d


def geom_coverage_rad(f):
    """Angular half-width of sphere projected on circle ~ atan(R/r)."""
    return 2.0 * math.atan2(f["R"], max(f["r"], 1e-12))


def reconstruct_assignment(bins, hits, frees, y_sign):
    """Match each valid bin to a hit sphere by x proximity; empty bins unassigned."""
    # build bin edges from centers
    xs = [b["x"] for b in bins]
    n = len(bins)
    if n < 2:
        width = 2 * BAND / max(n, 1)
    else:
        width = xs[1] - xs[0]
    x_lo = xs[0] - 0.5 * width

    # assign hit to nearest valid bin by x
    bin_sphere = {}
    for h in hits:
        # find bin whose center closest to h.x among valid, or any
        ib = int(math.floor((h["x"] - x_lo) / width))
        ib = max(0, min(n - 1, ib))
        bin_sphere[ib] = h

    # also verify with frees for empty bins: who would be nearest on arc
    rows = []
    for b in bins:
        ib = b["bin"]
        x = b["x"]
        # theta of bin center on circle
        # x = Rd*sin(th) => th = asin(x/Rd)
        th = math.asin(max(-1.0, min(1.0, x / RD)))
        y_arc = y_sign * math.sqrt(max(0.0, RD * RD - x * x))
        # theoretical arc point
        fnear, d_pt = nearest(frees, th, x, y_arc)
        g_radial = fnear["gap"] if fnear else float("nan")
        cov = geom_coverage_rad(fnear) if fnear else 0.0

        hit = bin_sphere.get(ib)
        # ideal bin arc length: width in x maps to dth = width/(Rd*cos(th))
        dth_bin = width / max(RD * math.cos(th), 1e-12)
        # Hertz weight relative (for info): sh = sqrt(1-(th/a)^2)
        u = th / ALPHA
        sh = math.sqrt(max(0.0, 1.0 - u * u)) if abs(u) <= 1 else 0.0

        rows.append(
            {
                "bin": ib,
                "theta_deg": math.degrees(th),
                "x": x,
                "y_arc": y_arc,
                "valid": b["valid"],
                "fn_raw": b["fn_raw"],
                "fn_eff": b["fn_eff"],
                "fn_loss": b["fn_loss"],
                "dth_bin": dth_bin,
                "sh": sh,
                "nearest_id": fnear["id"] if fnear else -1,
                "nearest_th": math.degrees(fnear["th"]) if fnear else float("nan"),
                "g_radial": g_radial,
                "cov_rad": cov,
                "cov_deg": math.degrees(cov),
                "hull_ok": 1 if (fnear and fnear["gap"] < HULL_EPS) else 0,
                "hit_id": hit["id"] if hit else -1,
                "hit_fn": hit["fn"] if hit else 0.0,
                "hit_gap": hit["gap"] if hit else float("nan"),
            }
        )
    return rows, width, x_lo


def sphere_force_budget(rows, hits):
    """Per-sphere: arc from bins where it is hit owner; raw vs eff."""
    # map hit id -> list of bins that use it (valid bins with matching hit)
    by_id = defaultdict(lambda: {"bins": [], "fn_raw_own": 0.0, "fn_eff": 0.0, "dth_own": 0.0})
    # first: raw ownership = valid bins only get raw in their bin
    hit_by_bin = {r["bin"]: r["hit_id"] for r in rows if r["hit_id"] >= 0}
    for r in rows:
        hid = r["hit_id"]
        if hid < 0:
            continue
        by_id[hid]["bins"].append(r["bin"])
        by_id[hid]["fn_raw_own"] += r["fn_raw"]  # raw that landed in its bin before remap out
        by_id[hid]["dth_own"] += r["dth_bin"]
        by_id[hid]["fn_eff"] = r["hit_fn"]  # total after remap (from hits)

    # remap inflow: empty bin raw redistributed — approximate by fn_eff - fn_raw_own
    for hid, d in by_id.items():
        d["fn_remap_in"] = d["fn_eff"] - d["fn_raw_own"]
        d["arc_eff_equiv"] = (
            d["dth_own"] * (d["fn_eff"] / d["fn_raw_own"])
            if d["fn_raw_own"] > 1e-12
            else float("nan")
        )
    return by_id


def ideal_uniform_forces(n_sphere_eff, total_P):
    if n_sphere_eff <= 0:
        return []
    return [total_P / n_sphere_eff] * n_sphere_eff


print("=" * 78)
print(f"ARC MAPPING AUDIT  alpha=+/-{ALPHA_DEG}  band035 seed={SEED} step~{STEP_PREF}")
print("Ideal continuous arc vs L3XBC discrete mapx (read-only)")
print("=" * 78)

bins_path = BASE / f"report/mapx_bins_{STEP_PREF:06d}.csv"
hits_path = BASE / f"report/mapx_hits_{STEP_PREF:06d}.csv"
top_b, bot_b = load_bins(bins_path)
top_h, bot_h = load_hits(hits_path)

# particle positions at same step (or nearest)
avail = pks.list_bond_steps(BASE / "vtk")
cands = [s for s in avail if s <= STEP_PREF]
step_u = max(cands) if cands else 0
pts, _, _, _ = pks.parse_vtk_unstructured(BASE / f"vtk/Particle_step_{step_u:06d}.vtk")
_, _, _, pd0 = pks.parse_vtk_unstructured(BASE / "vtk/Particle_step_000000.vtk")
mm = [int(v) for v in pd0["motion_mode"]]
rad = [float(v) for v in pd0["radius"]]

for plate, bins, hits, ys in (
    ("TOP", top_b, top_h, +1),
    ("BOT", bot_b, bot_h, -1),
):
    frees = free_list(pts, mm, rad, ys)
    rows, width, x_lo = reconstruct_assignment(bins, hits, frees, ys)
    # filter bins whose |theta|<=20 (all should be for band035)
    rows = [r for r in rows if abs(r["theta_deg"]) <= ALPHA_DEG + 0.5]

    print(f"\n{'='*78}")
    print(f"[{plate}] vtk@{step_u}  nbin={len(rows)}  width={width:.4e}  "
          f"carriers={len(hits)}")
    print(
        f"{'bin':>3} {'θ°':>7} {'x':>9} {'nearID':>6} {'θsph':>7} "
        f"{'g_rad':>9} {'hull':>4} {'cov°':>6} {'dθbin°':>7} "
        f"{'Fn_raw':>9} {'Fn_eff':>9} {'hitID':>6} {'owner?'}"
    )
    for r in rows:
        owner = "Y" if (r["valid"] == 1 and r["hit_id"] >= 0) else (
            "remap→" if r["valid"] == 0 else "N"
        )
        print(
            f"{r['bin']:3d} {r['theta_deg']:7.2f} {r['x']:9.4e} {r['nearest_id']:6d} "
            f"{r['nearest_th']:7.2f} {r['g_radial']:9.3e} {r['hull_ok']:4d} "
            f"{r['cov_deg']:6.2f} {math.degrees(r['dth_bin']):7.2f} "
            f"{r['fn_raw']:9.1f} {r['fn_eff']:9.1f} {r['hit_id']:6d} {owner}"
        )

    # sphere budget
    bud = sphere_force_budget(rows, hits)
    print(f"\n  --- per carrier sphere (remap预算) ---")
    print(
        f"  {'id':>6} {'nbin':>4} {'Σdθ_own°':>9} {'Fn_raw_own':>10} "
        f"{'Fn_eff':>10} {'Δremap':>10} {'arc_eff_eq°':>11}"
    )
    for hid in sorted(bud.keys()):
        d = bud[hid]
        print(
            f"  {hid:6d} {len(d['bins']):4d} {math.degrees(d['dth_own']):9.2f} "
            f"{d['fn_raw_own']:10.1f} {d['fn_eff']:10.1f} {d['fn_remap_in']:10.1f} "
            f"{math.degrees(d['arc_eff_equiv']) if d['arc_eff_equiv']==d['arc_eff_equiv'] else float('nan'):11.2f}"
        )

    # totals & CV
    fn_raw = [r["fn_raw"] for r in rows]
    fn_eff_bin = [r["fn_eff"] for r in rows if r["valid"] == 1]
    fn_sph = [h["fn"] for h in hits]
    P_raw = sum(fn_raw)
    P_eff = sum(fn_sph)
    # ideal continuous: sample Hertz/uniform on same bins
    # uniform load density on arc: each bin gets P_raw * (dth/sum dth)
    sum_dth = sum(r["dth_bin"] for r in rows)
    ideal_u = [P_raw * (r["dth_bin"] / sum_dth) for r in rows]
    # Hertz-shaped ideal (proportional to sh*dth already in fn_raw)
    ideal_h = list(fn_raw)  # fn_raw IS the continuous Hertz discrete integral

    print(f"\n  --- CV comparison ---")
    print(f"  ΣFn_raw (continuous→bins) = {P_raw:.4e}")
    print(f"  ΣFn_eff (on carriers)     = {P_eff:.4e}  "
          f"(ratio={P_eff/P_raw if P_raw else float('nan'):.4f})")
    print(f"  CV(Fn_raw per bin)        = {cv(fn_raw):.4f}  [ideal Hertz on bins]")
    print(f"  CV(ideal uniform per bin) = {cv(ideal_u):.4f}")
    print(f"  CV(Fn_eff valid bins)     = {cv(fn_eff_bin):.4f}  [after remap, occupied only]")
    print(f"  CV(Fn per carrier sphere) = {cv(fn_sph):.4f}  [what DEM actually feels]")
    print(f"  empty bins                = {sum(1 for r in rows if r['valid']==0)}/{len(rows)}")
    print(f"  carrier count             = {len(hits)}")

    # why few spheres represent full arc
    empty_raw = sum(r["fn_raw"] for r in rows if r["valid"] == 0)
    print(f"\n  --- why {len(hits)} spheres represent full {2*ALPHA_DEG:.0f} deg arc ---")
    print(f"  1. Continuous Hertz integral is first lumped into {len(rows)} x-bins.")
    print(f"  2. Only hull-gated FREE (gap<{HULL_EPS}) may own a bin.")
    print(f"  3. Empty bins ({sum(1 for r in rows if r['valid']==0)}) still hold "
          f"{empty_raw:.1f} raw force ({100*empty_raw/P_raw if P_raw else 0:.1f}% of arc load).")
    print(f"  4. L3XBC remaps that empty-bin load to adjacent owners → "
          f"carriers absorb neighbors' arc.")
    print(f"  5. Hence {len(hits)} spheres carry ~100% of P, each representing "
          f"own bin plus remapped angular width.")

print(
    """
========================================================================
ONE-LINE MAP (schema)
  θ → nearest FREE → g_radial → geom cov → Fn_raw(bin) → Fn_eff(after remap)
========================================================================
"""
)
