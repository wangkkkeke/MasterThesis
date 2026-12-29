# -*- coding: utf-8 -*-
"""Offline L3XBC arc-mapping replay: M0 / M1 / M2 (no C changes).

M0: current hard remap (empty bin -> adjacent owners)
M1: each bin's Fn_raw split to 1-3 local FREE by angle/gap weights
M2: M1 + (theta_max, g_max); excess recorded as uncovered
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
ALPHA = math.radians(20.0)
BAND = 0.0175
RMEAN = 0.0020
# locality scales from particle angular size
THETA_MAX = 2.0 * math.atan2(RMEAN, RD)  # ~2 particle half-widths ~ 4.6 deg
G_MAX = 2.0 * RMEAN  # radial locality for candidates
K_NEIGH = 3  # M1/M2 max spheres per bin
SEEDS = [20260819, 20260820, 20260821, 20260822, 20260823]
PRE = "BR2_BPM_L3XBC_PUREDEM_Rbase_band035"
ROOT = Path("Result")
HULL_EPS = 1.0e-4


def cv(vals):
    vals = [v for v in vals if v > 0]
    if len(vals) < 2:
        return float("nan")
    m = sum(vals) / len(vals)
    return math.sqrt(sum((v - m) ** 2 for v in vals) / len(vals)) / m


def load_bins(path):
    out = {"top": [], "bot": []}
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            out[r["plate"]].append(
                {
                    "bin": int(r["bin"]),
                    "x": float(r["x_center"]),
                    "valid": int(r["valid"]),
                    "fn_raw": float(r["fn_raw"]),
                    "fn_eff": float(r["fn_eff"]),
                }
            )
    return out


def frees_at(base, step, y_sign):
    avail = pks.list_bond_steps(base / "vtk")
    cands = [s for s in avail if s <= step]
    su = max(cands) if cands else 0
    pts, _, _, _ = pks.parse_vtk_unstructured(base / f"vtk/Particle_step_{su:06d}.vtk")
    _, _, _, pd0 = pks.parse_vtk_unstructured(base / "vtk/Particle_step_000000.vtk")
    mm = [int(v) for v in pd0["motion_mode"]]
    rad = [float(v) for v in pd0["radius"]]
    out = []
    for i in range(len(pts)):
        if mm[i] != 1:
            continue
        x, y = pts[i][0], pts[i][1]
        if y * y_sign <= 0:
            continue
        R = rad[i]
        if abs(x) > BAND + R:
            continue
        th = math.atan2(x, y * y_sign)
        if abs(th) > ALPHA + math.radians(2):
            continue
        r = math.hypot(x, y)
        gap = RD - (r + R)
        out.append({"id": i, "x": x, "y": y, "R": R, "th": th, "gap": gap, "r": r})
    return out, su


def bin_theta(x):
    return math.asin(max(-1.0, min(1.0, x / RD)))


def pick_mapx_step(base):
    bins = sorted(base.glob("report/mapx_bins_*.csv"))
    if not bins:
        return None
    br = list(csv.DictReader(open(base / "monitor/ff_break_at_time.csv", newline="")))[0]
    brs = int(float(br["step"]))
    steps = [int(p.stem.split("_")[-1]) for p in bins]
    pre = [s for s in steps if s < brs]
    return max(pre) if pre else max(steps)


def weights_m1(bin_th, cands, use_gmax=False):
    """Angle + radial weights; return list (id, w) normalized or empty."""
    scored = []
    for f in cands:
        dth = abs(f["th"] - bin_th)
        if dth > THETA_MAX:
            continue
        if use_gmax and f["gap"] > G_MAX:
            continue
        # prefer small |dth| and small gap (near wall)
        # w ~ exp(-dth/th_char) * exp(-max(gap,0)/g_char)
        th_char = 0.5 * THETA_MAX
        g_char = max(0.5 * RMEAN, 1e-6)
        w = math.exp(-dth / th_char) * math.exp(-max(f["gap"], 0.0) / g_char)
        if w <= 0:
            continue
        scored.append((f["id"], w, f))
    if not scored:
        return []
    scored.sort(key=lambda t: -t[1])
    scored = scored[:K_NEIGH]
    s = sum(t[1] for t in scored)
    return [(i, w / s, f) for i, w, f in scored]


def replay_side(bins, frees, mode):
    """Return dict id->Fn, uncovered, n_carriers, metrics helpers."""
    Fn = defaultdict(float)
    uncovered = 0.0
    assigned_bins = 0
    multi_bins = 0
    remap_like = 0.0  # force that went to spheres not owning hull in that bin (M0)
    P = 0.0

    xs = [b["x"] for b in bins]
    width = (xs[1] - xs[0]) if len(xs) > 1 else (2 * BAND / max(len(bins), 1))

    # M0: rebuild owner per bin like L3XBC (hull-gated best in x-bin)
    x_lo = xs[0] - 0.5 * width
    owners = {}
    for b in bins:
        ib = b["bin"]
        best = None
        best_gap = 1e300
        for f in frees:
            # sphere x in this bin?
            ibf = int(math.floor((f["x"] - x_lo) / width))
            ibf = max(0, min(len(bins) - 1, ibf))
            if ibf != ib:
                continue
            if f["gap"] >= HULL_EPS:
                continue
            if f["gap"] < best_gap:
                best_gap = f["gap"]
                best = f["id"]
        owners[ib] = best

    # M0 hard remap to adjacent owners (mirror L3XBC)
    if mode == "M0":
        Fn_bin = {b["bin"]: 0.0 for b in bins}
        for b in bins:
            ib = b["bin"]
            raw = b["fn_raw"]
            P += raw
            if owners[ib] is not None:
                Fn_bin[ib] += raw
            else:
                # remap to neighbors
                left, right = ib - 1, ib + 1
                lo = owners.get(left)
                ro = owners.get(right)
                if lo is not None and ro is not None:
                    wl = bins[left]["fn_raw"] if bins[left]["fn_raw"] > 0 else 1.0
                    wr = bins[right]["fn_raw"] if bins[right]["fn_raw"] > 0 else 1.0
                    Fn_bin[left] += raw * (wl / (wl + wr))
                    Fn_bin[right] += raw * (wr / (wl + wr))
                    remap_like += raw
                elif lo is not None:
                    Fn_bin[left] += raw
                    remap_like += raw
                elif ro is not None:
                    Fn_bin[right] += raw
                    remap_like += raw
                else:
                    uncovered += raw
        for ib, fval in Fn_bin.items():
            oid = owners.get(ib)
            if oid is not None and fval > 0:
                Fn[oid] += fval
                assigned_bins += 1
        return Fn, uncovered, remap_like, P, assigned_bins, multi_bins

    # M1 / M2
    for b in bins:
        raw = b["fn_raw"]
        P += raw
        th = bin_theta(b["x"])
        use_g = mode == "M2"
        wlist = weights_m1(th, frees, use_gmax=use_g)
        if not wlist:
            uncovered += raw
            continue
        assigned_bins += 1
        if len(wlist) > 1:
            multi_bins += 1
        # M2: if nearest too far, already filtered; if empty -> uncovered
        for sid, w, _f in wlist:
            Fn[sid] += raw * w
        # count force that would have been "remap-like" if owner alone:
        # if no hull owner in bin, treat all as redistributed locally
        if owners[b["bin"]] is None:
            remap_like += raw
        elif len(wlist) > 1 or wlist[0][0] != owners[b["bin"]]:
            # shared or redirected
            own = owners[b["bin"]]
            share_others = sum(raw * w for sid, w, _ in wlist if sid != own)
            remap_like += share_others

    return Fn, uncovered, remap_like, P, assigned_bins, multi_bins


def metrics(Fn, uncovered, remap_like, P, frees):
    vals = [v for v in Fn.values() if v > 0]
    n = len(vals)
    if P <= 0:
        return {}
    # effective arc coverage: union of angular half-widths of carriers
    carriers = [f for f in frees if Fn.get(f["id"], 0) > 0]
    # rough: fraction of bins conceptually covered ~ n * mean_cov / 40deg
    covs = [2 * math.atan2(f["R"], max(f["r"], 1e-12)) for f in carriers]
    arc_cov = min(1.0, sum(covs) / (2 * ALPHA)) if covs else 0.0
    return {
        "n_car": n,
        "cv": cv(vals),
        "fmax": max(vals) if vals else 0.0,
        "fmax_frac": (max(vals) / P) if vals else 0.0,
        "uncovered_frac": uncovered / P,
        "remap_frac": remap_like / P,
        "arc_cov": arc_cov,
        "sum_fn": sum(vals),
        "P": P,
    }


print("=" * 78)
print("OFFLINE MAPPING REPLAY  M0/M1/M2   band035  alpha=+/-20")
print(f"THETA_MAX={math.degrees(THETA_MAX):.2f} deg  "
      f"G_MAX={G_MAX:.4e} (=2 Rmean)  K={K_NEIGH}")
print("=" * 78)

# aggregate per mode
agg = {m: {"top": [], "bot": []} for m in ("M0", "M1", "M2")}

for seed in SEEDS:
    base = ROOT / f"{PRE}_s{seed}u"
    step = pick_mapx_step(base)
    if step is None:
        print(f"seed {seed}: no mapx_bins")
        continue
    bins_all = load_bins(base / f"report/mapx_bins_{step:06d}.csv")
    print(f"\n--- seed {seed} mapx@{step} ---")
    print(
        f"{'mode':4} {'side':4} {'Ncar':4} {'CV':6} {'Fmax/P':7} "
        f"{'unmap%':7} {'remap%':7} {'arcCov%':8}"
    )
    for side, ys in (("top", +1), ("bot", -1)):
        frees, _ = frees_at(base, step, ys)
        bins = bins_all[side]
        for mode in ("M0", "M1", "M2"):
            Fn, unc, rem, P, ab, mb = replay_side(bins, frees, mode)
            m = metrics(Fn, unc, rem, P, frees)
            agg[mode][side].append(m)
            print(
                f"{mode:4} {side:4} {m['n_car']:4d} {m['cv']:6.3f} "
                f"{m['fmax_frac']:7.3f} {100*m['uncovered_frac']:7.1f} "
                f"{100*m['remap_frac']:7.1f} {100*m['arc_cov']:8.1f}"
            )

print("\n" + "=" * 78)
print("MEAN OVER 5 SEEDS")
print("=" * 78)
print(
    f"{'mode':4} {'side':4} {'Ncar':5} {'CV':6} {'Fmax/P':7} "
    f"{'unmap%':7} {'remap%':7} {'arcCov%':8} {'TB_Nsym':7}"
)


def mean_key(lst, k):
    vs = [d[k] for d in lst if d.get(k) == d.get(k)]
    return sum(vs) / len(vs) if vs else float("nan")


for mode in ("M0", "M1", "M2"):
    for side in ("top", "bot"):
        lst = agg[mode][side]
        print(
            f"{mode:4} {side:4} {mean_key(lst,'n_car'):5.1f} "
            f"{mean_key(lst,'cv'):6.3f} {mean_key(lst,'fmax_frac'):7.3f} "
            f"{100*mean_key(lst,'uncovered_frac'):7.1f} "
            f"{100*mean_key(lst,'remap_frac'):7.1f} "
            f"{100*mean_key(lst,'arc_cov'):8.1f}"
        )
    # symmetry: |Ntop-Nbot| / mean
    nt = mean_key(agg[mode]["top"], "n_car")
    nb = mean_key(agg[mode]["bot"], "n_car")
    sym = abs(nt - nb) / (0.5 * (nt + nb)) if (nt + nb) > 0 else float("nan")
    ft = mean_key(agg[mode]["top"], "fmax_frac")
    fb = mean_key(agg[mode]["bot"], "fmax_frac")
    print(
        f"{mode:4} sym  |dN|/N={sym:.3f}  |dFmax/P|={abs(ft-fb):.3f}"
    )

print(
    f"""
INTERPRETATION GATES (design, not pass/fail of C):
  M0 baseline: few carriers, high remap absorption into 3-5 spheres
  M1 success signal: Ncar ~ 8-10 / side, lower Fmax/P, CV not worse than chaos
  M2: same locality; uncovered_frac shows how much load has no local receiver
       (should guide whether rim geometry must move, not silent long-range remap)

theta_max = 2*atan(Rmean/Rd) = {math.degrees(THETA_MAX):.2f} deg
g_max = 2*Rmean = {G_MAX:.4e}
"""
)
