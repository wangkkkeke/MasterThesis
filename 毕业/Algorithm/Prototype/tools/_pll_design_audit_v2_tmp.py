# -*- coding: utf-8 -*-
"""PLL design v2: angular projection gaps + radial clearance; mid-gap placement."""
from __future__ import annotations

import math
import random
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
ALPHA = math.radians(20.0)
RMIN, RMAX = 0.0016, 0.0024
RMEAN = 0.5 * (RMIN + RMAX)
SEEDS = [20260819, 20260820, 20260821, 20260822, 20260823]
HULL_EPS = 1.0e-4
DTH = math.radians(2.5)
NBIN = max(1, int(round(2 * ALPHA / DTH)))
MIN_SEP = 0.98
PHI_MAX, Z_MAX = 0.90, 5.5
PEARL_CV, PEARL_N = 0.08, 6

CASES = [
    ("band035", 0.0175, "BR2_BPM_L3XBC_PUREDEM_Rbase_band035"),
    ("band050", 0.0250, "BR2_BPM_L3XBC_PUREDEM_Rbase_band050"),
]


def load(base):
    pts, _, _, pd = pks.parse_vtk_unstructured(base / "vtk/Particle_step_000000.vtk")
    mm = [int(v) for v in pd["motion_mode"]]
    rad = [float(v) for v in pd["radius"]]
    return pts, mm, rad


def free_in_arc(pts, mm, rad, band, y_sign):
    out = []
    for i in range(len(pts)):
        if mm[i] != 1:
            continue
        x, y = pts[i][0], pts[i][1]
        R = rad[i]
        if y * y_sign <= 0:
            continue
        if abs(x) > band + 1e-12:
            continue
        th = math.atan2(x, y * y_sign)
        if abs(th) > ALPHA + 1e-12:
            continue
        r = math.hypot(x, y)
        gap = RD - (r + R)
        # angular half-width of disk projected on circle ~ asin(R/r) ~ R/r
        hw = math.atan2(R, max(r, 1e-12))
        out.append(dict(x=x, y=y, R=R, th=th, gap=gap, r=r, hw=hw))
    return out


def projection_coverage(balls):
    """Fraction of [-alpha,alpha] covered by union of [th-hw, th+hw]."""
    events = []
    for b in balls:
        lo = max(-ALPHA, b["th"] - b["hw"])
        hi = min(ALPHA, b["th"] + b["hw"])
        if hi > lo:
            events.append((lo, +1))
            events.append((hi, -1))
    events.sort()
    cov = 0.0
    depth = 0
    prev = -ALPHA
    for t, s in events:
        if depth > 0:
            cov += t - prev
        depth += s
        prev = t
    if depth > 0:
        cov += ALPHA - prev
    return cov / (2 * ALPHA)


def uncovered_intervals(balls):
    """Return list of (lo,hi) uncovered angular intervals in [-alpha,alpha]."""
    segs = []
    for b in balls:
        lo = max(-ALPHA, b["th"] - b["hw"])
        hi = min(ALPHA, b["th"] + b["hw"])
        if hi > lo:
            segs.append([lo, hi])
    segs.sort()
    merged = []
    for lo, hi in segs:
        if not merged or lo > merged[-1][1]:
            merged.append([lo, hi])
        else:
            merged[-1][1] = max(merged[-1][1], hi)
    gaps = []
    cur = -ALPHA
    for lo, hi in merged:
        if lo > cur:
            gaps.append((cur, lo))
        cur = max(cur, hi)
    if cur < ALPHA:
        gaps.append((cur, ALPHA))
    return gaps


def near_bin_stats(balls):
    occ = [0] * NBIN
    for b in balls:
        if b["gap"] >= HULL_EPS:
            continue
        ib = int(math.floor((b["th"] + ALPHA) / (2 * ALPHA) * NBIN))
        ib = max(0, min(NBIN - 1, ib))
        occ[ib] += 1
    empty = [i for i, v in enumerate(occ) if v == 0]
    run = best = 0
    for v in occ:
        if v == 0:
            run += 1
            best = max(best, run)
        else:
            run = 0
    cov = sum(1 for v in occ if v > 0) / NBIN
    return cov, best, empty, sum(occ)


def local_phi_z(pts, mm, rad, band, y_sign, added):
    y0 = RD - 3.0 * RMEAN
    balls = []
    for i in range(len(pts)):
        if mm[i] != 1:
            continue
        x, y = pts[i][0], pts[i][1]
        R = rad[i]
        if y * y_sign <= 0 or abs(x) > band or abs(y) < y0:
            continue
        balls.append((x, y, R))
    balls.extend(added)
    area = 2.0 * band * 3.0 * RMEAN
    phi = sum(math.pi * R * R for *_, R in balls) / area if area > 0 else 0
    n = len(balls)
    if n == 0:
        return 0.0, 0.0, 0
    zsum = 0
    for i in range(n):
        xi, yi, Ri = balls[i]
        for j in range(n):
            if i == j:
                continue
            xj, yj, Rj = balls[j]
            if math.hypot(xi - xj, yi - yj) <= 1.05 * (Ri + Rj):
                zsum += 1
    return phi, zsum / n, n


def overlaps(x, y, R, others):
    for xo, yo, Ro in others:
        if math.hypot(x - xo, y - yo) < MIN_SEP * (R + Ro):
            return True
    return False


def propose(balls, pts, mm, rad, band, y_sign, seed):
    """Mid-gap 1-layer: only gaps wider than ~1.6*Rmean/Rd; R~U; jitter."""
    rng = random.Random(seed * 10007 + (11 if y_sign > 0 else 17))
    gaps = uncovered_intervals(balls)
    # need angular width allowing a sphere: ~ 2*asin(R/Rd) ~ 2*R/Rd
    min_gap = 1.6 * RMEAN / RD  # rad
    old = [(pts[i][0], pts[i][1], rad[i]) for i in range(len(pts)) if mm[i] == 1]
    news = []
    need_gaps = []
    for lo, hi in gaps:
        w = hi - lo
        if w < min_gap:
            continue
        need_gaps.append((lo, hi, math.degrees(w)))
        # how many spheres fit loosely: floor(w / (2.2*Rmean/Rd))
        nfit = max(1, int(math.floor(w / (2.2 * RMEAN / RD))))
        nfit = min(nfit, 2)  # at most 2 per gap => avoid pearl chain
        for k in range(nfit):
            placed = False
            for _att in range(4):
                R = rng.uniform(RMIN, RMAX)
                # position along gap with jitter
                frac = (k + 0.5) / nfit + rng.uniform(-0.15, 0.15) / max(nfit, 1)
                frac = min(0.92, max(0.08, frac))
                th = lo + frac * (hi - lo)
                if abs(th) > ALPHA:
                    continue
                rho = RD - R
                x = rho * math.sin(th)
                y = y_sign * rho * math.cos(th)
                if abs(x) > band:
                    continue
                if overlaps(x, y, R, old + news):
                    continue
                news.append((x, y, R))
                placed = True
                break
            # if not placed: leave (no hard stuff)
    return news, need_gaps


def pearl(thetas):
    if len(thetas) < PEARL_N:
        return False, float("nan")
    th = sorted(thetas)
    d = [th[i + 1] - th[i] for i in range(len(th) - 1)]
    m = sum(d) / len(d)
    cv = math.sqrt(sum((x - m) ** 2 for x in d) / len(d)) / m
    return cv < PEARL_CV, cv


print("=" * 72)
print("PLL DESIGN v2 (projection gaps + mid-gap insert, read-only)")
print(f"alpha=20  R~U[{RMIN},{RMAX}]  host prefer band035")
print("=" * 72)

for tag, band, pre in CASES:
    print(f"\n### {tag} ###")
    print(
        f"{'seed':>10} {'side':4} {'N':3} {'proj%':5} {'near%':5} {'maxG':4} "
        f"{'gaps':4} {'+N':3} {'proj2':5} {'near2':5} {'maxG2':4} "
        f"{'phi0':5} {'phi1':5} {'Z0':4} {'Z1':4} {'minrel':6} {'pearl':5} {'V'}"
    )
    n_ok = n_rej = n_weak = 0
    all_need = []
    for seed in SEEDS:
        base = Path("Result") / f"{pre}_s{seed}u"
        pts, mm, rad = load(base)
        for ys, side in ((+1, "top"), (-1, "bot")):
            balls = free_in_arc(pts, mm, rad, band, ys)
            proj = projection_coverage(balls)
            near_c, maxg, empty, nnear = near_bin_stats(balls)
            news, need_gaps = propose(balls, pts, mm, rad, band, ys, seed)
            all_need.append((seed, side, need_gaps, len(news)))

            # post
            balls2 = list(balls)
            for x, y, R in news:
                th = math.atan2(x, y * ys)
                r = math.hypot(x, y)
                balls2.append(
                    dict(
                        x=x,
                        y=y,
                        R=R,
                        th=th,
                        gap=RD - (r + R),
                        r=r,
                        hw=math.atan2(R, r),
                    )
                )
            proj2 = projection_coverage(balls2)
            near2, maxg2, _, _ = near_bin_stats(balls2)
            phi0, Z0, _ = local_phi_z(pts, mm, rad, band, ys, [])
            phi1, Z1, _ = local_phi_z(pts, mm, rad, band, ys, news)

            old = [(pts[i][0], pts[i][1], rad[i]) for i in range(len(pts)) if mm[i] == 1]
            minrel = 1e300
            nov = 0
            for x, y, R in news:
                for xo, yo, Ro in old + [t for t in news if t != (x, y, R)]:
                    d = math.hypot(x - xo, y - yo)
                    rel = d / (R + Ro)
                    minrel = min(minrel, rel)
                    if d < MIN_SEP * (R + Ro):
                        nov += 1
            if not news:
                minrel = float("nan")

            th_near = [b["th"] for b in balls2 if b["gap"] < HULL_EPS]
            is_p, pcv = pearl(th_near)

            rej = []
            if is_p:
                rej.append("pearl")
            if phi1 > PHI_MAX:
                rej.append("phi")
            if Z1 > Z_MAX:
                rej.append("Z")
            if nov > 0:
                rej.append("ovlp")
            weak = (near2 < 0.70) or (maxg2 > 2) or (len(news) == 0 and near_c < 0.70)
            if rej:
                V = "REJECT"
                n_rej += 1
            elif weak:
                V = "WEAK"
                n_weak += 1
            else:
                V = "OK"
                n_ok += 1

            print(
                f"{seed:10d} {side:4} {len(balls):3d} {100*proj:5.1f} {100*near_c:5.1f} "
                f"{maxg:4d} {len(need_gaps):4d} {len(news):3d} {100*proj2:5.1f} "
                f"{100*near2:5.1f} {maxg2:4d} {phi0:5.2f} {phi1:5.2f} {Z0:4.1f} "
                f"{Z1:4.1f} {minrel:6.3f} {('Y' if is_p else 'N'):5} {V}"
                + (f" {rej}" if rej else "")
            )

            if seed == SEEDS[0] and side == "top":
                print(
                    "    need angular gaps (deg width): "
                    + str([(round(a, 1), round(b, 1), round(w, 1)) for a, b, w in
                           [(math.degrees(lo), math.degrees(hi), wd)
                            for lo, hi, wd in need_gaps]])
                )

    print(f"  [{tag}] OK={n_ok}/10 WEAK={n_weak}/10 REJECT={n_rej}/10")
    # expected new count summary
    ns = [t[3] for t in all_need]
    print(f"  expected +N/side: min={min(ns)} max={max(ns)} mean={sum(ns)/len(ns):.1f}")

print(
    """
========================================================================
PLL DESIGN SPEC (frozen for future TOPO-only; NOT implementing now)
========================================================================
Host: prefer band035 (covers +/-20; band050 identical in-arc occupancy).
Layer: ~1 particle deep at rho = Rd - R.

Algorithm (post-pack, pre-bond, geometry only):
  1. Collect FREE with |theta|<=20 in strip.
  2. Build circumferential projection coverage (disk angular half-width).
  3. Find uncovered intervals; keep those wider than ~1.6 Rmean/Rd.
  4. Per gap: place at most 2 candidates (blocks pearl lattice).
     R ~ U[Rmin,Rmax], theta = gap-interior + seed jitter,
     center=(Rd-R)*(sin th, +/-cos th). Reject on overlap; max 4 tries.
  5. Never per-x-bin hard stuff; never long-range remap; never touch Builder.

Accept gates (design):
  ArcCoverage(near-bin) >= 70%, max consecutive empty near-bins <= 2
  local collar phi <= 0.90, Z <= 5.5, min d/(Ri+Rj) >= 0.98
  angular spacing CV of near contacts >= 0.08 (no pearl chain)

Reject PLL if: pearl chain, phi/Z over, or systematic illegal overlaps.
If fill stays WEAK (cannot raise near coverage without forcing):
  PLL alone insufficient — need deeper packing change at polar rim,
  not more BAND width.
"""
)
