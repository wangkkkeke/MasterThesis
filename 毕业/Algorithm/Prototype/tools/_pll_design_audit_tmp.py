# -*- coding: utf-8 -*-
"""Polar Loading Layer design audit (read-only, no mechanics).

Analyzes band035/band050 step-0 FREE spheres in target arc +/-20 deg:
circumferential coverage, gaps, and a seed-jittered 1-layer fill proposal.
Rejects if pearl-chain / overdense.
"""
from __future__ import annotations

import csv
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
X_T = RD * math.sin(ALPHA)
# Rbase defaults (band035/050 Makefile does not override R)
RMIN, RMAX = 0.0016, 0.0024
RMEAN = 0.5 * (RMIN + RMAX)
SEEDS = [20260819, 20260820, 20260821, 20260822, 20260823]
HULL_EPS = 1.0e-4
# angular bin for ArcCoverage (same spirit as L3XBC: ~spacing)
DTH_BIN = math.radians(2.5)  # ~ Rmean/Rd in rad ~ 0.04 rad ~ 2.3 deg
NBIN_ARC = int(round(2 * ALPHA / DTH_BIN))
if NBIN_ARC < 1:
    NBIN_ARC = 1

CASES = [
    ("band035", 0.0175, "BR2_BPM_L3XBC_PUREDEM_Rbase_band035"),
    ("band050", 0.0250, "BR2_BPM_L3XBC_PUREDEM_Rbase_band050"),
]

# reject thresholds (design)
PHI_LOC_MAX = 0.90  # 2D packing fraction in polar collar
Z_LOC_MAX = 5.5  # mean contacts in collar (2D ~4-6 jam)
PHI_LOC_WARN = 0.84
MIN_SEP_FRAC = 0.98  # d >= MIN_SEP_FRAC*(Ri+Rj) for legality
PEARL_CV_MAX = 0.08  # angular spacing CV below this => regular chain
PEARL_N_MIN = 6


def ang_from_x(x, y_sign):
    """Half-angle from +y axis toward +x; plate sector convention atan2(|x|,|y-Cy|).
    For disk center: theta = atan2(x, y) with y>0 top.
    """
    # use geometric angle from pole axis
    return math.atan2(x, abs(y_sign) * RD)  # approx; better use particle


def particle_theta(x, y):
    """Angle from +y axis: 0 at top pole, signed by x."""
    return math.atan2(x, y)  # for top y>0; for bot use atan2(x,-y)


def load_step0(base: Path):
    p0 = base / "vtk/Particle_step_000000.vtk"
    pts, _, _, pd = pks.parse_vtk_unstructured(p0)
    mm = [int(v) for v in pd["motion_mode"]]
    rad = [float(v) for v in pd["radius"]]
    return pts, mm, rad


def polar_candidates(pts, mm, rad, band, y_sign):
    """FREE in |x|<=band, near outer rim, correct hemisphere."""
    out = []
    for i in range(len(pts)):
        if mm[i] != 1:
            continue
        x, y = pts[i][0], pts[i][1]
        R = rad[i]
        if y * y_sign <= 0:
            continue
        if abs(x) > band + R:
            continue
        r = math.hypot(x, y)
        gap = RD - (r + R)
        # near-contact layer: within ~2R of wall or in outer shell
        if gap > 2.5 * RMEAN:
            continue
        th = math.atan2(x, y * y_sign)  # 0 at pole
        out.append({"i": i, "x": x, "y": y, "R": R, "gap": gap, "th": th})
    return out


def arc_bins(cands):
    """Coverage of [-alpha, +alpha] by angular bins."""
    occupied = [0] * NBIN_ARC
    near = [0] * NBIN_ARC  # gap <= HULL_EPS (true plate-near)
    for c in cands:
        if abs(c["th"]) > ALPHA + 1e-12:
            continue
        ib = int(math.floor((c["th"] + ALPHA) / (2 * ALPHA) * NBIN_ARC))
        ib = max(0, min(NBIN_ARC - 1, ib))
        occupied[ib] += 1
        if c["gap"] < HULL_EPS:
            near[ib] += 1
    return occupied, near


def gaps_from_occ(occ):
    empty = [i for i, v in enumerate(occ) if v == 0]
    run = best = 0
    for i in range(NBIN_ARC):
        if occ[i] == 0:
            run += 1
            best = max(best, run)
        else:
            run = 0
    return empty, best, sum(1 for v in occ if v > 0) / NBIN_ARC


def local_phi_z(pts, mm, rad, band, y_sign, added=None):
    """2D phi and mean Z in polar collar: |x|<=band, |y| in [Rd-3Rmean, Rd]."""
    y0 = RD - 3.0 * RMEAN
    balls = []
    for i in range(len(pts)):
        if mm[i] != 1:
            continue
        x, y = pts[i][0], pts[i][1]
        R = rad[i]
        if y * y_sign <= 0:
            continue
        if abs(x) > band + 1e-12:
            continue
        if abs(y) < y0:
            continue
        balls.append((x, y, R))
    if added:
        balls.extend(added)
    if not balls:
        return 0.0, 0.0, 0
    # area of collar rectangle approx: 2*band * 3*Rmean (strip)
    area = 2.0 * band * (3.0 * RMEAN)
    phi = sum(math.pi * R * R for _, _, R in balls) / area
    # Z: contacts d < 1.05*(Ri+Rj)
    n = len(balls)
    zsum = 0
    for i in range(n):
        xi, yi, Ri = balls[i]
        z = 0
        for j in range(n):
            if i == j:
                continue
            xj, yj, Rj = balls[j]
            d = math.hypot(xi - xj, yi - yj)
            if d <= 1.05 * (Ri + Rj):
                z += 1
        zsum += z
    Z = zsum / n if n else 0.0
    return phi, Z, n


def min_sep_ok(pts, mm, rad, news):
    """Check new vs old and new vs new; return min d/(Ri+Rj) and n_overlap."""
    old = []
    for i in range(len(pts)):
        if mm[i] != 1:
            continue
        old.append((pts[i][0], pts[i][1], rad[i]))
    min_rel = 1e300
    n_ov = 0
    for x, y, R in news:
        for xo, yo, Ro in old:
            d = math.hypot(x - xo, y - yo)
            need = Ro + R
            rel = d / need if need > 0 else 1e300
            if rel < min_rel:
                min_rel = rel
            if d < MIN_SEP_FRAC * need:
                n_ov += 1
    for i in range(len(news)):
        for j in range(i + 1, len(news)):
            xi, yi, Ri = news[i]
            xj, yj, Rj = news[j]
            d = math.hypot(xi - xj, yi - yj)
            need = Ri + Rj
            rel = d / need if need > 0 else 1e300
            if rel < min_rel:
                min_rel = rel
            if d < MIN_SEP_FRAC * need:
                n_ov += 1
    if min_rel > 1e200:
        min_rel = float("nan")
    return min_rel, n_ov


def pearl_chain_score(thetas):
    """Low CV of sorted angular spacing => regular pearl chain."""
    if len(thetas) < PEARL_N_MIN:
        return False, float("nan")
    th = sorted(thetas)
    dths = [th[i + 1] - th[i] for i in range(len(th) - 1)]
    # also wrap ends within arc? for open arc no wrap
    m = sum(dths) / len(dths)
    if m <= 0:
        return False, float("nan")
    cv = math.sqrt(sum((d - m) ** 2 for d in dths) / len(dths)) / m
    return cv < PEARL_CV_MAX, cv


def propose_fill(cands, seed, y_sign, band):
    """Seed-jittered 1-layer fill in empty angular bins of +/-20 arc.

    Not per-x-bin stuffing: place at r = Rd - R, theta = bin center + jitter,
    R ~ U[Rmin,Rmax], reject if overlap with existing or peers.
    """
    rng = random.Random((seed * 10007) ^ (0x504F4C41) ^ (1 if y_sign > 0 else 2))
    # mark occupied near-contact bins
    occ, near = arc_bins(cands)
    # need fill where near==0 (no true plate-near sphere)
    need = [i for i, v in enumerate(near) if v == 0]
    news = []
    tried = 0
    for ib in need:
        # up to 3 attempts per empty bin with jitter (not hard force)
        placed = False
        for _ in range(3):
            tried += 1
            th0 = -ALPHA + (ib + 0.5) * (2 * ALPHA / NBIN_ARC)
            th = th0 + rng.uniform(-0.4, 0.4) * (2 * ALPHA / NBIN_ARC)
            if abs(th) > ALPHA:
                continue
            R = rng.uniform(RMIN, RMAX)
            # center on circle of radius Rd-R (near contact)
            rho = RD - R
            x = rho * math.sin(th)
            y = y_sign * rho * math.cos(th)
            if abs(x) > band:
                continue
            # overlap check vs existing polar + news
            ok = True
            for c in cands:
                d = math.hypot(x - c["x"], y - c["y"])
                if d < MIN_SEP_FRAC * (R + c["R"]):
                    ok = False
                    break
            if not ok:
                continue
            for nx, ny, nR in news:
                d = math.hypot(x - nx, y - ny)
                if d < MIN_SEP_FRAC * (R + nR):
                    ok = False
                    break
            if not ok:
                continue
            news.append((x, y, R))
            placed = True
            break
        # if cannot place, leave empty (no hard stuff)
    return news, need, tried


print("=" * 72)
print("POLAR LOADING LAYER — read-only design audit")
print(f"target arc +/-{math.degrees(ALPHA):.0f} deg  X_T={X_T:.6f}")
print(f"R~U[{RMIN},{RMAX}]  Rmean={RMEAN:.4f}  NBIN_ARC={NBIN_ARC} "
      f"(dth={math.degrees(2*ALPHA/NBIN_ARC):.2f} deg)")
print("rules: 1-layer near-contact, seed jitter, NO per-bin hard stuff, "
      "NO Builder change")
print("=" * 72)

for tag, band, pre in CASES:
    print(f"\n### {tag} BAND={band} ({band/RD:.2f} Rd) ###")
    print(
        f"{'seed':>10} {'side':4} {'npol':4} {'cov':5} {'near':5} "
        f"{'gapN':4} {'maxG':4} {'+N':3} {'cov2':5} {'maxG2':5} "
        f"{'phi0':5} {'phi1':5} {'Z0':4} {'Z1':4} {'minrel':6} {'pearl':5} {'verdict'}"
    )
    case_reject = 0
    case_ok = 0
    for seed in SEEDS:
        base = Path("Result") / f"{pre}_s{seed}u"
        pts, mm, rad = load_step0(base)
        for y_sign, side in ((+1, "top"), (-1, "bot")):
            cands = polar_candidates(pts, mm, rad, band, y_sign)
            # restrict report to target arc
            in_arc = [c for c in cands if abs(c["th"]) <= ALPHA + 1e-12]
            occ, near = arc_bins(cands)
            empty, maxg, cov = gaps_from_occ(occ)
            empty_n, maxg_n, cov_n = gaps_from_occ(near)

            news, need, tried = propose_fill(cands, seed, y_sign, band)
            # post coverage
            cands2 = list(cands)
            for x, y, R in news:
                th = math.atan2(x, y * y_sign)
                gap = RD - (math.hypot(x, y) + R)
                cands2.append(
                    {"i": -1, "x": x, "y": y, "R": R, "gap": gap, "th": th}
                )
            occ2, near2 = arc_bins(cands2)
            _, maxg2, cov2 = gaps_from_occ(near2)

            phi0, Z0, n0 = local_phi_z(pts, mm, rad, band, y_sign)
            phi1, Z1, n1 = local_phi_z(pts, mm, rad, band, y_sign, added=news)
            minrel, nov = min_sep_ok(pts, mm, rad, news)

            th_new = [math.atan2(x, y * y_sign) for x, y, R in news]
            # all near-contact thetas after fill
            th_all = [c["th"] for c in cands2 if c["gap"] < HULL_EPS and abs(c["th"]) <= ALPHA]
            is_pearl, pcv = pearl_chain_score(th_all)

            reject = False
            reasons = []
            if is_pearl:
                reject = True
                reasons.append(f"pearl(cv={pcv:.3f})")
            if phi1 > PHI_LOC_MAX:
                reject = True
                reasons.append(f"phi={phi1:.2f}")
            if Z1 > Z_LOC_MAX:
                reject = True
                reasons.append(f"Z={Z1:.1f}")
            if nov > 0 or (minrel == minrel and minrel < MIN_SEP_FRAC):
                reject = True
                reasons.append(f"ovlp(minrel={minrel:.3f})")
            # also soft: if still maxg2 > 2 after fill attempts, design weak
            weak = maxg2 > 2 or cov2 < 0.70

            verd = "REJECT" if reject else ("WEAK" if weak else "OK")
            if reject:
                case_reject += 1
            elif not weak:
                case_ok += 1

            print(
                f"{seed:10d} {side:4} {len(in_arc):4d} {100*cov:5.1f} {100*cov_n:5.1f} "
                f"{len(empty_n):4d} {maxg_n:4d} {len(news):3d} {100*cov2:5.1f} {maxg2:5d} "
                f"{phi0:5.2f} {phi1:5.2f} {Z0:4.1f} {Z1:4.1f} "
                f"{minrel:6.3f} {('Y' if is_pearl else 'N'):5} {verd}"
                + (f" {','.join(reasons)}" if reasons else "")
            )

            # list angular gaps needing fill (degrees) once per first seed top
            if seed == SEEDS[0] and side == "top":
                gap_deg = []
                for ib in empty_n:
                    th0 = -ALPHA + (ib + 0.5) * (2 * ALPHA / NBIN_ARC)
                    gap_deg.append(round(math.degrees(th0), 1))
                print(f"    need-fill bin centers (deg, {side}): {gap_deg}")
                print(
                    f"    design: place at rho=Rd-R, th=bin_center+jitter, "
                    f"R~U[Rmin,Rmax]; max 3 tries/bin; leave empty if blocked"
                )

    print(
        f"  [{tag}] sides OK={case_ok}/10  REJECT={case_reject}/10  "
        f"(WEAK=fill incomplete but not illegal)"
    )

print("\n" + "=" * 72)
print("DESIGN SPEC (if not globally rejected)")
print("=" * 72)
print(
    """
Polar Loading Layer (PLL) — geometric insert only, post-pack / pre-bond:

1. Domain: FREE strip |x|<=BAND_HALF; target load arc |theta|<=20 deg
   from pole axis; hemispheres top/bot separately.
2. Detect: angular bins (dth~2.5 deg) with NO hull-near sphere (gap<1e-4).
3. Insert ~1 layer: for each empty bin, sample R~U[Rmin,Rmax],
   theta = bin_center + U[-0.4,0.4]*dth (seed-derived RNG),
   center = (Rd-R)*(sin th, +/- cos th); reject if overlap with
   existing FREE or already-accepted PLL spheres (sep>=0.98(Ri+Rj)).
4. Max 3 attempts per empty bin; never force; never remap force.
5. Do NOT modify Builder / R distribution / global jam loop.
6. Accept only if: no pearl-chain (spacing CV>=0.08 or N small),
   local collar phi<=0.90, Z<=5.5, zero illegal overlaps.
7. Prefer host geometry band035 (already covers +/-20); band050
   adds outer bins outside target arc — not needed for PLL goal.

OUTPUT gates for a future TOPO-only trial:
  ArcCoverage(near) >= 70%
  max consecutive empty near-bins <= 2
  n_new ~ O(empty bins) per pole (~few to ~10), not a full ring lattice
"""
)

print("\n[VERDICT SUMMARY]")
print("See per-side OK/WEAK/REJECT above. Global reject if many REJECT or pearl.")
