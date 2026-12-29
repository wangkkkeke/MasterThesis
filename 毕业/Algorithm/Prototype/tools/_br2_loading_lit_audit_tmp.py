# -*- coding: utf-8 -*-
"""BR2 plate loading geometry vs Brazilian literature (read-only, ASCII-only)."""
from __future__ import annotations

import csv
import math
import sys
from pathlib import Path
import importlib.util

# force utf-8 stdout on Windows
try:
    sys.stdout.reconfigure(encoding="utf-8")
except Exception:
    pass

spec = importlib.util.spec_from_file_location(
    "pks", "tools/puredem_prebreak_strata_kinematics.py"
)
pks = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pks)

RD = 0.05
ALPHA_DEG = 20  # BR2_P2_ALPHA_DEG = Hondros half-angle a
ALPHA = math.radians(ALPHA_DEG)
SEEDS = [20260819, 20260820, 20260821, 20260822, 20260823]
ROOT = Path("Result")

# continuous plate x window used by each case (from code)
CASES = [
    # strip025: |x|<=BAND_HALF=0.0125; a_band=asin(0.25)~14.5; capped by a=20
    ("strip025", "BR2_BPM_L3XBC_PUREDEM_Rbase_band025", 0.0125),
    # V2: plate_x_half=max(stem,ax)=0.50*Rd=0.025; a from x=30 but capped by arc_alpha=20
    ("V2", "BR2_BPM_L3XBC_PUREDEM_patch_v2_brk", 0.025),
]


def aeff_half_from_xs(xs):
    if not xs:
        return float("nan")
    xm = max(abs(x) for x in xs)
    return math.degrees(math.asin(min(xm / RD, 1.0)))


def max_dem_contacts(base: Path):
    dem_t = dem_b = 0
    n_rows = 0
    peak_t = peak_b = 0
    path = base / "monitor/plate_contact_summary.csv"
    if not path.is_file():
        return 0, 0, 0
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            n_rows += 1
            t = int(float(r["top_contacts_dem"]))
            b = int(float(r["bot_contacts_dem"]))
            dem_t = max(dem_t, t)
            dem_b = max(dem_b, b)
            if t > 0:
                peak_t = t
            if b > 0:
                peak_b = b
    return dem_t, dem_b, n_rows


def pair_x_span(base: Path, step: int):
    """Actual DEM contact x from plate_contact_pairs near first_break."""
    path = base / "monitor/plate_contact_pairs.csv"
    if not path.is_file():
        return [], [], -1
    # find closest step <= target with dem pairs
    rows_by_step = {}
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            s = int(float(r["step"]))
            kind = r.get("kind", r.get("type", ""))
            # kind: 0=fem 1=dem or string
            try:
                k = int(float(kind))
            except Exception:
                k = 1 if "dem" in str(kind).lower() else 0
            if k != 1 and str(kind).lower() not in ("1", "dem"):
                # keep dem only; if unknown, keep all and filter later
                pass
            rows_by_step.setdefault(s, []).append(r)
    if not rows_by_step:
        return [], [], -1
    cands = [s for s in rows_by_step if s <= step]
    if not cands:
        cands = list(rows_by_step.keys())
    s_use = max(cands)
    xs_t, xs_b = [], []
    for r in rows_by_step[s_use]:
        kind = r.get("kind", r.get("type", "1"))
        try:
            k = int(float(kind))
        except Exception:
            k = 1
        if k != 1:
            continue
        x = float(r["x"])
        y = float(r["y"])
        plate = r.get("plate", r.get("body", "0"))
        try:
            pl = int(float(plate))
        except Exception:
            pl = 0
        # plate 0 top / 1 bot common; also use y sign
        if y >= 0 or pl == 0:
            xs_t.append(x)
        if y < 0 or pl == 1:
            xs_b.append(x)
    # de-dup if both conditions hit
    if not xs_t and not xs_b:
        for r in rows_by_step[s_use]:
            x = float(r["x"])
            y = float(r["y"])
            (xs_t if y >= 0 else xs_b).append(x)
    return xs_t, xs_b, s_use


print("=" * 72)
print("BR2 LOADING BOUNDARY vs LITERATURE Brazilian configurations")
print("=" * 72)

a_band_strip = math.degrees(math.asin(0.0125 / RD))
a_band_v2_x = math.degrees(math.asin(min(0.025 / RD, 1.0)))
a_eff_strip = min(ALPHA_DEG, a_band_strip)
a_eff_v2 = min(ALPHA_DEG, a_band_v2_x)

print("\n[1] NOMINAL / CONTINUOUS CODE GEOMETRY")
print(f"  BR2_P2_ALPHA_DEG = {ALPHA_DEG}  (Hondros half-angle a)")
print(f"  paper full contact angle 2a = {2*ALPHA_DEG} deg")
print(f"  Rd*sin(a) = {RD*math.sin(ALPHA):.6f} m = {math.sin(ALPHA):.3f} Rd")
print(f"  full arc length 2*Rd*a = {2*RD*ALPHA:.6f} m = {2*ALPHA:.3f} Rd")
print("  Literature classes (by full contact 2a):")
print("    A Point/very narrow   ~ 2a <~ 2-5 deg")
print("    B Narrow arc          ~ 2a ~ 5-15 deg")
print("    C Finite arc          ~ 2a ~ 15-30 deg")
print("    D Flattened/wider     ~ 2a >~ 30-40 deg")
print("  NOTE: some papers call 'contact angle' = 2a; BR2 a is half-angle.")
print("  CRITICAL clip: PUREDEM also gates |x|<=plate_x_half")
print(f"  strip025: plate_x_half=0.0125 -> a_band={a_band_strip:.2f} deg")
print(f"            continuous a_eff=min(a,a_band)={a_eff_strip:.2f}  2a_eff={2*a_eff_strip:.1f}  Class C")
print(f"  V2:       plate_x_half=0.025  -> a_from_x={a_band_v2_x:.2f} deg")
print(f"            continuous a_eff=min(a,a_x)={a_eff_v2:.2f}  2a_eff={2*a_eff_v2:.1f}  Class C/D")

print("\n[2] LITERATURE EXPECTATION (cited studies)")
print("  2019 FLAC (contact ~1-30 deg): small -> load-zone crack; larger -> center tension")
print("  Common guideline: loading arc ~20 deg often favors center / Hondros agreement")
print("  2018 PFC DEM: Scenario I center-out; Scenario II load-zone crush then inward")
print("  2025 BPM platen curvature: small curvature -> near platen; ~0.8 can shift to center")
print("  => Continuous BR2 strip/V2 sit in Class C (should allow center in continuum)")
print("  => Discrete few-sphere contact can still collapse to Scenario II")

print("\n[3] REALIZED CONTACT FROM RESULTS")
for tag, pre, x_half_plate in CASES:
    print(f"\n--- {tag}  plate_x_half={x_half_plate:.4f} ({x_half_plate/RD:.2f} Rd) ---")
    print(
        f"{'seed':>10} {'|Yfb|':>6} {'reg':>6} {'demTB':>7} "
        f"{'nNear':>7} {'aNearT':>7} {'aNearB':>7} "
        f"{'nPair':>6} {'aPairT':>7} {'aPairB':>7} {'2aP':>6}"
    )
    for seed in SEEDS:
        base = ROOT / f"{pre}_s{seed}u"
        br_path = base / "monitor/ff_break_at_time.csv"
        if not br_path.is_file():
            print(f"{seed:10d} MISSING")
            continue
        br = list(csv.DictReader(open(br_path, newline="")))[0]
        step = int(float(br["step"]))
        yf = abs(float(br["y_over_Rd"]))
        reg = br["region"]
        dem_t, dem_b, nrows = max_dem_contacts(base)

        avail = pks.list_bond_steps(base / "vtk")
        cands = [s for s in avail if s <= step]
        step_u = max(cands) if cands else step
        pp = base / f"vtk/Particle_step_{step_u:06d}.vtk"
        p0 = base / "vtk/Particle_step_000000.vtk"
        pts, _, _, _ = pks.parse_vtk_unstructured(pp)
        _, _, _, pd0 = pks.parse_vtk_unstructured(p0)
        mm = [int(v) for v in pd0["motion_mode"]]
        rad = [float(v) for v in pd0["radius"]]
        xs_t, xs_b = [], []
        for i in range(len(pts)):
            if mm[i] != 1:
                continue
            x, y = pts[i][0], pts[i][1]
            R = rad[i]
            gap = RD - (math.hypot(x, y) + R)
            if gap > 2.0 * R:
                continue
            if abs(x) > x_half_plate + R:
                continue
            if y > 0:
                xs_t.append(x)
            else:
                xs_b.append(x)
        at, ab = aeff_half_from_xs(xs_t), aeff_half_from_xs(xs_b)

        px_t, px_b, s_pair = pair_x_span(base, step)
        # filter pairs to DEM window
        px_t = [x for x in px_t if abs(x) <= x_half_plate + 1e-6]
        px_b = [x for x in px_b if abs(x) <= x_half_plate + 1e-6]
        pt, pb = aeff_half_from_xs(px_t), aeff_half_from_xs(px_b)
        if pt == pt and pb == pb:
            a2p = pt + pb  # half+half = full if both sides similar; else use 2*mean
            a2p = 2.0 * 0.5 * (pt + pb)
        elif pt == pt:
            a2p = 2.0 * pt
        elif pb == pb:
            a2p = 2.0 * pb
        else:
            a2p = float("nan")

        print(
            f"{seed:10d} {yf:6.3f} {reg:>6} {dem_t:2d}/{dem_b:<2d} "
            f"{len(xs_t):2d}/{len(xs_b):<2d} {at:7.2f} {ab:7.2f} "
            f"{len(px_t):2d}/{len(px_b):<2d} {pt:7.2f} {pb:7.2f} {a2p:6.1f}"
        )

print("\n[4] CLASSIFICATION OF CURRENT BR2")
print("  Continuous prescription: Class C finite arc")
print("    strip 2a_eff ~ 29 deg; V2 2a_eff ~ 40 deg (alpha-capped)")
print("  Discrete realization: if dem contacts = 1-few spheres,")
print("    effective loading collapses toward Class A/B (narrow pads)")
print("  Extra BR2 layer vs pure PFC Brazilian:")
print("    FEM OFF + local DEM subdomain edge = second artificial boundary")

print("\n[5] VERDICT / NEXT MOVE (no code change)")
print("  1. Outer first-break is literature-admissible (Scenario II),")
print("     especially when discrete contact is narrow.")
print("  2. Field R_co improve != first_break center: mean field vs local extreme.")
print("  3. PB switch alone will not fix location if loading BC dominates.")
print("  4. V3 (no FREE under plate) kills PUREDEM load path (P=0) until FEM/Proxy path.")
print("  5. Decide verification target before more packing:")
print("       (i) ideal Hondros center-tension  -> need DEM-felt distributed contact")
print("       (ii) realistic Brazilian          -> outer first-break may be OK;")
print("            judge by crack path / strength / P-delta, not |Y| alone.")
print("  6. If choose (i): next experiment should be LOADING, not packing")
print("       (wider effective arc / more contact spheres / flattened / FEM-on).")
print("  7. Do NOT implement Plate->Proxy (option B) until target (i)/(ii) chosen.")
