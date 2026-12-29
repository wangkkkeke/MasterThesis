# -*- coding: utf-8 -*-
"""Supplement: dem contacts from ff_overload_summary + strict gap a_eff."""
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
SEEDS = [20260819, 20260820, 20260821, 20260822, 20260823]
CASES = [
    ("strip025", "BR2_BPM_L3XBC_PUREDEM_Rbase_band025", 0.0125),
    ("V2", "BR2_BPM_L3XBC_PUREDEM_patch_v2_brk", 0.025),
]


def ae(xs):
    if not xs:
        return float("nan"), 0.0
    xm = max(abs(v) for v in xs)
    return math.degrees(math.asin(min(xm / RD, 1.0))), xm


print("dem contacts from ff_overload_summary (max over run)")
print(
    f"{'case':8} {'seed':10} {'demTB':7} {'reacDEM':12} "
    f"{'nStrict':7} {'aT/B':13} {'2a':6} {'|Yfb|':6}"
)
for tag, pre, xwin in CASES:
    for seed in SEEDS:
        base = Path(f"Result/{pre}_s{seed}u")
        br = list(csv.DictReader(open(base / "monitor/ff_break_at_time.csv", newline="")))[0]
        step = int(float(br["step"]))
        yf = abs(float(br["y_over_Rd"]))
        dem_t = dem_b = 0
        reac = 0.0
        with open(base / "monitor/ff_overload_summary.csv", newline="") as f:
            for r in csv.DictReader(f):
                dem_t = max(dem_t, int(float(r["top_contacts_dem"])))
                dem_b = max(dem_b, int(float(r["bot_contacts_dem"])))
                reac = max(
                    reac,
                    abs(float(r["top_reaction_dem"])),
                    abs(float(r["bot_reaction_dem"])),
                )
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
        xs_t, xs_b = [], []
        for i in range(len(pts)):
            if mm[i] != 1:
                continue
            x, y = pts[i][0], pts[i][1]
            R = rad[i]
            if abs(x) > xwin + R:
                continue
            gap = RD - (math.hypot(x, y) + R)
            if gap > 0.25 * R:
                continue
            (xs_t if y > 0 else xs_b).append(x)
        at, _ = ae(xs_t)
        ab, _ = ae(xs_b)
        a2 = (at + ab) if (at == at and ab == ab) else float("nan")
        print(
            f"{tag:8} {seed:10d} {dem_t:2d}/{dem_b:<2d} {reac:12.3e} "
            f"{len(xs_t):2d}/{len(xs_b):<2d} {at:5.2f}/{ab:<5.2f} {a2:6.1f} {yf:6.3f}"
        )

print("\nNOTE: V2 stem_half = 0.25*Rd = 0.0125 (= strip BAND_HALF).")
print("Even though plate_x_half=0.025, polar FREE only exist in stem =>")
print("realized contact arc stays ~ strip Class C (2a~26-28 deg), not 40 deg.")
