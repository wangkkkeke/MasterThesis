# -*- coding: utf-8 -*-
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
ALPHA = math.radians(20)
RMEAN = 0.002
BAND = 0.0175
PRE = "BR2_BPM_L3XBC_PUREDEM_Rbase_band035"

for seed in [20260819, 20260820, 20260821, 20260822, 20260823]:
    pts, _, _, pd = pks.parse_vtk_unstructured(
        Path(f"Result/{PRE}_s{seed}u/vtk/Particle_step_000000.vtk")
    )
    mm = [int(v) for v in pd["motion_mode"]]
    rad = [float(v) for v in pd["radius"]]
    for ys, side in ((1, "T"), (-1, "B")):
        gaps = []
        near = 0
        for i in range(len(pts)):
            if mm[i] != 1:
                continue
            x, y = pts[i][0], pts[i][1]
            R = rad[i]
            if y * ys <= 0 or abs(x) > BAND:
                continue
            th = math.atan2(x, y * ys)
            if abs(th) > ALPHA:
                continue
            gap = RD - (math.hypot(x, y) + R)
            if gap > 3 * RMEAN:
                continue
            gaps.append(gap)
            if gap < 1e-4:
                near += 1
        gaps.sort()

        def q(p):
            if not gaps:
                return float("nan")
            i = int(round(p * (len(gaps) - 1)))
            return gaps[i]

        print(
            f"s{seed} {side}: Nshell={len(gaps)} near={near} "
            f"gapP50={q(0.5):.4e} P90={q(0.9):.4e} "
            f"gap/Rm P50={q(0.5)/RMEAN:.2f} P90={q(0.9)/RMEAN:.2f}"
        )
