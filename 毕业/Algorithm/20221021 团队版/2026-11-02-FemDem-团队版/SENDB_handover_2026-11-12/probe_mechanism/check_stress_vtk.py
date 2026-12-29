# -*- coding: utf-8 -*-
from pathlib import Path
import numpy as np

p = Path(
    r"D:\WK\毕业\Algorithm\20221021 团队版\2026-11-02-FemDem-团队版"
    r"\out-PROBE_B_pads_gravity\PROBE_B_pads_gravity-stress-20000.vtk"
)
lines = p.read_text(encoding="utf-8", errors="replace").splitlines()
i = 0
while i < len(lines):
    line = lines[i]
    if line.startswith("SCALARS") or line.startswith("VECTORS"):
        name = line.split()[1] if len(line.split()) > 1 else "?"
        ncomp = 1
        if line.startswith("VECTORS"):
            ncomp = 3
        elif "SCALARS" in line:
            parts = line.split()
            if len(parts) >= 3 and parts[2].isdigit():
                ncomp = int(parts[2])
        i += 1
        if i < len(lines) and lines[i].startswith("LOOKUP"):
            i += 1
        nums = []
        while i < len(lines):
            if lines[i].startswith(("SCALARS", "VECTORS", "FIELD", "CELL_DATA", "POINT_DATA")):
                break
            parts = lines[i].split()
            for x in parts:
                try:
                    nums.append(float(x))
                except ValueError:
                    pass
            i += 1
        a = np.array(nums, dtype=float)
        print(f"{name}: n={a.size} min={a.min():.6e} max={a.max():.6e} absmax={np.abs(a).max():.6e}")
        continue
    i += 1
