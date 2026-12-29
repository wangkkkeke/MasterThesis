# -*- coding: utf-8 -*-
"""Probe B1c: single pad free-fall under gravity to confirm GravitAcc is active."""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
TEAM = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\2026-11-02-FemDem-团队版")
TOOLS = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\tools")
MSH = TEAM / "TPB_mixed_mode_lit" / "sendb_beta0_model" / "sendb_beta0_gap0.msh"

sys.path.insert(0, str(TOOLS))
from msh2_to_femdem_inp import parse_msh2, write_mesh_block  # noqa: E402

MAT = """*Material=load_head
11,7800,2.0e+11,0.30,1.5e+11,1.5e+11,0,-7,1e-12,1e-12,1e-12,0,0,0,-14,1.0,0.2,1.0,0,-19,3.0,3.0,3.0,0,0,0,-26,800,5e-6,1000,-30,3,3,3,0,0,0,-37,0.6e-6,-39,-40,-41,-42,-43,-44,
-10,200e6,30,100e6,1e15,200e9,200e9,2,10,-9,1e-4,0.1e-4,5e-4,-13,1000,-15,20000,0.001,-18,20000,10,-21,1000,0.001,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,
1,1.6666667e+11,7.6923077e+10,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
"""

KW = """*GravitAcc
0,-9.81,0,
*MonitorNode=load_head
1,-1,-2,-3,-4,-5,-6,-7,
*UpdateMonitorDataFrequency
100
*DampNode
2,0,0.0,
*CalulationType
1
*TotalOrIncrementMethod
1
*NumTHMpStep
0,0,1
*DectionContactForce
0
*FullContact
0
*OutRestoreFileFrequency
100000000
*OutResultFileFrequency
5000
*OutPostFormat
vtk
*OutContinuumStresFileFrequency
5000
*UpdateConsoleResultFrequency
1000
*TimeStepSize
1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
*Begin
*step 10000
*End
"""


def main():
    nodes, phys_names, elems_by_phys = parse_msh2(MSH)
    tag = next(t for t, n in phys_names.items() if n == "load_head")
    keep = {tag: "load_head"}
    pad_elems = {tag: elems_by_phys[tag]}
    used = set()
    for c in pad_elems[tag]:
        used.update(c)
    pad_nodes = {i: nodes[i] for i in used}

    out = ROOT / "PROBE_B_pad_freefall.inp"
    with out.open("w", encoding="utf-8", newline="\n") as f:
        f.write("// PROBE_B1c free-fall single pad; no FixBoundary; g=-9.81\n")
        stats = write_mesh_block(f, pad_nodes, keep, pad_elems)
        f.write("\n")
        f.write(MAT)
        f.write(KW)
    dst = TEAM / out.name
    dst.write_bytes(out.read_bytes())
    print(f"OK → {out} / {dst} nodes={stats['n_nodes']} elems={stats['n_elems']}")


if __name__ == "__main__":
    main()
