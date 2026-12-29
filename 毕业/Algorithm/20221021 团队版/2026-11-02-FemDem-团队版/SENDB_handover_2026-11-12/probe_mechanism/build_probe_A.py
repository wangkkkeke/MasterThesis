# -*- coding: utf-8 -*-
"""Build Probe A save/restore INPs (seat / reload-same / reload-newBC / continuous)."""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
TEAM = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\2026-11-02-FemDem-团队版")
TOOLS = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\tools")
sys.path.insert(0, str(TOOLS))
from msh2_to_femdem_inp import parse_msh2, write_mesh_block  # noqa: E402

GEO = ROOT / "probe_A_bodies.geo"
MSH = ROOT / "probe_A_bodies.msh"

MAT = """*Material=specimen_fem
11,2300,3.9e+09,0.261,10000000,10000000,30,-7,0,0,0,0,0,0,-14,1,0.2,1,0,-19,0,0,0,0,0,0,-26,0,0,0,-30,0,0,0,0,0,0,-37,0,-39,0,0,-42,-43,-44,
-10,0,30,0,1e15,0,0,0,0,-9,0,0,0,-13,0,-15,0,0,-18,0,0,-21,0,0,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,
1,3.250e+09,1.507e+09,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
*Material=support_L
11,7800,2.0e+11,0.30,1.5e+11,1.5e+11,0,-7,1e-12,1e-12,1e-12,0,0,0,-14,1.0,0.2,1.0,0,-19,3.0,3.0,3.0,0,0,0,-26,800,5e-6,1000,-30,3,3,3,0,0,0,-37,0.6e-6,-39,-40,-41,-42,-43,-44,
-10,200e6,30,100e6,1e15,200e9,200e9,2,10,-9,1e-4,0.1e-4,5e-4,-13,1000,-15,20000,0.001,-18,20000,10,-21,1000,0.001,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,
1,1.6666667e+11,7.6923077e+10,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
*Material=load_head
11,7800,2.0e+11,0.30,1.5e+11,1.5e+11,0,-7,1e-12,1e-12,1e-12,0,0,0,-14,1.0,0.2,1.0,0,-19,3.0,3.0,3.0,0,0,0,-26,800,5e-6,1000,-30,3,3,3,0,0,0,-37,0.6e-6,-39,-40,-41,-42,-43,-44,
-10,200e6,30,100e6,1e15,200e9,200e9,2,10,-9,1e-4,0.1e-4,5e-4,-13,1000,-15,20000,0.001,-18,20000,10,-21,1000,0.001,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,
1,1.6666667e+11,7.6923077e+10,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
"""


def keywords(vy_load: float, begin_block: str) -> str:
    return f"""*GravitAcc
0,-9.81,0,
*FixBoundary=support_L
1,0,-1,-2,-3,-4,-5,
*FixBoundary=support_L
2,0,-1,-2,-3,-4,-5,
*FixBoundary=support_L
3,0,-1,-2,-3,-4,-5,
*FixBoundary=load_head
1,0,-1,-2,-3,-4,-5,
*FixBoundary=load_head
2,{vy_load},-1,-2,-3,-4,-5,
*FixBoundary=load_head
3,0,-1,-2,-3,-4,-5,
*MonitorNode=load_head
1,-1,-2,-3,-4,-5,-6,-7,
*MonitorNode=support_L
1,-1,-2,-3,-4,-5,-6,-7,
*UpdateMonitorDataFrequency
100
*DampNode
2,0,0.7,
*CalulationType
1
*TotalOrIncrementMethod
1
*NumTHMpStep
0,0,1
*DectionContactForce
1
*ContactDetectionAlgorithm
24
*FullContact
1
*MaxCellNum
0,5000000,-2,-3,-4,-5,-6,
*OutRestoreFileFrequency
100000000
*OutResultFileFrequency
10000
*OutPostFormat
vtk
*OutContinuumStresFileFrequency
10000
*UpdateConsoleResultFrequency
1000
*TimeStepSize
1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
*Begin
{begin_block}
*End
"""


def run_gmsh():
    import gmsh

    gmsh.initialize()
    try:
        gmsh.open(str(GEO))
        gmsh.model.mesh.generate(3)
        gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
        gmsh.write(str(MSH))
    finally:
        gmsh.finalize()


def write_case(name: str, vy_load: float, begin_block: str, nodes, phys, elems):
    path = ROOT / f"{name}.inp"
    with path.open("w", encoding="utf-8", newline="\n") as f:
        f.write(f"// Probe A mechanism: {name}\n")
        f.write("// Independent of formal SENDB; CalulationType=1\n")
        stats = write_mesh_block(f, nodes, phys, elems)
        f.write("\n")
        f.write(MAT)
        f.write(keywords(vy_load, begin_block))
    dst = TEAM / path.name
    dst.write_bytes(path.read_bytes())
    print(f"OK {name}: nodes={stats['n_nodes']} elems={stats['n_elems']} → {dst.name}")
    return stats


def main():
    run_gmsh()
    nodes, phys, elems = parse_msh2(MSH)
    n1, n2 = 30000, 20000

    # A0 seat: load_head fixed, gravity, save
    write_case(
        "PROBE_A_seat",
        0.0,
        f"*step {n1}\n*save probe_A_seat.sav",
        nodes,
        phys,
        elems,
    )
    # A1 same BC after restore (A-8 continuity)
    write_case(
        "PROBE_A_reload_same",
        0.0,
        "*restore probe_A_seat.sav\n*step " + str(n2),
        nodes,
        phys,
        elems,
    )
    # A1b new BC: load head velocity after restore
    write_case(
        "PROBE_A_reload_newbc",
        -0.01,
        "*restore probe_A_seat.sav\n*initvel\n*step " + str(n2),
        nodes,
        phys,
        elems,
    )
    # A2 continuous same BC for n1+n2
    write_case(
        "PROBE_A_continuous",
        0.0,
        f"*step {n1 + n2}",
        nodes,
        phys,
        elems,
    )
    print(f"n1={n1} n2={n2} total_cont={n1+n2}")


if __name__ == "__main__":
    main()
