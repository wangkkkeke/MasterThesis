# -*- coding: utf-8 -*-
"""
Probe B: extract Plan-A pad mesh (support_L/R + load_head) from sendb_beta0_gap0.msh
and write gravity / zero-g INPs. Does not modify formal SENDB files.
"""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
TEAM = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\2026-11-02-FemDem-团队版")
TOOLS = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\tools")
MSH = TEAM / "TPB_mixed_mode_lit" / "sendb_beta0_model" / "sendb_beta0_gap0.msh"

sys.path.insert(0, str(TOOLS))
from msh2_to_femdem_inp import parse_msh2, write_mesh_block  # noqa: E402

PAD_NAMES = {"support_L", "support_R", "load_head"}

MAT_PAD = """*Material={name}
11,7800,2.0e+11,0.30,1.5e+11,1.5e+11,0,-7,1e-12,1e-12,1e-12,0,0,0,-14,1.0,0.2,1.0,0,-19,3.0,3.0,3.0,0,0,0,-26,800,5e-6,1000,-30,3,3,3,0,0,0,-37,0.6e-6,-39,-40,-41,-42,-43,-44,
-10,200e6,30,100e6,1e15,200e9,200e9,2,10,-9,1e-4,0.1e-4,5e-4,-13,1000,-15,20000,0.001,-18,20000,10,-21,1000,0.001,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,
1,1.6666667e+11,7.6923077e+10,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
"""

KEYWORDS = """
// Probe B: pad-only gravity Monitor baseline
// Pads/mesh from sendb_beta0_gap0.msh; materials/BC match Plan-A SENDB pads
// load_head uy=0 (fixed); no specimen; contact OFF
*GravitAcc
{gx},{gy},{gz},
*FixBoundary=support_L
1,0,-1,-2,-3,-4,-5,
*FixBoundary=support_L
2,0,-1,-2,-3,-4,-5,
*FixBoundary=support_L
3,0,-1,-2,-3,-4,-5,
*FixBoundary=support_R
2,0,-1,-2,-3,-4,-5,
*FixBoundary=support_R
3,0,-1,-2,-3,-4,-5,
*FixBoundary=load_head
1,0,-1,-2,-3,-4,-5,
*FixBoundary=load_head
2,0,-1,-2,-3,-4,-5,
*FixBoundary=load_head
3,0,-1,-2,-3,-4,-5,
*MonitorNode=load_head
1,-1,-2,-3,-4,-5,-6,-7,
*MonitorNode=support_L
1,-1,-2,-3,-4,-5,-6,-7,
*MonitorNode=support_R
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
0
*FullContact
0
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
*step {nstep}
*End
"""


def write_inp(path: Path, nodes, phys_names, elems_by_phys, g, nstep: int, tag: str):
    with path.open("w", encoding="utf-8", newline="\n") as f:
        f.write(
            f"// PROBE_B pad gravity baseline [{tag}]\n"
            f"// source msh: {MSH.name} (pads only)\n"
            f"// GravitAcc = {g}; W_pad_theory = 0.528892 N\n"
            "// NOT a formal SENDB run; NOT Path-A\n"
        )
        stats = write_mesh_block(f, nodes, phys_names, elems_by_phys)
        f.write("\n")
        for name in ("support_L", "support_R", "load_head"):
            f.write(MAT_PAD.format(name=name))
        f.write(
            KEYWORDS.format(
                gx=g[0], gy=g[1], gz=g[2], nstep=nstep
            ).lstrip("\n")
        )
    return stats


def main():
    nodes, phys_names, elems_by_phys = parse_msh2(MSH)
    # keep only pad physical volumes
    keep = {}
    for tag, name in phys_names.items():
        if name in PAD_NAMES and elems_by_phys.get(tag):
            keep[tag] = name
    if len(keep) != 3:
        raise SystemExit(f"expected 3 pads, got {keep}")

    pad_elems = {t: elems_by_phys[t] for t in keep}
    # drop unused nodes
    used = set()
    for tets in pad_elems.values():
        for c in tets:
            used.update(c)
    pad_nodes = {nid: nodes[nid] for nid in used}

    nstep = 20000
    out_g = ROOT / "PROBE_B_pads_gravity.inp"
    out_0 = ROOT / "PROBE_B_pads_nogravity.inp"
    s1 = write_inp(out_g, pad_nodes, keep, pad_elems, (0.0, -9.81, 0.0), nstep, "g=-9.81")
    s2 = write_inp(out_0, pad_nodes, keep, pad_elems, (0.0, 0.0, 0.0), nstep, "g=0")

    # also copy to FemDem root for stdin runner
    for src in (out_g, out_0):
        dst = TEAM / src.name
        dst.write_bytes(src.read_bytes())
        print(f"copied → {dst}")

    print(f"OK pads={keep}")
    print(f"  gravity: {out_g} nodes={s1['n_nodes']} elems={s1['n_elems']} {s1['elsets']}")
    print(f"  nograv : {out_0} nodes={s2['n_nodes']} elems={s2['n_elems']} {s2['elsets']}")


if __name__ == "__main__":
    main()
