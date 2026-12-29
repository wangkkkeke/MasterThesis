# -*- coding: utf-8 -*-
"""Build SENDB beta=0 zero-overlap (gap=0) P1 control INP. Does not overwrite overlap INP."""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
TEAM_TOOLS = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\tools")
sys.path.insert(0, str(TEAM_TOOLS))

from msh2_to_femdem_inp import parse_msh2, write_mesh_block, extract_skeleton_keywords  # noqa: E402


def run_gmsh():
    import gmsh

    geo = ROOT / "sendb_beta0_gap0.geo"
    msh = ROOT / "sendb_beta0_gap0.msh"
    print("RUN: gmsh", geo.name)
    gmsh.initialize()
    try:
        gmsh.open(str(geo))
        gmsh.model.mesh.generate(3)
        gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
        gmsh.write(str(msh))
    finally:
        gmsh.finalize()
    return msh


def main():
    msh = run_gmsh()
    nodes, phys_names, elems_by_phys = parse_msh2(msh)
    # quick y extents for pads
    names = {t: phys_names.get(t, str(t)) for t in elems_by_phys}
    for tag, elems in elems_by_phys.items():
        nset = set()
        for c in elems:
            nset.update(c)
        ys = [nodes[i][1] for i in nset]
        print(f"VOL {names.get(tag,tag)}: n_nodes~{len(nset)} y[{min(ys):.6e},{max(ys):.6e}]")

    skel = (ROOT / "sendb_beta0_skeleton.inp").read_text(encoding="utf-8")
    kw = extract_skeleton_keywords(skel)
    out = ROOT / "SENDB_beta0_channel_cal_gap0.inp"
    with out.open("w", encoding="utf-8", newline="\n") as f:
        f.write(
            "// SENDB beta=0 P1 CONTROL: gap=0 (zero geometric overlap)\n"
            "// All other keywords identical to channel-cal skeleton; NOT Path-A\n"
            f"// source: {msh.name}\n"
        )
        stats = write_mesh_block(f, nodes, phys_names, elems_by_phys)
        f.write("\n")
        f.write(kw)
    print(f"OK → {out} nodes={stats['n_nodes']} elems={stats['n_elems']}")


if __name__ == "__main__":
    main()
