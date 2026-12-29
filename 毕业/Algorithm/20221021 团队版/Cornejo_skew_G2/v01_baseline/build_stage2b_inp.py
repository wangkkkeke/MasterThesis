# -*- coding: utf-8 -*-
"""Build Stage2b extended elastic diagnosis INP (higher V, more steps). Versioned copy."""
from __future__ import annotations
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
TOOLS = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\tools")
sys.path.insert(0, str(TOOLS))
from msh2_to_femdem_inp import parse_msh2, write_mesh_block, extract_skeleton_keywords  # noqa: E402

MSH = ROOT / "cornejo_skew_v01.msh"
SKEL = ROOT / "cornejo_stage2b_elastic_skeleton.inp"
OUT = ROOT / "Cornejo_skew_v01_stage2b_elastic.inp"
TEAM = ROOT.parents[0]


def main():
    nodes, phys, elems = parse_msh2(MSH)
    kw = extract_skeleton_keywords(SKEL.read_text(encoding="utf-8"))
    with OUT.open("w", encoding="utf-8", newline="\n") as f:
        f.write(
            "// Cornejo G2 v01 Stage2b — extended elastic/contact diagnosis\n"
            "// V_LOAD=1.0 m/s, step=250000 【数值假设】for visible TPB deflection\n"
            "// NOT formal PASS; does not overwrite Stage2a\n"
        )
        stats = write_mesh_block(f, nodes, phys, elems)
        f.write("\n" + kw)
    dst = TEAM / OUT.name
    dst.write_bytes(OUT.read_bytes())
    print(f"OK {OUT.name} / {dst.name} {stats}")


if __name__ == "__main__":
    main()
