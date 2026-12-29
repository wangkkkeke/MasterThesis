# -*- coding: utf-8 -*-
"""Build SENDB beta=0 mesh + FemDem INP (no solver run)."""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
TEAM_TOOLS = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\tools")
sys.path.insert(0, str(TEAM_TOOLS))

from msh2_to_femdem_inp import parse_msh2, write_mesh_block, extract_skeleton_keywords  # noqa: E402


def run_gmsh():
    """Mesh via gmsh Python API (Windows: gmsh.bat not always on subprocess PATH)."""
    import gmsh

    geo = ROOT / "sendb_beta0.geo"
    msh = ROOT / "sendb_beta0.msh"
    print("RUN: gmsh Python API", geo.name)
    gmsh.initialize()
    try:
        gmsh.open(str(geo))
        gmsh.model.mesh.generate(3)
        gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
        gmsh.write(str(msh))
    finally:
        gmsh.finalize()
    if not msh.is_file():
        raise SystemExit("msh not written")
    return msh


def static_checks(nodes, phys_names, elems_by_phys):
    report = []
    required = {"specimen_fem", "support_L", "support_R", "load_head"}
    names = set(phys_names.values()) | {
        DEFAULT_FALLBACK.get(t) for t in elems_by_phys
    }
    # resolve names from phys_names preferentially
    tag_to_name = dict(phys_names)
    present = {tag_to_name.get(t, f"tag{t}") for t in elems_by_phys}
    report.append(f"physical volumes with tets: {sorted(present)}")
    missing = required - present
    if missing:
        raise SystemExit(f"missing physical volumes: {missing}; have {present}")

    xs = [p[0] for p in nodes.values()]
    ys = [p[1] for p in nodes.values()]
    zs = [p[2] for p in nodes.values()]
    report.append(
        f"bbox m: x[{min(xs):.4f},{max(xs):.4f}] "
        f"y[{min(ys):.4f},{max(ys):.4f}] z[{min(zs):.4f},{max(zs):.4f}]"
    )
    # hard geometry expectations (with pads)
    assert abs(min(xs) + 0.090) < 0.02, "x min not near -L/2 (allow pad)"
    assert abs(max(xs) - 0.090) < 0.02, "x max not near +L/2"
    assert min(ys) < -0.001, "supports should extend below y=0"
    assert max(ys) > 0.090, "load_head should extend above W"
    assert abs(max(zs) - 0.072) < 1e-3, "thickness B!=72mm"
    n_tet = sum(len(v) for v in elems_by_phys.values())
    report.append(f"nodes={len(nodes)} tets={n_tet}")
    if n_tet < 100:
        raise SystemExit("mesh too coarse / empty")
    if n_tet > 400000:
        raise SystemExit(f"mesh too large for first draft: {n_tet}")
    return report


DEFAULT_FALLBACK = {}


def assemble(msh: Path):
    nodes, phys_names, elems_by_phys = parse_msh2(msh)
    checks = static_checks(nodes, phys_names, elems_by_phys)
    for line in checks:
        print("CHECK:", line)

    skel = (ROOT / "sendb_beta0_skeleton.inp").read_text(encoding="utf-8")
    kw = extract_skeleton_keywords(skel)
    out = ROOT / "SENDB_beta0_channel_cal.inp"
    with out.open("w", encoding="utf-8", newline="\n") as f:
        f.write(
            "// SENDB beta=0 channel-calibration INP\n"
            "// AUTO-BUILT — continuum specimen + 3 flat pads; NO DEM particles\n"
            "// NOT authorized for literature quantitative claim; Monitor Fy != Pcr\n"
            f"// source: {msh.name}\n"
            "// geometry locked: L180 W90 B72 a36 d45 beta0; tn=0.8mm HYPOTHESIS; flat pads HYPOTHESIS\n"
        )
        stats = write_mesh_block(f, nodes, phys_names, elems_by_phys)
        f.write("\n")
        f.write(kw)
    print(f"OK → {out}")
    print(f"  nodes={stats['n_nodes']} elems={stats['n_elems']} elsets={stats['elsets']}")
    # also copy path note for thesis lit folder root
    return out, stats, checks


def main():
    msh = run_gmsh()
    assemble(msh)


if __name__ == "__main__":
    main()
