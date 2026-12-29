# -*- coding: utf-8 -*-
"""Build Plan A seating mesh+INP. Does not modify gap0 / overlap formal files."""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
TEAM = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\2026-11-02-FemDem-团队版")
TOOLS = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\tools")
sys.path.insert(0, str(TOOLS))
from msh2_to_femdem_inp import parse_msh2, write_mesh_block, extract_skeleton_keywords  # noqa: E402

GEO = ROOT / "sendb_beta0_planA_seat.geo"
MSH = ROOT / "sendb_beta0_planA_seat.msh"
SKEL = ROOT / "sendb_beta0_planA_seat_skeleton.inp"
OUT_INP = ROOT / "SENDB_beta0_planA_seat.inp"
GAP_HEAD = 1.0e-5
W = 0.090


def run_gmsh():
    import gmsh

    print("RUN: gmsh", GEO.name)
    gmsh.initialize()
    try:
        gmsh.open(str(GEO))
        gmsh.model.mesh.generate(3)
        gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
        gmsh.write(str(MSH))
    finally:
        gmsh.finalize()


def verify_s4_gaps(nodes, phys_names, elems_by_phys):
    """S4 geometric verification: pad y extents vs specimen."""
    name_to_tag = {n: t for t, n in phys_names.items()}
    sets = {}
    for name in ("specimen_fem", "support_L", "support_R", "load_head"):
        tag = name_to_tag[name]
        nids = set()
        for c in elems_by_phys[tag]:
            nids.update(c)
        ys = [nodes[i][1] for i in nids]
        sets[name] = (min(ys), max(ys), len(nids))

    spec_ymin, spec_ymax, _ = sets["specimen_fem"]
    head_ymin, head_ymax, _ = sets["load_head"]
    gap_mesh = head_ymin - spec_ymax
    lines = [
        "=== S4 geometry verification ===",
        f"specimen y=[{spec_ymin:.6e}, {spec_ymax:.6e}]",
        f"support_L y=[{sets['support_L'][0]:.6e}, {sets['support_L'][1]:.6e}]",
        f"support_R y=[{sets['support_R'][0]:.6e}, {sets['support_R'][1]:.6e}]",
        f"load_head y=[{head_ymin:.6e}, {head_ymax:.6e}]",
        f"nominal gap_head = {GAP_HEAD:.6e} m",
        f"mesh gap (head_ymin - spec_ymax) = {gap_mesh:.6e} m",
        f"support_L top vs spec bottom = {sets['support_L'][1] - spec_ymin:.6e} m",
        f"support_R top vs spec bottom = {sets['support_R'][1] - spec_ymin:.6e} m",
    ]
    ok = gap_mesh > 0.0
    lines.append(
        f"S4 positive head gap: {'PASS' if ok else 'FAIL'} "
        f"(require > 0; design {GAP_HEAD:.3e})"
    )
    if abs(gap_mesh - GAP_HEAD) > 1e-9:
        lines.append(
            f"NOTE: mesh gap differs from nominal by {gap_mesh - GAP_HEAD:.3e} m"
        )
    text = "\n".join(lines) + "\n"
    (ROOT / "S4_geometry_verify.txt").write_text(text, encoding="utf-8")
    print(text)
    if not ok:
        raise SystemExit("S4 FAIL: non-positive head gap")
    return gap_mesh


def main():
    run_gmsh()
    nodes, phys_names, elems_by_phys = parse_msh2(MSH)
    gap_mesh = verify_s4_gaps(nodes, phys_names, elems_by_phys)
    kw = extract_skeleton_keywords(SKEL.read_text(encoding="utf-8"))
    with OUT_INP.open("w", encoding="utf-8", newline="\n") as f:
        f.write(
            "// SENDB beta=0 Plan A seating — independent copy\n"
            f"// source: {MSH.name}; gap_head_mesh={gap_mesh:.6e} m; g=(0,-9.81,0); vy_head=0\n"
            "// NOT Path-A; NOT formal fracture loading; does not overwrite gap0\n"
        )
        stats = write_mesh_block(f, nodes, phys_names, elems_by_phys)
        f.write("\n")
        f.write(kw)
    dst = TEAM / OUT_INP.name
    dst.write_bytes(OUT_INP.read_bytes())
    print(
        f"OK → {OUT_INP.name} / {dst.name} "
        f"nodes={stats['n_nodes']} elems={stats['n_elems']} {stats['elsets']}"
    )


if __name__ == "__main__":
    main()
