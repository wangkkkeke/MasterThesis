"""Convert cantilever_fe_quasistatic_C1_fine.inp (C3D4) to C3D10.

Corner nodes/topology kept; one unique midside node per global edge.
Node order (Abaqus C3D10): 1,2,3,4, m12, m23, m31, m14, m24, m34.
Only changes: element block, *NODE (appended midside nodes), fix/tip NSET
(appended face midside nodes), IeType 11->13, *step, output frequency.

usage: make_cantilever_c1_fine_c3d10.py <out-stem> <nstep> <out-freq>
"""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "cantilever_fe_quasistatic_C1_fine.inp"
EDGES = ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))
L = 0.45


def fmt_list(ids: list[int], per: int = 10) -> list[str]:
    return [", ".join(str(i) for i in ids[k:k + per]) + ","
            for k in range(0, len(ids), per)]


def main() -> None:
    if len(sys.argv) != 4:
        raise SystemExit(__doc__)
    stem, nstep, outfreq = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    dst = ROOT / f"{stem}.inp"
    if dst.exists():
        raise SystemExit(f"exists, refuse overwrite: {dst}")
    lines = SRC.read_text(encoding="utf-8").splitlines()

    idx = {s: i for i, s in enumerate(lines) if s.startswith("*")}
    i_node = idx["*NODE"]
    i_tet = idx["*ELEMENT, type=C3D4, ELSET=solid"]
    i_tri = idx["*ELEMENT, type=CPS3, ELSET=load"]
    i_fix = idx["*NSET,NSET=fix"]
    i_tip = idx["*NSET,NSET=tip"]
    i_mat = idx["*Material=solid"]

    nodes: dict[int, tuple[float, float, float]] = {}
    for s in lines[i_node + 1:i_tet]:
        p = s.split(",")
        nodes[int(p[0])] = (float(p[1]), float(p[2]), float(p[3]))
    tets: list[tuple[int, list[int]]] = []
    for s in lines[i_tet + 1:i_tri]:
        p = [int(v) for v in s.split(",")]
        tets.append((p[0], p[1:5]))

    def read_set(i0: int) -> list[int]:
        out: list[int] = []
        for s in lines[i0 + 1:]:
            if s.startswith("*"):
                break
            out += [int(v) for v in s.split(",") if v.strip()]
        return out

    fix = read_set(i_fix)
    tip = read_set(i_tip)

    nmax = max(nodes)
    mid: dict[tuple[int, int], int] = {}
    new_nodes: list[tuple[int, tuple[float, float, float]]] = []
    tets10: list[tuple[int, list[int]]] = []
    for eid, c in tets:
        ms = []
        for a, b in EDGES:
            key = (min(c[a], c[b]), max(c[a], c[b]))
            if key not in mid:
                nmax += 1
                mid[key] = nmax
                pa, pb = nodes[key[0]], nodes[key[1]]
                new_nodes.append((nmax, tuple((pa[k] + pb[k]) / 2 for k in range(3))))
            ms.append(mid[key])
        tets10.append((eid, c + ms))

    fix_s, tip_s = set(fix), set(tip)
    xyz_new = dict(new_nodes)
    fix_add = sorted(m for (a, b), m in mid.items() if a in fix_s and b in fix_s)
    tip_add = sorted(m for (a, b), m in mid.items() if a in tip_s and b in tip_s)
    for m in fix_add:
        assert abs(xyz_new[m][0]) < 1e-9, m
    for m in tip_add:
        assert abs(xyz_new[m][0] - L) < 1e-9, m

    mat = lines[i_mat + 1]
    assert mat.startswith("11,"), mat
    mat13 = "13," + mat[3:]

    out: list[str] = [
        "// C3D10 from cantilever_fe_quasistatic_C1_fine.inp (C3D4), Abaqus order",
        f"// nodes={len(nodes) + len(new_nodes)} (corner {len(nodes)} + mid {len(new_nodes)}) "
        f"tets={len(tets10)} load_tris(CPS3 kept) "
        f"fix={len(fix) + len(fix_add)} tip={len(tip) + len(tip_add)}",
    ]
    out += lines[i_node:i_tet]
    out += [f"{n}, {x:.10g}, {y:.10g}, {z:.10g}" for n, (x, y, z) in new_nodes]
    out.append("*ELEMENT, type=C3D10, ELSET=solid")
    out += [f"{e}, " + ", ".join(str(v) for v in c) for e, c in tets10]
    out += lines[i_tri:i_fix]
    out.append(lines[i_fix])
    out += fmt_list(fix + fix_add)
    out.append(lines[i_tip])
    out += fmt_list(tip + tip_add)
    out.append(lines[i_mat])
    out.append(mat13)
    rest = lines[i_mat + 2:]
    for k, s in enumerate(rest):
        if s.startswith("*step"):
            rest[k] = f"*step {nstep}"
        if s in ("*OutResultFileFrequency", "*OutContinuumStresFileFrequency"):
            rest[k + 1] = str(outfreq)
    out += rest
    dst.write_text("\n".join(out) + "\n", encoding="utf-8")

    print(f"written {dst.name}")
    print(f"corner nodes {len(nodes)}  mid nodes {len(new_nodes)}  total {len(nodes) + len(new_nodes)}")
    print(f"tets {len(tets10)}  nodes/elem {len(tets10[0][1])}")
    print(f"fix {len(fix)} + {len(fix_add)} = {len(fix) + len(fix_add)}")
    print(f"tip {len(tip)} + {len(tip_add)} = {len(tip) + len(tip_add)}")
    print(f"material row1: {mat13[:40]}...")


if __name__ == "__main__":
    main()
