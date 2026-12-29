"""Gmsh finer cantilever mesh -> FemDem C1 quasistatic inp."""
from __future__ import annotations

from collections import defaultdict
from pathlib import Path

import gmsh

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "cantilever_fe_quasistatic_C1_fine.inp"

L, B, H = 0.45, 0.04, 0.04
LC = 0.006
PY = -14853

KW = """*Material=solid
11,2300,1.5e+08,0.3,10000000,10000000,30,-7,0,0,0,0,0,0,-14,1,0.2,1,0,-19,0,0,0,0,0,0,-26,0,0,0,-30,0,0,0,0,0,0,-37,0,-39,0,0,-42,-43,-44,
-10,0,30,0,1e15,0,0,0,0,-9,0,0,0,-13,0,-15,0,0,-18,0,0,-21,0,0,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,
1,1.25e+08,57692308,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
*GravitAcc
0,0,0,
*FixBoundary=fix
1,0,-1,-2,-3,-4,-5,
*FixBoundary=fix
2,0,-1,-2,-3,-4,-5,
*FixBoundary=fix
3,0,-1,-2,-3,-4,-5,
*SForceBoundary=load
2,{py},-1,-2,-3,-4,-5,
*MonitorNode=tip
1,-1,-2,-3,-4,-5,-6,-7,
*MonitorNode=fix
1,-1,-2,-3,-4,-5,-6,-7,
*UpdateMonitorDataFrequency
100
*DampNode
2,0,0.35,
*CalulationType
1
*TotalOrIncrementMethod
1
*NumTHMpStep
0,0,1
*DectionContactForce
2
*FullContact
1
*OutRestoreFileFrequency
100000000
*OutResultFileFrequency
200000
*OutPostFormat
vtk
*OutContinuumStresFileFrequency
200000
*UpdateConsoleResultFrequency
2000
*TimeStepSize
1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
*Begin
*step 1500000
*End
""".format(py=PY)


def chunks(seq, n=10):
    for i in range(0, len(seq), n):
        yield seq[i : i + n]


def write_id_block(lines, ids):
    for grp in chunks(ids, 10):
        lines.append(", ".join(str(i) for i in grp) + ",")


def main() -> None:
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("c1fine")
    gmsh.model.occ.addBox(0.0, 0.0, 0.0, L, B, H)
    gmsh.model.occ.synchronize()
    gmsh.option.setNumber("Mesh.CharacteristicLengthMin", LC)
    gmsh.option.setNumber("Mesh.CharacteristicLengthMax", LC)
    gmsh.model.mesh.generate(3)

    node_tags, coords, _ = gmsh.model.mesh.getNodes()
    nodes = {}
    for i, tag in enumerate(node_tags):
        nodes[int(tag)] = (
            float(coords[3 * i]),
            float(coords[3 * i + 1]),
            float(coords[3 * i + 2]),
        )

    etypes, etags, econn = gmsh.model.mesh.getElements(3)
    tets = []
    for etype, conn in zip(etypes, econn):
        if etype != 4:
            continue
        for j in range(0, len(conn), 4):
            tets.append(tuple(int(x) for x in conn[j : j + 4]))

    # remap node ids to 1..N
    old = sorted(nodes)
    remap = {oid: i + 1 for i, oid in enumerate(old)}
    nodes2 = {remap[k]: nodes[k] for k in old}
    tets2 = [tuple(remap[n] for n in t) for t in tets]

    fix = [nid for nid, (x, y, z) in nodes2.items() if abs(x) <= 1e-8]
    tip = [nid for nid, (x, y, z) in nodes2.items() if abs(x - L) <= 1e-8]

    faces = defaultdict(int)
    face_nodes = {}
    tet_faces = ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3))
    for t in tets2:
        for a, b, c in tet_faces:
            key = tuple(sorted((t[a], t[b], t[c])))
            faces[key] += 1
            face_nodes[key] = (t[a], t[b], t[c])
    load_tris = []
    for key, cnt in faces.items():
        if cnt != 1:
            continue
        n1, n2, n3 = face_nodes[key]
        xs = [nodes2[n][0] for n in (n1, n2, n3)]
        if min(xs) >= L - 1e-8:
            load_tris.append((n1, n2, n3))

    gmsh.finalize()

    lines = [
        "// 纯 FE 悬臂梁准静态 C1 加密网格 lc=0.006 m，py=-14853 Pa",
        f"// nodes={len(nodes2)} tets={len(tets2)} load_tris={len(load_tris)} fix={len(fix)} tip={len(tip)}",
        "*NODE",
    ]
    for nid in range(1, len(nodes2) + 1):
        x, y, z = nodes2[nid]
        lines.append(f"{nid}, {x:.10g}, {y:.10g}, {z:.10g}")
    lines.append("*ELEMENT, type=C3D4, ELSET=solid")
    for i, t in enumerate(tets2, 1):
        lines.append(f"{i}, {t[0]}, {t[1]}, {t[2]}, {t[3]}")
    e0 = len(tets2) + 1
    lines.append("*ELEMENT, type=CPS3, ELSET=load")
    for i, f in enumerate(load_tris):
        lines.append(f"{e0 + i}, {f[0]}, {f[1]}, {f[2]}")
    lines.append("*ELSET,ELSET=solid")
    write_id_block(lines, list(range(1, len(tets2) + 1)))
    lines.append("*ELSET,ELSET=load")
    write_id_block(lines, list(range(e0, e0 + len(load_tris))))
    lines.append("*NSET,NSET=fix")
    write_id_block(lines, sorted(fix))
    lines.append("*NSET,NSET=tip")
    write_id_block(lines, sorted(tip))
    lines.append(KW)
    OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"wrote {OUT.name} nodes={len(nodes2)} tets={len(tets2)}")


if __name__ == "__main__":
    main()
