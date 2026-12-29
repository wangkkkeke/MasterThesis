"""Build L/h=50 6-layer Pure-FEM mesh (single-variable vs 4-layer). No physics change."""
from __future__ import annotations

import math
from collections import defaultdict
from pathlib import Path

import gmsh
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "out-slender_Lh50_benchmark"
INP_OUT = OUT / "cantilever_fe_Lh50_6layer.inp"
INP_ROOT = ROOT / "cantilever_fe_Lh50_6layer.inp"
GEO = OUT / "Lh50_6layer.geo"

L, B, H = 0.5, 0.01, 0.01
E, NU, RHO = 1.5e8, 0.3, 2300.0
LC = H / 6.0  # only change vs 4-layer density target
PY = -4010.023689
# 4-layer observed: 15e6 steps -> t=2.208449 s
T_TARGET = 2.208449
HMIN_4 = 1.316372e-03
DT_4 = T_TARGET / 15_000_000


def chunks(seq, n=10):
    for i in range(0, len(seq), n):
        yield seq[i : i + n]


def write_id_block(lines, ids):
    for grp in chunks(list(ids), 10):
        lines.append(", ".join(str(i) for i in grp) + ",")


def write_geo():
    GEO.write_text(
        f"""// L/h=50 6-layer section (single-variable vs Lh50_4layer)
// L={L}, b=h={H}, lc={LC}
SetFactory("OpenCASCADE");
Box(1) = {{0, 0, 0, {L}, {B}, {H}}};
Mesh.CharacteristicLengthMin = {LC};
Mesh.CharacteristicLengthMax = {LC};
MeshSize {{ PointsOf{{ Volume{{1}}; }} }} = {LC};
Physical Volume("solid") = {{1}};
eps = 1e-9;
sfix() = Surface In BoundingBox{{-eps, -eps, -eps, eps, {B}+eps, {H}+eps}};
sload() = Surface In BoundingBox{{{L}-eps, -eps, -eps, {L}+eps, {B}+eps, {H}+eps}};
Physical Surface("fix") = {{sfix()}};
Physical Surface("load") = {{sload()}};
Mesh 3;
""",
        encoding="utf-8",
    )


def edge_min(nodes, tets) -> float:
    emin = 1e9
    seen = set()
    for t in tets:
        for a, b in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)):
            i, j = t[a], t[b]
            key = (i, j) if i < j else (j, i)
            if key in seen:
                continue
            seen.add(key)
            pa = np.array(nodes[key[0]])
            pb = np.array(nodes[key[1]])
            emin = min(emin, float(np.linalg.norm(pb - pa)))
    return emin


def main() -> None:
    OUT.mkdir(exist_ok=True)
    write_geo()

    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("Lh50_6layer")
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
    etypes, _etags, econn = gmsh.model.mesh.getElements(3)
    tets = []
    for etype, conn in zip(etypes, econn):
        if etype != 4:
            continue
        for j in range(0, len(conn), 4):
            tets.append(tuple(int(x) for x in conn[j : j + 4]))

    old = sorted(nodes)
    remap = {oid: i + 1 for i, oid in enumerate(old)}
    nodes2 = {remap[k]: nodes[k] for k in old}
    tets2 = [tuple(remap[n] for n in t) for t in tets]

    fix = [nid for nid, (x, _y, _z) in nodes2.items() if abs(x) <= 1e-8]
    tip_face = [nid for nid, (x, _y, _z) in nodes2.items() if abs(x - L) <= 1e-8]
    # section-center tip: nearest free-end node to (L, 0.005, 0.005)
    tip_center = min(
        tip_face,
        key=lambda nid: (nodes2[nid][1] - 0.005) ** 2 + (nodes2[nid][2] - 0.005) ** 2,
    )
    yc, zc = nodes2[tip_center][1], nodes2[tip_center][2]
    dist = math.hypot(yc - 0.005, zc - 0.005)

    faces: dict[tuple[int, int, int], int] = defaultdict(int)
    face_nodes: dict[tuple[int, int, int], tuple[int, int, int]] = {}
    for t in tets2:
        for a, b, c in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)):
            key = tuple(sorted((t[a], t[b], t[c])))
            faces[key] += 1
            face_nodes[key] = (t[a], t[b], t[c])
    load_tris = []
    for key, cnt in faces.items():
        if cnt != 1:
            continue
        n1, n2, n3 = face_nodes[key]
        if min(nodes2[n][0] for n in (n1, n2, n3)) >= L - 1e-8:
            load_tris.append((n1, n2, n3))

    hmin = edge_min(nodes2, tets2)
    dt6 = DT_4 * (hmin / HMIN_4)
    nstep = max(int(round(T_TARGET / dt6)), 15_000_000)
    # cap absurd growth but keep ~2.2s
    print(f"hmin={hmin:.6e} dt6~{dt6:.3e} nstep={nstep} t~{nstep*dt6:.4f}s")

    kw = f"""*Material=solid
11,{RHO},{E:.3e},{NU},10000000,10000000,30,-7,0,0,0,0,0,0,-14,1,0.2,1,0,-19,0,0,0,0,0,0,-26,0,0,0,-30,0,0,0,0,0,0,-37,0,-39,0,0,-42,-43,-44,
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
2,{PY:.6f},-1,-2,-3,-4,-5,
*MonitorNode=tip_center
1,-1,-2,-3,-4,-5,-6,-7,
*MonitorNode=tip_face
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
*step {nstep}
*End
"""

    lines = [
        f"// Pure FE slender L/h=50 6-layer benchmark, lc={LC} m, py={PY} Pa",
        f"// ONLY change vs 4-layer: section density lc=H/6; same L,E,P,damping,CPU",
        f"// nodes={len(nodes2)} tets={len(tets2)} load_tris={len(load_tris)} "
        f"fix={len(fix)} tip_face={len(tip_face)} tip_center={tip_center} "
        f"center_yz=({yc:.6g},{zc:.6g}) dist={dist:.3e} hmin={hmin:.6e} nstep={nstep}",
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
    write_id_block(lines, range(1, len(tets2) + 1))
    lines.append("*ELSET,ELSET=load")
    write_id_block(lines, range(e0, e0 + len(load_tris)))
    lines.append("*NSET,NSET=fix")
    write_id_block(lines, sorted(fix))
    lines.append("*NSET,NSET=tip_face")
    write_id_block(lines, sorted(tip_face))
    lines.append("*NSET,NSET=tip_center")
    lines.append(f"{tip_center},")
    lines.append(kw)

    text = "\n".join(lines) + "\n"
    INP_OUT.write_text(text, encoding="utf-8")
    INP_ROOT.write_text(text, encoding="utf-8")
    meta = (
        f"Lh50 6-layer mesh built\n"
        f"nodes={len(nodes2)} tets={len(tets2)}\n"
        f"lc={LC} tip_center={tip_center} yz=({yc},{zc}) dist={dist}\n"
        f"hmin={hmin} nstep={nstep} t_target~{T_TARGET}\n"
    )
    (OUT / "Lh50_6layer_build.txt").write_text(meta, encoding="utf-8")
    print(meta)
    gmsh.finalize()


if __name__ == "__main__":
    main()
