# -*- coding: utf-8 -*-
"""Build minimal uniaxial FE Monitor-Fy calibration INP (no SENDB, no multi-contact).

Geometry: a x H x a column, y = loading axis.
Theory (continuum, free sides, small strain): F_ref = E*A/H * |Delta|.
Does NOT prove SENDB three-pad contact Monitor equals total contact force.
"""
from __future__ import annotations

from pathlib import Path

ROOT = Path(__file__).resolve().parent

# --- calibration constants (SI) ---
A_SIDE = 0.05  # m
H = 0.10  # m
E = 1.5e8  # Pa (same order as force_probe)
NU = 0.20
RHO = 2300.0
V_LOAD = 0.001  # m/s (fixed-velocity top)
N_STEP = 80000
MON_FREQ = 100
LC = 0.0125  # mesh size ~4 elems per side


def mesh_box():
    import gmsh

    geo = ROOT / "uniaxial_box.geo"
    msh = ROOT / "uniaxial_box.msh"
    geo.write_text(
        f"""
SetFactory("OpenCASCADE");
a = {A_SIDE};
H = {H};
Box(1) = {{0, 0, 0, a, H, a}};
Physical Volume("specimen") = {{1}};
Mesh.CharacteristicLengthMin = {LC};
Mesh.CharacteristicLengthMax = {LC};
Mesh.Algorithm3D = 1;
""",
        encoding="utf-8",
    )
    gmsh.initialize()
    try:
        gmsh.open(str(geo))
        gmsh.model.mesh.generate(3)
        gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
        gmsh.write(str(msh))
    finally:
        gmsh.finalize()
    return msh


def parse_msh2(path: Path):
    text = path.read_text(encoding="utf-8", errors="replace").splitlines()
    nodes = {}
    elems = []
    i = 0
    n = len(text)
    while i < n:
        line = text[i].strip()
        if line == "$Nodes":
            i += 1
            nn = int(text[i].strip())
            i += 1
            for _ in range(nn):
                p = text[i].split()
                nodes[int(p[0])] = (float(p[1]), float(p[2]), float(p[3]))
                i += 1
            continue
        if line == "$Elements":
            i += 1
            ne = int(text[i].strip())
            i += 1
            for _ in range(ne):
                p = text[i].split()
                etype = int(p[1])
                ntags = int(p[2])
                conn = [int(x) for x in p[3 + ntags :]]
                if etype == 4 and len(conn) == 4:
                    elems.append(tuple(conn))
                i += 1
            continue
        i += 1
    return nodes, elems


def write_ids(f, ids, width=10):
    ids = list(ids)
    for k in range(0, len(ids), width):
        chunk = ids[k : k + width]
        f.write(", ".join(str(x) for x in chunk))
        f.write(",\n")


def build_inp(nodes, elems):
    ys = [p[1] for p in nodes.values()]
    xs = [p[0] for p in nodes.values()]
    y0, y1 = min(ys), max(ys)
    xmid = 0.5 * (min(xs) + max(xs))
    tol = 1e-9
    bot = sorted(i for i, p in nodes.items() if abs(p[1] - y0) <= tol)
    top = sorted(i for i, p in nodes.items() if abs(p[1] - y1) <= tol)
    bot_L = sorted(i for i in bot if nodes[i][0] < xmid - tol)
    bot_R = sorted(i for i in bot if nodes[i][0] >= xmid - tol)
    top_L = sorted(i for i in top if nodes[i][0] < xmid - tol)
    top_R = sorted(i for i in top if nodes[i][0] >= xmid - tol)
    assert bot and top
    assert len(bot_L) + len(bot_R) == len(bot)
    assert len(top_L) + len(top_R) == len(top)

    A = A_SIDE * A_SIDE
    k_ax = E * A / H
    meta = ROOT / "CAL_PARAMS.txt"
    meta.write_text(
        "\n".join(
            [
                f"a={A_SIDE}",
                f"H={H}",
                f"A={A}",
                f"E={E}",
                f"nu={NU}",
                f"rho={RHO}",
                f"V_LOAD={V_LOAD}",
                f"k_axial_EA_over_H={k_ax}",
                f"n_nodes={len(nodes)}",
                f"n_tets={len(elems)}",
                f"n_bot={len(bot)} n_top={len(top)}",
                f"n_bot_L={len(bot_L)} n_bot_R={len(bot_R)}",
                f"n_top_L={len(top_L)} n_top_R={len(top_R)}",
                f"F_ref = k_axial * abs(Uy_top)",
                "NOTE: continuum uniaxial formula; FE discretization error expected.",
                "NOTE: does not prove SENDB pad-contact Monitor == total contact force.",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    inp = ROOT / "MONITOR_FY_MIN_CAL.inp"
    with inp.open("w", encoding="utf-8", newline="\n") as f:
        f.write("// Minimal uniaxial FE Monitor Fy calibration\n")
        f.write("// Single continuum block; no pads; contact detection OFF\n")
        f.write(f"// F_ref = E*A/H*|Uy| ; E={E}, A={A}, H={H}, k={k_ax}\n")
        f.write("// Same *MonitorNode data-row form as SENDB beta0 channel cal\n")
        f.write("*NODE\n")
        for nid in sorted(nodes):
            x, y, z = nodes[nid]
            f.write(f"{nid}, {x:.10g}, {y:.10g}, {z:.10g}\n")
        f.write("*ELEMENT, type=C3D4, ELSET=specimen\n")
        for eid, conn in enumerate(elems, start=1):
            f.write(f"{eid}, {conn[0]}, {conn[1]}, {conn[2]}, {conn[3]}\n")
        f.write("*ELSET,ELSET=specimen\n")
        write_ids(f, range(1, len(elems) + 1))
        for name, ids in [
            ("plate_bot", bot),
            ("plate_top", top),
            ("bot_L", bot_L),
            ("bot_R", bot_R),
            ("top_L", top_L),
            ("top_R", top_R),
        ]:
            f.write(f"*NSET,NSET={name}\n")
            write_ids(f, ids)
        # Material: IeType 11 continuum (force_probe style)
        f.write("*Material=specimen\n")
        f.write(
            f"11,{RHO:g},{E:g},{NU:g},1e7,1e7,30,-7,0,0,0,0,0,0,-14,1,0.2,1,0,"
            "-19,0,0,0,0,0,0,-26,0,0,0,-30,0,0,0,0,0,0,-37,0,-39,0,0,-42,-43,-44,\n"
        )
        f.write(
            "-10,0,30,0,1e15,0,0,0,0,-9,0,0,0,-13,0,-15,0,0,-18,0,0,-21,0,0,"
            "-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,\n"
        )
        # joint/bond fillers (force_probe third line pattern)
        g = 1.25e8
        f.write(
            f"1,{g:g},{g*0.46153846:g},0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,"
            "0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,\n"
        )
        f.write("*GravitAcc\n0,0,0,\n")
        # bottom fully fixed; top lateral fixed + prescribed vy
        f.write("*FixBoundary=plate_bot\n1,0,-1,-2,-3,-4,-5,\n")
        f.write("*FixBoundary=plate_bot\n2,0,-1,-2,-3,-4,-5,\n")
        f.write("*FixBoundary=plate_bot\n3,0,-1,-2,-3,-4,-5,\n")
        f.write("*FixBoundary=plate_top\n1,0,-1,-2,-3,-4,-5,\n")
        f.write(f"*FixBoundary=plate_top\n2,{-V_LOAD:g},-1,-2,-3,-4,-5,\n")
        f.write("*FixBoundary=plate_top\n3,0,-1,-2,-3,-4,-5,\n")
        for name in ("plate_bot", "plate_top", "bot_L", "bot_R", "top_L", "top_R"):
            f.write(f"*MonitorNode={name}\n1,-1,-2,-3,-4,-5,-6,-7,\n")
        f.write(f"*UpdateMonitorDataFrequency\n{MON_FREQ}\n")
        f.write("*DampNode\n2,0,0.7,\n")
        f.write("*CalulationType\n1\n")
        f.write("*TotalOrIncrementMethod\n1\n")
        f.write("*NumTHMpStep\n0,0,1\n")
        f.write("*DectionContactForce\n0\n")
        f.write("*FullContact\n0\n")
        f.write("*OutRestoreFileFrequency\n100000000\n")
        f.write("*OutResultFileFrequency\n20000\n")
        f.write("*OutPostFormat\nvtk\n")
        f.write("*OutContinuumStresFileFrequency\n20000\n")
        f.write("*UpdateConsoleResultFrequency\n1000\n")
        f.write("*TimeStepSize\n1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,\n")
        f.write(f"*Begin\n*step {N_STEP}\n*End\n")

    print("WROTE", inp)
    print("META", meta)
    print(
        f"nodes={len(nodes)} tets={len(elems)} "
        f"bot/top={len(bot)}/{len(top)} k_ax={k_ax:.6e}"
    )
    return inp


def main():
    msh = mesh_box()
    nodes, elems = parse_msh2(msh)
    if len(elems) < 10:
        raise SystemExit(f"mesh too coarse: {len(elems)} tets")
    build_inp(nodes, elems)


if __name__ == "__main__":
    main()
