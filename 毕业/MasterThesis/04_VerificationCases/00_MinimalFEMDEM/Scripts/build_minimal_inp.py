#!/usr/bin/env python3
"""Generate minimal 2D FEM column inp (Demo.inp compatible layout)."""
from pathlib import Path

LFEM = 0.05
H = 0.10
H_MESH = 0.01
Z = 0.1

OUT = Path(__file__).resolve().parents[1] / "Input" / "minimal_coupling.inp"


def node_index(i: int, j: int, nx: int) -> int:
    return i + j * nx + 1


def build_mesh():
    nx = int(round(LFEM / H_MESH)) + 1
    ny = int(round(H / H_MESH)) + 1
    nodes = []
    for j in range(ny):
        y = j * H_MESH
        for i in range(nx):
            x = i * H_MESH
            nodes.append((node_index(i, j, nx), x, y, Z))

    elems = []
    eid = 1
    for j in range(ny - 1):
        for i in range(nx - 1):
            n0 = node_index(i, j, nx)
            n1 = node_index(i + 1, j, nx)
            n2 = node_index(i + 1, j + 1, nx)
            n3 = node_index(i, j + 1, nx)
            elems.append((eid, n0, n1, n3))
            eid += 1
            elems.append((eid, n1, n2, n3))
            eid += 1

    left_nodes = [node_index(0, j, nx) for j in range(ny)]
    bottom_nodes = [node_index(i, 0, nx) for i in range(nx)]
    iface_nodes = [node_index(nx - 1, j, nx) for j in range(ny)]
    return nodes, elems, left_nodes, bottom_nodes, iface_nodes, nx, ny


def write_elset(name: str, ids: list[int]) -> list[str]:
    lines = [f"*ELSET,ELSET={name}"]
    row = []
    for k, eid in enumerate(ids, 1):
        row.append(str(eid))
        if k % 10 == 0:
            lines.append(", ".join(row) + ",")
            row = []
    if row:
        lines.append(", ".join(row) + ",")
    return lines


def write_nset(name: str, ids: list[int]) -> list[str]:
    lines = [f"*NSET,NSET={name}"]
    row = []
    for k, nid in enumerate(ids, 1):
        row.append(str(nid))
        if k % 10 == 0:
            lines.append(", ".join(row) + ",")
            row = []
    if row:
        lines.append(", ".join(row) + ",")
    return lines


def main():
    nodes, elems, left_nodes, bottom_nodes, iface_nodes, nx, ny = build_mesh()
    elem_ids = [e[0] for e in elems]
    ne = len(elems)

    lines = [
        "*Heading",
        " Minimal FEM column for InterfaceBond / Issue003 (auto-generated)",
        "*NODE",
    ]
    for nid, x, y, z in nodes:
        lines.append(f"{nid}, {x}, {y}, {z}")

    lines.append("******* E L E M E N T S *************")

    lid = ne + 1
    left_lines = []
    lines.append("*ELEMENT, type=T3D2, ELSET=Line_left")
    for j in range(len(left_nodes) - 1):
        lines.append(f"{lid}, {left_nodes[j]}, {left_nodes[j + 1]}")
        left_lines.append(lid)
        lid += 1

    lines.append("*ELEMENT, type=CPS3, ELSET=fem_zone")
    for eid, n1, n2, n3 in elems:
        lines.append(f"{eid}, {n1}, {n2}, {n3}")

    lines.extend(write_elset("Left", left_lines))
    lines.extend(write_elset("fem_zone", elem_ids))
    lines.extend(write_nset("Left", left_nodes))
    lines.extend(write_nset("fem_interface", iface_nodes))

    lines += [
        "*Material=fem_zone",
        "1,2300,2e9,0.3,200e9,200e9,30,-7,1e-12,1e-12,1e-12,0,0,0,-14,1.0,0.2,1.0,0,-19,3.0,3.0,3.0,0,0,0,-26,800,5e-6,1000,-30,3,3,3,0,0,0,-37,0.6e-6,-39,-40,-41,-42,-43,-44,",
        "0,20e6,30,10e6,1e15,200e9,200e9,2,10,-9,1e-4,0.1e-4,5e-4,-13,1000,-15,20000,0.001,-18,20000,10,-21,1000,0.001,-24,30,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,",
        "*FixBoundary=Left",
        "1,0,-1,-2,-3,-4,-5,",
        "*FixBoundary=Left",
        "2,0,-1,-2,-3,-4,-5,",
        "*InterfaceBond",
        "1e8, 4e7, 1e5, 1e5, 0.5, 0.02",
        "*UpdateMonitorDataFrequency",
        "100",
        "*CalulationType",
        "1",
        "*NumTHMpStep",
        "0,0,1",
        "*SmallMove",
        "0",
        "*StrengthReductionMethod",
        "1,0",
        "*CentrifugalLoadingMethod",
        "1,0",
        "*IFlagTest0UCS1UT",
        "0,-0.025,0,0.025,0.05",
        "*IFlagTestBD",
        "0,0,0,0.025,-1",
        "*UpdateBasicTestMointorFrequency",
        "100",
        "*OutRestoreFileFrequency",
        "100000000",
        "*OutResultFileFrequency",
        "1000",
        "*OutApertFileFrequency",
        "100000000",
        "*OutContinuumStresFileFrequency",
        "100000000",
        "*UpdateConsoleResultFrequency",
        "100",
        "*setAccuracy",
        "1e-6",
        "*Begin",
        "*solve",
        "*End",
    ]

    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Wrote {OUT}")
    print(f"  nodes={len(nodes)}  tri={len(elems)}  lines={len(left_lines)}")


if __name__ == "__main__":
    main()
