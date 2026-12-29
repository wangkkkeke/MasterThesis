# Rebuild the specimen mesh around the formal DEM lattice.
# Cutter nodes, cutter motion, DEM kn/kt/sig_t and TimeStepSize stay as in the formal file.
# The inner FEM faces sit GAP outside the actual sphere surfaces.
# *step 1 is only the face-bond census.
from __future__ import annotations

from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
FORMAL = ROOT / "disc_cutter_roll_dem_formal_s5k_st158.inp"
DST = ROOT / "disc_cutter_roll_sym_iface2_st158.inp"

R = 0.0028
GAP = 1.0e-4  # 0.10 mm, inside the 0.25-0.30 mm capture, not on the upper edge
# Two lattice layers below the previous core, and two columns beyond each side.
Y_CORE = 0.0162
Z_CORE = 0.0280
X0, X1 = 0.0, 0.24
Y0, Y1 = 0.0, 0.075
Z0, Z1 = -0.055, 0.055
RHO = 2300.0

ROCK_MAT = [
    "11,2300,8e+09,0.25,4e+10,4e+10,30,-7,1e-12,1e-12,1e-12,0,0,0,-14,1.0,0.2,1.0,0,-19,3.0,3.0,3.0,0,0,0,-26,800,5e-6,1000,-30,3,3,3,0,0,0,-37,0.6e-6,-39,-40,-41,-42,-43,-44,",
    "-10,200e6,30,100e6,1e15,200e9,200e9,2,10,-9,1e-4,0.1e-4,5e-4,-13,1000,-15,20000,0.001,-18,20000,10,-21,1000,0.001,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,",
    "13,5.3333333e+09,3.2e+09,5000000,32,5,1000000,0.00125,0.005,0.99,-10,-11,-12,-13,-14,-15,-16,-17,-18,-19,-20,-21,-22,-23,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,",
]
# Space diagonal 0-6. Equal positive volumes on a cube, matching faces on a structured grid.
TETS = (
    (0, 1, 2, 6),
    (0, 2, 3, 6),
    (0, 4, 5, 6),
    (0, 5, 1, 6),
    (0, 3, 7, 6),
    (0, 7, 4, 6),
)


def load_particles(path: Path):
    rows = []
    mat = None
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith("3,2300,1.0,-3,"):
            mat = line
        if line.endswith(",-9,") and line[:1].isdigit() and line.count(",") == 10:
            p = line.split(",")
            rows.append([float(p[0]), float(p[1]), float(p[2]), float(p[3]), int(p[8])])
    if mat is None or not rows:
        raise SystemExit("formal particles or material line missing")
    return np.array(rows, float), mat


def block(a: float, b: float, target: float) -> np.ndarray:
    n = max(1, int(round((b - a) / target)))
    return np.linspace(a, b, n + 1)


def build_axes(y_if: float, z_if: float):
    # Full specimen length. No end caps: the cutter was hitting those first.
    x = block(X0, X1, 0.0056)
    y = np.concatenate([block(Y0, y_if, 0.0056), block(y_if, Y1, 0.0056)[1:]])
    z = np.concatenate([
        block(Z0, -z_if, 0.0056),
        block(-z_if, z_if, 0.0056)[1:],
        block(z_if, Z1, 0.0056)[1:],
    ])
    for arr, name in ((x, "x"), (y, "y"), (z, "z")):
        if np.any(np.diff(arr) <= 1e-12):
            raise SystemExit(f"axis {name} is not strictly increasing")
    return x, y, z


def hex_kind(ya, yb, za, zb, y_if, z_if) -> str:
    in_y = ya >= y_if - 1e-12 and yb <= Y1 + 1e-12
    in_z = za >= -z_if - 1e-12 and zb <= z_if + 1e-12
    if in_y and in_z:
        return "void"
    faces_void = False
    if abs(yb - y_if) < 1e-9 and ya < y_if and in_z:
        faces_void = True
    if abs(zb + z_if) < 1e-9 and in_y:
        faces_void = True
    if abs(za - z_if) < 1e-9 and in_y:
        faces_void = True
    return "iface" if faces_void else "outer"


def tet_volume(pts: np.ndarray) -> float:
    a, b, c, d = pts
    return float(np.dot(np.cross(b - a, c - a), d - a) / 6.0)


def write_ids(fh, name: str, ids: list[int], kind: str) -> None:
    fh.write(f"*{kind},{kind}={name}\n")
    for i in range(0, len(ids), 10):
        fh.write("".join(f"{v}, " for v in ids[i:i + 10]) + "\n")


def copy_block(lines: list[str], start: str) -> list[str]:
    out = []
    on = False
    for line in lines:
        if line.startswith(start):
            on = True
        elif on and line.startswith("*"):
            break
        if on:
            out.append(line)
    if not out:
        raise SystemExit(f"missing block {start}")
    return out


def main() -> None:
    raw, mat = load_particles(FORMAL)
    keep = (
        (raw[:, 1] >= Y_CORE - 1e-12)
        & (raw[:, 1] <= Y1 + 1e-12)
        & (np.abs(raw[:, 2]) <= Z_CORE + 1e-12)
        & (raw[:, 0] >= X0 - 1e-12)
        & (raw[:, 0] <= X1 + 1e-12)
    )
    pts = raw[keep]
    key = np.round(pts[:, :3], 8)
    if len(np.unique(key, axis=0)) != len(pts):
        raise SystemExit("duplicate particle centers")
    ys = np.unique(np.round(pts[:, 1], 8))
    zs = np.unique(np.round(pts[:, 2], 8))
    xs = np.unique(np.round(pts[:, 0], 8))
    expect = len(xs) * len(ys) * len(zs)
    if len(pts) != expect:
        raise SystemExit(f"lattice incomplete: {len(pts)} vs {expect}")
    if np.any(np.abs(pts[:, 3] - R) > 1e-12):
        raise SystemExit("radius is not the formal 2.8 mm")
    surf_y = float(pts[:, 1].min() - R)
    surf_z = float(np.abs(pts[:, 2]).max() + R)
    surf_x0 = float(pts[:, 0].min() - R)
    surf_x1 = float(pts[:, 0].max() + R)
    y_if = surf_y - GAP
    z_if = surf_z + GAP
    if not (Y0 < y_if < Y1 and Z0 < -z_if < z_if < Z1):
        raise SystemExit("interface plane falls outside the specimen")
    if abs(float(ys.min()) - Y_CORE) > 1e-6 or abs(float(np.abs(zs).max()) - Z_CORE) > 1e-6:
        raise SystemExit(f"lattice clip is not the requested core: y {ys.min()} z {np.abs(zs).max()}")

    gaps = np.column_stack([
        (pts[:, 1] - R) - y_if,
        z_if - (np.abs(pts[:, 2]) + R),
    ])
    gmin = gaps.min(axis=1)
    if gmin.min() < GAP - 1e-9:
        raise SystemExit(f"sphere crosses an FEM plane, min gap {gmin.min()}")
    iface = gmin <= GAP + 1e-9
    interior = ~iface
    if interior.any() and gmin[interior].min() <= 3.0e-4:
        raise SystemExit("an interior particle sits inside the capture distance")

    x, y, z = build_axes(y_if, z_if)
    nx, ny, nz = len(x) - 1, len(y) - 1, len(z) - 1

    def nid(i: int, j: int, k: int) -> int:
        return i + len(x) * (j + len(y) * k)

    hexes = []
    for i in range(nx):
        for j in range(ny):
            for k in range(nz):
                kind = hex_kind(y[j], y[j + 1], z[k], z[k + 1], y_if, z_if)
                if kind == "void":
                    continue
                nodes = (
                    nid(i, j, k), nid(i + 1, j, k), nid(i + 1, j + 1, k), nid(i, j + 1, k),
                    nid(i, j, k + 1), nid(i + 1, j, k + 1), nid(i + 1, j + 1, k + 1), nid(i, j + 1, k + 1),
                )
                hexes.append((kind, nodes))

    used = sorted({n for _, nodes in hexes for n in nodes})
    remap = {old: i for i, old in enumerate(used)}
    coords = np.zeros((len(used), 3))
    for old, new in remap.items():
        i = old % len(x)
        jk = old // len(x)
        j = jk % len(y)
        k = jk // len(y)
        coords[new] = (x[i], y[j], z[k])

    tets = []  # (kind, 4 remapped ids)
    vol = {"iface": 0.0, "outer": 0.0}
    vmin = 1e99
    for kind, nodes in hexes:
        local = [remap[n] for n in nodes]
        for tet in TETS:
            conn = tuple(local[a] for a in tet)
            v = tet_volume(coords[list(conn)])
            if v <= 1e-16:
                raise SystemExit(f"non-positive tet volume {v}")
            vmin = min(vmin, v)
            vol[kind] += v
            tets.append((kind, conn))

    faces: dict[tuple[int, int, int], int] = {}
    for _, conn in tets:
        for a, b, c in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)):
            keyf = tuple(sorted((conn[a], conn[b], conn[c])))
            faces[keyf] = faces.get(keyf, 0) + 1
    if any(c not in (1, 2) for c in faces.values()):
        raise SystemExit("tet faces are not conforming")

    specimen = (X1 - X0) * (Y1 - Y0) * (Z1 - Z0)
    void = (X1 - X0) * (Y1 - y_if) * (2.0 * z_if)
    fem_vol = vol["iface"] + vol["outer"]
    if abs(fem_vol - (specimen - void)) > 1e-8:
        raise SystemExit(f"volume mismatch fem {fem_vol} specimen-void {specimen - void}")
    on_box = (
        (np.abs(coords[:, 0] - X0) < 1e-12)
        | (np.abs(coords[:, 0] - X1) < 1e-12)
        | (np.abs(coords[:, 1] - Y0) < 1e-12)
        | (np.abs(coords[:, 1] - Y1) < 1e-12)
        | (np.abs(coords[:, 2] - Z0) < 1e-12)
        | (np.abs(coords[:, 2] - Z1) < 1e-12)
    )
    if not np.any((np.abs(coords[:, 0] - X0) < 1e-12) & (np.abs(coords[:, 1] - Y0) < 1e-12)):
        raise SystemExit("outer corner missing")
    dem_vol = len(pts) * (4.0 / 3.0 * np.pi * R ** 3)
    bottom = [i for i, p in enumerate(coords) if abs(p[1] - Y0) < 1e-12]

    lines = FORMAL.read_text(encoding="utf-8").splitlines()
    cutter_nodes = set()
    on = False
    for line in lines:
        if line.startswith("*NSET,NSET=cutter"):
            on = True
            continue
        if on and line.startswith("*"):
            break
        if on:
            cutter_nodes.update(int(p) for p in line.replace(",", " ").split())
    node_lines = {}
    on = False
    for line in lines:
        if line.startswith("*NODE"):
            on = True
            continue
        if on and line.startswith("*"):
            break
        if on and line[:1].isdigit():
            node_lines[int(line.split(",", 1)[0])] = line
    missing_nodes = cutter_nodes - set(node_lines)
    if missing_nodes:
        raise SystemExit(f"cutter nset nodes missing from *NODE: {len(missing_nodes)}")
    elem_block = copy_block(lines, "*ELEMENT, type=C3D4, ELSET=Volume2")
    elem_nodes = set()
    n_cutter_elem = 0
    max_eid = 0
    for line in elem_block[1:]:
        if not line[:1].isdigit():
            continue
        parts = [int(p) for p in line.split(",") if p.strip()]
        max_eid = max(max_eid, parts[0])
        elem_nodes.update(parts[1:5])
        n_cutter_elem += 1
    if not elem_nodes <= cutter_nodes:
        raise SystemExit("cutter element references a node outside the cutter nset")
    elset = copy_block(lines, "*ELSET,ELSET=cutter")
    nset = copy_block(lines, "*NSET,NSET=cutter")
    tail = []
    on = False
    for line in lines:
        if line.startswith("*GravitAcc"):
            on = True
        if on:
            tail.append(line)
    replaced = []
    for line in tail:
        if line.startswith("*step "):
            replaced.append("*step 1")
        else:
            replaced.append(line)
    if "*step 1" not in replaced:
        raise SystemExit("step card not found")
    if not any(s.startswith("4,-13.888889,-0.04136895172,0.28699442388,0,3,-1,3,") for s in replaced):
        raise SystemExit("cutter motion card changed")
    if not any("4e-07" in s and s.startswith("0,1e5,") for s in replaced):
        raise SystemExit("TimeStepSize card changed")

    rock0 = max(node_lines) + 1
    eid = max_eid + 1
    iface_ids, outer_ids = [], []
    with DST.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write("// iface2 census. core extended down two layers and out two columns. no end caps. step 1.\n")
        fh.write("*NODE\n")
        for nid_c in sorted(cutter_nodes):
            fh.write(node_lines[nid_c] + "\n")
        for i, p in enumerate(coords):
            fh.write(f"{rock0 + i}, {p[0]:.12g}, {p[1]:.12g}, {p[2]:.12g}\n")
        fh.write("\n".join(elem_block) + "\n")
        fh.write("*ELEMENT, type=C3D4, ELSET=fem_iface\n")
        for kind, conn in tets:
            if kind != "iface":
                continue
            fh.write(f"{eid}, {rock0 + conn[0]}, {rock0 + conn[1]}, {rock0 + conn[2]}, {rock0 + conn[3]}\n")
            iface_ids.append(eid)
            eid += 1
        fh.write("*ELEMENT, type=C3D4, ELSET=fem_outer\n")
        for kind, conn in tets:
            if kind != "outer":
                continue
            fh.write(f"{eid}, {rock0 + conn[0]}, {rock0 + conn[1]}, {rock0 + conn[2]}, {rock0 + conn[3]}\n")
            outer_ids.append(eid)
            eid += 1
        fh.write("\n".join(elset) + "\n")
        write_ids(fh, "fem_iface", iface_ids, "ELSET")
        write_ids(fh, "fem_outer", outer_ids, "ELSET")
        fh.write("\n".join(nset) + "\n")
        write_ids(fh, "rock_bottom", [rock0 + i for i in bottom], "NSET")
        fh.write("*Material=cutter\n")
        fh.write("11,7800,2e+09,0.3,1.5e+09,1.5e+09,0,-7,1e-12,1e-12,1e-12,0,0,0,-14,1.0,0.2,1.0,0,-19,3.0,3.0,3.0,0,0,0,-26,800,5e-6,1000,-30,3,3,3,0,0,0,-37,0.6e-6,-39,-40,-41,-42,-43,-44,\n")
        fh.write("-10,200e6,30,100e6,1e15,200e9,200e9,2,10,-9,1e-4,0.1e-4,5e-4,-13,1000,-15,20000,0.001,-18,20000,10,-21,1000,0.001,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,\n")
        fh.write("1,1.6666667e+09,7.6923077e+08,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,\n")
        for name in ("fem_iface", "fem_outer"):
            fh.write(f"*Material={name}\n")
            fh.write("\n".join(ROCK_MAT) + "\n")
        parts = mat.split(",")
        parts[2] = "2.0"
        fh.write("*MaterialParticle\n")
        fh.write(",".join(parts) + "\n")
        fh.write("*ParticleElement\n")
        for p, flag in zip(pts, raw[keep, 4]):
            if flag != 0:
                raise SystemExit("kept particle is not free")
            fh.write(f"{p[0]:.10f},{p[1]:.10f},{p[2]:.10f},{R:.4f},0,0,0,0,0,-9,\n")
        fh.write("\n".join(replaced) + "\n")

    fixed_bottom = int((raw[:, 8] == 1).sum()) if raw.shape[1] > 8 else -1
    print(f"particles formal {len(raw)} kept {len(pts)} grid {len(xs)}x{len(ys)}x{len(zs)}")
    print(f"unique y {ys.tolist()}")
    print(f"unique z {zs.tolist()}")
    print(f"sphere surface y {surf_y:.6f} |z| {surf_z:.6f} x {surf_x0:.6f} {surf_x1:.6f}")
    n_bottom = int(np.sum(np.abs(pts[:, 1] - pts[:, 1].min()) < 1e-9))
    n_side = int(np.sum(np.abs(np.abs(pts[:, 2]) - np.abs(pts[:, 2]).max()) < 1e-9))
    print(f"planes y {y_if:.6f} |z| {z_if:.6f} no end caps gap {GAP}")
    print(f"plane contacts bottom {n_bottom} side {n_side} expected face bonds if two triangles {2 * (n_bottom + n_side)}")
    print(f"gap mm min {gmin.min()*1e3:.4f} iface {int(iface.sum())} interior {int(interior.sum())} interior-min {gmin[interior].min()*1e3:.3f}")
    print(f"nodes rock {len(coords)} on specimen boundary {int(on_box.sum())} bottom {len(bottom)}")
    print(f"hex {len(hexes)} tets {len(tets)} iface {len(iface_ids)} outer {len(outer_ids)} vmin {vmin:.3e}")
    print(f"vol specimen {specimen:.6e} void {void:.6e} fem {fem_vol:.6e} iface {vol['iface']:.6e} outer {vol['outer']:.6e}")
    print(f"mass fem {fem_vol*RHO:.4f} kg dem-spheres {dem_vol*RHO:.4f} kg shared 0")
    print(f"cutter nodes {len(cutter_nodes)} cutter tets {n_cutter_elem} formal fixed particles {fixed_bottom}")
    print(f"wrote {DST.name}")


if __name__ == "__main__":
    main()
