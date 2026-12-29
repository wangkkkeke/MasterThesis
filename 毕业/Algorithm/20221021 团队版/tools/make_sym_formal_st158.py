# Symbiotic cutter at the frozen formal pose.
# FEM foundation (fem_base + overlap, centroid y < 0.035, x <= 0.24)
# plus the formal explicit lattice above that foundation.
# Particle-FEM face bonds: MaterialParticle v=2.0.
# Cutter shift, kn, sig_t, kt, TimeStepSize and step count come from the formal health inp.
from __future__ import annotations

from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
FORMAL = ROOT / "disc_cutter_roll_dem_formal_s5k_st158.inp"
SYM = ROOT / "disc_cutter_roll_sym.inp"
DST = ROOT / "disc_cutter_roll_sym_formal_s5k_st158.inp"

X_MAX = 0.24
Y_CORE = 0.035
R = 0.0028
# First formal lattice layer whose sphere lies entirely above Y_CORE.
# Centers: 0.005 + i*0.0056. i=6 -> 0.0386, bottom surface 0.0358.
Y_KEEP = 0.0386

ROCK_MAT = [
    "11,2300,8e+09,0.25,4e+10,4e+10,30,-7,1e-12,1e-12,1e-12,0,0,0,-14,1.0,0.2,1.0,0,-19,3.0,3.0,3.0,0,0,0,-26,800,5e-6,1000,-30,3,3,3,0,0,0,-37,0.6e-6,-39,-40,-41,-42,-43,-44,",
    "-10,200e6,30,100e6,1e15,200e9,200e9,2,10,-9,1e-4,0.1e-4,5e-4,-13,1000,-15,20000,0.001,-18,20000,10,-21,1000,0.001,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,",
    "13,5.3333333e+09,3.2e+09,5000000,32,5,1000000,0.00125,0.005,0.99,-10,-11,-12,-13,-14,-15,-16,-17,-18,-19,-20,-21,-22,-23,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,",
]


def load_nodes(path: Path) -> dict[int, np.ndarray]:
    nodes: dict[int, np.ndarray] = {}
    on = False
    with path.open(encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith("*NODE"):
                on = True
                continue
            if on and line.startswith("*"):
                break
            if not on or not line[:1].isdigit():
                continue
            parts = line.split(",")
            nodes[int(parts[0])] = np.array([float(parts[1]), float(parts[2]), float(parts[3])])
    return nodes


def load_rock_elems(path: Path) -> dict[int, tuple[int, int, int, int]]:
    elems: dict[int, tuple[int, int, int, int]] = {}
    on = False
    with path.open(encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith("*ELEMENT, type=C3D4, ELSET=Volume1"):
                on = True
                continue
            if on and line.startswith("*"):
                break
            if not on or not line[:1].isdigit():
                continue
            parts = [p.strip() for p in line.split(",") if p.strip()]
            if len(parts) < 5:
                continue
            elems[int(parts[0])] = tuple(int(p) for p in parts[1:5])  # type: ignore[assignment]
    return elems


def select_foundation(nodes: dict[int, np.ndarray], elems: dict[int, tuple[int, int, int, int]], y_top: float):
    kept = []
    for eid, conn in elems.items():
        pts = np.vstack([nodes[i] for i in conn])
        if float(pts[:, 0].mean()) > X_MAX:
            continue
        if float(pts[:, 1].max()) > y_top:
            continue
        kept.append((eid, conn, pts))
    return kept


def write_elset(fh, name: str, ids: list[int]) -> None:
    fh.write(f"*ELSET,ELSET={name}\n")
    for i in range(0, len(ids), 10):
        fh.write("".join(f"{e}, " for e in ids[i:i + 10]) + "\n")


def main() -> None:
    nodes = load_nodes(SYM)
    rock = load_rock_elems(SYM)
    formal_lines = FORMAL.read_text(encoding="utf-8").splitlines()
    centers = []
    for line in formal_lines:
        if line.endswith(",-9,") and line[:1].isdigit():
            y = float(line.split(",")[1])
            if y + 1e-9 >= Y_KEEP:
                parts = line.split(",")
                centers.append([float(parts[0]), y, float(parts[2])])
    centers_a = np.array(centers)
    print(f"kept particle centers {len(centers_a)}")
    foundation = select_foundation(nodes, rock, Y_KEEP - R)
    print(f"foundation tets {len(foundation)}")
    fem_base, overlap = [], []
    ymax = -1e9
    for eid, conn, pts in foundation:
        yc = float(pts[:, 1].mean())
        ymax = max(ymax, float(pts[:, 1].max()))
        (fem_base if yc < 0.025 else overlap).append((eid, conn))
    print(f"fem_base {len(fem_base)} overlap {len(overlap)} max node y {ymax:.6f}")
    print(f"gap particle-bottom to FEM top {(Y_KEEP - R) - ymax:.6f} m")
    if (Y_KEEP - R) - ymax <= 0:
        raise SystemExit("FEM intersects the kept lattice")

    fem_ids = {eid for eid, _ in fem_base + overlap}
    bottom_ids = set()
    on = False
    for line in formal_lines:
        if line.startswith("*NSET,NSET=rock_bottom"):
            on = True
            continue
        if on and line.startswith("*"):
            break
        if on:
            bottom_ids.update(int(p) for p in line.replace(",", " ").split() if p.lstrip("-").isdigit())
    base_nodes = {n for _, conn in fem_base for n in conn}
    missing_bottom = sorted(bottom_ids - base_nodes)
    print(f"rock_bottom nodes {len(bottom_ids)} missing from fem_base {len(missing_bottom)}")

    out_lines = []
    skipping_rock_elset = False
    in_particles = False
    n_part_in = n_part_out = 0
    wrote_femb = False
    for i, line in enumerate(formal_lines):
        if i == 0:
            out_lines.append(
                "// symbiotic formal pose, 5000-step health. Cutter shift and upper lattice match the pure DEM case. "
                "FEM foundation replaces lattice spheres that would occupy y<0.035. v=2 face bonds. "
                "TimeStepSize unchanged."
            )
            continue
        if skipping_rock_elset:
            if line.startswith("*"):
                skipping_rock_elset = False
            else:
                continue
        if line.startswith("*ELSET,ELSET=rock_dem"):
            write_bucket = []
            # placeholder replaced below by direct writes into out_lines
            skipping_rock_elset = True
            write_elset_lines(out_lines, "fem_base", [e for e, _ in fem_base])
            write_elset_lines(out_lines, "overlap", [e for e, _ in overlap])
            continue
        if line.startswith("*ELEMENT, type=C3D4, ELSET=Volume2") and not wrote_femb:
            out_lines.append("*ELEMENT, type=C3D4, ELSET=fem_base")
            for eid, conn in fem_base:
                out_lines.append(f"{eid}, {conn[0]}, {conn[1]}, {conn[2]}, {conn[3]}")
            out_lines.append("*ELEMENT, type=C3D4, ELSET=overlap")
            for eid, conn in overlap:
                out_lines.append(f"{eid}, {conn[0]}, {conn[1]}, {conn[2]}, {conn[3]}")
            wrote_femb = True
            out_lines.append(line)
            continue
        if line.startswith("*Material=cutter"):
            for name in ("fem_base", "overlap"):
                out_lines.append(f"*Material={name}")
                out_lines.extend(ROCK_MAT)
            out_lines.append(line)
            continue
        if line.startswith("3,2300,1.0,-3,0.0056,3.2e8,"):
            out_lines.append(line.replace("3,2300,1.0,-3,", "3,2300,2.0,-3,", 1))
            continue
        if line.startswith("*ParticleElement"):
            in_particles = True
            out_lines.append(line)
            continue
        if in_particles:
            if line.startswith("*"):
                in_particles = False
                out_lines.append(line)
                continue
            n_part_in += 1
            y = float(line.split(",")[1])
            if y + 1e-9 >= Y_KEEP:
                n_part_out += 1
                out_lines.append(line)
            continue
        out_lines.append(line)

    if "*excavate" in "\n".join(out_lines):
        raise SystemExit("excavate must not be written")
    text = "\n".join(out_lines) + "\n"
    if text.count("3,2300,2.0,-3,0.0056,3.2e8,") != 1 or "3,2300,1.0,-3" in text:
        raise SystemExit("material v token")
    if "1.5811e7" not in text or "4e-07" not in text or "\n11\n" not in text or "*step 5000" not in text:
        raise SystemExit("frozen controls missing")
    DST.write_text(text, encoding="utf-8", newline="\n")
    print(f"particles in {n_part_in} kept {n_part_out}")
    print(f"wrote {DST.name} lines {len(out_lines)} fem ids {len(fem_ids)}")


def write_elset_lines(bucket: list[str], name: str, ids: list[int]) -> None:
    bucket.append(f"*ELSET,ELSET={name}")
    for i in range(0, len(ids), 10):
        bucket.append("".join(f"{e}, " for e in ids[i:i + 10]))


if __name__ == "__main__":
    main()
