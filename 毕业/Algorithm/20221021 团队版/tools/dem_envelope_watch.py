# 每出现一帧 DEM 粘结/颗粒 VTK，就追加累计破坏包络 CSV。
# 形态帧 50000、75000、100000 保留，其余 VTK 在写入 CSV 后删除。
from __future__ import annotations

import csv
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "out-disc_cutter_roll_dem_100000"
CSV_PATH = OUT / "damage_envelope.csv"
SURFACE_Y = 0.075
KEEP_STEPS = {50000, 75000, 100000}
POLL_S = 10


def read_points(path: Path, label: str):
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    start = None
    count = None
    for i, line in enumerate(lines):
        if line.startswith(label):
            count = int(line.split()[1])
            start = i + 1
            break
    if start is None or count is None:
        raise RuntimeError(f"{path.name} 缺少 {label}")
    pts = []
    for line in lines[start:start + count]:
        x, y, z = line.split()[:3]
        pts.append((float(x), float(y), float(z)))
    return pts


def read_bonds(path: Path):
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    start = None
    count = None
    for i, line in enumerate(lines):
        if line.startswith("LINES"):
            count = int(line.split()[1])
            start = i + 1
            break
    if start is None or count is None:
        raise RuntimeError(f"{path.name} 缺少 LINES")
    pairs = []
    for line in lines[start:start + count]:
        parts = line.split()
        if len(parts) < 3:
            continue
        pairs.append((int(parts[1]), int(parts[2])))
    return pairs


def key_of(p):
    return (round(p[0], 8), round(p[1], 8), round(p[2], 8))


def bond_particle_pairs(bond_path: Path, particle_index: dict):
    endpoints = read_points(bond_path, "POINTS")
    pairs = []
    for ia, ib in read_bonds(bond_path):
        a = particle_index.get(key_of(endpoints[ia]))
        b = particle_index.get(key_of(endpoints[ib]))
        if a is None or b is None or a == b:
            continue
        pairs.append((a, b) if a < b else (b, a))
    return set(pairs)


def write_row(step, n_bonds, broken, damaged, xyz0):
    new_file = not CSV_PATH.exists()
    if not damaged:
        row = [step, n_bonds, len(broken), 0, "", "", "", "", "", "", ""]
    else:
        xs = [xyz0[i][0] for i in damaged]
        ys = [xyz0[i][1] for i in damaged]
        zs = [xyz0[i][2] for i in damaged]
        y_min = min(ys)
        row = [
            step,
            n_bonds,
            len(broken),
            len(damaged),
            f"{min(xs):.6e}",
            f"{max(xs):.6e}",
            f"{y_min:.6e}",
            f"{SURFACE_Y - y_min:.6e}",
            f"{min(zs):.6e}",
            f"{max(zs):.6e}",
            f"{max(abs(z) for z in zs):.6e}",
        ]
    with CSV_PATH.open("a", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        if new_file:
            w.writerow([
                "step", "n_bonds", "n_broken_bonds", "n_damaged_particles",
                "x_min", "x_max", "y_min", "dy_surface", "z_min", "z_max", "z_abs_max",
            ])
        w.writerow(row)


def cleanup(step: int):
    if step in KEEP_STEPS:
        return
    for pattern in (
        f"disc_cutter_roll_dem_100000-dem-bonds-{step}.vtk",
        f"disc_cutter_roll_dem_100000-dem-particles-{step}.vtk",
        f"disc_cutter_roll_dem_100000-fragment-{step}.csv",
    ):
        path = OUT / pattern
        if path.exists():
            path.unlink()


def stable(path: Path) -> bool:
    if not path.exists() or path.stat().st_size < 1000:
        return False
    size = path.stat().st_size
    time.sleep(1)
    return path.exists() and path.stat().st_size == size


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    processed = set()
    xyz0 = None
    index0 = None
    bonds0 = None
    broken = set()
    damaged = set()
    print(f"watch {OUT}", flush=True)
    while True:
        bond_files = sorted(
            OUT.glob("disc_cutter_roll_dem_100000-dem-bonds-*.vtk"),
            key=lambda p: int(p.stem.rsplit("-", 1)[-1]),
        )
        for bond_path in bond_files:
            step = int(bond_path.stem.rsplit("-", 1)[-1])
            if step in processed:
                continue
            part_path = OUT / f"disc_cutter_roll_dem_100000-dem-particles-{step}.vtk"
            if not part_path.exists() or not stable(bond_path) or not stable(part_path):
                continue
            particles = read_points(part_path, "POINTS")
            index = {key_of(p): i for i, p in enumerate(particles)}
            current = bond_particle_pairs(bond_path, index)
            if bonds0 is None:
                xyz0 = particles
                index0 = index
                bonds0 = current
                broken = set()
                damaged = set()
            else:
                broken |= bonds0 - current
                for a, b in broken:
                    damaged.add(a)
                    damaged.add(b)
            write_row(step, len(current), broken, damaged, xyz0 if xyz0 is not None else particles)
            processed.add(step)
            cleanup(step)
            print(
                f"step {step} bonds {len(current)} broken {len(broken)} damaged {len(damaged)}",
                flush=True,
            )
        time.sleep(POLL_S)


if __name__ == "__main__":
    main()
