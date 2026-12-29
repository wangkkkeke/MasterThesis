# 从刀圈网格 VTK 和颗粒 VTK 记录包络、最小间隙，并合并监测力。
from __future__ import annotations

import csv
import math
import struct
import time
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
STEMS = [
    "disc_cutter_roll_dem_both_30000",
    "disc_cutter_roll_dem_trans_30000",
    "disc_cutter_roll_dem_rot_30000",
]
KEEP = {1, 10000, 20000, 23000, 23200, 24000, 25600, 30000}
R = 0.0028
CELL = 0.008
POLL_S = 8


def read_points_bin(path: Path):
    data = path.read_bytes()
    i = data.find(b"POINTS ")
    if i < 0:
        raise RuntimeError(f"no POINTS in {path.name}")
    nl = data.find(b"\n", i)
    n = int(data[i:nl].split()[1])
    raw = data[nl + 1:nl + 1 + n * 12]
    pts = [struct.unpack_from(">fff", raw, k * 12) for k in range(n)]
    return pts


def read_particles(path: Path):
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = next(k for k, line in enumerate(lines) if line.startswith("POINTS"))
    n = int(lines[i].split()[1])
    return [tuple(map(float, line.split()[:3])) for line in lines[i + 1:i + 1 + n]]


def bbox(pts):
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    zs = [p[2] for p in pts]
    return min(xs), max(xs), min(ys), max(ys), min(zs), max(zs)


def min_gap(cutter, particles):
    y_cut = max(p[1] for p in particles) + R + 0.03
    cutter = [c for c in cutter if c[1] <= y_cut]
    grid = defaultdict(list)
    for j, p in enumerate(particles):
        grid[(int(p[0] / CELL), int(p[1] / CELL), int(p[2] / CELL))].append(j)
    best = 1e9
    info = None
    for c in cutter:
        ix, iy, iz = int(c[0] / CELL), int(c[1] / CELL), int(c[2] / CELL)
        for a in range(ix - 2, ix + 3):
            for b in range(iy - 2, iy + 3):
                for d in range(iz - 2, iz + 3):
                    for j in grid.get((a, b, d), ()):
                        q = particles[j]
                        gap = math.dist(c, q) - R
                        if gap < best:
                            best = gap
                            info = (c, q, j)
    return best, info


def monitor_forces(path: Path):
    forces = {}
    if not path.exists():
        return forces
    with path.open(encoding="utf-8", errors="ignore") as fh:
        rows = csv.reader(fh)
        next(rows, None)
        for row in rows:
            if not row or not row[0].strip():
                continue
            step = int(float(row[0]))
            forces[step] = (float(row[15]), float(row[16]), float(row[3]), float(row[4]), float(row[5]))
    return forces


def stable(path: Path) -> bool:
    if not path.exists() or path.stat().st_size < 1000:
        return False
    size = path.stat().st_size
    time.sleep(0.4)
    return path.exists() and path.stat().st_size == size


def write_row(csv_path: Path, row):
    new = not csv_path.exists()
    with csv_path.open("a", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        if new:
            w.writerow([
                "step", "cutter_xmin", "cutter_xmax", "cutter_ymin", "cutter_ymax",
                "cutter_zmin", "cutter_zmax", "tip_x", "tip_y", "tip_z",
                "rock_xmin", "rock_xmax", "rock_ymin", "rock_ymax", "rock_zmin", "rock_zmax",
                "aabb_overlap", "min_gap_m", "near_cutter_x", "near_cutter_y", "near_cutter_z",
                "near_particle_id", "near_particle_x", "near_particle_y", "near_particle_z",
                "contact_x", "contact_y", "contact_z", "normal_x", "normal_y", "normal_z",
                "Fx", "Fy",
            ])
        w.writerow(row)


def cleanup(out: Path, stem: str, step: int, keep: bool):
    if keep:
        return
    for name in (
        f"{stem}-M-{step}.vtk",
        f"{stem}-dem-particles-{step}.vtk",
        f"{stem}-dem-bonds-{step}.vtk",
        f"{stem}-stress-{step}.vtk",
        f"{stem}-fragment-{step}.vtk",
        f"{stem}-fragment-{step}.csv",
        f"{stem}-principal-stress-direction-{step}.vtk",
    ):
        path = out / name
        if path.exists():
            path.unlink()


def process_stem(stem: str, done: set):
    out = ROOT / f"out-{stem}"
    if not out.exists():
        return
    csv_path = out / "cutter_contact.csv"
    forces = monitor_forces(out / "zMonitor-Node-cutter.csv")
    meshes = sorted(out.glob(f"{stem}-M-*.vtk"), key=lambda p: int(p.stem.rsplit("-", 1)[-1]))
    for mesh in meshes:
        step = int(mesh.stem.rsplit("-", 1)[-1])
        if step in done:
            continue
        part = out / f"{stem}-dem-particles-{step}.vtk"
        if not part.exists() or not stable(mesh) or not stable(part):
            continue
        cutter = read_points_bin(mesh)
        particles = read_particles(part)
        cx0, cx1, cy0, cy1, cz0, cz1 = bbox(cutter)
        tip = min(cutter, key=lambda p: p[1])
        px = [p[0] for p in particles]
        py = [p[1] for p in particles]
        pz = [p[2] for p in particles]
        rx0, rx1 = min(px) - R, max(px) + R
        ry0, ry1 = min(py) - R, max(py) + R
        rz0, rz1 = min(pz) - R, max(pz) + R
        overlap = not (cx1 < rx0 or rx1 < cx0 or cy1 < ry0 or ry1 < cy0 or cz1 < rz0 or rz1 < cz0)
        gap, info = min_gap(cutter, particles)
        c, q, j = info
        dist = math.dist(c, q)
        if dist > 0:
            nx, ny, nz = (c[0] - q[0]) / dist, (c[1] - q[1]) / dist, (c[2] - q[2]) / dist
        else:
            nx, ny, nz = 0.0, 1.0, 0.0
        contact = (q[0] + nx * R, q[1] + ny * R, q[2] + nz * R)
        fx, fy = "", ""
        if step in forces:
            fx, fy = f"{forces[step][0]:.6e}", f"{forces[step][1]:.6e}"
        write_row(csv_path, [
            step, f"{cx0:.6e}", f"{cx1:.6e}", f"{cy0:.6e}", f"{cy1:.6e}", f"{cz0:.6e}", f"{cz1:.6e}",
            f"{tip[0]:.6e}", f"{tip[1]:.6e}", f"{tip[2]:.6e}",
            f"{rx0:.6e}", f"{rx1:.6e}", f"{ry0:.6e}", f"{ry1:.6e}", f"{rz0:.6e}", f"{rz1:.6e}",
            int(overlap), f"{gap:.6e}",
            f"{c[0]:.6e}", f"{c[1]:.6e}", f"{c[2]:.6e}", j,
            f"{q[0]:.6e}", f"{q[1]:.6e}", f"{q[2]:.6e}",
            f"{contact[0]:.6e}", f"{contact[1]:.6e}", f"{contact[2]:.6e}",
            f"{nx:.6e}", f"{ny:.6e}", f"{nz:.6e}", fx, fy,
        ])
        keep = step in KEEP or gap <= 0
        cleanup(out, stem, step, keep)
        done.add(step)
        print(f"{stem} step {step} gap {gap:.4e} overlap {int(overlap)} Fx {fx} Fy {fy}", flush=True)


def main():
    done = {stem: set() for stem in STEMS}
    print("watch contact diagnostics", flush=True)
    while True:
        for stem in STEMS:
            try:
                process_stem(stem, done[stem])
            except Exception as exc:
                print(f"{stem} error {exc}", flush=True)
        time.sleep(POLL_S)


if __name__ == "__main__":
    main()
