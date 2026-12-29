# 水平切削破坏包络。断键颗粒用切削起始坐标，不用破坏后的当前位置。
from __future__ import annotations

import csv
import math
import time
from pathlib import Path

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
OUT = ROOT / "out-disc_cutter_roll_dem_cut_vp0025"
STEM = "disc_cutter_roll_dem_cut_vp0025"
CSV_PATH = OUT / "damage_envelope.csv"
X_TIP0 = 0.055
DT = 4e-7
VX = 3.0
SURFACE_Y = 0.075
KEEP = {1, 16600, 33400, 50000, 66600, 75000, 83400, 100000}
POLL_S = 15


def read_points(path: Path):
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = next(k for k, line in enumerate(lines) if line.startswith("POINTS"))
    n = int(lines[i].split()[1])
    return [tuple(map(float, lines[i + 1 + a].split()[:3])) for a in range(n)]


def read_vel_mass(path: Path):
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = next(k for k, line in enumerate(lines) if line.startswith("POINTS"))
    n = int(lines[i].split()[1])
    j = next(k for k, line in enumerate(lines) if line.startswith("VECTORS velocity"))
    vel = [tuple(map(float, lines[j + 1 + a].split()[:3])) for a in range(n)]
    k = next(k for k, line in enumerate(lines) if line.startswith("SCALARS mass"))
    mass = [float(lines[k + 2 + a]) for a in range(n)]
    return vel, mass


def read_bond_edges(path: Path, particles):
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = next(k for k, line in enumerate(lines) if line.startswith("POINTS"))
    n = int(lines[i].split()[1])
    pts = [tuple(map(float, lines[i + 1 + a].split()[:3])) for a in range(n)]
    j = next(k for k, line in enumerate(lines) if line.startswith("LINES"))
    nb = int(lines[j].split()[1])
    cell = 0.004
    grid = {}
    for pi, p in enumerate(particles):
        key = (int(p[0] / cell), int(p[1] / cell), int(p[2] / cell))
        grid.setdefault(key, []).append(pi)

    def pid(pt):
        ix, iy, iz = int(pt[0] / cell), int(pt[1] / cell), int(pt[2] / cell)
        best = None
        bestd = 1e-6
        for a in range(ix - 1, ix + 2):
            for b in range(iy - 1, iy + 2):
                for c in range(iz - 1, iz + 2):
                    for q in grid.get((a, b, c), ()):
                        d = (particles[q][0] - pt[0]) ** 2 + (particles[q][1] - pt[1]) ** 2 + (particles[q][2] - pt[2]) ** 2
                        if d < bestd:
                            bestd = d
                            best = q
        return best

    # 断裂判据的正确来源：CELL_DATA 里的 broken 标志（求解器保留已断键条目并置 1），
    # 而不是"边从文件中消失"——后者对 MultiFracS 恒为空集。
    k = next((a for a, line in enumerate(lines) if line.startswith("SCALARS broken")), None)
    flags = None
    if k is not None:
        flags = [int(float(v)) for v in lines[k + 2 : k + 2 + nb]]

    edges = set()
    broken = set()
    for idx, line in enumerate(lines[j + 1 : j + 1 + nb]):
        parts = line.split()
        if len(parts) < 3:
            continue
        ia, ib = int(parts[1]), int(parts[2])
        pa, pb = pid(pts[ia]), pid(pts[ib])
        if pa is None or pb is None or pa == pb:
            continue
        e = (pa, pb) if pa < pb else (pb, pa)
        edges.add(e)
        if flags is not None and idx < len(flags) and flags[idx]:
            broken.add(e)
    return edges, nb, broken


def motion(particles, vel, mass):
    m = sum(mass)
    n = len(particles)
    vx = sum(mass[i] * vel[i][0] for i in range(n)) / m
    vy = sum(mass[i] * vel[i][1] for i in range(n)) / m
    vz = sum(mass[i] * vel[i][2] for i in range(n)) / m
    acc = 0.0
    for i in range(n):
        dx, dy, dz = vel[i][0] - vx, vel[i][1] - vy, vel[i][2] - vz
        acc += dx * dx + dy * dy + dz * dz
    cy = sum(mass[i] * particles[i][1] for i in range(n)) / m
    return m, cy, vx, vy, vz, math.sqrt(vx * vx + vy * vy + vz * vz), math.sqrt(acc / n)


def stable(path: Path) -> bool:
    if not path.exists() or path.stat().st_size < 1000:
        return False
    size = path.stat().st_size
    time.sleep(1)
    return path.exists() and path.stat().st_size == size


def cleanup(step: int):
    if step in KEEP:
        return
    for path in OUT.iterdir():
        if path.suffix.lower() not in {".vtk", ".csv"}:
            continue
        if path.name == CSV_PATH.name:
            continue
        stem = path.name[: -len(path.suffix)]
        if stem.rsplit("-", 1)[-1] == str(step):
            path.unlink(missing_ok=True)


def main():
    done = set()
    xyz0 = None
    bonds0 = None
    while True:
        if not OUT.exists():
            time.sleep(POLL_S)
            continue
        bonds = sorted(OUT.glob(f"{STEM}-dem-bonds-*.vtk"))
        for bond_path in bonds:
            step = int(bond_path.stem.rsplit("-", 1)[-1])
            if step in done:
                continue
            part_path = OUT / f"{STEM}-dem-particles-{step}.vtk"
            if not stable(bond_path) or not stable(part_path):
                continue
            particles = read_points(part_path)
            if xyz0 is None:
                if step != 1 and not (OUT / f"{STEM}-dem-particles-1.vtk").exists():
                    continue
                p1 = OUT / f"{STEM}-dem-particles-1.vtk"
                b1 = OUT / f"{STEM}-dem-bonds-1.vtk"
                if step != 1:
                    if not (stable(p1) and stable(b1)):
                        continue
                xyz0 = read_points(p1 if step != 1 else part_path)
                bonds0, _, _ = read_bond_edges(b1 if step != 1 else bond_path, xyz0 if step != 1 else particles)
            edges, nb, broken_now = read_bond_edges(bond_path, particles)
            # 断键 = broken 标志 ∪ （相对初始拓扑消失的边，兼容旧版写出方式）
            broken = broken_now | (bonds0 - edges)
            damaged = {i for e in broken for i in e}
            x_tip = X_TIP0 + step * DT * VX
            if damaged:
                xs = [xyz0[i][0] for i in damaged]
                ys = [xyz0[i][1] for i in damaged]
                zs = [xyz0[i][2] for i in damaged]
                xi = [x - x_tip for x in xs]
                dy = SURFACE_Y - min(ys)
                dz = max(abs(z) for z in zs)
                xi_min, xi_max = min(xi), max(xi)
                n_front = sum(x < 0.008 for x in xs)
                n_bottom = sum(y < 0.004 for y in ys)
                n_far = sum(abs(x - x_tip) > 0.12 for x in xs)
            else:
                dy = dz = xi_min = xi_max = 0.0
                n_front = n_bottom = n_far = 0
            vel, mass = read_vel_mass(part_path)
            m, cy, vx, vy, vz, vcm, vrel = motion(particles, vel, mass)
            new = not CSV_PATH.exists()
            with CSV_PATH.open("a", newline="", encoding="utf-8") as fh:
                w = csv.writer(fh)
                if new:
                    w.writerow([
                        "step", "x_tip", "n_particles", "mass", "n_bonds", "n_broken_bonds",
                        "N_broken_particles", "dy_max", "dz_max", "xi_min", "xi_max",
                        "y_CM", "Vcm_x", "Vcm_y", "Vcm_z", "Vcm_abs", "Vrel_rms",
                        "n_front_x0", "n_bottom", "n_far",
                    ])
                w.writerow([
                    step, f"{x_tip:.6f}", len(particles), f"{m:.6f}", nb, len(broken),
                    len(damaged), f"{dy:.6e}", f"{dz:.6e}", f"{xi_min:.6e}", f"{xi_max:.6e}",
                    f"{cy:.6f}", f"{vx:.6e}", f"{vy:.6e}", f"{vz:.6e}", f"{vcm:.6e}", f"{vrel:.6e}",
                    n_front, n_bottom, n_far,
                ])
            done.add(step)
            cleanup(step)
            print(f"envelope step {step} broken_particles {len(damaged)} bonds {nb}", flush=True)
        time.sleep(POLL_S)


if __name__ == "__main__":
    main()
