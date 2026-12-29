# -*- coding: utf-8 -*-
"""AL1 physical preview from existing VTK. No solver. No Bond overlay."""
from __future__ import annotations

import math
import re
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle

ROOT = Path(__file__).resolve().parents[1]
CASE = ROOT / "Result" / "BR2_Projection_PhaseAL_AL1"
VTK = CASE / "vtk"
OUT = CASE / "vis_preview"
RD = 0.05
BAND = 0.0125
R_SP = 0.0025
PLATE_H = 0.010
PLATE_W = 0.05


def parse_points_radius(path: Path):
    text = path.read_text(encoding="utf-8", errors="replace").splitlines()
    n = None
    pts = []
    i = 0
    while i < len(text):
        m = re.match(r"POINTS\s+(\d+)", text[i])
        if m:
            n = int(m.group(1))
            i += 1
            while len(pts) < n * 3 and i < len(text):
                if text[i].startswith("CELLS") or text[i].startswith("CELL"):
                    break
                for tok in text[i].split():
                    pts.append(float(tok))
                i += 1
            break
        i += 1
    xyz = [(pts[k], pts[k + 1], pts[k + 2]) for k in range(0, 3 * n, 3)]
    rad = []
    for j, line in enumerate(text):
        if line.startswith("SCALARS radius"):
            k = j + 2
            while len(rad) < n and k < len(text):
                rad.extend(float(x) for x in text[k].split())
                k += 1
            break
    if len(rad) < n:
        rad = [R_SP] * n
    return xyz, rad[:n]


def parse_crack_lines(path: Path):
    if not path.exists():
        return []
    text = path.read_text(encoding="utf-8", errors="replace").splitlines()
    pts = []
    n = 0
    i = 0
    while i < len(text):
        m = re.match(r"POINTS\s+(\d+)", text[i])
        if m:
            n = int(m.group(1))
            i += 1
            while len(pts) < n * 3 and i < len(text):
                if text[i].startswith("LINES") or text[i].startswith("CELLS"):
                    break
                pts.extend(float(x) for x in text[i].split())
                i += 1
            break
        i += 1
    xyz = [(pts[k], pts[k + 1]) for k in range(0, 3 * n, 3)]
    segs = []
    for line in text:
        if line.startswith("2 "):
            a = line.split()
            if len(a) >= 3:
                i0, i1 = int(a[1]), int(a[2])
                segs.append((xyz[i0], xyz[i1]))
    return segs


def hop_of(x0: float) -> int:
    ax = abs(x0)
    if ax > 0.010:
        return 0
    if ax > 0.005:
        return 1
    return 2


def draw(step: int, title: str, png: Path):
    xyz, rad = parse_points_radius(VTK / f"Particle_step_{step:06d}.vtk")
    segs = parse_crack_lines(VTK / f"Crack_step_{step:06d}.vtk")
    fig, ax = plt.subplots(figsize=(7.2, 7.8), dpi=140)
    ax.set_aspect("equal")
    ax.set_xlim(-0.072, 0.072)
    ax.set_ylim(-0.072, 0.072)
    ax.set_xlabel("x (m)")
    ax.set_ylabel("y (m)")
    ax.set_title(title)

    disk = plt.Circle((0.0, 0.0), RD, facecolor="#e6d3b0", edgecolor="#6b5a3e", lw=1.0, zorder=1)
    ax.add_patch(disk)
    strip = Rectangle((-BAND, -RD), 2 * BAND, 2 * RD, facecolor="white", edgecolor="none", zorder=2)
    ax.add_patch(strip)
    # clip strip to disk by covering corners is hard; draw DEM hole as white band then redraw disk edge
    theta0 = math.degrees(math.asin(min(1.0, BAND / RD)))
    # left/right FEM already tan disk; white band over center
    ax.add_patch(
        Rectangle((-BAND, -math.sqrt(max(RD * RD - BAND * BAND, 0))), 2 * BAND,
                  2 * math.sqrt(max(RD * RD - BAND * BAND, 0)),
                  facecolor="white", edgecolor="#aaaaaa", lw=0.4, zorder=3)
    )
    ax.add_patch(plt.Circle((0.0, 0.0), RD, fill=False, edgecolor="#6b5a3e", lw=1.2, zorder=8))

    y_top = RD
    y_bot = -RD
    ax.add_patch(Rectangle((-PLATE_W, y_top), 2 * PLATE_W, PLATE_H,
                           facecolor="#888888", edgecolor="#333333", lw=0.8, zorder=9))
    ax.add_patch(Rectangle((-PLATE_W, y_bot - PLATE_H), 2 * PLATE_W, PLATE_H,
                           facecolor="#888888", edgecolor="#333333", lw=0.8, zorder=9))
    ax.text(0.0, y_top + 0.5 * PLATE_H, "top plate", ha="center", va="center", fontsize=8, color="white", zorder=10)
    ax.text(0.0, y_bot - 0.5 * PLATE_H, "bot plate", ha="center", va="center", fontsize=8, color="white", zorder=10)

    colors = {0: "#d97706", 1: "#2563eb", 2: "#16a34a"}
    labels = {0: "hop0 ATTACH", 1: "hop1", 2: "hop2/center"}
    seen = set()
    for (x, y, _z), r in zip(xyz, rad):
        h = hop_of(x)
        ax.add_patch(Circle((x, y), r, facecolor=colors[h], edgecolor="#111111",
                            lw=0.35, alpha=0.92, zorder=5))
        seen.add(h)
    for h in sorted(seen):
        ax.plot([], [], "o", color=colors[h], label=labels[h], markersize=8)

    for (a, b) in segs:
        ax.plot([a[0], b[0]], [a[1], b[1]], color="#dc2626", lw=2.4, zorder=7, solid_capstyle="round")
    if segs:
        ax.plot([], [], color="#dc2626", lw=2.4, label="crack (broken bond)")

    ax.plot([-0.01], [-0.0425], marker="x", color="#7f1d1d", markersize=10, zorder=8,
            linestyle="None", label="first_break r/Rd=0.873")
    ax.legend(loc="upper right", fontsize=8, framealpha=0.92)
    ax.grid(False)
    fig.tight_layout()
    png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(png)
    plt.close(fig)
    print("wrote", png)


def write_sphere_vtk(step: int, dest: Path):
    xyz, rad = parse_points_radius(VTK / f"Particle_step_{step:06d}.vtk")
    nlat, nlon = 8, 12
    n = len(xyz)
    pps = (nlat + 1) * nlon
    tps = nlat * nlon * 2
    dest.parent.mkdir(parents=True, exist_ok=True)
    with dest.open("w", encoding="utf-8") as fp:
        fp.write("# vtk DataFile Version 3.0\n")
        fp.write("AL1 spheres (triangulated, no Glyph)\nASCII\nDATASET UNSTRUCTURED_GRID\n")
        fp.write(f"POINTS {n * pps} double\n")
        for (cx, cy, cz), R in zip(xyz, rad):
            for ilat in range(nlat + 1):
                th = math.pi * ilat / nlat
                st, ct = math.sin(th), math.cos(th)
                for ilon in range(nlon):
                    ph = 2.0 * math.pi * ilon / nlon
                    fp.write(f"{cx + R * st * math.cos(ph):.6e} {cy + R * st * math.sin(ph):.6e} {cz + R * ct:.6e}\n")
        fp.write(f"CELLS {n * tps} {n * tps * 4}\n")
        hops = []
        for i, (p, _) in enumerate(zip(xyz, rad)):
            base = i * pps
            hops.extend([hop_of(p[0])] * tps)
            for ilat in range(nlat):
                for ilon in range(nlon):
                    ilon2 = (ilon + 1) % nlon
                    a = base + ilat * nlon + ilon
                    b = base + ilat * nlon + ilon2
                    c = base + (ilat + 1) * nlon + ilon2
                    d = base + (ilat + 1) * nlon + ilon
                    fp.write(f"3 {a} {b} {c}\n")
                    fp.write(f"3 {a} {c} {d}\n")
        fp.write(f"CELL_TYPES {n * tps}\n")
        fp.write("\n".join(["5"] * (n * tps)) + "\n")
        fp.write(f"CELL_DATA {n * tps}\nSCALARS hop int 1\nLOOKUP_TABLE default\n")
        for h in hops:
            fp.write(f"{h}\n")


def write_pvd(name: str, pattern: str, steps: list[int]):
    pvd = OUT / name
    lines = [
        '<?xml version="1.0"?>',
        '<VTKFile type="Collection" version="0.1" byte_order="LittleEndian">',
        "  <Collection>",
    ]
    for s in steps:
        lines.append(f'    <DataSet timestep="{s}" group="" part="0" file="{pattern % s}"/>')
    lines += ["  </Collection>", "</VTKFile>"]
    pvd.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("wrote", pvd)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    draw(0, "AL1 step 0  (spheres, no Bond)", OUT / "al1_step0_spheres.png")
    draw(32018, "AL1 first_break step 32018  (spheres, no Bond)", OUT / "al1_first_break_spheres.png")
    steps = []
    for p in sorted(VTK.glob("Particle_step_*.vtk")):
        steps.append(int(p.stem.split("_")[-1]))
    for s in steps:
        write_sphere_vtk(s, OUT / f"Sphere_step_{s:06d}.vtk")
    write_pvd("Particle.pvd", "Sphere_step_%06d.vtk", steps)
    write_pvd("Mesh.pvd", "../vtk/Mesh_step_%06d.vtk", steps)
    write_pvd("Crack.pvd", "../vtk/Crack_step_%06d.vtk", steps)
    print("steps", steps)
    print("ParaView: open", OUT / "Particle.pvd")


if __name__ == "__main__":
    main()
