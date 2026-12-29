#!/usr/bin/env python3
"""Post-process B6E_E2_R3D Particle VTK: fix Displacement + Detached criterion.
Writes to a NEW directory; does not overwrite source Result/B6E_E2_R3D_sym_roll.
"""
from __future__ import annotations

import math
import os
import re
import shutil
from pathlib import Path

SRC = Path(r"d:\WK\毕业\Algorithm\Prototype\Result\B6E_E2_R3D_sym_roll")
DST = Path(r"d:\WK\毕业\Algorithm\Prototype\Result\B6E_E2_R3D_detachviz")
U_FRAC = 0.5  # |u| >= U_FRAC * R
MOTION_PROXY = 0
MOTION_FREE = 1


def parse_points(lines: list[str]) -> list[tuple[float, float, float]]:
    for i, l in enumerate(lines):
        if l.startswith("POINTS "):
            n = int(l.split()[1])
            out = []
            j = i + 1
            while len(out) < n:
                parts = lines[j].split()
                out.append((float(parts[0]), float(parts[1]), float(parts[2])))
                j += 1
            return out
    raise RuntimeError("POINTS not found")


def parse_scalar(lines: list[str], name: str) -> list[float]:
    key = f"SCALARS {name} "
    for i, l in enumerate(lines):
        if l.startswith(key):
            j = i + 2  # skip LOOKUP_TABLE
            vals: list[float] = []
            # need n from POINTS
            n = None
            for ll in lines:
                if ll.startswith("POINTS "):
                    n = int(ll.split()[1])
                    break
            assert n is not None
            while len(vals) < n:
                vals.extend(float(x) for x in lines[j].split())
                j += 1
            return vals[:n]
    raise RuntimeError(f"SCALARS {name} not found")


def parse_active_bonds(bond_lines: list[str]) -> list[tuple[int, int]]:
    bonds = []
    for i, l in enumerate(bond_lines):
        if l.startswith("CELLS "):
            ncell = int(l.split()[1])
            j = i + 1
            for _ in range(ncell):
                parts = bond_lines[j].split()
                # "2 a b"
                bonds.append((int(parts[1]), int(parts[2])))
                j += 1
            return bonds
    return []


def uf_find(p: list[int], x: int) -> int:
    while p[x] != x:
        p[x] = p[p[x]]
        x = p[x]
    return x


def uf_union(p: list[int], a: int, b: int) -> None:
    ra, rb = uf_find(p, a), uf_find(p, b)
    if ra != rb:
        p[rb] = ra


def rewrite_particle(
    src_part: Path,
    src_bond: Path,
    dst_part: Path,
    x0: list[tuple[float, float, float]],
) -> tuple[int, int]:
    lines = src_part.read_text(encoding="utf-8", errors="ignore").splitlines()
    bond_lines = src_bond.read_text(encoding="utf-8", errors="ignore").splitlines()
    pts = parse_points(lines)
    n = len(pts)
    radius = parse_scalar(lines, "radius")
    mode = [int(v) for v in parse_scalar(lines, "motion_mode")]
    bonds = parse_active_bonds(bond_lines)

    parent = list(range(n))
    for a, b in bonds:
        if 0 <= a < n and 0 <= b < n:
            uf_union(parent, a, b)
    roots = [uf_find(parent, i) for i in range(n)]
    anchored = [0] * n
    for i in range(n):
        if mode[i] == MOTION_PROXY:
            anchored[roots[i]] = 1

    # ClusterID remap
    cmap: dict[int, int] = {}
    next_id = 1
    cid = [0] * n
    for i in range(n):
        r = roots[i]
        if r not in cmap:
            cmap[r] = next_id
            next_id += 1
        cid[i] = cmap[r]

    ux = [pts[i][0] - x0[i][0] for i in range(n)]
    uy = [pts[i][1] - x0[i][1] for i in range(n)]
    uz = [pts[i][2] - x0[i][2] for i in range(n)]
    um = [math.sqrt(ux[i] ** 2 + uy[i] ** 2 + uz[i] ** 2) for i in range(n)]

    is_det = [0] * n
    det = [0] * n
    # BondBrokenCount / nac approx from existing file if present
    try:
        bbc = [int(v) for v in parse_scalar(lines, "BondBrokenCount")]
    except RuntimeError:
        bbc = [0] * n

    # is_detached legacy: FREE with no active bond neighbor
    degree = [0] * n
    for a, b in bonds:
        degree[a] += 1
        degree[b] += 1
    for i in range(n):
        if mode[i] == MOTION_FREE and degree[i] == 0:
            is_det[i] = 1
        if mode[i] == MOTION_FREE and not anchored[roots[i]]:
            uth = U_FRAC * radius[i]
            if um[i] + 1e-18 >= uth:
                det[i] = 1

    # Rebuild file: copy until POINT_DATA scalars we replace at end
    # Easiest: rewrite whole POINT_DATA from scratch keeping geometry
    out: list[str] = []
    out.append("# vtk DataFile Version 3.0")
    out.append("B6-E2-R3D Particle detachviz (Displacement+Detached fixed)")
    out.append("ASCII")
    out.append("DATASET UNSTRUCTURED_GRID")
    out.append(f"POINTS {n} double")
    for p in pts:
        out.append(f"{p[0]:.8e} {p[1]:.8e} {p[2]:.8e}")
    out.append(f"CELLS {n} {n * 2}")
    for i in range(n):
        out.append(f"1 {i}")
    out.append(f"CELL_TYPES {n}")
    for _ in range(n):
        out.append("1")

    out.append(f"POINT_DATA {n}")

    def emit_scalar_f(name: str, vals: list[float]) -> None:
        out.append(f"SCALARS {name} double 1")
        out.append("LOOKUP_TABLE default")
        for v in vals:
            out.append(f"{v:.8e}")

    def emit_scalar_i(name: str, vals: list[int]) -> None:
        out.append(f"SCALARS {name} int 1")
        out.append("LOOKUP_TABLE default")
        for v in vals:
            out.append(str(int(v)))

    emit_scalar_f("radius", radius)
    # keep mass/motion/region if present
    for name in ("mass", "motion_mode", "region", "hostTet", "host_id", "tet_id", "sphere_id"):
        try:
            vals = parse_scalar(lines, name)
            if name in ("mass",):
                emit_scalar_f(name, vals)
            else:
                emit_scalar_i(name, [int(v) for v in vals])
        except RuntimeError:
            pass

    emit_scalar_i("RegionType", mode)
    emit_scalar_i("is_proxy", [1 if m == MOTION_PROXY else 0 for m in mode])
    emit_scalar_i("is_free", [1 if m == MOTION_FREE else 0 for m in mode])
    emit_scalar_i("BondBrokenCount", bbc)
    emit_scalar_i("Damage", bbc)
    emit_scalar_i("is_detached", is_det)
    emit_scalar_i("Detached", det)
    emit_scalar_i("ClusterID", cid)
    emit_scalar_f("u_mag", um)

    out.append("VECTORS displacement double")
    for i in range(n):
        out.append(f"{ux[i]:.8e} {uy[i]:.8e} {uz[i]:.8e}")

    # velocity if present
    try:
        # parse VECTORS velocity
        for i, l in enumerate(lines):
            if l.startswith("VECTORS velocity"):
                j = i + 1
                out.append("VECTORS velocity double")
                for _ in range(n):
                    out.append(lines[j])
                    j += 1
                break
    except Exception:
        pass

    dst_part.write_text("\n".join(out) + "\n", encoding="utf-8")
    return sum(det), sum(is_det)


def main() -> None:
    src_vtk = SRC / "vtk"
    dst_vtk = DST / "vtk"
    dst_vtk.mkdir(parents=True, exist_ok=True)
    (DST / "log").mkdir(parents=True, exist_ok=True)

    # copy mesh/disc/crack/interface unchanged (reference; do not touch SRC)
    for pat in ("Mesh_step_*.vtk", "Disc_step_*.vtk", "Crack_step_*.vtk",
                "Bond_step_*.vtk", "Interface_step_*.vtk"):
        for f in sorted(src_vtk.glob(pat)):
            target = dst_vtk / f.name
            if not target.exists():
                shutil.copy2(f, target)

    ref = parse_points(
        (src_vtk / "Particle_step_000000.vtk").read_text(
            encoding="utf-8", errors="ignore"
        ).splitlines()
    )

    parts = sorted(src_vtk.glob("Particle_step_*.vtk"))
    summary = []
    for pf in parts:
        step = re.search(r"Particle_step_(\d+)\.vtk", pf.name).group(1)
        bf = src_vtk / f"Bond_step_{step}.vtk"
        if not bf.exists():
            print("skip missing bond", step)
            continue
        outp = dst_vtk / f"Particle_detach_step_{step}.vtk"
        # also write Particle_step_ for convenience (NEW dir only)
        outp2 = dst_vtk / f"Particle_step_{step}.vtk"
        nd, ni = rewrite_particle(pf, bf, outp, ref)
        shutil.copy2(outp, outp2)
        summary.append(f"{step},{nd},{ni}")
        print(f"step {step}: Detached={nd} is_detached(legacy)={ni} -> {outp.name}")

    note = DST / "log" / "vtk_paraview.txt"
    note.write_text(
        "B6-E2-R3D detachviz (post-process; does NOT overwrite B6E_E2_R3D_sym_roll)\n"
        f"Detached = FREE + not bonded-to-PROXY cluster + |u|>= {U_FRAC}*R\n"
        "is_detached = legacy FREE with zero active bonds\n"
        "Use Particle_detach_step_* or Particle_step_* here; Threshold Detached==1\n"
        "Displacement / u_mag are relative to step 000000\n"
        "Also copied Mesh/Disc/Crack/Bond/Interface for co-visualization\n",
        encoding="utf-8",
    )
    (DST / "log" / "detach_counts.csv").write_text(
        "step,Detached,is_detached_legacy\n" + "\n".join(summary) + "\n",
        encoding="utf-8",
    )
    print("OUT", DST)


if __name__ == "__main__":
    main()
