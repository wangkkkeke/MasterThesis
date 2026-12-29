# -*- coding: utf-8 -*-
"""Postprocess Stage3c probe A1: broken / Damage / rect-intersect / Monitor / Ecn.
Does NOT treat Fy or Ecn as contact-pair Fn.
"""
from __future__ import annotations

import csv
import re
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
PROBE = Path(__file__).resolve().parent
REP = ROOT / "reports"
FIG = ROOT / "figs"

XMIN, XMAX = -0.003, 0.003
ZMIN, ZMAX = -0.005, 0.005
Y0 = 0.0585


def find_out() -> Path:
    cands = [
        PROBE / "out-Cornejo_stage3c_probe_A1_nobreak",
        ROOT / "solver_sandbox" / "out-Cornejo_stage3c_probe_A1_nobreak",
        ROOT.parent / "2026-11-02-FemDem-团队版" / "out-Cornejo_stage3c_probe_A1_nobreak",
    ]
    for c in cands:
        if c.is_dir():
            return c
    raise FileNotFoundError("probe OUT not found: " + "; ".join(str(c) for c in cands))


def parse_particles(path: Path):
    text = path.read_text(encoding="utf-8", errors="replace").splitlines()
    i = next(i for i, l in enumerate(text) if l.startswith("POINTS"))
    n = int(text[i].split()[1])
    i += 1
    vals = []
    while len(vals) < n * 3:
        vals.extend(float(x) for x in text[i].split())
        i += 1
    pts = np.array(vals).reshape(n, 3)
    i = next(i for i, l in enumerate(text) if l.startswith("SCALARS radius"))
    i += 2
    rad = []
    while len(rad) < n:
        rad.extend(float(x) for x in text[i].split())
        i += 1
    rad = np.array(rad[:n])
    j = next(j for j, l in enumerate(text) if l.startswith("VECTORS displacement"))
    j += 1
    dvals = []
    while len(dvals) < n * 3:
        dvals.extend(float(x) for x in text[j].split())
        j += 1
    disp = np.array(dvals).reshape(n, 3)
    return pts + disp, rad


def dist_to_rect_face(xc, yc, zc, y_head):
    dx = np.maximum(np.maximum(XMIN - xc, 0.0), xc - XMAX)
    dz = np.maximum(np.maximum(ZMIN - zc, 0.0), zc - ZMAX)
    dy = np.abs(yc - y_head)
    d = np.sqrt(dx * dx + dy * dy + dz * dz)
    return d, dx, dy, dz


def load_csv(path: Path):
    if not path.exists():
        return []
    return list(csv.DictReader(path.open(encoding="utf-8", errors="replace")))


def get(row, *names):
    for k, v in row.items():
        ks = k.strip()
        for n in names:
            if ks == n:
                return v
    raise KeyError(names)


def count_broken(bonds_vtk: Path) -> int:
    text = bonds_vtk.read_text(encoding="utf-8", errors="replace")
    m = re.search(r"SCALARS\s+broken\b.*?\nLOOKUP_TABLE[^\n]*\n(.*?)(?=\nSCALARS|\nVECTORS|\nCELL_|\Z)", text, re.S)
    if not m:
        # fallback: count nonzero broken if present as point data line dump
        return -1
    vals = [float(x) for x in m.group(1).split()]
    return int(sum(1 for v in vals if v > 0.5))


def main():
    out = find_out()
    REP.mkdir(exist_ok=True)
    FIG.mkdir(exist_ok=True)
    print("OUT =", out)

    mon = load_csv(out / "zMonitor-Node-load_head.csv")
    steps_m = np.array([int(float(get(r, "nhcstep"))) for r in mon]) if mon else np.array([])
    uy_m = np.array([float(get(r, "Uy(m)")) for r in mon]) if mon else np.array([])
    fy_m = np.array([float(get(r, "Fy(N)")) for r in mon]) if mon else np.array([])

    # energy history if present
    ecn_path = next(out.glob("*zmhis*"), None)
    ecn_note = "absent"
    if ecn_path:
        ecn_note = f"present:{ecn_path.name}"

    # contact-pair channels
    contact_files = list(out.glob("*contact*")) + list(out.glob("*Contact*"))
    contact_pair_note = "未直接观测接触对"
    if contact_files:
        contact_pair_note = "files:" + ",".join(p.name for p in contact_files)

    # particles frames
    pfiles = sorted(
        out.glob("*dem-particles-*.vtk"),
        key=lambda p: int(re.search(r"particles-(\d+)", p.name).group(1)),
    )
    rows = []
    hit_rows = []
    for pf in pfiles:
        step = int(re.search(r"particles-(\d+)", pf.name).group(1))
        pos, rad = parse_particles(pf)
        if len(uy_m):
            # nearest monitor Uy -> y_head
            idx = int(np.argmin(np.abs(steps_m - step)))
            y_head = Y0 + uy_m[idx]
            fy = float(fy_m[idx])
            t = None
        else:
            y_head = Y0
            fy = float("nan")
        d, dx, dy, dz = dist_to_rect_face(pos[:, 0], pos[:, 1], pos[:, 2], y_head)
        hit = d < rad
        in_proj = (pos[:, 0] >= XMIN) & (pos[:, 0] <= XMAX) & (pos[:, 2] >= ZMIN) & (pos[:, 2] <= ZMAX)
        interior = hit & in_proj
        edge = hit & ~in_proj
        pen = rad - d
        rows.append(
            dict(
                step=step,
                y_head=y_head,
                Fy=fy,
                n_hit=int(hit.sum()),
                n_interior=int(interior.sum()),
                n_edge=int(edge.sum()),
                pen_max=float(pen[hit].max()) if hit.any() else 0.0,
                pen_mean=float(pen[hit].mean()) if hit.any() else 0.0,
                d_min=float(d.min()),
            )
        )
        ids = np.where(hit)[0]
        for i in ids:
            hit_rows.append(
                dict(
                    step=step,
                    pid=int(i + 1),
                    xc=float(pos[i, 0]),
                    yc=float(pos[i, 1]),
                    zc=float(pos[i, 2]),
                    r=float(rad[i]),
                    d=float(d[i]),
                    pen=float(pen[i]),
                    region="interior" if in_proj[i] else "edge",
                )
            )

    # broken counts
    bfiles = sorted(
        out.glob("*dem-bonds-*.vtk"),
        key=lambda p: int(re.search(r"bonds-(\d+)", p.name).group(1)),
    )
    broken_series = []
    for bf in bfiles:
        step = int(re.search(r"bonds-(\d+)", bf.name).group(1))
        broken_series.append((step, count_broken(bf)))

    # continuum damage if present
    dmg_files = sorted(out.glob("*continuum*Damage*.vtk")) + sorted(out.glob("*Damage*.vtk"))
    dmg_note = f"n_vtk={len(dmg_files)}"

    sum_csv = REP / "_stage3c_probe_A1_intersect_summary.csv"
    with sum_csv.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()) if rows else ["step"])
        w.writeheader()
        w.writerows(rows)

    part_csv = REP / "_stage3c_probe_A1_intersect_particles.csv"
    with part_csv.open("w", newline="", encoding="utf-8") as f:
        fields = list(hit_rows[0].keys()) if hit_rows else ["step", "pid"]
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(hit_rows)

    br_csv = REP / "_stage3c_probe_A1_broken.csv"
    with br_csv.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["step", "n_broken"])
        w.writerows(broken_series)

    print("intersect frames", len(rows))
    if rows:
        print("first", rows[0])
        print("last", rows[-1])
    print("broken", broken_series[:3], "...", broken_series[-2:] if broken_series else None)
    print("Fy max abs", float(np.nanmax(np.abs(fy_m))) if len(fy_m) else None)
    print("contact_pair_note:", contact_pair_note)
    print("ecn:", ecn_note)
    print("damage:", dmg_note)
    print("wrote", sum_csv.name, part_csv.name, br_csv.name)
    print("MARK: 未直接观测接触对" if "未直接" in contact_pair_note else "contact files present")


if __name__ == "__main__":
    main()
