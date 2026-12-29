#!/usr/bin/env python3
"""Read-only corridor topology stats for PUREDEM R tiers (step 0 VTK)."""
from __future__ import annotations

import os
import sys
from collections import defaultdict
from statistics import mean, median

RD = 0.05
CORE_Y = 0.30
POLAR_Y = 0.80
MOTION_FREE = 1
PAIR_FF = 2

TIERS = [
    ("Rcoarse", "Result/BR2_BPM_L3XBC_PUREDEM_Rcoarse_s20260819u"),
    ("Rbase", "Result/BR2_BPM_L3XBC_PUREDEM"),
    ("Rfine", "Result/BR2_BPM_L3XBC_PUREDEM_Rfine_s20260819u"),
]


def _tokens(path: str):
    for line in open(path, encoding="utf-8", errors="ignore"):
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        yield from s.split()


def parse_vtk(path: str):
    """Minimal ASCII VTK UNSTRUCTURED_GRID reader (points/cells/scalars)."""
    toks = list(_tokens(path))
    i = 0
    pts = []
    cells = []
    point_scalars = {}
    cell_scalars = {}
    npts = ncells = None
    mode = None  # 'point' | 'cell'

    def take(n):
        nonlocal i
        out = toks[i : i + n]
        i += n
        return out

    while i < len(toks):
        t = toks[i]
        if t == "POINTS":
            npts = int(toks[i + 1])
            i += 3  # POINTS N dtype
            coords = [float(x) for x in take(3 * npts)]
            pts = [(coords[3 * k], coords[3 * k + 1], coords[3 * k + 2]) for k in range(npts)]
            continue
        if t == "CELLS":
            ncells = int(toks[i + 1])
            size = int(toks[i + 2])
            i += 3
            raw = [int(x) for x in take(size)]
            j = 0
            cells = []
            while j < len(raw):
                nn = raw[j]
                cells.append(tuple(raw[j + 1 : j + 1 + nn]))
                j += 1 + nn
            continue
        if t == "CELL_TYPES":
            n = int(toks[i + 1])
            i += 2
            take(n)
            continue
        if t == "POINT_DATA":
            mode = "point"
            i += 2
            continue
        if t == "CELL_DATA":
            mode = "cell"
            i += 2
            continue
        if t == "SCALARS":
            name = toks[i + 1]
            i += 3  # SCALARS name dtype ncomp?
            # optional ncomp
            if toks[i].isdigit():
                i += 1
            if toks[i] == "LOOKUP_TABLE":
                i += 2
            n = npts if mode == "point" else ncells
            vals = []
            for _ in range(n):
                vals.append(float(toks[i]) if ("." in toks[i] or "e" in toks[i].lower()) else int(toks[i]))
                i += 1
            if mode == "point":
                point_scalars[name] = vals
            else:
                cell_scalars[name] = vals
            continue
        if t == "VECTORS":
            name = toks[i + 1]
            i += 3  # VECTORS name dtype
            n = npts if mode == "point" else ncells
            take(3 * n)
            continue
        if t == "COLOR_SCALARS":
            name = toks[i + 1]
            ncomp = int(toks[i + 2])
            i += 3
            n = npts if mode == "point" else ncells
            take(ncomp * n)
            continue
        i += 1
    return pts, cells, point_scalars, cell_scalars


def yreg(y: float) -> str:
    yf = abs(y) / RD
    if yf >= POLAR_Y:
        return "polar"
    if yf < CORE_Y:
        return "core"
    return "mid"


def pair_key(ra: str, rb: str) -> str:
    order = {"core": 0, "mid": 1, "polar": 2}
    a, b = sorted([ra, rb], key=lambda r: order[r])
    return f"{a}-{b}"


def analyze(root: str):
    part = os.path.join(root, "vtk", "Particle_step_000000.vtk")
    bond = os.path.join(root, "vtk", "Bond_step_000000.vtk")
    pts, _, ps, _ = parse_vtk(part)
    _, cells, _, bs = parse_vtk(bond)
    mode = [int(v) for v in ps["motion_mode"]]
    pair_type = [int(v) for v in bs["bond_pair_type"]]
    n = len(pts)
    free = [i for i in range(n) if mode[i] == MOTION_FREE]
    preg = [yreg(pts[i][1]) for i in range(n)]

    ff = []
    for ci, cell in enumerate(cells):
        if pair_type[ci] != PAIR_FF:
            continue
        a, b = cell[0], cell[1]
        if mode[a] != MOTION_FREE or mode[b] != MOTION_FREE:
            continue
        ff.append((a, b))

    counts = defaultdict(int)
    for a, b in ff:
        counts[pair_key(preg[a], preg[b])] += 1

    adj = defaultdict(list)
    for a, b in ff:
        adj[a].append(b)
        adj[b].append(a)

    core_ids = [i for i in free if preg[i] == "core"]
    n_mid_list = [sum(1 for j in adj[i] if preg[j] == "mid") for i in core_ids]

    cm_nodes = {i for i in free if preg[i] in ("core", "mid")}
    cm_adj = defaultdict(list)
    for a, b in ff:
        if a in cm_nodes and b in cm_nodes:
            cm_adj[a].append(b)
            cm_adj[b].append(a)

    stack = list(core_ids)
    seen = set(core_ids)
    while stack:
        u = stack.pop()
        for v in cm_adj[u]:
            if v not in seen:
                seen.add(v)
                stack.append(v)

    mid_polar_edges = []
    for a, b in ff:
        if {preg[a], preg[b]} != {"mid", "polar"}:
            continue
        mid = a if preg[a] == "mid" else b
        mid_polar_edges.append((a, b, mid))

    radial_exits = sum(1 for _, _, mid in mid_polar_edges if mid in seen)

    mid_exit_set = {mid for _, _, mid in mid_polar_edges}
    core_with_exit = 0
    for c in core_ids:
        q = [c]
        vis = {c}
        ok = False
        while q and not ok:
            u = q.pop()
            for v in cm_adj[u]:
                if v in vis:
                    continue
                vis.add(v)
                if v in mid_exit_set:
                    ok = True
                    break
                q.append(v)
        if ok:
            core_with_exit += 1

    n_ff = len(ff)
    n_cc = counts["core-core"]
    n_cm = counts["core-mid"]
    n_mm = counts["mid-mid"]
    n_mp = counts["mid-polar"]

    def ratio(k):
        return (k / n_ff) if n_ff else 0.0

    return {
        "N": n,
        "FREE": len(free),
        "N_core": len(core_ids),
        "N_mid": sum(1 for i in free if preg[i] == "mid"),
        "N_polar": sum(1 for i in free if preg[i] == "polar"),
        "FF": n_ff,
        "CC": n_cc,
        "CM": n_cm,
        "MM": n_mm,
        "MP": n_mp,
        "CP": counts["core-polar"],
        "PP": counts["polar-polar"],
        "CC_r": ratio(n_cc),
        "CM_r": ratio(n_cm),
        "MM_r": ratio(n_mm),
        "MP_r": ratio(n_mp),
        "Nmid_mean": mean(n_mid_list) if n_mid_list else 0.0,
        "Nmid_med": median(n_mid_list) if n_mid_list else 0.0,
        "Nmid_zero": sum(1 for x in n_mid_list if x == 0),
        "radial_exits": radial_exits,
        "radial_exits_per_core": (radial_exits / len(core_ids)) if core_ids else 0.0,
        "radial_exits_per_ff": ratio(radial_exits),
        "core_with_exit": core_with_exit,
        "core_exit_frac": (core_with_exit / len(core_ids)) if core_ids else 0.0,
    }


def main():
    root0 = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    os.chdir(root0)
    rows = []
    for tag, path in TIERS:
        if not os.path.isdir(path):
            print(f"MISSING {tag}: {path}", file=sys.stderr)
            continue
        r = analyze(path)
        r["tag"] = tag
        rows.append(r)

    print(
        "tier N FREE Ncore Nmid Npolar FF | CC CM MM MP CP PP | "
        "CC/FF CM/FF MM/FF MP/FF | Nmid_mean Nmid_med Nmid0 | "
        "radial_exits /Ncore /FF | core_w_exit frac"
    )
    for r in rows:
        print(
            f"{r['tag']:8s} {r['N']:4d} {r['FREE']:4d} {r['N_core']:5d} {r['N_mid']:4d} {r['N_polar']:6d} "
            f"{r['FF']:4d} | {r['CC']:3d} {r['CM']:3d} {r['MM']:3d} {r['MP']:3d} {r['CP']:2d} {r['PP']:2d} | "
            f"{r['CC_r']:.3f} {r['CM_r']:.3f} {r['MM_r']:.3f} {r['MP_r']:.3f} | "
            f"{r['Nmid_mean']:.2f} {r['Nmid_med']:.1f} {r['Nmid_zero']:3d} | "
            f"{r['radial_exits']:3d} {r['radial_exits_per_core']:.2f} {r['radial_exits_per_ff']:.3f} | "
            f"{r['core_with_exit']:3d} {r['core_exit_frac']:.2f}"
        )

    if len(rows) >= 2:
        print("\nvs Rbase:")
        base = next(r for r in rows if r["tag"] == "Rbase")
        for r in rows:
            if r["tag"] == "Rbase":
                continue
            dff = r["FF"] / base["FF"] if base["FF"] else float("nan")
            dcm = r["CM"] / base["CM"] if base["CM"] else float("nan")
            dre = (
                r["radial_exits"] / base["radial_exits"]
                if base["radial_exits"]
                else float("nan")
            )
            print(
                f"  {r['tag']}: FF×{dff:.2f}  CM×{dcm:.2f} "
                f"(CM/FF {base['CM_r']:.3f}->{r['CM_r']:.3f})  "
                f"radial_exits×{dre:.2f} "
                f"({base['radial_exits_per_ff']:.3f}->{r['radial_exits_per_ff']:.3f})"
            )


if __name__ == "__main__":
    main()
