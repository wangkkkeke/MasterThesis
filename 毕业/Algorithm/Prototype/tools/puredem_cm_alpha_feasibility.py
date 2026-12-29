#!/usr/bin/env python3
"""Read-only near-neighbor CORE→MID feasibility vs alpha (no bonds/Builder/sim)."""
from __future__ import annotations

import math
import os
import sys
from statistics import mean

import importlib.util

_HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location(
    "topo", os.path.join(_HERE, "puredem_corridor_topo_stats.py")
)
_topo = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_topo)
parse_vtk = _topo.parse_vtk

RD = 0.05
CORE_Y = 0.30
POLAR_Y = 0.80
MOTION_FREE = 1
PAIR_FF = 2
ALPHAS = [1.01, 1.05, 1.10, 1.20]
TIERS = [
    ("Rbase", "Result/BR2_BPM_L3XBC_PUREDEM"),
    ("Rfine", "Result/BR2_BPM_L3XBC_PUREDEM_Rfine_s20260819u"),
]


def yreg(y: float) -> str:
    yf = abs(y) / RD
    if yf >= POLAR_Y:
        return "polar"
    if yf < CORE_Y:
        return "core"
    return "mid"


def load(root: str):
    pts, _, ps, _ = parse_vtk(os.path.join(root, "vtk", "Particle_step_000000.vtk"))
    _, cells, _, bs = parse_vtk(os.path.join(root, "vtk", "Bond_step_000000.vtk"))
    mode = [int(v) for v in ps["motion_mode"]]
    rad = [float(v) for v in ps["radius"]]
    pair = [int(v) for v in bs["bond_pair_type"]]
    free = [i for i in range(len(pts)) if mode[i] == MOTION_FREE]
    preg = [yreg(pts[i][1]) for i in range(len(pts))]
    ff = set()
    for ci, cell in enumerate(cells):
        if pair[ci] != PAIR_FF:
            continue
        a, b = cell
        if mode[a] == MOTION_FREE and mode[b] == MOTION_FREE:
            ff.add((min(a, b), max(a, b)))
    return pts, rad, free, preg, ff


def audit(tag: str, root: str) -> None:
    pts, rad, free, preg, ff = load(root)
    cores = [i for i in free if preg[i] == "core"]
    mids = [i for i in free if preg[i] == "mid"]
    n_ff = len(ff)
    print(f"=== {tag} FREE={len(free)} Ncore={len(cores)} Nmid={len(mids)} FF={n_ff} ===")
    print(
        f"{'alpha':>6} | {'CM':>4} CM/FF | Nmid0% Nmid1% Nmid2+% | "
        f"U_CM L_CM | U0% L0% | meanNmid"
    )
    for alpha in ALPHAS:
        nmid = {i: 0 for i in cores}
        cm_pairs = set()
        cm_u = cm_l = 0
        for i in cores:
            for j in mids:
                d = math.dist(pts[i], pts[j])
                sumR = rad[i] + rad[j]
                if sumR <= 0 or d > alpha * sumR:
                    continue
                cm_pairs.add((min(i, j), max(i, j)))
                nmid[i] += 1
                my = 0.5 * (pts[i][1] + pts[j][1])
                if my >= 0:
                    cm_u += 1
                else:
                    cm_l += 1
        n0 = sum(1 for i in cores if nmid[i] == 0)
        n1 = sum(1 for i in cores if nmid[i] == 1)
        n2 = sum(1 for i in cores if nmid[i] >= 2)
        cu = [i for i in cores if pts[i][1] >= 0]
        cl = [i for i in cores if pts[i][1] < 0]
        u0 = sum(1 for i in cu if nmid[i] == 0) / len(cu) if cu else float("nan")
        l0 = sum(1 for i in cl if nmid[i] == 0) / len(cl) if cl else float("nan")
        cm = len(cm_pairs)
        print(
            f"{alpha:6.2f} | {cm:4d} {cm / n_ff:6.3f} | "
            f"{100 * n0 / len(cores):5.1f} {100 * n1 / len(cores):5.1f} "
            f"{100 * n2 / len(cores):5.1f} | "
            f"{cm_u:4d} {cm_l:4d} | {100 * u0:4.0f} {100 * l0:4.0f} | "
            f"{mean(nmid.values()):.2f}"
        )
    print("radial Nmid0% by |y|/Rd bin:")
    bins = [(0.0, 0.1), (0.1, 0.2), (0.2, 0.3)]
    print(f"{'alpha':>6} | " + " | ".join(f"[{a:.1f},{b:.1f})" for a, b in bins))
    for alpha in ALPHAS:
        nmid = {i: 0 for i in cores}
        for i in cores:
            for j in mids:
                d = math.dist(pts[i], pts[j])
                sumR = rad[i] + rad[j]
                if sumR > 0 and d <= alpha * sumR:
                    nmid[i] += 1
        parts = []
        for a, b in bins:
            group = [i for i in cores if a <= abs(pts[i][1]) / RD < b]
            if not group:
                parts.append("n/a")
            else:
                z0 = sum(1 for i in group if nmid[i] == 0) / len(group)
                parts.append(f"{100 * z0:5.0f}%/{len(group)}")
        print(f"{alpha:6.2f} | " + " | ".join(parts))


def main() -> None:
    os.chdir(os.path.dirname(_HERE))
    for tag, path in TIERS:
        if not os.path.isdir(path):
            print(f"MISSING {tag}: {path}", file=sys.stderr)
            continue
        audit(tag, path)


if __name__ == "__main__":
    main()
