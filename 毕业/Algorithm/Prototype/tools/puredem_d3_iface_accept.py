#!/usr/bin/env python3
"""D3 read-only acceptance: depth=2*Rmean vs macro 0.10Rd (no packing change)."""
from __future__ import annotations

import math
import os
import sys
from collections import defaultdict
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
BAND_HALF = 0.0125
CORE_Y = 0.30
POLAR_Y = 0.80
CUT_CM = 0.30
CUT_MP = 0.80
MOTION_FREE = 1
ALPHA = 1.01
MACRO_DEPTH = 0.10 * RD

TIERS = [
    ("Rcoarse", "Result/BR2_BPM_L3XBC_PUREDEM_Rcoarse_s20260819u"),
    ("Rbase", "Result/BR2_BPM_L3XBC_PUREDEM"),
    ("Rfine", "Result/BR2_BPM_L3XBC_PUREDEM_Rfine_s20260819u"),
]

# Optional: after iface1 topo runs, pass --after to also score new OUT dirs.
AFTER_TIERS = [
    ("Rcoarse_iface1", "Result/BR2_BPM_L3XBC_PUREDEM_Rcoarse_iface1_s20260819u"),
    ("Rbase_iface1", "Result/BR2_BPM_L3XBC_PUREDEM_Rbase_iface1_s20260819u"),
    ("Rfine_iface1", "Result/BR2_BPM_L3XBC_PUREDEM_Rfine_iface1_s20260819u"),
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
    rad = [float(v) for v in ps["radius"]]
    mode = [int(v) for v in ps["motion_mode"]]
    return pts, rad, mode


def analyze(tag: str, root: str) -> dict:
    pts, rad, mode = load(root)
    free = [i for i in range(len(pts)) if mode[i] == MOTION_FREE]
    preg = [yreg(pts[i][1]) for i in range(len(pts))]
    Rmean = mean(rad[i] for i in free)
    depth_d3 = 2.0 * Rmean

    adj = defaultdict(list)
    for a, i in enumerate(free):
        for j in free[a + 1 :]:
            d = math.hypot(pts[i][0] - pts[j][0], pts[i][1] - pts[j][1])
            if d <= ALPHA * (rad[i] + rad[j]):
                adj[i].append(j)
                adj[j].append(i)
    Z = {i: len(adj[i]) for i in free}

    cores = [i for i in free if preg[i] == "core"]
    mids = [i for i in free if preg[i] == "mid"]
    polars = [i for i in free if preg[i] == "polar"]

    cm = sum(1 for i in cores for j in adj[i] if preg[j] == "mid")
    mp = sum(1 for i in mids for j in adj[i] if preg[j] == "polar")

    def iface_cm(depth: float):
        # cores approaching cut from below
        ids = [
            i
            for i in cores
            if CUT_CM * RD - depth <= abs(pts[i][1]) < CUT_CM * RD
        ]
        if not ids:
            return dict(n=0, rate=float("nan"))
        rate = sum(1 for i in ids if any(preg[j] == "mid" for j in adj[i])) / len(ids)
        return dict(n=len(ids), rate=rate)

    def iface_mp(depth: float):
        # mids approaching cut from below
        ids = [
            i
            for i in mids
            if CUT_MP * RD - depth <= abs(pts[i][1]) < CUT_MP * RD
        ]
        if not ids:
            return dict(n=0, rate=float("nan"))
        rate = sum(
            1 for i in ids if any(preg[j] == "polar" for j in adj[i])
        ) / len(ids)
        return dict(n=len(ids), rate=rate)

    def strip_local(cut: float, depth: float):
        # band particles with ||y|-cut*Rd| <= depth (both sides of cut, both hemispheres)
        ids = [
            i
            for i in free
            if abs(pts[i][0]) <= BAND_HALF + 1e-12
            and abs(abs(pts[i][1]) - cut * RD) <= depth
        ]
        if not ids:
            return dict(n=0, phi=float("nan"), Z=float("nan"), z5=float("nan"))
        area = sum(math.pi * rad[i] * rad[i] for i in ids)
        # 2 hemispheres * window width 2*depth
        Ly = 2 * (2 * depth)
        box = 2 * BAND_HALF * Ly
        phi = area / box if box > 0 else float("nan")
        zmean = mean(Z[i] for i in ids)
        z5 = sum(1 for i in ids if Z[i] >= 5) / len(ids)
        return dict(n=len(ids), phi=phi, Z=zmean, z5=z5)

    cm_mac = iface_cm(MACRO_DEPTH)
    cm_d3 = iface_cm(depth_d3)
    mp_mac = iface_mp(MACRO_DEPTH)
    mp_d3 = iface_mp(depth_d3)
    st_cm_mac = strip_local(CUT_CM, MACRO_DEPTH / 2)  # half of 0.10Rd each side of cut = 0.05Rd
    # For fair strip: use depth as half-thickness from cut
    st_cm_mac = strip_local(CUT_CM, 0.05 * RD)
    st_mp_mac = strip_local(CUT_MP, 0.05 * RD)
    st_cm_d3 = strip_local(CUT_CM, depth_d3)
    st_mp_d3 = strip_local(CUT_MP, depth_d3)

    return dict(
        tag=tag,
        Rmean=Rmean,
        depth_d3=depth_d3,
        th_over_R_mac=MACRO_DEPTH / Rmean,
        th_over_R_d3=depth_d3 / Rmean,  # =2
        FREE=len(free),
        Ncore=len(cores),
        Nmid=len(mids),
        Npolar=len(polars),
        CM=cm,
        MP=mp,
        CM_Ncore=cm / len(cores) if cores else float("nan"),
        MP_Nmid=mp / len(mids) if mids else float("nan"),
        cm_mac=cm_mac,
        cm_d3=cm_d3,
        mp_mac=mp_mac,
        mp_d3=mp_d3,
        st_cm_mac=st_cm_mac,
        st_mp_mac=st_mp_mac,
        st_cm_d3=st_cm_d3,
        st_mp_d3=st_mp_d3,
    )


def main():
    os.chdir(os.path.dirname(_HERE))
    use_after = "--after" in sys.argv
    tiers = AFTER_TIERS if use_after else TIERS
    rows = []
    for tag, path in tiers:
        if not os.path.isdir(path):
            print(f"MISSING {tag}: {path}", file=sys.stderr)
            continue
        rows.append(analyze(tag, path))

    label = "AFTER iface1" if use_after else "BEFORE (baseline)"
    print(f"=== D3 read-only acceptance [{label}] depth=2*Rmean vs macro 0.10Rd ===\n")
    print(
        f"{'tier':16s} {'Rmean':>10} {'d3':>8} {'thR_mac':>7} | "
        f"{'CM/Nc':>6} {'MP/Nm':>6} | "
        f"{'CMmac':>6} {'CMd3':>6} | "
        f"{'MPmac':>6} {'MPd3':>6} | "
        f"{'Zcm_d3':>6} {'phicm':>6} {'Zmp_d3':>6} {'phimp':>6} | FREE"
    )
    for r in rows:
        print(
            f"{r['tag']:16s} {r['Rmean']:10.4e} {r['depth_d3']:8.4e} {r['th_over_R_mac']:7.2f} | "
            f"{r['CM_Ncore']:6.3f} {r['MP_Nmid']:6.3f} | "
            f"{r['cm_mac']['rate']:6.3f} {r['cm_d3']['rate']:6.3f} | "
            f"{r['mp_mac']['rate']:6.3f} {r['mp_d3']['rate']:6.3f} | "
            f"{r['st_cm_d3']['Z']:6.2f} {r['st_cm_d3']['phi']:6.3f} "
            f"{r['st_mp_d3']['Z']:6.2f} {r['st_mp_d3']['phi']:6.3f} | {r['FREE']}"
        )

    if len(rows) < 2:
        return

    def spread(vals):
        return max(vals) - min(vals)

    cm_mac = [r["cm_mac"]["rate"] for r in rows]
    cm_d3 = [r["cm_d3"]["rate"] for r in rows]
    mp_mac = [r["mp_mac"]["rate"] for r in rows]
    mp_d3 = [r["mp_d3"]["rate"] for r in rows]
    cmn = [r["CM_Ncore"] for r in rows]
    mpn = [r["MP_Nmid"] for r in rows]
    frees = [r["FREE"] for r in rows]

    print("\n--- stability (max-min across tiers) ---")
    print(f"IFACE-CM D3 spread={spread(cm_d3):.3f}  (macro={spread(cm_mac):.3f})")
    print(f"IFACE-MP D3 spread={spread(mp_d3):.3f}  (macro={spread(mp_mac):.3f})")
    print(f"CM/Ncore spread={spread(cmn):.3f}")
    print(f"MP/Nmid  spread={spread(mpn):.3f}")
    print(f"FREE     {frees}  max/min={max(frees)/min(frees):.3f}")

    print("\n--- gate hints (iface1 targets) ---")
    print(f"D3 CM contact Rfine>={0.90}: {rows[-1]['cm_d3']['rate']:.3f}")
    print(f"D3 MP contact Rfine>={0.85}: {rows[-1]['mp_d3']['rate']:.3f}")
    print(f"D3 CM spread<=0.10: {spread(cm_d3):.3f}")
    print(f"D3 MP spread<=0.15: {spread(mp_d3):.3f}")
    print(f"CM/Ncore spread<=0.06: {spread(cmn):.3f}")
    print(f"MP/Nmid spread<=0.04: {spread(mpn):.3f}")


if __name__ == "__main__":
    main()
