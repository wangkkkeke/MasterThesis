#!/usr/bin/env python3
"""Compare initial_placed vs initial_relax iface snapshots (read-only)."""
from __future__ import annotations

import csv
import math
import os
import sys
from statistics import mean

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TIERS = {
    "Rbase": os.path.join(
        ROOT, "Result", "BR2_BPM_L3XBC_PUREDEM_Rbase_jamaudit_s20260819u", "report"
    ),
    "Rfine": os.path.join(
        ROOT, "Result", "BR2_BPM_L3XBC_PUREDEM_Rfine_jamaudit_s20260819u", "report"
    ),
}


def load_parts(path):
    rows = {}
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            i = int(r["id"])
            rows[i] = dict(
                x=float(r["x"]),
                y=float(r["y"]),
                R=float(r["R"]),
                region=r["region"],
            )
    return rows


def load_pairs(path):
    pairs = {}
    gaps = {"CM": [], "MP": []}
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            a, b = int(r["idA"]), int(r["idB"])
            key = (min(a, b), max(a, b), r["pair_type"])
            pairs[key] = float(r["gap_rel"])
            gaps[r["pair_type"]].append(float(r["gap_rel"]))
            # tolerate either header spelling for ratio column
    return pairs, gaps


def pct(xs, p):
    if not xs:
        return float("nan")
    s = sorted(xs)
    return s[int(round((len(s) - 1) * p))]


def analyze(tag, report_dir):
    p0 = os.path.join(report_dir, "jam_snap_initial_placed_particles.csv")
    p1 = os.path.join(report_dir, "jam_snap_initial_relax_particles.csv")
    q0 = os.path.join(report_dir, "jam_snap_initial_placed_pairs.csv")
    q1 = os.path.join(report_dir, "jam_snap_initial_relax_pairs.csv")
    for p in (p0, p1, q0, q1):
        if not os.path.isfile(p):
            print(f"MISSING {tag}: {p}", file=sys.stderr)
            return

    A, B = load_parts(p0), load_parts(p1)
    PA, GA = load_pairs(q0)
    PB, GB = load_pairs(q1)

    print(f"=== {tag} ===")
    print(f"particles iface-set: placed={len(A)} relax={len(B)}")
    for pt in ("CM", "MP"):
        a = {k for k in PA if k[2] == pt}
        b = {k for k in PB if k[2] == pt}
        added = b - a
        lost = a - b
        print(
            f"  {pt} pairs: {len(a)}->{len(b)}  +{len(added)} -{len(lost)}  "
            f"gap_rel p50 {pct(GA[pt],0.5):.4f}->{pct(GB[pt],0.5):.4f}  "
            f"mean {mean(GA[pt]) if GA[pt] else float('nan'):.4f}->"
            f"{mean(GB[pt]) if GB[pt] else float('nan'):.4f}"
        )
        # sample lost pairs with endpoint deltas
        shown = 0
        for a_id, b_id, _ in sorted(lost)[:5]:
            if a_id not in A or b_id not in A:
                continue
            # positions at placed; at relax if still in set
            ax0, ay0 = A[a_id]["x"], A[a_id]["y"]
            bx0, by0 = B[a_id]["x"] if a_id in B else float("nan"), (
                B[a_id]["y"] if a_id in B else float("nan")
            )
            ax1, ay1 = A[b_id]["x"], A[b_id]["y"]
            bx1, by1 = B[b_id]["x"] if b_id in B else float("nan"), (
                B[b_id]["y"] if b_id in B else float("nan")
            )
            if a_id in B and b_id in B:
                print(
                    f"    lost {pt} ({a_id},{b_id}) gap0={PA[(a_id,b_id,pt)]:.4f}  "
                    f"dA=({bx0-ax0:+.3e},{by0-ay0:+.3e})  "
                    f"dB=({bx1-ax1:+.3e},{by1-ay1:+.3e})  "
                    f"reg {A[a_id]['region']}/{A[b_id]['region']}->"
                    f"{B[a_id]['region']}/{B[b_id]['region']}"
                )
                shown += 1
        if not lost:
            print(f"    (no lost {pt} pairs)")
        elif shown == 0:
            print(f"    (lost pairs but endpoints left iface set)")

    # displacement stats for particles present in both
    common = set(A) & set(B)
    dxs, dys, drs = [], [], []
    reclass = 0
    for i in common:
        dx = B[i]["x"] - A[i]["x"]
        dy = B[i]["y"] - A[i]["y"]
        dxs.append(dx)
        dys.append(dy)
        drs.append(math.hypot(dx, dy))
        if A[i]["region"] != B[i]["region"]:
            reclass += 1
    absdx = [abs(v) for v in dxs]
    absdy = [abs(v) for v in dys]
    print(
        f"  common particles={len(common)}  "
        f"|dx| p50={pct(absdx,0.5):.3e} p90={pct(absdx,0.9):.3e}  "
        f"|dy| p50={pct(absdy,0.5):.3e} p90={pct(absdy,0.9):.3e}  "
        f"|dr| p50={pct(drs,0.5):.3e}  "
        f"reclass={reclass} ({100*reclass/len(common) if common else 0:.1f}%)"
    )
    # lateral vs radial: for particles near CM/MP, compare |dx| vs |dy|
    lat_dom = rad_dom = 0
    for i in common:
        if abs(abs(A[i]["y"]) - 0.30 * 0.05) > 0.01 and abs(abs(A[i]["y"]) - 0.80 * 0.05) > 0.01:
            # rough: only strip-ish
            pass
        dx, dy = abs(B[i]["x"] - A[i]["x"]), abs(B[i]["y"] - A[i]["y"])
        if dx + dy < 1e-16:
            continue
        if dx > dy:
            lat_dom += 1
        else:
            rad_dom += 1
    print(f"  move dominance among movers: lateral|dx|>|dy|={lat_dom}  radial={rad_dom}")


def main():
    for tag, d in TIERS.items():
        analyze(tag, d)


if __name__ == "__main__":
    main()
