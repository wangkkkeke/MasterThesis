# -*- coding: utf-8 -*-
"""Post-run checklist analyzer for case04A_two_particle_bond_break_orf1_short.
DO NOT run until user authorizes the short Case 4A calculation.
"""
from __future__ import annotations

from pathlib import Path
import math
import json

OUT_CANDIDATES = [
    Path(r"D:\WK\毕业\Algorithm\20221021 团队版\scans\BPM_regular_feasibility\blackbox_minimal_tests\out-case04A_two_particle_bond_break_orf1_short"),
    Path(r"D:\WK\毕业\Algorithm\20221021 团队版\2026-11-02-FemDem-团队版\out-case04A_two_particle_bond_break_orf1_short"),
]


def parse_particles(path: Path) -> dict:
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    meta = {"pts": [], "vel": [], "mass": []}
    i = 0
    while i < len(lines):
        L = lines[i]
        if L.startswith("TimeValue"):
            meta["t"] = float(lines[i + 1])
            i += 2
            continue
        if L.startswith("STEP"):
            meta["step"] = int(lines[i + 1])
            i += 2
            continue
        if L.startswith("POINTS"):
            n = int(L.split()[1])
            i += 1
            for _ in range(n):
                meta["pts"].append([float(x) for x in lines[i].split()])
                i += 1
            continue
        if L.startswith("SCALARS mass"):
            i += 2
            for _ in range(len(meta["pts"])):
                meta["mass"].append(float(lines[i].strip()))
                i += 1
            continue
        if L.startswith("VECTORS velocity"):
            i += 1
            for _ in range(len(meta["pts"])):
                meta["vel"].append([float(x) for x in lines[i].split()])
                i += 1
            continue
        i += 1
    return meta


def parse_bonds(path: Path) -> dict:
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    meta = {"points": [], "lines": [], "broken": [], "fn": []}
    i = 0
    while i < len(lines):
        L = lines[i]
        if L.startswith("TimeValue"):
            meta["t"] = float(lines[i + 1])
            i += 2
            continue
        if L.startswith("STEP"):
            meta["step"] = int(lines[i + 1])
            i += 2
            continue
        if L.startswith("POINTS"):
            n = int(L.split()[1])
            i += 1
            for _ in range(n):
                meta["points"].append([float(x) for x in lines[i].split()])
                i += 1
            continue
        if L.startswith("LINES"):
            nb = int(L.split()[1])
            i += 1
            for _ in range(nb):
                nums = list(map(int, lines[i].split()))
                meta["lines"].append((nums[1], nums[2]))
                i += 1
            continue
        if L.startswith("SCALARS broken"):
            i += 2
            while i < len(lines) and lines[i].strip() and not lines[i][0].isalpha():
                meta["broken"].extend(int(float(x)) for x in lines[i].split())
                i += 1
            continue
        if L.startswith("SCALARS normal_force"):
            i += 2
            while i < len(lines) and lines[i].strip() and not lines[i][0].isalpha():
                meta["fn"].extend(float(x) for x in lines[i].split())
                i += 1
            continue
        i += 1
    return meta


def main() -> None:
    outdir = next((p for p in OUT_CANDIDATES if p.exists()), None)
    if outdir is None:
        raise SystemExit("output dir not found; run Case 4A short first")

    parts = sorted(outdir.glob("*dem-particles-*.vtk"), key=lambda p: int(p.stem.split("-")[-1]))
    bonds = sorted(outdir.glob("*dem-bonds-*.vtk"), key=lambda p: int(p.stem.split("-")[-1]))
    print("n_part", len(parts), "n_bond", len(bonds))

    prow = [parse_particles(p) for p in parts]
    brow = [parse_bonds(p) for p in bonds]

    # bond break frames
    last_intact = None
    first_broken = None
    for b in brow:
        br = b["broken"][0] if b["broken"] else None
        if br == 0:
            last_intact = b
        if br == 1 and first_broken is None:
            first_broken = b

    def mom_ke(m):
        m1, m2 = m["mass"]
        v1, v2 = m["vel"]
        px = m1 * v1[0] + m2 * v2[0]
        ke = 0.5 * m1 * sum(a * a for a in v1) + 0.5 * m2 * sum(a * a for a in v2)
        x1, x2 = m["pts"]
        return dict(
            step=m["step"],
            t=m["t"],
            v1=v1,
            v2=v2,
            x1=x1,
            x2=x2,
            dist=math.dist(x1, x2),
            v_rel=v2[0] - v1[0],
            px=px,
            ke=ke,
        )

    summary = {
        "outdir": str(outdir),
        "n_particle_frames": len(prow),
        "n_bond_frames": len(brow),
        "init_bond_count": len(brow[0]["lines"]) if brow else None,
        "init_broken": brow[0]["broken"] if brow else None,
        "init_fn": brow[0]["fn"] if brow else None,
        "last_intact_step": None if last_intact is None else last_intact["step"],
        "first_broken_step": None if first_broken is None else first_broken["step"],
        "broke_within_window": first_broken is not None,
        "first": mom_ke(prow[0]),
        "last": mom_ke(prow[-1]),
    }
    if last_intact and first_broken:
        # pair particle frames by step
        p_before = next(p for p in prow if p["step"] == last_intact["step"])
        p_after = next(p for p in prow if p["step"] == first_broken["step"])
        summary["before_break"] = mom_ke(p_before)
        summary["after_break"] = mom_ke(p_after)
        summary["fn_before"] = last_intact["fn"]
        summary["fn_after"] = first_broken["fn"]

    # post-break free flight if broke
    if first_broken:
        post = [mom_ke(p) for p in prow if p["step"] >= first_broken["step"]]
        if len(post) >= 2:
            dv1 = max(math.dist(r["v1"], post[0]["v1"]) for r in post)
            dv2 = max(math.dist(r["v2"], post[0]["v2"]) for r in post)
            summary["post_break_dv1_max"] = dv1
            summary["post_break_dv2_max"] = dv2

    # NOTE: do NOT treat KE increase at break as pass criterion
    out_json = Path(__file__).with_name("case04A_orf1_short_result_summary.json")
    out_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))
    if not summary["broke_within_window"]:
        print("WINDOW_NO_BREAK: report only; do not conclude bond-break implementation fault")


if __name__ == "__main__":
    main()
