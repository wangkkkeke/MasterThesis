# -*- coding: utf-8 -*-
from pathlib import Path
import math
import json
import shutil

outdir = Path(
    r"D:\WK\毕业\Algorithm\20221021 团队版\2026-11-02-FemDem-团队版\out-case04A_two_particle_bond_break_orf1_short"
)
testdir = Path(
    r"D:\WK\毕业\Algorithm\20221021 团队版\scans\BPM_regular_feasibility\blackbox_minimal_tests"
)
dest = testdir / "out-case04A_two_particle_bond_break_orf1_short"
if dest.exists():
    shutil.rmtree(dest)
shutil.copytree(outdir, dest)


def parse_p(path):
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    meta = {"pts": [], "vel": []}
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
        if L.startswith("VECTORS velocity"):
            i += 1
            for _ in range(len(meta["pts"])):
                meta["vel"].append([float(x) for x in lines[i].split()])
                i += 1
            continue
        i += 1
    return meta


def parse_b(path):
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    meta = {"broken": [], "fn": []}
    i = 0
    while i < len(lines):
        L = lines[i]
        if L.startswith("STEP"):
            meta["step"] = int(lines[i + 1])
            i += 2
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


parts = sorted(outdir.glob("*dem-particles-*.vtk"), key=lambda p: int(p.stem.split("-")[-1]))
bonds = sorted(outdir.glob("*dem-bonds-*.vtk"), key=lambda p: int(p.stem.split("-")[-1]))
rows = []
for pf, bf in zip(parts, bonds):
    p = parse_p(pf)
    b = parse_b(bf)
    d = math.dist(p["pts"][0], p["pts"][1])
    rows.append(
        dict(
            step=p["step"],
            t=p["t"],
            dist=d,
            elong=d - 0.002,
            v_rel=p["vel"][1][0] - p["vel"][0][0],
            broken=b["broken"][0],
            fn=b["fn"][0],
            v1x=p["vel"][0][0],
            v2x=p["vel"][1][0],
        )
    )

imax = max(rows, key=lambda r: r["elong"])
ifnmax = max(rows, key=lambda r: abs(r["fn"]))
flip = next((r for r in rows if r["v_rel"] < 0), None)
print("max_elong", imax)
print("max_abs_fn", ifnmax)
print("first_vrel_negative", flip)
print("any_broken", any(r["broken"] == 1 for r in rows))
for r in rows[0::100]:
    print(
        "step=%d elong=%.3e vrel=%.5f fn=%.6e broken=%d"
        % (r["step"], r["elong"], r["v_rel"], r["fn"], r["broken"])
    )
print("last", rows[-1])

r = 0.001
kn = 1e6
sig_t = 1e5
for name, A in [("pi r^2", math.pi * r * r), ("pi (r/2)^2", math.pi * (r / 2) ** 2)]:
    dc = sig_t * A / kn
    print("cond", name, "delta_c", dc, "max_elong/delta_c", imax["elong"] / dc)

base = json.loads((testdir / "case04A_orf1_short_result_summary.json").read_text(encoding="utf-8"))
base["stretch_stats"] = {
    "max_elong_step": imax["step"],
    "max_elong": imax["elong"],
    "max_abs_fn_step": ifnmax["step"],
    "max_abs_fn": ifnmax["fn"],
    "first_vrel_negative_step": None if flip is None else flip["step"],
    "any_broken": False,
}
(testdir / "case04A_orf1_short_result_summary.json").write_text(
    json.dumps(base, indent=2), encoding="utf-8"
)
print("archived and updated summary")
