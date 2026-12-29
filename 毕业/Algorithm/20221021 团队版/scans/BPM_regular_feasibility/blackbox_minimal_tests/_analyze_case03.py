# -*- coding: utf-8 -*-
from pathlib import Path
import math, json, shutil

exedir = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\2026-11-02-FemDem-团队版")
outdir = exedir / "out-case03_two_particle_contact_v2"
testdir = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\scans\BPM_regular_feasibility\blackbox_minimal_tests")
dest = testdir / "out-case03_two_particle_contact_v2"
if dest.exists():
    shutil.rmtree(dest)
shutil.copytree(outdir, dest)

parts = sorted(outdir.glob("*dem-particles-*.vtk"), key=lambda p: int(p.stem.split("-")[-1]))
bonds = list(outdir.glob("*dem-bonds*"))
print("n_part", len(parts), "n_bonds_files", len(bonds))
print("steps", int(parts[0].stem.split("-")[-1]), "...", int(parts[-1].stem.split("-")[-1]))
print("z-time-step:", (outdir / "z-time-step.dat").read_text(encoding="utf-8", errors="ignore").strip())


def parse(path):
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


r = 0.001
rows = []
for f in parts:
    m = parse(f)
    m1, m2 = m["mass"]
    v1, v2 = m["vel"]
    x1, x2 = m["pts"]
    dist = math.dist(x1, x2)
    gap = dist - 2 * r
    px = m1 * v1[0] + m2 * v2[0]
    py = m1 * v1[1] + m2 * v2[1]
    pz = m1 * v1[2] + m2 * v2[2]
    ke = 0.5 * m1 * sum(a * a for a in v1) + 0.5 * m2 * sum(a * a for a in v2)
    rows.append(
        dict(step=m["step"], t=m["t"], dist=dist, gap=gap, v1=v1, v2=v2, px=px, py=py, pz=pz, ke=ke, x1=x1, x2=x2)
    )

first_touch = None
for r0 in rows:
    if r0["gap"] <= 0:
        first_touch = r0
        break
min_gap = min(rows, key=lambda rr: rr["gap"])
px0 = rows[0]["px"]
dpx_max = max(abs(rr["px"] - px0) for rr in rows)

near = [rr for rr in rows if 9000 <= rr["step"] <= 12000]
print("--- around theory contact ---")
for r0 in near[::2]:
    print(
        "step=%d t=%.6g gap=%.6g v1x=%.6g v2x=%.6g px=%.6g ke=%.6g"
        % (r0["step"], r0["t"], r0["gap"], r0["v1"][0], r0["v2"][0], r0["px"], r0["ke"])
    )

print("first", {k: rows[0][k] for k in ["step", "t", "gap", "v1", "v2", "px", "ke"]})
print("last", {k: rows[-1][k] for k in ["step", "t", "gap", "v1", "v2", "px", "ke"]})
print("min_gap_frame", {k: min_gap[k] for k in ["step", "t", "gap", "v1", "v2", "px", "ke"]})
print(
    "first_touch",
    None if first_touch is None else {k: first_touch[k] for k in ["step", "t", "gap", "v1", "v2"]},
)
print("dpx_max", dpx_max, "px0", px0)
print("dpy_max", max(abs(rr["py"]) for rr in rows), "dpz_max", max(abs(rr["pz"]) for rr in rows))

sep = None
if first_touch:
    seen_overlap = False
    for r0 in rows:
        if r0["step"] < first_touch["step"]:
            continue
        if r0["gap"] <= 0:
            seen_overlap = True
        elif seen_overlap and r0["gap"] > 0:
            sep = r0
            break
print(
    "first_separate_after_contact",
    None if sep is None else {k: sep[k] for k in ["step", "t", "gap", "v1", "v2", "px", "ke"]},
)

if sep:
    post = [rr for rr in rows if rr["step"] >= sep["step"]]
    dv1 = max(math.dist(rr["v1"], post[0]["v1"]) for rr in post)
    dv2 = max(math.dist(rr["v2"], post[0]["v2"]) for rr in post)
    print("post_sep_dv1_max", dv1, "post_sep_dv2_max", dv2, "n_post", len(post))

# velocity exchange / rebound signature
# find frame of max |v1x decrease from +0.5|
idx_min_gap = rows.index(min_gap)
print("CONTACT_overlap_observed", first_touch is not None)
print("MOMENTUM_px_abs_max_change", dpx_max)
print("min_gap", min_gap["gap"])

# KE drop
ke0 = rows[0]["ke"]
ke_min = min(rr["ke"] for rr in rows)
print("ke0", ke0, "ke_min", ke_min, "ke_last", rows[-1]["ke"])

out = {
    "n_frames": len(rows),
    "n_bonds_files": len(bonds),
    "px0": px0,
    "dpx_max": dpx_max,
    "min_gap_step": min_gap["step"],
    "min_gap": min_gap["gap"],
    "first_touch_step": None if first_touch is None else first_touch["step"],
    "sep_step": None if sep is None else sep["step"],
    "ke0": ke0,
    "ke_min": ke_min,
    "ke_last": rows[-1]["ke"],
    "first_v1": rows[0]["v1"],
    "first_v2": rows[0]["v2"],
    "last_v1": rows[-1]["v1"],
    "last_v2": rows[-1]["v2"],
    "min_gap_v1": min_gap["v1"],
    "min_gap_v2": min_gap["v2"],
}
(testdir / "case03_v2_result_summary.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
print("wrote summary")
