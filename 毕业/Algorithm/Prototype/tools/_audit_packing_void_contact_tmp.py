# -*- coding: utf-8 -*-
"""packing_void_contact_audit: baseline / V2 / V3 @ step0 (read-only)."""
from __future__ import annotations

import math
import importlib.util
from pathlib import Path

spec = importlib.util.spec_from_file_location(
    "pks", "tools/puredem_prebreak_strata_kinematics.py"
)
pks = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pks)

RD = 0.05
BAND = 0.0125
AX, AY = 0.50 * RD, 0.75 * RD
SH, Y0, Y1 = 0.25 * RD, 0.75 * RD, 0.98 * RD
GAP_TOL = 0.01
MOTION_FREE = 1
# overdense / hard-ring thresholds
OVERLAP_EPS = 1e-8  # d/(Ri+Rj) < 1 - this => overlap
HARD_NN = 1.0005  # nearly rigid contact if nn <= this
HARD_FRAC_WARN = 0.85  # if >85% particles have nn<=HARD_NN => hard ring risk

CASES = [
    ("baseline", "BR2_BPM_L3XBC_PUREDEM_Rbase_band025_s20260819u", "strip"),
    ("V2", "BR2_BPM_L3XBC_PUREDEM_patch_v2_brk_s20260819u", "v2"),
    ("V3", "BR2_BPM_L3XBC_PUREDEM_patch_v3_s20260819u", "v3"),
]
ROOT = Path("Result")
ZONES = ("CORE", "CM", "MP", "polar", "ALL")


def pct(xs, p):
    if not xs:
        return float("nan")
    s = sorted(xs)
    k = (len(s) - 1) * p
    i = int(math.floor(k))
    j = min(i + 1, len(s) - 1)
    w = k - i
    return s[i] * (1.0 - w) + s[j] * w


def mean(xs):
    return sum(xs) / len(xs) if xs else float("nan")


def in_strip(x, y):
    return abs(x) <= BAND + 1e-12 and x * x + y * y <= RD * RD + 1e-12


def in_ellipse(x, y):
    return (x / AX) ** 2 + (y / AY) ** 2 <= 1 + 1e-12


def in_stem(x, y):
    return abs(x) <= SH + 1e-12 and Y0 - 1e-12 <= abs(y) <= Y1 + 1e-12


def in_domain(x, y, mode):
    if mode == "strip":
        return in_strip(x, y)
    if mode == "v2":
        return in_ellipse(x, y) or in_stem(x, y)
    return in_ellipse(x, y)


def domain_area(mode):
    if mode == "strip":
        n, a, dy = 2000, 0.0, 2.0 * RD / 2000
        for i in range(n):
            y = -RD + (i + 0.5) * dy
            xw = math.sqrt(max(RD * RD - y * y, 0.0))
            a += min(BAND, xw) * 2.0 * dy
        return a
    if mode == "v3":
        return math.pi * AX * AY
    # v2: ellipse + stems outside
    a_ell = math.pi * AX * AY
    n = 800
    a_stem = 0.0
    dx, dy = 2.0 * SH / n, (Y1 - Y0) / n
    for ix in range(n):
        x = -SH + (ix + 0.5) * dx
        for iy in range(n):
            y = Y0 + (iy + 0.5) * dy
            if not in_ellipse(x, y):
                a_stem += dx * dy
            if not in_ellipse(x, -y):
                a_stem += dx * dy
    return a_ell + a_stem


def zone_tags(y):
    yf = abs(y) / RD
    tags = ["ALL"]
    if yf < 0.30:
        tags.append("CORE")
    if 0.25 <= yf < 0.35:
        tags.append("CM")
    if 0.75 <= yf < 0.85:
        tags.append("MP")
    if yf >= 0.80:
        tags.append("polar")
    return tags


def load_free(base, mode):
    pts, _, _, pd = pks.parse_vtk_unstructured(base / "vtk/Particle_step_000000.vtk")
    mm = [int(v) for v in pd.get("motion_mode", [0] * len(pts))]
    rad = [float(v) for v in pd.get("radius", [0.0] * len(pts))]
    sid = [int(v) for v in pd.get("sphere_id", range(len(pts)))]
    free = []
    for i in range(len(pts)):
        if mm[i] != MOTION_FREE:
            continue
        x, y = pts[i][0], pts[i][1]
        if not in_domain(x, y, mode):
            continue
        free.append(dict(sid=sid[i], x=x, y=y, R=rad[i], idx=i))
    Zff = {p["sid"]: 0 for p in free}
    b0 = base / "vtk/Bond_step_000000.vtk"
    if b0.is_file():
        _, cells, cd, _ = pks.parse_vtk_unstructured(b0)
        ptype = cd.get("bond_pair_type", [0] * len(cells))
        active = cd.get("bond_active", [1] * len(cells))
        fs = set(Zff)
        for k, ids in enumerate(cells):
            if int(ptype[k]) != 2 or int(active[k]) != 1 or len(ids) < 2:
                continue
            a, b = sid[ids[0]], sid[ids[1]]
            if a in fs and b in fs:
                Zff[a] += 1
                Zff[b] += 1
    for p in free:
        p["Zff"] = Zff[p["sid"]]
    return free


def neighbor_stats(free):
    n = len(free)
    n_overlap = 0
    for a in range(n):
        gaps, ratios = [], []
        z = 0
        pa = free[a]
        for b in range(n):
            if a == b:
                continue
            pb = free[b]
            d = math.hypot(pa["x"] - pb["x"], pa["y"] - pb["y"])
            sR = pa["R"] + pb["R"]
            if sR <= 1e-18:
                continue
            r = d / sR
            g = d - sR
            ratios.append(r)
            gaps.append(g)
            if d <= sR * (1.0 + GAP_TOL):
                z += 1
        ratios.sort()
        gaps.sort()
        pa["nn"] = ratios[0] if ratios else float("nan")
        pa["gap1"] = gaps[0] if gaps else float("nan")
        pa["gap2"] = gaps[1] if len(gaps) > 1 else float("nan")
        pa["Z"] = z
        if pa["nn"] == pa["nn"] and pa["nn"] < 1.0 - OVERLAP_EPS:
            n_overlap += 1
    return free, n_overlap


def void_grid(free, mode, ngrid=140):
    samples = []  # (vr, x, y)
    if mode == "strip":
        xs = [(-BAND + 2 * BAND * (i + 0.5) / ngrid) for i in range(ngrid)]
        ys = [(-RD + 2 * RD * (i + 0.5) / ngrid) for i in range(ngrid)]
    elif mode == "v3":
        xs = [(-AX + 2 * AX * (i + 0.5) / ngrid) for i in range(ngrid)]
        ys = [(-AY + 2 * AY * (i + 0.5) / ngrid) for i in range(ngrid)]
    else:
        xb, yb = max(AX, SH), Y1
        xs = [(-xb + 2 * xb * (i + 0.5) / ngrid) for i in range(ngrid)]
        ys = [(-yb + 2 * yb * (i + 0.5) / ngrid) for i in range(ngrid)]
    for x in xs:
        for y in ys:
            if not in_domain(x, y, mode) or x * x + y * y > RD * RD + 1e-12:
                continue
            vmin = 1e300
            for p in free:
                d = math.hypot(x - p["x"], y - p["y"]) - p["R"]
                if d < vmin:
                    vmin = d
            if vmin >= 0:
                samples.append((vmin, x, y))
    return samples


def f(x, fmt=".3e"):
    return "nan" if x != x else format(x, fmt)


def audit_case(label, dirname, mode):
    base = ROOT / dirname
    free = load_free(base, mode)
    free, n_ov = neighbor_stats(free)
    Rmean = mean([p["R"] for p in free])
    area = domain_area(mode)
    phi = sum(math.pi * p["R"] ** 2 for p in free) / area
    voids = void_grid(free, mode)
    vrs = [v[0] for v in voids]
    vmax, vxy = max(voids, key=lambda t: t[0])[0], max(voids, key=lambda t: t[0])[1:]
    hard_n = sum(1 for p in free if p["nn"] == p["nn"] and p["nn"] <= HARD_NN)
    hard_frac = hard_n / len(free) if free else float("nan")
    soft_n = sum(1 for p in free if p["nn"] == p["nn"] and p["nn"] > 1.01)

    print(f"\n{'='*72}")
    print(f"### {label}  N={len(free)}  Rmean={Rmean:.4e}  phi={phi:.4f}")
    print(
        f"  void_radius P50/P90/P95/P99/max = "
        f"{f(pct(vrs,0.5))}/{f(pct(vrs,0.9))}/{f(pct(vrs,0.95))}/"
        f"{f(pct(vrs,0.99))}/{f(vmax)}"
    )
    print(
        f"  void_max/Rmean={vmax/Rmean:.3f}  at (x/Rd,y/Rd)=({vxy[0]/RD:.3f},{vxy[1]/RD:.3f})"
    )
    print(
        f"  nn d/(Ri+Rj) P50/P90/P95/P99/min = "
        f"{f(pct([p['nn'] for p in free],0.5),'.6f')}/"
        f"{f(pct([p['nn'] for p in free],0.9),'.6f')}/"
        f"{f(pct([p['nn'] for p in free],0.95),'.6f')}/"
        f"{f(pct([p['nn'] for p in free],0.99),'.6f')}/"
        f"{f(min(p['nn'] for p in free),'.6f')}"
    )
    print(
        f"  gap1 P50/P95/max = {f(pct([p['gap1'] for p in free],0.5))}/"
        f"{f(pct([p['gap1'] for p in free],0.95))}/"
        f"{f(max(p['gap1'] for p in free))}"
    )
    print(
        f"  gap2 P50/P95/max = {f(pct([p['gap2'] for p in free],0.5))}/"
        f"{f(pct([p['gap2'] for p in free],0.95))}/"
        f"{f(max(p['gap2'] for p in free))}"
    )
    print(
        f"  Zgeom P50/mean/P10 = {pct([p['Z'] for p in free],0.5):.1f}/"
        f"{mean([p['Z'] for p in free]):.2f}/"
        f"{pct([p['Z'] for p in free],0.1):.1f}  "
        f"Zff mean={mean([p['Zff'] for p in free]):.2f}"
    )
    # density flags
    flags = []
    if n_ov > 0:
        flags.append(f"OVERLAP_n={n_ov}")
    if hard_frac >= HARD_FRAC_WARN:
        flags.append(f"HARD_CONTACT_frac={hard_frac:.2f}")
    if vmax / Rmean >= 1.4:
        flags.append(f"LARGE_VOID max/R={vmax/Rmean:.2f}")
    if soft_n / len(free) > 0.05:
        flags.append(f"LOOSE_nn>1.01_frac={soft_n/len(free):.2f}")
    print(
        f"  FLAGS: hard_nn<=1.0005 frac={hard_frac:.3f}  "
        f"overlap_n={n_ov}  loose_nn>1.01_n={soft_n}  "
        f"-> {flags if flags else ['OK_no_major_void_or_overdense']}"
    )

    print(
        f"  {'zone':5s} {'N':>4} {'phi~':>6} {'Z':>5} {'nnP50':>8} {'nnP95':>8} "
        f"{'gap1P95':>10} {'gap2P95':>10} {'vP95/R':>7} {'vmax/R':>7}"
    )
    zone_rows = {}
    for tag in ZONES:
        if tag == "ALL":
            sub = free
            zv = vrs
        else:
            sub = [p for p in free if tag in zone_tags(p["y"])]
            zv = [v[0] for v in voids if tag in zone_tags(v[2])]
        if not sub:
            print(f"  {tag:5s} {'—':>4}")
            continue
        # local phi proxy: particle area / (zone sample count * cell) skip — use N only
        zm = max(zv) if zv else float("nan")
        print(
            f"  {tag:5s} {len(sub):4d} {'—':>6} {mean([p['Z'] for p in sub]):5.2f} "
            f"{pct([p['nn'] for p in sub],0.5):8.6f} "
            f"{pct([p['nn'] for p in sub],0.95):8.6f} "
            f"{pct([p['gap1'] for p in sub],0.95):10.3e} "
            f"{pct([p['gap2'] for p in sub],0.95):10.3e} "
            f"{(pct(zv,0.95)/Rmean) if zv else float('nan'):7.3f} "
            f"{(zm/Rmean) if zm==zm else float('nan'):7.3f}"
        )
        zone_rows[tag] = dict(
            N=len(sub),
            Z=mean([p["Z"] for p in sub]),
            nnP95=pct([p["nn"] for p in sub], 0.95),
            gap1P95=pct([p["gap1"] for p in sub], 0.95),
            vmax_R=zm / Rmean if zm == zm else float("nan"),
            hard_frac=sum(1 for p in sub if p["nn"] <= HARD_NN) / len(sub),
        )
    return dict(
        label=label,
        N=len(free),
        phi=phi,
        Rmean=Rmean,
        vmax_R=vmax / Rmean,
        voidP95_R=pct(vrs, 0.95) / Rmean,
        hard_frac=hard_frac,
        overlap=n_ov,
        Z=mean([p["Z"] for p in free]),
        nn_min=min(p["nn"] for p in free),
        zones=zone_rows,
        flags=flags,
    )


print("PACKING_VOID_CONTACT_AUDIT | baseline / V2 / V3 | step0 FREE only")
print("hard-ring: frac(nn d/(Ri+Rj) <= 1.0005); void via local clearance grid")

rows = []
for label, dname, mode in CASES:
    if not (ROOT / dname / "vtk/Particle_step_000000.vtk").is_file():
        print(f"\n### {label} MISSING {dname}")
        continue
    rows.append(audit_case(label, dname, mode))

print(f"\n{'='*72}")
print("CROSS-CASE")
print(
    f"{'case':>9} {'N':>4} {'phi':>7} {'Z':>5} {'vmax/R':>7} {'vP95/R':>7} "
    f"{'hard%':>6} {'ovlp':>4} {'nn_min':>8}"
)
for r in rows:
    print(
        f"{r['label']:>9} {r['N']:4d} {r['phi']:7.4f} {r['Z']:5.2f} "
        f"{r['vmax_R']:7.3f} {r['voidP95_R']:7.3f} {100*r['hard_frac']:5.1f}% "
        f"{r['overlap']:4d} {r['nn_min']:8.6f}"
    )

print("\nVERDICT hints:")
for r in rows:
    void_ok = r["vmax_R"] < 1.4
    dense_ok = r["overlap"] == 0 and r["nn_min"] >= 1.0 - 1e-6
    # hard contact is expected in jammed packing; warn only if combined with polar void anomaly
    note = []
    if not void_ok:
        note.append("明显边界空洞")
    if r["overlap"] > 0:
        note.append("存在几何重叠")
    if r["hard_frac"] > 0.9 and r["voidP95_R"] < 0.3:
        note.append("全域过硬且内部无空隙余量")
    elif r["hard_frac"] > 0.85:
        note.append("近邻极紧(jam 常态)；未见异常重叠" if dense_ok else "近邻极紧")
    if not note:
        note.append("无明显空洞/过密异常")
    print(f"  {r['label']}: {'; '.join(note)}  flags={r['flags'] or ['none']}")
