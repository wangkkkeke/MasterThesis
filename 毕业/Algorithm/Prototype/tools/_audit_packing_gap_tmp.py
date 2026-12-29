# -*- coding: utf-8 -*-
"""Read-only packing gap / void audit: Rbase, Rfine, V2, V3 @ step0."""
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
GAP_TOL = 0.01  # contact if d <= (Ri+Rj)*(1+GAP_TOL)
MOTION_FREE = 1

CASES = [
    ("Rbase", "BR2_BPM_L3XBC_PUREDEM", "strip"),
    ("Rfine", "BR2_BPM_L3XBC_PUREDEM_Rfine_s20260819u", "strip"),
    ("V2", "BR2_BPM_L3XBC_PUREDEM_patch_v2_brk_s20260819u", "v2"),
    ("V3", "BR2_BPM_L3XBC_PUREDEM_patch_v3_s20260819u", "v3"),
]
ROOT = Path("Result")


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
    return abs(x) <= BAND + 1e-12 and (x * x + y * y) <= RD * RD + 1e-12


def in_ellipse(x, y):
    return (x / AX) ** 2 + (y / AY) ** 2 <= 1 + 1e-12


def in_stem(x, y):
    return abs(x) <= SH + 1e-12 and Y0 - 1e-12 <= abs(y) <= Y1 + 1e-12


def in_v2(x, y):
    return in_ellipse(x, y) or in_stem(x, y)


def in_domain(x, y, mode):
    if mode == "strip":
        return in_strip(x, y)
    if mode == "v2":
        return in_v2(x, y)
    if mode == "v3":
        return in_ellipse(x, y)
    return False


def domain_area(mode):
    """Analytic FREE-domain area (2D)."""
    if mode == "strip":
        # vertical band ∩ disk
        # 2 * integral_{-Rd}^{Rd} min(BAND, sqrt(Rd^2-y^2)) dy but band << Rd
        # for |y| < sqrt(Rd^2-BAND^2): width=2*BAND; near poles cap shrinks
        yb = math.sqrt(max(RD * RD - BAND * BAND, 0.0))
        a = 2.0 * BAND * 2.0 * yb
        # two circular caps beyond |y|>yb: sector - triangle each side
        # easier: numerical for strip
        n = 2000
        a = 0.0
        dy = 2.0 * RD / n
        for i in range(n):
            y = -RD + (i + 0.5) * dy
            xw = math.sqrt(max(RD * RD - y * y, 0.0))
            w = min(BAND, xw) * 2.0
            a += w * dy
        return a
    if mode == "v3":
        return math.pi * AX * AY
    if mode == "v2":
        # ellipse + two stems minus overlap (stem∩ellipse)
        a_ell = math.pi * AX * AY
        # stem rectangles outside ellipse: approximate by sampling
        n = 800
        a_stem = 0.0
        dx = 2.0 * SH / n
        dy = (Y1 - Y0) / n
        for ix in range(n):
            x = -SH + (ix + 0.5) * dx
            for iy in range(n):
                y = Y0 + (iy + 0.5) * dy
                if not in_ellipse(x, y):
                    a_stem += dx * dy
                if not in_ellipse(x, -y):
                    a_stem += dx * dy
        return a_ell + a_stem
    return float("nan")


def zone_of(y):
    yf = abs(y) / RD
    tags = []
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
    p0 = base / "vtk" / "Particle_step_000000.vtk"
    b0 = base / "vtk" / "Bond_step_000000.vtk"
    pts, _, _, pd = pks.parse_vtk_unstructured(p0)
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
        free.append(dict(i=i, sid=sid[i], x=x, y=y, R=rad[i]))
    # FF coordination from bonds if available
    Zff = {p["sid"]: 0 for p in free}
    if b0.is_file():
        _, cells, cd, _ = pks.parse_vtk_unstructured(b0)
        ptype = cd.get("bond_pair_type", [0] * len(cells))
        active = cd.get("bond_active", [1] * len(cells))
        free_set = set(Zff.keys())
        for k, ids in enumerate(cells):
            if int(ptype[k]) != 2 or int(active[k]) != 1 or len(ids) < 2:
                continue
            si, sj = sid[ids[0]], sid[ids[1]]
            if si in free_set and sj in free_set:
                Zff[si] += 1
                Zff[sj] += 1
    for p in free:
        p["Zff"] = Zff.get(p["sid"], 0)
    return free


def neighbor_stats(free):
    n = len(free)
    for a in range(n):
        gaps = []
        ds = []
        z_geom = 0
        pa = free[a]
        for b in range(n):
            if a == b:
                continue
            pb = free[b]
            d = math.hypot(pa["x"] - pb["x"], pa["y"] - pb["y"])
            sumR = pa["R"] + pb["R"]
            if sumR <= 1e-18:
                continue
            gap = d - sumR
            gaps.append(gap)
            ds.append(d / sumR)
            if d <= sumR * (1.0 + GAP_TOL):
                z_geom += 1
        gaps.sort()
        ds.sort()
        pa["nn_d_over_sumR"] = ds[0] if ds else float("nan")
        pa["gap1"] = gaps[0] if gaps else float("nan")
        pa["gap2"] = gaps[1] if len(gaps) > 1 else float("nan")
        pa["Zgeom"] = z_geom
    return free


def void_sample(free, mode, ngrid=120):
    """Grid sample void radius = min_i (dist_to_center_i - R_i)."""
    voids = []  # (vr, x, y)
    max_v = -1.0
    max_xy = (0.0, 0.0)
    if mode == "strip":
        xs = [(-BAND + 2 * BAND * (i + 0.5) / ngrid) for i in range(ngrid)]
        ys = [(-RD + 2 * RD * (i + 0.5) / ngrid) for i in range(ngrid)]
    elif mode == "v3":
        xs = [(-AX + 2 * AX * (i + 0.5) / ngrid) for i in range(ngrid)]
        ys = [(-AY + 2 * AY * (i + 0.5) / ngrid) for i in range(ngrid)]
    else:
        xs = [(-max(AX, SH) + 2 * max(AX, SH) * (i + 0.5) / ngrid) for i in range(ngrid)]
        ys = [(-Y1 + 2 * Y1 * (i + 0.5) / ngrid) for i in range(ngrid)]
    for x in xs:
        for y in ys:
            if not in_domain(x, y, mode):
                continue
            if x * x + y * y > RD * RD + 1e-12:
                continue
            vmin = 1e300
            for p in free:
                d = math.hypot(x - p["x"], y - p["y"]) - p["R"]
                if d < vmin:
                    vmin = d
            if vmin < 0:
                continue
            voids.append((vmin, x, y))
            if vmin > max_v:
                max_v = vmin
                max_xy = (x, y)
    return voids, max_v, max_xy


def zone_subset(free, tag):
    return [p for p in free if tag in zone_of(p["y"])]


def summarize(free, mode, label):
    Rmean = mean([p["R"] for p in free])
    area = domain_area(mode)
    phi = sum(math.pi * p["R"] ** 2 for p in free) / area if area > 0 else float("nan")
    voids, vmax, vxy = void_sample(free, mode)
    vrs = [v[0] for v in voids]
    print(f"\n### {label}  mode={mode}  N_free={len(free)}  Rmean={Rmean:.4e}")
    print(
        f"  GLOBAL phi={phi:.4f}  area={area:.4e}  "
        f"void_max={vmax:.4e}  void_max/Rmean={vmax/Rmean:.3f}  "
        f"at (x/Rd,y/Rd)=({vxy[0]/RD:.3f},{vxy[1]/RD:.3f})"
    )
    print(
        f"  void P50/P90/P95/P99 = "
        f"{pct(vrs,0.5):.3e}/{pct(vrs,0.9):.3e}/"
        f"{pct(vrs,0.95):.3e}/{pct(vrs,0.99):.3e}"
    )
    print(
        f"  nn d/(Ri+Rj) P50/P95/P99 = "
        f"{pct([p['nn_d_over_sumR'] for p in free],0.5):.4f}/"
        f"{pct([p['nn_d_over_sumR'] for p in free],0.95):.4f}/"
        f"{pct([p['nn_d_over_sumR'] for p in free],0.99):.4f}"
    )
    print(
        f"  gap1 P50/P95 = {pct([p['gap1'] for p in free],0.5):.3e}/"
        f"{pct([p['gap1'] for p in free],0.95):.3e}  "
        f"gap2 P50/P95 = {pct([p['gap2'] for p in free],0.5):.3e}/"
        f"{pct([p['gap2'] for p in free],0.95):.3e}"
    )
    print(
        f"  Zgeom P50/mean = {pct([p['Zgeom'] for p in free],0.5):.1f}/"
        f"{mean([p['Zgeom'] for p in free]):.2f}  "
        f"Zff P50/mean = {pct([p['Zff'] for p in free],0.5):.1f}/"
        f"{mean([p['Zff'] for p in free]):.2f}"
    )
    print("  ZONE (void_max/Rmean, voidP95/Rmean, gap1 P95, nnP95, Zgeom, N):")
    for tag in ("CORE", "CM", "MP", "polar"):
        sub = zone_subset(free, tag)
        zv = [v[0] for v in voids if tag in zone_of(v[2])]
        if not sub and not zv:
            print(f"    {tag:5s} N=0")
            continue
        vmax_z = max(zv) if zv else float("nan")
        print(
            f"    {tag:5s} N={len(sub):3d}  "
            f"void_max/R={vmax_z/Rmean if Rmean and vmax_z==vmax_z else float('nan'):.3f}  "
            f"voidP95/R={pct(zv,0.95)/Rmean if Rmean and zv else float('nan'):.3f}  "
            f"gap1_P95={pct([p['gap1'] for p in sub],0.95):.3e}  "
            f"nnP95={pct([p['nn_d_over_sumR'] for p in sub],0.95):.4f}  "
            f"Zgeom={mean([p['Zgeom'] for p in sub]):.2f}"
        )
    return dict(
        label=label,
        N=len(free),
        Rmean=Rmean,
        phi=phi,
        vmax=vmax,
        vmax_over_R=vmax / Rmean if Rmean > 0 else float("nan"),
        vxy=vxy,
        void_p95=pct(vrs, 0.95),
        void_p99=pct(vrs, 0.99),
        nn_p95=pct([p["nn_d_over_sumR"] for p in free], 0.95),
        gap1_p95=pct([p["gap1"] for p in free], 0.95),
        Zgeom_mean=mean([p["Zgeom"] for p in free]),
    )


print("=" * 72)
print("PACKING GAP AUDIT | step0 FREE | Rbase / Rfine / V2 / V3")
print("=" * 72)

rows = []
for label, dirname, mode in CASES:
    base = ROOT / dirname
    if not (base / "vtk" / "Particle_step_000000.vtk").is_file():
        print(f"\n### {label} MISSING {dirname}")
        continue
    free = load_free(base, mode)
    free = neighbor_stats(free)
    rows.append(summarize(free, mode, label))

print("\n" + "=" * 72)
print("SUMMARY (key: void_max / Rmean)")
print(f"{'case':>6} {'N':>5} {'Rmean':>10} {'phi':>7} {'void_max/R':>11} {'voidP95/R':>10} {'nnP95':>7} {'Zgeom':>6}")
for r in rows:
    print(
        f"{r['label']:>6} {r['N']:5d} {r['Rmean']:.3e} {r['phi']:7.4f} "
        f"{r['vmax_over_R']:11.3f} {r['void_p95']/r['Rmean']:10.3f} "
        f"{r['nn_p95']:7.4f} {r['Zgeom_mean']:6.2f}"
    )
