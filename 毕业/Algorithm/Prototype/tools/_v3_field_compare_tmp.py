# -*- coding: utf-8 -*-
"""V3 vs strip025 FIELD_AUDIT fair-domain compare (|y|<=0.75Rd)."""
from __future__ import annotations

import csv
import math
import importlib.util
from collections import defaultdict
from pathlib import Path

spec = importlib.util.spec_from_file_location(
    "pks", "tools/puredem_prebreak_strata_kinematics.py"
)
pks = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pks)

RD = 0.05
FT = 500.0
FF = 2
AX, AY = 0.50 * RD, 0.75 * RD
BAND = 0.0125
FAIR_YF = 0.75
SEEDS = [20260819, 20260820, 20260821, 20260822, 20260823]
ROOT = Path("Result")

Y_BINS = [
    ("y00_20", 0.00, 0.20),
    ("y20_40", 0.20, 0.40),
    ("y40_60", 0.40, 0.60),
    ("y60_75", 0.60, 0.751),  # fair outer
]
CORE_BINS = ("y00_20", "y20_40")
OUTER_BINS = ("y60_75",)


def pct(xs, p):
    if not xs:
        return float("nan")
    s = sorted(xs)
    k = (len(s) - 1) * p
    i = int(math.floor(k))
    j = min(i + 1, len(s) - 1)
    w = k - i
    return s[i] * (1.0 - w) + s[j] * w


def bin_name(yf):
    for n, lo, hi in Y_BINS:
        if lo <= yf < hi:
            return n
    return None


def in_ell(x, y):
    return (x / AX) ** 2 + (y / AY) ** 2 <= 1 + 1e-12


def hondros_flat(y):
    R, tck = RD, 0.005
    return max(1.0 / (math.pi * R * tck), 0.0)


def theory_flat():
    bags = defaultdict(list)
    for i in range(401):
        y = -0.95 * RD + 1.90 * RD * i / 400
        yf = abs(y) / RD
        if yf > FAIR_YF + 1e-12:
            continue
        bn = bin_name(yf)
        if bn:
            bags[bn].append(hondros_flat(y))
    raw = {k: sum(v) / len(v) for k, v in bags.items()}
    mx = max(raw.values()) if raw else 1.0
    return {k: v / mx for k, v in raw.items()}


def load_audit_step(base: Path):
    p = base / "report" / "puredem_field_audit.csv"
    if p.is_file():
        with open(p, encoding="utf-8") as f:
            return int(float(list(csv.DictReader(f))[0]["step"]))
    return None


def load_ff_fair(bond_vtk: Path, mode: str):
    pts, cells, cd, _ = pks.parse_vtk_unstructured(bond_vtk)
    ptype = cd.get("bond_pair_type", [0] * len(cells))
    active = cd.get("bond_active", [1] * len(cells))
    fns = cd.get("bond_fn", [0.0] * len(cells))
    out = []
    for k, ids in enumerate(cells):
        if int(ptype[k]) != FF or int(active[k]) != 1 or len(ids) < 2:
            continue
        x0, y0, _ = pts[ids[0]]
        x1, y1, _ = pts[ids[1]]
        mx, my = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
        yf = abs(my) / RD
        if yf > FAIR_YF + 1e-12:
            continue
        if mode == "strip" and abs(mx) > BAND + 1e-12:
            continue
        if mode == "v3" and not in_ell(mx, my):
            continue
        fn = float(fns[k])
        if fn <= 0:
            continue
        bn = bin_name(yf)
        if not bn:
            continue
        out.append(dict(yf=yf, bn=bn, ratio=fn / FT, top=my >= 0.0))
    return out


def field_metrics(bonds, th):
    p95 = {n: pct([b["ratio"] for b in bonds if b["bn"] == n], 0.95) for n, _, _ in Y_BINS}
    vals = [v for v in p95.values() if v == v]
    mx = max(vals) if vals else 1.0
    udem = {k: (v / mx if v == v else float("nan")) for k, v in p95.items()}
    core = max((p95[k] for k in CORE_BINS if p95[k] == p95[k]), default=float("nan"))
    outer = max((p95[k] for k in OUTER_BINS if p95[k] == p95[k]), default=float("nan"))
    R_co = core / outer if outer == outer and outer > 1e-12 else float("nan")
    c = [udem[k] for k in CORE_BINS if udem[k] == udem[k]]
    o = [udem[k] for k in OUTER_BINS if udem[k] == udem[k]]
    grad = sum(o) / len(o) - sum(c) / len(c) if c and o else float("nan")
    errs = []
    for n, _, _ in Y_BINS:
        u, t = udem.get(n, float("nan")), th.get(n, float("nan"))
        if u == u and t == t:
            errs.append(abs(u - t) / max(abs(t), 1e-3))
    E_flat = sum(errs) / len(errs) if errs else float("nan")
    top = [b for b in bonds if b["top"]]
    bot = [b for b in bonds if not b["top"]]
    mir = []
    for n, _, _ in Y_BINS:
        a = pct([b["ratio"] for b in top if b["bn"] == n], 0.95)
        b = pct([b["ratio"] for b in bot if b["bn"] == n], 0.95)
        if a == a and b == b:
            m = 0.5 * (a + b)
            if m > 1e-12:
                mir.append(abs(a - b) / m)
    mirror = sum(mir) / len(mir) if mir else float("nan")
    return dict(n=len(bonds), R_co=R_co, E_flat=E_flat, grad=grad, mirror=mirror, p95=p95)


def solve_grad(pts_du):
    if len(pts_du) < 3:
        return float("nan")
    sxx = sxy = syy = 0.0
    by_x = by_y = 0.0
    for dx, dy, dux, duy in pts_du:
        sxx += dx * dx
        sxy += dx * dy
        syy += dy * dy
        by_x += dx * duy
        by_y += dy * duy
    det = sxx * syy - sxy * sxy
    if abs(det) < 1e-30:
        return float("nan")
    duy_dy = (sxx * by_y - sxy * by_x) / det
    return duy_dy


def polar_U_stats(base: Path, step: int, mode: str):
    p0 = base / "vtk" / "Particle_step_000000.vtk"
    pp = base / "vtk" / f"Particle_step_{step:06d}.vtk"
    if not p0.is_file() or not pp.is_file():
        return None
    Umap = pks.load_particle_U(p0, pp)
    pts0, _, _, pd0 = pks.parse_vtk_unstructured(p0)
    mm = [int(v) for v in pd0.get("motion_mode", [0] * len(pts0))]
    sid = [int(v) for v in pd0.get("sphere_id", range(len(pts0)))]
    rad = [float(v) for v in pd0.get("radius", [0.0] * len(pts0))]
    # FREE graph for grads among FREE; also track PROXY polar
    parts = []
    for i, s in enumerate(sid):
        if s not in Umap:
            continue
        x, y = pts0[i][0], pts0[i][1]
        u = Umap[s]
        yf = abs(y) / RD
        parts.append(
            dict(
                sid=s,
                x=x,
                y=y,
                yf=yf,
                U=math.hypot(u["ux"], u["uy"]),
                Uy=abs(u["uy"]),
                ux=u["ux"],
                uy=u["uy"],
                free=(mm[i] == 1),
                R=rad[i],
            )
        )
    pmap = {p["sid"]: p for p in parts}
    # approx neighbors: spatial within 4R among polar particles
    polar = [p for p in parts if p["yf"] >= 0.80]
    for p in polar:
        nbs = []
        for q in polar:
            if q["sid"] == p["sid"]:
                continue
            dx, dy = q["x"] - p["x"], q["y"] - p["y"]
            if math.hypot(dx, dy) <= 4.0 * max(p["R"], 1e-6):
                nbs.append((dx, dy, q["ux"] - p["ux"], q["uy"] - p["uy"]))
        p["duy_dy"] = solve_grad(nbs)
    return dict(
        n_polar=len(polar),
        n_polar_free=sum(1 for p in polar if p["free"]),
        n_polar_proxy=sum(1 for p in polar if not p["free"]),
        U95=pct([p["U"] for p in polar], 0.95),
        Uy95=pct([p["Uy"] for p in polar], 0.95),
        g95=pct([abs(p["duy_dy"]) for p in polar if p["duy_dy"] == p["duy_dy"]], 0.95),
    )


def plate_gate(base: Path):
    """Check DEM plate contacts vs FEM; FREE-plate should be 0 for V3."""
    summary = base / "monitor" / "plate_contact_summary.csv"
    pairs = base / "monitor" / "plate_contact_pairs.csv"
    out = dict(dem_max=0, fem_max=0, dem_rows=0, fem_rows=0, free_near_plate=0)
    if summary.is_file():
        with open(summary, encoding="utf-8") as f:
            rows = list(csv.DictReader(f))
        for r in rows:
            # try common column names
            for k, v in r.items():
                lk = k.lower()
                if "dem" in lk and ("contact" in lk or "n_" in lk or lk.endswith("dem")):
                    try:
                        out["dem_max"] = max(out["dem_max"], int(float(v)))
                    except Exception:
                        pass
                if "fem" in lk and ("contact" in lk or "n_" in lk or lk.endswith("fem")):
                    try:
                        out["fem_max"] = max(out["fem_max"], int(float(v)))
                    except Exception:
                        pass
    if pairs.is_file():
        with open(pairs, encoding="utf-8") as f:
            for r in csv.DictReader(f):
                kind = r.get("kind", "")
                try:
                    k = int(float(kind))
                except Exception:
                    k = -1
                if k == 1:
                    out["dem_rows"] += 1
                elif k == 0:
                    out["fem_rows"] += 1
    # FREE near plate at step0
    p0 = base / "vtk" / "Particle_step_000000.vtk"
    if p0.is_file():
        pts, _, _, pd = pks.parse_vtk_unstructured(p0)
        mm = [int(v) for v in pd.get("motion_mode", [0] * len(pts))]
        rad = [float(v) for v in pd.get("radius", [0.0] * len(pts))]
        for i in range(len(pts)):
            if mm[i] != 1:
                continue
            x, y = pts[i][0], pts[i][1]
            r = math.hypot(x, y)
            gap = RD - (r + rad[i])
            if gap < 2.0 * rad[i] and abs(y) / RD >= 0.85:
                out["free_near_plate"] += 1
    return out


def dirname(tag, seed):
    if tag == "strip":
        return f"BR2_BPM_L3XBC_PUREDEM_Rbase_band025_s{seed}u"
    return f"BR2_BPM_L3XBC_PUREDEM_patch_v3_s{seed}u"


def fnum(x, fmt=".3f"):
    if x != x:
        return "nan"
    return format(x, fmt)


th = theory_flat()
print("=" * 78)
print("V3 FIELD_AUDIT vs strip025 | fair domain |y|/Rd <= 0.75")
print("=" * 78)

rows = []
for seed in SEEDS:
    print(f"\n### seed {seed}")
    pair = {}
    for tag, mode in [("strip", "strip"), ("v3", "v3")]:
        base = ROOT / dirname(tag, seed)
        step = load_audit_step(base)
        if step is None and tag == "strip":
            # strip fracture dump: use first_break_pre step from break csv
            br = base / "monitor" / "ff_break_at_time.csv"
            if br.is_file():
                step = int(float(list(csv.DictReader(open(br, encoding="utf-8")))[0]["step"]))
        if step is None:
            print(f"  [{tag}] MISSING audit step")
            continue
        bp = base / "vtk" / f"Bond_step_{step:06d}.vtk"
        if not bp.is_file():
            # nearest available <= step
            avail = pks.list_bond_steps(base / "vtk")
            cands = [s for s in avail if s <= step]
            if not cands:
                print(f"  [{tag}] NO VTK step={step}")
                continue
            step = max(cands)
            bp = base / "vtk" / f"Bond_step_{step:06d}.vtk"
        bonds = load_ff_fair(bp, mode)
        m = field_metrics(bonds, th)
        m["step"] = step
        m["tag"] = tag
        m["seed"] = seed
        pair[tag] = m
        print(
            f"  [{tag}] step={step} nFF+={m['n']} "
            f"R_co={fnum(m['R_co'])} E_flat={fnum(m['E_flat'])} "
            f"grad={fnum(m['grad'])} mir={fnum(m['mirror'])}"
        )
        if tag == "v3":
            pu = polar_U_stats(base, step, mode)
            pg = plate_gate(base)
            m["polar"] = pu
            m["plate"] = pg
            if pu:
                print(
                    f"         polar n={pu['n_polar']} free={pu['n_polar_free']} "
                    f"proxy={pu['n_polar_proxy']} "
                    f"|U|P95={fnum(pu['U95'],'.3e')} |Uy|P95={fnum(pu['Uy95'],'.3e')} "
                    f"|dUy/dy|P95={fnum(pu['g95'],'.3e')}"
                )
            print(
                f"         plate dem_rows={pg['dem_rows']} fem_rows={pg['fem_rows']} "
                f"free_near_plate={pg['free_near_plate']}"
            )
    if "strip" in pair and "v3" in pair:
        s, v = pair["strip"], pair["v3"]
        d = dict(
            seed=seed,
            dR=v["R_co"] - s["R_co"],
            dE=v["E_flat"] - s["E_flat"],
            dg=v["grad"] - s["grad"],
            dm=v["mirror"] - s["mirror"],
            polar=v.get("polar"),
            plate=v.get("plate"),
            strip=s,
            v3=v,
        )
        rows.append(d)
        print(
            f"  delta: dR={d['dR']:+.3f} dE={d['dE']:+.3f} "
            f"dg={d['dg']:+.3f} dm={d['dm']:+.3f}"
        )

print("\n" + "=" * 78)
print("CROSS-SEED DIRECTION GATES (V3 vs strip025, fair |y|<=0.75)")
print(f"{'seed':>10} {'dR':>7} {'dE':>7} {'dg':>7} {'dm':>7} {'gates':>12}")
nR = nE = ng = nm = 0
for d in rows:
    gR = d["dR"] > 0
    gE = d["dE"] < 0
    gg = d["dg"] < 0
    gm = d["dm"] < 0
    nR += int(gR)
    nE += int(gE)
    ng += int(gg)
    nm += int(gm)
    flags = "".join(
        [
            "R" if gR else "-",
            "E" if gE else "-",
            "g" if gg else "-",
            "m" if gm else "-",
        ]
    )
    print(
        f"{d['seed']:10d} {d['dR']:+7.3f} {d['dE']:+7.3f} "
        f"{d['dg']:+7.3f} {d['dm']:+7.3f} {flags:>12}"
    )

print(f"\ndirection counts: dR>0 {nR}/5  dE<0 {nE}/5  dg<0 {ng}/5  dm<0 {nm}/5")
# PASS rule from V2: >=3/5 seeds with >=3 of 4 gates improved
seed_pass = 0
for d in rows:
    hits = int(d["dR"] > 0) + int(d["dE"] < 0) + int(d["dg"] < 0) + int(d["dm"] < 0)
    if hits >= 3:
        seed_pass += 1
print(f"seed-level (>=3/4 gates): {seed_pass}/5")
print(f"FIELD GATE: {'PASS' if seed_pass >= 3 and nR >= 3 and nE >= 3 else 'FAIL'} "
      f"(need seed_pass>=3 and dR>0>=3 and dE<0>=3)")

print("\nPolar U (V3) + plate FREE gate:")
for d in rows:
    pu, pg = d.get("polar"), d.get("plate")
    if not pu or not pg:
        continue
    free_plate_ok = pg["dem_rows"] == 0 and pg["free_near_plate"] == 0
    print(
        f"  {d['seed']}: |U|P95={fnum(pu['U95'],'.3e')} |Uy|P95={fnum(pu['Uy95'],'.3e')} "
        f"|dUy/dy|P95={fnum(pu['g95'],'.3e')} polar_free={pu['n_polar_free']} "
        f"dem_plate_rows={pg['dem_rows']} FREE-plate_OK={free_plate_ok}"
    )
