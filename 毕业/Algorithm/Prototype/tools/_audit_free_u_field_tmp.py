# -*- coding: utf-8 -*-
"""Read-only FREE particle displacement-field audit at first_break_pre."""
from __future__ import annotations

import csv
import math
import importlib.util
from collections import defaultdict, Counter
from pathlib import Path

spec = importlib.util.spec_from_file_location(
    "pks", "tools/puredem_prebreak_strata_kinematics.py"
)
pks = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pks)

RD = 0.05
FF = 2
AX, AY = 0.50 * RD, 0.75 * RD
SH, Y0, Y1 = 0.25 * RD, 0.75 * RD, 0.98 * RD
BAND = 0.0125
SEEDS = [20260819, 20260820, 20260821, 20260822, 20260823]
DB_BINS = [
    ("0.00-0.10", 0.00, 0.10),
    ("0.10-0.20", 0.10, 0.20),
    ("0.20-0.40", 0.20, 0.40),
    ("0.40-0.60", 0.40, 0.60),
    ("0.60+", 0.60, 1.50),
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


def fnum(x, fmt=".3e"):
    if x != x:
        return "nan"
    return format(x, fmt)


def db_name(db):
    for n, lo, hi in DB_BINS:
        if lo <= db < hi:
            return n
    return DB_BINS[-1][0]


def zone_name(yf):
    if yf >= 0.80:
        return "polar"
    if yf >= 0.60:
        return "shoulder"
    if yf < 0.30:
        return "core"
    return "mid"


def in_ellipse(x, y):
    return (x / AX) ** 2 + (y / AY) ** 2 <= 1.0 + 1e-12


def in_stem(x, y):
    return abs(x) <= SH + 1e-12 and Y0 - 1e-12 <= abs(y) <= Y1 + 1e-12


def in_v2(x, y):
    return in_ellipse(x, y) or in_stem(x, y)


def in_strip(x, y):
    return abs(x) <= BAND + 1e-12


def dist_plate(y):
    return RD - abs(y)


def dist_strip_edge(x):
    return BAND - abs(x)


def dist_ellipse_edge(x, y):
    rho = math.sqrt((x / AX) ** 2 + (y / AY) ** 2)
    r = math.hypot(x, y)
    if rho < 1e-12:
        return min(AX, AY)
    # radial gap along same angle (approx Euclidean)
    return abs(1.0 - rho) * (r / rho)


def dist_stem_edge(x, y):
    # distance to stem rectangle boundary (inside -> positive)
    dx = SH - abs(x)
    dy0 = abs(y) - Y0
    dy1 = Y1 - abs(y)
    return min(dx, dy0, dy1)


def dist_v2_edge(x, y):
    """Positive inside union; smaller => closer to free edge of ellipse+stem."""
    cands = []
    if in_ellipse(x, y):
        cands.append(dist_ellipse_edge(x, y))
    if in_stem(x, y):
        cands.append(dist_stem_edge(x, y))
    if not cands:
        return 0.0
    return min(cands)


def in_interface(x, y):
    """Ellipse–stem junction band."""
    yf = abs(y) / RD
    return 0.70 <= yf <= 0.80 and abs(x) <= SH + 0.05 * RD


def solve_grad(pts_du):
    """Least-squares affine: dU = gx*dx + gy*dy. pts_du: list of (dx,dy,dUx,dUy)."""
    if len(pts_du) < 3:
        return (float("nan"),) * 4
    # normal equations 2x2 for Ux and Uy separately
    sxx = sxy = syy = 0.0
    bx_x = bx_y = by_x = by_y = 0.0
    for dx, dy, dux, duy in pts_du:
        sxx += dx * dx
        sxy += dx * dy
        syy += dy * dy
        bx_x += dx * dux
        bx_y += dy * dux
        by_x += dx * duy
        by_y += dy * duy
    det = sxx * syy - sxy * sxy
    if abs(det) < 1e-30:
        return (float("nan"),) * 4
    dux_dx = (syy * bx_x - sxy * bx_y) / det
    dux_dy = (sxx * bx_y - sxy * bx_x) / det
    duy_dx = (syy * by_x - sxy * by_y) / det
    duy_dy = (sxx * by_y - sxy * by_x) / det
    return dux_dx, dux_dy, duy_dx, duy_dy


def load_case(dirname, mode):
    base = ROOT / dirname
    br = next(
        csv.DictReader(open(base / "monitor/ff_break_at_time.csv", encoding="utf-8"))
    )
    break_step = int(float(br["step"]))
    fb_id = int(float(br["bond"]))
    fb_y = abs(float(br["y_over_Rd"]))
    p0 = base / "vtk" / "Particle_step_000000.vtk"
    pp = base / "vtk" / f"Particle_step_{break_step:06d}.vtk"
    b0 = base / "vtk" / "Bond_step_000000.vtk"
    pts0, _, _, pd0 = pks.parse_vtk_unstructured(p0)
    pts1, _, _, pd1 = pks.parse_vtk_unstructured(pp)
    _, cells, cd, _ = pks.parse_vtk_unstructured(b0)
    sid0 = [int(v) for v in pd0.get("sphere_id", range(len(pts0)))]
    sid1 = [int(v) for v in pd1.get("sphere_id", range(len(pts1)))]
    mm0 = [int(v) for v in pd0.get("motion_mode", [0] * len(pts0))]
    mm1 = [int(v) for v in pd1.get("motion_mode", [0] * len(pts1))]
    rad0 = [float(v) for v in pd0.get("radius", [0.0] * len(pts0))]
    force1 = pd1.get("force", [(0.0, 0.0, 0.0)] * len(pts1))
    map0 = {sid: i for i, sid in enumerate(sid0)}
    map1 = {sid: j for j, sid in enumerate(sid1)}

    ptype = cd.get("bond_pair_type", [0] * len(cells))
    active = cd.get("bond_active", [1] * len(cells))
    adj_ff = defaultdict(set)
    adj_all = defaultdict(set)
    for k, ids in enumerate(cells):
        if int(active[k]) != 1 or len(ids) < 2:
            continue
        i, j = ids[0], ids[1]
        si, sj = sid0[i], sid0[j]
        adj_all[si].add(sj)
        adj_all[sj].add(si)
        if int(ptype[k]) == FF:
            adj_ff[si].add(sj)
            adj_ff[sj].add(si)

    parts = []
    for sid, j in map1.items():
        if sid not in map0:
            continue
        i = map0[sid]
        if mm0[i] != 1 and mm1[j] != 1:
            continue
        # FREE at t0 (patch membership)
        if mm0[i] != 1:
            continue
        x0, y0, _ = pts0[i]
        x1, y1, _ = pts1[j]
        if mode == "strip" and not in_strip(x0, y0):
            continue
        if mode == "v2" and not in_v2(x0, y0):
            continue
        ux, uy = x1 - x0, y1 - y0
        r = math.hypot(x0, y0)
        db = max(0.0, (RD - r) / RD)
        yf = abs(y0) / RD
        F = force1[j]
        if isinstance(F, (list, tuple)):
            fmag = math.hypot(F[0], F[1])
        else:
            fmag = abs(float(F))
        d_pl = dist_plate(y0)
        d_ed = dist_strip_edge(x0) if mode == "strip" else dist_v2_edge(x0, y0)
        parts.append(
            dict(
                sid=sid,
                x=x0,
                y=y0,
                ux=ux,
                uy=uy,
                U=math.hypot(ux, uy),
                db=db,
                dbb=db_name(db),
                yf=yf,
                zone=zone_name(yf),
                R=rad0[i],
                zff=len(adj_ff.get(sid, ())),
                nnb=len(adj_all.get(sid, ())),
                d_plate=d_pl,
                d_edge=d_ed,
                fmag=fmag,
                iface=in_interface(x0, y0) if mode == "v2" else False,
                ellipse=in_ellipse(x0, y0) if mode == "v2" else False,
                stem=in_stem(x0, y0) and not in_ellipse(x0, y0) if mode == "v2" else False,
            )
        )
    pmap = {p["sid"]: p for p in parts}

    # local gradients from 1-hop FREE neighbors (fallback: nearby FREE)
    for p in parts:
        nbs = []
        for nb in adj_ff.get(p["sid"], ()):
            q = pmap.get(nb)
            if q is None:
                continue
            nbs.append(
                (q["x"] - p["x"], q["y"] - p["y"], q["ux"] - p["ux"], q["uy"] - p["uy"])
            )
        if len(nbs) < 3:
            # spatial fallback within 4R among FREE
            for q in parts:
                if q["sid"] == p["sid"]:
                    continue
                dx, dy = q["x"] - p["x"], q["y"] - p["y"]
                if math.hypot(dx, dy) <= 4.0 * max(p["R"], 1e-6):
                    nbs.append((dx, dy, q["ux"] - p["ux"], q["uy"] - p["uy"]))
        gx_x, gx_y, gy_x, gy_y = solve_grad(nbs)
        p["dux_dx"] = gx_x
        p["dux_dy"] = gx_y
        p["duy_dx"] = gy_x
        p["duy_dy"] = gy_y
        vals = [
            gx_x if gx_x == gx_x else 0.0,
            gx_y if gx_y == gx_y else 0.0,
            gy_x if gy_x == gy_x else 0.0,
            gy_y if gy_y == gy_y else 0.0,
        ]
        p["grad"] = math.sqrt(sum(v * v for v in vals)) if gx_x == gx_x else float("nan")

    return dict(
        parts=parts,
        adj_ff=adj_ff,
        pmap=pmap,
        step=break_step,
        fb_id=fb_id,
        fb_y=fb_y,
        n_free=len(parts),
    )


print("=" * 78)
print("FREE PARTICLE U-FIELD AUDIT | first_break_pre | 5seed x strip/V2")
print("=" * 78)

case_rows = []
iface_rows = []
src_counter = Counter()

for seed in SEEDS:
    for tag, pre, mode in [
        ("strip", "Rbase_band025", "strip"),
        ("v2", "patch_v2_brk", "v2"),
    ]:
        dname = f"BR2_BPM_L3XBC_PUREDEM_{pre}_s{seed}u"
        d = load_case(dname, mode)
        parts = d["parts"]
        pmap = d["pmap"]
        print(
            f"\n### seed={seed} [{tag}] nFREE={d['n_free']} "
            f"fb_bond={d['fb_id']} |Y|/Rd={d['fb_y']:.3f} step={d['step']}"
        )

        # d_bound bins
        print("  [d_bound/Rd bins]")
        for name, lo, hi in DB_BINS:
            sub = [p for p in parts if p["dbb"] == name]
            if not sub:
                continue
            print(
                f"    {name:10s} n={len(sub):3d} "
                f"|U|50/95={fnum(pct([p['U'] for p in sub],0.5))}/"
                f"{fnum(pct([p['U'] for p in sub],0.95))} "
                f"|Uy|={fnum(pct([abs(p['uy']) for p in sub],0.5))}/"
                f"{fnum(pct([abs(p['uy']) for p in sub],0.95))} "
                f"|Ux|={fnum(pct([abs(p['ux']) for p in sub],0.5))}/"
                f"{fnum(pct([abs(p['ux']) for p in sub],0.95))}"
            )
            gkeys = ["duy_dy", "dux_dx", "dux_dy", "duy_dx"]
            glabs = ["dUy/dy", "dUx/dx", "dUx/dy", "dUy/dx"]
            bits = []
            for k, lab in zip(gkeys, glabs):
                xs = [abs(p[k]) for p in sub if p[k] == p[k]]
                bits.append(f"{lab} P95={fnum(pct(xs,0.95))}")
            print("             " + "  ".join(bits))

        print("  [zone: polar/shoulder/core]")
        zstats = {}
        for z in ("polar", "shoulder", "core"):
            sub = [p for p in parts if p["zone"] == z]
            if not sub:
                continue
            st = dict(
                n=len(sub),
                U95=pct([p["U"] for p in sub], 0.95),
                Uy95=pct([abs(p["uy"]) for p in sub], 0.95),
                zff50=pct([p["zff"] for p in sub], 0.5),
                zff20=pct([p["zff"] for p in sub], 0.2),
                nnb50=pct([p["nnb"] for p in sub], 0.5),
                dpl50=pct([p["d_plate"] for p in sub], 0.5),
                ded50=pct([p["d_edge"] for p in sub], 0.5),
                g95=pct([abs(p["duy_dy"]) for p in sub if p["duy_dy"] == p["duy_dy"]], 0.95),
            )
            zstats[z] = st
            print(
                f"    {z:8s} n={st['n']:3d} |U|P95={fnum(st['U95'])} "
                f"|Uy|P95={fnum(st['Uy95'])} Zff50={fnum(st['zff50'],'.2f')} "
                f"Nnb50={fnum(st['nnb50'],'.2f')} "
                f"d_plate50={fnum(st['dpl50'])} d_edge50={fnum(st['ded50'])} "
                f"|dUy/dy|P95={fnum(st['g95'])}"
            )

        # V2 interface
        if mode == "v2":
            iface = [p for p in parts if p["iface"]]
            rest = [p for p in parts if not p["iface"]]
            stem = [p for p in parts if p["stem"]]
            ell = [p for p in parts if p["ellipse"] and not p["stem"]]
            gi = pct([abs(p["duy_dy"]) for p in iface if p["duy_dy"] == p["duy_dy"]], 0.95)
            gr = pct([abs(p["duy_dy"]) for p in rest if p["duy_dy"] == p["duy_dy"]], 0.95)
            gs = pct([p["grad"] for p in iface if p["grad"] == p["grad"]], 0.95)
            gsr = pct([p["grad"] for p in rest if p["grad"] == p["grad"]], 0.95)
            print(
                f"  [V2 interface |y|/Rd=0.70-0.80] n={len(iface)} "
                f"|U|P95={fnum(pct([p['U'] for p in iface],0.95))} "
                f"|dUy/dy|P95={fnum(gi)} vs rest {fnum(gr)}  "
                f"|grad|P95={fnum(gs)} vs rest {fnum(gsr)}"
            )
            print(
                f"    stem-only n={len(stem)} |U|P95={fnum(pct([p['U'] for p in stem],0.95))} "
                f"|dUy/dy|P95={fnum(pct([abs(p['duy_dy']) for p in stem if p['duy_dy']==p['duy_dy']],0.95))}"
            )
            iface_rows.append(
                dict(
                    seed=seed,
                    n=len(iface),
                    gi=gi,
                    gr=gr,
                    ratio=(gi / gr if gr == gr and gr > 0 else float("nan")),
                    Ui=pct([p["U"] for p in iface], 0.95),
                    Ur=pct([p["U"] for p in rest], 0.95),
                )
            )

        # P95 high-U particles
        U95 = pct([p["U"] for p in parts], 0.95)
        zff20 = pct([p["zff"] for p in parts], 0.2)
        F95 = pct([p["fmag"] for p in parts], 0.95)
        hi = [p for p in parts if p["U"] >= U95]
        Rmed = pct([p["R"] for p in parts], 0.5)
        plate_cut = max(2.0 * Rmed, 0.08 * RD)
        edge_cut = max(2.0 * Rmed, 0.06 * RD)

        tags = Counter()
        for p in hi:
            # 1-hop / 2-hop neighborhood
            hop1 = [pmap[n] for n in d["adj_ff"].get(p["sid"], ()) if n in pmap]
            hop2s = set()
            for n in d["adj_ff"].get(p["sid"], ()):
                hop2s.update(d["adj_ff"].get(n, ()))
            hop2s.discard(p["sid"])
            hop2 = [pmap[n] for n in hop2s if n in pmap]
            nbU = mean([q["U"] for q in hop1]) if hop1 else float("nan")
            conc = p["U"] / nbU if nbU == nbU and nbU > 1e-18 else float("nan")
            lab = []
            if p["d_plate"] <= plate_cut or any(q["d_plate"] <= plate_cut for q in hop1):
                lab.append("plate")
            if p["d_edge"] <= edge_cut or any(q["d_edge"] <= edge_cut for q in hop1):
                lab.append("patch_edge")
            if p["zff"] <= zff20:
                lab.append("lowZ")
            if (
                p["fmag"] >= F95
                and conc == conc
                and conc >= 1.3
                and "plate" not in lab
            ):
                lab.append("force_chain")
            if not lab:
                # kinematic concentration without boundary/lowZ
                if conc == conc and conc >= 1.3:
                    lab.append("motion_focus")
                else:
                    lab.append("other")
            for t in lab:
                tags[t] += 1
            src_counter[(tag, tuple(lab))] += 1
        print(
            f"  [high-|U| >=P95] n={len(hi)} U95={fnum(U95)} "
            f"sources: {dict(tags)}"
        )
        polar_u = zstats.get("polar", {}).get("U95", float("nan"))
        core_u = zstats.get("core", {}).get("U95", float("nan"))
        ratio = polar_u / core_u if core_u == core_u and core_u > 0 else float("nan")
        case_rows.append(
            dict(
                seed=seed,
                tag=tag,
                n=d["n_free"],
                polar_u=polar_u,
                core_u=core_u,
                ratio=ratio,
                polar_z=zstats.get("polar", {}).get("zff50", float("nan")),
                core_z=zstats.get("core", {}).get("zff50", float("nan")),
                polar_e=zstats.get("polar", {}).get("ded50", float("nan")),
                core_e=zstats.get("core", {}).get("ded50", float("nan")),
                polar_p=zstats.get("polar", {}).get("dpl50", float("nan")),
                hi_n=len(hi),
                src=dict(tags),
            )
        )

print("\n" + "=" * 78)
print("CROSS-CASE")
print(
    f"{'seed':>10} {'tag':>5} {'nFREE':>5} {'pol/core |U|P95':>16} "
    f"{'pol Zff':>7} {'core Zff':>8} {'pol d_pl':>9} {'hi-U src':>20}"
)
for c in case_rows:
    print(
        f"{c['seed']:10d} {c['tag']:>5} {c['n']:5d} {fnum(c['ratio'],'.3f'):>16} "
        f"{fnum(c['polar_z'],'.2f'):>7} {fnum(c['core_z'],'.2f'):>8} "
        f"{fnum(c['polar_p']):>9} {str(c['src']):>20}"
    )

for tag in ("strip", "v2"):
    rows = [c for c in case_rows if c["tag"] == tag]
    print(
        f"[{tag}] mean polar/core |U|P95={fnum(mean([c['ratio'] for c in rows]),'.3f')} "
        f"polar Zff50={fnum(mean([c['polar_z'] for c in rows]),'.2f')} "
        f"core Zff50={fnum(mean([c['core_z'] for c in rows]),'.2f')}"
    )

print("\nHigh-|U| source pooled counts:")
pool = Counter()
for c in case_rows:
    for k, v in c["src"].items():
        pool[(c["tag"], k)] += v
for tag in ("strip", "v2"):
    print(" ", tag, {k: v for (t, k), v in pool.items() if t == tag})

print("\nV2 ellipse-stem interface |dUy/dy|P95 vs rest:")
for r in iface_rows:
    print(
        f"  seed={r['seed']} n_iface={r['n']} "
        f"|dUy/dy|P95 iface/rest={fnum(r['gi'])}/{fnum(r['gr'])} "
        f"ratio={fnum(r['ratio'],'.3f')} |U|P95 iface/rest={fnum(r['Ui'])}/{fnum(r['Ur'])}"
    )
if iface_rows:
    print(f"  mean iface/rest |dUy/dy|P95 ratio={fnum(mean([r['ratio'] for r in iface_rows]),'.3f')}")

print("\nVERDICT KEY:")
print("  polar/core |U|P95 >>1 + polar d_plate small => loading-boundary driven")
print("  high-U tagged patch_edge dominant => DEM free-surface driven")
print("  lowZ dominant => under-constrained particles")
print("  force_chain/motion_focus => local kinematic concentration")
print("  V2 iface |dUy/dy| ratio >>1 => new gradient peak at ellipse+stem joint")
