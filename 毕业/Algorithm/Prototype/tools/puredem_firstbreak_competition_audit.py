#!/usr/bin/env python3
"""
Per-bond first-break competition audit (read-only).

7 valid band_reclass cases @ first_break_pre:
  Bond state from VTK near break; topology from Bond_step_000000;
  particle DeltaU from Particle_000000 -> Particle_break.
No new thresholds for filtering; report which local metrics stably mark the break bond.
"""
from __future__ import annotations

import csv
import math
import re
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RD = 0.05
FT = 500.0
FF_TYPE = 2
PF_TYPE = 1
EPS = 1e-12

CASES = [
    ("e025_s19", 0.25, 0.0125, "BR2_BPM_L3XBC_PUREDEM_Rbase_band025_s20260819u"),
    ("e035_s19", 0.35, 0.0175, "BR2_BPM_L3XBC_PUREDEM_Rbase_band035_s20260819u"),
    ("e035_s20", 0.35, 0.0175, "BR2_BPM_L3XBC_PUREDEM_Rbase_band035_s20260820u"),
    ("e035_s21", 0.35, 0.0175, "BR2_BPM_L3XBC_PUREDEM_Rbase_band035_s20260821u"),
    ("e035_s22", 0.35, 0.0175, "BR2_BPM_L3XBC_PUREDEM_Rbase_band035_s20260822u"),
    ("e035_s23", 0.35, 0.0175, "BR2_BPM_L3XBC_PUREDEM_Rbase_band035_s20260823u"),
    ("e050_s19", 0.50, 0.0250, "BR2_BPM_L3XBC_PUREDEM_Rbase_band050_s20260819u"),
]


def pct(xs, p):
    if not xs:
        return float("nan")
    s = sorted(xs)
    k = (len(s) - 1) * p
    i = int(math.floor(k))
    j = min(i + 1, len(s) - 1)
    w = k - i
    return s[i] * (1.0 - w) + s[j] * w


def spearman(xs, ys):
    n = len(xs)
    if n < 5:
        return float("nan")

    def rank(a):
        order = sorted(range(n), key=lambda i: a[i])
        r = [0.0] * n
        i = 0
        while i < n:
            j = i
            while j + 1 < n and a[order[j + 1]] == a[order[i]]:
                j += 1
            avg = 0.5 * (i + j) + 1.0
            for k in range(i, j + 1):
                r[order[k]] = avg
            i = j + 1
        return r

    rx, ry = rank(xs), rank(ys)
    mx, my = sum(rx) / n, sum(ry) / n
    num = sum((rx[i] - mx) * (ry[i] - my) for i in range(n))
    denx = math.sqrt(sum((x - mx) ** 2 for x in rx))
    deny = math.sqrt(sum((y - my) ** 2 for y in ry))
    if denx < 1e-18 or deny < 1e-18:
        return float("nan")
    return num / (denx * deny)


def parse_vtk_unstructured(path: Path):
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    pts, cells, cell_data, point_data = [], [], {}, {}
    i = 0
    while i < len(lines):
        line = lines[i].strip()
        if line.startswith("POINTS"):
            npts = int(line.split()[1])
            i += 1
            nums = []
            while len(pts) < npts:
                nums.extend(map(float, lines[i].split()))
                i += 1
                while len(nums) >= 3 and len(pts) < npts:
                    pts.append((nums.pop(0), nums.pop(0), nums.pop(0)))
            continue
        if line.startswith("CELLS"):
            ncells = int(line.split()[1])
            i += 1
            for _ in range(ncells):
                parts = list(map(int, lines[i].split()))
                cells.append(parts[1:])
                i += 1
            continue
        if line.startswith("CELL_DATA"):
            ncd = int(line.split()[1])
            i += 1
            while i < len(lines) and not lines[i].startswith("POINT_DATA"):
                ls = lines[i].strip()
                if ls.startswith("SCALARS") or ls.startswith("VECTORS"):
                    name = ls.split()[1]
                    ncomp = 3 if ls.startswith("VECTORS") else 1
                    if ls.startswith("SCALARS") and len(ls.split()) > 3:
                        ncomp = int(ls.split()[3])
                    i += 1
                    if lines[i].strip().startswith("LOOKUP_TABLE"):
                        i += 1
                    vals = []
                    need = ncd * ncomp
                    while len(vals) < need:
                        vals.extend(map(float, lines[i].split()))
                        i += 1
                    if ncomp == 1:
                        cell_data[name] = vals[:ncd]
                    else:
                        cell_data[name] = [
                            tuple(vals[k : k + ncomp])
                            for k in range(0, need, ncomp)
                        ][:ncd]
                    continue
                i += 1
            continue
        if line.startswith("POINT_DATA"):
            npd = int(line.split()[1])
            i += 1
            while i < len(lines):
                ls = lines[i].strip()
                if not ls:
                    i += 1
                    continue
                if ls.startswith("SCALARS") or ls.startswith("VECTORS"):
                    name = ls.split()[1]
                    ncomp = 3 if ls.startswith("VECTORS") else (
                        int(ls.split()[3]) if len(ls.split()) > 3 else 1
                    )
                    i += 1
                    if i < len(lines) and lines[i].strip().startswith("LOOKUP_TABLE"):
                        i += 1
                    vals = []
                    need = npd * ncomp
                    while len(vals) < need and i < len(lines):
                        vals.extend(map(float, lines[i].split()))
                        i += 1
                    if ncomp == 1:
                        point_data[name] = vals[:npd]
                    else:
                        point_data[name] = [
                            tuple(vals[k : k + ncomp])
                            for k in range(0, need, ncomp)
                        ][:npd]
                    continue
                i += 1
            break
        i += 1
    return pts, cells, cell_data, point_data


def zone_of(mx, my):
    yf = abs(my) / RD
    rf = math.hypot(mx, my) / RD
    db = max(0.0, 1.0 - rf)
    if db < 0.10 and yf >= 0.70:
        return "contact"
    if yf >= 0.80:
        return "polar"
    if yf < 0.30:
        return "core"
    return "mid"


def load_break(base: Path):
    with open(base / "monitor" / "ff_break_at_time.csv", newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    return rows[0] if rows else None


def load_pre_snap(base: Path, bid: int):
    p = base / "monitor" / "ff_bond_snap.csv"
    if not p.is_file():
        return None
    with open(p, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if r.get("tag") == "first_break_pre" and int(float(r["bond"])) == bid:
                return r
    return None


def pick_pre_bond_vtk(base: Path, break_step: int):
    """Prefer last Bond dump strictly before break (true pre); else break step."""
    avail = []
    for q in (base / "vtk").glob("Bond_step_*.vtk"):
        m = re.search(r"Bond_step_(\d+)\.vtk", q.name)
        if m:
            avail.append(int(m.group(1)))
    pre = [s for s in avail if s < break_step]
    if pre:
        s = max(pre)
    elif break_step in avail:
        s = break_step
    else:
        s = max([x for x in avail if x <= break_step], default=None)
    if s is None:
        return None, None
    return s, base / "vtk" / f"Bond_step_{s:06d}.vtk"


def load_particles_U(part0: Path, part1: Path):
    p0, _, _, pd0 = parse_vtk_unstructured(part0)
    p1, _, _, pd1 = parse_vtk_unstructured(part1)
    id0 = [int(v) for v in pd0.get("sphere_id", range(len(p0)))]
    id1 = [int(v) for v in pd1.get("sphere_id", range(len(p1)))]
    mm1 = [int(v) for v in pd1.get("motion_mode", [1] * len(p1))]
    map0 = {sid: i for i, sid in enumerate(id0)}
    out = {}
    for j, sid in enumerate(id1):
        if sid not in map0:
            continue
        i = map0[sid]
        out[sid] = dict(
            x=p1[j][0],
            y=p1[j][1],
            ux=p1[j][0] - p0[i][0],
            uy=p1[j][1] - p0[i][1],
            free=mm1[j] == 1,
            idx=j,
        )
    # also index by VTK point index if sphere_id == index
    return out, id1


def load_bonds_vtk(path: Path, band: float, only_ff=True):
    pts, cells, cd, _ = parse_vtk_unstructured(path)
    n = len(cells)
    ptype = cd.get("bond_pair_type", [0] * n)
    active = cd.get("bond_active", [1] * n)
    fns = cd.get("bond_fn", [0.0] * n)
    L0 = cd.get("bond_L0", [0.0] * n)
    L = cd.get("bond_L", [0.0] * n)
    stretch = cd.get("bond_stretch", [0.0] * n)
    bids = cd.get("bond_id", list(range(n)))
    out = []
    for k in range(n):
        pt = int(ptype[k])
        if only_ff and pt != FF_TYPE:
            continue
        ids = cells[k]
        if len(ids) < 2:
            continue
        ia, ib = ids[0], ids[1]
        x0, y0, _ = pts[ia]
        x1, y1, _ = pts[ib]
        mx, my = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
        if abs(mx) > band + 1e-12:
            continue
        dx, dy = x1 - x0, y1 - y0
        ln = math.hypot(dx, dy)
        nx, ny = (1.0, 0.0) if ln < 1e-18 else (dx / ln, dy / ln)
        fn = float(fns[k])
        l0 = float(L0[k])
        ll = float(L[k])
        dL = ll - l0
        if abs(dL) < 1e-18 and stretch:
            dL = float(stretch[k]) * l0 if l0 else float(stretch[k])
        out.append(
            dict(
                cell=k,
                bid=int(bids[k]),
                ia=ia,
                ib=ib,
                # point indices; sphere_id resolved later
                mx=mx,
                my=my,
                rf=math.hypot(mx, my) / RD,
                yf=abs(my) / RD,
                zone=zone_of(mx, my),
                nx=nx,
                ny=ny,
                anx=abs(nx),
                any=abs(ny),
                fn=fn,
                ratio=fn / FT if FT > 0 else 0.0,
                L0=l0,
                dL=dL,
                active=int(active[k]),
                ptype=pt,
            )
        )
    return out, pts


def resolve_sphere_ids(bonds, id_list):
    """Bond VTK point index -> sphere_id via Particle ordering."""
    for b in bonds:
        b["sa"] = int(id_list[b["ia"]]) if b["ia"] < len(id_list) else b["ia"]
        b["sb"] = int(id_list[b["ib"]]) if b["ib"] < len(id_list) else b["ib"]
    return bonds


def build_topo(step0_bonds_all):
    """Particle adjacency from step0 FF+PF bonds; also FF-only edge set."""
    adj = defaultdict(set)
    ff_edges = {}  # frozenset({sa,sb}) -> bid at step0
    for b in step0_bonds_all:
        sa, sb = b["sa"], b["sb"]
        adj[sa].add(sb)
        adj[sb].add(sa)
        if b["ptype"] == FF_TYPE:
            ff_edges[frozenset((sa, sb))] = b["bid"]
    return adj, ff_edges


def coord_Z(adj, sa, sb, step0_all_by_pair):
    """Z_ff, Z_pf at endpoints using step0 bond types incident on particle."""
    def z_of(s):
        zff = zpf = 0
        for t in adj.get(s, ()):
            key = frozenset((s, t))
            pt = step0_all_by_pair.get(key)
            if pt == FF_TYPE:
                zff += 1
            elif pt == PF_TYPE:
                zpf += 1
        return zff, zpf

    za = z_of(sa)
    zb = z_of(sb)
    return za[0], za[1], zb[0], zb[1]


def hops2_particles(adj, seeds):
    seen = set(seeds)
    frontier = set(seeds)
    for _ in range(2):
        nxt = set()
        for u in frontier:
            for v in adj.get(u, ()):
                if v not in seen:
                    seen.add(v)
                    nxt.add(v)
        frontier = nxt
    return seen


def analyze_case(label, eta, band, dirname):
    base = ROOT / "Result" / dirname
    brk = load_break(base)
    if not brk:
        return None
    step = int(float(brk["step"]))
    bid_break = int(float(brk["bond"]))
    snap = load_pre_snap(base, bid_break)

    vtk_step, bond_vtk = pick_pre_bond_vtk(base, step)
    part0 = base / "vtk" / "Particle_step_000000.vtk"
    partb = base / "vtk" / f"Particle_step_{vtk_step:06d}.vtk"
    if not partb.is_file():
        partb = base / "vtk" / f"Particle_step_{step:06d}.vtk"
    bond0 = base / "vtk" / "Bond_step_000000.vtk"
    if not (bond_vtk and part0.is_file() and partb.is_file() and bond0.is_file()):
        return None

    parts, id_list = load_particles_U(part0, partb)
    # step0 all types for topology
    b0_all, _ = load_bonds_vtk(bond0, band=1e9, only_ff=False)  # full disk topo
    # map point indices using particle0 ids
    p0pts, _, _, pd0 = parse_vtk_unstructured(part0)
    id0 = [int(v) for v in pd0.get("sphere_id", range(len(p0pts)))]
    resolve_sphere_ids(b0_all, id0)
    pair_type = {}
    for b in b0_all:
        pair_type[frozenset((b["sa"], b["sb"]))] = b["ptype"]
    adj, _ = build_topo(b0_all)

    # first_break_pre FF in corridor
    bonds, _ = load_bonds_vtk(bond_vtk, band=band, only_ff=True)
    resolve_sphere_ids(bonds, id_list)

    # ensure break bond present (may be inactive/missing at break dump)
    have = {b["bid"]: b for b in bonds}
    if bid_break not in have and snap is not None:
        bx, by = float(snap["x"]), float(snap["y"])
        # find nearest particle pair in step0 FF for endpoints
        # approximate: use break csv x,y as midpoint; attach U from nearest spheres
        bonds.append(
            dict(
                cell=-1,
                bid=bid_break,
                ia=-1,
                ib=-1,
                sa=-1,
                sb=-1,
                mx=bx,
                my=by,
                rf=math.hypot(bx, by) / RD,
                yf=abs(by) / RD,
                zone=zone_of(bx, by),
                nx=0.0,
                ny=1.0,
                anx=0.0,
                any=1.0,
                fn=float(snap.get("fn", brk.get("fn_break", FT))),
                ratio=float(snap.get("fn_over_ft", brk.get("fn_over_ft", 1.0))),
                L0=float("nan"),
                dL=float("nan"),
                active=1,
                ptype=FF_TYPE,
                injected=True,
            )
        )
        # try match endpoints from step0 by midpoint
        best = None
        for b0 in b0_all:
            if b0["ptype"] != FF_TYPE or b0["bid"] != bid_break:
                continue
            best = b0
            break
        if best is None:
            for b0 in b0_all:
                if b0["ptype"] != FF_TYPE:
                    continue
                d = math.hypot(b0["mx"] - bx, b0["my"] - by)
                if best is None or d < best.get("_d", 1e9):
                    best = dict(b0)
                    best["_d"] = d
        if best is not None:
            bonds[-1]["sa"] = best["sa"]
            bonds[-1]["sb"] = best["sb"]
            bonds[-1]["nx"] = best["nx"]
            bonds[-1]["ny"] = best["ny"]
            bonds[-1]["anx"] = abs(best["nx"])
            bonds[-1]["any"] = abs(best["ny"])
            bonds[-1]["L0"] = best.get("L0", float("nan"))
    elif bid_break in have and snap is not None:
        # overwrite ratio/fn from pre snap if available
        have[bid_break]["fn"] = float(snap.get("fn", have[bid_break]["fn"]))
        have[bid_break]["ratio"] = float(
            snap.get("fn_over_ft", have[bid_break]["ratio"])
        )

    # kinematics + Z
    for b in bonds:
        sa, sb = b.get("sa", -1), b.get("sb", -1)
        pa, pb = parts.get(sa), parts.get(sb)
        if pa and pb:
            b["dUx"] = pb["ux"] - pa["ux"]
            b["dUy"] = pb["uy"] - pa["uy"]
            b["dU"] = math.hypot(b["dUx"], b["dUy"])
            b["Umag"] = 0.5 * (
                math.hypot(pa["ux"], pa["uy"]) + math.hypot(pb["ux"], pb["uy"])
            )
        else:
            b["dUx"] = b["dUy"] = b["dU"] = b["Umag"] = float("nan")
        if sa >= 0 and sb >= 0:
            zffa, zpfa, zffb, zpfb = coord_Z(adj, sa, sb, pair_type)
            b["Z_ff"] = 0.5 * (zffa + zffb)
            b["Z_pf"] = 0.5 * (zpfa + zpfb)
            b["Z_ff_min"] = min(zffa, zffb)
            b["Z_pf_min"] = min(zpfa, zpfb)
        else:
            b["Z_ff"] = b["Z_pf"] = b["Z_ff_min"] = b["Z_pf_min"] = float("nan")

    # global rank by ratio
    order = sorted(range(len(bonds)), key=lambda i: bonds[i]["ratio"], reverse=True)
    for rank, i in enumerate(order, start=1):
        bonds[i]["rank"] = rank

    # 2-hop local stats
    bid_to_b = {b["bid"]: b for b in bonds}
    for b in bonds:
        seeds = []
        if b.get("sa", -1) >= 0:
            seeds.append(b["sa"])
        if b.get("sb", -1) >= 0:
            seeds.append(b["sb"])
        if not seeds:
            b["med2"] = b["p90_2"] = b["p95_2"] = b["max2"] = float("nan")
            b["Q_iso"] = float("nan")
            b["n2"] = 0
            continue
        verts = hops2_particles(adj, seeds)
        neigh_r = []
        neigh_ten = []
        for ob in bonds:
            if ob["bid"] == b["bid"]:
                continue
            if ob.get("sa") in verts or ob.get("sb") in verts:
                neigh_r.append(ob["ratio"])
                if ob["ratio"] > 0.0:
                    neigh_ten.append(ob["ratio"])
        b["n2"] = len(neigh_r)
        b["n2_ten"] = len(neigh_ten)
        b["med2"] = pct(neigh_ten, 0.5) if neigh_ten else pct(neigh_r, 0.5)
        b["p90_2"] = pct(neigh_ten, 0.90) if neigh_ten else pct(neigh_r, 0.90)
        b["p95_2"] = pct(neigh_ten, 0.95) if neigh_ten else pct(neigh_r, 0.95)
        b["max2"] = max(neigh_ten) if neigh_ten else (max(neigh_r) if neigh_r else float("nan"))
        med = b["med2"] if b["med2"] == b["med2"] and b["med2"] > 0 else 0.0
        b["Q_iso"] = b["ratio"] / max(med, EPS)

    # mirror competition
    for b in bonds:
        tx, ty = -b["mx"], -b["my"]
        best = None
        best_d = 1e300
        for ob in bonds:
            if ob["bid"] == b["bid"]:
                continue
            d = math.hypot(ob["mx"] - tx, ob["my"] - ty)
            if d < best_d:
                best_d = d
                best = ob
        if best is None:
            b["ratio_m"] = float("nan")
            b["d_mirror"] = float("nan")
            b["dratio_m"] = float("nan")
            b["bid_m"] = -1
        else:
            b["ratio_m"] = best["ratio"]
            b["d_mirror"] = best_d / RD
            b["dratio_m"] = b["ratio"] - best["ratio"]
            b["bid_m"] = best["bid"]

    fb = bid_to_b.get(bid_break) or next(
        (b for b in bonds if b["bid"] == bid_break), None
    )
    if fb is None:
        return None

    top10 = sorted(bonds, key=lambda b: b["ratio"], reverse=True)[:10]
    top5 = top10[:5]
    zone_counts = defaultdict(int)
    for b in top10:
        zone_counts[b["zone"]] += 1

    # within-case Spearman of features vs ratio
    feats = ["dL", "dU", "any", "Z_ff_min", "Umag", "Q_iso"]
    corr = {}
    ratios = [b["ratio"] for b in bonds]
    for f in feats:
        xs = [b[f] for b in bonds]
        pairs = [
            (xs[i], ratios[i])
            for i in range(len(bonds))
            if xs[i] == xs[i] and ratios[i] == ratios[i]
        ]
        if len(pairs) < 5:
            corr[f] = float("nan")
        else:
            corr[f] = spearman([p[0] for p in pairs], [p[1] for p in pairs])

    return dict(
        label=label,
        eta=eta,
        band=band,
        step=step,
        vtk_step=vtk_step,
        n_ff=len(bonds),
        fb=fb,
        top5=top5,
        top10=top10,
        zone_counts=dict(zone_counts),
        corr=corr,
        bonds=bonds,
        Y=abs(float(brk["y_over_Rd"])),
    )


def fmt(v, w=8):
    if v != v:
        return f"{'nan':>{w}}"
    if abs(v) >= 1000 or (abs(v) < 1e-3 and v != 0):
        return f"{v:{w}.2e}"
    return f"{v:{w}.4f}"


def main():
    results = []
    print("=== Per-case first-break competition ===\n")
    for label, eta, band, d in CASES:
        r = analyze_case(label, eta, band, d)
        if not r:
            print(f"[{label}] MISSING")
            continue
        results.append(r)
        fb = r["fb"]
        print(f"--- {label} eta={eta:.2f} step={r['step']} vtk_pre={r['vtk_step']} nFF={r['n_ff']} ---")
        print(
            f"  BREAK bid={fb['bid']} zone={fb['zone']} "
            f"x/Rd={fb['mx']/RD:+.3f} y/Rd={fb['my']/RD:+.3f} r/Rd={fb['rf']:.3f}"
        )
        print(
            f"  Fn/Ft={fb['ratio']:.4f} rank={fb['rank']}/{r['n_ff']} "
            f"Q_iso={fmt(fb['Q_iso'])} med2={fmt(fb['med2'])} "
            f"p95_2={fmt(fb['p95_2'])} max2={fmt(fb['max2'])}"
        )
        print(
            f"  dL={fmt(fb['dL'])} |n|=({fb['anx']:.3f},{fb['any']:.3f}) "
            f"Zff_min={fmt(fb['Z_ff_min'])} Zpf_min={fmt(fb['Z_pf_min'])} "
            f"|dU|={fmt(fb['dU'])} |U|={fmt(fb['Umag'])}"
        )
        print(
            f"  mirror bid={fb['bid_m']} Fn/Ft_m={fmt(fb['ratio_m'])} "
            f"dratio={fmt(fb['dratio_m'])} d_m/Rd={fmt(fb['d_mirror'])}"
        )
        zc = r["zone_counts"]
        print(
            f"  Top10 zones: core={zc.get('core',0)} mid={zc.get('mid',0)} "
            f"polar={zc.get('polar',0)} contact={zc.get('contact',0)}"
        )
        print("  Top5 Fn/Ft:", ", ".join(
            f"{b['bid']}@{b['zone']}({b['ratio']:.3f})" for b in r["top5"]
        ))
        print(
            "  Spearman(feat, Fn/Ft): "
            + " ".join(f"{k}={fmt(v,6)}" for k, v in r["corr"].items())
        )
        print()

    if len(results) < 3:
        return

    print("=== 7-case summary table ===")
    print(
        f"{'case':<10} {'Y':>5} {'zone':>7} {'ratio':>7} {'rank':>6} "
        f"{'Qiso':>7} {'dratio_m':>8} {'dL':>8} {'|dU|':>7} {'|ny|':>5} {'Zff':>5}"
    )
    for r in results:
        fb = r["fb"]
        print(
            f"{r['label']:<10} {r['Y']:5.3f} {fb['zone']:>7} {fb['ratio']:7.3f} "
            f"{fb['rank']:3d}/{r['n_ff']:<3d} {fmt(fb['Q_iso'],7)} "
            f"{fmt(fb['dratio_m'],8)} {fmt(fb['dL'],8)} {fmt(fb['dU'],7)} "
            f"{fb['any']:5.2f} {fmt(fb['Z_ff_min'],5)}"
        )

    n = len(results)
    # A: rank==1?
    n_r1 = sum(1 for r in results if r["fb"]["rank"] == 1)
    n_r5 = sum(1 for r in results if r["fb"]["rank"] <= 5)
    n_r10 = sum(1 for r in results if r["fb"]["rank"] <= 10)
    # B: Q_iso among top of case
    q_isos = [r["fb"]["Q_iso"] for r in results if r["fb"]["Q_iso"] == r["fb"]["Q_iso"]]
    # break Q_iso percentile: fraction of bonds with lower Q
    n_q_top = 0
    for r in results:
        qs = [b["Q_iso"] for b in r["bonds"] if b["Q_iso"] == b["Q_iso"]]
        if not qs:
            continue
        if r["fb"]["Q_iso"] >= pct(qs, 0.90):
            n_q_top += 1
    # C: feature tendencies of break bond vs case median
    def above_med(key, higher=True):
        c = 0
        for r in results:
            fb = r["fb"]
            vals = [b[key] for b in r["bonds"] if b[key] == b[key]]
            if not vals or fb[key] != fb[key]:
                continue
            med = pct(vals, 0.5)
            if higher and fb[key] >= med:
                c += 1
            if not higher and fb[key] <= med:
                c += 1
        return c

    n_hi_dL = above_med("dL", True)
    n_hi_dU = above_med("dU", True)
    n_hi_ny = above_med("any", True)
    n_lo_Z = above_med("Z_ff_min", False)
    # D: positive mirror advantage
    n_drm = sum(
        1
        for r in results
        if r["fb"]["dratio_m"] == r["fb"]["dratio_m"] and r["fb"]["dratio_m"] > 0
    )

    print("\n=== Cross-case stability (A-D) ===")
    print(f"  A pure Fn/Ft: rank==1 {n_r1}/{n}; <=5 {n_r5}/{n}; <=10 {n_r10}/{n}")
    print(
        f"  B Q_iso: break in top-10% Q_iso {n_q_top}/{n}; "
        f"mean Q_iso={sum(q_isos)/len(q_isos) if q_isos else float('nan'):.2f}"
    )
    print(
        f"  C vs case-median: hi dL {n_hi_dL}/{n}; hi |dU| {n_hi_dU}/{n}; "
        f"hi |ny| {n_hi_ny}/{n}; lo Z_ff_min {n_lo_Z}/{n}"
    )
    print(f"  D mirror: dratio_m>0 (beats mirror) {n_drm}/{n}")

    # stable vs realization
    print("\n=== Stable vs realization features ===")
    stable = []
    weak = []
    if n_r5 >= n - 1:
        stable.append("Fn/Ft global rank within Top-5")
    elif n_r10 >= n - 1:
        stable.append("Fn/Ft global rank within Top-10 (not always #1)")
    else:
        weak.append("pure Fn/Ft rank#1 (not stable)")
    if n_r1 >= n - 1:
        stable.append("Fn/Ft is unique global max")
    else:
        weak.append(f"unique Fn/Ft max only {n_r1}/{n}")
    if n_q_top >= n - 1:
        stable.append("Q_iso in top-decile of case")
    elif n_q_top >= (n + 1) // 2:
        weak.append(f"Q_iso top-decile only {n_q_top}/{n} (partial)")
    else:
        weak.append(f"Q_iso top-decile weak {n_q_top}/{n}")
    if n_hi_dL >= n - 1:
        stable.append("dL >= case median")
    else:
        weak.append(f"high dL {n_hi_dL}/{n}")
    if n_hi_dU >= n - 1:
        stable.append("|dU| >= case median")
    else:
        weak.append(f"high |dU| {n_hi_dU}/{n}")
    if n_hi_ny >= n - 1:
        stable.append("|ny| >= case median (load-aligned)")
    else:
        weak.append(f"high |ny| {n_hi_ny}/{n}")
    if n_lo_Z >= n - 1:
        stable.append("low Z_ff_min")
    else:
        weak.append(f"low Z_ff_min {n_lo_Z}/{n}")
    if n_drm >= n - 1:
        stable.append("beats mirror competitor (dratio_m>0)")
    else:
        weak.append(f"mirror advantage {n_drm}/{n}")

    print("  STABLE across cases:")
    for s in stable or ["(none at >=6/7)"]:
        print(f"    - {s}")
    print("  REALIZATION / weak:")
    for s in weak:
        print(f"    - {s}")

    print("\n=== Answers A-D ===")
    print(
        f"  A. Pure Fn/Ft enough? "
        f"{'YES as Top-5/10 filter' if n_r10 >= n - 1 else 'NO'} "
        f"(unique#1 only {n_r1}/{n})."
    )
    print(
        f"  B. Fn/Ft + Q_iso more stable? "
        f"{'adds little beyond rank#1' if n_r1 == n and n_q_top == n else ('YES' if n_q_top > n_r1 else 'MARGINAL')} "
        f"(Q top-decile {n_q_top}/{n}; mean Q_iso="
        f"{sum(q_isos)/len(q_isos) if q_isos else float('nan'):.2f}). "
        f"Note: CS has Fn~kn*dL so dL Spearman~1 is tautological."
    )
    print(
        f"  C. lowZ/high dL/|dU|/|ny|? "
        f"dL={n_hi_dL}/{n} |dU|={n_hi_dU}/{n} |ny|={n_hi_ny}/{n} "
        f"loZ={n_lo_Z}/{n}."
    )
    print(
        f"  D. Mirror competition? beats mirror {n_drm}/{n} "
        f"{'— useful tie-break when present' if n_drm >= (n+1)//2 else '— not stable selector'}."
    )


if __name__ == "__main__":
    main()
