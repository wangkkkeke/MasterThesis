#!/usr/bin/env python3
"""
Pre-first-break FF bond strata + particle U kinematics (read-only VTK).
7 PUREDEM cases: 5 seed Rbase + Rcoarse + Rfine.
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

CASES = [
    ("seed19_Rbase", "BR2_BPM_L3XBC_PUREDEM"),
    ("seed20_Rbase", "BR2_BPM_L3XBC_PUREDEM_s20260820u"),
    ("seed21_Rbase", "BR2_BPM_L3XBC_PUREDEM_s20260821u"),
    ("seed22_Rbase", "BR2_BPM_L3XBC_PUREDEM_s20260822u"),
    ("seed23_Rbase", "BR2_BPM_L3XBC_PUREDEM_s20260823u"),
    ("seed19_Rcoarse", "BR2_BPM_L3XBC_PUREDEM_Rcoarse_s20260819u"),
    ("seed19_Rfine", "BR2_BPM_L3XBC_PUREDEM_Rfine_s20260819u"),
]

# d_bound/Rd = 1 - r/Rd
DB_BINS = [
    ("db00_05", 0.00, 0.05),
    ("db05_10", 0.05, 0.10),
    ("db10_20", 0.10, 0.20),
    ("db20_40", 0.20, 0.40),
    ("db40p", 0.40, 1.01),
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


def orient_group(nx, ny):
    ax, ay = abs(nx), abs(ny)
    if ay < 1e-18:
        return "H"  # horizontal
    r = ax / ay
    if r < 0.5:
        return "V"  # near-vertical (load axis)
    if r > 2.0:
        return "H"  # near-horizontal
    return "O"  # oblique


def db_bin(db_over_rd):
    for name, lo, hi in DB_BINS:
        if lo <= db_over_rd < hi:
            return name
    return "db40p"


def parse_vtk_unstructured(path: Path):
    """Parse ASCII VTK UNSTRUCTURED_GRID -> points, cells, cell_data, point_data."""
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    pts = []
    cells = []
    cell_data = {}
    point_data = {}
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
                    if ls.startswith("VECTORS"):
                        ncomp = 3
                    else:
                        ncomp = int(ls.split()[3]) if len(ls.split()) > 3 else 1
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


def list_bond_steps(vtk_dir: Path):
    steps = []
    for p in vtk_dir.glob("Bond_step_*.vtk"):
        m = re.search(r"Bond_step_(\d+)\.vtk", p.name)
        if m:
            steps.append(int(m.group(1)))
    return sorted(steps)


def pick_stages(break_step: int, avail: list[int]):
    """4 unified fractions: 0, ~1/3, ~2/3, break (pre). Prefer available dumps."""
    avail = [s for s in avail if s <= break_step]
    if not avail:
        return []
    targets = [0, break_step // 3, (2 * break_step) // 3, break_step]
    picked = []
    used = set()
    for t in targets:
        best = min(avail, key=lambda s: (abs(s - t), s))
        if best in used:
            cands = [s for s in avail if s not in used]
            if not cands:
                continue
            best = min(cands, key=lambda s: (abs(s - t), s))
        used.add(best)
        frac = best / break_step if break_step > 0 else 0.0
        picked.append((best, frac))
    return picked


def load_ff_bonds(bond_vtk: Path):
    pts, cells, cd, _ = parse_vtk_unstructured(bond_vtk)
    n = len(cells)
    out = []
    ptype = cd.get("bond_pair_type", [0] * n)
    active = cd.get("bond_active", [1] * n)
    fns = cd.get("bond_fn", [0.0] * n)
    L0 = cd.get("bond_L0", [0.0] * n)
    L = cd.get("bond_L", [0.0] * n)
    stretch = cd.get("bond_stretch", [0.0] * n)
    bids = cd.get("bond_id", list(range(n)))
    for k in range(n):
        if int(ptype[k]) != FF_TYPE:
            continue
        if int(active[k]) != 1:
            continue
        ids = cells[k]
        if len(ids) < 2:
            continue
        x0, y0, _ = pts[ids[0]]
        x1, y1, _ = pts[ids[1]]
        dx, dy = x1 - x0, y1 - y0
        ln = math.hypot(dx, dy)
        if ln < 1e-18:
            nx, ny = 1.0, 0.0
        else:
            nx, ny = dx / ln, dy / ln
        mx, my = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
        r = math.hypot(mx, my)
        rf = r / RD
        db = max(0.0, (RD - r) / RD)
        fn = float(fns[k])
        dL = float(L[k]) - float(L0[k])
        if abs(dL) < 1e-18 and stretch:
            dL = float(stretch[k]) * float(L0[k]) if L0[k] else float(stretch[k])
        out.append(
            dict(
                bond_id=int(bids[k]),
                mx=mx,
                my=my,
                rf=rf,
                yf=abs(my) / RD,
                db=db,
                nx=nx,
                ny=ny,
                ogr=orient_group(nx, ny),
                dbb=db_bin(db),
                fn=fn,
                ratio=fn / FT if FT > 0 else 0.0,
                dL=dL,
                tensile=fn > 0.0,
            )
        )
    return out


def load_particle_U(part0: Path, part: Path):
    """Ux,Uy relative to step0; index by sphere_id."""
    p0, _, _, pd0 = parse_vtk_unstructured(part0)
    p1, _, _, pd1 = parse_vtk_unstructured(part)
    id0 = [int(v) for v in pd0.get("sphere_id", range(len(p0)))]
    id1 = [int(v) for v in pd1.get("sphere_id", range(len(p1)))]
    map0 = {sid: i for i, sid in enumerate(id0)}
    out = {}
    for j, sid in enumerate(id1):
        if sid not in map0:
            continue
        i = map0[sid]
        ux = p1[j][0] - p0[i][0]
        uy = p1[j][1] - p0[i][1]
        x, y = p1[j][0], p1[j][1]
        out[sid] = dict(
            ux=ux,
            uy=uy,
            x=x,
            y=y,
            rf=math.hypot(x, y) / RD,
            yf=abs(y) / RD,
        )
    return out


def summarize_bonds(bonds):
    """Return nested dict [dbb][ogr] -> stats."""
    groups = defaultdict(list)
    for b in bonds:
        groups[(b["dbb"], b["ogr"])].append(b)

    def stats(rows):
        if not rows:
            return None
        tens = [r for r in rows if r["tensile"]]
        ratios = [r["ratio"] for r in tens] if tens else []
        fnpos = [r["fn"] for r in tens]
        return dict(
            N=len(rows),
            N_ten=len(tens),
            sumFn=sum(fnpos),
            mean_r=sum(ratios) / len(ratios) if ratios else float("nan"),
            p95_r=pct(ratios, 0.95) if ratios else float("nan"),
            max_r=max(ratios) if ratios else float("nan"),
            mean_dL=sum(r["dL"] for r in tens) / len(tens) if tens else float("nan"),
            p95_dL=pct([r["dL"] for r in tens], 0.95) if tens else float("nan"),
        )

    # also aggregate by db only and ogr only
    by_db = defaultdict(list)
    by_og = defaultdict(list)
    for b in bonds:
        by_db[b["dbb"]].append(b)
        by_og[b["ogr"]].append(b)
    return (
        {k: stats(v) for k, v in groups.items()},
        {k: stats(v) for k, v in by_db.items()},
        {k: stats(v) for k, v in by_og.items()},
    )


def particle_zone_stats(Umap):
    load = [u for u in Umap.values() if u["yf"] >= 0.80]
    core = [u for u in Umap.values() if u["yf"] < 0.30 and u["rf"] < 0.30]
    mid = [u for u in Umap.values() if 0.30 <= u["yf"] < 0.80]

    def s(rows, key):
        xs = [abs(r[key]) for r in rows]
        return pct(xs, 0.5), pct(xs, 0.95), (max(xs) if xs else float("nan"))

    out = {}
    for name, rows in (("load", load), ("core", core), ("mid", mid)):
        out[name] = dict(
            n=len(rows),
            ux50_95_max=s(rows, "ux"),
            uy50_95_max=s(rows, "uy"),
        )
    return out


def analyze_case(label, dirname):
    base = ROOT / "Result" / dirname
    vtk = base / "vtk"
    brk_p = base / "monitor" / "ff_break_at_time.csv"
    if not brk_p.is_file():
        return {"label": label, "missing": True}
    brk = next(csv.DictReader(open(brk_p, newline="", encoding="utf-8")))
    break_step = int(float(brk["step"]))
    avail = list_bond_steps(vtk)
    if not avail:
        return {"label": label, "missing": True}
    stages = pick_stages(break_step, avail)
    part0 = vtk / "Particle_step_000000.vtk"
    case = {
        "label": label,
        "missing": False,
        "break": break_step,
        "stages": [],
    }
    for step, frac in stages:
        bp = vtk / f"Bond_step_{step:06d}.vtk"
        pp = vtk / f"Particle_step_{step:06d}.vtk"
        if not bp.is_file():
            continue
        bonds = load_ff_bonds(bp)
        g, by_db, by_og = summarize_bonds(bonds)
        # focus near-plate oblique vs core-ish vertical
        near_ob = [b for b in bonds if b["db"] < 0.10 and b["ogr"] == "O" and b["tensile"]]
        core_v = [
            b
            for b in bonds
            if b["db"] >= 0.40 and b["yf"] < 0.30 and b["ogr"] == "V" and b["tensile"]
        ]
        Ustat = None
        if part0.is_file() and pp.is_file():
            Ustat = particle_zone_stats(load_particle_U(part0, pp))
        case["stages"].append(
            dict(
                step=step,
                frac=frac,
                n_ff=len(bonds),
                by_db=by_db,
                by_og=by_og,
                cross=g,
                near_ob_n=len(near_ob),
                near_ob_mean_r=sum(b["ratio"] for b in near_ob) / len(near_ob)
                if near_ob
                else float("nan"),
                near_ob_p95_r=pct([b["ratio"] for b in near_ob], 0.95)
                if near_ob
                else float("nan"),
                near_ob_mean_dL=sum(b["dL"] for b in near_ob) / len(near_ob)
                if near_ob
                else float("nan"),
                core_v_n=len(core_v),
                core_v_mean_r=sum(b["ratio"] for b in core_v) / len(core_v)
                if core_v
                else float("nan"),
                core_v_p95_r=pct([b["ratio"] for b in core_v], 0.95)
                if core_v
                else float("nan"),
                core_v_mean_dL=sum(b["dL"] for b in core_v) / len(core_v)
                if core_v
                else float("nan"),
                U=Ustat,
            )
        )
    return case


def fmt_stat(st):
    if not st:
        return "-"
    return (
        f"N={st['N']} Nt={st['N_ten']} SFn+={st['sumFn']:.1f} "
        f"r(mean/p95/max)={st['mean_r']:.3f}/{st['p95_r']:.3f}/{st['max_r']:.3f}"
    )


def main():
    results = [analyze_case(a, b) for a, b in CASES]

    print("=== stages picked (step / frac of first_break) ===")
    for c in results:
        if c.get("missing"):
            print(c["label"], "MISSING")
            continue
        ss = ", ".join(f"{s['step']}({s['frac']:.2f})" for s in c["stages"])
        print(f"{c['label']}: break={c['break']}  stages={ss}")

    # pooled at ~break stage (last stage)
    print("\n=== at first_break_pre (~frac=1): d_bound/Rd strata (pooled mean of case means) ===")
    db_names = [b[0] for b in DB_BINS]
    for dbn in db_names:
        rows = []
        for c in results:
            if c.get("missing") or not c["stages"]:
                continue
            st = c["stages"][-1]["by_db"].get(dbn)
            if st:
                rows.append(st)
        if not rows:
            continue
        print(
            f"  {dbn}: cases={len(rows)}  "
            f"mean N={sum(r['N'] for r in rows)/len(rows):.1f}  "
            f"mean Nt={sum(r['N_ten'] for r in rows)/len(rows):.1f}  "
            f"mean_r={sum(r['mean_r'] for r in rows)/len(rows):.3f}  "
            f"mean_p95={sum(r['p95_r'] for r in rows if r['p95_r']==r['p95_r'])/max(1,sum(1 for r in rows if r['p95_r']==r['p95_r'])):.3f}  "
            f"mean_max={sum(r['max_r'] for r in rows if r['max_r']==r['max_r'])/max(1,sum(1 for r in rows if r['max_r']==r['max_r'])):.3f}"
        )

    print("\n=== at first_break_pre: orientation V/O/H (pooled) ===")
    for og in ("V", "O", "H"):
        rows = []
        for c in results:
            if c.get("missing") or not c["stages"]:
                continue
            st = c["stages"][-1]["by_og"].get(og)
            if st:
                rows.append(st)
        if not rows:
            continue
        print(
            f"  {og}: mean N={sum(r['N'] for r in rows)/len(rows):.1f}  "
            f"Nt={sum(r['N_ten'] for r in rows)/len(rows):.1f}  "
            f"mean_r={sum(r['mean_r'] for r in rows)/len(rows):.3f}  "
            f"p95={sum(r['p95_r'] for r in rows)/len(rows):.3f}  "
            f"max={sum(r['max_r'] for r in rows)/len(rows):.3f}"
        )

    print("\n=== near-plate oblique (db<0.10 & O) vs core vertical (db>=0.40 & yf<0.3 & V) ===")
    print("case | stage_frac | nearO Nt mean_r p95_r mean_dL | coreV Nt mean_r p95_r mean_dL")
    for c in results:
        if c.get("missing"):
            continue
        for s in c["stages"]:
            if s["frac"] < 0.05 and s["step"] != 0:
                continue
            # print step0, mid, break
            if s["step"] != 0 and s["frac"] < 0.25:
                continue
            if 0.4 < s["frac"] < 0.85:
                pass  # mid
            elif s["step"] != 0 and abs(s["frac"] - 1.0) > 0.05 and s["frac"] < 0.4:
                continue
            print(
                f"{c['label']:16s} f={s['frac']:.2f} s={s['step']:5d} | "
                f"O {s['near_ob_n']:3d} {s['near_ob_mean_r']:.3f} {s['near_ob_p95_r']:.3f} {s['near_ob_mean_dL']:.3e} | "
                f"V {s['core_v_n']:3d} {s['core_v_mean_r']:.3f} {s['core_v_p95_r']:.3f} {s['core_v_mean_dL']:.3e}"
            )

    print("\n=== particle |U| load(|y|/Rd>=0.8) vs core(|y|,r <0.3Rd) at break stage ===")
    for c in results:
        if c.get("missing") or not c["stages"]:
            continue
        s = c["stages"][-1]
        U = s.get("U")
        if not U:
            print(c["label"], "no U")
            continue
        for z in ("load", "core"):
            u = U[z]
            print(
                f"{c['label']:16s} {z:4s} n={u['n']:4d}  "
                f"|Ux|50/95/max={u['ux50_95_max'][0]:.3e}/{u['ux50_95_max'][1]:.3e}/{u['ux50_95_max'][2]:.3e}  "
                f"|Uy|50/95/max={u['uy50_95_max'][0]:.3e}/{u['uy50_95_max'][1]:.3e}/{u['uy50_95_max'][2]:.3e}"
            )

    # cross table at break: db x orient max ratio
    print("\n=== break-stage max Fn/Ft by (d_bound bin x orient) averaged over cases ===")
    keys = [(db, og) for db, _, _ in DB_BINS for og in ("V", "O", "H")]
    for db, og in keys:
        vals = []
        ns = []
        for c in results:
            if c.get("missing") or not c["stages"]:
                continue
            st = c["stages"][-1]["cross"].get((db, og))
            if st and st["N_ten"] > 0:
                vals.append(st["max_r"])
                ns.append(st["N_ten"])
        if not vals:
            continue
        print(
            f"  {db:8s} {og}: n_cases={len(vals)} mean_Nt={sum(ns)/len(ns):.1f} "
            f"mean_max_r={sum(vals)/len(vals):.3f} max_of_max={max(vals):.3f}"
        )

    print(
        "\norient: V=|nx|/|ny|<0.5 (near vertical), O=oblique, H=|nx|/|ny|>2 (near horizontal)"
    )
    print("dL from bond_L-bond_L0; Fn/Ft with Ft=500; FF=pair_type 2 only.")


if __name__ == "__main__":
    main()
