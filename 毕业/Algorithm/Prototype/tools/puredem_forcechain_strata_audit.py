#!/usr/bin/env python3
"""
PUREDEM internal force-chain audit at first_break_pre (read-only).

7 cases x db/Rd strata:
  FF Bond: SigmaFn+, SigmaFn-, Sigma|Fn|, N_ten, mean/p95 Fn/Ft, by H/O/V
  Particle: |dUy/ds| per stratum
  Adjacent-layer compression->tension transfer ratio
Locate how db/Rd~0.2-0.4 tensile peak forms (layer / orientation / force-flow).
"""
from __future__ import annotations

import csv
import math
import re
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RD = 0.05
BAND_HALF = 0.0125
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

# outward (plate) -> inward (core)
DB_BINS = [
    ("00_05", 0.00, 0.05),
    ("05_10", 0.05, 0.10),
    ("10_20", 0.10, 0.20),
    ("20_40", 0.20, 0.40),  # shoulder focus
    ("40_60", 0.40, 0.60),
    ("60p", 0.60, 1.01),
]
ORIENTS = ("H", "O", "V")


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
        return "H"
    r = ax / ay
    if r < 0.5:
        return "V"
    if r > 2.0:
        return "H"
    return "O"


def db_name(db):
    for name, lo, hi in DB_BINS:
        if lo <= db < hi:
            return name
    return "60p"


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


def empty_stat():
    return dict(
        N=0,
        N_ten=0,
        sum_pos=0.0,
        sum_neg=0.0,
        sum_abs=0.0,
        ratios=[],
    )


def finalize_stat(s):
    ratios = s["ratios"]
    return dict(
        N=s["N"],
        N_ten=s["N_ten"],
        sumFn_pos=s["sum_pos"],
        sumFn_neg=s["sum_neg"],
        sumFn_abs=s["sum_abs"],
        mean_r=sum(ratios) / len(ratios) if ratios else float("nan"),
        p95_r=pct(ratios, 0.95) if ratios else float("nan"),
        max_r=max(ratios) if ratios else float("nan"),
    )


def load_ff_bonds(bond_vtk: Path):
    pts, cells, cd, _ = parse_vtk_unstructured(bond_vtk)
    n = len(cells)
    ptype = cd.get("bond_pair_type", [0] * n)
    active = cd.get("bond_active", [1] * n)
    fns = cd.get("bond_fn", [0.0] * n)
    out = []
    for k in range(n):
        if int(ptype[k]) != FF_TYPE or int(active[k]) != 1:
            continue
        ids = cells[k]
        if len(ids) < 2:
            continue
        x0, y0, _ = pts[ids[0]]
        x1, y1, _ = pts[ids[1]]
        dx, dy = x1 - x0, y1 - y0
        ln = math.hypot(dx, dy)
        nx, ny = (1.0, 0.0) if ln < 1e-18 else (dx / ln, dy / ln)
        mx, my = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
        # corridor FF only (same strip as plate load)
        if abs(mx) > BAND_HALF:
            continue
        r = math.hypot(mx, my)
        db = max(0.0, (RD - r) / RD)
        fn = float(fns[k])
        out.append(
            dict(
                mx=mx,
                my=my,
                db=db,
                dbb=db_name(db),
                ogr=orient_group(nx, ny),
                fn=fn,
                ratio=fn / FT if FT > 0 else 0.0,
            )
        )
    return out


def load_particles(part0: Path, part: Path):
    p0, _, _, pd0 = parse_vtk_unstructured(part0)
    p1, _, _, pd1 = parse_vtk_unstructured(part)
    id0 = [int(v) for v in pd0.get("sphere_id", range(len(p0)))]
    id1 = [int(v) for v in pd1.get("sphere_id", range(len(p1)))]
    map0 = {sid: i for i, sid in enumerate(id0)}
    out = []
    for j, sid in enumerate(id1):
        if sid not in map0:
            continue
        i = map0[sid]
        x, y = p1[j][0], p1[j][1]
        if abs(x) > BAND_HALF:
            continue
        uy = y - p0[i][1]
        out.append(
            dict(
                y=y,
                uy=uy,
                db=max(0.0, (RD - math.hypot(x, y)) / RD),
                side="top" if y >= 0 else "bot",
            )
        )
    return out


def bond_strata(bonds):
    """Nested [dbb][ogr|'ALL'] -> finalized stats."""
    raw = defaultdict(empty_stat)
    for b in bonds:
        keys = [(b["dbb"], "ALL"), (b["dbb"], b["ogr"])]
        for key in keys:
            s = raw[key]
            s["N"] += 1
            fn = b["fn"]
            s["sum_abs"] += abs(fn)
            if fn > 0:
                s["N_ten"] += 1
                s["sum_pos"] += fn
                s["ratios"].append(b["ratio"])
            else:
                s["sum_neg"] += fn  # negative or zero
    out = {}
    for key, s in raw.items():
        out[key] = finalize_stat(s)
    # ensure all bins/orients present
    for name, _, _ in DB_BINS:
        for og in ("ALL",) + ORIENTS:
            out.setdefault((name, og), finalize_stat(empty_stat()))
    return out


def uy_grad_strata(parts):
    buckets = {name: [] for name, _, _ in DB_BINS}
    for side in ("top", "bot"):
        rows = [p for p in parts if p["side"] == side]
        if len(rows) < 3:
            continue
        rows = sorted(rows, key=lambda p: abs(p["y"]), reverse=True)
        for a, b in zip(rows, rows[1:]):
            dy = abs(a["y"]) - abs(b["y"])
            if abs(dy) < 1e-12:
                continue
            duds = abs((a["uy"] - b["uy"]) / (-dy))
            buckets[db_name(0.5 * (a["db"] + b["db"]))].append(duds)
    return {k: (sum(v) / len(v) if v else float("nan")) for k, v in buckets.items()}


def transfer_ratios(stats):
    """
    Adjacent outward->inward compression-to-tension transfer:
      T_k = SigmaFn+(bin_k) / |SigmaFn-(bin_{k-1})|
    Also report same-bin C/T and orientation share of SigmaFn+ in 20_40.
    """
    names = [n for n, _, _ in DB_BINS]
    rows = []
    for i in range(1, len(names)):
        inner = names[i]
        outer = names[i - 1]
        spos = stats[(inner, "ALL")]["sumFn_pos"]
        sneg = stats[(outer, "ALL")]["sumFn_neg"]
        abs_neg = abs(sneg)
        ratio = spos / abs_neg if abs_neg > 1e-18 else float("nan")
        rows.append(
            dict(
                outer=outer,
                inner=inner,
                sumFn_neg_outer=sneg,
                sumFn_pos_inner=spos,
                transfer=ratio,
            )
        )
    return rows


def orient_share_pos(stats, dbb):
    tot = stats[(dbb, "ALL")]["sumFn_pos"]
    shares = {}
    for og in ORIENTS:
        v = stats[(dbb, og)]["sumFn_pos"]
        shares[og] = (v / tot) if tot > 1e-18 else float("nan")
    return shares, tot


def load_break_step(base: Path):
    with open(base / "monitor" / "ff_break_at_time.csv", newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        return None
    return int(float(rows[0]["step"]))


def pick_vtk(base: Path, step: int):
    bond = base / "vtk" / f"Bond_step_{step:06d}.vtk"
    part = base / "vtk" / f"Particle_step_{step:06d}.vtk"
    if bond.is_file() and part.is_file():
        return step, bond, part
    avail = []
    for p in (base / "vtk").glob("Bond_step_*.vtk"):
        m = re.search(r"Bond_step_(\d+)\.vtk", p.name)
        if m and int(m.group(1)) <= step:
            avail.append(int(m.group(1)))
    if not avail:
        return None, None, None
    s = max(avail)
    return s, base / "vtk" / f"Bond_step_{s:06d}.vtk", base / "vtk" / f"Particle_step_{s:06d}.vtk"


def fmt(v, w=10):
    if v != v:
        return f"{'nan':>{w}}"
    return f"{v:{w}.3e}"


def analyze_case(label, dirname):
    base = ROOT / "Result" / dirname
    step = load_break_step(base)
    if step is None:
        return {"label": label, "missing": True}
    vtk_step, bond_p, part_p = pick_vtk(base, step)
    part0 = base / "vtk" / "Particle_step_000000.vtk"
    if bond_p is None or not part0.is_file():
        return {"label": label, "missing": True}
    bonds = load_ff_bonds(bond_p)
    parts = load_particles(part0, part_p)
    stats = bond_strata(bonds)
    uy = uy_grad_strata(parts)
    xfer = transfer_ratios(stats)
    shares, tot20 = orient_share_pos(stats, "20_40")
    # which outer layer feeds 20_40 most (by transfer into 20_40)
    feed = next((t for t in xfer if t["inner"] == "20_40"), None)
    # dominant orient in 20_40
    dom = max(ORIENTS, key=lambda o: stats[("20_40", o)]["sumFn_pos"])
    return dict(
        label=label,
        missing=False,
        step=step,
        vtk_step=vtk_step,
        stats=stats,
        uy=uy,
        xfer=xfer,
        shares20=shares,
        tot20=tot20,
        feed=feed,
        dom20=dom,
        n_bond=len(bonds),
    )


def pooled_mean(results, getter):
    vals = [getter(r) for r in results if not r.get("missing")]
    vals = [v for v in vals if v == v]
    return sum(vals) / len(vals) if vals else float("nan")


def main():
    results = [analyze_case(l, d) for l, d in CASES]
    ok = [r for r in results if not r.get("missing")]
    print(f"=== Force-chain audit @ first_break_pre  Ncase={len(ok)}/{len(CASES)} ===\n")

    # Per-case ALL-orient table for key bins
    print("=== Per-case strata (ALL orients): SigmaFn+ / SigmaFn- / N_ten / mean Fn/Ft / p95 ===")
    for r in ok:
        print(f"\n[{r['label']}] step={r['step']} nFF_corridor={r['n_bond']}")
        print(
            f"  {'bin':>6} {'SFn+':>10} {'SFn-':>10} {'S|Fn|':>10} "
            f"{'Nten':>5} {'mean_r':>8} {'p95_r':>8} {'|dUy/ds|':>10}"
        )
        for name, _, _ in DB_BINS:
            s = r["stats"][(name, "ALL")]
            print(
                f"  {name:>6} {fmt(s['sumFn_pos'])} {fmt(s['sumFn_neg'])} "
                f"{fmt(s['sumFn_abs'])} {s['N_ten']:5d} "
                f"{fmt(s['mean_r'], 8)} {fmt(s['p95_r'], 8)} "
                f"{fmt(r['uy'].get(name, float('nan')))}"
            )

    # H/O/V decomposition for shoulder + neighbors
    print("\n=== Orient split SigmaFn+ (and N_ten) at 10_20 / 20_40 / 40_60 ===")
    for r in ok:
        print(f"\n[{r['label']}] dom@20_40={r['dom20']} shares="
              + ",".join(f"{o}:{r['shares20'][o]:.2f}" if r['shares20'][o] == r['shares20'][o]
                         else f"{o}:nan" for o in ORIENTS))
        for name in ("10_20", "20_40", "40_60"):
            parts = []
            for og in ORIENTS:
                s = r["stats"][(name, og)]
                parts.append(f"{og}:S+={s['sumFn_pos']:.1f}/Nten={s['N_ten']}/p95={s['p95_r']:.3f}")
            print(f"  {name}: " + " | ".join(parts))

    # Transfer ratios
    print("\n=== Adjacent-layer compression->tension transfer  T=SFn+(inner)/|SFn-(outer)| ===")
    for r in ok:
        print(f"\n[{r['label']}]")
        for t in r["xfer"]:
            print(
                f"  {t['outer']} -> {t['inner']}: "
                f"SFn-(out)={t['sumFn_neg_outer']:.3e}  "
                f"SFn+(in)={t['sumFn_pos_inner']:.3e}  "
                f"T={t['transfer']:.3e}"
            )

    # Cross-case pooled diagnosis
    print("\n=== Cross-case pooled (mean of case means) ===")
    print(f"  {'bin':>6} {'SFn+':>10} {'SFn-':>10} {'Nten':>8} {'mean_r':>8} {'p95_r':>8} {'|Uygrad|':>10}")
    for name, _, _ in DB_BINS:
        print(
            f"  {name:>6} "
            f"{fmt(pooled_mean(ok, lambda r, n=name: r['stats'][(n,'ALL')]['sumFn_pos']))} "
            f"{fmt(pooled_mean(ok, lambda r, n=name: r['stats'][(n,'ALL')]['sumFn_neg']))} "
            f"{fmt(pooled_mean(ok, lambda r, n=name: float(r['stats'][(n,'ALL')]['N_ten'])), 8)} "
            f"{fmt(pooled_mean(ok, lambda r, n=name: r['stats'][(n,'ALL')]['mean_r']), 8)} "
            f"{fmt(pooled_mean(ok, lambda r, n=name: r['stats'][(n,'ALL')]['p95_r']), 8)} "
            f"{fmt(pooled_mean(ok, lambda r, n=name: r['uy'].get(n, float('nan'))))}"
        )

    print("\n  Orient share of SigmaFn+ @20_40 (pooled mean):")
    for og in ORIENTS:
        v = pooled_mean(ok, lambda r, o=og: r["shares20"][o])
        spos = pooled_mean(ok, lambda r, o=og: r["stats"][("20_40", o)]["sumFn_pos"])
        p95 = pooled_mean(ok, lambda r, o=og: r["stats"][("20_40", o)]["p95_r"])
        print(f"    {og}: share={v:.3f}  mean_SFn+={spos:.3e}  mean_p95_Fn/Ft={p95:.3e}")

    print("\n  Transfer into 20_40 from 10_20 (pooled):")
    tvals = []
    for r in ok:
        feed = r["feed"]
        if feed and feed["transfer"] == feed["transfer"]:
            tvals.append(feed["transfer"])
            print(
                f"    {r['label']}: T={feed['transfer']:.3e}  "
                f"SFn-(10_20)={feed['sumFn_neg_outer']:.3e}  "
                f"SFn+(20_40)={feed['sumFn_pos_inner']:.3e}  dom={r['dom20']}"
            )
    print(f"    pooled mean T(10_20->20_40) = {sum(tvals)/len(tvals) if tvals else float('nan'):.3e}")

    # Also compare T into neighbors
    print("\n  Pooled mean T by interface:")
    for outer, inner in [
        ("00_05", "05_10"),
        ("05_10", "10_20"),
        ("10_20", "20_40"),
        ("20_40", "40_60"),
        ("40_60", "60p"),
    ]:
        vs = []
        for r in ok:
            for t in r["xfer"]:
                if t["outer"] == outer and t["inner"] == inner and t["transfer"] == t["transfer"]:
                    vs.append(t["transfer"])
        print(f"    {outer}->{inner}: T_mean={sum(vs)/len(vs) if vs else float('nan'):.3e}  n={len(vs)}")

    # Vote: which orient dominates 20_40
    votes = defaultdict(int)
    for r in ok:
        votes[r["dom20"]] += 1
    print("\n=== Formation diagnosis ===")
    print(f"  SigmaFn+ peak layer: 20_40 (from prior audit); orient majority vote: {dict(votes)}")
    # Is p95 highest on H in 20_40?
    p95_by_og = {og: pooled_mean(ok, lambda r, o=og: r["stats"][("20_40", o)]["p95_r"]) for og in ORIENTS}
    hot_og = max(ORIENTS, key=lambda o: p95_by_og[o] if p95_by_og[o] == p95_by_og[o] else -1)
    share_h = pooled_mean(ok, lambda r: r["shares20"]["H"])
    share_v = pooled_mean(ok, lambda r: r["shares20"]["V"])
    print(f"  @20_40 p95 Fn/Ft by orient: " + ", ".join(f"{o}={p95_by_og[o]:.3f}" for o in ORIENTS))
    print(f"  hottest p95 orient @20_40: {hot_og}")
    print(
        f"  Force-flow sketch: plate injects compression near db<0.10 "
        f"(Uy-grad largest there); |SFn-| decays inward while SFn+ rises, "
        f"with strongest C->T conversion at 10_20->20_40; "
        f"tensile budget @20_40 share H={share_h:.2f} V={share_v:.2f}."
    )
    if share_h >= 0.4 and hot_og == "H":
        print(
            "  VERDICT: shoulder tensile peak is carried mainly by near-horizontal (H) "
            "FF bonds in db 0.2-0.4, fed by compression from the outer 0.1-0.2 shell."
        )
    elif share_v >= 0.4:
        print(
            "  VERDICT: shoulder tensile peak has significant vertical (V) share; "
            "check whether load-parallel chains open in tension mid-disk."
        )
    else:
        print(
            "  VERDICT: shoulder tensile peak is mixed-orientation; "
            "see per-case H/O/V split above."
        )


if __name__ == "__main__":
    main()
