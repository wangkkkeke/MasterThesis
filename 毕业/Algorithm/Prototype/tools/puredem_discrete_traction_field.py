#!/usr/bin/env python3
"""
PUREDEM discrete plate traction + longitudinal load-transfer audit (read-only).

At first_break_pre for 5 seeds + Rcoarse/Rbase/Rfine:
  - Plate DEM contacts from report/mapx_hits_{step}.csv (x/Rd,y/Rd,R,Fn)
  - Kernel-smoothed 2D traction field from contact Fn
  - Center-strip profiles: traction, particle dUy/dy, Bond SigmaFn+ vs db/Rd
  - Cross-case check: stable local peak in db/Rd ~ 0.2-0.4 shoulder?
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
SPACING = 0.004

CASES = [
    ("seed19_Rbase", "BR2_BPM_L3XBC_PUREDEM"),
    ("seed20_Rbase", "BR2_BPM_L3XBC_PUREDEM_s20260820u"),
    ("seed21_Rbase", "BR2_BPM_L3XBC_PUREDEM_s20260821u"),
    ("seed22_Rbase", "BR2_BPM_L3XBC_PUREDEM_s20260822u"),
    ("seed23_Rbase", "BR2_BPM_L3XBC_PUREDEM_s20260823u"),
    ("seed19_Rcoarse", "BR2_BPM_L3XBC_PUREDEM_Rcoarse_s20260819u"),
    ("seed19_Rfine", "BR2_BPM_L3XBC_PUREDEM_Rfine_s20260819u"),
]

# db/Rd bins covering 0-0.6 (+ tail)
DB_BINS = [
    ("00_05", 0.00, 0.05),
    ("05_10", 0.05, 0.10),
    ("10_20", 0.10, 0.20),
    ("20_40", 0.20, 0.40),  # shoulder focus
    ("40_60", 0.40, 0.60),
    ("60p", 0.60, 1.01),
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


def db_name(db):
    for name, lo, hi in DB_BINS:
        if lo <= db < hi:
            return name
    return "60p"


def parse_vtk_unstructured(path: Path):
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


def load_break(path: Path):
    with open(path, newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    return rows[0] if rows else None


def load_mapx_hits(path: Path):
    rows = []
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            rows.append(
                dict(
                    plate=r["plate"].strip().lower(),
                    sid=int(float(r["id"])),
                    x=float(r["x"]),
                    y=float(r["y"]),
                    R=float(r["R"]),
                    gap=float(r.get("gap_circle", "nan")),
                    Fn=float(r["fn"]),
                )
            )
    return rows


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
        mx, my = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
        if abs(mx) > BAND_HALF:
            continue
        r = math.hypot(mx, my)
        db = max(0.0, (RD - r) / RD)
        fn = float(fns[k])
        out.append(dict(mx=mx, my=my, db=db, yf=abs(my) / RD, fn=fn, tensile=fn > 0.0))
    return out


def load_particles(part0: Path, part: Path):
    p0, _, _, pd0 = parse_vtk_unstructured(part0)
    p1, _, _, pd1 = parse_vtk_unstructured(part)
    id0 = [int(v) for v in pd0.get("sphere_id", range(len(p0)))]
    id1 = [int(v) for v in pd1.get("sphere_id", range(len(p1)))]
    R1 = pd1.get("radius", [0.0] * len(p1))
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
                sid=sid,
                x=x,
                y=y,
                R=float(R1[j]),
                uy=uy,
                db=max(0.0, (RD - math.hypot(x, y)) / RD),
                yf=abs(y) / RD,
                side="top" if y >= 0 else "bot",
            )
        )
    return out


def kernel_traction(contacts, sigma):
    """Gaussian force-density field on coarse grid (N/m scale via Fn/sigma^2)."""
    if not contacts:
        return None
    # grid covering load band + poles
    nx, ny = 41, 81
    xs = [(-BAND_HALF) + (2 * BAND_HALF) * i / (nx - 1) for i in range(nx)]
    ys = [-RD + (2 * RD) * j / (ny - 1) for j in range(ny)]
    field = [[0.0 for _ in range(nx)] for _ in range(ny)]
    inv2s2 = 1.0 / (2.0 * sigma * sigma)
    norm = 1.0 / (2.0 * math.pi * sigma * sigma)
    for c in contacts:
        for j, y in enumerate(ys):
            dy = y - c["y"]
            if abs(dy) > 4 * sigma:
                continue
            for i, x in enumerate(xs):
                dx = x - c["x"]
                if abs(dx) > 4 * sigma:
                    continue
                w = norm * math.exp(-(dx * dx + dy * dy) * inv2s2)
                field[j][i] += c["Fn"] * w
    return xs, ys, field


def strip_traction_by_db(xs, ys, field, side: str):
    """Mean |traction| on center strip (|x|<=BAND_HALF/2) binned by db from rim."""
    ix_mid = [i for i, x in enumerate(xs) if abs(x) <= 0.5 * BAND_HALF]
    if not ix_mid:
        ix_mid = [len(xs) // 2]
    buckets = {name: [] for name, _, _ in DB_BINS}
    for j, y in enumerate(ys):
        if side == "top" and y < 0:
            continue
        if side == "bot" and y > 0:
            continue
        r = abs(y)  # on strip x~0, r~|y|
        db = max(0.0, (RD - r) / RD)
        name = db_name(db)
        vals = [abs(field[j][i]) for i in ix_mid]
        buckets[name].append(sum(vals) / len(vals))
    return {k: (sum(v) / len(v) if v else float("nan")) for k, v in buckets.items()}


def bond_sigma_fn_by_db(bonds, side: str):
    buckets = {name: 0.0 for name, _, _ in DB_BINS}
    counts = {name: 0 for name, _, _ in DB_BINS}
    for b in bonds:
        if side == "top" and b["my"] < 0:
            continue
        if side == "bot" and b["my"] > 0:
            continue
        if not b["tensile"]:
            continue
        name = db_name(b["db"])
        buckets[name] += b["fn"]
        counts[name] += 1
    return buckets, counts


def uy_grad_by_db(parts, side: str):
    """Finite-diff dUy/dy along sorted |y| in center strip, then bin by db."""
    rows = [p for p in parts if p["side"] == side]
    if len(rows) < 3:
        return {name: float("nan") for name, _, _ in DB_BINS}
    rows = sorted(rows, key=lambda p: abs(p["y"]), reverse=True)  # rim -> center
    grads = []
    for a, b in zip(rows, rows[1:]):
        dy = abs(a["y"]) - abs(b["y"])
        if abs(dy) < 1e-12:
            continue
        # compression: |Uy| usually larger near rim; use signed Uy change / dy_inward
        duy = a["uy"] - b["uy"]
        # inward coordinate s = RD-|y|; ds = -d|y|
        duds = duy / (-dy) if side == "top" else duy / (-dy)
        # for top: uy negative under compression; report |dUy/ds| with sign of compression
        db_mid = 0.5 * (a["db"] + b["db"])
        grads.append((db_mid, duds, abs(duds)))
    buckets = {name: [] for name, _, _ in DB_BINS}
    for db, duds, aduds in grads:
        buckets[db_name(db)].append(aduds)
    return {k: (sum(v) / len(v) if v else float("nan")) for k, v in buckets.items()}


def contact_equiv_traction(contacts, side: str):
    """Equivalent line traction proxy: sum Fn / contact span (N/m)."""
    cs = [c for c in contacts if c["plate"].startswith(side[:3])]
    if not cs:
        return float("nan"), 0, 0.0
    xs = [c["x"] for c in cs]
    span = max(xs) - min(xs)
    if span < 1e-6:
        span = SPACING
    return sum(c["Fn"] for c in cs) / span, len(cs), sum(c["Fn"] for c in cs)


def peak_shoulder(profile: dict):
    """Return (peak_bin, peak_val, shoulder_is_local_max) for bins covering 0-0.6."""
    order = ["00_05", "05_10", "10_20", "20_40", "40_60"]
    vals = [(b, profile.get(b, float("nan"))) for b in order]
    finite = [(b, v) for b, v in vals if v == v]
    if not finite:
        return None, float("nan"), False
    peak_bin, peak_val = max(finite, key=lambda t: t[1])
    # local max at 20_40 vs neighbors 10_20 and 40_60
    v20 = profile.get("20_40", float("nan"))
    v10 = profile.get("10_20", float("nan"))
    v40 = profile.get("40_60", float("nan"))
    local = (
        v20 == v20
        and (v10 != v10 or v20 >= v10)
        and (v40 != v40 or v20 >= v40)
        and v20 > 0
    )
    return peak_bin, peak_val, local


def analyze_case(label: str, dirname: str):
    base = ROOT / "Result" / dirname
    brk = load_break(base / "monitor" / "ff_break_at_time.csv")
    if not brk:
        return {"label": label, "missing": True}
    step = int(float(brk["step"]))
    hits_p = base / "report" / f"mapx_hits_{step:06d}.csv"
    bond_p = base / "vtk" / f"Bond_step_{step:06d}.vtk"
    part_p = base / "vtk" / f"Particle_step_{step:06d}.vtk"
    part0 = base / "vtk" / "Particle_step_000000.vtk"
    if not hits_p.is_file():
        return {"label": label, "missing": True, "reason": "no mapx_hits"}
    # prefer exact bond/particle; else nearest <= step
    if not bond_p.is_file():
        avail = []
        for p in (base / "vtk").glob("Bond_step_*.vtk"):
            m = re.search(r"Bond_step_(\d+)\.vtk", p.name)
            if m and int(m.group(1)) <= step:
                avail.append(int(m.group(1)))
        if not avail:
            return {"label": label, "missing": True, "reason": "no bond vtk"}
        bstep = max(avail)
        bond_p = base / "vtk" / f"Bond_step_{bstep:06d}.vtk"
        part_p = base / "vtk" / f"Particle_step_{bstep:06d}.vtk"
    else:
        bstep = step

    contacts = load_mapx_hits(hits_p)
    bonds = load_ff_bonds(bond_p) if bond_p.is_file() else []
    parts = load_particles(part0, part_p) if part0.is_file() and part_p.is_file() else []

    Rmean = sum(c["R"] for c in contacts) / len(contacts) if contacts else SPACING
    sigma = max(Rmean, 0.5 * SPACING)
    xs, ys, field = kernel_traction(contacts, sigma)

    out = {
        "label": label,
        "dir": dirname,
        "step": step,
        "vtk_step": bstep,
        "sigma": sigma,
        "contacts": contacts,
        "missing": False,
    }
    for side in ("top", "bot"):
        teq, n, pfn = contact_equiv_traction(contacts, side)
        out[f"{side}_n"] = n
        out[f"{side}_sumFn"] = pfn
        out[f"{side}_teq"] = teq
        out[f"{side}_t_db"] = strip_traction_by_db(xs, ys, field, side)
        bsum, bcnt = bond_sigma_fn_by_db(bonds, side)
        out[f"{side}_bond_sumFn"] = bsum
        out[f"{side}_bond_n"] = bcnt
        out[f"{side}_uygrad"] = uy_grad_by_db(parts, side)
        pb, pv, loc = peak_shoulder(bsum)
        out[f"{side}_bond_peak_bin"] = pb
        out[f"{side}_bond_peak_val"] = pv
        out[f"{side}_bond_shoulder_local"] = loc
        pt, _, tloc = peak_shoulder(out[f"{side}_t_db"])
        out[f"{side}_t_peak_bin"] = pt
        out[f"{side}_t_shoulder_local"] = tloc
    return out


def fmt(v, w=10):
    if v != v:
        return f"{'nan':>{w}}"
    return f"{v:{w}.3e}"


def main():
    results = []
    print("=== Plate contacts at first_break (mapx_hits) ===")
    for label, d in CASES:
        r = analyze_case(label, d)
        results.append(r)
        if r.get("missing"):
            print(f"  {label}: MISSING {r.get('reason', '')}")
            continue
        print(f"\n[{label}] step={r['step']} vtk={r['vtk_step']} sigma={r['sigma']:.3e}")
        for c in r["contacts"]:
            print(
                f"  {c['plate']:3s} id={c['sid']:4d} "
                f"x/Rd={c['x']/RD:+.4f} y/Rd={c['y']/RD:+.4f} "
                f"R={c['R']:.4e} Fn={c['Fn']:.3e}"
            )
        print(
            f"  equiv traction top/bot: n={r['top_n']}/{r['bot_n']} "
            f"sumFn={r['top_sumFn']:.3e}/{r['bot_sumFn']:.3e} "
            f"teq={r['top_teq']:.3e}/{r['bot_teq']:.3e} N/m"
        )

    print("\n=== Center-strip profiles (mean over top/bot halves) ===")
    print(
        f"{'bin':>8} "
        + " ".join(f"{lab[:12]:>12}" for lab, _ in CASES)
    )
    for metric, key_top, key_bot, reduce in [
        ("t_kern", "top_t_db", "bot_t_db", "mean"),
        ("bond_SFn+", "top_bond_sumFn", "bot_bond_sumFn", "sum"),
        ("|dUy/ds|", "top_uygrad", "bot_uygrad", "mean"),
    ]:
        print(f"-- {metric} --")
        for bname, _, _ in DB_BINS:
            if bname == "60p":
                continue
            row = [f"{bname:>8}"]
            for r in results:
                if r.get("missing"):
                    row.append(f"{'—':>12}")
                    continue
                vt = r[key_top].get(bname, float("nan"))
                vb = r[key_bot].get(bname, float("nan"))
                if reduce == "sum":
                    v = (0.0 if vt != vt else vt) + (0.0 if vb != vb else vb)
                    if vt != vt and vb != vb:
                        v = float("nan")
                else:
                    vals = [v for v in (vt, vb) if v == v]
                    v = sum(vals) / len(vals) if vals else float("nan")
                row.append(fmt(v, 12))
            print(" ".join(row))

    print("\n=== Shoulder db/Rd=0.20-0.40 local-peak vote ===")
    n_ok = 0
    n_tot = 0
    for r in results:
        if r.get("missing"):
            continue
        n_tot += 1
        flags = []
        for side in ("top", "bot"):
            loc = r[f"{side}_bond_shoulder_local"]
            pb = r[f"{side}_bond_peak_bin"]
            flags.append(f"{side}:peak={pb},local20_40={loc}")
        both = r["top_bond_shoulder_local"] or r["bot_bond_shoulder_local"]
        # pooled top+bot SigmaFn+
        pooled = {}
        for b, _, _ in DB_BINS:
            if b == "60p":
                continue
            vt = r["top_bond_sumFn"].get(b, 0.0)
            vb = r["bot_bond_sumFn"].get(b, 0.0)
            if vt != vt:
                vt = 0.0
            if vb != vb:
                vb = 0.0
            pooled[b] = vt + vb
        pb, pv, ploc = peak_shoulder(pooled)
        if ploc:
            n_ok += 1
        print(
            f"  {r['label']}: pooled_peak={pb} val={pv:.3e} shoulder_local={ploc} | "
            + " ; ".join(flags)
        )

    print("\n=== Verdict ===")
    if n_tot == 0:
        print("  no cases")
        return
    frac = n_ok / n_tot
    print(
        f"  Bond SigmaFn+ local max in db 0.2-0.4: {n_ok}/{n_tot} cases ({frac:.0%})"
    )
    # also report whether peak is near-rim (00_05/05_10) vs shoulder
    rim_peak = 0
    sh_peak = 0
    for r in results:
        if r.get("missing"):
            continue
        pooled = {}
        for b, _, _ in DB_BINS:
            if b == "60p":
                continue
            vt = r["top_bond_sumFn"].get(b, 0.0) or 0.0
            vb = r["bot_bond_sumFn"].get(b, 0.0) or 0.0
            if vt != vt:
                vt = 0.0
            if vb != vb:
                vb = 0.0
            pooled[b] = vt + vb
        pb, _, _ = peak_shoulder(pooled)
        if pb in ("00_05", "05_10", "10_20"):
            rim_peak += 1
        elif pb == "20_40":
            sh_peak += 1
    print(f"  absolute peak bin: rim/near-plate (<0.20)={rim_peak}, shoulder(0.2-0.4)={sh_peak}")
    if frac >= 0.7 and sh_peak >= n_tot // 2:
        print(
            "  HINT: shoulder SigmaFn+ peak is stable across seeds/R; "
            "consistent with discrete plate load-transfer hotspot."
        )
    elif sh_peak == 0 and rim_peak > 0:
        print(
            "  HINT: Bond SigmaFn+ peaks nearer plate (db<0.2), not a stable 0.2-0.4 "
            "local transfer max; shoulder hotspot may be orientation/ratio-driven "
            "rather than SigmaFn+ pile-up."
        )
    else:
        print(
            "  HINT: mixed — check per-case profiles; discrete loading may set rim "
            "injection, while shoulder appears in Fn/Ft or orientation strata."
        )


if __name__ == "__main__":
    main()
