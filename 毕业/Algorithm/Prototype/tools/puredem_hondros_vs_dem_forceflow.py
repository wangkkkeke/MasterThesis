#!/usr/bin/env python3
"""
Hondros continuum vs DEM force-flow shape compare (read-only).

PUREDEM 7 cases @ first_break_pre, corridor |x|<=BAND_HALF:
  DEM db/Rd strata: SigmaFn+/-, Sigma|Fn|, H/O/V of SigmaFn+
  Hondros on loading diameter (driver hondros_on_diameter, alpha=20 deg):
    sxx, syy, sxy=0, sigma1
Shape-only: peak locations + core/shoulder ratios (normalized).
"""
from __future__ import annotations

import csv
import math
import re
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RD = 0.05
THICKNESS = 0.005
BAND_HALF = 0.0125
FT = 500.0
FF_TYPE = 2
ALPHA_DEG = 20.0  # BR2_P2_ALPHA_DEG used by L3XBC PUREDEM
ALPHA = ALPHA_DEG * math.pi / 180.0
ALPHA_BAND = math.asin(BAND_HALF / RD)  # ~14.48 deg clip used in mapx

CASES = [
    ("seed19_Rbase", "BR2_BPM_L3XBC_PUREDEM"),
    ("seed20_Rbase", "BR2_BPM_L3XBC_PUREDEM_s20260820u"),
    ("seed21_Rbase", "BR2_BPM_L3XBC_PUREDEM_s20260821u"),
    ("seed22_Rbase", "BR2_BPM_L3XBC_PUREDEM_s20260822u"),
    ("seed23_Rbase", "BR2_BPM_L3XBC_PUREDEM_s20260823u"),
    ("seed19_Rcoarse", "BR2_BPM_L3XBC_PUREDEM_Rcoarse_s20260819u"),
    ("seed19_Rfine", "BR2_BPM_L3XBC_PUREDEM_Rfine_s20260819u"),
]

DB_BINS = [
    ("00_05", 0.00, 0.05),
    ("05_10", 0.05, 0.10),
    ("10_20", 0.10, 0.20),
    ("20_40", 0.20, 0.40),
    ("40_60", 0.40, 0.60),
    ("60p", 0.60, 1.01),  # includes core
]
ORIENTS = ("H", "O", "V")
# shoulder vs core for ratio
SHOULDER = "20_40"
CORE = "60p"  # db>0.6 ~ |y|/Rd < 0.4; also report mid-core 40_60


def db_name(db):
    for name, lo, hi in DB_BINS:
        if lo <= db < hi:
            return name
    return "60p"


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


def hondros_on_diameter(P, y, alpha):
    """Mirror driver_br2_fracture.c hondros_on_diameter (x=0)."""
    R, tck = RD, THICKNESS
    lim_xx = P / (math.pi * R * tck)
    lim_yy = -3.0 * P / (math.pi * R * tck)
    if alpha < 1e-8:
        return lim_xx, lim_yy
    eta = y / R
    eta2 = eta * eta
    eta4 = eta2 * eta2
    if abs(1.0 - eta2) < 1e-10 or abs(eta) > 0.999:
        return lim_xx, lim_yy
    s2a = math.sin(2.0 * alpha)
    c2a = math.cos(2.0 * alpha)
    denom = 1.0 - 2.0 * eta2 * c2a + eta4
    if abs(denom) < 1e-30:
        return lim_xx, lim_yy
    term = (1.0 - eta2) * s2a / denom
    at = math.atan(((1.0 + eta2) / (1.0 - eta2)) * math.tan(alpha))
    pref = P / (math.pi * R * tck * alpha)
    sxx = pref * (term + at)
    syy = -pref * (term - at)
    return sxx, syy


def principals(sxx, syy, sxy=0.0):
    mid = 0.5 * (sxx + syy)
    rad = math.hypot(0.5 * (sxx - syy), sxy)
    return mid + rad, mid - rad  # s1 >= s2


def hondros_profile(P, alpha, n=201):
    """Sample diameter |y|<=0.95 Rd; return list of dicts with db."""
    rows = []
    for i in range(n):
        y = -0.95 * RD + (1.90 * RD) * i / (n - 1)
        sxx, syy = hondros_on_diameter(P, y, alpha)
        sxy = 0.0
        s1, s2 = principals(sxx, syy, sxy)
        db = max(0.0, (RD - abs(y)) / RD)
        rows.append(
            dict(
                y=y,
                yf=abs(y) / RD,
                db=db,
                dbb=db_name(db),
                sxx=sxx,
                syy=syy,
                sxy=sxy,
                s1=s1,
                s2=s2,
            )
        )
    return rows


def bin_hondros(profile):
    """Mean continuum fields per db bin (upper+lower halves pooled by |y|)."""
    bags = defaultdict(lambda: defaultdict(list))
    for r in profile:
        b = r["dbb"]
        for k in ("sxx", "syy", "sxy", "s1", "s2"):
            bags[b][k].append(r[k])
    out = {}
    for name, _, _ in DB_BINS:
        d = bags.get(name, {})
        out[name] = {
            k: (sum(v) / len(v) if v else float("nan"))
            for k, v in (
                (kk, d.get(kk, [])) for kk in ("sxx", "syy", "sxy", "s1", "s2")
            )
        }
        out[name]["n"] = len(d.get("s1", []))
    return out


def peak_db_of_field(profile, key, tensile_only=False):
    """db at max field along diameter (use |y|->db; pool both sides by taking max)."""
    best = None
    for r in profile:
        v = r[key]
        if tensile_only and v <= 0:
            continue
        if best is None or v > best[0]:
            best = (v, r["db"], r["yf"])
    return best  # (val, db, |y|/Rd)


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
        if abs(mx) > BAND_HALF:
            continue
        r = math.hypot(mx, my)
        db = max(0.0, (RD - r) / RD)
        fn = float(fns[k])
        out.append(dict(db=db, dbb=db_name(db), ogr=orient_group(nx, ny), fn=fn))
    return out


def dem_strata(bonds):
    raw = defaultdict(lambda: dict(pos=0.0, neg=0.0, abs=0.0, n=0, by_og=defaultdict(float)))
    for b in bonds:
        s = raw[b["dbb"]]
        s["n"] += 1
        s["abs"] += abs(b["fn"])
        if b["fn"] > 0:
            s["pos"] += b["fn"]
            s["by_og"][b["ogr"]] += b["fn"]
        else:
            s["neg"] += b["fn"]
    out = {}
    for name, _, _ in DB_BINS:
        s = raw.get(name, dict(pos=0.0, neg=0.0, abs=0.0, n=0, by_og={}))
        tot = s["pos"]
        shares = {
            og: (s["by_og"].get(og, 0.0) / tot if tot > 1e-18 else float("nan"))
            for og in ORIENTS
        }
        out[name] = dict(
            sumFn_pos=s["pos"],
            sumFn_neg=s["neg"],
            sumFn_abs=s["abs"],
            N=s["n"],
            shares=shares,
        )
    return out


def load_P(base: Path, step: int):
    path = base / "monitor" / "ff_overload_summary.csv"
    if not path.is_file():
        return float("nan")
    best = None
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            st = int(float(r["step"]))
            if st > step:
                continue
            if best is None or st >= best[0]:
                top = float(r["top_reaction_dem"])
                bot = float(r["bot_reaction_dem"])
                # average of available sides
                vals = [v for v in (top, bot) if v > 0]
                P = sum(vals) / len(vals) if vals else 0.5 * (top + bot)
                best = (st, P)
    return best[1] if best else float("nan")


def load_break_step(base: Path):
    with open(base / "monitor" / "ff_break_at_time.csv", newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    return int(float(rows[0]["step"])) if rows else None


def pick_bond(base: Path, step: int):
    p = base / "vtk" / f"Bond_step_{step:06d}.vtk"
    if p.is_file():
        return step, p
    avail = []
    for q in (base / "vtk").glob("Bond_step_*.vtk"):
        m = re.search(r"Bond_step_(\d+)\.vtk", q.name)
        if m and int(m.group(1)) <= step:
            avail.append(int(m.group(1)))
    if not avail:
        return None, None
    s = max(avail)
    return s, base / "vtk" / f"Bond_step_{s:06d}.vtk"


def norm_map(d, key, absval=False):
    """Normalize field by its max over bins with finite values (shape)."""
    vals = {}
    for b, _, _ in DB_BINS:
        v = d[b][key]
        if v != v:
            vals[b] = float("nan")
            continue
        vals[b] = abs(v) if absval else v
    mx = max((v for v in vals.values() if v == v), default=float("nan"))
    if not (mx == mx) or mx <= 0:
        return {b: float("nan") for b in vals}
    return {b: (vals[b] / mx if vals[b] == vals[b] else float("nan")) for b in vals}


def fmt(v, w=9):
    if v != v:
        return f"{'nan':>{w}}"
    return f"{v:{w}.3e}"


def analyze(label, dirname):
    base = ROOT / "Result" / dirname
    step = load_break_step(base)
    if step is None:
        return {"label": label, "missing": True}
    vtk_step, bond_p = pick_bond(base, step)
    if bond_p is None:
        return {"label": label, "missing": True}
    P = load_P(base, step)
    bonds = load_ff_bonds(bond_p)
    dem = dem_strata(bonds)

    # continuum with case P (shape invariant to P scale, but needed for absolute)
    # primary: alpha=20 deg; also report alpha_band for sensitivity
    prof20 = hondros_profile(P if P == P and P > 0 else 1.0, ALPHA)
    profb = hondros_profile(P if P == P and P > 0 else 1.0, ALPHA_BAND)
    h20 = bin_hondros(prof20)
    hb = bin_hondros(profb)

    peak_s1 = peak_db_of_field(prof20, "s1", tensile_only=True)
    peak_sxx = peak_db_of_field(prof20, "sxx", tensile_only=True)
    # DEM peak SigmaFn+
    dem_peak_bin = max(DB_BINS, key=lambda t: dem[t[0]]["sumFn_pos"])[0]
    dem_peak_val = dem[dem_peak_bin]["sumFn_pos"]

    # ratios core/shoulder
    def safe_ratio(a, b):
        if a != a or b != b or abs(b) < 1e-30:
            return float("nan")
        return a / b

    s1_core = h20[CORE]["s1"]
    s1_sh = h20[SHOULDER]["s1"]
    fn_core = dem[CORE]["sumFn_pos"]
    fn_sh = dem[SHOULDER]["sumFn_pos"]

    # Does continuum s1 have a local max in 20_40 vs neighbors?
    s1_bins = [h20[n]["s1"] for n, _, _ in DB_BINS]
    names = [n for n, _, _ in DB_BINS]
    i_sh = names.index(SHOULDER)
    cont_shoulder_local = (
        s1_bins[i_sh] == s1_bins[i_sh]
        and (s1_bins[i_sh - 1] != s1_bins[i_sh - 1] or s1_bins[i_sh] >= s1_bins[i_sh - 1])
        and (s1_bins[i_sh + 1] != s1_bins[i_sh + 1] or s1_bins[i_sh] >= s1_bins[i_sh + 1])
        and i_sh == max(range(len(s1_bins)), key=lambda i: s1_bins[i] if s1_bins[i] == s1_bins[i] else -1e300)
    )
    # actually: local max among interior (not absolute peak at core)
    cont_sh_ge_neighbors = (
        s1_sh == s1_sh
        and s1_sh >= h20["10_20"]["s1"]
        and s1_sh >= h20["40_60"]["s1"]
    )
    dem_sh_local = (
        fn_sh >= dem["10_20"]["sumFn_pos"] and fn_sh >= dem["40_60"]["sumFn_pos"]
    )

    return dict(
        label=label,
        missing=False,
        step=step,
        vtk_step=vtk_step,
        P=P,
        dem=dem,
        h20=h20,
        hb=hb,
        peak_s1_db=peak_s1[1] if peak_s1 else float("nan"),
        peak_s1_yf=peak_s1[2] if peak_s1 else float("nan"),
        peak_sxx_db=peak_sxx[1] if peak_sxx else float("nan"),
        dem_peak_bin=dem_peak_bin,
        dem_peak_val=dem_peak_val,
        ratio_s1_core_sh=safe_ratio(s1_core, s1_sh),
        ratio_fn_core_sh=safe_ratio(fn_core, fn_sh),
        cont_sh_ge_neighbors=cont_sh_ge_neighbors,
        dem_sh_local=dem_sh_local,
        norm_s1=norm_map(h20, "s1"),
        norm_sxx=norm_map(h20, "sxx"),
        norm_fn=norm_map(
            {b: {"sumFn_pos": dem[b]["sumFn_pos"]} for b, _, _ in DB_BINS},
            "sumFn_pos",
        ),
        # fine peak: argmax s1 among db in (0.05, 0.95) excluding contact singularity zone
        prof20=prof20,
    )


def pooled(results, getter):
    vs = [getter(r) for r in results if not r.get("missing")]
    vs = [v for v in vs if v == v]
    return sum(vs) / len(vs) if vs else float("nan")


def main():
    results = [analyze(l, d) for l, d in CASES]
    ok = [r for r in results if not r.get("missing")]
    print(
        f"=== Hondros vs DEM shape @ first_break_pre  "
        f"N={len(ok)}  alpha={ALPHA_DEG}deg  alpha_band={math.degrees(ALPHA_BAND):.2f}deg ===\n"
    )

    # Continuum reference shape (P-independent when normalized)
    print("=== Continuum Hondros on diameter (normalized by max; P-cancel) ===")
    href = bin_hondros(hondros_profile(1.0, ALPHA))
    href0 = bin_hondros(hondros_profile(1.0, 1e-12))  # alpha->0 flat tension limit
    ns1 = norm_map(href, "s1")
    nsxx = norm_map(href, "sxx")
    nsyy_abs = norm_map(href, "syy", absval=True)
    print(f"  --- alpha={ALPHA_DEG:.0f} deg (driver) ---")
    print(
        f"  {'bin':>6} {'s1/max':>9} {'sxx/max':>9} {'|syy|/max':>9} "
        f"{'s1':>9} {'sxx':>9} {'syy':>9}"
    )
    for name, _, _ in DB_BINS:
        print(
            f"  {name:>6} {fmt(ns1[name])} {fmt(nsxx[name])} {fmt(nsyy_abs[name])} "
            f"{fmt(href[name]['s1'])} {fmt(href[name]['sxx'])} {fmt(href[name]['syy'])}"
        )
    peak_ref = peak_db_of_field(hondros_profile(1.0, ALPHA), "s1", tensile_only=True)
    # restrict peak search to db in [0.05, 0.95] to avoid endpoint clamp
    prof_mid = [r for r in hondros_profile(1.0, ALPHA) if 0.05 <= r["db"] <= 0.95]
    peak_mid = peak_db_of_field(prof_mid, "s1", tensile_only=True)
    print(
        f"  argmax(s1) all: db={peak_ref[1]:.3f} |y|/Rd={peak_ref[2]:.3f}; "
        f"in db[0.05,0.95]: db={peak_mid[1]:.3f} |y|/Rd={peak_mid[2]:.3f}"
    )
    print(
        f"  s1(core60p)/s1(20_40)={href[CORE]['s1']/href[SHOULDER]['s1']:.3f}  "
        f"s1(20_40)/s1(10_20)={href[SHOULDER]['s1']/href['10_20']['s1']:.3f}  "
        f"s1(20_40)/s1(05_10)={href[SHOULDER]['s1']/href['05_10']['s1']:.3f}"
    )
    print(
        f"  20_40 is local max vs 10_20&40_60? "
        f"{href[SHOULDER]['s1'] >= href['10_20']['s1'] and href[SHOULDER]['s1'] >= href['40_60']['s1']}"
    )
    print(f"  --- alpha->0 concentrated limit (s1 flat on diameter) ---")
    ns1_0 = norm_map(href0, "s1")
    for name, _, _ in DB_BINS:
        print(f"  {name:>6} s1/max={fmt(ns1_0[name])}  s1={fmt(href0[name]['s1'])}")

    print("\n=== Per-case peak location & core/shoulder ratios ===")
    print(
        f"  {'case':<16} {'P':>9} {'DEM_peak':>9} {'s1_db':>7} "
        f"{'s1_c/sh':>9} {'Fn+_c/sh':>9} {'DEM_shLoc':>9}"
    )
    for r in ok:
        print(
            f"  {r['label']:<16} {fmt(r['P'])} {r['dem_peak_bin']:>9} "
            f"{r['peak_s1_db']:7.3f} {fmt(r['ratio_s1_core_sh'])} "
            f"{fmt(r['ratio_fn_core_sh'])} {str(r['dem_sh_local']):>9}"
        )

    print("\n=== Shape profiles (pooled mean of per-case /max normalization) ===")
    print(f"  {'bin':>6} {'DEM_Fn+':>9} {'H_s1':>9} {'H_sxx':>9} {'DEM_SFn-':>9} {'H_|syy|':>9}")
    # DEM SFn- normalized by max |SFn-|
    for name, _, _ in DB_BINS:
        dem_fn = pooled(ok, lambda r, n=name: r["norm_fn"][n])
        h_s1 = ns1[name]  # P-cancel, same for all
        h_sxx = nsxx[name]
        # mean |SFn-| / max
        def neg_norm(r, n=name):
            vals = {b: abs(r["dem"][b]["sumFn_neg"]) for b, _, _ in DB_BINS}
            mxv = max(vals.values()) if vals else 0.0
            return vals[n] / mxv if mxv > 0 else float("nan")

        dem_neg = pooled(ok, neg_norm)
        print(
            f"  {name:>6} {fmt(dem_fn)} {fmt(h_s1)} {fmt(h_sxx)} "
            f"{fmt(dem_neg)} {fmt(nsyy_abs[name])}"
        )

    print("\n=== Orient share of DEM SigmaFn+ (pooled) ===")
    for name in ("10_20", "20_40", "40_60", "60p"):
        parts = []
        for og in ORIENTS:
            v = pooled(ok, lambda r, n=name, o=og: r["dem"][n]["shares"][o])
            parts.append(f"{og}={v:.2f}")
        print(f"  {name}: " + " ".join(parts))

    # alpha sensitivity on peak
    peak_b = peak_db_of_field(hondros_profile(1.0, ALPHA_BAND), "s1", tensile_only=True)
    print(
        f"\n=== Alpha sensitivity: argmax(s1) @20deg db={peak_ref[1]:.3f}; "
        f"@band {math.degrees(ALPHA_BAND):.1f}deg db={peak_b[1]:.3f} ==="
    )

    # Verdict
    n_dem_sh = sum(1 for r in ok if r["dem_peak_bin"] == SHOULDER)
    n_dem_sh_loc = sum(1 for r in ok if r["dem_sh_local"])
    cont_peak_db = peak_mid[1]
    cont_peak_in_shoulder = 0.20 <= cont_peak_db < 0.40
    cont_peak_in_core = cont_peak_db >= 0.40
    cont_sh_is_local = (
        href[SHOULDER]["s1"] >= href["10_20"]["s1"]
        and href[SHOULDER]["s1"] >= href["40_60"]["s1"]
    )
    # alpha->0: flat s1 => any DEM shoulder peak is excess relative to concentrated theory
    flat_s1 = all(
        abs(ns1_0[n] - 1.0) < 0.05 or ns1_0[n] != ns1_0[n]
        for n, _, _ in DB_BINS
        if n != "00_05"
    )
    mean_fn_ratio = pooled(ok, lambda r: r["ratio_fn_core_sh"])
    mean_s1_ratio = href[CORE]["s1"] / href[SHOULDER]["s1"]

    print("\n=== Verdict (shape only) ===")
    print(
        f"  Continuum argmax(s1) @alpha={ALPHA_DEG:.0f}: db/Rd={cont_peak_db:.3f} "
        f"(|y|/Rd={peak_mid[2]:.3f}) "
        f"zone={'shoulder' if cont_peak_in_shoulder else ('core' if cont_peak_in_core else 'near-plate')}"
    )
    print(
        f"  Continuum 20_40 local max vs neighbors? {cont_sh_is_local}; "
        f"global shoulder peak? {cont_peak_in_shoulder}"
    )
    print(
        f"  alpha->0 diameter s1 flat? {flat_s1} "
        f"(classical Brazilian: center not a geometric peak, tension nearly uniform)"
    )
    print(
        f"  DEM SigmaFn+ peak in 20_40: {n_dem_sh}/{len(ok)}; "
        f"local max vs neighbors: {n_dem_sh_loc}/{len(ok)}"
    )
    print(
        f"  Ratio core/shoulder: continuum s1={mean_s1_ratio:.3f}  "
        f"DEM SigmaFn+={mean_fn_ratio:.3f}"
    )
    # mismatch score: continuum declines 10_20->20_40 while DEM rises
    cont_declines = href[SHOULDER]["s1"] < href["10_20"]["s1"]
    dem_rises = pooled(ok, lambda r: r["norm_fn"]["20_40"]) > pooled(
        ok, lambda r: r["norm_fn"]["10_20"]
    )
    print(
        f"  Shape mismatch flag: continuum s1 declines into 20_40? {cont_declines}; "
        f"DEM SigmaFn+ rises into 20_40? {dem_rises}"
    )
    if cont_declines and dem_rises and n_dem_sh_loc >= len(ok) - 1:
        print(
            "  CONCLUSION: finite-alpha Hondros s1 peaks nearer the plate "
            f"(db~{cont_peak_db:.2f}) and already declines through 0.2-0.4; "
            "DEM instead forms a stable SigmaFn+ maximum in 0.2-0.4 (H-dominated). "
            "Relative to Brazilian theory this shoulder tensile band is a "
            "discrete-corridor C->H-T false peak (not the continuum sigma1 max location)."
        )
    elif cont_peak_in_core and n_dem_sh >= len(ok) - 1:
        print(
            "  CONCLUSION: continuum s1 max is core-ward; DEM peaks at shoulder. "
            "Strong false-peak claim vs Brazilian theory."
        )
    elif flat_s1 and n_dem_sh >= len(ok) - 1:
        print(
            "  CONCLUSION: concentrated Hondros has flat diameter tension; "
            "DEM shoulder SigmaFn+ peak is excess structure absent from alpha->0 theory."
        )
    else:
        print(
            "  CONCLUSION: partial mismatch — continuum near-plate tension elevation "
            "exists under finite alpha, but DEM relocates/amplifies the tensile "
            "budget into the 0.2-0.4 H-band rather than tracking continuum argmax(s1)."
        )


if __name__ == "__main__":
    main()
