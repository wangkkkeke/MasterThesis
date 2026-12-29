# -*- coding: utf-8 -*-
"""Read-only local FF bond strength audit: 5seed x strip/v2."""
import csv
import math
import importlib.util
from pathlib import Path
from collections import defaultdict

spec = importlib.util.spec_from_file_location(
    "pks", "tools/puredem_prebreak_strata_kinematics.py"
)
pks = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pks)
parse_vtk = pks.parse_vtk_unstructured

RD = 0.05
FT = 500.0
FF = 2
AX, AY, SH, Y0, Y1 = 0.5, 0.75, 0.25, 0.75, 0.98
SEEDS = [20260819, 20260820, 20260821, 20260822, 20260823]
ROOT = Path("Result")


def zone(yf):
    if yf >= 0.80:
        return "polar"
    if yf >= 0.30:
        return "mid"
    return "core"


def in_v2(x, y):
    if (x / (AX * RD)) ** 2 + (y / (AY * RD)) ** 2 <= 1 + 1e-12:
        return True
    return (
        abs(x) <= SH * RD + 1e-12
        and Y0 * RD - 1e-12 <= abs(y) <= Y1 * RD + 1e-12
    )


def in_strip(x, y):
    return abs(x) <= 0.0125 + 1e-12


def in_stem(x, y):
    return (
        abs(x) <= SH * RD + 1e-12
        and Y0 * RD - 1e-12 <= abs(y) <= Y1 * RD + 1e-12
    )


def pct(xs, p):
    if not xs:
        return float("nan")
    s = sorted(xs)
    k = (len(s) - 1) * p
    i = int(math.floor(k))
    j = min(i + 1, len(s) - 1)
    w = k - i
    return s[i] * (1 - w) + s[j] * w


def mean(xs):
    return sum(xs) / len(xs) if xs else float("nan")


def load_particle_radii(part_vtk):
    pts, _, _, pd = parse_vtk(part_vtk)
    sid = [int(v) for v in pd.get("sphere_id", range(len(pts)))]
    rad = pd.get("radius", [0.0] * len(pts))
    return {sid[i]: float(rad[i]) for i in range(len(pts))}, sid


def build_ff_graph(cells, cd):
    n = len(cells)
    ptype = cd.get("bond_pair_type", [0] * n)
    active = cd.get("bond_active", [1] * n)
    adj = defaultdict(set)
    for k in range(n):
        if int(ptype[k]) != FF or int(active[k]) != 1:
            continue
        ids = cells[k]
        if len(ids) < 2:
            continue
        i, j = ids[0], ids[1]
        adj[i].add(j)
        adj[j].add(i)
    return adj


def zff_counts(adj, i, j):
    z1_i = len(adj.get(i, []))
    z1_j = len(adj.get(j, []))
    z2_i = set()
    for nb in adj.get(i, []):
        z2_i.update(adj.get(nb, []))
    z2_i.discard(i)
    z2_j = set()
    for nb in adj.get(j, []):
        z2_j.update(adj.get(nb, []))
    z2_j.discard(j)
    return z1_i, z1_j, len(z2_i), len(z2_j)


def load_case(base, mode):
    br = list(
        csv.DictReader(open(base / "monitor/ff_break_at_time.csv", encoding="utf-8"))
    )[0]
    step = int(float(br["step"]))
    fb_id = int(float(br["bond"]))
    fb_y = abs(float(br["y_over_Rd"]))
    fb_reg = br["region"]
    b0 = base / "vtk/Bond_step_000000.vtk"
    p0 = base / "vtk/Particle_step_000000.vtk"
    pts, cells, cd, _ = parse_vtk(b0)
    radii, sid_pt = load_particle_radii(p0)
    adj = build_ff_graph(cells, cd)
    L0s = cd.get("bond_L0", [0.0] * len(cells))
    kns = cd.get("bond_kn", [0.0] * len(cells))
    bids = cd.get("bond_id", list(range(len(cells))))
    ptype = cd.get("bond_pair_type", [0] * len(cells))
    active = cd.get("bond_active", [1] * len(cells))

    snap = {}
    with open(base / "monitor/ff_bond_snap.csv", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if r.get("tag") != "first_break_pre":
                continue
            snap[int(float(r["bond"]))] = r

    records = []
    for k in range(len(cells)):
        if int(ptype[k]) != FF or int(active[k]) != 1:
            continue
        ids = cells[k]
        if len(ids) < 2:
            continue
        i, j = ids[0], ids[1]
        x0, y0, _ = pts[i]
        x1, y1, _ = pts[j]
        mx, my = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
        if mode == "v2" and not in_v2(mx, my):
            continue
        if mode == "strip" and not in_strip(mx, my):
            continue
        Ri = radii.get(sid_pt[i], float("nan"))
        Rj = radii.get(sid_pt[j], float("nan"))
        Rb = min(Ri, Rj) if Ri == Ri and Rj == Rj else float("nan")
        A = math.pi * Rb * Rb if Rb == Rb else float("nan")
        L0 = float(L0s[k])
        kn = float(kns[k])
        ft = FT
        lc = ft / kn if kn > 0 else float("nan")
        ftA = ft / A if A > 0 and A == A else float("nan")
        dx, dy = x1 - x0, y1 - y0
        ln = math.hypot(dx, dy)
        nx, ny = (dx / ln, dy / ln) if ln > 1e-18 else (1.0, 0.0)
        bid = int(bids[k])
        z1i, z1j, z2i, z2j = zff_counts(adj, i, j)
        yf = abs(my) / RD
        rec = dict(
            bid=bid,
            mx=mx,
            my=my,
            yf=yf,
            zone=zone(yf),
            stem=in_stem(mx, my),
            Ri=Ri,
            Rj=Rj,
            Rb=Rb,
            A=A,
            L0=L0,
            kn=kn,
            ft=ft,
            lc=lc,
            ftA=ftA,
            nx=abs(nx),
            ny=abs(ny),
            RiRj=(Ri / Rj if Rj > 1e-18 else float("nan")),
            z1i=z1i,
            z1j=z1j,
            z1min=min(z1i, z1j),
            z2min=min(z2i, z2j),
            is_fb=(bid == fb_id),
        )
        if bid in snap:
            fn = float(snap[bid]["fn"])
            rec["fn"] = fn
            rec["util"] = fn / ft if fn > 0 else 0.0
            rec["util_raw"] = float(snap[bid]["fn_over_ft"])
        else:
            rec["fn"] = float("nan")
            rec["util"] = float("nan")
            rec["util_raw"] = float("nan")
        records.append(rec)
    return dict(
        records=records,
        step=step,
        fb_id=fb_id,
        fb_y=fb_y,
        fb_reg=fb_reg,
    )


def summarize(recs, keys=None):
    keys = keys or ["Rb", "L0", "lc", "ftA", "kn", "util", "z1min", "z2min", "RiRj"]
    out = {"n": len(recs)}
    for key in keys:
        xs = [r[key] for r in recs if r.get(key) == r.get(key)]
        out[f"{key}_p5"] = pct(xs, 0.05)
        out[f"{key}_p50"] = pct(xs, 0.5)
        out[f"{key}_p95"] = pct(xs, 0.95)
        out[f"{key}_mean"] = mean(xs)
    return out


def zone_table(recs):
    rows = {}
    for z in ("core", "mid", "polar"):
        sub = [r for r in recs if r["zone"] == z]
        if not sub:
            continue
        rows[z] = dict(
            n=len(sub),
            ftA_p5=pct([r["ftA"] for r in sub if r["ftA"] == r["ftA"]], 0.05),
            ftA_p50=pct([r["ftA"] for r in sub if r["ftA"] == r["ftA"]], 0.5),
            ftA_p95=pct([r["ftA"] for r in sub if r["ftA"] == r["ftA"]], 0.95),
            lc_p50=pct([r["lc"] for r in sub if r["lc"] == r["lc"]], 0.5),
            Rb_p50=pct([r["Rb"] for r in sub if r["Rb"] == r["Rb"]], 0.5),
            L0_p50=pct([r["L0"] for r in sub if r["L0"] == r["L0"]], 0.5),
            util_p95=pct([r["util"] for r in sub if r["util"] == r["util"]], 0.95),
        )
    return rows


def y_bins(recs, edges):
    out = []
    for a, b in zip(edges[:-1], edges[1:]):
        sub = [r for r in recs if a <= r["yf"] < b]
        if not sub:
            continue
        out.append(
            dict(
                yf=f"{a:.2f}-{b:.2f}",
                n=len(sub),
                ftA_p50=pct([r["ftA"] for r in sub], 0.5),
                ftA_p95=pct([r["ftA"] for r in sub], 0.95),
                lc_p50=pct([r["lc"] for r in sub], 0.5),
                util_p95=pct([r["util"] for r in sub], 0.95),
            )
        )
    return out


def dirnames(seed):
    s = f"s{seed}u"
    return (
        f"BR2_BPM_L3XBC_PUREDEM_Rbase_band025_{s}",
        f"BR2_BPM_L3XBC_PUREDEM_patch_v2_brk_{s}",
    )


print("=" * 72)
print("LOCAL BOND STRENGTH AUDIT | 5seed x strip/v2 @ first_break_pre")
print("=" * 72)

pool_polar_core = []
pool_top_all = []
judgments = []
kn_checks = []
YEDGES = [0.0, 0.30, 0.50, 0.70, 0.80, 0.90, 1.01]

for seed in SEEDS:
    strip_dir, v2_dir = dirnames(seed)
    print(f"\n### SEED {seed} ###")
    ds = dv = None
    for tag, dirname, mode in [
        ("strip", strip_dir, "strip"),
        ("v2", v2_dir, "v2"),
    ]:
        d = load_case(ROOT / dirname, mode)
        if tag == "strip":
            ds = d
        else:
            dv = d
        recs = d["records"]
        kns = sorted(set(round(r["kn"], 1) for r in recs))
        fts = sorted(set(round(r["ft"], 1) for r in recs))
        kn_checks.append((seed, tag, len(kns), kns, len(fts), fts))
        tens = [r for r in recs if r["util"] == r["util"]]
        top = sorted(tens, key=lambda r: -r["util"])[:20]
        all_sum = summarize(recs)
        top_sum = summarize(top)
        zt = zone_table(recs)
        print(
            f"  [{tag}] nFF={len(recs)} fb={d['fb_id']}@{d['fb_reg']} "
            f"|Y|/Rd={d['fb_y']:.3f} step={d['step']}"
        )
        print(
            f"    ALL  Rb={all_sum['Rb_p50']:.4e} L0={all_sum['L0_p50']:.4e} "
            f"lc={all_sum['lc_p50']:.3e} ftA={all_sum['ftA_p50']:.3e} "
            f"util_p95={all_sum['util_p95']:.3f}"
        )
        print(
            f"    TOP20 Rb={top_sum['Rb_p50']:.4e} ftA={top_sum['ftA_p50']:.3e} "
            f"lc={top_sum['lc_p50']:.3e} util_p95={top_sum['util_p95']:.3f}"
        )
        if tag == "v2" and all_sum["ftA_p50"] > 0:
            pool_top_all.append(top_sum["ftA_p50"] / all_sum["ftA_p50"])
        for z in ("core", "mid", "polar"):
            if z not in zt:
                continue
            r = zt[z]
            print(
                f"    {z:5s} n={r['n']:3d} ftA_p50={r['ftA_p50']:.3e} "
                f"Rb={r['Rb_p50']:.4e} L0={r['L0_p50']:.4e} util_p95={r['util_p95']:.3f}"
            )
        if tag == "v2":
            stem = [r for r in recs if r["stem"]]
            non = [r for r in recs if not r["stem"]]
            if stem:
                print(
                    f"    stem  n={len(stem)} ftA_p50={pct([r['ftA'] for r in stem],0.5):.3e} "
                    f"util_p95={pct([r['util'] for r in stem],0.95):.3f}"
                )
            if non:
                print(
                    f"    ellip n={len(non)} ftA_p50={pct([r['ftA'] for r in non],0.5):.3e} "
                    f"util_p95={pct([r['util'] for r in non],0.95):.3f}"
                )
            print("    y-bins (v2):")
            for b in y_bins(recs, YEDGES):
                print(
                    f"      |y|/Rd {b['yf']} n={b['n']:3d} "
                    f"ftA_p50={b['ftA_p50']:.3e} util_p95={b['util_p95']:.3f}"
                )

    zs = zone_table(ds["records"])
    zv = zone_table(dv["records"])
    pf, cf = (
        zv.get("polar", {}).get("ftA_p50", float("nan")),
        zv.get("core", {}).get("ftA_p50", float("nan")),
    )
    pu, cu = (
        zv.get("polar", {}).get("util_p95", float("nan")),
        zv.get("core", {}).get("util_p95", float("nan")),
    )
    pool_polar_core.append(pf / cf if cf == cf and cf > 0 else float("nan"))
    if pf < cf * 0.92:
        j = "A"
    elif abs(pf - cf) / cf < 0.08 and pu > cu + 0.08:
        j = "B"
    else:
        j = "mix"
    judgments.append((seed, j, pf / cf, pu, cu, len(dv["records"]) - len(ds["records"])))
    print(
        f"  [v2 polar/core] ftA ratio={pf/cf:.3f} util_p95={pu:.3f}/{cu:.3f} "
        f"dnFF={len(dv['records'])-len(ds['records']):+d} -> {j}"
    )

print("\n" + "=" * 72)
print("CROSS-SEED SUMMARY")
print(f"{'seed':>10} {'hint':>4} {'pol/core ftA':>12} {'pol util':>8} {'core util':>9} {'dnFF':>5}")
for seed, j, ratio, pu, cu, dn in judgments:
    print(f"{seed:10d} {j:>4} {ratio:12.3f} {pu:8.3f} {cu:9.3f} {dn:+5d}")

print(f"\npolar/core ftA ratio mean={mean(pool_polar_core):.3f}")
print(f"top20/all ftA ratio mean(v2)={mean(pool_top_all):.3f}")

print("\nkn/Ft uniformity:")
for seed, tag, nk, kns, nf, fts in kn_checks:
    print(f"  {seed} {tag}: kn_unique={nk} {kns[:2]} ft_unique={nf} {fts}")

nA = sum(1 for _, j, *_ in judgments if j == "A")
nB = sum(1 for _, j, *_ in judgments if j == "B")
print(f"\nPer-seed hints: A={nA}/5  B={nB}/5  mix={5-nA-nB}/5")
print("CS nominal: kn=2.4e8, Ft=500 -> lc=2.083e-6 m identical if uniform.")
print("Ft/A varies only via Rb=min(Ri,Rj): larger Rb => lower Ft/A (weaker stress threshold).")
