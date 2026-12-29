# -*- coding: utf-8 -*-
"""Read-only prebreak strain-bin audit: 5seed x strip025/V2."""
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
AX, AY, SH, Y0, Y1 = 0.5, 0.75, 0.25, 0.75, 0.98
SEEDS = [20260819, 20260820, 20260821, 20260822, 20260823]
Y_BINS = [
    ("0.0-0.2", 0.0, 0.2),
    ("0.2-0.4", 0.2, 0.4),
    ("0.4-0.6", 0.4, 0.6),
    ("0.6-0.8", 0.6, 0.8),
    ("0.8-1.0", 0.8, 1.01),
]
ROOT = Path("Result")


def in_v2(x, y):
    if (x / (AX * RD)) ** 2 + (y / (AY * RD)) ** 2 <= 1 + 1e-12:
        return True
    return (
        abs(x) <= SH * RD + 1e-12
        and Y0 * RD - 1e-12 <= abs(y) <= Y1 * RD + 1e-12
    )


def in_strip(x, y):
    return abs(x) <= 0.0125 + 1e-12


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


def spearman(xs, ys):
    n = len(xs)
    if n < 3:
        return float("nan")

    def ranks(a):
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

    rx, ry = ranks(xs), ranks(ys)
    mx, my = mean(rx), mean(ry)
    num = sum((rx[i] - mx) * (ry[i] - my) for i in range(n))
    denx = math.sqrt(sum((rx[i] - mx) ** 2 for i in range(n)))
    deny = math.sqrt(sum((ry[i] - my) ** 2 for i in range(n)))
    if denx < 1e-18 or deny < 1e-18:
        return float("nan")
    return num / (denx * deny)


def ybin(yf):
    for name, lo, hi in Y_BINS:
        if lo <= yf < hi:
            return name
    return Y_BINS[-1][0]


def build_ff_adj(cells, ptype, active):
    adj = defaultdict(set)
    for k, ids in enumerate(cells):
        if int(ptype[k]) != FF or int(active[k]) != 1 or len(ids) < 2:
            continue
        i, j = ids[0], ids[1]
        adj[i].add(j)
        adj[j].add(i)
    return adj


def load_case(dirname, mode):
    """Topology from Bond step0 (break dump drops FB bond); kinematics at break."""
    base = ROOT / dirname
    br = next(
        csv.DictReader(open(base / "monitor/ff_break_at_time.csv", encoding="utf-8"))
    )
    break_step = int(float(br["step"]))
    fb_id = int(float(br["bond"]))
    fb_y = abs(float(br["y_over_Rd"]))
    fb_reg = br["region"]

    avail = pks.list_bond_steps(base / "vtk")
    # particle dump at break (exact)
    part_cands = [s for s in avail if s <= break_step]
    step = max(part_cands) if part_cands else break_step
    # if break dump exists for particles, prefer break_step
    pp_break = base / "vtk" / f"Particle_step_{break_step:06d}.vtk"
    if pp_break.is_file():
        step = break_step
        pp = pp_break
    else:
        pp = base / "vtk" / f"Particle_step_{step:06d}.vtk"
    p0 = base / "vtk" / "Particle_step_000000.vtk"
    b0 = base / "vtk" / "Bond_step_000000.vtk"
    if not b0.is_file() or not pp.is_file() or not p0.is_file():
        raise FileNotFoundError(f"missing vtk for {dirname}")

    # topology + L0 from step0 (includes first-break bond)
    pts0, cells, cd, _ = pks.parse_vtk_unstructured(b0)
    ptype = cd.get("bond_pair_type", [0] * len(cells))
    active0 = cd.get("bond_active", [1] * len(cells))
    L0s = cd.get("bond_L0", [0.0] * len(cells))
    bids = cd.get("bond_id", list(range(len(cells))))
    adj = build_ff_adj(cells, ptype, active0)

    # positions at break
    ptsb, _, _, pdb = pks.parse_vtk_unstructured(pp)
    Umap = pks.load_particle_U(p0, pp)  # key=sphere_id (=index here)

    snap = {}
    with open(base / "monitor/ff_bond_snap.csv", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if r.get("tag") != "first_break_pre":
                continue
            snap[int(float(r["bond"]))] = r

    records = []
    for k, ids in enumerate(cells):
        if int(ptype[k]) != FF or int(active0[k]) != 1 or len(ids) < 2:
            continue
        bid = int(bids[k])
        # only bonds present in first_break_pre snap (still tracked pre-break)
        if bid not in snap:
            continue
        i, j = ids[0], ids[1]
        # domain membership on step0 midpoint (packing geometry)
        xa, ya, _ = pts0[i]
        xb, yb0, _ = pts0[j]
        mx0, my0 = 0.5 * (xa + xb), 0.5 * (ya + yb0)
        if mode == "v2" and not in_v2(mx0, my0):
            continue
        if mode == "strip" and not in_strip(mx0, my0):
            continue
        # kinematics at break from particle positions
        x0, y0, _ = ptsb[i]
        x1, y1, _ = ptsb[j]
        mx, my = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
        dx, dy = x1 - x0, y1 - y0
        L = math.hypot(dx, dy)
        nx, ny = (dx / L, dy / L) if L > 1e-18 else (1.0, 0.0)
        L0 = float(L0s[k])
        if L0 < 1e-18:
            # fallback rest length from step0 positions
            xa, ya, _ = pts0[i]
            xb, yb, _ = pts0[j]
            L0 = math.hypot(xb - xa, yb - ya)
        dL = L - L0
        dLp = dL if dL > 0 else 0.0
        util = float(snap[bid]["fn_over_ft"])
        fn = float(snap[bid]["fn"])
        ui = Umap.get(i, dict(ux=0.0, uy=0.0))
        uj = Umap.get(j, dict(ux=0.0, uy=0.0))
        dUx = ui["ux"] - uj["ux"]
        dUy = ui["uy"] - uj["uy"]
        dU = math.hypot(dUx, dUy)
        dUn = abs(dUx * nx + dUy * ny)
        z1i, z1j = len(adj[i]), len(adj[j])
        records.append(
            dict(
                bid=bid,
                yf=abs(my) / RD,
                yb=ybin(abs(my) / RD),
                ogr=pks.orient_group(nx, ny),
                L0=L0,
                dL=dL,
                dLp=dLp,
                dL_L0=(dL / L0 if L0 > 1e-18 else float("nan")),
                fn=fn,
                util=util if util > 0 else 0.0,
                util_raw=util,
                tensile=(util > 0),
                dU=dU,
                dUx=abs(dUx),
                dUy=abs(dUy),
                dUn=dUn,
                z1min=min(z1i, z1j),
                z1mean=0.5 * (z1i + z1j),
                is_fb=(bid == fb_id),
            )
        )
    return dict(
        records=records,
        step=step,
        break_step=break_step,
        fb_id=fb_id,
        fb_y=fb_y,
        fb_reg=fb_reg,
    )


def stats_rows(rows, dlp_only_tens=True):
    tens = [r for r in rows if r["util"] > 0]
    dlp = [r["dLp"] for r in (tens if dlp_only_tens else rows) if r["dLp"] > 0]
    if not dlp:
        dlp = [r["dLp"] for r in rows if r["dLp"] > 0]
    dL_L0 = [r["dL_L0"] for r in tens if r["dL_L0"] == r["dL_L0"]]
    utils = [r["util"] for r in tens]
    return dict(
        N=len(rows),
        Nt=len(tens),
        mean_dLp=mean(dlp),
        p50_dLp=pct(dlp, 0.5),
        p90_dLp=pct(dlp, 0.9),
        p95_dLp=pct(dlp, 0.95),
        max_dLp=max(dlp) if dlp else float("nan"),
        mean_dL_L0=mean(dL_L0),
        p95_util=pct(utils, 0.95),
        p50_dU=pct([r["dU"] for r in rows], 0.5),
        p95_dU=pct([r["dU"] for r in rows], 0.95),
        p50_dUy=pct([r["dUy"] for r in rows], 0.5),
        p95_dUy=pct([r["dUy"] for r in rows], 0.95),
        p50_dUx=pct([r["dUx"] for r in rows], 0.5),
        p95_dUx=pct([r["dUx"] for r in rows], 0.95),
        p50_dUn=pct([r["dUn"] for r in rows], 0.5),
        p95_dUn=pct([r["dUn"] for r in rows], 0.95),
        p50_z=pct([r["z1min"] for r in rows], 0.5),
        p95_z=pct([r["z1min"] for r in rows], 0.95),
    )


def fnum(x, fmt=".3e"):
    if x != x:
        return "nan"
    return format(x, fmt)


print("=" * 78)
print("PREBREAK STRAIN-BIN AUDIT | 5seed x strip025/V2 @ first_break_pre")
print("=" * 78)

case_summaries = []
pair_pool = []  # for Spearman across bonds pooled? user asked cross-case Spearman of ΔL+ vs |ΔU|
case_spearman = []
fb_tail = []

for seed in SEEDS:
    for tag, pre, mode in [
        ("strip", "Rbase_band025", "strip"),
        ("v2", "patch_v2_brk", "v2"),
    ]:
        dirname = f"BR2_BPM_L3XBC_PUREDEM_{pre}_s{seed}u"
        d = load_case(dirname, mode)
        recs = d["records"]
        print(
            f"\n### seed={seed} [{tag}] nFF={len(recs)} "
            f"fb={d['fb_id']}@{d['fb_reg']} |Y|/Rd={d['fb_y']:.3f} "
            f"vtk_step={d['step']} (break={d['break_step']})"
        )
        by_bin = {}
        for name, lo, hi in Y_BINS:
            sub = [r for r in recs if name == r["yb"]]
            st = stats_rows(sub)
            by_bin[name] = st
            print(
                f"  y={name} N={st['N']:3d} Nt={st['Nt']:3d} "
                f"meanΔL+={fnum(st['mean_dLp'])} "
                f"P50/90/95/max={fnum(st['p50_dLp'])}/{fnum(st['p90_dLp'])}/"
                f"{fnum(st['p95_dLp'])}/{fnum(st['max_dLp'])} "
                f"meanΔL/L0={fnum(st['mean_dL_L0'])} P95(Fn/Ft)={fnum(st['p95_util'],'.3f')}"
            )
            print(
                f"         |ΔU|50/95={fnum(st['p50_dU'])}/{fnum(st['p95_dU'])} "
                f"|ΔUy|={fnum(st['p50_dUy'])}/{fnum(st['p95_dUy'])} "
                f"|ΔUx|={fnum(st['p50_dUx'])}/{fnum(st['p95_dUx'])} "
                f"Zff50/95={fnum(st['p50_z'],'.1f')}/{fnum(st['p95_z'],'.1f')}"
            )
            for og in ("V", "O", "H"):
                ogsub = [r for r in sub if r["ogr"] == og]
                if not ogsub:
                    continue
                ost = stats_rows(ogsub)
                print(
                    f"         {og}: N={ost['N']:3d} Nt={ost['Nt']:3d} "
                    f"P95ΔL+={fnum(ost['p95_dLp'])} P95(Fn/Ft)={fnum(ost['p95_util'],'.3f')} "
                    f"P95|ΔU|={fnum(ost['p95_dU'])}"
                )

        core = by_bin["0.0-0.2"]
        outer = by_bin["0.8-1.0"]
        r_dLp = (
            outer["p95_dLp"] / core["p95_dLp"]
            if core["p95_dLp"] == core["p95_dLp"] and core["p95_dLp"] > 0
            else float("nan")
        )
        r_dU = (
            outer["p95_dU"] / core["p95_dU"]
            if core["p95_dU"] == core["p95_dU"] and core["p95_dU"] > 0
            else float("nan")
        )
        r_util = (
            outer["p95_util"] / core["p95_util"]
            if core["p95_util"] == core["p95_util"] and core["p95_util"] > 0
            else float("nan")
        )
        # residual amplification: (dLp ratio) / (dU ratio)
        amp = r_dLp / r_dU if r_dU == r_dU and r_dU > 0 else float("nan")

        # per-bond Spearman within case (tensile)
        tens = [r for r in recs if r["dLp"] > 0]
        sp = spearman([r["dLp"] for r in tens], [r["dU"] for r in tens])
        case_spearman.append((seed, tag, sp, len(tens)))
        pair_pool.extend((r["dLp"], r["dU"], r["util"], r["dUn"]) for r in tens)

        # first-break in ΔL+ tail?
        fb = next((r for r in recs if r["is_fb"]), None)
        if fb:
            local = [r for r in recs if r["yb"] == fb["yb"] and r["dLp"] > 0]
            if local:
                ranked = sorted(local, key=lambda r: -r["dLp"])
                rank = next(i for i, r in enumerate(ranked) if r["bid"] == fb["bid"]) + 1
                pct_tail = rank / len(ranked)
                in_top5 = rank <= max(1, int(math.ceil(0.05 * len(ranked))))
                in_top10 = rank <= max(1, int(math.ceil(0.10 * len(ranked))))
            else:
                rank = pct_tail = float("nan")
                in_top5 = in_top10 = False
            fb_tail.append(
                (
                    seed,
                    tag,
                    fb["yb"],
                    fb["dLp"],
                    fb["dU"],
                    fb["util"],
                    rank,
                    len(local) if local else 0,
                    in_top5,
                    in_top10,
                )
            )
            print(
                f"  FB: ybin={fb['yb']} ogr={fb['ogr']} ΔL+={fnum(fb['dLp'])} "
                f"|ΔU|={fnum(fb['dU'])} util={fnum(fb['util'],'.3f')} "
                f"localΔL+ rank={rank}/{len(local) if local else 0} "
                f"top5%={in_top5} top10%={in_top10}"
            )
        print(
            f"  OUTER/CORE: P95ΔL+={fnum(r_dLp,'.3f')} P95|ΔU|={fnum(r_dU,'.3f')} "
            f"P95util={fnum(r_util,'.3f')} amp(dLp/dU)={fnum(amp,'.3f')} "
            f"Spearman(ΔL+,|ΔU|)={fnum(sp,'.3f')}"
        )
        case_summaries.append(
            dict(
                seed=seed,
                tag=tag,
                r_dLp=r_dLp,
                r_dU=r_dU,
                r_util=r_util,
                amp=amp,
                sp=sp,
                outer_p95_dLp=outer["p95_dLp"],
                core_p95_dLp=core["p95_dLp"],
                outer_p95_dU=outer["p95_dU"],
                core_p95_dU=core["p95_dU"],
                outer_p95_util=outer["p95_util"],
                core_p95_util=core["p95_util"],
            )
        )

print("\n" + "=" * 78)
print("CROSS-CASE SUMMARY")
print(
    f"{'seed':>10} {'tag':>5} {'P95ΔL+ o/c':>11} {'P95|ΔU| o/c':>12} "
    f"{'P95util o/c':>12} {'amp':>7} {'ρ(dLp,dU)':>10}"
)
for c in case_summaries:
    print(
        f"{c['seed']:10d} {c['tag']:>5} {fnum(c['r_dLp'],'.3f'):>11} "
        f"{fnum(c['r_dU'],'.3f'):>12} {fnum(c['r_util'],'.3f'):>12} "
        f"{fnum(c['amp'],'.3f'):>7} {fnum(c['sp'],'.3f'):>10}"
    )

# pooled means by tag
for tag in ("strip", "v2"):
    rows = [c for c in case_summaries if c["tag"] == tag]
    print(
        f"\n[{tag}] mean outer/core: "
        f"P95ΔL+={fnum(mean([c['r_dLp'] for c in rows]),'.3f')} "
        f"P95|ΔU|={fnum(mean([c['r_dU'] for c in rows]),'.3f')} "
        f"P95util={fnum(mean([c['r_util'] for c in rows]),'.3f')} "
        f"amp={fnum(mean([c['amp'] for c in rows]),'.3f')} "
        f"Spearman={fnum(mean([c['sp'] for c in rows]),'.3f')}"
    )

# cross-case Spearman of case-level P95s, and pooled bond-level
print("\nCross-case Spearman of case P95(ΔL+) vs P95(|ΔU|) [10 cases]:")
sp_case = spearman(
    [c["outer_p95_dLp"] for c in case_summaries],
    [c["outer_p95_dU"] for c in case_summaries],
)
print(f"  outer-bin P95: ρ={fnum(sp_case,'.3f')}")
sp_all = spearman([p[0] for p in pair_pool], [p[1] for p in pair_pool])
sp_un = spearman([p[0] for p in pair_pool], [p[3] for p in pair_pool])
print(f"  pooled tensile bonds ΔL+ vs |ΔU|: ρ={fnum(sp_all,'.3f')} n={len(pair_pool)}")
print(f"  pooled tensile bonds ΔL+ vs |ΔUn|: ρ={fnum(sp_un,'.3f')}")

print("\nFirst-break local ΔL+ tail membership:")
print(
    f"{'seed':>10} {'tag':>5} {'ybin':>7} {'ΔL+':>10} {'|ΔU|':>10} "
    f"{'util':>7} {'rank':>8} {'top5%':>6} {'top10%':>7}"
)
n5 = n10 = 0
for seed, tag, yb, dLp, dU, util, rank, nloc, t5, t10 in fb_tail:
    n5 += int(t5)
    n10 += int(t10)
    print(
        f"{seed:10d} {tag:>5} {yb:>7} {fnum(dLp):>10} {fnum(dU):>10} "
        f"{fnum(util,'.3f'):>7} {rank:3d}/{nloc:<3d} {str(t5):>6} {str(t10):>7}"
    )
print(f"FB in local top5% ΔL+: {n5}/{len(fb_tail)}; top10%: {n10}/{len(fb_tail)}")

# Verdict helper: compare amp and ratios
amps = [c["amp"] for c in case_summaries if c["amp"] == c["amp"]]
rdlps = [c["r_dLp"] for c in case_summaries if c["r_dLp"] == c["r_dLp"]]
rdus = [c["r_dU"] for c in case_summaries if c["r_dU"] == c["r_dU"]]
print("\n" + "=" * 78)
print("VERDICT METRICS")
print(f"  mean outer/core P95(ΔL+) = {fnum(mean(rdlps),'.3f')}")
print(f"  mean outer/core P95(|ΔU|) = {fnum(mean(rdus),'.3f')}")
print(f"  mean amp = P95ΔL+_ratio / P95|ΔU|_ratio = {fnum(mean(amps),'.3f')}")
print("  If amp~1 and |ΔU| ratio >>1 -> displacement/strain-tail driven.")
print("  If amp>>1 with |ΔU| ratio~1 -> geometric/stiffness amplification.")
