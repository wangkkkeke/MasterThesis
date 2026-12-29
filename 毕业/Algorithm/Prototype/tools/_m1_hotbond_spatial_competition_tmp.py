# -*- coding: utf-8 -*-
"""
M1 Top-20 hot-bond spatial competition (read-only).
first_break_pre snap; no model/param changes.
Focus: s19 polar hot-set vs s22 mid/core competition set.
"""
from __future__ import annotations

import csv
import math
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import puredem_firstbreak_competition_audit as aud  # noqa: E402

sys.stdout.reconfigure(encoding="utf-8")

RD = 0.05
BAND = 0.0175
POLAR_Y = 0.80
CORE_Y = 0.30
HOT = 0.9
R0S = (0.02, 0.05, 0.10)  # in units of Rd
SEEDS = [20260819, 20260820, 20260821, 20260822, 20260823]
N_NEAR = 5


def zone(yf: float) -> str:
    if yf >= POLAR_Y:
        return "polar"
    if yf < CORE_Y:
        return "core"
    return "mid"


def load_snap_bonds(base: Path):
    path = base / "monitor" / "ff_bond_snap.csv"
    rows = []
    with open(path, encoding="utf-8", errors="replace") as f:
        for r in csv.DictReader(f):
            if r.get("tag") != "first_break_pre":
                continue
            bid = int(float(r["bond"]))
            x = float(r["x"])
            y = float(r["y"])
            yf = abs(float(r["y_over_Rd"]))
            util = float(r["fn_over_ft"])
            rows.append(
                dict(
                    bid=bid,
                    x=x,
                    y=y,
                    yf=yf,
                    rf=math.hypot(x, y) / RD,
                    util=util,
                    zone=zone(yf),
                )
            )
    return rows


def load_break_meta(base: Path):
    d = {}
    with open(base / "report" / "puredem_field.csv", encoding="utf-8") as f:
        for row in csv.reader(f):
            if len(row) >= 2 and row[0] != "key":
                d[row[0]] = row[1]
    return (
        int(float(d["first_break_id"])),
        abs(float(d["first_break_y_over_Rd"])),
        float(d["first_break_y_over_Rd"]),
    )


def build_clusters(bonds, r_link=0.05):
    """Union-find clusters among util>HOT linked if d/Rd < r_link."""
    hot = [b for b in bonds if b["util"] > HOT]
    parent = {b["bid"]: b["bid"] for b in hot}

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    def uni(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    for i, a in enumerate(hot):
        for b in hot[i + 1 :]:
            d = math.hypot(a["x"] - b["x"], a["y"] - b["y"]) / RD
            if d < r_link:
                uni(a["bid"], b["bid"])
    clusters = defaultdict(list)
    for b in hot:
        clusters[find(b["bid"])].append(b)
    return list(clusters.values()), hot


def nearest_competitors(b, pool, k=N_NEAR):
    """Nearest k bonds among high-util pool excluding self (prefer util>0.7 else top pool)."""
    cands = []
    for o in pool:
        if o["bid"] == b["bid"]:
            continue
        d = math.hypot(b["x"] - o["x"], b["y"] - o["y"]) / RD
        cands.append((d, o))
    cands.sort(key=lambda t: t[0])
    out = []
    for d, o in cands[:k]:
        out.append(
            dict(
                bid=o["bid"],
                d=d,
                util=o["util"],
                dratio=b["util"] - o["util"],
                same_zone=b["zone"] == o["zone"],
                zone=o["zone"],
                mirror=abs(b["y"] + o["y"]) / RD < 0.05 and abs(b["x"] - o["x"]) / RD < 0.05,
                # soft mirror: opposite y sign, similar |y| and |x|
                soft_mirror=(
                    b["y"] * o["y"] < 0
                    and abs(abs(b["y"]) - abs(o["y"])) / RD < 0.08
                    and abs(abs(b["x"]) - abs(o["x"])) / RD < 0.08
                ),
            )
        )
    return out


def nhot_around(b, bonds, r0):
    n = 0
    for o in bonds:
        if o["util"] <= HOT:
            continue
        d = math.hypot(b["x"] - o["x"], b["y"] - o["y"]) / RD
        if d <= r0:
            n += 1
    return n


def analyze(seed: int):
    base = ROOT / f"Result/BR2_BPM_L3XBC_PUREDEM_Rbase_band035_m1_brk_s{seed}u"
    bonds = load_snap_bonds(base)
    bid, Y, ysigned = load_break_meta(base)
    bonds.sort(key=lambda b: b["util"], reverse=True)
    for i, b in enumerate(bonds, 1):
        b["rank"] = i

    fb = next(b for b in bonds if b["bid"] == bid)
    top20 = bonds[:20]
    hot_all = [b for b in bonds if b["util"] > HOT]
    n_hot = len(hot_all)

    # clusters among hot at link=0.05 Rd
    clusters, _ = build_clusters(bonds, r_link=0.05)
    clusters.sort(key=len, reverse=True)
    # which cluster contains first-break
    fb_cluster = None
    for c in clusters:
        if any(x["bid"] == bid for x in c):
            fb_cluster = c
            break

    # competition pool for nearest: bonds with util > 0.7 (or at least top40)
    pool = [b for b in bonds if b["util"] > 0.70]
    if len(pool) < 10:
        pool = bonds[:40]

    for b in top20:
        b["near"] = nearest_competitors(b, pool, k=N_NEAR)
        b["Nh"] = {r0: nhot_around(b, bonds, r0) for r0 in R0S}

    # C_hot: fraction of global hot that lie within r0 of first-break bond
    C_hot = {}
    for r0 in R0S:
        if n_hot == 0:
            C_hot[r0] = float("nan")
        else:
            C_hot[r0] = nhot_around(fb, bonds, r0) / n_hot

    # zone composition of hot and top20
    def zc(lst):
        d = defaultdict(int)
        for b in lst:
            d[b["zone"]] += 1
        return dict(d)

    # mean nearest-competitor distance among top20 (to nearest other util>0.9 if any)
    d_to_hot = []
    for b in top20:
        best = None
        for o in hot_all:
            if o["bid"] == b["bid"]:
                continue
            d = math.hypot(b["x"] - o["x"], b["y"] - o["y"]) / RD
            if best is None or d < best:
                best = d
        if best is not None:
            d_to_hot.append(best)

    return dict(
        seed=seed,
        Y=Y,
        ysigned=ysigned,
        bid=bid,
        fb=fb,
        bonds=bonds,
        top20=top20,
        hot_all=hot_all,
        n_hot=n_hot,
        clusters=clusters,
        fb_cluster=fb_cluster,
        C_hot=C_hot,
        zc_hot=zc(hot_all),
        zc_top20=zc(top20),
        d_to_hot_med=(
            sorted(d_to_hot)[len(d_to_hot) // 2] if d_to_hot else float("nan")
        ),
        U1=bonds[0]["util"],
        U2=bonds[1]["util"] if len(bonds) > 1 else float("nan"),
        delta_gap=1.0 - bonds[1]["util"] / bonds[0]["util"] if len(bonds) > 1 else float("nan"),
    )


def dump_seed(A, detail=False):
    fb = A["fb"]
    print(f"\n{'='*72}")
    print(
        f"M1 seed={A['seed']}  Y={A['Y']:.3f}  break=#{A['bid']} "
        f"zone={fb['zone']} util={fb['util']:.4f} rank={fb['rank']}  "
        f"Δ_gap={A['delta_gap']:.4f}"
    )
    print(
        f"n(Fn/Ft>0.9)={A['n_hot']}  zone_hot={A['zc_hot']}  "
        f"zone_top20={A['zc_top20']}"
    )
    print(
        f"C_hot(r0): "
        + "  ".join(f"{r0:.2f}Rd={A['C_hot'][r0]:.3f}" for r0 in R0S)
    )
    print(
        f"N_hot around break: "
        + "  ".join(f"{r0:.2f}Rd={fb['Nh'][r0]}" for r0 in R0S)
    )
    n_cl = len(A["clusters"])
    sizes = [len(c) for c in A["clusters"][:5]]
    print(f"hot clusters (link=0.05Rd): n={n_cl} top_sizes={sizes}")
    if A["fb_cluster"]:
        c = A["fb_cluster"]
        cz = defaultdict(int)
        for b in c:
            cz[b["zone"]] += 1
        print(f"  break-cluster size={len(c)} zones={dict(cz)}")
        memb = sorted(c, key=lambda b: -b["util"])
        print(
            "  members: "
            + ", ".join(f"{b['bid']}({b['util']:.3f},{b['zone']})" for b in memb[:8])
        )
    else:
        print("  break bond NOT in any hot-cluster (isolated or util<=0.9 alone)")

    if detail:
        print("\n--- Top-20 ---")
        print(
            f"{'rk':>3} {'bid':>5} {'U':>6} {'zone':6} {'y/Rd':>7} "
            f"{'Nh.02':>5} {'Nh.05':>5} {'Nh.10':>5}  nearest(d,U,zone,dz)"
        )
        for b in A["top20"]:
            mark = "*" if b["bid"] == A["bid"] else " "
            near_s = "; ".join(
                f"{n['d']:.3f}/{n['util']:.2f}/{n['zone']}/{'Y' if n['same_zone'] else 'n'}"
                for n in b["near"][:3]
            )
            print(
                f"{b['rank']:3d}{mark}{b['bid']:5d} {b['util']:6.3f} {b['zone']:6} "
                f"{b['y']/RD:+7.3f} {b['Nh'][0.02]:5d} {b['Nh'][0.05]:5d} "
                f"{b['Nh'][0.10]:5d}  {near_s}"
            )


def contrast(A19, A22):
    print(f"\n{'='*72}")
    print("FOCUS CONTRAST  s19 (polar) vs s22 (mid/core)")
    print(f"{'='*72}")
    rows = [
        ("Y", A19["Y"], A22["Y"]),
        ("Δ_gap", A19["delta_gap"], A22["delta_gap"]),
        ("n_hot>0.9", A19["n_hot"], A22["n_hot"]),
        ("hot polar count", A19["zc_hot"].get("polar", 0), A22["zc_hot"].get("polar", 0)),
        ("hot mid count", A19["zc_hot"].get("mid", 0), A22["zc_hot"].get("mid", 0)),
        ("hot core count", A19["zc_hot"].get("core", 0), A22["zc_hot"].get("core", 0)),
        ("C_hot@0.02Rd", A19["C_hot"][0.02], A22["C_hot"][0.02]),
        ("C_hot@0.05Rd", A19["C_hot"][0.05], A22["C_hot"][0.05]),
        ("C_hot@0.10Rd", A19["C_hot"][0.10], A22["C_hot"][0.10]),
        ("N_hot@break 0.05", A19["fb"]["Nh"][0.05], A22["fb"]["Nh"][0.05]),
        ("N_hot@break 0.10", A19["fb"]["Nh"][0.10], A22["fb"]["Nh"][0.10]),
        ("break-cluster size", len(A19["fb_cluster"] or []), len(A22["fb_cluster"] or [])),
        ("n hot-clusters", len(A19["clusters"]), len(A22["clusters"])),
        ("largest cluster", len(A19["clusters"][0]) if A19["clusters"] else 0,
         len(A22["clusters"][0]) if A22["clusters"] else 0),
    ]
    print(f"{'metric':22} {'s19':>12} {'s22':>12}")
    for name, a, b in rows:
        if isinstance(a, float):
            print(f"{name:22} {a:12.4f} {b:12.4f}")
        else:
            print(f"{name:22} {a:12} {b:12}")

    # list all hot bonds by zone
    for tag, A in (("s19", A19), ("s22", A22)):
        print(f"\n{tag} ALL util>0.9 bonds:")
        hs = sorted(A["hot_all"], key=lambda b: -b["util"])
        for b in hs:
            mark = " *" if b["bid"] == A["bid"] else "  "
            print(
                f"  {mark}bid={b['bid']:4d} U={b['util']:.4f} {b['zone']:6} "
                f"y/Rd={b['y']/RD:+.3f} r/Rd={b['rf']:.3f}"
            )

    print("\n--- Answer framing ---")
    c19 = len(A19["fb_cluster"] or [])
    c22 = len(A22["fb_cluster"] or [])
    n19p = A19["zc_hot"].get("polar", 0)
    n22m = A22["zc_hot"].get("mid", 0) + A22["zc_hot"].get("core", 0)
    print(
        f"s19: n_hot={A19['n_hot']} polar_hot={n19p} break_cluster={c19} "
        f"C_hot(0.05)={A19['C_hot'][0.05]:.3f}"
    )
    print(
        f"s22: n_hot={A22['n_hot']} mid+core_hot={n22m} break_cluster={c22} "
        f"C_hot(0.05)={A22['C_hot'][0.05]:.3f}"
    )
    if c19 >= 2 and n19p >= 2:
        print("s19 pattern: LOCAL CLUSTER in polar (not lone peak).")
    elif A19["n_hot"] <= 1:
        print("s19 pattern: isolated single hot bond.")
    else:
        print("s19 pattern: multiple hot but weak spatial clustering around break.")

    if c22 >= 2 and n22m >= 2:
        print("s22 pattern: LOCAL CLUSTER in mid/core.")
    elif A22["n_hot"] <= 1:
        print("s22 pattern: isolated single hot bond (clear winner / sparse hot set).")
    else:
        print("s22 pattern: hot bonds exist but break may be spatially separated.")


def main():
    print("M1 HOT-BOND SPATIAL COMPETITION | 5 seed | first_break_pre | read-only")
    print("HOT: Fn/Ft>0.9; C_hot=N_hot(r<r0 around break)/N_hot(global)")
    print("cluster link radius=0.05 Rd among hot bonds\n")

    results = {}
    for s in SEEDS:
        results[s] = analyze(s)

    # summary table
    print("=== M1 5-seed summary ===")
    print(
        f"{'seed':>10} {'Y':>6} {'gap':>6} {'nHot':>4} "
        f"{'pol':>3} {'mid':>3} {'cor':>3} "
        f"{'C.05':>6} {'C.10':>6} {'clSz':>4} {'brkZ':6}"
    )
    for s in SEEDS:
        A = results[s]
        print(
            f"{s:>10} {A['Y']:6.3f} {A['delta_gap']:6.3f} {A['n_hot']:4d} "
            f"{A['zc_hot'].get('polar',0):3d} {A['zc_hot'].get('mid',0):3d} "
            f"{A['zc_hot'].get('core',0):3d} "
            f"{A['C_hot'][0.05]:6.3f} {A['C_hot'][0.10]:6.3f} "
            f"{len(A['fb_cluster'] or []):4d} {A['fb']['zone']:6}"
        )

    dump_seed(results[20260819], detail=True)
    dump_seed(results[20260822], detail=True)
    # brief for other seeds
    for s in (20260820, 20260821, 20260823):
        dump_seed(results[s], detail=False)

    contrast(results[20260819], results[20260822])


if __name__ == "__main__":
    main()
