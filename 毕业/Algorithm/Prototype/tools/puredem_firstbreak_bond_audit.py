#!/usr/bin/env python3
"""
Cross seed/resolution first-break bond spatial-mechanical audit (read-only).
Uses monitor/ff_bond_snap.csv tag=first_break_pre + plate_contact_pairs.
"""
from __future__ import annotations

import csv
import math
import os
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RD = 0.05
KN = 2.4e8  # frozen central-spring kn; dL_proxy = Fn/kn
CASES = [
    ("seed19_Rbase", "BR2_BPM_L3XBC_PUREDEM"),
    ("seed20_Rbase", "BR2_BPM_L3XBC_PUREDEM_s20260820u"),
    ("seed21_Rbase", "BR2_BPM_L3XBC_PUREDEM_s20260821u"),
    ("seed22_Rbase", "BR2_BPM_L3XBC_PUREDEM_s20260822u"),
    ("seed23_Rbase", "BR2_BPM_L3XBC_PUREDEM_s20260823u"),
    ("seed19_Rcoarse", "BR2_BPM_L3XBC_PUREDEM_Rcoarse_s20260819u"),
    ("seed19_Rfine", "BR2_BPM_L3XBC_PUREDEM_Rfine_s20260819u"),
]


def zone_y(yf: float) -> str:
    if yf < 0.30:
        return "core"
    if yf < 0.80:
        return "mid"
    return "polar"


def load_break(path: Path):
    with open(path, newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        return None
    return rows[0]  # first break event


def load_pre(path: Path):
    rows = []
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if r.get("tag") == "first_break_pre":
                rows.append(r)
    return rows


def load_plate_contacts(path: Path, step: int):
    """DEM plate contact points at given step (or nearest <= step)."""
    best = []
    best_step = -1
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if r.get("kind", "").lower() not in ("dem", "free", "particle"):
                # accept empty kind or dem-like
                pass
            st = int(float(r["step"]))
            if st > step:
                continue
            if st >= best_step:
                if st > best_step:
                    best = []
                    best_step = st
                best.append((float(r["x"]), float(r["y"])))
    # if kind column filters everything, reload without filter
    if not best:
        with open(path, newline="", encoding="utf-8") as f:
            for r in csv.DictReader(f):
                st = int(float(r["step"]))
                if st > step:
                    continue
                if st >= best_step:
                    if st > best_step:
                        best = []
                        best_step = st
                    best.append((float(r["x"]), float(r["y"])))
    return best, best_step


def pct(xs, p):
    if not xs:
        return float("nan")
    s = sorted(xs)
    k = (len(s) - 1) * p
    i = int(math.floor(k))
    j = min(i + 1, len(s) - 1)
    w = k - i
    return s[i] * (1.0 - w) + s[j] * w


def analyze_case(label: str, dirname: str):
    base = ROOT / "Result" / dirname
    snap_p = base / "monitor" / "ff_bond_snap.csv"
    brk_p = base / "monitor" / "ff_break_at_time.csv"
    plate_p = base / "monitor" / "plate_contact_pairs.csv"
    out = {"label": label, "dir": dirname}
    if not snap_p.is_file() or not brk_p.is_file():
        out["missing"] = True
        return out

    brk = load_break(brk_p)
    pre = load_pre(snap_p)
    if not brk or not pre:
        out["missing"] = True
        return out

    step = int(float(brk["step"]))
    bid = int(float(brk["bond"]))
    plates, pstep = ([], -1)
    if plate_p.is_file():
        plates, pstep = load_plate_contacts(plate_p, step)

    # Rmean proxy from particle VTK unavailable; use RD scale bands
    # contact-zone: near plate contacts OR near rim along load axis
    contact_r = 3.0 * (0.002 if "Rcoarse" in label else (0.0015 if "Rfine" in label else 0.002))

    records = []
    for r in pre:
        if int(float(r["active"])) != 1:
            continue
        x, y = float(r["x"]), float(r["y"])
        rf, yf = float(r["r_over_Rd"]), float(r["y_over_Rd"])
        fn, ft = float(r["fn"]), float(r["ft"])
        ratio = float(r["fn_over_ft"]) if ft > 0 else 0.0
        theta = math.degrees(math.atan2(y, x))
        d_bound = RD * (1.0 - rf)
        d_plate = float("inf")
        for px, py in plates:
            d_plate = min(d_plate, math.hypot(x - px, y - py))
        if not plates:
            # fallback: distance to nearest plate line y=±Rd
            d_plate = min(abs(RD - abs(y)), abs(-RD - (-abs(y))))  # = RD-|y|
            d_plate = RD - abs(y)

        zy = zone_y(yf)
        # contact-zone overrides if close to plate contact / rim load
        is_contact = (d_plate <= contact_r) or (d_bound <= contact_r and yf >= 0.70)
        zone = "contact_zone" if is_contact else zy

        records.append(
            dict(
                bond=int(float(r["bond"])),
                x=x,
                y=y,
                rf=rf,
                yf=yf,
                theta=theta,
                fn=fn,
                ft=ft,
                ratio=ratio,
                dL=fn / KN if fn > 0 else 0.0,
                d_plate=d_plate,
                d_bound=d_bound,
                zone=zone,
                zone_y=zy,
                tensile=fn > 0,
            )
        )

    by_id = {r["bond"]: r for r in records}
    first = by_id.get(bid)
    tensile = [r for r in records if r["tensile"]]
    # candidates: top by ratio among tensile, and those with ratio>=0.5
    tensile_sorted = sorted(tensile, key=lambda r: -r["ratio"])
    top10 = tensile_sorted[: max(10, len(tensile_sorted) // 20)]
    hot = [r for r in tensile if r["ratio"] >= 0.5]

    out.update(
        dict(
            missing=False,
            step=step,
            break_id=bid,
            plate_step=pstep,
            n_plate=len(plates),
            n_alive=len(records),
            n_tensile=len(tensile),
            first=first,
            top10=top10,
            hot=hot,
            zone_all=Counter(r["zone"] for r in records),
            zone_ten=Counter(r["zone"] for r in tensile),
            zone_hot=Counter(r["zone"] for r in hot),
            zone_top10=Counter(r["zone"] for r in top10),
            # among tensile: fraction in contact_zone of those with ratio in top quartile
        )
    )
    if tensile_sorted:
        q75 = pct([r["ratio"] for r in tensile_sorted], 0.75)
        topq = [r for r in tensile_sorted if r["ratio"] >= q75]
        out["zone_topq"] = Counter(r["zone"] for r in topq)
        out["ratio_p50"] = pct([r["ratio"] for r in tensile], 0.5)
        out["ratio_p90"] = pct([r["ratio"] for r in tensile], 0.9)
        out["dplate_hot_med"] = pct([r["d_plate"] for r in hot], 0.5) if hot else float("nan")
    return out


def fmt_first(f):
    if not f:
        return "MISSING"
    return (
        f"id={f['bond']} zone={f['zone']}(y={f['zone_y']}) "
        f"y/Rd={f['yf']:.3f} r/Rd={f['rf']:.3f} th={f['theta']:.1f}deg "
        f"Fn/Ft={f['ratio']:.4f} dL~{f['dL']:.3e} "
        f"d_plate={f['d_plate']:.3e} d_bound={f['d_bound']:.3e}"
    )


def main():
    results = []
    for label, d in CASES:
        results.append(analyze_case(label, d))

    print("=== first-break bond (at first_break_pre) ===")
    for o in results:
        if o.get("missing"):
            print(f"{o['label']}: MISSING data")
            continue
        print(f"{o['label']}: step={o['step']}  {fmt_first(o['first'])}")

    print("\n=== high Fn/Ft tensile (ratio>=0.5) zone counts ===")
    for o in results:
        if o.get("missing"):
            continue
        zh = o["zone_hot"]
        n = sum(zh.values())
        print(
            f"{o['label']}: N_hot={n}  "
            f"contact={zh.get('contact_zone',0)} polar={zh.get('polar',0)} "
            f"mid={zh.get('mid',0)} core={zh.get('core',0)}  "
            f"d_plate_med={o.get('dplate_hot_med', float('nan')):.3e}"
        )

    print("\n=== top-10 Fn/Ft tensile zone counts ===")
    for o in results:
        if o.get("missing"):
            continue
        zt = o["zone_top10"]
        print(
            f"{o['label']}: "
            f"contact={zt.get('contact_zone',0)} polar={zt.get('polar',0)} "
            f"mid={zt.get('mid',0)} core={zt.get('core',0)}"
        )
        # list top3
        for r in o["top10"][:3]:
            print(
                f"    bond{r['bond']}: {r['zone']} y/Rd={r['yf']:.3f} "
                f"Fn/Ft={r['ratio']:.3f} d_plate={r['d_plate']:.3e} d_bound={r['d_bound']:.3e}"
            )

    # pooled
    print("\n=== pooled across cases ===")
    first_zones = Counter()
    hot_zones = Counter()
    top_zones = Counter()
    n_first_contactish = 0
    for o in results:
        if o.get("missing") or not o.get("first"):
            continue
        first_zones[o["first"]["zone"]] += 1
        if o["first"]["zone"] in ("contact_zone", "polar") or o["first"]["yf"] >= 0.6:
            n_first_contactish += 1
        hot_zones.update(o["zone_hot"])
        top_zones.update(o["zone_top10"])
    n_ok = sum(1 for o in results if not o.get("missing") and o.get("first"))
    print(f"first-break zones ({n_ok}): {dict(first_zones)}")
    print(f"hot(ratio>=0.5) zones: {dict(hot_zones)}")
    print(f"top10 zones: {dict(top_zones)}")

    # systematic near loading?
    hot_c = hot_zones.get("contact_zone", 0) + hot_zones.get("polar", 0)
    hot_n = sum(hot_zones.values())
    top_c = top_zones.get("contact_zone", 0) + top_zones.get("polar", 0)
    top_n = sum(top_zones.values())
    print(
        f"\ncontact+polar share: hot={hot_c}/{hot_n} ({100*hot_c/max(hot_n,1):.1f}%)  "
        f"top10={top_c}/{top_n} ({100*top_c/max(top_n,1):.1f}%)"
    )
    core_hot = hot_zones.get("core", 0)
    print(f"core share of hot: {core_hot}/{hot_n} ({100*core_hot/max(hot_n,1):.1f}%)")

    # note on orientation
    print(
        "\nnote: bond orientation vector not in ff_bond_snap; "
        "theta above is midpoint polar angle. dL = Fn/kn proxy (kn=2.4e8)."
    )


if __name__ == "__main__":
    main()
