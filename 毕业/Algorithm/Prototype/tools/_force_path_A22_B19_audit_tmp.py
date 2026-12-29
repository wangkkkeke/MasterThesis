#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""L2 Force-Path / Load-Transfer Audit — A(s22) vs B(s19) only.
Three stages: platen_entry → path_to_center → polar_hotspot.
Read-only; no model change. 5-seed deferred until after mechanism fix.
"""
from __future__ import annotations

import csv
import math
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.stdout.reconfigure(encoding="utf-8")
OUT = ROOT / "Result" / "_force_path_A22_B19"
OUT.mkdir(parents=True, exist_ok=True)

RD = 0.05
FT = 184.4
CASES = {
    "A_s22": ROOT
    / "Result/BR2_BPM_L3XBC_PUREDEM_Rbase_fulldisk_m1_L2mech_load_brk_s20260822u",
    "B_s19": ROOT
    / "Result/BR2_BPM_L3XBC_PUREDEM_Rbase_fulldisk_m1_L2mech_load_brk_s20260819u",
}


def read_kv(path: Path) -> dict:
    d = {}
    with open(path, encoding="utf-8", errors="replace") as f:
        for row in csv.reader(f):
            if len(row) >= 2 and row[0] != "key":
                d[row[0]] = row[1]
    return d


def l2_pre(base: Path) -> dict:
    pre = None
    with open(base / "monitor/l2mech_center.csv", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if int(float(r["n_broken"])) == 0:
                pre = r
            else:
                break
    return pre or {}


def latest_hits(base: Path) -> Path | None:
    hits = sorted(base.glob("report/mapx_hits_*.csv"))
    return hits[-1] if hits else None


def load_hits(path: Path) -> list[dict]:
    rows = []
    with open(path, encoding="utf-8") as f:
        for r in csv.DictReader(f):
            rows.append(r)
    return rows


def snap_tag(base: Path, tag: str) -> list[dict]:
    rows = []
    with open(base / "monitor/ff_bond_snap.csv", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if r.get("tag") == tag:
                rows.append(r)
    return rows


def zone_y(yf: float) -> str:
    a = abs(yf)
    if a >= 0.80:
        return "polar"
    if a < 0.30:
        return "core"
    return "mid"


def stage1_platen(name: str, base: Path, lines: list[str]) -> None:
    lines.append(f"\n## 1. platen_entry | {name}\n")
    hp = latest_hits(base)
    if not hp:
        lines.append("MISSING mapx_hits\n")
        return
    hits = load_hits(hp)
    lines.append(f"source: `{hp.name}`\n")
    for plate in ("top", "bot"):
        rs = [r for r in hits if r["plate"] == plate]
        if not rs:
            lines.append(f"- {plate}: 0 contacts\n")
            continue
        xs = [float(r["x"]) for r in rs]
        fns = [float(r["fn"]) for r in rs]
        # left/right by x
        L = [float(r["fn"]) for r in rs if float(r["x"]) < 0]
        R = [float(r["fn"]) for r in rs if float(r["x"]) >= 0]
        sumL, sumR = sum(L), sum(R)
        total = sum(fns) + 1e-30
        # Gini-ish concentration: max share
        shares = sorted((f / total for f in fns), reverse=True)
        top3 = sum(shares[:3])
        lines.append(
            f"- {plate}: n={len(rs)} x∈[{min(xs):.4f},{max(xs):.4f}] "
            f"sumFn={sum(fns):.1f} L/R={sumL:.1f}/{sumR:.1f} "
            f"(Lfrac={sumL/total:.3f}) top3_share={top3:.3f} "
            f"maxFn={max(fns):.1f}\n"
        )
    # plate window half from topo
    topo = base / "report/puredem_band_topo.csv"
    if topo.exists():
        lines.append(f"- topo file present: `{topo.name}`\n")


def stage2_path(name: str, base: Path, lines: list[str]) -> None:
    lines.append(f"\n## 2. path_to_center | {name}\n")
    bonds = snap_tag(base, "first_break_pre")
    if not bonds:
        lines.append("MISSING first_break_pre snap\n")
        return
    # radial bins of tensile / compressive Fn
    nb = 10
    ten = [0.0] * nb
    comp = [0.0] * nb
    nten = [0] * nb
    ncomp = [0] * nb
    # also by zone
    zten = defaultdict(float)
    zcomp = defaultdict(float)
    zn = defaultdict(int)
    hot = []
    for r in bonds:
        if int(float(r["active"])) != 1:
            continue
        fn = float(r["fn"])
        rf = float(r["r_over_Rd"])
        yf = float(r["y_over_Rd"])
        ib = min(nb - 1, int(rf * nb))
        z = zone_y(yf)
        zn[z] += 1
        if fn > 0:
            ten[ib] += fn
            nten[ib] += 1
            zten[z] += fn
            hot.append((fn / FT, rf, yf, int(r["bond"]), z))
        elif fn < 0:
            comp[ib] += -fn
            ncomp[ib] += 1
            zcomp[z] += -fn
    lines.append("radial bins (r/Rd): sum(Fn+) / sum(|Fn-|) / Nten\n")
    for i in range(nb):
        lo, hi = i / nb, (i + 1) / nb
        lines.append(
            f"- [{lo:.1f},{hi:.1f}): ten={ten[i]:.1f} comp={comp[i]:.1f} "
            f"Nten={nten[i]} Ncomp={ncomp[i]}\n"
        )
    lines.append("zone sums:\n")
    for z in ("core", "mid", "polar"):
        lines.append(
            f"- {z}: sumFn+={zten[z]:.1f} sum|Fn-|={zcomp[z]:.1f} Nbonds={zn[z]}\n"
        )
    # through-diameter corridor: |x|/Rd < 0.20
    corr_ten = corr_comp = 0.0
    n_corr_t = n_corr_c = 0
    for r in bonds:
        if int(float(r["active"])) != 1:
            continue
        x = float(r["x"])
        fn = float(r["fn"])
        if abs(x) / RD > 0.20:
            continue
        if fn > 0:
            corr_ten += fn
            n_corr_t += 1
        elif fn < 0:
            corr_comp += -fn
            n_corr_c += 1
    lines.append(
        f"diameter corridor |x|<0.20Rd: sumFn+={corr_ten:.1f} (n={n_corr_t}) "
        f"sum|Fn-|={corr_comp:.1f} (n={n_corr_c}) "
        f"ratio_ten/comp={corr_ten/max(corr_comp,1e-30):.3f}\n"
    )
    # write top tensile bonds
    hot.sort(reverse=True)
    csvp = OUT / f"{name}_top_tensile_bonds.csv"
    with open(csvp, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["rank", "bond", "fn_over_ft", "r_over_Rd", "y_over_Rd", "zone"])
        for i, (u, rf, yf, bid, z) in enumerate(hot[:30], 1):
            w.writerow([i, bid, f"{u:.6f}", f"{rf:.6f}", f"{yf:.6f}", z])
    lines.append(f"top30 tensile → `{csvp.name}`\n")
    lines.append("top10 tensile locations:\n")
    for i, (u, rf, yf, bid, z) in enumerate(hot[:10], 1):
        lines.append(
            f"  {i:2d}. bond={bid} util={u:.3f} r={rf:.3f} y={yf:.3f} {z}\n"
        )


def stage3_hotspot(name: str, base: Path, lines: list[str]) -> None:
    lines.append(f"\n## 3. polar_hotspot | {name}\n")
    bonds = snap_tag(base, "first_break_pre")
    field = read_kv(base / "report/puredem_field.csv")
    L = l2_pre(base)
    Y = abs(float(field.get("first_break_y_over_Rd", "nan")))
    bid = int(float(field.get("first_break_id", -1)))
    lines.append(
        f"first_break id={bid} |Y|/Rd={Y:.3f} zone={zone_y(Y)} "
        f"C/P={float(L.get('sigma_t_core_over_polar', 'nan')):.3f} "
        f"uC={float(L.get('fn_core_max',0))/FT:.3f} "
        f"uP={float(L.get('fn_polar_max',0))/FT:.3f}\n"
    )
    # polar vs core: mean util of tensile bonds, and count util>0.5
    stats = {
        z: {"n": 0, "nten": 0, "sum_u": 0.0, "n_u50": 0, "n_u90": 0, "max_u": 0.0}
        for z in ("core", "mid", "polar")
    }
    for r in bonds:
        if int(float(r["active"])) != 1:
            continue
        z = zone_y(float(r["y_over_Rd"]))
        u = float(r["fn"]) / FT
        stats[z]["n"] += 1
        if u > 0:
            stats[z]["nten"] += 1
            stats[z]["sum_u"] += u
            stats[z]["max_u"] = max(stats[z]["max_u"], u)
            if u > 0.5:
                stats[z]["n_u50"] += 1
            if u > 0.9:
                stats[z]["n_u90"] += 1
    for z in ("core", "mid", "polar"):
        s = stats[z]
        mean_u = s["sum_u"] / max(s["nten"], 1)
        lines.append(
            f"- {z}: Nb={s['n']} Nten={s['nten']} mean_util+={mean_u:.3f} "
            f"max_u={s['max_u']:.3f} n(u>0.5)={s['n_u50']} n(u>0.9)={s['n_u90']}\n"
        )
    # angular concentration of polar tensile: phi = atan2(x,y)
    pol = [
        r
        for r in bonds
        if int(float(r["active"])) == 1
        and zone_y(float(r["y_over_Rd"])) == "polar"
        and float(r["fn"]) > 0
    ]
    if pol:
        # upper vs lower polar
        up = sum(float(r["fn"]) for r in pol if float(r["y"]) > 0)
        lo = sum(float(r["fn"]) for r in pol if float(r["y"]) <= 0)
        lines.append(
            f"- polar tension U/L = {up:.1f}/{lo:.1f} "
            f"(Ufrac={up/max(up+lo,1e-30):.3f})\n"
        )


def compare(lines: list[str], notes: dict) -> None:
    lines.append("\n## A vs B contrast\n")
    lines.append(
        "| stage | A_s22 (center field weak) | B_s19 (center field ON) |\n"
        "|---|---|---|\n"
    )
    # fill from notes
    for k in ("platen", "path", "hot"):
        lines.append(
            f"| {k} | {notes.get('A_s22',{}).get(k,'—')} | "
            f"{notes.get('B_s19',{}).get(k,'—')} |\n"
        )
    lines.append(
        "\n### mechanism read\n"
        "- If A shows stronger polar top3_share / polar util>0.9 while "
        "corridor ten/comp weak → load-transfer fails before center.\n"
        "- If B has corridor + C/P>1 but top tensile still mid → Phase-2 "
        "Bond competition (keep as contrast only).\n"
        "- Next: propose ONE minimal structural hypothesis from A, "
        "then single-seed verify; 5-seed only after that.\n"
    )


def one_case(name: str, base: Path) -> dict:
    lines: list[str] = [f"# Force-Path Audit {name}\n", f"base: `{base.name}`\n"]
    stage1_platen(name, base, lines)
    stage2_path(name, base, lines)
    stage3_hotspot(name, base, lines)
    rep = OUT / f"{name}_audit.md"
    rep.write_text("".join(lines), encoding="utf-8")
    print(f"wrote {rep}")
    # compact notes for table
    field = read_kv(base / "report/puredem_field.csv")
    L = l2_pre(base)
    hp = latest_hits(base)
    hits = load_hits(hp) if hp else []
    top = [r for r in hits if r["plate"] == "top"]
    fns = [float(r["fn"]) for r in top] or [0.0]
    total = sum(fns) + 1e-30
    top3 = sum(sorted((f / total for f in fns), reverse=True)[:3])
    bonds = snap_tag(base, "first_break_pre")
    hot = sorted(
        (
            float(r["fn"]) / FT,
            float(r["y_over_Rd"]),
            zone_y(float(r["y_over_Rd"])),
        )
        for r in bonds
        if int(float(r["active"])) == 1 and float(r["fn"]) > 0
    )
    hot.sort(reverse=True)
    topz = ",".join(z for _, _, z in hot[:5])
    return {
        "platen": f"n_top={len(top)} top3={top3:.2f}",
        "path": f"C/P={float(L.get('sigma_t_core_over_polar',0)):.2f}",
        "hot": f"Y={abs(float(field.get('first_break_y_over_Rd',0))):.3f}; top5={topz}",
    }


def main() -> int:
    print("Force-Path Audit scope: A=s20260822 + B=s20260819 ONLY")
    print("5-seed deferred until mechanism fix + verify\n")
    notes = {}
    for name, base in CASES.items():
        notes[name] = one_case(name, base)
    # summary md
    lines = ["# A22 vs B19 Force-Path summary\n"]
    compare(lines, notes)
    # richer auto bullets from files already written — append key numbers
    for name, base in CASES.items():
        L = l2_pre(base)
        f = read_kv(base / "report/puredem_field.csv")
        lines.append(
            f"\n### {name} anchors\n"
            f"- |Y|/Rd={abs(float(f['first_break_y_over_Rd'])):.3f} "
            f"id={f['first_break_id']}\n"
            f"- C/P={float(L['sigma_t_core_over_polar']):.3f} "
            f"uC={float(L['fn_core_max'])/FT:.3f} "
            f"uP={float(L['fn_polar_max'])/FT:.3f}\n"
        )
    sp = OUT / "A22_vs_B19_summary.md"
    sp.write_text("".join(lines), encoding="utf-8")
    print(f"wrote {sp}")
    # also print short console verdict
    print("\n=== SHORT VERDICT ===")
    for name in CASES:
        print(f"{name}: {notes[name]}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
