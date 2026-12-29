#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Summarize Layer-2 Exp-A (parabolic load) vs CS calFt184p4_knstar baseline."""
from __future__ import annotations

import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.stdout.reconfigure(encoding="utf-8")

SEEDS = [20260819, 20260820, 20260821, 20260822, 20260823]
TAG_A = "Rbase_fulldisk_m1_L2mech_load_brk"
TAG_CS = "Rbase_fulldisk_m1_calFt184p4_knstar_brk"
POLAR_Y, CORE_Y = 0.80, 0.30


def zone(yf: float) -> str:
    if yf >= POLAR_Y:
        return "polar"
    if yf < CORE_Y:
        return "core"
    return "mid"


def scenario(yf: float) -> str:
    if yf < 0.30:
        return "I"
    if yf >= 0.80:
        return "II"
    return "II-mid"


def read_field(base: Path) -> dict:
    pf = base / "report/puredem_field.csv"
    d: dict[str, str] = {}
    if not pf.exists():
        return d
    with open(pf, encoding="utf-8", errors="replace") as f:
        for row in csv.reader(f):
            if len(row) >= 2 and row[0] != "key":
                d[row[0]] = row[1]
    return d


def last_prebreak_l2(base: Path) -> dict:
    p = base / "monitor/l2mech_center.csv"
    out: dict[str, float] = {}
    if not p.exists():
        return out
    last = None
    with open(p, encoding="utf-8", errors="replace") as f:
        for r in csv.DictReader(f):
            last = r
            if int(float(r.get("n_broken", "0"))) > 0:
                break
    if not last:
        return out
    for k in (
        "sigma_t_center",
        "sigma_t_core_over_polar",
        "fn_core_max",
        "fn_polar_max",
        "KE",
        "IE",
        "KE_over_IE",
        "P",
    ):
        try:
            out[k] = float(last.get(k, "nan"))
        except ValueError:
            out[k] = float("nan")
    return out


def summarize_tag(tag: str, label: str) -> list[tuple]:
    print(f"\n=== {label}  tag={tag} ===")
    print(
        f"{'seed':>8} {'|Y|/Rd':>8} {'zone':>6} {'Sc':>6} "
        f"{'sigC':>10} {'C/P':>8} {'KE/IE':>8} {'P':>10}"
    )
    rows = []
    for seed in SEEDS:
        base = ROOT / f"Result/BR2_BPM_L3XBC_PUREDEM_{tag}_s{seed}u"
        d = read_field(base)
        if not d:
            print(f"{seed:>8} MISSING {base.name}")
            continue
        Y = abs(float(d.get("first_break_y_over_Rd", "nan")))
        z = zone(Y)
        sc = scenario(Y)
        L = last_prebreak_l2(base)
        sigC = L.get("sigma_t_center", float("nan"))
        ratio = L.get("sigma_t_core_over_polar", float("nan"))
        keie = L.get("KE_over_IE", float("nan"))
        P = L.get("P", float("nan"))
        print(
            f"{seed:>8} {Y:8.3f} {z:>6} {sc:>6} "
            f"{sigC:10.3e} {ratio:8.3f} {keie:8.3e} {P:10.3e}"
        )
        rows.append((Y, z, sc, sigC, ratio, keie, P))
    if rows:
        Ys = [r[0] for r in rows]
        print(
            f"mean |Y|/Rd={sum(Ys)/len(Ys):.3f}  "
            f"core={sum(1 for r in rows if r[1]=='core')}/{len(rows)} "
            f"polar={sum(1 for r in rows if r[1]=='polar')}/{len(rows)} "
            f"ScI={sum(1 for r in rows if r[2]=='I')}/{len(rows)}"
        )
    return rows


def main() -> int:
    print("Layer-2 Exp-A Loading baseline (parabolic; band=0.35Rd; damp OFF)")
    a = summarize_tag(TAG_A, "Exp-A L2mech_load")
    cs = summarize_tag(TAG_CS, "CS baseline calFt184p4_knstar")
    if a and cs and len(a) == len(cs):
        dY = [a[i][0] - cs[i][0] for i in range(len(a))]
        print(
            f"\nDelta mean(|Y|/Rd)_A-CS = {sum(dY)/len(dY):+.3f}  "
            f"(negative = closer to center)"
        )
    return 0 if a else 1


if __name__ == "__main__":
    raise SystemExit(main())
