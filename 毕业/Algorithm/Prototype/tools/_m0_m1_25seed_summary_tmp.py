# -*- coding: utf-8 -*-
"""M0/M1 25-seed fracture summary only: Y, zone, Ppeak, Δ_gap, P(Y<0.3/0.5)."""
from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.stdout.reconfigure(encoding="utf-8")

SEEDS = list(range(20260819, 20260844))  # 19..43 inclusive = 25
POLAR_Y = 0.80
CORE_Y = 0.30


def zone(yf: float) -> str:
    if yf >= POLAR_Y:
        return "polar"
    if yf < CORE_Y:
        return "core"
    return "mid"


def load_case(tag: str, seed: int):
    base = ROOT / f"Result/BR2_BPM_L3XBC_PUREDEM_Rbase_band035_{tag}_brk_s{seed}u"
    out = {"tag": tag, "seed": seed, "ok": 0}
    if not base.exists():
        out["err"] = "missing"
        return out
    pf = base / "report" / "puredem_field.csv"
    if not pf.exists():
        out["err"] = "no field"
        return out
    d = {}
    with open(pf, encoding="utf-8", errors="replace") as f:
        for row in csv.reader(f):
            if len(row) >= 2 and row[0] != "key":
                d[row[0]] = row[1]
    Y = abs(float(d["first_break_y_over_Rd"]))
    out.update(
        ok=1,
        Y=Y,
        zone=zone(Y),
        bid=int(float(d["first_break_id"])),
        step=int(float(d["step"])),
    )

    # Δ_gap from first_break_pre snap
    snap = base / "monitor" / "ff_bond_snap.csv"
    utils = []
    if snap.exists():
        with open(snap, encoding="utf-8", errors="replace") as f:
            for r in csv.DictReader(f):
                if r.get("tag") == "first_break_pre":
                    utils.append(float(r["fn_over_ft"]))
    utils.sort(reverse=True)
    if len(utils) >= 2 and utils[0] > 0:
        out["delta_gap"] = 1.0 - utils[1] / utils[0]
    else:
        out["delta_gap"] = float("nan")

    # Ppeak from mapx_ledger
    led = base / "monitor" / "mapx_ledger.csv"
    Ppeak = float("nan")
    if led.exists():
        ps = []
        with open(led, encoding="utf-8", errors="replace") as f:
            for r in csv.DictReader(f):
                pt = float(r["P_top"])
                pb = float(r["P_bot"])
                if pt > 0:
                    ps.append(0.5 * (pt + pb))
        if ps:
            Ppeak = max(ps)
    out["Ppeak"] = Ppeak
    return out


def mean(xs):
    xs = [x for x in xs if x == x]
    return sum(xs) / len(xs) if xs else float("nan")


def main():
    print("M0/M1 25-seed fracture summary | seeds 20260819–20260843 | frozen M1")
    print("metrics only: Y, zone, Ppeak, Δ_gap, P(Y<0.3), P(Y<0.5)\n")

    all_rows = {}
    for tag in ("m0", "m1"):
        rows = [load_case(tag, s) for s in SEEDS]
        all_rows[tag] = rows
        n_ok = sum(1 for r in rows if r["ok"])
        print(f"=== {tag.upper()} per-seed (ok={n_ok}/25) ===")
        print(f"{'seed':>10} {'Y':>7} {'zone':6} {'Ppeak':>9} {'Δ_gap':>7}")
        for r in rows:
            if not r["ok"]:
                print(f"{r['seed']:>10} FAIL {r.get('err','')}")
                continue
            print(
                f"{r['seed']:>10} {r['Y']:7.3f} {r['zone']:6} "
                f"{r['Ppeak']:9.1f} {r['delta_gap']:7.4f}"
            )

        ok = [r for r in rows if r["ok"]]
        Ys = [r["Y"] for r in ok]
        p03 = sum(1 for y in Ys if y < 0.3) / len(Ys) if Ys else float("nan")
        p05 = sum(1 for y in Ys if y < 0.5) / len(Ys) if Ys else float("nan")
        zc = {z: sum(1 for r in ok if r["zone"] == z) for z in ("polar", "mid", "core")}
        print(
            f"\n{tag.upper()} n={len(ok)}  mean|Y|/Rd={mean(Ys):.4f}  "
            f"P(Y<0.3)={p03:.3f}  P(Y<0.5)={p05:.3f}"
        )
        print(
            f"  zone counts: polar={zc['polar']} mid={zc['mid']} core={zc['core']}"
        )
        print(
            f"  mean Ppeak={mean([r['Ppeak'] for r in ok]):.1f}  "
            f"mean Δ_gap={mean([r['delta_gap'] for r in ok]):.4f}\n"
        )

    # head-to-head
    print("=== M0 vs M1 ===")
    m0 = [r for r in all_rows["m0"] if r["ok"]]
    m1 = [r for r in all_rows["m1"] if r["ok"]]
    for label, pred in (("P(Y<0.3)", lambda y: y < 0.3), ("P(Y<0.5)", lambda y: y < 0.5)):
        p0 = sum(1 for r in m0 if pred(r["Y"])) / len(m0) if m0 else float("nan")
        p1 = sum(1 for r in m1 if pred(r["Y"])) / len(m1) if m1 else float("nan")
        print(f"  {label}: M0={p0:.3f}  M1={p1:.3f}  Δ={p1-p0:+.3f}")
    print(
        f"  mean Y: M0={mean([r['Y'] for r in m0]):.4f}  "
        f"M1={mean([r['Y'] for r in m1]):.4f}"
    )


if __name__ == "__main__":
    main()
