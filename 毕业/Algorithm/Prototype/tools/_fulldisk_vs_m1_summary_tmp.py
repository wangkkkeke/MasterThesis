# -*- coding: utf-8 -*-
"""Full-disk DEM vs corridor M1 (5 seed): Y, zone, Ppeak, K0, Δ_gap only."""
from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.stdout.reconfigure(encoding="utf-8")

SEEDS = [20260819, 20260820, 20260821, 20260822, 20260823]
U_MAX = 3.0e-3
T_RAMP = 1.0e-3
DT = 1.0e-8
POLAR_Y = 0.80
CORE_Y = 0.30


def zone(yf):
    if yf >= POLAR_Y:
        return "polar"
    if yf < CORE_Y:
        return "core"
    return "mid"


def closing_disp(step):
    t = step * DT
    frac = min(1.0, t / T_RAMP)
    return 2.0 * U_MAX * frac


def mean(xs):
    xs = [x for x in xs if x == x]
    return sum(xs) / len(xs) if xs else float("nan")


def median(xs):
    xs = sorted(x for x in xs if x == x)
    if not xs:
        return float("nan")
    n = len(xs)
    if n % 2:
        return xs[n // 2]
    return 0.5 * (xs[n // 2 - 1] + xs[n // 2])


def load_case(kind: str, seed: int):
    if kind == "m1":
        base = ROOT / f"Result/BR2_BPM_L3XBC_PUREDEM_Rbase_band035_m1_brk_s{seed}u"
    else:
        base = ROOT / f"Result/BR2_BPM_L3XBC_PUREDEM_Rbase_fulldisk_m1_brk_s{seed}u"
    out = {"kind": kind, "seed": seed, "ok": 0}
    if not base.exists():
        out["err"] = "missing"
        return out
    pf = base / "report/puredem_field.csv"
    if not pf.exists():
        out["err"] = "no field"
        return out
    d = {}
    with open(pf, encoding="utf-8", errors="replace") as f:
        for row in csv.reader(f):
            if len(row) >= 2 and row[0] != "key":
                d[row[0]] = row[1]
    Y = abs(float(d["first_break_y_over_Rd"]))
    step = int(float(d["step"]))
    out.update(ok=1, Y=Y, zone=zone(Y), step=step, bid=int(float(d["first_break_id"])))

    utils = []
    snap = base / "monitor/ff_bond_snap.csv"
    if snap.exists():
        with open(snap, encoding="utf-8", errors="replace") as f:
            for r in csv.DictReader(f):
                if r.get("tag") == "first_break_pre":
                    utils.append(float(r["fn_over_ft"]))
    utils.sort(reverse=True)
    out["delta_gap"] = (
        1.0 - utils[1] / utils[0] if len(utils) >= 2 and utils[0] > 0 else float("nan")
    )

    led = base / "monitor/mapx_ledger.csv"
    pts = []
    if led.exists():
        with open(led, encoding="utf-8", errors="replace") as f:
            for r in csv.DictReader(f):
                s = int(float(r["step"]))
                P = 0.5 * (float(r["P_top"]) + float(r["P_bot"]))
                if P > 0:
                    pts.append((s, P, closing_disp(s)))
    Ppeak = max((p[1] for p in pts), default=float("nan"))
    pre = [p for p in pts if p[0] <= step] or pts
    lim = max(1, int(step * 0.30))
    early = [p for p in pre if p[0] <= lim]
    if len(early) < 2:
        early = pre[: max(2, len(pre) // 3)]
    if len(early) >= 2 and abs(early[-1][2] - early[0][2]) > 1e-18:
        K0 = (early[-1][1] - early[0][1]) / (early[-1][2] - early[0][2])
    else:
        K0 = float("nan")
    out["Ppeak"] = Ppeak
    out["K0"] = K0
    return out


def summarize(label, rows):
    ok = [r for r in rows if r["ok"]]
    Ys = [r["Y"] for r in ok]
    p03 = sum(1 for y in Ys if y < 0.3) / len(Ys) if Ys else float("nan")
    p05 = sum(1 for y in Ys if y < 0.5) / len(Ys) if Ys else float("nan")
    zc = {z: sum(1 for r in ok if r["zone"] == z) for z in ("polar", "mid", "core")}
    print(f"\n=== {label} n={len(ok)}/{len(rows)} ===")
    print(f"{'seed':>10} {'|Y|/Rd':>7} {'zone':6} {'Ppeak':>9} {'K0':>10} {'Δ_gap':>7}")
    for r in rows:
        if not r["ok"]:
            print(f"{r['seed']:>10} FAIL {r.get('err')}")
            continue
        print(
            f"{r['seed']:>10} {r['Y']:7.3f} {r['zone']:6} "
            f"{r['Ppeak']:9.1f} {r['K0']:10.2e} {r['delta_gap']:7.4f}"
        )
    print(
        f"mean|Y|={mean(Ys):.4f}  median|Y|={median(Ys):.4f}  "
        f"P(Y<0.3)={p03:.3f}  P(Y<0.5)={p05:.3f}"
    )
    print(f"zone: polar={zc['polar']} mid={zc['mid']} core={zc['core']}")
    print(
        f"mean Ppeak={mean([r['Ppeak'] for r in ok]):.1f}  "
        f"mean K0={mean([r['K0'] for r in ok]):.3e}  "
        f"mean Δ_gap={mean([r['delta_gap'] for r in ok]):.4f}"
    )


def main():
    print("FULLDISK DEM vs corridor M1 | seeds 19–23 | plate_x locked 0.0175 | M1 map")
    m1 = [load_case("m1", s) for s in SEEDS]
    fd = [load_case("fulldisk", s) for s in SEEDS]
    summarize("corridor M1 (band035)", m1)
    summarize("FULLDISK DEM + M1 map", fd)
    print("\n=== Decision cue ===")
    print("If FULLDISK also mostly Y>0.5 → BPM/loading physics.")
    print("If FULLDISK clearly more central → local DEM truncation / interface.")


if __name__ == "__main__":
    main()
