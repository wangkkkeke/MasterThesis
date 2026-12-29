#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""CS vs Exploratory MC-Bond Full-disk Brazilian (5 seed).

Label: Exploratory MC-Bond Brazilian — partially calibrated strength parameters.
NOT LDB formal validation. Do NOT retune ft/c/phi from this run.
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.stdout.reconfigure(encoding="utf-8")

SEEDS = [20260819, 20260820, 20260821, 20260822, 20260823]
CS_TAG = "Rbase_fulldisk_m1_calFt184p4_knstar_brk"
MC_TAG = "Rbase_fulldisk_m1_mcExploratory_ft24c100p60_brk"
POLAR_Y, CORE_Y = 0.80, 0.30
RD, TH = 0.05, 0.005
D = 2.0 * RD
MODE = {0: "?", 1: "T", 2: "S", 3: "TS"}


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


def load_field(base: Path) -> dict:
    pf = base / "report" / "puredem_field.csv"
    d: dict[str, str] = {}
    if not pf.exists():
        return d
    with open(pf, encoding="utf-8", errors="replace") as f:
        for row in csv.reader(f):
            if len(row) >= 2 and row[0] != "key":
                d[row[0]] = row[1]
    return d


def ppeak(base: Path) -> float:
    led = base / "monitor" / "mapx_ledger.csv"
    if led.exists():
        ps = []
        with open(led, encoding="utf-8", errors="replace") as f:
            for r in csv.DictReader(f):
                pt = float(r["P_top"])
                pb = float(r["P_bot"])
                if pt > 0:
                    ps.append(0.5 * (pt + pb))
        if ps:
            return max(ps)
    fd = base / "curve" / "force_displacement.csv"
    if fd.exists():
        p = 0.0
        with open(fd, encoding="utf-8", errors="replace") as f:
            for r in csv.DictReader(f):
                if "load" in r and r["load"]:
                    p = max(p, abs(float(r["load"])))
        return p
    return float("nan")


def count_modes(base: Path) -> tuple[int, int, int, int]:
    brk = base / "events" / "bond_break.csv"
    nT = nS = nTS = n = 0
    if not brk.exists():
        return 0, 0, 0, 0
    with open(brk, encoding="utf-8", errors="replace") as f:
        for r in csv.DictReader(f):
            n += 1
            m = int(float(r.get("break_mode", r.get("mode", "0") or "0")))
            if m == 1:
                nT += 1
            elif m == 2:
                nS += 1
            elif m == 3:
                nTS += 1
    return n, nT, nS, nTS


def one(tag: str, seed: int) -> dict | None:
    base = ROOT / f"Result/BR2_BPM_L3XBC_PUREDEM_{tag}_s{seed}u"
    if not base.exists():
        print(f"MISSING {base.name}")
        return None
    d = load_field(base)
    if not d:
        print(f"NO_FIELD {base.name}")
        return None
    Y = abs(float(d.get("first_break_y_over_Rd", "nan")))
    P = ppeak(base)
    bts = 2.0 * P / (3.141592653589793 * D * TH) if P == P else float("nan")
    n, nT, nS, nTS = count_modes(base)
    mode = int(float(d.get("mc_break_mode", "0")))
    return {
        "seed": seed,
        "Y": Y,
        "zone": zone(Y),
        "Ppeak": P,
        "BTS": bts,
        "step": int(float(d.get("step", "-1"))),
        "sn": float(d.get("mc_sigma_n", "nan")),
        "tau": float(d.get("mc_tau", "nan")),
        "mode": MODE.get(mode, str(mode)),
        "n": n,
        "T": nT,
        "S": nS,
        "TS": nTS,
        "vtk": len(list((base / "vtk").glob("*.vtk"))) if (base / "vtk").exists() else 0,
        "base": base,
    }


def summarize(name: str, tag: str) -> list[dict]:
    print(f"\n=== {name} | tag={tag} ===")
    rows = []
    print(
        f"{'seed':>8} {'|Y|/Rd':>8} {'zone':>6} {'Sc':>6} {'Ppeak':>10} {'BTS_MPa':>8} "
        f"{'mode':>4} {'T/S/TS':>10} {'vtk':>5}"
    )
    for seed in SEEDS:
        r = one(tag, seed)
        if not r:
            continue
        r["Sc"] = scenario(r["Y"])
        rows.append(r)
        print(
            f"{r['seed']:>8} {r['Y']:8.3f} {r['zone']:>6} {r['Sc']:>6} {r['Ppeak']:10.3e} "
            f"{r['BTS']/1e6:8.3f} {r['mode']:>4} "
            f"{r['T']}/{r['S']}/{r['TS']:>3} {r['vtk']:5d}"
        )
        if r["sn"] == r["sn"]:
            print(f"         mc_sn={r['sn']:.3e} Pa  mc_tau={r['tau']:.3e} Pa")
    if rows:
        Ys = [r["Y"] for r in rows]
        print(
            f"mean |Y|/Rd={sum(Ys)/len(Ys):.3f}  "
            f"P_core(Y<0.3)={sum(1 for y in Ys if y < 0.3)}/{len(Ys)}  "
            f"P(Y<0.5)={sum(1 for y in Ys if y < 0.5)/len(Ys):.2f}  "
            f"Sc I={sum(1 for r in rows if r['Sc']=='I')}/"
            f"{len(rows)} II={sum(1 for r in rows if r['Sc']=='II')}/"
            f"{len(rows)} II-mid={sum(1 for r in rows if r['Sc']=='II-mid')}/{len(rows)}  "
            f"polar={sum(1 for r in rows if r['zone']=='polar')}/"
            f"{len(rows)} mid={sum(1 for r in rows if r['zone']=='mid')}/"
            f"{len(rows)} core={sum(1 for r in rows if r['zone']=='core')}/{len(rows)}"
        )
        # first-break mode tally
        from collections import Counter
        mc = Counter(r["mode"] for r in rows)
        print(f"first-break modes: {dict(mc)}")
    return rows


def main() -> int:
    print("=" * 72)
    print("Exploratory MC-Bond Brazilian — partially calibrated strength parameters")
    print("NOT LDB formal validation. Do NOT retune ft/c/phi from this run.")
    print("MC trial: kn*=4.3e8 ks*=1.29e8 ft=24MPa c=100MPa phi=60deg")
    print("CS baseline: kn*=4.3e8 ks*=1.29e8 Ft*=184.4 N (unchanged)")
    print("=" * 72)
    cs = summarize("CS baseline", CS_TAG)
    mc = summarize("MC exploratory", MC_TAG)
    if cs and mc:
        yc = sum(r["Y"] for r in cs) / len(cs)
        ym = sum(r["Y"] for r in mc) / len(mc)
        print("\n--- verdict (exploratory only) ---")
        print(f"CS mean |Y|/Rd = {yc:.3f}  P_core={sum(1 for r in cs if r['Y']<0.3)}/{len(cs)}")
        print(f"MC mean |Y|/Rd = {ym:.3f}  P_core={sum(1 for r in mc if r['Y']<0.3)}/{len(mc)}")
        dY = yc - ym
        if ym <= 0.40 and dY >= 0.15:
            print("HINT: MC first-break shifted toward center — continue MC calibration.")
        elif abs(dY) < 0.05:
            print("HINT: MC |Y| ~ CS — little Brazilian benefit from this trial combo.")
        else:
            print(f"HINT: delta(CS-MC)={dY:.3f} — interpret cautiously (partially calibrated).")
    return 0 if mc else 2


if __name__ == "__main__":
    raise SystemExit(main())
