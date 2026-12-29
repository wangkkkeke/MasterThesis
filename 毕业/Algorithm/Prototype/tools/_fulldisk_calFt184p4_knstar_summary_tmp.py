#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Summarize Full-disk M1 Brazilian with Phase-2 freeze:
kn*=4.3e8, ks*=1.29e8 (rk=0.30), Ft*=184.4 N. Independent validation only."""
from __future__ import annotations

import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.stdout.reconfigure(encoding="utf-8")

SEEDS = [20260819, 20260820, 20260821, 20260822, 20260823]
FT_STAR = 184.4
KN_STAR = 4.3e8
KS_STAR = 1.29e8
TAG = "Rbase_fulldisk_m1_calFt184p4_knstar_brk"
POLAR_Y, CORE_Y = 0.80, 0.30
RD, TH = 0.05, 0.005
D = 2.0 * RD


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


def main() -> int:
    print(
        f"Phase-2 Brazilian | kn*={KN_STAR:.3e} ks*={KS_STAR:.3e} "
        f"Ft*={FT_STAR} N | tag={TAG}"
    )
    print("Independent validation only — do NOT retune Ft*/kn*/ks*/M1.")
    print(
        f"{'seed':>8} {'|Y|/Rd':>8} {'zone':>6} {'Sc':>6} "
        f"{'Ppeak':>10} {'BTS_MPa':>8} {'step':>8} {'nb':>5}"
    )
    rows = []
    for seed in SEEDS:
        base = ROOT / f"Result/BR2_BPM_L3XBC_PUREDEM_{TAG}_s{seed}u"
        pf = base / "report/puredem_field.csv"
        if not pf.exists():
            print(f"{seed:>8} MISSING {base.name}")
            continue
        d = {}
        with open(pf, encoding="utf-8", errors="replace") as f:
            for row in csv.reader(f):
                if len(row) >= 2 and row[0] != "key":
                    d[row[0]] = row[1]
        Y = abs(float(d.get("first_break_y_over_Rd", "nan")))
        step = int(float(d.get("step", "-1")))
        nb = int(float(d.get("n_broken", d.get("broken", "-1"))))
        Ppeak = float("nan")
        led = base / "monitor/mapx_ledger.csv"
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
        if Ppeak != Ppeak:
            fd = base / "curve/force_displacement.csv"
            if fd.exists():
                Ppeak = 0.0
                with open(fd, encoding="utf-8", errors="replace") as f:
                    for r in csv.DictReader(f):
                        if "load" in r and r["load"]:
                            Ppeak = max(Ppeak, abs(float(r["load"])))
        # crack path: first few breaks from events
        path_note = ""
        brk = base / "events/bond_break.csv"
        if brk.exists():
            ids = []
            with open(brk, encoding="utf-8", errors="replace") as f:
                for r in csv.DictReader(f):
                    ids.append(r.get("bond_id", "?"))
                    if len(ids) >= 5:
                        break
            path_note = "->" .join(ids)
        bts = (
            2.0 * Ppeak / (3.141592653589793 * D * TH) if Ppeak == Ppeak else float("nan")
        )
        z = zone(Y)
        sc = scenario(Y)
        print(
            f"{seed:>8} {Y:8.3f} {z:>6} {sc:>6} "
            f"{Ppeak:10.3e} {bts/1e6:8.3f} {step:8d} {nb:5d}"
        )
        if path_note:
            print(f"         crack_ids: {path_note}")
        rows.append((Y, z, sc, Ppeak, bts, path_note))

    if not rows:
        return 1
    Ys = [r[0] for r in rows]
    Ps = [r[3] for r in rows if r[3] == r[3]]
    BTs = [r[4] for r in rows if r[4] == r[4]]
    print(
        f"mean |Y|/Rd={sum(Ys)/len(Ys):.3f}  "
        f"P(Y<0.3)={sum(1 for y in Ys if y < 0.3)/len(Ys):.2f}  "
        f"P(Y<0.5)={sum(1 for y in Ys if y < 0.5)/len(Ys):.2f}  "
        f"polar={sum(1 for r in rows if r[1]=='polar')}/"
        f"{len(rows)} mid={sum(1 for r in rows if r[1]=='mid')}/"
        f"{len(rows)} core={sum(1 for r in rows if r[1]=='core')}/{len(rows)}"
    )
    print(
        f"Scenario I={sum(1 for r in rows if r[2]=='I')}/"
        f"{len(rows)}  II+II-mid={sum(1 for r in rows if r[2]!='I')}/{len(rows)}"
    )
    if Ps:
        print(
            f"Ppeak mean={sum(Ps)/len(Ps):.3e}  "
            f"σt,B mean={sum(BTs)/len(BTs)/1e6:.3f} MPa  "
            f"(LDB BTS ref≈8.8 MPa; DT σt=6.9 MPa)"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
