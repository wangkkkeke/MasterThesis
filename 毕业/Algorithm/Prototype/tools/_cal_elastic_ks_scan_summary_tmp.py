#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""CS ks/kn capability summary: kn frozen 2.4e8, rk=0/0.25/0.5."""
from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.stdout.reconfigure(encoding="utf-8")

SEEDS = [20260819, 20260820, 20260821, 20260822, 20260823]
RKS = [
    (0.0, "0.000"),
    (0.25, "0.250"),
    (0.5, "0.500"),
]
KN = 2.4e8
PREFIX = "BR2_BPM_CAL_elastic_ucs_Rbase_ks_kn2.400e+08_rk"


def mean(xs):
    xs = [x for x in xs if x == x]
    return sum(xs) / len(xs) if xs else float("nan")


def cv(xs):
    xs = [x for x in xs if x == x]
    if len(xs) < 2:
        return float("nan")
    m = sum(xs) / len(xs)
    if abs(m) < 1e-30:
        return float("nan")
    var = sum((x - m) ** 2 for x in xs) / (len(xs) - 1)
    return math.sqrt(var) / abs(m)


def main() -> int:
    print("CS ks/kn capability | kn=2.4e8 frozen | Ft immortal | nu sign fixed")
    print("Question: does rk=ks/kn give independent control of E and nu?")
    print(
        f"{'rk':>6} {'seed':>10} {'E_GPa':>8} {'nu':>8} {'R2':>7} "
        f"{'dt/cfl':>7} {'phi':>7}"
    )
    by = {}
    for rk, frag in RKS:
        rows = []
        for seed in SEEDS:
            base = ROOT / "Result" / f"{PREFIX}{frag}_s{seed}u"
            fitp = base / "E_nu_fit.csv"
            if not fitp.exists():
                print(f"{rk:6.3f} {seed:10d} MISSING")
                continue
            d = next(csv.DictReader(open(fitp, encoding="utf-8")))
            phi = float("nan")
            pm = base / "pack_metrics.csv"
            if pm.exists():
                p = next(csv.DictReader(open(pm, encoding="utf-8")))
                phi = float(p["phi"])
            E = float(d["E_model"])
            nu = float(d["nu_model"])
            R2 = float(d["R2"])
            dtc = float(d.get("dt_over_cfl", "nan"))
            print(
                f"{rk:6.3f} {seed:10d} {E/1e9:8.3f} {nu:8.4f} {R2:7.4f} "
                f"{dtc:7.3f} {phi:7.4f}"
            )
            rows.append((E, nu, R2, dtc, phi))
        by[rk] = rows

    print("\n--- mean over seeds ---")
    print(
        f"{'rk':>6} {'ks':>10} {'E_mean':>8} {'E_CV':>7} {'nu_mean':>8} "
        f"{'nu_CV':>7} {'R2':>7} {'dt/cfl':>7}"
    )
    for rk, _ in RKS:
        rows = by.get(rk, [])
        if not rows:
            continue
        Es = [r[0] for r in rows]
        ns = [r[1] for r in rows]
        print(
            f"{rk:6.3f} {rk*KN:10.3e} {mean(Es)/1e9:8.3f} {cv(Es):7.3f} "
            f"{mean(ns):8.4f} {cv(ns):7.3f} {mean([r[2] for r in rows]):7.4f} "
            f"{mean([r[3] for r in rows]):7.3f}"
        )

    print("\n--- capability gates ---")
    if 0.0 in by and 0.5 in by and by[0.0] and by[0.5]:
        nu0 = mean([r[1] for r in by[0.0]])
        nu5 = mean([r[1] for r in by[0.5]])
        E0 = mean([r[0] for r in by[0.0]])
        E5 = mean([r[0] for r in by[0.5]])
        print(f"nu(rk=0)={nu0:.4f}  nu(rk=0.5)={nu5:.4f}  dnu={nu5-nu0:.4f}")
        print(f"E(rk=0)={E0/1e9:.3f} GPa  E(rk=0.5)={E5/1e9:.3f} GPa  "
              f"dE/E0={(E5-E0)/E0 if abs(E0)>0 else float('nan'):.3f}")
        nu_ok = nu5 > nu0 and nu5 > 0.0
        e_ok = E5 > 0 and abs(E5 - E0) / max(abs(E0), 1.0) < 2.0  # no blow-up
        print(f"GATE nu moves toward + and improves: {nu_ok}")
        print(f"GATE E remains finite/controllable: {e_ok}")
        print(
            "PASS capability (allow 2D kn-rk calib later)"
            if nu_ok and e_ok
            else "STOP: audit CS kinematics before wider scan"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
