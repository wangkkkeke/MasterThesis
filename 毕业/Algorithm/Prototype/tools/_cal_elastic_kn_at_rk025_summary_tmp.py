#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Elastic calib at frozen rk=0.25: kn multiples -> (E, nu)."""
from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.stdout.reconfigure(encoding="utf-8")

SEEDS = [20260819, 20260820, 20260821, 20260822, 20260823]
# (mult, kn, snprintf %.3e fragment)
KNS = [
    (0.5, 1.2e8, "1.200e+08"),
    (1.0, 2.4e8, "2.400e+08"),
    (1.5, 3.6e8, "3.600e+08"),
    (2.0, 4.8e8, "4.800e+08"),
    (2.5, 6.0e8, "6.000e+08"),
]
RK_FRAG = "0.250"
E_LO, E_HI, NU_T = 68.0e9, 69.0e9, 0.26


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


def dist(E, nu):
    # normalized distance to (68.5 GPa, 0.26)
    Et = 0.5 * (E_LO + E_HI)
    return math.hypot((E - Et) / Et, (nu - NU_T) / max(abs(NU_T), 0.05))


def main() -> int:
    print("Elastic calib | rk=0.25 frozen | kn scan | CS | nu sign fixed")
    print(f"target E={E_LO/1e9:.0f}-{E_HI/1e9:.0f} GPa  nu={NU_T}")
    print(
        f"{'mult':>5} {'kn':>10} {'seed':>10} {'E_GPa':>8} {'nu':>8} "
        f"{'R2':>7} {'dt/cfl':>7} {'ok':>3}"
    )
    by = {}
    for mult, kn, frag in KNS:
        rows = []
        for seed in SEEDS:
            base = (
                ROOT
                / f"Result/BR2_BPM_CAL_elastic_ucs_Rbase_ks_kn{frag}_rk{RK_FRAG}_s{seed}u"
            )
            fitp = base / "E_nu_fit.csv"
            if not fitp.exists():
                print(f"{mult:5.1f} {kn:10.3e} {seed:10d} MISSING")
                continue
            d = next(csv.DictReader(open(fitp, encoding="utf-8")))
            E = float(d["E_model"])
            nu = float(d["nu_model"])
            R2 = float(d["R2"])
            dtc = float(d.get("dt_over_cfl", "nan"))
            ok = R2 >= 0.85 and dtc <= 0.40 + 1e-9 and E > 0
            print(
                f"{mult:5.1f} {kn:10.3e} {seed:10d} {E/1e9:8.3f} {nu:8.4f} "
                f"{R2:7.4f} {dtc:7.3f} {'Y' if ok else 'N':>3}"
            )
            rows.append((E, nu, R2, dtc, ok))
        by[kn] = rows

    print("\n--- mean (valid seeds only if possible) ---")
    print(
        f"{'mult':>5} {'kn':>10} {'E_mean':>8} {'E_CV':>7} {'nu_mean':>8} "
        f"{'nu_CV':>7} {'R2':>7} {'n_ok':>4} {'dist*':>7}"
    )
    best = None
    for mult, kn, _ in KNS:
        rows = by.get(kn, [])
        okrows = [r for r in rows if r[4]]
        use = okrows if okrows else rows
        if not use:
            continue
        Es = [r[0] for r in use]
        ns = [r[1] for r in use]
        Em, nm = mean(Es), mean(ns)
        d = dist(Em, nm)
        print(
            f"{mult:5.1f} {kn:10.3e} {Em/1e9:8.3f} {cv(Es):7.3f} {nm:8.4f} "
            f"{cv(ns):7.3f} {mean([r[2] for r in use]):7.4f} "
            f"{len(okrows):4d} {d:7.3f}"
        )
        cand = (d, mult, kn, Em, nm)
        if best is None or cand[0] < best[0]:
            best = cand

    if best:
        print(
            f"\nclosest to (68.5 GPa, 0.26): mult={best[1]} kn={best[2]:.3e} "
            f"E={best[3]/1e9:.2f} GPa nu={best[4]:.4f} dist={best[0]:.3f}"
        )
        Et = 0.5 * (E_LO + E_HI)
        print(
            f"E gap factor={Et/best[3]:.2f}  nu error={best[4]-NU_T:+.4f}"
            if best[3] > 0
            else ""
        )
        if best[3] < 0.8 * E_LO or abs(best[4] - NU_T) > 0.08:
            print("HINT: may need rk=0.20 or 0.30 local tweak (not wider scan).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
