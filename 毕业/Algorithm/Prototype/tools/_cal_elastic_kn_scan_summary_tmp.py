#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Phase-2 Elastic kn scan summary (protocol-fixed, intercept OLS)."""
from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.stdout.reconfigure(encoding="utf-8")

SEEDS = [20260819, 20260820, 20260821, 20260822, 20260823]
KNS = [
    (0.5, 1.2e8, "1.200e+08"),
    (1.0, 2.4e8, "2.400e+08"),
    (2.0, 4.8e8, "4.800e+08"),
    (4.0, 9.6e8, "9.600e+08"),
]
E_LO, E_HI = 68.0e9, 69.0e9
PREFIX = "BR2_BPM_CAL_elastic_ucs_Rbase_proto_kn"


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
    print("Phase-2 Elastic kn scan | PROTOCOL FIXED | Ft immortal | intercept OLS")
    print(f"LDB contrast E={E_LO/1e9:.0f}-{E_HI/1e9:.0f} GPa  nu_target=0.26")
    print(
        f"{'mult':>5} {'kn':>10} {'seed':>10} {'E_GPa':>8} {'nu':>8} "
        f"{'R2':>7} {'phi':>7} {'dt/cfl':>7} {'bot/top':>8}"
    )
    by_kn = {}
    for mult, kn, frag in KNS:
        rows = []
        for seed in SEEDS:
            base = ROOT / "Result" / f"{PREFIX}{frag}_s{seed}u"
            fit = base / "E_nu_fit.csv"
            if not fit.exists():
                print(f"{mult:5.1f} {kn:10.3e} {seed:10d} MISSING")
                continue
            with open(fit, encoding="utf-8", errors="replace") as f:
                d = next(csv.DictReader(f))
            phi = Z = float("nan")
            bot = top = "?"
            pm = base / "pack_metrics.csv"
            if pm.exists():
                with open(pm, encoding="utf-8", errors="replace") as f:
                    p = next(csv.DictReader(f))
                phi = float(p["phi"])
                Z = float(p["Z_mean"])
                bot, top = p["bot"], p["top"]
            E = float(d["E_model"])
            nu = float(d["nu_model"])
            R2 = float(d.get("R2", "nan"))
            dtc = float(d.get("dt_over_cfl", "nan"))
            if dtc != dtc and "dt" in d and "dt_cfl" in d:
                dtc = float(d["dt"]) / (float(d["dt_cfl"]) + 1e-30)
            print(
                f"{mult:5.1f} {kn:10.3e} {seed:10d} {E/1e9:8.3f} {nu:8.4f} "
                f"{R2:7.4f} {phi:7.4f} {dtc:7.3f} {bot:>3}/{top:<3}"
            )
            rows.append((E, nu, R2, phi, dtc, Z))
        by_kn[kn] = rows

    print("\n--- mean over seeds (kn -> E) ---")
    print(
        f"{'mult':>5} {'kn':>10} {'E_mean':>8} {'E_CV':>7} {'R2':>7} "
        f"{'nu_raw':>8} {'phi':>7} {'dt/cfl':>7} {'E/kn':>10} {'E_ratio':>8}"
    )
    E_ref = None
    kn_list, E_list = [], []
    for mult, kn, _ in KNS:
        rows = by_kn.get(kn, [])
        if not rows:
            continue
        Es = [r[0] for r in rows]
        Em = mean(Es)
        if E_ref is None:
            E_ref = Em
        er = Em / E_ref if E_ref and E_ref == E_ref and abs(E_ref) > 0 else float("nan")
        print(
            f"{mult:5.1f} {kn:10.3e} {Em/1e9:8.3f} {cv(Es):7.3f} "
            f"{mean([r[2] for r in rows]):7.4f} "
            f"{mean([r[1] for r in rows]):8.4f} "
            f"{mean([r[3] for r in rows]):7.4f} "
            f"{mean([r[4] for r in rows]):7.3f} "
            f"{Em/kn:10.3e} {er:8.3f}"
        )
        kn_list.append(kn)
        E_list.append(Em)

    if len(kn_list) >= 2:
        # only use positive E for log slope
        pts = [(k, e) for k, e in zip(kn_list, E_list) if e > 0]
        print("\n--- E(kn) diagnostics ---")
        mono = all(E_list[i] <= E_list[i + 1] for i in range(len(E_list) - 1))
        print(f"E monotone increasing with kn: {mono}")
        if len(pts) >= 2:
            lx = [math.log(k) for k, _ in pts]
            ly = [math.log(e) for _, e in pts]
            n = len(lx)
            mx, my = sum(lx) / n, sum(ly) / n
            num = sum((lx[i] - mx) * (ly[i] - my) for i in range(n))
            den = sum((lx[i] - mx) ** 2 for i in range(n))
            slope = num / den if den > 0 else float("nan")
            print(f"log(E)/log(kn) slope ≈ {slope:.3f}  (1.0 = linear E∝kn)")
            # linear E = a * kn through origin in kn-E space from means
            s_kk = sum(k * k for k, _ in pts)
            s_ke = sum(k * e for k, e in pts)
            a = s_ke / s_kk if s_kk > 0 else float("nan")
            print(f"OLS E≈a·kn (through 0): a={a:.3e}  => E(GPa)≈{a*2.4e8/1e9:.2f} at kn=2.4e8")
            E_tgt = 0.5 * (E_LO + E_HI)
            if a == a and a > 0:
                kn_star = E_tgt / a
                print(
                    f"naive linear kn* for E={E_tgt/1e9:.1f} GPa: "
                    f"{kn_star:.3e} N/m  ({kn_star/2.4e8:.1f}× baseline)"
                )
            E4 = E_list[-1]
            gap = E_tgt / E4 if E4 > 0 else float("nan")
            print(
                f"at 4× kn: E_mean={E4/1e9:.2f} GPa; "
                f"short of LDB by factor {gap:.1f}"
            )
            print("NOTE: do NOT jump to 8× if 4× still far; use E(kn) curve first.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
