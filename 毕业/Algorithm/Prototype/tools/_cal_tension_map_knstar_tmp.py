#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Phase-2 Direct Tension Ft map at frozen kn*=4.3e8, rk*=0.30. Only valid==1."""
from __future__ import annotations

import csv
import glob
import os
import sys

ROOT = os.path.join(os.path.dirname(__file__), "..", "Result")
TARGET = 6.9e6
# Phase-2 kn*/rk* tag fragment from snprintf %.3e / %.3f
GLOB = os.path.join(
    ROOT, "BR2_BPM_CAL_tension_Rbase_kn4.300e+08_rk0.300_Ft*_s*/tension_summary.csv"
)


def main() -> int:
    rows = []
    for path in sorted(glob.glob(GLOB)):
        with open(path, newline="", encoding="utf-8") as f:
            for row in csv.DictReader(f):
                rows.append(row)
    if not rows:
        print("No Phase-2 tension_summary.csv found:", GLOB)
        return 1

    out = os.path.join(ROOT, "BR2_BPM_CAL_Ft_vs_sigma_t_knstar.csv")
    keys = list(rows[0].keys())
    with open(out, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for row in rows:
            w.writerow(row)

    print("Phase-2 DT | kn*=4.3e8 rk*=0.30 | Ft*=670 VOID")
    print("Ft    sigma_MPa  valid censor stop_reason              nb")
    valid_pts = []
    for row in rows:
        ft = float(row["Ft_micro"])
        sig = float(row["sigma_t_macro"])
        valid = int(float(row["valid"]))
        censor = int(float(row.get("censor", "0")))
        stop = row.get("stop_reason", "?")
        nb = int(float(row.get("n_broken_final", "-1")))
        print(f"{ft:<5g} {sig/1e6:8.4f}  {valid:5d} {censor:6d} {stop:<24} {nb}")
        if valid == 1:
            valid_pts.append((ft, sig))

    if not valid_pts:
        print("No valid UTS points — cannot invert Ft*")
        print(f"Wrote {out}")
        return 2

    sigs = [s for _, s in valid_pts]
    lo, hi = min(sigs), max(sigs)
    print(f"SIGMA_T_TARGET={TARGET:.4e}  valid_range=[{lo:.4e},{hi:.4e}]")
    if lo <= TARGET <= hi:
        pts = sorted(valid_pts, key=lambda x: x[1])
        Ft_star = None
        for (f0, s0), (f1, s1) in zip(pts, pts[1:]):
            if min(s0, s1) <= TARGET <= max(s0, s1):
                a = 0.0 if abs(s1 - s0) < 1e-30 else (TARGET - s0) / (s1 - s0)
                Ft_star = f0 + a * (f1 - f0)
                print(
                    f"LINEAR INTERP VALID: ({f0:g},{s0/1e6:.3f})-"
                    f"({f1:g},{s1/1e6:.3f}) => Ft*~{Ft_star:.4g} N"
                )
                break
        if Ft_star is None:
            Ft_star = min(valid_pts, key=lambda x: abs(x[1] - TARGET))[0]
            print(f"NEAREST VALID: Ft*~{Ft_star:.4g} N")
    else:
        print("NOT BRACKETED among VALID (do not use safety_censor points)")
    print(f"Wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
