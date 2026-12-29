#!/usr/bin/env python3
"""S0 force-servo protocol check: tau_peak(sn) mono + envelope fit (c=50, phi=30)."""
from __future__ import annotations

import csv
import glob
import math
import os
import sys

ROOT = os.path.join(os.path.dirname(__file__), "..", "Result")
PAT = os.path.join(
    ROOT, "BR2_BPM_CAL_shear_S0_Rbase_mc_*_nservo_*", "shear_S0_summary.csv"
)
C_WANT, PHI_WANT = 50.0e6, 30.0


def ols(points):
    n = len(points)
    if n < 2:
        return None
    sx = sum(p[0] for p in points)
    sy = sum(p[1] for p in points)
    sxx = sum(p[0] * p[0] for p in points)
    sxy = sum(p[0] * p[1] for p in points)
    den = n * sxx - sx * sx
    if abs(den) < 1e-30:
        return None
    m = (n * sxy - sx * sy) / den
    b = (sy - m * sx) / n
    ymean = sy / n
    ss_tot = sum((p[1] - ymean) ** 2 for p in points)
    ss_res = sum((p[1] - (b + m * p[0])) ** 2 for p in points)
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else float("nan")
    return b, math.degrees(math.atan(m)), r2, m


def main() -> int:
    rows = []
    for path in sorted(glob.glob(PAT)):
        with open(path, newline="") as f:
            for row in csv.DictReader(f):
                if abs(float(row["c_trial"]) - C_WANT) > 1e5:
                    continue
                if abs(float(row["phi_Bond_deg"]) - PHI_WANT) > 1e-6:
                    continue
                if row.get("normal_mode", "nservo") not in ("nservo",):
                    continue
                rows.append(row)
    if not rows:
        print("NO_NSERVO_ROWS")
        return 1

    pts = []
    print("sn_tgt_MPa\tsn_peak_MPa\tsn_mean_MPa\ttau_peak_MPa\tstop\tvalid\thold_err")
    n_post = n_censor = 0
    for row in sorted(rows, key=lambda r: float(r["sigma_n_target"])):
        sn = float(row["sigma_n_target"])
        snp = float(row["sigma_n_at_peak"])
        snm = float(row.get("sigma_n_mean_shear", "nan"))
        tau = float(row["tau_peak"])
        stop = row["stop_reason"]
        valid = int(float(row["valid"]))
        hold = abs(snm - sn) / sn if sn > 0 else float("nan")
        if stop in ("post_peak", "cascade"):
            n_post += 1
        if int(float(row["censor"])) == 1:
            n_censor += 1
        print(
            f"{sn/1e6:.1f}\t{snp/1e6:.3f}\t{snm/1e6:.3f}\t{tau/1e6:.3f}\t"
            f"{stop}\t{valid}\t{hold:.3f}"
        )
        if valid == 1 and stop in ("post_peak", "cascade"):
            pts.append((sn, tau))  # fit on target sn (controlled)
            # also keep measured mean for diagnostics

    print("--- fit on (sn_target, tau_peak) ---")
    fit = ols(pts)
    if not fit:
        print("FIT_FAIL")
        return 2
    c, phi, r2, tanphi = fit
    taus = [p[1] for p in pts]
    mono = all(taus[i] <= taus[i + 1] + 1e-6 for i in range(len(taus) - 1))
    print(f"c_macro_MPa={c/1e6:.3f} phi_macro_deg={phi:.2f} R2={r2:.4f} n={len(pts)}")
    print(f"tau_mono_up_with_sn={int(mono)}")
    print(f"n_cases={len(rows)} n_post={n_post} n_censor={n_censor}")
    gate = (
        len(pts) >= 3
        and n_censor == 0
        and n_post == len(rows)
        and mono
        and r2 >= 0.90
        and tanphi > 0.0
    )
    print("NSERVO_PROTO_GATE", "PASS" if gate else "FAIL")
    return 0 if gate else 2


if __name__ == "__main__":
    sys.exit(main())
