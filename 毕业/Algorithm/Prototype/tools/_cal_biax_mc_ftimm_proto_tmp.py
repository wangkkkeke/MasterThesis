#!/usr/bin/env python3
"""Biaxial ft-immortal shear-isolation protocol gate."""
from __future__ import annotations

import csv
import glob
import math
import os
import sys

ROOT = os.path.join(os.path.dirname(__file__), "..", "Result")
PAT = os.path.join(ROOT, "BR2_BPM_CAL_biax_Rbase_mc_*", "biax_summary.csv")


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
    # MC: sigma1 = 2c cosφ/(1-sinφ) + sigma3*(1+sinφ)/(1-sinφ)
    # For slope m=(1+sin)/(1-sin) => sinφ=(m-1)/(m+1)
    if m <= 0:
        phi = float("nan")
    else:
        s = (m - 1.0) / (m + 1.0)
        if abs(s) >= 1.0:
            phi = float("nan")
        else:
            phi = math.degrees(math.asin(s))
    return b, phi, r2, m


def main() -> int:
    rows = []
    for path in sorted(glob.glob(PAT)):
        with open(path, newline="") as f:
            for row in csv.DictReader(f):
                rows.append(row)
    if not rows:
        print("NO_BIAX_ROWS")
        return 1

    print(
        "s3_tgt_MPa\ts3_mean_MPa\thold_err\ts1_peak_MPa\tS_frac\tstop\tvalid\tT/S/TS"
    )
    pts = []
    n_post = n_censor = 0
    hold_ok = True
    shear_dom = True
    for row in sorted(rows, key=lambda r: float(r["sigma3_target"])):
        s3 = float(row["sigma3_target"]) / 1e6
        s3m = float(row["sigma3_mean_axial"]) / 1e6
        hold = float(row["hold_err"])
        s1 = float(row["sigma1_peak"]) / 1e6
        sfrac = float(row["S_frac"])
        stop = row["stop_reason"]
        valid = int(float(row["valid"]))
        if stop in ("post_peak", "cascade"):
            n_post += 1
        if int(float(row["censor"])) == 1:
            n_censor += 1
        if hold >= 0.02:
            hold_ok = False
        if sfrac < 0.5:
            shear_dom = False
        print(
            f"{s3:.1f}\t{s3m:.3f}\t{hold:.3f}\t{s1:.3f}\t{sfrac:.3f}\t"
            f"{stop}\t{valid}\t"
            f"{int(float(row['n_T']))}/{int(float(row['n_S']))}/{int(float(row['n_TS']))}"
        )
        if valid == 1 and stop in ("post_peak", "cascade"):
            pts.append((float(row["sigma3_target"]), float(row["sigma1_peak"])))

    fit = ols(pts) if len(pts) >= 2 else None
    print("--- fit sigma1 = a + m*sigma3 ---")
    if not fit:
        print("FIT_FAIL")
        print("BIAX_FTIMM_GATE FAIL")
        return 2
    a, phi, r2, m = fit
    s1s = [p[1] for p in pts]
    mono = all(s1s[i] <= s1s[i + 1] + 1e-6 for i in range(len(s1s) - 1))
    print(
        f"intercept_MPa={a/1e6:.3f} slope={m:.3f} phi_macro_deg={phi:.2f} "
        f"R2={r2:.4f} n={len(pts)}"
    )
    print(f"s1_mono_up_with_s3={int(mono)}")
    print(f"hold_err_all_lt_2pct={int(hold_ok)}")
    print(f"S_or_TS_dominant_all={int(shear_dom)}")
    print(f"n_cases={len(rows)} n_post={n_post} n_censor={n_censor}")
    gate = (
        n_post == len(rows)
        and n_censor == 0
        and hold_ok
        and shear_dom
        and mono
        and m > 0
        and (phi == phi and phi > 0)  # not nan
        and r2 >= 0.90
    )
    print("BIAX_FTIMM_GATE", "PASS" if gate else "FAIL")
    return 0 if gate else 2


if __name__ == "__main__":
    sys.exit(main())
