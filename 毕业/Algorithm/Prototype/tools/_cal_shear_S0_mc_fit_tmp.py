#!/usr/bin/env python3
"""S0 direct-shear matrix: fit tau = c_macro + sn * tan(phi_macro) per phi_Bond."""
from __future__ import annotations

import csv
import glob
import math
import os
import sys

ROOT = os.path.join(os.path.dirname(__file__), "..", "Result")
PAT = os.path.join(ROOT, "BR2_BPM_CAL_shear_S0_Rbase_mc_*", "shear_S0_summary.csv")
PHI_REF = 59.0


def ols_c_phi(points):
    """points: list of (sn, tau). Return c, phi_deg, R2."""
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
    tanphi = (n * sxy - sx * sy) / den
    c = (sy - tanphi * sx) / n
    phi = math.degrees(math.atan(tanphi))
    ymean = sy / n
    ss_tot = sum((p[1] - ymean) ** 2 for p in points)
    ss_res = sum((p[1] - (c + tanphi * p[0])) ** 2 for p in points)
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else float("nan")
    return c, phi, r2, tanphi


def main() -> int:
    rows = []
    for path in sorted(glob.glob(PAT)):
        with open(path, newline="") as f:
            for row in csv.DictReader(f):
                row["_dir"] = os.path.basename(os.path.dirname(path))
                rows.append(row)
    if not rows:
        print("NO_S0_ROWS")
        return 1

    print(
        "phi_Bond\tsn_MPa\ttau_peak_MPa\tsn_at_peak_MPa\tstop\tvalid\tT/S/TS"
    )
    by_phi = {}
    n_post = 0
    n_censor = 0
    for row in rows:
        pb = float(row["phi_Bond_deg"])
        sn = float(row["sigma_n_target"]) / 1e6
        tau = float(row["tau_peak"]) / 1e6
        snp = float(row["sigma_n_at_peak"]) / 1e6
        valid = int(float(row["valid"]))
        stop = row["stop_reason"]
        if stop in ("post_peak", "cascade"):
            n_post += 1
        if int(float(row["censor"])) == 1:
            n_censor += 1
        print(
            f"{pb:.1f}\t{sn:.1f}\t{tau:.3f}\t{snp:.3f}\t{stop}\t{valid}\t"
            f"{int(float(row['n_T']))}/{int(float(row['n_S']))}/{int(float(row['n_TS']))}"
        )
        by_phi.setdefault(pb, []).append((float(row["sigma_n_target"]), float(row["tau_peak"]), valid, stop))

    print("--- fits (valid post_peak/cascade only; sn_target) ---")
    print("phi_Bond\tc_macro_MPa\tphi_macro_deg\tR2\tn_pts\tvs_phi_ref59")
    phi_macros = []
    for pb in sorted(by_phi):
        pts = [
            (sn, tau)
            for sn, tau, valid, stop in by_phi[pb]
            if valid == 1 and stop in ("post_peak", "cascade")
        ]
        fit = ols_c_phi(pts)
        if not fit:
            print(f"{pb:.1f}\tFAIL_FIT\tn={len(pts)}")
            continue
        c, phi, r2, _ = fit
        phi_macros.append((pb, phi, c, r2, len(pts)))
        print(
            f"{pb:.1f}\t{c/1e6:.3f}\t{phi:.2f}\t{r2:.4f}\t{len(pts)}\t"
            f"{phi - PHI_REF:+.2f}"
        )

    mono = all(
        phi_macros[i][1] <= phi_macros[i + 1][1] + 1e-9
        for i in range(len(phi_macros) - 1)
    ) if len(phi_macros) >= 2 else False
    covers = any(abs(t[1] - PHI_REF) < 15.0 for t in phi_macros)  # coarse band
    print("---")
    print(f"n_cases={len(rows)} n_post={n_post} n_censor={n_censor}")
    print(f"phi_macro_monotonic_in_phiBond={int(mono)}")
    print(f"any_phi_macro_near_ref59_pm15={int(covers)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
