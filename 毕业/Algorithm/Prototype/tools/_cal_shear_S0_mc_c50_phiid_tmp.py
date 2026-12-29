#!/usr/bin/env python3
"""S0 phi-identifiability at fixed c_trial (default filter c~50 MPa)."""
from __future__ import annotations

import csv
import glob
import math
import os
import sys

ROOT = os.path.join(os.path.dirname(__file__), "..", "Result")
PAT = os.path.join(ROOT, "BR2_BPM_CAL_shear_S0_Rbase_mc_*", "shear_S0_summary.csv")
C_WANT = 50.0e6
C_TOL = 1.0e5
PHI_REF = 59.0


def ols_c_phi(points):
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
    return c, phi, r2


def main() -> int:
    rows = []
    for path in sorted(glob.glob(PAT)):
        with open(path, newline="") as f:
            for row in csv.DictReader(f):
                if abs(float(row["c_trial"]) - C_WANT) > C_TOL:
                    continue
                row["_dir"] = os.path.basename(os.path.dirname(path))
                rows.append(row)
    if not rows:
        print("NO_S0_C50_ROWS")
        return 1

    print("phi_Bond\tsn_MPa\ttau_peak_MPa\tstop\tvalid\tT/S/TS\tS_frac")
    by_phi = {}
    by_sn = {}
    n_post = n_censor = 0
    for row in rows:
        pb = float(row["phi_Bond_deg"])
        sn = float(row["sigma_n_target"]) / 1e6
        tau = float(row["tau_peak"]) / 1e6
        nt = int(float(row["n_T"]))
        ns = int(float(row["n_S"]))
        nts = int(float(row["n_TS"]))
        nb = max(1, int(float(row["n_broken_final"])))
        sfrac = (ns + nts) / nb
        stop = row["stop_reason"]
        valid = int(float(row["valid"]))
        if stop in ("post_peak", "cascade"):
            n_post += 1
        if int(float(row["censor"])) == 1:
            n_censor += 1
        print(
            f"{pb:.1f}\t{sn:.1f}\t{tau:.3f}\t{stop}\t{valid}\t"
            f"{nt}/{ns}/{nts}\t{sfrac:.3f}"
        )
        by_phi.setdefault(pb, []).append(
            (float(row["sigma_n_target"]), float(row["tau_peak"]), valid, stop)
        )
        by_sn.setdefault(sn, []).append((pb, tau, sfrac))

    print("--- tau vs phi_Bond at fixed sn ---")
    tau_mono_ok = True
    for sn in sorted(by_sn):
        pts = sorted(by_sn[sn], key=lambda t: t[0])
        taus = [t[1] for t in pts]
        mono = all(taus[i] <= taus[i + 1] + 1e-9 for i in range(len(taus) - 1))
        span = max(taus) - min(taus)
        tau_mono_ok = tau_mono_ok and mono and span > 0.5  # MPa
        print(
            f"sn={sn:.0f} MPa tau={','.join(f'{t:.3f}' for t in taus)} "
            f"span={span:.3f} mono={int(mono)}"
        )

    print("--- envelope fits ---")
    print("phi_Bond\tc_macro_MPa\tphi_macro_deg\tR2\tn")
    phi_macros = []
    for pb in sorted(by_phi):
        pts = [
            (sn, tau)
            for sn, tau, valid, stop in by_phi[pb]
            if valid == 1 and stop in ("post_peak", "cascade")
        ]
        fit = ols_c_phi(pts)
        if not fit:
            print(f"{pb:.1f}\tFAIL n={len(pts)}")
            continue
        c, phi, r2 = fit
        phi_macros.append((pb, phi, c, r2))
        print(f"{pb:.1f}\t{c/1e6:.3f}\t{phi:.2f}\t{r2:.4f}\t{len(pts)}")

    phi_mono = all(
        phi_macros[i][1] <= phi_macros[i + 1][1] + 1e-9
        for i in range(len(phi_macros) - 1)
    ) if len(phi_macros) >= 2 else False
    r2_ok = all(t[3] >= 0.90 for t in phi_macros) if phi_macros else False
    modes_vary = len({
        (int(float(r["n_T"])), int(float(r["n_S"])), int(float(r["n_TS"])))
        for r in rows
    }) > 1

    print("--- gate ---")
    print(f"n_cases={len(rows)} n_post={n_post} n_censor={n_censor}")
    print(f"tau_peak_mono_up_with_phiBond_at_each_sn={int(tau_mono_ok)}")
    print(f"phi_macro_mono_up_with_phiBond={int(phi_mono)}")
    print(f"all_R2_ge_0.90={int(r2_ok)}")
    print(f"modes_vary={int(modes_vary)}")
    gate = (
        n_post == len(rows)
        and n_censor == 0
        and tau_mono_ok
        and phi_mono
        and r2_ok
        and modes_vary
    )
    print("PHI_ID_GATE", "PASS" if gate else "FAIL")
    return 0 if gate else 2


if __name__ == "__main__":
    sys.exit(main())
