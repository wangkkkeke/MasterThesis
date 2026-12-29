#!/usr/bin/env python3
"""Biaxial phi-ident: q=A+B*s3 per phiBond; test phiBond↑ => phi_macro↑."""
from __future__ import annotations

import csv
import glob
import math
import os
import sys
from collections import defaultdict

ROOT = os.path.join(os.path.dirname(__file__), "..", "Result")
PAT = os.path.join(ROOT, "BR2_BPM_CAL_biax_Rbase_mc_*_srv2_*", "biax_summary.csv")
PHI_SET = {30.0, 45.0, 60.0}
S3_SET = {5.0e6, 10.0e6, 20.0e6}


def fit_ab(xs: list[float], ys: list[float]) -> tuple[float, float, float]:
    n = len(xs)
    if n < 2:
        return float("nan"), float("nan"), float("nan")
    mx = sum(xs) / n
    my = sum(ys) / n
    den = sum((x - mx) ** 2 for x in xs)
    if den <= 0.0:
        return float("nan"), float("nan"), float("nan")
    B = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / den
    A = my - B * mx
    ss_tot = sum((y - my) ** 2 for y in ys)
    ss_res = sum((y - (A + B * x)) ** 2 for x, y in zip(xs, ys))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0.0 else float("nan")
    return A, B, r2


def mc_from_ab(A: float, B: float) -> tuple[float, float]:
    """q=A+B*s3 -> continuum MC: B=2sinφ/(1-sinφ), A=2c cosφ/(1-sinφ)."""
    if not math.isfinite(A) or not math.isfinite(B) or B <= -2.0 + 1e-12:
        return float("nan"), float("nan")
    s = B / (B + 2.0)
    if s <= -1.0 or s >= 1.0:
        return float("nan"), float("nan")
    phi = math.degrees(math.asin(s))
    cphi = math.cos(math.radians(phi))
    if abs(cphi) < 1e-12:
        return phi, float("nan")
    c = A * (1.0 - s) / (2.0 * cphi)
    return phi, c


def main() -> int:
    rows = []
    for path in sorted(glob.glob(PAT)):
        with open(path, newline="") as f:
            for row in csv.DictReader(f):
                phi = float(row["phi_Bond_deg"])
                s3 = float(row["sigma3_target"])
                if phi not in PHI_SET:
                    continue
                if min(abs(s3 - t) for t in S3_SET) > 1.0:
                    continue
                row["_path"] = path
                rows.append(row)
    if not rows:
        print("NO_PHIID_ROWS")
        return 1

    print(
        "phiBond\ts3_MPa\tq_MPa\ts1_peak\thold\trunaway\tstop\tvalid\tS_frac\tT/S/TS\ttag"
    )
    by_phi: dict[float, list] = defaultdict(list)
    n_ok = 0
    for row in sorted(
        rows, key=lambda r: (float(r["phi_Bond_deg"]), float(r["sigma3_target"]))
    ):
        phi = float(row["phi_Bond_deg"])
        s3 = float(row["sigma3_target"])
        s1 = float(row["sigma1_peak"])
        q = s1 - s3
        hold = float(row["hold_err"])
        runaway = int(float(row.get("runaway", 0)))
        stop = row["stop_reason"]
        valid = int(float(row["valid"]))
        sfrac = float(row["S_frac"])
        ok = (
            valid == 1
            and runaway == 0
            and hold < 0.02
            and stop in ("post_peak", "cascade")
            and sfrac >= 0.5
            and s1 < 1.0e9  # reject GPa-scale non-physical peaks
        )
        n_ok += int(ok)
        tag = "OK" if ok else "BAD"
        print(
            f"{phi:.0f}\t{s3/1e6:.0f}\t{q/1e6:.3f}\t{s1/1e6:.3f}\t{hold:.4f}\t"
            f"{runaway}\t{stop}\t{valid}\t{sfrac:.3f}\t"
            f"{int(float(row['n_T']))}/{int(float(row['n_S']))}/{int(float(row['n_TS']))}\t{tag}"
        )
        if ok:
            by_phi[phi].append((s3, q))

    print("---")
    print("phiBond\tA_MPa\tB\tR2\tphi_macro_deg\tc_macro_MPa\tn")
    phis = sorted(by_phi.keys())
    macros = []
    for phi in phis:
        pts = sorted(by_phi[phi], key=lambda t: t[0])
        xs = [p[0] for p in pts]
        ys = [p[1] for p in pts]
        A, B, r2 = fit_ab(xs, ys)
        phi_m, c_m = mc_from_ab(A, B)
        macros.append(phi_m)
        print(
            f"{phi:.0f}\t{A/1e6:.3f}\t{B:.4f}\t{r2:.4f}\t"
            f"{phi_m:.2f}\t{c_m/1e6:.3f}\t{len(pts)}"
        )

    mono = all(
        math.isfinite(macros[i])
        and math.isfinite(macros[i + 1])
        and macros[i + 1] > macros[i] + 0.5
        for i in range(len(macros) - 1)
    )
    print("---")
    print(f"n_cases={len(rows)} n_ok={n_ok}")
    print("phi_macro_seq_deg", " ".join(f"{m:.2f}" if math.isfinite(m) else "nan" for m in macros))
    print("PHI_BOND_MONOTONE", "YES" if mono and len(macros) >= 3 else "NO")
    # Identifiability gate: 9 ok points + monotone phi_macro
    gate = n_ok == 9 and len(rows) >= 9 and mono
    print("BX_PHIID_GATE", "PASS" if gate else "FAIL")
    return 0 if gate else 2


if __name__ == "__main__":
    sys.exit(main())
