#!/usr/bin/env python3
"""C0 1D c-scan summary at phi=30deg (ft_MC_trial temporary)."""
from __future__ import annotations

import csv
import glob
import os
import sys

ROOT = os.path.join(os.path.dirname(__file__), "..", "Result")
# Match only C0 high-c points at phi=30 (100/200/300 MPa); include prior 20/50 for context if present.
WANT_C = {20e6, 50e6, 100e6, 200e6, 240e6, 300e6}
TARGET = 220.0  # MPa


def main() -> int:
    rows = []
    for path in sorted(glob.glob(os.path.join(ROOT, "BR2_BPM_CAL_ucs_break_Rbase_mc_*", "ucs_break_summary.csv"))):
        with open(path, newline="") as f:
            for row in csv.DictReader(f):
                c = float(row["c_tmp"])
                phi = float(row["phi_tmp_deg"])
                if abs(phi - 30.0) > 1e-6:
                    continue
                if min(abs(c - w) for w in WANT_C) > 1.0:  # Pa tolerance
                    continue
                row["_dir"] = os.path.basename(os.path.dirname(path))
                rows.append(row)
    # Prefer latest unique c (by path sort last wins)
    by_c = {}
    for row in rows:
        by_c[round(float(row["c_tmp"]), 1)] = row
    rows = [by_c[k] for k in sorted(by_c)]
    if not rows:
        print("NO_C0_ROWS")
        return 1

    print("c_MPa\tUCS_peak_MPa\tdUCS_vs_220\tstop\tvalid\tT/S/TS\teps_peak")
    ucs_list = []
    for row in rows:
        c_mpa = float(row["c_tmp"]) / 1e6
        ucs = float(row["UCS_peak"]) / 1e6
        ucs_list.append((c_mpa, ucs, row))
        print(
            f"{c_mpa:.1f}\t{ucs:.3f}\t{ucs - TARGET:+.3f}\t{row['stop_reason']}\t"
            f"{int(float(row['valid']))}\t"
            f"{int(float(row['n_T']))}/{int(float(row['n_S']))}/{int(float(row['n_TS']))}\t"
            f"{float(row['eps_peak']):.3e}"
        )

    below = [u for c, u, _ in ucs_list if u < TARGET]
    above = [u for c, u, _ in ucs_list if u > TARGET]
    bracket = bool(below) and bool(above)
    nearest = min(ucs_list, key=lambda t: abs(t[1] - TARGET))
    print("---")
    print(f"target_MPa={TARGET}")
    print(f"bracket_220={'YES' if bracket else 'NO'}")
    print(
        f"nearest: c={nearest[0]:.1f} MPa -> UCS={nearest[1]:.3f} MPa "
        f"(d={nearest[1]-TARGET:+.3f})"
    )
    if bracket:
        lo = max(below)
        hi = min(above)
        print(f"usable_interval: UCS in [{lo:.3f}, {hi:.3f}] MPa straddles 220")
    return 0


if __name__ == "__main__":
    sys.exit(main())
