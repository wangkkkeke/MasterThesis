#!/usr/bin/env python3
"""Summarize MC-Bond UCS BREAKING capability runs (temporary c/phi only)."""
from __future__ import annotations

import csv
import glob
import os
import sys

ROOT = os.path.join(os.path.dirname(__file__), "..", "Result")
PAT = os.path.join(ROOT, "BR2_BPM_CAL_ucs_break_Rbase_mc_*", "ucs_break_summary.csv")


def main() -> int:
    rows = []
    for path in sorted(glob.glob(PAT)):
        with open(path, newline="") as f:
            r = csv.DictReader(f)
            for row in r:
                row["_dir"] = os.path.basename(os.path.dirname(path))
                rows.append(row)
    if not rows:
        print("NO_SUMMARY_FOUND", PAT)
        return 1

    print(
        "tag\tstop\tvalid\tcensor\tUCS_peak_MPa\teps_peak\tnb\tT\tS\tTS\t"
        "c_tmp_MPa\tphi_deg\tft_trial_MPa"
    )
    ucs_vals = []
    stops = set()
    for row in rows:
        tag = row["_dir"]
        stop = row["stop_reason"]
        stops.add(stop)
        valid = int(float(row["valid"]))
        censor = int(float(row["censor"]))
        ucs = float(row["UCS_peak"]) / 1e6
        ucs_vals.append(ucs)
        print(
            f"{tag}\t{stop}\t{valid}\t{censor}\t{ucs:.3f}\t"
            f"{float(row['eps_peak']):.3e}\t{int(float(row['n_broken_final']))}\t"
            f"{int(float(row['n_T']))}\t{int(float(row['n_S']))}\t"
            f"{int(float(row['n_TS']))}\t{float(row['c_tmp'])/1e6:.3f}\t"
            f"{float(row['phi_tmp_deg']):.1f}\t{float(row['ft_MC_trial'])/1e6:.2f}"
        )

    # Capability gate (coarse): not all identical UCS; at least one real post-peak;
    # not dominated by safety_censor_no_failure.
    n_post = sum(1 for r in rows if r["stop_reason"] in ("post_peak", "cascade"))
    n_censor = sum(1 for r in rows if int(float(r["censor"])) == 1)
    span = max(ucs_vals) - min(ucs_vals) if ucs_vals else 0.0
    modes_vary = len({(int(float(r["n_T"])), int(float(r["n_S"])), int(float(r["n_TS"]))) for r in rows}) > 1
    print("---")
    print(f"n_cases={len(rows)} n_postpeak_or_cascade={n_post} n_censor={n_censor}")
    print(f"UCS_span_MPa={span:.3f} modes_vary={int(modes_vary)} stops={sorted(stops)}")
    gate = (n_post >= 1) and (n_censor == 0) and (span > 1.0) and modes_vary
    print("CAPABILITY_GATE", "PASS" if gate else "FAIL")
    return 0 if gate else 2


if __name__ == "__main__":
    sys.exit(main())
