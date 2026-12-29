#!/usr/bin/env python3
"""Biaxial srv2 hold gate: s3=10/20 only; no phi_macro."""
from __future__ import annotations

import csv
import glob
import os
import sys

ROOT = os.path.join(os.path.dirname(__file__), "..", "Result")
PAT = os.path.join(ROOT, "BR2_BPM_CAL_biax_Rbase_mc_*_srv2_*", "biax_summary.csv")


def main() -> int:
    rows = []
    for path in sorted(glob.glob(PAT)):
        with open(path, newline="") as f:
            for row in csv.DictReader(f):
                s3 = float(row["sigma3_target"])
                if abs(s3 - 10e6) > 1 and abs(s3 - 20e6) > 1:
                    continue
                rows.append(row)
    if not rows:
        print("NO_SRV2_ROWS")
        return 1

    print(
        "s3_MPa\thold\thold_max\ts1_peak_MPa\tS_frac\trunaway\tstop\tvalid\tT/S/TS"
    )
    n_ok = 0
    for row in sorted(rows, key=lambda r: float(r["sigma3_target"])):
        s3 = float(row["sigma3_target"]) / 1e6
        hold = float(row["hold_err"])
        hold_max = float(row.get("hold_err_max", hold))
        s1 = float(row["sigma1_peak"]) / 1e6
        sfrac = float(row["S_frac"])
        runaway = int(float(row.get("runaway", 0)))
        stop = row["stop_reason"]
        valid = int(float(row["valid"]))
        print(
            f"{s3:.0f}\t{hold:.4f}\t{hold_max:.4f}\t{s1:.3f}\t{sfrac:.3f}\t"
            f"{runaway}\t{stop}\t{valid}\t"
            f"{int(float(row['n_T']))}/{int(float(row['n_S']))}/{int(float(row['n_TS']))}"
        )
        ok = (
            valid == 1
            and runaway == 0
            and hold < 0.02
            and stop in ("post_peak", "cascade")
            and sfrac >= 0.5
        )
        n_ok += int(ok)

    print("---")
    print(f"n_cases={len(rows)} n_ok={n_ok}")
    gate = n_ok == len(rows) and len(rows) >= 2
    print("BX_SRV2_HOLD_GATE", "PASS" if gate else "FAIL")
    return 0 if gate else 2


if __name__ == "__main__":
    sys.exit(main())
