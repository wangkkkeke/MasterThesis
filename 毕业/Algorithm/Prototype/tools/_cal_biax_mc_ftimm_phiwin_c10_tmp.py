#!/usr/bin/env python3
"""High-phi destroy window gate: c_trial=10 MPa; phi=45/60; s3=5/10/20."""
from __future__ import annotations

import csv
import glob
import os
import sys

ROOT = os.path.join(os.path.dirname(__file__), "..", "Result")
PAT = os.path.join(ROOT, "BR2_BPM_CAL_biax_Rbase_mc_*_srv2_*", "biax_summary.csv")
PHI_SET = {45.0, 60.0}
S3_SET = {5.0e6, 10.0e6, 20.0e6}
C_TRIAL = 10.0e6
S1_CAP = 1.0e9  # reject GPa-scale non-physical peaks


def main() -> int:
    rows = []
    for path in sorted(glob.glob(PAT)):
        with open(path, newline="") as f:
            for row in csv.DictReader(f):
                c = float(row["c_trial"])
                phi = float(row["phi_Bond_deg"])
                s3 = float(row["sigma3_target"])
                if abs(c - C_TRIAL) > 1.0:
                    continue
                if phi not in PHI_SET:
                    continue
                if min(abs(s3 - t) for t in S3_SET) > 1.0:
                    continue
                rows.append(row)
    if not rows:
        print("NO_PHIWIN_C10_ROWS")
        return 1

    print(
        "phiBond\ts3_MPa\ts1_peak\tq_MPa\thold\trunaway\tstop\tvalid\tS_frac\tT/S/TS\ttag"
    )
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
            and s1 < S1_CAP
            and "safety_cap" not in stop
        )
        n_ok += int(ok)
        tag = "OK" if ok else "BAD"
        print(
            f"{phi:.0f}\t{s3/1e6:.0f}\t{s1/1e6:.3f}\t{q/1e6:.3f}\t{hold:.4f}\t"
            f"{runaway}\t{stop}\t{valid}\t{sfrac:.3f}\t"
            f"{int(float(row['n_T']))}/{int(float(row['n_S']))}/{int(float(row['n_TS']))}\t{tag}"
        )

    print("---")
    print(f"n_cases={len(rows)} n_ok={n_ok} (expect 6)")
    gate = n_ok == 6 and len(rows) >= 6
    print("BX_PHIWIN_C10_GATE", "PASS" if gate else "FAIL")
    return 0 if gate else 2


if __name__ == "__main__":
    sys.exit(main())
