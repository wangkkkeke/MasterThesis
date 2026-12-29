#!/usr/bin/env python3
"""Compare Rbase vs Rfine jam_stage_audit.csv — find first scale-drift stage."""
from __future__ import annotations

import csv
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PATHS = {
    "Rbase": os.path.join(
        ROOT, "Result", "BR2_BPM_L3XBC_PUREDEM_Rbase_jamaudit_s20260819u",
        "report", "jam_stage_audit.csv",
    ),
    "Rfine": os.path.join(
        ROOT, "Result", "BR2_BPM_L3XBC_PUREDEM_Rfine_jamaudit_s20260819u",
        "report", "jam_stage_audit.csv",
    ),
}
KEYS = ["CM_Ncore", "MP_Nmid", "d3_cm_rate", "d3_mp_rate", "Z_cm", "phi_cm"]


def load(path: str):
    rows = []
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            rows.append(r)
    return rows


def key_of(r):
    return (r["tag"], int(r["stage"]))


def main():
    missing = [k for k, p in PATHS.items() if not os.path.isfile(p)]
    if missing:
        print("MISSING:", ", ".join(missing), file=sys.stderr)
        for k in missing:
            print(" ", PATHS[k], file=sys.stderr)
        return 1

    A = {key_of(r): r for r in load(PATHS["Rbase"])}
    B = {key_of(r): r for r in load(PATHS["Rfine"])}
    keys = sorted(set(A) & set(B), key=lambda t: (t[0], t[1]))

    print("tag,stage,CM_Nb,CM_Nf,dCM,MP_Nb,MP_Nf,dMP,d3CMb,d3CMf,d3MPb,d3MPf")
    first = {k: None for k in ("CM_Ncore", "MP_Nmid", "d3_cm_rate", "d3_mp_rate")}
    for k in keys:
        a, b = A[k], B[k]
        cmb, cmf = float(a["CM_Ncore"]), float(b["CM_Ncore"])
        mpb, mpf = float(a["MP_Nmid"]), float(b["MP_Nmid"])
        d3cb, d3cf = float(a["d3_cm_rate"]), float(b["d3_cm_rate"])
        d3mb, d3mf = float(a["d3_mp_rate"]), float(b["d3_mp_rate"])
        print(
            f"{k[0]},{k[1]},{cmb:.4f},{cmf:.4f},{cmf-cmb:+.4f},"
            f"{mpb:.4f},{mpf:.4f},{mpf-mpb:+.4f},"
            f"{d3cb:.3f},{d3cf:.3f},{d3mb:.3f},{d3mf:.3f}"
        )
        # first time Rfine is lower by meaningful margin on density metrics
        if first["CM_Ncore"] is None and cmf < cmb - 0.02:
            first["CM_Ncore"] = k
        if first["MP_Nmid"] is None and mpf < mpb - 0.02:
            first["MP_Nmid"] = k
        if first["d3_cm_rate"] is None and d3cf < d3cb - 0.05:
            first["d3_cm_rate"] = k
        if first["d3_mp_rate"] is None and d3mf < d3mb - 0.05:
            first["d3_mp_rate"] = k

    print("\n=== first Rfine lag (thresholds: CM/MP dens -0.02, D3 rate -0.05) ===")
    for name, k in first.items():
        print(f"  {name}: {k if k else 'none / never'}")

    # milestone snapshot
    print("\n=== milestones ===")
    for tag in (
        "initial_placed",
        "initial_relax",
        "start_heal",
        "jam_stage",
        "pre_harden",
        "post_harden",
        "exit_void_measure",
    ):
        for stage in ([0] if tag != "jam_stage" else [1, 5, 10, 20, 40, 60, 80]):
            k = (tag, stage)
            if k not in A or k not in B:
                continue
            a, b = A[k], B[k]
            print(
                f"{tag:18s} s={stage:3d}  "
                f"CM/Nc {float(a['CM_Ncore']):.3f}->{float(b['CM_Ncore']):.3f}  "
                f"MP/Nm {float(a['MP_Nmid']):.3f}->{float(b['MP_Nmid']):.3f}  "
                f"d3CM {float(a['d3_cm_rate']):.3f}->{float(b['d3_cm_rate']):.3f}  "
                f"d3MP {float(a['d3_mp_rate']):.3f}->{float(b['d3_mp_rate']):.3f}"
            )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
