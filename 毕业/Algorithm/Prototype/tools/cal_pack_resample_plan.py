#!/usr/bin/env python3
"""Screen fabric-probe PASS seeds for bpm_cal T0/C0 candidacy."""
from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path(r"d:\WK\毕业\Algorithm\Prototype")
FAB = ROOT / "Result" / "CALIB_M2_fabric_accept_probe" / "report" / "attempts.csv"
OUT = ROOT / "Result" / "CALIB_seed_pool" / "PACK_RESAMPLE_PLAN.txt"
EXISTING = {"20260819", "20260820", "20260823"}
REJECT = {"20260821", "20260822"}
CANDIDATES = []


def main():
    rows = []
    with FAB.open(encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if int(r["draft_pass_F015"]) != 1:
                continue
            s = r["arrangement_seed"]
            if s in EXISTING or s in REJECT:
                continue
            rows.append({
                "seed": s,
                "fabric": float(r["fabric"]),
                "phi_int": float(r["phi_int"]),
                "Z_int": float(r["Z_int"]),
            })
    rows.sort(key=lambda x: x["fabric"])
    pick = [r["seed"] for r in rows[:5]]

    lines = [
        "# Pack resample plan (Path A step 2)",
        "",
        "Source: CALIB_M2 fabric_accept_probe (F<=0.015, M2 elastic geometry)",
        "Action: trial T0/C0 on bpm_cal geometry (0.05x0.10) with BPM_PACK_SEED=candidate",
        "",
        "Driver change: CAL_PHI_MIN 0.775 -> 0.785 (reject seed21-like packs)",
        "",
        "Existing accept pool: 19, 20, 23",
        "Manual reject: 21 (low phi/Z), 22 (OVclean/T0 outlier)",
        "",
        "Fabric PASS replacements (sorted by F):",
    ]
    for r in rows:
        lines.append(
            f"  - seed {r['seed']}: F={r['fabric']:.4f} phi_int={r['phi_int']:.4f} Z={r['Z_int']:.3f}"
        )
    lines += [
        "",
        f"T0 trial batch (this run): {pick}",
        "Gate after T0: pack phi>=0.785, Z>=3.85, valid, end_effect=0",
        "Then C0 c280 for T0-pass seeds.",
        "",
    ]
    OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    print("PICK", " ".join(pick))


if __name__ == "__main__":
    main()
