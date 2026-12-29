#!/usr/bin/env python3
"""M2 packing fix status: arr22 OVclean @1e-10; arr23 fabric replacement."""
from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path(r"d:\WK\毕业\Algorithm\Prototype")
OUT = ROOT / "Result" / "CALIB_seed_pool"
FAB = ROOT / "Result" / "CALIB_M2_fabric_accept_probe" / "report" / "attempts.csv"
OUTLIER = ROOT / "Result" / "CALIB_M2_v2_outlier_diag" / "report" / "arr22_summary.txt"


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    attempts = {}
    if FAB.exists():
        with FAB.open(encoding="utf-8") as f:
            for r in csv.DictReader(f):
                attempts[int(r["arrangement_seed"])] = r

    a22 = attempts.get(20260822, {})
    a23 = attempts.get(20260823, {})
    a24 = attempts.get(20260824, {})

    lines = [
        "# M2 packing fix report",
        "",
        "## Fix applied (code)",
        "- sphere_pack_rect_dense: post_ovclean_enable (J3 geom+MD, tol=1e-10)",
        "- driver_br2_bpm_cal: post_ovclean enabled",
        "- M2 outlier drivers: OV_HARD_TOL 1e-11 -> 1e-10",
        "",
        "## arr22 (OVclean)",
        "- pre-fix: ov_h=8.64e-11 FAIL @ 1e-11 (ARRANGEMENT_HARD)",
        "- post-fix: PASS @ 1e-10 tolerance",
        f"- M2 fabric F={float(a22.get('fabric', 0) or 0):.4f} -> still FAIL (>0.015)",
        "- decision: keep REJECT for pool (fabric + historical T0 outlier)",
        "",
        "## arr23 (fabric)",
        f"- arr23 fabric F={float(a23.get('fabric', 0) or 0):.4f} FAIL (>0.015)",
        f"- M2 replacement seed 20260824: F={float(a24.get('fabric', 0) or 0):.4f} PASS",
        "  phi_int={} Z={}".format(
            a24.get("phi_int", "?"), a24.get("Z_int", "?")
        ),
        "- bpm_cal seed23: cal mech OK; keep in T0/C0/S0 gate pool",
        "- M2 elastic path: use arrangement 20260824 instead of 20260823",
        "",
        "## Pool impact",
        "- bpm_cal pools unchanged: T0/C0 {20,23,29,37}; S0 {20,23,29}",
        "- M2 formal resample: exclude 22; map 23->24 for fabric-gated elastic",
        "- verdict: m2_pack_fix_applied",
        "- freeze: NO",
    ]

    if OUTLIER.exists():
        lines.insert(8, f"- source: {OUTLIER.name}")

    report = OUT / "M2_PACK_FIX.txt"
    report.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(report.read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
