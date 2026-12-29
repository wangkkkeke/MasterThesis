#!/usr/bin/env python3
"""Aggregate MC C0 UCS-breaking multiseed (ft=24 MPa, c=240 MPa, phi=30)."""
from __future__ import annotations

import csv
import os
import statistics
from pathlib import Path

ROOT = Path(r"d:\WK\毕业\Algorithm\Prototype")
OUT = ROOT / "Result" / "CALIB_C0_multiseed"
SEEDS = ["20260819", "20260820", "20260821", "20260822", "20260823"]
FT_PA = 2.4e7
C_PA = float(os.environ.get("CAL_C0_C_PA", "2.4e8"))
PHI_DEG = 30.0
UCS_TARGET = 220e6


def result_dir(seed: str) -> Path:
    return ROOT / "Result" / (
        f"BR2_BPM_CAL_ucs_break_Rbase_mc_kn4.300e+08_rk0.300"
        f"_ft{FT_PA:.3e}_c{C_PA:.3e}_phi{PHI_DEG:.1f}_s{seed}u"
    )


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for seed in SEEDS:
        d = result_dir(seed)
        summary = d / "ucs_break_summary.csv"
        if not summary.exists():
            rows.append({"seed": seed, "status": "MISSING", "path": str(d)})
            continue
        with summary.open(encoding="utf-8") as f:
            r = next(csv.DictReader(f))
        ucs = float(r["UCS_peak"])
        rows.append({
            "seed": seed,
            "status": "OK",
            "UCS_peak_Pa": ucs,
            "UCS_peak_MPa": ucs / 1e6,
            "valid": int(r["valid"]),
            "stop_reason": r["stop_reason"],
            "n_broken": int(float(r["n_broken_final"])),
            "end_effect": int(r["end_effect"]),
            "path": str(d),
        })

    ok = [r for r in rows if r.get("status") == "OK" and r.get("valid") == 1]
    lines = [
        "# C0 MC UCS breaking multiseed (ft=24 MPa, c=240 MPa, phi=30)",
        "",
        f"UCS_TARGET={UCS_TARGET/1e6:.0f} MPa",
        f"ft={FT_PA/1e6:.1f} MPa c={C_PA/1e6:.0f} MPa phi={PHI_DEG:.0f} deg",
        f"n_seeds={len(SEEDS)} n_ok_valid={len(ok)}",
        "",
    ]
    if ok:
        vals = [r["UCS_peak_MPa"] for r in ok]
        mean = statistics.mean(vals)
        stdev = statistics.stdev(vals) if len(vals) > 1 else 0.0
        rel = abs(mean - UCS_TARGET / 1e6) / (UCS_TARGET / 1e6)
        lines.append(f"UCS_mean_MPa={mean:.2f}")
        lines.append(f"UCS_stdev_MPa={stdev:.2f}")
        lines.append(f"rel_err_vs_target={rel:.3%}")
        lines.append(
            f"verdict={'C0_probe_ok' if rel <= 0.10 and len(ok) >= 3 else 'C0_probe_review'}"
        )
    else:
        lines.append("verdict=C0_probe_incomplete")

    lines.append("")
    for r in rows:
        if r.get("status") == "MISSING":
            lines.append(f"- seed {r['seed']}: MISSING")
        else:
            lines.append(
                f"- seed {r['seed']}: UCS={r['UCS_peak_MPa']:.1f} MPa valid={r['valid']} {r['stop_reason']}"
            )

    report = OUT / f"C0_multiseed_c{int(C_PA/1e6)}_report.txt"
    report.write_text("\n".join(lines) + "\n", encoding="utf-8")
    if ok:
        with (OUT / "C0_multiseed_summary.csv").open("w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), extrasaction="ignore")
            w.writeheader()
            w.writerows(rows)
    print(report.read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
