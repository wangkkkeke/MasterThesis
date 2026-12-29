#!/usr/bin/env python3
"""Aggregate S0 direct shear at c=280 MPa, phi=30 (3 sn points)."""
from __future__ import annotations

import csv
import math
from pathlib import Path

ROOT = Path(r"d:\WK\毕业\Algorithm\Prototype")
OUT = ROOT / "Result" / "CALIB_S0_c280"
FT_PA = 2.4e7
C_PA = 2.8e8
PHI_DEG = 30.0
SEED = "20260819"
SN_POINTS = [5.0e6, 10.0e6, 20.0e6]
C_REF = 30e6
PHI_REF = 59.0


def result_dir(sn: float) -> Path:
    return ROOT / "Result" / (
        f"BR2_BPM_CAL_shear_S0_Rbase_mc_kn4.300e+08_rk0.300"
        f"_ft{FT_PA:.3e}_c{C_PA:.3e}_phi{PHI_DEG:.1f}_sn{sn:.3e}_nservo_s{SEED}u"
    )


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for sn in SN_POINTS:
        d = result_dir(sn)
        summary = d / "shear_stageA_summary.csv"
        if not summary.exists():
            summary = d / "shear_S0_summary.csv"
        if not summary.exists():
            rows.append({"sigma_n_target_MPa": sn / 1e6, "status": "MISSING", "path": str(d)})
            continue
        with summary.open(encoding="utf-8") as f:
            r = next(csv.DictReader(f))
        tau = float(r["tau_peak"])
        sn_peak = float(r["sigma_n_at_peak"])
        rows.append({
            "sigma_n_target_MPa": sn / 1e6,
            "sigma_n_at_peak_MPa": sn_peak / 1e6,
            "tau_peak_MPa": tau / 1e6,
            "valid": int(r["valid"]),
            "stop_reason": r["stop_reason"],
            "n_broken": int(float(r.get("n_broken_final", r.get("n_broken", 0)))),
            "status": "OK",
            "path": str(d),
        })

    ok = [r for r in rows if r.get("status") == "OK" and r.get("valid") == 1]
    monotonic = True
    if len(ok) >= 2:
        taus = [r["tau_peak_MPa"] for r in ok]
        monotonic = all(taus[i] <= taus[i + 1] for i in range(len(taus) - 1))

    lines = [
        "# S0 direct shear (c=280 MPa, phi=30, ft=24 MPa)",
        "",
        f"ft={FT_PA/1e6:.1f} MPa c={C_PA/1e6:.0f} MPa phi={PHI_DEG:.0f} deg seed={SEED}",
        f"macro_ref_only: c_ref={C_REF/1e6:.0f} MPa phi_ref={PHI_REF:.0f} deg",
        f"n_points={len(SN_POINTS)} n_ok_valid={len(ok)}",
        "",
    ]
    for r in rows:
        if r.get("status") == "MISSING":
            lines.append(f"- sn={r['sigma_n_target_MPa']:.0f} MPa: MISSING")
        else:
            ref_tau = (C_REF + r["sigma_n_at_peak_MPa"] * 1e6 * math.tan(math.radians(PHI_REF))) / 1e6
            lines.append(
                f"- sn_tgt={r['sigma_n_target_MPa']:.0f} sn_peak={r['sigma_n_at_peak_MPa']:.2f} "
                f"tau={r['tau_peak_MPa']:.2f} MPa valid={r['valid']} {r['stop_reason']} "
                f"(ref_tau~{ref_tau:.1f} MPa)"
            )

    lines.append("")
    lines.append(f"tau_monotonic_in_sn={'yes' if monotonic else 'NO'}")
    lines.append(
        f"verdict={'S0_probe_ok' if len(ok) == len(SN_POINTS) and monotonic else 'S0_probe_review'}"
    )

    report = OUT / "S0_c280_phi30_report.txt"
    report.write_text("\n".join(lines) + "\n", encoding="utf-8")
    if ok:
        with (OUT / "S0_c280_phi30_summary.csv").open("w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), extrasaction="ignore")
            w.writeheader()
            w.writerows(rows)
    print(report.read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
