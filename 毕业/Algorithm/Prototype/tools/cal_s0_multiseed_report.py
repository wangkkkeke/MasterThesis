#!/usr/bin/env python3
"""S0 multiseed aggregate: c=280 MPa, phi=30, sn=5/10/20."""
from __future__ import annotations

import csv
import math
import statistics
from pathlib import Path

ROOT = Path(r"d:\WK\毕业\Algorithm\Prototype")
OUT = ROOT / "Result" / "CALIB_S0_c280"
FT_PA = 2.4e7
C_PA = 2.8e8
PHI_DEG = 30.0
SEEDS = ["20260819", "20260820", "20260823"]
SN_POINTS = [5.0e6, 10.0e6, 20.0e6]


def result_dir(seed: str, sn: float) -> Path:
    return ROOT / "Result" / (
        f"BR2_BPM_CAL_shear_S0_Rbase_mc_kn4.300e+08_rk0.300"
        f"_ft{FT_PA:.3e}_c{C_PA:.3e}_phi{PHI_DEG:.1f}_sn{sn:.3e}_nservo_s{seed}u"
    )


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for seed in SEEDS:
        for sn in SN_POINTS:
            d = result_dir(seed, sn)
            summary = d / "shear_stageA_summary.csv"
            if not summary.exists():
                summary = d / "shear_S0_summary.csv"
            if not summary.exists():
                rows.append({
                    "seed": seed,
                    "sigma_n_target_MPa": sn / 1e6,
                    "status": "MISSING",
                    "path": str(d),
                })
                continue
            with summary.open(encoding="utf-8") as f:
                r = next(csv.DictReader(f))
            tau = float(r["tau_peak"])
            sn_peak = float(r["sigma_n_at_peak"])
            rows.append({
                "seed": seed,
                "sigma_n_target_MPa": sn / 1e6,
                "sigma_n_at_peak_MPa": sn_peak / 1e6,
                "tau_peak_MPa": tau / 1e6,
                "valid": int(r["valid"]),
                "stop_reason": r["stop_reason"],
                "n_broken": int(float(r.get("n_broken_final", r.get("n_broken", 0)))),
                "blk_ok": int(float(r.get("blk_ok", 1))),
                "sb_zone_ok": int(float(r.get("sb_zone_ok", 1))),
                "status": "OK",
                "path": str(d),
            })

    lines = [
        "# S0 multiseed (c=280 MPa, phi=30, ft=24 MPa)",
        "",
        f"seeds={','.join(SEEDS)}",
        f"sn_targets_MPa={[s/1e6 for s in SN_POINTS]}",
        "",
    ]

    ok_all = True
    for sn in SN_POINTS:
        pts = [
            r for r in rows
            if r.get("status") == "OK"
            and abs(r["sigma_n_target_MPa"] - sn / 1e6) < 1e-9
            and r.get("valid") == 1
        ]
        lines.append(f"## sn={sn/1e6:.0f} MPa")
        if not pts:
            lines.append("- no valid points")
            ok_all = False
            continue
        taus = [p["tau_peak_MPa"] for p in pts]
        m = statistics.mean(taus)
        sd = statistics.stdev(taus) if len(taus) > 1 else 0.0
        lines.append(f"- n_valid={len(pts)} tau_mean={m:.2f} tau_stdev={sd:.2f} CV={sd/m if m else 0:.1%}")
        for p in pts:
            lines.append(
                f"  - seed {p['seed']}: tau={p['tau_peak_MPa']:.2f} "
                f"sn_peak={p['sigma_n_at_peak_MPa']:.2f} {p['stop_reason']}"
            )
        if len(pts) < len(SEEDS):
            ok_all = False
        lines.append("")

    # per-seed monotonicity
    lines.append("## Monotonicity per seed")
    for seed in SEEDS:
        pts = sorted(
            [r for r in rows if r.get("seed") == seed and r.get("status") == "OK" and r.get("valid") == 1],
            key=lambda r: r["sigma_n_target_MPa"],
        )
        if len(pts) < 2:
            lines.append(f"- seed {seed}: incomplete")
            ok_all = False
            continue
        taus = [p["tau_peak_MPa"] for p in pts]
        mono = all(taus[i] <= taus[i + 1] for i in range(len(taus) - 1))
        lines.append(f"- seed {seed}: mono={'yes' if mono else 'NO'} tau={taus}")
        if not mono:
            ok_all = False

    lines.append("")
    lines.append(f"verdict={'S0_multiseed_ok' if ok_all else 'S0_multiseed_review'}")
    lines.append("freeze: NO")

    report = OUT / "S0_c280_multiseed_report.txt"
    report.write_text("\n".join(lines) + "\n", encoding="utf-8")
    with (OUT / "S0_c280_multiseed_summary.csv").open("w", newline="", encoding="utf-8") as f:
        fields = sorted({k for r in rows for k in r.keys()})
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print(report.read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
