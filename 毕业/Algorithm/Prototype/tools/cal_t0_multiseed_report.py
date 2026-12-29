#!/usr/bin/env python3
"""Aggregate MC T0 direct-tension multiseed runs (ft candidate freeze probe)."""
from __future__ import annotations

import csv
import statistics
from pathlib import Path

ROOT = Path(r"d:\WK\毕业\Algorithm\Prototype")
OUT = ROOT / "Result" / "CALIB_T0_multiseed"
SEEDS = ["20260819", "20260820", "20260821", "20260822", "20260823"]
FT_MICRO_PA = 2.4e7
SIGMA_T_TARGET = 6.9e6


def result_dir(seed: str) -> Path:
    return ROOT / "Result" / (
        f"BR2_BPM_CAL_tension_Rbase_mc_kn4.300e+08_rk0.300"
        f"_ft{FT_MICRO_PA:.3e}_s{seed}u"
    )


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for seed in SEEDS:
        d = result_dir(seed)
        summary = d / "tension_summary.csv"
        if not summary.exists():
            rows.append({"seed": seed, "status": "MISSING", "path": str(d)})
            continue
        with summary.open(encoding="utf-8") as f:
            r = next(csv.DictReader(f))
        st = float(r["sigma_t_macro"])
        rows.append({
            "seed": seed,
            "status": "OK",
            "Ft_micro_Pa": float(r["Ft_micro"]),
            "sigma_t_macro_Pa": st,
            "sigma_t_MPa": st / 1e6,
            "Ppeak_N": float(r["Ppeak"]),
            "valid": int(r["valid"]),
            "stop_reason": r["stop_reason"],
            "n_broken": int(float(r["n_broken_final"])),
            "path": str(d),
        })

    ok = [r for r in rows if r.get("status") == "OK" and r.get("valid") == 1]
    lines = [
        "# T0 MC direct tension multiseed (ft=24 MPa candidate)",
        "",
        f"SIGMA_T_TARGET={SIGMA_T_TARGET/1e6:.1f} MPa",
        f"Ft_micro={FT_MICRO_PA:.3e} Pa ({FT_MICRO_PA/1e6:.1f} MPa)",
        f"n_seeds={len(SEEDS)} n_ok_valid={len(ok)}",
        "",
    ]
    if ok:
        vals = [r["sigma_t_MPa"] for r in ok]
        mean = statistics.mean(vals)
        stdev = statistics.stdev(vals) if len(vals) > 1 else 0.0
        rel = abs(mean - SIGMA_T_TARGET / 1e6) / (SIGMA_T_TARGET / 1e6)
        lines.append(f"sigma_t_mean_MPa={mean:.4f}")
        lines.append(f"sigma_t_stdev_MPa={stdev:.4f}")
        lines.append(f"rel_err_vs_target={rel:.3%}")
        lines.append(f"verdict={'T0_probe_ok' if rel <= 0.10 and len(ok) >= 3 else 'T0_probe_review'}")
    else:
        lines.append("verdict=T0_probe_incomplete")

    lines.append("")
    for r in rows:
        if r.get("status") == "MISSING":
            lines.append(f"- seed {r['seed']}: MISSING")
        else:
            lines.append(
                f"- seed {r['seed']}: sigma_t={r['sigma_t_MPa']:.3f} MPa valid={r['valid']} {r['stop_reason']}"
            )

    report = OUT / "T0_multiseed_report.txt"
    report.write_text("\n".join(lines) + "\n", encoding="utf-8")

    csv_out = OUT / "T0_multiseed_summary.csv"
    if rows and rows[0].get("status") != "MISSING":
        fields = list(rows[0].keys())
        with csv_out.open("w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
            w.writeheader()
            w.writerows(rows)

    print(report.read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
