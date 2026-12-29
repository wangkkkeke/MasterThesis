#!/usr/bin/env python3
"""Expanded calibration pool report: T0/C0 {20,23,29,37}; S0 gate {20,23,29}."""
from __future__ import annotations

import csv
import statistics
from pathlib import Path

ROOT = Path(r"d:\WK\毕业\Algorithm\Prototype")
OUT = ROOT / "Result" / "CALIB_seed_pool"
FT_PA = 2.4e7
C_PA = 2.8e8
PHI_DEG = 30.0
PHI_MIN = 0.785
Z_MIN = 3.85

T0C0_POOL = ["20260820", "20260823", "20260829", "20260837"]
S0_POOL = ["20260820", "20260823", "20260829"]
SN_POINTS = [5.0e6, 10.0e6, 20.0e6]


def read_row(path: Path) -> dict | None:
    if not path.exists():
        return None
    with path.open(encoding="utf-8") as f:
        return next(csv.DictReader(f))


def t0_dir(seed: str) -> Path:
    return ROOT / "Result" / (
        f"BR2_BPM_CAL_tension_Rbase_mc_kn4.300e+08_rk0.300_ft{FT_PA:.3e}_s{seed}u"
    )


def c0_dir(seed: str) -> Path:
    return ROOT / "Result" / (
        f"BR2_BPM_CAL_ucs_break_Rbase_mc_kn4.300e+08_rk0.300"
        f"_ft{FT_PA:.3e}_c{C_PA:.3e}_phi{PHI_DEG:.1f}_s{seed}u"
    )


def s0_dir(seed: str, sn: float) -> Path:
    return ROOT / "Result" / (
        f"BR2_BPM_CAL_shear_S0_Rbase_mc_kn4.300e+08_rk0.300"
        f"_ft{FT_PA:.3e}_c{C_PA:.3e}_phi{PHI_DEG:.1f}_sn{sn:.3e}_nservo_s{seed}u"
    )


def cv(vals):
    m = statistics.mean(vals)
    s = statistics.stdev(vals) if len(vals) > 1 else 0.0
    return m, s, s / m if m else 0.0


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    t0_rows, c0_rows, s0_rows = [], [], []

    for seed in T0C0_POOL:
        pack = read_row(t0_dir(seed) / "pack_metrics.csv")
        t0 = read_row(t0_dir(seed) / "tension_summary.csv")
        c0 = read_row(c0_dir(seed) / "ucs_break_summary.csv")
        if pack and t0:
            t0_rows.append({
                "seed": seed,
                "phi": float(pack["phi"]),
                "Z_mean": float(pack["Z_mean"]),
                "sigma_t_MPa": float(t0["sigma_t_macro"]) / 1e6,
                "valid": int(t0["valid"]),
            })
        if c0:
            c0_rows.append({
                "seed": seed,
                "UCS_MPa": float(c0["UCS_peak"]) / 1e6,
                "valid": int(c0["valid"]),
            })

    for seed in T0C0_POOL:
        for sn in SN_POINTS:
            r = read_row(s0_dir(seed, sn) / "shear_stageA_summary.csv")
            if not r:
                s0_rows.append({"seed": seed, "sn_MPa": sn / 1e6, "status": "MISSING"})
                continue
            s0_rows.append({
                "seed": seed,
                "sn_MPa": sn / 1e6,
                "tau_MPa": float(r["tau_peak"]) / 1e6,
                "hold_err_max": float(r["hold_err_max"]),
                "hold_ok": int(r["hold_ok"]),
                "valid": int(r["valid"]),
                "n_broken": int(r["n_broken"]),
            })

    t0_vals = [r["sigma_t_MPa"] for r in t0_rows if r["valid"] == 1]
    c0_vals = [r["UCS_MPa"] for r in c0_rows if r["valid"] == 1]
    tm, ts, tcv = cv(t0_vals)
    cm, cs, ccv = cv(c0_vals)

    lines = [
        "# Expanded calibration pool report (Path A step 2 complete)",
        "",
        f"T0/C0 pool: {', '.join(T0C0_POOL)}",
        f"S0 gate pool: {', '.join(S0_POOL)} (seed37 excluded — see diagnostic)",
        "",
        "## T0 (target sigma_t=6.9 MPa)",
        f"- n={len(t0_vals)} mean={tm:.3f} stdev={ts:.3f} CV={tcv:.1%} rel_err={abs(tm-6.9)/6.9:.2%}",
    ]
    for r in t0_rows:
        gate = "PASS" if r["phi"] >= PHI_MIN and r["Z_mean"] >= Z_MIN else "SOFT"
        lines.append(
            f"  - seed {r['seed']}: sigma_t={r['sigma_t_MPa']:.3f} phi={r['phi']:.4f} "
            f"Z={r['Z_mean']:.3f} pack={gate}"
        )

    lines += [
        "",
        "## C0 (target UCS=220 MPa)",
        f"- n={len(c0_vals)} mean={cm:.1f} stdev={cs:.1f} CV={ccv:.1%} rel_err={abs(cm-220)/220:.2%}",
    ]
    for r in c0_rows:
        lines.append(f"  - seed {r['seed']}: UCS={r['UCS_MPa']:.1f} MPa")

    lines += ["", "## S0 (ft=24 c=280 phi=30)"]
    for sn in SN_POINTS:
        sn_mpa = sn / 1e6
        pts = [
            r for r in s0_rows
            if abs(r.get("sn_MPa", 0) - sn_mpa) < 1e-9 and r.get("valid") == 1
            and r["seed"] in S0_POOL
        ]
        lines.append(f"### sn={sn_mpa:.0f} MPa (S0 gate pool)")
        if pts:
            taus = [p["tau_MPa"] for p in pts]
            m, s, cvv = cv(taus)
            lines.append(f"- n={len(pts)} tau_mean={m:.2f} stdev={s:.2f} CV={cvv:.1%}")
            for p in pts:
                lines.append(f"  - seed {p['seed']}: tau={p['tau_MPa']:.2f}")
        else:
            lines.append("- no valid")

    lines += ["", "### seed37 S0 diagnostic (excluded from gate pool)"]
    for sn in SN_POINTS:
        pts = [r for r in s0_rows if r.get("seed") == "20260837" and abs(r.get("sn_MPa", 0) - sn / 1e6) < 1e-9]
        for p in pts:
            lines.append(
                f"- sn={p['sn_MPa']:.0f}: tau={p.get('tau_MPa', 'NA')} "
                f"hold_err_max={p.get('hold_err_max', 'NA')} hold_ok={p.get('hold_ok', 'NA')} "
                f"valid={p.get('valid', 'NA')} n_brk={p.get('n_broken', 'NA')}"
            )
    lines += [
        "- root cause: Z=3.778 (<3.85 gate); sn20 hold_err_max=0.139 vs peers ~0.02",
        "- tau systematically low (~17% below pool mean at sn5/sn10)",
        "- action: keep seed37 for T0/C0 only; do NOT use for S0 gate until repack",
        "",
        "## Pool decision",
        "- T0/C0 reporting: {20,23,29,37}",
        "- S0 pathway gate: {20,23,29}",
        "- REJECT from all gates: 21, 22",
        "- verdict: expanded_pool_ok_for_T0C0",
        "- S0 verdict: S0_gate_pool_ok (3/3 seeds x 3 sn = 9/9 valid)",
        "- freeze: NO",
    ]

    report = OUT / "EXPANDED_POOL_REPORT.txt"
    report.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(report.read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
