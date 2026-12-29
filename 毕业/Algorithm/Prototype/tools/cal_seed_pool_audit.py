#!/usr/bin/env python3
"""Seed acceptance audit: pack_metrics + T0/C0 mechanical gates."""
from __future__ import annotations

import csv
import math
import statistics
from pathlib import Path

ROOT = Path(r"d:\WK\毕业\Algorithm\Prototype")
OUT = ROOT / "Result" / "CALIB_seed_pool"
SEEDS = ["20260819", "20260820", "20260821", "20260822", "20260823"]
FT_PA = 2.4e7
C_PA = 2.8e8
PHI_DEG = 30.0

# Hard gates (probe; tune only via explicit protocol revision)
PHI_MIN = 0.785
Z_MIN = 3.85
Y_BREAK_ABS_MAX = 0.025  # m; end-effect suspicion if |y| large vs gauge
SIGMA_T_TARGET = 6.9e6
UCS_TARGET = 220e6

INTERIM_POOL = {"20260819", "20260820", "20260823"}
M2_NOTES = {
    "20260819": "M2: PASS composition/OVclean/fabric",
    "20260820": "M2: PASS composition/OVclean/fabric",
    "20260821": "M2: PASS; cal packing phi/Z low vs peers",
    "20260822": "M2: OVclean PASS@1e-10; fabric FAIL; T0 outlier — REJECT",
    "20260823": "M2: fabric FAIL (0.045); M2 elastic use seed24; cal mech OK",
}


def read_csv_row(path: Path) -> dict | None:
    if not path.exists():
        return None
    with path.open(encoding="utf-8") as f:
        return next(csv.DictReader(f))


def pack_dir(mode: str, seed: str) -> Path:
    if mode == "T0":
        return ROOT / "Result" / (
            f"BR2_BPM_CAL_tension_Rbase_mc_kn4.300e+08_rk0.300"
            f"_ft{FT_PA:.3e}_s{seed}u"
        )
    return ROOT / "Result" / (
        f"BR2_BPM_CAL_ucs_break_Rbase_mc_kn4.300e+08_rk0.300"
        f"_ft{FT_PA:.3e}_c{C_PA:.3e}_phi{PHI_DEG:.1f}_s{seed}u"
    )


def gate_pack(p: dict) -> tuple[bool, list[str]]:
    reasons = []
    phi = float(p["phi"])
    z = float(p["Z_mean"])
    if phi < PHI_MIN:
        reasons.append(f"phi={phi:.4f}<{PHI_MIN}")
    if z < Z_MIN:
        reasons.append(f"Z_mean={z:.3f}<{Z_MIN}")
    if int(p.get("converged", 1)) != 1:
        reasons.append("pack_not_converged")
    return len(reasons) == 0, reasons


def gate_t0(r: dict) -> tuple[bool, list[str]]:
    reasons = []
    if int(r["valid"]) != 1:
        reasons.append(f"valid=0 stop={r['stop_reason']}")
    if int(float(r.get("end_effect", 0))) != 0:
        reasons.append("end_effect=1")
    return len(reasons) == 0, reasons


def gate_c0(r: dict) -> tuple[bool, list[str]]:
    reasons = []
    if int(r["valid"]) != 1:
        reasons.append(f"valid=0 stop={r['stop_reason']}")
    if int(float(r.get("end_effect", 0))) != 0:
        reasons.append("end_effect=1")
    return len(reasons) == 0, reasons


def cv_stats(vals: list[float]) -> tuple[float, float, float]:
    m = statistics.mean(vals)
    s = statistics.stdev(vals) if len(vals) > 1 else 0.0
    return m, s, s / m if m else 0.0


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for seed in SEEDS:
        pack = read_csv_row(pack_dir("T0", seed) / "pack_metrics.csv")
        t0 = read_csv_row(pack_dir("T0", seed) / "tension_summary.csv")
        c0 = read_csv_row(pack_dir("C0", seed) / "ucs_break_summary.csv")

        row = {"seed": seed, "in_interim_pool": seed in INTERIM_POOL}
        if pack:
            row.update({
                "N": int(float(pack["N"])),
                "phi": float(pack["phi"]),
                "phi_interior": float(pack["phi_interior"]),
                "Z_mean": float(pack["Z_mean"]),
                "bonds": int(float(pack["bonds"])),
            })
            pack_ok, pack_fail = gate_pack(pack)
            row["pack_gate"] = "PASS" if pack_ok else "FAIL"
            row["pack_fail"] = ";".join(pack_fail)
        else:
            row["pack_gate"] = "MISSING"
            pack_ok = False

        if t0:
            row["sigma_t_MPa"] = float(t0["sigma_t_macro"]) / 1e6
            row["t0_valid"] = int(t0["valid"])
            row["t0_y_break"] = float(t0["y_break"])
            t0_ok, t0_fail = gate_t0(t0)
            row["t0_gate"] = "PASS" if t0_ok else "FAIL"
            row["t0_fail"] = ";".join(t0_fail)
        else:
            t0_ok = False
            row["t0_gate"] = "MISSING"

        if c0:
            row["UCS_MPa"] = float(c0["UCS_peak"]) / 1e6
            row["c0_valid"] = int(c0["valid"])
            row["c0_y_break"] = float(c0["y_break"])
            row["c0_n_T"] = int(float(c0.get("n_T", 0)))
            row["c0_n_S"] = int(float(c0.get("n_S", 0)))
            c0_ok, c0_fail = gate_c0(c0)
            row["c0_gate"] = "PASS" if c0_ok else "FAIL"
            row["c0_fail"] = ";".join(c0_fail)
        else:
            c0_ok = False
            row["c0_gate"] = "MISSING"

        cal_ok = pack_ok and t0_ok and c0_ok and seed not in {"20260821", "20260822"}
        row["manual_exclude"] = seed in {"20260821", "20260822"}
        row["cal_pool_gate"] = "ACCEPT" if cal_ok else "REJECT"
        row["m2_note"] = M2_NOTES.get(seed, "")
        rows.append(row)

    accepted = [r for r in rows if r["cal_pool_gate"] == "ACCEPT"]
    interim = [r for r in rows if r["seed"] in INTERIM_POOL]

    def block(name, subset, key, target, unit="MPa"):
        vals = [r[key] for r in subset if key in r]
        if not vals:
            return [f"## {name}", "- no data", ""]
        m, s, cv = cv_stats(vals)
        rel = abs(m - target) / target if target else 0
        return [
            f"## {name} (n={len(vals)})",
            f"- mean={m:.3f} {unit}; stdev={s:.3f}; CV={cv:.1%}; rel_err={rel:.2%}",
            *[f"  - seed {r['seed']}: {r[key]:.3f}" for r in subset if key in r],
            "",
        ]

    lines = [
        "# Calibration seed pool audit (Path A step 1)",
        "",
        f"Hard gates: phi>={PHI_MIN}, Z_mean>={Z_MIN}, valid=1, end_effect=0",
        f"Interim pool (manual): {sorted(INTERIM_POOL)}",
        f"Targets: sigma_t={SIGMA_T_TARGET/1e6:.1f} MPa, UCS={UCS_TARGET/1e6:.0f} MPa",
        "",
        "## Per-seed",
    ]
    for r in rows:
        lines.append(
            f"- seed {r['seed']}: pack={r.get('pack_gate','?')} "
            f"T0={r.get('t0_gate','?')} C0={r.get('c0_gate','?')} "
            f"=> {r['cal_pool_gate']}"
        )
        if r.get("pack_fail"):
            lines.append(f"    pack: {r['pack_fail']}")
        if r.get("t0_fail"):
            lines.append(f"    T0: {r['t0_fail']}")
        if r.get("c0_fail"):
            lines.append(f"    C0: {r['c0_fail']}")
        if r.get("sigma_t_MPa") is not None:
            lines.append(
                f"    mech: sigma_t={r['sigma_t_MPa']:.3f} UCS={r.get('UCS_MPa', float('nan')):.1f} "
                f"phi={r.get('phi', float('nan')):.4f} Z={r.get('Z_mean', float('nan')):.3f}"
            )
        lines.append(f"    M2: {r['m2_note']}")

    lines.append("")
    lines += block("T0 all valid seeds", [r for r in rows if r.get("t0_gate") == "PASS"], "sigma_t_MPa", SIGMA_T_TARGET / 1e6)
    lines += block("T0 interim pool", interim, "sigma_t_MPa", SIGMA_T_TARGET / 1e6)
    lines += block("C0 all valid seeds", [r for r in rows if r.get("c0_gate") == "PASS"], "UCS_MPa", UCS_TARGET / 1e6)
    lines += block("C0 interim pool", interim, "UCS_MPa", UCS_TARGET / 1e6)
    lines += block("T0 accepted (auto gate)", accepted, "sigma_t_MPa", SIGMA_T_TARGET / 1e6)
    lines += block("C0 accepted (auto gate)", accepted, "UCS_MPa", UCS_TARGET / 1e6)

    lines += [
        "## Decision",
        f"- auto ACCEPT seeds: {[r['seed'] for r in accepted] or 'none'}",
        f"- REJECT: {[r['seed'] for r in rows if r['cal_pool_gate']=='REJECT']}",
        "- interim pool {19,20,23}: use for reporting until packing fix",
        "- seed21: REJECT (low phi/Z); seed22: REJECT (T0 outlier + M2 OVclean)",
        "- verdict: seed_pool_interim_ok_for_reporting",
        "- freeze: NO",
        "",
        "## Next (Path A step 2)",
        "1. M2 packing fix applied: post_ovclean + OV_HARD_TOL=1e-10",
        "2. M2 elastic: arr23 -> use arrangement 20260824",
        "3. Re-run T0+C0 multiseed on expanded clean pool",
    ]

    report = OUT / "SEED_POOL_AUDIT.txt"
    report.write_text("\n".join(lines) + "\n", encoding="utf-8")

    csv_path = OUT / "seed_pool_table.csv"
    if rows:
        fields = sorted({k for r in rows for k in r.keys()})
        with csv_path.open("w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
            w.writeheader()
            w.writerows(rows)

    print(report.read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
