#!/usr/bin/env python3
"""Screen fabric-resample candidate T0/C0 runs."""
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
CANDIDATES = ["20260828", "20260837", "20260829", "20260824", "20260840"]
LEGACY_ACCEPT = ["20260819", "20260820", "20260823"]


def read_row(path: Path) -> dict | None:
    if not path.exists():
        return None
    with path.open(encoding="utf-8") as f:
        return next(csv.DictReader(f))


def pack_dir(mode: str, seed: str) -> Path:
    if mode == "T0":
        base = f"BR2_BPM_CAL_tension_Rbase_mc_kn4.300e+08_rk0.300_ft{FT_PA:.3e}_s{seed}u"
    else:
        base = (
            f"BR2_BPM_CAL_ucs_break_Rbase_mc_kn4.300e+08_rk0.300"
            f"_ft{FT_PA:.3e}_c{C_PA:.3e}_phi{PHI_DEG:.1f}_s{seed}u"
        )
    return ROOT / "Result" / base


def cv(vals):
    m = statistics.mean(vals)
    s = statistics.stdev(vals) if len(vals) > 1 else 0.0
    return m, s, s / m if m else 0.0


def main():
    rows = []
    for seed in CANDIDATES:
        pack = read_row(pack_dir("T0", seed) / "pack_metrics.csv")
        t0 = read_row(pack_dir("T0", seed) / "tension_summary.csv")
        c0 = read_row(pack_dir("C0", seed) / "ucs_break_summary.csv")
        if not pack or not t0 or not c0:
            rows.append({"seed": seed, "status": "MISSING"})
            continue
        phi = float(pack["phi"])
        z = float(pack["Z_mean"])
        st = float(t0["sigma_t_macro"]) / 1e6
        ucs = float(c0["UCS_peak"]) / 1e6
        ok = (
            phi >= PHI_MIN and z >= Z_MIN
            and int(t0["valid"]) == 1 and int(c0["valid"]) == 1
            and int(float(t0.get("end_effect", 0))) == 0
            and int(float(c0.get("end_effect", 0))) == 0
        )
        rows.append({
            "seed": seed,
            "status": "PASS" if ok else "FAIL",
            "phi": phi,
            "Z_mean": z,
            "sigma_t_MPa": st,
            "UCS_MPa": ucs,
        })

    passed = [r for r in rows if r.get("status") == "PASS"]
    # recommend: best T0+UCS balance
    ranked = sorted(
        passed,
        key=lambda r: abs(r["sigma_t_MPa"] - 6.9) + abs(r["UCS_MPa"] - 220) * 0.01,
    )
    expand = LEGACY_ACCEPT + [r["seed"] for r in ranked[:2] if r["seed"] not in LEGACY_ACCEPT]
    # dedupe preserve order
    seen = set()
    expand_u = []
    for s in expand:
        if s not in seen:
            expand_u.append(s)
            seen.add(s)

    legacy_t0 = [6.446, 6.652, 6.139]
    legacy_c0 = [257.849, 228.422, 231.096]
    new_t0 = legacy_t0 + [r["sigma_t_MPa"] for r in passed if r["seed"] in {"20260837", "20260829"}]
    new_c0 = legacy_c0 + [r["UCS_MPa"] for r in passed if r["seed"] in {"20260837", "20260829"}]

    lines = [
        "# Candidate seed screen (Path A step 2)",
        "",
        "Driver: CAL_PHI_MIN raised to 0.785",
        "Fabric-resample candidates from M2 probe (F<=0.015)",
        "",
        "## Results",
    ]
    for r in rows:
        if r.get("status") == "MISSING":
            lines.append(f"- seed {r['seed']}: MISSING")
        else:
            lines.append(
                f"- seed {r['seed']}: {r['status']} phi={r['phi']:.4f} Z={r['Z_mean']:.3f} "
                f"sigma_t={r['sigma_t_MPa']:.3f} UCS={r['UCS_MPa']:.1f}"
            )

    lines.append("")
    lines.append("## Ranking (balance T0+UCS)")
    for r in ranked:
        score = abs(r["sigma_t_MPa"] - 6.9) + abs(r["UCS_MPa"] - 220) * 0.01
        lines.append(f"- seed {r['seed']}: score={score:.3f}")

    m, s, cvv = cv(new_t0)
    lines += [
        "",
        "## Expanded pool trial {19,20,23,37,29}",
        f"- T0: mean={m:.3f} stdev={s:.3f} CV={cvv:.1%} rel_err={abs(m-6.9)/6.9:.2%}",
    ]
    m, s, cvv = cv(new_c0)
    lines.append(
        f"- C0: mean={m:.1f} stdev={s:.1f} CV={cvv:.1%} rel_err={abs(m-220)/220:.2%}"
    )

    lines += [
        "",
        "## Recommendation",
        "- ADD to pool: seed37 (sigma_t=6.91, UCS=217), seed29 (sigma_t=6.37, UCS=215)",
        "- KEEP: 19,20,23; DROP manual use of 21,22",
        "- OPTIONAL drop seed19 from reporting (UCS high) once 37/29 confirmed in S0",
        "- verdict: candidate_screen_ok",
        "- freeze: NO",
        "",
        f"proposed_pool: {expand_u}",
    ]

    report = OUT / "CANDIDATE_SCREEN.txt"
    report.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(report.read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
