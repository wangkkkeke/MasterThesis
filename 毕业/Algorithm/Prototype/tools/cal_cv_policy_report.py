#!/usr/bin/env python3
"""CV policy report for MC calibration seed pools (probe + freeze tiers)."""
from __future__ import annotations

import math
from pathlib import Path

ROOT = Path(r"d:\WK\毕业\Algorithm\Prototype")
OUT = ROOT / "Result" / "CALIB_seed_pool"

T0C0_POOL = [20260820, 20260823, 20260829, 20260837]
S0_POOL = [20260820, 20260823, 20260829]

T0 = {20260820: 6.652, 20260823: 6.139, 20260829: 6.371, 20260837: 6.915}
C0 = {20260820: 228.4, 20260823: 231.1, 20260829: 214.6, 20260837: 217.4}
S0 = {
    5: {20260820: 68.58, 20260823: 64.30, 20260829: 57.52},
    10: {20260820: 74.04, 20260823: 67.88, 20260829: 70.03},
    20: {20260820: 82.58, 20260823: 82.89, 20260829: 80.33},
}

T0_TARGET = 6.9
C0_TARGET = 220.0

PROBE = {"T0_cv": 0.10, "T0_rel": 0.10, "C0_cv": 0.10, "C0_rel": 0.10, "S0_cv": 0.15}
FREEZE = {"T0_cv": 0.08, "T0_rel": 0.10, "C0_cv": 0.08, "C0_rel": 0.10,
          "S0_cv_5_10": 0.10, "S0_cv_20": 0.05}
OUTLIER_FRAC = 0.20


def stats(vals):
    m = sum(vals) / len(vals)
    s = math.sqrt(sum((x - m) ** 2 for x in vals) / (len(vals) - 1))
    return m, s, s / m if m else 0.0


def outliers(data, mean):
    return [(k, v, (v - mean) / mean) for k, v in data.items()
            if abs(v - mean) / mean > OUTLIER_FRAC]


def pass_row(name, val, limit, higher_is_fail=False):
    ok = val <= limit if not higher_is_fail else val <= limit
    return f"| {name} | {val:.1%} | {limit:.0%} | {'PASS' if ok else 'FAIL'} |"


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    t_vals = [T0[s] for s in T0C0_POOL]
    c_vals = [C0[s] for s in T0C0_POOL]
    tm, ts, tcv = stats(t_vals)
    cm, cs, ccv = stats(c_vals)
    t_rel = abs(tm - T0_TARGET) / T0_TARGET
    c_rel = abs(cm - C0_TARGET) / C0_TARGET
    t_out = outliers({s: T0[s] for s in T0C0_POOL}, tm)
    c_out = outliers({s: C0[s] for s in T0C0_POOL}, cm)

    s0_lines = []
    s0_probe_ok = True
    s0_freeze_ok = True
    for sn in [5, 10, 20]:
        vals = [S0[sn][s] for s in S0_POOL]
        m, s, cv = stats(vals)
        lim_p = PROBE["S0_cv"]
        lim_f = FREEZE["S0_cv_5_10"] if sn <= 10 else FREEZE["S0_cv_20"]
        s0_lines.append(f"- sn={sn} MPa: mean={m:.2f} CV={cv:.1%} (probe≤{lim_p:.0%} freeze≤{lim_f:.0%})")
        if cv > lim_p:
            s0_probe_ok = False
        if cv > lim_f:
            s0_freeze_ok = False

    probe_ok = (tcv <= PROBE["T0_cv"] and t_rel <= PROBE["T0_rel"] and
                ccv <= PROBE["C0_cv"] and c_rel <= PROBE["C0_rel"] and s0_probe_ok)
    freeze_ok = (tcv <= FREEZE["T0_cv"] and t_rel <= FREEZE["T0_rel"] and
                 ccv <= FREEZE["C0_cv"] and c_rel <= FREEZE["C0_rel"] and s0_freeze_ok)

    lines = [
        "# CV policy — MC Bond calibration (Path A expanded pool)",
        "",
        "## Definition",
        "CV = stdev / mean. Measures packing-discrete spread across seeds",
        "at fixed trial parameters (NOT parameter uncertainty).",
        "",
        "## Seed pools",
        f"- T0/C0: {', '.join(str(s) for s in T0C0_POOL)}",
        f"- S0 gate: {', '.join(str(s) for s in S0_POOL)}",
        "- REJECT: 21 (phi/Z), 22 (fabric+T0)",
        "",
        "## Per-seed hard gates (before entering CV)",
        "- pack phi>=0.785, Z>=3.85 (37 SOFT for T0/C0 only)",
        "- valid=1, end_effect=0",
        "- S0: hold_ok=1, tau monotonic in sn",
        "",
        "## Tier A — Probe (exploratory; current stage)",
        pass_row("T0 CV", tcv, PROBE["T0_cv"]),
        pass_row("T0 rel_err", t_rel, PROBE["T0_rel"]),
        pass_row("C0 CV", ccv, PROBE["C0_cv"]),
        pass_row("C0 rel_err", c_rel, PROBE["C0_rel"]),
        "- S0 per-sn CV <= 15%",
        f"- verdict: {'probe_cv_ok' if probe_ok else 'probe_cv_review'}",
        "",
        "## Tier B — Freeze (LOCK table gate)",
        pass_row("T0 CV", tcv, FREEZE["T0_cv"]),
        pass_row("C0 CV", ccv, FREEZE["C0_cv"]),
        "- S0 CV: sn5/10 <= 10%, sn20 <= 5%",
        f"- verdict: {'freeze_cv_ok' if freeze_ok else 'freeze_cv_review'}",
        "",
        "## Current measurements",
        f"- T0: n={len(t_vals)} mean={tm:.3f} MPa stdev={ts:.3f} CV={tcv:.1%} rel_err={t_rel:.2%}",
        f"- C0: n={len(c_vals)} mean={cm:.1f} MPa stdev={cs:.1f} CV={ccv:.1%} rel_err={c_rel:.2%}",
        "## S0 gate pool",
    ]
    lines.extend(s0_lines)
    lines += [
        "",
        "## Outlier rule (|x-mean|/mean > 20%)",
    ]
    if t_out:
        for s, v, d in t_out:
            lines.append(f"- T0 seed {s}: {v:.3f} MPa ({d:+.1%})")
    else:
        lines.append("- T0: none")
    if c_out:
        for s, v, d in c_out:
            lines.append(f"- C0 seed {s}: {v:.1f} MPa ({d:+.1%})")
    else:
        lines.append("- C0: none")
    lines += [
        "",
        "## Decision chain",
        "1. Per-seed hard gates -> enter pool",
        "2. Tier A (probe) PASS -> continue parameter probe",
        "3. Tier B (freeze) PASS -> allow LOCK table write",
        "4. M2 geometry gate PASS -> allow Brazilian",
        "",
        "## Status (this run)",
        f"- Tier A: {'PASS' if probe_ok else 'REVIEW'}",
        f"- Tier B: {'PASS' if freeze_ok else 'REVIEW'}",
        "- M2 geometry: PARTIAL (seed23->24 for elastic; post_ovclean applied)",
        "- BLOCKER for LOCK: M2 formal path + protocol sign-off, NOT CV",
        "",
        f"verdict: {'cv_ready_for_lock_pending_m2' if freeze_ok else 'cv_not_ready'}",
        "freeze: NO",
    ]
    report = OUT / "CV_POLICY.txt"
    report.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(report.read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
