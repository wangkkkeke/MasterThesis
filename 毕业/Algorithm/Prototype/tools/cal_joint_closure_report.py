#!/usr/bin/env python3
"""Joint T0/C0/S0 closure table (strength locked; Brazilian M2-gated)."""
from __future__ import annotations

import math
from pathlib import Path

ROOT = Path(r"d:\WK\毕业\Algorithm\Prototype")
OUT = ROOT / "Result" / "CALIB_T0_C0_S0_closure"
OUT.mkdir(parents=True, exist_ok=True)

# Probe working point — now STRENGTH LOCKED (see CALIB_LOCK/STRENGTH_LOCK.txt)
FT = 24.0  # MPa
C = 280.0  # MPa
PHI = 30.0  # deg
KN = 4.3e8
KS = 1.29e8
RK = 0.30

T0_ALL = {
    20260819: 6.446,
    20260820: 6.652,
    20260821: 6.382,
    20260822: 8.495,
    20260823: 6.139,
    20260829: 6.371,
    20260837: 6.915,
}
C0_ALL = {
    20260819: 257.8,
    20260820: 228.4,
    20260821: 173.3,
    20260822: 259.6,
    20260823: 231.1,
    20260829: 214.6,
    20260837: 217.4,
}

# Path A expanded reporting pool (drop 21/22; add 29/37)
T0C0_POOL = [20260820, 20260823, 20260829, 20260837]
S0_POOL = [20260820, 20260823, 20260829]

# S0 expanded pool: tau_peak MPa per seed per sn (None = invalid run)
S0_EXPANDED = {
    20260820: {5: 68.58, 10: 74.04, 20: 82.58},
    20260823: {5: 64.30, 10: 67.88, 20: 82.89},
    20260829: {5: 57.52, 10: 70.03, 20: 80.33},
    20260837: {5: 45.55, 10: 57.51, 20: None},
}


def mean_stdev(vals):
    m = sum(vals) / len(vals)
    v = sum((x - m) ** 2 for x in vals) / (len(vals) - 1)
    return m, math.sqrt(v)


def pool_stats(data, seeds):
    vals = [data[s] for s in seeds]
    m, s = mean_stdev(vals)
    return vals, m, s


def main():
    LEGACY = [20260819, 20260820, 20260821, 20260822, 20260823]
    # legacy 5-seed baseline
    t5, tm5, ts5 = pool_stats(T0_ALL, LEGACY)
    c5, cm5, cs5 = pool_stats(C0_ALL, LEGACY)
    t0_wo22 = [T0_ALL[s] for s in T0_ALL if s != 20260822 and s <= 20260823]
    tm22, ts22 = mean_stdev(t0_wo22)
    c0_wo21 = [C0_ALL[s] for s in C0_ALL if s != 20260821 and s <= 20260823]
    cm21, cs21 = mean_stdev(c0_wo21)

    # expanded pool
    _, tm, ts = pool_stats(T0_ALL, T0C0_POOL)
    _, cm, cs = pool_stats(C0_ALL, T0C0_POOL)
    t0_wo37 = [T0_ALL[s] for s in T0C0_POOL if s != 20260837]
    tm37, ts37 = mean_stdev(t0_wo37)
    c0_wo37 = [C0_ALL[s] for s in T0C0_POOL if s != 20260837]
    cm37, cs37 = mean_stdev(c0_wo37)

    # S0 gate pool stats (excludes seed37)
    s0_sn = [5, 10, 20]
    s0_lines = []
    s0_valid_total = 0
    s0_valid_expected = len(S0_POOL) * len(s0_sn)
    for sn in s0_sn:
        vals = [S0_EXPANDED[s][sn] for s in S0_POOL if S0_EXPANDED[s][sn] is not None]
        s0_valid_total += len(vals)
        m, s = mean_stdev(vals)
        cv = s / m if m else 0.0
        s0_lines.append(f"- sn={sn} MPa (gate pool): n={len(vals)} tau_mean={m:.2f} stdev={s:.2f} CV={cv:.1%}")
        for seed in S0_POOL:
            s0_lines.append(f"  - seed {seed}: tau={S0_EXPANDED[seed][sn]:.2f}")

    mono_lines = []
    for seed in S0_POOL:
        pts = [S0_EXPANDED[seed][sn] for sn in s0_sn]
        mono = all(pts[i] <= pts[i + 1] for i in range(len(pts) - 1))
        mono_lines.append(f"- seed {seed}: mono={'yes' if mono else 'no'} {pts}")

    xs, ys = [], []
    for sn in s0_sn:
        vals = [S0_EXPANDED[s][sn] for s in S0_POOL]
        xs.append(float(sn))
        ys.append(sum(vals) / len(vals))
    mx = sum(xs) / len(xs)
    my = sum(ys) / len(ys)
    b = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
    a = my - b * mx
    phi_macro = math.degrees(math.atan(b))

    t0_pass = abs(tm - 6.9) / 6.9 <= 0.10
    c0_pass = abs(cm - 220) / 220 <= 0.10
    s0_pass = s0_valid_total == s0_valid_expected

    lines = [
        "# T0 / C0 / S0 joint closure (STRENGTH+M2 LOCKED — Brazilian GATE_OPEN)",
        "",
        "Identity: MC-Bond strength LOCK after Path A expanded pool;",
        "ft*/c*/phi* locked (CALIB_LOCK/STRENGTH_LOCK.txt); Brazilian GATE_OPEN.",
        "",
        "## Working point (LOCKED)",
        f"- kn*={KN:.3e}  ks*={KS:.3e}  rk={RK}",
        f"- ft*={FT:.1f} MPa",
        f"- c*={C:.0f} MPa",
        f"- phi*={PHI:.0f} deg",
        "",
        f"## T0/C0 pool: {', '.join(str(s) for s in T0C0_POOL)}",
        f"## S0 gate pool: {', '.join(str(s) for s in S0_POOL)} (seed37 excluded)",
        "- dropped: seed21 (low phi/Z), seed22 (T0 outlier + M2 OVclean)",
        "- seed37: T0/C0 only (Z=3.778; S0 sn20 hold_err FAIL)",
        "",
        "## T0 Direct Tension (target sigma_t=6.9 MPa)",
        f"- pool n={len(T0C0_POOL)}: mean={tm:.3f} MPa; stdev={ts:.3f} MPa; CV={ts/tm:.1%}",
        f"- rel_err_mean={abs(tm-6.9)/6.9:.2%}",
    ]
    for seed in T0C0_POOL:
        lines.append(f"  - seed {seed}: {T0_ALL[seed]:.3f} MPa")
    lines += [
        f"- without seed37: mean={tm37:.3f} stdev={ts37:.3f} CV={ts37/tm37:.1%}",
        f"- legacy n=5: mean={tm5:.3f} CV={ts5/tm5:.1%} (includes outliers 21/22)",
        f"- legacy without seed22: mean={tm22:.3f} CV={ts22/tm22:.1%}",
        f"- verdict: {'T0_probe_ok' if t0_pass else 'T0_probe_review'} "
        f"(expanded pool mean within 10%)",
        "",
        "## C0 UCS Breaking (target UCS=220 MPa)",
        f"- pool n={len(T0C0_POOL)}: mean={cm:.2f} MPa; stdev={cs:.2f} MPa; CV={cs/cm:.1%}",
        f"- rel_err_mean={abs(cm-220)/220:.2%}",
    ]
    for seed in T0C0_POOL:
        lines.append(f"  - seed {seed}: {C0_ALL[seed]:.1f} MPa")
    lines += [
        f"- without seed37: mean={cm37:.2f} stdev={cs37:.2f} CV={cs37/cm37:.1%}",
        f"- legacy n=5: mean={cm5:.2f} CV={cs5/cm5:.1%}",
        f"- legacy without seed21: mean={cm21:.2f} CV={cs21/cm21:.1%}",
        "- verdict: C0_ok on locked pool (CV~3.6%)",
        "",
        "## S0 Controlled Shear (gate pool {20,23,29})",
    ]
    lines.extend(s0_lines)
    lines += [
        f"- fit (gate pool mean) tau≈{a:.1f}+{b:.2f}*sn → phi_macro≈{phi_macro:.1f} deg "
        f"(c_macro≈{a:.1f} MPa)",
        "- monotonicity:",
    ]
    lines.extend(mono_lines)
    lines += [
        f"- valid runs: {s0_valid_total}/{s0_valid_expected}",
        "- seed37 excluded: sn20 hold_err_max=0.139 (vs ~0.02 peers); see EXPANDED_POOL_REPORT",
        "- macro_ref LDB: c_ref=30 MPa, phi_ref=59 deg (NOT Bond targets)",
        f"- verdict: {'S0_gate_pool_ok' if s0_pass else 'S0_gate_pool_review'}",
        "",
        "## Joint status",
        "| Gate | Status | Blocker |",
        "|------|--------|---------|",
        f"| T0 mean vs 6.9 | {'PASS' if t0_pass else 'REVIEW'} (±10%) | — |",
        f"| C0 mean vs 220 | {'PASS' if c0_pass else 'REVIEW'} (±10%) | — |",
        f"| S0 pathway (gate pool) | {'PASS' if s0_pass else 'REVIEW'} | seed37 out of S0 |",
        f"| Formal ft*/c*/phi* freeze | LOCKED | Result/CALIB_LOCK/STRENGTH_LOCK.txt |",
        "| M2 geometry formal path | LOCKED | Result/CALIB_LOCK/M2_GEOMETRY_LOCK.txt |",
        "| MC Brazilian gate | OPEN | Result/CALIB_LOCK/BRAZILIAN_GATE.txt |",
        "",
        "verdict: strength_locked_brazilian_gate_open",
        "freeze: YES_STRENGTH + YES_M2_GEOMETRY",
        "brazilian: GATE_OPEN",
        "",
        "## Next (ordered)",
        "1. Material-calibration track CLOSED — see CALIB_LOCK/CALIB_TRACK_CLOSEOUT.txt",
        "2. Brazilian disk-center physics: other conversation",
        "3. Do NOT retune ft*/c*/phi* from BTS",
        "",
        "Sources:",
        "- Result/CALIB_LOCK/STRENGTH_LOCK.txt",
        "- Result/CALIB_LOCK/M2_GEOMETRY_LOCK.txt",
        "- Result/CALIB_LOCK/BRAZILIAN_GATE.txt",
        "- Result/CALIB_seed_pool/CV_POLICY.txt",
        "- Result/CALIB_seed_pool/EXPANDED_POOL_REPORT.txt",
        "- Result/CALIB_S0_c280/S0_c280_expanded_pool_report.txt",
    ]

    report = OUT / "JOINT_CLOSURE.txt"
    report.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(report.read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
