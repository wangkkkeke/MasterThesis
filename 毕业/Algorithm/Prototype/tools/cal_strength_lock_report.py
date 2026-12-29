#!/usr/bin/env python3
"""Write MC Bond strength LOCK table (ft*/c*/phi*); Brazilian remains M2-gated."""
from __future__ import annotations

from pathlib import Path
from datetime import date

ROOT = Path(r"d:\WK\毕业\Algorithm\Prototype")
OUT = ROOT / "Result" / "CALIB_LOCK"


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    today = date.today().isoformat()

    lines = [
        f"# MC Bond Strength LOCK — {today}",
        "",
        "Identity: Path A expanded-pool strength lock after T0/C0/S0 + CV Tier B.",
        "NOT a continuum-envelope lock. NOT Brazilian authorization.",
        "",
        "## Status",
        "strength_lock: YES",
        "elastic_lock: YES (kn*, ks* prior)",
        "brazilian: BLOCKED (M2 geometry gate incomplete)",
        "freeze_note: ft*/c*/phi* locked for subsequent MC runs; unlock requires",
        "  explicit re-open + new T0/C0/S0 evidence",
        "",
        "## Locked material parameters",
        "| Symbol | Value | Unit | Source |",
        "|--------|-------|------|--------|",
        "| kn* | 4.3e8 | N/m | elastic lock |",
        "| ks* | 1.29e8 | N/m | elastic lock (rk=0.30) |",
        "| rk | 0.30 | - | ks*/kn* |",
        "| ft* | 2.4e7 | Pa (24 MPa) | T0 → σt≈6.9 MPa |",
        "| c* | 2.8e8 | Pa (280 MPa) | C0 → UCS≈220 MPa |",
        "| phi* | 30 | deg | C0+S0 probe (Bond, NOT c_ref/phi_ref) |",
        "",
        "## Macro targets (acceptance)",
        "| Qty | Target | Locked-pool mean | rel_err | CV |",
        "|-----|--------|------------------|---------|-----|",
        "| σt (T0) | 6.9 MPa | 6.519 MPa | 5.52% | 5.2% |",
        "| UCS (C0) | 220 MPa | 222.9 MPa | 1.31% | 3.6% |",
        "| S0 pathway | monotonic τ(sn) | 9/9 valid | — | ≤8.8% |",
        "",
        "## Seed pools (LOCKED reporting sets)",
        "- T0/C0 pool: 20260820, 20260823, 20260829, 20260837",
        "- S0 gate pool: 20260820, 20260823, 20260829",
        "- REJECT: 20260821 (phi/Z), 20260822 (fabric + T0 outlier)",
        "- seed37: T0/C0 only (Z soft; S0 sn20 hold FAIL) — do not use for S0 gate",
        "",
        "## CV policy (LOCKED thresholds)",
        "- Tier A probe: T0/C0 CV≤10%, S0 CV≤15% — PASS",
        "- Tier B freeze: T0/C0 CV≤8%, S0 sn5/10≤10%, sn20≤5% — PASS",
        "- Outlier flag: |x-mean|/mean > 20%",
        "- See: Result/CALIB_seed_pool/CV_POLICY.txt",
        "",
        "## Explicit non-locks",
        "- c_ref=30 MPa, phi_ref=59 deg: continuum REFERENCE only — NOT Bond values",
        "- Brazilian BTS 8.8–9.3 MPa: independent check only — do not retune ft*",
        "- M2 elastic arrangements: formal set incomplete (arr23→24 map only)",
        "- Formal B6 / Formal Brazilian: still BLOCKED",
        "",
        "## Brazilian gate checklist",
        "[x] kn*, ks* locked",
        "[x] ft* locked (this table)",
        "[x] c*, phi* locked (this table)",
        "[x] CV Tier B pass",
        "[ ] M2 geometry formal path signed",
        "[ ] Same Rbase / Full-disk / M1 packing contract for Brazilian case",
        "=> MC Brazilian: BLOCKED",
        "",
        "## Driver injection (compile flags)",
        "-DCAL_KN=4.3e8",
        "-DCAL_KS_OVER_KN=0.30",
        "-DFT_BREAK=2.40e7",
        "-DCAL_MC_C=2.8e8",
        "-DCAL_MC_PHI_DEG=30",
        "-DCAL_USE_MC_BOND",
        "",
        "## Sources",
        "- Result/CALIB_T0_C0_S0_closure/JOINT_CLOSURE.txt",
        "- Result/CALIB_seed_pool/CV_POLICY.txt",
        "- Result/CALIB_seed_pool/EXPANDED_POOL_REPORT.txt",
        "- Result/CALIB_seed_pool/M2_PACK_FIX.txt",
        "- docs/Calibration_Baseline_Lock_20260826/15_MC_Bond_strength_calibration_protocol.md",
        "",
        "verdict: strength_locked_brazilian_blocked",
        "freeze: YES_STRENGTH",
        "brazilian: NO",
    ]

    report = OUT / "STRENGTH_LOCK.txt"
    report.write_text("\n".join(lines) + "\n", encoding="utf-8")

    # Machine-readable companion
    csv_lines = [
        "symbol,value,unit,role",
        "kn_star,4.3e8,N/m,elastic",
        "ks_star,1.29e8,N/m,elastic",
        "rk,0.30,-,elastic",
        "ft_star,2.4e7,Pa,strength",
        "c_star,2.8e8,Pa,strength",
        "phi_star,30,deg,strength",
        "sigma_t_target,6.9e6,Pa,target",
        "ucs_target,2.2e8,Pa,target",
        "strength_lock,1,-,flag",
        "brazilian_allowed,0,-,flag",
    ]
    (OUT / "STRENGTH_LOCK.csv").write_text("\n".join(csv_lines) + "\n", encoding="utf-8")

    print(report.read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
