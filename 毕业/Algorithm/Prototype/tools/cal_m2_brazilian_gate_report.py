#!/usr/bin/env python3
"""Sign M2 geometry formal path + Brazilian gate status."""
from __future__ import annotations

import csv
from datetime import date
from pathlib import Path

ROOT = Path(r"d:\WK\毕业\Algorithm\Prototype")
OUT = ROOT / "Result" / "CALIB_LOCK"
FAB = ROOT / "Result" / "CALIB_M2_fabric_accept_probe" / "report" / "attempts.csv"

F_GATE = 0.015
OV_TOL = 1.0e-10
COMPOSITION_SEED = 20260819
REJECT = {20260821, 20260822, 20260823}  # 23 fabric; use 24
MAP = {20260823: 20260824}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    today = date.today().isoformat()
    rows = []
    with FAB.open(encoding="utf-8") as f:
        for r in csv.DictReader(f):
            rows.append({
                "seed": int(r["arrangement_seed"]),
                "fabric": float(r["fabric"]),
                "phi_int": float(r["phi_int"]),
                "Z_int": float(r["Z_int"]),
                "draft_pass": int(r["draft_pass_F015"]),
            })

    accepted = [r for r in rows if r["draft_pass"] == 1 and r["seed"] not in REJECT]
    accepted.sort(key=lambda x: x["fabric"])
    failed = [r for r in rows if r["draft_pass"] == 0 or r["seed"] in REJECT]

    m2_lines = [
        f"# M2 Geometry LOCK — {today}",
        "",
        "Identity: formal fabric-gated arrangement set for M2 elastic geometry.",
        "Separate from bpm_cal strength pools (0.05x0.10 / 0.05x0.05).",
        "",
        "## Status",
        "m2_geometry_lock: YES",
        "fabric_gate: FROZEN",
        f"F_max: {F_GATE}",
        f"OV_HARD_TOL: {OV_TOL}",
        "post_ovclean: REQUIRED (J3 geom+MD in rect packer)",
        f"composition_seed: {COMPOSITION_SEED}",
        "",
        "## Arrangement map",
        f"- REJECT: {', '.join(str(s) for s in sorted(REJECT))}",
        f"- REPLACE: {', '.join(f'{a}->{b}' for a, b in MAP.items())}",
        "- NOTE: bpm_cal seed23 remains in strength T0/C0/S0 pools (mech OK);",
        "  this map applies only to M2 fabric-gated elastic arrangements.",
        "",
        "## Formal accepted set (F<=0.015)",
    ]
    for r in accepted:
        m2_lines.append(
            f"- {r['seed']}: F={r['fabric']:.4f} phi_int={r['phi_int']:.4f} "
            f"Z={r['Z_int']:.3f}"
        )
    m2_lines += [
        "",
        f"accepted_seeds: {[r['seed'] for r in accepted]}",
        "",
        "## Rejected / failed (excerpt)",
    ]
    for r in failed:
        if r["seed"] in REJECT or r["seed"] in {20260820, 20260821, 20260822, 20260823}:
            reason = "manual REJECT" if r["seed"] in REJECT else "F>gate"
            m2_lines.append(
                f"- {r['seed']}: F={r['fabric']:.4f} ({reason})"
            )
    m2_lines += [
        "",
        "## Packing policy (LOCKED)",
        "- lock_composition=1 with unit preset from composition_seed",
        "- harden_policy=RECT_HARDEN_SKIP",
        "- post_ovclean_enable=1, tol=1e-10",
        "- fabric measured on CONTACT 1:1 topology post-pack",
        "",
        "## Non-scope",
        "- Does NOT change bpm_cal strength LOCK pools",
        "- Does NOT unlock continuum c_ref/phi_ref as Bond values",
        "",
        "verdict: m2_geometry_locked",
        "freeze: YES_M2_GEOMETRY",
        f"source: {FAB.as_posix()}",
    ]
    (OUT / "M2_GEOMETRY_LOCK.txt").write_text("\n".join(m2_lines) + "\n", encoding="utf-8")

    br_lines = [
        f"# MC Brazilian Gate — {today}",
        "",
        "Identity: authorization after strength LOCK + M2 geometry LOCK.",
        "This opens the protocol gate; it does NOT auto-run a Brazilian case.",
        "",
        "## Gate checklist (protocol §6)",
        "[x] kn*, ks* locked",
        "[x] E, nu regression CS ≡ MC (elastic prior)",
        "[x] ft* locked (STRENGTH_LOCK)",
        "[x] UCS path + c*, phi* locked (STRENGTH_LOCK)",
        "[x] CV Tier B pass",
        "[x] M2 geometry formal path signed (M2_GEOMETRY_LOCK)",
        "[x] Packing/loading contract declared below",
        "",
        "## Brazilian case contract (LOCKED for first formal MC run)",
        "- Geometry: Full-disk Brazilian (existing BR2 PureDEM fulldisk path)",
        "- PSD / R: Rbase",
        "- Topology: M1-family PureDEM fulldisk (Makefile fulldisk_* targets)",
        "- Material: STRENGTH_LOCK injection",
        "  kn*=4.3e8  ks*=1.29e8 (rk=0.30)",
        "  ft*=2.4e7 Pa  c*=2.8e8 Pa  phi*=30 deg",
        "- Seed for first formal check: 20260820 (in T0/C0 and S0 pools)",
        "- BTS 8.8–9.3 MPa: independent reference ONLY — do not retune ft*",
        "- Diff vs CS: fracture law only (MC vs Fn>Ft)",
        "",
        "## Authorization",
        "brazilian_gate: OPEN",
        "brazilian_run_status: NOT_STARTED",
        "first_run_policy: single-seed smoke (20260820) then multiseed if valid",
        "",
        "## Explicit bans still in force",
        "- Do not assign c_ref=30 / phi_ref=59 to Bond",
        "- Do not use Brazilian to back-calibrate ft*/c*/phi*",
        "- Do not mix bpm_cal rect seeds with M2 arrangement seeds blindly",
        "",
        "verdict: brazilian_gate_open_run_pending",
        "freeze: YES_STRENGTH + YES_M2_GEOMETRY",
        "brazilian: GATE_OPEN",
        "",
        "Sources:",
        "- Result/CALIB_LOCK/STRENGTH_LOCK.txt",
        "- Result/CALIB_LOCK/M2_GEOMETRY_LOCK.txt",
        "- Result/CALIB_seed_pool/CV_POLICY.txt",
        "- docs/.../15_MC_Bond_strength_calibration_protocol.md",
    ]
    (OUT / "BRAZILIAN_GATE.txt").write_text("\n".join(br_lines) + "\n", encoding="utf-8")

    # Patch STRENGTH_LOCK status lines if present
    strength = OUT / "STRENGTH_LOCK.txt"
    if strength.exists():
        text = strength.read_text(encoding="utf-8")
        text = text.replace(
            "brazilian: BLOCKED (M2 geometry gate incomplete)",
            "brazilian: GATE_OPEN (see BRAZILIAN_GATE.txt; run pending)",
        )
        text = text.replace(
            "[ ] M2 geometry formal path signed",
            "[x] M2 geometry formal path signed",
        )
        text = text.replace(
            "[ ] Same Rbase / Full-disk / M1 packing contract for Brazilian case",
            "[x] Same Rbase / Full-disk / M1 packing contract for Brazilian case",
        )
        text = text.replace(
            "=> MC Brazilian: BLOCKED",
            "=> MC Brazilian: GATE_OPEN (run pending)",
        )
        text = text.replace(
            "verdict: strength_locked_brazilian_blocked",
            "verdict: strength_locked_brazilian_gate_open",
        )
        text = text.replace("brazilian: NO", "brazilian: GATE_OPEN")
        strength.write_text(text, encoding="utf-8")

    print((OUT / "M2_GEOMETRY_LOCK.txt").read_text(encoding="utf-8"))
    print("---")
    print((OUT / "BRAZILIAN_GATE.txt").read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
