#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Peer-mechanism reproduction gate v2 — frozen D3 only.

Audit note (2026-08-27):
  Strip_F / Result/BR2_Strip_F is NOT ADR-eliminated (ADR025 still lists strip
  as D3 Brazilian mask; ProgressTracker br2_strip = D3 mainline).
  BUT Calibration_Baseline_Lock_20260826 marks pre-lock Result/ as archived
  evidence (Ft=50, SPACING=0.005). Archived Strip_F MUST NOT score current D3
  or Peer overall.

This gate therefore:
  - records Strip_F only as (archived) historical note if present
  - does NOT use Strip_F for P2/P3/OVERALL
  - scores only admissible frozen-D3 evidence (none yet for P2/P3)
"""
from __future__ import annotations

import csv
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.stdout.reconfigure(encoding="utf-8")

OUT = ROOT / "Result/_peer_mech_repro"
OUT.mkdir(parents=True, exist_ok=True)

A1 = ROOT / "Result/BR2_A1"
# Explicitly non-scoring for current D3:
STRIP_F_ARCHIVED = ROOT / "Result/BR2_Strip_F"

S1_ERR_RATIO_MAX = 0.10


def audit_strip_f_status() -> list[str]:
    lines = [
        "### Audit: is Strip_F eliminated?",
        "Verdict: NOT explicitly eliminated in ADR/stage records.",
        "Evidence:",
        "  - ADR025: D3 default = far FEM + local DEM + Proxy + Mapping + IB;",
        "    Brazilian default mask = strip; target br2_strip = D3 mainline;",
        "    Result root BR2_Strip* (family includes fracture observation).",
        "  - ProgressTracker M13: br2_strip = D3 mainline; Stage5–6 strip loading.",
        "  - VERIF_S5 / ADR027 Compare: still list br2_strip_f / BR2_Strip_F",
        "    as Proxy reproducible path (product default Proxy).",
        "  - state_audit: Strip_F PF-first = observation consensus, not 'retired'.",
        "However (admissibility for CURRENT D3 / Peer scoring):",
        "  - Calibration_Baseline_Lock_20260826/08: all pre-lock Result/ = archived.",
        "  - Strip_F uses Ft=50 + SPACING=0.005 → archived diagnostic, not Ft*/0.004.",
        "  - Strip_F Stage7 = fracture observation COMPLETE, NOT center-nucleation PASS.",
        "Rule for Peer v2: Strip_F may be cited as (archived) history only;",
        "  MUST NOT evaluate current frozen D3 or Peer OVERALL.",
    ]
    return lines


def gate_p1_continuum_capability() -> dict:
    """Architecture-external continuum proof (pure FEM). Does not score D3 alone."""
    out = {"gate": "P1", "status": "NO_EVIDENCE", "notes": []}
    rep = A1 / "report/report.txt"
    if not rep.exists():
        out["notes"].append("missing BR2_A1; continuum capability unproven here")
        return out
    text = rep.read_text(encoding="utf-8", errors="replace")
    m = re.search(r"VERDICT\s*=\s*(\w+)", text)
    msxx = re.search(r"sxx_fem=([-+eE0-9.]+)", text)
    merr = re.search(r"err_ratio=([-+eE0-9.]+)", text)
    verdict = m.group(1) if m else ""
    sxx = float(msxx.group(1)) if msxx else float("nan")
    err = float(merr.group(1)) if merr else float("nan")
    ok = verdict == "PASS" and sxx == sxx and sxx > 0 and err == err and err <= S1_ERR_RATIO_MAX
    out["status"] = "PASS" if ok else "FAIL"
    out["notes"].append(
        f"pure FEM A1 VERDICT={verdict} sxx={sxx:.4e} err_ratio={err} "
        "(continuum capability only; NOT D3 symbiotic run)"
    )
    return out


def gate_p2_d3_takeover() -> dict:
    """Must be current frozen D3 admissible OUT — Strip_F archived does not count."""
    out = {"gate": "P2", "status": "NO_ADMISSIBLE_EVIDENCE", "notes": []}
    out["notes"].append(
        "Required: far FEM + local DEM strip + Proxy/Mapping/IB on Lock-admissible OUT "
        "(SPACING=0.004 baseline; Ft* not archived 50/500); "
        "continuum-phase center tension readable BEFORE DEM fracture onset; "
        "interface continuous (not PF polar cascade as success)."
    )
    if STRIP_F_ARCHIVED.exists():
        out["notes"].append(
            "(archived) BR2_Strip_F present — EXCLUDED from scoring current D3"
        )
    out["notes"].append("No Lock-era D3 symbiotic OUT registered for Peer P2.")
    return out


def gate_p3_center_break() -> dict:
    out = {"gate": "P3", "status": "NO_ADMISSIBLE_EVIDENCE", "notes": []}
    out["notes"].append(
        "Required on same admissible D3 run as P2: first break / primary crack "
        "center-near inside DEM subdomain (FF preferred)."
    )
    out["notes"].append(
        "(archived) Strip_F first break PF |y|/Rd~0.82 — EXCLUDED; must not score P3"
    )
    return out


def main():
    audit = audit_strip_f_status()
    p1 = gate_p1_continuum_capability()
    p2 = gate_p2_d3_takeover()
    p3 = gate_p3_center_break()

    # Overall: only PASS if P1+P2+P3 all PASS on admissible evidence
    if (
        p1["status"] == "PASS"
        and p2["status"] == "PASS"
        and p3["status"] == "PASS"
    ):
        overall = "PASS"
    elif p2["status"] == "NO_ADMISSIBLE_EVIDENCE" or p3["status"] == "NO_ADMISSIBLE_EVIDENCE":
        overall = "INCOMPLETE_NO_CURRENT_D3_EVIDENCE"
    else:
        overall = "FAIL"

    lines = []
    lines.append("=== Peer-mechanism reproduction v2 (frozen D3 only) ===\n\n")
    lines.append("Target signature:\n")
    lines.append("  continuum center tension -> local DEM takeover -> center-near split\n")
    lines.append("Architecture under test (ADR025 freeze):\n")
    lines.append("  far FEM + local DEM subdomain + Proxy + Mapping + InterfaceBond\n")
    lines.append("  Brazilian mask = strip instance; NOT A0; NOT G0-as-delivery\n")
    lines.append("  NOT Projection-as-product-default\n\n")
    lines.append("Evidence rules:\n")
    lines.append("  - pre-lock Result/ (incl. BR2_Strip_F) = archived; not current D3 score\n")
    lines.append("  - PureDEM L2mech = out of Peer track\n")
    lines.append("  - peer D/dcrit/0.85ft conversion = not copied\n\n")

    for a in audit:
        lines.append(a + "\n")
    lines.append("\n")

    for g in (p1, p2, p3):
        lines.append(f"## {g['gate']}: {g['status']}\n")
        for n in g["notes"]:
            lines.append(f"  - {n}\n")
        lines.append("\n")

    lines.append(f"## OVERALL: {overall}\n")
    lines.append(
        "Prior v1 claim 'S2 PASS via Strip_F' is WITHDRAWN for current D3 evaluation.\n"
    )
    lines.append(
        "Next (if authorized): produce Lock-admissible D3 symbiotic OUT and score P2/P3;\n"
        "do not revive Strip_F Ft=50 run as current proof.\n"
    )

    text = "".join(lines)
    (OUT / "peer_mech_repro_gate.txt").write_text(text, encoding="utf-8")
    (OUT / "strip_f_status_audit.txt").write_text("\n".join(audit) + "\n", encoding="utf-8")
    (OUT / "peer_repro_v2_definition.txt").write_text(
        "\n".join(
            [
                "Peer reproduction v2 — definition (frozen D3)",
                "",
                "P1 Continuum capability (optional external anchor):",
                "  Pure FEM center tension (e.g. A1). Scores continuum ability only.",
                "  Does NOT prove D3 symbiotic sequencing.",
                "",
                "P2 D3 takeover (must be Lock-admissible symbiotic OUT):",
                "  Morphology = ADR025 freeze (far FEM + DEM strip + Proxy/Mapping/IB).",
                "  Before DEM fracture onset: continuum/FEM field shows center tension",
                "  dominant vs polar (Phase1 signature on the symbiotic case itself).",
                "  Interface continuous; PF polar cascade is FAIL mode, not success.",
                "",
                "P3 Center-near DEM fracture (same OUT as P2):",
                "  First break / primary crack center-near in DEM subdomain.",
                "  If P2 passes but P3 fails → Phase2-type (tension built, wrong break locus).",
                "",
                "Admissible evidence:",
                "  New Result dir under Calibration Lock (SPACING=0.004; Ft* not 50/500 archive).",
                "  Inadmissible: (archived) BR2_Strip_F, PureDEM dig trees, peer conversion copy.",
                "",
                "Pass rule: P2 ∧ P3 on admissible OUT. P1 alone never = Peer PASS.",
                "",
            ]
        ),
        encoding="utf-8",
    )

    with open(OUT / "gates.csv", "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["gate", "status"])
        w.writerow(["P1_continuum_capability_A1", p1["status"]])
        w.writerow(["P2_D3_takeover_admissible", p2["status"]])
        w.writerow(["P3_center_near_break_admissible", p3["status"]])
        w.writerow(["Strip_F_scores_current_D3", "NO"])
        w.writerow(["OVERALL", overall])

    print(text)
    print(f"wrote: {OUT}")


if __name__ == "__main__":
    main()
