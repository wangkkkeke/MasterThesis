#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Phase N2 — write selection matrix CSVs (no physics / no re-run)."""
from __future__ import print_function
import os
import csv

ROOT = os.path.join(os.path.dirname(__file__), "..")
OUT = os.path.join(ROOT, "Result", "BR2_Projection_PhaseN2", "report")


def main():
    os.makedirs(OUT, exist_ok=True)
    matrix = [
        {
            "id": "C1",
            "name": "widen_attach_corona",
            "hits_ATTACH_to_hop1": "WEAK",
            "DEM_independent": "CONDITIONAL",
            "Proxy_risk": "HIGH",
            "conservation_bar": "LOW",
            "min_change": "MEDIUM",
            "decision": "DIAGNOSTIC_PROBE_ONLY",
            "phase_O": "NO_PRIMARY",
        },
        {
            "id": "C2",
            "name": "interface_force_momentum_channel",
            "hits_ATTACH_to_hop1": "STRONG",
            "DEM_independent": "YES",
            "Proxy_risk": "MEDIUM_CONTROLLABLE",
            "conservation_bar": "MEDIUM",
            "min_change": "BEST_ALIGNED",
            "decision": "SELECT_FOR_PHASE_O",
            "phase_O": "PRIMARY",
        },
        {
            "id": "C3",
            "name": "continuum_strain_body_force",
            "hits_ATTACH_to_hop1": "INDIRECT",
            "DEM_independent": "CONDITIONAL_STRICT",
            "Proxy_risk": "HIGH",
            "conservation_bar": "HIGH",
            "min_change": "MEDIUM",
            "decision": "DEFER",
            "phase_O": "NO",
        },
        {
            "id": "C4",
            "name": "two_way_FEM_DEM_strip_path",
            "hits_ATTACH_to_hop1": "ULTIMATE",
            "DEM_independent": "YES_TARGET",
            "Proxy_risk": "LOW_IF_CORRECT",
            "conservation_bar": "HIGH",
            "min_change": "LARGE",
            "decision": "LONG_TERM_FRAME",
            "phase_O": "CONSTRAINT_ONLY",
        },
        {
            "id": "X",
            "name": "all_sphere_FEM_displacement_map",
            "hits_ATTACH_to_hop1": "N_A",
            "DEM_independent": "NO",
            "Proxy_risk": "CERTAIN",
            "conservation_bar": "N_A",
            "min_change": "N_A",
            "decision": "PERMANENT_REJECT",
            "phase_O": "FORBIDDEN",
        },
    ]
    fields = list(matrix[0].keys())
    with open(os.path.join(OUT, "c1_c4_matrix.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for r in matrix:
            w.writerow(r)

    proxy = [
        ("rule", "value"),
        ("deep_FREE_FEM_u_or_v_constraint", "PROXY_REJECT"),
        ("deep_FREE_stiff_Dirichlet_penalty", "PROXY_REJECT"),
        ("deep_lose_Newton_integration", "PROXY_REJECT"),
        ("force_only_on_attach_plus_FREE_integrate", "ALLOWED_DEM_INDEPENDENT"),
        ("Mapping_updates_face_material_point_B_only", "ALLOWED"),
        ("selected_primary", "C2"),
        ("long_term_frame", "C4"),
        ("C1_role", "optional_diagnostic_probe_另令"),
        ("C3_role", "defer"),
        ("implementation_this_phase", "NONE"),
    ]
    with open(os.path.join(OUT, "proxy_redline.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        for a, b in proxy:
            w.writerow([a, b])

    with open(os.path.join(OUT, "verdict.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["factor", "value"])
        for a, b in [
            ("phase", "N2"),
            ("verdict", "SELECT_C2_FOR_O"),
            ("primary", "C2_interface_force_momentum_channel"),
            ("frame", "C4_two_way_strip"),
            ("reject", "X_Proxy_map; C1_as_product; C3_now"),
            ("accept_no_center_tension", "NO"),
            ("next", "Phase_O_C2_minimal_prototype_另令"),
            ("meaning", "Design complete: transmit force/momentum at interface without deep u/v map; C2 under C4 frame."),
        ]:
            w.writerow([a, b])

    print("[PhaseN2] SELECT C2 for Phase O; C4 frame; C1 probe; C3 defer; X reject")
    print("[PhaseN2] OUT", OUT)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
