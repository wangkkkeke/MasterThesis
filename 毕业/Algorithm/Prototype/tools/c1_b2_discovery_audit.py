#!/usr/bin/env python3
"""
C1 Step 3 — B2 Discovery Completeness Audit (static).

Question:
  Given B1 geometry reachability, does current Candidate-A Contact Discovery
  expose the nearest geometric providers?

Audits Global Sphere -> Candidate A builder + rep-path x-band only.
Does NOT run BR2, Contact Law, or Rep/FEM-node path.

Output: Result/C1_B2_Discovery_Audit/
"""
from __future__ import annotations

import csv
import sys
from collections import Counter
from pathlib import Path

import numpy as np

TOOLS = Path(__file__).resolve().parent
ROOT = TOOLS.parent
sys.path.insert(0, str(TOOLS))

import br_capability_diagnosis as br  # noqa: E402

B1_DIR = ROOT / "Result" / "C1_B1_Geometry_Reachability"
OUT = ROOT / "Result" / "C1_B2_Discovery_Audit"

RD = br.RD
R = br.R
GEO_ETA_MAX = 2.0  # match B1 R_geo(eta<2)=100% on loading corridor

# BR2 Target Candidate A builder + plate bands (driver_br2_target_elastic.c)
PLATE_X_LO = -RD
PLATE_X_HI = RD


def write_csv(path: Path, rows: list[dict]):
    if not rows:
        path.write_text("")
        return
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def build_candidate_a_rep_indices(centers: np.ndarray, modes: np.ndarray) -> set[int]:
    """Mirror boundary_builder_add_candidate_a_free_spheres predicates."""
    rep = set()
    for i, c in enumerate(centers):
        if modes[i] != "Free":
            continue
        x = float(c[0])
        if x < PLATE_X_LO or x > PLATE_X_HI:
            continue
        rep.add(i)
    return rep


def discovery_rep_xband_pass(cx: float) -> bool:
    """Mirror contact_discover_plane_rep x-band filter."""
    return PLATE_X_LO <= cx <= PLATE_X_HI


def main():
    if not (B1_DIR / "loading_face_reachability.csv").is_file():
        raise SystemExit("Run c1_b1_geometry_reachability.py first.")

    OUT.mkdir(parents=True, exist_ok=True)
    print("[C1-B2] load B1 + sphere state")

    b1_rows = list(csv.DictReader((B1_DIR / "loading_face_reachability.csv").open()))
    loading = [r for r in b1_rows if r["corridor"] in ("top_corridor", "bot_corridor")]

    coords, tets = br.parse_msh22(br.MSH, br.FEM_PHYS)
    centers = br.gen_global_spheres()
    _, modes = br.classify_spheres(centers, coords, tets)
    rep_ids = build_candidate_a_rep_indices(centers, modes)

    audit_rows = []
    for r in loading:
        eta = float(r["eta_g_unsigned"])
        sid = int(r["nearest_sphere_id"])
        cx = float(centers[sid][0])
        mode = modes[sid]
        geo_yes = int(eta < GEO_ETA_MAX)

        if not geo_yes:
            found = 0
            reason = "geometry_unavailable"
        elif mode != "Free":
            found = 0
            reason = "motion_mode_excluded"
        elif sid not in rep_ids:
            found = 0
            reason = "builder_x_band_excluded"
        elif not discovery_rep_xband_pass(cx):
            found = 0
            reason = "discover_x_band_excluded"
        else:
            found = 1
            reason = "discovered"

        audit_rows.append({
            "face_id": r["face_id"],
            "corridor": r["corridor"],
            "cx": r["cx"], "cy": r["cy"], "cz": r["cz"],
            "eta_g": eta,
            "b1_geometry_reachable": geo_yes,
            "nearest_sphere_id": sid,
            "sphere_mode": mode,
            "sphere_cx": cx,
            "discovery_found": found,
            "exclusion_reason": reason,
        })

    write_csv(OUT / "reachability_vs_discovery.csv", audit_rows)

    geo_rows = [a for a in audit_rows if a["b1_geometry_reachable"]]
    n_geo = len(geo_rows)
    n_found = sum(a["discovery_found"] for a in geo_rows)
    r_disc = n_found / n_geo if n_geo else float("nan")

    attr = Counter(a["exclusion_reason"] for a in audit_rows)
    attr_geo = Counter(a["exclusion_reason"] for a in geo_rows if not a["discovery_found"])

    attr_rows = []
    for reason, count in sorted(attr.items()):
        attr_rows.append({
            "reason": reason,
            "count_all_faces": count,
            "count_geo_denominator": attr_geo.get(reason, 0),
        })
    write_csv(OUT / "filter_attribution.csv", attr_rows)

    # B1 rates for same population (reference)
    etas = np.array([float(a["eta_g"]) for a in audit_rows])
    b1_r1 = float(np.sum(etas < 1.0)) / len(etas) if len(etas) else float("nan")
    b1_r2 = float(np.sum(etas < 2.0)) / len(etas) if len(etas) else float("nan")

    summary = [
        ("case", "BR2_Brazilian_Disk_Plate_Loading"),
        ("discovery_path", "Candidate_A_Global_Sphere_Free"),
        ("builder_predicate", "MOTION_FREE && x in [-Rd,Rd]"),
        ("discover_predicate", "rep_list + x-band (interaction_contact_sphere_plane_rep)"),
        ("geo_eta_threshold", GEO_ETA_MAX),
        ("n_loading_faces", len(audit_rows)),
        ("n_geo_reachable", n_geo),
        ("n_discovery_found", n_found),
        ("R_disc", r_disc),
        ("B1_R_geo_eta_lt_1", b1_r1),
        ("B1_R_geo_eta_lt_2", b1_r2),
        ("n_candidate_a_rep_spheres", len(rep_ids)),
        ("note", "Static audit; no BR2, gap_tol, or Contact Law"),
    ]
    with (OUT / "b2_summary.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["metric", "value"])
        for k, v in summary:
            w.writerow([k, v])

    # Case hint (observational)
    b1_high = b1_r2 >= 0.5  # majority geo reachable at eta<2
    b2_low = r_disc < 0.5
    if not b1_high:
        case_hint = "Case1_geometry_representation_limitation"
    elif b2_low:
        case_hint = "Case2_discovery_policy_limitation"
    else:
        case_hint = "Case3_geometry_and_discovery_both_high"

    lines = [
        "# C1 B2 — Discovery Completeness Audit",
        "",
        "## Setup",
        "- Path: Candidate A (`boundary_builder_add_candidate_a_free_spheres`)",
        "- Discovery: `interaction_contact_sphere_plane_rep` x-band on rep list",
        "- Population: loading corridor faces from B1 (n={})".format(len(audit_rows)),
        f"- Geo reachable: eta_g < {GEO_ETA_MAX} (B1-aligned)",
        "",
        "## B2-1 Discovery completeness",
        f"- N_geo = {n_geo}",
        f"- N_found = {n_found}",
        f"- R_disc = {r_disc*100:.1f}%",
        "",
        "## B2-2 Filter attribution (geo denominator misses)",
    ]
    for reason, c in sorted(attr_geo.items()):
        lines.append(f"- {reason}: {c}")
    lines += [
        "",
        "## B1 reference (same faces)",
        f"- R_geo (eta<1): {b1_r1*100:.1f}%",
        f"- R_geo (eta<2): {b1_r2*100:.1f}%",
        "",
        "## Observational case hint (not verdict)",
        f"- {case_hint}",
        "",
        "## Boundary",
        "- Does not judge Contact Law, Reaction, or Proxy mechanics.",
        "- Describes Geometry -> Discovery exposure only.",
        "",
    ]
    (OUT / "b2_summary.md").write_text("\n".join(lines), encoding="utf-8")

    print("[C1-B2] done ->", OUT)
    print(f"  N_geo={n_geo} N_found={n_found} R_disc={r_disc:.3f}")
    print(f"  case_hint={case_hint}")
    for reason, c in sorted(attr_geo.items()):
        print(f"    {reason}: {c}")


if __name__ == "__main__":
    main()
