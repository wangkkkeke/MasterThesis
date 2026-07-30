#!/usr/bin/env python3
"""
C1 Step 2 — B1 Geometry Reachability Audit (read-only).

Question:
  For FEM loading-corridor surface samples, what is the nearest Global Sphere
  surface gap — without Contact Law, gap_tol, Discovery filters, or runtime?

Input:  Same case package as br_capability_diagnosis.py
Output: Result/C1_B1_Geometry_Reachability/

Does NOT modify Contact, Proxy, Builder, or br_capability_diagnosis.py.
"""
from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

import numpy as np

TOOLS = Path(__file__).resolve().parent
ROOT = TOOLS.parent
sys.path.insert(0, str(TOOLS))

import br_capability_diagnosis as br  # noqa: E402

OUT = ROOT / "Result" / "C1_B1_Geometry_Reachability"

RD = br.RD
SPACING = br.SPACING
R = br.R
PLATE_BAND = RD - SPACING  # loading corridor rim faces


def face_class(normal: np.ndarray) -> str:
    return br.face_class(normal)


def gap_point_to_sphere_surface(p: np.ndarray, center: np.ndarray, radius: float):
  """Shortest distance from point p to sphere surface (unsigned)."""
  d = p - center
  dist = float(np.linalg.norm(d))
  if dist < 1e-18:
    return radius
  return max(0.0, dist - radius)


def gap_point_to_nearest_sphere(p: np.ndarray, n_out: np.ndarray,
                                centers: np.ndarray, radius: float):
  """
  Geometry gap from exterior sample point p to nearest sphere surface.
  Returns unsigned gap, signed gap along outward face normal, sphere id.
  """
  best_gap = 1e300
  best_signed = 0.0
  best_j = -1
  best_center_dist = 0.0

  for j, c in enumerate(centers):
    d = p - c
    dist = float(np.linalg.norm(d))
    g = max(0.0, dist - radius)
    if g < best_gap:
      best_gap = g
      best_j = j
      best_center_dist = dist
      if dist < 1e-18:
        q_surf = c
      else:
        q_surf = c + radius * (d / dist)
      best_signed = float(np.dot(p - q_surf, n_out))

  return best_gap, best_signed, best_j, best_center_dist


def loading_corridor_label(cy: float) -> str:
  if cy >= PLATE_BAND - 1e-12:
    return "top_corridor"
  if cy <= -PLATE_BAND + 1e-12:
    return "bot_corridor"
  return "rim_other"


def write_csv(path: Path, rows: list[dict]):
  if not rows:
    path.write_text("")
    return
  with path.open("w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)


def percentile(a: np.ndarray, q: float) -> float:
  if a.size == 0:
    return float("nan")
  return float(np.percentile(a, q))


def main():
  OUT.mkdir(parents=True, exist_ok=True)
  print("[C1-B1] load mesh", br.MSH)
  coords, tets = br.parse_msh22(br.MSH, br.FEM_PHYS)
  tris, normals, centroids = br.exterior_faces(coords, tets)
  centers = br.gen_global_spheres()
  print(f"[C1-B1] exterior_faces={len(tris)} spheres={len(centers)}")

  reach_rows = []
  for fi, (fc, n_out) in enumerate(zip(centroids, normals)):
    fcls = face_class(n_out)
    corridor = loading_corridor_label(float(fc[1]))
    gap_u, gap_s, sid, d_ctr = gap_point_to_nearest_sphere(
        fc, n_out, centers, R)
    eta_u = gap_u / R
    eta_s = abs(gap_s) / R
    reach_rows.append({
      "face_id": fi,
      "cx": fc[0], "cy": fc[1], "cz": fc[2],
      "nx": n_out[0], "ny": n_out[1], "nz": n_out[2],
      "face_class": fcls,
      "corridor": corridor,
      "gap_geo_m": gap_u,
      "gap_signed_m": gap_s,
      "eta_g_unsigned": eta_u,
      "eta_g_signed_abs": eta_s,
      "nearest_sphere_id": sid,
      "dist_center_to_sphere": d_ctr,
    })

  write_csv(OUT / "loading_face_reachability.csv", reach_rows)

  # Population: loading corridor = top + bot rim corridor faces
  loading = [r for r in reach_rows
             if r["face_class"] == "rim"
             and r["corridor"] in ("top_corridor", "bot_corridor")]
  rim_all = [r for r in reach_rows if r["face_class"] == "rim"]

  def summarize_pop(name: str, rows: list[dict]) -> dict:
    gaps = np.array([r["gap_geo_m"] for r in rows], dtype=float)
    etas = np.array([r["eta_g_unsigned"] for r in rows], dtype=float)
    n = len(rows)
    out = {
      "population": name,
      "n_faces": n,
      "gap_mean_m": float(gaps.mean()) if n else float("nan"),
      "gap_p50_m": percentile(gaps, 50),
      "gap_p95_m": percentile(gaps, 95),
      "gap_max_m": float(gaps.max()) if n else float("nan"),
      "eta_mean": float(etas.mean()) if n else float("nan"),
      "eta_p50": percentile(etas, 50),
      "eta_p95": percentile(etas, 95),
      "eta_max": float(etas.max()) if n else float("nan"),
    }
    for thr in (1.0, 2.0, 3.0):
      out[f"R_geo_eta_lt_{thr:g}"] = (
          float(np.sum(etas < thr)) / n if n else float("nan"))
    return out

  pops = [
    summarize_pop("loading_corridor", loading),
    summarize_pop("rim_all", rim_all),
    summarize_pop("top_corridor", [r for r in loading if r["corridor"] == "top_corridor"]),
    summarize_pop("bot_corridor", [r for r in loading if r["corridor"] == "bot_corridor"]),
  ]

  write_csv(OUT / "face_gap_distribution.csv", pops)

  summary_rows = []
  for p in pops:
    for k, v in p.items():
      summary_rows.append({"metric": f"{p['population']}/{k}", "value": v})
  # flat key metrics for b1_summary
  lc = pops[0]
  flat = [
    ("case", "BR2_Brazilian_Disk_Plate_Loading"),
    ("representation", "Global_Sphere"),
    ("n_loading_corridor_faces", lc["n_faces"]),
    ("gap_mean_m", lc["gap_mean_m"]),
    ("gap_p50_m", lc["gap_p50_m"]),
    ("gap_p95_m", lc["gap_p95_m"]),
    ("gap_max_m", lc["gap_max_m"]),
    ("eta_p50", lc["eta_p50"]),
    ("eta_p95", lc["eta_p95"]),
    ("eta_max", lc["eta_max"]),
    ("R_geo_eta_lt_1", lc["R_geo_eta_lt_1"]),
    ("R_geo_eta_lt_2", lc["R_geo_eta_lt_2"]),
    ("R_geo_eta_lt_3", lc["R_geo_eta_lt_3"]),
    ("note", "Pure geometry; no gap_tol, no Discovery filters, no Contact Law"),
  ]
  with (OUT / "b1_summary.csv").open("w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["metric", "value"])
    for k, v in flat:
      w.writerow([k, v])

  # Short markdown for human read
  lines = [
    "# C1 B1 — Geometry Reachability Audit",
    "",
    "## Setup",
    f"- Mesh: `{br.MSH.relative_to(ROOT).as_posix()}`",
    f"- Packing: SPACING={SPACING}, R={R}, Rd={RD}",
    f"- Loading corridor: rim faces with |y| >= {PLATE_BAND:.4f} (plate_band = Rd - SPACING)",
    f"- Gap: min distance from face centroid to nearest sphere **surface**",
    f"- No Contact Law, gap_tol, MOTION_FREE, or x-band filters",
    "",
    "## B1-1 Reachability (loading corridor, n={})".format(lc["n_faces"]),
    f"- R_geo (eta_g < 1): {lc['R_geo_eta_lt_1']*100:.1f}%",
    f"- R_geo (eta_g < 2): {lc['R_geo_eta_lt_2']*100:.1f}%",
    f"- R_geo (eta_g < 3): {lc['R_geo_eta_lt_3']*100:.1f}%",
    "",
    "## B1-2 Gap distribution (loading corridor)",
    f"- mean: {lc['gap_mean_m']:.6e} m ({lc['eta_mean']:.2f} R)",
    f"- p50:  {lc['gap_p50_m']:.6e} m ({lc['eta_p50']:.2f} R)",
    f"- p95:  {lc['gap_p95_m']:.6e} m ({lc['eta_p95']:.2f} R)",
    f"- max:  {lc['gap_max_m']:.6e} m ({lc['eta_max']:.2f} R)",
    "",
    "## Interpretation boundary",
    "- Low R_geo means few loading faces have a nearby sphere surface in R units.",
    "- This is geometry reachability, not Discovery policy (B2) or Contact activation.",
    "- Compare with Candidate A min_gap ~ 2.52-2.60 mm only directionally.",
    "",
  ]
  (OUT / "b1_summary.md").write_text("\n".join(lines), encoding="utf-8")

  print("[C1-B1] done ->", OUT)
  print(f"  loading corridor n={lc['n_faces']}")
  print(f"  R_geo eta<1/2/3 = {lc['R_geo_eta_lt_1']:.3f} / "
        f"{lc['R_geo_eta_lt_2']:.3f} / {lc['R_geo_eta_lt_3']:.3f}")
  print(f"  gap p50={lc['gap_p50_m']:.4e} p95={lc['gap_p95_m']:.4e} "
        f"max={lc['gap_max_m']:.4e}")


if __name__ == "__main__":
  main()
