# C1 B1 — Geometry Reachability Audit

## Setup
- Mesh: `gmsh/brazilian/disk_br15.msh`
- Packing: SPACING=0.005, R=0.0025, Rd=0.05
- Loading corridor: rim faces with |y| >= 0.0450 (plate_band = Rd - SPACING)
- Gap: min distance from face centroid to nearest sphere **surface**
- No Contact Law, gap_tol, MOTION_FREE, or x-band filters

## B1-1 Reachability (loading corridor, n=48)
- R_geo (eta_g < 1): 75.0%
- R_geo (eta_g < 2): 100.0%
- R_geo (eta_g < 3): 100.0%

## B1-2 Gap distribution (loading corridor)
- mean: 2.032621e-03 m (0.81 R)
- p50:  1.912930e-03 m (0.77 R)
- p95:  3.803456e-03 m (1.52 R)
- max:  3.803706e-03 m (1.52 R)

## Interpretation boundary
- Low R_geo means few loading faces have a nearby sphere surface in R units.
- This is geometry reachability, not Discovery policy (B2) or Contact activation.
- Compare with Candidate A min_gap ~ 2.52-2.60 mm only directionally.
