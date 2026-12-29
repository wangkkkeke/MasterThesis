# Boundary Representation Capability Diagnosis

## Setup
- Mesh: `gmsh/brazilian/disk_br15.msh`
- Packing: regular lattice + cull (Rd-R); SPACING=0.005, R=0.0025, Rd=0.05
- Spheres: n=293 (Proxy=198, Free=95)
- Exterior faces: 1528 (rim=384, through-thickness=1144)
- Cover radius: 0.00375
- Boundary band (|sd_center|): 0.005

## 1. Accuracy — Boundary Approximation Error
Definition: e = signed_distance(sphere_center, FEM_exterior) + R
  e≈0 touch; e<0 retracted inside; e>0 protrudes outside.

### All spheres
- n=293
- min=-4.250000e-02
- max=1.500000e-02
- mean=-1.043570e-02
- mean|e|=1.330260e-02
- RMS=1.659241e-02

### Boundary-layer spheres only
- n=55
- min=-2.223074e-03
- max=5.000000e-03
- mean=1.565690e-03
- mean|e|=2.616128e-03
- RMS=3.355514e-03
- RMS / SPACING = 0.671
- mean|e| / R = 1.046

## 2. Coverage — Exterior Face Coverage Ratio
- all faces: 43.85%
- rim faces (loading-relevant): 28.65%
- through-thickness (z) faces: 48.95%

## 3. Ownership — Boundary-layer Identity
- n_boundary_layer = 55
- Proxy = 32 (58.2%)
- Free  = 23 (41.8%)

## Loading-face note
- Rim faces overall: n=384, coverage=28.6%
- Through-thickness faces (z): n=1144, coverage=49.0% (spheres are mid-plane z=0; low coverage expected)
- Top rim corridor (y>= 0.0450): faces=24, coverage=25.0%, BL Proxy/Free=2/2
- Bot rim corridor: faces=24, coverage=25.0%, BL Proxy/Free=2/2
- Near-loading spheres (|y|>= 0.0425): n=14, Proxy/Free=4/10

## Interpretation template
- If Accuracy ~ O(SPACING) and Coverage high but Ownership skewed Free/Proxy:
  → Candidate A failure likely Ownership / Contact strategy, not missing geometry.
- If Accuracy itself ~ R or larger:
  → Research object is Global Sphere boundary generation, not Placement.
- If Accuracy+Coverage+Ownership all OK:
  → Revisit Contact coupling model.
