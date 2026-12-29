# Stage1 geometry & mesh check — Cornejo G2 v01

STATUS: model check only — NOT formal validation PASS

- `fem_left`: elems=2202, nodes=726, x=[-0.1200,-0.0300], y=[0.0000,0.0600], z=[-0.0050,0.0050]
- `dem_mid`: elems=5489, nodes=1509, x=[-0.0300,0.0300], y=[0.0000,0.0600], z=[-0.0050,0.0050]
- `fem_right`: elems=2276, nodes=740, x=[0.0300,0.1200], y=[0.0000,0.0600], z=[-0.0050,0.0050]
- `support_L`: elems=104, nodes=48, x=[-0.1230,-0.1170], y=[-0.0060,0.0000], z=[-0.0050,0.0050]
- `support_R`: elems=110, nodes=49, x=[0.1170,0.1230], y=[-0.0060,0.0000], z=[-0.0050,0.0050]
- `load_head`: elems=105, nodes=48, x=[-0.0030,0.0030], y=[0.0600,0.0660], z=[-0.0050,0.0050]
- Notch tip neighbourhood nodes near P-: 5, P+: 9
- PASS: H+ tip neighbourhood populated on both thickness faces
- DEM bbox width = 0.0600 m (must >> 0.012 m plan envelope)
- PASS: DEM baseline envelope wider than 12 mm projection band
- PASS: DEM covers full height including 40 mm ligament
- `support_L` y=[-0.006000,0.000000]
- `support_R` y=[-0.006000,0.000000]
- `load_head` y=[0.060000,0.066000]
- support top vs specimen bottom gap = 0.000000e+00 m (design 0.0)
- load_head bottom vs specimen top gap = 0.000000e+00 m (design 0.0)
- PASS: pads touch specimen within 1e-5 m

## FEM/DEM partition interfaces
- Interface x = ±0.03 m 【工程假设·基准包络】
- Expected main crack corridor near midspan; interfaces outside ±0.006 notch band
- No Mode-III symmetry plane constraint in model

## Verdict: PASS (geometry/mesh checks)

Evidence tags: 【图读】L=0.240; 【工程假设】DEM width / flat pads / density later.
