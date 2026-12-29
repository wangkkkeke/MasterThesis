# BR2 Projection Integration / Physical Acceptance

**Morphology:** far FEM (no spheres) + DEM strip + **PC Attachment NEVER** (no Proxy)  
**Domain bonds:** Bond-led, Ft=5.0e+01  
**Mesh:** `gmsh/brazilian/disk_br15.msh`  

## Evidence chain

| # | Gate | Result |
|---|------|--------|
| 1 | geometry n_proxy=0 far=0 attach>0 | PASS |
| 2 | plate–DEM contact | PASS |
| 3 | PC force path | PASS |
| 4 | PC NEVER | PASS |
| 5 | PP Bond-led domain | PASS |
| 6 | first_break in DEM | PASS |
| 7 | crack breaks DEM not iface | PASS |
| 8 | reaction balance (loose) | PASS |

**Overall: PASS**

## Key numbers

- n_proxy=0 n_attach=36 bonds=199
- first_break id=178 step=32813 region=0 (0=DEM)
- dem_breaks=34 iface_breaks=0
- peak_load=1.3969e+05 peak_pc_rms=6.0222e+03 imb=3.8535e-01

**Note:** Not product default BR2_Strip_F. Separate acceptance identity.
