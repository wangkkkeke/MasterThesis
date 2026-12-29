# ADR025 R1 — Local vs Global Efficiency

**Scope:** Prototype Brazilian; micro-bench only.  
**Not** S5 accuracy gate. ADR025 architecture unchanged.

## Protocol

- Same mesh metadata, spacing, plate law, dt  
- Micro steps: **8000**  
- A: strip symbiotic + full FEM coupling step  
- B: pure DEM (no FEM step)  
- Memory: SoA payload estimate (not OS RSS)

## Results

| Metric | Strip symbiotic | Pure DEM full-disk | Strip/DEM |
|--------|----------------:|-------------------:|----------:|
| n_sphere | 112 | 282 | 0.397 |
| n_proxy / n_free | 36 / 76 | 0 / 282 | — |
| n_bond | 199 | 527 | 0.378 |
| n_node / n_tet | 768 / 2015 | 768 / 2015 | — |
| CPU wall (s) | 2.0120 | 0.0780 | 25.795 |
| Mem payload (MB) | 0.154 | 0.196 | 0.786 |
| peak load (bench) | 0.000e+00 | 0.000e+00 | — |

## Interpretation scaffolding

1. **Particle / bond counts:** strip local DEM vs full disk — morphology efficiency (fewer DEM DOF).  
2. **CPU:** strip includes FEM + mapping + dem; pure DEM has no FEM. If strip CPU ≲ dem despite FEM, local DEM size dominates; if strip CPU ≫ dem, FEM cost dominates this mesh (report honestly).  
3. **Memory:** FEM mesh may dominate payload even when DEM balls fewer.  
4. **ParaView (R1 VTK is dual-case):**  
   - **A Strip symbiotic:** open together  
     `A_Strip_FEM_Mesh*.vtk` + `A_Strip_DEM_Particle*.vtk`  
     Color particles by `motion_mode` (Proxy vs Free).  
   - **B Pure DEM:** `B_PureDEM_Particle*.vtk` only (correct — no FEM path).  
   - Do **not** open only generic Particle files (misleading).  

Thesis use: support “pre-partition local DEM reduces DEM scale vs full packing”; CPU comparison is mesh- and bench-specific.
