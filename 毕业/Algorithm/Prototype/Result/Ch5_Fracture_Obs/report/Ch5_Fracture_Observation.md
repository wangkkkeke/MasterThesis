# Ch5 — Brazilian Fracture Observation Package

**Role:** Thesis / 验收 裂纹观测量整理（非架构 ADR）。  
**Physics freeze:** pre-partition symbiotic Brazilian frozen (plate penalty, U ramp closes polar gap; strip poles may lack DEM seat).  
**Sources:** `Result/BR2_Strip_F` · `Result/BR2_DEM`

## 1. Observable summary

| Quantity | Strip symbiotic F | Pure DEM |
|----------|------------------:|---------:|
| First break step | 31967 | 34813 |
| First break time | 3.197e-04 | 3.481e-04 |
| Break events | 36 | 36 |
| Broken end / ratio | 36 / 0.1809 | ~36 / n/a |
| Peak P_total | 1.114e+05 | 5.623e+04 |
| Peak P_dem | 5.622e+04 | 5.623e+04 |
| Crack VTK frames | 5 | 7 |

## 2. Meaning for Ch5 narrative

1. **Initiation:** first break events recorded for both cases.  
2. **Evolution:** `broken_ratio.csv` (strip) + event timeline.  
3. **Localization:** open `Crack_step_*.vtk` with Particle/Bond in ParaView (time series).  
4. **S5 link:** force metric remains P_dem (see `docs/VERIF_S5_Comparison_Metric.md`); crack fields are secondary.  
5. **Contact caveat:** polar DEM gaps may reduce plate–DEM seating; load path FEM-dominant is **expected** under current morphology.

## 3. Human VTK checklist (required for COMPLETE)

- [ ] Strip: Particle + Bond + Crack series
- [ ] Strip: confirm breaks cluster near diametral band intent
- [ ] Pure DEM: Particle + Crack series (full disk)
- [ ] Optional: overlay FEM mesh for strip only
- [ ] Figure caption notes pre-partition morphology

## 4. File index

| Artifact | Path |
|----------|------|
| Strip events | `Result/BR2_Strip_F/events/bond_break.csv` |
| Strip broken_ratio | `Result/BR2_Strip_F/curve/broken_ratio.csv` |
| Strip Crack VTK | `Result/BR2_Strip_F/vtk/Crack_step_*.vtk` |
| DEM events | `Result/BR2_DEM/events/bond_break.csv` |
| DEM Crack VTK | `Result/BR2_DEM/vtk/Crack_step_*.vtk` |
| This package | `Result/Ch5_Fracture_Obs/report/` |

**Package auto-status:** PASS (files present)  
**Thesis COMPLETE still requires checked human VTK list above.**
