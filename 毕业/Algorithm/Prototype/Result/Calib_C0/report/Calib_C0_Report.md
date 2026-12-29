# Calib_C0 — Cantilever Stiffness Calibration Plan Results

**Design:** diagnose → hypotesize discrete params → verify by scan  
**Ruler:** same-mesh Pure FEM tip  
**kn role:** candidate first, **not** pre-asserted unique cause  
**Design target** e_tip ≤ 10% · **Prototype accept** ≤ 15%

## Pure FEM reference

| tip_pure | -1.287212e-02 m |

## 1. Baseline repeatability

| Run | tip |
|-----|----:|
| baseline_1 | -8.681105e-03 |
| baseline_2 | -8.681105e-03 |
| rel_diff | 0.0000 |
| Gate (≤2%) | **PASS** |

If PASS: scan variations attributed to parameters, not noise.

## 2. Screening-1 (2×2)

| Case | kn/kn0 | BAND | e_tip |
|------|-------:|-----:|------:|
| baseline_1 | 1.00 | 0.025 | 0.3256 |
| scr_kn0.5_B0 | 0.50 | 0.025 | 0.3156 |
| scr_kn1_B0.8 | 1.00 | 0.02 | 0.2649 |
| scr_kn0.5_B0.8 | 0.50 | 0.02 | 0.2619 |

| Sensitivity | Value |
|-------------|------:|
| \|Δe\| on kn (1.0→0.5 @ B0) | 0.0100 |
| \|Δe\| on BAND (B0→0.8B0 @ kn1) | 0.0606 |
| Dominant (this pack) | **BAND** |

Interpretation: prioritizes **which** factor to fine-scan; does not alone prove mechanism.

## 3. Fine BAND scan (kn=1.0)

| BAND/B0 | BAND | tip | e_tip |
|-------:|-----:|----:|------:|
| 1.00 | 0.025 | -8.681105e-03 | 0.3256 |
| 0.90 | 0.0225 | -9.461685e-03 | 0.2649 |
| 0.80 | 0.02 | -9.461685e-03 | 0.2649 |
| 0.70 | 0.0175 | -1.091509e-02 | 0.1520 |
| 0.60 | 0.015 | -1.091509e-02 | 0.1520 |
| 0.50 | 0.0125 | -1.363482e-02 | 0.0593 |

## 4. Screening-2 (secondary factor)

| Case | kn/kn0 | BAND | e_tip |
|------|-------:|-----:|------:|
| s2_kn1.0_B0.0125 | 1.00 | 0.0125 | 0.0593 |
| s2_kn0.5_B0.0125 | 0.50 | 0.0125 | 0.0668 |

Role: confirm residual effect of the non-dominant factor at the best primary setting.

## 5. Best trial (this campaign)

| Field | Value |
|-------|------:|
| best phase | fine_band |
| kn/kn0 | 1.000 |
| BAND | 0.0125 |
| tip_sym | -1.363482e-02 |
| e_tip | 0.0593 |
| Design target (≤10%) | MET |
| Prototype accept (≤15%) | MET |

## Thesis-safe narrative (template)

> Calibration-before: load path OK, mode consistent, e_tip≈33% under baseline.  
> Screen1: Δe(kn)=0.01, Δe(BAND)=0.06 → **BAND** prioritized for fine scan.  
> After fine+screen2: best e_tip=5.9% (kn/kn0=1.00, BAND=0.0125). Overall stiffness of the symbiotic frame can be influenced by discrete parameters (DEM strip width, InterfaceBond kn, …) **without changing coupling architecture**.  
> Do **not** claim a unique cause until screening and secondary checks support that factor and the mechanism is consistent with C1.

Full table: `report/calib_summary.csv`
