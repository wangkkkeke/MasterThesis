# BR2_F Step 2 — Center Stress Observation

**Source:** frozen `Result/BR2_F/monitor/CenterStress.csv`  
**Figure:** `Result/BR2_F/curve/center_stress_step2.png`  
**Summary:** `Result/BR2_F/curve/center_stress_step2_summary.csv`  
**Date:** 2026-07-30  
**Prerequisite:** Step 1 VTK OK; Step 3 P–u PASS (qualitative)

---

## Brazilian expectation (reference)

At disk center under diametral compression (Hondros / classic):

```text
σxx > 0   (horizontal tension)
σyy < 0   (vertical compression)
σxx / σyy ≈ −1/3
```

Line-load center formulas used in driver when P>0:

```text
σxx_h = +2P/(π D t)
σyy_h = −6P/(π D t)
```

**This Step 2 is observation on BR2_F symbiotic fracture case — not BR2_A1 Pure-FEM Hondros gate.**

---

## Observation (peak / pre-break)

| Tag | step | P (N) | σxx FEM | σyy FEM | ratio σxx/σyy | vs −1/3 |
|-----|-----:|------:|--------:|--------:|--------------:|--------:|
| Peak load | 134000 | 1812 | −3.08e4 | −1.40e5 | +0.22 | mismatch |
| Near first break | 136000 | 1719 | −3.23e4 | −1.36e5 | +0.24 | mismatch |

Facts:

1. Throughout the rising branch (P>1), **both σxx and σyy at the center monitor are compressive (negative)**.
2. **|σyy| > |σxx|** — vertical compression dominates (qualitatively expected loading axis).
3. Classic **horizontal tension (σxx>0)** is **not** seen on this center sample before break.
4. `err_t` / `err_c` vs Hondros are ~O(1) — **not** a <5% analytical match.
5. After break (e.g. step 138000) stresses jump / change sign regime — post-fracture, not for Hondros compare.

---

## Conclusion

| Check | Result |
|-------|--------|
| Vertical compression dominates (\|σyy\| > \|σxx\|) | YES |
| Classic center tensile σxx > 0 | **NO** (this monitor / this case) |
| σxx/σyy ≈ −1/3 | **NO** |
| Hondros err < 5% | **NO** (not claimed) |
| Suitable as Step 4 Brazilian analytical gate | **NO** — use dedicated Pure-FEM / calibrated case (e.g. BR2_A1 track) |

**Step 2 status:** **OBSERVED — partial qualitative only**

```text
PASS (weak): loading-axis compression signature (|syy| > |sxx|)
OPEN / FAIL (strong Brazilian center signature): tensile σxx & −1/3 ratio
```

Interpretation (do not overclaim):

- BR2_F remains a **fracture observation** case (temporary `U_MAX`/`Ft`), symbiotic FEM–DEM.
- Center stress monitor does **not** reproduce textbook Hondros tension for paper-strength claims.
- Quantitative Brazilian stress validation stays on **Step 4 / BR2_A1 (or successor)** with Pure FEM / calibrated loading.

**ParaView still recommended:** `vtk/stress_step_*.vtk` — look for diametral tensile band visually; CSV center sample alone is insufficient for field morphology.

---

## Relation to roadmap

| Step | Status |
|------|--------|
| 1 VTK morphology | OK (user) |
| 3 Load–Displacement | PASS (qualitative) |
| 2 Center stress vs Brazilian | **Partial — strong analytic signature OPEN** |
| 4 Verification cases (<5%) | Next — do **not** treat BR2_F fracture run as the <5% proof |

*Do not reopen ADR022/ADR023. This is physical validation on frozen v1, not architecture work.*
