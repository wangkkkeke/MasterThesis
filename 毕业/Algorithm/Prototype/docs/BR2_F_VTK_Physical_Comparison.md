# BR2_F VTK Physical Comparison — Prototype v1 Physical Acceptance

**Role:** Prototype v1 最终物理验收（Physical Acceptance Test）  
**Prerequisite:** M4a–M4f PASS（数值一致已关闭）  
**Date:** 2026-07-30  
**Frozen baseline (do not modify):** `Result/BR2_F/`  
**Compare dirs:** `Result/BR2_F_Legacy/` vs `Result/BR2_F_Emit/`  
**Manifest:** `Result/BR2_F_Physical_Acceptance/compare_manifest.txt`

```text
Sole variable: proto_bond_emit_via_result (0 vs 1)
BC = ON | Result schema unchanged | bond_check_break unchanged
```

**Status:** **PASS** — dual VTK run complete; key artifacts byte-identical

---

## Run

```bash
# MSYS2 UCRT64
make br2_f_vtk_pat   # or: ./proto_br2_f_vtk_pat.exe
```

Both runs: `sim_rc=0`, `steps_end=455000`.

| Metric | Legacy | Emit |
|--------|--------|------|
| first_break_step | 135015 | 135015 |
| broken_end | 142 | 142 |
| event_count | 142 | 142 |
| bond_break.csv | — | byte-identical |

---

## Check order — results

| Priority | Artifact | Result |
|----------|----------|--------|
| 1 | `Crack_step_150000.vtk` / `Crack_step_455000.vtk` | SHA256 identical |
| 2 | Crack / BrokenBond polydata (same Crack VTK) | identical |
| 3 | `Bond_step_455000.vtk` | SHA256 identical |
| 4 | `stress_step_455000.vtk` (σxx / σyy) | SHA256 identical |
| 5 | `Solid_step_455000.vtk` / `Particle_step_455000.vtk` | SHA256 identical |

---

## Figure records

### Figure 1 — Crack

| | Legacy | Emit |
|--|--------|------|
| Path | `BR2_F_Legacy/vtk/Crack_step_*.vtk` | `BR2_F_Emit/vtk/Crack_step_*.vtk` |
| Observation | Byte-identical at step 150000 and 455000 (SHA256) | Same |
| Conclusion | PASS | PASS |

### Figure 2 — BrokenBond / crack polydata

| | Legacy | Emit |
|--|--------|------|
| Observation | Same Crack VTK content; broken count 142/142 | Same |
| Conclusion | PASS | PASS |

### Figure 3 — Bond field

| | Legacy | Emit |
|--|--------|------|
| Observation | `Bond_step_455000.vtk` byte-identical | Same |
| Conclusion | PASS | PASS |

### Figure 4 — Stress (σyy / σxx)

| | Legacy | Emit |
|--|--------|------|
| Observation | `stress_step_455000.vtk` byte-identical | Same |
| Conclusion | PASS | PASS |

### Figure 5 — Displacement

| | Legacy | Emit |
|--|--------|------|
| Observation | Solid + Particle step 455000 byte-identical | Same |
| Conclusion | PASS | PASS |

---

## Overall Physical Acceptance

| Gate | Status |
|------|--------|
| M4a–M4f numeric | PASS (prior) |
| Dual-run numeric echo (first_break / broken / events) | PASS |
| VTK Crack | PASS (byte-identical) |
| VTK BrokenBond | PASS |
| VTK Bond | PASS (byte-identical) |
| VTK Stress | PASS (byte-identical) |
| VTK Displacement | PASS (byte-identical) |
| **Physical Acceptance** | **PASS** |

**Conclusion:** Force Exchange Layer migration is numerically and physically equivalent on BR2_F under the frozen sole-variable protocol. Prototype v1 acceptance loop (M4 + VTK) is closed.

Optional: ParaView spot-check for paper figures; not required to reopen the gate given byte-identical VTK.

Paper citation baseline remains `Result/BR2_F` (frozen). Verification dirs are `BR2_F_Legacy` / `BR2_F_Emit` only.

---

*Do not overwrite `Result/BR2_F`.*
