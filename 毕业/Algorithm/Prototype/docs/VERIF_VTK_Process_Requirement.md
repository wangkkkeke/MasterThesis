# Verification Note — VTK Process Visualization Requirement

**Document type:** Verification (acceptance process)  
**Status:** REQUIRED for case COMPLETE  
**Related:** all D3/G0 drivers; human review primary for field process

---

## Rule

```text
L0  numeric gates.csv          — necessary, not sufficient
L1  VTK process timeline       — REQUIRED for case COMPLETE
L2  CSV curves / peak tables   — quantitative support
```

**A case is NOT COMPLETE** if only automated physics gates pass when:

- VTK timeline is missing, or  
- Process frames never opened in ParaView (or equivalent).

Auto file check (`vtk_timeline`) only verifies **files exist**.  
**Human visual review of the process remains required.**

---

## Minimum L1 frames

| Frame | Content |
|-------|---------|
| step 0 | Initial packing (no interpenetration), plate, particle / bond |
| mid | ≥1 intermediate under loading |
| end | Final state |
| fracture cases | `Crack_step_*` at same steps |

Files under `{Result/<CASE>}/vtk/`:

```text
Particle_step_%06d.vtk
Bond_step_%06d.vtk
Crack_step_%06d.vtk   # fracture drivers only
```

Gate file: `{Result/<CASE>}/report/vtk_timeline.csv`  
`gates.csv` row: `vtk_timeline,PASS|FAIL`

---

## Mainline drivers

| Target | Crack VTK | Typical Result |
|--------|:---------:|----------------|
| `br2_g0` | no | `Result/BR2_G0` |
| `br2_strip` | no | `Result/BR2_Strip` |
| `br2_strip_f` | yes | `Result/BR2_Strip_F` |
| `br2_dem` | yes | `Result/BR2_DEM` |

API: `vtk_timeline_write` / `vtk_timeline_verify` in `include/vtk_detail.h`.

---

## ParaView checklist (human)

1. Open `Particle_step_*` series → confirm no initial sphere–sphere bite  
2. Animate series → loading motion / force-driven motion  
3. Open `Bond_step_*` → connectivity evolution  
4. Fracture: `Crack_step_*` → break growth  
5. Optional: color by motion mode / broken flag if written

Record result in thesis/report figure captions with step numbers.

---

## Relation to S5 / ADR

- Does **not** change ADR025 architecture.  
- Does **not** replace `P_dem` S5 metric.  
- Complements VERIF_S5 by insisting **process visibility** for acceptance narrative.
