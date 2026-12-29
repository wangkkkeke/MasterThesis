# Result/ — Output Index

Per-case folders follow `docs/Prototype_Postprocess_Standard.md` v1.0.

| Case | Path | Spec |
|------|------|------|
| BR2 Elastic | `Result/BR2/` | `docs/BR2_ObservationSpec.md` + `Result/BR2/README.md` |
| BR2-A1 Pure FEM | `Result/BR2_A1/` | `docs/BR2_A1_PureFEM_Case.md` |
| Mode I Phase-1 | `Result/ModeI/` | Mode I Definition / Validation Plan |

**Rule:** `curve/history.csv` is authoritative for global curves when present.  
Thin extracts（`force_displacement.csv` 等）must not disagree with `history`.
