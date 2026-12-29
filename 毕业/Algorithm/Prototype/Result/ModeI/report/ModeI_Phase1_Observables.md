# Mode I Phase-1 Observables Report

**Discipline:** Observables First, Accuracy Second.  
**Not a Mode I PASS claim.**

> **Phase-1 verifies observability only. Physical validity is intentionally deferred to Phase-2 and later.**

**Phase-1 verdict:** `EVIDENCE_COMPLETE`

---

## Observability checklist

| Observable | Export | Validity |
|------------|:------:|:--------:|
| Force–Displacement | YES | N/A |
| COD | YES | N/A |
| CrackTip | YES | N/A |
| Bond Break Events | YES | N/A |
| PF Evolution | YES | N/A |
| Crack VTK | YES | N/A |

Export = evidence file written.  
Validity = physical verification（deferred to Phase-2 Fracture Initiation and later）.

---

## Run summary

```text
steps_end        = 50000
precrack         = 26
dynamic_breaks   = 0
nan              = 0
```

No fracture event occurred during this Phase-1 run. This is expected, as the objective is to verify the evidence-export pipeline rather than fracture initiation. The event recording mechanism has been verified and is ready for Phase-2.

---

## Topology

```text
Mesh
  pre-crack = 26

Particles
  proxy = 546
  free  = 205

Bonds
  total = 1442
  PP    = 0
  PF    = 78
  FF    = 338
```

---

## Deliverables

```text
Evidence exported:
✓ history.csv
✓ prototype_history.dat
✓ monitor/COD.csv
✓ monitor/CrackTip.csv
✓ monitor/Gauge.csv
✓ events/bond_break.csv
✓ VTK time series
```

---

## Phase map

```text
Phase 0  Definition                 ✔
Phase 1  Evidence Export            ✔  (this report)
Phase 2  Fracture Initiation        ← next
Phase 3  Crack Propagation
Phase 4  Validation Report
```
