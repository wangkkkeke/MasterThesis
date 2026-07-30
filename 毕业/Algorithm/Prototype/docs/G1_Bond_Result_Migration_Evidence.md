# G1 — Bond Result Migration Evidence (G-MIG-1)

**Gate:** ADR023 G-MIG-1  
**Date:** 2026-07-30  
**Driver:** `driver/driver_gmig1_bond_emit.c`  
**Output:** `Result/G1_Bond_Result_Emit/`  
**Status:** M4a–M4e PASS (frozen); M4f PASS (frozen) — **G-MIG-1 Validated**

---

## 1. Scope delivered

| Item | Path | Status |
|------|------|--------|
| Dual-record adapter | `bond/bond_result_emit.c` | Added |
| Header | `include/bond_result_emit.h` | Added |
| Runtime flag (default OFF) | `proto_bond_emit_via_result` in `proto_soa.c` | Added |
| Coupling wire | `coupling/coupling_step.c` → `apply_bond_force()` | Added |
| M4 driver | `driver/driver_gmig1_bond_emit.c` | Added |
| Makefile target | `make gmig1` → `proto_gmig1` | Added |

**Unchanged (per ADR023):** `bond_force.c`, `bond_break.c`, `interaction_result.h`, `interaction_assembly.c`.

---

## 2. Emit convention (frozen)

Per bond (A ↔ B), two records deposited on `entity_b` only:

```text
Record 1: entity_b = A, f = −F  (F = force on A from bond spring)
Record 2: entity_b = B, f = +F
```

`bond_fn` / `bond_fs` updated identically to `bond_compute_force` before assembly.

---

## 3. M4 protocol

Same mesh/sphere/bond setup as C3-B (`disk_br15.msh`, distance bonds, elastic perturbation).

| ID | Comparison | Pass threshold |
|----|------------|----------------|
| M4a | max \|sphere_f^legacy − sphere_f^migrated\| | ≤ 1e-12 |
| M4b | max \|node_f^legacy − node_f^migrated\| after mapping | ≤ 1e-9 |
| M4c | max per-bond \|F_A + F_B\| | ≤ 1e-12 |
| M4d | \|Σ sphere_f^legacy − Σ sphere_f^migrated\| | ≤ 1e-9 |
| M4e | bond_fn/fs + bond_active match after force step | exact |
| M4f | `bond_break.csv` vs legacy on BR2_F | **pending** |

---

## 4. Run

```bash
cd Prototype
make gmig1
./proto_gmig1    # Windows: proto_gmig1.exe
```

Artifacts:

- `Result/G1_Bond_Result_Emit/m4_summary.csv`
- `Result/G1_Bond_Result_Emit/force_compare.csv`

Exit code 0 ⇒ M4a–M4e PASS.

### 4.1 M4a–M4e results (frozen, 2026-07-30)

| ID | Metric | Result | Verdict |
|----|--------|--------|---------|
| M4a | max Δsphere_f | 0.0 | PASS |
| M4b | max Δnode_f | 0.0 | PASS |
| M4c | action-reaction residual | 0.0 | PASS |
| M4d | ΣF conservation | 0.0 | PASS |
| M4e | bond_fn/fs + bond_active | match | PASS |

Setup: `disk_br15.msh`, 1080 bonds, 420 active, 840 dual records.  
Artifact: `Result/G1_Bond_Result_Emit/m4_summary.csv`.

**Conclusion:** G-MIG-1 core migration compatibility validated. Force emission migrated; bond mechanics state unchanged (ADR022 Case 2).

---

## 5. Rollback

Set `proto_bond_emit_via_result = 0` (default). Legacy `bond_compute_force` path unchanged.

---

## 6. Citation boundary

**May claim (G-MIG-1 Validated):**

> Bond can emit instantaneous force through shared InteractionForceRecord + frozen Assembly while BondState remains independent; fracture lifecycle is preserved under dual-path BR2_F regression.

**Must not claim:**

> Bond migrated to Kernel; Contact-Bond unified; schema extended; global emit default ON.

---

## 7. M4f — fracture event lifecycle (PASS, frozen 2026-07-30)

**Driver:** `proto_gmig1_m4f` (`-DENABLE_BOUNDARY_COMPLETION=1`, align frozen `Result/BR2_F`)  
**Output:** `Result/G1_Bond_Result_Emit_BR2_F/`

| ID | Metric | Legacy | Emit | Verdict |
|----|--------|--------|------|---------|
| M4f1 | first_break_step | 135015 | 135015 | PASS (Δ=0) |
| M4f2 | broken_end / events | 142 / 142 | 142 / 142 | PASS |
| M4f3 | break_force max/RMS Δ | — | 0 / 0 | PASS |
| M4f4 | bond_history.csv | — | byte-identical | PASS |
| M4f5 | bond_break.csv | — | byte-identical | PASS |

Artifact: `m4f_summary.csv` (`migration_gate1_m4f_pass=1`).

**Conclusion:** Force Exchange Layer migration does not alter Persistent State Layer fracture lifecycle.

**Still forbidden without separate approval:** enable global `proto_bond_emit_via_result=1`; modify break criterion/schema; Kernel scope.

---

*Evidence record — G-MIG-1 Validated (M4a–M4f PASS). Flag default remains OFF.*
