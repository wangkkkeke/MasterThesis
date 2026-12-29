# ADR027 Phase 4.3 — Interface NEVER vs Domain PP Break

**状态：** **PASS — Contrast Hook**（2026-08-10）  
**前置：** P4.0 CLOSED · P4.1 PASS · P4.2 PASS  
**驱动：** `driver/driver_adr027_phase43_never_vs_break.c`  
**输出：** `Result/ADR027_Phase4.3/`

---

## 0. 目的（验收叙事）

同场景对照两套机制：

| 侧 | 机制 | 失效路径 |
|----|------|----------|
| **界面** | `pc_attach` + `fail_mode=NEVER` | **不**走 `bond_check_break`；不靠 `bond_ft` |
| **域内** | PP `bond_*` + 有限 `bond_ft` | `bond_check_break` → `BOND_BROKEN` |

证明老师口径：「界面可设不可断」≠「把 `bond_ft` 设成无穷」。

---

## 1. 场景

```text
FEM triangle (z=0)
   ↑ pc_attach NEVER
Sphere0 (interface)

Sphere1 ── PP bond (Ft=50) ── Sphere2   (domain, away from face)
```

拉伸：界面球 z+；域内球对 x 向拉开，使 `Fn=kn·ΔL=100 > Ft`。

---

## 2. 门禁

| Gate | 结果 |
|------|------|
| PC_attach_NEVER_built | **PASS** |
| PP_bond_breaks_via_bond_check_break | **PASS**（ACTIVE→BROKEN） |
| PC_survives_break_path | **PASS**（valid=1，断后仍有附着力） |
| Storage_paths_separated | **PASS**（`bond_num=1` 与 `pc_attach_num=1` 分表） |
| **Overall** | **PASS** |

关键量：`Fn_before=100`，`Ft=50`，`n_break=1`，`bond_active_after=2`（BROKEN）。

---

## 3. VTK

`Result/ADR027_Phase4.3/vtk/`

| cell_role | 含义 |
|-----------|------|
| 1 | FEM 面 |
| 2 | 界面球 |
| 3 | 锚点 B |
| 4 | PC 附着线（NEVER） |
| 5 | 域内球 |
| 6 | PP 键线（可断） |

`pp_bond_state`：1=ACTIVE，2=BROKEN。

---

## 4. 构建

```text
make adr027_p43
```

或：

```text
gcc ... bond/bond_force.c bond/bond_break.c interaction/pc_attach.c \
  driver/driver_adr027_phase43_never_vs_break.c -lm
```

---

## 5. 声明

- **已证明：** NEVER 与 PP 可断可并存、路径分离。  
- **未做：** 改 BR2 默认、产品 coupling 接入、巴西叙事替换。  
- Phase 4 主切片 **4.0–4.3 证据链可收口**（产品接入另令）。

---

*End of Phase 4.3 Contrast.*
