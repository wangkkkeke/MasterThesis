# ADR027 — PP State / Break→Contact Capability

**状态：** **PP State / Break→Contact Capability PASS（非产品能力）**（2026-08-13）  
**证据等级：** Law/State 层（Neighbor/Builder 解耦）；**低于** coupling / BR2  
**红线：** 未接 BR2 · 未改 coupling · 未改 `gap_tol` · 默认 `PP_STATE_CONTACT_NEVER`（产品 no-op）

**前置：** Interaction Consumption Capability PASS  
**产物：** `Result/ADR027_PP_State_Break_Contact/`  
**驱动：** `driver/driver_adr027_pp_state_break_contact.c`  
**运行：** `tools/run_pp_state_break_contact.ps1` · `make adr027_pp_state`

---

## 0. 一句话

> `Bond ACTIVE→BROKEN` 后，Contact 按 `PP_STATE_POLICY_*` 接管；状态迁移不重跑 Neighbor/Builder；默认 NEVER 不改变产品 Bond-led。

**不得声称：** BR2 已用新 State · packing 已解决 · coupling 已挂接。

---

## 1. 机制

| 项 | 行为 |
|----|------|
| 挂点 | `bond_check_break` 标 BROKEN 后调 `pp_state_on_bond_break` |
| `NEVER`（默认） | 不改 ContactTable |
| `ON_BREAK_ENABLE` | 已有 Contact 行 → ACTIVE；无行则不创建 |
| `ON_BREAK_CREATE` | 无行则补建 ACTIVE；有行则 ENABLE |
| `ALWAYS_OVERLAP` | 不改表（力路径另议） |

---

## 2. 硬门

| Gate | 内容 | 结果 |
|------|------|------|
| S0 | 默认 NEVER | PASS |
| S1 | NEVER：断后 Contact 不变 | PASS |
| S2 | ENABLE：INACTIVE→ACTIVE | PASS |
| S3 | CREATE：无行→新建 | PASS |
| S4 | ENABLE 无行：不创建 | PASS |
| S5 | ALWAYS_OVERLAP：不改表 | PASS |
| S6 | ENABLE 后 overlap：表驱动接触力 | PASS |
| S7 | NEVER 后 overlap：无力 | PASS |
| S8 | BROKEN 吸收态；bond_num 不重建 | PASS |

**overall：PASS**

---

## 3. 能力链（更新）

```text
CAP-N′ → Builder → Table → Law → State  ← 本节点闭合（能力层）
                              ↓
                    coupling / BR2（未开）
```

| 层 | 状态 |
|----|------|
| CAP-N′ / C·B Builder / Consumption | Capability PASS |
| **PP State / break→contact** | **Capability PASS（默认 NEVER）** |
| coupling 接入 | **未做** |
| BR2 产品路径 | **未做** |

**停靠：** 完整能力链 Neighbor→Builder→Table→Law→State 已闭合；**下一令另开** coupling 或 BR2 opt-in，勿默认宣称产品完成。
