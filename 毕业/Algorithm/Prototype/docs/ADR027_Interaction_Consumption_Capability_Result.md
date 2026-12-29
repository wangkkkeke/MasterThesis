# ADR027 — Interaction Consumption Capability

**状态：** **Interaction Consumption Capability PASS（非产品能力）**（2026-08-13）  
**证据等级：** 表 → Law 消费（高于 Topology Builder；**低于** coupling / BR2 产品路径）  
**红线：** 未改 coupling_step · 未接 BR2 · 未改 `gap_tol` · `proto_pp_contact_consume_table` **默认 OFF**

**前置：** Topology Builder Capability PASS  
**产物：** `Result/ADR027_Interaction_Consumption/`  
**驱动：** `driver/driver_adr027_interaction_consumption.c`  
**运行：** `tools/run_interaction_consumption.ps1` · `make adr027_interaction_consumption`

---

## 0. 一句话

> ContactTable / BondTable 可被各自 Law 正确消费；Contact-only / Bond-only / Contact+Bond 语义独立；表行 active 状态控制力是否施加。

**不得声称：** packing 已解决 · BR2 已用新 Builder · State 断键回填已闭环 · coupling 已挂接。

---

## 1. 实现要点（opt-in）

| 项 | 行为 |
|----|------|
| `proto_pp_contact_consume_table=0`（默认） | 仍走 O(N²) `pp_contact_compute_force`（产品不变） |
| `=1` | Law 走 `pp_contact_compute_force_from_table`（只扫 ACTIVE `pp_contact_*`） |
| Bond | 仍读 `bond_*`（既有 BondTable 消费） |

---

## 2. 硬门

| Gate | 内容 | 结果 |
|------|------|------|
| G0 | consume_table 默认 OFF | PASS |
| C1 | Contact-only：表驱动 overlap 力号量正确 | PASS |
| C2 | Contact INACTIVE → 无力 | PASS |
| C3 | 空 ContactTable → 无力 | PASS |
| B1 | Bond-led：BondTable 拉伸力正确 | PASS |
| B2 | Bond BROKEN → 无力 | PASS |
| CB1 | Contact+Bond 力相加 | PASS |
| CB2 | Bond 断、Contact 活 → 仅接触力 | PASS |
| CB3 | Contact 关、Bond 活 → 仅键力 | PASS |
| CB4 | CONTACT_ONLY 忽略 Bond | PASS |
| CB5 | BOND_LED 忽略 Contact | PASS |

**overall：PASS**

---

## 3. 分层状态（更新）

| 层 | 状态 |
|----|------|
| CAP-N′ 几何邻接 | Capability PASS |
| Contact / Bond Builder | Capability PASS |
| C/B 拓扑分叉 | Capability PASS |
| **PP Contact force 消费 ContactTable** | **Capability PASS（opt-in）** |
| Bond force 消费 BondTable | Capability PASS（既有） |
| PP State / break→contact | **未做** |
| coupling 接入 | **未做** |
| BR2 产品路径 | **未做** |

---

## 4. 证据链位置

```text
Topology Builder PASS
        ↓
Interaction Consumption PASS   ← 当前停靠（2026-08-13）
        ↓
（另令 only）PP State / Break→Contact Capability
        ↓
（更后）coupling 接入 → BR2 产品路径
```

**停靠纪律：** 本 PASS **不**授权改 BR2 默认、打开 CAP-N′ 产品开关、改 `gap_tol`、用 Contact Builder 替换 Bond、调 kn/ks、删 Proxy、或宣称随机/致密 packing 已解决。

**State 节点：** 已另开并 PASS — `docs/ADR027_PP_State_Break_Contact_Capability_Result.md`。  
**下一令：** coupling 接入或 BR2 opt-in（另令）。
