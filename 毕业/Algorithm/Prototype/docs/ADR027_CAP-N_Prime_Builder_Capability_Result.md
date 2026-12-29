# ADR027 — CAP-N′ Builder Capability Verification

**状态：** **Topology Builder Capability PASS（非产品能力）**（2026-08-12）  
**证据等级：** Topology Builder Capability（高于 Contract Scaffold Smoke；**低于** Interaction Consumption / 产品路径）  
**红线遵守：** 未接 Contact force · 未改 coupling · 未接 BR2 · 未改 `gap_tol`

**前置：** Contract Scaffold / Capability Smoke PASS  
**产物：** `Result/ADR027_CAP-Nprime_Builder_Capability/`  
**驱动：** `driver/driver_adr027_cap_nprime_builder_capability.c`  
**运行：** `tools/run_cap_nprime_builder_capability.ps1` · `make adr027_cap_nprime_builder`

---

## 0. 一句话

> 合成几何上证明：`Geometry → CAP-N′ → Candidate → Contact/Bond Builder` 拓扑分叉成立；合法小间隙可进 Candidate 且不必改 legacy `gap_tol`；`n_cand` / `n_contact` / `n_bond` 不再 1:1。

**正式升级名：** **ADR027 — Topology Builder Capability PASS（非产品能力）**

**不得声称：** 随机/致密 packing 已解决 · Contact 力已接入 · BR2 已用新 Builder · Law/动力学闭环。

---

## 0.1 分层能力状态（冻结）

| 层 | 状态 |
|----|------|
| CAP-N′ 几何邻接 | **Capability PASS** |
| Contact Builder | **Capability PASS** |
| Bond Builder | **Capability PASS** |
| C/B 拓扑分叉 | **Capability PASS** |
| PP Contact force 消费 ContactTable | **未做** |
| PP State / break→contact | **未做** |
| coupling 接入 | **未做** |
| BR2 产品路径 | **未做** |

**架构结论（可写）：** 问题不是「RSA 天生不能建键」，而是旧 Neighbor→Bond 单通道契约无法表达宽邻接与独立 C/B 拓扑；该缺口在**拓扑契约层**已被验证可表达。

**下一自然节点（另令）：** Topology Capability PASS → **Interaction Consumption Capability**（表→Law 消费；仍可用双球；不接 BR2）。

---

## 1. 硬门结果

| Gate | 内容 | 结果 |
|------|------|------|
| G1 | TOUCH：legacy=1, geom=1 | PASS |
| G2 | SMALL_GAP：legacy=0, geom=1 | PASS |
| G3 | LARGE_GAP：legacy=0, geom=0 | PASS |
| G4 | Contact-only：n_contact=1, n_bond=0 | PASS |
| G5 | Bond-only：n_contact=0, n_bond=1 | PASS |
| G6 | Contact+Bond：同 pair 双表各 1 行 | PASS |
| G7 | 同 pair 状态独立（Contact/Bond 可分别改） | PASS |
| G8 | 破除 `n_cand==n_bond`（Contact-only；Bond TOUCH@SMALL_GAP→bond=0） | PASS |
| G0 | `gap_tol` 未改；State 默认 NEVER | PASS |

**overall：PASS**

---

## 2. 关键证据

```text
SMALL_GAP  λ=1.003
  legacy Candidate = 0
  geom Candidate   = 1
```

→ CAP-N′ 识别合法小间隙，**无需**放大 `gap_tol`。

Builder 分叉：

```text
同一 Candidate
  → Contact-only  → n_contact=1, n_bond=0
  → Bond-only     → n_contact=0, n_bond=1
  → Contact+Bond  → 同 pair 双行，状态可独立变更
```

---

## 3. 证据升级对照

| 节点 | 证明内容 | 未证明 |
|------|----------|--------|
| Contract Scaffold Smoke | 脚手架/接口存在 | 硬门矩阵 |
| **本节点 Topology Builder Capability** | 拓扑分叉 8 门 | packing 全链路、力、耦合 |
| （未开）产品路径 | — | BR2 / Law / 动力学 |

---

## 4. 下一步（另令）

可选下一层（仍可不接 BR2）：真实 packing 上跑 CAP-N′→Builder 拓扑计数；或接 Contact force 读表。  
**禁止**因本 PASS 宣称 packing 连通性已闭合。
