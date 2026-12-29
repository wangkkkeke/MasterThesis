# ADR027 — Capability Chain Closed · Product Integration Pending

**状态：** **Capability Chain Closed — Product Integration Pending**（2026-08-13）  
**性质：** 能力层闭环冻结；**不是** BR2 产品物理验收  
**红线：** 不得因本闭环改 BR2 默认、开 CAP-N′ 产品开关、改 `gap_tol`、替换 Proxy、调 kn/ks、宣称 packing/巴西物理已解决  

---

## 0. 一句话

> **P2 → P2.5 → P3 → P4 → P5 → CAP-N′/Builder → Consumption → State 能力验证全部完成；下一阶段才是 Product Integration（另令、另验收）。**

**Capability PASS ≠ Product Physics PASS。**

---

## 1. 已闭环能力链

```text
CAP-N′          几何邻接发现
    ↓
CandidateList
    ↓
Contact Builder / Bond Builder
    ↓
ContactTable / BondTable
    ↓
Interaction Law
    ↓
PP State / Break→Contact
```

对应老师目标（能力层）：

> 任意排列 → 自动识别邻接 → Contact / Bond 可分别或同时建立。

---

## 2. 分层冻结表

| 层 | Capability | 状态 | 产品默认 |
|----|------------|------|----------|
| Neighbor | CAP-N′ | PASS | OFF |
| Builder | Contact/Bond 双 Builder | PASS | Legacy |
| Table | Contact/Bond 独立拓扑 | PASS | Legacy |
| Law | 独立消费两表 | PASS | Bond-led |
| State | Break→Contact policy | PASS | NEVER |
| PC | Projection / Attachment | PASS | 尚未替换 Proxy |
| Coupling | 产品路径接入 | **未做** | 不变 |
| BR2 | 产品路径切换 | **未做** | Proxy |

---

## 3. 研究含义（冻结表述）

**禁止再写：** 「RSA/随机布球不好，所以 Bond 建不出来。」

**应写：** 旧 CAP-N 的严格 `gap_tol` 只适合 legacy Bond-led 拓扑；CAP-N′ 已证明可识别合法小间隙邻接，并通过独立 Contact/Bond Builder 建立不同拓扑。

**未证明（Product Integration 范围）：** DEM 内首裂 · 巴西 P–δ · Hondros · 裂纹演化 · FEM–DEM 反力。

---

## 4. 停靠纪律

1. 能力层契约已冻结；**不得**为迁就 BR2 峰值/裂纹位置反向污染能力契约。  
2. Product Integration = **新验收节点**；须另开执行令。  
3. 原则：**先架构能力，再 BR2 物理。**

---

## 5. 证据索引

| 节点 | 文档 |
|------|------|
| Neighbor/Builder 契约 | `ADR027_CAP-N_Prime_Contact_Bond_Builder_Contract.md` |
| Topology Builder | `ADR027_CAP-N_Prime_Builder_Capability_Result.md` |
| Consumption | `ADR027_Interaction_Consumption_Capability_Result.md` |
| State | `ADR027_PP_State_Break_Contact_Capability_Result.md` |
| Gap 诊断（前置） | `ADR027_PP_Neighbor_Gap_Diag_Result.md` |
| Product Integration Smoke | `ADR027_Product_Integration_Smoke_Result.md`（≠ BR2 Physics） |

*End of Capability Chain Closed freeze.*
