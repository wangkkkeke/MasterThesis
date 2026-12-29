# ADR027 Phase 3 — PP Interaction Law

**状态：** **Accepted — PP Interaction Law Capability PASS, Legacy Physics Preserved**（2026-08-08）  
**范围：** 运行时 PP Law 可切换：Bond-led（默认）/ Contact-only / Contact+Bond  
**禁止过度声明：** 嵌入已修复 · BPM/强度已标定 · Projection 已做  

**关系（相对 P2/P2.5）：**  
在已解耦的 Neighbor→Builder 拓扑上增加 **PP Interaction Law 能力矩阵**，**不是**替换原 Bond。

---

## 0. 目标

> 在**不改变默认 Bond-led 力学路径**的前提下，建立 PP Interaction Law 能力位，使 Contact / Bond / Contact+Bond **可配置**，且与 Phase 2 拓扑（Candidate→Builder）解耦。

---

## 1. Law 定义

| `proto_pp_interaction_law` | 行为 |
|----------------------------|------|
| `PP_LAW_BOND_LED` **(0, 默认)** | 仅 bond force / emit — **与 Phase3 前等价** |
| `PP_LAW_CONTACT_ONLY` (1) | 仅软重叠排斥 |
| `PP_LAW_CONTACT_PLUS_BOND` (2) | Bond + Contact 相加 |

对应老师「有接触 / 有粘结」：

| Law | 概念 |
|-----|------|
| Contact-only | 几何接触传力，无粘结 |
| Bond-led | 键传力，断裂由 Bond |
| Contact+Bond | 两层可同时存在（PP-C + PP-B） |

---

## 2. 核心架构变化

```text
之前: Candidate → Builder → Bond Force  (单一 PP-Bond-led)

现在: Candidate → Builder → PP Interaction Law
                              ├── BOND_LED
                              ├── CONTACT_ONLY
                              └── CONTACT_PLUS_BOND
```

**Law switch 证据含义：** 同 geometry / pair，改 Law → 不同力路径  
→ Interaction Law 已从几何邻接中独立（双球表力号量差异仅证此，非本构优劣）。

---

## 3. 双球证据（非标定）

| Law | fx0 |
|-----|----:|
| Bond-led | +50 |
| Contact-only | −1000 |
| Contact+Bond | −1300 |

`Result/ADR027_Phase3/report/` · gates overall **PASS**

---

## 4. 明确未完成

| 不可写 | 说明 |
|--------|------|
| 嵌入已解决 | 仅具备接触排斥能力；缺动力/history/刚度/步长/加载速度 |
| 参数已标定 | 能力验证 only |
| Projection | CAP-PC-J → **Phase 4** |

---

## 5. CAP 状态（截至本阶段 Accepted）

| CAP | 状态 |
|-----|------|
| CAP-G | Phase 2.5 PASS |
| CAP-N / CAP-Bld | PASS |
| CAP-PP-B | 已有 |
| CAP-PP-C / C+B | **Phase 3 Accepted** |
| CAP-PC-P Proxy | 已有 |
| CAP-PC-J Projection | **未做**（计划见 Phase 4 文） |

---

## 6. 路线

```text
P1 → P2 → P2.5 → P3 Accepted ✅
                    ↓
              Phase 4 PC Projection（计划）
```

**本阶段冻结，不继续扩展 Phase 3 代码。**

实现摘要见仓库：`coupling_step` → `pp_apply_interaction_law`；默认 `PP_LAW_BOND_LED`。

---

*End of Phase 3 Accepted.*
