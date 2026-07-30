# Architecture Freeze v0.2

**名称：** Prototype v0.2（Architecture Frozen）  
**日期：** 2026-07-23  
**路径：** `Prototype/docs/FREEZE_v0.2_ARCHITECTURE.md`

---

## 一句话

```
Architecture Freeze v0.2

Generator:
    Global

Identity:
    Continuous Domain Available
        ↓
    Proxy / Free

Interaction:
    PP inactive
    PF active
    FF active

Solver:
    ADR005 unchanged

Verified:
    ADR010
    ADR011
    ADR012

No further architecture modification before BR verification.
```

---

## 冻结内容

| 层 | 冻结为 | 依据 |
|----|--------|------|
| Generator | **Global**（Strip = Legacy Regression only） | ADR010 PASS（L-001） |
| Identity | Continuous Domain Available → Proxy/Free；Host Search = Geometry Query Backend（**不改 classify**） | ADR011 PASS |
| Interaction | PP inactive；PF/FF active；Wall DEM 仅 Free | ADR012 PASS |
| Solver | ADR005 SYNC / Mapping **不变** | ADR005 Accepted |

**禁止在 BR 恢复前再改架构层**（生成器策略、身份规则、相互作用策略、时序）。

---

## Gate G0（进入 BR 前）

**状态：PASS** — 见 `GATE_G0_GeneratorRegression.md`  
结论：Global 仅扩大覆盖；几何质量未相对 Strip 恶化；dup=4 为 L-001。

```
Freeze v0.2 → Gate G0 PASS → BR1-Global (Generator Freeze)
        → ADR014 / BR1.5 Contact Loading Framework（Proposed）
        → BR2 → BR3 → Rolling Cutter
```

BR1(Wall) = Legacy；不再为主路径调 Wall 参数。

---

## 已验证闭环

```
ADR010 Continuous Domain
        │
        ▼
ADR011 Identity
        │
        ▼
ADR012 Interaction
        │
        ▼
ADR005 Solver
```

| ADR | 验证产物 | 状态 |
|-----|----------|------|
| ADR010 | Global Sphere Audit | PASS（Accepted with L-001） |
| ADR011 | Identity Review | PASS（classify 零改动） |
| ADR012 | Interaction Review | PASS（Bond/Solver/SYNC 零改动） |

---

## BR 恢复原则（Single Variable）

恢复顺序：

```
BR1  Generator Only  → PASS
  ↓
BR2  Generator Only  → PASS
  ↓
BR3  Generator Only  → PASS
```

每个 Benchmark **唯一允许的变化**：

```
Generator: Strip → Global
```

以下全部冻结：Identity / Bond / SYNC / Wall / dt / packing / kn。

对比：

```
BR*_Strip (legacy)  vs  BR*_Global
```

只回答：**Global Generator 是否改变已有 Benchmark 结论。**

### Benchmark 报告抬头（统一）

```
Frozen:
  Generator = Global
  Identity = Frozen
  Interaction = Frozen
  Solver = Frozen
  Architecture = Freeze v0.2
```

异常时先排除 **Architecture Drift**。

---

## L-001

**Deferred。** 非 Global 引入；不阻塞 Freeze v0.2 与 BR 恢复。  
BR 全部恢复后再进入 RN / Bugfix。

---

## Prototype v0.2 特征

- Global Sphere Generator 已建立并验证
- Identity 架构与实现一致
- Interaction Policy 与实现一致
- Solver 未漂移
- Benchmark（BR1→BR3）进入「只验证 Generator 替换」的恢复阶段

相关：`FREEZE_GENERATOR_IDENTITY.md`、`ADR_INDEX.md`、`Result/SPHERE_VTK_AUDIT/`。
