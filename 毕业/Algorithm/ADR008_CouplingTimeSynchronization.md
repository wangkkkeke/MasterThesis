# ADR008 — Coupling Time Synchronization (Proxy↔FEM)

**类型：** Architecture Decision Record  
**状态：** Accepted（设计冻结；正式默认路径切换待实现开关验证后）  
**日期：** 2026-07-22  
**Canonical：** `毕业/Algorithm/ADR008_CouplingTimeSynchronization.md`  
**Prototype 镜像名：** `Prototype/docs/ADR005_CouplingTimeSynchronization.md`  
（注：Algorithm 根目录 `ADR005` 已用于 Mass/Size/Clip，故全局序号为 **ADR008**。）

**证据：** RN011-A…K（尤其 J1/J3/K0/K1）  
**关联规范：** `Prototype/CouplingAlgorithm_v2.md`

**写作红线：** 本 ADR **不冻结** kn、阻尼、dt、bond strength 等标定数值。

---

## Context

显式 FEM–DEM 共生耦合中，Proxy 仅作 FEM 运动场采样点：

\[
x_p=\sum_i N_i x_i,\quad v_p=\sum_i N_i v_i,\quad F_i=N_i F_p
\]

同构型功率恒等式（RN011-J1 已证）：

\[
\boxed{P_{\mathrm{proxy}}=P_{\mathrm{map}}}
\]

（同号相等，非反号。）

旧主循环将 Bond 力 \(F^n\) 映射后，在 **下一步** `fem_step` 才消费，导致功变为 \(F^n\cdot v^{n+1}\)，在最小模型（J3）与 BR1 上均产生人工能量。

RN011-K：

| 分支 | 格式 | J3 结果 |
|------|------|---------|
| K0 | lag：`F^n → FEM(n+1)` | max E ~ 5e7（爆炸） |
| K1 | sync：`F^n → FEM(n)` | max E ~ 3e-3（有界） |

---

## Decision

**采用同步时间层耦合力消费（Sync Coupling）。**

原则：

> Proxy 产生的耦合反力必须在 **同一时间层** 进入 FEM 显式动力更新。

拒绝（作为默认）：

- 将 `force_mapping` 的结果仅留给下一步 `fem_step` 消费（Lag Coupling）。

允许：

- 以编译/运行开关保留 Lag 路径作回归对照（默认最终切到 Sync，见实现阶段）。

---

## Consequences

| 正面 | 负面 / 后续工作 |
|------|-----------------|
| 消除 J3 最小耦合造能 | 正式 driver 主循环需改序 |
| 与功率恒等式 \(P_p=P_m\) 一致 | BR1 / 梁算例需重跑门禁 |
| 可写进方法章为时间同步策略 | Wall Contact 施加点须与 Sync 同层装配 |

**非本 ADR 范围：** Wall 刚度、Boundary Completion、Packing、裂纹准则。

---

## Implementation Gate（尚未在本 ADR 内执行切换）

1. 文档冻结：`CouplingAlgorithm_v2.md`  
2. API：`coupling_step()` + `COUPLING_TIME_LAG` / `COUPLING_TIME_SYNC`  
3. 验证顺序：J3 → Cantilever → BR1  
4. 全部 PASS 后，将默认 mode 设为 Sync，Lag 仅作诊断

---

## References

- `Prototype/RN011_K_report.md`
- `Prototype/RN-011_ENERGY_AUDIT.md`（Phase J/K）
- `Prototype/CouplingAlgorithm_v2.md`
