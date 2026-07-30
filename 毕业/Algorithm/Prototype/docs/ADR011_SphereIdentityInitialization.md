# ADR011 — Sphere Identity Initialization

**类型：** Architecture Decision Record（Prototype 文档集）  
**状态：** **Accepted**（Prototype v0.1 Architecture Baseline）  
**符合性验证：** **PASS（Implementation conforms to Architecture）**（2026-07-23）  
**日期：** 2026-07-23  
**路径：** `Prototype/docs/ADR011_SphereIdentityInitialization.md`

**依赖：** ADR010 Continuous Domain  
**取代：** ADR009 中关于 Proxy/Free 身份与 `Region→Mode` 的部分  
**索引：** `ADR_INDEX.md`  
**审查记录：** `../Result/SPHERE_VTK_AUDIT/ADR011_identity_review.txt`

---

## 一句话决策

Proxy / Free 的身份由 **Initialization** 根据**连续体可用性**生成；  
Host Search 仅是 Prototype v0.1 判断连续体是否可用的一种实现，**不是架构约束**。

---

## 架构判据（实现无关）

```
Identity Initialization
        │
        ▼
Query Continuous Domain（ADR010）
        │
        ├─ 存在有效连续体支撑  →  Proxy
        │
        └─ 否则                →  Free
```

含义：

- Sphere **不**根据几何坐标标签（“裂纹区”）定身份。
- Sphere **不**把 Region 枚举直接映射为 Mode。
- Host Tet Search、BSP、BVH、SDF、Octree 等均可作为“连续体可用性”查询后端。

---

## Prototype v0.1 实现注记（非架构约束）

Prototype v0.1 采用 **Host Tet Search** 判断连续体是否可用，因此在当前实现中表现为：

```
host ≥ 0  →  Proxy
host <  0  →  Free
```

这属于**实现策略**，而非架构规定“Host 决定身份”。

正式表述：

> Proxy/Free 的身份由 Initialization 根据连续体可用性生成；Prototype v0.1 采用 Host Tet Search 判断连续体是否可用，因此在当前实现中表现为 `host≥0→Proxy`、`host<0→Free`。这属于实现策略，而非架构约束。

在 v0.1 与 ADR010 默认“离散 Zone = 无 tet”组合下，Free 是 **Init 对 Input 空洞的后果**，不是算法在 FEM 区内擅自发明 DEM。

---

## 职责边界

| 本 ADR 负责 | 本 ADR 不负责 |
|-------------|---------------|
| 初始化时生成 `motion_mode` | 运行时 Proxy→Free 演化（见 ADR013 Reserved） |
| 为 Proxy 建立插值关系的前置条件 | Bond/Wall 允许集（见 ADR012） |
| VTK 身份三分量输出约定 | Solver SYNC（见 ADR005） |

### VTK（观测约定）

强制可分输出：`all` / `proxy` / `free`；禁止把 Free-only 图称为“全域 Sphere”。

---

## 明确非目标

- 不在此 ADR 启用断键驱动的身份演化（ADR013）。
- 不规定 PP/PF/FF 激活策略（ADR012）。
- 实现须另行明确下令；本 Accepted 仅冻结身份初始化职责，不自动授权改代码。

---

## 验收门禁（编码后）

1. 文档/日志区分：架构判据（连续体可用性）vs v0.1 Host 实现。
2. 连续体 Zone 内球在 Host 成功时应为 Proxy；无连续体支撑应为 Free。
3. `proxy.vtk` / `free.vtk` / `all.vtk` 可复查身份分布。

---

## 符合性审查结论（2026-07-23）

**判定：PASS（Implementation conforms to Architecture）。**  
**修改 classify：No。**

Global 基线四项检查（见 `ADR011_identity_review.txt`）：

| 检查 | 结果 |
|------|------|
| Proxy 有连续体支撑 | 226/226 PASS |
| Free 无连续体支撑 | 105/105 PASS（全部 Host miss ← Input 空洞） |
| CaseA `host≥0 && Free` | 0 PASS |
| CaseB `host<0 && Proxy` | 0 PASS |

架构映射：Continuous Domain Available → Legacy Host Search（Geometry Query Backend）→ motion_mode。
