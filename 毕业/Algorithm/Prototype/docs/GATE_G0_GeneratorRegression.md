# Gate G0 — Generator Regression Check

**类型：** Pre-BR Gate（非 ADR；不改架构）  
**日期：** 2026-07-23  
**状态：** **PASS**  
**前置：** Prototype Architecture Freeze v0.2  
**路径：** `Prototype/docs/GATE_G0_GeneratorRegression.md`

---

## 问题（唯一）

> Global Generator 是否**仅改变球的覆盖范围**，而**没有改变已有球的几何质量**？

不回答力学、Identity 语义、Bond 政策（已由 ADR010–012 覆盖）。

---

## 数据来源（未重跑）

已有 audit，整理结论：

- `Result/SPHERE_VTK_AUDIT/strip_snapshot/audit_summary.txt`
- `Result/SPHERE_VTK_AUDIT/global_audit/audit_summary.txt`
- `Result/SPHERE_VTK_AUDIT/compare_strip_vs_global.txt`

---

## 指标对照

| 检查项 | Strip | Global | 期望 | 判定 |
|--------|-------|--------|------|------|
| nominal spacing | 5.000e-3 | 5.000e-3 | 一致 | PASS |
| spacing / nn mean | 4.395e-3 | 4.379e-3 | 基本一致（Δ≈0.4%） | PASS |
| nn max | 5.000e-3 | 5.000e-3 | 一致 | PASS |
| nn min | 1.970e-4 | 1.970e-4 | 一致（L-001） | PASS（遗留同因） |
| connected components | 1 | 1 | 不变 | PASS |
| duplicate pairs (&lt;0.1 sp) | 4 | 4 | 不新增 | PASS |
| bbox_x | ±20 mm | ±45 mm | **唯一预期变化** | PASS |
| bbox_y | ±47.5 mm | ±47.5 mm | 一致 | PASS |

说明：本 audit 未单独输出 spacing std；以 **nn_mean / nn_max** 作为几何质量代理。Strip/Global 的 nn 统计同量级且无 Global 独有恶化。

---

## 结论

**Gate G0：PASS**

- 覆盖范围扩大（bbox）= 唯一预期几何变化。  
- 连通性、近邻距离质量、重复对数不因 Global 变差。  
- `dup_pairs=4` = **L-001 Legacy**，非 Global 新增。

因此：后续若 BR1-Global 异常，**不应先怀疑「Global 破坏了球云几何质量」**；应在 Freeze v0.2 下归因于 **Generator 覆盖域变化导致的力学/拓扑规模效应**（或其它未冻变量误改）。

---

## 下一步：BR1-Global（尚未开工）

**唯一允许变化：**

```
Generator: Strip → Global
```

**冻结：** Identity / Interaction / Solver / Material / dt / kn·kt / Packing / Mapping / Boundary。

**额外记录（Geometry Equivalence，不作硬失败）：** Sphere 总数、Proxy/Free、Bond 密度、是否单连通。

流程：

```
Freeze v0.2 → Gate G0 PASS → BR1-Global → BR2-Global → BR3-Global
```
