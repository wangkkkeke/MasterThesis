# Legacy Issue L-001 — Duplicate Sphere Pairs

**ID：** L-001  
**状态：** Deferred  
**发现日期：** 2026-07-23  
**关联：** ADR010 迁移验证（PASS with inherited legacy issue）

---

## 现象

```
dup_pairs_lt_0.1sp = 4
nn_min ≈ 1.97e-4   (≪ spacing 5e-3)
```

Strip 与 Global **同时**出现，数量相同。

---

## 归因

Inherited from **Strip** pipeline `dem_boundary_complete`，非 `gen_global_spheres()` 引入。

---

## 处置

- **不**记入 ADR010 失败。
- **不**在 ADR010 关闭时强制修复。
- 另开修复任务（若修：只动 boundary_complete / 去重，不动 Identity/Bond/Solver）。
- 禁止将本问题归因于 Global Sphere Generation。

---

## 证据

- `Result/SPHERE_VTK_AUDIT/strip_snapshot/audit_summary.txt`
- `Result/SPHERE_VTK_AUDIT/global_audit/audit_summary.txt`
- `Result/SPHERE_VTK_AUDIT/compare_strip_vs_global.txt`
