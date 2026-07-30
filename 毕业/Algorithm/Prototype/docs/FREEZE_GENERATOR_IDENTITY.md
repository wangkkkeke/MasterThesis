# Freeze Tags — Generator & Identity（2026-07-23）

## Freeze 1 — Generator

**状态：FROZEN**

```
Generator = Global
```

- 后续全部 BR（BR1 / BR2 / BR3 / …）主路径使用 **Global Generator**。
- `gen_strip_spheres` 仅保留为 **Legacy Regression**，不作生产基线。
- 依据：ADR010 PASS（Accepted with L-001）。

## Freeze 2 — Identity

**状态：FROZEN**

```
Identity backend = Legacy Host Tet Search
```

- **不再修改** `sphere_classify` / Host Search，仅为“看起来更架构”。
- 依据：ADR011 PASS（Implementation conforms to Architecture）；Host 仅为 Geometry Query Backend。

## 当前迁移进度

| 层 | 状态 |
|----|------|
| ADR010 Continuous Domain | PASS（L-001 Deferred） |
| ADR011 Identity | PASS（classify 零改动） |
| ADR012 Interaction | PASS（Bond/Wall 零改动） |
| BR1/BR2/BR3 | **暂停进码**；恢复时按 Freeze v0.2：仅 Generator Strip→Global |
