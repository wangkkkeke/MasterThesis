# ADR010 Verification — Continuous Domain Migration

**日期：** 2026-07-23  
**判定：** **PASS（Accepted with inherited legacy issue L-001）**  
**入口：** `proto_sphere_vtk_audit.exe strip|global`  
**范围：** 仅 ADR010；Host / classify / Bond / Solver / BR **未修改**

---

## Architecture Baseline Tag（冻结）

```
Architecture Baseline
ADR010 PASS
Generator = Global
Identity = Legacy
Interaction = Legacy
Solver = Legacy
Legacy Issue = L-001 (Deferred)
```

后续 BR 应以 **Global Generator Baseline** 为起点（Strip 仅作对照 / 回滚）。

---

## 验收表

| 验收项 | 结果 | 判定 |
|--------|------|------|
| Sphere 覆盖整盘 | bbox_x ±45 mm（Rd=50 mm） | PASS |
| Strip/Global 可切换 | `gen_strip` Legacy + `gen_global` | PASS |
| Host/Search 未修改 | 未动 | PASS |
| classify 未修改 | 未动 | PASS |
| Bond 未修改 | 未动 | PASS |
| Solver 未修改 | 未动 | PASS |
| BR 未修改 | 未动 | PASS |
| Free 数不变 | 105 → 105 | PASS（Identity 未偷改） |
| Host hit 上升 | 80 → 226 | PASS（预期） |
| Host miss 不变 | 105 → 105 | PASS（预期） |
| 单连通 | comps=1 | PASS |
| nn_mean 稳定 | ~4.4e-3 | PASS |
| dup_pairs=4 | Strip 与 Global 同 | **L-001 Deferred** |

---

## 产物路径

```
Result/SPHERE_VTK_AUDIT/
├── strip_snapshot/     # Phase 0
├── global_audit/       # Phase 1
├── compare_strip_vs_global.txt
└── ADR010_VERIFICATION.md   # 本文件
```

---

## 下一阶段入口条件

ADR010 已 PASS → 可进入 **ADR011 Identity 审查**（建议：先不改代码，只验证「连续体可用 → Proxy」是否已天然成立）。
