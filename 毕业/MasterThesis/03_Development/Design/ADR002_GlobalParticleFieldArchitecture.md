# ADR002 — Global Particle Field Architecture（论文侧镜像）

**类型：** Architecture Decision Record  
**状态：** Accepted（2026-07-13）— **镜像**  
**依据：** D010；`00_Project/Canonical_Alignment.md`

---

## Canonical（实现侧，发生冲突时以此为准）

`毕业/Algorithm/ADR002_GlobalSphereEmbedding.md`

该文件四条决策：

1. 全域布球（非仅 DEM 区）  
2. Proxy 不积分，由 Host Tet 插值  
3. Motion Mode 由 Host Tet 区域**继承**（非纯坐标盒子）  
4. Proxy–Free 键自然存在，无界面单元  

---

## 论文侧表述（与上等价）

| 论文用语 | Algorithm |
|----------|-----------|
| CONSTRAINED / 固结球 | MOTION_PROXY |
| FREE / 自由球 | MOTION_FREE |
| 全域颗粒场 | Global Sphere Embedding |
| BPM Bond | Bond |

**废止：** ADR001（非真实 Proxy Point）。固结球是真实 Sphere，仅运动学为约束。

## 相关文档

- `Architecture_Freeze_v1.md`  
- `Constraint_Particle_Generation_Strategy.md`  
- `Prototype/Design/01–06`（摘要 → Algorithm Spec）  
- `Algorithm/AlgorithmSpecification_v1.0.md`  
