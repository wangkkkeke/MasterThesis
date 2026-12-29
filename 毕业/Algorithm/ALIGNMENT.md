# 工作区对齐声明（Canonical Alignment）

**日期：** 2026-07-13  
**状态：** Active  

完整说明与术语表见（须与本文保持同步）：

`毕业/MasterThesis/00_Project/Canonical_Alignment.md`

---

## 本仓库角色

**Canonical 实现与算法定义所在地。**

- Spec：`AlgorithmSpecification_v1.0.md`  
- Code：`Prototype/`  
- ADR：`ADR002_GlobalSphereEmbedding.md`  
- Release：`RELEASE_Prototype_v0.1.md`  

## 论文侧

规划、WBS、章节大纲在：

`毕业/MasterThesis/`

该处 **不维护第二套求解器源码**。设计文档仅为摘要并链回本仓库。

## 术语（摘要）

Proxy ≡ CONSTRAINED（固结球）；Free ≡ FREE；Bond ≡ BPM 键。

## 相关 ADR

| ADR | 内容 |
|-----|------|
| ADR002 | Global Sphere Embedding / Proxy 运动学 |
| ADR003 | DEM 离散化三方案（A/B/C）；**Decision 暂定 B，可改** |
| ADR004 | 随机 Packing；Radius-based Bond；允许非匹配；阈值需标定 |
| ADR005 | 质量守恒；粒径比需标定；边界裁剪原则 |
| ADR006 | 弹性标定流程；长波/界面验收；装键前近零重叠 |
| ADR007 | Inactive Tet=I1；Generation G1/G2 开放；Transition=验证门闩 |

## Prototype Phase status

| Phase | Status | Note |
|-------|--------|------|
| **Phase-1 Solver Core** | **Frozen 2026-07-14** | See `Prototype/PHASE1_SOLVER_CORE_FROZEN.md` |
| Phase-2 | G6-1 next | Generator FROZEN；G6 分 G6-1..4；先 Generator→Solver 单步验证 |
