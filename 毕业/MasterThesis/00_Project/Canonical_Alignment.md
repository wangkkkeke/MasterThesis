> **[历史已替代]** 本文件为旧版工作区对齐声明，已不再作为现行论文写作规范；现行唯一结构依据见 `00_Project/开题工作/论文总体框架_v2.md`。

# 工作区对齐声明（Canonical Alignment）

**日期：** 2026-07-13（能力表刷新 2026-09-06）  
**状态：** Historical（已替代）  

---

## 一套真相、两处职责

| 仓库/目录 | 职责 | 是否实现源码 |
|-----------|------|----------------|
| `毕业/Algorithm/` | **算法定义 + Prototype 源码 + 验证报告** | **是（Canonical）** |
| `毕业/MasterThesis/` | **论文规划、WBS、理论索引、设计摘要** | 否（不另起第二套求解器） |

## Canonical 指针

| 内容 | 权威路径 |
|------|----------|
| 算法定义 | `毕业/Algorithm/AlgorithmSpecification_v1.0.md` |
| 概念管线 | `毕业/Algorithm/CONCEPT_MODEL_AutomaticSymbioticTopology.md` |
| 实现侧 ADR | `ADR002` … `ADR007`（见 `Algorithm/ALIGNMENT.md` 表） |
| 源码 | `毕业/Algorithm/Prototype/` |
| 发布冻结 | `毕业/Algorithm/RELEASE_Prototype_v0.1.md` |
| 研究迁移决策 | `毕业/MasterThesis/08_AIWorkspace/Decisions/决策记录.md` → **D010** |
| 论文架构摘要 | `毕业/MasterThesis/03_Development/Design/Architecture_Freeze_v1.md` |
| 术语对照 | 本文 §术语表；亦见 `MasterThesis/.../Terminology_Alignment.md` |

## 规则

1. **改算法/代码：** 只在 `Algorithm` 改；再回头更新 MasterThesis 摘要链接与论文表述。  
2. **改论文结构/WBS：** 在 `MasterThesis` 改；不得在 MasterThesis 新建平行 C 原型。  
3. **ADR 冲突时：** 以实现仓库 `Algorithm/ADR002_*.md` 的四条决策为准；MasterThesis ADR002 为论文侧镜像并互链。  
4. **不物理合并目录**，除非另有决策。

## 术语表（必须统一）

| Algorithm（实现） | MasterThesis（论文/Freeze） | 含义 |
|-------------------|------------------------------|------|
| Sphere | Particle / 球 | 真实 DEM 球 |
| MOTION_PROXY / Proxy | CONSTRAINED / 固结球 | FEM 形函数驱动，不独立积分 |
| MOTION_FREE / Free | FREE / 自由球 | DEM 积分 |
| Host Tet | 宿主四面体 | point-in-tet 归属 |
| tet_region 继承 | 区域分类 / Region Mask | 角色由宿主 Tet 区域继承 |
| Bond | BPM Bond / 键 | 球–球相互作用 |
| Mapping / N₁–N₄ | Constraint Mapping | 插值与力回传 |
| inactive（开裂区 Tet） | inactive Tet | 不参与 FEM |

**禁止混用且不释义：** 同一段落不要只写 Proxy 或只写 CONSTRAINED 而不标明等价。

## 能力对照（Prototype · 2026-09-06）

| 能力 | Algorithm | MasterThesis |
|------|-----------|--------------|
| 自动共生拓扑（Case01–03） | Verified | Phase 0 |
| Pure FEM 悬臂 vs Abaqus | **PASS**（含大位移） | §4.2 可写 |
| 拉伸杆共生 / 方法验证 | 有结果包装 | §4.3 可写 |
| BPM 断裂 / Crack VTK | 可用 | §3.4 / §5 |
| 策略 A 巴西 A1–A8 | **PASS** | 方法并列 |
| 策略 B 条带 + S5≤20% | 条带有；S5 另线收尾 | §5.2 主叙事 |
| Mode-I / 效能 R1 | 未做 | §5.3 / §5.4 |

缺口总表：`00_Project/GapChecklist_2026-09-06.md`。

---

镜像副本：`毕业/Algorithm/ALIGNMENT.md`（内容应保持一致）。
