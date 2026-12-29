# ADR003 — DEM Discretization Options（论文侧镜像）

**状态：** Provisional mirror  
**Canonical（完整正文）：** `毕业/Algorithm/ADR003_DEM_Discretization.md`

冲突时以 Algorithm 侧为准。Decision 变更时两边同步改 §Decision，Option 分析保留。

## 摘要

| Option | 含义 | 暂定 |
|--------|------|------|
| A | 全域一 tet 一球 | |
| B | FEM 一 tet 一球 + DEM 局部填充 | **Decision = B** |
| C | 全域颗粒填充 | |

术语：Proxy ≡ CONSTRAINED。详见 Canonical 文全文与 Open Issues。
