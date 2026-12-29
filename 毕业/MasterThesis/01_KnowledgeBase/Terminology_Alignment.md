# 术语对齐表 — Algorithm ↔ MasterThesis

> 权威对齐声明：`00_Project/Canonical_Alignment.md`  
> 实现术语以 `毕业/Algorithm` 为准。

| Algorithm | MasterThesis / Freeze | 中文 | 备注 |
|-----------|----------------------|------|------|
| Sphere | Particle | 球 | 全体真实粒子 |
| MOTION_PROXY | CONSTRAINED | 固结球 / Proxy | 形函数驱动 |
| MOTION_FREE | FREE | 自由球 | DEM 积分 |
| Host Tet | 宿主 Tet | 宿主四面体 | Mapping 一端 |
| tet_region | Region Mask / 分区 | 数值分区 | FEM/DEM 等 |
| Bond | BPM Bond | 键 | 含 Proxy–Free |
| shape function N_i | 形函数插值 | 插值 | Design 04 |
| force mapping | 力回传 | 力回传节点 | |
| Global Sphere Embedding | 全域布球 | 全域生成 | ADR002 |

论文写作推荐：**首次出现写「固结球（Proxy / CONSTRAINED）」**，其后可择一，章内统一。
