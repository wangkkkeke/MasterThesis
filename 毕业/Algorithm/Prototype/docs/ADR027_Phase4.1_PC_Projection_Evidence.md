# ADR027 Phase 4.1 — Single Particle–Face Evidence

**状态：** **PASS — Minimal Projection Attachment Evidence**（2026-08-10）  
**契约：** `docs/ADR027_Phase4.0_PC_Projection_Data_Contract.md`（CLOSED）  
**实现：** `interaction/pc_attach.c` + `include/pc_projection_attach.h`  
**驱动：** `driver/driver_adr027_phase41_pc_attach.c`  
**输出：** `Result/ADR027_Phase4.1/`

---

## 0. 范围

| 在范围内 | 不在范围 |
|----------|----------|
| 独立 1 球 + 1 三角面 | BR2 / 巴西默认界面 |
| Projection / Mapping / Attachment / NEVER | 改 Bond-led / Proxy 默认 |
| 双侧力闭合 | `coupling_step` 产品接入 |
| VTK 帧序列 | 宣称嵌入已修复 / 参数最优 |

**未改：** `proto_pp_interaction_law` 默认、Proxy 路径、`bond_*` 存储。

---

## 1. 几何

```text
FEM triangle: (0,0,0)–(1,0,0)–(0,1,0)
Sphere A:     near centroid, z=0.20
Anchor B:     material point with frozen w[3]
```

存储：`pc_attach_*` SoA（**非** `bond_*`）。

---

## 2. 门禁结果

| Gate | 判据 | 结果 |
|------|------|------|
| Projection | 合法 `w[3]`≈(1/3,1/3,1/3)，sum=1 | **PASS** |
| Mapping | 面平移后 B 同移，`w` 不变 | **PASS** |
| Attachment | A–B 拉伸产生界面力 | **PASS** |
| NEVER | `fail_mode=NEVER`，`bond_num=0`，未走 `bond_check_break`，`valid=1` | **PASS** |
| Force closure | `F_sphere + Σ F_node ≈ 0` | **PASS**（residual ~1e-13） |

详见 `Result/ADR027_Phase4.1/report/gates.csv`、`metrics.csv`。

---

## 3. VTK

路径：`Result/ADR027_Phase4.1/vtk/frame_*.vtk`（40 帧）

| cell_role | 含义 |
|-----------|------|
| 1 | FEM 三角面 |
| 2 | 球心 |
| 3 | 锚点 B |
| 4 | 附着线 A–B |

ParaView：打开 `frame_*.vtk`；可用 Glyph 按 `radius` 显示球；球点上有 `force` 向量。

---

## 4. 构建与复跑

```text
gcc -std=c99 -Wall -Wextra -O0 -g -Iinclude -o tools/adr027_phase41.exe \
  mesh/proto_soa.c mesh/proto_memory.c mesh/proto_init.c \
  interaction/pc_attach.c \
  driver/driver_adr027_phase41_pc_attach.c -lm
./tools/adr027_phase41.exe
```

或：`make adr027_p41`（若已加入 Makefile 目标）。

---

## 5. 声明边界

- **已证明：** 投影附着最小闭环（几何→映射→弹簧→NEVER→力闭合）+ VTK。  
- **未证明：** 多面搜索鲁棒性、产品算例、与 Proxy 对照、断裂共存叙事。  
- **不可断** = Interface Attachment Policy `NEVER`，**不是** `bond_ft=∞`。

---

## 6. 下一执行令（可选）

> 执行 Phase **4.2**：条带远场无球 + 多附着冒烟（仍不改默认 BR2 产品路径，除非另令）。

---

*End of Phase 4.1 Evidence.*
