# ADR027 Phase 4.2 — Strip Far-FEM + Multi-Attach Smoke

**状态：** **PASS — Multi-Attach Capability Smoke**（2026-08-10）  
**前置：** P4.0 CLOSED · P4.1 PASS  
**驱动：** `driver/driver_adr027_phase42_multi_attach.c`  
**API 增补：** `pc_attach_project_nearest`（`interaction/pc_attach.c`）  
**输出：** `Result/ADR027_Phase4.2/`

---

## 0. 范围

| 在范围内 | 不在范围 |
|----------|----------|
| 合成条带：远场 FEM 面无球 + 多球多附着 | BR2 / `disk_br15.msh` / 改产品默认 |
| nearest-face Projection 冒烟 | `coupling_step` 默认接入 |
| Mapping / NEVER / 力闭合 / VTK | 宣称条带物理验收通过 |

**叙事对应老师：「远场 FEM 无球；界面球附着到面」。**  
本阶段是**能力冒烟**，不是巴西全案。

---

## 1. 几何

```text
FEM strip face: z=0, grid NX=4 × NY=2 → 15 nodes, 16 triangles
DEM spheres:    6 FREE balls at z=Z_GAP>0 above spread face centroids
Far field:      no sphere with z<=0 (FEM plane empty of spheres)
bond_num:       0  (pc_attach_* only)
```

---

## 2. 门禁

| Gate | 结果 |
|------|------|
| FarFEM_no_sphere_in_plane | **PASS** |
| Multi_attach_build (6/6, unique faces≥4) | **PASS**（6 unique） |
| Mapping_all_B | **PASS** |
| Attachment_forces | **PASS** |
| NEVER_no_bond_break | **PASS** |
| Force_closure | **PASS**（residual ~1e-13） |
| **Overall** | **PASS** |

---

## 3. VTK

`Result/ADR027_Phase4.2/vtk/frame_*.vtk`（24 帧）

| cell_role | 含义 |
|-----------|------|
| 1 | FEM strip 三角面 |
| 2 | 球 |
| 3 | 锚点 B |
| 4 | 附着线 A–B |

---

## 4. 构建

```text
make adr027_p42
# 或
gcc -std=c99 -Wall -Wextra -O0 -g -Iinclude -o tools/adr027_phase42.exe \
  mesh/proto_soa.c mesh/proto_memory.c mesh/proto_init.c \
  interaction/pc_attach.c \
  driver/driver_adr027_phase42_multi_attach.c -lm
```

---

## 5. 声明

- **已证明：** 多附着 + 远场无球叙事在合成条带上可冒烟；nearest Projection 可用。  
- **未证明：** 真实 BR2 网格、加载曲线、与 Proxy 对照、产品默认切换。  
- **P4.0 契约仍 CLOSED**；本阶段不回改契约边界。

---

## 6. 下一可选令

> 执行 Phase **4.3**（可选）：界面 NEVER vs 域内 PP 可断对照钩。

---

*End of Phase 4.2 Smoke.*
