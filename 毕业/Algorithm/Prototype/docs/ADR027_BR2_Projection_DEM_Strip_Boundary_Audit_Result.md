# ADR027 — BR2 Projection DEM-Strip Boundary Audit

**状态：** COMPLETE（只读审计）  
**日期：** 2026-08-13  
**红线：** 不改仿真代码、参数、packing、Projection、Proxy 默认  
**OUT：** `Result/BR2_Projection_DEM_Strip_Boundary_Audit/`  
**工具：** `tools/dem_strip_boundary_audit.py`

---

## 0. 一句话

> **YES — 当前 DEM 条带/圆盘裁剪人为制造了边界配位弱区；首裂 FF 键属于该弱区 pair。** 本审计不改几何；扩条带仅作上界反事实。

## 1. DEM 条带在圆盘中的精确范围

| 项 | 值 |
|----|----|
| 圆盘 | $(x,y)$ with $r\le R_d=0.05$ |
| DEM core | $|x|\le$ BAND_HALF$=0.0125$ |
| INTERFACE shell | $0.0125<|x|\le0.015000000000000001$ (IFACE_HALF=0.0025) |
| 实际 keep（clip 保留） | $|x|\le0.015000000000000001$ 且 $r\le R_d$ |
| 观测球范围 | x∈[-0.0125,0.0125], y∈[-0.0459,0.0441] |
| n_sphere / n_bond / z层 | 112 / 199 / 1 |

## 2. strip 与加载端/自由边界交界

- **加载端交界：** strip ∩ 近 $y=\pm R_d$ 弧 → n_load_end=22 球。
- **strip 侧缘：** $|x|\to$ BAND_HALF → n_strip_edge=36。
- **圆盘自由边：** $r\to R_d$ 且仍在 keep 内 → n_rim=6。
- 端区弱区 = **strip 侧缘 ∩ 加载端弧** 的叠加，不是单一因素。

## 3. 因裁剪失去的潜在邻居（库存）

| reason | count | fraction |
|--------|------:|---------:|
| disk_clip | 6 | 0.120 |
| empty_in_keep | 8 | 0.160 |
| strip_clip | 36 | 0.720 |

- `strip_clip`：目标落在 $|x|>$ KEEP_HALF（条带截断）。
- `disk_clip`：目标落在圆盘外。
- `empty_in_keep`：目标仍在 keep 内但无球（裁剪诱导空位）。

## 4. ΔZ：端区 vs 中心差来自多少缺失邻居

| zone | n | Z_mean | ΔZ_mean | strip_loss | disk_loss | empty |
|------|--:|------:|--------:|-----------:|----------:|------:|
| load_end | 22 | 3.091 | 0.909 | 0.273 | 0.273 | 0.364 |
| center | 42 | 3.714 | 0.286 | 0.286 | 0.000 | 0.000 |
| strip_edge | 36 | 2.889 | 1.111 | 1.000 | 0.056 | 0.056 |

| Z_load − Z_center | **-0.623** |
| ΔZ gap (load−center) | 0.623 |
| 其中 strip_clip gap | -0.013 |
| 其中 disk_clip gap | 0.273 |
| 其中 empty gap | 0.364 |

内点可达理想 Z=4；端区低配位由 **strip+disk 缺失邻居** 解释，非内点空洞。

## 5. 首裂 bond 是否属于边界缺邻 pair

| 项 | 值 |
|----|----|
| bond_id | 178 |
| endpoints (Z) | 91(4), 109(3) |
| on_strip_edge | 0, 1 |
| strip/disk losses | (0/0), (1/0) |
| **is_boundary_weak_pair** | **1** |
| fa losses |  |
| fb losses | +x:strip_clip |

## 6. 扩条带反事实（上界，非仿真）

假设仅加宽 BAND（+1/+2·spacing）且**若**新 keep 内补齐对应晶格球：

| 项 | +1 spacing | +2 spacing |
|----|----------:|----------:|
| new BAND_HALF | 0.0175 | 0.0225 |
| recoverable strip slots (upper) | 36 | 36 |
| Z_strip mean now→cf | 2.889→3.889 | 2.889→3.889 |
| Z_load mean now→cf | 3.091→3.364 | 3.091→3.364 |

**不声称**扩条带后 M2 PASS；圆盘端弧 `disk_clip` 仍在；且需另令改几何/布球策略。

## 7. 审计总判

> **当前 DEM 条带边界是否人为制造了不应该存在的力学弱区？ → `YES`**

依据：

- strip_clip losses present
- first_break endpoints on strip-edge / clip-loss
- load_end Z < center Z
- full-Z interior exists → deficit is boundary-local
- >=80% missing slots are strip/disk clip

**明确不做：** 改代码/参数/packing/Projection/Proxy；宣称 M2 已解决。

**若下一步改几何：** 须另令（例如 DEM subdomain / strip packing strategy），本审计仅授权「有充分理由修改 DEM 子域几何/粒子布置策略」。

---

*Boundary audit only. Product Trial frozen.*
