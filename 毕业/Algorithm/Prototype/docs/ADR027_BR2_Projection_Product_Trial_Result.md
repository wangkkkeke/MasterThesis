# ADR027 — BR2 Projection Product Trial

**状态：** **Product Trial PASS**（2026-08-13）  
**证据等级：** Projection 主路径 + CAP-N′ 产品链 + DEM 内首裂  
**≠** BR2 Physics Acceptance（M2/M3 **NOT_JUDGED**）  
**红线：** 未调 kn/ks/`gap_tol`/ramp · 未改 Proxy 默认 · 未宣称 RSA packing 已解决

**驱动：** `driver/driver_br2_projection_product_trial.c`  
**OUT：** `Result/BR2_Projection_Product_Trial/`  
**运行：** `tools/run_br2_proj_product_trial.ps1` · `make br2_proj_product_trial`

---

## 0. 一句话

> 已将 CAP-N′ → Contact/Bond Builder → Table → Law → State 串入 BR2 Projection 路径；SC 下产品链与 DEM 内破坏成立。M2/M3 不判。

---

## 1. 硬门

| Gate | 结果 |
|------|------|
| T0 产品链表（cand/bond/contact=199/199/199） | PASS |
| T1 Projection 无 Proxy | PASS |
| T2 板–DEM 接触 | PASS |
| T3 PC NEVER | PASS |
| T4 iface_breaks=0 | PASS |
| T5 first_break DEM | PASS |
| T6 DEM 内断键 | PASS |
| M2 / M3 | **NOT_JUDGED** |
| **Product_Trial_overall** | **PASS** |

首裂：step=32813 · region=0 · r/Rd=0.710（与 Baseline A 量级一致；**不作中心萌生验收**）

---

## 2. 本地 opt-in（仅本 Trial）

| 项 | 值 |
|----|-----|
| CAP-N′ | `GEOM_TOUCH` eps=`1e-6·R`（数值对齐 legacy，**不改** `gap_tol`） |
| Builder | Bond + Contact FROM_CANDIDATE_ALL |
| Law | `BOND_LED` |
| `consume_table` | 1（本地） |
| State | `NEVER`（默认；断键钩子已挂） |
| PC Projection | enable=1（本路径既有） |

---

## 3. 不得声称

- BR2 默认已切到 CAP-N′  
- M2 中心裂纹 / M3 Hondros PASS  
- 随机/致密 packing 已解决  
- Proxy 产品默认已替换  

---

## 4. 停靠

**Product Trial PASS → 下一令才可开更广 Product Integration / Physics Acceptance。**
