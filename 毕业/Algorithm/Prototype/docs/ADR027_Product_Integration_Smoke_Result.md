# ADR027 — Product Integration Smoke

**状态：** **Product Integration Smoke PASS**（2026-08-13）  
**证据等级：** 最小 `coupling_step` 场景下完整消费链；**≠ BR2 Physics PASS**  
**红线遵守：** 未改 BR2 默认 · 未切 Proxy · 未开 PC 替换 · 未调 kn/ks/`gap_tol`

**前置：** Capability Chain Closed  
**产物：** `Result/ADR027_Product_Integration_Smoke/`  
**驱动：** `driver/driver_adr027_product_integration_smoke.c`  
**运行：** `tools/run_product_integration_smoke.ps1` · `make adr027_product_integration_smoke`

---

## 0. 一句话

> 在最小产品 coupling（SYNC）场景中，本地 opt-in 串通 `CAP-N′ → Builder → Table → Law → State`；产品默认仍安全。

**不得声称：** BR2 已切换新链路 · Proxy 已替换 · 巴西物理验收 PASS。

---

## 1. 硬门

| Gate | 内容 | 结果 |
|------|------|------|
| P0 | 产品默认：consume_table=0, State=NEVER, Law=Bond-led, PC=0 | PASS |
| P1 | CAP-N′ → Contact/Bond 表建立 | PASS |
| P2 | Contact-only 表驱动力（coupling PP 片段） | PASS |
| P3 | `coupling_step` 积分接触排斥 | PASS |
| P4 | Bond-led 力 | PASS |
| P5 | Contact+Bond 相加 | PASS |
| P6 | `coupling_step` C+B 可跑完 | PASS |
| P7 | State ENABLE on break | PASS |
| P8 | 断后接触力 | PASS |
| P9 | State 后 coupling 继续 | PASS |
| P10 | Proxy 路径保留；PC 仍关 | PASS |

**overall：PASS**

---

## 2. 与能力链关系

```text
Capability Chain Closed
        ↓
Product Integration Smoke PASS  ← 本节点（最小 coupling）
        ↓
（另令）BR2 Product Integration / Physics Acceptance
```

本地 opt-in：`consume_table=1` / Law / State ENABLE — **仅本 smoke driver**，不写入 BR2 默认。

---

## 3. 停靠

仍遵守：Capability PASS ≠ Product Physics PASS。  
本 Smoke 只证明**可串入 coupling**；不证明 BR2 首裂/P–δ/Hondros。
