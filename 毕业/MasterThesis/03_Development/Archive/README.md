# Archive — 历史实现归档说明

> 依据：**D010**  
> 原则：**不删除** MultiFracS / InterfaceBond 资产；降级为历史与概念迁移源。

---

## 状态

| 资产 | 处理 |
|------|------|
| `02_MultiFracS/` | Reference only；Runtime dependency = **NO** |
| `03_Development/Design/InterfaceBond_Level0~3.md` | Historical；概念迁入 Prototype **BPM Bond** |
| `03_Development/Verification/InterfaceBond_*` | Historical verification |
| `03_Development/Issues/Issue001–010` 等 User_solver 链 | Frozen / Historical |
| `04_VerificationCases/Benchmark01` 等 | Historical MultiFracS benchmarks |

物理搬迁可分批进行；在搬迁完成前，上述路径仍保留原位，但**不得作为 Prototype 编码依据**。

---

## 概念迁移对照

| 历史（MultiFracS） | Prototype |
|--------------------|-----------|
| InterfaceBond 模块 | DEM 内 **BPM Bond**（球–球） |
| Proxy Point（ADR001） | 真实 **CONSTRAINED Particle** |
| User_solver 耦合钩子 | Prototype **Time Integration Loop** |
| 界面识别 / BondTable | 全域建键 + 邻域（Cell Linked List） |
| 力守恒 / 作用反作用验证 | 保留为 BPM 与力回传的验证经验 |

---

## 引用话术（论文 / Related Work）

> 前期在 MultiFracS 平台开展了 InterfaceBond 接口级探索；受平台封装与接口限制，本文改为自研 Prototype，在统一颗粒场上验证共生耦合机制。
