# InterfaceBond Level-3 设计说明书 — Data Source Transition（Real DEM）

> **HISTORICAL（D010）**：不作为 Prototype 编码依据。键力学迁入 \Prototype/Design/05_BPMBondModel.md\。见 \Archive/README.md\。


> 状态：**Level-3 设计已冻结**（v1.0 起按本文编码；先 Case L，再 M→N→O）  
> 版本：v1.0 | 2026-07-07  
> 路径：`03_Development/Design/InterfaceBond_Level3.md`  
> 前置：Level-0/1/2（M2–M4）均已实现并归档  
> 关联：ADR001（代理颗粒语义）、Issue003/006

---

## 1. 设计目标（Goal）

**M5 的研究问题不是「mock 换成 real」，而是：Particle 的数据来源如何从 CPUUSER（配置驱动）切换到 CPUCORE（主程序 DEM 数据）。**

从算法角度，下列链路 **已在 M2–M4 完整验证**：

```
identify → BondManager → compute_force() → distribute() → apply_force()
```

M5 **唯一变化**：

```
Particle 来自哪里？
  Level-0~4（mock）：CPUUSER / ibond_config_mock()
  M5（real）：       CPUCORE / ParticleProvider
```

**论文可用总述：** InterfaceBond 力学与管理框架不变；M5 实现 **数据源切换（Data Source Transition）**，在已验证算法上接入 MultiFracS 真实 DEM，遵循 **最小侵入原则**。

| Milestone | 内容 | 状态 |
|-----------|------|------|
| M1 | Interface 接口验证 | 已完成 |
| M2 | Single Bond Verification | 已完成 |
| M3 | Bond Management | 已完成 |
| M4 | Interface Representation | 已完成 |
| **M5** | **Data Source Transition** | **Next（本文）** |

---

## 2. 核心抽象：ParticleProvider

`Particle` 结构体 **不变**（M2 已引入）。M5 引入 **逻辑层** 数据来源，不必强制新建 C 结构体，但接口语义固定为：

```
identify()
    ↓
ParticleProvider  ──→  Particle[count]
    ↓
BondManager / BondTable
```

### 2.1 Provider 类型

| Provider | 数据来源 | 阶段 |
|----------|----------|------|
| **MockProvider** | `CPUUSER`：`ibond_config_mock()` 写入 `BondTable.particles[]` | M2–M4（已完成） |
| **CpuCoreProvider** | `CPUCORE`：DEM/离散节点或 SPH 映射（待 inp 实测对齐） | M5 |

**调用约定：**

```c
/* 草案 API */
int  ibond_provider_count(CPUCORE cpucore, CPUUSER cpuuser);
int  ibond_provider_fill_particle(CPUCORE cpucore, CPUUSER cpuuser,
                                  int index, Particle *out);
```

- `Particle.is_mock = 0` 且 `dem_node_id` 填真实节点/颗粒索引。
- `identify()` 通过 Provider 取 Particle，**不**在 `ibond_compute_forces()` 内区分 mock/real。

### 2.2 CPUCORE 数据映射（待 Case L 实测确认）

| 字段 | 候选来源 | 说明 |
|------|----------|------|
| 位置 | `d1dncx/y/z[dem_node_id]` | ADR001：DEM 离散节点 |
| 位移 | 当前坐标 − 初始坐标，或 `d1dnvx` 积分语义 | Case N 核对 |
| 半径 | `d1sphr[i]`（若走 SPH）或 inp 约定 | Case L 打印 |
| 数量 | `nsph` 或 `ndn - nfn`（需团队 inp 定义） | Case L 首要输出 |

**阻塞项：** `minimal_coupling.inp` 当前 `nsph=0`；Case L 可在该算例上验证「读空」，**完整 M5 需导师提供最小 FEM-DEM 共生 inp**。

---

## 3. 设计原则（冻结后强制执行）

### 3.1 禁止修改（已验证模块）

以下模块 **签名与核心逻辑不得为 M5 修改**：

| 模块 | 文件 |
|------|------|
| `ibond_compute_forces()` | `ibond_force.c` |
| `BondManager` / `BondTable` 生命周期 | `ibond_manager.c`, `ibond_table.c` |
| `ibond_distribute_face_force()` | `ibond_distribute.c` |
| M2–M4 回归 Case 的力学语义 | `ibond_kinematics.c` / `ibond_entity.c`（mock 路径） |

### 3.2 允许修改

| 范围 | 说明 |
|------|------|
| **ParticleProvider** | 新增 `ibond_provider.c`（建议） |
| **`identify()` 数据来源** | 从 Provider 枚举 Particle，仍写入 `BondTable` |
| **`apply_force()` DEM 写回** | 新增 real 路径：写 DEM 节点 `d1dnfx`（Case O） |
| **`ibond_config` / preprocess** | `verify_case` 20–23 开关 |

### 3.3 回归保护

**每次改码后必须全部通过：**

```
M2:  verify_case  1 →  3
M3:  verify_case  5 →  8
M4:  verify_case  9 → 11
M5:  verify_case 20 → 23   （有真实 DEM inp 后）
```

若 M2–M4 任一失败，视为 **M5 改动越界**，须回退。

---

## 4. 分步验证：Case L / M / N / O

四步 **独立可调试**；前一步失败则不进入下一步。

| Case | `verify_case` | 名称 | 内容 | 建键 | 算力 | 写力 |
|------|---------------|------|------|------|------|------|
| **L** | 20 | Read Particle | 从 CPUCORE 枚举 Particle，打印数量/ID/坐标/半径 | 否 | 否 | 否 |
| **M** | 21 | Identify | Real Particle → `identify()` → `BondTable` | 是 | 否 | 否 |
| **N** | 22 | Compute Force | `compute_force()`，检查坐标/位移/半径读入 | 是 | 是 | 否 |
| **O** | 23 | Apply Force | `apply_force()` 写入 MultiFracS（FEM + DEM） | 是 | 是 | 是 |

### 4.1 Case L — Read Only Test

**目标：** 验证 `CpuCoreProvider` 能读到数据；**不建键、不算力、立即退出或跳过后续步**。

**输出示例（`particle_probe_log.txt`）：**

```text
provider=CpuCore
nparticle=...
[0] id=... x=... y=... z=... r=...
```

**通过：** 日志非空且与 inp 预期颗粒数一致；`nsph=0` 时明确打印 `nparticle=0` 并标记「待真实 inp」。

### 4.2 Case M — Identify Only

**目标：** `nibond` 与手选/距离准则一致；**不调用 `compute_forces` / `apply_forces`**（`user_solver` 内 `verify_case==21` 短路）。

### 4.3 Case N — Compute Only

**目标：** 算法已验证，仅检查 **真实 DEM 运动学量** 是否合理；力写入日志 `face_force_log.txt` 或 `bond_force_log.txt`，**不写 `d1dnfx`、不写 DEM**。

### 4.4 Case O — Full Apply

**目标：** FEM 端仍经 `distribute`（若 R2）或节点路径；DEM 端经 **新增** `ibond_apply_dem_forces()` 写 `d1dnfx[dem_node_id]`；作用-反作用保持。

---

## 5. `verify_case` 分层总表

| 层 | `verify_case` | Milestone | 用途 |
|----|---------------|-----------|------|
| M2 | 1–3 | Single Bond | 力学回归 |
| M3 | 5–8 | Bond Management | 管理回归 |
| M4 | 9–11 | Interface Representation | R2 回归 |
| **M5** | **20–23** | **Data Source Transition** | Real DEM 分步 |

`0` = 正常模式；`4` = Case D（Level-0 几何）。

---

## 6. 模块与文件规划（冻结后实施）

```
InterfaceBond/
├── ibond_provider.c      /* NEW：MockProvider + CpuCoreProvider */
├── ibond_init.c          /* identify 入口：选择 Provider */
├── ibond_apply.c         /* 仅扩展 DEM 写回（Case O）；mock 路径不动 */
├── ibond_force.c         /* 禁止改 */
├── ibond_manager.c       /* 禁止改核心逻辑；可调用 Provider */
├── ibond_table.c         /* 禁止改 */
├── ibond_distribute.c    /* 禁止改 */
└── ...
```

**`user_solver.c` 调度（草案）：**

```c
if (verify_case == 20) { probe only; return; }
if (verify_case == 21) { identify; return; }
if (verify_case >= 22) { identify once; compute; }
if (verify_case == 22) { log only; return; }
if (verify_case == 23) { apply fem + dem; }
```

---

## 7. 编码顺序

| Step | 内容 | 验证 |
|------|------|------|
| 1 | `ibond_provider.c` + Case L（20） | `particle_probe_log.txt` |
| 2 | `identify` 接 CpuCoreProvider + Case M（21） | `nibond` 日志 |
| 3 | Case N（22）运动学读入 + 力日志 | 不改 `compute_force` 公式 |
| 4 | `ibond_apply_dem_forces` + Case O（23） | 端到端 |
| 5 | 全回归 1–3, 5–8, 9–11, 20–23 | 撰写 `InterfaceBond_Level3_Verification.md` |

---

## 8. 开发闭环（项目资产）

本项目已建立：

```
设计（Design）→ 实现（Code）→ 验证（Verification）→ 回归（verify_case）
```

| Level | Design | Verification |
|-------|--------|--------------|
| 0 | `InterfaceBond_Level0.md` | `InterfaceBond_Level0_Verification.md` |
| 1 | `InterfaceBond_Level1.md` | `InterfaceBond_Level1_Verification.md` |
| 2 | `InterfaceBond_Level2.md` | `InterfaceBond_Level2_Verification.md` |
| 3 | `InterfaceBond_Level3.md` | （M5 完成后） |

**价值：** M5 出问题时，若 M2–M4 回归全绿，可 **高置信度** 将缺陷定位在 **数据接入层（Provider / CPUCORE 字段）**，而非力学算法。

---

## 9. 待评审项

| 编号 | 问题 | 建议 |
|------|------|------|
| L3-Q1 | DEM 颗粒索引：`nsph`+`i1sphfnid` vs `ndn-nfn` | Case L 实测后写入本文 |
| L3-Q2 | Case L 在 `nsph=0` 算例是否算通过 | 通过但标记 BLOCKED，等真实 inp |
| L3-Q3 | Case O DEM 力写 `d1dnfx` 还是 `user_to_MultiFracS` | 与 Issue006 / 主程序钩子对齐 |
| L3-Q4 | M5 是否同时支持 R1 与 R2 | 先 R1（Node）接 real，R2 后续 |

---

## 10. 文档归档

```
03_Development/Design/InterfaceBond_Level3.md     ← 本文
03_Development/Verification/InterfaceBond_Level3_Verification.md  （M5 完成后）
```

---

**下一步：** 设计已冻结。实施顺序：**Case L（20）→ M（21）→ N（22）→ O（23）**；每步通过后再进下一步。
