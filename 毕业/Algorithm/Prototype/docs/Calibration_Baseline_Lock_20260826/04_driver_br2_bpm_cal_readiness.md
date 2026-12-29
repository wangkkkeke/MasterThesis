# 04 — PureDEM calibration driver 核实（br2_bpm_cal）

**锁定日期：** 2026-08-26  
**指定对象：** 现有 `br2_bpm_cal`（用户指定；**禁止自行替换或修改**）  
**核实结论：** **CONFLICT / NOT READY**

---

## 1. 实际入口（Makefile）

**不存在**名为 `br2_bpm_cal` 的单一 phony 目标。实际相关入口：

| Make 目标 | 源码集合 | 宏 | 角色 |
|-----------|----------|-----|------|
| `cal_elastic_ucs` → `proto_br2_bpm_cal_ucs_s*` | `BR2_BPM_CAL_SRC` → **`driver/driver_br2_bpm_cal.c`** | `BR2_BPM_CAL_UCS_ELASTIC` | 矩形 UCS 弹性 → E_model, ν_model |
| `cal_tension_scan` → `proto_br2_bpm_cal_ten_Ft*_s20260819` | 同上 | `BR2_BPM_CAL_DIRECT_TENSION` + `-DFT_BREAK=` | 矩形直拉 Ft 扫描 |
| `cal_elastic_disk` | **`BR2_BPM_N0_SRC`（fracture/PureDEM 盘）** | FIELD_AUDIT 等 | **另一驱动**；名称含 cal 但非 bpm_cal.c |
| `proto_br2_bpm_cal_fulldisk_FtSTAR` | **`BR2_BPM_N0_SRC`** | `-DFT_BREAK=$(FTSTAR)` | **另一驱动**；巴西盘验证意图 |

→ “唯一 PureDEM calibration driver”在 Makefile 层**已分裂**为：矩形 `driver_br2_bpm_cal.c` + 盘 `driver_br2_fracture` PureDEM 族。

---

## 2. 实际源码与参数来源（`driver_br2_bpm_cal.c`）

| 项 | 实际值 | 相对本锁 |
|----|--------|----------|
| 几何 | 矩形 `CAL_W=0.05`, `CAL_H=0.10`, `CAL_THICKNESS=0.005` | **非**巴西盘 PureDEM |
| packing | `sphere_generate_rect_random_dense`；`φ_target=0.84`；`R∈[0.0016,0.0024]` | 无 `SPACING` 宏 |
| kn | `#define CAL_KN 2.4e8` **固定** | 数值= E·0.004，但注释禁止用目标 E 回拧 kn |
| ks | `bond_ks=0` | 与巴西主线工作点一致（仍 CALIBRATABLE） |
| **bond_policy** | **`BOND_POLICY_CONTACT`**（`install_cs_bonds`） | **与锁 B=DISTANCE CONFLICT** |
| 建键判据 | gap ≤ `CAL_GAP_TOL_REL=0.05` · sumR；CONTACT 候选 | 非 DISTANCE+rcut 标定合同 |
| mech | `BOND_MECH_SPRING_CENTER`；`PP_LAW_BOND_LED` | — |
| Ft（UCS） | immortal `1e12` | 非 Ft\* |
| Ft（tension） | `FT_BREAK` 默认 500 或 `-DFT_BREAK=` | 扫描候选；历史 100–2000 = archived 证据 |
| 加载 | 端部 grip 位移；`V_LOAD`；`QS_MASS_FAC=1e3` | 非 ADR015 板 |
| FEM/Proxy | **无** | PureDEM 试样级，但是**矩形** |

---

## 3. 实际 P–u / 力通道

| 模式 | 曲线文件 | 力定义 | 位移/应变 |
|------|----------|--------|-----------|
| UCS | `{OUT}/sigma_eps.csv` | `F_avg = 0.5*(|Fbot|+|Ftop|)`，`grip_reaction` 对 `sphere_fy` | `uy`；`eps_a` |
| UCS 汇总 | `{OUT}/E_nu_fit.csv` | 由 σ–ε 拟合 E_model | — |
| Tension | `{OUT}/sigma_eps.csv` + `tension_summary.csv` | 同上 F；`Ppeak`→`sigma_t_macro=Ppeak/A` | eps_peak 等 |

OUT 例：
- `Result/BR2_BPM_CAL_elastic_ucs_Rbase_s*u/`
- `Result/BR2_BPM_CAL_tension_Rbase_Ft*_s*u/`

**不是**巴西 `force_displacement.csv` / `mapx_ledger` 通道。

---

## 4. 历史跑数（archived only）

已存在 Result（本锁不移动）：
- 弹性：`BR2_BPM_CAL_elastic_ucs_Rbase_s20260819u`…`23u`（例：E_model≈5.46e9 ≪ 68–69e9 对比带）
- 拉伸：`BR2_BPM_CAL_tension_Rbase_Ft{100,250,500,1000,2000}_s20260819u`
- 汇总：`Result/BR2_BPM_CAL_Ft_vs_sigma_t.csv`

全部 = **archived evidence**，不得写入新基线“已标定”。

---

## 5. 判定

| 检查项 | 结果 |
|--------|------|
| 是否存在独立源码入口 | 是：`driver_br2_bpm_cal.c` + `cal_elastic_ucs` / `cal_tension_scan` |
| 是否“唯一” | **否** — Makefile 另有 disk/fulldisk “cal” 指向 fracture 源 |
| 是否 PureDEM 巴西标定驱动 | **否** — 矩形直拉/UCS |
| 是否满足锁 bond_policy=DISTANCE | **否** — 实际 CONTACT |
| 是否满足锁 SPACING=0.004 符号基线 | **部分数值等价 kn，无 SPACING** |
| 力通道是否自洽（本 driver 内） | **是** — `sigma_eps.csv` + grip_reaction |
| 力通道是否可作全局唯一（含巴西 PureDEM） | **否** — 与盘 mapx/P–u 未统一 |

```text
VERDICT: CONFLICT / NOT READY
Action authorized by Lock: DOCUMENT ONLY — do not replace, do not patch.
```

---

## 6. NOT READY 解除条件（仅列条件，非本锁授权实施）

须另有显式决策覆盖下列之一并更新本文件状态：

1. 改定锁：承认矩形 CONTACT+CS 为材料标定路径；或  
2. 提供**已存在**且满足 DISTANCE+SPACING=0.004+唯一 P–u 的独立 driver（本锁不新建）；或  
3. 显式授权改码使 `br2_bpm_cal` 符合锁（**当前禁止**）。

在此之前：`Calibration Execution = NOT READY`。
