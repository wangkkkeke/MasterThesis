# Packing 专项设计（不改 Lock / 不碰 kn·ks·Ft）

**日期：** 2026-08-26  
**约束：** 只读审计 + 设计；**不修改** `Calibration_Baseline_Lock` 已拍板条目；DISTANCE 多分散语义 = **PENDING DECISION**

---

## 0. 阶段状态（当前）

```text
M1 kn → E                  PASS
M1 ks → ν                  STRUCTURAL FAIL
M2 random topology → ν     MECHANISM PASS
M2 packing                 FAIL（报告量/算法双问题）
正式 E–ν calibration       NOT READY
Ft calibration             HOLD
Brazilian                  HOLD
```

**当前唯一开放问题：** 合格随机致密标定 packing（φ / Z / 取向 / seed），不是调参。

---

## 1. 目标验收表（标定 packing）

| 指标 | 目标 | 现状（M2 探针矩形） |
|------|-----:|---------------------|
| φ（真面积分数） | ≈ 0.84 | 报告 0.25；**真 φ≈π×0.25≈0.78**（见 §2） |
| Z（接触/近接触义） | ≈ 4 | A: 9.8（错误尺度）；B: 2.55（欠配位） |
| orientation | 近似各向同性 | PASS（直方近似平坦） |
| 无明显边界层异常 | 是 | 未专项验收 |
| 可重复 seed | 是 | seed 固定可复现（不合格包也可复现） |
| 可用于 DISTANCE | 是 | 机制可；**尺度定义未决议** |

---

## 2. 三个必须拆开的量

```text
粒径分布 / R
packing φ（真面积分数）
bond-search 距离（邻接定义）
```

**禁止：** 把 `SPACING=0.004` 当作随机包天然接触尺度  
（已证：`rcut=1.05·SPACING` → Z≈9.8 伪过密）。

**DISTANCE 多分散建议语义（设计讨论，Lock 不改）：**

```text
PENDING DECISION:  d_ij ≤ α (R_i + R_j)
vs 其它（CONTACT gap、固定 rcut 等）
```

不得在未决议前把 `1.05·SPACING` 写入 M2 标定合同。

---

## 3. 现有方法能力（最小结论）

| 方法 | 入口 | 对 2D 标定 φ≈0.84+Z≈4 | 说明 |
|------|------|:---------------------:|------|
| 矩形 O'Hern | `sphere_generate_rect_random_dense` | **未达标** | φ 报告缺 π；无真实 void-fill；弱于盘 L1 |
| 圆盘 O'Hern L1 | `sphere_generate_disk_random_dense` | **接近**（另一几何） | `BR2_L1_PACK`：φ≈0.80，Z_int≈4.0 |
| 3D BoxDense | `sphere_generate_box_random_dense` | 否 | Bond_PB：φ~0.3/0.5，3D |
| RSA / SC | packing_rsa / structured | 否 | 稀疏或晶格 |

### 探针 φ≈0.25 的主因（代码）

- 盘：`phi = ΣR²/Rd²` ≡ 真面积分数（π 约掉）  
- 矩形：`phi_jammed = ΣR²/Area` **少乘 π**；N0 也按同一错误约定订球  
- 故报告 0.25 ≈ 真面积分数 / π；真 φ ≈ **0.78**，不是“空箱”  
- 次因：矩形缺盘 L1 的 void-fill / 乘性膨胀等，难稳到真 0.84

### 历史上真正接近目标的配置

**`Result/BR2_L1_PACK`**（圆盘，非矩形标定试样）：  
φ_jammed≈0.798，接触义 Z_interior≈4.0；`s_start=0.85`、大迭代、真实插球。  

矩形 `bpm_cal` **无** φ≈0.84 落盘证据（常与目标宏混淆）。

---

## 4. 邻接定义与 Z（设计层）

| 定义 | 预期 Z | 风险 |
|------|--------|------|
| CONTACT：`d-(Ri+Rj)≤tol` | jam 好时 ~3.5–4.5 | 与 L1/BPM 接触网一致 |
| DISTANCE：`d≤α(Ri+Rj)` | α~1.0–1.05 → 近接触 | **PENDING DECISION**；粒径绑定 |
| DISTANCE：`d≤1.05·SPACING` | 与 R 脱钩 → Z 失控 | **禁止**作随机接触尺度 |

---

## 5. 最小改动路径（只设计，不实施）

**目标：** 矩形标定试样上稳定：真 φ≈0.84、接触义 Z≈4、取向近似各向同性、seed 可重复。

1. **度量对齐（必要）：** 矩形 φ / N0 与盘一致用真面积分数（含 π 约定统一）。  
2. **算法对齐 L1（必要）：** 在 `rect_dense` 上补盘侧已有能力（void-fill / 乘性 s / harden），或明确“矩形调用盘算法+裁剪”的迁移设计。  
3. **配置对齐 L1 成功档：** `s_start≈0.85`、更大 `iter_per_stage`、真实 `max_insert`。  
4. **邻接：** 接触参考用 CONTACT 或决议后的 `α(Ri+Rj)`；**禁止 SPACING rcut**。  
5. **零改码仅改配置：** **NO-GO**（度量错 + 算法缺口并存）。

**不在本阶段：** 改 kn/ks/Ft；改 Lock；派生 M2 calib driver；开 T2。

---

## 6. GO / NO-GO

| 问题 | 判定 |
|------|------|
| 现有零代码、只改配置能否达标？ | **NO-GO** |
| 缺什么？ | **度量（φ 定义）+ 矩形 jam 算法缺口**；盘 L1 证明目标在**另一几何**可达 |
| 下一步实施入口（待你下令） | 先修矩形 packing 度量与 jam，再复跑 M2 可辨识性探针 |

---

## 7. 证据索引

- M2 探针：`Result/CALIB_M2_ident_probe/`  
- 盘 L1：`Result/BR2_L1_PACK/report/sphere_census.csv`  
- 代码：`sphere_pack_rect_dense.c`（φ=sumR2/area）；`sphere_pack_random_dense.c`（φ=sumR2/Rd²）  
- 3D 旁路：`Bond_PB_BPM_Packed/report/packing_s12.txt`、`census_s35.txt`
