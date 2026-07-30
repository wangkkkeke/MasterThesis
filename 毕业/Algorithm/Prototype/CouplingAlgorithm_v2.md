# Coupling Algorithm v2（FROZEN Design）

**状态：** Design Frozen（2026-07-22）  
**依据：** ADR008 / Prototype docs ADR005；RN011-J / RN011-K  
**范围：** 显式 FEM–DEM 共生耦合主循环时间层  
**非范围：** Wall kn、阻尼数值、Packing、Bond 强度、裂纹

正式 solver 默认路径的切换以 `coupling_step()` 开关为准；本文件只冻结**设计**，不代替代码默认值变更记录。

---

## 1. 目标

保证耦合界面功率与机械能变化在离散意义下一致，避免：

\[
W = F^{n}\cdot v^{n+1}\Delta t
\]

引入的人工能量。

空间映射关系保持不变（已由 J1 验证）：

\[
x_p=\sum N_i x_i,\quad
v_p=\sum N_i v_i,\quad
F_i = N_i F_p,\quad
P_{\mathrm{proxy}}=P_{\mathrm{map}}.
\]

---

## 2. 两种时间模式

### 2.1 LAG（v1 / K0）— 对照路径

```
wall_advance(t)
wall_apply_fem()              # 节点力含 F_map^{n-1} + F_wall
fem_step()                    # 消费上一层耦合力
clear_node_force()
force_mapping_proxy_to_tet()  # 将球上残留 F^{n-1} 写入节点供下一步
sphere_clear_force()
proxy_update()
bond_compute_force()          # F^n
damp_dem()
wall_apply_dem()
dem_step()
```

问题：`F^n` 在下一步才进入 FEM → RN011-K0 爆炸。

### 2.2 SYNC（v2 / K1）— 正式目标路径

```
wall_advance(t)
sphere_clear_force()
proxy_update()                # 由当前 FEM 状态采样
bond_compute_force()          # F^n
damp_dem()
wall_apply_dem()
clear_node_force()
force_mapping_proxy_to_tet()  # F_map^n
wall_apply_fem()              # 与 F_map^n 同层装配
fem_step()                    # 同层消费 F_map^n (+ F_wall)
dem_step()
```

原则：**同一时间层**完成 Bond → Map → FEM 消费。

---

## 3. Symbiotic Explicit Coupling Loop v2（规范叙述）

每步 \(n\)：

| 序 | 动作 | 说明 |
|----|------|------|
| ① | FEM 状态可用 \((u^n,v^n)\) | 上一步积分结果 |
| ② | Proxy kinematics update | \(x_p,v_p=\sum N_i(\cdot)\) |
| ③ | DEM / Bond force | 含 Proxy–Free、Free–Free |
| ④ | Proxy reaction mapping | \(F_i=N_i F_p\) |
| ⑤ | FEM 内外力装配 | 内力 + Wall + Map（同层） |
| ⑥ | Explicit FEM integrate | → \((u^{n+1},v^{n+1})\) |
| ⑦ | Explicit DEM integrate | 仅 `MOTION_FREE` |

Wall Contact：解析刚墙；FEM/DEM 施加均在步骤 ⑤/③–⑦ 的 Sync 槽位完成，不单独引入第二时间层。

---

## 4. API（实现契约）

```c
/* include/coupling_step.h */

#define COUPLING_TIME_LAG  0  /* K0 对照 */
#define COUPLING_TIME_SYNC 1  /* K1 目标 */

void coupling_set_time_mode(int mode);
int  coupling_get_time_mode(void);

typedef void (*CouplingVoidFn)(void);
typedef void (*CouplingDampFn)(double alpha);

typedef struct CouplingWallOps {
    CouplingVoidFn advance;    /* optional; may be NULL if driver advanced */
    CouplingVoidFn apply_fem;  /* optional */
    CouplingVoidFn apply_dem;  /* optional */
} CouplingWallOps;

/*
 * 执行一层共生步进（不含 proto_time += dt；由 driver 推进时间）。
 * wall 可为 NULL（纯 J3 最小耦合）。
 * damp_fn 可为 NULL。
 */
void coupling_step(const CouplingWallOps *wall,
                   CouplingDampFn damp_fn,
                   double damp_alpha);
```

**不变式：**

- Bond 仍不分支 Proxy/Free（仅 `bond_active`）。  
- Mapping 只写 Node Force。  
- DEM 只积分 `MOTION_FREE`。  
- FEM 不认识 Sphere。

---

## 5. 验收顺序（强制）

| 序 | 算例 | 通过标准 | 2026-07-22 结果 |
|----|------|----------|----------------|
| 1 | J3 最小（`proto_rn011_k`） | Sync：能量有界；Lag：可复现爆炸 | **PASS**：LAG `max_E~5.46e7` EXPLODE；SYNC `max_E~3.15e-3` BOUNDED |
| 2 | Cantilever B1（`proto_b1 sync`） | Sync：无能量爆炸；无 NaN | **PARTIAL**：无 NaN、能量有限（KE~O(10)，非 Birth）；tip/界面门禁与 legacy FPBDM 同级 FAIL（非 SYNC 回归） |
| 3 | BR1.3（`proto_br1 sync`） | Sync：无 Energy Birth；反力有限 | **Energy Birth PASS**（`max_ke_tot~0.41`）；准静态平衡/界面连续性仍 FAIL（另案） |

全部通过前：**不得**删除 LAG 开关；**不得**将库默认改为 SYNC。  
当前库默认仍为 `COUPLING_TIME_LAG`；正式算例用 `coupling_set_time_mode(COUPLING_TIME_SYNC)` / 驱动 argv `sync`。

运行入口：

```
proto_rn011_k.exe k0|k1
proto_b1.exe sync|lag|legacy
proto_br1.exe sync|lag
```

---

## 6. 论文表述（建议）

不写“修复 bug”。写：

> 针对显式动力学 FEM–DEM 共生耦合中 Proxy 反力映射存在时间层错位的问题，提出同步时间层力传递策略，避免耦合界面人工能量积累。

---

## 7. 冻结声明

自本节起，除非 ADR 修订：

- 同步时间层原则不回退为默认滞后消费；  
- 空间映射公式 \(F_i=N_i F_p\) 不改为反号；  
- 不在本文件冻结材料/接触数值参数。
