# RN-011 Energy Audit (FROZEN)

## Goal

> **定位"第一份异常能量"是在什么地方产生的。**  
> 不是解释，不是修复，只是定位。

在完成 Phase A0–D 之前，**禁止修改任何求解参数**（阻尼、时间步、材料、Wall Contact、Boundary Completion 等）。

## Excluded (already ruled out)

| Item | Reason |
|------|--------|
| Boundary Completion | 有/无均发散（BR1.1 vs BR1.3） |
| Damping tuning | 阻尼只耗散，不造能 |
| Packing (SC/Random) | 不能解释 0.2 → 30000 五数量级差 |
| Material (Ft, kn, ...) | 系统未稳定前标定无意义 |

---

## Phase A0: Address Trace (static, no run)

### `node_fx / node_fy / node_fz` — production writers

| Module | File | Operation | When (BR1 loop) |
|--------|------|-----------|-----------------|
| Wall Contact | `contact/contact_wall.c` | `node_fy[i] += F` | Before `fem_step` |
| FEM internal | `fem/fem_solver.c` | `node_f* -= fe` | Inside `fem_step` → `assemble_internal_forces` |
| FEM damping | `fem/fem_solver.c` | `node_f* -= damp*m*v` | Inside `fem_step` |
| Proxy mapping | `coupling/force_mapping_proxy_to_tet.c` | `node_f* += Ni * sphere_f*` | After `fem_step`, after `clear_node_force` |
| Clear | `driver_br1_static_elastic.c` | `node_f* = 0` | After `fem_step` |

`fem_step` **does not clear** `node_f*` at entry; comment says *"Keep external forces already in node_f*"*.

### `sphere_fx / sphere_fy / sphere_fz` — production writers

| Module | File | Operation | When (BR1 loop) |
|--------|------|-----------|-----------------|
| Bond (FF + PF) | `bond/bond_force.c` | `sphere_f* +=/-=` | After `sphere_clear_force` |
| DEM damping | `driver` `damp_free_spheres` | `sphere_f* -= alpha*m*v` | After `bond_compute_force` |
| Wall Contact | `contact/contact_wall.c` | `sphere_fy[i] += F` | After damping, before `dem_step` |
| Clear | `sphere/sphere_clear_force.c` | `sphere_f* = 0` | After `force_mapping`, before `bond_compute` |
| Integrator | `dem/dem_solver.c` | read only | `dem_step` reads, does not clear |

`dem_step` **does not clear** `sphere_f*` after integration.

### No duplicate module writing same array in one pass

Wall and Bond write **different** arrays (node vs sphere) except mapping bridges proxy `sphere_f` → `node_f`.  
InterfaceBond is **not** a separate force module — PF bonds go through `bond_compute_force` like FF bonds.

---

## Phase C: BR1.3 Actual Update Order (frozen snapshot)

```
[step start — node_f should be 0 except mapping residue from prev step end]

wall_contact_advance(top, bottom)

wall_contact_apply_to_fem(top)      → node_fy += F_wall
wall_contact_apply_to_fem(bottom)

fem_step()                          → node_f += (-f_int - damp); integrate v,x

clear_node_force()                  → node_f = 0

force_mapping_proxy_to_tet()        → node_f += map(proxy sphere_f)  ← reads sphere_f BEFORE clear below

sphere_clear_force()                → sphere_f = 0

proxy_update()
bond_compute_force()                → sphere_f += F_bond
damp_free_spheres()

wall_contact_apply_to_dem(top)      → sphere_fy += F_wall
wall_contact_apply_to_dem(bottom)

dem_step()                          → integrate FREE spheres; sphere_f NOT cleared

[step end — proxy sphere_f still holds bond forces; mapped to FEM next step]
```

### A0 observations (hypotheses for Phase A/B, not conclusions)

1. **FEM–DEM coupling lag**: `force_mapping` runs **after** `fem_step` and reads **previous step's** proxy `sphere_f` (not cleared until after mapping). Interface traction on FEM is **one step delayed**.

2. **Asymmetric wall timing**: Wall→FEM before `fem_step`; Wall→DEM after `bond_compute`. Not necessarily wrong, but must be verified in Phase A.

3. **No `clear` before Wall→FEM**: Relies on `clear_node_force` at **end** of previous step's FEM half. If any path skips clear, forces accumulate.

4. **`fem_step` consumes `node_f` without zeroing**: If mapping + wall both write before next `fem_step`, OK; if internal assembly runs twice without clear → double internal force.

---

## Phase A: Force Array Audit (next — one hypothesis per run)

Per step, at stages:

```
After clear (step start — expect 0)
After Wall→FEM
After fem_step
After clear_node_force
After force_mapping
After sphere_clear
After bond_compute
After Wall→DEM
Before dem_step / integrator
```

Record: `sum|node_f|`, `max|node_f|`, `sum|sphere_f|`, `max|sphere_f|`.

**Fail fast**: if `After clear` ≠ 0 → force not cleared.

Driver: `driver_rn011_phase_a_force_audit.c` (to be implemented).  
Log only around divergence onset (e.g. steps 180000–220000).

---

## Phase B: Energy Budget Audit

Per step:

```
ΔKE, ΔSE, ΔPE_bond, ΔTotal
W_ext (wall displacement work)
ΔTotal - W_ext
```

First step where `ΔTotal >> W_ext` → **Energy Birth** step index.

---

## Phase D: Minimum Reproduction (sequential, one at a time)

| Case | System | If diverges → blame |
|------|--------|---------------------|
| D1 | FEM + Wall only | FEM kernel or wall |
| D2 | DEM + Wall only | DEM kernel or wall |
| D3 | FEM + DEM + Interface (no Wall) | Coupling / mapping / bond |

---

## Status

| Phase | Status |
|-------|--------|
| A0 Address Trace | **DONE** (this document) |
| A Force Array Audit | **DONE** — see `Result/RN011_A/` |
| B Energy Budget | **DONE** — see `Result/RN011_B/` |
| C Update Order | **DONE** (diagram above) |
| D1/D2/D3 | D1 **DONE** stable; D2 **DONE** diverges (~3J); D3 **DONE** stable |

## Phase A Results (summary)

Driver: `driver_rn011_phase_a_force_audit.c` → `Result/RN011_A/force_audit.csv`

**Fail-fast**
- `after_clear_node`：全部行 `sum_node = 0`（clear 有效）
- `after_sphere_clear`：全部行 `sum_sphere = 0`（clear 有效）

**Not a clear bug, but confirmed coupling pattern**
- `step_start` 的 `sum_node` 非零（例 step 210000 ≈ 1.81e5）= 上一步 `after_mapping` 写入的 proxy 力，在本步 `fem_step` 才消费（一步滞后，与 Phase C 一致）
- `step_start` 的 `sum_sphere` 非零（例 step 210000 ≈ 4.17e5）= 上一步 bond/wall 留在 proxy/free 上的力；本步 `sphere_clear` 后才重算

**Largest jump within one step**
- `after_fem_step` 相对 `after_wall_fem`：`sum_node` 从 ~2e5 跳到 ~4e6（step 210000）— 主要来自 `assemble_internal_forces`，不是 clear 失败

**Phase A conclusion**: 未发现「clear 后仍非零」的硬性错误；力生命周期与 Phase C 滞后模型一致。能量爆炸更可能来自 **FEM 内力/积分与能量记账**（→ Phase B），而非 obvious 的 double-apply clear bug。

## Phase B Results (summary)

Driver: `driver_rn011_phase_b_energy_audit.c` → `Result/RN011_B/energy_budget.csv`

**Metrics**
- `E_total = KE_fem + SE_fem + KE_dem + PE_bond`
- `imbalance = dE_total - dW_ext` (per step)
- `cum_imbalance = E_total - W_ext` (cumulative)

**Key numbers**
| Step | t (ms) | E_total | W_ext | cum_imbalance |
|------|--------|---------|-------|---------------|
| 100000 | 1.0 | 2.75e-3 | -1.55e-2 | 1.82e-2 |
| 150000 | 1.5 | 4.06e-2 | -3.46e-2 | 7.52e-2 |
| 194334 | 1.94 | (first birth) | — | — |
| 200000 | 2.0 | 2.93e+1 | -6.14e-2 | **2.93e+1** |
| 300000 | 3.0 | 4.59e+3 | -0.136 | **4.59e+3** |

**First Energy Birth**: step **194334** (t=1.94 ms) — criterion `|dE−dW| > 0.01` and `> 10×|dW|`.  
Occurs **before** R_bot collapse (~210k), i.e. energy anomaly precedes contact loss.

**Phase B conclusion**: 从 t≈1.5–2.0 ms 起 `cum_imbalance` 脱离 `W_ext`；至 step 200k 已累计 ~29 J 而 `W_ext` 仅 ~0.06 J。能量在 **FEM 应变能+动能** 侧快速增长（step 200k: SE_fem≈9.4, KE_fem≈18.3）。→ 优先查 **FEM 内力组装/积分** 或 **SE 计算是否与动力学一致**（Phase D1: FEM+Wall only）。

## Phase D1 Results (FEM + Wall only)

Driver: `driver_rn011_phase_d1_fem_wall.c` → `Result/RN011_D1/`

| Metric | Full BR1.3 @ step 200k | D1 @ step 200k | D1 @ step 350k |
|--------|------------------------|----------------|----------------|
| E_total | 29.3 J | **5.0e-4 J** | 1.8e-3 J |
| cum_imbalance | 29.3 J | **6.1e-2 J** | 1.9e-1 J |
| Energy Birth | step 194334 | **NONE** | — |

**D1 conclusion**: FEM 内核 + Wall **单独稳定**，不是 FEM 或 Wall 的孤立 bug。问题在 **耦合路径**（DEM / Interface / mapping）。

## Phase D2 Results (DEM + Wall only)

Driver: `driver_rn011_phase_d2_dem_wall.c` → `Result/RN011_D2/`

- spheres=185, bonds=324（全 MOTION_FREE，无 FEM/mapping）
- **Energy Birth: step 249449**（t=2.49 ms）
- cum_imbalance 峰值 **~2.9 J**（step 249784），W_ext 仅 ~−2.4e-3 J

D2 发散规模远小于 BR1.3（2.9 J vs 数千 J），但确认 **DEM + Wall 本身也有 Energy Birth**。

**关键区别**：D2 中 Wall→DEM 直接作用（无 FEM/proxy），但 `contacts_dem=0`（t=0 探测时所有球未贴墙——同 BR1.2 Phase A 的 ~0.6R 间隙问题）。D2 的 Energy Birth 很可能来自：球被加速脱离约束范围后与 Wall 的高速重接触（penalty chatter at large gap），而 BR1.3 的更大发散另有 **FEM-DEM 耦合** 贡献。

**D2 conclusion**: DEM + Wall 单独也不稳定，但量级比 BR1.3 小 ~1000×。这说明 **两条能量路径共存**：① Wall-DEM penalty chatter；② FEM-DEM 耦合注入。→ D3（FEM+DEM+Interface，无 Wall）将隔离耦合贡献。

## Phase D3 Results (FEM + DEM + Interface, no Wall)

Driver: `driver_rn011_phase_d3_fem_dem_interface.c` → `Result/RN011_D3/`

- Order: FPBDM (B1R-style), top FEM force load, bottom fixed, **no Wall**
- **Energy Birth: NONE** in [0, 350000]
- Max |cum_imbalance| ≈ **1.6e-3 J**（负值，量级匹配阻尼耗散）
- step 200k: E_total ≈ 0.028 J ≈ W_ext（健康）

**D3 conclusion**: 共生耦合本身（Interface + mapping + FPBDM）**不造能**。

## Minimum-reproduction matrix (summary)

| Case | System | Energy Birth | Peak \|cum_imb\| |
|------|--------|--------------|------------------|
| D1 | FEM + Wall | NONE | ~0.19 J |
| D2 | DEM + Wall | **YES @ 249449** | ~2.9 J |
| D3 | FEM + DEM + Interface (no Wall) | NONE | ~0.0016 J |
| BR1.3 | FEM + DEM + Interface + Wall | YES @ 194334 | thousands of J |

**Attribution (frozen so far)**
1. FEM alone + Wall: OK
2. Coupling alone (no Wall): OK
3. DEM + Wall: **injects energy** (~3 J scale)
4. Full BR1.3: much larger explosion → Wall interacting with **coupled** system amplifies beyond D2 alone

**Next investigation focus** (not fixing yet): Wall Contact applied to DEM Free spheres under the BR1 update order (Wall→FEM before fem_step; Wall→DEM after bond), and/or DEM penalty chatter when spheres leave/re-enter contact under FEM-driven kinematics.

## Phase E Results (Wall-DEM Work & Chatter)

Driver: `driver_rn011_phase_e_wall_dem_work.c` → `Result/RN011_E/`

Same D2 setup. Logged `W_wall_kin = |R|*d(offset)`, `W_Fdotv = Σ F_y v_y dt`, contacts, opened/closed.

| step | ct_top/bot | E_total | W_Fdotv (cum) | W_wall_kin (cum) |
|------|------------|---------|---------------|------------------|
| 100000 | 9/9 | 3.6e-4 | 3.6e-4 | −3.9e-4 |
| 200000 | 8/8 | 3.4e-3 | 3.4e-3 | −1.6e-3 |
| 220000 | 2/3 | 2.4e-2 | 2.5e-2 | −1.8e-3 |
| 240000 | **0/0** | **2.37** | **2.42** | −2.1e-3 |
| 249449 | birth | ~2.3 | ~2.4 | −2.1e-3 |

**Phase E conclusions**
1. First DEM contact at step 1 (BC works). Contacts hold 9/9 until ~200k, then **monotone loss** 9→0 by ~240k.
2. **Energy tracks `W_Fdotv`**, not `W_wall_kin`. Prescribed wall motion work is ~1e-3; sphere F·v work reaches ~2.8 J — same order as E_total.
3. Most energy is already injected **during contact loss** (200k–240k), before the formal Birth flag (249449).
4. Mechanism class: **penalty Wall→DEM does net positive F·v work while contacts degrade** (bounce / chatter / under-damped rebound), not “external ramp work miscounted”.

**Attribution update**
- Primary energy **channel** in D2: `Σ F_wall·v_sphere` under penalty contact loss (transfer-chain observation; not a proven Wall unit bug).
- BR1.3 amplification: F'B shows wall channel is small; interface/mapping + FEM dominate.
## Phase F Results (Contact Spring Energy)

Driver: `driver_rn011_phase_f_spring_energy.c` → `Result/RN011_F/`

Recorded `U = Σ ½ kn pen²`, `W_Fdotv`, `dKE`, `dU`, `residual = dKE+dPE+dU−W_Fdotv`.

| Observation | Value |
|-------------|--------|
| Per-step residual (healthy contact) | ~1e-8 (closes) |
| Peak U during ramp | **O(1e-4) J** |
| KE at contact loss | **O(1) J** |
| cum W_Fdotv | **2.76 J** |
| \|dU\| vs W_Fdotv in blow-up | \|dU\| ≪ W_Fdotv |

**Verdict**: Energy is **numerical**, not physical spring release.
- Bookkeeping `W_Fdotv ≈ dKE+dU` closes, but U never stores the joules that appear in KE.
- Explicit penalty `F(x)·v` does net positive work far beyond `−dU` → non-conservative contact algorithm along the Wall→DEM **transfer chain** (not yet proven to be a Wall Contact unit bug).
- Do **not** add viscosity yet.

## Phase G Results (1 sphere + 1 wall)

Driver: `driver_rn011_phase_g_one_sphere_wall.c` → `Result/RN011_G/`

No FEM / Bond / BC / packing. Same `kn` as BR1. Sub-cases:

| Case | Setup | peak_KE | peak_U | KE/U | cum W_Fdotv | contact steps |
|------|--------|---------|--------|------|-------------|---------------|
| G1 | fixed floor, drop vy=−2 | 5.00e-4 | 5.00e-4 | **1.00** | −8.6e-6 | 287 |
| G2 | descending ceiling (−6 mm / 4 ms) | 1.13e-3 | 2.75e-4 | **4.09** | 1.12e-3 | 287 |

**G1**: Impact stores then returns energy; final KE ≈ initial KE. Fixed-wall penalty + `dem_step` is **not** grossly non-conservative.

**G2**: Sphere leaves with KE > peak U, but mid-contact `F·v_sphere·dt ≈ F·v_wall·dt` (motor work). This is **expected wall drive**, not the D2/F pathology (there KE/U ~ 10⁴ and `W_Fdotv ≫ U` while contacts vanish).

**Phase G conclusions**
1. Isolated Wall Contact + single-sphere `dem_step` does **not** reproduce D2-scale creation.
2. D2/BR1 pathology requires multi-sphere / bond / coupling combination.
3. Do **not** conclude “Wall Contact has a proven unit bug” from E/F alone.

## Phase F' A Results (D2 per-force work + closure)

Driver: `driver_rn011_phase_fp_a_force_work.c` → `Result/RN011_FpA/`

Definition (corrected): bonds are internal via `dPE_bond`;
`Residual = (W_wall + W_damp) − (dKE + dPE + dU_contact)`.

| Quantity | Value |
|----------|--------|
| cum W_wall | **+2.765 J** |
| cum W_damp | −0.298 J |
| cum W_bond (diag only) | −2.395 J |
| cum W_wall_kin | −0.002 J |
| cum Residual | **−0.023 J** |
| Residual break | NONE |

**Gate: CLOSED** (`|cumR| ≪ |cum W_wall|`).
- Wall→DEM bookkeeping is consistent; DEM explicit step consistent at this level.
- Positive energy channel in D2 is still `W_wall` (F·v), far above kinematic motor work — chain injects, but writers/integrator close.
- Proceed to F' B allowed.

## Phase F' B Results (BR1.3 per-force work + closure)

Driver: `driver_rn011_phase_fp_b_force_work.c` → `Result/RN011_FpB/`

`Residual = (W_wall + W_fem_damp + W_dem_damp) − (dKE_f + dSE_f + dKE_d + dPE + dU)`.
Diagnostics: `W_bond` (FF), `W_interface = W_PF_free + W_map`.

| Quantity | Value |
|----------|--------|
| cum W_wall | **0.071 J** |
| cum W_bond (FF diag) | −3.98 J |
| cum W_interface | **886 J** (W_map ~940 J) |
| cum W_fem_damp | −45.5 J |
| cum Residual | **−1916 J** |
| First Residual break | **182889** |

**Gate: NOT CLOSED.**
- In full BR1, **W_wall is not the dominant channel**.
- Diagnostic power is dominated by **interface/mapping** (`W_interface` / `W_map`).
- Break step aligns with Phase-B energy-birth window (~1.8e5–1.9e5).
- FEM KE/SE swing violently after break; DEM wall contacts go to zero while FEM energy explodes.

**Attribution (current, evidence-limited)**
- Scope: **Wall Contact and its energy transfer chain through DEM/Bond/Interface/Mapping/FEM** — not “Wall Contact unit bug proven”.
- F'A: Wall–DEM bookkeeping closes; isolated G also OK.
- F'B: failure localizes toward **coupling (mapping / PF interface) + FEM response**, not bare wall penalty.

**Next (propose, await confirm): RN011-H call-sequence audit**
- Log `sum(|F|)` after `clear → wall → bond → interface/map → fem → integrate`.
- Check non-zero after clear, double application, or unexpected doubling near step ~183k.

## Phase H Results (Call-sequence / interface work)

Driver: `driver_rn011_phase_h_call_sequence.c` → `Result/RN011_H/`  
BR1.3 order unchanged. Run to step 220000.

| Check | Result |
|-------|--------|
| `sum\|F\|` pre-bond (after clear) | **always 0** |
| PF action-reaction `Fp+Ff` | **exact 0** (max err 0) |
| `Sn` vs prev `Sp` (mapping) | max err **~1e-10** |
| Same force into dem+fem on one body | **NO** — FREE→`dem_step` same step; PROXY→map→`fem_step` next step |

Work split (cumulative @ 220k):

| Channel | cum |
|---------|-----|
| W_proxy_free (both PF ends) | **−67.0 J** |
| W_free_free | −1.17 J |
| W_mapping | **+55.4 J** |
| W_interface (=W_pf+W_map) | −11.6 J |
| ΔKE_f+ΔSE+ΔKE_d | **+110.8 J** |

**On F'B’s W_interface≈886 J**
- Mapping identity: `F_node=N_i F_proxy` and `v_proxy=Σ N_i v_node` ⇒ `W_mapping ≈ F_proxy·v_proxy`.
- Summing proxy-end bond work **and** `W_mapping` double-counts the same proxy-side power in the ledger (not a second physical source).
- F'B used FREE-end-only + `W_map`; H separates both-end `W_pf` and `W_map`.
- Solver path itself does **not** double-integrate one DOF (item 4 PASS).
- `W_iface` vs `ΔE` still does **not** close → energy growth is not explained by interface work alone (FEM/wall/damp remain).

**H conclusions**
1. Clear / bond / mapping force bookkeeping is clean (AR + map sum OK).
2. F'B’s huge `W_interface` is largely the **mapping power identity**, not proof of a duplicate force bug.
3. Residual energy still sits in the full FEM–DEM coupling dynamics after ~1.8e5.

## RN-011 Status (updated after H)

| Phase | Result |
|-------|--------|
| A (force clear / writers) | PASS |
| E (Wall kinematic vs F·v channel) | Wall channel observed; not unit-bug proof |
| F / F' | Energy localized to transfer chain; F'A Wall–DEM bookkeeping CLOSED |
| G (1 sphere + wall) | PASS (no D2-scale creation) |
| H (coupling force transfer) | **PASS** — clear / AR / map / no double-integrate |

**Cleared (do not re-chase as primary)**
- Force clear residue across steps
- InterfaceBond action-reaction violation
- Mapping sign / scale error
- Same Interface force pushing DEM and FEM on one body
- “Interface creates +886 J” as physical input (audit double-count)

**Current suspect**
- **FEM-side dynamic energy balance unresolved** (`ΔE ≈ +111 J` while `W_interface < 0` at H horizon)
- Interface springs are net **sinks** (`W_proxy_free < 0`, `W_ff < 0`), not sources

**Do not write:** Interface造能 as root cause.  
**Do write:** FEM-side energy closure unresolved.

**Next (await confirm): RN011-I — FEM unilateral energy audit**
- Split: `ΔKE_fem`, `ΔSE_fem`, `W_ext_fem`, `W_map_fem`, `W_int_fem=Σ F_int·v·dt`
- Check `W_ext+W_map ?= ΔKE+ΔSE+D` and whether `W_int ≈ −ΔSE`
- Parallel control: **Pure FEM Brazilian** (no DEM/Proxy) — if also explodes → FEM solver; if stable → FEM+Proxy/map coupling
- Still: no parameter retune, no contact viscosity

## Phase I Results (FEM energy audit)

### I-3 Pure FEM Brazilian — `Result/RN011_I3/`

| Quantity | Value |
|----------|--------|
| max KE | **1.5e-6** |
| max SE | **6.0e-4** |
| cum (W_int+dSE) | **−1.2e-6** |
| VERDICT | **A_FEM_OK** |

Pure FEM + Wall at same dt/material: **stable**, `W_int ≈ −ΔSE`.

### I-1 BR1 full system FEM split — `Result/RN011_I1/`

| Quantity | Value |
|----------|--------|
| cum W_ext | 0.080 |
| cum W_map | **55.4** |
| cum W_int | −959 |
| cum dKE / dSE | **54.7 / 55.4** |
| max KE / SE | **61 / 59** |
| VERDICT | **D_or_MIXED_KE_GROWTH** (not B) |

Per-step in blow-up window, `W_int` often tracks `−dSE` (not internal-force sign flip).

### I combined conclusion

| Question | Answer |
|----------|--------|
| FEM solver alone broken? | **No** (I-3 A) |
| Case B W_int造能? | **No** (local W_int≈−dSE; cum W_int negative) |
| Case C SE-only stats? | **No** (KE also O(10)) |
| Where is remaining energy? | **Proxy→FEM mapping load / coupling timing** into an otherwise OK FEM |

**Updated suspect (after I):** not bare FEM kernel; **FEM + Proxy mapping coupling** (load path / time sync). Interface force transfer (H) remains PASS.

## Phase J Results (Proxy–FEM power / minimal coupling)

### J1 same-config power (BR1) — `Result/RN011_J1/`

Theory: `F_i=N_i F_p`, `v_p=Σ N_i v_i` ⇒ `P_map = P_proxy` (same sign).

| Check | Result |
|-------|--------|
| max `e_v` | **0** |
| `P_map` vs `P_proxy` at bond | **identical** every step |
| cum `F^n·v^n` | **−60.4 J** |
| cum `F^n·v^{n+1}` (at map apply) | **+55.4 J** |
| lag gap | **+116 J** (sign flip) |

**BRANCH: A2_TIME_LAG_SIGNIFICANT**
- Kinematics + map identity PASS
- Energy inconsistency from **one-step lag**: bond `F^n` consumed by FEM with `v^{n+1}`

### J3 minimal (1 Tet + 1 Proxy + 1 Free) — `Result/RN011_J3/`

| Check | Result |
|-------|--------|
| `e_v` | 0 |
| `P_map≡P_proxy` | yes |
| energy | **explodes** (max E ~ 5e7 from e0~3e-3) |

Minimal model explodes with identity OK ⇒ **not Brazilian-specific**; discrete Proxy–FEM coupling scheme.

### J combined conclusion

| Cleared | Remaining |
|---------|-----------|
| Velocity interpolation bug | Explicit lag: `F^n` ↔ `v^{n+1}` |
| Same-config map power bug | Coupling time synchronization |
| Multi-Proxy-only artifact | (J3 disproves) |

**Paper-ready statement:** RN011 audits cleared contact, bond AR, FEM kernel, and Proxy kinematic/map identities; residual energy error is consistent with one-step lagged Proxy→FEM force return in the explicit symbiotic loop.

## Phase K Results (time-sync causal test on J3)

Full write-up: `RN011_K_report.md`

| Branch | max E | creation | R_E | Verdict |
|--------|------:|---------:|----:|---------|
| **K0** lag (F^n→FEM n+1) | 5.46e7 | +5.51e7 | O(10²) | EXPLODE |
| **K1** sync (F^n→FEM n) | 3.15e-3 | ~0 | O(10⁻³) | **BOUNDED** |

**Causal conclusion:** one-step lag is necessary for the minimal-model explosion; same-layer consumption removes it. Spatial map remains `P_map=P_proxy`. Formal solver default **not** changed — design decision required before BR1 port.
