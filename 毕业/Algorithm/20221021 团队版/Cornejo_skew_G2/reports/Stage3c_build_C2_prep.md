# Stage3c：Build 一致性核验与 C2 执行准备

- **模式：** 只读 + 执行准备（**不**创建 C2/C3，**不**启动计算）
- **日期：** 2026-11-26
- **强制约束（用户确认）：** 凡要对 Stage3b 作解释的对照（含 C2），**必须使用最新版 `团队版-2026-11-16`（控制台 8.7.97 / Build 2026-11-16）及同目录接触 DLL**；不得用 8.6.02 / 2026-11-02 冒充。

---

## 1. P0：程序构建身份核验

### 1.1 算例 ↔ 控制台身份 ↔ 本地 EXE 对应

| 算例 | zConsolePrint 版本 / Build | 实际启动路径（证据） | 本地可复现 EXE（SHA256） |
|---|---|---|---|
| **Stage2b** | **8.6.02** / **2026-11-02** | 工作目录证据指向 `2026-11-02-FemDem-团队版`（或与其 **哈希相同** 的 `solver_sandbox`）；控制台 Build 与 11-02 一致 | `...\2026-11-02-FemDem-团队版\FemDem.exe` → `D2F215222CBAD8CDCD04BA9D7B22E2EB3CF4BF5933D6D9ACFD4DD0829EB58060` |
| **A1 探针** | **8.6.02** / **2026-11-02** | **已证实 cwd：** `...\2026-11-02-FemDem-团队版\`（无 stdout 重定向启动）；INP/OUT 同目录创建 | 同上 SHA256（与 sandbox / `stage3c_contact_probe` 拷贝 **相同**） |
| **Stage3b ct11** | **8.7.97** / **2026-11-16** | **V100 远端绝对路径：未知**（未记录远端 cwd）。控制台明确 Build 2026-11-16。打包说明曾写“在 2026-11-02 目录跑”，与控制台 **矛盾** → **不得**按打包说明认定 EXE | 本地对齐候选：`...\团队版-2026-11-16\FemDem.exe` → `4AA98837FD6C79916D1908C33B0943ED3E7F342812DA495F018902339AE9BD9B` |

**要点：** 不得用工作目录名代替控制台 Build。A1 与 Stage3b **不是同一构建**（8.6.02 vs 8.7.97），存在行为差异风险。

### 1.2 EXE / 接触相关 DLL 身份表

#### Build A：2026-11-02（8.6.02）— Stage2b / A1 实际族

目录：`D:\WK\毕业\Algorithm\20221021 团队版\2026-11-02-FemDem-团队版\`

| 文件 | 字节 | SHA256 |
|---|---:|---|
| FemDem.exe | 12772352 | `D2F215222CBAD8CDCD04BA9D7B22E2EB3CF4BF5933D6D9ACFD4DD0829EB58060` |
| Cf3D.dll | 51712 | `15AD92AA4C7C804A062100933997DC4FEDA117CED61BA8DDF52BF366F6D6C36A` |
| Cd3D.dll | 23040 | `DA85A14F02E31DD3F8EB2964701B68A7B5562B40758D34DED888B5C5EA73ACD6` |
| gpu_Cf3D.dll | 2497536 | `94309FB642CA2DC9597BB96CBE6FFDAA4B9F2676C8C4C88A5F5F45F5BD964E51` |
| User_solver.dll | 121344 | `942B6364DC6F9825AF1F32FF1EA1E05939DC919EC519CFC42B114FAA5E5D2B5F` |
| gpu_User_solver.dll | 2677760 | `DFCBF62A031887959F210E12ACCF566145A500264091B1AAF5CC5BBCEF750C1D` |
| Mech.dll | 14848 | `82AD67CB9DF715209488D8E9434F69E69F8E70A06DB5169DB02B9E6C719DCD09` |
| gpu_Mech.dll | 94720 | `186E9BE5843B0E30812CA732EEB4DC1F431357D78DE1D935173F3B0AB79C9299` |
| Exca.dll | 14848 | `D0A6E67AAD8FF0309A6DD6D73B3084D802C818255AEFAE676FC02CB211610C39` |
| gpu_Exca.dll | 73216 | `D5CE3C42AB02B04EB4E63E6913720873A65F85D6FDCC2BCD4D7B49A6AA5A5A75` |

`solver_sandbox` 与 `stage3c_contact_probe` 中 FemDem.exe SHA256 与上表 **完全一致**（拷贝，非另一构建）。

#### Build B：2026-11-16（8.7.97）— Stage3b 对齐 / **C2 强制使用**

目录：`D:\WK\毕业\Algorithm\20221021 团队版\团队版-2026-11-16\`

| 文件 | 字节 | SHA256 |
|---|---:|---|
| FemDem.exe | 12845568 | `4AA98837FD6C79916D1908C33B0943ED3E7F342812DA495F018902339AE9BD9B` |
| Cf3D.dll | 52224 | `E1B3BC7686B8A8C32B28DE9606AA4E0CA952639BCBA5B703C6FD3A63833797E7` |
| Cd3D.dll | 23552 | `4DF3B9258C8EE5607E371E42C2EC62D1D4260A06297172F4FF4A13EFD79A62E0` |
| gpu_Cf3D.dll | 5809664 | `2E93F735571F356A4D978C7B0DB68F34EF74B7B0D8E4DDB9EFB68517E68A7C01` |
| User_solver.dll | 143360 | `DDEF14F76EB3368309AF66DA8C25FC5DD98B65AF7C1429754385D4F813EEA7C9` |
| gpu_User_solver.dll | 4763648 | `D7EAF54DA944E0BB20EC083830A0A39A30A5D6F6E28F191229D1F5ADB1450433` |
| Mech.dll | 14848 | `AF4FABAC4EA0AB8F00302275C2216AFD8612F37E002C0C26A621B996F4AE980B` |
| gpu_Mech.dll | 94720 | `1C11404A92D4D6573E6BB0E38136FBF1FDCD4C087F4ED19CF5C275D030FF08E8` |
| Exca.dll | 14848 | `F6185822280A4D74F53D50DBC10B90A5DF7D86F68ACF6352FE868493408125F8` |
| gpu_Exca.dll | 73216 | `717787CCF0B0589ACD7F68118EDE8D93D7A68A932E2FB1505A4062C6161ACBCF` |

**EXE 与全部上表 DLL 的 SHA256 均与 11-02 不同。** 接触 DLL（Cf3D / gpu_Cf3D 等）不可混用。

### 1.3 8.7.97 vs 8.6.02 行为差异风险

| 风险项 | 说明 |
|---|---|
| 构建身份 | Stage3b=8.7.97；A1=8.6.02 → A1 结果 **不能**直接当作 Stage3b 同构建对照 |
| 接触 DLL | Cf3D / gpu_Cf3D 等哈希全不同 → 接触检测/力计算实现可能不同 |
| 打包说明偏差 | `pack_v100_stage3b/RUN_v100.txt` 写在 11-02 目录跑，但 Stage3b 控制台是 11-16 → 远端实际用了更新构建 |
| C2 约束 | **必须**在 `团队版-2026-11-16` 下启动，跑后核对控制台仍为 **8.7.97 / Build 2026-11-16**；否则该支作废 |

---

## 2. P1：修订后的对照方案

| 支 | 状态 | 唯一变更 | Build |
|---|---|---|---|
| **C2** | **优先（待授权）** | 保留 `*DectionContactForce`，**2→1**；**不**加 alg | **强制 11-16 / 8.7.97** |
| **C1** | **暂缓** | 手册拼写 `*DetectionContactForce`，值仍 2 | （若日后做，同样建议 11-16） |
| **C3** | 后续 | 在 **C2 成功配置**上仅加 `*ContactDetectionAlgorithm=24` | **强制 11-16 / 8.7.97** |

### 2.1 参数差异表（相对 A1 / Stage3b）

| 项 | Stage3b | A1 | **C2（拟）** | **C3（拟）** |
|---|---|---|---|---|
| Build | 8.7.97 | 8.6.02 | **8.7.97** | **8.7.97** |
| 几何/网格/粒子 | v01b overlap | 同 Stage3b | **同 Stage3b** | 同 |
| `sig_t` / `tau_s` | 40e6 | **1e12** | **1e12（A1 非破坏）** | 1e12 |
| `FullContact` | 1 | 1 | 1 | 1 |
| `DectionContactForce` | **2** | **2** | **1** | **1** |
| `ContactDetectionAlgorithm` | 无 | 无 | **无** | **24** |
| 接触本构及其他 | Stage3b | 同 | 同 | 同 |
| 目录 | Stage3b OUT | `stage3c_contact_probe/` | 独立新目录 | 独立新目录 |
| 覆盖 Stage3b/A1 | — | 否 | **否** | **否** |

### 2.2 预期与判读边界

| 结果 | 支持的解释 | 不得推出的结论 |
|---|---|---|
| C2 搜索活动恢复（频率>0 或出现 `z-contact*` 等） | 该 **8.7.97** 构建下取值 **2 vs 1** 行为不同 | **不**证明垫块–DEM Fn 已建立 |
| C2 仍为 0，C3 恢复 | **alg=24** 对当前模型接触搜索重要 | 仍须标「未直接观测接触对」若无对/Fn |
| C2、C3 均为 0 | 继续查对象类型、接触组、平垫–球范围、输出机制 | 不得用 Fy/Ecn/Es/bond 冒充 Fn |
| 任何支无直接接触对/Fn | 保留 **「未直接观测接触对」** | — |

禁止替代 Fn：`Monitor Fy`、`Ecn/Ect`、`Es`、DEM–DEM `bond normal_force`。

---

## 3. P2：执行准备清单（未执行）

### 3.1 启动前必查

1. 工作目录 = `D:\WK\毕业\Algorithm\20221021 团队版\团队版-2026-11-16\`
2. `FemDem.exe` SHA256 = `4AA98837…AE9BD9B`
3. 同目录 `Cf3D.dll` / `gpu_Cf3D.dll` 等 SHA256 与 §1.2 Build B 表一致
4. Virbox 已登录；**不重定向 stdout** 启动（避免空转）
5. 独立 OUT 名；跑完核对控制台头为 **8.7.97 / Build 2026-11-16**

### 3.2 输入复用结论

| 资源 | 可否复用 | 说明 |
|---|---|---|
| Stage3b **几何/网格/粒子排列**（INP 中节点、单元、excav 区、垫块） | **可** | C2 以 Stage3b INP 为底稿复制 |
| Stage3b **材料键强** | **否（故意改）** | 用 A1 的 `sig_t=tau_s=1e12` |
| Stage3b **接触关键字取值 2** | **否（C2 因子）** | 改为 1 |
| Stage3b / A1 **已有 OUT / 粒子状态 VTK** | **不作为 restart 初值** | 新算从 step1 + `*excavate`；不覆盖旧 OUT |
| A1 的 8.6.02 二进制 | **不可用于对 Stage3b 解释的 C2** | 仅作历史对照 |

### 3.3 拟目录（授权后再建）

- `Cornejo_skew_G2/stage3c_contact_probe/C2_Dection_v1_b1116/`
- `Cornejo_skew_G2/stage3c_contact_probe/C3_Dection_v1_alg24_b1116/`（C2 后再议）

### 3.4 执行记录（已完成 C2）

- 目录：`stage3c_contact_probe/C2_Dection_v1_b1116/`
- INP：`Cornejo_stage3c_C2_Dection_v1.inp`
- 启动：`团队版-2026-11-16\run_C2.bat`（无 stdout 重定向）
- 控制台身份：**8.7.97 / Build 2026-11-16**（已核对）
- OUT：已归档至 C2 目录下 `out-Cornejo_stage3c_C2_Dection_v1/`

---

## 4. C2 结果判读（8.7.97）

| 项 | C2（Dection=1，无 alg） | Stage3b / 旧 A1（Dection=2）对照 |
|---|---|---|
| Build | **8.7.97** | Stage3b=8.7.97；旧 A1=8.6.02 |
| 接触搜索频率 | **有活动**：62 段中 **9** 段非零；max≈62.5 次/秒；本段次数合计 9 | Stage3b/旧 A1：**恒 0** |
| `z-contact.dat` / `z-contact-search_range.dat` | **出现** | Stage3b/旧 A1：**缺失** |
| Ecn / Ect / Es | **仍为 0 / ≈0** | 同为 0 / ≈0（旧 A1） |
| broken / damage_volume | **0 / 0** | — |
| Monitor Fy | 末态≈4.0e4 N，maxabs≈6.3e4 N | **禁止当 Fn** |
| 接触对 / Fn 时序 | **无 → 未直接观测接触对** | 同 |

**判读（按既定原则）：**  
C2 搜索活动恢复 + `z-contact*` 出现 → **支持在 8.7.97 下取值 2 与取值 1 行为不同**。  
**不能**证明垫块–DEM 接触 Fn 已建立（Ecn=0；无接触对/Fn 通道）。

### 4.1 C3 结果（已完成，8.7.97）

| 项 | C2（Dection=1，无 alg） | C3（+ alg=24） |
|---|---|---|
| Build | 8.7.97 | **8.7.97**（已核） |
| 搜索非零段 / 本段合计 | 9 / 9 | **9 / 9**（同） |
| 搜索频率 max | ≈62.5 | ≈**125**（更高峰值） |
| `z-contact*` | 有 | 有 |
| Ecn / Es | 0 / ≈0 | **0 / ≈0**（未恢复） |
| broken / damage | 0 / 0 | 0 / 0 |
| Monitor Fy end / maxabs | ≈4.01e4 / 6.32e4 | **同数值** |
| 接触对 / Fn | 未直接观测 | **未直接观测** |

**判读：** 在已取 `Dection=1` 的前提下，再加 **alg=24 未使 Ecn/Es 转正**，也未改变“未直接观测接触对”。相对 Stage3b（取值 2、搜索恒 0），**主差异因子仍是取值 1 vs 2**；alg=24 本轮仅表现为早期搜索峰值更高，**不足以单独解释传力缺失**。

下一步若继续：查接触对象类型 / 接触组 / 平垫–球检测范围 / 是否另有 Fn 输出通道；**不**据此进入正式断裂。C1 仍暂缓。
