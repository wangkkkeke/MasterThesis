# -*- coding: utf-8 -*-
"""
方案 A / B 实施设计：只读参数估算（不启动任何 FEM-DEM 计算）

用途：为「方案 A/B 实施设计比较」提供可复现的一阶量级估算。
所有输入均取自 Workspace 内既有文件（只读），输出为解析估算，非计算结果。

来源：
  SENDB_beta0_channel_cal_gap0.inp          材料/边界/时间步关键字
  sendb_beta0_gap0.geo                      几何
  out-...gap0/z-time-step.dat               实测 dt
  out-...gap0/z-elem-info.dat               单元尺寸
  out-...gap0/zConsolePrint...dat           实测墙钟耗时
  inp数据格式文件5.8.md                     关键字语义
  TPB_mixed_mode_lit/14_..._P2.csv          文献 Pcr
  TPB_mixed_mode_lit/01_文献逐篇精读.md     文献 E, nu, 速率

不读取 zmhis / zMonitor 的 30 万步力时序（用户本轮明确不再分析）。
"""
import math, json, os

OUT = os.path.dirname(os.path.abspath(__file__))

# ---------------------------------------------------------------- 输入（只读核实）
L, W, B = 0.180, 0.090, 0.072       # m  geo:17-19
a, d, tn = 0.036, 0.045, 0.0008    # m  geo:20-22
pad_hx, pad_h = 0.006, 0.008       # m  geo:23-24
rho_s, E_s, nu_s = 2300.0, 3.9e9, 0.261   # INP:25799
rho_steel = 7800.0                 # INP:25803/25807/25811
g = 9.81                           # 手册 5.8 :152-153；先例 poly_fill_box.inp:29345
v_load = 0.01                      # INP:25834 (实际速度，注释 0.001 已过时)
dt = 5.573638e-09                  # z-time-step.dat / zmhis 首行
nstep_ref = 300000                 # INP:25878
t_ref = nstep_ref * dt
wall_ref_min = 83.0                # 控制台 09:36:03 -> 10:59:03
hmin, hav = 0.000582, 0.005272     # z-elem-info.dat
Pcr_kN = [5.36, 5.845, 5.366, 5.607, 5.345]   # 14_SENDB_Table1_实验对照_P2.csv beta=0
v_exp = 0.03 / 1000 / 60          # 0.03 mm/min -> m/s

lines = []
def emit(s=""):
    lines.append(s)
    print(s)

# ---------------------------------------------------------------- 1 几何与自重
V_spec = L * W * B - tn * a * B
m_spec = rho_s * V_spec
W_self = m_spec * g
V_pad = (2 * pad_hx) * pad_h * B
m_pad = rho_steel * V_pad
W_pad = m_pad * g
R_support = W_self / 2.0           # 对称静力：每支座反力

emit("A. 几何 / 自重（方案 A 物理前提）")
emit("-" * 66)
emit(f"  试件净体积 V = L*W*B - tn*a*B = {V_spec:.6e} m^3")
emit(f"  试件质量   m = rho*V            = {m_spec:.4f} kg   [rho=2300 为团队设定, 文献未给密度]")
emit(f"  试件自重   W = m*g              = {W_self:.3f} N    [g=9.81]")
emit(f"  单块垫块   m_pad                = {m_pad:.4f} kg / W_pad = {W_pad:.3f} N")
emit(f"  静力每支座反力 R = W/2          = {R_support:.3f} N")
emit(f"  文献 beta=0 Pcr 均值            = {sum(Pcr_kN)/len(Pcr_kN):.4f} kN (n={len(Pcr_kN)})")
emit(f"  自重 / Pcr                      = {W_self/(sum(Pcr_kN)/len(Pcr_kN)*1000)*100:.4f} %")
emit(f"  --> 真实重力下每支座能自然达到的上限约 {R_support:.2f} N。")
emit("      Fseat 门槛与所需重力放大倍数（方案 D 曾试算的三档）:")
for fs in [10.0, 20.0, 50.0, 100.0]:
    ratio = fs / R_support
    flag = "真实 g 可达" if ratio <= 1.0 else f"须放大 g 至 {ratio:.2f}x（禁止）"
    emit(f"        Fseat={fs:>6.1f} N -> g 需 >= {g*ratio:>7.2f} m/s^2 : {flag}")
emit("      [已证实 约束] 手册 5.8 :567-569 存在 *CentrifugalloadingMethod (g'=g*Fclm)")
emit("      与 :571-573 *ScaleMass (<=100, 推荐5) 两种'加速'开关; 用户已明确禁止")
emit("      为快速建立支座力而随意增大重力 -> 首轮短算须显式禁用这两项。")
emit("")

# ---------------------------------------------------------------- 2 应力波 / 时间尺度
# 三维纵波速
cL = math.sqrt(E_s * (1 - nu_s) / (rho_s * (1 + nu_s) * (1 - 2 * nu_s)))
c1 = math.sqrt(E_s / rho_s)        # 一维杆波速
t_cross_W = W / cL                 # 波穿过梁高
t_cross_L = L / cL
t_round = 2 * W / cL
# 自由落体到 1 um / 沉降量
t_free_1um = math.sqrt(2 * 1e-6 / g)
# 一阶弯曲周期估算（简支梁，跨 2d=0.09m，矩形截面 B x W，含缺口近似不修正）
I = B * W**3 / 12.0
A = B * W
EI = E_s * I
Lspan = 2 * d
omega1 = (math.pi / Lspan)**2 * math.sqrt(EI / (rho_s * A))
T1 = 2 * math.pi / omega1
# 阻尼衰减：itype=2 FLAC 局部阻尼，非粘性比例阻尼；只给量级：按 n 个一阶周期
emit("B. 时间尺度（显式动力学下重力就位）")
emit("-" * 66)
emit(f"  三维纵波速 cL = sqrt(E(1-nu)/(rho(1+nu)(1-2nu))) = {cL:.1f} m/s")
emit(f"  一维杆波速 c1 = sqrt(E/rho)                        = {c1:.1f} m/s")
emit(f"  穿越梁高 W=0.09 m     t = W/cL = {t_cross_W:.3e} s = {t_cross_W/dt:,.0f} 步")
emit(f"  穿越全长 L=0.18 m     t = L/cL = {t_cross_L:.3e} s = {t_cross_L/dt:,.0f} 步")
emit(f"  梁高往返 2W           t        = {t_round:.3e} s = {t_round/dt:,.0f} 步")
emit(f"  简支梁一阶弯曲周期 T1 (跨 2d=0.09m) = {T1:.3e} s = {T1/dt:,.0f} 步")
emit(f"  自由落体下降 1 um 用时          = {t_free_1um:.3e} s = {t_free_1um/dt:,.0f} 步")
emit(f"  现有 gap0 全算例: {nstep_ref} 步 / {t_ref:.3e} s / 实测约 {wall_ref_min:.0f} min 墙钟")
emit(f"  --> 现有整条轨迹的物理时长仅 {t_ref/T1:.2f} 个 T1, 或 {t_ref/t_round:.1f} 次梁高往返")
emit("")

# ---------------------------------------------------------------- 3 就位步数与成本
emit("C. 就位段步数 / 墙钟成本（按实测 83 min / 300k 步线性外推）")
emit("-" * 66)
rate = wall_ref_min / nstep_ref    # min/step
scen = [
    ("5 x 2W 往返",        5 * t_round),
    ("10 x 2W 往返",      10 * t_round),
    ("1 x T1",              T1),
    ("5 x T1",          5 * T1),
    ("10 x T1",        10 * T1),
    ("20 x T1",        20 * T1),
]
emit(f"  {'场景':<18}{'物理时间(s)':>14}{'步数':>14}{'墙钟(min)':>13}{'占现有算例':>12}")
cost = []
for name, t in scen:
    n = int(round(t / dt))
    wm = n * rate
    cost.append({"scenario": name, "t_s": t, "steps": n, "wall_min": wm,
                 "frac_of_gap0": n / nstep_ref})
    emit(f"  {name:<18}{t:>14.3e}{n:>14,}{wm:>13.1f}{n/nstep_ref:>11.2f}x")
emit("  [说明] FLAC 局部阻尼(0.7)非粘性比例阻尼, 无法解析给出精确衰减时间;")
emit("          上表为'达到准静态所需振荡周期数'的敏感性包络, 不是预测值。")
emit(f"  [关键] 若需 10 x T1 就位, 仅就位段就约 {10*T1/dt:,.0f} 步 = {10*T1/dt*rate:.0f} min,")
emit(f"          已与整条 gap0 断裂算例(300k 步/83 min)同量级 -> 成本不可忽略。")
emit("")

# ---------------------------------------------------------------- 4 正式加载段区间
# 文献 Pcr 与当前峰值之比
Pcr_mean_N = sum(Pcr_kN) / len(Pcr_kN) * 1000
F_end_gap0 = 211.21                # 已证实末态加载端 Monitor Fy（来自上一轮扫描结果）
U_end_gap0 = v_load * t_ref
emit("D. 正式加载段剩余区间（准静态速率与峰载量级）")
emit("-" * 66)
emit(f"  试验速率 0.03 mm/min = {v_exp:.3e} m/s；模型 v_load = {v_load:.3e} m/s = {v_load/v_exp:,.0f}x 试验")
emit(f"  gap0 末态: Uy_end = v_load * t_end = {U_end_gap0:.3e} m = {U_end_gap0*1e6:.2f} um")
emit(f"            Fl_end = {F_end_gap0:.2f} N (Monitor 通道, 非 Pcr)")
emit(f"  文献 beta=0 Pcr 均值 = {Pcr_mean_N:,.1f} N")
emit(f"  --> 若按线弹性比例外推(仅量级参照, 非预测): 达 Pcr 量级需 t ≈ {t_ref*Pcr_mean_N/F_end_gap0:.3e} s")
emit(f"      = {nstep_ref*Pcr_mean_N/F_end_gap0:,.0f} 步 = {nstep_ref*Pcr_mean_N/F_end_gap0*rate/60:.1f} h 墙钟(同速)")
emit("  [已证实 上一轮] gap0 全程 damage_volume=0, 7 帧 VTK 全场 Damage/plastic 全零, 未起裂未达峰。")
emit("  [结论] '足够后续加载区间'是独立于就位方案的硬约束: 光解决就位不足以得到 Pcr。")
emit("")

# ---------------------------------------------------------------- 5 压头初始间隙
emit("E. 压头初始位置 / 接触过程设计量")
emit("-" * 66)
for gap_um in [1, 5, 10, 50, 100, 200]:
    gm = gap_um * 1e-6
    t_app = gm / v_load
    emit(f"  压头初始正间隙 {gap_um:>4} um -> 以 {v_load} m/s 走完需 {t_app:.3e} s = {t_app/dt:>12,.0f} 步 = {t_app/dt*rate:>7.1f} min")
emit(f"  对照: 0.2 mm 初始重叠(旧版, 已废弃) = 200 um")
emit(f"  自重弹性压缩量级估计: delta ~ W*L/(E*A) = {W_self*L/(E_s*L*B):.3e} m = {W_self*L/(E_s*L*B)*1e6:.4f} um (整体压缩粗估)")
emit("  [设计原则] gap_head 须 > 就位段试件顶面位移 + 数值接触容差, 且远小于 200 um;")
emit("             但按 0.01 m/s 走完间隙本身即消耗可观步数 -> 需分阶段切换速度, 而非'压头一开始就匀速下行'。")
emit("")

# ---------------------------------------------------------------- 6 R3 口径
emit("F. 就位段 R3 相容性口径（区分通道自洽与真实平衡）")
emit("-" * 66)
emit("  就位段(压头未接触)理论竖向力平衡应为: FL + FR + W_self (+W_pad) ≈ 0 (无惯性)")
emit(f"  静力期望: |FL|≈|FR|≈{R_support:.2f} N；Fl≈0")
emit("  --> 上一轮 eta=|Fl+FL+FR|/max(|Fl|,|FL+FR|) 在就位段会因 Fl≈0 而恒≈1；")
emit("      该指标是为'三点均已接触的加载段'设计的, 不可直接套用到就位段。")
emit("  就位段应改用: eta_seat = |FL + FR + W_self| / W_self  (仅 Monitor 通道自洽指标)")
emit("  [未知] Monitor Fy 是否含重力体力/阻尼/约束贡献 -> eta_seat 只是通道相容性, 非真实动力平衡残差。")
emit("")

emit("G. 分阶段机制（手册 5.8 :759-876，只读核对）")
emit("-" * 66)
emit("  可用命令: *solve(平衡自动终止, 配 *setAccuracy) / *save *.sav / *restore *.sav")
emit("            *step N / *setvelzero / *setdispzero / *settimezero / *initvel")
emit("            *move elemSetName dx dy dz / *modifyMat")
emit("  历史用例: *solve 多配 *setAccuracy 1e-15, 用于地应力平衡/开挖; 本次 Workspace 内")
emit("            无 '运行中切换 *FixBoundary 速度' 的先例。")
emit("  [有条件支持] 阶段切换最稳妥实现 = 两个独立 INP + *restore 重启动,")
emit("                而非单 INP 内改速度(*FixBoundary 为常值, 手册无运行时改速度命令)。")
emit("  [未知] *restore 能否恢复接触状态/Monitor 累积量; 能否在新 INP 重写 FixBoundary 速度;")
emit("        CalulationType=1 + GPU(build 8.6.02) 下 *solve/*restore 是否全部可用。")
emit("  [已证实 风险] z-damp.dat: DampContact = 0,0,0 (关闭); 手册 :550-556 明确")
emit("        '只有模拟中涉及接触碰撞, 才需要设置' -> 重力就位是接触主导, 接触阻尼缺失")
emit("        可能延长支座振荡衰减, 直接放大 C 段就位成本不确定性。")
emit("")

# ---------------------------------------------------------------- 7 输出
with open(os.path.join(OUT, "planAB_design_estimates.txt"), "w", encoding="utf-8") as f:
    f.write("\n".join(lines) + "\n")

summary = {
    "inputs": {"rho_specimen": rho_s, "E": E_s, "nu": nu_s, "rho_steel": rho_steel,
               "g": g, "v_load": v_load, "dt": dt, "nstep_gap0": nstep_ref,
               "t_gap0_s": t_ref, "wall_gap0_min": wall_ref_min,
               "hmin": hmin, "hav": hav, "Pcr_kN_beta0": Pcr_kN},
    "derived": {"V_spec_m3": V_spec, "m_spec_kg": m_spec, "W_self_N": W_self,
                "m_pad_kg": m_pad, "W_pad_N": W_pad, "R_support_steady_N": R_support,
                "cL_m_s": cL, "c1_m_s": c1, "T1_s": T1, "t_round_2W_s": t_round,
                "Pcr_mean_N": Pcr_mean_N, "v_exp_m_s": v_exp,
                "speedup_vs_experiment": v_load / v_exp,
                "Uy_end_gap0_m": U_end_gap0},
    "seating_cost": cost,
    "head_gap_cost": [{"gap_um": gu, "steps": int(round(gu*1e-6/v_load/dt)),
                       "wall_min": gu*1e-6/v_load/dt*rate} for gu in [1,5,10,50,100,200]],
    "Fseat_gravity_factor": [{"Fseat_N": fs, "g_required_m_s2": g*fs/R_support,
                              "factor": fs/R_support}
                             for fs in [10.0, 20.0, 50.0, 100.0]],
}
with open(os.path.join(OUT, "planAB_design_estimates.json"), "w", encoding="utf-8") as f:
    json.dump(summary, f, ensure_ascii=False, indent=2)

emit("WROTE planAB_design_estimates.txt / .json")
