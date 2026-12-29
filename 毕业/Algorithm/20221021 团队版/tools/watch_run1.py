# -*- coding: utf-8 -*-
"""
第一轮进行中 / 完成后的对照分析。
按【相同压板位移 Uy】对齐（而不是 step），因为新旧模型 dt 不同
(旧 1.325627e-9 s/step，新 1.126187e-9 s/step)，步数不可直接比。

输出：
  1) 同 Uy 下的 z-BD Fy / sigma 对比  -> 宏观刚度与强度
  2) 同 Uy 下的 plate_top monitor Fy 对比 -> 压板侧负载
  3) 颗粒平均速度 avSphV 对比 -> 准静态性（是否失控）
"""
import sys, io, os, re
import numpy as np
import pandas as pd

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

ROOT = r"D:\WK\毕业\Algorithm\20221021 团队版"
OLD = ROOT + r"\团队版-2026-09-18\团队版-2026-09-18\out-brazil_symbiotic_sigt5_plate20_zeta08"
NEW = ROOT + r"\2026-10-02-FemDem-三维FEM-DEM\out-brazil_rsym_run1"

# 用于将 Uy -> 抗拉强度的转换系数（由旧基准 z-BD 反推：sigma/Fy = 489.4 1/m^2）
K_SIG = None


def rd(p):
    df = pd.read_csv(p)
    df.columns = [c.strip() for c in df.columns]
    return df


def load_console(p):
    """console -> DataFrame(step, avV, avSphV, avSigma, rate)"""
    txt = open(p, encoding="utf-8", errors="replace").read()
    rows, cur = [], None
    for L in txt.splitlines():
        m = re.search(r"step:\s+(\d+)\s+(\S+ \S+)\s+time:\s+([\d.]+)s", L)
        if m:
            if cur:
                rows.append(cur)
            cur = {"step": int(m.group(1)), "cpu_s": float(m.group(3))}
            continue
        if cur is None:
            continue
        for key, pat in [("avV", r"avV:\s+(\S+)"),
                         ("avSigma", r"avSigma:\s+(\S+)"),
                         ("avSphV", r"avSphV:\s+(\S+)"),
                         ("rate", r"得分:\s+(\S+)\s+万次/秒")]:
            mm = re.search(pat, L)
            if mm:
                cur[key] = float(mm.group(1))
    if cur:
        rows.append(cur)
    df = pd.DataFrame(rows).sort_values("step")
    return df


bd_n = rd(NEW + r"\z-BD-brazil_rsym_run1.csv")
mon_n = rd(NEW + r"\zMonitor-Node-plate_top.csv")
cs_n = load_console(NEW + r"\zConsolePrint-brazil_rsym_run1.dat")

bd_o = rd(OLD + r"\z-BD-brazil_symbiotic.csv")
mon_o = rd(OLD + r"\zMonitor-Node-plate_top.csv")
cs_o = load_console(OLD + r"\zConsolePrint-brazil_symbiotic.dat")

# Uy 换算系数的确认
row0 = bd_o.iloc[10]
K_SIG = bd_o["sigma(Pa)"].iloc[-1] / bd_o["Fy(N)"].iloc[-1]
print("转换系数 sigma/Fy = %.4f 1/m^2  (即 2/(pi*D*L)，D=0.051, L=%.5f)"
      % (K_SIG, 2.0 / (np.pi * K_SIG * 0.051)))

print("\n=== 进度 ===")
print("本次 run1 : BD 到 step %d, Uy=%.5f mm | console 到 step %d"
      % (bd_n["step"].max(), bd_n["Uy(m)"].max() * 1e3, cs_n["step"].max()))
if "rate" in cs_n:
    print("速率: %.1f s/1000 步 (最近一块)" % (1000 * cs_n["cpu_s"].mean() / 1000 * 1000 / 1000))
    print("cpu_s(每1000步): min=%.1f av=%.1f max=%.1f" %
          (cs_n["cpu_s"].min(), cs_n["cpu_s"].mean(), cs_n["cpu_s"].max()))
    nstep = cs_n["step"].max()
    tot = 750000
    eta_h = cs_n["cpu_s"].mean() * (tot - nstep) / 1000 / 3600
    print("已完成 %d/750000 步, 预计剩余 %.2f 小时" % (nstep, eta_h))

print("\n=== 对照 A：同 Uy 下的 z-BD Fy / 抗拉强度 ===")
print("Uy(mm)   | Fy_new(N)  Fy_old(N)  ratio | sig_new(MPa) sig_old(MPa)")
targets = list(bd_n["Uy(m)"].values)
for uy in targets[::max(1, len(targets) // 25)]:
    rn = bd_n.iloc[(bd_n["Uy(m)"] - uy).abs().idxmin()]
    ro = bd_o.iloc[(bd_o["Uy(m)"] - uy).abs().idxmin()]
    if abs(ro["Uy(m)"] - uy) > 2e-5:
        continue
    ratio = rn["Fy(N)"] / ro["Fy(N)"] if ro["Fy(N)"] else np.nan
    print("%8.5f | %10.2f %10.2f %6.3f | %11.3f %11.3f"
          % (uy * 1e3, rn["Fy(N)"], ro["Fy(N)"], ratio,
             rn["Fy(N)"] * K_SIG / 1e6, ro["Fy(N)"] * K_SIG / 1e6))

print("\n=== 对照 B：同 Uy 下的 plate_top 反力 (monitor) ===")
print("Uy(mm)   | Fy_new(N)     Fy_old(N)    ratio")
mons_n = mon_n.set_index("nhcstep")
mon_n["Uy_abs"] = mon_n["Uy(m)"].abs()
sub = mon_n.iloc[::max(1, len(mon_n) // 25)]
for _, rn in sub.iterrows():
    uy = rn["Uy_abs"]
    ro = mon_o.iloc[(mon_o["Uy(m)"].abs() - uy).abs().idxmin()]
    if abs(abs(ro["Uy(m)"]) - uy) > 2e-6:
        continue
    print("%8.5f | %12.2f %12.2f %7.3f"
          % (uy * 1e3, rn["Fy(N)"], ro["Fy(N)"],
             rn["Fy(N)"] / ro["Fy(N)"] if ro["Fy(N)"] else np.nan))

print("\n=== 准静态性：颗粒平均速度 avSphV 对比 ===")
print("step   | avSphV_new  avSphV_old | (旧 v_limass )")
for s in [1000, 3000, 5000, 10000, 20000, 50000, 100000]:
    a = cs_n[cs_n["step"] <= s]
    b = cs_o[cs_o["step"] <= s]
    if len(a) and len(b) and "avSphV" in cs_n and "avSphV" in cs_o:
        print("%-6d | %10.4g %11.4g |" % (s, a["avSphV"].iloc[-1], b["avSphV"].iloc[-1]))

print("\n=== 准静态性：本轮 avSphV 全场极值 ===")
if "avSphV" in cs_n:
    print("max avSphV = %.4g m/s @ step %d ; 加载速度 = 1.0 m/s ; 比值 = %.3f"
          % (cs_n["avSphV"].max(), cs_n.loc[cs_n["avSphV"].idxmax(), "step"],
             cs_n["avSphV"].max() / 1.0))
if "Ek(J)" in bd_n:
    print("Ek 极值 = %.4g J @ Uy=%.5f mm" %
          (bd_n["Ek(J)"].max(), bd_n.loc[bd_n["Ek(J)"].idxmax(), "Uy(m)"] * 1e3))
