# -*- coding: utf-8 -*-
"""对比旧版 Case C 基准与新随机模型，标定 dt / 加载速率 / 需要跑的步数。"""
import sys, io
import numpy as np
import pandas as pd

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

ROOT = r"D:\WK\毕业\Algorithm\20221021 团队版"
OLD = ROOT + r"\团队版-2026-09-18\团队版-2026-09-18\out-brazil_symbiotic_sigt5_plate20_zeta08"
NEW = ROOT + r"\2026-10-02-FemDem-三维FEM-DEM\out-brazil_rsym_s1"

def rd(p):
    df = pd.read_csv(p)
    df.columns = [c.strip() for c in df.columns]
    return df

# ---------- 旧 Case C ----------
bd = rd(OLD + r"\z-BD-brazil_symbiotic.csv")
print("=== 旧 Case C (out-brazil_symbiotic_sigt5_plate20_zeta08) ===")
print("cols:", list(bd.columns))
print("n rows:", len(bd), " step range:", bd["step"].min(), "~", bd["step"].max())
ipk = bd["Fy(N)"].idxmax()
print("peak: step=%d t=%.6e Uy=%.6e Fy=%.6f sigma=%.6e" %
      (bd.loc[ipk, "step"], bd.loc[ipk, "step"], bd.loc[ipk, "Uy(m)"],
       bd.loc[ipk, "Fy(N)"], bd.loc[ipk, "sigma(Pa)"]))
print(bd.iloc[max(0, ipk - 3):ipk + 4].to_string(index=False))

mon = rd(OLD + r"\zMonitor-Node-plate_top.csv")
print("\nmonitor head:")
print(mon.head(3).to_string(index=False))
# dt 标定
n = min(len(mon), 5000)
sl = slice(None, n)
dt = np.polyfit(mon["nhcstep"].values[sl], mon["t_mech(s)"].values[sl], 1)[0]
print("dt = %.6e s/step  (from first %d monitor rows)" % (dt, n))
t_peak = bd.loc[ipk, "step"] * dt
print("t at peak = %.6e s ;  Uy abs at peak = %.6e m" % (t_peak, abs(bd.loc[ipk, "Uy(m)"])))
print("monitor Vy mean:", mon["Vy(m/s)"].mean())
print("V(V) max:", mon["V(m/s)"].max())

# 前面若干步的 V 峰值演化 -> 判断是否爆速
for s in [100, 1000, 5000, 20000, 100000, 300000, bd.loc[ipk, "step"]]:
    sub = mon[mon["nhcstep"] <= s]
    if len(sub):
        print("  step<=%-7d  maxV=%9.3e  Fy=%12.4f  Uy=%.4e" %
              (s, sub["V(m/s)"].max(), sub["Fy(N)"].iloc[-1], abs(sub["Uy(m)"].iloc[-1])))

# ---------- 新 s1 烟测 ----------
print("\n=== 新随机模型 s1 烟测 ===")
for f in ["z-time-step.dat", "z-elem-info.dat", "z-damp.dat"]:
    print("--", f)
    with open(NEW + "\\" + f, encoding="utf-8", errors="replace") as fh:
        print(fh.read().strip())
with open(ROOT + r"\团队版-2026-09-18\团队版-2026-09-18\out-brazil_symbiotic_sigt5_plate20_zeta08\z-elem-info.dat",
          encoding="utf-8", errors="replace") as fh:
    print("-- 旧 z-elem-info.dat\n" + fh.read().strip())
