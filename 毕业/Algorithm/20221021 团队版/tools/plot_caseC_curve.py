# -*- coding: utf-8 -*-
"""把旧 Case C 的 z-BD 与 plate_top monitor 对齐，看清 Fy 曲线形状与峰值口径。"""
import sys, io, re
import numpy as np
import pandas as pd

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

ROOT = r"D:\WK\毕业\Algorithm\20221021 团队版"
OLD = ROOT + r"\团队版-2026-09-18\团队版-2026-09-18\out-brazil_symbiotic_sigt5_plate20_zeta08"


def rd(p):
    df = pd.read_csv(p)
    df.columns = [c.strip() for c in df.columns]
    return df


bd = rd(OLD + r"\z-BD-brazil_symbiotic.csv")
mon = rd(OLD + r"\zMonitor-Node-plate_top.csv")

print("=== z-BD 摘要 ===")
print("rows=%d step %d~%d" % (len(bd), bd["step"].min(), bd["step"].max()))
print("max Fy = %.3f @ step %d (Uy=%.6e)" %
      (bd["Fy(N)"].max(), bd.loc[bd["Fy(N)"].idxmax(), "step"],
       bd.loc[bd["Fy(N)"].idxmax(), "Uy(m)"]))

# BD 的等距文本剖面
print("\n=== z-BD Fy vs Uy (每 10 行取 1) ===")
print("step      Uy(mm)     Fy(N)      sigma(MPa)")
for i in range(0, len(bd), 10):
    r = bd.iloc[i]
    print("%-9d %9.5f %11.2f %11.3f" % (r["step"], r["Uy(m)"] * 1e3, r["Fy(N)"], r["sigma(Pa)"] / 1e6))

print("\n=== z-BD 峰后 30 行 ===")
ipk = bd["Fy(N)"].idxmax()
print(bd.iloc[ipk:ipk + 30].to_string(index=False))

# monitor 对齐：把 BD step 上的 monitor Fy 取出来对比
print("\n=== monitor 在 BD 相同步上的 Fy (不是同一口径?) ===")
m = mon.set_index("nhcstep")
bd_state = bd["step"].values
sel = np.intersect1d(bd_state, m.index.values)
sel = sel[sel <= 584000]
print("step        Fy_BD       Fy_mon      ratio")
for s in sel[::10]:
    fb = bd.loc[bd["step"] == s, "Fy(N)"].values[0]
    fm = m.loc[s, "Fy(N)"]
    print("%-11d %11.2f %11.2f %8.3f" % (s, fb, fm, (fm / fb if fb else np.nan)))

print("\n=== monitor Fy 的全局最大 ===")
print("max Fy_mon = %.3f @ step %d" % (mon["Fy(N)"].max(), mon.loc[mon["Fy(N)"].idxmax(), "nhcstep"]))
print("max V = %.4g  (monitor 只记 plate_top 一个节点)" % mon["V(m/s)"].max())

# 提取 console 速率
print("\n=== 旧 console 速率采样 ===")
pat = re.compile(r"step:\s+(\d+)\s+(\S+ \S+)\s+time:\s+([\d.]+)s")
vpat = re.compile(r"速度:\s+(\S+)\s+次/秒\s+得分:\s+(\S+)\s+万次/秒\s+单元:\s+(\d+)")
lines = open(OLD + r"\zConsolePrint-brazil_symbiotic.dat", encoding="utf-8", errors="replace").read().splitlines()
rows = []
cur = {}
for L in lines:
    m1 = pat.search(L)
    if m1:
        if cur:
            rows.append(cur)
        cur = {"step": int(m1.group(1)), "clock": m1.group(2), "time": float(m1.group(3))}
    m2 = vpat.search(L)
    if m2 and cur:
        cur["rate"] = float(m2.group(2))
        cur["unit"] = int(m2.group(3))
if cur:
    rows.append(cur)
df = pd.DataFrame(rows)
print("console blocks:", len(df))
if len(df) > 1:
    print(df.iloc[::max(1, len(df) // 15)].to_string(index=False))
    # 用 step vs console 真实时钟估算速率
    try:
        from datetime import datetime
        t0 = datetime.strptime(df.iloc[1]["clock"], "%Y/%m/%d %H:%M:%S")
        t1 = datetime.strptime(df.iloc[-1]["clock"], "%Y/%m/%d %H:%M:%S")
        ds = df.iloc[-1]["step"] - df.iloc[1]["step"]
        dsec = (t1 - t0).total_seconds()
        print("\nwall: %d steps in %.0f s -> %.2f steps/s -> %.1f s/1000 steps"
              % (ds, dsec, ds / dsec, 1000 * dsec / ds))
    except Exception as e:
        print("clock parse fail:", e)
