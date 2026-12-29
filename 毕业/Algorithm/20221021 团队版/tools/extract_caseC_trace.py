# -*- coding: utf-8 -*-
"""提取旧 Case C console 里的 avV / avSphV / avSigma 随步数演化，作为第一轮对照模板。"""
import sys, io, re
import numpy as np
import pandas as pd

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

ROOT = r"D:\WK\毕业\Algorithm\20221021 团队版"
p = ROOT + r"\团队版-2026-09-18\团队版-2026-09-18\out-brazil_symbiotic_sigt5_plate20_zeta08\zConsolePrint-brazil_symbiotic.dat"

txt = open(p, encoding="utf-8", errors="replace").read()
rows = []
cur = {}
for L in txt.splitlines():
    m = re.search(r"step:\s+(\d+)\s+(\S+ \S+)\s+time:\s+([\d.]+)s", L)
    if m:
        if cur:
            rows.append(cur)
        cur = {"step": int(m.group(1)), "time": float(m.group(3))}
        continue
    for key, pat in [("avV", r"avV:\s+(\S+)"),
                     ("avSigma", r"avSigma:\s+(\S+)"),
                     ("avSphV", r"avSphV:\s+(\S+)"),
                     ("avSphRho", r"avSphRho:\s+(\S+)"),
                     ("avSphP", r"avSphP:\s+(\S+)"),
                     ("rate", r"得分:\s+(\S+)\s+万次/秒")]:
        mm = re.search(pat, L)
        if mm and cur is not None:
            cur[key] = float(mm.group(1))
if cur:
    rows.append(cur)

df = pd.DataFrame(rows)
df = df.sort_values("step")
print("blocks:", len(df), " step:", df["step"].min(), "~", df["step"].max())
cols = [c for c in ["step", "time", "avV", "avSphV", "avSigma", "avSphP", "rate"] if c in df.columns]
print("\n=== 旧 Case C 全场监测演化 (每 20 块取 1) ===")
print(("%-9s " * len(cols)) % tuple(cols))
for _, r in df.iloc[::20].iterrows():
    print(" ".join("%-9s" % ("%.4g" % r[c] if c != "step" else "%d" % r[c]) for c in cols))

print("\n=== 速率统计 ===")
if "rate" in df:
    print("rate(万次/秒): min=%.3f av=%.3f max=%.3f" % (df["rate"].min(), df["rate"].mean(), df["rate"].max()))

if "avSphV" in df:
    print("\n=== avSphV (平均颗粒速度 m/s) 关键阶段 ===")
    for thr in [1, 1000, 10000, 50000, 100000, 200000, 300000, 400000, 500000, 572000]:
        s = df[df["step"] <= thr]
        if len(s):
            print("  <=%-7d : last avSphV=%.4g  max avSphV=%.4g" %
                  (thr, s["avSphV"].iloc[-1], s["avSphV"].max()))
    print("  全局 max avSphV = %.4g @ step %d" %
          (df["avSphV"].max(), df.loc[df["avSphV"].idxmax(), "step"]))
if "avV" in df:
    print("\n=== avV (节点平均速度 m/s) ===")
    for thr in [1, 1000, 10000, 100000, 300000, 572000]:
        s = df[df["step"] <= thr]
        if len(s):
            print("  <=%-7d : last avV=%.4g  max=%.4g" % (thr, s["avV"].iloc[-1], s["avV"].max()))
