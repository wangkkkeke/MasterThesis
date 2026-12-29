# -*- coding: utf-8 -*-
"""
把压板整体挪开 2 mm，跑 1 步，用 stdout 里的「FEM面粘结」数把**侧向分量**分离出来：
    侧向 FEM 面粘结 = 撤板后面粘结数
    压板贡献       = 原模型面粘结数 - 侧向
（撤板不动 DEM 颗粒，也不动左右 FEM 扇，所以只剩侧向 FEM 界面参与粘结。）
"""
import re
import sys
import io
import subprocess
from pathlib import Path

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

ROOT = Path(__file__).resolve().parents[1]
D = ROOT / "2026-10-02-FemDem-三维FEM-DEM"
SRC = D / "brazil_lat_s11.inp"
DST = D / "brazil_lat_s11_noplate.inp"
SHIFT = 0.002

lines = SRC.read_text(encoding="utf-8").split("\n")


def block_ids(tag):
    """取 *NSET,NSET=tag 后面到下一个 '*' 之间的所有 id"""
    i = next(k for k, L in enumerate(lines) if L.startswith(f"*NSET,NSET={tag}"))
    ids = []
    k = i + 1
    while k < len(lines) and not lines[k].startswith("*"):
        for t in lines[k].replace(",", " ").split():
            try:
                ids.append(int(t))
            except ValueError:
                pass
        k += 1
    return set(ids)


top = block_ids("plate_top")
bot = block_ids("plate_bot")
print(f"plate_top 节点 {len(top)} 个, plate_bot 节点 {len(bot)} 个")

iNODE = next(k for k, L in enumerate(lines) if L.startswith("*NODE"))
k = iNODE + 1
nshift = 0
while k < len(lines) and not lines[k].startswith("*"):
    parts = lines[k].rstrip(",").split(",")
    if len(parts) >= 4:
        try:
            nid = int(parts[0])
        except ValueError:
            k += 1
            continue
        if nid in top:
            parts[2] = f"{float(parts[2]) + SHIFT:.12f}"
            nshift += 1
        elif nid in bot:
            parts[2] = f"{float(parts[2]) - SHIFT:.12f}"
            nshift += 1
        lines[k] = ",".join(parts) + ","
    k += 1
print(f"位移d {nshift} 个压板节点: ±{SHIFT*1e3:.1f} mm")

j = next(k for k, L in enumerate(lines) if L.startswith("*step"))
lines[j] = "*step 1"
lines[0] = ("// 侧向 FEM 面粘结分离用：压板整体挪开 2 mm，DEM 颗粒与左右 FEM 扇不动\n"
            + lines[0])
DST.write_text("\n".join(lines), encoding="utf-8", newline="\n")
print(f"written {DST.name}")

p = subprocess.run([str(D / "FemDem.exe")], input="brazil_lat_s11_noplate.inp\n",
                   capture_output=True, text=True, cwd=str(D), timeout=900)
out = (p.stdout or "") + (p.stderr or "")
(D / "_lat_noplate_stdout.log").write_text(out, encoding="utf-8")
m = re.search(r"颗粒总数 (\d+), 颗粒粘结 (\d+), FEM面粘结 (\d+)", out)
print("\n=== 撤板后 ===")
print(m.group(0) if m else "(未找到统计行)")
m0 = re.search(r"颗粒总数 (\d+), 颗粒粘结 (\d+), FEM面粘结 (\d+)",
               (D / "_lat_s11_stdout.log").read_text(encoding="utf-8", errors="ignore"))
print("=== 原模型 ===")
print(m0.group(0) if m0 else "(未找到统计行)")
if m and m0:
    print(f"\n=> 侧向 FEM 面粘结 = {int(m.group(3))}")
    print(f"=> 压板贡献       = {int(m0.group(3)) - int(m.group(3))}")
