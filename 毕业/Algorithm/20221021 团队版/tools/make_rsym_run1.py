# -*- coding: utf-8 -*-
"""
由已烟测通过的 brazil_rsym_s1.inp 派生第一轮正式算例 brazil_rsym_run1.inp。

改动（只动两处，其余与 s1 逐字节相同）：
  1) *MaterialParticle 第 11 列 0.3 -> 0.8
     理由：对照基准旧 Case C(*MaterialSph) 同一列为 0.8（目录名 _zeta08 即此值），
           本项目 goal 是与该基准同口径比较，不得引入第二变量。
  2) *step 1 -> *step 750000
     理由：旧 Case C dt=1.325627e-9 s/step，破坏(Uy~0.72mm)发生在 539000~579000 步，
           峰值 @572000(Uy=0.758mm)。新模型实测 dt=1.126187e-9 s/step，
           达到同一 Uy 需 0.758e-3/1.126187e-9 = 673000 步；
           取 750000 步 => Uy=0.845mm，充分越过峰后（旧基准停在 Uy=0.774mm）。
"""
import sys, io, shutil, os

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

D = r"D:\WK\毕业\Algorithm\20221021 团队版\2026-10-02-FemDem-三维FEM-DEM"
SRC = os.path.join(D, "brazil_rsym_s1.inp")
DST = os.path.join(D, "brazil_rsym_run1.inp")

shutil.copyfile(SRC, DST)
txt = open(DST, encoding="utf-8").read()
lines = txt.split("\n")
print("lines:", len(lines))

n1 = 0
for i, L in enumerate(lines):
    if L.startswith("*MaterialParticle"):
        vals = lines[i + 1].rstrip(",").split(",")
        print("  MaterialParticle 原第11列 =", vals[10])
        vals[10] = "0.8"
        lines[i + 1] = ",".join(vals) + ","
        print("  MaterialParticle 新第11列 =", vals[10])
        print("  ->", lines[i + 1][:150])
        n1 += 1

n2 = 0
for i, L in enumerate(lines):
    if L.strip().startswith("*step"):
        print("  *step 原 =", L.strip(), " -> *step 750000")
        lines[i] = "*step 750000"
        n2 += 1

assert n1 == 1, f"MaterialParticle 出现 {n1} 次"
assert n2 == 1, f"*step 出现 {n2} 次"

open(DST, "w", encoding="utf-8", newline="\n").write("\n".join(lines))
print("written:", DST, os.path.getsize(DST), "bytes")

# 回读校验
chk = open(DST, encoding="utf-8").read()
assert "0.3,5e6" not in chk.split("*MaterialParticle")[1][:200], "第11列未改成功"
print("OK: 第11列已对齐为 0.8；step=750000")
