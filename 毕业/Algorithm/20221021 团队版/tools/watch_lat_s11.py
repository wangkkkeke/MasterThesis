# -*- coding: utf-8 -*-
"""
brazil_lat_s11 正式长跑监控：一次给出 步数/Fy/sigma/avSigma/avSphV/断键/v_max/进程/ETA
用法：
    python tools/watch_lat_s11.py                 # 默认 out-brazil_lat_s11
    python tools/watch_lat_s11.py out-brazil_lat_s11_died1200
注意：判死活看输出文件是否推进（zMonitor 每 200 步一行），不要看后台任务状态。
"""
import sys, io, os, re, subprocess
from pathlib import Path

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

ROOT = Path(__file__).resolve().parents[1]
D = ROOT / "2026-10-02-FemDem-三维FEM-DEM"
CASE = sys.argv[1] if len(sys.argv) > 1 else "out-brazil_lat_s11"
OUT = D / CASE
NAME = "brazil_lat_s11"


def last_rows(csv_path, n=6):
    rows = [l.split(",") for l in csv_path.read_text(errors="ignore").strip().split("\n")[1:]]
    return [[float(v) for v in r] for r in rows[-n:]]


def vtk_scalar(path, name):
    tok = open(path, errors="ignore").read().split()
    i = tok.index("POINTS")
    npts = int(tok[i + 1])
    n = npts // 2 if name == "broken" else npts
    j = 0
    while True:
        j = tok.index("SCALARS", j)
        if tok[j + 1] == name:
            break
        j += 1
    k = tok.index("LOOKUP_TABLE", j) + 2
    return [float(t) for t in tok[k:k + n]], npts


bd = OUT / f"z-BD-{NAME}.csv"
if not bd.exists():
    print(f"没有 {bd}，检查用例名"); sys.exit(1)

rows = last_rows(bd, 6)
step, Uy, Fy, sig = rows[-1][0], rows[-1][1], rows[-1][2], rows[-1][3]
base = rows[-5] if len(rows) >= 5 else rows[0]      # 取最近 5 个采样点算斜率
s0, f0 = base[0], base[2]
slope = (Fy - f0) / ((step - s0) / 1000.0) if step != s0 else float("nan")

con = (OUT / f"zConsolePrint-{NAME}.dat").read_text(errors="ignore")
cs = re.findall(r"step:\s+(\d+)", con)
av = re.findall(r"avSigma:\s+([-\d.e+]+)", con)
sv = re.findall(r"avSphV:\s+([-\d.e+]+)", con)
cstep, avsig, avsphv = (int(cs[-1]) if cs else 0,
                        float(av[-1]) if av else float("nan"),
                        float(sv[-1]) if sv else float("nan"))

mon = OUT / "zMonitor-Node-plate_top.csv"
mrows = last_rows(mon, 1)
mstep = mrows[0][0] if mrows else 0

vtks = sorted(OUT.glob(f"{NAME}-dem-bonds-*.vtk"),
              key=lambda p: int(p.stem.split("-")[-1]))
broken, nb = (0, 0)
if vtks:
    b, _ = vtk_scalar(vtks[-1], "broken")
    broken, nb = int(sum(b)), len(b)
vtks = sorted(OUT.glob(f"{NAME}-dem-particles-*.vtk"),
              key=lambda p: int(p.stem.split("-")[-1]))
vmax = float("nan")
if vtks:
    v, _ = vtk_scalar(vtks[-1], "speed")
    vmax = max(v)

proc = subprocess.run(["tasklist", "/FI", "IMAGENAME eq FemDem.exe"],
                      capture_output=True, text=True, errors="ignore").stdout
nproc = proc.count("FemDem.exe")

print("=" * 68)
print(f"[{CASE}]  现在 {__import__('time').strftime('%H:%M:%S')}")
print("=" * 68)
print(f"  z-BD 最新      : step {int(step)}  Uy={Uy*1e3:.3f} mm  Fy={Fy:.2f} N  sigma={sig/1e6:.4f} MPa")
print(f"  近 5k 步斜率   : {slope:+.3f} N/千步")
print(f"  console        : step {cstep}  avSigma={avsig:.4g} Pa  avSphV={avsphv:.4f} m/s")
print(f"  zMonitor       : step {int(mstep)}  (监控频率 200 步/行)")
print(f"  断键 (最新VTK) : {broken}/{nb}   v_max={vmax:.3f} m/s")
print(f"  FemDem 进程数  : {nproc}  (66 MB 空转子进程无害；>1 且内存大要注意抢内存)")
TOTAL = int(re.search(r"\*step (\d+)", (D / f"{NAME}.inp").read_text(errors="ignore")).group(1))
if cstep:
    rate = 21.2 / 1000.0          # s/step 的保守估计，实际看日志
    print(f"  进度           : {cstep}/{TOTAL} 步 ({cstep/TOTAL*100:.1f}%)")

# 旧基准同 Uy 参考
OLD = ROOT / "团队版-2026-09-18/团队版-2026-09-18/out-brazil_symbiotic_sigt5_plate20_zeta08"
oldbd = list(OLD.glob("z-BD*.csv"))
if oldbd:
    orows = last_rows(oldbd[0], 1000)
    ref = min(orows, key=lambda r: abs(r[1] - Uy))
    print(f"  旧基准同 Uy    : Uy={ref[1]*1e3:.3f} mm 处 Fy={ref[2]:.1f} N (sigma={ref[3]/1e6:.3f} MPa) "
          f"→ 本/旧 = {Fy/max(ref[2],1e-9):.2f}×")
