#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Step 1 健康检查：随机 UCS 短程运行的健康度量化。

用法: python tools/step1_health.py <stem> <logfile> [V_LOAD]
输出: 退出状态 / CFL 子步长 / avSphV 序列 / 压板力序列 / 颗粒 NaN /
      V_CM·V_rel,rms / 键与断键统计。
"""
import sys, re
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def read_pts(p):
    lines = p.read_text(encoding="utf-8", errors="ignore").split("\n")
    i = next(k for k, l in enumerate(lines) if l.startswith("POINTS"))
    n = int(lines[i].split()[1])
    vals = []
    for l in lines[i + 1:]:
        vals += l.split()
        if len(vals) >= 3 * n:
            break
    return np.array(vals[:3 * n], float).reshape(n, 3)


def read_bonds(p):
    lines = p.read_text(encoding="utf-8", errors="ignore").split("\n")
    i = next(k for k, l in enumerate(lines) if l.startswith("CELL_DATA"))
    nl = int(lines[i].split()[1])
    ib = next(k for k, l in enumerate(lines) if l.startswith("SCALARS broken"))
    br = np.array(" ".join(lines[ib + 2:ib + 2 + nl]).split(), float).astype(int)
    iv = next(k for k, l in enumerate(lines) if l.startswith("SCALARS normal_force"))
    fn = np.array(" ".join(lines[iv + 2:iv + 2 + nl]).split(), float)
    return br, fn


def frames(stem, outdir):
    out = []
    for f in (outdir).glob(f"{stem}-dem-particles-*.vtk"):
        m = re.search(r"particles-(\d+)\.vtk$", f.name)
        if m:
            out.append((int(m.group(1)), f))
    return sorted(out)


def main():
    stem, logname = sys.argv[1], sys.argv[2]
    V_LOAD = float(sys.argv[3]) if len(sys.argv) > 3 else 0.025
    outdir = ROOT / f"out-{stem}"
    log = (ROOT / logname).read_text(encoding="utf-8", errors="ignore")

    print("=" * 78)
    print(f"Step 1 健康检查  |  stem = {stem}")
    print("=" * 78)

    # ---- 1. 退出状态 / CFL / 参数回显 ----
    ok = ("all-完成!" in log) or ("all-完成" in log)
    print(f"\n[1] 退出状态: {'正常完成' if ok else '异常退出'}   ('all-完成!' = {ok})")
    for pat, lab in [(r"Memory usage:\s*([\d.]+) MB", "初始化内存(MB)"),
                     (r"kn=([\d.eE+-]+)", "kn"),
                     (r"kt=([\d.eE+-]+)", "kt"),
                     (r"内部 CFL 自动计算=([\d.eE+-]+) s", "DEM CFL 子步长(s)"),
                     (r"cfl=([\d.]+), dtdem=([\d.]+)", "cfl/dtdem"),
                     (r"CPU cores used by MultiFracS:\s*(\d+)", "OMP 线程数"),
                     (r"显式颗粒\s*(\d+)", "颗粒数"),
                     (r"颗粒粘结\s*(\d+)", "粘结数")]:
        m = re.search(pat, log)
        if m:
            print(f"    {lab}: {m.group(0).split(':')[-1].strip() if ':' in m.group(0) else m.group(1)}")

    # dt 从 inp 取
    inp = (ROOT / f"{stem}.inp").read_text(encoding="utf-8", errors="ignore").splitlines()
    dt = np.nan
    for i, s in enumerate(inp):
        if s.strip().startswith("*TimeStepSize"):
            dt = float(inp[i + 1].split(",")[7])
    nstep = 0
    for s in inp:
        if s.strip().startswith("*step"):
            nstep = int(s.split()[1])
    print(f"    主时间步 dt(s): {dt:.3e}   设定步数: {nstep}")

    # ---- 2. avSphV 序列 ----
    steps = [int(m) for m in re.findall(r"^step:\s+(\d+)", log, re.M)]
    sphv = [float(m) for m in re.findall(r"avSphV:\s+([\d.eE+-]+)", log)]
    print("\n[2] avSphV 序列 (平均颗粒速度, m/s)")
    print(f"    {'step':>7} {'avSphV':>13} {'/v_load':>9}")
    for s, v in zip(steps, sphv):
        print(f"    {s:7d} {v:13.5e} {v / V_LOAD:9.3f}")

    # ---- 3. 压板力 ----
    print("\n[3] 压板反力 (Fy, N) 与上下压差")
    print(f"    {'step':>7} {'Uy_top(mm)':>12} {'Fy_top(N)':>13} {'Fy_bot(N)':>13} {'top+bot(N)':>12}")
    for tag, lab in [("plate_top", "top"), ("plate_bot", "bot")]:
        pass
    ft = {}
    fb = {}
    for tag, tgt in [("plate_top", ft), ("plate_bot", fb)]:
        p = outdir / f"zMonitor-Node-{tag}.csv"
        for l in p.read_text(encoding="utf-8", errors="ignore").splitlines()[1:]:
            c = [x.strip() for x in l.split(",")]
            if len(c) < 18 or not c[0].isdigit():
                continue
            tgt[int(c[0])] = (float(c[4]), float(c[16]))
    ks = sorted(set(ft) & set(fb))
    maxdiff = 0.0
    for i, k in enumerate(ks):
        uy, fy_t = ft[k]
        _, fy_b = fb[k]
        d = abs(fy_t + fy_b)
        maxdiff = max(maxdiff, d)
        if len(ks) <= 14 or i % max(1, len(ks) // 12) == 0 or i == len(ks) - 1:
            print(f"    {k:7d} {uy * 1e3:12.5f} {fy_t:13.4e} {fy_b:13.4e} {d:12.4e}")
    print(f"    -> |Fy_top + Fy_bot| 最大差值 = {maxdiff:.4e} N")

    # ---- 4. 颗粒场健康度 ----
    fr = frames(stem, outdir)
    print(f"\n[4] 颗粒场 (共 {len(fr)} 帧)")
    print(f"    {'frame':>7} {'NaN':>4} {'Inf':>4} {'V_CM(m/s)':>12} {'Vcm/v':>8} "
          f"{'Vrel_rms':>11} {'Vrel/v':>8} {'max|v|':>11}")
    prev = prevf = None
    for n, f in fr:
        q = read_pts(f)
        nan, inf = int(np.isnan(q).sum()), int(np.isinf(q).sum())
        if prev is not None:
            dtn = (n - prevf) * dt
            v = (q - prev) / dtn
            vcm = np.linalg.norm(v.mean(axis=0))
            X = prev - prev.mean(axis=0)
            G = np.linalg.lstsq(np.hstack([X, np.ones((len(X), 1))]), v, rcond=None)[0]
            vrel = np.sqrt(((v - (X @ G[:3] + G[3])) ** 2).sum(axis=1).mean())
            mx = float(np.abs(v).max())
            print(f"    {n:7d} {nan:4d} {inf:4d} {vcm:12.4e} {vcm / V_LOAD:8.3f} "
                  f"{vrel:11.4e} {vrel / V_LOAD:8.3f} {mx:11.4e}")
        prev, prevf = q, n

    # ---- 5. 键统计 ----
    print("\n[5] 粘结键统计")
    print(f"    {'frame':>7} {'nbond':>7} {'broken':>7} {'Fn_max(N)':>13} {'Fn_min(N)':>13} {'|Fn|_mean':>12}")
    for n, _ in fr:
        bf = outdir / f"{stem}-dem-bonds-{n}.vtk"
        if not bf.exists():
            continue
        br, fn = read_bonds(bf)
        print(f"    {n:7d} {len(br):7d} {int(br.sum()):7d} {fn.max():13.4e} "
              f"{fn.min():13.4e} {np.abs(fn).mean():12.4e}")
    print()


if __name__ == "__main__":
    main()
