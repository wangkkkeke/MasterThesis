# -*- coding: utf-8 -*-
"""Analyze Cornejo Stage2 / Stage2b elastic diagnosis outputs."""
from __future__ import annotations

import csv
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
TEAM = ROOT.parents[1]  # .../2026-11-02-FemDem-团队版
REPORT = ROOT.parent / "reports"
FIGS = ROOT.parent / "figs"


def g(row, name):
    for k, v in row.items():
        if k.strip() == name:
            return float(v)
    raise KeyError(name)


def load_mon(out: Path, name: str):
    p = out / f"zMonitor-Node-{name}.csv"
    rows = list(csv.DictReader(p.open(encoding="utf-8", newline="")))
    return {
        "step": np.array([int(g(r, "nhcstep")) for r in rows]),
        "t": np.array([g(r, "t_mech(s)") for r in rows]),
        "Uy": np.array([g(r, "Uy(m)") for r in rows]),
        "Vy": np.array([g(r, "Vy(m/s)") for r in rows]),
        "Fy": np.array([g(r, "Fy(N)") for r in rows]),
        "Fx": np.array([g(r, "Fx(N)") for r in rows]),
        "Fz": np.array([g(r, "Fz(N)") for r in rows]),
    }


def load_zmhis(out: Path):
    rows = list(csv.DictReader((out / "zmhis.csv").open(encoding="utf-8", newline="")))
    keys = {k.strip(): k for k in rows[0].keys()}

    def col(name):
        return np.array([float(r[keys[name]]) for r in rows])

    return {
        "step": np.array([int(float(r[keys["nhcstep"]])) for r in rows]),
        "t": col("t_mech(s)"),
        "damage_volume": col("damage_volume(m3)"),
        "Ek": col("Ek(J)"),
        "Es": col("Es(J)"),
        "Ecn": col("Ecn(J)"),
        "Ect": col("Ect(J)"),
        "E": col("E(J)"),
    }


def parse_vtk_disp(path: Path):
    """Parse MultiFracS binary VTK UNSTRUCTURED_GRID points + Displacement."""
    raw = path.read_bytes()
    # Header is ASCII until POINTS line; payload is big-endian binary.
    pts_key = b"POINTS "
    i = raw.find(pts_key)
    if i < 0:
        raise RuntimeError("POINTS not found")
    line_end = raw.find(b"\n", i)
    header = raw[i:line_end].decode("ascii", errors="replace").split()
    n = int(header[1])
    pos = line_end + 1
    pts = np.frombuffer(raw, dtype=">f4", count=n * 3, offset=pos).astype(float).reshape(n, 3)
    # MultiFracS M.vtk: VECTORS U float = displacement (big-endian)
    j = raw.find(b"VECTORS U ")
    if j < 0:
        j = raw.find(b"VECTORS Displacement")
    if j < 0:
        raise RuntimeError("Displacement VECTORS U not found")
    line_end = raw.find(b"\n", j)
    pos = line_end + 1
    disp = np.frombuffer(raw, dtype=">f4", count=n * 3, offset=pos).astype(float).reshape(n, 3)
    return pts, disp


def analyze(out_name: str, tag: str):
    out = TEAM / out_name
    if not out.exists():
        raise SystemExit(f"missing {out}")

    H = load_mon(out, "load_head")
    L = load_mon(out, "support_L")
    R = load_mon(out, "support_R")
    Z = load_zmhis(out)

    lines = []
    lines.append(f"# Stage2 诊断报告 — {tag}")
    lines.append("")
    lines.append("STATUS: 接触/弹性诊断；**非**正式验证 PASS；**非**断裂结果")
    lines.append("")
    lines.append(f"- OUT: `{out_name}`")
    lines.append(f"- steps end = {int(H['step'][-1])}, t_mech end = {H['t'][-1]:.6e} s")
    lines.append(f"- load_head Uy end = {H['Uy'][-1]:.6e} m, Vy = {H['Vy'][-1]:.6e} m/s")
    lines.append(f"- load_head Fy end/maxabs = {H['Fy'][-1]:.4f} / {np.max(np.abs(H['Fy'])):.4f} N")
    lines.append(
        f"- support_L Fy end/maxabs = {L['Fy'][-1]:.4f} / {np.max(np.abs(L['Fy'])):.4f} N "
        f"(Monitor 语义参考 SENDB：固定垫块 Monitor 可能恒 0，**不得**直接当接触反力)"
    )
    lines.append(
        f"- support_R Fy end/maxabs = {R['Fy'][-1]:.4f} / {np.max(np.abs(R['Fy'])):.4f} N"
    )
    lines.append(f"- support_L/R Uy end = {L['Uy'][-1]:.3e} / {R['Uy'][-1]:.3e} m (期望≈0)")
    lines.append(
        f"- zmhis: Ek_end={Z['Ek'][-1]:.3e}, Es_end={Z['Es'][-1]:.3e}, "
        f"Ecn_end={Z['Ecn'][-1]:.3e}, damage_volume max={Z['damage_volume'].max():.3e}"
    )

    # Checks
    checks = []
    ok_head_move = abs(H["Uy"][-1]) > 1e-9 and abs(H["Vy"][-1]) > 0
    checks.append(("压头按规定速度运动", ok_head_move))
    checks.append(("支座垫块 Uy 近似锁死", abs(L["Uy"][-1]) < 1e-12 and abs(R["Uy"][-1]) < 1e-12))
    checks.append(("接触法向能 Ecn 增长（接触激活）", Z["Ecn"][-1] > 0))
    checks.append(("应变能 Es 增长（弹性储存）", Z["Es"][-1] > 0))
    checks.append(("无损伤（弹性诊断期望）", Z["damage_volume"].max() == 0))
    # rigid body: specimen shouldn't have huge Ek relative to Es late
    checks.append(("动能未失控爆炸（Ek 有限）", Z["Ek"][-1] < 1.0))
    checks.append(("压头 Monitor Fy 非恒零（加载端接触）", np.max(np.abs(H["Fy"])) > 0))

    # VTK midspan bending signature if available
    vtks = sorted(out.glob("*-M-*.vtk"), key=lambda p: p.stat().st_mtime)
    bend_ok = None
    if vtks:
        pts, disp = parse_vtk_disp(vtks[-1])
        mid_bot = (np.abs(pts[:, 0]) < 0.010) & (pts[:, 1] < 0.010)
        mid_top = (np.abs(pts[:, 0]) < 0.008) & (pts[:, 1] > 0.050)
        near_sup = (np.abs(np.abs(pts[:, 0]) - 0.120) < 0.010) & (pts[:, 1] < 0.010)
        uy_bot = float(disp[mid_bot, 1].mean()) if mid_bot.any() else float("nan")
        uy_top = float(disp[mid_top, 1].mean()) if mid_top.any() else float("nan")
        uy_sup = float(disp[near_sup, 1].mean()) if near_sup.any() else float("nan")
        lines.append("")
        lines.append("## VTK 位移抽样（末帧）")
        lines.append(f"- 跨中底部平均 Uy = {uy_bot:.6e} m")
        lines.append(f"- 跨中顶部平均 Uy = {uy_top:.6e} m")
        lines.append(f"- 近支座底部平均 Uy = {uy_sup:.6e} m")
        # TPB: midspan deflects down more than support region
        if np.isfinite(uy_bot) and np.isfinite(uy_sup):
            bend_ok = uy_bot < uy_sup - 1e-9  # more negative at mid
            checks.append(("三点弯形态：跨中下挠大于近支座", bend_ok))
            # also expect mid top moving down
            if np.isfinite(uy_top):
                checks.append(("跨中顶部向下运动", uy_top < 0))

    lines.append("")
    lines.append("## 检查表")
    all_ok = True
    for name, ok in checks:
        if ok is None:
            flag = "N/A"
        else:
            flag = "PASS" if ok else "FAIL"
            all_ok = all_ok and ok
        lines.append(f"- {flag}: {name}")

    lines.append("")
    if all_ok:
        lines.append("## Verdict: Stage2 诊断 **条件通过**（可进入 Stage3 探索性断裂）")
        lines.append("")
        lines.append("仍属探索性通道；未证明准静态、未标定 Gf、未冻结为论文正式算例。")
    else:
        lines.append("## Verdict: Stage2 **未通过 / 证据不足** — 暂停 Stage3")
    lines.append("")
    lines.append("显式稳定时间步见 OUT `z-time-step.dat`（本模型约 dt≈5.5e-10 s）。")

    # plot
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(2, 1, figsize=(7, 6), sharex=True)
        ax[0].plot(H["t"] * 1e3, H["Fy"], label="load_head Fy")
        ax[0].plot(L["t"] * 1e3, L["Fy"], label="support_L Fy")
        ax[0].plot(R["t"] * 1e3, R["Fy"], label="support_R Fy")
        ax[0].set_ylabel("Fy [N]")
        ax[0].legend(fontsize=8)
        ax[0].set_title(f"{tag} Monitor Fy / energy")
        ax[1].plot(Z["t"] * 1e3, Z["Es"], label="Es")
        ax[1].plot(Z["t"] * 1e3, Z["Ecn"], label="Ecn")
        ax[1].plot(Z["t"] * 1e3, Z["Ek"], label="Ek")
        ax[1].set_xlabel("t_mech [ms]")
        ax[1].set_ylabel("Energy [J]")
        ax[1].legend(fontsize=8)
        fig.tight_layout()
        FIGS.mkdir(parents=True, exist_ok=True)
        figpath = FIGS / f"05_{tag}_monitor_energy.png"
        fig.savefig(figpath, dpi=140)
        plt.close(fig)
        lines.append(f"- 图: `{figpath.name}`")
    except Exception as e:
        lines.append(f"- plot skipped: {e}")

    REPORT.mkdir(parents=True, exist_ok=True)
    out_md = REPORT / ("05_Stage2_诊断报告.md" if "2b" not in tag else "05b_Stage2b_诊断报告.md")
    # always write main Stage2 report from latest successful call if 2b
    text = "\n".join(lines) + "\n"
    out_md.write_text(text, encoding="utf-8")
    if "2b" in tag:
        (REPORT / "05_Stage2_诊断报告.md").write_text(text, encoding="utf-8")
    print(text)
    return all_ok


if __name__ == "__main__":
    name = sys.argv[1] if len(sys.argv) > 1 else "out-Cornejo_skew_v01_stage2_elastic"
    tag = sys.argv[2] if len(sys.argv) > 2 else "stage2a"
    ok = analyze(name, tag)
    raise SystemExit(0 if ok else 2)
