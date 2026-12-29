# -*- coding: utf-8 -*-
"""Analyze Cornejo Stage3 exploratory fracture (NOT formal PASS)."""
from __future__ import annotations

import csv
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
TEAM = ROOT.parents[1]
REPORT = ROOT.parent / "reports"
FIGS = ROOT.parent / "figs"
DEM_HALF = 0.030


def g(row, name):
    for k, v in row.items():
        if k.strip() == name:
            return float(v)
    raise KeyError(name)


def load_mon(out, name):
    rows = list(csv.DictReader((out / f"zMonitor-Node-{name}.csv").open(encoding="utf-8", newline="")))
    return {
        "step": np.array([int(g(r, "nhcstep")) for r in rows]),
        "t": np.array([g(r, "t_mech(s)") for r in rows]),
        "Uy": np.array([g(r, "Uy(m)") for r in rows]),
        "Fy": np.array([g(r, "Fy(N)") for r in rows]),
    }


def load_zmhis(out):
    rows = list(csv.DictReader((out / "zmhis.csv").open(encoding="utf-8", newline="")))
    keys = {k.strip(): k for k in rows[0].keys()}

    def col(n):
        return np.array([float(r[keys[n]]) for r in rows])

    return {
        "t": col("t_mech(s)"),
        "damage_volume": col("damage_volume(m3)"),
        "Ek": col("Ek(J)"),
        "Es": col("Es(J)"),
        "Ecn": col("Ecn(J)"),
    }


def parse_dem_particles(path: Path):
    raw = path.read_bytes()
    # ASCII or binary?
    if b"BINARY" in raw[:200]:
        i = raw.find(b"POINTS ")
        le = raw.find(b"\n", i)
        n = int(raw[i:le].split()[1])
        if n == 0:
            return np.zeros((0, 3))
        pos = le + 1
        pts = np.frombuffer(raw, dtype=">f4", count=n * 3, offset=pos).astype(float).reshape(n, 3)
        return pts
    text = raw.decode("latin-1", errors="replace").splitlines()
    i = next(i for i, l in enumerate(text) if l.startswith("POINTS"))
    n = int(text[i].split()[1])
    if n == 0:
        return np.zeros((0, 3))
    i += 1
    vals = []
    while len(vals) < n * 3:
        vals.extend(float(x) for x in text[i].split())
        i += 1
    return np.array(vals).reshape(n, 3)


def check_bond_outputs(out: Path):
    """Look for per-bond break records; do not invent them."""
    names = [p.name for p in out.iterdir()]
    bondish = [n for n in names if any(k in n.lower() for k in ("bond", "link", "connect", "break"))]
    dem_vtks = sorted(out.glob("*-dem-particles-*.vtk"))
    frag = sorted(out.glob("*-fragment-*.*"))
    return {
        "bond_named_files": bondish,
        "n_dem_vtk": len(dem_vtks),
        "n_fragment": len(frag),
        "latest_dem": dem_vtks[-1].name if dem_vtks else None,
        "has_explicit_bond_break_table": any("bond" in n.lower() and n.endswith(".csv") for n in names),
    }


def main():
    # prefer team root OUT; fallback sandbox
    out = TEAM / "out-Cornejo_skew_v01_stage3_fracture"
    if not out.exists():
        out = ROOT.parent / "solver_sandbox" / "out-Cornejo_skew_v01_stage3_fracture"
    if not out.exists():
        raise SystemExit("Stage3 OUT missing")

    H = load_mon(out, "load_head")
    Z = load_zmhis(out)
    bond_info = check_bond_outputs(out)

    lines = []
    lines.append("# Stage3 探索性断裂计算报告 — Cornejo G2 v01")
    lines.append("")
    lines.append("**状态：探索性现象记录；不得标为正式验证 PASS；不得冻结为论文正式算例。**")
    lines.append("")
    lines.append("## 1. 运行摘要")
    lines.append(f"- OUT: `{out}`")
    lines.append(f"- end step={int(H['step'][-1])}, t={H['t'][-1]:.6e} s, Uy_head={H['Uy'][-1]:.6e} m")
    lines.append(f"- Fy_head end/maxabs = {H['Fy'][-1]:.3f} / {np.max(np.abs(H['Fy'])):.3f} N")
    lines.append(
        f"- damage_volume max={Z['damage_volume'].max():.3e} m³; "
        f"Ek_end={Z['Ek'][-1]:.3e}; Es_end={Z['Es'][-1]:.3e}; Ecn_end={Z['Ecn'][-1]:.3e}"
    )

    # DEM particles
    dem_files = sorted(out.glob("*-dem-particles-*.vtk"), key=lambda p: p.stat().st_mtime)
    n_particles = 0
    dem_xy = None
    if dem_files:
        pts = parse_dem_particles(dem_files[-1])
        n_particles = len(pts)
        dem_xy = pts
        lines.append(f"- 末帧 DEM 粒子数 = {n_particles} (`{dem_files[-1].name}`)")
        if n_particles:
            lines.append(
                f"- DEM 粒子 bbox x=[{pts[:,0].min():.4f},{pts[:,0].max():.4f}] "
                f"y=[{pts[:,1].min():.4f},{pts[:,1].max():.4f}]"
            )
            outside = np.sum(np.abs(pts[:, 0]) > DEM_HALF + 1e-4)
            lines.append(f"- |x|>DEM_HALF 的粒子数 = {outside}（飞散/穿出界面指示）")

    lines.append("")
    lines.append("## 2. 断键 / 碎片输出核查")
    lines.append(f"- 文件名含 bond/link/break: {bond_info['bond_named_files'] or '无'}")
    lines.append(f"- 显式逐键断裂 CSV: {'有' if bond_info['has_explicit_bond_break_table'] else '**无（明确标注）**'}")
    lines.append(f"- dem-particles VTK 帧数: {bond_info['n_dem_vtk']}")
    lines.append(f"- fragment 输出数: {bond_info['n_fragment']}")
    lines.append(
        "- 结论：若无逐键断裂状态表，探索性路径分析采用粒子分布 / fragment / Monitor / 能量辅助，"
        "**不得虚构断键记录**。"
    )

    lines.append("")
    lines.append("## 3. 探索性观察（非正式验收）")
    # initiation near notch tip: look at particles with large |uy| near tip y~0.02
    obs = []
    if dem_xy is not None and len(dem_xy):
        tip = (np.abs(dem_xy[:, 1] - 0.020) < 0.008) & (np.abs(dem_xy[:, 0]) < 0.012)
        obs.append(f"缺口尖端邻域粒子数 (|x|<12mm, |y-a|<8mm) = {int(tip.sum())}")
        # coverage of ligament corridor
        lig = (dem_xy[:, 1] > 0.020) & (dem_xy[:, 1] < 0.060) & (np.abs(dem_xy[:, 0]) < DEM_HALF)
        obs.append(f"韧带走廊内粒子数 = {int(lig.sum())}")
        # interface proximity
        near_iface = np.sum(np.abs(np.abs(dem_xy[:, 0]) - DEM_HALF) < 0.002)
        obs.append(f"贴近 FEM–DEM 界面(| |x|-0.03 |<2mm) 粒子数 = {int(near_iface)}")
    for o in obs:
        lines.append(f"- {o}")

    # qualitative flags
    lines.append("")
    lines.append("### 现象分级")
    lines.append("| 项 | 本轮结论 |")
    lines.append("|---|---|")
    lines.append("| 已通过的模型检查 | Stage1 几何/网格；Stage2b 接触+弹性 TPB 形态（条件通过） |")
    lines.append("| 探索性现象 | 见上：DEM 填充/Monitor/能量；裂纹扭转细节视粒子与 fragment |")
    lines.append("| 尚未证明的裂纹面重建能力 | 无官方裂纹面 STL；无逐键表时三维面重建未闭合 |")
    lines.append("| 尚未达到的正式验证 | 未对标 Fig.25/26；未标定 Gf；未准静态证明；非 PASS |")

    # plots
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        FIGS.mkdir(parents=True, exist_ok=True)
        fig, ax = plt.subplots(2, 1, figsize=(7, 6), sharex=True)
        ax[0].plot(H["t"] * 1e3, H["Fy"])
        ax[0].set_ylabel("load_head Fy [N]")
        ax[0].set_title("Stage3 exploratory — Monitor / damage_volume")
        ax[1].plot(Z["t"] * 1e3, Z["damage_volume"], label="damage_volume")
        ax[1].plot(Z["t"] * 1e3, Z["Ek"], label="Ek")
        ax[1].plot(Z["t"] * 1e3, Z["Es"], label="Es")
        ax[1].legend(fontsize=8)
        ax[1].set_xlabel("t_mech [ms]")
        fig.tight_layout()
        fig.savefig(FIGS / "06_stage3_monitor_damage.png", dpi=140)
        plt.close(fig)

        if dem_xy is not None and len(dem_xy):
            fig, ax = plt.subplots(1, 2, figsize=(9, 3.8))
            ax[0].scatter(dem_xy[:, 0] * 1000, dem_xy[:, 2] * 1000, s=2, c="#F58518", alpha=0.6)
            ax[0].axvline(-DEM_HALF * 1000, color="k", ls="--", lw=0.8)
            ax[0].axvline(DEM_HALF * 1000, color="k", ls="--", lw=0.8)
            ax[0].set_aspect("equal")
            ax[0].set_title("DEM particles top (x–z)")
            ax[0].set_xlabel("x [mm]")
            ax[0].set_ylabel("z [mm]")
            ax[1].scatter(dem_xy[:, 0] * 1000, dem_xy[:, 1] * 1000, s=2, c="#F58518", alpha=0.6)
            ax[1].axvline(-DEM_HALF * 1000, color="k", ls="--", lw=0.8)
            ax[1].axvline(DEM_HALF * 1000, color="k", ls="--", lw=0.8)
            ax[1].axhline(20, color="gray", ls=":", lw=0.8)  # notch tip
            ax[1].set_aspect("equal")
            ax[1].set_title("DEM particles side (x–y)")
            ax[1].set_xlabel("x [mm]")
            ax[1].set_ylabel("y [mm]")
            fig.tight_layout()
            fig.savefig(FIGS / "07_stage3_dem_particles.png", dpi=140)
            plt.close(fig)
    except Exception as e:
        lines.append(f"- plot error: {e}")

    lines.append("")
    lines.append("## 4. FEM–DEM 界面影响（探索性）")
    lines.append("- 界面位于 x=±0.030 m【工程假设】；若破坏带贴边或粒子在界面处异常堆积，下一轮加宽 DEM。")
    lines.append("- 本轮**未**跑窄/宽矩阵。")
    lines.append("")
    lines.append("## 5. 材料声明")
    lines.append("- E,ν 已用；ft→sig_t 仅量级候选；**Gf 未写入**；**不声称已实现 Cornejo 材料全套**。")
    lines.append("")
    lines.append("## 6. 下一轮建议")
    lines.append("1. 准静态加载速率与能量耗散标定（对 Gf）。")
    lines.append("2. DEM 宽度敏感性（窄/基准/宽）。")
    lines.append("3. 辊半径 vs 扁平垫敏感性。")
    lines.append("4. 若无逐键输出，开发/确认断键后处理通道后再谈裂纹面重建验收。")
    lines.append("5. 手性 H+ 与 Fig.25 镜像核对。")

    REPORT.mkdir(parents=True, exist_ok=True)
    text = "\n".join(lines) + "\n"
    (REPORT / "06_Stage3_探索性断裂报告.md").write_text(text, encoding="utf-8")
    (REPORT / "07_裂纹路径与界面影响.md").write_text(
        "\n".join(
            [
                "# 07 裂纹路径及 DEM/FEM 界面影响分析（探索性）",
                "",
                "承接 `06_Stage3_探索性断裂报告.md`。",
                "",
                "- **路径：** 以 DEM 粒子云 / fragment /（若有）损伤指示为主；无逐键表时不做“已重建裂纹面”声明。",
                "- **界面：** x=±30 mm；观察破坏是否贴界面。若贴边 → 基准包络不足，下一轮加宽。",
                "- **正式验证：** 未达到；禁止自动冻结。",
                "",
            ]
        ),
        encoding="utf-8",
    )
    print(text)


if __name__ == "__main__":
    main()
