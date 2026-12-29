# -*- coding: utf-8 -*-
"""Postprocess V100 Stage3b ct11 OUT. Exploratory only — NOT formal PASS."""
from __future__ import annotations

import csv
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\out-Cornejo_skew_v01_stage3b_fracture_ct11")
REP = ROOT / "reports"
FIG = ROOT / "figs"
DEM_HALF = 0.03


def g(row, name):
    for k, v in row.items():
        if k.strip() == name:
            return float(v)
    raise KeyError(name)


def parse_ascii_points(path: Path):
    text = path.read_text(encoding="utf-8", errors="replace").splitlines()
    i = next(i for i, l in enumerate(text) if l.startswith("POINTS"))
    n = int(text[i].split()[1])
    i += 1
    vals = []
    while len(vals) < n * 3:
        vals.extend(float(x) for x in text[i].split())
        i += 1
    return np.array(vals).reshape(n, 3)


def parse_bonds(path: Path):
    text = path.read_text(encoding="utf-8", errors="replace").splitlines()
    i = next(i for i, l in enumerate(text) if l.startswith("POINTS"))
    n = int(text[i].split()[1])
    i += 1
    vals = []
    while len(vals) < n * 3:
        vals.extend(float(x) for x in text[i].split())
        i += 1
    pts = np.array(vals).reshape(n, 3)
    i = next(i for i, l in enumerate(text) if l.startswith("LINES"))
    nlines = int(text[i].split()[1])
    i += 1
    lines = []
    for _ in range(nlines):
        p = list(map(int, text[i].split()))
        lines.append((p[1], p[2]))
        i += 1
    i = next(i for i, l in enumerate(text) if l.startswith("SCALARS broken"))
    i += 2
    br = []
    while len(br) < nlines:
        br.extend(int(float(x)) for x in text[i].split())
        i += 1
    return pts, lines, np.array(br[:nlines], dtype=int)


def main():
    REP.mkdir(exist_ok=True)
    FIG.mkdir(exist_ok=True)

    H = list(csv.DictReader((OUT / "zMonitor-Node-load_head.csv").open(encoding="utf-8")))
    t = np.array([g(r, "t_mech(s)") for r in H])
    Fy = np.array([g(r, "Fy(N)") for r in H])
    Uy = np.array([g(r, "Uy(m)") for r in H])

    Z = list(csv.DictReader((OUT / "zmhis.csv").open(encoding="utf-8")))
    keys = {k.strip(): k for k in Z[0].keys()}

    def col(n):
        return np.array([float(r[keys[n]]) for r in Z])

    Ek, Es, Ecn, dv = col("Ek(J)"), col("Es(J)"), col("Ecn(J)"), col("damage_volume(m3)")

    pts = parse_ascii_points(OUT / "Cornejo_skew_v01_stage3b_fracture_ct11-dem-particles-300000.vtk")
    bpts, lines, br = parse_bonds(OUT / "Cornejo_skew_v01_stage3b_fracture_ct11-dem-bonds-300000.vtk")
    mids = np.array([0.5 * (bpts[a] + bpts[b]) for (a, b), f in zip(lines, br) if f])
    near_tip = (
        int(np.sum((np.abs(mids[:, 1] - 0.02) < 0.008) & (np.abs(mids[:, 0]) < 0.012)))
        if len(mids)
        else 0
    )
    out_dem = int(np.sum(np.abs(pts[:, 0]) > DEM_HALF + 0.001))

    # bond history
    hist = []
    for step in (1, 10000, 50000, 100000, 200000, 300000):
        _, _, bri = parse_bonds(OUT / f"Cornejo_skew_v01_stage3b_fracture_ct11-dem-bonds-{step}.vtk")
        hist.append((step, int(bri.sum())))

    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(2, 1, figsize=(7, 6), sharex=False)
        ax[0].plot(t * 1e6, Fy)
        ax[0].set_ylabel("Fy [N]")
        ax[0].set_xlabel("t [us]")
        ax[0].set_title("Stage3b ct11 Fy (early window)")
        ax[0].set_xlim(0, 5)
        ax[1].plot(t * 1e3, Fy)
        ax[1].set_ylabel("Fy [N]")
        ax[1].set_xlabel("t [ms] full")
        fig.tight_layout()
        fig.savefig(FIG / "06_stage3b_ct11_Fy.png", dpi=140)
        plt.close(fig)

        fig, ax = plt.subplots(1, 2, figsize=(9, 3.8))
        ax[0].scatter(pts[:, 0] * 1000, pts[:, 2] * 1000, s=2, c="#F58518", alpha=0.5)
        ax[0].axvline(-30, color="k", ls="--", lw=0.8)
        ax[0].axvline(30, color="k", ls="--", lw=0.8)
        ax[0].set_aspect("equal")
        ax[0].set_title("DEM particles end x-z")
        ax[1].scatter(pts[:, 0] * 1000, pts[:, 1] * 1000, s=2, c="#F58518", alpha=0.5)
        if len(mids):
            ax[1].scatter(
                mids[:, 0] * 1000,
                mids[:, 1] * 1000,
                s=6,
                c="k",
                alpha=0.45,
                label="broken mid",
            )
        ax[1].axvline(-30, color="k", ls="--", lw=0.8)
        ax[1].axvline(30, color="k", ls="--", lw=0.8)
        ax[1].axhline(20, color="gray", ls=":", lw=0.8)
        ax[1].set_aspect("equal")
        ax[1].set_title("particles + broken bonds x-y")
        ax[1].legend(fontsize=7)
        fig.tight_layout()
        fig.savefig(FIG / "07_stage3b_ct11_dem_bonds.png", dpi=140)
        plt.close(fig)
    except Exception as e:
        print("plot error", e)

    lines_out = [
        "# Stage3 探索性断裂报告 — Cornejo G2 v01 Stage3b ct11",
        "",
        "**状态：探索性现象；不得标为正式验证 PASS；不得冻结为论文正式算例。**",
        "",
        "## 1. 运行摘要",
        "",
        "- OUT: `Algorithm/20221021 团队版/out-Cornejo_skew_v01_stage3b_fracture_ct11`",
        "- CalulationType=11（V100）；step 300000 完成",
        f"- t_end={t[-1]:.6e} s, Uy_head={Uy[-1]:.6e} m",
        f"- Fy_head end/maxabs = {Fy[-1]:.3e} / {np.max(np.abs(Fy)):.3f} N"
        f"（峰值在 t≈{t[int(np.argmax(np.abs(Fy)))]:.3e} s）",
        f"- zmhis: Ek_end={Ek[-1]:.3e}, Es_end={Es[-1]:.3e}, Ecn_end={Ecn[-1]:.3e},"
        f" damage_volume max={dv.max():.3e}",
        f"- DEM 粒子=3276；粘结=8700；末态 broken={int(br.sum())}",
        "- 断键历史: " + ", ".join(f"{s}:{n}" for s, n in hist),
        "",
        "## 2. 断键输出核查",
        "",
        "- 有 `*-dem-bonds-*.vtk`：字段 `broken` + `normal_force` → **存在逐键断裂状态**。",
        "- fragment CSV 末帧 5 个 fragment；不得直接等同裂纹面。",
        "- FEM damage_volume 全程 0（翼区线弹性，符合设定）。",
        "",
        "## 3. 探索性观察",
        "",
        f"- 断键中点多在 |x|≤0.01 m；近尖端邻域约 {near_tip} 条；近顶偏多。",
        f"- 粒子未穿出 DEM 包络（|x|>0.031 计数={out_dem}）。",
        "- 断键在 ≤10000 步达到 488 后冻结 → **未**见持续韧带扭转扩展。",
        "- 压头力冲击峰值后迅速近 0 → 失载；**不能**当作准静态 F–δ。",
        "",
        "### 现象分级",
        "",
        "| 项 | 本轮结论 |",
        "|---|---|",
        "| 已通过的模型检查 | Stage1；Stage2b 接触+弹性 TPB（条件通过） |",
        "| 探索性现象 | 开挖成功；dem-bonds broken 可用；早期 488 断键；粒子留在 DEM 内 |",
        "| 尚未证明 | 尖端主导起裂、斜向扭转、Fig.25 裂纹面重建 |",
        "| 尚未达到正式验证 | Gf 未映射；非准静态；力史异常；非 PASS |",
        "",
        "## 4. 图",
        "- figs/06_stage3b_ct11_Fy.png",
        "- figs/07_stage3b_ct11_dem_bonds.png",
        "",
        "## 5. 材料声明",
        "- E,ν 已用；sig_t←ft 仅量级候选；Gf 未写入；不声称 Cornejo 全材料。",
        "",
    ]
    (REP / "06_Stage3_探索性断裂报告.md").write_text("\n".join(lines_out) + "\n", encoding="utf-8")

    (REP / "07_裂纹路径与界面影响.md").write_text(
        "\n".join(
            [
                "# 07 裂纹路径及 DEM/FEM 界面影响分析（探索性）",
                "",
                "承接 `06_Stage3_探索性断裂报告.md`（Stage3b ct11）。",
                "",
                "## 路径",
                "- 依据：dem-bonds.broken 中点 + 粒子坐标；非官方裂纹面 STL。",
                "- 观察：中央带早发断键后冻结；**不是**已证实的扭转主裂纹。",
                "",
                "## 界面",
                "- 界面 x=±30 mm【工程假设】。",
                "- 本轮粒子/断键未贴边穿出；但因扩展本身未成立，界面敏感性仍待有效断裂算例。",
                "",
                "## 正式验证",
                "未达到；禁止自动冻结。",
                "",
            ]
        ),
        encoding="utf-8",
    )

    (REP / "08_仍需解决与下一轮建议.md").write_text(
        "\n".join(
            [
                "# 08 仍需解决的问题与下一轮建议",
                "",
                "## 本轮已完成",
                "1. 独立 Cornejo 目录与 v01 几何/网格/分区（Stage1 PASS）",
                "2. 材料映射与 INP 说明（E,ν 可对；ft/Gf 未闭合）",
                "3. Stage2b 弹性/接触诊断条件通过",
                "4. Stage3b V100 ct11 跑完；Monitor/zmhis/VTK/bonds/fragment 齐全",
                "",
                "## 仍需解决",
                "1. 压头–DEM 持续接触（现冲击后失载）",
                "2. 准静态加载与可读 F–δ",
                "3. Gf ↔ 断键能标定",
                "4. 可重复的尖端起裂与扭转路径",
                "5. DEM 宽度与辊半径敏感性",
                "6. H+ 与 Fig.25 镜像核对",
                "7. 裂纹面重建后处理约定",
                "",
                "## 下一轮建议（另授权）",
                "1. 短程压头–DEM 接触探针",
                "2. 降速、加长物理时间后再探索断裂",
                "3. 通过后再定正式验证口径（仍非自动 PASS）",
                "",
            ]
        ),
        encoding="utf-8",
    )
    print(
        f"OK broken={int(br.sum())} near_tip={near_tip} "
        f"Fy_max={float(np.max(np.abs(Fy))):.1f} hist={hist}"
    )


if __name__ == "__main__":
    main()
