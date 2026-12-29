# 8.7.97 full traverse. Gray span is the predeclared Ux window.
# Contact inside that window is not continuous; the span is not an adopted mean.
from __future__ import annotations

import sys
import html
from pathlib import Path

import numpy as np

SKILL_SCRIPTS = Path(r"C:\Users\multifracs\.claude\skills\scientific-visualization\scripts")
sys.path.insert(0, str(SKILL_SCRIPTS))

from figure_export import export_figure  # noqa: E402
from style_presets import style_context  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "figures" / "cutter_8797_full"
DEM = ROOT / "out-disc_cutter_roll_dem_formal_full_st158"
SYM = ROOT / "out-disc_cutter_roll_sym_iface2_e104_full_st158"
UX0, UX1 = 0.083, 0.240
BLUE, VERMILLION = "#0072B2", "#D55E00"


def read_monitor(folder: Path) -> np.ndarray:
    lines = (folder / "zMonitor-Node-cutter.csv").read_text(encoding="utf-8-sig").splitlines()[1:]
    rows = []
    for line in lines:
        cols = [item.strip() for item in line.split(",")]
        if len(cols) < 18 or not cols[0]:
            continue
        rows.append(
            (
                float(cols[0]),
                float(cols[2]),
                float(cols[3]),
                float(cols[15]) / 1000.0,
                float(cols[16]) / 1000.0,
                float(cols[17]) / 1000.0,
            )
        )
    return np.asarray(rows, dtype=float)


def main() -> None:
    import matplotlib.pyplot as plt
    from matplotlib import font_manager

    OUT.mkdir(parents=True, exist_ok=True)
    dem = read_monitor(DEM)
    sym = read_monitor(SYM)
    if not np.allclose(dem[:, 1], sym[:, 1]) or not np.allclose(dem[:, 2], sym[:, 2]):
        raise SystemExit("time or Ux samples differ")
    window = (dem[:, 2] >= UX0) & (dem[:, 2] <= UX1)
    t0, t1 = float(dem[window, 1][0]), float(dem[window, 1][-1])

    lines = ["step,t_s,ux_m,sym_fx_kN,sym_fy_kN,sym_fz_kN,dem_fx_kN,dem_fy_kN,dem_fz_kN"]
    for i in range(len(dem)):
        lines.append(
            ",".join(
                f"{v:.8e}"
                for v in (
                    dem[i, 0], dem[i, 1], dem[i, 2],
                    sym[i, 3], sym[i, 4], sym[i, 5],
                    dem[i, 3], dem[i, 4], dem[i, 5],
                )
            )
        )
    (OUT / "monitor_kN.csv").write_text("\n".join(lines) + "\n", encoding="utf-8")

    def stats(arr: np.ndarray) -> dict[str, float]:
        w = window
        on = arr[:, 4] > 0.1
        return {
            "fy": float(arr[w, 4].mean()),
            "fx": float(arr[w, 3].mean()),
            "frac": float(on[w].mean()),
            "peak": float(arr[:, 4].max()),
            "peak_ux": float(arr[np.argmax(arr[:, 4]), 2]),
        }

    sd, ss = stats(dem), stats(sym)
    yahei = any("YaHei" in font.name for font in font_manager.fontManager.ttflist)
    with style_context("default", palette_name="okabe_ito_on_white"):
        if yahei:
            plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Arial", "DejaVu Sans"]
            plt.rcParams["axes.unicode_minus"] = False
        fig, axes = plt.subplots(
            2, 1, figsize=(180 / 25.4, 120 / 25.4), sharex=True, layout="constrained"
        )
        for ax, col, ylabel, ylim in (
            (axes[0], 4, "竖向力 $F_y$ (kN)", (0, 55)),
            (axes[1], 3, "水平约束力 $F_x$ (kN)", None),
        ):
            ax.axvspan(UX0, UX1, color="#000000", alpha=0.08, linewidth=0, zorder=0)
            ax.plot(sym[:, 2], sym[:, col], color=BLUE, linestyle="-", label="共生 FEM–DEM")
            ax.plot(dem[:, 2], dem[:, col], color=VERMILLION, linestyle="--", label="纯 DEM")
            ax.axhline(0, color="#000000", linewidth=0.4, zorder=0)
            ax.set_ylabel(ylabel)
            if ylim:
                ax.set_ylim(*ylim)
        axes[0].legend(loc="upper right")
        axes[0].text(0.1615, 2, "预定窗口\n接触不连续", ha="center", va="bottom", fontsize=7, color="#333333")
        axes[1].set_xlabel("刀具位移 $U_x$ (m)")
        axes[1].set_xlim(0, 0.36)
        for ax, label in zip(axes, "ab"):
            ax.set_title(f"({label})", loc="left", fontweight="regular")
        report = export_figure(
            fig,
            OUT / "cutter_8797_forces_ux",
            formats=["pdf", "png"],
            dpi=600,
            bbox_inches=None,
            overwrite=True,
            mkdir=True,
            write_manifest=True,
            provenance={
                "raw_data": [
                    str(DEM / "zMonitor-Node-cutter.csv"),
                    str(SYM / "zMonitor-Node-cutter.csv"),
                ],
                "transformations": ["N to kN; all 1401 monitor rows; no smoothing"],
                "uncertainty": "none",
                "missing_data": "monitor every 200 outer steps after step 1",
                "publisher": "unspecified; 180 mm provisional",
            },
        )
        plt.close(fig)

    page = f"""<!DOCTYPE html>
<html lang="zh-CN"><head><meta charset="utf-8">
<title>8.7.97 滚刀全程对比</title>
<style>
body {{ max-width: 920px; margin: 24px auto; font-family: "Microsoft YaHei", Arial, sans-serif; line-height: 1.45; }}
table {{ border-collapse: collapse; width: 100%; }}
th, td {{ border: 1px solid #ccc; padding: 0.35rem 0.45rem; text-align: left; }}
img {{ width: 100%; height: auto; }}
</style></head><body>
<h1>8.7.97 纯 DEM 与共生对比</h1>
<p>两次都在 FemDem 8.7.97（Build 2026-11-16）上跑完 280000 步。预定窗口内接触不连续，平均竖向力不能当作破岩验收通过。</p>
<table>
<tr><th></th><th>共生</th><th>纯 DEM</th></tr>
<tr><td>窗口接触比例（Fy&gt;100 N）</td><td>{ss['frac']:.3f}</td><td>{sd['frac']:.3f}</td></tr>
<tr><td>窗口全部样本平均 Fy</td><td>{ss['fy']:.3f} kN</td><td>{sd['fy']:.3f} kN</td></tr>
<tr><td>全程 Fy 峰值 / 所在 Ux</td><td>{ss['peak']:.2f} kN / {ss['peak_ux']:.3f} m</td><td>{sd['peak']:.2f} kN / {sd['peak_ux']:.3f} m</td></tr>
<tr><td>窗口平均 Fx</td><td>{ss['fx']:.3f} kN</td><td>{sd['fx']:.3f} kN</td></tr>
</table>
<figure><img src="cutter_8797_forces_ux.png" alt="8.7.97 竖向力和水平力随刀具位移，灰带为预定窗口">
<figcaption>灰带 Ux = 0.083–0.240 m，对应 t = {t0:.5f}–{t1:.5f} s。力在进入该段后已降到 1 kN 量级附近。</figcaption></figure>
<p>文献链不把这组 0.4–0.5 kN 拿去和 Labra 等的约 191 kN 判通过或失败。刀径、岩样和本构都不同，而且这里没有持续切削力。</p>
<p>数据：<a href="monitor_kN.csv">monitor_kN.csv</a></p>
</body></html>
"""
    (OUT / "index.html").write_text(page, encoding="utf-8")
    print("frac", ss["frac"], sd["frac"])
    print("fy", ss["fy"], sd["fy"])
    print("wrote", report["outputs"][1]["path"])


if __name__ == "__main__":
    main()
