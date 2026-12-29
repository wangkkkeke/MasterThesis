"""
Comprehensive post-processing & publication-grade plotting for Mode-I Dynamic Cracked Plate
Covers:
  - Stage 1/2: DEM strip width sensitivity (W40 / W60 / W80 / FullDEM) at v=2.0 m/s
  - §5.4 Efficiency benchmark: wall-clock time, ms/step, speedup vs. FullDEM
  - Stage 3: Impact velocity sweep (1.5 / 2.0 / 2.5 m/s) at W60
Outputs:
  - analysis_mode1_summary.json
  - figs/M1_fig01_crack_evolution_W60.png
  - figs/M1_fig02_width_sensitivity_and_efficiency.png
  - figs/M1_fig03_velocity_sweep.png
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams["font.sans-serif"] = ["SimHei", "Microsoft YaHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

BENCH_DIR = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\ModeI_layered_plate")
FIG_DIR = BENCH_DIR / "figs"
FIG_DIR.mkdir(parents=True, exist_ok=True)

CASE_SPECS = [
    {"key": "W40_v2p0",     "label": "W=40 mm (共生)",      "stage": "stage2_width", "name": "M1_W40_v2p0_800us",    "w_mm": 40.0,  "v": 2.0, "dt_us": 0.04, "steps": 20000},
    {"key": "W60_v2p0",     "label": "W=60 mm (共生基准)",  "stage": "stage1_full",  "name": "M1_W60_v2p0_800us",    "w_mm": 60.0,  "v": 2.0, "dt_us": 0.04, "steps": 20000},
    {"key": "W80_v2p0",     "label": "W=80 mm (共生)",      "stage": "stage2_width", "name": "M1_W80_v2p0_800us",    "w_mm": 80.0,  "v": 2.0, "dt_us": 0.04, "steps": 20000},
    {"key": "FullDEM_v2p0", "label": "FullDEM=220 mm (参照)", "stage": "stage2_width", "name": "M1_FullDEM_v2p0_800us", "w_mm": 220.0, "v": 2.0, "dt_us": 0.04, "steps": 20000},
    {"key": "W60_v1p5",     "label": "v=1.5 m/s (W=60 mm)", "stage": "stage3_vel",   "name": "M1_W60_v1p5_1120us",   "w_mm": 60.0,  "v": 1.5, "dt_us": 0.04, "steps": 28000},
    {"key": "W60_v2p5",     "label": "v=2.5 m/s (W=60 mm)", "stage": "stage3_vel",   "name": "M1_W60_v2p5_720us",    "w_mm": 60.0,  "v": 2.5, "dt_us": 0.04, "steps": 18000},
]


def load_broken_midpoints(vtk_path: Path) -> np.ndarray:
    txt = vtk_path.read_text(errors="ignore").splitlines()
    pi = next(i for i, l in enumerate(txt) if l.startswith("POINTS "))
    npts = int(txt[pi].split()[1])
    pts = np.loadtxt(txt[pi + 1 : pi + 1 + npts])
    mids = 0.5 * (pts[0::2] + pts[1::2])
    bi = next(i for i, l in enumerate(txt) if l.startswith("SCALARS broken"))
    brk = np.loadtxt(txt[bi + 2 : bi + 2 + len(mids)])
    return mids[brk > 0.5]


def analyze_case(spec: dict, timing_map: dict) -> dict | None:
    out_dir = BENCH_DIR / spec["stage"] / f"out-{spec['name']}"
    mon_path = out_dir / "zMonitor-Node-load_head.csv"
    if not mon_path.exists():
        return None
    mon = np.loadtxt(mon_path, delimiter=",", skiprows=1)
    t_us = mon[:, 2] * 1e6
    uy_mm = -mon[:, 4] * 1e3
    fy_N = mon[:, 16]
    imax = int(np.argmax(fy_N))

    # Extract crack tip history from dem-bonds-*.vtk
    vtk_files = sorted(
        out_dir.glob(f"{spec['name']}-dem-bonds-*.vtk"),
        key=lambda p: int(p.stem.split("-")[-1]),
    )
    steps, times_us, n_broken, y_tip_mm, x_std_mm = [], [], [], [], []
    final_bm = np.empty((0, 3))
    for vf in vtk_files:
        st = int(vf.stem.split("-")[-1])
        bm = load_broken_midpoints(vf)
        steps.append(st)
        times_us.append(st * spec["dt_us"])
        n_broken.append(len(bm))
        if len(bm) > 0:
            # Main crack strip |x| < 6 mm
            core = bm[np.abs(bm[:, 0]) < 0.006]
            if len(core) > 0:
                y_tip_mm.append(float(np.percentile(core[:, 1], 99) * 1e3))
                x_std_mm.append(float(np.std(core[:, 0]) * 1e3))
            else:
                y_tip_mm.append(5.0)
                x_std_mm.append(0.0)
            final_bm = bm
        else:
            y_tip_mm.append(5.0)
            x_std_mm.append(0.0)

    times_arr = np.array(times_us)
    ytip_arr = np.array(y_tip_mm)
    nb_arr = np.array(n_broken)

    # Initiation time (first frame with >= 3 broken bonds)
    init_idx = np.where(nb_arr >= 3)[0]
    t_init_us = float(times_arr[init_idx[0]]) if len(init_idx) > 0 else None

    # Rapid propagation speed between y_tip = 10 mm and y_tip = 42 mm (linear fit)
    prop_mask = (ytip_arr >= 10.0) & (ytip_arr <= 45.0)
    if np.sum(prop_mask) >= 2:
        slope_mm_us = float(np.polyfit(times_arr[prop_mask], ytip_arr[prop_mask], 1)[0])
        v_crack_avg_m_s = slope_mm_us * 1000.0
    else:
        v_crack_avg_m_s = 0.0

    # Peak instantaneous speed between consecutive frames during propagation
    dv = np.diff(ytip_arr) / np.maximum(np.diff(times_arr), 1e-9) * 1000.0
    v_crack_peak_m_s = float(np.max(dv)) if len(dv) > 0 else 0.0

    # Parasitic ratio outside |x| < 5 mm
    in_core = int(np.sum(np.abs(final_bm[:, 0]) < 0.005)) if len(final_bm) > 0 else 0
    core_ratio_pct = (100.0 * in_core / len(final_bm)) if len(final_bm) > 0 else 100.0

    tinfo = timing_map.get(spec["name"], {})
    return {
        "key": spec["key"],
        "name": spec["name"],
        "label": spec["label"],
        "w_mm": spec["w_mm"],
        "v_imp_m_s": spec["v"],
        "fy_peak_N": round(float(fy_N[imax]), 2),
        "t_peak_us": round(float(t_us[imax]), 2),
        "t_init_us": t_init_us,
        "y_tip_max_mm": round(float(ytip_arr.max()), 2),
        "n_broken_final": int(nb_arr[-1]),
        "core_ratio_pct": round(core_ratio_pct, 2),
        "v_crack_avg_m_s": round(v_crack_avg_m_s, 1),
        "v_crack_peak_m_s": round(v_crack_peak_m_s, 1),
        "wall_time_s": tinfo.get("wall_time_s"),
        "ms_per_step": tinfo.get("ms_per_step"),
        "n_dem_particles": tinfo.get("n_dem_particles"),
        "n_fem_elems": tinfo.get("n_fem_elems"),
        "dem_bonds": tinfo.get("dem_bonds"),
        "fem_face_bonds": tinfo.get("fem_face_bonds"),
        "_series": {
            "t_mon_us": t_us,
            "uy_mm": uy_mm,
            "fy_N": fy_N,
            "t_vtk_us": times_arr,
            "y_tip_mm": ytip_arr,
            "n_broken": nb_arr,
            "final_bm_mm": final_bm * 1e3,
        },
    }


def make_figures(results: dict[str, dict]) -> None:
    # Fig 1: W60_v2p0 benchmark — Load-time, crack tip y(t), final broken bond spatial map
    if "W60_v2p0" in results:
        r = results["W60_v2p0"]
        s = r["_series"]
        fig, axes = plt.subplots(1, 3, figsize=(15, 4.4), dpi=220)

        ax = axes[0]
        ax.plot(s["t_mon_us"], s["fy_N"] / 1000.0, color="#1f4e79", lw=1.8)
        ax.axvline(r["t_peak_us"], color="#c0392b", ls="--", lw=1.1, label=f"峰值 {r['fy_peak_N']:.0f} N ({r['t_peak_us']:.0f} μs)")
        ax.set_xlabel("时间 t (μs)")
        ax.set_ylabel("冲击载荷 Fy (kN)")
        ax.set_title("(a) 压头冲击载荷时程 (W=60 mm, v=2.0 m/s)")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8.5)

        ax = axes[1]
        ax.plot(s["t_vtk_us"], s["y_tip_mm"], "o-", color="#d35400", ms=3.5, lw=1.8, label=f"平均扩展速度 ≈ {r['v_crack_avg_m_s']:.0f} m/s")
        ax.axhline(5.0, color="gray", ls=":", lw=1.0, label="初始预制切口 y=5 mm")
        ax.set_xlabel("时间 t (μs)")
        ax.set_ylabel("裂纹尖端高度 y_tip (mm)")
        ax.set_title("(b) Mode-I 动态裂纹尖端扩展曲线")
        ax.set_ylim(0, 52)
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8.5)

        ax = axes[2]
        bm = s["final_bm_mm"]
        if len(bm) > 0:
            ax.scatter(bm[:, 0], bm[:, 1], s=8, c="#c0392b", alpha=0.85, label=f"断裂粘结 ({len(bm)} 根)")
        ax.axvline(-29.2, color="#1f4e79", ls="--", lw=1.2, label="FEM–DEM 共生界面")
        ax.axvline(+29.2, color="#1f4e79", ls="--", lw=1.2)
        ax.plot([0, 0], [0, 5], color="black", lw=2.5, label="5 mm 预制切口")
        ax.set_xlim(-35, 35)
        ax.set_ylim(0, 50)
        ax.set_aspect("equal")
        ax.set_xlabel("x (mm)")
        ax.set_ylabel("y (mm)")
        ax.set_title("(c) 贯通裂纹空间形态 (t=800 μs)")
        ax.grid(alpha=0.25)
        ax.legend(fontsize=8, loc="upper right")

        plt.tight_layout()
        fig.savefig(FIG_DIR / "M1_fig01_crack_evolution_W60.png", dpi=220)
        plt.close(fig)

    # Fig 2: Width sensitivity (W40 / W60 / W80 / FullDEM) + §5.4 Efficiency speedup
    w_keys = [k for k in ["W40_v2p0", "W60_v2p0", "W80_v2p0", "FullDEM_v2p0"] if k in results]
    if len(w_keys) >= 2:
        colors = {"W40_v2p0": "#2980b9", "W60_v2p0": "#1f4e79", "W80_v2p0": "#27ae60", "FullDEM_v2p0": "#c0392b"}
        fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.5), dpi=220)

        ax = axes[0]
        for k in w_keys:
            r = results[k]; s = r["_series"]
            ls = "--" if k == "FullDEM_v2p0" else "-"
            ax.plot(s["t_mon_us"], s["fy_N"] / 1000.0, color=colors[k], ls=ls, lw=1.7, label=r["label"])
        ax.set_xlabel("时间 t (μs)")
        ax.set_ylabel("冲击载荷 Fy (kN)")
        ax.set_title("(a) DEM 条带宽度对载荷时程的影响")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8)

        ax = axes[1]
        for k in w_keys:
            r = results[k]; s = r["_series"]
            ls = "--" if k == "FullDEM_v2p0" else "-"
            ax.plot(s["t_vtk_us"], s["y_tip_mm"], color=colors[k], ls=ls, lw=1.8, label=f"{r['label']} (v≈{r['v_crack_avg_m_s']:.0f} m/s)")
        ax.set_xlabel("时间 t (μs)")
        ax.set_ylabel("裂纹尖端高度 y_tip (mm)")
        ax.set_title("(b) DEM 条带宽度对裂纹扩展的影响")
        ax.set_ylim(0, 52)
        ax.grid(alpha=0.3)
        ax.legend(fontsize=7.8)

        ax = axes[2]
        labels = [results[k]["label"].split(" ")[0] for k in w_keys]
        walls = [results[k]["wall_time_s"] or 0.0 for k in w_keys]
        bars = ax.bar(labels, walls, color=[colors[k] for k in w_keys], width=0.55, alpha=0.9)
        ref_wall = results["FullDEM_v2p0"]["wall_time_s"] if "FullDEM_v2p0" in results else None
        for b, w in zip(bars, walls):
            txt = f"{w:.0f}s"
            if ref_wall and w > 0 and w < ref_wall * 0.99:
                txt += f"\n({ref_wall/w:.2f}×)"
            ax.text(b.get_x() + b.get_width() / 2, w + max(walls) * 0.02, txt, ha="center", va="bottom", fontsize=8.5, fontweight="bold")
        ax.set_ylabel("20,000 步挂钟时间 (s)")
        ax.set_title("(c) §5.4 局部共生 vs. 全域纯 DEM 计算耗时")
        ax.set_ylim(0, max(walls) * 1.22 if max(walls) > 0 else 10)
        ax.grid(axis="y", alpha=0.3)

        plt.tight_layout()
        fig.savefig(FIG_DIR / "M1_fig02_width_sensitivity_and_efficiency.png", dpi=220)
        plt.close(fig)

    # Fig 3: Velocity sweep (1.5 / 2.0 / 2.5 m/s at W60)
    v_keys = [k for k in ["W60_v1p5", "W60_v2p0", "W60_v2p5"] if k in results]
    if len(v_keys) >= 2:
        vcolors = {"W60_v1p5": "#27ae60", "W60_v2p0": "#1f4e79", "W60_v2p5": "#c0392b"}
        fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4), dpi=220)

        ax = axes[0]
        for k in v_keys:
            r = results[k]; s = r["_series"]
            ax.plot(s["t_mon_us"], s["fy_N"] / 1000.0, color=vcolors[k], lw=1.8, label=f"v={r['v_imp_m_s']} m/s (峰值 {r['fy_peak_N']:.0f} N)")
        ax.set_xlabel("时间 t (μs)")
        ax.set_ylabel("冲击载荷 Fy (kN)")
        ax.set_title("(a) 不同冲击速度下的载荷时程响应")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8.5)

        ax = axes[1]
        for k in v_keys:
            r = results[k]; s = r["_series"]
            ax.plot(s["t_vtk_us"], s["y_tip_mm"], "o-", ms=3, color=vcolors[k], lw=1.8, label=f"v={r['v_imp_m_s']} m/s (v_c≈{r['v_crack_avg_m_s']:.0f} m/s)")
        ax.set_xlabel("时间 t (μs)")
        ax.set_ylabel("裂纹尖端高度 y_tip (mm)")
        ax.set_title("(b) 不同冲击速度下的裂纹扩展时程")
        ax.set_ylim(0, 52)
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8.5)

        plt.tight_layout()
        fig.savefig(FIG_DIR / "M1_fig03_velocity_sweep.png", dpi=220)
        plt.close(fig)


def main() -> None:
    tpath = BENCH_DIR / "mode1_batch_timing.json"
    timing_map = {}
    if tpath.exists():
        for rec in json.loads(tpath.read_text(encoding="utf-8")):
            timing_map[rec["case"]] = rec

    results = {}
    clean_summary = []
    for spec in CASE_SPECS:
        res = analyze_case(spec, timing_map)
        if res is not None:
            results[spec["key"]] = res
            clean_summary.append({k: v for k, v in res.items() if not k.startswith("_")})

    # Compute speedup relative to FullDEM_v2p0 if present
    ref_wall = results["FullDEM_v2p0"]["wall_time_s"] if "FullDEM_v2p0" in results else None
    for item in clean_summary:
        if ref_wall and item.get("wall_time_s"):
            item["speedup_vs_FullDEM"] = round(ref_wall / item["wall_time_s"], 3)

    (BENCH_DIR / "analysis_mode1_summary.json").write_text(
        json.dumps(clean_summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    make_figures(results)
    print(json.dumps(clean_summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
