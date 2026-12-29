"""Pack Pure FEM C3D4 lc0040 (C1, C3) results for LS-DYNA comparison. No solver.

Output: lsdyna_悬臂梁复现/PureFEM_lc0040/ (refuses to overwrite an existing folder).
Centerline uses the mesh-independent local-fit method of post_C1_lc_convergence.py.
"""
from __future__ import annotations

import csv
import math
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cantilever_elastica_compare import L, elastica_tip  # noqa: E402
from fe_refined_shape_quantify import samples_fe  # noqa: E402
from partitioned_shape_quantify import elastica_rows  # noqa: E402
import post_C1_lc_convergence as pc  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
DST = ROOT / "lsdyna_悬臂梁复现" / "PureFEM_lc0040"
CASES = {
    "C1": {"P": 23.77, "py": -14853, "stems": {
        "lc0060": "cantilever_fe_quasistatic_C1_fine",
        "lc0048": "cantilever_fe_quasistatic_C1_lc0048",
        "lc0040": "cantilever_fe_quasistatic_C1_lc0040"}},
    "C3": {"P": 126.74, "py": -79210, "stems": {
        "lc0060": "cantilever_fe_static_refined_C3",
        "lc0048": "cantilever_fe_static_refined_C3_lc0048",
        "lc0040": "cantilever_fe_static_refined_C3_lc0040"}},
}
LCS = {"lc0060": 0.006, "lc0048": 0.0048, "lc0040": 0.004}
W0 = pc.SHAPE_W


def write_csv(path: Path, rows: list[dict]) -> None:
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def interp(xq: float, xp: list[float], fp: list[float]) -> float:
    return pc._interp(xq, xp, fp)


def fe_at(raw: list[dict], x0: float) -> tuple[float, float]:
    """(x, y_down) of the deformed centerline at material coordinate x0."""
    if x0 <= 0.0:
        return 0.0, 0.0
    w = W0
    while True:
        pts = [r for r in raw if abs(r["x0_m"] - x0) <= w]
        if len(pts) >= 4 and len({round(r["x0_m"], 9) for r in pts}) >= 2:
            break
        w *= 1.25
    n = len(pts)
    d = [r["x0_m"] - x0 for r in pts]
    md = sum(d) / n
    sdd = sum((v - md) ** 2 for v in d)

    def at0(key: str) -> float:
        f = [r[key] for r in pts]
        mf = sum(f) / n
        b = sum((a - md) * (c - mf) for a, c in zip(d, f)) / sdd
        return mf - b * md

    return at0("x_num_m"), at0("y_num_down_m")


def centerline_rows(raw: list[dict], ela: list[dict], grid: list[float], arc: bool) -> list[dict]:
    se = [r["s_m"] for r in ela]
    xe = [r["x_m"] for r in ela]
    ye = [r["y_down_m"] for r in ela]
    out = []
    for x0 in grid:
        x_e, y_e = interp(x0, se, xe), interp(x0, se, ye)
        x_f, y_f = fe_at(raw, x0)
        row = {}
        if arc:
            row["s_over_L"] = f"{x0 / L:.2f}"
            row["s_m"] = f"{x0:.6f}"
        else:
            row["X0_m"] = f"{x0:.6f}"
        row.update({
            "x_elastica_m": f"{x_e:.6e}", "y_down_elastica_m": f"{y_e:.6e}",
            "ux_elastica_m": f"{x_e - x0:.6e}", "uy_down_elastica_m": f"{y_e:.6e}",
            "uy_up_elastica_m": f"{-y_e:.6e}",
            "x_fe_lc0040_m": f"{x_f:.6e}", "y_down_fe_lc0040_m": f"{y_f:.6e}",
            "ux_fe_lc0040_m": f"{x_f - x0:.6e}", "uy_down_fe_lc0040_m": f"{y_f:.6e}",
            "uy_up_fe_lc0040_m": f"{-y_f:.6e}",
            "dx_m": f"{x_f - x_e:.6e}", "dy_down_m": f"{y_f - y_e:.6e}",
        })
        out.append(row)
    return out


def level_metrics(case: str, tag: str, stem: str, P: float, yL: float) -> dict:
    mh = pc.mesh_h(ROOT / f"{stem}.inp")
    tm = pc.tip_metrics(stem)
    raw, vtk_step = samples_fe(stem)
    err = pc.shape_local(raw, elastica_rows(P))
    st = pc.stats(err)
    dt = tm["t_end"] / tm["step_end"]
    return {
        "Case": case, "Level": tag, "lc_m": LCS[tag],
        "nodes": mh["n_nodes"], "tets": mh["n_tets"],
        "h_edge_median_mm": mh["h_edge_median"] * 1e3, "h_vol_mm": mh["h_vol"] * 1e3,
        "t_end_s": tm["t_end"], "steps": tm["step_end"] - 1, "dt_s": dt,
        "Elastica_yL_mm": yL * 1e3,
        "Uy_end10_mean_mm": tm["Uy_end10_mean"] * 1e3, "e_end10_pct": (tm["Uy_end10_mean"] - yL) / yL * 100,
        "Uy_end10_ptp_mm": tm["Uy_end10_ptp"] * 1e3,
        "Uy_window_mean_mm": tm["Uy_window_mean"] * 1e3, "e_window_pct": (tm["Uy_window_mean"] - yL) / yL * 100,
        "Uy_window_ptp_mm": tm["Uy_window_ptp"] * 1e3,
        "Vy_end10_max_mps": tm["Vy_end10_max"], "Vy_window_max_mps": tm["Vy_window_max"],
        "drift_over_L": tm["drift_over_L"],
        "Shape_RMS_mm": st["rms_y"], "Shape_RMS_over_L_pct": st["rms_y"] / (L * 1e3) * 100,
        "Shape_Max_mm": st["max_y"], "Shape_vtk_t_s": vtk_step * dt,
        "_raw": raw,
    }


def fmt(v):
    return f"{v:.6g}" if isinstance(v, float) else v


def main() -> None:
    if DST.exists():
        raise SystemExit(f"exists, refuse overwrite: {DST}")
    DST.mkdir(parents=True)
    conv_rows, fit_rows, tip_rows, info = [], [], [], {}
    for case, c in CASES.items():
        P = c["P"]
        thL, xL, yL = elastica_tip(P)
        ela = elastica_rows(P)
        write_csv(DST / f"elastica_{case}.csv", [{k: fmt(v) for k, v in r.items()} for r in ela])
        lv = {tag: level_metrics(case, tag, stem, P, yL) for tag, stem in c["stems"].items()}
        for tag in ("lc0060", "lc0048", "lc0040"):
            conv_rows.append({k: fmt(v) for k, v in lv[tag].items() if not k.startswith("_")})
        h = [lv[t]["h_edge_median_mm"] for t in ("lc0060", "lc0048", "lc0040")]
        for ekey, lab in (("e_end10_pct", "end10"), ("e_window_pct", "window_0.05s")):
            e = [lv[t][ekey] for t in ("lc0060", "lc0048", "lc0040")]
            f3 = pc.fit3(h, e)
            f2 = pc.fit_fixed(h, e, 2.0)
            fit_rows.append({"Case": case, "tip_measure": lab, "h_def": "h_edge_median_mm",
                             "e0_pct": fmt(f3["e0"]), "p": fmt(f3["p"]), "C": fmt(f3["C"]),
                             "e0_pct_if_p2": fmt(f2["e0"]), "case_ABC": pc.classify(f3, 3)})
        m = lv["lc0040"]
        raw = m["_raw"]
        x0_grid = [i * 0.005 for i in range(91)]
        write_csv(DST / f"centerline_X0_{case}_lc0040.csv", centerline_rows(raw, ela, x0_grid, False))
        arc_grid = [i * L / 100 for i in range(101)]
        write_csv(DST / f"centerline_arc_{case}_lc0040.csv", centerline_rows(raw, ela, arc_grid, True))
        write_csv(DST / f"shape_{case}_lc0040.csv",
                  [{k: fmt(v) for k, v in r.items()} for r in sorted(raw, key=lambda r: r["x0_m"])])
        tip_rows.append({
            "Case": case, "P_N": P, "py_Pa": c["py"], "Elastica_yL_mm": f"{yL*1e3:.3f}",
            "thetaL_deg": f"{math.degrees(thL):.3f}", "xL_m": f"{xL:.5f}",
            "FE_lc0040_yL_end10_mm": f"{m['Uy_end10_mean_mm']:.3f}", "e_end10_pct": f"{m['e_end10_pct']:.3f}",
            "Uy_end10_ptp_mm": f"{m['Uy_end10_ptp_mm']:.4f}",
            "FE_lc0040_yL_window_mm": f"{m['Uy_window_mean_mm']:.3f}", "e_window_pct": f"{m['e_window_pct']:.3f}",
            "Uy_window_ptp_mm": f"{m['Uy_window_ptp_mm']:.3f}",
            "Vy_end10_max_mps": f"{m['Vy_end10_max_mps']:.3e}", "Vy_window_max_mps": f"{m['Vy_window_max_mps']:.3e}",
            "drift_over_L": f"{m['drift_over_L']:.3e}",
            "tip_status_10pct": "PASS" if abs(m["e_end10_pct"]) <= 10 else "FAIL",
            "drift_status": "PASS" if m["drift_over_L"] < 1e-4 else "FAIL",
            "velocity_status": "PASS" if m["Vy_end10_max_mps"] < 1e-3 else "FAIL",
            "Shape_RMS_over_L_pct": f"{m['Shape_RMS_over_L_pct']:.3f}",
            "Shape_vtk_t_s": f"{m['Shape_vtk_t_s']:.4f}",
            "h_edge_median_mm": f"{m['h_edge_median_mm']:.3f}",
        })
        info[case] = (lv, yL, thL, xL)
        for src, name in (("shape_levels_vs_elastica.png", f"fig_{case}_shape_levels_vs_elastica.png"),
                          ("tip_error_vs_h.png", f"fig_{case}_tip_error_vs_h.png")):
            shutil.copy2(ROOT / f"out-{case}_lc_convergence" / src, DST / name)
        shutil.copy2(ROOT / f"{c['stems']['lc0040']}.inp", DST / f"{c['stems']['lc0040']}.inp")

    write_csv(DST / "tip_summary_PureFEM_lc0040.csv", tip_rows)
    write_csv(DST / "mesh_convergence_C1_C3.csv", conv_rows)
    write_csv(DST / "mesh_convergence_fit_C1_C3.csv", fit_rows)
    (DST / "SOURCE_INP.txt").write_text(
        "C1 lc0040: cantilever_fe_quasistatic_C1_lc0040.inp -> out-cantilever_fe_quasistatic_C1_lc0040\n"
        "C3 lc0040: cantilever_fe_static_refined_C3_lc0040.inp -> out-cantilever_fe_static_refined_C3_lc0040\n"
        "mesh generator: tools/make_cantilever_c1_lc.py (gmsh lc=0.004, same as make_cantilever_c1_fine.py)\n"
        "C3 inp = C1 inp with *SForceBoundary magnitude -14853 -> -79210 only\n"
        "solver: 团队版-2026-09-18/FemDem.exe (7.4.37 CPU)\n"
        "post: tools/post_C1_lc_convergence.py [C1|C3], tools/pack_lsdyna_lc0040.py\n",
        encoding="utf-8")
    write_readme(info, fit_rows)
    print("wrote", DST)
    for p in sorted(DST.iterdir()):
        print(" ", p.name)


def write_readme(info: dict, fit_rows: list[dict]) -> None:
    m1, m3 = info["C1"][0]["lc0040"], info["C3"][0]["lc0040"]
    fr = {(r["Case"], r["tip_measure"]): r for r in fit_rows}
    t = []
    a = t.append
    a("Pure FEM C3D4 lc0040 悬臂梁结果（供 LS-DYNA 对比）")
    a("=" * 60)
    a("")
    a("0. 本目录文件")
    a("  tip_summary_PureFEM_lc0040.csv     C1/C3 末端位移汇总（lc0040）")
    a("  centerline_X0_C*_lc0040.csv        推荐：按变形前 X0 对齐（0~0.45 m，步长 5 mm），Elastica 与 FE 并列")
    a("  centerline_arc_C*_lc0040.csv       按 s/L=0..1 对齐（101 点），形状 RMS 按此表计算")
    a("  shape_C*_lc0040.csv                原始中心带节点（|y-0.02|,|z-0.02|<=6 mm）变形数据")
    a("  elastica_C*.csv                    Elastica 曲线 s_m,x_m,y_down_m,theta_deg")
    a("  mesh_convergence_C1_C3.csv         三级网格（lc0060/0048/0040）全部指标")
    a("  mesh_convergence_fit_C1_C3.csv     三点拟合 e = e0 + C h^p")
    a("  fig_C*_shape_levels_vs_elastica.png / fig_C*_tip_error_vs_h.png")
    a("  *.inp, SOURCE_INP.txt              输入文件与来源")
    a("")
    a("1. 单位与参数")
    a("  推荐 mm-tonne-s-N-MPa：L=450 mm, b=h=40 mm, E=150 MPa, nu=0.3, rho=2.3e-9 t/mm^3,")
    a("    I=2.133333e5 mm^4, EI=3.2e7 N*mm^2, A=1600 mm^2")
    a("  或 m-kg-s-N-Pa：L=0.45, b=h=0.04, E=1.5e8, nu=0.3, rho=2300, EI=32 N*m^2")
    a("  载荷（X=L 端面均布面力，-Y 方向，方向固定不随动）：")
    a("    C1 py=-14853 Pa (-0.014853 MPa), P=23.77 N")
    a("    C3 py=-79210 Pa (-0.079210 MPa), P=126.74 N")
    a("")
    a("2. 几何 / 边界 / 网格")
    a("  直梁 X:0..L, Y:0..h, Z:0..b；中心线 Y=h/2, Z=b/2")
    a("  X=0 端面：全部节点 Ux=Uy=Uz=0")
    a("  X=L 端面：118 个 CPS3 面单元上施加 -Y 面力（MultiFracS *SForceBoundary）")
    a(f"  网格：gmsh lc=0.004 m，C3D4 线性四面体，{m1['nodes']} 节点，{m1['tets']} 单元，")
    a(f"    实测边长中位数 h={m1['h_edge_median_mm']:.3f} mm（截面高度方向约 8 个单元尺度，40/h）")
    a("  材料：线弹性 CModelType=1（增量弹性），TotalOrIncrementMethod=1；已验证与全量线弹性等价")
    a("  求解：显式动力，*DampNode 2,0,0.35（局部阻尼），自动步长 "
      f"dt={m1['dt_s']:.4e} s，{m1['steps']} 步，T={m1['t_end_s']:.4f} s")
    a("  tip 监测点：节点 5 = (0.45, 0, 0.04)，即 X=L 端面的一个角点（不是截面形心）")
    a("")
    a("3. Elastica 基准（Euler-Bernoulli，不含剪切）")
    for case in ("C1", "C3"):
        _, yL, thL, xL = info[case]
        a(f"  {case}: y_down={yL*1e3:.3f} mm, theta_L={math.degrees(thL):.3f} deg, xL={xL:.5f} m")
    a("  注：三维实体相对 Euler 梁有剪切柔化，小变形一阶估算约 +0.6%，故实体连续体极限应略大于 Elastica。")
    a("")
    a("4. lc0040 结果")
    a("  e_tip = (|Uy| - y_Elastica) / y_Elastica * 100%")
    a("  end10 = tip 监测最后 10 条记录均值（1000 步）；window = 最后 0.05 s 均值")
    for case, m in (("C1", m1), ("C3", m3)):
        a(f"  [{case}] Uy_end10={m['Uy_end10_mean_mm']:.3f} mm  e_end10={m['e_end10_pct']:+.3f}%  "
          f"ptp={m['Uy_end10_ptp_mm']:.4f} mm")
        a(f"        Uy_window={m['Uy_window_mean_mm']:.3f} mm  e_window={m['e_window_pct']:+.3f}%  "
          f"ptp={m['Uy_window_ptp_mm']:.3f} mm")
        a(f"        Vy_end10_max={m['Vy_end10_max_mps']:.2e} m/s  Vy_window_max={m['Vy_window_max_mps']:.2e} m/s  "
          f"drift/L={m['drift_over_L']:.2e}")
        a(f"        Shape RMS={m['Shape_RMS_mm']:.3f} mm  RMS/L={m['Shape_RMS_over_L_pct']:.3f}%  "
          f"Max={m['Shape_Max_mm']:.3f} mm  (vtk t={m['Shape_vtk_t_s']:.4f} s)")
    a("  验收：tip 10% 门槛 2/2 PASS；drift 2/2 PASS；velocity(|Vy|<1e-3) 2/2 FAIL")
    a("  不要写成“完全准静态”：末段仍有残余振荡（C3 最后 0.05 s 的 Uy 峰峰值约 1.8 mm）。")
    a("")
    a("5. 网格收敛（三级 lc0060/0048/0040，h=边长中位数）")
    for case in ("C1", "C3"):
        lv = info[case][0]
        a(f"  {case}: e_end10 = " + " -> ".join(f"{lv[t]['e_end10_pct']:+.3f}%" for t in ("lc0060", "lc0048", "lc0040"))
          + "   RMS/L = " + " -> ".join(f"{lv[t]['Shape_RMS_over_L_pct']:.3f}%" for t in ("lc0060", "lc0048", "lc0040")))
        for lab in ("end10", "window_0.05s"):
            r = fr[(case, lab)]
            a(f"      fit({lab}): e0={float(r['e0_pct']):+.3f}%  p={float(r['p']):.2f}  (p=2 时 e0={float(r['e0_pct_if_p2']):+.3f}%)")
    a("  结论：零网格尺度误差约 0~+1%，落在 Elastica 附近；e0 精确值受末段残余振荡影响，只宜给区间。")
    a("")
    a("6. 与 LS-DYNA 对比建议")
    a("  - 主比较：centerline_X0_C*_lc0040.csv，LS-DYNA 按变形前 X0 取中心线 (Y=h/2, Z=b/2) 节点位移对齐。")
    a("  - 形状 RMS：用 centerline_arc 表的 s/L 网格，与 Elastica 同口径。")
    a("  - tip：建议同时输出 LS-DYNA 的中心点和角点 (0.45,0,0.04) 的 Uy；本结果 tip 为角点。")
    a("  - 符号：本目录 y_down 为向下为正，uy_up = -y_down。")
    a("  - LS-DYNA 若用隐式静力或动力松弛，应与本结果的 lc0040 离散误差（约 -2%~-3%）和 Elastica 分开比较；")
    a("    LS-DYNA 实体单元类型（如 ELFORM 10/13/16、全积分六面体）不同，离散偏刚程度也会不同。")
    a("  - 形状数据取自 t≈0.6295 s 的 vtk，tip 数据取自 T≈0.6745 s 末段；两者时刻不同，处于残余振荡中。")
    (DST / "README_PureFEM_lc0040.txt").write_text("\n".join(t) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
