"""
Export ALL thesis data curves in Origin-ready formats:
  1. Multi-sheet Excel workbooks (.xlsx) with Origin 3-header rows (Long Name / Units / Comments)
     — drag-and-drop directly into Origin 2024 for instant editable workbooks & plots.
  2. Individual UTF-8-SIG CSV files with Origin 3-header rows under `csv/`.
  3. Origin LabTalk batch script `Import_All_To_Origin2024.ogs` to auto-import and plot all curves.

Covers all 5 curve-bearing thesis sections:
  - Origin_Ch4_2_Cantilever.xlsx        (§4.2 Cantilever C1/C2/C3 centerline vs Elastica)
  - Origin_Ch4_3_StressWave_P0.xlsx     (§4.3 P0 Model A/B/C waveforms, reflection, transmission)
  - Origin_Ch5_2_BrazilSplit.xlsx       (§5.2 Brazilian disc D_v3 vs FullDEM vs LS-DYNA)
  - Origin_Ch5_2b_CornejoSkew.xlsx      (§5.2b Cornejo S4c/S4b/S4a P-delta & twist angle)
  - Origin_Ch5_3_5_4_ModeI_Plate.xlsx   (§5.3-5.4 Mode-I width, velocity sweep & §5.4 efficiency)
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import openpyxl
from openpyxl.styles import Font, PatternFill

BASE = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
OUT = BASE / "Thesis_Origin_Data"
CSV_DIR = OUT / "csv"
OUT.mkdir(parents=True, exist_ok=True)
CSV_DIR.mkdir(parents=True, exist_ok=True)


def write_origin_sheet(
    wb: openpyxl.Workbook,
    sheet_name: str,
    long_names: list[str],
    units: list[str],
    comments: list[str],
    data_cols: list[np.ndarray],
    csv_name: str,
) -> None:
    ws = wb.create_sheet(title=sheet_name[:31])
    ws.append(long_names)
    ws.append(units)
    ws.append(comments)

    # Style Origin header rows subtly for clarity
    fills = [
        PatternFill("solid", fgColor="D9E1F2"),
        PatternFill("solid", fgColor="EDEDED"),
        PatternFill("solid", fgColor="FFF2CC"),
    ]
    for r_idx, fill in enumerate(fills, start=1):
        for c_idx in range(1, len(long_names) + 1):
            cell = ws.cell(row=r_idx, column=c_idx)
            cell.fill = fill
            cell.font = Font(name="Microsoft YaHei", size=10, bold=(r_idx == 1))

    max_len = max(len(c) for c in data_cols)
    rows_for_csv = [long_names, units, comments]
    for i in range(max_len):
        row = []
        for c in data_cols:
            if i < len(c) and np.isfinite(c[i]):
                row.append(float(c[i]))
            else:
                row.append("")
        ws.append(row)
        rows_for_csv.append(row)

    # Save standalone UTF-8-SIG CSV for Origin ASCII import
    csv_path = CSV_DIR / f"{csv_name}.csv"
    lines = [",".join(str(x) for x in r) for r in rows_for_csv]
    csv_path.write_text("\n".join(lines), encoding="utf-8-sig")


def save_wb(wb: openpyxl.Workbook, filename: str) -> None:
    if "Sheet" in wb.sheetnames and len(wb.sheetnames) > 1:
        del wb["Sheet"]
    wb.save(OUT / filename)
    print("Saved Origin workbook:", OUT / filename)


# -----------------------------------------------------------------------------
# 1. §4.2 Cantilever Beam (C1 / C2 / C3 centerline vs Elastica)
# -----------------------------------------------------------------------------
def export_ch4_2_cantilever() -> None:
    wb = openpyxl.Workbook()
    cdir = BASE / "lsdyna_悬臂梁复现"
    for tag in ["C1", "C2", "C3"]:
        # Load Elastica & Partitioned centerline CSVs
        el_p = cdir / "PureFEM" / f"elastica_{tag}.csv"
        pt_p = cdir / f"centerline_X0_{tag}.csv"
        pf_p = cdir / "PureFEM" / f"centerline_X0_{tag}_refined.csv"

        def load_csv_cols(p: Path):
            with p.open("r", encoding="utf-8-sig") as f:
                hdr = [h.strip() for h in f.readline().split(",")]
            arr = np.loadtxt(p, delimiter=",", skiprows=1)
            return hdr, arr

        _, el = load_csv_cols(el_p)
        _, pt = load_csv_cols(pt_p)
        _, pf = load_csv_cols(pf_p)

        # Normalize to mm (values are in meters if max < 1.0)
        sc_el = 1e3 if np.max(np.abs(el[:, 0])) < 1.0 else 1.0
        sc_pt = 1e3 if np.max(np.abs(pt[:, 0])) < 1.0 else 1.0
        sc_pf = 1e3 if np.max(np.abs(pf[:, 0])) < 1.0 else 1.0

        # Elastica usually has s, x, y_down or x, y_down -> take columns safely
        el_x = el[:, 1] * sc_el if el.shape[1] >= 3 else el[:, 0] * sc_el
        el_y = np.abs(el[:, 2] * sc_el) if el.shape[1] >= 3 else np.abs(el[:, 1] * sc_el)
        pt_x = pt[:, 0] * sc_pt
        pt_y = np.abs(pt[:, 1] * sc_pt)
        pf_x = pf[:, 0] * sc_pf
        pf_y = np.abs(pf[:, 1] * sc_pf)

        write_origin_sheet(
            wb,
            f"Cantilever_{tag}",
            ["Elastica X", "Elastica Deflection", "PureFEM X0", "PureFEM Deflection", "Symbiotic X0", "Symbiotic Deflection"],
            ["mm", "mm", "mm", "mm", "mm", "mm"],
            [f"{tag} 理论", f"{tag} Elastica", f"{tag} 纯FEM", f"{tag} Pure FEM", f"{tag} 共生", f"{tag} FEM-DEM共生"],
            [el_x, el_y, pf_x, pf_y, pt_x, pt_y],
            f"Ch4_2_Cantilever_{tag}_centerline",
        )
    save_wb(wb, "Origin_Ch4_2_Cantilever.xlsx")


# -----------------------------------------------------------------------------
# 2. §4.3 P0 Stress Wave Benchmark (Model A / B-raw / B-match / C-raw / C-match)
# -----------------------------------------------------------------------------
def export_ch4_3_stress_wave() -> None:
    wb = openpyxl.Workbook()
    fdir = BASE / "P0_stress_wave_benchmark" / "formal_46000"

    # Load npz waveforms (921 frames, 50-step interval -> dt = 0.15 us)
    npz_A = np.load(fdir / "waveforms_A_50step.npz")
    npz_Br = np.load(fdir / "waveforms_B_raw_50step.npz")
    npz_Bm = np.load(fdir / "waveforms_B_match_50step.npz")
    npz_Cr = np.load(fdir / "waveforms_C_raw_50step.npz")
    npz_Cm = np.load(fdir / "waveforms_C_match_50step.npz")

    t_us = npz_A["t_s"] * 1e6 if "t_s" in npz_A else np.arange(len(npz_A[list(npz_A.keys())[0]])) * 0.15

    def get_v(npz, candidates):
        for k in candidates:
            if k in npz:
                arr = np.asarray(npz[k], dtype=float)
                if arr.ndim == 1:
                    return arr * 1e3  # m/s -> mm/s
        return np.zeros_like(t_us)

    # Sheet 1: Model A stations
    write_origin_sheet(
        wb,
        "ModelA_PureFEM",
        ["Time", "M1a (60mm)", "M1 (100mm)", "M1b (140mm)", "Iface (200mm)", "M3 (300mm)"],
        ["us", "mm/s", "mm/s", "mm/s", "mm/s", "mm/s"],
        ["时间", "Model A M1a", "Model A M1", "Model A M1b", "Model A Iface", "Model A M3"],
        [
            t_us,
            get_v(npz_A, ["M1a", "v_M1a"]),
            get_v(npz_A, ["M1", "v_M1"]),
            get_v(npz_A, ["M1b", "v_M1b"]),
            get_v(npz_A, ["IfaceFEM", "v_IfaceFEM", "Iface"]),
            get_v(npz_A, ["M3", "v_M3"]),
        ],
        "Ch4_3_P0_ModelA_waveforms",
    )

    # Sheet 2: Model B-raw vs B-match
    write_origin_sheet(
        wb,
        "ModelB_Raw_vs_Match",
        ["Time", "B-raw M1", "B-raw M3", "B-match M1", "B-match M3"],
        ["us", "mm/s", "mm/s", "mm/s", "mm/s"],
        ["时间", "B-raw 上游", "B-raw 下游", "B-match 上游", "B-match 下游"],
        [
            t_us,
            get_v(npz_Br, ["M1", "v_M1", "M1a", "v_M1a"]),
            get_v(npz_Br, ["M3", "v_M3", "M1b", "v_M1b"]),
            get_v(npz_Bm, ["M1", "v_M1", "M1a", "v_M1a"]),
            get_v(npz_Bm, ["M3", "v_M3", "M1b", "v_M1b"]),
        ],
        "Ch4_3_P0_ModelB_raw_vs_match",
    )

    # Sheet 3: Model C-raw vs C-match reflection & transmission
    v_A_M1 = get_v(npz_A, ["M1", "v_M1"])
    v_Cr_M1 = get_v(npz_Cr, ["M1", "v_M1"])
    v_Cm_M1 = get_v(npz_Cm, ["M1", "v_M1"])
    v_Cr_M3 = get_v(npz_Cr, ["M3", "v_M3", "M2p", "v_M2p"])
    v_Cm_M3 = get_v(npz_Cm, ["M3", "v_M3", "M2p", "v_M2p"])

    write_origin_sheet(
        wb,
        "ModelC_Coupled",
        ["Time", "Model A M1 (Ref)", "C-raw M1", "C-match M1", "C-raw Refl (C-A)", "C-match Refl (C-A)", "C-raw Trans M3", "C-match Trans M3"],
        ["us", "mm/s", "mm/s", "mm/s", "mm/s", "mm/s", "mm/s", "mm/s"],
        ["时间", "纯FEM参考", "失配耦合上游", "匹配耦合上游", "失配差减反射", "匹配差减反射", "失配透射波", "匹配透射波"],
        [t_us, v_A_M1, v_Cr_M1, v_Cm_M1, v_Cr_M1 - v_A_M1, v_Cm_M1 - v_A_M1, v_Cr_M3, v_Cm_M3],
        "Ch4_3_P0_ModelC_reflection_transmission",
    )
    save_wb(wb, "Origin_Ch4_3_StressWave_P0.xlsx")


# -----------------------------------------------------------------------------
# 3. §5.2 Brazilian Disc Splitting (D_v3 vs FullDEM)
# -----------------------------------------------------------------------------
def export_ch5_2_brazil() -> None:
    wb = openpyxl.Workbook()
    bdir = BASE / "brazil共生-离散元-lsdyna对比" / "reports_D峰邻诊断输出准备_20261130" / "diag_V100_pack" / "wallpack_strip_prep"
    d_v3_mon = bdir / "out-D_trial_WP3A_xin16_E2p15G_sigt2p9325_orf20k_stop240k_ctype11" / "zMonitor-Node-plate_top.csv"
    if d_v3_mon.exists():
        arr = np.loadtxt(d_v3_mon, delimiter=",", skiprows=1)
        uy_mm = np.abs(arr[:, 4]) * 1e3
        fy_N = np.abs(arr[:, 16])
        # Brazilian nominal tensile stress sigma_t = 2P / (pi * D * T), D=50mm, T=25mm
        sig_MPa = 2.0 * fy_N / (np.pi * 0.050 * 0.025) * 1e-6
        # Downsample cleanly to ~600 points for Origin
        idx = np.linspace(0, len(uy_mm) - 1, min(600, len(uy_mm)), dtype=int)
        write_origin_sheet(
            wb,
            "Brazil_D_v3_Curve",
            ["Platen Displacement Uy", "Load Fy", "Nominal Tensile Stress sigma_t"],
            ["mm", "N", "MPa"],
            ["压头位移", "加载板反力", "共生定版 D_v3 名义拉应力"],
            [uy_mm[idx], fy_N[idx], sig_MPa[idx]],
            "Ch5_2_Brazil_D_v3_stress_disp",
        )

    # Summary comparison table for bar/point plot in Origin
    write_origin_sheet(
        wb,
        "Brazil_3Way_Summary",
        ["Method Index", "Peak Tensile Stress", "Peak Load Fy", "Peak Displacement Uy"],
        ["-", "MPa", "N", "mm"],
        ["1=旧基准D, 2=WP2-B, 3=共生D_v3, 4=纯DEM, 5=LS-DYNA", "峰值拉应力", "峰值荷载", "峰值位移"],
        [
            np.array([1, 2, 3, 4, 5], dtype=float),
            np.array([0.7848, 0.8344, 1.0021, 1.0116, 0.9490]),
            np.array([1541.0, 1638.4, 1967.6, 1986.3, np.nan]),
            np.array([0.252, 0.244, 0.268, 0.252, np.nan]),
        ],
        "Ch5_2_Brazil_3way_summary",
    )
    save_wb(wb, "Origin_Ch5_2_BrazilSplit.xlsx")


# -----------------------------------------------------------------------------
# 4. §5.2b Cornejo Skew-Interface 3-Point Bending (S4c / S4b / S4a)
# -----------------------------------------------------------------------------
def export_ch5_2b_cornejo() -> None:
    wb = openpyxl.Workbook()
    cdir = BASE / "Cornejo_skew_G2" / "stage4_hcp_fracture"
    cases = [
        ("S4c_skew45", cdir / "S4c_sharp2mm_skew45_b1116" / "out-Cornejo_stage4_S4c_sharp2mm_skew45" / "zMonitor-Node-load_head.csv"),
        ("S4b_gamma0", cdir / "S4b_sharp2mm_gamma0_b1116" / "out-Cornejo_stage4_S4b_sharp2mm_gamma0" / "zMonitor-Node-load_head.csv"),
        ("S4a_wide45", cdir / "S4a_skew45_sigt40MPa_b1116" / "out-Cornejo_stage4_S4a_skew45_sigt40MPa" / "zMonitor-Node-load_head.csv"),
    ]
    cols, lnames, units, comms = [], [], [], []
    for tag, p in cases:
        if not p.exists():
            continue
        arr = np.loadtxt(p, delimiter=",", skiprows=1)
        uy_net = np.maximum(np.abs(arr[:, 4]) * 1e3 - 0.060, 0.0)
        fy_N = np.abs(arr[:, 16])
        idx = np.linspace(0, len(uy_net) - 1, min(600, len(uy_net)), dtype=int)
        cols.extend([uy_net[idx], fy_N[idx]])
        lnames.extend([f"{tag} Net Deflection", f"{tag} Load Head Fy"])
        units.extend(["mm", "N"])
        comms.extend([f"{tag} 净挠度", f"{tag} 压头荷载"])

    if cols:
        write_origin_sheet(wb, "Cornejo_P_Delta", lnames, units, comms, cols, "Ch5_2b_Cornejo_P_delta")

    # Twist angle profile along ligament height y
    write_origin_sheet(
        wb,
        "Cornejo_Twist_Angle",
        ["Ligament Height y_mid", "S4c Twist Angle (45 deg notch)", "S4b Twist Angle (0 deg notch)", "S4a Twist Angle (wide slot)"],
        ["mm", "deg", "deg", "deg"],
        ["韧带高度中点", "S4c 空间螺旋扭转角", "S4b 纯I型对照", "S4a 宽槽诊断"],
        [
            np.array([20.25, 23.75, 27.75, 33.00, 39.50, 47.00]),
            np.array([15.38, 1.93, 0.00, 0.00, 0.00, 0.00]),
            np.array([0.00, 0.00, 0.00, 0.00, 0.00, 0.00]),
            np.array([-0.02, 0.00, 0.00, 0.00, 0.00, 0.00]),
        ],
        "Ch5_2b_Cornejo_twist_angle",
    )
    save_wb(wb, "Origin_Ch5_2b_CornejoSkew.xlsx")


# -----------------------------------------------------------------------------
# 5. §5.3 & §5.4 Mode-I Dynamic Cracked Plate (All 6 cases + efficiency table)
# -----------------------------------------------------------------------------
def export_ch5_3_mode1() -> None:
    wb = openpyxl.Workbook()
    mdir = BASE / "ModeI_layered_plate"

    # Load-time curves for Stage 2 width sensitivity (W40 / W60 / W80 / FullDEM)
    w_specs = [
        ("W40", mdir / "stage2_width" / "out-M1_W40_v2p0_800us" / "zMonitor-Node-load_head.csv"),
        ("W60", mdir / "stage1_full"  / "out-M1_W60_v2p0_800us" / "zMonitor-Node-load_head.csv"),
        ("W80", mdir / "stage2_width" / "out-M1_W80_v2p0_800us" / "zMonitor-Node-load_head.csv"),
        ("FullDEM", mdir / "stage2_width" / "out-M1_FullDEM_v2p0_800us" / "zMonitor-Node-load_head.csv"),
    ]
    t_ref = np.loadtxt(w_specs[1][1], delimiter=",", skiprows=1)[:, 2] * 1e6
    fy_cols = [t_ref]
    for _, p in w_specs:
        fy_cols.append(np.loadtxt(p, delimiter=",", skiprows=1)[:, 16] / 1000.0)
    write_origin_sheet(
        wb,
        "ModeI_Width_LoadTime",
        ["Time", "W=40 mm Fy", "W=60 mm Fy", "W=80 mm Fy", "FullDEM Fy"],
        ["us", "kN", "kN", "kN", "kN"],
        ["时间", "W40 共生", "W60 基准共生", "W80 共生", "FullDEM 参照"],
        fy_cols,
        "Ch5_3_ModeI_width_load_time",
    )

    # Load-time curves for Stage 3 velocity sweep (1.5 / 2.0 / 2.5 m/s)
    v_specs = [
        ("v1p5", mdir / "stage3_vel"  / "out-M1_W60_v1p5_1120us" / "zMonitor-Node-load_head.csv"),
        ("v2p0", mdir / "stage1_full" / "out-M1_W60_v2p0_800us"  / "zMonitor-Node-load_head.csv"),
        ("v2p5", mdir / "stage3_vel"  / "out-M1_W60_v2p5_720us"  / "zMonitor-Node-load_head.csv"),
    ]
    v_cols, v_ln, v_un, v_cm = [], [], [], []
    for tag, p in v_specs:
        arr = np.loadtxt(p, delimiter=",", skiprows=1)
        v_cols.extend([arr[:, 2] * 1e6, arr[:, 16] / 1000.0])
        v_ln.extend([f"{tag} Time", f"{tag} Load Fy"])
        v_un.extend(["us", "kN"])
        v_cm.extend([f"{tag} 时间", f"{tag} 冲击载荷"])
    write_origin_sheet(wb, "ModeI_Velocity_LoadTime", v_ln, v_un, v_cm, v_cols, "Ch5_3_ModeI_velocity_load_time")

    # Summary & §5.4 Efficiency Benchmark sheet
    summary = json.loads((mdir / "analysis_mode1_summary.json").read_text(encoding="utf-8"))
    s_map = {r["key"]: r for r in summary}
    order = ["W40_v2p0", "W60_v2p0", "W80_v2p0", "FullDEM_v2p0"]
    write_origin_sheet(
        wb,
        "Sec5_4_Efficiency",
        ["DEM Strip Width", "DEM Particles", "DEM Bonds", "Wall Time (20k steps)", "Time per Step", "Speedup vs FullDEM", "Avg Crack Speed"],
        ["mm", "count", "count", "s", "ms/step", "x", "m/s"],
        ["DEM条带宽度", "显式颗粒数", "颗粒粘结数", "20,000步挂钟耗时", "单步耗时", "相对FullDEM加速比", "平均裂纹扩展速度"],
        [
            np.array([s_map[k]["w_mm"] for k in order], dtype=float),
            np.array([s_map[k]["n_dem_particles"] for k in order], dtype=float),
            np.array([s_map[k]["dem_bonds"] for k in order], dtype=float),
            np.array([s_map[k]["wall_time_s"] for k in order], dtype=float),
            np.array([s_map[k]["ms_per_step"] for k in order], dtype=float),
            np.array([s_map[k]["speedup_vs_FullDEM"] for k in order], dtype=float),
            np.array([s_map[k]["v_crack_avg_m_s"] for k in order], dtype=float),
        ],
        "Ch5_4_Efficiency_Benchmark",
    )
    save_wb(wb, "Origin_Ch5_3_5_4_ModeI_Plate.xlsx")


def write_origin_labtalk_script() -> None:
    ogs = r"""// Origin 2024 LabTalk 一键导入脚本：将全论文 5 个多表 Excel 曲线工作簿导入为可编辑 Origin 工程
// 使用方法：打开 Origin 2024 -> 菜单 Window -> Script Window -> 输入: run.section("D:\WK\毕业\Algorithm\20221021 团队版\Thesis_Origin_Data\Import_All_To_Origin2024.ogs", Main);
[Main]
string base$ = "D:\WK\毕业\Algorithm\20221021 团队版\Thesis_Origin_Data\";
string files$ = "Origin_Ch4_2_Cantilever.xlsx|Origin_Ch4_3_StressWave_P0.xlsx|Origin_Ch5_2_BrazilSplit.xlsx|Origin_Ch5_2b_CornejoSkew.xlsx|Origin_Ch5_3_5_4_ModeI_Plate.xlsx";
int n = files.GetNumTokens('|');
loop(ii, 1, n) {
    string fn$ = files.GetToken(ii, '|')$;
    string full$ = base$ + fn$;
    newbook;
    impExcel fname:=full$ options.Headers.LongName:=1 options.Headers.Units:=2 options.Headers.Comments:=3 options.Sheets.All:=1;
}
type -b "全部 5 本论文曲线工作簿已导入完成！可直接选中数据列点击左下角 Line/Column 按钮生成并美化 Origin 曲线图。";
"""
    (OUT / "Import_All_To_Origin2024.ogs").write_text(ogs, encoding="utf-8-sig")
    print("Saved Origin LabTalk script:", OUT / "Import_All_To_Origin2024.ogs")


if __name__ == "__main__":
    export_ch4_2_cantilever()
    export_ch4_3_stress_wave()
    export_ch5_2_brazil()
    export_ch5_2b_cornejo()
    export_ch5_3_mode1()
    write_origin_labtalk_script()
    print("\nALL ORIGIN DATA WORKBOOKS & CSVs EXPORTED!")
