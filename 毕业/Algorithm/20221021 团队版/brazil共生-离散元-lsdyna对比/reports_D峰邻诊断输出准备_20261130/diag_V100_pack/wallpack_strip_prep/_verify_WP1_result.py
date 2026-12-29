# -*- coding: utf-8 -*-
"""
V100 跑完拷回后的一键自动验收脚本：
自动扫描本目录下的 out-D_trial_WP1_* 目录，读取 z-BD 原始曲线与 100k/120k VTK（若存在），
与正式基准 D (0.7848 MPa)、Trial B1 (0.7586 MPa)、分区纯 DEM d50_fin_b255 (1.0116 MPa) 及 LS-DYNA (0.949 MPa) 进行四方定量对标。
"""
import os, sys, glob, csv, json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
BASE_DIR = r"D:\WK\毕业\Algorithm\20221021 团队版\brazil共生-离散元-lsdyna对比"
BD_FORMAL_D = os.path.join(BASE_DIR, r"共生\out-D_d50pack_symbiotic_v2p2_ctype11\z-BD-D_d50pack_symbiotic_v2p2_ctype11.csv")
BD_D50      = os.path.join(BASE_DIR, r"z-BD-d50_fin_b255.csv")
BD_LSDYNA   = os.path.join(BASE_DIR, r"bd_e569_cdpm4_curve.csv")

def load_bd(path):
    rows = []
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        rdr = csv.reader(f)
        hdr = next(rdr)
        for r in rdr:
            if r and r[0].strip():
                rows.append([float(x) for x in r])
    return np.array(rows, dtype=float)

candidates = sorted(glob.glob(os.path.join(HERE, "out-D_trial_WP1_*", "z-BD-*.csv")))
if not candidates:
    print("尚未检测到拷回的 out-D_trial_WP1_*/z-BD-*.csv 结果目录。请在 V100 计算完成拷回后再运行本脚本。")
    sys.exit(0)

dD  = load_bd(BD_FORMAL_D)
d50 = load_bd(BD_D50)

for bd_path in candidates:
    arr = load_bd(bd_path)
    ipk = int(np.argmax(arr[:, 2]))
    pk_step, pk_uy, pk_fy, pk_sig, pk_ek, pk_es = arr[ipk, 0], arr[ipk, 1]*1e3, arr[ipk, 2], arr[ipk, 3]/1e6, arr[ipk, 4]*1e6, arr[ipk, 5]*1e6

    # Check pre-peak max single-step drop (20k..peak)
    pre = arr[(arr[:, 0] >= 20000) & (arr[:, 0] <= pk_step)]
    dfy = np.diff(pre[:, 2]) if len(pre) > 1 else np.array([0.0])
    max_drop_N = float(np.min(dfy))
    max_pre_ek_uJ = float(np.max(pre[:, 4]) * 1e6) if len(pre) else 0.0
    max_pre_es_uJ = float(np.max(pre[:, 5]) * 1e6) if len(pre) else 0.0

    summary = {
        "result_file": bd_path,
        "last_step": int(arr[-1, 0]),
        "WP1_peak_step": int(pk_step),
        "WP1_peak_Uy_mm": round(pk_uy, 4),
        "WP1_peak_Fy_N": round(pk_fy, 3),
        "WP1_peak_sigma_MPa": round(pk_sig, 7),
        "vs_Formal_D_0p7848MPa_pct": round((pk_sig - 0.7848242) / 0.7848242 * 100.0, 2),
        "vs_LS_DYNA_0p949MPa_pct": round((pk_sig - 0.949) / 0.949 * 100.0, 2),
        "vs_Partitioned_DEM_1p0116MPa_pct": round((pk_sig - 1.011621) / 1.011621 * 100.0, 2),
        "pre_peak_worst_2k_drop_N": round(max_drop_N, 3),
        "pre_peak_max_FEM_Ek_uJ": round(max_pre_ek_uJ, 3),
        "pre_peak_max_FEM_Es_uJ": round(max_pre_es_uJ, 3),
        "peak_FEM_Ek_uJ": round(pk_ek, 3),
        "peak_FEM_Es_uJ": round(pk_es, 3),
    }
    print(json.dumps(summary, indent=2, ensure_ascii=False))
