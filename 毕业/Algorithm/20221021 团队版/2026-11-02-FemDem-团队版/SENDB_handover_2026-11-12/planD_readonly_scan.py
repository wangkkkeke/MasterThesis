# -*- coding: utf-8 -*-
"""
SENDB beta=0 / 方案 D 只读细化扫描
==================================
权限边界: 仅读取既有 gap=0 计算结果; 不修改任何 INP/geo/源码/既有结果;
          不启动任何 FEM-DEM 计算; 不改写原有输出目录。
产出: 本脚本所在目录下的 scan_results.txt / scan_summary.json / figs/*.png
依赖: numpy, matplotlib (使用系统 Python 3.13 既有环境, 未安装任何新包)

数据来源:
  out-SENDB_beta0_channel_cal_gap0/zMonitor-Node-{load_head,support_L,support_R}.csv
  out-SENDB_beta0_channel_cal_gap0/zmhis.csv
  out-SENDB_beta0_channel_cal_gap0/zConsolePrint-*.dat
  out-SENDB_beta0_channel_cal_gap0/*-fragment-*.csv
  out-SENDB_beta0_channel_cal_gap0/*-M-*.vtk
  TPB_mixed_mode_lit/sendb_beta0_model/channel_diag_P0/P2_schemeD_t0_trial.txt
"""
from __future__ import annotations

import csv
import json
import re
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
G0 = BASE / "out-SENDB_beta0_channel_cal_gap0"
P2 = BASE / "TPB_mixed_mode_lit" / "sendb_beta0_model" / "channel_diag_P0" / "P2_schemeD_t0_trial.txt"
FIGS = HERE / "figs"
FIGS.mkdir(exist_ok=True)

LINES: list[str] = []
RESULT: dict = {}


def emit(s: str = "") -> None:
    LINES.append(s)
    print(s)


# ----------------------------------------------------------------------------
# 1. 数据加载 (只读)
# ----------------------------------------------------------------------------
def read_csv(path: Path) -> dict:
    with path.open(encoding="utf-8", errors="replace") as f:
        rows = [{k.strip(): v.strip() for k, v in r.items()} for r in csv.DictReader(f)]
    if not rows:
        return {}
    cols = list(rows[0].keys())
    out = {}
    for c in cols:
        try:
            out[c] = np.array([float(r[c]) for r in rows])
        except ValueError:
            out[c] = np.array([r[c] for r in rows])
    return out


MON = {
    "load": read_csv(G0 / "zMonitor-Node-load_head.csv"),
    "supL": read_csv(G0 / "zMonitor-Node-support_L.csv"),
    "supR": read_csv(G0 / "zMonitor-Node-support_R.csv"),
}
HIS = read_csv(G0 / "zmhis.csv")

step = MON["load"]["nhcstep"].astype(int)
t = MON["load"]["t_mech(s)"]
Uy = MON["load"]["Uy(m)"]
Fl = MON["load"]["Fy(N)"]
FL = MON["supL"]["Fy(N)"]
FR = MON["supR"]["Fy(N)"]
Wy = MON["load"]["Wy(J)"]

for k, m in MON.items():
    assert np.array_equal(m["nhcstep"].astype(int), step), f"step mismatch: {k}"
assert np.array_equal(HIS["nhcstep"].astype(int), step), "zmhis step mismatch"

S = FL + FR
absS = np.abs(S)
ratio = np.abs(Fl) / np.maximum(absS, 1e-30)
eta = np.abs(Fl + S) / np.maximum(np.maximum(np.abs(Fl), absS), 1e-30)
asym = np.abs(FL - FR) / np.maximum(np.maximum(np.abs(FL), np.abs(FR)), 1e-30)

dam = HIS["damage_volume(m3)"]
Ek, Es, Ecn, E = HIS["Ek(J)"], HIS["Es(J)"], HIS["Ecn(J)"], HIS["E(J)"]

emit("=" * 78)
emit("方案 D 只读细化扫描 / SENDB beta=0 gap=0")
emit("=" * 78)
emit(f"数据源: {G0.name}  (只读, 未重跑, 未改任何原始文件)")
emit(f"样本 n={len(step)}  step=[{step[0]},{step[-1]}]  dt_sample=100 steps  "
     f"t_end={t[-1]:.6e} s  Uy_end={Uy[-1]:.6e} m")
emit(f"INP: *UpdateMonitorDataFrequency 100 / *OutResultFileFrequency 50000 / *GravitAcc 0,0,0 / Vy=-0.01")
emit("")
emit("[已证实] 三通道与 zmhis 按 nhcstep 一一对齐 (3001 行)。")
emit(f"[已证实] Wy(load) 全程恒 0: max|Wy|={np.max(np.abs(Wy)):.3e}  -> 外功核查仍不可用。")
emit("")

# ----------------------------------------------------------------------------
# 2. 完整时间序列: 双支座承载扫描
# ----------------------------------------------------------------------------
emit("-" * 78)
emit("A. 完整时间序列 / 双支座承载扫描")
emit("-" * 78)


def first_ge(arr: np.ndarray, thr: float, absolute: bool = True):
    v = np.abs(arr) if absolute else arr
    idx = np.flatnonzero(v >= thr)
    return (int(step[idx[0]]), float(arr[idx[0]])) if len(idx) else (None, None)


for thr in (1.0, 10.0, 20.0, 50.0, 100.0):
    s1, v1 = first_ge(Fl, thr)
    s2, v2 = first_ge(FL, thr)
    s3, v3 = first_ge(FR, thr)
    sb, _ = first_ge(np.minimum(np.abs(FL), np.abs(FR)), thr, absolute=False)
    emit(f"|F|>={thr:6.1f} N : load step={s1} ({v1}); L step={s2} ({v2}); "
         f"R step={s3} ({v3}); 双支座同时达标 step={sb}")

emit("")
emit(f"全程末态: Fl={Fl[-1]:.4f}  FL={FL[-1]:.4f}  FR={FR[-1]:.4f}  "
     f"L+R={S[-1]:.4f}  ratio={ratio[-1]:.4f}  eta={eta[-1]:.4f}  asym={asym[-1]:.4f}")
i_max = int(np.argmax(Fl))
dFl = np.diff(Fl)
emit(f"Fl 全局 max={Fl[i_max]:.4f} @ step={step[i_max]}; 末态/峰值={Fl[-1]/Fl[i_max]:.4f}")
emit(f"dFl<0 的样本数={(dFl<0).sum()} / {len(dFl)}; 最大单样本回落={dFl.min():.4f} N")
emit("[判据] 若 Fl 全程近似单调且 damage_volume 恒 0, 则 30 万步内未出现峰值后下降/起裂。")

# 后期自洽基准 (系统自身可达到的相容水平)
i80 = int(0.8 * len(step))
late_eta_mean, late_eta_std = float(np.mean(eta[i80:])), float(np.std(eta[i80:]))
late_ratio_mean = float(np.mean(ratio[i80:]))
late_eta_min = float(np.min(eta[i80:]))
emit("")
emit(f"后 20% (step>={step[i80]}): ratio mean={late_ratio_mean:.4f}  "
     f"eta mean={late_eta_mean:.4f} std={late_eta_std:.4f} min={late_eta_min:.4f}")
emit(f"末态 eta={eta[-1]:.4f}; Ek/Es 末态={Ek[-1]/Es[-1]:.4f}")
emit("")

# eta / ratio 阈值首次达标时刻 (与 Fseat 无关的另一维度)
for thr in (0.20, 0.10, 0.05):
    idx = np.flatnonzero((step >= 10000) & (eta <= thr))
    if len(idx):
        j = int(idx[0])
        emit(f"eta<={thr:.2f} 首次 (step>=10000): step={step[j]}  "
             f"eta={eta[j]:.4f}  Fl={Fl[j]:.2f}  L={FL[j]:.2f}  R={FR[j]:.2f}  "
             f"剩余步数占比={(step[-1]-step[j])/step[-1]:.3f}")
    else:
        emit(f"eta<={thr:.2f}: 全程未达到")

# ----------------------------------------------------------------------------
# 3. 控制台 avSigma / 接触搜索 (每 1000 步)
# ----------------------------------------------------------------------------
emit("")
emit("-" * 78)
emit("B. 控制台整体应力 / 接触搜索历史 (每 1000 步一次)")
emit("-" * 78)
cons = (G0 / "zConsolePrint-SENDB_beta0_channel_cal_gap0.dat").read_text(
    encoding="utf-8", errors="replace")
cur_step, sigma_pairs, search_pairs = None, [], []
for ln in cons.splitlines():
    m = re.search(r"step:\s+(\d+)", ln)
    if m:
        cur_step = int(m.group(1))
        continue
    m = re.search(r"接触搜索频率:\s+([\d.eE+-]+)\s+次/秒\s+本段:\s*(\d+)\s*次", ln)
    if m and cur_step is not None:
        search_pairs.append((cur_step, float(m.group(1)), int(m.group(2))))
        continue
    m = re.search(r"avSigma:\s+([\d.eE+-]+)", ln)
    if m and cur_step is not None:
        sigma_pairs.append((cur_step, float(m.group(1))))
sig_step = np.array([p[0] for p in sigma_pairs])
sig = np.array([p[1] for p in sigma_pairs])
emit(f"avSigma 记录 n={len(sig)}  step=[{sig_step[0]},{sig_step[-1]}]  "
     f"min={sig.min():.4e}  max={sig.max():.4e} Pa  末值={sig[-1]:.4e} Pa")
nz_search = [(s, c) for s, f, c in search_pairs if c > 0]
emit(f"接触搜索 '本段>0 次' 的记录数={len(nz_search)} / {len(search_pairs)}; "
     f"前 8 个={nz_search[:8]}")
emit("[口径] avSigma 为求解器控制台输出的平均应力量, 手册未在只读材料中给出其定义 -> [未知] 精确定义。")
RESULT["avSigma_end"] = float(sig[-1])
RESULT["avSigma_max"] = float(sig.max())


def sigma_at(st: int) -> float:
    j = int(np.argmin(np.abs(sig_step - st)))
    return float(sig[j])


# ----------------------------------------------------------------------------
# 4. fragment 快照 / 全场 vtk 快照 (损伤-塑性-应力-应变-位移)
# ----------------------------------------------------------------------------
emit("")
emit("-" * 78)
emit("C. 损伤 / 塑性 / 应力 / 应变 / 位移 历史可用性盘点")
emit("-" * 78)
emit(f"zmhis: damage_volume 全 3001 样本 min={dam.min():.3e} max={dam.max():.3e} "
     f"nonzero={(dam!=0).sum()}")
for c in ("Eg(J)", "Edamp(J)", "Ect(J)", "Edamp_cn(J)", "Edamp_ct(J)"):
    emit(f"zmhis: {c:<16s} min={HIS[c].min():.3e} max={HIS[c].max():.3e}")
emit(f"zmhis: Es 单调不减={bool(np.all(np.diff(Es)>=-1e-15))}  "
     f"Es_end={Es[-1]:.4e} J; Ecn_end={Ecn[-1]:.4e} J (Ecn 手册未定义 -> [未知])")
emit(f"zmhis: Ek/Es 末态={Ek[-1]/Es[-1]:.4f}; Ek max={Ek.max():.4e} J")

frags = {}
for p in sorted(G0.glob("*-fragment-*.csv")):
    st = int(re.search(r"-(\d+)\.csv$", p.name).group(1))
    d = read_csv(p)
    frags[st] = {"n": len(d["fragment_id"]),
                 "ids": d["fragment_id"].astype(int).tolist(),
                 "vol": d["volume(m3)"].tolist()}
emit("")
emit("fragment 快照 (每 50000 步):")
for st, v in sorted(frags.items()):
    emit(f"  step={st:>6d}  碎片数={v['n']}  主块体积={v['vol'][0]:.9e} m3  "
         f"总体积={sum(v['vol']):.9e} m3  ids={v['ids']}")
f0 = frags[min(frags)]["vol"][0]
fend = frags[max(frags)]["vol"][0]
emit(f"主块体积 step1->300000 变化={fend-f0:.4e} m3 (相对 {(fend-f0)/f0:+.3e}); "
     f"碎片数恒定={len(set(v['n'] for v in frags.values()))==1}")

# ---- VTK legacy BINARY 解析 (M-*.vtk 含全场 Damage/plastic/strain/U) ----
DT = {"float": np.dtype(">f4"), "double": np.dtype(">f8"), "int": np.dtype(">i4")}


def parse_vtk_M(path: Path) -> dict:
    b = path.read_bytes()
    pos = 0

    def line():
        nonlocal pos
        if pos >= len(b):
            return ""
        j = b.find(b"\n", pos)
        if j < 0:  # 末块后可能没有换行, 直接到 EOF
            s = b[pos:].decode("latin1").strip()
            pos = len(b)
            return s
        s = b[pos:j].decode("latin1").strip()
        pos = j + 1
        return s

    def block(count, dt):
        nonlocal pos
        arr = np.frombuffer(b, dtype=dt, count=count, offset=pos).copy()
        pos += count * dt.itemsize
        if pos < len(b) and b[pos:pos + 1] == b"\n":
            pos += 1
        return arr

    line()  # version
    line()  # description
    assert line().strip() == "BINARY"
    while not line().strip():
        pass
    # DATASET line consumed by the while above
    l = line()
    assert l.startswith("FIELD FieldData"), l
    nf = int(l.split()[2])
    meta = {}
    for _ in range(nf):
        hdr = line().split()
        # FIELD array header: <name> <numTuples> <numComponents> <dataType>
        meta[hdr[0]] = block(int(hdr[1]) * int(hdr[2]), DT[hdr[3]])
    lp = line().split()
    assert lp[0] == "POINTS", lp
    npts = int(lp[1])
    block(npts * 3, DT[lp[2]])
    lc = line().split()
    assert lc[0] == "CELLS", lc
    block(int(lc[2]), DT["int"])
    lt = line().split()
    assert lt[0] == "CELL_TYPES", lt
    block(int(lt[1]), DT["int"])
    fields, section, n = {}, None, 0
    cur = line()
    guard = 0
    while pos < len(b) - 1 and guard < 500:
        guard += 1
        parts = cur.split()
        if not parts:
            break
        if parts[0] == "POINT_DATA":
            section, n = "POINT", int(parts[1])
            cur = line()
            continue
        if parts[0] == "CELL_DATA":
            section, n = "CELL", int(parts[1])
            cur = line()
            continue
        if parts[0] == "VECTORS":
            fields[(section, parts[1])] = block(n * 3, DT[parts[2]])
            cur = line()
            continue
        if parts[0] == "TENSORS":
            fields[(section, parts[1])] = block(n * 9, DT[parts[2]])
            cur = line()
            continue
        if parts[0] == "SCALARS":
            name, typ, ncomp = parts[1], parts[2], int(parts[3])
            cur = line()  # LOOKUP_TABLE default
            fields[(section, name)] = block(n * ncomp, DT[typ])
            cur = line()
            continue
        cur = line()
    return {"meta": meta, "fields": fields, "npts": npts}


vtk_stats = []
vtk_ok = False
try:
    for p in sorted(G0.glob("*-M-*.vtk"), key=lambda q: int(re.search(r"-M-(\d+)\.vtk$", q.name).group(1))):
        st = int(re.search(r"-M-(\d+)\.vtk$", p.name).group(1))
        v = parse_vtk_M(p)
        f = v["fields"]
        rec = {"step": st}
        for key in ("Damage", "plastic_now", "plastic_past"):
            a = f.get(("CELL", key))
            rec[key] = None if a is None else {
                "nonzero": int(np.count_nonzero(a)), "max": float(np.max(a)), "sum": float(np.sum(a))}
        for key in ("von_mises_stress", "maxprinstrain", "Es", "sigmaii"):
            a = f.get(("CELL", key))
            rec[key] = None if a is None else {
                "max": float(np.max(a)), "min": float(np.min(a)), "sum": float(np.sum(a))}
        u = f.get(("POINT", "U"))
        rec["U"] = None if u is None else {"max_abs": float(np.max(np.abs(u)))}
        vtk_stats.append(rec)
    vtk_ok = True
except Exception as exc:  # 解析失败不阻断主分析, 如实记录
    emit(f"[警告] M-*.vtk 解析失败: {type(exc).__name__}: {exc}")

if vtk_ok:
    emit("")
    emit("M-*.vtk 全场快照 (每 50000 步) 字段: U/V/a(节点), sigma/strain/von_mises_stress/")
    emit("        Damage/plastic_now/plastic_past/Es(单元) -- 二进制 legacy VTK, 大端")
    emit(f"{'step':>7s} {'Dmg!=0':>8s} {'Dmg_max':>10s} {'pl_now!=0':>10s} {'pl_past!=0':>11s} "
         f"{'VMmax(Pa)':>12s} {'maxPrinStrain':>14s} {'sum(Es)':>11s} {'max|U|(m)':>12s}")
    for r in vtk_stats:
        g = lambda k, d=0.0: (r[k][d] if isinstance(r[k], dict) and d in r[k] else float("nan"))
        emit(f"{r['step']:>7d} {g('Damage','nonzero'):>8d} {g('Damage','max'):>10.3e} "
             f"{g('plastic_now','nonzero'):>10d} {g('plastic_past','nonzero'):>11d} "
             f"{g('von_mises_stress','max'):>12.4e} {g('maxprinstrain','max'):>14.4e} "
             f"{g('Es','sum'):>11.4e} {g('U','max_abs'):>12.4e}")
    RESULT["vtk_stats"] = vtk_stats
emit("[限制] 全场快照仅 7 帧 (step 1/50000/.../300000); "
     "三个候选 t0=96400/123700/177800 均不落在快照步上 -> 无 t0 时刻全场应力/应变/损伤直接读数。")

# ----------------------------------------------------------------------------
# 5. 方案 D 候选 t0: 复算 + 扩展敏感性扫描
# ----------------------------------------------------------------------------
emit("")
emit("-" * 78)
emit("D. 方案 D 候选 t0 复算与全参数敏感性扫描")
emit("-" * 78)
emit("定义 (沿用 analyze_gap0_vs_overlap_P1.py 既有口径):")
emit("  ratio = |Fl|/|FL+FR|;  eta = |Fl+FL+FR| / max(|Fl|,|FL+FR|)  [归一化不平衡]")
emit("  asym  = |FL-FR| / max(|FL|,|FR|)                       [左右对称性]")
emit("  t0    = min{step : |FL|>=Fseat AND |FR|>=Fseat}")
emit("")

# 复算 P2 既有表, 校验一致性
p2_txt = P2.read_text(encoding="utf-8").strip().splitlines()
emit("P2 既有试算表复算校验:")
for ln in p2_txt:
    m = re.match(r"Fseat=(\d+):\s+t0_step=(\d+)", ln.strip())
    if not m:
        continue
    fs, st = float(m.group(1)), int(m.group(2))
    j = int(np.flatnonzero(step == st)[0])
    old_eta = float(re.search(r"eta=([\d.eE+-]+)", ln).group(1))
    emit(f"  Fseat={fs:5.1f} step={st}: Fl={Fl[j]:8.3f} L={FL[j]:8.3f} R={FR[j]:8.3f} "
         f"ratio={ratio[j]:7.4f} eta={eta[j]:7.4f} (P2={old_eta:.4f}, 差={eta[j]-old_eta:+.2e}) "
         f"asym={asym[j]:.4f}")
emit("")

FSEATS = [5, 10, 20, 30, 40, 50, 60, 75, 90, 100, 104]
sweep = []
for fs in FSEATS:
    ok = (np.abs(FL) >= fs) & (np.abs(FR) >= fs)
    idx = np.flatnonzero(ok)
    if not len(idx):
        emit(f"Fseat={fs:6.1f} N: 全程无 t0 (双支座从未同时达标)")
        continue
    j = int(idx[0])
    st = int(step[j])
    # t0 之后 R1 持续性: 双支座是否回落至 Fseat 以下
    post_ok = bool(np.all(ok[j:]))
    # t0 之后 eta/asym 统计
    ep, ap = eta[j:], asym[j:]
    # 增量相容 (t0 -> end)
    dFl = Fl[-1] - Fl[j]
    dS = S[-1] - S[j]
    eta_inc = abs(dFl + dS) / max(abs(dFl), abs(dS), 1e-30)
    rec = {
        "Fseat": fs, "t0": st, "t0_s": float(t[j]),
        "P0": float(Fl[j]), "FL": float(FL[j]), "FR": float(FR[j]),
        "sum": float(S[j]), "ratio": float(ratio[j]), "eta": float(eta[j]),
        "asym": float(asym[j]),
        "Uy": float(Uy[j]), "Uy_frac": float(Uy[j] / Uy[-1]),
        "Es": float(Es[j]), "Es_frac": float(Es[j] / Es[-1]),
        "Ecn_frac": float(Ecn[j] / Ecn[-1]),
        "Ek_over_Es": float(Ek[j] / Es[j]),
        "sigma": sigma_at(st), "sigma_frac": sigma_at(st) / sig[-1],
        "avSigma_frac": None,
        "remain_steps": int(step[-1] - st),
        "remain_step_frac": float((step[-1] - st) / step[-1]),
        "remain_Uy_um": float((Uy[-1] - Uy[j]) * 1e6),
        "remain_dP": float(Fl[-1] - Fl[j]),
        "remain_dP_frac": float((Fl[-1] - Fl[j]) / Fl[-1]),
        "P0_frac_of_end": float(Fl[j] / Fl[-1]),
        "eta_post_min": float(np.min(ep)), "eta_post_mean": float(np.mean(ep)),
        "eta_post_max": float(np.max(ep)),
        "eta_post_frac_le_005": float(np.mean(ep <= 0.05)),
        "eta_post_frac_le_010": float(np.mean(ep <= 0.10)),
        "eta_post_frac_le_020": float(np.mean(ep <= 0.20)),
        "ratio_post_band_frac": float(np.mean((ratio[j:] >= 0.9) & (ratio[j:] <= 1.1))),
        "asym_post_max": float(np.max(ap)),
        "R1_persistent": post_ok,
        "eta_inc": float(eta_inc),
    }
    rec["avSigma_frac"] = rec["sigma_frac"]
    sweep.append(rec)

emit(f"{'Fseat':>6s} {'t0':>7s} {'P0':>8s} {'L':>8s} {'R':>8s} {'ratio':>7s} {'eta':>7s} "
     f"{'asym':>7s} {'Ek/Es':>7s} {'Uy%':>6s} {'Es%':>6s} {'P0/end':>7s} {'remain%':>8s} "
     f"{'dP':>7s} {'eta_inc':>8s} {'R1post':>7s}")
for r in sweep:
    emit(f"{r['Fseat']:6.0f} {r['t0']:7d} {r['P0']:8.2f} {r['FL']:8.2f} {r['FR']:8.2f} "
         f"{r['ratio']:7.3f} {r['eta']:7.3f} {r['asym']:7.4f} {r['Ek_over_Es']:7.3f} "
         f"{r['Uy_frac']*100:6.1f} {r['Es_frac']*100:6.1f} {r['P0_frac_of_end']*100:7.1f} "
         f"{r['remain_step_frac']*100:8.1f} {r['remain_dP']:7.2f} {r['eta_inc']:8.3f} "
         f"{str(r['R1_persistent']):>7s}")
RESULT["sweep"] = sweep
emit("")
emit("列说明: Uy%/Es% = t0 之前已消耗的加载位移/应变能占末态比例; P0/end = t0 处载荷占末态比例;")
emit("        remain% = t0 之后剩余步数占比; dP = t0->end 加载力增量; eta_inc = t0->end 增量相容残差。")

# ----------------------------------------------------------------------------
# 6. R1 / R2 / R3 分开评价 + R3 候选门槛敏感性
# ----------------------------------------------------------------------------
emit("")
emit("-" * 78)
emit("E. R1 / R2 / R3 分开评价 (R3 候选门槛, 未冻结)")
emit("-" * 78)

focus = [10, 20, 50]
by_fs = {int(r["Fseat"]): r for r in sweep}
emit("R1 双支座承载门槛:")
for fs in focus:
    r = by_fs[fs]
    emit(f"  Fseat={fs:3d} N: t0={r['t0']} 满足定义; t0 之后双支座持续 >=Fseat: "
         f"{r['R1_persistent']}; t0 处 min(|FL|,|FR|)={min(abs(r['FL']),abs(r['FR'])):.2f} N")
emit("  [注意] R1 对 t0 的定义是恒真的 (t0 由门槛反解), 其信息量在于 t0 的早晚与就位段长度。")
emit("")
emit("R2 左右支座对称性:")
for fs in focus:
    r = by_fs[fs]
    emit(f"  Fseat={fs:3d} N: asym(t0)={r['asym']:.4f}; t0 之后 asym max={r['asym_post_max']:.4f}")
emit("")
emit("R3 加载端与支座合力相容性 (以下均为候选门槛, 需用户冻结):")
emit("  S1 eta(t0)<=0.05   S2 <=0.10   S3 <=0.20")
emit("  S4 eta(t0)<=后20% eta 均值 (系统自身后期自洽水平)")
emit(f"  S5 ratio(t0) in [0.9,1.1]   S6 eta_inc(t0->end)<=0.10   S7 Ek/Es(t0)<=0.05")
emit(f"  参考: 后20% eta mean={late_eta_mean:.4f} std={late_eta_std:.4f} min={late_eta_min:.4f}; "
     f"末态 eta={eta[-1]:.4f}, Ek/Es={Ek[-1]/Es[-1]:.4f}")
emit("")
emit(f"{'Fseat':>6s} {'S1':>5s} {'S2':>5s} {'S3':>5s} {'S4':>5s} {'S5':>5s} {'S6':>5s} {'S7':>5s} "
     f"{'S1&S7':>7s} {'全通过':>7s}")
for r in sweep:
    chk = {
        "S1": r["eta"] <= 0.05, "S2": r["eta"] <= 0.10, "S3": r["eta"] <= 0.20,
        "S4": r["eta"] <= late_eta_mean, "S5": 0.9 <= r["ratio"] <= 1.1,
        "S6": r["eta_inc"] <= 0.10, "S7": r["Ek_over_Es"] <= 0.05,
    }
    chk["S1&S7"] = chk["S1"] and chk["S7"]
    allpass = all(chk[k] for k in ("S1", "S2", "S3", "S4", "S5", "S6", "S7"))
    r["checks"] = chk
    fmt = lambda k: ("Y" if chk[k] else "-").rjust(5)
    emit(f"{r['Fseat']:6.0f} {fmt('S1'):>5s} {fmt('S2'):>5s} {fmt('S3'):>5s} {fmt('S4'):>5s} "
         f"{fmt('S5'):>5s} {fmt('S6'):>5s} {fmt('S7'):>5s} {('Y' if chk['S1&S7'] else '-'):>7s} "
         f"{('Y' if allpass else '-'):>7s}")
emit("")
emit("[口径] 以上 R1/R2/R3 均基于 Monitor Fy 三个同名求和通道; Fy 物理定义未从源码确认,")
emit("        Wy 恒 0 不可作外功核查 -> 通过只代表 '监测通道自洽', 不等于 '真实动力平衡'。")

# ----------------------------------------------------------------------------
# 6b. R3 持续性 / eta 非单调 / 最有利 t0 陷阱
# ----------------------------------------------------------------------------
emit("")
emit("-" * 78)
emit("F. R3 持续性 / eta(t) 非单调性 / '挑最有利 t0' 敏感性")
emit("-" * 78)
emit("t0 之后 eta 与 ratio 的持续性 (防止用单点瞬时值宣布通过):")
emit(f"{'Fseat':>6s} {'t0':>7s} {'eta(t0)':>8s} {'eta_p_max':>10s} {'eta_p_mean':>11s} "
     f"{'<=.05%':>8s} {'<=.10%':>8s} {'<=.20%':>8s} {'ratio band%':>12s}")
for r in sweep:
    emit(f"{r['Fseat']:6.0f} {r['t0']:7d} {r['eta']:8.4f} {r['eta_post_max']:10.4f} "
         f"{r['eta_post_mean']:11.4f} {r['eta_post_frac_le_005']*100:8.1f} "
         f"{r['eta_post_frac_le_010']*100:8.1f} {r['eta_post_frac_le_020']*100:8.1f} "
         f"{r['ratio_post_band_frac']*100:12.1f}")

mask = step >= 46300
e_masked = np.where(mask, eta, np.inf)
j_min = int(np.argmin(e_masked))
emit("")
emit(f"双支座已承载 (step>=46300) 后 eta 全局最小: step={step[j_min]}  eta={eta[j_min]:.4f}  "
     f"Fl={Fl[j_min]:.2f}  L={FL[j_min]:.2f}  R={FR[j_min]:.2f}  Ek/Es={Ek[j_min]/Es[j_min]:.3f}")
emit(f"  该点隐含 Fseat≈{min(abs(FL[j_min]), abs(FR[j_min])):.2f} N (事后反推, 非先验门槛); "
     f"已消耗 Uy={Uy[j_min]/Uy[-1]*100:.1f}%  Es={Es[j_min]/Es[-1]*100:.1f}%  "
     f"P0/end={Fl[j_min]/Fl[-1]*100:.1f}%; 剩余步数={(step[-1]-step[j_min])/step[-1]*100:.1f}%")
loc = [i for i in range(1, len(eta) - 1)
       if step[i] >= 100000 and eta[i] < eta[i - 1] and eta[i] < eta[i + 1]]
emit(f"step>=100000 区间 eta 局部极小点数={len(loc)} -> eta 非单调, 存在多个局部低谷。")
for a, b in ((180000, 220000), (220000, 260000), (260000, 300000)):
    m = (step >= a) & (step <= b)
    emit(f"  step[{a},{b}] eta min/max/mean = {eta[m].min():.4f}/{eta[m].max():.4f}/{eta[m].mean():.4f}; "
         f"ratio min/max = {ratio[m].min():.4f}/{ratio[m].max():.4f}")
emit("[结论] 以 eta 瞬时最小值反推的 t0 属于事后择优, 不得作为方案 D 的通过依据;")
emit("        A 段已给出按先验 eta 门槛的首达时刻 (eta<=0.05 -> step 209200, 剩余步数仅 30.3%)。")

# ----------------------------------------------------------------------------
# 7. 绘图
# ----------------------------------------------------------------------------
plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.alpha": 0.3})
T0S = [by_fs[f]["t0"] for f in focus]
COLORS = ["#c0392b", "#d35400", "#7f8c8d"]

# Fig 1 力时序
fig, ax = plt.subplots(2, 1, figsize=(10, 6.2), sharex=True)
ax[0].plot(step, Fl, lw=1.0, label="Fl (load_head)", color="#c0392b")
ax[0].plot(step, FL, lw=1.0, label="FL (support_L)", color="#2980b9")
ax[0].plot(step, FR, lw=1.0, label="FR (support_R)", color="#27ae60", ls="--")
ax[0].plot(step, S, lw=0.9, label="FL+FR", color="#8e44ad", ls=":")
for st, c in zip(T0S, COLORS):
    ax[0].axvline(st, color=c, lw=1.1, ls="--")
ax[0].set_ylabel("Monitor Fy (N)")
ax[0].set_title("gap=0 full time series: Monitor Fy channels (read-only)")
ax[0].legend(fontsize=8, ncol=2)
ax[1].plot(step, Fl, lw=1.0, label="Fl", color="#c0392b")
ax[1].plot(step, FL, lw=1.0, label="FL", color="#2980b9")
ax[1].plot(step, FR, lw=1.0, label="FR", color="#27ae60", ls="--")
for st, c, fs in zip(T0S, COLORS, focus):
    ax[1].axvline(st, color=c, lw=1.1, ls="--", label=f"t0 Fseat={fs}N")
ax[1].set_xlim(0, 200000)
ax[1].set_ylim(-130, 230)
ax[1].set_xlabel("nhcstep")
ax[1].set_ylabel("Monitor Fy (N)")
ax[1].set_title("zoom 0-200000 steps")
ax[1].legend(fontsize=8, ncol=2)
fig.tight_layout()
fig.savefig(FIGS / "fig1_force_timeseries.png", dpi=150)
plt.close(fig)

# Fig 2 ratio/eta/asym
fig, ax = plt.subplots(3, 1, figsize=(10, 7.2), sharex=True)
ax[0].plot(step, ratio, lw=0.9, color="#2c3e50")
ax[0].axhline(1.0, color="0.5", ls=":", lw=1)
ax[0].axhline(1.1, color="#c0392b", ls="--", lw=0.8)
ax[0].axhline(0.9, color="#c0392b", ls="--", lw=0.8)
for st, c in zip(T0S, COLORS):
    ax[0].axvline(st, color=c, lw=1.1, ls="--")
ax[0].set_ylim(0, 8)
ax[0].set_ylabel("ratio |Fl|/|L+R|")
ax[0].set_title("R3 compatibility and R2 symmetry over full time series")
ax[1].plot(step, eta, lw=0.9, color="#8e44ad")
for v, lab in ((0.05, "0.05"), (0.10, "0.10"), (0.20, "0.20")):
    ax[1].axhline(v, color="#c0392b", ls=":", lw=0.8, label=f"eta={lab}")
ax[1].axhline(late_eta_mean, color="#2980b9", ls="-.", lw=1.0, label=f"late20% mean={late_eta_mean:.3f}")
for st, c in zip(T0S, COLORS):
    ax[1].axvline(st, color=c, lw=1.1, ls="--")
ax[1].set_ylim(0, 1.0)
ax[1].set_ylabel("eta (norm. imbalance)")
ax[1].legend(fontsize=7, ncol=2)
ax[2].plot(step[100:], asym[100:], lw=0.8, color="#16a085")
for st, c in zip(T0S, COLORS):
    ax[2].axvline(st, color=c, lw=1.1, ls="--")
ax[2].set_ylim(0, 0.12)
ax[2].set_ylabel("asym |FL-FR|/max")
ax[2].set_xlabel("nhcstep")
fig.tight_layout()
fig.savefig(FIGS / "fig2_ratio_eta_asym.png", dpi=150)
plt.close(fig)

# Fig 3 全参数扫描: 力相容 vs 剩余区间 的权衡
fs_a = np.array([r["Fseat"] for r in sweep])
t0_a = np.array([r["t0"] for r in sweep])
eta_a = np.array([r["eta"] for r in sweep])
rem_a = np.array([r["remain_step_frac"] for r in sweep])
ek_a = np.array([r["Ek_over_Es"] for r in sweep])
uy_a = np.array([r["Uy_frac"] for r in sweep])
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
a = ax[0]
a.plot(fs_a, eta_a, "o-", color="#8e44ad", label="eta(t0)  [R3]")
a.plot(fs_a, ek_a, "s-", color="#d35400", label="Ek/Es(t0) [quasi-static]")
a.axhline(0.05, color="#c0392b", ls="--", lw=1, label="0.05 candidate limit")
a.axhline(late_eta_mean, color="#2980b9", ls="-.", lw=1, label="late20% eta mean")
a.set_xlabel("Fseat (N)")
a.set_ylabel("dimensionless")
a.set_title("R3 improves as t0 is delayed")
a.legend(fontsize=8)
b = ax[1]
b.plot(fs_a, rem_a * 100, "o-", color="#2980b9", label="remaining steps %")
b.plot(fs_a, (1 - uy_a) * 100, "s-", color="#27ae60", label="remaining Uy %")
b.plot(fs_a, [r["remain_dP_frac"] * 100 for r in sweep], "^-", color="#c0392b", label="remaining dP %")
for x in (10, 20, 50):
    b.axvline(x, color="0.6", ls=":", lw=1)
b.set_xlabel("Fseat (N)")
b.set_ylabel("remaining fraction (%)")
b.set_title("...but the usable loading interval shrinks")
b.legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIGS / "fig3_Fseat_sweep_tradeoff.png", dpi=150)
plt.close(fig)

# Fig 4 不可消除的历史
fig, ax = plt.subplots(2, 1, figsize=(10, 6.2), sharex=True)
ax[0].plot(step, np.abs(Uy) * 1e6, lw=1.0, color="#2c3e50", label="|Uy| (um)")
ax[0].set_ylabel("|Uy| (um)")
ax0b = ax[0].twinx()
ax0b.plot(sig_step, sig / 1000, lw=1.0, color="#c0392b", label="avSigma (kPa)")
ax0b.set_ylabel("avSigma (kPa)", color="#c0392b")
ax[0].set_title("History already accumulated BEFORE t0 cannot be removed by re-defining t0")
for st, c in zip(T0S, COLORS):
    ax[0].axvline(st, color=c, lw=1.1, ls="--")
ax[0].grid(False)
ax[1].plot(step, Es, lw=1.0, color="#2980b9", label="Es (J)")
ax[1].plot(step, Ek, lw=1.0, color="#d35400", label="Ek (J)")
ax[1].plot(step, np.abs(Ecn), lw=1.0, color="#27ae60", ls="--", label="|Ecn| (J, undefined)")
ax[1].plot(step, dam, lw=1.2, color="#8e44ad", label="damage_volume (m3, all zero)")
for st, c in zip(T0S, COLORS):
    ax[1].axvline(st, color=c, lw=1.1, ls="--")
ax[1].set_yscale("symlog", linthresh=1e-8)
ax[1].set_ylabel("energy (J) / volume (m3)")
ax[1].set_xlabel("nhcstep")
ax[1].legend(fontsize=8, ncol=2)
fig.tight_layout()
fig.savefig(FIGS / "fig4_irreversible_history.png", dpi=150)
plt.close(fig)

# Fig 5 vtk 帧统计
if vtk_ok and vtk_stats:
    st_v = [r["step"] for r in vtk_stats]
    vm = [r["von_mises_stress"]["max"] if r["von_mises_stress"] else np.nan for r in vtk_stats]
    esv = [r["Es"]["sum"] if r["Es"] else np.nan for r in vtk_stats]
    dnz = [r["Damage"]["nonzero"] if r["Damage"] else np.nan for r in vtk_stats]
    pnz = [r["plastic_now"]["nonzero"] if r["plastic_now"] else np.nan for r in vtk_stats]
    ppnz = [r["plastic_past"]["nonzero"] if r["plastic_past"] else np.nan for r in vtk_stats]
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.0))
    ax[0].plot(st_v, np.array(vm) / 1000, "o-", color="#c0392b", label="max von Mises (kPa)")
    ax[0].set_ylabel("kPa")
    ax0 = ax[0].twinx()
    ax0.plot(st_v, esv, "s-", color="#2980b9", label="sum(Es) (J)")
    ax0.set_ylabel("J")
    ax[0].set_title("field snapshots: stress / elastic energy")
    ax[0].grid(False)
    ax[1].plot(st_v, dnz, "o-", color="#8e44ad", label="Damage != 0 cells")
    ax[1].plot(st_v, pnz, "s-", color="#d35400", label="plastic_now != 0 cells")
    ax[1].plot(st_v, ppnz, "^-", color="#27ae60", label="plastic_past != 0 cells")
    ax[1].set_title("field snapshots: damage / plasticity flags")
    ax[1].set_ylabel("cell count (all frames = 0)")
    ax[1].set_ylim(-0.02, 0.55)
    ax[1].text(0.02, 0.90, "Damage / plastic_now / plastic_past = 0 in all 7 frames",
               transform=ax[1].transAxes, fontsize=8, color="#555555")
    for a in ax:
        a.set_xlabel("nhcstep")
        a.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIGS / "fig5_vtk_frames.png", dpi=150)
    plt.close(fig)

# ----------------------------------------------------------------------------
# 8. 输出
# ----------------------------------------------------------------------------
(HERE / "scan_results.txt").write_text("\n".join(LINES) + "\n", encoding="utf-8")
RESULT["meta"] = {
    "n": len(step), "step_end": int(step[-1]), "t_end": float(t[-1]),
    "Uy_end": float(Uy[-1]), "Fl_end": float(Fl[-1]),
    "late_eta_mean": late_eta_mean, "late_eta_std": late_eta_std,
    "late_eta_min": late_eta_min, "eta_end": float(eta[-1]),
    "Ek_over_Es_end": float(Ek[-1] / Es[-1]), "vtk_ok": vtk_ok,
    "Fl_monotone_negative_steps": int((np.diff(Fl) < 0).sum()),
    "Fl_peak": float(Fl.max()), "Fl_peak_step": int(step[int(np.argmax(Fl))]),
}
(HERE / "scan_summary.json").write_text(
    json.dumps(RESULT, ensure_ascii=False, indent=2), encoding="utf-8")
print("\nWROTE:", HERE / "scan_results.txt", HERE / "scan_summary.json", FIGS)
