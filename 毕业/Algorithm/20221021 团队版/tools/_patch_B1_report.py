# -*- coding: utf-8 -*-
"""Patch B1 diagnosis report with early-Damage scan (read-only)."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
OUT = ROOT / "out-B1_fulldisk_matrix"
STEM = "B1_fulldisk_matrix"
REP = ROOT / "scans" / "Brazil_boundary_matrix"
XIN = 0.00975
Rd = 0.0255


def classify_cell(c):
    x, y, z = c
    if abs(y) > Rd * 0.98 and abs(x) < Rd * 1.2:
        return "plate_top" if y > 0 else "plate_bot"
    if abs(x) <= XIN + 1e-6 and (x * x + y * y) <= (Rd + 1e-4) ** 2:
        return "dem_zone_proxy"  # should not appear in FEM M
    if x < -XIN + 1e-6:
        return "fem_left"
    if x > XIN - 1e-6:
        return "fem_right"
    return "other"


def parse_M_light(step: int):
    from diagnose_B1_FEM_failure import parse_M, classify_cells

    m = parse_M(step)
    owners = classify_cells(m["cens_ref"])
    dmg = m["dmg"]
    out = {
        "step": step,
        "Umag_max": float(np.linalg.norm(m["U"], axis=1).max()),
        "n_fly_10mm": int((np.linalg.norm(m["U"], axis=1) > 0.01).sum()),
        "n_neg_vol": int((m["vols_def"] < 0).sum()),
        "left_gt0": 0,
        "right_gt0": 0,
        "left_iface_gt0": 0,
        "right_iface_gt0": 0,
        "first_cells": [],
    }
    if dmg is None:
        return out
    for i, o in enumerate(owners):
        if dmg[i] <= 0:
            continue
        if o == "fem_left":
            out["left_gt0"] += 1
            if abs(abs(m["cens_ref"][i, 0]) - XIN) <= 0.002:
                out["left_iface_gt0"] += 1
        elif o == "fem_right":
            out["right_gt0"] += 1
            if abs(abs(m["cens_ref"][i, 0]) - XIN) <= 0.002:
                out["right_iface_gt0"] += 1
    idxs = np.where(dmg > 0)[0]
    if len(idxs):
        order = sorted(
            idxs,
            key=lambda i: (-float(dmg[i]), abs(abs(m["cens_ref"][i, 0]) - XIN)),
        )
        for i in order[:8]:
            c = m["cens_ref"][i]
            out["first_cells"].append(
                {
                    "gid": int(i),
                    "owner": owners[i],
                    "damage": float(dmg[i]),
                    "cens": [float(c[0]), float(c[1]), float(c[2])],
                    "dist_xin": float(abs(abs(c[0]) - XIN)),
                }
            )
    return out


def main():
    import sys

    sys.path.insert(0, str(ROOT / "tools"))

    jpath = REP / "B1_FEM_failure_diagnosis.json"
    j = json.loads(jpath.read_text(encoding="utf-8"))

    # early damage scan
    early_steps = [100000, 150000, 200000, 250000, 300000, 350000, 400000, 450000, 500000]
    existing = {int(p.name.split("-M-")[1].split(".")[0]) for p in OUT.glob(f"{STEM}-M-*.vtk")}
    early = []
    for s in early_steps:
        if s not in existing:
            continue
        print("scan", s)
        early.append(parse_M_light(s))

    series_map = {int(r["step"]): r for r in j.get("scan_series", [])}
    from diagnose_B1_FEM_failure import load_monitors, interp_at_step

    mon = load_monitors()

    def fy_uy(step):
        if step in series_map:
            r = series_map[step]
            return r.get("Uy"), r.get("Fy_top"), r.get("Fy_bot")
        t = interp_at_step(mon["top"], step)
        b = interp_at_step(mon["bot"], step)
        return t["Uy"], t["Fy"], b["Fy"]

    for e in early:
        uy, fy, fyb = fy_uy(e["step"])
        e["Uy"] = uy
        e["Fy_top"] = fy
        e["Fy_bot"] = fyb

    first_dmg = None
    for e in early:
        if e["left_gt0"] + e["right_gt0"] > 0:
            first_dmg = e
            break

    # visual anomaly frame: first large jump in Umag after peak among scan_series
    umag_onset = None
    prev = None
    for r in j["scan_series"]:
        if r["step"] < 650000:
            prev = r
            continue
        if prev and r["Umag_max"] > 0.0025 and r["Umag_max"] > prev["Umag_max"] * 1.3:
            umag_onset = r
            break
        prev = r
    # fallback: 750000 where Umag jumps and Fy collapses
    if umag_onset is None:
        for r in j["scan_series"]:
            if r["step"] == 750000:
                umag_onset = r
                break

    j["early_damage"] = early
    j["first_damage"] = first_dmg
    j["umag_growth_onset"] = umag_onset
    j["correction"] = {
        "no_U_flyoff": True,
        "Umag_max_final_m": j["frames"]["2500000"]["Umag_max"],
        "paraview_spikes": "likely principal-stress-direction glyphs / coloring stretch, not nodal coordinate fly-off",
        "first_damage_step": None if first_dmg is None else first_dmg["step"],
        "first_damage_side": "fem_left_iface" if first_dmg and first_dmg["left_gt0"] and not first_dmg["right_gt0"] else "both/unknown",
        "revised_order": "FEM-DEM interface Damage first (~3e5) -> peak (~6.58e5) -> DEM pole/end breaks + FEM damage spread + Fy collapse",
    }
    j["judgment"] = {
        "notes": [
            f"first FEM Damage at step={None if first_dmg is None else first_dmg['step']} left_gt0={None if first_dmg is None else first_dmg['left_gt0']} right_gt0={None if first_dmg is None else first_dmg['right_gt0']}",
            f"iface band at first: left={None if first_dmg is None else first_dmg['left_iface_gt0']} right={None if first_dmg is None else first_dmg['right_iface_gt0']}",
            "no |U|>10mm nodes in any scanned M frame; final |U|max≈9.1mm at fem_right∩xin",
            "DEM new breaks 650k→700k: +1732 (near_pole=458, near_xin=203)",
            f"Umag growth / Fy collapse visual window ≈ step {None if umag_onset is None else umag_onset['step']}",
        ],
        "most_likely": "FEM–DEM竖缝界面损伤先发（尤fem_left，step≈3e5），峰值后DEM端区断键与FEM侧区损伤扩张叠加，导致反力崩溃；ParaView刺状非节点飞散",
        "cannot_judge": [
            "无独立 InterfaceBond / FEM面粘结失效时间序列输出",
            "无单元级动能场；仅有控制台 avV 代理",
            "完整圆 B0 结果缺失，缺同几何对照",
            "VTK 间隔 5e4，峰后细节偏粗",
        ],
    }
    jpath.write_text(json.dumps(j, indent=2, ensure_ascii=False), encoding="utf-8")

    # write full polished report
    peak = j["peak"]
    frames = j["frames"]
    bonds = j["bonds"]
    lines = []
    a = lines.append
    a("# B1 完整圆巴西劈裂 — FEM 侧异常/界面失稳诊断（只读）")
    a("")
    a(f"结果目录：`{OUT}`")
    a("")
    a("## 1. 时间序列关键帧")
    a("")
    a(
        f"- 峰值：step≈{peak['step']}，Uy≈{peak['Uy']} m（{peak['Uy']*1e3:.3f} mm），"
        f"Fy_top≈{peak['Fy_top']:.2f} N，Fy_bot≈{peak['Fy_bot']:.2f} N"
    )
    a("- 峰值前帧：650000（Uy=-1.625 mm，Fy_top≈2509 N）")
    a("- 峰值附近帧：650000（最接近峰值的 VTK；真峰在控制台 ≈657600）")
    a("- 峰值后第一帧：700000（Uy=-1.75 mm，Fy_top≈1996 N，已跌）")
    if umag_onset:
        a(
            f"- FEM 异常外观/|U|加速窗口：step≈{umag_onset['step']} "
            f"（Uy={umag_onset['Uy']*1e3:.3f} mm，Fy_top≈{umag_onset['Fy_top']:.1f} N，"
            f"|U|max≈{umag_onset['Umag_max']*1e3:.2f} mm）；**非** |U|>10 mm 节点飞出"
        )
    a("- 最终帧：2500000（Uy=-6.25 mm，Fy_top≈46 N，|U|max≈9.09 mm）")
    a("- FEM Damage 首现：见第3节（约 step=300000）")
    a("")
    a("| Step | Uy_top(mm) | Fy_top(N) | Fy_bot(N) | |U|max(mm) | n(|U|>10mm) | n_neg_vol | M文件 |")
    a("|---:|---:|---:|---:|---:|---:|---:|---|")
    key_steps = [1, 200000, 300000, 400000, 650000, 700000, 750000, 2500000]
    for s in key_steps:
        if s in frames:
            fr = frames[str(s)] if str(s) in frames else frames.get(s)
        else:
            fr = None
        uy, fy, fyb = fy_uy(s)
        # early table may have uy
        ee = next((e for e in early if e["step"] == s), None)
        if ee and ee.get("Uy") is not None:
            uy = ee["Uy"]
            fy = ee.get("Fy_top", fy)
            fyb = ee.get("Fy_bot", fyb)
        if fr is not None:
            um = fr["Umag_max"]
            nf = fr["n_fly_10mm"]
            nv = fr["n_neg_vol"]
            fn = Path(fr["file_M"]).name
        elif ee:
            um = ee["Umag_max"]
            nf = ee["n_fly_10mm"]
            nv = ee["n_neg_vol"]
            fn = f"{STEM}-M-{s}.vtk"
        elif s in series_map:
            r = series_map[s]
            um = r["Umag_max"]
            nf = r["n_fly_10mm"]
            nv = r["n_neg_vol"]
            fn = f"{STEM}-M-{s}.vtk"
            uy = r["Uy"]
            fy = r["Fy_top"]
            fyb = r["Fy_bot"]
        else:
            continue
        uy_mm = "" if uy is None else f"{uy*1e3:.3f}"
        fy_s = "" if fy is None else f"{fy:.2f}"
        fyb_s = "" if fyb is None else f"{fyb:.2f}"
        a(f"| {s} | {uy_mm} | {fy_s} | {fyb_s} | {um*1e3:.3f} | {nf} | {nv} | `{fn}` |")
    a("")
    a(f"Fy–Uy 图：`{REP / 'B1_FyUy.png'}`")
    a("")
    a("## 2. 飞出节点/单元归属")
    a("")
    a("依据最终帧 step=2500000 与全历程扫描：")
    a("- **|U|>10 mm 节点数：全程为 0**；|U|>50 mm：0")
    a(f"- 最终 |U|max≈{frames['2500000']['Umag_max']*1e3:.2f} mm，节点属 **fem_right**，参考坐标贴在 **x≈+xin** 界面")
    a("- 负体积单元：0；极端体积比单元 53，全部属 **plate_bot**（板参考体积数值噪声，非试样飞散）")
    a("- 近 xin 的极端畸变单元：0")
    a("- 最大 |U| 节点（前几名）均 `near_xin=True`，owner=`fem_right`（见 JSON `top_flying_nodes`）")
    a("")
    a("**结论**：不能把 ParaView 右侧红刺认定为节点飞散；|U| 场与体积符号不支持节点爆炸。刺状更可能是主应力方向 glyph / 着色拉伸。真正异常集中在 **xin 界面带 FEM 大损伤 + 侧向鼓出**。")
    a("")
    a("## 3. Damage 与 FEM–DEM 界面")
    a("")
    a("### 3.1 早期 Damage 扫描")
    a("")
    a("| Step | Uy(mm) | Fy_top(N) | fem_left>0 | fem_right>0 | 左界面带>0 | 右界面带>0 |")
    a("|---:|---:|---:|---:|---:|---:|---:|")
    for e in early:
        uy_mm = "" if e.get("Uy") is None else f"{e['Uy']*1e3:.2f}"
        fy_s = "" if e.get("Fy_top") is None else f"{e['Fy_top']:.0f}"
        a(
            f"| {e['step']} | {uy_mm} | {fy_s} | {e['left_gt0']} | {e['right_gt0']} | "
            f"{e['left_iface_gt0']} | {e['right_iface_gt0']} |"
        )
    a("")
    if first_dmg:
        uy_txt = "未知"
        if first_dmg.get("Uy") is not None:
            uy_txt = f"{first_dmg['Uy']*1e3:.2f} mm"
        a(
            f"**最早 Damage**：step **{first_dmg['step']}**，Uy≈{uy_txt}，"
            f"几乎全在 **fem_left ∩ xin 界面带**"
            f"（left={first_dmg['left_gt0']}，其中界面带={first_dmg['left_iface_gt0']}；right={first_dmg['right_gt0']}）。"
        )
        if first_dmg.get("first_cells"):
            a("")
            a("首现帧高损伤单元样例：")
            for c in first_dmg["first_cells"][:5]:
                a(
                    f"- gid={c['gid']} owner={c['owner']} Damage={c['damage']:.3f} "
                    f"cens=({c['cens'][0]:.4f},{c['cens'][1]:.4f},{c['cens'][2]:.4f}) "
                    f"dist_xin={c['dist_xin']*1e3:.2f} mm"
                )
    a("")
    a("### 3.2 峰值前后 Damage")
    a("")
    for s in [650000, 700000, 2500000]:
        fr = frames[str(s)]
        a(f"#### step {s}")
        for side in ("fem_left", "fem_right"):
            d = fr["dmg_by_region"][side]
            b = fr["iface_band_2mm"][side]
            a(
                f"- {side}: mean={d['mean']:.4f}, max={d['max']:.3f}, n>0={d['n_gt0']}, "
                f"n>0.5={d['n_gt0_5']}, n>0.9={d['n_gt0_9']}；"
                f"界面带 n_gt0={b['n_gt0_band']}/{b['n_band']}，band_mean={b['dmg_mean_band']:.3f}"
            )
        a("")
    a("### 3.3 DEM 断键")
    a("")
    nb = bonds["near_to_post"]
    a(
        f"- 650000→700000：断键 {nb['n_broken0']}→{nb['n_broken1']}（+{nb['n_new']}）；"
        f"新断键近极点 {nb['new_near_pole']}，近 xin {nb['new_near_xin']}"
    )
    a("- 峰前→峰附近同帧无新断键统计（pre_to_near 用同一帧 650000）")
    a("")
    a("### 3.4 事件顺序")
    a("")
    a("1. **先**：FEM–DEM 竖缝附近（尤 fem_left）出现 Damage（≈step 3e5，Uy≈-0.75 mm）")
    a("2. **后**：载荷达峰（≈6.58e5，|Fy|≈2571 N）")
    a("3. **再**：峰后 DEM 极点/端区断键激增 + FEM Damage 向侧区扩张；反力崩溃（700k→750k）")
    a("4. 面粘结（InterfaceBond）时间序列缺失，**无法单独证实**“粘结先于 Damage 失效”")
    a("")
    a("**最可能**：FEM 界面损伤先发，再与峰后 DEM 端区破坏耦合；不是单纯中心劈裂经典路径。")
    a("")
    a("## 4. 能量与动力学")
    a("")
    a(f"- 峰值附近控制台：step≈{j['energy_near_peak']['step']}，avV={j['energy_near_peak']['avV']}，avSigma={j['energy_near_peak']['avSigma']}")
    a(f"- 最终：step={j['energy_final']['step']}，avV={j['energy_final']['avV']}，avSigma={j['energy_final']['avSigma']}")
    a("- 缺独立动能/内能/接触能分项；avV 仅作速度代理")
    a("- 顶/底板 Fy 峰后同号量级迅速跌至几十牛，平衡仍大致保持，但承载能力崩溃")
    a("- **峰后动力学失稳特征明显**（反力崩溃 + |U|max 相对峰前增大约 5 倍至终态），但不是节点飞出型爆炸")
    a("")
    a("## 5. 参考比较")
    a("")
    a(f"- 完整圆 B0：{j['B0_ref']}")
    s5 = j["strip05_ref"]
    a(
        f"- 旧 strip_05（冠部曾截平，仅历史参考）：峰 Fy≈{s5['peak_Fy']:.1f} N，"
        f"Uy≈{s5['peak_Uy']*1e3:.3f} mm，step≈{s5['peak_step']}；路径 `{s5['path']}`"
    )
    a("- B1 峰载荷与 strip_05 同量级，但几何不同，不作单因素对照")
    a("")
    a("## 6. 结论摘要（任务交付项）")
    a("")
    a(
        f"1. **异常首次实质标志**：FEM Damage 首现 step≈{j['correction']['first_damage_step']}，"
        f"Uy≈-0.75 mm；视觉/|U|加速与 Fy 崩溃窗口约 step 700000–750000。**无** |U|>10 mm 飞出 onset。"
    )
    a("2. **飞出节点**：按 |U|/负体积标准 **未检出**；最大位移节点属 **fem_right ∩ xin**；畸变噪声在 plate_bot。")
    a("3. **FEM Damage 最早位置**：**fem_left** 竖缝界面带（|x|≈xin）。")
    a("4. **界面与断键**：界面 Damage 远早于峰；峰后 DEM 新断键更偏极点而非 xin，与 FEM 界面带不完全重合。")
    a("5. **峰后能量/反力**：|Fy| 从 ~2571 N 跌至几十 N；avV 略升；动力学失稳表现为承载力崩溃，非节点爆炸。")
    a(f"6. **最可能起因**：{j['judgment']['most_likely']}")
    a("7. **仍无法判断**：" + "；".join(j["judgment"]["cannot_judge"]))
    a("8. **下一步最小验证（不改材料、不自动开算）**：")
    a("   - 补齐完整圆 B0 同 DEM 核对照；")
    a("   - 峰值前后加密 VTK（尤其 6e5–8e5）；")
    a("   - 若可输出 InterfaceBond/面粘结状态，抓 xin 竖缝；")
    a("   - 冻结试样 FEM 网格，排除左右网格不对称放大界面损伤。")
    a("")
    a("本报告只读，未修改计算结果，未启动新计算。")
    a("")

    (REP / "REPORT_B1_FEM_failure_diagnosis.md").write_text("\n".join(lines), encoding="utf-8")
    print("first_damage", first_dmg["step"] if first_dmg else None)
    print("wrote report")


if __name__ == "__main__":
    main()
