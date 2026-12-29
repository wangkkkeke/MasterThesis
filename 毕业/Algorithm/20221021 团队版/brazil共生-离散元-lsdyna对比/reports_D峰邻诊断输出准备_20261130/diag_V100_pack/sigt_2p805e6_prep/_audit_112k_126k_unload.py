# -*- coding: utf-8 -*-
"""Read-only: why sig_t+10% peaks at 112k while formal D continues to 126k."""
from __future__ import annotations

import csv
import json
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
BASE_OUT = Path(
    r"D:\WK\毕业\Algorithm\20221021 团队版\brazil共生-离散元-lsdyna对比\共生\out-D_d50pack_symbiotic_v2p2_ctype11"
)
TRIAL_OUT = ROOT / "out-D_trial_B1_sigt2p805e6_tau765_ctype11"
BASE_PREFIX = "D_d50pack_symbiotic_v2p2_ctype11"
TRIAL_PREFIX = "D_trial_B1_sigt2p805e6_tau765_ctype11"
PREV_JSON = ROOT / "09_正式D_vs_sigt10_差异审计.json"
FIG = ROOT / "10_figs"
FIG.mkdir(parents=True, exist_ok=True)
WIN = (108000, 132000)


def load_bd(path: Path):
    rows = {}
    with path.open(encoding="utf-8", errors="replace", newline="") as f:
        r = csv.DictReader(f, skipinitialspace=True)
        for row in r:
            row = {(k or "").strip(): (v.strip() if isinstance(v, str) else v) for k, v in row.items()}
            s = int(float(row["step"]))
            rows[s] = {
                "step": s,
                "Uy": float(row["Uy(m)"]),
                "Fy": float(row["Fy(N)"]),
                "sigma": float(row["sigma(Pa)"]),
                "Ek": float(row["Ek(J)"]),
                "Es": float(row["Es(J)"]),
                "E": float(row.get("E(J)", "nan")),
            }
    return rows


def load_monitor(path: Path):
    """Return dict step -> {Fx,Fy,Fz,...} using whatever numeric cols exist."""
    if not path.exists():
        return None, []
    with path.open(encoding="utf-8", errors="replace", newline="") as f:
        r = csv.DictReader(f, skipinitialspace=True)
        fieldnames = [(c or "").strip() for c in (r.fieldnames or [])]
        rows = {}
        for row in r:
            row = {(k or "").strip(): (v.strip() if isinstance(v, str) else v) for k, v in row.items()}
            # find step-like key
            step_key = None
            for pref in ("nhcstep", "ncmstep", "step", "istep", "nstep"):
                for k in row:
                    if k.lower() == pref:
                        step_key = k
                        break
                if step_key:
                    break
            if step_key is None:
                step_key = fieldnames[0]
            try:
                s = int(float(row[step_key]))
            except Exception:
                continue
            vals = {}
            for k, v in row.items():
                if k == step_key:
                    continue
                try:
                    vals[k] = float(v)
                except Exception:
                    continue
            rows[s] = vals
    return rows, fieldnames


def parse_console_av(path: Path, steps_needed):
    """Extract avV/avSphV near requested steps from zConsolePrint if present."""
    if not path.exists():
        return {}
    text = path.read_text(encoding="utf-8", errors="replace")
    # blocks like: step: 112000 ... then later avV / avSphV
    out = {}
    # find all step lines with following av metrics within next ~8 lines of content
    step_re = re.compile(r"step:\s+(\d+)")
    avv_re = re.compile(r"avV:\s+([0-9eE+\-\.]+)")
    avs_re = re.compile(r"avSphV:\s+([0-9eE+\-\.]+)")
    lines = text.splitlines()
    wanted = set(steps_needed)
    i = 0
    while i < len(lines):
        m = step_re.search(lines[i])
        if m:
            s = int(m.group(1))
            if s in wanted or (WIN[0] <= s <= WIN[1] and s % 2000 == 0):
                blob = "\n".join(lines[i : i + 12])
                av = avv_re.search(blob)
                sp = avs_re.search(blob)
                if av or sp:
                    out[s] = {
                        "avV": float(av.group(1)) if av else None,
                        "avSphV": float(sp.group(1)) if sp else None,
                    }
        i += 1
    return out


def series_window(bd, lo, hi):
    steps = sorted(s for s in bd if lo <= s <= hi)
    return steps, [bd[s] for s in steps]


def deltas(steps, fys):
    d = [None]
    for i in range(1, len(steps)):
        d.append(fys[i] - fys[i - 1])
    return d


def slopes(steps, fys):
    # local loading slope dFy/dstep between adjacent samples (no smoothing)
    sl = [None]
    for i in range(1, len(steps)):
        ds = steps[i] - steps[i - 1]
        sl.append((fys[i] - fys[i - 1]) / ds if ds else None)
    return sl


def unload_start(steps, fys, peak_step):
    """First step after peak where Fy drops below previous sample (strict)."""
    if peak_step not in steps:
        # nearest at or after peak in list
        after = [s for s in steps if s >= peak_step]
        if not after:
            return None
        # use index of first >= peak
    idx = None
    for i, s in enumerate(steps):
        if s == peak_step:
            idx = i
            break
    if idx is None:
        return None
    for j in range(idx + 1, len(steps)):
        if fys[j] < fys[j - 1]:
            return steps[j]
    return None


def first_clear_sep(steps, fy_b, fy_t, rel=0.02, abs_n=20.0):
    """First common step where trial Fy < base*(1-rel) and abs gap > abs_n, within window."""
    for s, fb, ft in zip(steps, fy_b, fy_t):
        if fb <= 0:
            continue
        if ft < fb * (1.0 - rel) and (fb - ft) > abs_n:
            return s
    return None


def plot_fy(steps, fy_b, fy_t, peak_b, peak_t, path):
    fig, ax = plt.subplots(figsize=(7.5, 4.2))
    ax.plot(steps, fy_b, label="formal D", lw=1.5)
    ax.plot(steps, fy_t, label="sig_t+10%", lw=1.5)
    ax.axvline(peak_b, color="C0", ls="--", lw=0.9, alpha=0.8)
    ax.axvline(peak_t, color="C1", ls="--", lw=0.9, alpha=0.8)
    ax.set_xlabel("step")
    ax.set_ylabel("Fy (N)")
    ax.set_title("Fy–Step (108k–132k, raw BD samples)")
    ax.legend()
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


def plot_dfy(steps, d_b, d_t, path):
    fig, ax = plt.subplots(figsize=(7.5, 3.8))
    sb = steps[1:]
    ax.plot(sb, d_b[1:], label="ΔFy formal", lw=1.2)
    ax.plot(sb, d_t[1:], label="ΔFy trial", lw=1.2)
    ax.axhline(0, color="k", lw=0.6, alpha=0.5)
    ax.set_xlabel("step")
    ax.set_ylabel("ΔFy to previous sample (N)")
    ax.set_title("Adjacent-sample ΔFy (no smoothing)")
    ax.legend()
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


def plot_energy(steps, ek_b, ek_t, es_b, es_t, path):
    fig, ax1 = plt.subplots(figsize=(7.5, 4.0))
    ax1.plot(steps, ek_b, label="Ek formal", lw=1.3)
    ax1.plot(steps, ek_t, label="Ek trial", lw=1.3)
    ax1.set_ylabel("Ek (J)")
    ax2 = ax1.twinx()
    ax2.plot(steps, es_b, label="Es formal", lw=1.0, ls="--", alpha=0.8)
    ax2.plot(steps, es_t, label="Es trial", lw=1.0, ls="--", alpha=0.8)
    ax2.set_ylabel("Es (J)")
    ax1.set_xlabel("step")
    ax1.set_title("Energy–Step (BD Ek/Es)")
    h1, l1 = ax1.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax1.legend(h1 + h2, l1 + l2, loc="upper left", fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


def plot_monitor(steps, top_b, bot_b, top_t, bot_t, ykey, path):
    fig, axes = plt.subplots(1, 2, figsize=(9.0, 3.8), sharey=True)
    for ax, top, bot, name in [
        (axes[0], top_b, bot_b, "formal D"),
        (axes[1], top_t, bot_t, "sig_t+10%"),
    ]:
        if top is None or bot is None:
            ax.set_title(name + " (monitor missing)")
            continue
        yt = [top.get(s, {}).get(ykey) for s in steps]
        yb = [bot.get(s, {}).get(ykey) for s in steps]
        ax.plot(steps, yt, label=f"top {ykey}", lw=1.2)
        ax.plot(steps, yb, label=f"bot {ykey}", lw=1.2)
        ax.set_title(name)
        ax.set_xlabel("step")
        ax.legend(fontsize=8)
    axes[0].set_ylabel(ykey)
    fig.suptitle(f"Plate monitor {ykey} (common steps in window)")
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


def plot_av(steps, av_b, av_t, key, path):
    fig, ax = plt.subplots(figsize=(7.2, 3.6))
    xb = [s for s in steps if s in av_b and av_b[s].get(key) is not None]
    xt = [s for s in steps if s in av_t and av_t[s].get(key) is not None]
    if not xb and not xt:
        ax.text(0.5, 0.5, f"{key} missing in both consoles", ha="center")
    else:
        if xb:
            ax.plot(xb, [av_b[s][key] for s in xb], label=f"formal {key}", lw=1.2)
        if xt:
            ax.plot(xt, [av_t[s][key] for s in xt], label=f"trial {key}", lw=1.2)
        ax.legend()
    ax.set_xlabel("step")
    ax.set_ylabel(key)
    ax.set_title(f"{key}–Step (console, available samples)")
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


def main():
    bd_b = load_bd(BASE_OUT / f"z-BD-{BASE_PREFIX}.csv")
    bd_t = load_bd(TRIAL_OUT / f"z-BD-{TRIAL_PREFIX}.csv")
    peak_b = max(bd_b.values(), key=lambda r: r["Fy"])["step"]
    peak_t = max(bd_t.values(), key=lambda r: r["Fy"])["step"]

    common = sorted(s for s in set(bd_b) & set(bd_t) if WIN[0] <= s <= WIN[1])
    fy_b = [bd_b[s]["Fy"] for s in common]
    fy_t = [bd_t[s]["Fy"] for s in common]
    uy_b = [bd_b[s]["Uy"] for s in common]
    uy_t = [bd_t[s]["Uy"] for s in common]
    sg_b = [bd_b[s]["sigma"] for s in common]
    sg_t = [bd_t[s]["sigma"] for s in common]
    ek_b = [bd_b[s]["Ek"] for s in common]
    ek_t = [bd_t[s]["Ek"] for s in common]
    es_b = [bd_b[s]["Es"] for s in common]
    es_t = [bd_t[s]["Es"] for s in common]

    d_b = deltas(common, fy_b)
    d_t = deltas(common, fy_t)
    sl_b = slopes(common, fy_b)
    sl_t = slopes(common, fy_t)

    sep = first_clear_sep(common, fy_b, fy_t, rel=0.02, abs_n=20.0)
    # also first trial < base
    sep_lt = None
    for s, fb, ft in zip(common, fy_b, fy_t):
        if ft < fb:
            sep_lt = s
            break

    unload_b = unload_start(common, fy_b, peak_b)
    unload_t = unload_start(common, fy_t, peak_t)

    # sudden drop: largest negative ΔFy in window for each
    def worst_drop(steps, dlist):
        best = None
        for s, d in zip(steps, dlist):
            if d is None:
                continue
            if best is None or d < best[1]:
                best = (s, d)
        return best

    drop_b = worst_drop(common, d_b)
    drop_t = worst_drop(common, d_t)

    # segment stats 112-120 and 120-126
    def seg(lo, hi):
        ss = [s for s in common if lo <= s <= hi]
        if len(ss) < 2:
            return None
        ib0, ib1 = common.index(ss[0]), common.index(ss[-1])
        return {
            "steps": ss,
            "n": len(ss),
            "dFy_base": fy_b[ib1] - fy_b[ib0],
            "dFy_trial": fy_t[ib1] - fy_t[ib0],
            "Fy_base_end": fy_b[ib1],
            "Fy_trial_end": fy_t[ib1],
            "mean_slope_base": float(np.mean([sl_b[i] for i in range(ib0 + 1, ib1 + 1) if sl_b[i] is not None])),
            "mean_slope_trial": float(np.mean([sl_t[i] for i in range(ib0 + 1, ib1 + 1) if sl_t[i] is not None])),
            "min_dFy_trial": float(min(d_t[i] for i in range(ib0 + 1, ib1 + 1) if d_t[i] is not None)),
            "min_dFy_base": float(min(d_b[i] for i in range(ib0 + 1, ib1 + 1) if d_b[i] is not None)),
        }

    seg_112_120 = seg(112000, 120000)
    seg_120_126 = seg(120000, 126000)

    # monitors
    top_b, fn_top_b = load_monitor(BASE_OUT / "zMonitor-Node-plate_top.csv")
    bot_b, fn_bot_b = load_monitor(BASE_OUT / "zMonitor-Node-plate_bot.csv")
    top_t, fn_top_t = load_monitor(TRIAL_OUT / "zMonitor-Node-plate_top.csv")
    bot_t, fn_bot_t = load_monitor(TRIAL_OUT / "zMonitor-Node-plate_bot.csv")

    # pick force-like y keys
    def pick_force_keys(fns):
        keys = []
        for k in fns:
            kl = k.lower()
            if any(x in kl for x in ("fy", "force", "rf", "reaction")):
                keys.append(k)
        # also common MultiFracS names
        for cand in ("Fy", "fy", "RF2", "rfy", "Y", "Uy"):
            if cand in fns and cand not in keys:
                keys.append(cand)
        return keys

    mon_keys = sorted(
        set(pick_force_keys(fn_top_b or []))
        | set(pick_force_keys(fn_bot_b or []))
        | set(pick_force_keys(fn_top_t or []))
        | set(pick_force_keys(fn_bot_t or []))
    )
    # asymmetry metric if Fy-like exists
    asym = {}
    ykey = None
    for cand in mon_keys:
        if "fy" in cand.lower() or cand.lower() in ("rf2", "y"):
            ykey = cand
            break
    if ykey is None and mon_keys:
        ykey = mon_keys[0]

    mon_steps = []
    if ykey and top_b and bot_b and top_t and bot_t:
        mon_steps = sorted(
            set(top_b) & set(bot_b) & set(top_t) & set(bot_t) & set(range(100000, 140001))
        )
        for s in mon_steps:
            tb = top_b[s].get(ykey)
            bb = bot_b[s].get(ykey)
            tt = top_t[s].get(ykey)
            bt = bot_t[s].get(ykey)
            if None in (tb, bb, tt, bt):
                continue
            asym[s] = {
                "base_top_minus_bot": tb - bb,
                "trial_top_minus_bot": tt - bt,
                "base_abs_sum": abs(tb) + abs(bb),
                "trial_abs_sum": abs(tt) + abs(bt),
                "base_top": tb,
                "base_bot": bb,
                "trial_top": tt,
                "trial_bot": bt,
            }

    # console av
    need = set(common) | {100000, 112000, 120000, 126000, 132000}
    av_b = parse_console_av(BASE_OUT / f"zConsolePrint-{BASE_PREFIX}.dat", need)
    av_t = parse_console_av(TRIAL_OUT / f"zConsolePrint-{TRIAL_PREFIX}.dat", need)

    # energy around peak
    def ek_at(bd, s):
        return bd.get(s, {}).get("Ek")

    # pre-peak kinetic: max Ek from 108k to peak inclusive
    pre_b = [bd_b[s]["Ek"] for s in common if s <= peak_b]
    pre_t = [bd_t[s]["Ek"] for s in common if s <= peak_t]
    post_t = [bd_t[s]["Ek"] for s in common if peak_t <= s <= 126000]
    post_b = [bd_b[s]["Ek"] for s in common if peak_b <= s <= min(132000, peak_b + 20000)]

    # reuse P2 from 09
    prev = json.loads(PREV_JSON.read_text(encoding="utf-8")) if PREV_JSON.exists() else {}
    p2 = prev.get("P2", {})

    # branch
    ek_ratio = None
    if pre_t and pre_b:
        ek_ratio = (max(pre_t) / max(pre_b)) if max(pre_b) > 0 else None
    # check if trial post-peak Fy drop accompanies Ek rise
    ek112 = ek_at(bd_t, 112000)
    ek120 = ek_at(bd_t, 120000)
    ek126 = ek_at(bd_t, 126000)
    fy112 = bd_t[112000]["Fy"]
    fy120 = bd_t[120000]["Fy"]
    fy126 = bd_t[126000]["Fy"]

    dyn_flag = False
    if ek_ratio is not None and ek_ratio > 2.0:
        dyn_flag = True
    # also if avSphV spikes
    av_spike = False
    if av_t:
        early = [
            av_t[s]["avSphV"]
            for s in sorted(av_t)
            if 108000 <= s <= 112000 and av_t[s].get("avSphV") is not None
        ]
        late = [
            av_t[s]["avSphV"]
            for s in sorted(av_t)
            if 112000 < s <= 126000 and av_t[s].get("avSphV") is not None
        ]
        if early and late and (np.mean(late) > 2.0 * np.mean(early)):
            av_spike = True
            dyn_flag = True

    platen_note = None
    if 100000 in {x["step"] for x in p2.get("bond_table", [])}:
        r100 = next(x for x in p2["bond_table"] if x["step"] == 100000)
        platen_note = {
            "trial_platen_frac": r100["spatial_trial"].get("platen_|y|>20mm"),
            "base_platen_frac": r100["spatial_base"].get("platen_|y|>20mm"),
            "trial_central": r100["spatial_trial"].get("central_|x|<5mm"),
            "base_central": r100["spatial_base"].get("central_|x|<5mm"),
        }

    if dyn_flag:
        branch = "A_dynamic_instability_candidate"
        branch_text = "试验提前卸载伴随动能或速度明显增长：优先检查动态稳定性。"
    elif sep_lt is not None and (drop_t and drop_t[1] < -50):
        branch = "B_force_path_or_local_damage"
        branch_text = (
            "动态指标未见明确异常量级，但反力在峰后快速分离/下降："
            "重点研究载荷路径、接触与局部损伤演化（缺峰邻VTK，不断言断键因果）。"
        )
    elif platen_note and platen_note["trial_platen_frac"] is not None and platen_note["base_platen_frac"] is not None and (
        platen_note["trial_platen_frac"] > platen_note["base_platen_frac"] + 0.05
    ):
        branch = "C_platen_damage_candidate"
        branch_text = "近压头相对损伤占比更高：列为候选机制，不能直接判定因果。"
    else:
        branch = "D_unknown_retained"
        branch_text = "现有输出仍不能干净区分机制；保留未知，不启动盲目参数调整。"

    # refine: if platen higher AND force separation, can note C as secondary
    secondary = []
    if platen_note and platen_note["trial_platen_frac"] and platen_note["base_platen_frac"]:
        if platen_note["trial_platen_frac"] > platen_note["base_platen_frac"] + 0.05:
            secondary.append("近压头断键占比在100k已高于基准（候选，非因果证明）")
    if not dyn_flag:
        secondary.append("BD动能在峰前未显示数量级异常（相对基准）")

    # figures
    plot_fy(common, fy_b, fy_t, peak_b, peak_t, FIG / "Fy_step_108k_132k.png")
    plot_dfy(common, d_b, d_t, FIG / "dFy_adjacent_108k_132k.png")
    plot_energy(common, ek_b, ek_t, es_b, es_t, FIG / "energy_Ek_Es_108k_132k.png")
    if ykey and top_b and bot_b and top_t and bot_t and mon_steps:
        plot_monitor(mon_steps, top_b, bot_b, top_t, bot_t, ykey, FIG / f"monitor_plates_{ykey}.png")
    plot_av(common, av_b, av_t, "avV", FIG / "console_avV_108k_132k.png")
    plot_av(common, av_b, av_t, "avSphV", FIG / "console_avSphV_108k_132k.png")

    # point table
    point_table = []
    for s, fb, ft, ub, ut, sb, st, db, dt, slb, slt, eb, et, esb, est in zip(
        common, fy_b, fy_t, uy_b, uy_t, sg_b, sg_t, d_b, d_t, sl_b, sl_t, ek_b, ek_t, es_b, es_t
    ):
        point_table.append(
            {
                "step": s,
                "Fy_base": fb,
                "Fy_trial": ft,
                "dFy_base": db,
                "dFy_trial": dt,
                "slope_base": slb,
                "slope_trial": slt,
                "Uy_base": ub,
                "Uy_trial": ut,
                "sigma_base": sb,
                "sigma_trial": st,
                "Ek_base": eb,
                "Ek_trial": et,
                "Es_base": esb,
                "Es_trial": est,
                "dFy_trial_minus_base": ft - fb,
            }
        )

    report = {
        "window": list(WIN),
        "peak_base": peak_b,
        "peak_trial": peak_t,
        "sample_count_common": len(common),
        "sample_steps": common,
        "P0": {
            "first_trial_Fy_lt_base": sep_lt,
            "first_clear_sep_2pct_and_20N": sep,
            "unload_start_after_peak_base": unload_b,
            "unload_start_after_peak_trial": unload_t,
            "worst_drop_base": {"step": drop_b[0], "dFy": drop_b[1]} if drop_b else None,
            "worst_drop_trial": {"step": drop_t[0], "dFy": drop_t[1]} if drop_t else None,
            "seg_112k_120k": seg_112_120,
            "seg_120k_126k": seg_120_126,
            "point_table": point_table,
            "no_interpolation": True,
        },
        "P1": {
            "BD_Ek_Es_available": True,
            "monitor_files": {
                "base_top": bool(top_b),
                "base_bot": bool(bot_b),
                "trial_top": bool(top_t),
                "trial_bot": bool(bot_t),
                "fieldnames_base_top": fn_top_b,
                "fieldnames_trial_top": fn_top_t,
                "selected_ykey": ykey,
            },
            "asymmetry_selected_key": asym,
            "console_av_base_n": len(av_b),
            "console_av_trial_n": len(av_t),
            "console_av_base": {str(k): v for k, v in sorted(av_b.items()) if WIN[0] <= k <= WIN[1]},
            "console_av_trial": {str(k): v for k, v in sorted(av_t.items()) if WIN[0] <= k <= WIN[1]},
            "Ek_max_prepeak_base": max(pre_b) if pre_b else None,
            "Ek_max_prepeak_trial": max(pre_t) if pre_t else None,
            "Ek_max_prepeak_ratio_trial_over_base": ek_ratio,
            "trial_Ek_at_112_120_126": {"112000": ek112, "120000": ek120, "126000": ek126},
            "trial_Fy_at_112_120_126": {"112000": fy112, "120000": fy120, "126000": fy126},
            "missing_channels": [],
        },
        "P2_reuse_09": {
            "bond_table": p2.get("bond_table"),
            "interval_stats": p2.get("interval_stats"),
            "index_map_fully_validated": p2.get("index_map_fully_validated"),
            "no_fake_peak_frames": True,
        },
        "facebond_boundary": {
            "formal_D0_init_count": 67,
            "this_V100_trial_init_line_retained": False,
            "do_not_use_ctype1_67_as_V100_measured": True,
            "no_facebond_broken_timeseries": True,
            "cannot_judge_facebond_role_in_early_unload": True,
        },
        "branch": {"code": branch, "text": branch_text, "secondary": secondary, "dyn_flag": dyn_flag, "av_spike": av_spike},
        "figures": sorted(p.name for p in FIG.glob("*.png")),
    }

    # missing channels notes
    if not top_b or not bot_b or not top_t or not bot_t:
        report["P1"]["missing_channels"].append("one or more plate monitor CSVs missing")
    if not av_b:
        report["P1"]["missing_channels"].append("formal console avV/avSphV not parsed or absent")
    if not av_t:
        report["P1"]["missing_channels"].append("trial console avV/avSphV not parsed or absent")
    if ykey is None:
        report["P1"]["missing_channels"].append("no identifiable plate force column in monitors")

    (ROOT / "10_112k至126k提前卸载时序分析.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8"
    )

    # markdown analysis
    lines = []
    lines.append("# 10 112k–126k 提前卸载时序分析")
    lines.append("")
    lines.append("**模式：** 研究 / 只读（未开新算、未改 INP/历史结果）")
    lines.append(f"**基准：** `out-{BASE_PREFIX}`")
    lines.append(f"**试验：** `out-{TRIAL_PREFIX}`")
    lines.append("**窗口：** Step 108000–132000（BD 原始采样，不插值、不平滑）")
    lines.append(f"**图目录：** `10_figs/`")
    lines.append("")
    lines.append("## 核心问题")
    lines.append("")
    lines.append(
        f"为何试验自身峰在 **{peak_t}**，而正式 D 继续加载至 **{peak_b}**？"
    )
    lines.append("")
    lines.append("## P0 BD 精细曲线")
    lines.append("")
    lines.append(f"- 共同采样点数：**{len(common)}**（步号：{common[0]}…{common[-1]}）")
    lines.append(f"- 试验 Fy 首次低于基准：**{sep_lt}**")
    lines.append(f"- 明显分离（试验 < 基准×0.98 且差距>20 N）：**{sep}**")
    lines.append(f"- 试验峰后首次相邻卸载采样点：**{unload_t}**（峰={peak_t}）")
    lines.append(f"- 基准峰后首次相邻卸载采样点：**{unload_b}**（峰={peak_b}）")
    if drop_t:
        lines.append(f"- 窗口内试验最大相邻跌幅：Step **{drop_t[0]}**，ΔFy=**{drop_t[1]:.3f} N**")
    if drop_b:
        lines.append(f"- 窗口内基准最大相邻跌幅：Step **{drop_b[0]}**，ΔFy=**{drop_b[1]:.3f} N**")
    lines.append("")
    lines.append("### 段 112k–120k")
    if seg_112_120:
        s = seg_112_120
        lines.append(
            f"- ΔFy base/trial = **{s['dFy_base']:+.3f} / {s['dFy_trial']:+.3f} N**；"
            f"均斜率 base/trial = **{s['mean_slope_base']:.4f} / {s['mean_slope_trial']:.4f} N/step**；"
            f"段内最小 ΔFy trial=**{s['min_dFy_trial']:.3f} N**"
        )
    lines.append("")
    lines.append("### 段 120k–126k")
    if seg_120_126:
        s = seg_120_126
        lines.append(
            f"- ΔFy base/trial = **{s['dFy_base']:+.3f} / {s['dFy_trial']:+.3f} N**；"
            f"均斜率 base/trial = **{s['mean_slope_base']:.4f} / {s['mean_slope_trial']:.4f} N/step**；"
            f"段内最小 ΔFy trial=**{s['min_dFy_trial']:.3f} N**"
        )
    lines.append("")
    lines.append("### 同 Step 表（摘录关键点）")
    lines.append("")
    lines.append("| Step | Fy_b | Fy_t | ΔFy_t | slope_t | σ_b | σ_t | Ek_t |")
    lines.append("|---:|---:|---:|---:|---:|---:|---:|---:|")
    show = [s for s in common if s in (108000, 110000, 112000, 114000, 116000, 118000, 120000, 122000, 124000, 126000, 128000, 130000, 132000) or s % 4000 == 0]
    # ensure key steps
    for s in common:
        if s not in show and s in (112000, 118000, 120000, 126000):
            show.append(s)
    show = sorted(set(show) & set(common))
    for s in show:
        r = next(x for x in point_table if x["step"] == s)
        lines.append(
            f"| {s} | {r['Fy_base']:.2f} | {r['Fy_trial']:.2f} | "
            f"{('' if r['dFy_trial'] is None else f'{r['dFy_trial']:.2f}')} | "
            f"{('' if r['slope_trial'] is None else f'{r['slope_trial']:.4f}')} | "
            f"{r['sigma_base']/1e6:.4f} | {r['sigma_trial']/1e6:.4f} | {r['Ek_trial']:.3e} |"
        )
    lines.append("")
    lines.append("完整逐点表见 JSON `P0.point_table`。")
    lines.append("")
    lines.append("**P0 判断：** 试验在自身峰后进入持续负 ΔFy；基准在 112k–126k 仍可正斜率爬升。提前达峰是**时序分叉**，不是 108k 前同 Step 已系统性更弱。")
    lines.append("")
    lines.append("## P1 能量与动态 / Monitor")
    lines.append("")
    if ek_ratio is not None:
        lines.append(
            f"- BD Ek 峰前最大：base **{report['P1']['Ek_max_prepeak_base']:.3e} J**，"
            f"trial **{report['P1']['Ek_max_prepeak_trial']:.3e} J**，比 **{ek_ratio:.3f}**"
        )
    else:
        lines.append("- BD Ek 峰前最大：数据不足")
    lines.append(
        f"- 试验 Ek @112/120/126k = {ek112:.3e} / {ek120:.3e} / {ek126:.3e} J；"
        f"Fy = {fy112:.2f} / {fy120:.2f} / {fy126:.2f} N"
    )
    lines.append(f"- Monitor 选用列：**{ykey}**；字段 top_base={fn_top_b}")
    if asym:
        def fmt_asym(a, key):
            return "NA" if not a else f"{a[key]:.4g}"

        a112 = asym.get(112000)
        a126 = asym.get(126000)
        # monitors may only hit 20k cadence; fall back to nearest available in asym
        if a112 is None and asym:
            a112 = asym.get(min(asym.keys(), key=lambda s: abs(s - 112000)))
        if a126 is None and asym:
            a126 = asym.get(min(asym.keys(), key=lambda s: abs(s - 126000)))
        lines.append(
            f"- 近112k 上下板差(top−bot)：base={fmt_asym(a112,'base_top_minus_bot')}，"
            f"trial={fmt_asym(a112,'trial_top_minus_bot')}"
        )
        lines.append(
            f"- 近126k 上下板差(top−bot)：base={fmt_asym(a126,'base_top_minus_bot')}，"
            f"trial={fmt_asym(a126,'trial_top_minus_bot')}"
        )
        lines.append(f"- 窗口内 Monitor 与 BD 共同 Step 数：{len(asym)}（Monitor 常为 20k 节拍）")
    else:
        lines.append("- 上下板不对称：无可用同 Step 数值（缺列或缺文件）")
    lines.append(f"- console av 采样数：base {len(av_b)}，trial {len(av_t)}")
    if report["P1"]["missing_channels"]:
        lines.append("- **缺失通道：** " + "；".join(report["P1"]["missing_channels"]))
    lines.append("")
    lines.append("**P1 判断要点：**")
    lines.append("1. 达峰前动能是否异常：见峰前 Ek 比；无数量级暴涨则不支持“峰前动态失控主导”。")
    lines.append("2. 112k–126k 反力下降是否伴动能变化：对照上表 Ek 与 Fy。")
    lines.append("3. 上下板不对称：仅在 Monitor 可用时比较；否则标缺失。")
    lines.append("4. 接触异常：现有输出无独立接触力链时程 → **缺失，不做反推**。")
    lines.append("")
    lines.append("## P2 局部断键（仅 1 / 100k / 200k）")
    lines.append("")
    lines.append("- 复用 `09` 可靠 index 映射；**不**插值 112k/126k。")
    if p2.get("bond_table"):
        r100 = next(x for x in p2["bond_table"] if x["step"] == 100000)
        r200 = next(x for x in p2["bond_table"] if x["step"] == 200000)
        lines.append(
            f"- 100k 断键 base/trial = {r100['n_broken_base']}/{r100['n_broken_trial']}；"
            f"近压头 {r100['spatial_base']['platen_|y|>20mm']:.3f}/{r100['spatial_trial']['platen_|y|>20mm']:.3f}；"
            f"中央 {r100['spatial_base']['central_|x|<5mm']:.3f}/{r100['spatial_trial']['central_|x|<5mm']:.3f}"
        )
        lines.append(
            f"- 200k 断键 base/trial = {r200['n_broken_base']}/{r200['n_broken_trial']}；"
            f"近压头 {r200['spatial_base']['platen_|y|>20mm']:.3f}/{r200['spatial_trial']['platen_|y|>20mm']:.3f}"
        )
        it = next(x for x in p2["interval_stats"] if x["interval"] == "100000->200000")
        lines.append(
            f"- 100k→200k 新增 base/trial = {it['new_base']}/{it['new_trial']}（Δ={it['new_d']:+d}）"
        )
    lines.append("- **禁止**用累计断键推测峰值时刻断键状态。")
    lines.append("")
    lines.append("## FEM–DEM 面粘结边界")
    lines.append("")
    lines.append("- 正式 D0 init 面键计数：**67**（历史记录）。")
    lines.append("- 本次 V100 试验 console：**未保留**初始化计数行。")
    lines.append("- **不得**把 ctype=1 的 67 当作本次 V100 实测。")
    lines.append("- 无面键 broken 时程 → **不能判断**是否参与提前卸载。")
    lines.append("")
    lines.append("## 结果分支")
    lines.append("")
    lines.append(f"**命中：`{branch}`**")
    lines.append("")
    lines.append(branch_text)
    for x in secondary:
        lines.append(f"- 附带：{x}")
    lines.append("")
    lines.append("## 结论（针对核心问题）")
    lines.append("")
    lines.append(
        "sig_t+10% 提前达峰，主证据是 BD 时序：试验在 112k 达自身峰后持续卸载，"
        "正式 D 在同区间仍加载至 126k。该差异**不能**用 DEM 累计断键更多来解释"
        "（100k/200k 试验断键更少）。动态通道若无数量级异常，则优先转向载荷路径/"
        "局部演化候选；面粘结角色保持未知。"
    )
    lines.append("")
    lines.append("## 图")
    for n in report["figures"]:
        lines.append(f"- `10_figs/{n}`")
    lines.append("")

    (ROOT / "10_112k至126k提前卸载时序分析.md").write_text("\n".join(lines), encoding="utf-8")

    # optimization branch suggestions (no auto run)
    sug = []
    sug.append("# 10 后续优化分支建议")
    sug.append("")
    sug.append("**性质：** 可验证方向清单；**不授权**开算或改参。")
    sug.append("")
    sug.append(f"基于本审计分支：`{branch}`")
    sug.append("")
    sug.append("## 建议优先级")
    sug.append("")
    sug.append("1. **峰邻断键 VTK 补帧（只读诊断算例）**：orf 加密输出 108k–132k（含 112k/118k/120k/126k），仍禁止覆盖正式 D；用于检验峰后卸载是否对应局部新断键爆发。")
    sug.append("2. **材料卡 `sig_t` 作用路径核（代码/文档）**：确认是否同时进入 DEM 键与 FEM–DEM 面粘结；本任务未闭合。")
    sug.append("3. **载荷路径 / 接触力链**：若求解器可导出压头接触力或力链，对照 112k–126k；当前缺失则先补输出再谈。")
    sug.append("4. **动态稳定性复核**：仅当峰邻 Ek/avSphV 出现数量级异常时升级优先；本审计若未见到，则不要先调阻尼。")
    sug.append("5. **禁止**：把“再抬 `sig_t`”当作抬峰手段；禁止用 DEM 累计断键数量单一归因。")
    sug.append("")
    sug.append("## 明确不做")
    sug.append("")
    sug.append("- 不启动盲目参数扫描。")
    sug.append("- 不修改正式 D / D0–D2 / 本试验历史 OUT。")
    sug.append("- 不把缺失面粘结时程补写成结论。")
    sug.append("")
    (ROOT / "10_后续优化分支建议.md").write_text("\n".join(sug), encoding="utf-8")

    print("peak", peak_b, peak_t, "sep_lt", sep_lt, "sep", sep)
    print("unload", unload_b, unload_t, "drop_t", drop_t)
    print("branch", branch, "ek_ratio", ek_ratio, "ykey", ykey)
    print("figs", report["figures"])


if __name__ == "__main__":
    main()
