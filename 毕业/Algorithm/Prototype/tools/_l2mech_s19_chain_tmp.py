#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""s20260819 Exp-A vs CS diagnostic chain (read-only)."""
from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.stdout.reconfigure(encoding="utf-8")

A = ROOT / "Result/BR2_BPM_L3XBC_PUREDEM_Rbase_fulldisk_m1_L2mech_load_brk_s20260819u"
CS = ROOT / "Result/BR2_BPM_L3XBC_PUREDEM_Rbase_fulldisk_m1_calFt184p4_knstar_brk_s20260819u"
CORE_R, POLAR_Y, CORE_Y = 0.30, 0.80, 0.30


def read_kv(path: Path) -> dict[str, str]:
    d: dict[str, str] = {}
    with open(path, encoding="utf-8", errors="replace") as f:
        for row in csv.reader(f):
            if len(row) >= 2 and row[0] != "key":
                d[row[0]] = row[1]
    return d


def scenario(yabs: float) -> str:
    if yabs < CORE_Y:
        return "I"
    if yabs >= POLAR_Y:
        return "II"
    return "II-mid"


def nearest_hist(base: Path, step: int) -> dict | None:
    p = base / "curve/history.csv"
    if not p.exists():
        return None
    best = None
    with open(p, encoding="utf-8", errors="replace") as f:
        for r in csv.DictReader(f):
            s = int(r["step"])
            if s <= step:
                best = r
            if s >= step:
                if best is None or abs(s - step) < abs(int(best["step"]) - step):
                    best = r
                break
    return best


def nearest_ff(base: Path, step: int) -> dict | None:
    p = base / "monitor/ff_overload_summary.csv"
    if not p.exists():
        return None
    best = None
    with open(p, encoding="utf-8", errors="replace") as f:
        for r in csv.DictReader(f):
            s = int(r["step"])
            if abs(s - step) <= (0 if best is None else abs(int(best["step"]) - step)):
                best = r
    return best


def l2_prebreak(base: Path) -> dict | None:
    p = base / "monitor/l2mech_center.csv"
    if not p.exists():
        return None
    pre = None
    with open(p, encoding="utf-8", errors="replace") as f:
        for r in csv.DictReader(f):
            if int(float(r["n_broken"])) == 0:
                pre = r
            else:
                break
    return pre


def proxy_sig_from_field(d: dict) -> tuple[float, float, float]:
    """Fallback: SigmaFn_plus_core_r / Nten_core_r as mean-fn proxy;
    ratio vs polar mean-fn."""
    sc = float(d.get("SigmaFn_plus_core_r", "nan"))
    nc = float(d.get("Nten_core_r", "nan"))
    sp = float(d.get("SigmaFn_plus_polar", "nan"))
    np_ = float(d.get("Nten_polar", "nan"))
    mean_c = sc / nc if nc > 0 else float("nan")
    mean_p = sp / np_ if np_ > 0 else float("nan")
    ratio = mean_c / mean_p if mean_p and mean_p == mean_p and abs(mean_p) > 0 else float("nan")
    return mean_c, mean_p, ratio


def main() -> int:
    fa = read_kv(A / "report/puredem_field.csv")
    fcs = read_kv(CS / "report/puredem_field.csv")
    Ya = abs(float(fa["first_break_y_over_Rd"]))
    Yc = abs(float(fcs["first_break_y_over_Rd"]))
    sa, scs = int(float(fa["step"])), int(float(fcs["step"]))

    print("=== s20260819 Exp-A vs CS (diagnostic chain) ===\n")
    print(f"{'item':28} {'Exp-A':>14} {'CS':>14} {'delta/note'}")
    print("-" * 72)

    # 1 |Y|/Rd
    dY = Ya - Yc
    print(f"{'|Y|/Rd':28} {Ya:14.6f} {Yc:14.6f} {dY:+.2e}")
    print(
        f"{'first_break_id':28} {fa['first_break_id']:>14} {fcs['first_break_id']:>14} "
        f"{'SAME' if fa['first_break_id']==fcs['first_break_id'] else 'DIFF'}"
    )
    print(
        f"{'x/Rd':28} {float(fa['first_break_x_over_Rd']):14.6f} "
        f"{float(fcs['first_break_x_over_Rd']):14.6f}"
    )
    print(f"{'Scenario':28} {scenario(Ya):>14} {scenario(Yc):>14}")
    print(f"{'first_break_pre step':28} {sa:14d} {scs:14d}  (path timing DIFF)")

    # 2 field SigmaFn proxies
    for k in [
        "SigmaFn_plus_core_r",
        "SigmaFn_plus_core_y",
        "SigmaFn_plus_polar",
        "SigmaFn_plus_mid",
    ]:
        a, c = float(fa[k]), float(fcs[k])
        print(f"{k:28} {a:14.4e} {c:14.4e} {(a-c)/max(abs(c),1e-30)*100:+.1f}%")

    # 3 ff max fn
    ffa, ffc = nearest_ff(A, sa), nearest_ff(CS, scs)
    if ffa and ffc:
        for k in ["core_max_fn", "polar_max_fn", "core_max_ratio", "polar_max_ratio"]:
            a, c = float(ffa[k]), float(ffc[k])
            rel = (a - c) / max(abs(c), 1e-30) * 100
            print(f"{'ff.'+k:28} {a:14.4e} {c:14.4e} {rel:+.1f}% @steps {ffa['step']}/{ffc['step']}")

    # 4 sigma_t_center
    la = l2_prebreak(A)
    mean_c_a, mean_p_a, ratio_a = proxy_sig_from_field(fa)
    mean_c_c, mean_p_c, ratio_c = proxy_sig_from_field(fcs)
    print()
    print("--- sigma_t / fn chain ---")
    if la:
        print(
            f"{'A l2mech sigma_t_center':28} {float(la['sigma_t_center']):14.4e} "
            f"(sum Fn+/sum A, |r|<0.3Rd)"
        )
        print(
            f"{'A l2mech core/polar':28} {float(la['sigma_t_core_over_polar']):14.4e}"
        )
        print(
            f"{'A l2mech fn_core_max':28} {float(la['fn_core_max']):14.4e}"
        )
        print(
            f"{'A l2mech fn_polar_max':28} {float(la['fn_polar_max']):14.4e}"
        )
        print(
            f"{'A l2mech KE/IE':28} {float(la['KE_over_IE']):14.4e} "
            f"P={float(la['P']):.4e}"
        )
    print(
        f"{'field meanFn core_r':28} {mean_c_a:14.4e} {mean_c_c:14.4e} "
        f"(SigmaFn+/Nten; CS has no l2mech)"
    )
    print(
        f"{'field meanFn polar':28} {mean_p_a:14.4e} {mean_p_c:14.4e}"
    )
    print(f"{'field meanFn C/P':28} {ratio_a:14.4e} {ratio_c:14.4e}")

    # 5 KE/IE from history
    ha, hc = nearest_hist(A, sa), nearest_hist(CS, scs)
    print()
    print("--- KE / IE (history.csv near first_break_pre) ---")
    for label, h, st in [("A", ha, sa), ("CS", hc, scs)]:
        if not h:
            print(f"{label}: MISSING history")
            continue
        ke = float(h["KE"])
        ie = float(h["SE"])
        print(
            f"{label}: hist_step={h['step']} (fb_pre={st}) "
            f"KE={ke:.4e} IE={ie:.4e} KE/IE={ke/(ie+1e-30):.4e} load={float(h['load']):.4e}"
        )

    print()
    print("=== verdict (s20260819 only) ===")
    same_loc = (
        fa["first_break_id"] == fcs["first_break_id"]
        and abs(Ya - Yc) < 1e-4
        and scenario(Ya) == scenario(Yc)
    )
    same_amp = abs(float(fa["SigmaFn_plus_core_r"]) - float(fcs["SigmaFn_plus_core_r"])) < 1e-3 * abs(
        float(fcs["SigmaFn_plus_core_r"])
    )
    if same_loc and not same_amp:
        print(
            "起裂位置/键/Scenario 不变；断前场幅值与时刻改变。"
            "加载历史未改变该 seed 的起裂机制（仍 II-mid / 同键），"
            "但改变了到达断点的时间与应力水平。"
        )
    elif same_loc and same_amp:
        print("逐项诊断链实质不变 → 加载历史未改变该 seed 的起裂机制。")
    else:
        print("起裂位置或 Scenario 有变化 → 需单独归因。")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
