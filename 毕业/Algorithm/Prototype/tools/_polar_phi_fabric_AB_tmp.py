#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""A=s22 vs B=s19: polar Bond phi & neighborhood fabric contrast (read-only).
Uses existing polar_bonds_features.csv. No model change.
"""
from __future__ import annotations

import csv
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
IN = ROOT / "Result/_force_path_A22_B19/polar_hotspot_struct"
OUT = IN / "phi_fabric_AB"
OUT.mkdir(parents=True, exist_ok=True)

HOT_UTIL = 0.50
# separation thresholds aligned with prior polar_hotspot_struct
PHI_SEP = 5.0  # deg
FAB_SEP = 0.02


def mean(xs):
    return sum(xs) / len(xs) if xs else float("nan")


def median(xs):
    if not xs:
        return float("nan")
    s = sorted(xs)
    n = len(s)
    return s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])


def load(tag: str):
    path = IN / f"{tag}_polar_bonds_features.csv"
    rows = []
    with open(path, encoding="utf-8") as f:
        for r in csv.DictReader(f):
            cls = r["class"]
            util = float(r["util"])
            fn = float(r["fn"])
            phi = r["phi_from_y_deg"]
            fab = r["fabric_aniso"]
            phi_v = float(phi) if phi not in ("", "nan", "NA") else float("nan")
            fab_v = float(fab) if fab not in ("", "nan", "NA") else float("nan")
            is_ten = fn > 0
            is_hot = is_ten and util >= HOT_UTIL
            rows.append(
                {
                    "class": cls,
                    "bond": int(r["bond"]),
                    "util": util,
                    "fn": fn,
                    "phi": phi_v,
                    "fab": fab_v,
                    "ten": is_ten,
                    "hot": is_hot,
                }
            )
    return rows


def finite(xs, key):
    return [r[key] for r in xs if r[key] == r[key]]


def stats(xs, key):
    v = finite(xs, key)
    return {
        "n": len(v),
        "mean": mean(v),
        "med": median(v),
        "min": min(v) if v else float("nan"),
        "max": max(v) if v else float("nan"),
    }


def fmt(s):
    return f"n={s['n']} mean={s['mean']:.4g} med={s['med']:.4g} [{s['min']:.4g},{s['max']:.4g}]"


def delta(a, b):
    if a != a or b != b:
        return float("nan")
    return a - b


def main():
    A = load("A_s22")
    B = load("B_s19")

    def groups(rows):
        polar = rows  # csv already polar-only
        ten = [r for r in polar if r["ten"]]
        hot = [r for r in ten if r["hot"]]
        cold = [r for r in ten if not r["hot"]]
        comp = [r for r in polar if not r["ten"]]
        return polar, ten, hot, cold, comp

    Ap, At, Ah, Ac, Acomp = groups(A)
    Bp, Bt, Bh, Bc, Bcomp = groups(B)

    lines = []
    lines.append("=== polar phi & fabric: A=s22 vs B=s19 ===\n")
    lines.append("phi = angle from vertical (deg); fab = |Fyy-Fxx| local fabric aniso\n")
    lines.append(f"hot = polar tensile util>={HOT_UTIL}\n\n")

    # Layer 1: A hot vs A ten_nonhot
    lines.append("## L1 A internal: hot vs ten_nonhot\n")
    for key, name in (("phi", "phi"), ("fab", "fabric_aniso")):
        sh, sc = stats(Ah, key), stats(Ac, key)
        d = delta(sh["mean"], sc["mean"])
        lines.append(f"  {name}: hot {fmt(sh)}\n")
        lines.append(f"         cold {fmt(sc)}  delta(hot-cold)={d:.4g}\n")
    dphi_A = delta(stats(Ah, "phi")["mean"], stats(Ac, "phi")["mean"])
    dfab_A = delta(stats(Ah, "fab")["mean"], stats(Ac, "fab")["mean"])
    A_hot_more_vert = dphi_A == dphi_A and dphi_A < -PHI_SEP
    A_hot_more_fab = dfab_A == dfab_A and dfab_A > FAB_SEP
    lines.append(
        f"  signature: more_vertical={A_hot_more_vert} "
        f"more_aniso={A_hot_more_fab}\n\n"
    )

    # Layer 2: A polar tensile vs B polar tensile
    lines.append("## L2 A polar_ten vs B polar_ten\n")
    for key, name in (("phi", "phi"), ("fab", "fabric_aniso"), ("util", "util")):
        sa, sb = stats(At, key), stats(Bt, key)
        d = delta(sa["mean"], sb["mean"])
        lines.append(f"  {name}: A {fmt(sa)}\n")
        lines.append(f"         B {fmt(sb)}  delta(A-B)={d:.4g}\n")
    dphi_AB = delta(stats(At, "phi")["mean"], stats(Bt, "phi")["mean"])
    dfab_AB = delta(stats(At, "fab")["mean"], stats(Bt, "fab")["mean"])
    # same direction as hotspot signature: A ten more vertical & more aniso than B
    AB_same_as_hot = (dphi_AB == dphi_AB and dphi_AB < -PHI_SEP) and (
        dfab_AB == dfab_AB and dfab_AB > FAB_SEP
    )
    AB_phi_only = dphi_AB == dphi_AB and dphi_AB < -PHI_SEP
    AB_fab_only = dfab_AB == dfab_AB and dfab_AB > FAB_SEP
    lines.append(
        f"  A-ten vs B-ten aligns with hot signature (vert+aniso)? {AB_same_as_hot}\n"
        f"  phi_sep={AB_phi_only} fab_sep={AB_fab_only}\n\n"
    )

    # Layer 3: A polar_all vs B polar_all (incl compression) — background fabric field
    lines.append("## L3 A polar_all vs B polar_all (background field)\n")
    for key, name in (("phi", "phi"), ("fab", "fabric_aniso")):
        sa, sb = stats(Ap, key), stats(Bp, key)
        d = delta(sa["mean"], sb["mean"])
        lines.append(f"  {name}: A {fmt(sa)}\n")
        lines.append(f"         B {fmt(sb)}  delta(A-B)={d:.4g}\n")
    dphi_all = delta(stats(Ap, "phi")["mean"], stats(Bp, "phi")["mean"])
    dfab_all = delta(stats(Ap, "fab")["mean"], stats(Bp, "fab")["mean"])
    bg_phi = dphi_all == dphi_all and abs(dphi_all) >= PHI_SEP
    bg_fab = dfab_all == dfab_all and abs(dfab_all) >= FAB_SEP
    lines.append(f"  background field differs? phi={bg_phi} fab={bg_fab}\n\n")

    # Counts
    lines.append("## counts\n")
    lines.append(
        f"  A: N_polar={len(Ap)} ten={len(At)} hot={len(Ah)} nonhot={len(Ac)} "
        f"comp={len(Acomp)}\n"
    )
    lines.append(
        f"  B: N_polar={len(Bp)} ten={len(Bt)} hot={len(Bh)} nonhot={len(Bc)} "
        f"comp={len(Bcomp)}\n\n"
    )

    # Verdict: can directionality explain hotspot?
    # Require: (1) A-internal hot signature on phi/fab AND
    #          (2) A vs B tensile (or background) differs in the SAME sense
    explain = False
    reason = []
    if not (A_hot_more_vert or A_hot_more_fab):
        reason.append("A 内部 hot 无稳定 phi/fabric 签名")
    else:
        reason.append(
            f"A 内部: vert={A_hot_more_vert} aniso={A_hot_more_fab}"
        )
        # tensile layer alignment
        aligned = False
        if A_hot_more_vert and AB_phi_only:
            aligned = True
            reason.append("A 极带受拉相对 B 更竖直，与 hot 同向")
        if A_hot_more_fab and AB_fab_only:
            aligned = True
            reason.append("A 极带受拉相对 B 邻域更各向异性，与 hot 同向")
        # if tensile means similar but background differs in hot sense — weak
        if not aligned:
            if A_hot_more_vert and dphi_all == dphi_all and dphi_all < -PHI_SEP:
                aligned = True
                reason.append("背景极带场 A 更竖直（弱证据）")
            if A_hot_more_fab and dfab_all == dfab_all and dfab_all > FAB_SEP:
                aligned = True
                reason.append("背景极带场 A 更各向异性（弱证据）")
        # counter-evidence: A ten NOT more vertical/aniso than B
        if A_hot_more_vert and dphi_AB == dphi_AB and dphi_AB > PHI_SEP:
            reason.append("反证: A 受拉 phi 反而更大(更水平)于 B")
            aligned = False
        if A_hot_more_fab and dfab_AB == dfab_AB and dfab_AB < -FAB_SEP:
            reason.append("反证: A 受拉 fabric 反而弱于 B")
            aligned = False
        explain = aligned

    lines.append("## verdict\n")
    if explain:
        lines.append(
            "方向性差异可解释 hotspot：A/B 在 phi/fabric 上的差与 A 内部 hot 签名同向。\n"
        )
        lines.append("→ 可做最小单 seed 方向性反事实（见下）。\n")
    else:
        lines.append(
            "方向性差异不足以解释 hotspot：A/B 差与 hot 签名未稳定对齐，"
            "或差异主要在力状态而非方向场。\n"
        )
        lines.append("→ 保持现模型，不扩展实验树。\n")
    for r in reason:
        lines.append(f"  - {r}\n")

    # Counterfactual proposal only if explain
    lines.append("\n## counterfactual (conditional)\n")
    if explain:
        # minimal: single seed A, one directional intervention concept
        # Prefer softest: do NOT re-pack; e.g. report-only OR minimal local bias
        # User asked for proposal not implementation
        lines.append(
            "最小反事实（单 seed=A=s22，不重布球、不扫参）：\n"
            "在极带受拉候选键上，于断前固定步对局部 bond 刚度/力贡献做一次定向扰动：\n"
            "削弱近竖直键（或增强近水平键）的法向传力权重，使极带 fabric 向 B 的冷态靠拢；\n"
            "其余构型/加载不变。判据：若 hotspot util 峰值与首断是否仍落在极带显著下降，\n"
            "则方向性为必要因；否则方向性仅为伴随。\n"
            "只跑 1 次 A；不做 5-seed、不改 packing。\n"
        )
    else:
        lines.append("不适用（不提议反事实）。\n")

    text = "".join(lines)
    (OUT / "phi_fabric_AB_contrast.txt").write_text(text, encoding="utf-8")
    print(text)
    print(f"wrote: {OUT / 'phi_fabric_AB_contrast.txt'}")


if __name__ == "__main__":
    main()
