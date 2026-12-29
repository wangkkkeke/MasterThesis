#!/usr/bin/env python3
"""Decompose placed->relax displacement into normal(y)/tangential(x) for iface snaps."""
from __future__ import annotations

import csv
import math
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TIERS = {
    "Rbase": os.path.join(
        ROOT, "Result", "BR2_BPM_L3XBC_PUREDEM_Rbase_jamaudit_s20260819u", "report"
    ),
    "Rfine": os.path.join(
        ROOT, "Result", "BR2_BPM_L3XBC_PUREDEM_Rfine_jamaudit_s20260819u", "report"
    ),
}
# bins for |d|/R
BINS = [(0.0, 0.25), (0.25, 0.5), (0.5, 1.0), (1.0, 2.0), (2.0, float("inf"))]
BIN_LABELS = ["[0,0.25)", "[0.25,0.5)", "[0.5,1)", "[1,2)", "[2,inf)"]


def pct(xs, p):
    if not xs:
        return float("nan")
    s = sorted(xs)
    if len(s) == 1:
        return s[0]
    k = (len(s) - 1) * p
    i = int(math.floor(k))
    j = min(i + 1, len(s) - 1)
    w = k - i
    return s[i] * (1.0 - w) + s[j] * w


def stats(xs):
    return pct(xs, 0.5), pct(xs, 0.95), (max(xs) if xs else float("nan"))


def load_parts(path):
    rows = {}
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            i = int(r["id"])
            rows[i] = dict(
                x=float(r["x"]),
                y=float(r["y"]),
                R=float(r["R"]),
                region=r["region"],
            )
    return rows


def load_pairs(path):
    pairs = {}
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            a, b = int(r["idA"]), int(r["idB"])
            pt = r["pair_type"]
            key = (min(a, b), max(a, b), pt)
            pairs[key] = float(r["gap_rel"])
    return pairs


def bin_idx(v):
    for i, (lo, hi) in enumerate(BINS):
        if lo <= v < hi:
            return i
    return len(BINS) - 1


def fmt_bin_counts(counts):
    return "  ".join(f"{BIN_LABELS[i]}={counts[i]}" for i in range(len(BINS)))


def analyze(tag, report_dir):
    p0 = os.path.join(report_dir, "jam_snap_initial_placed_particles.csv")
    p1 = os.path.join(report_dir, "jam_snap_initial_relax_particles.csv")
    q0 = os.path.join(report_dir, "jam_snap_initial_placed_pairs.csv")
    q1 = os.path.join(report_dir, "jam_snap_initial_relax_pairs.csv")
    for p in (p0, p1, q0, q1):
        if not os.path.isfile(p):
            print(f"MISSING {tag}: {p}", file=sys.stderr)
            return None

    A, B = load_parts(p0), load_parts(p1)
    PA, PB = load_pairs(q0), load_pairs(q1)
    common = set(A) & set(B)

    # per-particle: tn = |dy|/R (normal), tt = |dx|/R (tangential)
    dnR, dtR = [], []
    by_band = {"CM": {"dn": [], "dt": []}, "MP": {"dn": [], "dt": []}}
    reclass = []  # (id, reg0, reg1, dnR, dtR)
    for i in common:
        R = A[i]["R"] if A[i]["R"] > 0 else B[i]["R"]
        dx = B[i]["x"] - A[i]["x"]
        dy = B[i]["y"] - A[i]["y"]
        nR = abs(dy) / R
        tR = abs(dx) / R
        dnR.append(nR)
        dtR.append(tR)
        # assign to CM/MP strip by placed |y| proximity (Rd=0.05 cuts 0.015, 0.04)
        yabs = abs(A[i]["y"])  # cy~0
        d_cm = abs(yabs - 0.30 * 0.05)
        d_mp = abs(yabs - 0.80 * 0.05)
        band = "CM" if d_cm <= d_mp else "MP"
        by_band[band]["dn"].append(nR)
        by_band[band]["dt"].append(tR)
        if A[i]["region"] != B[i]["region"]:
            reclass.append((i, A[i]["region"], B[i]["region"], nR, tR))

    print(f"=== {tag} ===")
    print(f"common iface particles N={len(common)}")
    for name, xs in ((" |dn|/R (=|dy|/R)", dnR), (" |dt|/R (=|dx|/R)", dtR)):
        m, p95, mx = stats(xs)
        print(f"  all{name}: median={m:.4f}  P95={p95:.4f}  max={mx:.4f}")
    for band in ("CM", "MP"):
        m_n, p_n, x_n = stats(by_band[band]["dn"])
        m_t, p_t, x_t = stats(by_band[band]["dt"])
        n = len(by_band[band]["dn"])
        print(
            f"  {band}-near N={n}: |dn|/R med/P95/max={m_n:.4f}/{p_n:.4f}/{x_n:.4f}  "
            f"|dt|/R med/P95/max={m_t:.4f}/{p_t:.4f}/{x_t:.4f}"
        )

    # reclass: normal vs tangential dominance
    n_re = len(reclass)
    n_dom = sum(1 for *_, nR, tR in reclass if nR >= tR)
    t_dom = n_re - n_dom
    print(
        f"  reclass={n_re}/{len(common)} ({100*n_re/len(common) if common else 0:.1f}%)  "
        f"among them |dn|>=|dt|: {n_dom}  |dt|>|dn|: {t_dom}"
    )
    # mid<->polar / core<->mid counts
    flips = {}
    for _, r0, r1, nR, tR in reclass:
        k = f"{r0}->{r1}"
        flips[k] = flips.get(k, 0) + 1
    if flips:
        print("  reclass types:", ", ".join(f"{k}={v}" for k, v in sorted(flips.items())))

    # lost / new pairs: endpoint mean |dx|/R, |dy|/R
    def pair_disp(keys, label):
        for pt in ("CM", "MP"):
            sub = [k for k in keys if k[2] == pt]
            bx = [0] * len(BINS)
            by = [0] * len(BINS)
            n_ok = 0
            n_rc = 0  # either endpoint reclassified
            n_n_dom = 0
            n_t_dom = 0
            for a, b, _ in sub:
                # need both endpoints in placed AND relax for displacement
                if a not in A or b not in A or a not in B or b not in B:
                    continue
                n_ok += 1
                Ra, Rb = A[a]["R"], A[b]["R"]
                dxa = abs(B[a]["x"] - A[a]["x"]) / Ra
                dya = abs(B[a]["y"] - A[a]["y"]) / Ra
                dxb = abs(B[b]["x"] - A[b]["x"]) / Rb
                dyb = abs(B[b]["y"] - A[b]["y"]) / Rb
                # use max endpoint (more conservative for "moved enough")
                mx, my = max(dxa, dxb), max(dya, dyb)
                bx[bin_idx(mx)] += 1
                by[bin_idx(my)] += 1
                if A[a]["region"] != B[a]["region"] or A[b]["region"] != B[b]["region"]:
                    n_rc += 1
                if my >= mx:
                    n_n_dom += 1
                else:
                    n_t_dom += 1
            print(
                f"  {label} {pt}: N={len(sub)} (disp-ok={n_ok})  "
                f"reclass_endpt={n_rc}  |dy|-dom={n_n_dom}  |dx|-dom={n_t_dom}"
            )
            print(f"    |dx|/R bins: {fmt_bin_counts(bx)}")
            print(f"    |dy|/R bins: {fmt_bin_counts(by)}")

    lost = set(PA) - set(PB)
    new = set(PB) - set(PA)
    pair_disp(lost, "lost")
    pair_disp(new, "new")

    # verdict helpers for Rfine focus
    return dict(
        tag=tag,
        n_common=len(common),
        dn_med=pct(dnR, 0.5),
        dt_med=pct(dtR, 0.5),
        dn_p95=pct(dnR, 0.95),
        dt_p95=pct(dtR, 0.95),
        n_reclass=n_re,
        re_n_dom=n_dom,
        re_t_dom=t_dom,
        flips=flips,
        lost_cm=len([k for k in lost if k[2] == "CM"]),
        lost_mp=len([k for k in lost if k[2] == "MP"]),
        new_cm=len([k for k in new if k[2] == "CM"]),
        new_mp=len([k for k in new if k[2] == "MP"]),
    )


def main():
    outs = []
    for tag, d in TIERS.items():
        outs.append(analyze(tag, d))
        print()
    rf = next((o for o in outs if o and o["tag"] == "Rfine"), None)
    if not rf:
        return
    print("=== Rfine 判定 ===")
    print(
        f"全体 |dn|/R med={rf['dn_med']:.4f} vs |dt|/R med={rf['dt_med']:.4f}; "
        f"P95 {rf['dn_p95']:.4f} vs {rf['dt_p95']:.4f}"
    )
    print(
        f"重分类 {rf['n_reclass']}/{rf['n_common']}: "
        f"法向主导 {rf['re_n_dom']} / 切向主导 {rf['re_t_dom']}"
    )
    if rf["flips"]:
        print("切面穿越类型:", ", ".join(f"{k}={v}" for k, v in sorted(rf["flips"].items())))
    # decision rule
    tang_stronger = rf["dt_med"] > rf["dn_med"] and rf["dt_p95"] >= rf["dn_p95"]
    reclass_normal = rf["re_n_dom"] >= rf["re_t_dom"] and rf["n_reclass"] > 0
    if tang_stronger and not (rf["n_reclass"] / max(rf["n_common"], 1) > 0.25 and reclass_normal):
        verdict = "切向重排为主（|dx| 更大；跨层重分类非主导）"
    elif reclass_normal and rf["n_reclass"] / max(rf["n_common"], 1) >= 0.10:
        verdict = "法向跨层重分类贡献显著（重分类中 |dy| 主导且占比不低）"
    else:
        verdict = "混合：切向重排推动 pair 周转，法向重分类并存"
    # refine with lost-pair reclass from printed logic — recompute quick
    print(f"结论: {verdict}")


if __name__ == "__main__":
    main()
