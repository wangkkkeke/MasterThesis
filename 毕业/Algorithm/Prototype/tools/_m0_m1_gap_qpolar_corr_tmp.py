# -*- coding: utf-8 -*-
"""
M0/M1 multi-seed: Δ_gap / Qpolar / Qouter vs first-break Y (read-only).
Uses first_break_pre snap + existing brk OUTs. No threshold redesign.
"""
from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.stdout.reconfigure(encoding="utf-8")

RD = 0.05
POLAR_Y = 0.80
OUTER_Y = 0.60
CORE_Y = 0.30
OUTER_BREAK = 0.60  # classification only, given by user
SEEDS = [20260819, 20260820, 20260821, 20260822, 20260823]


def pct(xs, p):
    if not xs:
        return float("nan")
    s = sorted(xs)
    k = (len(s) - 1) * p
    i = int(math.floor(k))
    j = min(i + 1, len(s) - 1)
    w = k - i
    return s[i] * (1.0 - w) + s[j] * w


def spearman(xs, ys):
    pairs = [(x, y) for x, y in zip(xs, ys) if x == x and y == y]
    n = len(pairs)
    if n < 3:
        return float("nan"), n
    xs = [p[0] for p in pairs]
    ys = [p[1] for p in pairs]

    def rank(a):
        order = sorted(range(n), key=lambda i: a[i])
        r = [0.0] * n
        i = 0
        while i < n:
            j = i
            while j + 1 < n and a[order[j + 1]] == a[order[i]]:
                j += 1
            avg = 0.5 * (i + j) + 1.0
            for k in range(i, j + 1):
                r[order[k]] = avg
            i = j + 1
        return r

    rx, ry = rank(xs), rank(ys)
    mx, my = sum(rx) / n, sum(ry) / n
    num = sum((rx[i] - mx) * (ry[i] - my) for i in range(n))
    denx = math.sqrt(sum((x - mx) ** 2 for x in rx))
    deny = math.sqrt(sum((y - my) ** 2 for y in ry))
    if denx < 1e-18 or deny < 1e-18:
        return float("nan"), n
    return num / (denx * deny), n


def pearson(xs, ys):
    pairs = [(x, y) for x, y in zip(xs, ys) if x == x and y == y]
    n = len(pairs)
    if n < 3:
        return float("nan"), n
    xs = [p[0] for p in pairs]
    ys = [p[1] for p in pairs]
    mx, my = sum(xs) / n, sum(ys) / n
    num = sum((xs[i] - mx) * (ys[i] - my) for i in range(n))
    denx = math.sqrt(sum((x - mx) ** 2 for x in xs))
    deny = math.sqrt(sum((y - my) ** 2 for y in ys))
    if denx < 1e-18 or deny < 1e-18:
        return float("nan"), n
    return num / (denx * deny), n


def quartiles(xs):
    xs = [x for x in xs if x == x]
    if not xs:
        return (float("nan"),) * 3
    return pct(xs, 0.25), pct(xs, 0.50), pct(xs, 0.75)


def load_pre_utils(base: Path):
    """All FF bonds at first_break_pre from ff_bond_snap.csv."""
    path = base / "monitor" / "ff_bond_snap.csv"
    if not path.exists():
        return []
    rows = []
    with open(path, encoding="utf-8", errors="replace") as f:
        for r in csv.DictReader(f):
            if r.get("tag") != "first_break_pre":
                continue
            yf = abs(float(r["y_over_Rd"]))
            util = float(r["fn_over_ft"])
            rows.append(dict(bid=int(float(r["bond"])), yf=yf, util=util))
    return rows


def load_Y(base: Path):
    pf = base / "report" / "puredem_field.csv"
    if not pf.exists():
        return float("nan"), -1, float("nan")
    d = {}
    with open(pf, encoding="utf-8", errors="replace") as f:
        for row in csv.reader(f):
            if len(row) >= 2 and row[0] != "key":
                d[row[0]] = row[1]
    y = abs(float(d["first_break_y_over_Rd"]))
    bid = int(float(d["first_break_id"]))
    x = float(d["first_break_x_over_Rd"])
    return y, bid, x


def metrics_one(tag: str, seed: int):
    base = ROOT / f"Result/BR2_BPM_L3XBC_PUREDEM_Rbase_band035_{tag}_brk_s{seed}u"
    out = {
        "tag": tag,
        "seed": seed,
        "ok": 0,
        "Y": float("nan"),
        "bid": -1,
        "delta_gap": float("nan"),
        "Qpolar": float("nan"),
        "Qouter": float("nan"),
        "U1": float("nan"),
        "U2": float("nan"),
        "n_polar": 0,
        "n_nonpolar": 0,
        "n_outer": 0,
        "n_core": 0,
        "outer_class": "",
        "note": "",
    }
    if not base.exists():
        out["note"] = "missing OUT"
        return out
    Y, bid, _ = load_Y(base)
    bonds = load_pre_utils(base)
    if Y != Y or not bonds:
        out["note"] = "missing field or snap"
        out["Y"] = Y
        return out

    utils = sorted((b["util"] for b in bonds), reverse=True)
    U1 = utils[0]
    U2 = utils[1] if len(utils) > 1 else float("nan")
    delta_gap = 1.0 - U2 / U1 if U1 > 0 and U2 == U2 else float("nan")

    polar = [b["util"] for b in bonds if b["yf"] >= POLAR_Y]
    nonpolar = [b["util"] for b in bonds if b["yf"] < POLAR_Y]
    outer = [b["util"] for b in bonds if b["yf"] >= OUTER_Y]
    core = [b["util"] for b in bonds if b["yf"] < CORE_Y]

    p95_polar = pct(polar, 0.95)
    p95_non = pct(nonpolar, 0.95)
    p95_outer = pct(outer, 0.95)
    p95_core = pct(core, 0.95)

    if not polar:
        Qpolar = float("nan")
        qpolar_note = "NA(no polar)"
    elif not nonpolar or p95_non != p95_non or p95_non <= 0:
        Qpolar = float("nan")
        qpolar_note = "NA(no nonpolar P95)"
    else:
        Qpolar = p95_polar / p95_non
        qpolar_note = ""

    if not outer or not core or p95_core != p95_core or p95_core <= 0:
        Qouter = float("nan")
        qouter_note = "NA(outer/core)"
    else:
        Qouter = p95_outer / p95_core
        qouter_note = ""

    out.update(
        {
            "ok": 1,
            "Y": Y,
            "bid": bid,
            "delta_gap": delta_gap,
            "Qpolar": Qpolar,
            "Qouter": Qouter,
            "U1": U1,
            "U2": U2,
            "n_polar": len(polar),
            "n_nonpolar": len(nonpolar),
            "n_outer": len(outer),
            "n_core": len(core),
            "outer_class": "outer" if Y >= OUTER_BREAK else "inner",
            "note": ";".join(x for x in (qpolar_note, qouter_note) if x),
            "p95_polar": p95_polar,
            "p95_nonpolar": p95_non,
            "p95_outer": p95_outer,
            "p95_core": p95_core,
        }
    )
    return out


def fmt(x, nd=4):
    if x != x:
        return "NA"
    return f"{x:.{nd}f}"


def print_table(rows, title):
    print(f"\n=== {title} ===")
    print(
        f"{'seed':>10} {'Y':>7} {'cls':>6} {'Δ_gap':>7} {'Qpolar':>7} {'Qouter':>7} "
        f"{'U1':>6} {'U2':>6} {'n_pol':>5} {'note'}"
    )
    for r in rows:
        if not r["ok"]:
            print(f"{r['seed']:>10} FAIL {r.get('note','')}")
            continue
        print(
            f"{r['seed']:>10} {r['Y']:7.3f} {r['outer_class']:>6} "
            f"{fmt(r['delta_gap'], 4):>7} {fmt(r['Qpolar'], 4):>7} {fmt(r['Qouter'], 4):>7} "
            f"{r['U1']:6.3f} {r['U2']:6.3f} {r['n_polar']:5d} {r.get('note','')}"
        )


def corr_block(rows, label):
    print(f"\n=== Spearman / Pearson  [{label}]  n_ok={sum(1 for r in rows if r['ok'])} ===")
    keys = [
        ("Y", "delta_gap", "Spearman(Y, Δ_gap)"),
        ("Y", "Qpolar", "Spearman(Y, Qpolar)"),
        ("Y", "Qouter", "Spearman(Y, Qouter)"),
        ("delta_gap", "Qpolar", "Spearman(Δ_gap, Qpolar)"),
    ]
    print(f"{'pair':28} {'Spearman':>10} {'n':>3} {'Pearson':>10}")
    for a, b, name in keys:
        xs = [r[a] for r in rows if r["ok"]]
        ys = [r[b] for r in rows if r["ok"]]
        rs, ns = spearman(xs, ys)
        rp, np_ = pearson(xs, ys)
        print(f"{name:28} {fmt(rs, 3):>10} {ns:3d} {fmt(rp, 3):>10}")


def class_compare(rows, label):
    print(f"\n=== outer(Y>=0.6) vs inner(Y<0.6)  [{label}] ===")
    out = [r for r in rows if r["ok"] and r["outer_class"] == "outer"]
    inn = [r for r in rows if r["ok"] and r["outer_class"] == "inner"]
    print(f"counts: outer={len(out)} inner={len(inn)}")
    print(f"{'metric':10} {'group':6} {'Q25':>8} {'Q50':>8} {'Q75':>8} {'n':>3}")
    for key, name in (
        ("delta_gap", "Δ_gap"),
        ("Qpolar", "Qpolar"),
        ("Qouter", "Qouter"),
        ("Y", "Y"),
    ):
        for grp, lab in ((out, "outer"), (inn, "inner")):
            xs = [r[key] for r in grp]
            q1, q2, q3 = quartiles(xs)
            n = sum(1 for x in xs if x == x)
            print(
                f"{name:10} {lab:6} {fmt(q1, 4):>8} {fmt(q2, 4):>8} {fmt(q3, 4):>8} {n:3d}"
            )


def predict_rank(rows_m0, rows_m1):
    """Which metric best associates with outer break — descriptive only."""
    print("\n=== Which metric best tracks outer first-break? (descriptive) ===")
    print("Rule of thumb (not causal): |Spearman(Y, metric)| larger & sign consistent.")
    print("Expected: Y↑ with Qpolar↑, Qouter↑; Y↑ with Δ_gap↓ (tighter race → more outer).")

    for label, rows in (("M0", rows_m0), ("M1", rows_m1)):
        print(f"\n{label}:")
        cands = []
        for key, expect_sign, name in (
            ("delta_gap", -1, "Δ_gap"),
            ("Qpolar", +1, "Qpolar"),
            ("Qouter", +1, "Qouter"),
        ):
            xs = [r["Y"] for r in rows if r["ok"]]
            ys = [r[key] for r in rows if r["ok"]]
            rs, n = spearman(xs, ys)
            if rs != rs:
                score = float("nan")
                aligned = "NA"
            else:
                score = abs(rs)
                aligned = "yes" if rs * expect_sign > 0 else "no/weak"
            cands.append((score if score == score else -1, name, rs, aligned, n))
            print(
                f"  {name:8} Spearman(Y,*)={fmt(rs, 3):>7}  "
                f"|r|={fmt(score, 3):>6}  sign_ok={aligned}  n={n}"
            )
        cands.sort(reverse=True)
        if cands and cands[0][0] >= 0:
            print(f"  -> strongest |Spearman| in {label}: {cands[0][1]}")
        else:
            print(f"  -> insufficient finite pairs in {label}")


def main():
    print("PACKING-EXTREME vs FIRST-BREAK Y | M0/M1 x 5 seed | read-only")
    print("G=Δ_gap=1-U2/U1; Qpolar=P95_polar/P95_nonpolar; Qouter=P95_outer/P95_core")
    print("polar |y|/Rd>=0.8; outer>=0.6; core<0.3; outer-break class Y>=0.6")
    print("n=5 per arm: Spearman primary; Pearson auxiliary; no p-value claims.\n")

    m0 = [metrics_one("m0", s) for s in SEEDS]
    m1 = [metrics_one("m1", s) for s in SEEDS]
    print_table(m0, "M0  (5 seeds)")
    print_table(m1, "M1  (5 seeds)")
    corr_block(m0, "M0")
    corr_block(m1, "M1")
    class_compare(m0, "M0")
    class_compare(m1, "M1")
    predict_rank(m0, m1)

    print("\n=== Verdict framing ===")
    print(
        "- Statistical association only (n=5/arm). Not causal proof; "
        "not significance testing."
    )
    print(
        "- If |Spearman(Y,Qpolar)| or |Spearman(Y,Δ_gap)| is large with expected sign, "
        "supports: after M1, outer breaks track realization extremes."
    )
    print(
        "- M0→M1 shift in Y / Qpolar / Δ_gap distributions is separate evidence "
        "of loading-layer fix vs residual extreme competition."
    )


if __name__ == "__main__":
    main()
