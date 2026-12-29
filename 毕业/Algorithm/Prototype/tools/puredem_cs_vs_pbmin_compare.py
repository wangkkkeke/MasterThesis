#!/usr/bin/env python3
"""Compare CS PUREDEM vs PB-Min matched (read-only results)."""
from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CASES = {
    "A_CS": ROOT / "Result" / "BR2_BPM_L3XBC_PUREDEM",
    "B_PB": ROOT / "Result" / "BR2_BPM_L3XBC_PUREDEM_Rbase_pbmin_s20260819u",
}


def load_kv(path: Path):
    d = {}
    if not path.is_file():
        return d
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            d[r["key"]] = r["value"]
    return d


def first_break(path: Path):
    p = path / "monitor" / "ff_break_at_time.csv"
    if not p.is_file():
        return None
    with open(p, newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    return rows[0] if rows else None


def pdelta_slope(path: Path, n=20):
    """Early P-δ slope from force_displacement if present."""
    p = path / "curve" / "force_displacement.csv"
    if not p.is_file():
        return float("nan")
    rows = list(csv.DictReader(open(p, newline="", encoding="utf-8")))
    if len(rows) < 5:
        return float("nan")
    # find disp/force columns
    keys = rows[0].keys()
    dk = next((k for k in keys if "disp" in k.lower() or k.lower() == "u"), None)
    fk = next(
        (k for k in keys if "force" in k.lower() or "react" in k.lower() or k.lower() == "p"),
        None,
    )
    if not dk or not fk:
        return float("nan")
    xs, ys = [], []
    for r in rows[: max(n, 5)]:
        try:
            xs.append(abs(float(r[dk])))
            ys.append(abs(float(r[fk])))
        except Exception:
            continue
    if len(xs) < 3 or xs[-1] <= xs[0]:
        return float("nan")
    return (ys[-1] - ys[0]) / (xs[-1] - xs[0] + 1e-30)


def main():
    print("=== CS vs PB-Min first break ===")
    for name, d in CASES.items():
        br = first_break(d)
        field = load_kv(d / "report" / "puredem_field.csv")
        if not br:
            print(f"{name}: MISSING break ({d})")
            continue
        yf = float(br["y_over_Rd"])
        print(
            f"{name}: step={br['step']} bond={br['bond']} "
            f"|y|/Rd={yf:.4f} region={br['region']} "
            f"Fn={float(br['fn_break']):.2f} Fn/Ft={float(br['fn_over_ft']):.4f}"
        )
        if field:
            print(
                f"  field first_y/Rd={field.get('first_break_y_over_Rd','?')} "
                f"id={field.get('first_break_id','?')}"
            )
            if "pb_Mb_frac" in field:
                print(
                    f"  PB Fn/A={float(field['pb_Fn_over_A']):.4e} "
                    f"Mb_term={float(field['pb_Mb_term']):.4e} "
                    f"sigma={float(field['pb_sigma']):.4e} "
                    f"sig_c={float(field['pb_sig_c']):.4e} "
                    f"Mb_frac={float(field['pb_Mb_frac']):.3f} "
                    f"util={float(field['pb_util']):.3f}"
                )
        print(f"  early P-d slope ~ {pdelta_slope(d):.4e}")

    a = first_break(CASES["A_CS"])
    b = first_break(CASES["B_PB"])
    if a and b:
        ya, yb = abs(float(a["y_over_Rd"])), abs(float(b["y_over_Rd"]))
        print(
            f"\nDelta |y|/Rd (PB-CS) = {yb-ya:+.4f}  "
            f"(A={ya:.4f}, B={yb:.4f})"
        )
        if yb < 0.45 and ya >= 0.55:
            print("Verdict hint: PB moved first break toward center (H1 supported).")
        elif abs(yb - ya) < 0.15 and yb >= 0.55:
            print("Verdict hint: PB still polar/shoulder (H1 weakened; H2 favored).")
        else:
            print("Verdict hint: mixed / inspect Mb_frac and regions.")


if __name__ == "__main__":
    main()
