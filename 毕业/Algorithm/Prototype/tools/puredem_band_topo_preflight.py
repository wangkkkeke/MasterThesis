#!/usr/bin/env python3
"""
PUREDEM corridor-width TOPO preflight (read-only).
Gate: eta_B must actually expand max|x|/Rd and N_free before any loading screen.
"""
from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

CASES = [
    (0.25, "BR2_BPM_L3XBC_PUREDEM_Rbase_band025_topo_s20260819u"),
    (0.35, "BR2_BPM_L3XBC_PUREDEM_Rbase_band035_topo_s20260819u"),
    (0.50, "BR2_BPM_L3XBC_PUREDEM_Rbase_band050_topo_s20260819u"),
    (0.75, "BR2_BPM_L3XBC_PUREDEM_Rbase_band075_topo_s20260819u"),
]


def load_topo(path: Path):
    with open(path, newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    return rows[0] if rows else None


def main():
    print("=== Corridor width TOPO preflight ===\n")
    print(
        f"{'eta_B':>6} {'max|x|/Rd':>10} {'N_free':>7} {'CM':>5} {'MP':>5} "
        f"{'target':>8} {'dx':>8}  gate"
    )
    rows = []
    all_ok = True
    for eta, dirname in CASES:
        p = ROOT / "Result" / dirname / "report" / "puredem_band_topo.csv"
        if not p.is_file():
            print(f"{eta:6.2f}  MISSING {dirname}")
            all_ok = False
            continue
        r = load_topo(p)
        mx = float(r["max_abs_x_over_Rd"])
        nf = int(float(r["N_free"]))
        cm = int(float(r["CM"]))
        mp = int(float(r["MP"]))
        dx = abs(mx - eta)
        # allow ~one mean-R margin (~0.04 Rd) plus 0.02
        ok = dx <= 0.06 and mx >= 0.90 * eta
        rows.append((eta, mx, nf, cm, mp, ok))
        print(
            f"{eta:6.2f} {mx:10.4f} {nf:7d} {cm:5d} {mp:5d} "
            f"{eta:8.2f} {dx:8.4f}  {'PASS' if ok else 'FAIL'}"
        )

    if len(rows) >= 2:
        print("\n=== Monotonic check (N_free, max|x|) ===")
        mono_x = all(rows[i][1] < rows[i + 1][1] for i in range(len(rows) - 1))
        mono_n = all(rows[i][2] < rows[i + 1][2] for i in range(len(rows) - 1))
        print(f"  max|x|/Rd strictly increases: {mono_x}")
        print(f"  N_free strictly increases:     {mono_n}")
        if not (mono_x and mono_n):
            all_ok = False
        # CM/MP should change (not identical to baseline)
        same_cm = all(rows[i][3] == rows[0][3] for i in range(1, len(rows)))
        same_mp = all(rows[i][4] == rows[0][4] for i in range(1, len(rows)))
        print(f"  CM differs from eta0.25: {not same_cm}")
        print(f"  MP differs from eta0.25: {not same_mp}")
        if same_cm and same_mp:
            all_ok = False

    print("\n=== Verdict ===")
    if all_ok and len(rows) == len(CASES):
        print("  PASS: DEM domain tracks eta_B — OK to run force-flow loading screen.")
    else:
        print("  FAIL: do not run loading screen until band_reclass expands FREE domain.")


if __name__ == "__main__":
    main()
