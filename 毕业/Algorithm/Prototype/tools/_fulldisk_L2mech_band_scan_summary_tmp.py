#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Exp-C Band scan summary: plate_x/Rd vs first-break location (Exp-A sealed)."""
from __future__ import annotations

import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.stdout.reconfigure(encoding="utf-8")

SEEDS = [20260819, 20260820, 20260821, 20260822, 20260823]
# (eta label, plate_x/Rd, result tag) — band035 = sealed Exp-A
BANDS = [
    ("010", 0.10, "Rbase_fulldisk_m1_L2mech_band010_brk"),
    ("015", 0.15, "Rbase_fulldisk_m1_L2mech_band015_brk"),
    ("018", 0.18, "Rbase_fulldisk_m1_L2mech_band018_brk"),
    ("020", 0.20, "Rbase_fulldisk_m1_L2mech_band020_brk"),
    ("025", 0.25, "Rbase_fulldisk_m1_L2mech_band025_brk"),
    ("035", 0.35, "Rbase_fulldisk_m1_L2mech_load_brk"),  # Exp-A sealed
]
POLAR_Y, CORE_Y = 0.80, 0.30


def scenario(y: float) -> str:
    if y < CORE_Y:
        return "I"
    if y >= POLAR_Y:
        return "II"
    return "II-mid"


def zone(y: float) -> str:
    if y >= POLAR_Y:
        return "polar"
    if y < CORE_Y:
        return "core"
    return "mid"


def read_field(base: Path) -> dict:
    d: dict[str, str] = {}
    p = base / "report/puredem_field.csv"
    if not p.exists():
        return d
    with open(p, encoding="utf-8", errors="replace") as f:
        for row in csv.reader(f):
            if len(row) >= 2 and row[0] != "key":
                d[row[0]] = row[1]
    return d


def l2_prebreak(base: Path) -> dict:
    p = base / "monitor/l2mech_center.csv"
    out: dict[str, float] = {}
    if not p.exists():
        return out
    pre = None
    with open(p, encoding="utf-8", errors="replace") as f:
        for r in csv.DictReader(f):
            if int(float(r.get("n_broken", "0"))) == 0:
                pre = r
            else:
                break
    if not pre:
        return out
    for k in (
        "P",
        "sigma_t_center",
        "sigma_t_core_over_polar",
        "fn_core_max",
        "fn_polar_max",
        "KE_over_IE",
    ):
        try:
            out[k] = float(pre[k])
        except (KeyError, ValueError):
            out[k] = float("nan")
    return out


def case_class(base: Path, d: dict) -> str:
    """broke | no_break (contact/loading insufficient) | missing."""
    if not base.exists():
        return "missing"
    if d and "first_break_id" in d and int(float(d["first_break_id"])) >= 0:
        return "broke"
    # OUT exists but no first_break field → treat as no-break if run finished
    led = base / "monitor/ff_overload_summary.csv"
    if led.exists():
        return "no_break"
    return "missing"


def main() -> int:
    print("Exp-C Band scan | BAND_HALF frozen 0.35Rd | plate_x/Rd varies")
    print("Exp-A sealed as band035; no-break ≠ missing |Y|/Rd\n")
    print(
        f"{'eta':>5} {'seed':>8} {'class':>10} {'bid':>5} {'|Y|/Rd':>8} {'Sc':>6} "
        f"{'P':>10} {'C/P':>8} {'fnC':>8} {'fnP':>8} {'KE/IE':>9}"
    )
    by_eta: dict[float, list] = {}
    for label, eta, tag in BANDS:
        for seed in SEEDS:
            base = ROOT / f"Result/BR2_BPM_L3XBC_PUREDEM_{tag}_s{seed}u"
            d = read_field(base)
            cls = case_class(base, d)
            L = l2_prebreak(base)
            if cls == "missing":
                print(f"{eta:5.2f} {seed:>8} {'MISSING':>10}")
                by_eta.setdefault(eta, []).append((eta, seed, cls, None))
                continue
            if cls == "no_break":
                print(
                    f"{eta:5.2f} {seed:8d} {'no-break':>10} {'—':>5} {'—':>8} {'—':>6} "
                    f"{L.get('P', float('nan')):10.3e} "
                    f"{L.get('sigma_t_core_over_polar', float('nan')):8.3f} "
                    f"{L.get('fn_core_max', float('nan')):8.2f} "
                    f"{L.get('fn_polar_max', float('nan')):8.2f} "
                    f"{L.get('KE_over_IE', float('nan')):9.3e}"
                )
                print(
                    f"         note: Contact/Loading insufficient → no-break "
                    f"(NOT missing |Y|/Rd)"
                )
                by_eta.setdefault(eta, []).append((eta, seed, cls, None))
                continue
            Y = abs(float(d.get("first_break_y_over_Rd", "nan")))
            bid = int(float(d.get("first_break_id", "-1")))
            sc = scenario(Y)
            row = (
                eta,
                seed,
                cls,
                Y,
                sc,
                L.get("P", float("nan")),
                L.get("sigma_t_core_over_polar", float("nan")),
                L.get("fn_core_max", float("nan")),
                L.get("fn_polar_max", float("nan")),
                L.get("KE_over_IE", float("nan")),
                bid,
            )
            by_eta.setdefault(eta, []).append(row)
            print(
                f"{eta:5.2f} {seed:8d} {'broke':>10} {bid:5d} {Y:8.3f} {sc:>6} "
                f"{row[5]:10.3e} {row[6]:8.3f} {row[7]:8.2f} {row[8]:8.2f} "
                f"{row[9]:9.3e}"
            )

    print("\n=== verdict table (broke-only means; no-break separate) ===")
    print(
        f"{'eta':>5} {'broke':>5} {'noBrk':>5} {'mean|Y|':>8} "
        f"{'ScI':>4} {'mid':>4} {'polar':>5} {'class':>28}"
    )
    for eta, rows in sorted(by_eta.items()):
        broke = [r for r in rows if len(r) > 3 and r[2] == "broke"]
        n_nb = sum(1 for r in rows if len(r) > 2 and r[2] == "no_break")
        n_miss = sum(1 for r in rows if len(r) > 2 and r[2] == "missing")
        if not broke and n_nb:
            label = "Contact/Loading insufficient"
            print(
                f"{eta:5.2f} {0:5d} {n_nb:5d} {'—':>8} "
                f"{'—':>4} {'—':>4} {'—':>5} {label:>28}"
            )
            continue
        if not broke:
            print(
                f"{eta:5.2f} {0:5d} {n_nb:5d} {'n/a':>8} "
                f"(missing={n_miss})"
            )
            continue
        Ys = [r[3] for r in broke]
        print(
            f"{eta:5.2f} {len(broke):5d} {n_nb:5d} {sum(Ys)/len(Ys):8.3f} "
            f"{sum(1 for r in broke if r[4]=='I'):4d} "
            f"{sum(1 for r in broke if zone(r[3])=='mid'):4d} "
            f"{sum(1 for r in broke if zone(r[3])=='polar'):5d} "
            f"{'spatial (broke only)':>28}"
        )

    if 0.35 in by_eta:
        y35 = [r[3] for r in by_eta[0.35] if len(r) > 3 and r[2] == "broke"]
        if y35:
            m35 = sum(y35) / len(y35)
            print(f"\nDelta mean|Y| vs band035 (broke cases only):")
            for eta, rows in sorted(by_eta.items()):
                if eta == 0.35:
                    continue
                broke = [r for r in rows if len(r) > 3 and r[2] == "broke"]
                n_nb = sum(1 for r in rows if len(r) > 2 and r[2] == "no_break")
                if not broke:
                    print(f"  eta={eta:.2f}: no-break x{n_nb} (boundary, not delta)")
                    continue
                m = sum(r[3] for r in broke) / len(broke)
                print(f"  eta={eta:.2f}: {m - m35:+.3f}  (neg = closer to center)")
    print(
        "\nJudge: look for monotonic spatial migration 0.35→narrower; "
        "0.10 no-break is lower-bound candidate only."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
