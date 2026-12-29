#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Force-Path Audit on sealed Exp-A (frozen model).
Classify each seed:
  A = center tensile mechanism NOT established
  B = center tension established, but discrete bond race wrong
  AMBIG = insufficient evidence
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.stdout.reconfigure(encoding="utf-8")

SEEDS = [20260819, 20260820, 20260821, 20260822, 20260823]
TAG = "Rbase_fulldisk_m1_L2mech_load_brk"
FT = 184.4
CORE_Y, POLAR_Y = 0.30, 0.80


def zone(y: float) -> str:
    ya = abs(y)
    if ya >= POLAR_Y:
        return "polar"
    if ya < CORE_Y:
        return "core"
    return "mid"


def scenario(y: float) -> str:
    ya = abs(y)
    if ya < CORE_Y:
        return "I"
    if ya >= POLAR_Y:
        return "II"
    return "II-mid"


def read_field(base: Path) -> dict:
    d = {}
    p = base / "report/puredem_field.csv"
    if not p.exists():
        return d
    with open(p, encoding="utf-8", errors="replace") as f:
        for row in csv.reader(f):
            if len(row) >= 2 and row[0] != "key":
                d[row[0]] = row[1]
    return d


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


def ff_at(base: Path, step: int) -> dict | None:
    p = base / "monitor/ff_overload_summary.csv"
    if not p.exists():
        return None
    best = None
    with open(p, encoding="utf-8", errors="replace") as f:
        for r in csv.DictReader(f):
            if int(r["step"]) <= step:
                best = r
            if int(r["step"]) >= step:
                break
    return best


def l2_when_cp_gt1(base: Path) -> dict | None:
    """First sample with core/polar ratio > 1 and sigma_t_center > 0."""
    p = base / "monitor/l2mech_center.csv"
    if not p.exists():
        return None
    with open(p, encoding="utf-8", errors="replace") as f:
        for r in csv.DictReader(f):
            try:
                cp = float(r["sigma_t_core_over_polar"])
                sc = float(r["sigma_t_center"])
            except (KeyError, ValueError):
                continue
            if sc > 0 and cp > 1.0:
                return r
    return None


def classify(Y, cp, sigC, fnC, fnP, max_fn, core_r, polar_r) -> tuple[str, str]:
    """Return (class, reason)."""
    z = zone(Y)
    # util proxies
    uC = fnC / FT
    uP = fnP / FT
    uMax = max_fn / FT

    center_field_ok = (sigC > 0) and (cp >= 1.0)
    # soft: also allow field meanFn C/P from field if l2 missing — already have cp

    if not center_field_ok:
        # center never dominates polar tension
        return (
            "A",
            f"center field weak: C/P={cp:.3f}<1 or sigC={sigC:.3e}; "
            f"break in {z} (Scenario {scenario(Y)})",
        )

    # center field established (C/P>=1)
    if z == "core":
        return ("OK", "center field + core first-break (not our failure mode)")

    # field yes, break not core
    if uC < 0.85 and uMax >= 0.99:
        return (
            "B",
            f"center field ON (C/P={cp:.3f}) but core util={uC:.3f}<0.85 "
            f"while global util→1 in {z}; discrete race not won by core",
        )
    if uC >= 0.85 and z != "core":
        return (
            "B",
            f"center field ON and core util high ({uC:.3f}) but first-break "
            f"still {z} |Y|/Rd={Y:.3f} — ranking/topology picks non-core",
        )
    return (
        "AMBIG",
        f"C/P={cp:.3f} field on; break {z}; uC={uC:.3f} uP={uP:.3f} "
        f"core_r={core_r:.3f} polar_r={polar_r:.3f}",
    )


def main() -> int:
    print("=== Force-Path Audit | frozen Exp-A (band035) ===")
    print("A = center tensile mechanism NOT established")
    print("B = center field established, discrete Bond race wrong")
    print("OK = center field + core break\n")

    print(
        f"{'seed':>8} {'|Y|':>6} {'Sc':>6} {'C/P':>7} {'sigC':>9} "
        f"{'uC':>6} {'uP':>6} {'uMax':>6} {'cls':>5}  reason"
    )

    counts = {"A": 0, "B": 0, "OK": 0, "AMBIG": 0}
    for seed in SEEDS:
        base = ROOT / f"Result/BR2_BPM_L3XBC_PUREDEM_{TAG}_s{seed}u"
        d = read_field(base)
        L = l2_prebreak(base)
        if not d or not L:
            print(f"{seed:>8} MISSING")
            continue
        Y = abs(float(d["first_break_y_over_Rd"]))
        step = int(float(d["step"]))
        ff = ff_at(base, step)
        cp = float(L["sigma_t_core_over_polar"])
        sigC = float(L["sigma_t_center"])
        fnC = float(L["fn_core_max"])
        fnP = float(L["fn_polar_max"])
        max_fn = float(ff["max_fn"]) if ff else float("nan")
        core_r = float(ff["core_max_ratio"]) if ff else float("nan")
        polar_r = float(ff["polar_max_ratio"]) if ff else float("nan")
        cls, reason = classify(Y, cp, sigC, fnC, fnP, max_fn, core_r, polar_r)
        counts[cls] = counts.get(cls, 0) + 1
        print(
            f"{seed:8d} {Y:6.3f} {scenario(Y):>6} {cp:7.3f} {sigC:9.2e} "
            f"{fnC/FT:6.3f} {fnP/FT:6.3f} {max_fn/FT:6.3f} {cls:>5}  {reason}"
        )

        # timing: when C/P>1 vs break
        t_cp = l2_when_cp_gt1(base)
        if t_cp:
            print(
                f"         C/P>1 first @ step={t_cp['step']} "
                f"P={float(t_cp['P']):.3e} | break step={step} "
                f"P={float(L['P']):.3e}"
            )
        else:
            print("         C/P never >1 before break")

    print("\n=== counts ===")
    for k in ("A", "B", "OK", "AMBIG"):
        print(f"  {k}: {counts.get(k, 0)}/5")

    print("\n=== verdict rule (frozen) ===")
    print("If majority A → fix force path into center (plate/contact/packing).")
    print("If majority B → center Brazilian field exists; fix Bond network race")
    print("  (topology / stiffness path / local overload), not just plate width.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
