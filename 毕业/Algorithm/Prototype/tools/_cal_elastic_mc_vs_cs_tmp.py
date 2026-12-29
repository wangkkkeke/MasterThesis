#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Summarize MC-Bond elastic regression vs frozen CS kn*/rk*."""
from __future__ import annotations

import csv
import glob
import os
import statistics
import sys

ROOT = os.path.join(os.path.dirname(__file__), "..", "Result")
CS_GLOB = os.path.join(ROOT, "BR2_BPM_CAL_elastic_ucs_Rbase_ks_kn4.300e+08_rk0.300_s*/E_nu_fit.csv")
MC_GLOB = os.path.join(ROOT, "BR2_BPM_CAL_elastic_ucs_Rbase_ks_mc_kn4.300e+08_rk0.300_s*/E_nu_fit.csv")


def load(globpat: str):
    rows = []
    for p in sorted(glob.glob(globpat)):
        with open(p, newline="", encoding="utf-8") as f:
            for r in csv.DictReader(f):
                r["_path"] = p
                rows.append(r)
    return rows


def stats(rows, key):
    xs = [float(r[key]) for r in rows]
    mean = sum(xs) / len(xs)
    cv = (statistics.pstdev(xs) / mean) if mean else float("nan")
    return mean, cv, xs


def main() -> int:
    cs, mc = load(CS_GLOB), load(MC_GLOB)
    print("CS elastic freeze dirs:", len(cs), "MC elastic dirs:", len(mc))
    if not mc:
        print("No MC elastic results yet:", MC_GLOB)
        return 1
    for label, rows in (("CS", cs), ("MC", mc)):
        if not rows:
            print(f"{label}: MISSING")
            continue
        Em, Ecv, _ = stats(rows, "E_model")
        nm, ncv, _ = stats(rows, "nu_model")
        Rm, _, _ = stats(rows, "R2")
        print(
            f"{label}: E_mean={Em/1e9:.3f} GPa (CV={Ecv:.3f})  "
            f"nu_mean={nm:.4f} (CV={ncv:.3f})  R2_mean={Rm:.4f}  n={len(rows)}"
        )
    if cs and mc:
        Em_cs, _, _ = stats(cs, "E_model")
        Em_mc, _, _ = stats(mc, "E_model")
        nm_cs, _, _ = stats(cs, "nu_model")
        nm_mc, _, _ = stats(mc, "nu_model")
        print(
            f"delta E={(Em_mc-Em_cs)/Em_cs*100:.3f}%  "
            f"delta nu={nm_mc-nm_cs:+.5f}  "
            f"(expect ~0 if MC fracture does not alter elastic)"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
