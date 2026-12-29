#!/usr/bin/env python3
"""TOPO preflight for ellipse patch V1 (read-only)."""
from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RD = 0.05
AX = 0.50
AY = 0.75
DIRNAME = "BR2_BPM_L3XBC_PUREDEM_patch_v1_s20260819u"


def main():
    p = ROOT / "Result" / DIRNAME / "report" / "puredem_band_topo.csv"
    if not p.is_file():
        print(f"MISSING {p}")
        return
    with open(p, newline="", encoding="utf-8") as f:
        r = list(csv.DictReader(f))[0]
    kind = r.get("patch_kind", "?")
    mx = float(r["max_abs_x_over_Rd"])
    my = float(r["max_abs_y_over_Rd"])
    nf = int(float(r["N_free"]))
    lat = int(float(r.get("lat_core_ff", 0)))
    ncf = int(float(r.get("n_core_ff", 0)))
    aniso = float(r.get("aniso_core", 0))
    print("=== Patch V1 TOPO preflight ===")
    print(f"  kind={kind} N_free={nf} max|x|/Rd={mx:.3f} max|y|/Rd={my:.3f}")
    print(f"  lat_core_ff={lat}/{ncf} aniso_core={aniso:.3f}")
    ok_x = mx >= 0.85 * AX and mx <= AX + 0.08
    ok_y = my >= 0.85 * AY and my <= AY + 0.08
    ok_nf = nf >= 200
    ok_kind = kind == "ellipse"
    print(f"  gate |x|~{AX}: {'PASS' if ok_x else 'FAIL'}")
    print(f"  gate |y|~{AY}: {'PASS' if ok_y else 'FAIL'}")
    print(f"  gate N_free>=200: {'PASS' if ok_nf else 'FAIL'}")
    print(f"  gate kind=ellipse: {'PASS' if ok_kind else 'FAIL'}")
    if ok_x and ok_y and ok_nf and ok_kind:
        print("  VERDICT: PASS — OK to run FIELD_AUDIT")
    else:
        print("  VERDICT: FAIL — do not run loading")


if __name__ == "__main__":
    main()
