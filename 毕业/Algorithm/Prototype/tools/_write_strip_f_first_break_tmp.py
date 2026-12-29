#!/usr/bin/env python3
# Write Strip_F report/first_break.csv from existing bond_break+VTK (no re-run).
from pathlib import Path
import csv
import importlib.util

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location(
    "gate", ROOT / "tools/_peer_mech_repro_gate_tmp.py"
)
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)
# force VTK path: temporary rename if bad csv exists
fb = m.locate_first_break()
assert fb and "x" in fb, fb
p = ROOT / "Result/BR2_Strip_F/report/first_break.csv"
with open(p, "w", encoding="utf-8", newline="") as f:
    w = csv.writer(f)
    w.writerow(
        ["bond_id", "step", "bond_type", "type_name", "x", "y", "y_over_Rd", "zone"]
    )
    w.writerow(
        [
            fb["bond_id"],
            fb["step"],
            fb["bond_type"],
            fb["type_name"],
            f"{fb['x']:.8e}",
            f"{fb['y']:.8e}",
            f"{fb['y_over_Rd']:.8e}",
            fb["zone"],
        ]
    )
print("wrote", p, fb)
