# -*- coding: utf-8 -*-
"""
生成 WP2-A：在 WP1 (D_trial_WP1_diag_orf20k_stop200k_ctype11.inp) 基础上，
保持网格/颗粒/MaterialParticle 不变，仅改 fem_left/fem_right 材料卡：
  E: 8.0e9 -> 2.15e9
  pn,ps: 200e9 -> 2.0e9
  K,G: 对齐 nu=0.25 的 2.15 GPa
  c,ft: -> 10e6（防角部假损伤）
orf=20000, *step 240000, ctype=11 沿用诊断甲板。
"""
from __future__ import annotations

import hashlib
import json
import os

PREP_DIR = os.path.dirname(os.path.abspath(__file__))
WP1_DIAG = os.path.join(PREP_DIR, "D_trial_WP1_diag_orf20k_stop200k_ctype11.inp")
WP2A_NAME = "D_trial_WP2A_E2p15G_wallpack_orf20k_stop240k_ctype11"
WP2A_INP = os.path.join(PREP_DIR, WP2A_NAME + ".inp")

with open(WP1_DIAG, "r", encoding="utf-8") as f:
    lines = [l.rstrip("\r\n") for l in f]

new_lines = list(lines)
modified_indices = []

for idx, l in enumerate(new_lines):
    s = l.strip().lower()
    if s in ("*material=fem_left", "*material=fem_right"):
        r1 = [t.strip() for t in new_lines[idx + 1].rstrip(",").split(",")]
        assert r1[0] == "11" and r1[2] in ("8e+09", "8e9", "2.15e+09")
        r1[2] = "2.15e+09"
        r1[4] = "2.0e+09"  # pn
        r1[5] = "2.0e+09"  # ps
        new_lines[idx + 1] = ",".join(r1) + ","

        r2 = [t.strip() for t in new_lines[idx + 2].rstrip(",").split(",")]
        assert r2[0] == "-10"
        r2[5] = "2.0e+09"
        r2[6] = "2.0e+09"
        new_lines[idx + 2] = ",".join(r2) + ","

        r3 = [t.strip() for t in new_lines[idx + 3].rstrip(",").split(",")]
        assert r3[0] == "13"
        r3[1] = "1.4333333e+09"  # K = E/(3*(1-2*nu)) = 2.15e9/1.5
        r3[2] = "8.6e+08"  # G = E/(2*(1+nu)) = 2.15e9/2.5
        r3[3] = "1.0e+07"  # c
        r3[6] = "1.0e+07"  # ft
        new_lines[idx + 3] = ",".join(r3) + ","
        modified_indices.extend([idx + 1, idx + 2, idx + 3])

assert len(modified_indices) == 6, f"Expected 6 modified lines, got {len(modified_indices)}"

# ensure stop240k / orf20k / ctype11
for idx, ln in enumerate(new_lines):
    s = ln.strip().lower()
    if s == "*outresultfilefrequency":
        new_lines[idx + 1] = "20000"
    elif s.startswith("*step "):
        new_lines[idx] = "*step 240000"
    elif s == "*calulationtype":
        new_lines[idx + 1] = "11"

diffs = []
for i in range(len(lines)):
    if lines[i] != new_lines[i]:
        diffs.append({"line_1based": i + 1, "wp1": lines[i], "wp2a": new_lines[i]})

header = [
    "// WP2-A: WP1 wallpack + fem_left/right E=2.15GPa, pn/ps=2.0e9, ft=10MPa; particles/mesh unchanged.",
    "// Quick check: orf=20000, *step 240000, ctype=11. Do NOT overwrite formal D / WP1 outs.",
]
out_text = "\n".join(header + new_lines) + "\n"
with open(WP2A_INP, "w", encoding="utf-8", newline="\n") as f:
    f.write(out_text)

sha = hashlib.sha256(open(WP2A_INP, "rb").read()).hexdigest()
res = {
    "wp2a_inp": WP2A_NAME + ".inp",
    "sha256": sha,
    "diff_line_count_vs_WP1_body": len(diffs),
    "diffs": diffs,
    "material_targets": {
        "E": "2.15e9",
        "pn_ps": "2.0e9",
        "K": "1.4333333e9",
        "G": "8.6e8",
        "ft_c": "1.0e7",
    },
    "controls": {"orf": 20000, "step": 240000, "ctype": 11},
    "dem_bonds_unchanged_expected": 19871,
    "fembonds_unchanged_expected": {
        "total": 992,
        "fem_left": 489,
        "fem_right": 453,
        "plate_top": 24,
        "plate_bot": 26,
    },
}
print(json.dumps(res, indent=2, ensure_ascii=False))
with open(os.path.join(PREP_DIR, "06_WP2A_单因素审计.json"), "w", encoding="utf-8") as f:
    json.dump(res, f, indent=2, ensure_ascii=False)
