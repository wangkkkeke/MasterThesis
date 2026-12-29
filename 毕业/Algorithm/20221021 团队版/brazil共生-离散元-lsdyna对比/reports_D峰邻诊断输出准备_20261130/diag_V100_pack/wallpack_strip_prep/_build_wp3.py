# -*- coding: utf-8 -*-
"""
基于 WP2-B (D_trial_WP2B_xin16_E2p15G_wallpack_orf20k_stop240k_ctype11.inp)
生成 WP3 两组严格单因素对照算例（均为 orf=20000, *step 240000, ctype=11）：

1. WP3-A: 单因素提颗粒粘结强度 +15% (sig_t: 2.55e6 -> 2.9325e6, sig_c: 7.65e6 -> 8.7975e6, 保持 1:3)
   其余网格、颗粒、FEM 两翼 (E=2.15GPa) 及控制卡与 WP2-B 完全一致。
2. WP3-B: 单因素提两翼 FEM 模量 E: 2.15GPa -> 4.0GPa (K=2.6666667e9, G=1.6e9, pn/ps=4.0e9, ft/c=10e6)
   其余网格、颗粒、颗粒材料 (sig_t=2.55e6) 及控制卡与 WP2-B 完全一致。
"""
from __future__ import annotations

import hashlib
import json
import os

PREP_DIR = os.path.dirname(os.path.abspath(__file__))
WP2B_INP = os.path.join(
    PREP_DIR, "D_trial_WP2B_xin16_E2p15G_wallpack_orf20k_stop240k_ctype11.inp"
)

WP3A_NAME = "D_trial_WP3A_xin16_E2p15G_sigt2p9325_orf20k_stop240k_ctype11"
WP3B_NAME = "D_trial_WP3B_xin16_E4p0G_sigt2p55_orf20k_stop240k_ctype11"

with open(WP2B_INP, "r", encoding="utf-8") as f:
    src_lines = [l.rstrip("\r\n") for l in f]


def write_and_audit(name: str, header_comment: str, new_lines: list[str]) -> dict:
    diffs = []
    assert len(new_lines) == len(src_lines), "Line count mismatch"
    for i, (a, b) in enumerate(zip(src_lines, new_lines)):
        if a != b:
            diffs.append({"line_1based": i + 1, "wp2b": a, "new": b})

    # 将首行注释替换为本算例说明（保持总行数一致，便于行号逐一核对）
    out_lines = list(new_lines)
    out_lines[0] = header_comment
    out_path = os.path.join(PREP_DIR, name + ".inp")
    with open(out_path, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(out_lines) + "\n")

    sha = hashlib.sha256(open(out_path, "rb").read()).hexdigest()
    return {
        "inp": name + ".inp",
        "sha256": sha,
        "total_lines": len(out_lines),
        "body_diff_count_vs_WP2B": len(diffs),
        "body_diffs": diffs,
    }


# ---------- Build WP3-A: sig_t +15% (2.55e6 -> 2.9325e6, sig_c 7.65e6 -> 8.7975e6) ----------
wp3a_lines = list(src_lines)
mp_found = 0
for idx, l in enumerate(wp3a_lines):
    if l.strip().lower() == "*materialparticle":
        toks = [t.strip() for t in wp3a_lines[idx + 1].rstrip(",").split(",")]
        assert toks[11] == "2.55e+06", f"Unexpected sig_t: {toks[11]}"
        assert toks[13] == "7.65e+06", f"Unexpected sig_c: {toks[13]}"
        toks[11] = "2.9325e+06"
        toks[13] = "8.7975e+06"
        wp3a_lines[idx + 1] = ",".join(toks) + ","
        mp_found += 1
assert mp_found == 1, f"Expected 1 *MaterialParticle, found {mp_found}"

audit_3a = write_and_audit(
    WP3A_NAME,
    "// WP3-A: based on WP2-B (xin=±16.0mm, E=2.15GPa); ONLY particle sig_t +15% (2.55->2.9325 MPa, sig_c 7.65->8.7975 MPa).",
    wp3a_lines,
)
assert audit_3a["body_diff_count_vs_WP2B"] == 1

# ---------- Build WP3-B: fem_left/fem_right E: 2.15GPa -> 4.0GPa ----------
wp3b_lines = list(src_lines)
wing_mod = 0
for idx, l in enumerate(wp3b_lines):
    if l.strip().lower() in ("*material=fem_left", "*material=fem_right"):
        r1 = [t.strip() for t in wp3b_lines[idx + 1].rstrip(",").split(",")]
        assert r1[0] == "11" and r1[2] == "2.15e+09"
        r1[2] = "4.0e+09"
        r1[4] = "4.0e+09"
        r1[5] = "4.0e+09"
        wp3b_lines[idx + 1] = ",".join(r1) + ","

        r2 = [t.strip() for t in wp3b_lines[idx + 2].rstrip(",").split(",")]
        assert r2[0] == "-10"
        r2[5] = "4.0e+09"
        r2[6] = "4.0e+09"
        wp3b_lines[idx + 2] = ",".join(r2) + ","

        r3 = [t.strip() for t in wp3b_lines[idx + 3].rstrip(",").split(",")]
        assert r3[0] == "13"
        r3[1] = "2.6666667e+09"  # K = 4.0e9 / (3*(1-2*0.25)) = 4.0e9 / 1.5
        r3[2] = "1.6e+09"        # G = 4.0e9 / (2*(1+0.25))   = 4.0e9 / 2.5
        # c, ft 保持 1.0e+07 不变
        wp3b_lines[idx + 3] = ",".join(r3) + ","
        wing_mod += 3
assert wing_mod == 6, f"Expected 6 modified wing lines, got {wing_mod}"

audit_3b = write_and_audit(
    WP3B_NAME,
    "// WP3-B: based on WP2-B (xin=±16.0mm, sig_t=2.55MPa); ONLY fem_left/right E 2.15->4.0 GPa (K=2.6666667e9, G=1.6e9, pn/ps=4.0e9).",
    wp3b_lines,
)
assert audit_3b["body_diff_count_vs_WP2B"] == 6

summary = {
    "base_inp": os.path.basename(WP2B_INP),
    "base_sha256": hashlib.sha256(open(WP2B_INP, "rb").read()).hexdigest(),
    "WP3A": audit_3a,
    "WP3B": audit_3b,
    "controls": {"orf": 20000, "step": 240000, "ctype": 11},
}

audit_path = os.path.join(PREP_DIR, "10_WP3A_WP3B_单因素审计.json")
with open(audit_path, "w", encoding="utf-8") as f:
    json.dump(summary, f, indent=2, ensure_ascii=False)

print(json.dumps(summary, indent=2, ensure_ascii=False))
