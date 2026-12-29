# -*- coding: utf-8 -*-
"""D2 spatial stats + sig_t=2.805e6 single-factor INP prep (no run)."""
from __future__ import annotations

import csv
import hashlib
import json
import re
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
D2 = ROOT / "out-D_diag_D2_peak_orf2k_step140k_ctype11"
FORMAL_INP = Path(
    r"D:\WK\毕业\Algorithm\20221021 团队版\brazil共生-离散元-lsdyna对比\共生\D_d50pack_symbiotic_v2p2_ctype11.inp"
)
OUT_DIR = ROOT / "sigt_2p805e6_prep"
OUT_DIR.mkdir(parents=True, exist_ok=True)

KEY = [124000, 126000, 128000, 130000, 132000]
PREFIX = "D_diag_D2_peak_orf2k_step140k_ctype11"


def parse_bond(path: Path):
    text = path.read_text(encoding="utf-8", errors="replace").splitlines()
    i = 0
    while not text[i].startswith("POINTS"):
        i += 1
    npts = int(text[i].split()[1])
    i += 1
    coords = []
    while len(coords) < npts * 3:
        coords.extend(float(x) for x in text[i].split())
        i += 1
    pts = np.asarray(coords).reshape(npts, 3)
    while not text[i].startswith("LINES"):
        i += 1
    nlines = int(text[i].split()[1])
    i += 1
    lines = []
    while len(lines) < nlines:
        p = [int(x) for x in text[i].split()]
        lines.append((p[1], p[2]))
        i += 1
    lines = np.asarray(lines)
    while not text[i].startswith("SCALARS broken"):
        i += 1
    i += 2
    broken = []
    while len(broken) < nlines:
        broken.extend(int(float(x)) for x in text[i].split())
        i += 1
    broken = np.asarray(broken[:nlines])
    mid = 0.5 * (pts[lines[:, 0]] + pts[lines[:, 1]])
    return {"n": nlines, "broken": broken, "mid": mid}


def spat(mid, mask):
    m = mid[mask]
    if len(m) == 0:
        return {
            "n": 0,
            "central_|x|<5mm": None,
            "platen_|y|>20mm": None,
            "left_x<0": None,
            "right_x>0": None,
            "x_mean_m": None,
            "y_mean_m": None,
            "absx_mean_m": None,
        }
    absx = np.abs(m[:, 0])
    return {
        "n": int(len(m)),
        "central_|x|<5mm": float((absx < 0.005).mean()),
        "platen_|y|>20mm": float((np.abs(m[:, 1]) > 0.020).mean()),
        "left_x<0": float((m[:, 0] < 0).mean()),
        "right_x>0": float((m[:, 0] > 0).mean()),
        "x_mean_m": float(m[:, 0].mean()),
        "y_mean_m": float(m[:, 1].mean()),
        "absx_mean_m": float(absx.mean()),
    }


def materialparticle_fields(line: str):
    # split preserving scientific notation commas
    parts = [p.strip() for p in line.split(",")]
    # cols 1-based per guide: 12=sig_t, 14=tau_s, 3=v, 6=kn, 8=kt
    return {
        "raw": line.strip(),
        "v": parts[2],
        "kn": parts[5],
        "kt": parts[7],
        "mu": parts[8],
        "zeta": parts[10],
        "sig_t": parts[11],
        "cfl": parts[12],
        "tau_s": parts[13],
        "n_fields": len(parts),
    }


def main():
    # ---- spatial ----
    cache = {}
    for s in KEY:
        p = D2 / f"{PREFIX}-dem-bonds-{s}.vtk"
        cache[s] = parse_bond(p)

    spatial = {"cumulative": {}, "new_intervals": {}}
    for s in KEY:
        b = cache[s]["broken"] == 1
        spatial["cumulative"][str(s)] = spat(cache[s]["mid"], b)

    pairs = [(124000, 126000), (126000, 128000), (128000, 130000), (130000, 132000), (124000, 132000)]
    for a, b in pairs:
        mask = (cache[a]["broken"] == 0) & (cache[b]["broken"] == 1)
        spatial["new_intervals"][f"{a}->{b}"] = spat(cache[b]["mid"], mask)

    # peak local concentration flags
    peak = spatial["cumulative"]["126000"]
    new_pre = spatial["new_intervals"]["124000->126000"]
    new_post = spatial["new_intervals"]["126000->128000"]
    spatial["interpretation_flags"] = {
        "at_peak_central_frac": peak.get("central_|x|<5mm"),
        "at_peak_platen_frac": peak.get("platen_|y|>20mm"),
        "prepeak_new_124_126_central": new_pre.get("central_|x|<5mm"),
        "prepeak_new_124_126_platen": new_pre.get("platen_|y|>20mm"),
        "postpeak_new_126_128_central": new_post.get("central_|x|<5mm"),
        "unknown_tension_shear_mode": True,
        "unknown_facebond_state": True,
    }

    (OUT_DIR / "01_D2峰邻断键空间统计.json").write_text(
        json.dumps(spatial, indent=2, ensure_ascii=False), encoding="utf-8"
    )

    # ---- INP ----
    text = FORMAL_INP.read_text(encoding="utf-8", errors="replace")
    m = re.search(r"(\*MaterialParticle\n)([^\n]+)", text)
    assert m
    old_line = m.group(2)
    fields_old = materialparticle_fields(old_line)
    assert fields_old["sig_t"].lower() in ("2.55e+06", "2.55e6") or float(fields_old["sig_t"]) == 2.55e6
    assert abs(float(fields_old["tau_s"]) - 7.65e6) < 1

    parts = [p.strip() for p in old_line.split(",")]
    parts[11] = "2.805e+06"
    new_line = ",".join(parts)
    # preserve trailing style if original had no trailing issues
    if old_line.endswith(","):
        # original line from file - check
        pass
    # MaterialParticle line in formal ends without needing extra - parts include empties?
    # rebuild exactly: original used comma-separated; last fields may be empty after trailing commas
    # Safer: replace only the sig_t token occurrence in that line
    # Find sig_t position carefully - replace 2.55e+06 that is the 12th field
    def replace_nth_field(line, idx0, newval):
        # parse with csv-like split
        ps = line.split(",")
        ps[idx0] = newval
        return ",".join(ps)

    new_line = replace_nth_field(old_line, 11, "2.805e+06")
    fields_new = materialparticle_fields(new_line)
    assert float(fields_new["sig_t"]) == 2.805e6
    assert float(fields_new["tau_s"]) == 7.65e6
    assert fields_new["v"] == fields_old["v"]
    assert fields_new["kn"] == fields_old["kn"]
    assert fields_new["kt"] == fields_old["kt"]

    header = (
        "// TRIAL B1: formal-D physics clone; ONLY MaterialParticle sig_t 2.55e6->2.805e6; "
        "tau_s locked 7.65e6; output freqs UNCHANGED vs formal. "
        "NOT proven DEM-only bond strength. Do NOT overwrite formal/D0/D1/D2 outs."
    )
    new_text = header + "\n" + text[: m.start(2)] + new_line + text[m.end(2) :]

    # name with out- prefix convention when run: FemDem creates out-<stem>
    stem = "D_trial_B1_sigt2p805e6_tau765_ctype11"
    inp_path = OUT_DIR / f"{stem}.inp"
    inp_path.write_text(new_text, encoding="utf-8", newline="\n")

    # diff audit excluding header
    src_lines = text.splitlines()
    new_lines = new_text.splitlines()[1:]
    assert len(src_lines) == len(new_lines)
    diffs = []
    for i, (a, b) in enumerate(zip(src_lines, new_lines), 1):
        if a != b:
            diffs.append({"line": i, "old": a, "new": b})

    # particle count check
    def count_particles(txt):
        lines = txt.splitlines()
        i = next(i for i, l in enumerate(lines) if l.strip() == "*ParticleElement")
        n = 0
        for l in lines[i + 1 :]:
            if l.startswith("*"):
                break
            if l.strip():
                n += 1
        return n

    audit = {
        "formal_inp": str(FORMAL_INP),
        "trial_inp": str(inp_path),
        "sha256_trial": hashlib.sha256(new_text.encode("utf-8")).hexdigest(),
        "n_diff_lines_vs_formal_body": len(diffs),
        "diffs": diffs,
        "MaterialParticle_old": fields_old,
        "MaterialParticle_new": fields_new,
        "N_ParticleElement_formal": count_particles(text),
        "N_ParticleElement_trial": count_particles(new_text),
        "output_keywords_unchanged": True,
        "intended_out_dir_name": f"out-{stem}",
        "must_not_overwrite": [
            "out-D_d50pack_symbiotic_v2p2_ctype11",
            "out-D_diag_D0_initface_ctype11",
            "out-D_diag_D1_peak_orf20k_ctype11",
            "out-D_diag_D2_peak_orf2k_step140k_ctype11",
        ],
        "caveat": "sig_t may also affect FEM-DEM face bonds; path not closed. Do not claim DEM-DEM-only.",
    }
    assert len(diffs) == 1
    assert "2.805e+06" in diffs[0]["new"]
    assert "7.65e+06" in diffs[0]["new"]
    assert audit["N_ParticleElement_formal"] == audit["N_ParticleElement_trial"] == 6626

    (OUT_DIR / "03_INP单因素差异审计.json").write_text(
        json.dumps(audit, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print("spatial peak central", peak.get("central_|x|<5mm"), "platen", peak.get("platen_|y|>20mm"))
    print("new 124->126", new_pre)
    print("new 126->128", new_post)
    print("INP", inp_path.name, "diffs", len(diffs))
    print("WROTE", OUT_DIR)


if __name__ == "__main__":
    main()
