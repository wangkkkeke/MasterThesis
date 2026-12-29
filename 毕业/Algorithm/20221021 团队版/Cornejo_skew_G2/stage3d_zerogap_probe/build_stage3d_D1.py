# -*- coding: utf-8 -*-
"""
Stage 3d — D1 Pure Geometric Zero-Gap (+5 um clearance) Probe Builder
Base deck: Cornejo_stage3c_C3_Dection_v1_alg24.inp (SHA256 prefix c5d00c855c05a301)
Single-factor modification:
  Shift ONLY the 48 nodes of NSET=load_head by dy = +0.000505 m
  (y_head_bot: 0.058500 m -> 0.059005 m; top DEM sphere surface y = 0.059000 m -> +5 um clearance).
All specimen nodes/elements, material cards, contact cards, vy=-1.0 m/s, step=30000 remain 100% identical to C3.
"""
from __future__ import annotations

import hashlib
from pathlib import Path

TEAM_ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
SRC_INP = (
    TEAM_ROOT
    / "Cornejo_skew_G2"
    / "stage3c_contact_probe"
    / "C3_Dection_v1_alg24_b1116"
    / "Cornejo_stage3c_C3_Dection_v1_alg24.inp"
)
PROBE_DIR = TEAM_ROOT / "Cornejo_skew_G2" / "stage3d_zerogap_probe" / "D1_zerogap_raw_b1116"
DECK_NAME = "Cornejo_stage3d_D1_zerogap_raw.inp"
B1116_DIR = TEAM_ROOT / "团队版-2026-11-16"
DY_SHIFT = 0.000505  # +0.505 mm -> +5 um positive gap above y_sphere_top = 0.059000 m


def parse_nsets(lines: list[str]) -> dict[str, set[int]]:
    nsets: dict[str, set[int]] = {}
    cur: str | None = None
    for line in lines:
        s = line.strip()
        if s.upper().startswith("*NSET,NSET="):
            cur = s.split("=", 1)[1].strip()
            nsets[cur] = set()
        elif s.startswith("*"):
            cur = None
        elif cur and s and not s.startswith("//"):
            for tok in s.split(","):
                tok = tok.strip()
                if tok:
                    nsets[cur].add(int(tok))
    return nsets


def main() -> None:
    raw_bytes = SRC_INP.read_bytes()
    src_sha = hashlib.sha256(raw_bytes).hexdigest()
    assert src_sha.startswith("c5d00c855c05a301"), f"Unexpected C3 SHA256: {src_sha}"

    lines = raw_bytes.decode("utf-8").splitlines()
    nsets = parse_nsets(lines)
    lh_nodes = nsets["load_head"]
    assert len(lh_nodes) == 48, f"Expected 48 load_head nodes, got {len(lh_nodes)}"

    other_nodes = set()
    for k, v in nsets.items():
        if k != "load_head":
            other_nodes |= v
    assert len(lh_nodes & other_nodes) == 0, "load_head shares nodes with other sets!"

    out_lines: list[str] = []
    in_node = False
    shifted_count = 0
    y_old_list: list[float] = []
    y_new_list: list[float] = []

    for line in lines:
        s = line.strip()
        if s.upper() == "*NODE":
            in_node = True
            out_lines.append(line)
            continue
        if in_node and s.startswith("*"):
            in_node = False

        if in_node and s and not s.startswith("//"):
            parts = [p.strip() for p in line.split(",")]
            nid = int(parts[0])
            if nid in lh_nodes:
                x = float(parts[1])
                y_old = float(parts[2])
                z = float(parts[3])
                y_new = round(y_old + DY_SHIFT, 9)
                y_old_list.append(y_old)
                y_new_list.append(y_new)
                shifted_count += 1
                trail = "," if line.rstrip().endswith(",") else ""
                out_lines.append(f"{nid}, {x:.10g}, {y_new:.10g}, {z:.10g}{trail}")
                continue
        out_lines.append(line)

    assert shifted_count == 48, f"Expected 48 shifted nodes, got {shifted_count}"
    assert abs(min(y_old_list) - 0.058500) < 1e-9
    assert abs(min(y_new_list) - 0.059005) < 1e-9
    assert abs(max(y_new_list) - 0.065005) < 1e-9

    header = [
        "// Cornejo G2 Stage 3d — D1 pure geometric zero-gap (+5 um clearance) probe",
        f"// Base C3 SHA256: {src_sha}",
        "// Single change: load_head 48 nodes shifted by dy = +0.000505 m -> y in [0.059005, 0.065005] m",
    ]
    content = "\n".join(header + out_lines) + "\n"

    PROBE_DIR.mkdir(parents=True, exist_ok=True)
    dst_archive = PROBE_DIR / DECK_NAME
    dst_run = B1116_DIR / DECK_NAME
    out_run_dir = B1116_DIR / f"out-{dst_run.stem}"
    if out_run_dir.exists():
        raise RuntimeError(f"Refusing to overwrite existing output directory: {out_run_dir}")

    dst_archive.write_text(content, encoding="utf-8", newline="\n")
    dst_run.write_text(content, encoding="utf-8", newline="\n")
    new_sha = hashlib.sha256(dst_run.read_bytes()).hexdigest()
    print(f"Created D1 deck: {dst_archive}")
    print(f"Copied to Build 8.7.97 dir: {dst_run}")
    print(f"D1 SHA256: {new_sha}")
    print(f"Shifted {shifted_count} load_head nodes: y_old=[{min(y_old_list):.6f}, {max(y_old_list):.6f}] -> y_new=[{min(y_new_list):.6f}, {max(y_new_list):.6f}]")


if __name__ == "__main__":
    main()
