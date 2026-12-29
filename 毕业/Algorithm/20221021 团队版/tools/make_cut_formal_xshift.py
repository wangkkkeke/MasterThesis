# Formal initial state: shift the whole cutter by x_shift=-0.097921 m.
# y, tip height, kn, TimeStepSize, particle lattice stay as in geomA.
# CalulationType 11 for the V100. Short check is 5000 steps, not 100k.
from __future__ import annotations

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "disc_cutter_roll_dem_geomA_s5k.inp"
DST = ROOT / "disc_cutter_roll_dem_formal_s5k.inp"
SHIFT = -0.097921
OLD_CX = 0.05655204828
NEW_CX = OLD_CX + SHIFT


def cutter_ids() -> set[int]:
    ids: set[int] = set()
    grab = False
    with SRC.open(encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith("*NSET,NSET=cutter"):
                grab = True
                continue
            if grab:
                if line.startswith("*"):
                    break
                for tok in line.replace(",", " ").split():
                    if tok.isdigit():
                        ids.add(int(tok))
    if len(ids) < 1000:
        raise SystemExit(f"cutter nset too small: {len(ids)}")
    return ids


def main() -> None:
    ids = cutter_ids()
    n_shift = 0
    pending_type = False
    seen_type = False
    seen_fix = False
    in_nodes = False
    with SRC.open(encoding="utf-8", errors="ignore") as src, DST.open("w", encoding="utf-8", newline="\n") as dst:
        first = True
        for raw in src:
            line = raw.rstrip("\r\n")
            if first:
                first = False
                dst.write(
                    "// formal init: cutter x_shift=-0.097921, y unchanged, "
                    "vx=3, omega=-13.888889, kn=3.2e7, type 11, 5000-step check. "
                    "TimeStepSize unchanged.\n"
                )
                if line.startswith("//"):
                    continue
            if pending_type:
                pending_type = False
                if line.strip() != "1":
                    raise SystemExit(f"expected CalulationType 1, got {line}")
                dst.write("11\n")
                seen_type = True
                continue
            if line.startswith("*NODE"):
                in_nodes = True
                dst.write(line + "\n")
                continue
            if in_nodes and line.startswith("*"):
                in_nodes = False
            if line.startswith("*CalulationType"):
                dst.write(line + "\n")
                pending_type = True
                continue
            if line.startswith("4,-13.888889,0.05655204828,"):
                dst.write(f"4,-13.888889,{NEW_CX:.11f},0.28699442388,0,3,-1,3,\n")
                seen_fix = True
                continue
            parts = [p.strip() for p in line.split(",")]
            if in_nodes and parts and parts[0].isdigit() and len(parts) == 4 and int(parts[0]) in ids:
                x = float(parts[1]) + SHIFT
                dst.write(f"{parts[0]}, {x:.12f}, {parts[2]}, {parts[3]}\n")
                n_shift += 1
                continue
            dst.write(line + "\n")
    if n_shift != len(ids):
        raise SystemExit(f"shifted {n_shift} nodes, nset has {len(ids)}")
    if not seen_type or not seen_fix:
        raise SystemExit("type or FixBoundary was not updated")
    text = DST.read_text(encoding="utf-8")
    if "1.28e9" in text or "3.2e7" not in text:
        raise SystemExit("kn check failed")
    if "*TimeStepSize\n0,1e5,1e-2,-3,1e-2,1e-5,-6,4e-07," not in text:
        raise SystemExit("TimeStepSize changed")
    if f"4,-13.888889,{NEW_CX:.11f},0.28699442388,0,3,-1,3," not in text:
        raise SystemExit("new cutter card missing")
    if "\n*CalulationType\n11\n" not in text:
        raise SystemExit("type 11 missing")
    if "*step 5000" not in text:
        raise SystemExit("step is not 5000")
    print(f"shifted {n_shift} cutter nodes")
    print(f"center x {NEW_CX:.11f}")
    print(f"wrote {DST.name}")


if __name__ == "__main__":
    main()
