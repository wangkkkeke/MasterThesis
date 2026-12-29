"""C1 quasistatic C3D4 inp at a given gmsh lc (same setup as make_cantilever_c1_fine.py).

usage:
  make_cantilever_c1_lc.py mesh  <lc> <stem> <nstep>
  make_cantilever_c1_lc.py clone <src-stem> <dst-stem> <nstep> [outfreq]
  make_cantilever_c1_lc.py load  <src-stem> <dst-stem> <py>
clone copies an existing inp verbatim except *step (and optionally the vtk
output frequencies), so the mesh is identical. load copies verbatim except the
*SForceBoundary=load magnitude (and the header comment).
"""
from __future__ import annotations

import sys
from pathlib import Path

import make_cantilever_c1_fine as base

ROOT = base.ROOT


def cmd_mesh(lc: float, stem: str, nstep: int) -> None:
    dst = ROOT / f"{stem}.inp"
    if dst.exists():
        raise SystemExit(f"exists, refuse overwrite: {dst}")
    base.LC = lc
    base.OUT = dst
    base.main()
    text = dst.read_text(encoding="utf-8")
    text = text.replace("lc=0.006 m", f"lc={lc:g} m", 1)
    text = text.replace("*step 1500000", f"*step {nstep}", 1)
    dst.write_text(text, encoding="utf-8")
    print(f"lc={lc:g} step={nstep} -> {dst.name}")


def cmd_clone(src: str, dst: str, nstep: int, outfreq: int | None = None) -> None:
    s, d = ROOT / f"{src}.inp", ROOT / f"{dst}.inp"
    if d.exists():
        raise SystemExit(f"exists, refuse overwrite: {d}")
    lines = s.read_text(encoding="utf-8").splitlines()
    k = [i for i, t in enumerate(lines) if t.startswith("*step")]
    assert len(k) == 1
    lines[k[0]] = f"*step {nstep}"
    if outfreq is not None:
        for i, t in enumerate(lines):
            if t in ("*OutResultFileFrequency", "*OutContinuumStresFileFrequency"):
                lines[i + 1] = str(outfreq)
    d.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"cloned {s.name} -> {d.name} step={nstep} outfreq={outfreq}")


def cmd_load(src: str, dst: str, py: int) -> None:
    s, d = ROOT / f"{src}.inp", ROOT / f"{dst}.inp"
    if d.exists():
        raise SystemExit(f"exists, refuse overwrite: {d}")
    lines = s.read_text(encoding="utf-8").splitlines()
    k = [i for i, t in enumerate(lines) if t == "*SForceBoundary=load"]
    assert len(k) == 1
    old = lines[k[0] + 1]
    p = old.split(",")
    assert p[0] == "2", old
    p[1] = str(py)
    lines[k[0] + 1] = ",".join(p)
    lines[0] = lines[0].replace("C1", "C3").replace("py=-14853", f"py={py}")
    d.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"load {s.name} -> {d.name}: '{old}' -> '{lines[k[0] + 1]}'")


def main() -> None:
    a = sys.argv[1:]
    if len(a) == 4 and a[0] == "mesh":
        cmd_mesh(float(a[1]), a[2], int(a[3]))
    elif len(a) in (4, 5) and a[0] == "clone":
        cmd_clone(a[1], a[2], int(a[3]), int(a[4]) if len(a) == 5 else None)
    elif len(a) == 4 and a[0] == "load":
        cmd_load(a[1], a[2], int(a[3]))
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
