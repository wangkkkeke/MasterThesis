"""Run one inp with the 2026-10-13 solver, version 8.4.80."""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXE = ROOT / "团队版-2026-10-13" / "团队版-2026-10-13" / "FemDem.exe"


def main() -> None:
    if len(sys.argv) != 2:
        raise SystemExit("usage: run_cantilever_static.py <inp-name>")
    inp = Path(sys.argv[1])
    if not inp.is_absolute():
        inp = ROOT / inp
    if not inp.is_file():
        raise SystemExit(f"missing inp: {inp}")
    if not EXE.is_file():
        raise SystemExit(f"missing exe: {EXE}")
    stem = inp.stem
    out_dir = ROOT / f"out-{stem}"
    if out_dir.exists():
        raise SystemExit(f"out exists, refuse overwrite: {out_dir}")
    log = ROOT / f"run_{stem}.log"
    solver_out = EXE.parent / f"out-{stem}"
    with log.open("w", encoding="utf-8", errors="replace") as fh:
        proc = subprocess.run(
            [str(EXE), inp.name],
            cwd=str(ROOT),
            stdout=fh,
            stderr=subprocess.STDOUT,
        )
    print(f"exit={proc.returncode} log={log.name}", flush=True)
    if out_dir.exists():
        print(f"out ok: {out_dir}", flush=True)
        return
    if solver_out.exists():
        raise SystemExit(
            f"out generated next to solver, not workspace: {solver_out}"
        )
    raise SystemExit(f"out missing: {out_dir}")


if __name__ == "__main__":
    main()
