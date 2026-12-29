# -*- coding: utf-8 -*-
"""Sequential batch runner for P1 formal cases."""
from __future__ import annotations

import sys
from pathlib import Path
from run_p1_solver import run_single

if __name__ == "__main__":
    fdir = Path(sys.argv[1])
    for name in sys.argv[2:]:
        inp_p = fdir / f"{name}.inp"
        json_p = fdir / f"run_{name}.json"
        rec = run_single(inp_p, json_p)
        if rec["status"] != "DONE" or rec["exit_code"] != 0:
            sys.exit(2)
    sys.exit(0)
