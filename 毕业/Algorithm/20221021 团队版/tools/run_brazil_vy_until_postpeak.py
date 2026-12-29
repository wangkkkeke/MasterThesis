"""Run brazil_symbiotic at given vy until clear post-peak (or step budget)."""
from __future__ import annotations

import csv
import math
import re
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
D, T = 0.051, 0.026
# enough for ~2.5x the equal-displacement estimate of vy=-10 peak
DEFAULT_STEP = 500000
WALL_S = 8 * 3600
FIELDS = [
    "vy",
    "P_peak",
    "t_peak",
    "P_end",
    "peak_to_end_drop",
    "sigma_t",
    "post_peak_clear",
    "step_peak",
    "step_end",
    "note",
]


def sigma_t(P: float) -> float:
    return 2.0 * abs(P) / (math.pi * D * T)


def peak_info(mon: Path):
    if not mon.exists():
        return None
    rows = list(csv.reader(mon.open(encoding="utf-8")))
    if len(rows) < 3:
        return None
    h = [c.strip() for c in rows[0]]
    it = h.index("t_mech(s)")
    ify = h.index("Fy(N)")
    pts = [(float(r[0]), float(r[it]), float(r[ify])) for r in rows[1:]]
    i = max(range(len(pts)), key=lambda j: abs(pts[j][2]))
    step, t, P = pts[i]
    Pabs = abs(P)
    after = pts[i + 1 :]
    # clear post-peak: >=5 points after peak below 0.90*Ppeak,
    # and last 3 abs(P) show non-increasing trend (allow tiny noise)
    clear = False
    if len(after) >= 5:
        below = [p for p in after if abs(p[2]) < 0.90 * Pabs]
        if len(below) >= 5:
            tail = [abs(p[2]) for p in after[-3:]]
            if len(tail) == 3 and tail[0] >= tail[1] * 0.98 and tail[1] >= tail[2] * 0.98:
                clear = True
            # also accept if end already dropped a lot
            if abs(pts[-1][2]) < 0.70 * Pabs:
                clear = True
    Pend = pts[-1][2]
    drop = 1.0 - (abs(Pend) / Pabs) if Pabs > 0 else 0.0
    return {
        "step_peak": step,
        "t_peak": t,
        "P_peak": P,
        "sigma_t": sigma_t(P),
        "post_peak_clear": clear,
        "n": len(pts),
        "P_end": Pend,
        "peak_to_end_drop": drop,
        "step_end": pts[-1][0],
    }


def append_ledger(ledger: Path, row: dict):
    write_header = not ledger.exists() or ledger.stat().st_size == 0
    with ledger.open("a", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        if write_header:
            w.writeheader()
        w.writerow({k: row.get(k, "") for k in FIELDS})


def set_vy_and_step(inp: Path, vy: float, nstep: int):
    text = inp.read_text(encoding="utf-8", errors="replace")
    text2, n = re.subn(
        r"(\*FixBoundary=plate_top\r?\n2,)-?[0-9.eE+]+",
        rf"\g<1>{vy}",
        text,
        count=1,
    )
    if n != 1:
        raise SystemExit(f"velocity replace failed n={n}")
    text3, ns = re.subn(r"(^\*step\s+)\S+", rf"\g<1>{nstep}", text2, count=1, flags=re.M)
    if ns != 1:
        raise SystemExit(f"step replace failed n={ns}")
    inp.write_text(text3, encoding="utf-8")


def main():
    vy = float(sys.argv[1])
    nstep = int(sys.argv[2]) if len(sys.argv) > 2 else DEFAULT_STEP
    log = ROOT / f"run_brazil_symbiotic_vy{abs(vy):g}.log"
    mon = ROOT / "out-brazil_symbiotic" / "zMonitor-Node-plate_top.csv"
    ledger = ROOT / "out-brazil_vy_sweep" / "ledger_peak.csv"
    ledger.parent.mkdir(exist_ok=True)

    set_vy_and_step(ROOT / "brazil_symbiotic.inp", vy, nstep)

    if (ROOT / "out-brazil_symbiotic").exists():
        raise SystemExit("out-brazil_symbiotic exists; archive it first")

    proc = subprocess.Popen(
        [str(ROOT / "FemDem.exe"), "brazil_symbiotic.inp"],
        cwd=str(ROOT),
        stdout=log.open("w", encoding="utf-8", errors="replace"),
        stderr=subprocess.STDOUT,
    )
    print(f"started pid={proc.pid} vy={vy} step={nstep} log={log.name}", flush=True)

    info = None
    t0 = time.time()
    while proc.poll() is None and time.time() - t0 < WALL_S:
        info = peak_info(mon)
        if info and info["n"] >= 50 and info["post_peak_clear"]:
            print(f"post-peak detected: {info}", flush=True)
            proc.terminate()
            try:
                proc.wait(timeout=60)
            except subprocess.TimeoutExpired:
                proc.kill()
            break
        time.sleep(10)
    else:
        if proc.poll() is None:
            print("wall-time stop", flush=True)
            proc.terminate()
            try:
                proc.wait(timeout=60)
            except subprocess.TimeoutExpired:
                proc.kill()
        info = peak_info(mon)

    if not info:
        raise SystemExit("no monitor data")

    note = "watch-kill" if info["post_peak_clear"] else "no_clear_postpeak_in_budget"
    if 5e3 <= abs(info["P_peak"]) <= 3e4:
        note += "; P_near_1e4_order"
    row = {
        "vy": vy,
        "P_peak": info["P_peak"],
        "t_peak": info["t_peak"],
        "P_end": info["P_end"],
        "peak_to_end_drop": info["peak_to_end_drop"],
        "sigma_t": info["sigma_t"],
        "post_peak_clear": info["post_peak_clear"],
        "step_peak": info["step_peak"],
        "step_end": info["step_end"],
        "note": note,
    }
    append_ledger(ledger, row)
    print("LEDGER", row, flush=True)


if __name__ == "__main__":
    main()
