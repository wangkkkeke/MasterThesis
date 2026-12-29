"""Watch a running brazil_symbiotic FemDem and stop it after clear post-peak."""
from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
import time
from pathlib import Path


def peak_info(mon: Path, min_drop: float = 0.15, min_after: int = 5):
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
    pabs = abs(P)
    after = pts[i + 1 :]
    clear = False
    if len(after) >= min_after and pabs > 0 and abs(pts[-1][2]) <= (1.0 - min_drop) * pabs:
        below = [p for p in after if abs(p[2]) <= (1.0 - min_drop) * pabs]
        tail = [abs(p[2]) for p in after[-3:]]
        if len(below) >= min_after and len(tail) == 3 and tail[0] >= tail[1] * 0.98 and tail[1] >= tail[2] * 0.98:
            clear = True
    pend = pts[-1][2]
    drop = 1.0 - (abs(pend) / pabs) if pabs > 0 else 0.0
    return {
        "step_peak": step,
        "t_peak": t,
        "P_peak": P,
        "post_peak_clear": clear,
        "n": len(pts),
        "P_end": pend,
        "peak_to_end_drop": drop,
        "step_end": pts[-1][0],
    }


def femdem_brazil_pids():
    cmd = [
        "powershell",
        "-NoProfile",
        "-Command",
        "Get-CimInstance Win32_Process -Filter \"Name='FemDem.exe'\" | "
        "Select-Object ProcessId,CommandLine | ConvertTo-Json -Compress",
    ]
    raw = subprocess.check_output(cmd, text=True, encoding="utf-8", errors="replace").strip()
    if not raw:
        return []
    data = json.loads(raw)
    if isinstance(data, dict):
        data = [data]
    pids = []
    for item in data:
        cl = str(item.get("CommandLine") or "")
        if "brazil_symbiotic.inp" in cl:
            pids.append(int(item["ProcessId"]))
    return pids


def stop_pids(pids):
    for pid in pids:
        subprocess.run(["taskkill", "/PID", str(pid), "/T"], check=False)
        time.sleep(2)
        still = femdem_brazil_pids()
        if pid in still:
            subprocess.run(["taskkill", "/F", "/PID", str(pid), "/T"], check=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    ap.add_argument("--interval", type=float, default=10.0)
    ap.add_argument("--min-drop", type=float, default=0.15)
    ap.add_argument("--min-after", type=int, default=5)
    args = ap.parse_args()
    root = Path(args.root)
    mon = root / "out-brazil_symbiotic" / "zMonitor-Node-plate_top.csv"
    log = root / "watch_brazil_postpeak.log"

    def say(msg: str):
        line = time.strftime("%H:%M:%S") + " " + msg
        print(line, flush=True)
        with log.open("a", encoding="utf-8") as f:
            f.write(line + "\n")

    say(f"watch start mon={mon}")
    last_n = 0
    while True:
        pids = femdem_brazil_pids()
        info = peak_info(mon, args.min_drop, args.min_after)
        if info and info["n"] != last_n:
            last_n = info["n"]
            say(
                f"n={info['n']} step={info['step_end']:.0f} "
                f"P_end={info['P_end']:.4g} P_peak={info['P_peak']:.4g} "
                f"drop={info['peak_to_end_drop']:.3f} clear={info['post_peak_clear']}"
            )
        if info and info["n"] >= 50 and info["post_peak_clear"]:
            say(f"post-peak detected: {info}")
            if pids:
                stop_pids(pids)
                say(f"stopped pids={pids}")
            else:
                say("post-peak but no brazil FemDem pid")
            return
        if not pids:
            say("brazil FemDem exited before clear post-peak")
            if info:
                say(f"last info={info}")
            return 1
        time.sleep(args.interval)


if __name__ == "__main__":
    sys.exit(main() or 0)
