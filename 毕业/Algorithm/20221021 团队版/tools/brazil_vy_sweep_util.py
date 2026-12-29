"""Brazil symbiotic: record peak metrics; optional watch-and-kill after post-peak."""
from __future__ import annotations

import csv
import math
import time
from pathlib import Path

D = 0.051
T = 0.026
TARGET_P = 1.04e4


def sigma_t(P: float) -> float:
    return 2.0 * abs(P) / (math.pi * D * T)


def peak_from_monitor(path: Path):
    rows = list(csv.reader(path.open(encoding="utf-8")))
    h = [c.strip() for c in rows[0]]
    it = h.index("t_mech(s)")
    ify = h.index("Fy(N)")
    pts = []
    for r in rows[1:]:
        pts.append((float(r[0]), float(r[it]), float(r[ify])))
    if not pts:
        return None
    i = max(range(len(pts)), key=lambda j: abs(pts[j][2]))
    step, t, P = pts[i]
    # post-peak confirmed if later point clearly below peak
    post = False
    for j in range(i + 1, len(pts)):
        if abs(pts[j][2]) < 0.85 * abs(P):
            post = True
            break
    return {
        "step_peak": step,
        "t_peak": t,
        "P_peak": P,
        "sigma_t": sigma_t(P),
        "post_peak": post,
        "n_samples": len(pts),
        "P_last": pts[-1][2],
        "step_last": pts[-1][0],
    }


def append_ledger(ledger: Path, row: dict):
    write_header = not ledger.exists()
    with ledger.open("a", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=["vy", "P_peak", "t_peak", "sigma_t", "step_peak", "post_peak", "note"],
        )
        if write_header:
            w.writeheader()
        w.writerow(row)


def watch_until_postpeak(
    monitor: Path,
    pid_check,
    poll_s: float = 5.0,
    min_samples: int = 30,
    drop_ratio: float = 0.85,
    max_wait_s: float = 7200.0,
):
    """Return peak dict once post-peak drop seen; else None on timeout/process end."""
    t0 = time.time()
    last_n = 0
    while time.time() - t0 < max_wait_s:
        if not pid_check():
            break
        if monitor.exists():
            info = peak_from_monitor(monitor)
            if info and info["n_samples"] >= min_samples and info["post_peak"]:
                return info
            if info:
                last_n = info["n_samples"]
        time.sleep(poll_s)
    if monitor.exists():
        return peak_from_monitor(monitor)
    return None


if __name__ == "__main__":
    import sys

    mon = Path(sys.argv[1])
    info = peak_from_monitor(mon)
    print(info)
