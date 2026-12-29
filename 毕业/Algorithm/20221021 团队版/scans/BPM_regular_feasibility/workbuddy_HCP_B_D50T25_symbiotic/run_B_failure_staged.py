# -*- coding: utf-8 -*-
"""Launch B failure run; stage logs from BD + console. Geometry unchanged."""
from __future__ import annotations

import csv
import ctypes
import json
import os
import re
import shutil
import subprocess
import time
from ctypes import wintypes
from pathlib import Path

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
OUT = Path(__file__).resolve().parent
EXE = ROOT / "2026-11-02-FemDem-团队版" / "FemDem.exe"
INP_SRC = OUT / "B_HCP_D50T25_symbiotic_run.inp"
CASE = OUT / "run_failure"
STEM = INP_SRC.stem
UY_CONTACT = 0.0001840526604  # m
CREATE_NEW_CONSOLE = 0x00000010


def read_console(pid: int) -> str:
    k = ctypes.WinDLL("kernel32", use_last_error=True)
    try:
        k.FreeConsole()
    except Exception:
        pass
    if not k.AttachConsole(pid):
        return ""

    class COORD(ctypes.Structure):
        _fields_ = [("X", wintypes.SHORT), ("Y", wintypes.SHORT)]

    class SMALL_RECT(ctypes.Structure):
        _fields_ = [
            ("Left", wintypes.SHORT),
            ("Top", wintypes.SHORT),
            ("Right", wintypes.SHORT),
            ("Bottom", wintypes.SHORT),
        ]

    class CSBI(ctypes.Structure):
        _fields_ = [
            ("dwSize", COORD),
            ("dwCursorPosition", COORD),
            ("wAttributes", wintypes.WORD),
            ("srWindow", SMALL_RECT),
            ("dwMaximumWindowSize", COORD),
        ]

    hndl = k.GetStdHandle(-11)
    info = CSBI()
    if not k.GetConsoleScreenBufferInfo(hndl, ctypes.byref(info)):
        k.FreeConsole()
        return ""
    width = info.dwSize.X
    buf = ctypes.create_unicode_buffer(width)
    nread = wintypes.DWORD()
    lines = []
    for y in range(min(info.dwCursorPosition.Y + 1, 500)):
        k.ReadConsoleOutputCharacterW(hndl, buf, width, COORD(0, y), ctypes.byref(nread))
        line = buf.value.rstrip()
        if line.strip():
            lines.append(line)
    k.FreeConsole()
    return "\n".join(lines)


def parse_init(text: str):
    dem = face = None
    kn = None
    m = re.search(
        r"\[DEM3D\][\s\S]*?(\d+)\s*,\s*[\s\S]*?(\d+)\s*,\s*[\s\S]*?(\d+)\s*,\s*[\s\S]*?(\d+)\s*,\s*[\s\S]*?(\d+)\s*,\s*[\s\S]*?(\d+)",
        text,
    )
    if m:
        dem, face = int(m.group(5)), int(m.group(6))
    m2 = re.search(r"kn=([0-9eE+\.]+)\s+kt=([0-9eE+\.]+)\s+mu=([0-9.]+)\s+zeta=([0-9.]+)", text)
    if m2:
        kn = f"kn={m2.group(1)} kt={m2.group(2)} mu={m2.group(3)} zeta={m2.group(4)}"
    return dem, face, kn


def latest_step(out_dir: Path) -> int:
    best = -1
    for p in out_dir.glob(f"{STEM}-dem-particles-*.vtk"):
        try:
            best = max(best, int(p.stem.split("-")[-1]))
        except ValueError:
            pass
    return best


def read_bd_tail(bd: Path, n=5):
    if not bd.exists():
        return []
    rows = []
    with bd.open("r", encoding="utf-8", errors="ignore") as f:
        r = csv.DictReader(f)
        for row in r:
            rows.append(row)
    return rows[-n:]


def classify_stage(uy: float) -> str:
    if uy < 0.9 * UY_CONTACT:
        return "pre_contact"
    if uy < 1.1 * UY_CONTACT:
        return "first_contact"
    if uy < UY_CONTACT + 0.001:
        return "effective_loading_early"
    return "loading_or_failure"


def main():
    assert EXE.exists() and INP_SRC.exists()
    CASE.mkdir(parents=True, exist_ok=True)
    inp = CASE / INP_SRC.name
    shutil.copy2(INP_SRC, inp)
    os.system("taskkill /IM FemDem.exe /T /F >NUL 2>&1")
    time.sleep(1.5)
    env = os.environ.copy()
    env["PATH"] = str(EXE.parent) + os.pathsep + env.get("PATH", "")
    p = subprocess.Popen(
        [str(EXE), inp.name],
        cwd=str(CASE),
        env=env,
        creationflags=CREATE_NEW_CONSOLE,
    )
    (CASE / "solver.pid").write_text(str(p.pid), encoding="utf-8")
    print(f"LAUNCH pid={p.pid} inp={inp.name}", flush=True)

    status = {
        "pid": p.pid,
        "uy_contact_m": UY_CONTACT,
        "init": None,
        "stages_seen": [],
        "last": None,
    }
    dem = face = kn = None
    out_dir = CASE / f"out-{STEM}"
    bd = out_dir / f"z-BD-{STEM}.csv"
    log_path = CASE / "staged_monitor.jsonl"

    t0 = time.time()
    last_stage = None
    while True:
        time.sleep(30)
        alive = p.poll() is None
        textc = read_console(p.pid) if alive else ""
        if dem is None and textc:
            dem, face, kn = parse_init(textc)
            if face is not None:
                status["init"] = {"dem": dem, "face": face, "kn": kn}
                print(f"INIT dem={dem} face={face} {kn}", flush=True)
                (CASE / "console_init.txt").write_text(textc, encoding="utf-8")

        step = latest_step(out_dir) if out_dir.exists() else -1
        tails = read_bd_tail(bd, 3)
        uy = fy = sig = ek = None
        if tails:
            last = tails[-1]
            # headers may have spaces
            def g(row, *keys):
                for k in keys:
                    for rk, rv in row.items():
                        if rk.strip() == k:
                            return float(rv)
                return None

            uy = g(last, "Uy(m)")
            fy = g(last, "Fy(N)")
            sig = g(last, "sigma(Pa)")
            ek = g(last, "Ek(J)")
            stg = classify_stage(uy) if uy is not None else "unknown"
            rec = {
                "t_s": time.time() - t0,
                "alive": alive,
                "vtk_step": step,
                "stage": stg,
                "uy_mm": None if uy is None else uy * 1e3,
                "uy_eff_mm": None if uy is None else (uy - UY_CONTACT) * 1e3,
                "Fy": fy,
                "sigma": sig,
                "Ek": ek,
            }
            status["last"] = rec
            with log_path.open("a", encoding="utf-8") as f:
                f.write(json.dumps(rec) + "\n")
            if stg != last_stage:
                status["stages_seen"].append(stg)
                last_stage = stg
                print(
                    f"STAGE {stg} step~{step} uy={rec['uy_mm']:.4f}mm "
                    f"uy_eff={rec['uy_eff_mm']:.4f}mm Fy={fy} Ek={ek}",
                    flush=True,
                )
            else:
                print(
                    f"progress step~{step} uy={rec['uy_mm']:.4f}mm Fy={fy} alive={alive}",
                    flush=True,
                )

        (CASE / "status.json").write_text(json.dumps(status, indent=2), encoding="utf-8")
        if not alive:
            print(f"EXIT code={p.returncode} elapsed_h={(time.time()-t0)/3600:.2f}", flush=True)
            break

    (CASE / "status_final.json").write_text(json.dumps(status, indent=2), encoding="utf-8")
    print("DONE", flush=True)


if __name__ == "__main__":
    main()
