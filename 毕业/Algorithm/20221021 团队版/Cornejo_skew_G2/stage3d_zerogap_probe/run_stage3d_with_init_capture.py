# -*- coding: utf-8 -*-
"""
Launch FemDem.exe (Build 8.7.97) in its own console (no stdout redirection!),
attach briefly via Win32 AttachConsole to capture the [DEM3D] initialization
summary (颗粒粘结 & FEM面粘结 counts), and optionally wait for full completion.
Usage:
  python run_stage3d_with_init_capture.py <inp_path> <init_log_json_path> [wait_full=1]
"""
from __future__ import annotations

import ctypes
import json
import os
import re
import subprocess
import sys
import time
from ctypes import wintypes
from pathlib import Path

EXE_B1116 = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\团队版-2026-11-16\FemDem.exe")
CREATE_NEW_CONSOLE = 0x00000010


def read_console_buffer(pid: int) -> str:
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
    max_y = min(int(info.dwCursorPosition.Y) + 5, int(info.dwSize.Y), 600)
    for y in range(max_y):
        k.ReadConsoleOutputCharacterW(hndl, buf, width, COORD(0, y), ctypes.byref(nread))
        line = buf.value.rstrip()
        if line.strip():
            lines.append(line)
    k.FreeConsole()
    return "\n".join(lines)


def parse_dem_init(text: str) -> dict:
    dem_bonds = None
    face_bonds = None
    kn_line = None
    for ln in text.splitlines():
        if "颗粒粘结" in ln or "FEM面粘结" in ln:
            m = re.search(r"颗粒粘结[:：\s]*(\d+).*?FEM面粘结[:：\s]*(\d+)", ln)
            if m:
                dem_bonds = int(m.group(1))
                face_bonds = int(m.group(2))
        if "kn=" in ln and "kt=" in ln:
            kn_line = ln.strip()
    if dem_bonds is None:
        m2 = re.search(
            r"\[DEM3D\][\s\S]*?(\d+)\s*,\s*[\s\S]*?(\d+)\s*,\s*[\s\S]*?(\d+)\s*,\s*[\s\S]*?(\d+)\s*,\s*[\s\S]*?(\d+)\s*,\s*[\s\S]*?(\d+)",
            text,
        )
        if m2:
            dem_bonds = int(m2.group(5))
            face_bonds = int(m2.group(6))
    return {"dem_bonds": dem_bonds, "face_bonds": face_bonds, "kn_line": kn_line}


def main() -> None:
    inp_path = Path(sys.argv[1]).resolve()
    json_out = Path(sys.argv[2]).resolve()
    wait_full = int(sys.argv[3]) if len(sys.argv) > 3 else 1

    assert EXE_B1116.exists(), f"Missing EXE: {EXE_B1116}"
    assert inp_path.exists(), f"Missing INP: {inp_path}"

    env = os.environ.copy()
    env["PATH"] = str(EXE_B1116.parent) + os.pathsep + env.get("PATH", "")

    t0 = time.time()
    proc = subprocess.Popen(
        [str(EXE_B1116), inp_path.name],
        cwd=str(inp_path.parent),
        env=env,
        creationflags=CREATE_NEW_CONSOLE,
    )

    captured_text = ""
    parsed = {"dem_bonds": None, "face_bonds": None, "kn_line": None}
    for _ in range(40):
        time.sleep(0.5)
        snap = read_console_buffer(proc.pid)
        if snap:
            captured_text = snap
            p = parse_dem_init(snap)
            if p["face_bonds"] is not None:
                parsed = p
                break
        if proc.poll() is not None:
            break

    if not wait_full and proc.poll() is None:
        subprocess.run(["taskkill", "/PID", str(proc.pid), "/T", "/F"], capture_output=True)
        exit_code = 0
    else:
        exit_code = proc.wait()

    elapsed = time.time() - t0
    record = {
        "inp": str(inp_path),
        "exe": str(EXE_B1116),
        "pid": proc.pid,
        "exit_code": exit_code,
        "elapsed_s": round(elapsed, 2),
        "parsed_init": parsed,
        "console_snapshot_head": captured_text[:3000],
    }
    json_out.parent.mkdir(parents=True, exist_ok=True)
    json_out.write_text(json.dumps(record, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps({k: v for k, v in record.items() if k != "console_snapshot_head"}, ensure_ascii=False))
    sys.exit(exit_code)


if __name__ == "__main__":
    main()
