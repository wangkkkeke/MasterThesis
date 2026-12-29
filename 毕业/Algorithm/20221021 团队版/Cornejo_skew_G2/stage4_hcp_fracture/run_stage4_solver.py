# -*- coding: utf-8 -*-
"""
Stage 4 Solver Runner with Immediate Init Snapshot & Window Title Diagnostics.
Writes <init_json> IMMEDIATELY after console/window inspection (~10-20s), BEFORE waiting
for full solver completion, then updates <init_json> with final exit_code and elapsed_s.

Usage:
  python run_stage4_solver.py <inp_path> <init_json_path> [wait_full=1]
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


def get_process_windows(target_pid: int) -> list[dict]:
    u32 = ctypes.WinDLL("user32", use_last_error=True)
    results: list[dict] = []

    WNDENUMPROC = ctypes.WINFUNCTYPE(wintypes.BOOL, wintypes.HWND, wintypes.LPARAM)

    def enum_cb(hwnd: int, _lparam: int) -> bool:
        pid = wintypes.DWORD()
        u32.GetWindowThreadProcessId(hwnd, ctypes.byref(pid))
        if pid.value == target_pid:
            length = u32.GetWindowTextLengthW(hwnd)
            buf = ctypes.create_unicode_buffer(length + 1)
            u32.GetWindowTextW(hwnd, buf, length + 1)
            cls = ctypes.create_unicode_buffer(128)
            u32.GetClassNameW(hwnd, cls, 128)
            children: list[str] = []

            def child_cb(ch: int, _lp: int) -> bool:
                clen = u32.GetWindowTextLengthW(ch)
                if clen > 0:
                    cbuf = ctypes.create_unicode_buffer(clen + 1)
                    u32.GetWindowTextW(ch, cbuf, clen + 1)
                    children.append(cbuf.value)
                return True

            u32.EnumChildWindows(hwnd, WNDENUMPROC(child_cb), 0)
            results.append(
                {
                    "hwnd": int(hwnd),
                    "visible": bool(u32.IsWindowVisible(hwnd)),
                    "class": cls.value,
                    "title": buf.value,
                    "children": children,
                }
            )
        return True

    u32.EnumWindows(WNDENUMPROC(enum_cb), 0)
    return results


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
    wins: list[dict] = []
    out_dir = inp_path.parent / f"out-{inp_path.stem}"

    for _ in range(40):
        time.sleep(0.5)
        snap = read_console_buffer(proc.pid)
        wins = get_process_windows(proc.pid)
        if any(w.get("title") == "Virbox Protector" or w.get("class") == "#32770" for w in wins):
            captured_text = "BLOCKED_BY_VIRBOX_DIALOG"
            proc.kill()
            proc.wait()
            break
        if snap:
            captured_text = snap
            p = parse_dem_init(snap)
            if p["face_bonds"] is not None:
                parsed = p
                break
        if proc.poll() is not None:
            break

    # Immediately persist init record BEFORE blocking on proc.wait()!
    init_record = {
        "status": "INIT_CAPTURED" if proc.poll() is None else "EXITED_EARLY",
        "inp": str(inp_path),
        "exe": str(EXE_B1116),
        "pid": proc.pid,
        "poll_code": proc.poll(),
        "out_dir_exists": out_dir.exists(),
        "windows": wins,
        "elapsed_init_s": round(time.time() - t0, 2),
        "parsed_init": parsed,
        "console_snapshot_head": captured_text[:4000],
    }
    json_out.parent.mkdir(parents=True, exist_ok=True)
    json_out.write_text(json.dumps(init_record, indent=2, ensure_ascii=False), encoding="utf-8")

    if not wait_full and proc.poll() is None:
        proc.kill()
        exit_code = 0
    else:
        exit_code = proc.wait()

    elapsed = time.time() - t0
    final_record = dict(init_record)
    final_record.update(
        {
            "status": "DONE",
            "exit_code": exit_code,
            "out_dir_exists": out_dir.exists(),
            "elapsed_s": round(elapsed, 2),
        }
    )
    json_out.write_text(json.dumps(final_record, indent=2, ensure_ascii=False), encoding="utf-8")
    try:
        print(json.dumps({k: v for k, v in final_record.items() if k != "console_snapshot_head"}, ensure_ascii=False))
    except Exception:
        pass
    sys.exit(exit_code if exit_code >= 0 else 1)


if __name__ == "__main__":
    main()
