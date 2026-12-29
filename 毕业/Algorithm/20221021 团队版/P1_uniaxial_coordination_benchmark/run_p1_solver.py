# -*- coding: utf-8 -*-
"""
Controlled Solver Runner for P1 Uniaxial Tension/Compression Coordination Benchmark.
Captures [DEM3D] console initialization counts (FEM四面体, 显式颗粒, 颗粒粘结, FEM面粘结),
verifies SHA256 identity of Build 8.7.97 binaries & deck, and detects any modal dialog safely.
"""
from __future__ import annotations

import ctypes
import hashlib
import json
import os
import re
import subprocess
import sys
import time
from ctypes import wintypes
from pathlib import Path

EXE_B1116 = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\团队版-2026-11-16\FemDem.exe")
VBOUND_DLL = EXE_B1116.parent / "VBoundary.dll"
USOLVER_DLL = EXE_B1116.parent / "User_solver.dll"
CREATE_NEW_CONSOLE = 0x00000010


def sha256_of(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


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
    max_y = min(int(info.dwCursorPosition.Y) + 5, int(info.dwSize.Y), 800)
    for y in range(max_y):
        k.ReadConsoleOutputCharacterW(hndl, buf, width, COORD(0, y), ctypes.byref(nread))
        line = buf.value.rstrip()
        if line.strip():
            lines.append(line)
    k.FreeConsole()
    return "\n".join(lines)


def parse_dem_console(text: str) -> dict:
    info = {
        "fem_tets": None,
        "explicit_particles": None,
        "dem_bonds": None,
        "face_bonds": None,
        "kn_line": None,
        "substep_line": None,
    }
    for ln in text.splitlines():
        if "初始化完成" in ln or ("颗粒粘结" in ln and "FEM面粘结" in ln):
            m = re.search(
                r"FEM四面体[:：\s]*(\d+).*?显式颗粒[:：\s]*(\d+).*?颗粒粘结[:：\s]*(\d+).*?FEM面粘结[:：\s]*(\d+)",
                ln,
            )
            if m:
                info["fem_tets"] = int(m.group(1))
                info["explicit_particles"] = int(m.group(2))
                info["dem_bonds"] = int(m.group(3))
                info["face_bonds"] = int(m.group(4))
            else:
                m2 = re.search(r"颗粒粘结[:：\s]*(\d+).*?FEM面粘结[:：\s]*(\d+)", ln)
                if m2:
                    info["dem_bonds"] = int(m2.group(1))
                    info["face_bonds"] = int(m2.group(2))
        if "kn=" in ln and "kt=" in ln:
            info["kn_line"] = ln.strip()
        if "子步长" in ln:
            info["substep_line"] = ln.strip()
    return info


def run_single(inp_path: Path, json_out: Path) -> dict:
    inp_path = inp_path.resolve()
    json_out = json_out.resolve()
    json_out.parent.mkdir(parents=True, exist_ok=True)

    exe_sha = sha256_of(EXE_B1116)
    vb_sha = sha256_of(VBOUND_DLL)
    us_sha = sha256_of(USOLVER_DLL)
    inp_sha = sha256_of(inp_path)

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
    parsed = parse_dem_console("")
    wins: list[dict] = []
    out_dir = inp_path.parent / f"out-{inp_path.stem}"
    modal_blocked = False

    def save_snap(status: str, exit_c: int | None = None) -> dict:
        rec = {
            "status": status,
            "inp": str(inp_path),
            "inp_sha256": inp_sha,
            "exe": str(EXE_B1116),
            "exe_sha256": exe_sha,
            "vboundary_dll_sha256": vb_sha,
            "user_solver_dll_sha256": us_sha,
            "pid": proc.pid,
            "exit_code": exit_c,
            "elapsed_s": round(time.time() - t0, 3),
            "out_dir": str(out_dir),
            "out_dir_exists": out_dir.exists(),
            "windows": wins,
            "parsed_dem_console": parsed,
            "console_snapshot": captured_text[:8000],
        }
        json_out.write_text(json.dumps(rec, indent=2, ensure_ascii=False), encoding="utf-8")
        return rec

    last_save = 0.0
    while proc.poll() is None:
        time.sleep(0.5)
        snap = read_console_buffer(proc.pid)
        wins = get_process_windows(proc.pid)
        if snap:
            captured_text = snap
            p = parse_dem_console(snap)
            if p["dem_bonds"] is not None:
                parsed = p
        if any(w.get("class") == "#32770" or w.get("title") == "Virbox Protector" for w in wins):
            modal_blocked = True
            save_snap("BLOCKED_BY_DIALOG", -999)
            proc.kill()
            proc.wait()
            break
        if time.time() - last_save >= 2.0:
            save_snap("RUNNING", None)
            last_save = time.time()

    exit_code = -999 if modal_blocked else proc.wait()
    final_rec = save_snap("BLOCKED_BY_DIALOG" if modal_blocked else "DONE", exit_code)
    return final_rec


if __name__ == "__main__":
    rec = run_single(Path(sys.argv[1]), Path(sys.argv[2]))
    sys.exit(0 if rec["status"] == "DONE" and rec["exit_code"] == 0 else 2)
