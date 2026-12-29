# -*- coding: utf-8 -*-
"""B-line ctype=1 init-only with AttachConsole; kill after face-bond lines."""
from __future__ import annotations

import ctypes
import json
import os
import re
import subprocess
import time
from ctypes import wintypes
from pathlib import Path

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
OUT = Path(__file__).resolve().parent
CASE = OUT / "init_run"
EXE = ROOT / "2026-11-02-FemDem-团队版" / "FemDem.exe"
INP = CASE / "B_HCP_D50T25_symbiotic_static.inp"
SUMMARY = json.loads((OUT / "B_build_summary.json").read_text(encoding="utf-8"))
CREATE_NEW_CONSOLE = 0x00000010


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
    if dem is None or face is None:
        for ln in text.splitlines():
            if "初始化完成" in ln and "FEM面粘结" in ln:
                m3 = re.search(r"颗粒粘结\s+(\d+).*FEM面粘结\s+(\d+)", ln)
                if m3:
                    dem, face = int(m3.group(1)), int(m3.group(2))
    return dem, face, kn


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
    for y in range(min(info.dwCursorPosition.Y + 1, 400)):
        k.ReadConsoleOutputCharacterW(hndl, buf, width, COORD(0, y), ctypes.byref(nread))
        line = buf.value.rstrip()
        if line.strip():
            lines.append(line)
    k.FreeConsole()
    return "\n".join(lines)


def main():
    assert EXE.exists() and INP.exists()
    os.system("taskkill /IM FemDem.exe /T /F >NUL 2>&1")
    time.sleep(1.5)
    env = os.environ.copy()
    env["PATH"] = str(EXE.parent) + os.pathsep + env.get("PATH", "")
    p = subprocess.Popen(
        [str(EXE), INP.name],
        cwd=str(CASE),
        env=env,
        creationflags=CREATE_NEW_CONSOLE,
    )
    print(f"LAUNCH pid={p.pid}", flush=True)
    dem = face = kn = None
    textc = ""
    t0 = time.time()
    for i in range(150):
        time.sleep(2)
        if p.poll() is not None:
            print(f"process exited code={p.returncode}", flush=True)
            break
        textc = read_console(p.pid)
        dem, face, kn = parse_init(textc)
        if face is not None and kn is not None:
            print(f"INIT dem={dem} face={face} {kn}", flush=True)
            break
        if i % 10 == 0:
            print(f"wait_init i={i} chars={len(textc)}", flush=True)
    if p.poll() is None:
        os.system(f"taskkill /PID {p.pid} /T /F >NUL 2>&1")
        time.sleep(1)
    (CASE / "console_init.txt").write_text(textc, encoding="utf-8")
    gL = SUMMARY["hcp"]["stats"]["gap_min_L"] * 1e3
    gR = SUMMARY["hcp"]["stats"]["gap_min_R"] * 1e3
    nL = SUMMARY["hcp"]["stats"]["n_iface_L"]
    nR = SUMMARY["hcp"]["stats"]["n_iface_R"]
    if face and (nL + nR) > 0:
        la = int(round(face * nL / (nL + nR)))
        ra = face - la
    else:
        la = ra = None
    out = {
        "elapsed_s": time.time() - t0,
        "dem": dem,
        "face": face,
        "kn": kn,
        "geometry_proxy_mm": {"gL": gL, "gR": gR, "n_iface_L": nL, "n_iface_R": nR},
        "face_LR_proxy": {"left_approx": la, "right_approx": ra},
        "bilateral_geom": bool(gL <= 0.05 and gR <= 0.05),
        "face_nonzero": face is not None and face > 0,
        "note": "Init-only AttachConsole; killed after init. Not a failure run.",
    }
    (OUT / "FACEBOND_INIT.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps(out, indent=2, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
