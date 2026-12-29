"""Stop refined FE 5.5M extend; restore 1.5M freeze; write freeze note."""
from __future__ import annotations

import csv
import subprocess
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUTV = ROOT / "out-cantilever_fe_refined_validation"


def femdem_pids() -> list[tuple[int, str]]:
    r = subprocess.run(
        [
            "powershell",
            "-NoProfile",
            "-Command",
            "Get-CimInstance Win32_Process -Filter \"Name='FemDem.exe'\" | "
            "ForEach-Object { '{0}|{1}' -f $_.ProcessId, $_.CommandLine }",
        ],
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
    )
    out = []
    for line in r.stdout.splitlines():
        line = line.strip()
        if not line or "|" not in line:
            continue
        pid_s, cmd = line.split("|", 1)
        try:
            out.append((int(pid_s), cmd))
        except ValueError:
            pass
    return out


def tip_step(folder: str) -> int | None:
    p = ROOT / folder / "zMonitor-Node-tip.csv"
    if not p.is_file():
        return None
    rows = list(csv.DictReader(p.open(encoding="utf-8")))
    if not rows:
        return None

    def g(row, key):
        for k, v in row.items():
            if k.strip() == key:
                return float(v)
        raise KeyError(key)

    return int(g(rows[-1], "ncmstep"))


def main() -> None:
    print("FemDem processes:")
    procs = femdem_pids()
    for pid, cmd in procs:
        safe = cmd[:200].encode("ascii", "replace").decode("ascii")
        print(f"  pid={pid} cmd={safe}")

    # Kill only cantilever refined C1 fine, not brazil
    kill = []
    for pid, cmd in procs:
        cl = cmd.lower()
        if "cantilever_fe_quasistatic_c1_fine" in cl or (
            "cantilever" in cl and "fine" in cl and "brazil" not in cl
        ):
            kill.append(pid)
        # run script may launch as FemDem.exe with only inp name in cwd
        if cl.strip().endswith("femdem.exe") or "femdem.exe" in cl:
            # if only one FemDem and tip is advancing on C1 fine incomplete out, kill it
            pass

    # Heuristic: if out-cantilever_fe_quasistatic_C1_fine exists and step < 5500000 and advancing
    out_c1 = ROOT / "out-cantilever_fe_quasistatic_C1_fine"
    s0 = tip_step("out-cantilever_fe_quasistatic_C1_fine")
    print("C1_fine tip step now:", s0)

    if not kill:
        # Prefer killing FemDem whose log is the C1 fine log being written
        log = ROOT / "run_cantilever_fe_quasistatic_C1_fine.log"
        if out_c1.is_dir() and s0 is not None and s0 < 5500000:
            time.sleep(3)
            s1 = tip_step("out-cantilever_fe_quasistatic_C1_fine")
            if s1 is not None and s0 is not None and s1 > s0:
                # advancing incomplete extend -> kill all FemDem that are NOT brazil
                for pid, cmd in procs:
                    if "brazil" in cmd.lower():
                        print("keep brazil pid", pid)
                        continue
                    kill.append(pid)

    for pid in sorted(set(kill)):
        print("killing", pid)
        subprocess.run(["taskkill", "/PID", str(pid), "/F"], check=False)

    time.sleep(2)

    # Archive incomplete 5.5M attempt
    if out_c1.is_dir():
        aborted = ROOT / "out-cantilever_fe_quasistatic_C1_fine_aborted_5p5e6_extend"
        if aborted.exists():
            # add suffix
            aborted = ROOT / f"out-cantilever_fe_quasistatic_C1_fine_aborted_5p5e6_extend_{int(time.time())}"
        out_c1.rename(aborted)
        print("archived incomplete ->", aborted.name)

    # Restore 1.5M freeze outs
    restores = [
        (
            "out-cantilever_fe_quasistatic_C1_fine_step1500000_pre_vel_extend",
            "out-cantilever_fe_quasistatic_C1_fine",
        ),
        (
            "out-cantilever_fe_static_refined_C2_step1500000_pre_vel_extend",
            "out-cantilever_fe_static_refined_C2",
        ),
        (
            "out-cantilever_fe_static_refined_C3_step1500000_pre_vel_extend",
            "out-cantilever_fe_static_refined_C3",
        ),
    ]
    for src_n, dst_n in restores:
        src, dst = ROOT / src_n, ROOT / dst_n
        if dst.exists():
            print("dst already exists, skip restore", dst_n)
            continue
        if src.exists():
            src.rename(dst)
            print("restored", src_n, "->", dst_n)
        else:
            print("MISSING archive", src_n)

    # Revert *step to 1500000 to match frozen outs
    for name in [
        "cantilever_fe_quasistatic_C1_fine.inp",
        "cantilever_fe_static_refined_C2.inp",
        "cantilever_fe_static_refined_C3.inp",
    ]:
        p = ROOT / name
        text = p.read_text(encoding="utf-8", errors="replace")
        if "*step 5500000" in text:
            p.write_text(text.replace("*step 5500000", "*step 1500000"), encoding="utf-8")
            print("reverted step", name)

    OUTV.mkdir(exist_ok=True)
    freeze = """Cantilever verification FROZEN (user decision 2026-09-24)

Pure FEM refined (1.5e6 steps, t~0.67 s):
  Displacement tip |e|<=10%: C1/C2/C3 = PASS
    C1 -6.325%, C2 -5.517%, C3 -5.245%
  Drift gate: C1/C2/C3 = PASS
  Velocity |Vy|<1e-3 m/s: C1/C2/C3 = FAIL
  DO NOT write: full quasistatic PASS for Pure FEM refined.

Reason:
  Fine-mesh explicit dt is smaller; 1.5e6 steps reach only ~0.67 s vs ~2.4 s
  reference quasistatic window. Drift is already tiny (um-scale window change),
  so P-Uy validation is closed. Strict velocity gate is NOT closed.
  5.5e6 extend stopped by user; incomplete attempt archived.

Partitioned FEM-DEM (frozen earlier):
  Displacement C1/C2/C3 = PASS (+5.725%, +5.587%, +4.253%)
  Quasistatic (incl. velocity) = PASS

Official tip gate: |e_tip|<=10%
  Pure FEM refined = 3/3 PASS
  Partitioned = 3/3 PASS

Reaction = UNVERIFIED
Energy = UNAVAILABLE

Wording for reports:
  Displacement response is stable, but due to the significantly smaller
  critical time step of the refined explicit mesh, tip velocity has not
  yet fallen below the preset 1e-3 m/s within the current compute window.
  Therefore Pure FEM refined passes the displacement accuracy check, while
  the strict velocity-type quasistatic criterion remains unclosed.
"""
    (OUTV / "cantilever_FROZEN.txt").write_text(freeze, encoding="utf-8")

    # Update summary wording
    summ = OUTV / "summary_refined_FE.txt"
    if summ.exists():
        extra = (
            "\nFROZEN wording update:\n"
            "Displacement 3/3 PASS; Drift 3/3 PASS; Velocity 3/3 FAIL.\n"
            "Do NOT call Pure FEM refined fully quasistatic PASS.\n"
            "5.5M extend aborted; official outs are step=1500000.\n"
        )
        summ.write_text(summ.read_text(encoding="utf-8") + extra, encoding="utf-8")

    audit = OUTV / "quasistatic_velocity_audit.txt"
    if audit.exists():
        audit.write_text(
            audit.read_text(encoding="utf-8")
            + "\nUser freeze: STOP 5.5M extend. Decision overridden to NO FURTHER RERUN.\n"
            "Official QS label = DRIFT_PASS + VELOCITY_FAIL (not full QS PASS).\n",
            encoding="utf-8",
        )

    print("wrote", OUTV / "cantilever_FROZEN.txt")
    print("done")


if __name__ == "__main__":
    main()
