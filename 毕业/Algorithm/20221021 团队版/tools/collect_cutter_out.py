# 在工作站上把滚刀输出收成一个小包。不删除原文件。
# 用法（在算例目录或 out 目录的上一级执行）:
#   python collect_cutter_out.py
#   python collect_cutter_out.py out-disc_cutter_roll_dem_leftcut
# 生成 leftcut_collect.zip 和 leftcut_summary.csv。
from __future__ import annotations

import csv
import sys
import zipfile
from pathlib import Path

KEEP_EVERY = 10000
STEM_HINT = "disc_cutter_roll_dem_leftcut"


def find_out(arg: str | None) -> Path:
    if arg:
        p = Path(arg)
        if not p.is_dir():
            raise SystemExit(f"找不到目录: {p}")
        return p
    direct = Path(f"out-{STEM_HINT}")
    if direct.is_dir():
        return direct
    hits = sorted(Path(".").glob(f"out-*{STEM_HINT}*"))
    hits = [p for p in hits if p.is_dir()]
    if len(hits) == 1:
        return hits[0]
    if not hits:
        raise SystemExit("当前目录下没有 out-disc_cutter_roll_dem_leftcut。请把该目录路径作为参数传入。")
    raise SystemExit("匹配到多个输出目录，请指定一个:\n" + "\n".join(str(p) for p in hits))


def step_of(path: Path) -> int:
    return int(path.stem.rsplit("-", 1)[-1])


def bond_broken(path: Path) -> tuple[int, int]:
    n = 0
    broken = 0
    mode = None
    with path.open(encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith("CELL_DATA"):
                n = int(line.split()[1])
                continue
            if line.startswith("SCALARS broken"):
                mode = "lookup"
                continue
            if mode == "lookup":
                mode = "flags"
                continue
            if mode == "flags":
                if line.startswith("SCALARS") or line.startswith("CELL"):
                    break
                s = line.strip()
                if s and s[0] != "L":
                    broken += int(float(s) != 0)
    return n, broken


def particle_box(path: Path) -> tuple[int, float, float, float, float]:
    with path.open(encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith("POINTS"):
                n = int(line.split()[1])
                break
        else:
            raise SystemExit(f"没有 POINTS: {path.name}")
        xmin = ymin = 1e99
        xmax = ymax = -1e99
        for _ in range(n):
            x, y = (float(v) for v in fh.readline().split()[:2])
            xmin = min(xmin, x)
            xmax = max(xmax, x)
            ymin = min(ymin, y)
            ymax = max(ymax, y)
    return n, xmin, xmax, ymin, ymax


def choose(steps: list[int]) -> list[int]:
    if not steps:
        return []
    have = set(steps)
    last = steps[-1]
    targets = {1, last}
    t = KEEP_EVERY
    while t < last:
        targets.add(t)
        t += KEEP_EVERY
    targets.add(last)
    picked = []
    for t in sorted(targets):
        if t in have:
            picked.append(t)
            continue
        near = min(steps, key=lambda s: (abs(s - t), s))
        if near not in picked and abs(near - t) <= KEEP_EVERY:
            picked.append(near)
    return sorted(set(picked))


def main() -> None:
    out = find_out(sys.argv[1] if len(sys.argv) > 1 else None)
    bonds = sorted(out.glob("*-dem-bonds-*.vtk"), key=step_of)
    parts = {step_of(p): p for p in out.glob("*-dem-particles-*.vtk")}
    if not bonds:
        raise SystemExit(f"{out} 里没有 dem-bonds vtk")
    steps = [step_of(p) for p in bonds]
    keep = choose(steps)
    bond_of = {step_of(p): p for p in bonds}

    rows = []
    print(f"输出目录: {out.resolve()}")
    print(f"粘结帧 {len(bonds)}，保留 {len(keep)} 帧: {keep[0]} … {keep[-1]}")
    for i, step in enumerate(keep, 1):
        nb, nbroken = bond_broken(bond_of[step])
        if step in parts:
            np_, xmin, xmax, ymin, ymax = particle_box(parts[step])
        else:
            np_, xmin, xmax, ymin, ymax = 0, float("nan"), float("nan"), float("nan"), float("nan")
        rows.append((step, np_, nb, nbroken, xmin, xmax, ymin, ymax))
        print(f"  [{i}/{len(keep)}] step {step}: particles {np_}, bonds {nb}, broken {nbroken}, ymin {ymin:.5f}")

    summary = out.parent / "leftcut_summary.csv"
    with summary.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["step", "n_particles", "n_bonds", "n_broken", "xmin", "xmax", "ymin", "ymax"])
        w.writerows(rows)

    zpath = out.parent / "leftcut_collect.zip"
    small = []
    for pat in ("zMonitor-Node-*.csv", "zConsolePrint-*.dat", "zmhis.csv", "z-time-step.dat"):
        small.extend(out.glob(pat))
    with zipfile.ZipFile(zpath, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.write(summary, summary.name)
        for p in small:
            zf.write(p, p.name)
        for step in keep:
            zf.write(bond_of[step], bond_of[step].name)
            if step in parts:
                zf.write(parts[step], parts[step].name)
    mb = zpath.stat().st_size / 1e6
    print(f"摘要: {summary.resolve()}")
    print(f"压缩包: {zpath.resolve()}  ({mb:.1f} MB)")
    print("原输出目录没有删除。把 leftcut_collect.zip 和 leftcut_summary.csv 拷回来即可。")


if __name__ == "__main__":
    main()
