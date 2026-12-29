# -*- coding: utf-8 -*-
"""统计若干帧 DEM 粘结的断键数与断键位置（只读必要字段）。"""
import io
import sys

import numpy as np

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

ROOT = r"2026-10-02-FemDem-三维FEM-DEM\out-"


def field(tokens, name, n):
    """从 VTK token 列表中取出标量场的前 n 个值。"""
    j = 0
    while True:
        j = tokens.index("SCALARS", j)
        if tokens[j + 1] == name:
            break
        j += 1
    k = tokens.index("LOOKUP_TABLE", j) + 2
    return np.array(tokens[k:k + n], dtype=float)


def main(case, steps):
    base = ROOT + case + r"\brazil_lat_s11-dem-bonds-"
    prev = -1
    for step in steps:
        path = base + str(step) + ".vtk"
        try:
            tok = open(path, errors="ignore").read().split()
        except FileNotFoundError:
            print("step %d: 文件缺失" % step)
            continue
        nb = int(tok[tok.index("POINTS") + 1]) // 2
        br = field(tok, "broken", nb).astype(int)
        nk = int(br.sum())
        line = "step %6d: 断键 %5d/%d (%5.2f%%)" % (step, nk, nb, 100.0 * nk / nb)
        if nk and nk != prev:
            idx = tok.index("POINTS")
            P = np.array(tok[idx + 3:idx + 3 + 6 * nb], dtype=float).reshape(2 * nb, 3)
            m = (P[0::2] + P[1::2])[br == 1] / 2.0
            line += "  上压板区 %d / 下压板区 %d / 侧边 %d / 中部 %d" % (
                int((m[:, 1] > 20e-3).sum()),
                int((m[:, 1] < -20e-3).sum()),
                int((np.abs(m[:, 0]) > 8e-3).sum()),
                int(((np.abs(m[:, 0]) <= 8e-3) & (np.abs(m[:, 1]) <= 20e-3)).sum()),
            )
            del P, m
        print(line)
        prev = nk
        del tok


if __name__ == "__main__":
    case = sys.argv[1]
    steps = [int(s) for s in sys.argv[2:]]
    main(case, steps)
