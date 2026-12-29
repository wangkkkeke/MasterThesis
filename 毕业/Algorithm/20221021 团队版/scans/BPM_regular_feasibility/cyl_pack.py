# -*- coding: utf-8 -*-
"""纯 Python 圆柱域无序密实单分散颗粒堆积生成器（Lubachevsky-Stillinger 集体重排，零 numpy 依赖）。"""
import math
import random


def _cell_pairs(pos, rcut):
    grid = {}
    for i, (x, y, z) in enumerate(pos):
        grid.setdefault((int(math.floor(x / rcut)), int(math.floor(y / rcut)), int(math.floor(z / rcut))), []).append(i)
    pairs = []
    offs = [(dx, dy, dz) for dx in (-1, 0, 1) for dy in (-1, 0, 1) for dz in (-1, 0, 1)]
    rc2 = rcut * rcut
    for key, ids in grid.items():
        kx, ky, kz = key
        for dx, dy, dz in offs:
            nb = grid.get((kx + dx, ky + dy, kz + dz))
            if not nb:
                continue
            for i in ids:
                xi, yi, zi = pos[i]
                for j in nb:
                    if j <= i:
                        continue
                    xj, yj, zj = pos[j]
                    ddx, ddy, ddz = xi - xj, yi - yj, zi - zj
                    if ddx * ddx + ddy * ddy + ddz * ddz < rc2:
                        pairs.append((i, j))
    return pairs


def _project_cyl(pos, rc_lim, zlo, zhi):
    for p in pos:
        rho = math.hypot(p[0], p[1])
        if rho > rc_lim and rho > 1e-18:
            s = rc_lim / rho
            p[0] *= s
            p[1] *= s
        if p[2] < zlo:
            p[2] = zlo
        elif p[2] > zhi:
            p[2] = zhi


def _relax(pos, r_cur, rc_lim, zlo, zhi, iters, omega=0.8, pair_every=3):
    n = len(pos)
    pairs = None
    maxov = 0.0
    target = 2.0 * r_cur
    t2 = target * target
    for it in range(iters):
        if it % pair_every == 0 or pairs is None:
            pairs = _cell_pairs(pos, 2.05 * r_cur)
        if not pairs:
            return 0.0
        acc = [[0.0, 0.0, 0.0] for _ in range(n)]
        maxov = 0.0
        for i, j in pairs:
            dx = pos[i][0] - pos[j][0]
            dy = pos[i][1] - pos[j][1]
            dz = pos[i][2] - pos[j][2]
            l2 = dx * dx + dy * dy + dz * dz
            if l2 > t2 or l2 < 1e-24:
                continue
            l = math.sqrt(l2)
            ov = target - l
            rel = ov / target
            if rel > maxov:
                maxov = rel
            k = 0.5 * omega * (ov / l)
            cx, cy, cz = dx * k, dy * k, dz * k
            ai, aj = acc[i], acc[j]
            ai[0] += cx; ai[1] += cy; ai[2] += cz
            aj[0] -= cx; aj[1] -= cy; aj[2] -= cz
        for i in range(n):
            p, a = pos[i], acc[i]
            p[0] += a[0]; p[1] += a[1]; p[2] += a[2]
        _project_cyl(pos, rc_lim, zlo, zhi)
    return maxov


def measure_cyl(pos, r):
    pairs = _cell_pairs(pos, 2.05 * r)
    mx, tot, n = 0.0, 0.0, 0
    for i, j in pairs:
        dx = pos[i][0] - pos[j][0]
        dy = pos[i][1] - pos[j][1]
        dz = pos[i][2] - pos[j][2]
        l = math.sqrt(dx * dx + dy * dy + dz * dz)
        ov = 2.0 * r - l
        if ov > 0:
            rel = ov / (2.0 * r)
            if rel > mx:
                mx = rel
            tot += rel
            n += 1
    return mx, (tot / n if n else 0.0), n


def generate_cyl(n_particles, r, rc_lim, zlo, zhi, seed=20261124, stages=120, r0frac=0.40, iters=25, verbose=True):
    rng = random.Random(seed)
    pos = []
    for _ in range(n_particles):
        rho = rc_lim * math.sqrt(rng.random())
        th = 2.0 * math.pi * rng.random()
        z = zlo + (zhi - zlo) * rng.random()
        pos.append([rho * math.cos(th), rho * math.sin(th), z])
    for s in range(stages):
        frac = r0frac + (1.0 - r0frac) * (s + 1) / stages
        rc = r * frac
        mv = iters if s < stages * 0.8 else iters * 2
        maxov = _relax(pos, rc, rc_lim, zlo, zhi, mv)
        if verbose and (s % 30 == 29 or s == stages - 1):
            print("  stage %3d/%d  r/r0=%.3f  maxov=%.5f" % (s + 1, stages, frac, maxov), flush=True)
    for _ in range(60):
        maxov = _relax(pos, r, rc_lim, zlo, zhi, 20, omega=0.6, pair_every=2)
        if maxov < 5e-5:
            break
    maxov, meanov, npair = measure_cyl(pos, r)
    r_deck = r * (1.0 - maxov)
    return pos, r_deck, (maxov, meanov, npair)
