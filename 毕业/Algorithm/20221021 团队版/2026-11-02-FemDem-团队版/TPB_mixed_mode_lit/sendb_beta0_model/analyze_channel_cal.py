# -*- coding: utf-8 -*-
import csv
from pathlib import Path

mon = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\2026-11-02-FemDem-团队版\out-SENDB_beta0_channel_cal")


def load(name):
    rows = []
    with open(mon / name, encoding="utf-8", errors="replace") as f:
        for row in csv.DictReader(f):
            clean = {k.strip(): v.strip() if isinstance(v, str) else v for k, v in row.items()}
            rows.append(
                {
                    k: int(float(clean[k]))
                    if k in ("nhcstep", "ncmstep")
                    else float(clean[k])
                    for k in clean
                }
            )
    return rows


L = load("zMonitor-Node-load_head.csv")
A = load("zMonitor-Node-support_L.csv")
B = load("zMonitor-Node-support_R.csv")
assert len(L) == len(A) == len(B)
n = len(L)
print("n_samples", n)
print("keys", list(L[0].keys()))


def col(row, *cands):
    for c in cands:
        if c in row:
            return row[c]
    raise KeyError(cands)


tkey = next(k for k in L[0] if "t_mech" in k or k.startswith("t"))
uykey = next(k for k in L[0] if k.startswith("Uy"))
vykey = next(k for k in L[0] if k.startswith("Vy"))
fykey = next(k for k in L[0] if k.startswith("Fy"))
wykey = next(k for k in L[0] if k.startswith("Wy"))
print("t_end", L[-1][tkey], "Uy_load", L[-1][uykey], "Vy", L[-1][vykey])

idxs = [0, min(49, n - 1), min(499, n - 1), n // 4, n // 2, 3 * n // 4, n - 1]
print(
    "step,t,Fy_load,Fy_L,Fy_R,sum_sup,bal=load+sum_sup,"
    "eta=|load+sum|/max(|load|,|sum|),|load|/|sum|"
)
for i in idxs:
    fl, fsL, fsR = L[i][fykey], A[i][fykey], B[i][fykey]
    s = fsL + fsR
    bal = fl + s
    mx = max(abs(fl), abs(s), 1e-30)
    eta = abs(bal) / mx
    ratio = abs(fl) / abs(s) if abs(s) > 1e-30 else float("nan")
    print(
        f"{L[i]['nhcstep']},{L[i][tkey]:.4e},{fl:.4e},{fsL:.4e},"
        f"{fsR:.4e},{s:.4e},{bal:.4e},{eta:.4f},{ratio:.4f}"
    )

cut = int(0.8 * n)
etas, ratios, asym = [], [], []
for i in range(cut, n):
    fl, fsL, fsR = L[i][fykey], A[i][fykey], B[i][fykey]
    s = fsL + fsR
    etas.append(abs(fl + s) / max(abs(fl), abs(s), 1e-30))
    ratios.append(abs(fl) / abs(s) if abs(s) > 1e-30 else float("nan"))
    asym.append(abs(fsL - fsR) / max(abs(fsL) + abs(fsR), 1e-30))

print(
    "last20pct: Fy_load mean",
    sum(L[i][fykey] for i in range(cut, n)) / (n - cut),
)
print(
    "last20pct: Fy_sum_sup mean",
    sum(A[i][fykey] + B[i][fykey] for i in range(cut, n)) / (n - cut),
)
print("last20pct: eta mean/min/max", sum(etas) / len(etas), min(etas), max(etas))
print(
    "last20pct: |load|/|sum| mean/min/max",
    sum(ratios) / len(ratios),
    min(ratios),
    max(ratios),
)
print("last20pct: LR asym mean", sum(asym) / len(asym))
print("Wy_load all_zero", all(r[wykey] == 0 for r in L))
print("end Fy_load,Fy_L,Fy_R", L[-1][fykey], A[-1][fykey], B[-1][fykey])
print("end bal load+L+R", L[-1][fykey] + A[-1][fykey] + B[-1][fykey])
