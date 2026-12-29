# -*- coding: utf-8 -*-
import csv
import math
import sys
from pathlib import Path
import importlib.util

sys.stdout.reconfigure(encoding="utf-8")
spec = importlib.util.spec_from_file_location(
    "pks", "tools/puredem_prebreak_strata_kinematics.py"
)
pks = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pks)
sp = importlib.util.spec_from_file_location(
    "pfa", "tools/puredem_patch_field_audit.py"
)
pfa = importlib.util.module_from_spec(sp)
sp.loader.exec_module(pfa)

RD = 0.05
FT = 500.0
FF = 2
BAND = 0.0175
FAIR = 0.75
Y_BINS = [
    ("y00_20", 0, 0.2),
    ("y20_40", 0.2, 0.4),
    ("y40_60", 0.4, 0.6),
    ("y60_80", 0.6, 0.8),
    ("y80_100", 0.8, 1.01),
]
CORE = ("y00_20", "y20_40")
OUTER = ("y60_80", "y80_100")
th = pfa.theory_flat()


def pct(xs, p):
    if not xs:
        return float("nan")
    s = sorted(xs)
    k = (len(s) - 1) * p
    i = int(math.floor(k))
    j = min(i + 1, len(s) - 1)
    w = k - i
    return s[i] * (1 - w) + s[j] * w


def bin_name(ay):
    for n, lo, hi in Y_BINS:
        if lo <= ay < hi:
            return n
    return Y_BINS[-1][0]


def metrics(base, step):
    bp = base / f"vtk/Bond_step_{step:06d}.vtk"
    pts, cells, cd, _ = pks.parse_vtk_unstructured(bp)
    ptype = cd.get("bond_pair_type", [0] * len(cells))
    active = cd.get("bond_active", [1] * len(cells))
    fns = cd.get("bond_fn", [0.0] * len(cells))
    bonds = []
    for k, ids in enumerate(cells):
        if int(ptype[k]) != FF or int(active[k]) != 1 or len(ids) < 2:
            continue
        x0, y0, _ = pts[ids[0]]
        x1, y1, _ = pts[ids[1]]
        mx, my = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
        yf = abs(my) / RD
        if yf > FAIR:
            continue
        if abs(mx) > BAND:
            continue
        fn = float(fns[k])
        if fn <= 0:
            continue
        bonds.append(dict(bn=bin_name(yf), ratio=fn / FT, top=my >= 0))
    p95 = {
        n: pct([b["ratio"] for b in bonds if b["bn"] == n], 0.95)
        for n, _, _ in Y_BINS
    }
    vals = [v for v in p95.values() if v == v]
    mxv = max(vals) if vals else 1.0
    udem = {k: (v / mxv if v == v else float("nan")) for k, v in p95.items()}
    core = max((p95[k] for k in CORE if p95[k] == p95[k]), default=float("nan"))
    outer = max((p95[k] for k in OUTER if p95[k] == p95[k]), default=float("nan"))
    R_co = core / outer if outer == outer and outer > 1e-12 else float("nan")
    c = [udem[k] for k in CORE if udem[k] == udem[k]]
    o = [udem[k] for k in OUTER if udem[k] == udem[k]]
    grad = sum(o) / len(o) - sum(c) / len(c) if c and o else float("nan")
    errs = []
    for n, _, _ in Y_BINS:
        u, t = udem.get(n, float("nan")), th.get(n, float("nan"))
        if u == u and t == t:
            errs.append(abs(u - t) / max(abs(t), 1e-3))
    E = sum(errs) / len(errs) if errs else float("nan")
    top = [b for b in bonds if b["top"]]
    bot = [b for b in bonds if not b["top"]]
    mir = []
    for n, _, _ in Y_BINS:
        a = pct([b["ratio"] for b in top if b["bn"] == n], 0.95)
        b = pct([b["ratio"] for b in bot if b["bn"] == n], 0.95)
        if a == a and b == b:
            m = 0.5 * (a + b)
            if m > 1e-12:
                mir.append(abs(a - b) / m)
    mirror = sum(mir) / len(mir) if mir else float("nan")
    return R_co, E, grad, mirror, len(bonds)


print(
    f"{'tag':3} {'seed':>10} {'step':>5} {'R_co':>7} {'E_flat':>7} "
    f"{'grad':>7} {'mir':>7} {'nFF':>5}"
)
for tag in ("m0", "m1"):
    Rs, Es, Gs, Ms = [], [], [], []
    for seed in [20260819, 20260820, 20260821, 20260822, 20260823]:
        base = Path(f"Result/BR2_BPM_L3XBC_PUREDEM_Rbase_band035_{tag}_s{seed}u")
        fa = list(csv.DictReader(open(base / "report/puredem_field_audit.csv")))[-1]
        step = int(float(fa["step"]))
        R, E, g, m, n = metrics(base, step)
        print(f"{tag:3} {seed:10d} {step:5d} {R:7.3f} {E:7.3f} {g:7.3f} {m:7.3f} {n:5d}")
        Rs.append(R)
        Es.append(E)
        Gs.append(g)
        Ms.append(m)
    print(
        f"MEAN {tag}: R_co={sum(Rs)/5:.3f} E_flat={sum(Es)/5:.3f} "
        f"grad={sum(Gs)/5:.3f} mir={sum(Ms)/5:.3f}"
    )
