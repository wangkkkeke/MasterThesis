# -*- coding: utf-8 -*-
import math
from collections import defaultdict
from pathlib import Path
import importlib.util

spec = importlib.util.spec_from_file_location(
    "pks", "tools/puredem_prebreak_strata_kinematics.py"
)
pks = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pks)

RD = 0.05
AX, AY = 0.5 * RD, 0.75 * RD
SH, Y0, Y1 = 0.25 * RD, 0.75 * RD, 0.98 * RD
FF = 2
SEEDS = [20260819, 20260820, 20260821, 20260822, 20260823]


def in_ell(x, y):
    return (x / AX) ** 2 + (y / AY) ** 2 <= 1 + 1e-12


def in_stem(x, y):
    return abs(x) <= SH + 1e-12 and Y0 - 1e-12 <= abs(y) <= Y1 + 1e-12


def zone(yf):
    if yf >= 0.80:
        return "outer"
    if yf >= 0.30:
        return "mid"
    return "core"


def med(a):
    a = sorted(a)
    return a[len(a) // 2] if a else float("nan")


print("V3 DEM=ellipse-only estimates from V2 step0:")
Ns, Zc, Zm, Zo, Nout, Nif, Ymax, Rms, Nstem, Ntrans2 = (
    [],
    [],
    [],
    [],
    [],
    [],
    [],
    [],
    [],
    [],
)
for seed in SEEDS:
    base = Path(f"Result/BR2_BPM_L3XBC_PUREDEM_patch_v2_brk_s{seed}u")
    _, cells, cd, _ = pks.parse_vtk_unstructured(base / "vtk/Bond_step_000000.vtk")
    ppts, _, _, ppd = pks.parse_vtk_unstructured(base / "vtk/Particle_step_000000.vtk")
    mm = [int(v) for v in ppd["motion_mode"]]
    sid = [int(v) for v in ppd["sphere_id"]]
    rad = [float(v) for v in ppd["radius"]]
    free_ell = set()
    Rsum = 0.0
    stem_only = 0
    for i in range(len(ppts)):
        x, y = ppts[i][0], ppts[i][1]
        if mm[i] != 1:
            continue
        if in_ell(x, y):
            free_ell.add(sid[i])
            Rsum += rad[i]
        elif in_stem(x, y):
            stem_only += 1
    Rmean = Rsum / len(free_ell)
    h2 = 2.0 * Rmean
    # transition = polar collar outside ellipse, |x|<=SH, AY <= |y| <= AY+h2
    n_trans = 0
    for i in range(len(ppts)):
        x, y = ppts[i][0], ppts[i][1]
        if mm[i] != 1:
            continue
        if in_ell(x, y):
            continue
        if abs(x) <= SH + 1e-12 and AY - 1e-12 <= abs(y) <= AY + h2 + 1e-12:
            n_trans += 1
    ptype = cd["bond_pair_type"]
    act = cd["bond_active"]
    adj = defaultdict(set)
    n_pf = 0
    for k, ids in enumerate(cells):
        if int(act[k]) != 1 or len(ids) < 2:
            continue
        i, j = ids[0], ids[1]
        si, sj = sid[i], sid[j]
        if int(ptype[k]) == FF:
            if si in free_ell and sj in free_ell:
                adj[si].add(sj)
                adj[sj].add(si)
        else:
            if (si in free_ell) != (sj in free_ell):
                n_pf += 1
    zc = {"core": [], "mid": [], "outer": []}
    iface = 0
    ys = []
    for i in range(len(ppts)):
        s = sid[i]
        if s not in free_ell:
            continue
        x, y = ppts[i][0], ppts[i][1]
        ys.append(abs(y))
        zc[zone(abs(y) / RD)].append(len(adj[s]))
        rho = math.sqrt((x / AX) ** 2 + (y / AY) ** 2)
        if rho >= 0.85:
            iface += 1
    print(
        seed,
        "N",
        len(free_ell),
        "Zc/m/o",
        med(zc["core"]),
        med(zc["mid"]),
        med(zc["outer"]),
        "n_out",
        len(zc["outer"]),
        "iface085",
        iface,
        "PF",
        n_pf,
        "ymax/Rd",
        max(ys) / RD,
        "Rmean",
        f"{Rmean:.4e}",
        "stem_only",
        stem_only,
        "trans2R",
        n_trans,
    )
    Ns.append(len(free_ell))
    Zc.append(med(zc["core"]))
    Zm.append(med(zc["mid"]))
    Zo.append(med(zc["outer"]))
    Nout.append(len(zc["outer"]))
    Nif.append(iface)
    Ymax.append(max(ys) / RD)
    Rms.append(Rmean)
    Nstem.append(stem_only)
    Ntrans2.append(n_trans)

print(
    "MEAN N_free",
    sum(Ns) / 5,
    "Z",
    sum(Zc) / 5,
    sum(Zm) / 5,
    sum(Zo) / 5,
    "n_out",
    sum(Nout) / 5,
    "iface",
    sum(Nif) / 5,
    "ymax/Rd",
    sum(Ymax) / 5,
    "R",
    sum(Rms) / 5,
    "stem",
    sum(Nstem) / 5,
    "trans2R",
    sum(Ntrans2) / 5,
)
print(
    "h=1R,2R in Rd:",
    sum(Rms) / 5 / RD,
    2 * sum(Rms) / 5 / RD,
)
