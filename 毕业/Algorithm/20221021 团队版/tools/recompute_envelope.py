# 用修正后的断键判据（CELL_DATA/SCALARS broken 标志）重算破坏包络 CSV。
# 背景：cut_envelope_watch.py 曾用"键从 bonds VTK 中消失"判裂，而求解器保留已断键条目并置 broken=1，
#       导致 damage_envelope.csv 全程 n_broken_bonds=0（错误）。本脚本对现存帧做一次性回填。
# 用法: python tools/recompute_envelope.py [stem] [--out DIR] [--x0 X] [--dt D] [--vx V] [--surf Y]
from __future__ import annotations

import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cut_envelope_watch import read_points, read_vel_mass, read_bond_edges, motion  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]

FIELDS = [
    "step", "x_tip", "n_particles", "mass", "n_bonds", "n_broken_bonds",
    "N_broken_particles", "dy_max", "dz_max", "xi_min", "xi_max",
    "y_CM", "Vcm_x", "Vcm_y", "Vcm_z", "Vcm_abs", "Vrel_rms",
    "n_front_x0", "n_bottom", "n_far",
]


def main() -> None:
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opt = {}
    for i, a in enumerate(sys.argv[1:]):
        if a.startswith("--") and i + 1 < len(sys.argv):
            opt[a] = sys.argv[i + 1]
    stem = args[0] if args else "disc_cutter_roll_dem_cut_vp0025"
    out = Path(opt.get("--out", ROOT / f"out-{stem}"))
    x0 = float(opt.get("--x0", 0.055))
    dt = float(opt.get("--dt", 4e-7))
    vx = float(opt.get("--vx", 3.0))
    surf = float(opt.get("--surf", 0.075))

    p1 = out / f"{stem}-dem-particles-1.vtk"
    b1 = out / f"{stem}-dem-bonds-1.vtk"
    if not (p1.exists() and b1.exists()):
        raise SystemExit(f"missing frame 1 in {out}")
    xyz0 = read_points(p1)
    bonds0, _, _ = read_bond_edges(b1, xyz0)

    steps = sorted(int(f.stem.rsplit("-", 1)[-1])
                   for f in out.glob(f"{stem}-dem-bonds-*.vtk"))
    rows = []
    for step in steps:
        bp = out / f"{stem}-dem-bonds-{step}.vtk"
        pp = out / f"{stem}-dem-particles-{step}.vtk"
        if not pp.exists():
            print(f"  skip {step}: no particles frame")
            continue
        par = read_points(pp)
        edges, nb, broken_flag = read_bond_edges(bp, par)
        broken = broken_flag | (bonds0 - edges)
        damaged = {i for e in broken for i in e}
        x_tip = x0 + step * dt * vx
        if damaged:
            xs = [xyz0[i][0] for i in damaged]
            ys = [xyz0[i][1] for i in damaged]
            zs = [xyz0[i][2] for i in damaged]
            xi = [x - x_tip for x in xs]
            dy = surf - min(ys)
            dz = max(abs(z) for z in zs)
            xi_min, xi_max = min(xi), max(xi)
            n_front = sum(x < 0.008 for x in xs)
            n_bottom = sum(y < 0.004 for y in ys)
            n_far = sum(abs(x - x_tip) > 0.12 for x in xs)
        else:
            dy = dz = xi_min = xi_max = 0.0
            n_front = n_bottom = n_far = 0
        vel, mass = read_vel_mass(pp)
        m, cy, v_x, v_y, v_z, vcm, vrel = motion(par, vel, mass)
        rows.append([
            step, f"{x_tip:.6f}", len(par), f"{m:.6f}", nb, len(broken), len(damaged),
            f"{dy:.6e}", f"{dz:.6e}", f"{xi_min:.6e}", f"{xi_max:.6e}",
            f"{cy:.6f}", f"{v_x:.6e}", f"{v_y:.6e}", f"{v_z:.6e}", f"{vcm:.6e}",
            f"{vrel:.6e}", n_front, n_bottom, n_far,
        ])
        print(f"  step {step:7d}  bonds {nb:6d}  broken {len(broken):5d} "
              f"({len(broken)/nb*100:5.2f}%)  particles {len(damaged):5d}")

    csv_path = out / "damage_envelope.csv"
    if csv_path.exists():
        bak = out / "damage_envelope.csv.bak_wrong_criterion"
        csv_path.replace(bak)
        print(f"old csv backed up -> {bak.name}")
    with csv_path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(FIELDS)
        w.writerows(rows)
    print(f"wrote {csv_path} ({len(rows)} rows)")


if __name__ == "__main__":
    main()
