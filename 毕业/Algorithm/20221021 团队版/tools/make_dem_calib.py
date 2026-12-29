# 生成纯 DEM 宏观强度标定算例：单轴压缩 (ucs) / 巴西劈裂 (bts)，FEM 刚性压板位移加载。
# 用法: python tools/make_dem_calib.py ucs 0.025 150000
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
R = 0.0028
D = 2 * R
GAP = 2e-5
PLATE_T = 0.01
PLATE_MARGIN = 0.014
PLATE_N = 12

PARTICLE_MAT = (
    "3,2300,1.0,-3,0.0056,3.2e7,-6,1.6e7,0.577,-9,0.2,5e6,0.2,-13,-14,-15,-16,-17,-18,-19,-20,"
    "-21,-22,-23,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,"
)
PLATE_MAT = (
    "11,7800,2e+09,0.3,1.5e+09,1.5e+09,0,-7,1e-12,1e-12,1e-12,0,0,0,-14,1.0,0.2,1.0,0,-19,3.0,3.0,3.0,"
    "0,0,0,-26,800,5e-6,1000,-30,3,3,3,0,0,0,-37,0.6e-6,-39,-40,-41,-42,-43,-44,\n"
    "-10,200e6,30,100e6,1e15,200e9,200e9,2,10,-9,1e-4,0.1e-4,5e-4,-13,1000,-15,20000,0.001,-18,20000,"
    "10,-21,1000,0.001,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,\n"
    "1,1.6666667e+09,7.6923077e+08" + ",0" * 37 + ",\n"
)
CONTROL = """*GravitAcc
0,0,0,
*AdaptConvertCriterion
0
*DamageCriticalValue
2
*FixBoundary=plate_bot
1,0,-1,-2,-3,-4,-5,
*FixBoundary=plate_bot
2,0,-1,-2,-3,-4,-5,
*FixBoundary=plate_bot
3,0,-1,-2,-3,-4,-5,
*FixBoundary=plate_top
1,0,-1,-2,-3,-4,-5,
*FixBoundary=plate_top
2,{vy},-1,-2,-3,-4,-5,
*FixBoundary=plate_top
3,0,-1,-2,-3,-4,-5,
*MonitorNode=plate_top
1,-1,-2,-3,-4,-5,-6,-7,
*MonitorNode=plate_bot
1,-1,-2,-3,-4,-5,-6,-7,
*UpdateMonitorDataFrequency
200
*DampNode
2,0,0.25,
*CalulationType
1
*TotalOrIncrementMethod
1
*NumTHMpStep
0,0,1
*DectionContactForce
1
*ContactDetectionAlgorithm
24
*MaxCellNum
1,0,-2,-3,-4,-5,-6,
*MaxContactNumber1Elem
0,400,-2,-3,-4,-5,-6,
*DampStrainRate
0,0,-2,-3,-4,-5,-6,
*OutRestoreFileFrequency
1000000
*OutResultFileFrequency
{vtkfreq}
*OutPostFormat
vtk
*OutContinuumStresFileFrequency
1000000
*UpdateConsoleResultFrequency
1000
*TimeStepSize
0,1e5,1e-2,-3,1e-2,1e-5,-6,4e-07,-8,1e2,-10,1e15,-12,4e-07,-15,4e-07,-17,-18,
*setAccuracy
1e-15
*Begin
*step {nstep}
*End
"""


def particles(test: str):
    pts = []
    if test == "ucs":
        for i in range(10):
            for j in range(20):
                for k in range(10):
                    pts.append((R + i * D, R + j * D, R + k * D))
        return pts
    rc = 10 * D - R
    xc = yc = 10 * D
    for i in range(20):
        for j in range(20):
            x, y = R + i * D, R + j * D
            if (x - xc) ** 2 + (y - yc) ** 2 <= rc * rc + 1e-12:
                for k in range(10):
                    pts.append((x, y, R + k * D))
    return pts


def box_mesh(x0, x1, y0, y1, z0, z1, nid0, eid0):
    nx, ny, nz = PLATE_N, 1, PLATE_N
    nodes, elems = [], []
    idx = {}
    for i in range(nx + 1):
        for j in range(ny + 1):
            for k in range(nz + 1):
                nid = nid0 + len(nodes)
                idx[i, j, k] = nid
                nodes.append((nid, x0 + (x1 - x0) * i / nx, y0 + (y1 - y0) * j / ny, z0 + (z1 - z0) * k / nz))
    coord = {n[0]: n[1:] for n in nodes}
    kuhn = [
        ((0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1)),
        ((0, 0, 0), (1, 1, 0), (0, 1, 0), (1, 1, 1)),
        ((0, 0, 0), (0, 1, 0), (0, 1, 1), (1, 1, 1)),
        ((0, 0, 0), (0, 1, 1), (0, 0, 1), (1, 1, 1)),
        ((0, 0, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1)),
        ((0, 0, 0), (1, 0, 1), (1, 0, 0), (1, 1, 1)),
    ]
    for i in range(nx):
        for j in range(ny):
            for k in range(nz):
                for tet in kuhn:
                    v = [idx[i + a, j + b, k + c] for a, b, c in tet]
                    p = [coord[n] for n in v]
                    a = [p[1][m] - p[0][m] for m in range(3)]
                    b = [p[2][m] - p[0][m] for m in range(3)]
                    c = [p[3][m] - p[0][m] for m in range(3)]
                    vol = (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
                           + a[2] * (b[0] * c[1] - b[1] * c[0]))
                    if vol < 0:
                        v[2], v[3] = v[3], v[2]
                    elems.append((eid0 + len(elems), *v))
    return nodes, elems


def write_ids(fh, ids):
    ids = list(ids)
    for a in range(0, len(ids), 10):
        fh.write(", ".join(str(x) for x in ids[a:a + 10]) + ", \n")


def main():
    if len(sys.argv) not in (4, 5, 6) or sys.argv[1] not in ("ucs", "bts"):
        raise SystemExit("usage: make_dem_calib.py ucs|bts <v m/s> <nstep> [vtk_freq] [stem_suffix]")
    test, v, nstep = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
    vtkfreq = int(sys.argv[4]) if len(sys.argv) >= 5 else 5000
    suffix = sys.argv[5] if len(sys.argv) == 6 else ""
    pts = particles(test)
    xs = [p[0] for p in pts]; ys = [p[1] for p in pts]; zs = [p[2] for p in pts]
    xmin, xmax = min(xs) - R, max(xs) + R
    ymin, ymax = min(ys) - R, max(ys) + R
    zmin, zmax = min(zs) - R, max(zs) + R
    px0, px1 = xmin - PLATE_MARGIN, xmax + PLATE_MARGIN
    pz0, pz1 = zmin - PLATE_MARGIN, zmax + PLATE_MARGIN
    nb, eb = box_mesh(px0, px1, ymin - GAP - PLATE_T, ymin - GAP, pz0, pz1, 1, 1)
    nt, et = box_mesh(px0, px1, ymax + GAP, ymax + GAP + PLATE_T, pz0, pz1, len(nb) + 1, len(eb) + 1)

    tag = f"{v:g}".replace("0.", "").replace(".", "")
    stem = f"dem_calib_{test}_v{tag}{suffix}"
    dst = ROOT / f"{stem}.inp"
    with dst.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(f"// pure DEM calibration {test}: SC lattice d=5.6mm, rigid FEM plates, top vy=-{v} m/s, {nstep} steps\n")
        fh.write("*NODE\n")
        for n in nb + nt:
            fh.write(f"{n[0]}, {n[1]:.10g}, {n[2]:.10g}, {n[3]:.10g}\n")
        fh.write("*ELEMENT, type=C3D4, ELSET=Volume1\n")
        for e in eb + et:
            fh.write(f"{e[0]}, {e[1]}, {e[2]}, {e[3]}, {e[4]}\n")
        for name, ee, nn in (("plate_bot", eb, nb), ("plate_top", et, nt)):
            fh.write(f"*ELSET,ELSET={name}\n"); write_ids(fh, (e[0] for e in ee))
            fh.write(f"*NSET,NSET={name}\n"); write_ids(fh, (n[0] for n in nn))
        for name in ("plate_bot", "plate_top"):
            fh.write(f"*Material={name}\n{PLATE_MAT}")
        fh.write(f"*MaterialParticle\n{PARTICLE_MAT}\n*ParticleElement\n")
        for p in pts:
            fh.write(f"{p[0]:.8f},{p[1]:.8f},{p[2]:.8f},{R},0,0,0,0,0,-9,\n")
        fh.write(CONTROL.format(vy=f"{-v:g}", nstep=nstep, vtkfreq=vtkfreq))

    h, wx, wz = ymax - ymin, xmax - xmin, zmax - zmin
    print(f"{dst.name}: particles {len(pts)} plate nodes {len(nb)+len(nt)} tets {len(eb)+len(et)}")
    print(f"sample x {xmin:.4f}-{xmax:.4f} y {ymin:.4f}-{ymax:.4f} z {zmin:.4f}-{zmax:.4f}  H {h:.4f} W {wx:.4f} T {wz:.4f}")
    print(f"plate gap {GAP} m, top travel {v*nstep*4e-7*1000:.3f} mm")


if __name__ == "__main__":
    main()
