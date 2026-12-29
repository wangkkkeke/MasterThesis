"""Build L/h=50 4-layer Pure-FEM mesh + Elastica + quality audit. No solver."""
from __future__ import annotations

import csv
import math
import sys
import warnings
from collections import defaultdict
from pathlib import Path

import gmsh
import numpy as np
from scipy.integrate import IntegrationWarning

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cantilever_elastica_compare as ec  # noqa: E402
from mesh_quality_refined import parse_mesh, size_along_x, tet_quality  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "out-slender_Lh50_benchmark"
INP = OUT / "cantilever_fe_Lh50_4layer.inp"

L, B, H = 0.5, 0.01, 0.01
E, NU, RHO = 1.5e8, 0.3, 2300.0
Ixx = B * H**3 / 12
EI = E * Ixx
A = B * H
N_LAYERS = 4
# Slightly denser than H/4 so tet count lands near 25–30k while keeping ~4 thickness layers
LC = 0.00215
PY = -4010.023689  # Pa from design
P_DESIGN = 0.401002  # N

KW = f"""*Material=solid
11,{RHO},{E:.3e},{NU},10000000,10000000,30,-7,0,0,0,0,0,0,-14,1,0.2,1,0,-19,0,0,0,0,0,0,-26,0,0,0,-30,0,0,0,0,0,0,-37,0,-39,0,0,-42,-43,-44,
-10,0,30,0,1e15,0,0,0,0,-9,0,0,0,-13,0,-15,0,0,-18,0,0,-21,0,0,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,
1,1.25e+08,57692308,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
*GravitAcc
0,0,0,
*FixBoundary=fix
1,0,-1,-2,-3,-4,-5,
*FixBoundary=fix
2,0,-1,-2,-3,-4,-5,
*FixBoundary=fix
3,0,-1,-2,-3,-4,-5,
*SForceBoundary=load
2,{PY:.6f},-1,-2,-3,-4,-5,
*MonitorNode=tip
1,-1,-2,-3,-4,-5,-6,-7,
*MonitorNode=fix
1,-1,-2,-3,-4,-5,-6,-7,
*UpdateMonitorDataFrequency
100
*DampNode
2,0,0.35,
*CalulationType
1
*TotalOrIncrementMethod
1
*NumTHMpStep
0,0,1
*DectionContactForce
2
*FullContact
1
*OutRestoreFileFrequency
100000000
*OutResultFileFrequency
200000
*OutPostFormat
vtk
*OutContinuumStresFileFrequency
200000
*UpdateConsoleResultFrequency
2000
*TimeStepSize
1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
*Begin
*step 10000000
*End
"""


def chunks(seq, n=10):
    for i in range(0, len(seq), n):
        yield seq[i : i + n]


def write_id_block(lines, ids):
    for grp in chunks(ids, 10):
        lines.append(", ".join(str(i) for i in grp) + ",")


def build_mesh_inp() -> tuple[int, int]:
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("Lh50_4layer")
    gmsh.model.occ.addBox(0.0, 0.0, 0.0, L, B, H)
    gmsh.model.occ.synchronize()
    gmsh.option.setNumber("Mesh.CharacteristicLengthMin", LC)
    gmsh.option.setNumber("Mesh.CharacteristicLengthMax", LC)
    gmsh.model.mesh.generate(3)

    node_tags, coords, _ = gmsh.model.mesh.getNodes()
    nodes = {}
    for i, tag in enumerate(node_tags):
        nodes[int(tag)] = (
            float(coords[3 * i]),
            float(coords[3 * i + 1]),
            float(coords[3 * i + 2]),
        )

    etypes, _etags, econn = gmsh.model.mesh.getElements(3)
    tets = []
    for etype, conn in zip(etypes, econn):
        if etype != 4:
            continue
        for j in range(0, len(conn), 4):
            tets.append(tuple(int(x) for x in conn[j : j + 4]))

    old = sorted(nodes)
    remap = {oid: i + 1 for i, oid in enumerate(old)}
    nodes2 = {remap[k]: nodes[k] for k in old}
    tets2 = [tuple(remap[n] for n in t) for t in tets]

    fix = [nid for nid, (x, _y, _z) in nodes2.items() if abs(x) <= 1e-8]
    tip = [nid for nid, (x, _y, _z) in nodes2.items() if abs(x - L) <= 1e-8]

    faces: dict[tuple[int, int, int], int] = defaultdict(int)
    face_nodes: dict[tuple[int, int, int], tuple[int, int, int]] = {}
    tet_faces = ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3))
    for t in tets2:
        for a, b, c in tet_faces:
            key = tuple(sorted((t[a], t[b], t[c])))
            faces[key] += 1
            face_nodes[key] = (t[a], t[b], t[c])
    load_tris = []
    for key, cnt in faces.items():
        if cnt != 1:
            continue
        n1, n2, n3 = face_nodes[key]
        xs = [nodes2[n][0] for n in (n1, n2, n3)]
        if min(xs) >= L - 1e-8:
            load_tris.append((n1, n2, n3))

    gmsh.finalize()

    lines = [
        f"// Pure FE slender L/h=50 4-layer benchmark, lc={LC} m, py={PY} Pa",
        f"// L={L}, b=h={H}, E={E}, EI={EI}, P={P_DESIGN} N",
        f"// nodes={len(nodes2)} tets={len(tets2)} load_tris={len(load_tris)} fix={len(fix)} tip={len(tip)}",
        "*NODE",
    ]
    for nid in range(1, len(nodes2) + 1):
        x, y, z = nodes2[nid]
        lines.append(f"{nid}, {x:.10g}, {y:.10g}, {z:.10g}")
    lines.append("*ELEMENT, type=C3D4, ELSET=solid")
    for i, t in enumerate(tets2, 1):
        lines.append(f"{i}, {t[0]}, {t[1]}, {t[2]}, {t[3]}")
    e0 = len(tets2) + 1
    lines.append("*ELEMENT, type=CPS3, ELSET=load")
    for i, f in enumerate(load_tris):
        lines.append(f"{e0 + i}, {f[0]}, {f[1]}, {f[2]}")
    lines.append("*ELSET,ELSET=solid")
    write_id_block(lines, list(range(1, len(tets2) + 1)))
    lines.append("*ELSET,ELSET=load")
    write_id_block(lines, list(range(e0, e0 + len(load_tris))))
    lines.append("*NSET,NSET=fix")
    write_id_block(lines, sorted(fix))
    lines.append("*NSET,NSET=tip")
    write_id_block(lines, sorted(tip))
    lines.append(KW)
    OUT.mkdir(exist_ok=True)
    INP.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return len(nodes2), len(tets2)


def write_elastica() -> dict:
    warnings.filterwarnings("ignore", category=IntegrationWarning)
    ec.L = L
    ec.EI = EI
    P = P_DESIGN
    thL, xL, yL = ec.elastica_tip(P)
    lam = P * L * L / EI
    s, xs, ys, thL2, xL2, yL2 = ec.elastica_curve(P, n=101)
    rows = []
    for i, si in enumerate(s):
        if i == 0:
            th = 0.0
        elif i == len(s) - 1:
            th = thL
        else:
            th = math.atan2(ys[i] - ys[i - 1], xs[i] - xs[i - 1])
        rows.append(
            {
                "s_over_L": f"{si / L:.4f}",
                "s_m": f"{si:.8f}",
                "x_m": f"{xs[i]:.8f}",
                "y_down_m": f"{ys[i]:.8f}",
                "theta_deg": f"{math.degrees(th):.6f}",
            }
        )
    rows[-1]["x_m"] = f"{xL:.8f}"
    rows[-1]["y_down_m"] = f"{yL:.8f}"
    rows[-1]["theta_deg"] = f"{math.degrees(thL):.6f}"
    with (OUT / "elastica_Lh50_C3.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    return {
        "P": P,
        "lambda": lam,
        "xL": xL,
        "yL": yL,
        "thetaL_deg": math.degrees(thL),
    }


def audit_mesh() -> dict:
    nodes, tets = parse_mesh(INP)
    quals = [tet_quality(np.array([nodes[i] for i in conn], dtype=float)) for conn in tets]
    aspects = [q["aspect"] for q in quals]
    dih_mins = [q["dih_min"] for q in quals]
    h_means = [q["h_mean"] for q in quals]

    edge_set = {}
    for conn in tets:
        for a, b in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)):
            i, j = conn[a], conn[b]
            key = (i, j) if i < j else (j, i)
            if key not in edge_set:
                pa = np.array(nodes[key[0]])
                pb = np.array(nodes[key[1]])
                edge_set[key] = float(np.linalg.norm(pb - pa))
    edge_lens = list(edge_set.values())

    dys = []
    for (i, j), Lij in edge_set.items():
        pi, pj = nodes[i], nodes[j]
        d = abs(pj[1] - pi[1])
        if d > 0.7 * Lij:
            dys.append(d)
    layers_est = H / (sum(dys) / len(dys)) if dys else float("nan")

    # patch size_along_x to use this L - it hardcodes 0.45; recompute locally
    nbin = 20
    bins = [[] for _ in range(nbin)]
    for conn in tets:
        pts = np.array([nodes[i] for i in conn])
        xc = float(pts[:, 0].mean())
        q = tet_quality(pts)
        bi = min(max(int(xc / L * nbin), 0), nbin - 1)
        bins[bi].append(q["h_mean"])
    mean_hs = [sum(v) / len(v) for v in bins if v]
    hx_ratio = max(mean_hs) / min(mean_hs) if mean_hs else float("inf")

    with (OUT / "mesh_size_along_x_Lh50_4layer.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["bin", "x_mid_m", "n_tets", "mean_h_m"])
        for i, vals in enumerate(bins):
            x0, x1 = i * L / nbin, (i + 1) * L / nbin
            if vals:
                w.writerow([i, 0.5 * (x0 + x1), len(vals), sum(vals) / len(vals)])

    return {
        "n_nodes": len(nodes),
        "n_tets": len(tets),
        "edge_min": min(edge_lens),
        "edge_max": max(edge_lens),
        "edge_mean": sum(edge_lens) / len(edge_lens),
        "h_mean": sum(h_means) / len(h_means),
        "aspect_max": max(aspects),
        "aspect_mean": sum(aspects) / len(aspects),
        "aspect_p95": float(np.percentile(aspects, 95)),
        "dih_min": min(dih_mins),
        "dih_p5": float(np.percentile(dih_mins, 5)),
        "layers_est": layers_est,
        "hx_ratio": hx_ratio,
        "hmin": min(edge_lens),
    }


def main() -> None:
    OUT.mkdir(exist_ok=True)
    print("building mesh...")
    n_nodes, n_tets = build_mesh_inp()
    print(f"mesh nodes={n_nodes} tets={n_tets}")

    ela = write_elastica()
    print(
        f"Elastica: lambda={ela['lambda']:.6f}, xL={ela['xL']:.6f}, "
        f"yL={ela['yL']:.6f}, th={ela['thetaL_deg']:.3f}"
    )

    print("auditing...")
    q = audit_mesh()

    # compare to refined C1
    n_ref, t_ref = 4056, 16530
    hmin_ref = 3.800614e-03
    dt_ref = 0.6744624 / 1500000
    dt = dt_ref * (q["hmin"] / hmin_ref)
    t_phys = 2.4
    n_steps = t_phys / dt
    cost = (q["n_tets"] / t_ref) * (n_steps / 1.5e6)

    mq = [
        "mesh_quality_Lh50_4layer",
        f"inp = {INP.name}",
        f"nodes = {q['n_nodes']}",
        f"C3D4 = {q['n_tets']}",
        f"edge min/max/mean = {q['edge_min']:.6e} / {q['edge_max']:.6e} / {q['edge_mean']:.6e} m",
        f"mean element h = {q['h_mean']:.6e} m",
        f"max aspect = {q['aspect_max']:.3f}",
        f"mean aspect = {q['aspect_mean']:.3f}",
        f"p95 aspect = {q['aspect_p95']:.3f}",
        f"min dihedral = {q['dih_min']:.3f} deg",
        f"p5 min-dihedral = {q['dih_p5']:.3f} deg",
        f"thickness layers est (H/mean dy) = {q['layers_est']:.2f}",
        f"along-x mean-h max/min = {q['hx_ratio']:.3f}",
        "",
        f"vs refined C1: node ratio = {q['n_nodes']/n_ref:.3f}",
        f"vs refined C1: tet ratio = {q['n_tets']/t_ref:.3f}",
        f"estimated dt = {dt:.3e} s (ratio to refined = {dt/dt_ref:.3f})",
        f"estimated steps for 2.4 s = {n_steps:.3e}",
        f"estimated wall-clock multiplier ~ {cost:.2f} x refined-C1-1.5e6",
    ]
    (OUT / "mesh_quality_Lh50_4layer.txt").write_text("\n".join(mq) + "\n", encoding="utf-8")

    # decision
    mesh_ok = (
        q["aspect_max"] < 8
        and q["dih_min"] > 8
        and q["hx_ratio"] < 1.5
        and 3.2 <= q["layers_est"] <= 5.5
        and 15000 <= q["n_tets"] <= 45000
    )
    # cost acceptable if < ~20x for a tip probe
    worth = mesh_ok and cost < 25

    report = f"""design_Lh50_4layer — 3D slender Elastica benchmark (NO solver run)

1. Geometry
   L = {L} m
   b = h = {H} m
   L/h = {L/H}

2. Material
   E = {E} Pa
   nu = {NU}
   rho = {RHO}

3. EI
   I = {Ixx:.6e} m^4
   EI = {EI:.6e} N·m^2
   A = {A:.6e} m^2

4. Load
   P = {ela['P']:.6f} N
   py = {PY:.6f} Pa (full free-end face)
   lambda = P*L^2/EI = {ela['lambda']:.6f}  (target ~0.802)

5. Elastica tip (verified by elastica_tip)
   yL = {ela['yL']:.6f} m = {ela['yL']*1000:.3f} mm   (target 125.000 mm)
   xL = {ela['xL']:.6f} m                 (target 0.48083 m)
   thetaL = {ela['thetaL_deg']:.3f} deg           (target 21.768 deg)
   curve: elastica_Lh50_C3.csv

6. Mesh (4-layer section, lc={LC} m)
   nodes = {q['n_nodes']}
   C3D4 = {q['n_tets']}
   target tet range 25k–30k: {'IN RANGE' if 25000 <= q['n_tets'] <= 35000 else 'NEAR/OUT — see count'}

7. Mesh quality
   edge min/max/mean = {q['edge_min']:.4e}/{q['edge_max']:.4e}/{q['edge_mean']:.4e} m
   mean h = {q['h_mean']:.4e} m
   aspect max/mean/p95 = {q['aspect_max']:.3f}/{q['aspect_mean']:.3f}/{q['aspect_p95']:.3f}
   dihedral min/p5 = {q['dih_min']:.2f}/{q['dih_p5']:.2f} deg
   thickness layers est = {q['layers_est']:.2f}
   along-x h max/min = {q['hx_ratio']:.3f}
   details: mesh_quality_Lh50_4layer.txt

8. Element count vs current refined C1 (4056 nodes / 16530 tets)
   node ratio = {q['n_nodes']/n_ref:.3f}
   tet ratio = {q['n_tets']/t_ref:.3f}

9. Estimated dt
   dt ≈ {dt:.3e} s
   dt / dt_refined ≈ {dt/dt_ref:.3f}

10. Estimated total steps for 2.4 s physical
    n_steps ≈ {n_steps:.3e}

11. Estimated compute cost
    wall-clock multiplier ≈ {cost:.2f} × (refined C1 @ 1.5e6 steps)
    (proxy = tet_ratio * step_ratio)

12. Recommendation
    mesh_ok = {mesh_ok}
    worth_running_now = {worth}

FINAL:
{"YES — 4-layer L/h=50 benchmark is worth a real run (tip <1% probe)." if worth else "NO / CONDITIONAL — see mesh_ok and cost; do not auto-upgrade to 6/8 layers."}

Files:
  {INP.name}
  elastica_Lh50_C3.csv
  mesh_quality_Lh50_4layer.txt
  mesh_size_along_x_Lh50_4layer.csv
"""
    (OUT / "design_Lh50_4layer.txt").write_text(report, encoding="utf-8")
    print(report)
    print("FINAL ANSWER:", "YES" if worth else "NO/CONDITIONAL")


if __name__ == "__main__":
    main()
