# -*- coding: utf-8 -*-
"""Refine broken-bond spatial stats at peak VTK frames.

Zones (bond midpoint, meters):
  contact_narrow : |y| > Rd - h_c          # loading-end narrow band
  interface      : |x| > xin - w_i  and not contact_narrow
  interior       : else (inside DEM, away from plate & interface)
    interior_center : interior & |x| < x_c
    interior_mid    : interior & |x| >= x_c

Also report legacy collect bins for comparison.
"""
from __future__ import annotations

import zipfile
from pathlib import Path

import numpy as np

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
DEM = ROOT / "2026-10-02-FemDem-三维FEM-DEM"

RD = 0.0255
XIN = 0.00975
# narrow contact band height from pole
H_C = 0.0030  # 3 mm
# FEM-DEM interface band width inward from xin
W_I = 0.0020  # 2 mm
X_C = 0.0030  # center strip for interior split

# (tag, zip, vtk, label, step_ref, fy_or_none)
CASES = [
    ("6", ROOT / "out-6brazil_vstrip_arc_lscirc_r050_collect.zip",
     "6brazil_vstrip_arc_lscirc_r050-dem-bonds-1700000.vtk", "peak", 1708400, 2404.96),
    ("6", ROOT / "out-6brazil_vstrip_arc_lscirc_r050_collect.zip",
     "6brazil_vstrip_arc_lscirc_r050-dem-bonds-7650000.vtk", "post", 7650000, None),
    ("12", DEM / "out-12brazil_vstrip_arc_lscirc_r050_collect.zip",
     "12brazil_vstrip_arc_lscirc_r050-dem-bonds-3400000.vtk", "peak", 3404200, 2299.6),
    ("12", DEM / "out-12brazil_vstrip_arc_lscirc_r050_collect.zip",
     "12brazil_vstrip_arc_lscirc_r050-dem-bonds-8300000.vtk", "post", 8300000, None),
    ("13", DEM / "out-13brazil_vstrip_arc_lscirc_r050_collect.zip",
     "13brazil_vstrip_arc_lscirc_r050-dem-bonds-4250000.vtk", "peak", 4259600, 2216.2),
    ("13", DEM / "out-13brazil_vstrip_arc_lscirc_r050_collect.zip",
     "13brazil_vstrip_arc_lscirc_r050-dem-bonds-6800000.vtk", "post", 6800000, None),
]


def read_broken_mids(z: zipfile.ZipFile, name: str) -> np.ndarray:
    data = z.read(name).decode("utf-8", "ignore").splitlines()
    i = 0
    while not data[i].startswith("POINTS"):
        i += 1
    n = int(data[i].split()[1])
    i += 1
    pts = np.zeros((n, 2))
    for k in range(n):
        a = data[i].split()
        pts[k] = [float(a[0]), float(a[1])]
        i += 1
    while i < len(data) and not (
        data[i].startswith("SCALARS") and "broken" in data[i].lower()
    ):
        i += 1
    i += 2  # LOOKUP_TABLE
    nb = n // 2
    vals = []
    while i < len(data) and len(vals) < nb:
        if data[i].startswith("SCALARS") or data[i].startswith("VECTORS"):
            break
        s = data[i].strip()
        if s:
            vals.append(float(s))
        i += 1
    vals = np.asarray(vals[:nb])
    mids = 0.5 * (pts[0::2] + pts[1::2])
    return mids[vals > 0.5]


def classify(mids: np.ndarray) -> dict:
    x = mids[:, 0]
    y = mids[:, 1]
    ax = np.abs(x)
    ay = np.abs(y)

    contact = ay > (RD - H_C)
    interface = (~contact) & (ax > (XIN - W_I))
    interior = (~contact) & (~interface)
    interior_c = interior & (ax < X_C)
    interior_m = interior & (ax >= X_C)

    # legacy collect
    leg_platen = ay > 0.018
    leg_center = (~leg_platen) & (ax < 0.003)
    leg_edge = (~leg_platen) & (ax > 0.007)
    leg_mid = (~leg_platen) & (~leg_center) & (~leg_edge)

    def pack(mask):
        n = int(mask.sum())
        if n == 0:
            return dict(n=0, x_mm=None, y_mm=None)
        return dict(
            n=n,
            x_mm=(float(ax[mask].mean() * 1e3), float(np.percentile(ax[mask], 90) * 1e3)),
            y_mm=(float(ay[mask].mean() * 1e3), float(np.percentile(ay[mask], 90) * 1e3)),
        )

    return {
        "N": len(mids),
        "contact_narrow": pack(contact),
        "interface": pack(interface),
        "interior": pack(interior),
        "interior_center": pack(interior_c),
        "interior_mid": pack(interior_m),
        "legacy_platen": pack(leg_platen),
        "legacy_center": pack(leg_center),
        "legacy_edge": pack(leg_edge),
        "legacy_mid": pack(leg_mid),
        # also: among contact_narrow, how close to pole vs shoulder
        "contact_pole": pack(contact & (ax < 0.004)),
        "contact_shoulder": pack(contact & (ax >= 0.004)),
    }


def pct(n, N):
    return 100.0 * n / N if N else 0.0


def main():
    print(
        f"Zones: contact_narrow |y|>{(RD-H_C)*1e3:.2f}mm (h_c={H_C*1e3:.1f}mm); "
        f"interface |x|>{(XIN-W_I)*1e3:.2f}mm; interior else; center |x|<{X_C*1e3:.1f}mm"
    )
    print()
    for tag, zpath, vtk, phase, step_ref, fy in CASES:
        with zipfile.ZipFile(zpath) as z:
            mids = read_broken_mids(z, vtk)
        c = classify(mids)
        N = c["N"]
        print("=" * 64)
        fy_s = f"  Fy_peak={fy}N" if fy is not None else ""
        print(f"case {tag} [{phase}]  step~{step_ref}{fy_s}  broken={N}  file={Path(vtk).name}")
        print("- refined -")
        for key in [
            "contact_narrow",
            "contact_pole",
            "contact_shoulder",
            "interface",
            "interior",
            "interior_center",
            "interior_mid",
        ]:
            d = c[key]
            extra = ""
            if d["n"] and d["x_mm"]:
                extra = f"  |x|mean/p90={d['x_mm'][0]:.2f}/{d['x_mm'][1]:.2f}  |y|mean/p90={d['y_mm'][0]:.2f}/{d['y_mm'][1]:.2f}"
            print(f"  {key:18s} {d['n']:5d}  ({pct(d['n'], N):5.1f}%){extra}")
        print("- legacy collect -")
        for key in ["legacy_platen", "legacy_center", "legacy_edge", "legacy_mid"]:
            d = c[key]
            print(f"  {key:18s} {d['n']:5d}  ({pct(d['n'], N):5.1f}%)")
        # mechanism hint
        cn, itf, it = c["contact_narrow"]["n"], c["interface"]["n"], c["interior"]["n"]
        print(
            f"  => contact:interface:interior = {cn}:{itf}:{it} "
            f"= {pct(cn,N):.0f}%:{pct(itf,N):.0f}%:{pct(it,N):.0f}%"
        )
        print()


if __name__ == "__main__":
    main()
