# -*- coding: utf-8 -*-
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
sys.path.insert(0, str(ROOT / "布球"))
from gen_irregular_packing import (  # noqa: E402
    cell_pairs,
    measure_overlap,
    relax_strip,
    write_particle_element,
)

CORE = ROOT / "scans" / "Brazil_boundary_matrix" / "DEM_kernel_fulldisk"


def main():
    meta = json.loads((CORE / "domain_meta.json").read_text(encoding="utf-8"))
    pos = np.load(CORE / "positions.npy")
    r = meta["r"]
    x_lock = meta["x_lock"]
    y_lock = meta["y_lock"]
    rad_lim = meta["rad_lim"]
    zlo, zhi = meta["zlo"], meta["zhi"]
    rcut = 2.05 * r
    print("before", measure_overlap(pos, r, rcut), "N", len(pos), flush=True)
    for k in range(50):
        om = 0.55 - 0.01 * (k % 10)
        relax_strip(
            pos,
            r,
            x_lock,
            y_lock,
            rad_lim,
            zlo,
            zhi,
            800,
            rcut,
            omega=float(om),
            pair_every=2,
        )
        mx, mo, np_ = measure_overlap(pos, r, rcut)
        if k % 5 == 0 or mx < 5e-4:
            print(
                f"polish {k} omega={om:.2f} maxov={100 * mx:.5f}% mean={100 * mo:.5f}% pairs={np_}",
                flush=True,
            )
        if mx < 5e-4:
            break
    print("after", measure_overlap(pos, r, rcut), flush=True)
    np.save(CORE / "positions.npy", pos)
    write_particle_element(
        CORE / "ParticleElement_block.txt",
        pos,
        r,
        header=[
            "repolished fulldisk kernel",
            f"xin={meta['xin']} r={r} N={len(pos)}",
        ],
    )
    i, j = cell_pairs(pos, 2.4 * r)
    d = np.linalg.norm(pos[i] - pos[j], axis=1)
    ov = np.clip(2 * r - d, 0, None)
    ov = ov[ov > 0]
    print(
        "max_ov_m",
        float(ov.max()) if len(ov) else 0.0,
        "rel",
        float(ov.max() / (2 * r)) if len(ov) else 0.0,
        flush=True,
    )
    print(
        "out",
        int((np.abs(pos[:, 0]) > x_lock + 1e-12).sum()),
        int((np.hypot(pos[:, 0], pos[:, 1]) > rad_lim + 1e-12).sum()),
        flush=True,
    )


if __name__ == "__main__":
    main()
