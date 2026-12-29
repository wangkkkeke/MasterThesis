# -*- coding: utf-8 -*-
"""Continue fulldisk pipeline from polished DEM kernel (skip packing)."""
from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
OUT = ROOT / "scans" / "Brazil_boundary_matrix"
CORE = OUT / "DEM_kernel_fulldisk"
PIPE = ROOT / "tools" / "build_brazil_fulldisk_pipeline.py"

spec = importlib.util.spec_from_file_location("fulldisk_pipe", PIPE)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)


def main():
    meta = json.loads((CORE / "domain_meta.json").read_text(encoding="utf-8"))
    pos = np.load(CORE / "positions.npy")
    r = meta["r"]
    xin = meta["xin"]
    mother_text = mod.MOTHER.read_text(encoding="utf-8", errors="ignore")

    qc = mod.packing_qc(
        pos,
        r,
        xin,
        meta["rad_lim"],
        meta["x_lock"],
        meta["zlo"],
        meta["zhi"],
        meta["Vdom"],
    )
    (CORE / "packing_qc.json").write_text(json.dumps(qc, indent=2), encoding="utf-8")
    mod.plot_packing(pos, r, xin, CORE)
    print("QC max_overlap_rel", qc["max_overlap_rel_2r"], flush=True)

    stop_flags = []
    if qc["n_out_x"] or qc["n_out_disk"] or qc["n_out_z"]:
        stop_flags.append("particles outside DEM center domain")
    if qc["max_overlap_rel_2r"] > 0.01:
        stop_flags.append(f"max overlap {qc['max_overlap_rel_2r']:.4g} > 1% of 2r")
    if qc["n_near_north_pole"] < 5 or qc["n_near_south_pole"] < 5:
        stop_flags.append("insufficient pole coverage")
    if stop_flags:
        print("STOP", stop_flags, flush=True)
        return

    mod.ensure_geos()
    pe_block = (CORE / "ParticleElement_block.txt").read_text(encoding="utf-8")
    pe_body = (
        "\n".join(
            l
            for l in pe_block.splitlines()
            if l.startswith("*ParticleElement") or (l and not l.startswith("//"))
        )
        + "\n"
    )
    md5 = mod.pe_md5(pe_body)
    (CORE / "ParticleElement.md5").write_text(md5 + "\n", encoding="utf-8")

    cases = [
        dict(
            id="B0",
            dir=OUT / "B0_baseline_reference",
            geo=OUT / "B0_baseline_reference" / "B0_fulldisk_flat_pw12.geo",
            kind="flat",
            cushion=False,
            notes=[
                "B0 fulldisk flat pw=12mm contact y=±Rd",
                f"shared DEM kernel md5={md5}",
            ],
        ),
        dict(
            id="B1",
            dir=OUT / "B1_flat_DEM_only",
            geo=OUT / "B1_flat_DEM_only" / "B1_fulldisk_flat_pw975.geo",
            kind="flat",
            cushion=False,
            notes=[
                "B1 fulldisk flat pw=xin=9.75mm",
                f"shared DEM kernel md5={md5}",
            ],
        ),
        dict(
            id="B2",
            dir=OUT / "B2_flat_cushion",
            geo=OUT / "B2_flat_cushion" / "B2_fulldisk_flat_cushion.geo",
            kind="cushion",
            cushion=True,
            notes=[
                "B2 fulldisk flat+cushion hc=0.5mm provisional material E=0.4GPa",
                f"shared DEM kernel md5={md5}",
                "FullContact may create particle–cushion FEM bonds (intended load path)",
            ],
        ),
        dict(
            id="B3",
            dir=OUT / "B3_curved_jaw",
            geo=OUT / "B3_curved_jaw" / "B3_fulldisk_curved_jaw_pw12.geo",
            kind="curved",
            cushion=False,
            notes=[
                "B3 fulldisk curved jaw Rj=Rd center=origin",
                f"shared DEM kernel md5={md5}",
            ],
        ),
    ]

    results = []
    pe_md5s = []
    for c in cases:
        msh = c["dir"] / f"{c['id']}_fulldisk.msh"
        mod.gmsh_mesh(c["geo"], msh)
        inp = c["dir"] / f"{c['id']}_fulldisk_matrix.inp"
        elsets, nsets = mod.assemble_inp(
            c["id"],
            c["geo"],
            msh,
            pe_body,
            mother_text,
            c["cushion"],
            c["notes"],
            inp,
        )
        written = inp.read_text(encoding="utf-8", errors="ignore")
        wmd5 = mod.pe_md5(
            written[written.index("*ParticleElement") : written.index("*GravitAcc")]
        )
        pe_md5s.append(wmd5)
        nodes, _, _ = mod.parse_msh2(msh)
        gap = mod.gap_checks(c["id"], nodes, nsets, pos, r, c["kind"], c["cushion"])
        pen = bool(
            gap.get("penetrate")
            or gap.get("penetrate_cushion")
            or gap.get("penetrate_plate")
        )
        if pen:
            print("STOP penetration", c["id"], gap, flush=True)
            inp.unlink(missing_ok=True)
            results.append(
                dict(id=c["id"], stopped=True, reason="initial_penetration", gap=gap)
            )
            continue
        results.append(
            dict(
                id=c["id"],
                inp=str(inp),
                msh=str(msh),
                geo=str(c["geo"]),
                elsets={k: len(v) for k, v in elsets.items()},
                pe_md5=wmd5,
                gap=gap,
                cushion_extra_fem_bond_risk=c["cushion"],
            )
        )
        print(c["id"], "OK", inp, flush=True)

    bond_report = dict(
        pe_md5_unique=sorted(set(pe_md5s)),
        pe_identical_across_Bi=(
            len(set(pe_md5s)) <= 1
            and len(pe_md5s) == sum(1 for rr in results if rr.get("inp"))
        ),
        dem_dem_candidate_pairs=qc.get("candidate_bond_pairs_near"),
        dem_dem_note=qc.get("bond_note"),
        fem_dem_note=(
            "FEM–DEM interface bonds: particles near |x|~xin against fem_left/right; "
            "same PE + same FEM partition for all Bi."
        ),
        b2_cushion_note=(
            "FullContact=1 => particle–cushion FEM bonds expected for B2; "
            "plate may lose direct particle bonds. No solver dump this round."
        ),
    )
    summary = dict(
        mother=str(mod.MOTHER),
        xin_from_mother=xin,
        r_from_mother=r,
        packing=qc,
        domain=meta,
        stop_flags=stop_flags,
        cases=results,
        bond=bond_report,
        pe_md5=md5,
    )
    (OUT / "fulldisk_pipeline_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )
    mod.write_report(summary, pos, r, xin)
    print("DONE report", OUT / "REPORT_fulldisk_pipeline.md", flush=True)


if __name__ == "__main__":
    main()
