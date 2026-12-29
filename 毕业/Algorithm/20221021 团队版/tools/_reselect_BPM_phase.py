# -*- coding: utf-8 -*-
import csv
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import build_BPM_regular_feasibility as bpm
import optimize_BPM_phase as opt

OUT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\scans\BPM_regular_feasibility")


def pick(kind):
    rows = list(csv.DictReader((OUT / f"{kind}_phase_scan.csv").open(encoding="utf-8")))

    def ok(r):
        return (
            float(r["max_overlap"]) <= 1e-9
            and int(float(r["n_oob"])) == 0
            and float(r["largest_frac"]) >= 0.98
            and float(r["rattler"]) <= 0.01
            and float(r["cn_bnd"]) >= 2
            and int(float(r["n_iface_L"])) + int(float(r["n_iface_R"])) >= 100
            and int(float(r["n_top"])) + int(float(r["n_bot"])) >= 100
        )

    def score(r):
        if not ok(r):
            return 1e9
        tb = float(r["tb_rel"])
        lr = float(r["lr_rel"])
        cn_int = float(r["cn_int"])
        cn_bnd = float(r["cn_bnd"])
        cn_pen = max(0.0, (cn_int - cn_bnd) / max(cn_int, 1e-9) - 0.35)
        return 10 * tb + 10 * lr + 5 * float(r["rattler"]) + 2 * cn_pen + 0.1 * abs(float(r["fab_aniso"]))

    ranked = sorted(
        rows,
        key=lambda r: (
            score(r),
            -min(int(float(r["n_iface_L"])), int(float(r["n_iface_R"]))),
            -int(float(r["N"])),
        ),
    )
    return ranked[0], score(ranked[0])


def main():
    Vcent, _ = bpm.V_center_domain()
    Vbody = bpm.V_dem_body()
    R = json.loads((OUT / "BPM_phase_optimization.json").read_text(encoding="utf-8"))

    for kind in ("BCC", "FCC"):
        best, sc = pick(kind)
        shift = np.array([float(best["sx"]), float(best["sy"]), float(best["sz"])])
        print(kind, "rescored", sc, "shift", shift.tolist(), "N", best["N"], "LR", best["n_iface_L"], best["n_iface_R"])
        P, _ = opt.gen_shifted(kind, shift)
        st = opt.analyze_phase(P, Vcent, Vbody, tol=1.005)
        opt.write_pe(OUT / f"{kind}_phaseopt_ParticleElement.txt", P)
        opt.write_xyz(OUT / f"pack_{kind}_phaseopt.xyz", P, kind, shift)
        opt.plot_balance(
            P,
            kind,
            shift,
            OUT / f"{kind}_phaseopt_topbot.png",
            OUT / f"{kind}_phaseopt_iface.png",
        )
        tsens = opt.tol_sensitivity(P, Vcent, Vbody)
        brow = dict(
            idx=int(float(best["idx"])),
            sx=float(shift[0]),
            sy=float(shift[1]),
            sz=float(shift[2]),
            sx_over_a=float(best["sx_over_a"]),
            sy_over_a=float(best["sy_over_a"]),
            sz_over_a=float(best["sz_over_a"]),
            score=float(sc),
            N=st["N"],
            phi_center=st["phi_center"],
            phi_dem_body=st["phi_dem_body"],
            n_edges=st["n_edges"],
            cn_all=st["cn_all"],
            cn_int=st["cn_int"],
            cn_bnd=st["cn_bnd"],
            rattler=st["rattler"],
            largest_frac=st["largest_frac"],
            n_components=st["n_components"],
            n_top=st["n_top"],
            n_bot=st["n_bot"],
            tb_rel=st["tb_rel"],
            n_iface_L=st["n_iface_L"],
            n_iface_R=st["n_iface_R"],
            lr_rel=st["lr_rel"],
            max_overlap=st["max_overlap"],
            n_overlap=st["n_overlap"],
            nn_mean=st["nn_mean"],
            nn_min=st["nn_min"],
            fab_e0=st["fab_eigs"][0],
            fab_e1=st["fab_eigs"][1],
            fab_e2=st["fab_eigs"][2],
            fab_aniso=st["fab_aniso"],
            n_oob=st["n_oob"],
            iface_L_upper=st["iface"]["left_upper"]["n"],
            iface_L_mid=st["iface"]["left_mid"]["n"],
            iface_L_lower=st["iface"]["left_lower"]["n"],
            iface_R_upper=st["iface"]["right_upper"]["n"],
            iface_R_mid=st["iface"]["right_mid"]["n"],
            iface_R_lower=st["iface"]["right_lower"]["n"],
            iface_L_cn_mean=st["iface"]["left_cn"]["cn_mean"],
            iface_R_cn_mean=st["iface"]["right_cn"]["cn_mean"],
        )
        zero = R[kind]["zero"]
        note = (
            f"采用 shift={shift.tolist()}（相对 a 归一化 "
            f"{[brow['sx_over_a'], brow['sy_over_a'], brow['sz_over_a']]}）；"
            f"相对零相位 score {zero['score']:.4f}->{brow['score']:.4f}，"
            f"tb_rel {zero['tb_rel']:.4f}->{brow['tb_rel']:.4f}，"
            f"lr_rel {zero['lr_rel']:.4f}->{brow['lr_rel']:.4f}；"
            f"iface L/R {brow['n_iface_L']}/{brow['n_iface_R']}（已排除空界面伪优）"
        )
        R[kind]["best"] = brow
        R[kind]["best_shift"] = shift.tolist()
        R[kind]["tol_sensitivity"] = tsens
        R[kind]["iface_detail"] = st["iface"]
        R[kind]["verdict_note"] = note
        R[kind]["zero_vs_best"] = dict(
            dN=brow["N"] - zero["N"],
            dtb=brow["tb_rel"] - zero["tb_rel"],
            dlr=brow["lr_rel"] - zero["lr_rel"],
            dscore=brow["score"] - zero["score"],
        )
        R[kind]["selection_note"] = (
            "hard filter requires n_iface_L+n_iface_R>=100 to avoid empty-interface false optimum"
        )

    R["iface_definition"] = (
        "gap=xin-|x|-r <= 0.0003 m (empirical); "
        "iface particle CN = DEM-DEM geometric degree at tol=1.005; "
        "empty-interface phases rejected in final selection"
    )
    (OUT / "BPM_phase_optimization.json").write_text(
        json.dumps(R, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    opt.write_report(R)
    print("updated")


if __name__ == "__main__":
    main()
