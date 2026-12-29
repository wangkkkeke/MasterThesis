#!/usr/bin/env python3
"""M1 T1-b: freeze kn, scan ks -> nu_model. No Ft retune. No T2."""
from __future__ import annotations

import csv
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
KN = 2.4e8
NU_TARGET = 0.26
RATIOS = [0.00, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50, 0.75, 1.00]

SRC = [
    "mesh/proto_soa.c",
    "mesh/proto_memory.c",
    "mesh/proto_init.c",
    "sphere/sphere_generate_regular.c",
    "sphere/sphere_clear_force.c",
    "dem/dem_solver.c",
    "bond/bond_search_neighbor.c",
    "bond/candidate_list.c",
    "bond/interaction_build_bonds.c",
    "bond/bond_create.c",
    "bond/bond_force.c",
    "bond/bond_force_parallel.c",
    "bond/bond_break.c",
    "bond/bond_break_parallel.c",
    "bond/bond_result_emit.c",
    "result/interaction_result.c",
    "assembly/interaction_assembly.c",
    "interaction/pp_contact_force.c",
    "interaction/pp_interaction_apply.c",
    "interaction/pp_state_policy.c",
    "bond/pp_contact_table.c",
    "driver/driver_calib_m1_rect.c",
]


def main() -> int:
    os.chdir(ROOT)
    os.makedirs("Result", exist_ok=True)
    rows = []
    exe = "proto_calib_m1_elastic_ks_tmp.exe" if os.name == "nt" else "proto_calib_m1_elastic_ks_tmp"
    cflags = ["-std=c99", "-Wall", "-Wextra", "-O0", "-g", "-Iinclude", "-Ivis"]

    for r in RATIOS:
        ks = r * KN
        print(f"[KS_SCAN] kn={KN:.6e} ks/kn={r:.2f} ks={ks:.6e}", flush=True)
        cmd = (
            ["gcc"]
            + cflags
            + [
                "-DCALIB_M1_ELASTIC",
                f"-DCAL_KN={KN:.16g}",
                f"-DCAL_KS={ks:.16g}",
                "-o",
                exe,
            ]
            + SRC
            + ["-lm"]
        )
        subprocess.check_call(cmd)
        out = subprocess.check_output([os.path.join(".", exe)], text=True, stderr=subprocess.STDOUT)
        outdir = None
        for line in out.splitlines():
            if line.startswith("[CALIB_M1] out="):
                outdir = line.split("=", 1)[1].strip()
            print(line)
        if not outdir:
            raise RuntimeError("could not parse outdir from binary stdout")
        fit_path = os.path.join(outdir, "E_nu_fit.csv")
        with open(fit_path, newline="") as f:
            rd = csv.DictReader(f)
            row = next(rd)
        E = float(row["E_model"])
        nu = float(row["nu_model"])
        nfit = int(row["nfit"])
        rows.append(
            {
                "ks": ks,
                "ks_over_kn": r,
                "E_model": E,
                "nu_model": nu,
                "nfit": nfit,
                "outdir": outdir,
                "abs_nu_err": abs(nu - NU_TARGET),
            }
        )

    summary = os.path.join("Result", "CALIB_M1_ks_scan.csv")
    with open(summary, "w", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=["ks", "ks_over_kn", "E_model", "nu_model", "nfit", "abs_nu_err_vs_0p26", "outdir"],
        )
        w.writeheader()
        for row in rows:
            w.writerow(
                {
                    "ks": f"{row['ks']:.6e}",
                    "ks_over_kn": f"{row['ks_over_kn']:.2f}",
                    "E_model": f"{row['E_model']:.6e}",
                    "nu_model": f"{row['nu_model']:.6e}",
                    "nfit": row["nfit"],
                    "abs_nu_err_vs_0p26": f"{row['abs_nu_err']:.6e}",
                    "outdir": row["outdir"],
                }
            )

    best = min(rows, key=lambda x: x["abs_nu_err"])
    note = os.path.join("Result", "CALIB_M1_ks_scan_note.txt")
    with open(note, "w", encoding="utf-8") as f:
        f.write("M1 T1-b ks scan (kn frozen)\n")
        f.write("kn=2.4e8 FROZEN for this scan\n")
        f.write("Ft=immortal FROZEN\n")
        f.write("M1 topology FROZEN (SC DISTANCE rcut=1.05)\n")
        f.write("E_case_assumption=60 GPa (kn recipe anchor; do not retune kn here)\n")
        f.write("E_LDB_contrast=68-69 GPa (literature contrast only)\n")
        f.write("nu_map_target=0.26 (mapping target for ks*; not final material lock)\n")
        f.write(
            f"best_ks*={best['ks']:.6e} ks/kn={best['ks_over_kn']:.2f} "
            f"nu={best['nu_model']:.6e} E={best['E_model']:.6e} "
            f"|nu-0.26|={best['abs_nu_err']:.6e}\n"
        )
        f.write("NOT T2; NOT Ft retune; NOT final BR2 material parameters\n")

    print(f"[KS_SCAN] wrote {summary}", flush=True)
    print(
        f"[KS_SCAN] best near nu=0.26: ks={best['ks']:.6e} "
        f"ks/kn={best['ks_over_kn']:.2f} nu={best['nu_model']:.6e} "
        f"E={best['E_model']:.6e}",
        flush=True,
    )
    try:
        os.remove(exe)
    except OSError:
        pass
    return 0


if __name__ == "__main__":
    sys.exit(main())
