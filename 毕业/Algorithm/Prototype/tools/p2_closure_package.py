#!/usr/bin/env python3
"""P2 contact-arc closure package: CenterStress pre-break + P-δ, three alphas."""
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1] / "Result"
CASES = {
    10: ROOT / "BR2_G0_P2_a10",
    20: ROOT / "BR2_G0_P2_a20",
    25: ROOT / "BR2_G0_P2_a25",
}
OUT = ROOT / "BR2_G0_P2_Compare"


def load_csv(path: Path):
    with open(path, newline="", encoding="utf-8", errors="replace") as f:
        return list(csv.DictReader(f))


def write_dicts(path: Path, rows):
    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def first_break(case: Path):
    p = case / "events" / "bond_break.csv"
    if not p.exists():
        return None
    rows = load_csv(p)
    if not rows:
        return None
    r = min(rows, key=lambda x: int(x["step"]))
    return int(r["step"]), float(r["time"]), int(r["bond_id"]), int(r["bond_type"])


def ffloat(row, k, default=float("nan")):
    if not row or k not in row or row[k] == "":
        return default
    return float(row[k])


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    summary = []
    pu_merge = []
    stress_all = []

    for alpha, case in CASES.items():
        if not case.is_dir():
            print("SKIP missing", case)
            continue
        fb = first_break(case)
        cs = load_csv(case / "monitor" / "CenterStress.csv")
        pu = load_csv(case / "curve" / "force_displacement.csv")
        gates = {}
        gp = case / "monitor" / "p2_gates.csv"
        if gp.exists():
            for row in load_csv(gp):
                gates[row["metric"]] = row

        first_step = fb[0] if fb else None

        max_load = (0.0, 0.0, 0)
        for row in pu:
            L = float(row["load"])
            if L > max_load[0]:
                max_load = (L, float(row["disp"]), int(row["step"]))

        # Window A: last CenterStress sample with step < first_break (may be P≈0)
        pre_break = None
        if cs:
            for row in cs:
                st = int(row["step"])
                if first_step is not None and st < first_step:
                    pre_break = row

        # Window B: first substantial load sample (elastic field establishing)
        # Prefer after contact engaging (P > 5% peak), before 80% peak if possible.
        loaded = None
        peak_p = max_load[0]
        thr = max(1.0, 0.05 * peak_p) if peak_p > 0 else 1.0
        for row in cs:
            P = float(row["P"])
            if P >= thr:
                if loaded is None:
                    loaded = row
                # keep earliest loaded row for "elastic onset"
                break
        # better elastic mid window: among rows with thr <= P <= 0.5*peak, take mid
        mid_band = [
            r
            for r in cs
            if thr <= float(r["P"]) <= max(thr, 0.5 * peak_p)
        ]
        elastic = mid_band[len(mid_band) // 2] if mid_band else loaded

        def pack_stress(tag, row):
            if not row:
                return {
                    f"{tag}_step": "",
                    f"{tag}_P": "",
                    f"{tag}_sxx_fem": "",
                    f"{tag}_syy_fem": "",
                    f"{tag}_sxx_hondros": "",
                    f"{tag}_syy_hondros": "",
                    f"{tag}_ratio_fem": "",
                    f"{tag}_ratio_hondros": "",
                    f"{tag}_sxx_fem_sign": "",
                    f"{tag}_sxx_hondros_sign": "",
                    f"{tag}_vtk_stress": "",
                }
            st = int(row["step"])
            sxx_f = ffloat(row, "sxx_fem")
            sxx_h = ffloat(row, "sxx_hondros")
            return {
                f"{tag}_step": st,
                f"{tag}_P": f"{ffloat(row, 'P'):.8e}",
                f"{tag}_sxx_fem": f"{sxx_f:.8e}",
                f"{tag}_syy_fem": f"{ffloat(row, 'syy_fem'):.8e}",
                f"{tag}_sxx_hondros": f"{sxx_h:.8e}",
                f"{tag}_syy_hondros": f"{ffloat(row, 'syy_hondros'):.8e}",
                f"{tag}_ratio_fem": f"{ffloat(row, 'ratio_fem'):.8e}",
                f"{tag}_ratio_hondros": f"{ffloat(row, 'ratio_hondros'):.8e}",
                f"{tag}_sxx_fem_sign": (
                    "tension+"
                    if sxx_f > 0
                    else ("compression-" if sxx_f < 0 else "0")
                ),
                f"{tag}_sxx_hondros_sign": (
                    "tension+"
                    if sxx_h > 0
                    else ("compression-" if sxx_h < 0 else "0")
                ),
                f"{tag}_vtk_stress": f"vtk/stress_step_{st:06d}.vtk",
            }

        note = ""
        if pre_break and ffloat(pre_break, "P") < thr:
            note = "first_break_before_significant_plate_reaction"

        rec = {
            "alpha_deg": alpha,
            "first_break_step": fb[0] if fb else "",
            "first_break_time": f"{fb[1]:.8e}" if fb else "",
            "first_break_id": fb[2] if fb else "",
            "polar_frac": gates.get("polar_frac", {}).get("value", ""),
            "polar_gate": gates.get("polar_frac", {}).get("result", ""),
            "centroid_y_over_Rd": gates.get("centroid_y_over_Rd", {}).get("value", ""),
            "lateral_frac": gates.get("lateral_frac", {}).get("value", ""),
            "peak_load": f"{max_load[0]:.8e}",
            "peak_disp": f"{max_load[1]:.8e}",
            "peak_step": max_load[2],
            "note": note,
            "case_dir": case.name,
        }
        rec.update(pack_stress("prebreak", pre_break))
        rec.update(pack_stress("elastic", elastic))
        summary.append(rec)

        for row in pu:
            pu_merge.append(
                {
                    "alpha_deg": alpha,
                    "step": row["step"],
                    "time": row["time"],
                    "disp": row["disp"],
                    "load": row["load"],
                    "reaction_top": row["reaction_top"],
                    "reaction_bottom": row["reaction_bottom"],
                    "residual": row["residual"],
                }
            )
        for row in cs:
            st = int(row["step"])
            stress_all.append(
                {
                    "alpha_deg": alpha,
                    "step": row["step"],
                    "time": row["time"],
                    "P": row["P"],
                    "sxx_fem": row["sxx_fem"],
                    "syy_fem": row["syy_fem"],
                    "sxx_hondros": row["sxx_hondros"],
                    "syy_hondros": row["syy_hondros"],
                    "ratio_fem": row["ratio_fem"],
                    "ratio_hondros": row["ratio_hondros"],
                    "before_first_break": (
                        1 if first_step is None or st < first_step else 0
                    ),
                }
            )

    write_dicts(OUT / "p2_closure_summary.csv", summary)
    write_dicts(OUT / "p2_force_displacement_all.csv", pu_merge)
    write_dicts(OUT / "p2_center_stress_all.csv", stress_all)
    write_dicts(
        OUT / "p2_center_stress_prebreak.csv",
        [r for r in stress_all if int(r["before_first_break"]) == 1],
    )

    with open(OUT / "paraview_frames.txt", "w", encoding="utf-8") as f:
        f.write("P2 stress/P-u closure — ParaView frames\n")
        f.write("Color stress_step_*.vtk by sigma_xx (or sigma_yy).\n")
        f.write("Glyph particles: Scale Array=radius, Scale Factor=1.\n\n")
        f.write("Windows:\n")
        f.write("  prebreak = last CenterStress sample with step < first_break\n")
        f.write("  elastic  = mid-band row with 0.05*Ppeak <= P <= 0.5*Ppeak\n")
        f.write("  (Hondros compare meaningful mainly in elastic window)\n\n")
        for s in summary:
            f.write(f"alpha={s['alpha_deg']}  {s['case_dir']}/\n")
            if s.get("prebreak_vtk_stress"):
                f.write(
                    f"  prebreak: {s['case_dir']}/{s['prebreak_vtk_stress']} "
                    f"step={s['prebreak_step']} P={s['prebreak_P']} "
                    f"note={s.get('note','')}\n"
                )
            if s.get("elastic_vtk_stress"):
                f.write(
                    f"  elastic:  {s['case_dir']}/{s['elastic_vtk_stress']} "
                    f"step={s['elastic_step']} P={s['elastic_P']} "
                    f"sxx_fem={s['elastic_sxx_fem']} "
                    f"sxx_h={s['elastic_sxx_hondros']}\n"
                )
            f.write("\n")

    # optional simple PNG if matplotlib present
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.0, 4.0))
        for alpha in sorted(CASES.keys()):
            xs, ys = [], []
            for r in pu_merge:
                if int(r["alpha_deg"]) != alpha:
                    continue
                xs.append(float(r["disp"]))
                ys.append(float(r["load"]))
            if xs:
                ax.plot(xs, ys, label=f"alpha={alpha}")
        ax.set_xlabel("disp")
        ax.set_ylabel("load (reaction avg)")
        ax.set_title("P2 force–displacement (α scan)")
        ax.legend()
        ax.grid(True, alpha=0.3)
        fig.tight_layout()
        fig.savefig(OUT / "p2_force_displacement.png", dpi=140)
        plt.close(fig)

        fig, ax = plt.subplots(figsize=(6.0, 4.0))
        for alpha in sorted(CASES.keys()):
            xs, sxx, sxxh = [], [], []
            for r in stress_all:
                if int(r["alpha_deg"]) != alpha:
                    continue
                P = float(r["P"])
                if P <= 0.0:
                    continue
                xs.append(P)
                sxx.append(float(r["sxx_fem"]))
                sxxh.append(float(r["sxx_hondros"]))
            if xs:
                ax.plot(xs, sxx, label=f"sxx_fem a{alpha}")
            if alpha == 20 and xs:
                ax.plot(xs, sxxh, "--", label="sxx_hondros a20", alpha=0.75)
        ax.set_xlabel("P (load)")
        ax.set_ylabel("stress (center-neighborhood FEM / Hondros ref)")
        ax.set_title("P2 center-neighborhood sxx vs P (P>0 samples)")
        ax.legend(fontsize=8)
        ax.grid(True, alpha=0.3)
        fig.tight_layout()
        fig.savefig(OUT / "p2_center_sxx_vs_P.png", dpi=140)
        plt.close(fig)
        print("plots written")
    except Exception as e:
        print("plots skipped:", e)

    print("OUT", OUT)
    for s in summary:
        print(
            f"a{s['alpha_deg']}: first@{s['first_break_step']} "
            f"polar={s['polar_gate']} peakP={s['peak_load']} "
            f"elastic_step={s.get('elastic_step')} "
            f"elastic_sxx_f={s.get('elastic_sxx_fem')} "
            f"elastic_sxx_h={s.get('elastic_sxx_hondros')} "
            f"note={s.get('note')}"
        )


if __name__ == "__main__":
    main()
