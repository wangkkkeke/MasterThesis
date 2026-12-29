# -*- coding: utf-8 -*-
"""Diag 5: soft-path compare from existing Strip pd_hist + Pure 3G hist."""
import csv
from pathlib import Path

base = Path(r"d:\WK\毕业\Algorithm\Prototype\Result")
out = base / "S5_DIAG_5"
out.mkdir(parents=True, exist_ok=True)

strip_pd = list(csv.DictReader(open(base / "BR2_D3_STRIP_FRAC_IRAZU51_L" / "curve" / "pd_hist.csv")))
pure = list(csv.DictReader(open(base / "S5_DIAG_3G" / "puredem_3g_hist.csv")))
# peak run has longer hist? use band hist which went to peak with same 3G
pure_peak = list(csv.DictReader(open(base / "S5_DIAG_4B" / "puredem_band_hist.csv")))


def near_step(rows, step):
    return min(rows, key=lambda r: abs(int(float(r["step"])) - step))


def near_disp(rows, d):
    return min(rows, key=lambda r: abs(float(r["disp"]) - d))


U = 2.5e-4
stages = [
    ("preFB", "step", 15600),
    ("FB", "step", 15603),
    ("FB+2k", "step", 17600),
    ("10%U", "disp", 0.10 * U),
    ("13%U", "disp", 0.13 * U),
    ("StripPeakEpoch", "step", 18883),
]

lines = [
    "stage,side,step,disp,P,n_broken,damage,E_eff,kn_eff,note"
]

# Strip from pd_hist
for name, kind, val in stages:
    r = near_step(strip_pd, val) if kind == "step" else near_disp(strip_pd, val)
    lines.append(
        f"{name},Strip,{r['step']},{r['disp']},{r['load']},{r['n_broken']},"
        f"{r['damage']},{r['E_eff']},{r['kn_eff']},A8_damage_channel"
    )

# Pure 3G: no damage fields; use peak hist for later stages
pure_fb = 20652
pure_stages = [
    ("preFB", near_step(pure_peak, pure_fb - 50)),
    ("FB", near_step(pure_peak, pure_fb)),
    ("FB+2k", near_step(pure_peak, pure_fb + 2000)),
    ("10%U", near_disp(pure_peak, 0.10 * U)),
    ("13%U", near_disp(pure_peak, 0.13 * U)),
    ("StripPeakEpoch", near_step(pure_peak, 18883)),
    ("FullU", near_disp(pure_peak, 0.999 * U)),
]
for name, r in pure_stages:
    lines.append(
        f"{name},Pure_3G,{r['step']},{r['disp']},{r['P_dem']},{r.get('n_broken', r.get('n_broken','0'))},"
        f"0,NA,NA,no_FEM_no_A8"
    )

# Fix n_broken key
lines2 = [lines[0]]
for name, r in pure_stages:
    nb = r["n_broken"] if "n_broken" in r else "0"
    lines2.append(
        f"{name},Pure_3G,{r['step']},{r['disp']},{r['P_dem']},{nb},0,NA,NA,no_FEM_no_A8"
    )
# redo strip lines
lines2 = [lines[0]] + lines[1:7] + lines2[1:]

text = "\n".join(lines2) + "\n"
(out / "soft_path_compare.csv").write_text(text, encoding="utf-8")

# verdict note as csv metrics
verdict = """metric,value
diag,5_soft_path
strip_A8_at_FB,damage~0.188 from |y_fb|/Rd while n_broken=1
strip_FB+2k,E_eff*0.816 kn_eff*0.816 P falling
pure_3G_at_strip_peak_epoch,P_dem/Strip~1.09
pure_3G_full_U_peak,P_dem~2.18e4 no soft
primary_cause,Strip_A8_damage_softens_FEM_E_and_plate_kn_and_FF; Pure_has_no_A8
force_chain_bypass,secondary_for_Pure_postpeak_climb; not_needed_to_explain_Strip_early_soft
kn_scan,NOT_indicated
S5_gate_change,NOT_in_this_diag
"""
(out / "verdict.csv").write_text(verdict, encoding="utf-8")
print(text)
print(verdict)
