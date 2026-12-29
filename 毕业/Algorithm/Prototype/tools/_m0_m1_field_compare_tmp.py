# -*- coding: utf-8 -*-
"""Compare band035 M0 vs M1 FIELD_AUDIT contact + field metrics."""
from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8")

SEEDS = [20260819, 20260820, 20260821, 20260822, 20260823]
ROOT = Path("Result")


def cv(vals):
    vals = [v for v in vals if v > 0]
    if len(vals) < 2:
        return float("nan")
    m = sum(vals) / len(vals)
    return math.sqrt(sum((v - m) ** 2 for v in vals) / len(vals)) / m


def last_ledger(base: Path):
    p = base / "monitor/mapx_ledger.csv"
    if not p.is_file():
        return None
    rows = list(csv.DictReader(open(p, newline="")))
    return rows[-1] if rows else None


def hits_stats(base: Path):
    hits = sorted(base.glob("report/mapx_hits_*.csv"))
    if not hits:
        return None
    # prefer last
    path = hits[-1]
    top, bot = [], []
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            (top if r["plate"] == "top" else bot).append(float(r["fn"]))
    Pt = sum(top)
    Pb = sum(bot)
    return {
        "step": int(path.stem.split("_")[-1]),
        "nT": len(top),
        "nB": len(bot),
        "cvT": cv(top),
        "cvB": cv(bot),
        "fmaxT": max(top) if top else 0.0,
        "fmaxB": max(bot) if bot else 0.0,
        "fmaxP_T": (max(top) / Pt) if Pt > 0 else float("nan"),
        "fmaxP_B": (max(bot) / Pb) if Pb > 0 else float("nan"),
        "Pt": Pt,
        "Pb": Pb,
    }


def field_metrics(base: Path):
    # reuse tools/puredem_patch_field_audit helpers lightly
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "pfa", "tools/puredem_patch_field_audit.py"
    )
    pfa = importlib.util.module_from_spec(spec)
    try:
        spec.loader.exec_module(pfa)
    except Exception as e:
        return {"err": str(e)}
    # try compute from audit csv + bonds
    try:
        if hasattr(pfa, "summarize_case"):
            return pfa.summarize_case(base)
        if hasattr(pfa, "case_metrics"):
            return pfa.case_metrics(base)
    except Exception:
        pass
    # fallback: read puredem_field_audit.csv stop info only
    fa = base / "report/puredem_field_audit.csv"
    if fa.is_file():
        rows = list(csv.DictReader(open(fa, newline="")))
        return {"audit": rows[-1] if rows else None}
    return {}


print("=" * 78)
print("M0 vs M1 FIELD compare (band035)")
print("=" * 78)

rows = []
for tag in ("m0", "m1"):
    for seed in SEEDS:
        base = ROOT / f"BR2_BPM_L3XBC_PUREDEM_Rbase_band035_{tag}_s{seed}u"
        if not base.is_dir():
            print(f"MISSING {base.name}")
            continue
        led = last_ledger(base)
        hs = hits_stats(base)
        unc_t = unc_b = float("nan")
        if led and "uncovered_top" in led:
            unc_t = float(led["uncovered_top"])
            unc_b = float(led["uncovered_bot"])
        Pt = float(led["P_top"]) if led else float("nan")
        Pb = float(led["P_bot"]) if led else float("nan")
        eff_t = int(float(led["eff_top"])) if led else -1
        eff_b = int(float(led["eff_bot"])) if led else -1
        miss_t = int(float(led["miss_top"])) if led else -1
        miss_b = int(float(led["miss_bot"])) if led else -1
        rec = {
            "tag": tag,
            "seed": seed,
            "nT": hs["nT"] if hs else -1,
            "nB": hs["nB"] if hs else -1,
            "fmaxP_T": hs["fmaxP_T"] if hs else float("nan"),
            "fmaxP_B": hs["fmaxP_B"] if hs else float("nan"),
            "cvT": hs["cvT"] if hs else float("nan"),
            "cvB": hs["cvB"] if hs else float("nan"),
            "effT": eff_t,
            "effB": eff_b,
            "missT": miss_t,
            "missB": miss_b,
            "uncT": unc_t,
            "uncB": unc_b,
            "unc_frac": (
                (unc_t + unc_b) / (Pt + Pb) if (Pt + Pb) > 0 else float("nan")
            ),
            "P_ratio": float(led["P_ratio"]) if led else float("nan"),
        }
        rows.append(rec)

print(
    f"{'tag':3} {'seed':>10} {'nT':>3} {'nB':>3} {'Fmax/P_T':>8} {'Fmax/P_B':>8} "
    f"{'CV_T':>6} {'CV_B':>6} {'effT/B':>7} {'missT/B':>8} {'unc%':>6} {'Pratio':>6}"
)
for r in rows:
    print(
        f"{r['tag']:3} {r['seed']:10d} {r['nT']:3d} {r['nB']:3d} "
        f"{r['fmaxP_T']:8.3f} {r['fmaxP_B']:8.3f} {r['cvT']:6.3f} {r['cvB']:6.3f} "
        f"{r['effT']:2d}/{r['effB']:<2d} {r['missT']:2d}/{r['missB']:<2d} "
        f"{100*r['unc_frac']:6.2f} {r['P_ratio']:6.3f}"
    )

# means
for tag in ("m0", "m1"):
    sub = [r for r in rows if r["tag"] == tag]
    if not sub:
        continue

    def m(k):
        vs = [r[k] for r in sub if r[k] == r[k]]
        return sum(vs) / len(vs) if vs else float("nan")

    print(
        f"MEAN {tag}: nT/B={m('nT'):.1f}/{m('nB'):.1f} "
        f"Fmax/P={m('fmaxP_T'):.3f}/{m('fmaxP_B'):.3f} "
        f"CV={m('cvT'):.3f}/{m('cvB'):.3f} unc%={100*m('unc_frac'):.2f} "
        f"|dN|/N={(abs(m('nT')-m('nB'))/(0.5*(m('nT')+m('nB')))):.3f}"
    )

# field R_co etc via existing tool
print("\n--- field metrics (puredem_patch_field_audit) ---")
import subprocess

cmd = [
    sys.executable,
    "tools/puredem_patch_field_audit.py",
]
# check if script accepts args
text = Path("tools/puredem_patch_field_audit.py").read_text(encoding="utf-8", errors="ignore")
if "argparse" in text or "__main__" in text:
    # manual inline compute using _v3_field_compare style
    pass

# inline fair-domain style from _v3 if available
try:
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "vc", "tools/_v3_field_compare_tmp.py"
    )
    # too coupled; simple bond util from ff_overload at stop
except Exception:
    pass

for tag in ("m0", "m1"):
    for seed in SEEDS:
        base = ROOT / f"BR2_BPM_L3XBC_PUREDEM_Rbase_band035_{tag}_s{seed}u"
        fa = base / "report/puredem_field_audit.csv"
        if fa.is_file():
            r = list(csv.DictReader(open(fa, newline="")))[-1]
            print(f"{tag} s{seed}: {r}")
