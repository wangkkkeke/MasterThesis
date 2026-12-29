# -*- coding: utf-8 -*-
"""Analyze single-contact Monitor channels (no EA/H primary; no Path-A)."""
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
MON = Path(
    r"D:\WK\毕业\Algorithm\20221021 团队版\2026-11-02-FemDem-团队版"
    r"\out-MONITOR_FY_CONTACT_CAL"
)
OUT = ROOT / "results"
OUT.mkdir(exist_ok=True)


def load_mon(name: str):
    rows = []
    with (MON / name).open(encoding="utf-8", errors="replace") as f:
        for row in csv.DictReader(f):
            clean = {k.strip(): v.strip() for k, v in row.items()}
            rows.append(
                {
                    k: int(float(clean[k]))
                    if k in ("nhcstep", "ncmstep")
                    else float(clean[k])
                    for k in clean
                }
            )
    return rows


def s(rows, key):
    return np.array([r[key] for r in rows], dtype=float)


def main():
    names = {
        "plate_all": "zMonitor-Node-plate_all.csv",
        "plate_contact": "zMonitor-Node-plate_contact.csv",
        "plate_noncontact": "zMonitor-Node-plate_noncontact.csv",
        "spec_contact": "zMonitor-Node-spec_contact.csv",
        "spec_bot": "zMonitor-Node-spec_bot.csv",
    }
    data = {k: load_mon(v) for k, v in names.items()}
    step = s(data["plate_all"], "nhcstep").astype(int)
    t = s(data["plate_all"], "t_mech(s)")
    uy = s(data["plate_all"], "Uy(m)")
    vy = s(data["plate_all"], "Vy(m/s)")

    Fpa = s(data["plate_all"], "Fy(N)")
    Fpc = s(data["plate_contact"], "Fy(N)")
    Fpn = s(data["plate_noncontact"], "Fy(N)")
    Fsc = s(data["spec_contact"], "Fy(N)")
    Fsb = s(data["spec_bot"], "Fy(N)")
    Wpa = s(data["plate_all"], "Wy(J)")

    # action-reaction proxy between contact faces
    ar = Fpc + Fsc
    # full vs contact on plate
    d_full_face = Fpa - Fpc
    # sum plate contact+noncontact vs all
    d_parts = (Fpc + Fpn) - Fpa
    # global balance-ish: plate_all + spec_bot (not necessarily 0 with inertia)
    bal_ps = Fpa + Fsb
    denom = np.maximum(np.maximum(np.abs(Fpa), np.abs(Fsb)), 1e-30)
    eta_ps = np.abs(bal_ps) / denom

    i0 = int(0.8 * len(step))
    lines = []
    lines.append("MONITOR_FY_CONTACT_CAL analysis")
    lines.append(f"n={len(step)} t_end={t[-1]:.6e} Uy_plate={uy[-1]:.6e} Vy={vy[-1]:.6e}")
    lines.append("--- end ---")
    lines.append(f"Fy plate_all={Fpa[-1]:.6e}")
    lines.append(f"Fy plate_contact={Fpc[-1]:.6e}")
    lines.append(f"Fy plate_noncontact={Fpn[-1]:.6e}")
    lines.append(f"Fy spec_contact={Fsc[-1]:.6e}")
    lines.append(f"Fy spec_bot={Fsb[-1]:.6e}")
    lines.append(f"Fpc+Fsc={ar[-1]:.6e} |ar|/max(|Fpc|,|Fsc|)={(abs(ar[-1])/max(abs(Fpc[-1]),abs(Fsc[-1]),1e-30)):.6e}")
    lines.append(f"Fpa-Fpc={d_full_face[-1]:.6e} |d|/max(|Fpa|,1)={(abs(d_full_face[-1])/max(abs(Fpa[-1]),1)):.6e}")
    lines.append(f"(Fpc+Fpn)-Fpa={d_parts[-1]:.6e}")
    lines.append(f"Fpa+Fsb={bal_ps[-1]:.6e} eta_ps={eta_ps[-1]:.6e}")
    lines.append(f"Wy_plate_all all0={bool(np.all(np.abs(Wpa)<1e-30))}")

    lines.append("--- late20% ---")
    lines.append(f"mean |Fpc+Fsc|/max(|Fpc|,|Fsc|)={np.mean(np.abs(ar[i0:])/np.maximum(np.maximum(np.abs(Fpc[i0:]),np.abs(Fsc[i0:])),1e-30)):.6e}")
    lines.append(f"mean |Fpa-Fpc|/max(|Fpa|,1)={np.mean(np.abs(d_full_face[i0:])/np.maximum(np.abs(Fpa[i0:]),1.0)):.6e}")
    lines.append(f"mean eta_ps={eta_ps[i0:].mean():.6e} max={eta_ps[i0:].max():.6e}")
    lines.append(f"mean Fpa={Fpa[i0:].mean():.6e} Fpc={Fpc[i0:].mean():.6e} Fsc={Fsc[i0:].mean():.6e} Fsb={Fsb[i0:].mean():.6e}")

    # early preload window: first 50 samples
    n_e = min(50, len(step))
    lines.append("--- early first50 ---")
    lines.append(
        f"mean Fpa={Fpa[:n_e].mean():.6e} Fpc={Fpc[:n_e].mean():.6e} "
        f"Fsc={Fsc[:n_e].mean():.6e} Fsb={Fsb[:n_e].mean():.6e}"
    )
    lines.append(
        f"end-early Delta Fpa={Fpa[-1]-Fpa[0]:.6e} "
        f"Delta Fpc={Fpc[-1]-Fpc[0]:.6e} Delta Fsb={Fsb[-1]-Fsb[0]:.6e}"
    )

    # Q&A style acceptance notes (facts only)
    lines.append("--- acceptance facts (no Path-A) ---")
    ratio_ar = abs(ar[-1]) / max(abs(Fpc[-1]), abs(Fsc[-1]), 1e-30)
    ratio_fc = abs(d_full_face[-1]) / max(abs(Fpa[-1]), 1e-30)
    if ratio_ar < 0.05 and np.sign(Fpc[-1]) * np.sign(Fsc[-1]) < 0:
        lines.append("Q1: contact-face pair near opposite & close in magnitude at end -> YES-ish")
    else:
        lines.append("Q1: contact-face pair NOT close action-reaction at end -> NO/unclear")
    if ratio_fc < 0.05:
        lines.append("Q2: plate_all ~ plate_contact at end -> YES-ish")
    else:
        lines.append("Q2: plate_all differs from plate_contact at end -> NO (investigate noncontact/constraints)")
    lines.append(f"Q3: plate_noncontact end Fy={Fpn[-1]:.6e} (contribution to full-vs-face gap)")
    lines.append("Q4: compare early means vs end-early Delta above for overlap preload vs incremental")
    lines.append("Q5: eta_ps uses plate_all+spec_bot only; inertia not reconstructed here")

    text = "\n".join(lines) + "\n"
    (OUT / "CONTACT_COMPARE.txt").write_text(text, encoding="utf-8")
    print(text)

    fig, axs = plt.subplots(3, 1, figsize=(9, 9), sharex=True)
    axs[0].plot(step, Fpa, label="plate_all", lw=0.9)
    axs[0].plot(step, Fpc, label="plate_contact", lw=0.9)
    axs[0].plot(step, Fpn, label="plate_noncontact", lw=0.8, alpha=0.8)
    axs[0].plot(step, Fsc, label="spec_contact", lw=0.9)
    axs[0].plot(step, Fsb, label="spec_bot", lw=0.9)
    axs[0].set_ylabel("Fy (N)")
    axs[0].legend(fontsize=8, ncol=2)
    axs[0].set_title("Single-contact Monitor Fy channels")

    axs[1].plot(step, ar, label="Fpc+Fsc", lw=0.9)
    axs[1].plot(step, d_full_face, label="Fpa-Fpc", lw=0.9)
    axs[1].plot(step, bal_ps, label="Fpa+Fsb", lw=0.8)
    axs[1].set_ylabel("N")
    axs[1].legend(fontsize=8)

    axs[2].plot(step, uy, label="Uy_plate", lw=0.9)
    axs[2].plot(step, Wpa, label="Wy_plate_all", lw=0.8)
    axs[2].set_xlabel("nhcstep")
    axs[2].set_ylabel("Uy / Wy")
    axs[2].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "CONTACT_Fy_channels.png", dpi=140)
    print("FIG", OUT / "CONTACT_Fy_channels.png")


if __name__ == "__main__":
    main()
