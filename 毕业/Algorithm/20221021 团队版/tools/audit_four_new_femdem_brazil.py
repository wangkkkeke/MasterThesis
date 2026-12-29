# -*- coding: utf-8 -*-
"""Four new-FemDem Brazil cases: strip05 / strip15 / xin135@15 / xin135@05.

Fy-Uy, peaks, broken bonds (scalar), FEM Damage, exploratory mode notes.
Does not claim xin135 success from higher peak load.
"""
from __future__ import annotations

import csv
import re
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
DEM = ROOT / "2026-10-02-FemDem-三维FEM-DEM"
NOTES = ROOT / "scans" / "four_new_femdem_compare"
FIG = NOTES / "figures"
NOTES.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)

# import binary M reader helpers
sys.path.insert(0, str(ROOT / "tools"))
from audit_sigt_fem_damage_dem_space import (  # noqa: E402
    cell_centroids_volumes,
    parse_binary_unstructured as read_vtk_bin,
)

CASES = [
    dict(
        tag="strip_05",
        label="条带05 (新版)",
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_sigt_05MPa",
        stem="12brazil_vstrip_arc_lscirc_r050_sigt_05MPa",
        xin=0.00975,
        sig_t_MPa=5,
        wide=False,
        color="C0",
        ls="-",
    ),
    dict(
        tag="strip_15",
        label="条带15 (新版)",
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_sigt_15MPax",
        stem="12brazil_vstrip_arc_lscirc_r050_sigt_15MPa",
        xin=0.00975,
        sig_t_MPa=15,
        wide=False,
        color="C1",
        ls="-",
    ),
    dict(
        tag="xin135_15",
        label="加宽15 xin135_v3",
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_sigt_15MPa_xin135_reweld_v3",
        stem="12brazil_vstrip_arc_lscirc_r050_sigt_15MPa_xin135_reweld_v3",
        xin=0.0135,
        sig_t_MPa=15,
        wide=True,
        color="C3",
        ls="--",
    ),
    dict(
        tag="xin135_05",
        label="加宽05 xin135_v3",
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_xin135_reweld_v3_sigt05",
        stem="12brazil_vstrip_arc_lscirc_r050_xin135_reweld_v3_sigt05",
        xin=0.0135,
        sig_t_MPa=5,
        wide=True,
        color="C2",
        ls="--",
    ),
]

H_CENTER = 0.003
RD = 0.0255


def write_csv(path, rows, fields=None):
    if not rows:
        return
    if fields is None:
        ks = set()
        for r in rows:
            ks |= set(r.keys())
        fields = sorted(ks)
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def read_bd(out, stem):
    p = out / f"z-BD-{stem}.csv"
    A = np.loadtxt(p, delimiter=",", skiprows=1)
    return A  # step,Uy,Fy,sigma,Ek,Es,Eg,E


def dt_eff(bd, vy=0.05):
    est = []
    for row in bd[1:10]:
        if row[0] > 0 and abs(row[1]) > 0:
            est.append(abs(row[1]) / (vy * row[0]))
    return float(np.median(est)) if est else None


def peak_row(bd):
    i = int(np.argmax(bd[:, 2]))
    return dict(step=float(bd[i, 0]), Uy=float(bd[i, 1]), Fy=float(bd[i, 2]), Ek=float(bd[i, 4]), i=i)


def bond_steps(out, stem):
    return sorted(int(p.stem.rsplit("-", 1)[-1]) for p in out.glob(f"{stem}-dem-bonds-*.vtk"))


def nearest_step(steps, target):
    return min(steps, key=lambda s: abs(s - target)) if steps else None


def read_bonds_broken(path: Path):
    raw = path.read_bytes()
    # ASCII path
    if b"ASCII" in raw[:80]:
        text = raw.decode("utf-8", errors="ignore").splitlines()
        i = next(k for k, t in enumerate(text) if t.startswith("POINTS"))
        npts = int(text[i].split()[1])
        pts = []
        for L in text[i + 1 :]:
            a = L.split()
            if len(a) >= 3:
                try:
                    pts.append([float(a[0]), float(a[1]), float(a[2])])
                except ValueError:
                    break
            if len(pts) >= npts:
                break
        pts = np.asarray(pts[:npts], float)
        j = next(k for k, t in enumerate(text) if t.startswith("LINES"))
        ncell = int(text[j].split()[1])
        k = next(m for m, t in enumerate(text) if t.startswith("SCALARS broken"))
        m = k + 1
        if text[m].startswith("LOOKUP"):
            m += 1
        vals = []
        while m < len(text) and len(vals) < ncell:
            if text[m].startswith("SCALARS") or text[m].startswith("VECTORS"):
                break
            vals.extend(int(float(x)) for x in text[m].split())
            m += 1
        br = np.asarray(vals[:ncell], int)
        A, B = pts[0::2][:ncell], pts[1::2][:ncell]
        mid = 0.5 * (A + B)
        return br, mid
    raise RuntimeError(f"non-ASCII bonds not handled: {path}")


def classify_mids(mid, xin):
    if len(mid) == 0:
        return dict(n=0, center=0, iface=0, end=0, wing=0)
    ax = np.abs(mid[:, 0])
    ay = np.abs(mid[:, 1])
    center = ax < H_CENTER
    iface = (ax > xin - 0.002) & (ax < xin + 0.002)
    end = ay > (RD - 0.006)
    # wing only meaningful for xin135: outside old strip
    wing = ax > 0.00975
    return dict(
        n=len(mid),
        center=int(center.sum()),
        iface=int(iface.sum()),
        end=int(end.sum()),
        wing=int(wing.sum()),
        frac_center=float(center.mean()),
        frac_iface=float(iface.mean()),
        frac_end=float(end.mean()),
        frac_wing=float(wing.mean()),
    )


def read_damage(path: Path):
    raw = path.read_bytes()
    if b"BINARY" in raw[:120] or (b"ASCII" not in raw[:80] and b"DATASET UNSTRUCTURED" in raw[:200]):
        try:
            vtk = read_vtk_bin(path)
        except Exception as e:
            return dict(ok=False, err=str(e))
    elif b"ASCII" in raw[:80]:
        # minimal ASCII unstructured / polydata with CELL Damage
        text = raw.decode("utf-8", errors="ignore").splitlines()
        # try POINTS + CELLS
        try:
            i = next(k for k, t in enumerate(text) if t.startswith("POINTS"))
            npts = int(text[i].split()[1])
            pts = []
            for L in text[i + 1 :]:
                a = L.split()
                if len(a) >= 3:
                    try:
                        pts.append([float(a[0]), float(a[1]), float(a[2])])
                    except ValueError:
                        break
                if len(pts) >= npts:
                    break
            pts = np.asarray(pts[:npts], float)
            j = next(k for k, t in enumerate(text) if t.startswith("CELLS") or t.startswith("CELLS "))
            # parse cells
            parts = text[j].split()
            ncell = int(parts[1])
            conn = []
            m = j + 1
            while m < len(text) and len(conn) < ncell:
                a = text[m].split()
                if not a:
                    m += 1
                    continue
                if a[0].isalpha():
                    break
                nn = int(a[0])
                ids = [int(x) for x in a[1 : 1 + nn]]
                conn.append(ids)
                m += 1
            k = next(m for m, t in enumerate(text) if t.startswith("SCALARS Damage") or t.startswith("SCALARS damage"))
            m = k + 1
            if text[m].startswith("LOOKUP"):
                m += 1
            vals = []
            while m < len(text) and len(vals) < ncell:
                if text[m].startswith("SCALARS") or text[m].startswith("VECTORS"):
                    break
                vals.extend(float(x) for x in text[m].split())
                m += 1
            dmg = np.asarray(vals[:ncell], float)
            cens, vols = cell_centroids_volumes(pts, conn)
            vtk = dict(pts=pts, conn=conn, cell={"Damage": dmg}, cens=cens, vols=vols)
        except Exception as e:
            return dict(ok=False, err=f"ascii:{e}")
    else:
        try:
            vtk = read_vtk_bin(path)
        except Exception as e:
            return dict(ok=False, err=str(e))

    if "cens" not in vtk:
        cens, vols = cell_centroids_volumes(vtk["pts"], vtk["conn"])
    else:
        cens, vols = vtk["cens"], vtk["vols"]
    if "Damage" not in vtk["cell"]:
        # try any damage-like
        keys = list(vtk["cell"].keys())
        return dict(ok=False, err=f"no Damage; keys={keys[:12]}")
    dmg = np.asarray(vtk["cell"]["Damage"], float)
    gt0 = dmg > 0
    V = np.nansum(vols)
    V0 = float(np.nansum(vols[gt0])) if gt0.any() else 0.0
    # near platen / high |y|
    end = np.abs(cens[:, 1]) > (RD - 0.008)
    wing_side = np.abs(cens[:, 0]) > 0.012
    return dict(
        ok=True,
        ncell=len(dmg),
        Damage_mean=float(dmg.mean()),
        Damage_max=float(dmg.max()),
        n_gt0=int(gt0.sum()),
        frac_n_gt0=float(gt0.mean()),
        frac_V_gt0=(V0 / V) if V > 0 else float("nan"),
        frac_V_gt0_end=float(np.nansum(vols[gt0 & end]) / V) if V > 0 else float("nan"),
        frac_V_gt0_wingx=float(np.nansum(vols[gt0 & wing_side]) / V) if V > 0 else float("nan"),
        cens=cens,
        dmg=dmg,
        vols=vols,
    )


def main():
    summary = []
    curves = {}
    frame_rows = []
    spat_rows = []

    for cfg in CASES:
        assert cfg["out"].is_dir(), cfg["out"]
        bd = read_bd(cfg["out"], cfg["stem"])
        dte = dt_eff(bd)
        pk = peak_row(bd)
        steps = bond_steps(cfg["out"], cfg["stem"])
        # post-peak: first frame with Fy < 0.5*peak after peak, or last
        post_i = None
        for i in range(pk["i"], len(bd)):
            if bd[i, 2] < 0.5 * pk["Fy"]:
                post_i = i
                break
        post = None
        if post_i is not None:
            post = dict(step=float(bd[post_i, 0]), Uy=float(bd[post_i, 1]), Fy=float(bd[post_i, 2]))
        last = dict(step=float(bd[-1, 0]), Uy=float(bd[-1, 1]), Fy=float(bd[-1, 2]), Ek=float(bd[-1, 4]))

        # key analysis steps: near peak, ~0.7 peak Fy drop, last available vtk
        s_peak = nearest_step(steps, int(pk["step"]))
        s_post = nearest_step(steps, int(post["step"])) if post else (steps[-1] if steps else None)
        s_early = nearest_step(steps, max(1, int(0.3 * pk["step"])))
        key_steps = []
        for role, s in (("early", s_early), ("peak", s_peak), ("post", s_post), ("last", steps[-1] if steps else None)):
            if s is None:
                continue
            key_steps.append((role, s))

        # broken series (subsample)
        stride = max(1, len(steps) // 40)
        use = steps[::stride]
        if steps and steps[-1] not in use:
            use.append(steps[-1])
        br_series = []
        for s in use:
            br, mid = read_bonds_broken(cfg["out"] / f"{cfg['stem']}-dem-bonds-{s}.vtk")
            n_br = int((br != 0).sum())
            br_series.append((s, n_br))
        # first nonzero broken
        first_br = next((s for s, n in br_series if n > 0), None)

        curves[cfg["tag"]] = dict(bd=bd, br_series=br_series, dt_eff=dte, peak=pk)

        # detailed frames
        for role, s in key_steps:
            br, mid = read_bonds_broken(cfg["out"] / f"{cfg['stem']}-dem-bonds-{s}.vtk")
            mids_b = mid[br != 0]
            cl = classify_mids(mids_b, cfg["xin"])
            # Uy/Fy at this step from BD
            j = int(np.argmin(np.abs(bd[:, 0] - s)))
            dmg_path = cfg["out"] / f"{cfg['stem']}-M-{s}.vtk"
            dinfo = read_damage(dmg_path) if dmg_path.is_file() else dict(ok=False, err="missing")
            spat_rows.append(
                dict(
                    tag=cfg["tag"],
                    role=role,
                    step=s,
                    Uy_mm=float(bd[j, 1] * 1e3),
                    Fy=float(bd[j, 2]),
                    n_broken=int((br != 0).sum()),
                    **{f"br_{k}": v for k, v in cl.items() if k != "n"},
                    Damage_ok=dinfo.get("ok"),
                    Damage_mean=dinfo.get("Damage_mean"),
                    Damage_max=dinfo.get("Damage_max"),
                    Damage_n_gt0=dinfo.get("n_gt0"),
                    Damage_fracV_gt0=dinfo.get("frac_V_gt0"),
                    Damage_fracV_end=dinfo.get("frac_V_gt0_end"),
                    Damage_err=dinfo.get("err", ""),
                )
            )
            # save scatter figs for peak/post
            if role in ("peak", "post"):
                fig, axes = plt.subplots(1, 2, figsize=(9.2, 4.5), dpi=130)
                ax = axes[0]
                if len(mids_b):
                    ax.scatter(mids_b[:, 0], mids_b[:, 1], s=4, c="C3", alpha=0.7)
                ax.axvline(cfg["xin"], color="C0", ls="--", lw=0.7)
                ax.axvline(-cfg["xin"], color="C0", ls="--", lw=0.7)
                ax.axvline(H_CENTER, color="0.5", ls=":", lw=0.6)
                ax.axvline(-H_CENTER, color="0.5", ls=":", lw=0.6)
                ax.set_aspect("equal")
                ax.set_title(f"{cfg['tag']} {role} broken n={cl['n']}")
                ax = axes[1]
                if dinfo.get("ok"):
                    msk = dinfo["dmg"] > 0
                    if msk.any():
                        sc = ax.scatter(
                            dinfo["cens"][msk, 0],
                            dinfo["cens"][msk, 1],
                            c=dinfo["dmg"][msk],
                            s=6,
                            cmap="hot_r",
                            vmin=0,
                            vmax=max(0.2, float(dinfo["Damage_max"])),
                        )
                        plt.colorbar(sc, ax=ax, fraction=0.046, label="Damage")
                    ax.set_title(f"FEM Damage gt0 n={dinfo['n_gt0']}")
                else:
                    ax.text(0.1, 0.5, f"Damage N/A\n{dinfo.get('err','')}", transform=ax.transAxes)
                ax.axvline(cfg["xin"], color="C0", ls="--", lw=0.7)
                ax.axvline(-cfg["xin"], color="C0", ls="--", lw=0.7)
                ax.set_aspect("equal")
                fig.suptitle(f"{cfg['label']} step={s} Uy={bd[j,1]*1e3:.2f}mm Fy={bd[j,2]:.0f}N")
                fig.tight_layout()
                fig.savefig(FIG / f"{cfg['tag']}_{role}_broken_Damage.png")
                plt.close(fig)

        summary.append(
            dict(
                tag=cfg["tag"],
                label=cfg["label"],
                wide=cfg["wide"],
                sig_t_MPa=cfg["sig_t_MPa"],
                xin_mm=cfg["xin"] * 1e3,
                dt_eff=dte,
                last_step=last["step"],
                last_Uy_mm=last["Uy"] * 1e3,
                last_Fy=last["Fy"],
                peak_step=pk["step"],
                peak_Uy_mm=pk["Uy"] * 1e3,
                peak_Fy=pk["Fy"],
                peak_Ek=pk["Ek"],
                post_step=post["step"] if post else None,
                post_Uy_mm=(post["Uy"] * 1e3) if post else None,
                post_Fy=post["Fy"] if post else None,
                first_broken_step=first_br,
                n_bond_vtk=len(steps),
                n_broken_at_peak=next(
                    (r["n_broken"] for r in spat_rows if r["tag"] == cfg["tag"] and r["role"] == "peak"),
                    None,
                ),
                n_broken_at_post=next(
                    (r["n_broken"] for r in spat_rows if r["tag"] == cfg["tag"] and r["role"] == "post"),
                    None,
                ),
                frac_center_at_peak=next(
                    (r["br_frac_center"] for r in spat_rows if r["tag"] == cfg["tag"] and r["role"] == "peak"),
                    None,
                ),
                frac_end_at_peak=next(
                    (r["br_frac_end"] for r in spat_rows if r["tag"] == cfg["tag"] and r["role"] == "peak"),
                    None,
                ),
                Damage_fracV_peak=next(
                    (r["Damage_fracV_gt0"] for r in spat_rows if r["tag"] == cfg["tag"] and r["role"] == "peak"),
                    None,
                ),
                Damage_fracV_end_peak=next(
                    (r["Damage_fracV_end"] for r in spat_rows if r["tag"] == cfg["tag"] and r["role"] == "peak"),
                    None,
                ),
            )
        )

        # downsample BD
        ds = max(1, len(bd) // 2500)
        write_csv(
            NOTES / f"curve_{cfg['tag']}_BD.csv",
            [dict(step=float(r[0]), Uy_m=float(r[1]), Fy=float(r[2]), Ek=float(r[4])) for r in bd[::ds]],
        )
        write_csv(
            NOTES / f"curve_{cfg['tag']}_broken.csv",
            [dict(step=s, n_broken=n) for s, n in br_series],
        )

    write_csv(NOTES / "summary_peaks.csv", summary)
    write_csv(NOTES / "frames_broken_Damage.csv", spat_rows)

    # overlays
    fig, axes = plt.subplots(2, 2, figsize=(11.0, 7.5), dpi=140)
    for cfg in CASES:
        bd = curves[cfg["tag"]]["bd"]
        axes[0, 0].plot(np.abs(bd[:, 1]) * 1e3, bd[:, 2], cfg["ls"], color=cfg["color"], lw=1.1, label=cfg["label"])
        axes[0, 1].plot(bd[:, 0] / 1e6, bd[:, 2], cfg["ls"], color=cfg["color"], lw=1.0, label=cfg["label"])
        axes[1, 0].plot(np.abs(bd[:, 1]) * 1e3, bd[:, 4], cfg["ls"], color=cfg["color"], lw=1.0, label=cfg["label"])
        ser = curves[cfg["tag"]]["br_series"]
        # map step->Uy
        uy = np.interp([s for s, _ in ser], bd[:, 0], np.abs(bd[:, 1]))
        axes[1, 1].plot(uy * 1e3, [n for _, n in ser], cfg["ls"] + "o", color=cfg["color"], ms=3, lw=0.9, label=cfg["label"])
    axes[0, 0].set_xlabel("|Uy| (mm)")
    axes[0, 0].set_ylabel("Fy (N)")
    axes[0, 0].set_title("Fy–Uy (compare on displacement)")
    axes[0, 0].legend(fontsize=7)
    axes[0, 1].set_xlabel("step / 1e6")
    axes[0, 1].set_ylabel("Fy (N)")
    axes[0, 1].set_title("Fy–step (raw; dt_eff~5e-8 for new runs)")
    axes[0, 1].legend(fontsize=7)
    axes[1, 0].set_xlabel("|Uy| (mm)")
    axes[1, 0].set_ylabel("Ek (J)")
    axes[1, 0].set_title("Ek–Uy")
    axes[1, 0].legend(fontsize=7)
    axes[1, 1].set_xlabel("|Uy| (mm)")
    axes[1, 1].set_ylabel("n broken bonds")
    axes[1, 1].set_title("DEM broken vs Uy")
    axes[1, 1].legend(fontsize=7)
    fig.suptitle("New FemDem: strip05/15 vs xin135@05/15 (exploratory)")
    fig.tight_layout()
    fig.savefig(FIG / "overlay_Fy_Uy_Ek_broken.png")
    plt.close(fig)

    # paired overlays: 05 strip vs xin135_05; 15 strip vs xin135_15
    for a, b, title in (
        ("strip_05", "xin135_05", "05 MPa: strip vs xin135"),
        ("strip_15", "xin135_15", "15 MPa: strip vs xin135"),
    ):
        fig, ax = plt.subplots(figsize=(6.4, 4.2), dpi=140)
        for tag in (a, b):
            cfg = next(c for c in CASES if c["tag"] == tag)
            bd = curves[tag]["bd"]
            ax.plot(np.abs(bd[:, 1]) * 1e3, bd[:, 2], cfg["ls"], color=cfg["color"], lw=1.2, label=cfg["label"])
        ax.set_xlabel("|Uy| (mm)")
        ax.set_ylabel("Fy (N)")
        ax.set_title(title)
        ax.legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(FIG / f"pair_{a}_vs_{b}_Fy_Uy.png")
        plt.close(fig)

    # short conclusions (exploratory, not success claim)
    def get(tag, key):
        return next(r[key] for r in summary if r["tag"] == tag)

    concl = [
        dict(
            item="scope",
            answer="4 new-FemDem cases only; old-solver curves not regression target",
            code="scope",
        ),
        dict(
            item="dt_note",
            answer="all new runs show dt_eff~5e-8 from BD despite inp 1.2e-8; compare on Uy",
            code="limit",
        ),
        dict(
            item="peaks",
            answer=(
                f"strip05 Fy={get('strip_05','peak_Fy'):.0f}@{get('strip_05','peak_Uy_mm'):.2f}mm; "
                f"xin135_05 Fy={get('xin135_05','peak_Fy'):.0f}@{get('xin135_05','peak_Uy_mm'):.2f}mm; "
                f"strip15 Fy={get('strip_15','peak_Fy'):.0f}@{get('strip_15','peak_Uy_mm'):.2f}mm; "
                f"xin135_15 Fy={get('xin135_15','peak_Fy'):.0f}@{get('xin135_15','peak_Uy_mm'):.2f}mm"
            ),
            code="",
        ),
        dict(
            item="broken_at_peak",
            answer=(
                f"strip05 n={get('strip_05','n_broken_at_peak')} center={get('strip_05','frac_center_at_peak')}; "
                f"xin135_05 n={get('xin135_05','n_broken_at_peak')} center={get('xin135_05','frac_center_at_peak')}; "
                f"strip15 n={get('strip_15','n_broken_at_peak')} center={get('strip_15','frac_center_at_peak')}; "
                f"xin135_15 n={get('xin135_15','n_broken_at_peak')} center={get('xin135_15','frac_center_at_peak')}"
            ),
            code="",
        ),
        dict(
            item="Damage_at_peak",
            answer=(
                f"strip05 Vfrac={get('strip_05','Damage_fracV_peak')} end={get('strip_05','Damage_fracV_end_peak')}; "
                f"xin135_05 Vfrac={get('xin135_05','Damage_fracV_peak')} end={get('xin135_05','Damage_fracV_end_peak')}; "
                f"strip15 Vfrac={get('strip_15','Damage_fracV_peak')} end={get('strip_15','Damage_fracV_end_peak')}; "
                f"xin135_15 Vfrac={get('xin135_15','Damage_fracV_peak')} end={get('xin135_15','Damage_fracV_end_peak')}"
            ),
            code="",
        ),
        dict(
            item="verdict_hint",
            answer=(
                "Higher peak ≠ success. Judge by: less end FEM Damage, less dispersed DEM breaks, "
                "clear diametral crack, peak/postpeak sync with crack growth. See figures/frames CSV."
            ),
            code="exploratory",
        ),
        dict(item="outdir", answer=str(NOTES), code=""),
    ]
    write_csv(NOTES / "short_conclusions.csv", concl, ["item", "answer", "code"])

    print("NOTES", NOTES)
    for r in summary:
        print(
            r["tag"],
            f"peakFy={r['peak_Fy']:.0f}@{r['peak_Uy_mm']:.2f}mm",
            f"br_peak={r['n_broken_at_peak']}",
            f"ctr={r['frac_center_at_peak']}",
            f"DamV={r['Damage_fracV_peak']}",
        )


if __name__ == "__main__":
    main()
