#!/usr/bin/env python3
"""Quick crack animation preview from Crack_step_*.vtk (no ParaView)."""
from __future__ import annotations

import re
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "Result" / "BR2_G0_P2_a20" / "vtk"
OUT = ROOT / "Result" / "BR2_G0_P2_a20" / "preview_crack"
RD = 0.05


def parse_crack(path: Path):
    text = path.read_text(encoding="utf-8", errors="replace")
    m = re.search(r"POINTS\s+(\d+)\s+double", text)
    if not m:
        return np.zeros((0, 2)), np.zeros(0, dtype=int)
    npts = int(m.group(1))
    if npts == 0:
        return np.zeros((0, 2)), np.zeros(0, dtype=int)
    body = text[m.end() :]
    toks = body.split()
    pts = np.array(
        [[float(toks[3 * i]), float(toks[3 * i + 1])] for i in range(npts)],
        dtype=float,
    )
    # each broken bond = 2 points in order
    n_lines = npts // 2
    segs = pts.reshape(n_lines, 2, 2)

    # BreakStep CELL_DATA
    sm = re.search(r"SCALARS\s+BreakStep\s+int\s+1", text)
    bsteps = np.zeros(n_lines, dtype=int)
    if sm:
        rest = text[sm.end() :].splitlines()
        started = False
        vals = []
        for ln in rest:
            ln = ln.strip()
            if not started:
                if ln.startswith("LOOKUP_TABLE"):
                    started = True
                continue
            if not ln or ln.startswith("SCALARS"):
                break
            vals.append(int(float(ln.split()[0])))
            if len(vals) >= n_lines:
                break
        if len(vals) == n_lines:
            bsteps = np.array(vals, dtype=int)
    return segs, bsteps


def step_from_name(p: Path) -> int:
    m = re.search(r"(\d+)", p.stem)
    return int(m.group(1)) if m else 0


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    files = sorted(SRC.glob("Crack_step_*.vtk"), key=step_from_name)
    if not files:
        raise SystemExit(f"No Crack VTK in {SRC}")

    parsed = []
    for f in files:
        segs, bsteps = parse_crack(f)
        st = step_from_name(f)
        parsed.append((st, segs, bsteps))

    non_empty = [(st, s, b) for st, s, b in parsed if len(s) > 0]
    if not non_empty:
        raise SystemExit("All crack frames empty")

    first_break = non_empty[0][0]
    last = non_empty[-1]
    bmin = min(int(b.min()) for _, _, b in non_empty if len(b))
    bmax = max(int(b.max()) for _, _, b in non_empty if len(b))

    # Key frames: first break, mid, last + a few denser near growth
    picks = []
    picks.append(non_empty[0])
    mid_i = len(non_empty) // 2
    picks.append(non_empty[mid_i])
    picks.append(non_empty[len(non_empty) * 3 // 4])
    picks.append(non_empty[-1])
    # unique by step
    seen = set()
    key = []
    for item in picks:
        if item[0] not in seen:
            seen.add(item[0])
            key.append(item)

    # Multi-panel
    n = len(key)
    fig, axes = plt.subplots(1, n, figsize=(3.2 * n, 3.4), squeeze=False)
    axes = axes[0]
    circle = plt.Circle((0, 0), RD, fill=False, color="0.5", lw=1.0)
    for ax, (st, segs, bsteps) in zip(axes, key):
        ax.add_patch(plt.Circle((0, 0), RD, fill=False, color="0.55", lw=1.0))
        # corridor guide
        ax.axvline(-0.0125, color="0.85", lw=0.6, ls="--")
        ax.axvline(0.0125, color="0.85", lw=0.6, ls="--")
        lc = LineCollection(
            segs,
            array=bsteps.astype(float),
            cmap="coolwarm",
            linewidths=2.2,
            clim=(bmin, bmax),
        )
        ax.add_collection(lc)
        ax.set_aspect("equal")
        ax.set_xlim(-RD * 1.05, RD * 1.05)
        ax.set_ylim(-RD * 1.05, RD * 1.05)
        ax.set_title(f"step {st}\nn_broken={len(segs)}", fontsize=9)
        ax.set_xticks([])
        ax.set_yticks([])
    fig.colorbar(
        axes[-1].collections[-1],
        ax=axes.tolist(),
        shrink=0.7,
        label="BreakStep (early→late)",
    )
    fig.suptitle(
        f"P2 a20 crack preview (cumulative broken bonds)\n"
        f"first_break≈{first_break}  last_n={len(last[1])}  fixed color by BreakStep",
        fontsize=11,
    )
    fig.tight_layout()
    panel = OUT / "crack_keyframes.png"
    fig.savefig(panel, dpi=140, bbox_inches="tight")
    plt.close(fig)

    # GIF of all non-empty (or subsample if many)
    try:
        import matplotlib.animation as animation

        frames = non_empty
        if len(frames) > 80:
            idx = np.linspace(0, len(frames) - 1, 80).astype(int)
            frames = [frames[i] for i in idx]

        fig2, ax2 = plt.subplots(figsize=(4.5, 4.5))
        ax2.set_aspect("equal")
        ax2.set_xlim(-RD * 1.05, RD * 1.05)
        ax2.set_ylim(-RD * 1.05, RD * 1.05)
        ax2.add_patch(plt.Circle((0, 0), RD, fill=False, color="0.5", lw=1.0))
        ax2.axvline(-0.0125, color="0.85", lw=0.6, ls="--")
        ax2.axvline(0.0125, color="0.85", lw=0.6, ls="--")
        title = ax2.set_title("")
        lc2 = LineCollection([], cmap="coolwarm", linewidths=2.2, clim=(bmin, bmax))
        ax2.add_collection(lc2)
        fig2.colorbar(lc2, ax=ax2, shrink=0.8, label="BreakStep")

        def update(i):
            st, segs, bsteps = frames[i]
            lc2.set_segments(list(segs))
            lc2.set_array(bsteps.astype(float))
            title.set_text(f"step {st}  n_broken={len(segs)}")
            return lc2, title

        ani = animation.FuncAnimation(
            fig2, update, frames=len(frames), interval=80, blit=False
        )
        gif = OUT / "crack_growth.gif"
        try:
            ani.save(str(gif), writer="pillow", fps=12)
            gif_ok = True
        except Exception as e:
            gif_ok = False
            gif = None
            print("gif fail", e)
        plt.close(fig2)
    except Exception as e:
        gif_ok = False
        gif = None
        print("anim fail", e)

    # text index
    idxp = OUT / "README_preview.txt"
    idxp.write_text(
        f"Source: {SRC}\n"
        f"Non-empty frames: {len(non_empty)} / {len(files)}\n"
        f"First break frame step: {first_break}\n"
        f"Final broken bonds: {len(last[1])}\n"
        f"BreakStep range: {bmin} .. {bmax}\n"
        f"Panel: {panel.name}\n"
        f"GIF: {gif.name if gif_ok else 'failed'}\n"
        f"Note: lines = cumulative broken bonds; color = when each broke.\n",
        encoding="utf-8",
    )
    print(idxp.read_text(encoding="utf-8"))
    print("OK", panel)


if __name__ == "__main__":
    main()
